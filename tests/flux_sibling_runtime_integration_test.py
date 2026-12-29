#!/usr/bin/env python3
"""Actual sibling-domain LTE conductivity, DG power and checkpoint replay."""
import argparse
import copy
import csv
import json
import math
import shutil
from pathlib import Path
from integration_support import run_simulation, work_directory
from fluid_domain_integration_test import write_parent, read_state
from flux_runtime_integration_test import coil_configuration
from flux_restart_integration_test import read_em, rewrite_em, history


def write_siblings(path):
    write_parent(path)
    lines = path.read_text().splitlines()
    start = lines.index('$Elements') + 2
    for i in range(start, lines.index('$EndElements')):
        data = lines[i].split()
        if data[1] == '3':
            # Root quad order is j-major with four axial columns.
            first_vertex = int(data[5]) - 1
            column = first_vertex % 5
            attribute = 1 if column == 0 else 2 if column == 1 else 3
            data[3] = data[4] = str(attribute)
            lines[i] = ' '.join(data)
    names = lines.index('$PhysicalNames')
    end = lines.index('$EndPhysicalNames')
    lines[names + 1:end] = ['4', '1 1 "Wall"', '2 1 "EM-only"',
                            '2 2 "shared"', '2 3 "fluid-only"']
    path.write_text('\n'.join(lines) + '\n')


def cells(header):
    lines = header['mesh']['parent_mesh'].splitlines()
    start = lines.index('elements')
    elements = [list(map(int, line.split())) for line in lines[start+2:start+2+int(lines[start+1])]]
    start = lines.index('vertices')
    vertices = [list(map(float, line.split())) for line in lines[start+3:start+3+int(lines[start+1])]]
    result = []
    for index in header['mesh']['fluid_elements']:
        element = elements[index]
        xyz = [vertices[v] for v in element[2:]]
        result.append((element[0], min(x[0] for x in xyz), max(x[0] for x in xyz),
                       min(x[1] for x in xyz), max(x[1] for x in xyz)))
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--database', required=True)
    parser.add_argument('--device', default='cpu')
    args = parser.parse_args()
    interval = 1 / 1048576
    power = 20.
    records = []
    with work_directory(prefix='flux-sibling-runtime-') as tmp:
        root = Path(tmp)
        mesh = root / 'siblings.msh'
        write_siblings(mesh)
        base = coil_configuration(mesh, args.database, interval, power)
        runtime = base['runTime']
        runtime['fluid_domain']['attributes'] = [2, 3]
        runtime['em_coupling']['attributes'] = [1, 2]
        runtime['em_coupling']['coil_positions'] = [.0125]
        runtime.update(dt=interval / 4, final_time=2*interval, nsteps_max=8)
        runtime['checkpoint'] = {'enabled': True, 'step_interval': 1}

        def launch(config, output, ranks, name, success=True):
            output.mkdir(exist_ok=True)
            config['runTime']['output_file_path'] = str(output)
            path = root / (name + '.json')
            path.write_text(json.dumps(config, indent=2))
            result = run_simulation(args.executable, path, ranks, args.device, timeout=180)
            if success and result.returncode:
                raise RuntimeError(result.stdout)
            if not success and (not result.returncode or 'Cannot restore EM checkpoint' not in result.stdout):
                raise AssertionError('Changed EM domain was not rejected at restart\n' + result.stdout)

        for ranks in (1, 2):
            reference = root / f'continuous-{ranks}'
            launch(copy.deepcopy(base), reference, ranks, f'continuous-{ranks}')
            expected_trace = history(reference, ranks)
            for trace in expected_trace:
                if [float(row['time']) for row in trace] != [0., interval]:
                    raise AssertionError('Sibling-domain refresh events differ from the expected clock')
            active_samples = sum(int(trace[0]['conductivity_samples']) for trace in expected_trace)
            if active_samples != 16:
                raise AssertionError('Conductivity must sample only four shared Q1 cells (16 traces)')
            initial_energy = None
            for cycle in range(9):
                checkpoint = reference / 'Checkpoints' / f'Cycle{cycle}'
                energy = delivered = outside = 0.
                fluid_cells = 0
                for rank in range(ranks):
                    header, rates = read_em(checkpoint / f'em-rank-{rank}.chk')
                    state, count = read_state(checkpoint / f'checkpoint_cycle_{cycle}.{rank:08d}.chk')
                    local_cells = cells(header)
                    if len(local_cells)*9 != count:
                        raise AssertionError('Checkpoint fluid layout differs from root association')
                    fluid_cells += len(local_cells)
                    for e, (attribute, z0, z1, r0, r1) in enumerate(local_cells):
                        for j, wj in enumerate((1/6, 2/3, 1/6)):
                            for i, wi in enumerate((1/6, 2/3, 1/6)):
                                n = j*3+i
                                weight = (z1-z0)*(r1-r0)*2*math.pi*(r0+(r1-r0)*j/2)*wi*wj
                                energy += weight*state[3*count+e*9+n]
                                if rates:
                                    delivered += weight*rates[(e*3)*9+n]
                                    if attribute == 3:
                                        outside = max(outside, *(abs(rates[(e*3+c)*9+n]) for c in range(3)))
                if fluid_cells != 12 or outside != 0:
                    raise AssertionError('Fluid-only cells are missing or contain an EM source')
                time = cycle*interval/4
                if initial_energy is None:
                    initial_energy = energy
                error = abs((energy-initial_energy)-power*time)
                if error > 1e-9 + 1e-8*abs(power*time):
                    raise AssertionError(f'DG total-energy gain differs from delivered EM power: {error}')
                if cycle and abs(delivered/power-1) > 1e-10:
                    raise AssertionError('Source packet misses the prescribed power target')
                records.append(dict(ranks=ranks,cycle=cycle,time=time,energy_gain_J=energy-initial_energy,
                                    expected_gain_J=power*time,energy_error_J=error,
                                    delivered_power_W=delivered,maximum_fluid_only_source=outside))
            resumed = root / f'restarted-{ranks}'
            shutil.copytree(reference/'Checkpoints'/'Cycle3', resumed/'Checkpoints'/'Cycle3')
            restart = copy.deepcopy(base)
            restart['runTime']['checkpoint']['restart_cycle'] = 3
            launch(restart, resumed, ranks, f'restarted-{ranks}')
            for cycle in range(4,9):
                for rank in range(ranks):
                    for filename in (f'checkpoint_cycle_{cycle}.{rank:08d}.chk', f'em-rank-{rank}.chk'):
                        a=reference/'Checkpoints'/f'Cycle{cycle}'/filename
                        b=resumed/'Checkpoints'/f'Cycle{cycle}'/filename
                        if a.read_bytes() != b.read_bytes():
                            raise AssertionError('Sibling-domain restart differs from uninterrupted state or EM sources')
            expected_after = [[row for row in trace if float(row['time']) >= 3*interval/4]
                              for trace in expected_trace]
            if history(resumed, ranks) != expected_after:
                raise AssertionError('Sibling restart changed refresh events or results')
            rejected = root/f'changed-em-{ranks}'
            shutil.copytree(reference/'Checkpoints'/'Cycle3', rejected/'Checkpoints'/'Cycle3')
            changed = copy.deepcopy(restart)
            changed['runTime']['em_coupling']['attributes'] = [2]
            launch(changed, rejected, ranks, f'changed-em-{ranks}', success=False)
            corrupted = root/f'changed-em-identity-{ranks}'
            shutil.copytree(reference/'Checkpoints'/'Cycle3', corrupted/'Checkpoints'/'Cycle3')
            rewrite_em(corrupted/'Checkpoints'/'Cycle3'/'em-rank-0.chk',
                       change_header=lambda h: h['mesh'].update(em_mesh='different EM geometry'))
            launch(copy.deepcopy(restart), corrupted, ranks, f'changed-em-identity-{ranks}', success=False)
    Path('flux-sibling-runtime-results.json').write_text(json.dumps(dict(status='PASS',records=records),indent=2)+'\n')
    print('PASS sibling runtime: overlap-only conductivity, 20 W DG input, zero EM outside, exact restart')


if __name__ == '__main__':
    main()
