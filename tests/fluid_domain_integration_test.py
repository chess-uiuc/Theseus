#!/usr/bin/env python3
"""Actual Simulation fluid extraction, named cut walls and analytic heating."""
import argparse
import array
import copy
import csv
import json
import math
import re
import struct
from pathlib import Path

from integration_support import run_simulation, work_directory


def write_parent(path):
    nx = ny = 4
    nodes = [(i * .025, .01 + j * .0025) for j in range(ny + 1) for i in range(nx + 1)]
    def node(i, j):
        return j * (nx + 1) + i + 1
    elements = []
    for i in range(nx):
        elements.extend([(1, 1, [node(i, 0), node(i + 1, 0)]),
                         (1, 1, [node(i, ny), node(i + 1, ny)])])
    for j in range(ny):
        elements.extend([(1, 1, [node(0, j), node(0, j + 1)]),
                         (1, 1, [node(nx, j), node(nx, j + 1)])])
    for j in range(ny):
        for i in range(nx):
            attribute = 1 if i == j == 0 else 2
            elements.append((3, attribute, [node(i, j), node(i + 1, j),
                                           node(i + 1, j + 1), node(i, j + 1)]))
    text = ['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$PhysicalNames', '3',
            '1 1 "Wall"', '2 1 "fluid"', '2 2 "exterior"', '$EndPhysicalNames',
            '$Nodes', str(len(nodes))]
    text += [f'{n} {z:.17g} {r:.17g} 0' for n, (z, r) in enumerate(nodes, 1)]
    text += ['$EndNodes', '$Elements', str(len(elements))]
    text += [f'{n} {kind} 2 {attribute} {attribute} ' + ' '.join(map(str, ids))
             for n, (kind, attribute, ids) in enumerate(elements, 1)]
    path.write_text('\n'.join(text + ['$EndElements']) + '\n')


def read_state(path):
    with path.open('rb') as stream:
        if stream.readline() != b'THESEUS_CHECKPOINT_RAW_V1\n':
            raise AssertionError('Expected conservative raw checkpoint')
        count = struct.unpack('=Q', stream.read(8))[0]
        data = array.array('d')
        data.frombytes(stream.read())
    if len(data) != count or count % 4:
        raise AssertionError('Incorrect checkpoint state size')
    return data, count // 4


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--device', default='cpu')
    args = parser.parse_args()
    histories = []
    with work_directory(prefix='fluid-domain-') as tmp:
        root = Path(tmp)
        mesh = root / 'parent.msh'
        write_parent(mesh)
        runtime = dict(order=2, dim=2, num_equations=4, precision=17,
                       output_file_path='', mesh_file=str(mesh), use_nc_mesh=False,
                       visualization={'enabled': False}, checkpoint={'enabled': True, 'step_interval': 1},
                       nancheck=True, nancheck_steps=1, clock_simulation=False,
                       variable_dt=False, dt=1e-6, final_time=2e-5, print_interval=1,
                       cfl_check_interval=1, flow_model='euler', gas_model='cpg',
                       gamma=1.4, R_gas=1., numerical_flux='LFR', ode_solver='RK4',
                       sources=[{'type': 'affine', 'constant': [0., 0., 0., 1000.]}],
                       conditions={'initial_conditions': {'state': {'density': 1., 'temperature': 300., 'velocity': [0., 0.]}},
                                   'boundary_conditions': {'Wall': {'type': 'slip'}}})
        base = {'compileTime': {'AXISYMMETRIC': True}, 'runTime': runtime}

        def run(name, config, ranks, error=None):
            output = root / name
            output.mkdir()
            config = copy.deepcopy(config)
            config['runTime']['output_file_path'] = str(output)
            path = root / (name + '.json')
            path.write_text(json.dumps(config, indent=2))
            result = run_simulation(args.executable, path, ranks, args.device)
            if error is not None:
                if result.returncode == 0 or error not in result.stdout:
                    raise AssertionError(f'{name}: expected rejection containing {error!r}\n{result.stdout}')
                return
            if result.returncode:
                raise RuntimeError(f'{name}: {result.stdout}')
            return output, result.stdout

        for name, ranks, attributes in [('whole', 1, None), ('subset-serial', 1, [1]),
                                         ('subset-mpi', 2, [1]), ('selected-whole', 2, [1, 2])]:
            config = copy.deepcopy(base)
            if attributes is not None:
                config['runTime']['fluid_domain'] = {'attributes': attributes, 'cut_boundary_name': 'Wall'}
            output, log = run(name, config, ranks)
            subset = attributes == [1]
            volume = math.pi * ((.0125 ** 2 - .01 ** 2) * .025 if subset else (.02 ** 2 - .01 ** 2) * .1)
            cells = 1 if subset else 16
            initial_measures = {}
            for label, expected in [('Total Mass:', volume), ('Total Energy:', 750. * volume)]:
                match = re.search(re.escape(label) + r'\s+([\deE+.\-]+)', log)
                if not match or not math.isclose(float(match[1]), expected, rel_tol=1e-12):
                    raise AssertionError(f'{name}: incorrect {label} for selected volume\n{log}')
                initial_measures[label] = float(match[1])
            cycles = sorted((output / 'Checkpoints').glob('Cycle*'), key=lambda p: int(p.name[5:]))
            if len(cycles) < 2:
                raise AssertionError('No evolved checkpoints')
            for cycle in cycles:
                metadata = json.loads(next(cycle.glob('*.json')).read_text())
                time = metadata['time']
                counts = []
                error = 0.
                energy_samples = []
                for rank in range(ranks):
                    data, count = read_state(next(cycle.glob(f'*.{rank:08d}.chk')))
                    counts.append(count)
                    energy_samples.extend(data[3 * count:4 * count])
                    for i in range(count):
                        expected = [1., 0., 0., 750. + 1000. * time]
                        for equation in range(4):
                            actual = data[equation * count + i]
                            if not math.isclose(actual, expected[equation], rel_tol=1e-10, abs_tol=1e-10):
                                raise AssertionError(f'{name}: component {equation}, actual {actual}, expected {expected[equation]}')
                        if time > 0:
                            error = max(error, abs(data[3 * count + i] - 750. - 1000. * time) / (1000. * time))
                if sum(counts) != cells * 9 or (subset and ranks == 2 and sorted(counts) != [0, 9]):
                    raise AssertionError(f'{name}: wrong fluid ownership/state counts {counts}')
                if time > 0 and error > 1e-8:
                    raise AssertionError(f'{name}: relative energy-gain error {error} exceeds 1e-8')
                histories.append(dict(case=name, ranks=ranks, time=time, fluid_cells=cells,
                                      empty_fluid_ranks=counts.count(0),
                                      scalar_dofs_by_rank=json.dumps(counts),
                                      expected_initial_mass_kg=volume,
                                      computed_initial_mass_kg=initial_measures['Total Mass:'],
                                      computed_mean_energy_density=sum(energy_samples) / len(energy_samples),
                                      expected_energy_density=750. + 1000. * time,
                                      relative_energy_gain_error=error))
            if not math.isclose(histories[-1]['time'], runtime['final_time'], rel_tol=1e-12):
                raise AssertionError('Simulation did not reach final time')

        for name, change, message in [
            ('missing-attribute', {'fluid_domain': {'attributes': [9], 'cut_boundary_name': 'Wall'}}, 'Fluid attributes must exist'),
            ('unnamed-cut', {'fluid_domain': {'attributes': [1]}}, 'explicit boundary name'),
            ('unconfigured-cut', {'fluid_domain': {'attributes': [1], 'cut_boundary_name': 'missing'}}, 'no configured boundary condition'),
            ('nonconforming', {'fluid_domain': {'attributes': [1], 'cut_boundary_name': 'Wall'}, 'use_nc_mesh': True}, 'conforming vertex-defined'),
        ]:
            config = copy.deepcopy(base)
            config['runTime'].update(change)
            run(name, config, 2, error=message)
        with Path('fluid-domain-results.csv').open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(histories[0]))
            writer.writeheader()
            writer.writerows(histories)
    print('PASS normal startup: selected fluid volume, named cut walls, empty rank, analytic heating and invalid-input rejection')


if __name__ == '__main__':
    main()
