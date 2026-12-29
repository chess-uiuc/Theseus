#!/usr/bin/env python3
"""Labeled interior physical surfaces with actual straight/curved LTE/Flux/DG evolution."""
import argparse
import copy
import json
import math
import shutil
from pathlib import Path
from integration_support import run_simulation, work_directory
from fluid_domain_integration_test import read_state
from flux_runtime_integration_test import coil_configuration
from flux_restart_integration_test import read_em, history


def geometry(header, curved):
    lines = header['mesh']['parent_mesh'].splitlines()
    start = lines.index('elements')
    elements = [list(map(int, line.split())) for line in lines[start+2:start+2+int(lines[start+1])]]
    start = lines.index('vertices')
    count = int(lines[start+1])
    if 'nodes' not in lines[start+2:start+4]:
        vertices = [list(map(float,line.split())) for line in lines[start+3:start+3+count]]
    else:
        start = next(i for i,line in enumerate(lines) if line.startswith('Ordering:'))
        ordering = int(lines[start].split(':')[1])
        values = []
        for line in lines[start+1:]:
            if not line.strip():
                continue
            try:
                values.extend(map(float,line.split()))
            except ValueError:
                break
        ndofs = len(values)//2
        vertices = [(values[2*i],values[2*i+1]) if ordering == 1 else
                    (values[i],values[ndofs+i]) for i in range(count)]
    result = []
    for index in header['mesh']['fluid_elements']:
        element = elements[index]
        xyz = [vertices[v] for v in element[2:]]
        reference = [(z,r/(1+(.08*(z/.2)**3 if curved else 0))) for z,r in xyz]
        result.append((element[0],min(z for z,r in reference),max(z for z,r in reference),
                       min(r for z,r in reference),max(r for z,r in reference)))
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--database',required=True)
    parser.add_argument('--device',default='cpu')
    args = parser.parse_args()
    interval = 1/1048576
    power = 20.
    nodes = (0.,(1-1/math.sqrt(5))/2,(1+1/math.sqrt(5))/2,1.)
    weights = (1/12,5/12,5/12,1/12)
    records = []
    with work_directory(prefix='flux-curved-surfaces-') as tmp:
        root = Path(tmp)
        for curved,ranks in ((False,1),(True,1),(True,2)):
            name = f'{"curved" if curved else "straight"}-{ranks}'
            mesh = args.source/'tests/fixtures/coupling'/f'physical-root-{"curved" if curved else "straight"}.mesh'
            config = coil_configuration(mesh,args.database,interval,power)
            runtime = config['runTime']
            runtime.update(order=3,dt=interval/4,final_time=2*interval,nsteps_max=8)
            runtime['checkpoint'] = {'enabled':True,'step_interval':1}
            runtime['fluid_domain'] = {'attributes':[2,3]}
            runtime['em_coupling'].update(attributes=[1,2],coil_positions=[.0125])
            runtime['conditions']['boundary_conditions'] = {name:{'type':'slip'} for name in
                                                           ('Inlet','Outlet','InnerWall','OuterWall')}

            def launch(case_config,output,label):
                output.mkdir(exist_ok=True)
                case_config['runTime']['output_file_path'] = str(output)
                path = root/(label+'.json')
                path.write_text(json.dumps(case_config,indent=2))
                result = run_simulation(args.executable,path,ranks,args.device,timeout=180)
                if result.returncode:
                    raise RuntimeError(result.stdout)

            output = root/name
            launch(copy.deepcopy(config),output,name)
            traces = history(output,ranks)
            for trace in traces:
                if [float(row['time']) for row in trace] != [0.,interval]:
                    raise AssertionError('Curved physical-surface refresh schedule changed')
            if sum(int(trace[0]['conductivity_samples']) for trace in traces) != 24:
                raise AssertionError('LTE conductivity did not sample exactly the six shared cells')
            initial_energy = None
            for cycle in range(9):
                directory = output/'Checkpoints'/f'Cycle{cycle}'
                energy = deposited = outside = volume = 0.
                cell_count = 0
                for rank in range(ranks):
                    header,rates = read_em(directory/f'em-rank-{rank}.chk')
                    state,count = read_state(directory/f'checkpoint_cycle_{cycle}.{rank:08d}.chk')
                    cells = geometry(header,curved)
                    if count != len(cells)*16:
                        raise AssertionError('Curved checkpoint layout differs from order-3 DG geometry')
                    cell_count += len(cells)
                    for e,(attribute,z0,z1,r0,r1) in enumerate(cells):
                        for j,eta in enumerate(nodes):
                            for i,xi in enumerate(nodes):
                                z = z0+(z1-z0)*xi
                                s = r0+(r1-r0)*eta
                                g = 1+(.08*(z/.2)**3 if curved else 0)
                                w = (z1-z0)*(r1-r0)*2*math.pi*s*g*g*weights[i]*weights[j]
                                n = j*4+i
                                volume += w
                                energy += w*state[3*count+e*16+n]
                                if rates:
                                    deposited += w*rates[e*48+n]
                                    if attribute == 3:
                                        outside = max(outside,*(abs(rates[e*48+c*16+n]) for c in range(3)))
                if cell_count != 12 or outside != 0:
                    raise AssertionError('Physical-label extraction changed cells or EM-only source support')
                if initial_energy is None:
                    initial_energy = energy
                time = cycle*interval/4
                error = abs(energy-initial_energy-power*time)
                if error > 1e-9+1e-8*abs(power*time):
                    raise AssertionError(f'Curved DG energy gain differs from 20 W input: {error} J')
                if cycle and abs(deposited/power-1)>1e-10:
                    raise AssertionError('Curved nodal source weights do not deliver the target power')
                records.append(dict(curved=curved,ranks=ranks,cycle=cycle,time=time,
                                    energy_gain_J=energy-initial_energy,expected_gain_J=power*time,
                                    energy_error_J=error,power_W=deposited,fluid_only_source=outside,
                                    discrete_volume_m3=volume))
            if curved:
                resumed = root/(name+'-restart')
                shutil.copytree(output/'Checkpoints'/'Cycle3',resumed/'Checkpoints'/'Cycle3')
                restart = copy.deepcopy(config)
                restart['runTime']['checkpoint']['restart_cycle'] = 3
                launch(restart,resumed,name+'-restart')
                for cycle in range(4,9):
                    for rank in range(ranks):
                        for filename in (f'checkpoint_cycle_{cycle}.{rank:08d}.chk',f'em-rank-{rank}.chk'):
                            if (output/'Checkpoints'/f'Cycle{cycle}'/filename).read_bytes() != (resumed/'Checkpoints'/f'Cycle{cycle}'/filename).read_bytes():
                                raise AssertionError('Curved DG restart changed conserved state or held EM sources')
                expected = [[row for row in trace if float(row['time'])>=3*interval/4] for trace in traces]
                if history(resumed,ranks) != expected:
                    raise AssertionError('Curved restart changed refresh history')
    Path('flux-curved-surfaces-results.json').write_text(json.dumps(dict(status='PASS',records=records),indent=2)+'\n')
    print('PASS labeled physical surfaces: curved DG power/energy, zero EM outside and exact restart')


if __name__ == '__main__':
    main()
