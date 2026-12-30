#!/usr/bin/env python3
"""Full PX geometry: startup, refresh evolution, device placement and restart."""
import copy
import shutil
import numpy as np
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

from integration_support import run_simulation, work_directory
from fluid_domain_integration_test import read_state
from flux_restart_integration_test import read_em, history
from flux_worker_device_integration_test import verify_devices



def configure_execution(runtime, device, execution=None):
    selected = execution or ('in_process' if device == 'cpu' else 'cpu_workers')
    if device != 'cpu' and selected != 'cpu_workers':
        raise ValueError('Device-backed PX coupling requires CPU Flux workers')
    runtime['em_coupling']['execution'] = selected
    runtime['em_coupling']['write_device_report'] = True
    return selected


def inspect_placement(directory, ranks, device):
    fluid = [json.loads((directory/f'fluid-device-rank-{rank}.json').read_text())
             for rank in range(ranks)]
    workers = [json.loads((directory/f'em-worker-setup-rank-{rank}.json').read_text())
               for rank in range(ranks)]
    return verify_devices(fluid, workers, device)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--database',required=True)
    parser.add_argument('--device',default='cpu')
    parser.add_argument('--execution', choices=['in_process', 'cpu_workers'])
    args=parser.parse_args()
    records=[]
    evolution=[]
    refreshes=[]
    restarts=[]
    placements=[]
    execution = None
    with work_directory(prefix='px-coupling-startup-') as tmp:
        root=Path(tmp)
        generated=root/'domain'
        source_mesh=args.source/'TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/full-device-coarse-fluid-q3.mesh'
        subprocess.run([sys.executable,str(args.source/'tools/build_px_coupling_domain.py'),
                        '--fluid-mesh',str(source_mesh),'--mesh-tool',str(args.executable.parent/'px_coupling_mesh'),
                        '--output',str(generated)],check=True)
        generation=json.loads((generated/"generation.json").read_text())
        for ranks in (1,2):
            output=root/f'run-{ranks}'
            output.mkdir()
            config=json.loads((source_mesh.parent/'config-startup.json').read_text())
            config['runTime']['mesh_file']=str(generated/'px-shared-root-q3.mesh')
            config['runTime']['database_path']=args.database
            power=config['runTime']['em_coupling']['absorbed_power']
            runtime=config['runTime']
            execution = configure_execution(runtime, args.device, args.execution)
            runtime.update(order=3,dt=1e-11,final_time=1e-11,nsteps_max=1,output_file_path=str(output))
            runtime['checkpoint']={'enabled':True,'step_interval':1}
            runtime['fluid_domain']={'attributes':[1,2]}
            path=root/f'run-{ranks}.json'
            path.write_text(json.dumps(config,indent=2))
            result=run_simulation(args.executable,path,ranks,args.device,timeout=240)
            if result.returncode:
                raise RuntimeError(result.stdout)
            if execution == 'cpu_workers':
                placements.append(dict(case=f'startup-{ranks}', ranks=ranks,
                                       devices=inspect_placement(output, ranks, args.device)))
            fluid_cells=overlap_cells=samples=0
            outside=0.
            iterations=0
            for rank in range(ranks):
                with (output/f'em-exchange-rank-{rank}.csv').open() as stream:
                    rows=list(csv.DictReader(stream))
                if len(rows)!=1 or float(rows[0]['time'])!=0 or int(rows[0]['refresh_count'])!=1:
                    raise AssertionError('PX startup must perform one successful refresh at time zero')
                if abs(float(rows[0]['power_W'])/power-1)>1e-10:
                    raise AssertionError('Actual LTE PX startup missed its prescribed power budget')
                samples+=int(rows[0]['conductivity_samples'])
                iterations=max(iterations,int(rows[0]['iterations']))
                directory=output/'Checkpoints'/'Cycle1'
                header,rates=read_em(directory/f'em-rank-{rank}.chk')
                state,count=read_state(directory/f'checkpoint_cycle_1.{rank:08d}.chk')
                lines=header['mesh']['parent_mesh'].splitlines()
                start=lines.index('elements')
                attributes=[int(line.split()[0]) for line in lines[start+2:start+2+int(lines[start+1])]]
                selected=header['mesh']['fluid_elements']
                if count!=len(selected)*16 or len(rates)!=len(selected)*48:
                    raise AssertionError('PX DG checkpoint layout differs from the selected fluid cells')
                if not all(math.isfinite(value) for value in state) or not all(math.isfinite(value) for value in rates):
                    raise AssertionError('PX one-step state or held EM sources are nonfinite')
                fluid_cells+=len(selected)
                for e,cell in enumerate(selected):
                    if attributes[cell]==1:
                        overlap_cells+=1
                    elif attributes[cell]==2:
                        outside=max(outside,max(map(abs,rates[e*48:(e+1)*48]),default=0.))
                    else:
                        raise AssertionError('An exterior triangle entered the DG fluid state')
            if fluid_cells!=generation["fluid_cells"] or overlap_cells!=generation["overlap_cells"] or samples!=4*overlap_cells or outside!=0:
                raise AssertionError('PX source support, fluid count or overlap-only LTE sampling is incorrect')
            records.append(dict(ranks=ranks,fluid_cells=fluid_cells,overlap_cells=overlap_cells,
                                conductivity_samples=samples,maximum_fluid_only_source=outside,
                                target_power_W=power,solve_iterations=iterations,one_step_finite=True))
        # A separate bounded evolution keeps the original startup check intact.
        interval = 2.0**-27
        dt = interval / 8
        final_cycle = 32
        restart_cycle = 5
        for ranks in (1, 2):
            audit_path = root / f'measures-{ranks}.json'
            command = [str(args.executable.parent/'tests/px_domain_verification'),
                       str(generated/'px-shared-root-q3.mesh'), str(source_mesh),
                       str(source_mesh.parent/'config-startup.json'), str(audit_path), '--runtime-partition']
            # The existing domain audit is an MFEM utility, not another Theseus launcher.
            # Use the configured local/site MPI launcher through the common harness.
            import os
            import shlex
            launcher = os.environ.get('THESEUS_MPI_LAUNCHER', 'mpiexec')
            subprocess.run(shlex.split(launcher) + ['-n', str(ranks)] + command, check=True)
            measures = [json.loads(Path(str(audit_path)+f'.rank-{rank}.json').read_text())
                        for rank in range(ranks)]
            config = json.loads((source_mesh.parent/'config-startup.json').read_text())
            runtime = config['runTime']
            execution = configure_execution(runtime, args.device, args.execution)
            runtime.update(mesh_file=str(generated/'px-shared-root-q3.mesh'), database_path=args.database,
                           dt=dt, final_time=4*interval, nsteps_max=final_cycle)
            runtime['em_coupling']['refresh_interval'] = interval
            runtime['checkpoint'] = {'enabled':True, 'step_interval':1}
            power = runtime['em_coupling']['absorbed_power']

            def launch(output, label, case):
                output.mkdir(exist_ok=True)
                case['runTime']['output_file_path'] = str(output)
                path = root/(label+'.json')
                path.write_text(json.dumps(case,indent=2))
                result = run_simulation(args.executable,path,ranks,args.device,timeout=900)
                if result.returncode:
                    raise RuntimeError(result.stdout)

                if execution == 'cpu_workers':
                    placements.append(dict(case=label, ranks=ranks,
                                           devices=inspect_placement(output, ranks, args.device)))

            output = root/f'evolution-{ranks}'
            launch(output, f'evolution-{ranks}', copy.deepcopy(config))
            traces = history(output,ranks)
            expected_times = [i*interval for i in range(4)]
            for rank, trace in enumerate(traces):
                if [float(row['time']) for row in trace] != expected_times:
                    raise AssertionError('Full-device PX refresh events differ from the scheduled times')
                for i,row in enumerate(trace):
                    if int(row['refresh_count']) != i+1 or float(row['next_refresh']) != (i+1)*interval:
                        raise AssertionError('Full-device PX refresh counter/next event is incorrect')
                    if abs(float(row['power_W'])/power-1)>1e-10:
                        raise AssertionError('Full-device PX refresh missed its power budget')
                    expected_samples=4*sum(cell['attribute']==1 for cell in measures[rank]['cells'])
                    if int(row['conductivity_samples']) != expected_samples:
                        raise AssertionError('PX conductivity sampled outside the shared fluid cells')
                    refreshes.append(dict(ranks=ranks,rank=rank,**{k:float(v) for k,v in row.items()}))
            for event in range(len(expected_times)):
                total_samples=sum(int(trace[event]['conductivity_samples']) for trace in traces)
                if total_samples!=4*generation['overlap_cells']:
                    raise AssertionError('Whole-domain PX conductivity sample total is incorrect')
            initial=[]
            previous=[]
            response=0.0
            for cycle in range(final_cycle+1):
                gain_terms=[]
                power_terms=[]
                outside=0.0
                for rank in range(ranks):
                    directory=output/'Checkpoints'/f'Cycle{cycle}'
                    state,count=read_state(directory/f'checkpoint_cycle_{cycle}.{rank:08d}.chk')
                    header,rates=read_em(directory/f'em-rank-{rank}.chk')
                    cells=measures[rank]['cells']
                    if header['mesh']['parent_mesh'] != measures[rank]['parent_mesh']:
                        raise AssertionError('Checkpoint geometry/partitioning differs from the quadrature audit')
                    if header['mesh']['fluid_elements'] != [cell['root_element'] for cell in cells]:
                        raise AssertionError('Checkpoint cell ownership differs from independent quadrature')
                    weights=np.asarray([cell['weights_m3'] for cell in cells])
                    if count != weights.size:
                        raise AssertionError('PX checkpoint DOFs differ from curved P3 weights')
                    values=np.asarray(state).reshape(4,count)
                    if not np.isfinite(values).all() or not np.isfinite(rates).all():
                        raise AssertionError('Full-device evolving state or sources became nonfinite')
                    if cycle==0:
                        initial.append(values.copy())
                        previous.append((header, rates))
                    response=max(response,float(np.max(np.abs(values-initial[rank]),initial=0)))
                    gain_terms.append(float(np.dot(weights.ravel(),values[3]-initial[rank][3])))
                    expected_count=0 if cycle==0 else (cycle-1)//8+1
                    if header['refresh_count'] != expected_count:
                        raise AssertionError('Checkpoint held-source refresh count is incorrect')
                    if cycle:
                        packet=np.asarray(rates).reshape(len(cells),3,16)
                        power_terms.append(float(np.sum(weights*packet[:,0,:])))
                        inactive=np.array([cell['attribute']==2 for cell in cells])
                        outside=max(outside,float(np.max(np.abs(packet[inactive]),initial=0)))
                        old_header,old_rates=previous[rank]
                        if old_header['refresh_count']==expected_count and rates!=old_rates:
                            raise AssertionError('Held EM sources changed between refresh events')
                        previous[rank]=(header,rates)
                gain=math.fsum(gain_terms)
                expected=power*cycle*dt
                error=abs(gain-expected)
                if error>1e-9+1e-8*abs(expected):
                    raise AssertionError(f'Full-device PX energy gain differs from deposited power: {error} J at cycle {cycle}')
                deposited=math.fsum(power_terms)
                if outside!=0 or (cycle and abs(deposited/power-1)>1e-10):
                    raise AssertionError('PX held-source support or integrated power is incorrect')
                evolution.append(dict(ranks=ranks,cycle=cycle,time=cycle*dt,
                                      energy_gain_J=gain,expected_gain_J=expected,energy_error_J=error,
                                      power_W=deposited,maximum_fluid_only_source=outside,
                                      maximum_state_change=response))
                Path('px-coupling-startup-results.json').write_text(json.dumps(
                    dict(status='IN_PROGRESS',records=records,evolution=evolution,
                         refreshes=refreshes,restarts=restarts,placements=placements,
                         device=args.device,execution=execution,dt=dt,refresh_interval=interval,
                         final_cycle=final_cycle,restart_cycle=restart_cycle),indent=2)+'\n')
            if response==0:
                raise AssertionError('The full-device fluid state did not evolve')
            resumed=root/f'evolution-{ranks}-restart'
            shutil.copytree(output/'Checkpoints'/f'Cycle{restart_cycle}',
                            resumed/'Checkpoints'/f'Cycle{restart_cycle}')
            restart=copy.deepcopy(config)
            restart['runTime']['checkpoint']['restart_cycle']=restart_cycle
            launch(resumed,f'evolution-{ranks}-restart',restart)
            for cycle in range(restart_cycle+1,final_cycle+1):
                for rank in range(ranks):
                    expected_dir=output/'Checkpoints'/f'Cycle{cycle}'
                    actual_dir=resumed/'Checkpoints'/f'Cycle{cycle}'
                    for name in (f'checkpoint_cycle_{cycle}.{rank:08d}.chk',f'em-rank-{rank}.chk'):
                        if (expected_dir/name).read_bytes()!=(actual_dir/name).read_bytes():
                            raise AssertionError('Full-device restart changed conserved state or held EM sources')
                restarts.append(dict(ranks=ranks,cycle=cycle,time=cycle*dt,
                                     maximum_state_difference=0.0,maximum_source_difference=0.0))
            expected_traces=[[row for row in trace if float(row['time'])>=restart_cycle*dt] for trace in traces]
            if history(resumed,ranks)!=expected_traces:
                raise AssertionError('Full-device restart changed the subsequent refresh history')
            Path('px-coupling-startup-results.json').write_text(json.dumps(
                dict(status='IN_PROGRESS',records=records,evolution=evolution,
                     refreshes=refreshes,restarts=restarts,placements=placements,
                         device=args.device,execution=execution,dt=dt,refresh_interval=interval,
                     final_cycle=final_cycle,restart_cycle=restart_cycle),indent=2)+'\n')
    Path('px-coupling-startup-results.json').write_text(json.dumps(
        dict(status='PASS',records=records,evolution=evolution,refreshes=refreshes,restarts=restarts,placements=placements,
                         device=args.device,execution=execution,
             dt=dt,refresh_interval=interval,final_cycle=final_cycle,restart_cycle=restart_cycle),indent=2)+'\n')
    print('PASS PX startup/evolution:', args.device, execution,
          'four refreshes, curved DG power/energy, held sources and exact restart')


if __name__=='__main__':
    try:
        main()
    except Exception as error:
        path=Path('px-coupling-startup-results.json')
        result=json.loads(path.read_text()) if path.exists() else {}
        result.update(status='FAIL',error=str(error))
        path.write_text(json.dumps(result,indent=2)+'\n')
        raise
