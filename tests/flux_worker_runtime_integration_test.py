#!/usr/bin/env python3
"""Exact CPU reference comparison of normal executable in-process/worker coupling."""
import argparse
import copy
import json
import shutil
import subprocess
import sys
from pathlib import Path

from integration_support import run_simulation, work_directory
from fluid_domain_integration_test import write_parent, read_state
from flux_runtime_integration_test import coil_configuration
from flux_restart_integration_test import read_em, history, rewrite_em


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--database', required=True)
    parser.add_argument('--device', choices=['cpu'], default='cpu',
                        help='This exact transport/backend refactor comparison runs on CPU.')
    args = parser.parse_args()
    records = []
    setups = []
    failures = []
    refreshes = []
    interval = 1 / 1048576
    with work_directory(prefix='flux-worker-runtime-') as tmp:
        root = Path(tmp)
        small_mesh = root / 'parent.msh'
        write_parent(small_mesh)

        def launch(config, output, ranks, name, success=True, message=None, device='cpu', last_allowed_cycle=0):
            output.mkdir(exist_ok=True)
            config['runTime']['output_file_path'] = str(output)
            path = root / (name + '.json')
            path.write_text(json.dumps(config, indent=2))
            result = run_simulation(args.executable, path, ranks, device, timeout=180)
            if success and result.returncode:
                raise RuntimeError(result.stdout)
            if not success:
                if result.returncode == 0 or message not in result.stdout:
                    raise AssertionError(f'{name}: failed to reject {message}\n{result.stdout}')
                if any(int(p.name[5:]) > last_allowed_cycle for p in (output / 'Checkpoints').glob('Cycle*')):
                    raise AssertionError(f'{name}: rejected initial update advanced the fluid')
                failures.append(dict(case=name, rejected=True))
            return result

        def compare(reference, actual, ranks, start, final, case):
            for cycle in range(start, final + 1):
                old = reference / 'Checkpoints' / f'Cycle{cycle}'
                new = actual / 'Checkpoints' / f'Cycle{cycle}'
                expected_meta = json.loads((old / f'checkpoint_cycle_{cycle}.json').read_text())
                observed_meta = json.loads((new / f'checkpoint_cycle_{cycle}.json').read_text())
                if expected_meta != observed_meta:
                    raise AssertionError(f'{case}: fluid checkpoint metadata differs')
                for rank in range(ranks):
                    old_state = old / f'checkpoint_cycle_{cycle}.{rank:08d}.chk'
                    new_state = new / old_state.name
                    if old_state.read_bytes() != new_state.read_bytes():
                        raise AssertionError(f'{case}, cycle{cycle}, rank{rank}: conserved state is not byte-identical')
                    a, count = read_state(old_state)
                    b, other_count = read_state(new_state)
                    old_em = old / f'em-rank-{rank}.chk'
                    new_em = new / old_em.name
                    if old_em.read_bytes() != new_em.read_bytes():
                        raise AssertionError(f'{case}, cycle{cycle}, rank{rank}: held EM checkpoint differs')
                    header, source = read_em(old_em)
                    _, other_source = read_em(new_em)
                    if count != other_count:
                        raise AssertionError('Checkpoint fluid layout changed')
                    records.append(dict(case=case, ranks=ranks, cycle=cycle, rank=rank,
                                        time=expected_meta['time'],
                                        state_error=max((abs(x-y) for x,y in zip(a,b)), default=0),
                                        source_error=max((abs(x-y) for x,y in zip(source,other_source)), default=0),
                                        refresh_count=header['refresh_count']))

        for curved, ranks in [(False, 1), (False, 2), (True, 2)]:
            name = f'{"curved" if curved else "straight"}-{ranks}'
            mesh = (args.source / 'tests/fixtures/coupling/physical-root-curved.mesh') if curved else small_mesh
            base = coil_configuration(mesh, args.database, interval, 20.)
            runtime = base['runTime']
            runtime.update(dt=interval/4, nsteps_max=16)
            runtime['checkpoint'] = {'enabled': True, 'step_interval': 1}
            if curved:
                runtime.update(order=3, fluid_domain={'attributes':[2,3]})
                runtime['em_coupling'].update(attributes=[1,2], coil_positions=[.0125])
                runtime['conditions']['boundary_conditions'] = {key:{'type':'slip'} for key in
                                                               ('Inlet','Outlet','InnerWall','OuterWall')}
            reference = root / (name + '-reference')
            reference_config = copy.deepcopy(base)
            reference_config['runTime']['em_coupling']['execution'] = 'in_process'
            launch(reference_config, reference, ranks, name + '-reference')
            workers = root / (name + '-workers')
            worker_config = copy.deepcopy(base)
            worker_config['runTime']['em_coupling']['execution'] = 'cpu_workers'
            result = launch(worker_config, workers, ranks, name + '-workers')
            if f'{ranks} fluid ranks + {ranks} CPU ranks = {2*ranks} MPI processes' not in result.stdout:
                raise AssertionError('Normal launcher did not add exactly one worker per fluid rank')
            compare(reference, workers, ranks, 0, 16, name)
            for rank, trace in enumerate(history(workers, ranks)):
                if [float(row['time']) for row in trace] != [k*interval for k in range(4)]:
                    raise AssertionError('CPU worker refreshes missed their scheduled events')
                for row in trace:
                    error = abs(float(row['power_W'])/20. - 1)
                    if error > 1e-10:
                        raise AssertionError('CPU worker solve missed prescribed power')
                    refreshes.append(dict(case=name, rank=rank, time=float(row['time']),
                                          power_W=float(row['power_W']), power_error=error))
            if history(reference, ranks) != history(workers, ranks):
                raise AssertionError(f'{name}: refresh histories differ from in-process reference')
            for rank in range(ranks):
                setup = json.loads((workers / f'em-worker-setup-rank-{rank}.json').read_text())
                if setup['backend'] != 'cpu' or not setup['identity_matches']:
                    raise AssertionError('Worker mesh/configuration reconstruction was not verified')
                _, count = read_state(workers / 'Checkpoints/Cycle1' / f'checkpoint_cycle_1.{rank:08d}.chk')
                if count != setup['fluid_cells'] * (runtime['order']+1)**2:
                    raise AssertionError('Worker mesh ordering/size differs from the actual fluid receiver')
                setups.append(dict(case=name, ranks=ranks, rank=rank, **setup))
            # Resume held sources between refreshes; no field solve should run at restart time.
            resumed = root / (name + '-restart')
            saved = resumed / 'Checkpoints/Cycle3'
            saved.parent.mkdir(parents=True)
            shutil.copytree(workers / 'Checkpoints/Cycle3', saved)
            restart = copy.deepcopy(worker_config)
            restart['runTime']['checkpoint']['restart_cycle'] = 3
            launch(restart, resumed, ranks, name + '-restart')
            compare(workers, resumed, ranks, 3, 16, name + '-restart')
            expected = [[row for row in trace if float(row['time']) >= interval]
                        for trace in history(workers, ranks)]
            if history(resumed, ranks) != expected:
                raise AssertionError('Worker restart recomputed held sources or changed refresh schedule')
            Path('flux-worker-runtime-results.json').write_text(json.dumps(
                dict(status='IN_PROGRESS', comparisons=records, setups=setups, failures=failures, refreshes=refreshes), indent=2))

        # One bounded startup step on the actual mixed triangle/quad PX root.
        fluid_mesh = args.source/'TestCases/Axisymmetric/NavierStokes/PXChamber/CouplingDomain/full-device-coarse-fluid-q3.mesh'
        generated = root/'px-domain'
        subprocess.run([sys.executable, str(args.source/'tools/build_px_coupling_domain.py'),
                        '--fluid-mesh', str(fluid_mesh), '--mesh-tool', str(args.executable.parent/'px_coupling_mesh'),
                        '--output', str(generated)], check=True)
        px = json.loads((fluid_mesh.parent/'config-startup.json').read_text())
        px['runTime'].update(mesh_file=str(generated/'px-shared-root-q3.mesh'),
                             database_path=args.database, order=3, dt=1e-11,
                             final_time=1e-11, nsteps_max=1,
                             checkpoint={'enabled':True, 'step_interval':1},
                             fluid_domain={'attributes':[1,2]})
        px['runTime']['em_coupling']['write_history'] = True
        reference = root/'px-reference'
        px['runTime']['em_coupling']['execution'] = 'in_process'
        launch(copy.deepcopy(px), reference, 1, 'px-reference')
        workers = root/'px-workers'
        px['runTime']['em_coupling']['execution'] = 'cpu_workers'
        launch(copy.deepcopy(px), workers, 1, 'px-workers')
        compare(reference, workers, 1, 0, 1, 'px-startup')
        if history(reference, 1) != history(workers, 1):
            raise AssertionError('PX worker startup history differs from in-process reference')
        setup = json.loads((workers/'em-worker-setup-rank-0.json').read_text())
        if not setup['identity_matches'] or setup['backend'] != 'cpu':
            raise AssertionError('PX worker handoff was not verified')
        setups.append(dict(case='px-startup', ranks=1, rank=0, **setup))
        for row in history(workers, 1)[0]:
            target = px['runTime']['em_coupling']['absorbed_power']
            error = abs(float(row['power_W'])/target-1)
            if error > 1e-10:
                raise AssertionError('PX worker startup missed prescribed power')
            refreshes.append(dict(case='px-startup', rank=0, time=float(row['time']),
                                  power_W=float(row['power_W']), power_error=error))

        base = coil_configuration(small_mesh, args.database, interval, 20.)
        base['runTime'].update(nsteps_max=1, checkpoint={'enabled':True, 'step_interval':1})
        base['runTime']['em_coupling']['execution'] = 'cpu_workers'
        # Device-backed sigma retains a valid device copy after HostRead. History
        # logging must use a read-only host accessor, not mutable Vector indexing.
        debug_config = copy.deepcopy(base)
        debug_config['runTime']['em_coupling']['write_history'] = True
        debug_output = root/'debug-device-history'
        launch(debug_config, debug_output, 1, 'debug-device-history', device='debug')
        trace = history(debug_output, 1)[0]
        if not trace:
            raise AssertionError('Debug-device run did not write conductivity history')
        for row in trace:
            minimum = float(row['minimum_conductivity'])
            maximum = float(row['maximum_conductivity'])
            if not (0 <= minimum <= maximum < float('inf')):
                raise AssertionError('Debug-device conductivity history has invalid extrema')
            error = abs(float(row['power_W'])/base['runTime']['em_coupling']['absorbed_power']-1)
            if error > 1e-10:
                raise AssertionError('Debug-device worker missed prescribed power')
            refreshes.append(dict(case='debug-device-history', rank=0, time=float(row['time']),
                                  power_W=float(row['power_W']), power_error=error))

        wrong_backend = copy.deepcopy(base)
        wrong_backend['runTime']['em_coupling']['execution'] = 'in_process'
        launch(wrong_backend, root/'reject-device-backend', 1, 'reject-device-backend',
               success=False, message='requires em_coupling.execution=cpu_workers', device='debug')
        no_boundary = copy.deepcopy(base)
        no_boundary['runTime']['fluid_domain']['cut_boundary_name'] = 'Missing'
        launch(no_boundary, root/'reject-setup', 2, 'reject-setup', success=False,
               message='Fluid cut has no configured boundary condition')
        no_convergence = copy.deepcopy(base)
        no_convergence['runTime']['em_coupling'].update(maximum_iterations=1,
                                                       relative_tolerance=1e-14, absolute_tolerance=0.)
        launch(no_convergence, root/'reject-solve', 2, 'reject-solve', success=False,
               message='Simulation stopped:')
        invalid_restart = root/'reject-restart'
        saved = invalid_restart/'Checkpoints/Cycle3'
        saved.parent.mkdir(parents=True)
        shutil.copytree(root/'straight-2-workers/Checkpoints/Cycle3', saved)
        rewrite_em(saved/'em-rank-0.chk',
                   change_header=lambda header: header['parameters'].update(absorbed_power=21.))
        config = copy.deepcopy(base)
        config['runTime']['nsteps_max'] = 16
        config['runTime']['checkpoint']['restart_cycle'] = 3
        launch(config, invalid_restart, 2, 'reject-restart', success=False,
               message='Cannot restore EM checkpoint', last_allowed_cycle=3)
        Path('flux-worker-runtime-results.json').write_text(json.dumps(
            dict(status='PASS', comparisons=records, setups=setups, failures=failures, refreshes=refreshes), indent=2))
    print('PASS normal launcher, CPU worker handoff, exact state/source/history, restart and failure exits')


if __name__ == '__main__':
    main()
