#!/usr/bin/env python3
"""Bounded CPU/CUDA worker coupling, device evidence, budgets and restart checks."""
import argparse
import copy
import json
import math
import shutil
import time
from pathlib import Path

import numpy as np

from integration_support import run_simulation
from fluid_domain_integration_test import write_parent, read_state
from flux_runtime_integration_test import coil_configuration
from flux_restart_integration_test import read_em, history
from flux_curved_surfaces_integration_test import geometry

ATOL = RTOL = 1e-10  # Existing LTE CPU/CUDA field-comparison bounds.


def compare_values(reference, candidate):
    a, b = np.asarray(reference), np.asarray(candidate)
    if a.shape != b.shape or not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)):
        raise AssertionError('CPU/device values have different shapes or nonfinite entries')
    difference = np.abs(b-a)
    fraction = difference/(ATOL + RTOL*np.abs(a))
    measured = dict(maximum_difference=float(np.max(difference, initial=0)),
                    maximum_fraction=float(np.max(fraction, initial=0)))
    if measured['maximum_fraction'] > 1:
        raise AssertionError(f'CPU/device comparison exceeds {ATOL}+{RTOL}*abs(reference): {measured}')
    return measured


def verify_devices(fluid, workers, backend):
    if not fluid or len(fluid) != len(workers):
        raise AssertionError('Missing or inconsistent client/worker device evidence')
    uuids = set()
    placements = []
    for rank, (client, worker) in enumerate(zip(fluid, workers)):
        if client['backend'] != backend or client['fluid_rank'] != rank or client['role'] != 'fluid':
            raise AssertionError('Fluid rank did not select its requested backend')
        if worker['backend'] != 'cpu' or worker['mfem_device_enabled'] or not worker['hypre_host_execution']:
            raise AssertionError('Flux worker is not executing with CPU MFEM/HYPRE')
        if not worker['identity_matches'] or client['paired_worker_world_rank'] != worker['world_rank']:
            raise AssertionError('Worker pairing or verified mesh identity differs')
        if backend == 'cuda':
            key = (client['hostname'], client['gpu_uuid'])
            if not client['gpu_uuid'] or key in uuids:
                raise AssertionError('CUDA clients lack nonempty, distinct GPU UUIDs on each node')
            uuids.add(key)
        placements.append(dict(fluid=client, worker=worker,
                               colocated=client['hostname'] == worker['hostname']))
    return placements


def inspect_run(output, ranks, curved, config):
    target = config['runTime']['em_coupling']['absorbed_power']
    interval = config['runTime']['em_coupling']['refresh_interval']
    traces = history(output, ranks)
    expected_times = [i*interval for i in range(4)]
    power_error = 0.
    for trace in traces:
        if [float(row['time']) for row in trace] != expected_times:
            raise AssertionError('Worker refreshes missed the fixed event times')
        for row in trace:
            power_error = max(power_error, abs(float(row['power_W'])/target-1))
    if power_error > 1e-10:
        raise AssertionError('Worker report misses prescribed power by more than1e-10 relative')
    width = 4 if curved else 3
    points = width*width
    nodes = (0., (1-1/math.sqrt(5))/2, (1+1/math.sqrt(5))/2, 1.) if curved else (0., .5, 1.)
    weights = (1/12, 5/12, 5/12, 1/12) if curved else (1/6, 2/3, 1/6)
    em_attributes = config['runTime']['em_coupling'].get('attributes')
    energy_initial = None
    budgets = []
    for cycle in range(17):
        directory = output/'Checkpoints'/f'Cycle{cycle}'
        metadata = json.loads((directory/f'checkpoint_cycle_{cycle}.json').read_text())
        energy = deposited = outside = 0.
        for rank in range(ranks):
            state, count = read_state(directory/f'checkpoint_cycle_{cycle}.{rank:08d}.chk')
            state = np.asarray(state)
            if state.size != 4*count or not np.all(np.isfinite(state)):
                raise AssertionError('Invalid conserved-state checkpoint')
            rho = state[:count]
            internal = state[3*count:] - .5*(state[count:2*count]**2+state[2*count:3*count]**2)/rho
            if np.any(rho <= 0) or np.any(internal <= 0):
                raise AssertionError('Nonpositive density or internal energy')
            header, rates = read_em(directory/f'em-rank-{rank}.chk')
            if not np.all(np.isfinite(rates)) or len(rates) != (3*count if header['refresh_count'] else 0):
                raise AssertionError('Invalid held-source checkpoint')
            cells = geometry(header, curved)
            if len(cells)*points != count:
                raise AssertionError('Fluid cells and checkpoint scalar layout differ')
            for cell, (attribute, z0, z1, r0, r1) in enumerate(cells):
                for j, eta in enumerate(nodes):
                    for i, xi in enumerate(nodes):
                        z = z0+(z1-z0)*xi
                        radius = r0+(r1-r0)*eta
                        stretch = 1+.08*(z/.2)**3 if curved else 1.
                        weight = 2*math.pi*radius*stretch*(z1-z0)*(r1-r0)*stretch*weights[i]*weights[j]
                        node = j*width+i
                        energy += weight*state[3*count+cell*points+node]
                        if rates:
                            deposited += weight*rates[(cell*3)*points+node]
                if rates and em_attributes is not None and attribute not in em_attributes:
                    outside = max(outside, max(map(abs, rates[cell*3*points:(cell+1)*3*points]), default=0))
            if count == 0 and rates:
                raise AssertionError('Empty fluid rank retained source values')
        if energy_initial is None:
            energy_initial = energy
        time_value = metadata['time']
        expected = target*time_value
        energy_error = abs(energy-energy_initial-expected)
        # Retain the independent budget limits of the existing straight/curved checks.
        energy_limit = (1e-9+1e-8*abs(expected)) if curved else 1e-8*abs(expected)
        if cycle and (energy_error > energy_limit or abs(deposited/target-1) > 1e-10):
            raise AssertionError(f'Independent power/energy budget failed: {energy_error} J, limit {energy_limit} J')
        if outside != 0:
            raise AssertionError('Fluid-only cells received nonzero EM forcing')
        budgets.append(dict(cycle=cycle, time=time_value, energy_gain_J=energy-energy_initial,
                            expected_gain_J=expected, energy_error_J=energy_error, energy_limit_J=energy_limit,
                            deposited_power_W=deposited, outside_source=outside))
    return dict(maximum_report_power_error=power_error, budgets=budgets)


def compare_runs(reference, candidate, ranks, exact=False, start=0):
    measurements = []
    for cycle in range(start, 17):
        old = reference/'Checkpoints'/f'Cycle{cycle}'
        new = candidate/'Checkpoints'/f'Cycle{cycle}'
        name = f'checkpoint_cycle_{cycle}.json'
        if json.loads((old/name).read_text()) != json.loads((new/name).read_text()):
            raise AssertionError('Physical checkpoint times/layout/metadata differ')
        for rank in range(ranks):
            state_name = f'checkpoint_cycle_{cycle}.{rank:08d}.chk'
            a, count = read_state(old/state_name)
            b, other = read_state(new/state_name)
            if count != other:
                raise AssertionError('CPU/device state layouts differ')
            old_header, sources = read_em(old/f'em-rank-{rank}.chk')
            new_header, target = read_em(new/f'em-rank-{rank}.chk')
            if old_header != new_header:
                raise AssertionError('Held-source schedule/mesh/physics metadata differs')
            state_metrics = compare_values(a, b)
            source_metrics = compare_values(sources, target)
            if exact and ((old/state_name).read_bytes() != (new/state_name).read_bytes() or
                          (old/f'em-rank-{rank}.chk').read_bytes() != (new/f'em-rank-{rank}.chk').read_bytes()):
                raise AssertionError('Same-device restart is not byte-identical')
            measurements.append(dict(cycle=cycle, rank=rank, state=state_metrics, source=source_metrics))
    return measurements


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--database', required=True)
    parser.add_argument('--device', choices=['cpu', 'cuda'], default='cuda')
    parser.add_argument('--ranks', type=int, choices=[1, 2], default=2)
    parser.add_argument('--results', type=Path, required=True)
    args = parser.parse_args()
    args.source = args.source.resolve()
    args.executable = args.executable.resolve()
    output = args.results.resolve()
    output.mkdir(parents=True, exist_ok=True)
    root = output/'cases'
    root.mkdir()  # Never replace a preceding campaign's case data.
    interval = 1/1048576
    mesh = root/'parent.msh'
    write_parent(mesh)
    records = dict(status='IN_PROGRESS', requested_device=args.device, cuda_verified=False,
                   comparison_bounds=dict(absolute=ATOL, relative=RTOL), stages=[], cases=[])

    def save():
        (output/'flux-worker-device-results.json').write_text(json.dumps(records, indent=2)+'\n')

    def stage(name, action, requires=()):
        blocked = [entry for entry in requires if entry['status'] != 'PASS']
        entry = dict(name=name, status='BLOCKED' if blocked else 'IN_PROGRESS')
        records['stages'].append(entry)
        save()
        if blocked:
            entry['reason'] = 'Prerequisite failed: '+', '.join(x['name'] for x in blocked)
            save()
            return entry, None
        try:
            value = action()
            entry['status'] = 'PASS'
            save()
            return entry, value
        except Exception as error:
            entry.update(status='FAIL', error=str(error))
            save()
            return entry, None

    cases = [(False, 1)]
    if args.ranks == 2:
        cases += [(False, 2), (True, 2)]
    for curved, ranks in cases:
        name = f'{"curved" if curved else "straight"}-{ranks}'
        config = coil_configuration(mesh, args.database, interval, 20.)
        runtime = config['runTime']
        runtime.update(dt=interval/4, nsteps_max=16, print_interval=4, clock_simulation=True,
                       checkpoint={'enabled':True, 'step_interval':1})
        runtime['em_coupling'].update(execution='cpu_workers', write_device_report=True)
        if curved:
            runtime.update(order=3, mesh_file=str(args.source/'tests/fixtures/coupling/physical-root-curved.mesh'),
                           fluid_domain={'attributes':[2,3]})
            runtime['em_coupling'].update(attributes=[1,2], coil_positions=[.0125])
            runtime['conditions']['boundary_conditions'] = {key:{'type':'slip'} for key in
                                                           ('Inlet','Outlet','InnerWall','OuterWall')}
        case = dict(name=name, ranks=ranks, curved=curved)
        records['cases'].append(case)

        def launch(label, backend, restart=False):
            directory = root/(name+'-'+label)
            directory.mkdir()
            run_config = copy.deepcopy(config)
            run_config['runTime']['output_file_path'] = str(directory)
            if restart:
                saved = directory/'Checkpoints/Cycle3'
                saved.parent.mkdir(parents=True)
                shutil.copytree(root/(name+'-target')/'Checkpoints/Cycle3', saved)
                run_config['runTime']['checkpoint']['restart_cycle'] = 3
            path = root/(name+'-'+label+'.json')
            path.write_text(json.dumps(run_config, indent=2))
            started = time.monotonic()
            result = run_simulation(args.executable, path, ranks, backend, timeout=240)
            case[label+'_elapsed_seconds'] = time.monotonic()-started
            if result.returncode:
                raise RuntimeError(result.stdout)
            fluid = [json.loads((directory/f'fluid-device-rank-{rank}.json').read_text()) for rank in range(ranks)]
            workers = [json.loads((directory/f'em-worker-setup-rank-{rank}.json').read_text()) for rank in range(ranks)]
            case[label+'_placement'] = verify_devices(fluid, workers, backend)
            if not restart:
                case[label+'_physics'] = inspect_run(directory, ranks, curved, config)
            return directory

        cpu_stage, reference = stage(name+'-CPU-reference', lambda: launch('reference', 'cpu'))
        target_stage, candidate = stage(name+'-'+args.device+'-worker-run', lambda: launch('target', args.device))
        def parity():
            case['comparisons'] = compare_runs(reference, candidate, ranks)
        stage(name+'-CPU-device-comparison', parity, [cpu_stage, target_stage])
        restart_stage, resumed = stage(name+'-restart-run', lambda: launch('restart', args.device, True), [target_stage])
        def restart_comparison():
            case['restart_comparisons'] = compare_runs(candidate, resumed, ranks, exact=True, start=3)
            expected = [[row for row in trace if float(row['time']) >= interval] for trace in history(candidate, ranks)]
            if history(resumed, ranks) != expected:
                raise AssertionError('Restart recomputed held sources or changed refresh history')
        stage(name+'-exact-restart', restart_comparison, [target_stage, restart_stage])
        save()
    passed = all(entry['status'] == 'PASS' for entry in records['stages'])
    records['status'] = 'PASS' if passed else 'FAIL'
    records['cuda_verified'] = passed and args.device == 'cuda'
    save()
    print(records['status'], 'requested device:', args.device, 'CUDA verified:', records['cuda_verified'])
    for entry in records['stages']:
        print(entry['status'], entry['name'], entry.get('error', entry.get('reason', '')))
    if not passed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
