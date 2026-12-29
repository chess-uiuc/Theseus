#!/usr/bin/env python3
"""Actual LTE -> coil solve -> DG power delivery and refresh events."""
import argparse
import copy
import csv
import json
import math
from pathlib import Path

from integration_support import run_simulation, work_directory
from fluid_domain_integration_test import write_parent, read_state


def coil_configuration(mesh, database, interval, power):
    """Small closed LTE receiver with a real coil solve and fixed absorbed power."""
    runtime = dict(order=2, dim=2, num_equations=4, precision=17,
                   mesh_file=str(mesh), use_nc_mesh=False,
                   fluid_domain={'attributes': [1], 'cut_boundary_name': 'Wall'},
                   visualization={'enabled': False},
                   checkpoint={'enabled': True, 'time_interval': interval},
                   nancheck=True, nancheck_steps=1, clock_simulation=False,
                   variable_dt=False, dt=3 / 67108864, final_time=4 * interval,
                   print_interval=1, cfl_check_interval=1, flow_model='euler',
                   gas_model='lte', gas_mixture='air11', plato_solver='LTE_table_rhoT_(air11)', database_path=database,
                   N_rho=5, N_T=25, rho_min=.5, rho_max=1.5, T_min=5500., T_max=6500.,
                   rho_dist='uniform', T_dist='uniform', numerical_flux='LFR', ode_solver='RK4',
                   em_coupling=dict(order=3, frequency=450000., coil_radius=.017,
                                    coil_positions=[.063], absorbed_power=power,
                                    refresh_interval=interval, relative_tolerance=1e-13,
                                    absolute_tolerance=1e-13, write_history=True),
                   conditions={'initial_conditions': {'state': {'density': 1., 'temperature': 6000., 'velocity': [0., 0.]}},
                               'boundary_conditions': {'Wall': {'type': 'slip'}}})
    return {'compileTime': {'AXISYMMETRIC': True}, 'runTime': runtime}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--database', required=True)
    parser.add_argument('--device', default='cpu')
    parser.add_argument('--without-flux-executable', type=Path)
    args = parser.parse_args()
    interval = 1 / 1048576
    final_time = 4 * interval
    power = 20.
    histories = []
    with work_directory(prefix='flux-runtime-') as tmp:
        root = Path(tmp)
        mesh = root / 'parent.msh'
        write_parent(mesh)
        base = coil_configuration(mesh, args.database, interval, power)
        # L2 quadrilateral nodes are x-fast tensor GLL points (0, 1/2, 1).
        # Integrate checkpoint values independently over the known single cell.
        one_dimensional_weights = [1/6, 2/3, 1/6]
        weights = [.025 * .0025 * 2 * math.pi * (.01 + .0025 * j / 2)
                   * one_dimensional_weights[i] * one_dimensional_weights[j]
                   for j in range(3) for i in range(3)]
        volume = math.pi * (.0125 ** 2 - .01 ** 2) * .025
        if not math.isclose(sum(weights), volume, rel_tol=1e-14):
            raise AssertionError('Independent integration weights do not match analytic volume')

        for case, ranks, extra_heat, em_order in [('coil-serial', 1, 0., 3), ('coil-mpi', 2, 0., 3),
                                                 ('combined', 2, 1e6, 3), ('higher-em-order', 1, 0., 8)]:
            output = root / case
            output.mkdir()
            config = copy.deepcopy(base)
            config['runTime']['output_file_path'] = str(output)
            config['runTime']['em_coupling']['order'] = em_order
            if extra_heat:
                config['runTime']['sources'] = [{'type': 'affine', 'constant': [0., 0., 0., extra_heat]}]
            path = root / (case + '.json')
            path.write_text(json.dumps(config, indent=2))
            result = run_simulation(args.executable, path, ranks, args.device, timeout=180)
            if result.returncode:
                raise RuntimeError(result.stdout)
            traces = []
            for rank in range(ranks):
                with (output / f'em-exchange-rank-{rank}.csv').open() as stream:
                    trace = list(csv.DictReader(stream))
                if len(trace) != 4:
                    raise AssertionError(f'Expected four successful refreshes, got {trace}')
                for k, row in enumerate(trace):
                    if float(row['time']) != k * interval or int(row['refresh_count']) != k + 1:
                        raise AssertionError('EM refresh did not occur at the required event time')
                    if float(row['next_refresh']) != (k + 1) * interval:
                        raise AssertionError('EM clock scheduled the wrong next event')
                    if not math.isfinite(float(row['power_W'])) or abs(float(row['power_W']) / power - 1) > 1e-10:
                        raise AssertionError('Actual coil solve missed the absorbed-power target')
                traces.append(trace)
            active = [trace for trace in traces if int(trace[0]['conductivity_samples']) > 0]
            if len(active) != 1:
                raise AssertionError('The single fluid cell must have exactly one conductivity owner')
            for row in active[0]:
                minimum = float(row['minimum_conductivity'])
                maximum = float(row['maximum_conductivity'])
                if not (math.isfinite(minimum) and math.isfinite(maximum) and 0 < minimum <= maximum):
                    raise AssertionError('LTE conductivity is not finite/positive')
            if float(active[0][-1]['maximum_conductivity']) == float(active[0][0]['maximum_conductivity']):
                raise AssertionError('Conductivity was not reevaluated from the heated LTE state')
            energy_initial = None
            cases = sorted((output / 'Checkpoints').glob('Cycle*'), key=lambda p: int(p.name[5:]))
            for cycle in cases:
                metadata = json.loads(next(cycle.glob('*.json')).read_text())
                time = metadata['time']
                energy = mass = speed = 0.
                counts = []
                for rank in range(ranks):
                    data, count = read_state(next(cycle.glob(f'*.{rank:08d}.chk')))
                    counts.append(count)
                    if not all(math.isfinite(value) for value in data):
                        raise AssertionError('Nonfinite conservative fluid state')
                    if count not in (0, 9):
                        raise AssertionError('Unexpected single-cell state layout')
                    for n in range(count):
                        rho = data[n]
                        if not math.isfinite(rho) or rho <= 0:
                            raise AssertionError('Invalid fluid density')
                        energy += weights[n] * data[3 * count + n]
                        mass += weights[n] * rho
                        speed = max(speed, math.hypot(data[count + n], data[2 * count + n]) / rho)
                if sum(counts) != 9 or (ranks == 2 and sorted(counts) != [0, 9]):
                    raise AssertionError('Fluid ownership changed')
                if not math.isfinite(speed):
                    raise AssertionError('Nonfinite fluid velocity')
                if abs(mass / volume - 1) > 1e-10:
                    raise AssertionError('Closed fluid lost mass')
                if energy_initial is None:
                    energy_initial = energy
                gain = energy - energy_initial
                expected = (power + extra_heat * volume) * time
                error = abs(gain - expected) / expected if time else 0.
                histories.append(dict(case=case, ranks=ranks, time=time, energy_gain_J=gain,
                                      expected_energy_gain_J=expected, relative_energy_error=error,
                                      max_speed=speed))
                if time and error > 1e-8:
                    raise AssertionError(f'{ranks} ranks: energy gain {gain}, expected {expected}, error {error} > 1e-8')
            if histories[-1]['time'] != final_time:
                raise AssertionError('Fluid did not reach final time')
            if histories[-1]['max_speed'] <= 0:
                raise AssertionError('Nonuniform EM sources did not produce fluid motion')
            with Path(f'flux-runtime-{case}-exchange.csv').open('w') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(active[0][0]))
                writer.writeheader()
                writer.writerows(active[0])

        # Power conservation does not establish coil-current resolution.
        resolution = []
        for em_order, refinement in ((14, 0), (8, 1)):
            config = copy.deepcopy(base)
            config['runTime'].update(nsteps_max=1, ser_ref_levels=refinement)
            config['runTime']['em_coupling'].update(order=em_order, relative_tolerance=1e-14,
                                                   absolute_tolerance=1e-14)
            name = f'current-p{em_order}-h{refinement}'
            output = root / name
            output.mkdir()
            config['runTime']['output_file_path'] = str(output)
            path = root / (name + '.json')
            path.write_text(json.dumps(config, indent=2))
            result = run_simulation(args.executable, path, 1, args.device, timeout=180)
            if result.returncode:
                raise RuntimeError(result.stdout)
            with (output / 'em-exchange-rank-0.csv').open() as stream:
                row = next(csv.DictReader(stream))
            current = float(row['coil_current_A'])
            if not math.isfinite(current) or current == 0:
                raise AssertionError('Refined coil current is invalid')
            resolution.append(dict(em_order=em_order, refinement=refinement, coil_current_A=current))
        current_error = abs(resolution[0]['coil_current_A'] / resolution[1]['coil_current_A'] - 1)
        Path('flux-runtime-current-resolution.json').write_text(json.dumps(
            dict(cases=resolution, relative_current_difference=current_error, limit=1e-3), indent=2))
        if current_error > 1e-3:
            raise AssertionError(f'Refined coil currents disagree by {current_error}, limit 1e-3')

        for failure in ('nonconverged', 'insulating'):
            failed = copy.deepcopy(base)
            if failure == 'nonconverged':
                failed['runTime']['em_coupling'].update(maximum_iterations=1, relative_tolerance=1e-14, absolute_tolerance=0)
            else:
                failed['runTime'].update(gas_mixture='air5', plato_solver='LTE_table_rhoT_(air5)')
            output = root / failure
            output.mkdir()
            failed['runTime']['output_file_path'] = str(output)
            path = root / (failure + '.json')
            path.write_text(json.dumps(failed, indent=2))
            result = run_simulation(args.executable, path, 2, args.device, timeout=180)
            if result.returncode == 0 or 'Simulation stopped:' not in result.stdout:
                raise AssertionError(f'{failure}: invalid EM solve did not stop the simulation clearly')
            if any(int(p.name[5:]) > 0 for p in (output / 'Checkpoints').glob('Cycle*')):
                raise AssertionError('Failed initial EM refresh advanced the fluid')
        if args.without_flux_executable is not None:
            output = root / 'without-flux'
            output.mkdir()
            config = copy.deepcopy(base)
            config['runTime']['output_file_path'] = str(output)
            path = root / 'without-flux.json'
            path.write_text(json.dumps(config, indent=2))
            result = run_simulation(args.without_flux_executable, path, 1, args.device)
            if result.returncode == 0 or 'THESEUS_WITH_FLUX=ON' not in result.stdout:
                raise AssertionError('A build without Flux accepted an EM run or failed unclearly')
        with Path('flux-runtime-results.csv').open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(histories[0]))
            writer.writeheader()
            writer.writerows(histories)
    print('PASS live LTE conductivity, coil solve, energy budget, refresh events, refined current agreement and failure stops')


if __name__ == '__main__':
    main()
