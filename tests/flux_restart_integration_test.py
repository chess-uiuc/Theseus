#!/usr/bin/env python3
"""Restart the actual LTE/Flux/DG simulation without changing its trajectory."""
import argparse
import copy
import csv
import json
import math
import shutil
import struct
from pathlib import Path

from integration_support import run_simulation, work_directory
from fluid_domain_integration_test import write_parent, read_state
from flux_runtime_integration_test import coil_configuration


def read_em(path):
    with path.open('rb') as stream:
        header = json.loads(stream.readline())
        payload = stream.read()
    size = header['rates_size']
    if len(payload) != size * 8:
        raise AssertionError('Unexpected EM checkpoint payload length')
    return header, list(struct.unpack(f'{size}d', payload))


def rewrite_em(path, change_header=None, change_rates=None):
    header, rates = read_em(path)
    if change_header:
        change_header(header)
    if change_rates:
        change_rates(rates)
    path.write_bytes((json.dumps(header) + '\n').encode() + struct.pack(f'{len(rates)}d', *rates))


def history(output, ranks):
    traces = []
    for rank in range(ranks):
        rows = []
        for path in output.glob(f'em-exchange-*rank-{rank}.csv'):
            with path.open() as stream:
                rows.extend(csv.DictReader(stream))
        traces.append(sorted(rows, key=lambda row: float(row['time'])))
    return traces


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--database', required=True)
    parser.add_argument('--device', default='cpu')
    args = parser.parse_args()
    interval = 1 / 1048576
    final_cycle = 16
    power = 20.
    records = []
    rejections = []
    with work_directory(prefix='flux-restart-') as tmp:
        root = Path(tmp)
        mesh = root / 'parent.msh'
        write_parent(mesh)
        base = coil_configuration(mesh, args.database, interval, power)
        base['runTime'].update(dt=interval / 4, nsteps_max=final_cycle)
        base['runTime']['checkpoint'] = {'enabled': True, 'step_interval': 1}

        def launch(config, output, ranks, name, success=True, message=None):
            config['runTime']['output_file_path'] = str(output)
            output.mkdir(exist_ok=True)
            path = root / (name + '.json')
            path.write_text(json.dumps(config, indent=2))
            result = run_simulation(args.executable, path, ranks, args.device, timeout=180)
            if success and result.returncode:
                raise RuntimeError(result.stdout)
            if not success:
                if result.returncode == 0 or message not in result.stdout:
                    raise AssertionError(f'{name}: expected rejection containing {message!r}\n{result.stdout}')
                if any(int(p.name[5:]) > 3 for p in (output / 'Checkpoints').glob('Cycle*')):
                    raise AssertionError(f'{name}: invalid restart advanced the fluid')
                rejections.append({'case': name, 'expected_message': message, 'rejected': True})

        def compare(reference, resumed, ranks, start, case):
            # Compare each rank with its uninterrupted counterpart, not different
            # MPI decompositions with one another. No numerical tolerance here.
            for cycle in range(start, final_cycle + 1):
                expected_dir = reference / 'Checkpoints' / f'Cycle{cycle}'
                actual_dir = resumed / 'Checkpoints' / f'Cycle{cycle}'
                expected_metadata = json.loads((expected_dir / f'checkpoint_cycle_{cycle}.json').read_text())
                actual_metadata = json.loads((actual_dir / f'checkpoint_cycle_{cycle}.json').read_text())
                if expected_metadata != actual_metadata:
                    raise AssertionError(f'{case}: checkpoint metadata differs at cycle {cycle}')
                state_difference = source_difference = energy = 0.
                for rank in range(ranks):
                    filename = f'checkpoint_cycle_{cycle}.{rank:08d}.chk'
                    if (expected_dir / filename).read_bytes() != (actual_dir / filename).read_bytes():
                        raise AssertionError(f'{case}: conservative state differs at cycle {cycle}, rank {rank}')
                    expected, count = read_state(expected_dir / filename)
                    actual, _ = read_state(actual_dir / filename)
                    state_difference = max(state_difference, max((abs(a-b) for a,b in zip(expected, actual)), default=0.))
                    em_name = f'em-rank-{rank}.chk'
                    if (expected_dir / em_name).read_bytes() != (actual_dir / em_name).read_bytes():
                        raise AssertionError(f'{case}: held EM rates/clock differ at cycle {cycle}, rank {rank}')
                    header, rates = read_em(actual_dir / em_name)
                    _, expected_rates = read_em(expected_dir / em_name)
                    source_difference = max(source_difference, max((abs(a-b) for a,b in zip(expected_rates, rates)), default=0.))
                    if not all(math.isfinite(value) for values in (actual, rates) for value in values):
                        raise AssertionError('Nonfinite state or held source')
                    for node in range(count):
                        j, i = divmod(node, 3)
                        w = (1/6, 2/3, 1/6)
                        weight = .025 * .0025 * 2 * math.pi * (.01 + .0025 * j / 2) * w[i] * w[j]
                        energy += weight * actual[3 * count + node]
                records.append(dict(case=case, ranks=ranks, restart_cycle=start, cycle=cycle,
                                    time=actual_metadata['time'], maximum_state_difference=state_difference,
                                    maximum_source_difference=source_difference, energy_J=energy,
                                    refresh_count=header['refresh_count'], next_refresh=header['next_time']))

        for ranks in (1, 2):
            reference = root / f'continuous-{ranks}'
            launch(copy.deepcopy(base), reference, ranks, f'continuous-{ranks}')
            expected_history = history(reference, ranks)
            for trace in expected_history:
                if [float(row['time']) for row in trace] != [k * interval for k in range(4)]:
                    raise AssertionError('Uninterrupted EM refresh schedule differs from expected events')
            for split, label in ((0, 'initial'), (3, 'between'), (4, 'event')):
                case = f'{label}-{ranks}'
                resumed = root / case
                stopped = copy.deepcopy(base)
                if split:
                    stopped['runTime']['nsteps_max'] = split
                else:
                    stopped['runTime']['final_time'] = 0.
                launch(stopped, resumed, ranks, case + '-stop')
                saved = resumed / 'Checkpoints' / f'Cycle{split}'
                saved_bytes = {p.name: p.read_bytes() for p in saved.iterdir()}
                restart = copy.deepcopy(base)
                restart['runTime']['checkpoint']['restart_cycle'] = split
                launch(restart, resumed, ranks, case + '-restart')
                if saved_bytes != {p.name: p.read_bytes() for p in saved.iterdir()}:
                    raise AssertionError('Loading a checkpoint changed the saved checkpoint')
                compare(reference, resumed, ranks, split, case)
                if history(resumed, ranks) != expected_history:
                    raise AssertionError(f'{case}: restart changed, duplicated or skipped an EM refresh')

            # A second restart after a prior restart must retain the original
            # EM clock origin rather than starting a new periodic schedule.
            if ranks == 2:
                again = root / 'second-restart'
                source = root / 'between-2' / 'Checkpoints' / 'Cycle7'
                shutil.copytree(source, again / 'Checkpoints' / 'Cycle7')
                restart = copy.deepcopy(base)
                restart['runTime']['checkpoint']['restart_cycle'] = 7
                launch(restart, again, ranks, 'second-restart')
                compare(reference, again, ranks, 7, 'second-restart')
                expected = [[row for row in trace if float(row['time']) >= 7 * interval / 4]
                            for trace in expected_history]
                if history(again, ranks) != expected:
                    raise AssertionError('Second restart shifted the refresh schedule')

        valid = root / 'continuous-2' / 'Checkpoints' / 'Cycle3'
        for failure in ('missing', 'truncated', 'nonfinite', 'clock', 'rank-clock',
                        'changed-em', 'changed-mesh', 'disabled', 'missing-marker'):
            output = root / ('reject-' + failure)
            saved = output / 'Checkpoints' / 'Cycle3'
            shutil.copytree(valid, saved)
            restart = copy.deepcopy(base)
            restart['runTime']['checkpoint']['restart_cycle'] = 3
            sidecar = saved / 'em-rank-0.chk'
            message = 'Cannot restore EM checkpoint'
            if failure == 'missing':
                sidecar.unlink()
            elif failure == 'truncated':
                sidecar.write_bytes(sidecar.read_bytes()[:-1])
            elif failure == 'nonfinite':
                # Find the fluid owner; the other rank has a zero-length packet.
                sidecar = next(p for p in saved.glob('em-rank-*.chk') if read_em(p)[0]['rates_size'])
                rewrite_em(sidecar, change_rates=lambda rates: rates.__setitem__(0, float('nan')))
                message = 'Invalid EM checkpoint power/force rates'
            elif failure == 'clock':
                for sidecar in saved.glob('em-rank-*.chk'):
                    rewrite_em(sidecar, change_header=lambda h: h.update(next_time=2 * interval))
                message = 'Invalid or inconsistent EM checkpoint clock'
            elif failure == 'rank-clock':
                rewrite_em(sidecar, change_header=lambda h: h.update(origin=-interval, last_time=0.,
                                                                     refresh_count=2))
                message = 'Invalid or inconsistent EM checkpoint clock'
            elif failure == 'changed-em':
                restart['runTime']['em_coupling']['absorbed_power'] = 21.
            elif failure == 'changed-mesh':
                altered = root / 'changed-parent.msh'
                # Uniform radial translation retains topology, attributes and counts.
                text = mesh.read_text().replace('0.01 ', '0.0101 ')
                if text == mesh.read_text():
                    raise AssertionError('Changed-mesh fixture did not alter the mesh')
                altered.write_text(text)
                restart['runTime']['mesh_file'] = str(altered)
            elif failure == 'disabled':
                del restart['runTime']['em_coupling']
                message = 'must both enable EM coupling or both disable it'
            elif failure == 'missing-marker':
                metadata_path = saved / 'checkpoint_cycle_3.json'
                metadata = json.loads(metadata_path.read_text())
                del metadata['em_coupling']
                metadata_path.write_text(json.dumps(metadata))
                message = 'must both enable EM coupling or both disable it'
            launch(restart, output, 2, 'reject-' + failure, success=False, message=message)

        # Independent source-integral expectation, separate from restart equality.
        for record in records:
            rank_count = record['ranks']
            initial = root / f'continuous-{rank_count}' / 'Checkpoints' / 'Cycle0'
            initial_energy = 0.
            for rank in range(rank_count):
                data, count = read_state(initial / f'checkpoint_cycle_0.{rank:08d}.chk')
                for node in range(count):
                    j, i = divmod(node, 3)
                    w = (1/6, 2/3, 1/6)
                    weight = .025 * .0025 * 2 * math.pi * (.01 + .0025 * j / 2) * w[i] * w[j]
                    initial_energy += weight * data[3 * count + node]
            gain = record['energy_J'] - initial_energy
            expected_gain = power * record['time']
            error = abs(gain - expected_gain) / expected_gain if expected_gain else 0.
            record.update(energy_gain_J=gain, expected_gain_J=expected_gain, relative_energy_error=error)
            if error > 1e-8:
                raise AssertionError(f'Closed receiver energy gain error {error} exceeds 1e-8')
        with Path('flux-restart-results.csv').open('w') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)
        Path('flux-restart-rejections.json').write_text(json.dumps(rejections, indent=2))
    print('PASS byte-identical fluid and EM checkpoints, unchanged refresh histories, source energy budget and invalid-restart rejection')


if __name__ == '__main__':
    main()
