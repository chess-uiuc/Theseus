#!/usr/bin/env python3
"""Compare saved CPU runtime checkpoints before and after compact refresh integration.

Supply the two flux_runtime_integration_test.py working directories. Expect exact
values for the same case, partitioning, compiler and dependencies. This does not
compare different MPI partitionings or establish general bitwise reproducibility.
"""
import argparse
import csv
import json
from pathlib import Path
import struct

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def state(path):
    with path.open('rb') as stream:
        if stream.readline() != b'THESEUS_CHECKPOINT_RAW_V1\n':
            raise ValueError(f'Invalid state format: {path}')
        count = struct.unpack('=Q', stream.read(8))[0]
        values = np.frombuffer(stream.read(), dtype=np.float64)
    if values.size != count:
        raise ValueError(f'Truncated state: {path}')
    return values


def sources(path):
    with path.open('rb') as stream:
        header = json.loads(stream.readline())
        values = np.frombuffer(stream.read(), dtype=np.float64)
    if values.size != header['rates_size']:
        raise ValueError(f'Truncated EM source: {path}')
    clock = {key: header[key] for key in
             ('time', 'cycle', 'origin', 'interval', 'next_time', 'last_time', 'refresh_count')}
    return values, clock


def root(directory):
    matches = list(directory.glob('flux-runtime-*/coil-serial'))
    if len(matches) != 1:
        raise ValueError(f'Expected one saved runtime case set under {directory}')
    return matches[0].parent


def compare(reference, candidate):
    if reference.shape != candidate.shape:
        raise ValueError('Checkpoint payload shapes differ')
    error = float(np.max(np.abs(candidate - reference), initial=0))
    equal = bool(np.all(np.isfinite(candidate)) and np.array_equal(reference, candidate))
    return error, equal


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--candidate', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    old_root, new_root = root(args.reference), root(args.candidate)
    records = []
    histories_equal = True
    for case in ('coil-serial', 'coil-mpi', 'combined', 'higher-em-order'):
        old = old_root / case / 'Checkpoints'
        new = new_root / case / 'Checkpoints'
        old_states = sorted(old.glob('Cycle*/checkpoint_cycle_*.chk'))
        new_states = sorted(new.glob('Cycle*/checkpoint_cycle_*.chk'))
        if not old_states or [p.relative_to(old) for p in old_states] != [p.relative_to(new) for p in new_states]:
            raise ValueError(f'{case}: missing or different state checkpoints')
        for path in old_states:
            error, equal = compare(state(path), state(new / path.relative_to(old)))
            records.append(dict(case=case, quantity='conserved state', path=str(path.relative_to(old)),
                                maximum_absolute_difference=error, exact_match=equal))
        old_sources = sorted(old.glob('Cycle*/em-rank-*.chk'))
        new_sources = sorted(new.glob('Cycle*/em-rank-*.chk'))
        if not old_sources or [p.relative_to(old) for p in old_sources] != [p.relative_to(new) for p in new_sources]:
            raise ValueError(f'{case}: missing or different EM checkpoints')
        for path in old_sources:
            a, old_clock = sources(path)
            b, new_clock = sources(new / path.relative_to(old))
            error, equal = compare(a, b)
            records.append(dict(case=case, quantity='held heating and force', path=str(path.relative_to(old)),
                                maximum_absolute_difference=error, exact_match=equal and old_clock == new_clock))
        for path in (old_root / case).glob('em-exchange-rank-*.csv'):
            with path.open() as stream:
                old_rows = list(csv.DictReader(stream))
            with (new_root / case / path.name).open() as stream:
                new_rows = list(csv.DictReader(stream))
            histories_equal = histories_equal and old_rows == new_rows
    passed = histories_equal and all(row['exact_match'] for row in records)
    result = dict(status='PASS' if passed else 'FAIL', expectation='Exact equality for matching CPU cases and partitioning',
                  reference=str(args.reference.resolve()), candidate=str(args.candidate.resolve()),
                  histories_exact_match=histories_equal, comparisons=records)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / 'compact-runtime-results.json').write_text(json.dumps(result, indent=2) + '\n')
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    cases = ['coil-serial', 'coil-mpi', 'combined', 'higher-em-order']
    for ax, quantity in zip(axes, ['conserved state', 'held heating and force']):
        errors = [max(row['maximum_absolute_difference'] for row in records
                      if row['case'] == case and row['quantity'] == quantity) for case in cases]
        ax.scatter(range(4), errors, s=55, color='#267f99', zorder=3, label='Measured maximum difference')
        ax.axhline(0, color='black', linestyle='--', label='Expected: exactly zero')
        for i, error in enumerate(errors):
            ax.annotate(f'{error:.3g}', (i, error), xytext=(0, 9), textcoords='offset points', ha='center')
        ax.set_xticks(range(4), ['1 rank', '2 ranks', '+ fluid heat', 'EM order 8'])
        ax.set_title(quantity.capitalize())
        ax.set_ylabel('Maximum absolute difference from saved CPU baseline')
        if not any(errors):
            ax.set_ylim(-1, 1)
        ax.legend(loc='lower center', fontsize=8)
    fig.suptitle(f'Compact refresh versus saved coefficient/dense runtime: {result["status"]}\n'
                 'Four refreshes per case; each comparison uses the same MPI partitioning')
    fig.tight_layout()
    fig.savefig(args.output / 'compact-runtime-equivalence.png', dpi=180)
    plt.close(fig)
    print(result['status'], len(records), 'checkpoint payload comparisons; histories exact:', histories_equal)
    if not passed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
