#!/usr/bin/env python3
"""Plot measured source-scatter errors and actual PX buffer sizes, not timings."""
import argparse
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True)
    parser.add_argument('--px-run', type=Path, required=True,
                        help='Working directory of px_coupling_startup_test.py')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    measurements = args.build / 'tests/em-power-source-cpu/compact-source-scatter.csv'
    with measurements.open() as stream:
        rows = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]
    if not rows:
        raise ValueError('No source-scatter measurements')
    px = json.loads((args.px_run / 'px-coupling-startup-results.json').read_text())
    if px['status'] != 'PASS':
        raise ValueError('PX verification did not pass')
    record = next(row for row in px['records'] if row['ranks'] == 1)
    paths = list(args.px_run.glob('px-coupling-startup-*/run-1/Checkpoints/Cycle1/em-rank-0.chk'))
    if len(paths) != 1:
        raise ValueError('Expected one one-rank startup source checkpoint')
    with paths[0].open('rb') as stream:
        header = json.loads(stream.readline())
    cells, overlap = record['fluid_cells'], record['overlap_cells']
    if not cells or header['rates_size'] % (3 * cells):
        raise ValueError('Unexpected held source layout')
    points = header['rates_size'] // (3 * cells)
    dense_bytes = header['rates_size'] * 8
    compact_bytes = 3 * overlap * points * 8
    dofs = sorted({int(row['dofs']) for row in rows})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    for offset, field, label, marker in [(-.08, 'rate_error', 'Held source array', 'o'),
                                         (.08, 'rhs_error', 'Fluid source RHS', 's')]:
        errors = [max(row[field] for row in rows if row['dofs'] == n) for n in dofs]
        axes[0].scatter([i + offset for i in range(len(dofs))], errors, label=label, marker=marker, s=50)
    axes[0].axhline(0, color='black', linestyle='--', label='Required: exactly zero')
    axes[0].set_xticks(range(len(dofs)), [str(n) for n in dofs])
    axes[0].set(xlabel='Fluid nodes per element', ylabel='Maximum absolute difference',
                title=f'{len(rows)} scatter cases versus dense/analytic reference')
    if all(row['rate_error'] == 0 and row['rhs_error'] == 0 for row in rows):
        axes[0].set_ylim(-1, 1)
        axes[0].text(.5, .65, 'All measured differences = 0', ha='center', transform=axes[0].transAxes)
    axes[0].legend(loc='lower center', fontsize=8)
    sizes = [dense_bytes / 1048576, compact_bytes / 1048576]
    bars = axes[1].bar(['Dense host scatter\nthen upload', 'Compact upload\nthen device scatter'], sizes,
                       color=['#888888', '#267f99'])
    for bar, value in zip(bars, sizes):
        axes[1].text(bar.get_x() + bar.get_width() / 2, value, f'{value:.3f} MiB', ha='center', va='bottom')
    axes[1].set(ylabel='Source values uploaded per refresh [MiB]', ylim=(0, max(sizes) * 1.25),
                title=f'Actual PX layout: {cells:,} fluid / {overlap:,} overlap cells')
    fig.suptitle('Compact EM source return: CPU execution of the MFEM scatter kernel\n'
                 'Payload sizes only; GPU transfer timing and speedup are not measured')
    fig.tight_layout()
    args.output.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output / 'compact-source-scatter.png', dpi=180)
    plt.close(fig)
    result = dict(scatter_cases=rows, px=dict(fluid_cells=cells, overlap_cells=overlap,
                  points_per_cell=points, dense_bytes=dense_bytes, compact_bytes=compact_bytes,
                  fraction_of_dense_payload=compact_bytes / dense_bytes),
                  device_execution='PENDING', performance_timing='NOT MEASURED')
    (args.output / 'compact-source-scatter-results.json').write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
