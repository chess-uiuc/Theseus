#!/usr/bin/env python3
"""Plot actual normal-launcher CPU-worker equality, power and handoff payloads."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.results.read_text())
    if data['status'] != 'PASS':
        raise ValueError('Runtime verification is incomplete or failed')
    cases = ['straight-1', 'straight-2', 'curved-2', 'px-startup']
    labels = ['Straight\n1 fluid rank', 'Straight\n2 fluid ranks', 'Curved\n2 fluid ranks', 'PX startup\n1 fluid rank']
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.7))
    for offset, key, label, marker in [(-.07, 'state_error', 'Conserved state', 'o'),
                                       (.07, 'source_error', 'Held heating/force', 's')]:
        values = [max(row[key] for row in data['comparisons'] if row['case'].removesuffix('-restart') == case)
                  for case in cases]
        axes[0].scatter([i + offset for i in range(4)], values, marker=marker, s=50, label=label)
    axes[0].axhline(0, color='black', linestyle='--', label='Required: exactly zero')
    axes[0].set_xticks(range(4), labels)
    axes[0].set(ylabel='Maximum absolute difference', title='Worker mode versus in-process CPU / restart')
    if all(row['state_error'] == 0 and row['source_error'] == 0 for row in data['comparisons']):
        axes[0].set_ylim(-1, 1)
        axes[0].text(.5, .65, 'All measured differences = 0', ha='center', transform=axes[0].transAxes)
    axes[0].legend(loc='lower center', fontsize=8)
    errors = [max(row['power_error'] for row in data['refreshes'] if row['case'] == case) for case in cases]
    axes[1].scatter(range(4), errors, s=55, color='#267f99', label='Measured maximum error')
    axes[1].axhline(1e-10, color='black', linestyle='--', label='Required ≤ 1e−10')
    axes[1].set_xticks(range(4), labels)
    axes[1].set_yscale('symlog', linthresh=1e-16)
    axes[1].set_ylim(0, 3e-10)
    axes[1].set(ylabel='Relative prescribed-power error', title='20 W verification cases; 80 kW PX startup')
    axes[1].legend(fontsize=8)
    fig.suptitle(f'Normal Theseus CPU-worker runtime: {len(data["comparisons"])} checkpoint comparisons\n'
                 'Each comparison uses the same fluid partitioning; GPU execution is not measured here')
    fig.tight_layout()
    args.output.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output / 'worker-runtime-verification.png', dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    setups = [[row for row in data['setups'] if row['case'] == case] for case in cases]
    static = [sum(row['handoff_bytes'] for row in group)/1048576 for group in setups]
    material = [sum(row['conductivity_samples']*8 for row in group)/1048576 for group in setups]
    source = [sum(row['source_cells']*3*(row['fluid_order']+1)**2*8 for row in group)/1048576 for group in setups]
    axes[0].bar(range(4), static, color='#888888')
    axes[0].set_xticks(range(4), labels)
    axes[0].set(ylabel='Mesh/configuration input [MiB]', title='Sent once at setup, summed across ranks')
    for i, value in enumerate(static):
        axes[0].text(i, value, f'{value:.3f}', ha='center', va='bottom')
    axes[0].set_ylim(0, max(static)*1.2)
    axes[1].bar(range(4), material, label='Conductivity to CPU', color='#d58725')
    axes[1].bar(range(4), source, bottom=material, label='Heating/force to fluid', color='#267f99')
    axes[1].set_xticks(range(4), labels)
    axes[1].set(ylabel='Changing field payload [MiB per refresh]', title='Compact values only; no conserved state')
    axes[1].legend(fontsize=8)
    fig.suptitle('Measured worker handoff and field layouts\n'
                 'Control/return-layout metadata excluded; sizes are not transfer timings or GPU speedups')
    fig.tight_layout()
    fig.savefig(args.output / 'worker-runtime-payload.png', dpi=180)
    plt.close(fig)
    (args.output / 'worker-runtime-results.json').write_text(json.dumps(data, indent=2) + '\n')


if __name__ == '__main__':
    main()
