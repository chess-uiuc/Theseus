#!/usr/bin/env python3
"""Plot measured CPU/device differences and physical energy budgets, including partial runs."""
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(sys.argv[1])
record = json.loads((root/'flux-worker-device-results.json').read_text())
fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
for case in record['cases']:
    comparisons = case.get('comparisons', [])
    if comparisons:
        cycles = sorted({row['cycle'] for row in comparisons})
        for field in ('state', 'source'):
            values = [max(row[field]['maximum_fraction'] for row in comparisons
                          if row['cycle'] == cycle) for cycle in cycles]
            axes[0].plot(cycles, values, marker='.', label=case['name']+' '+field)
    budgets = case.get('target_physics', {}).get('budgets', [])
    selected = [row for row in budgets if row['energy_limit_J'] > 0]
    if selected:
        axes[1].plot([row['cycle'] for row in selected],
                     [row['energy_error_J']/row['energy_limit_J'] for row in selected],
                     marker='.', label=case['name'])
for axis in axes:
    axis.axhline(1, color='red', linestyle='--', label='Acceptance limit')
    axis.set_xlabel('Timestep')
    axis.set_ylim(bottom=0)
    axis.grid(alpha=.25)
    axis.legend(fontsize=8)
axes[0].set_title('Conserved state and held sources: CPU vs requested device')
axes[0].set_ylabel('Error / (1e-10 + 1e-10 × |CPU value|)')
axes[1].set_title('Independent energy gain vs deposited power × elapsed time')
axes[1].set_ylabel('Energy error / existing geometry-specific limit')
fig.suptitle(f"Requested device: {record['requested_device']} | {record['status']} | CUDA verified: {record['cuda_verified']}")
fig.tight_layout()
fig.savefig(root/'worker-device-results.png', dpi=170)
lines = [f"Device: {record['requested_device']}", f"Status: {record['status']}",
         f"CUDA verified: {record['cuda_verified']}", '',
         'Both plots pass at or below the red line. Missing curves mean measurements are unavailable.',
         'CPU comparisons check each value, not only an integrated total.',
         'Restart checks require identical checkpoint bytes on the same device.', '']
for entry in record['stages']:
    lines.append(entry['status']+' '+entry['name']+' '+entry.get('error', entry.get('reason', '')))
(root/'RESULTS.txt').write_text('\n'.join(lines)+'\n')
