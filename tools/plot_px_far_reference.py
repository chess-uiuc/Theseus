#!/usr/bin/env python3
"""Plot measured farther-reference source changes and the compared EM domains."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tests'))
from compare_px_em_study import load_mode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('directory', 'study', 'operating', 'material', 'result', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    result = json.loads(args.result.read_text())
    if 'comparisons' not in result:
        raise ValueError('No complete farther-reference measurements to plot')
    study = json.loads(args.study.read_text())
    operating = json.loads(args.operating.read_text())['runTime']['em_coupling']
    selection = study['em']['domain_study']['far_reference']
    cases = {row['id']: row for row in study['em']['domain_study']['cases']}
    args.output.mkdir(parents=True, exist_ok=True)
    fields = ('heating', 'axial_force', 'radial_force')
    colors = ('#287c9e', '#c17727', '#42804a')
    comparisons = ('candidate_to_near', 'near_to_far', 'candidate_to_far')
    radii = {role: cases[name]['extent']['radius'] for role, name in selection.items()}
    labels = [f"Candidate→near\n{radii['candidate']:g}→{radii['near_reference']:g} m",
              f"Near→far\n{radii['near_reference']:g}→{radii['far_reference']:g} m",
              f"Candidate→far\n{radii['candidate']:g}→{radii['far_reference']:g} m"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout='constrained')
    values = []
    for offset, field, color in zip((-.24, 0., .24), fields, colors):
        y = [100*result['comparisons'][name]['power'][field] for name in comparisons]
        values.extend(y)
        bars = axes[0].bar(np.arange(3)+offset, y, width=.23,
                           label=field.replace('_', ' ').capitalize(), color=color)
        for bar, value in zip(bars, y):
            axes[0].text(bar.get_x()+bar.get_width()/2, value+.025,
                         f'{value:.3f}%', ha='center', fontsize=8)
    limit = 100*result['relative_source_change_limit']
    axes[0].axhline(limit, color='black', ls='--', label=f'Required ≤ {limit:g}%')
    axes[0].set_xticks(np.arange(3), labels)
    axes[0].set(ylabel='Volume-weighted spatial source change [%]',
                ylim=(0, max(limit*1.45, max(values)*1.35)),
                title='Actual sources at the same absorbed power')
    axes[0].legend(fontsize=8, loc='upper left')
    for role, color, label in [('far_reference', '#b24736', 'Far reference'),
                               ('near_reference', '#777777', 'Near reference'),
                               ('candidate', '#287c9e', 'Candidate')]:
        extent = cases[selection[role]]['extent']
        axes[1].add_patch(Rectangle((extent['left'], 0),
                                    extent['downstream']-extent['left'], extent['radius'],
                                    fill=False, edgecolor=color, linewidth=1.5,
                                    label=f"{label}: r≤{extent['radius']:g} m"))
    material = json.loads(args.material.read_text())
    group = material['groups'][study['em']['material_group']]
    axes[1].add_patch(Rectangle((group['axis_z'][0], group['axis_r'][0]),
                                group['axis_z'][-1]-group['axis_z'][0],
                                group['axis_r'][-1]-group['axis_r'][0],
                                facecolor='#7cb37c', edgecolor='#42804a', alpha=.4,
                                label='Frozen conductivity/source window'))
    axes[1].scatter(operating['coil_positions'],
                     [operating['coil_radius']]*len(operating['coil_positions']),
                     s=20, color='#c17727', label='Coils')
    far = cases[selection['far_reference']]['extent']
    axes[1].set(xlim=(far['left']-.05, far['downstream']+.05),
                ylim=(-.02, far['radius']+.1), xlabel='z [m]', ylabel='r [m]',
                title='Artificial EM boundaries; physical geometry unchanged')
    axes[1].set_aspect('equal', adjustable='box')
    axes[1].legend(fontsize=8, loc='upper right')
    fig.suptitle(f"Farther EM reference at {result['target_power_W']/1000:g} kW: {result['status']}")
    fig.text(.5, -.08, 'Candidate→far and near→far must both satisfy the unchanged source-change goal.\nFinite-box differences for this frozen LTE state/source window are not pointwise or infinite-domain error bounds.',
             ha='center', fontsize=9)
    fig.savefig(args.output/'px-far-reference.png', dpi=170, bbox_inches='tight')
    plt.close(fig)

    import pyvista as pv
    grid = pv.read(material['source']['path'])[0][study['zone']]['Internal']
    nx, ny, _ = grid.dimensions
    points = np.asarray(grid.points).reshape(ny, nx, 3)
    edges = points[0, :, 0]+study['axial_shift_m']
    centers = (edges[1:]+edges[:-1])/2
    fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True, layout='constrained')
    for role, style, color in [('candidate', '-', '#287c9e'),
                               ('near_reference', '--', '#777777'),
                               ('far_reference', ':', '#b24736')]:
        samples = load_mode(args.directory/selection[role]/'solution', 'power')
        axial_cell = samples[:, 0].astype(int) % (nx-1)
        for ax, column in zip(axes, (11, 12, 13)):
            integral = np.bincount(axial_cell, weights=samples[:, 4]*samples[:, column],
                                    minlength=nx-1)/np.diff(edges)
            ax.plot(centers, integral, style, color=color,
                    label=f"{role.replace('_', ' ')} r={radii[role]:g} m")
    for ax, label in zip(axes, ('Heating [W/m]', 'Axial force [N/m]', 'Radial force [N/m]')):
        ax.set_ylabel(label)
        ax.grid(alpha=.2)
    axes[0].legend(fontsize=9)
    axes[-1].set_xlabel('z [m]')
    fig.suptitle('Actual axial source profiles at fixed absorbed power')
    fig.text(.5, -.025, 'Profiles integrate full native axial source cells. Near-overlap does not replace the spatial L2 comparison.',
             ha='center', fontsize=9)
    fig.savefig(args.output/'px-far-reference-profiles.png', dpi=170, bbox_inches='tight')


if __name__ == '__main__':
    main()
