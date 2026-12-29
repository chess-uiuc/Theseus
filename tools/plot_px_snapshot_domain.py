#!/usr/bin/env python3
"""Plot measured boundary/source sensitivity and actual graded EM domains."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tests'))
from compare_px_em_study import load_mode
from px_em_exterior import read_mesh
from compare_px_snapshot_domain import source_difference, stability


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--study', type=Path, required=True)
    parser.add_argument('--material', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--partial', action='store_true', help='Plot only converged cases; mark missing results explicitly')
    args = parser.parse_args()
    study = json.loads(args.study.read_text())
    domain = study['em']['domain_study']
    args.output.mkdir(parents=True, exist_ok=True)
    if args.partial:
        comparisons = {}
        for contrast in domain['comparisons']:
            paths = [args.directory/name/'solution' for name in contrast['base']+contrast['expanded']]
            a0, a1, b0, b1 = paths
            exists = lambda path: (path/'summary.json').is_file()
            comparisons[contrast['name']] = dict(
                coarse=source_difference(a0,b0,study['em']) if exists(a0) and exists(b0) else None,
                fine=source_difference(a1,b1,study['em']) if exists(a1) and exists(b1) else None,
                resolution_stability=stability(paths,study['em']) if all(exists(p) for p in paths) else None)
        result = dict(status='INCOMPLETE', comparisons=comparisons,
                      note='Partial converged data only. The official comparison test was blocked; absent results are not zero and do not pass.')
        (args.output/'domain-partial-comparison.json').write_text(json.dumps(result,indent=2)+'\n')
    else:
        result = json.loads((args.directory/'domain-comparison.json').read_text())
    names = list(result['comparisons'])
    x = np.arange(len(names))
    figure, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout='constrained')
    for ax, kind, title in zip(axes, ('fine', 'resolution_stability'),
                               ('Effect of moving boundaries: refined interior',
                                'Change in that boundary effect between resolutions')):
        for offset, field in zip((-.24, 0., .24), ('heating', 'axial_force', 'radial_force')):
            values = [100*result['comparisons'][name][kind]['power'][field]
                      if result['comparisons'][name][kind] is not None else float('nan') for name in names]
            ax.bar(x+offset, values, width=.23, label=field.replace('_',' '))
        limit = 100*study['em']['relative_change']
        ax.axhline(limit, color='black', linestyle='--', label=f'Required ≤ {limit:g}%')
        for index,name in enumerate(names):
            if result['comparisons'][name][kind] is None:
                ax.text(index,.1,'No converged\nrefined result',ha='center',fontsize=8)
        ax.set_xlim(-.6,len(names)-.4)
        ax.set_xticks(x, names)
        ax.set(ylabel='Physical-volume L2 source change [%]', title=title)
        ax.legend(fontsize=8,loc='upper right')
    figure.suptitle(f'Frozen PX state at80 kW: boundary sensitivity {result["status"]}')
    figure.savefig(args.output/'px-snapshot-domain-sensitivity.png', dpi=170)
    plt.close(figure)

    figure, ax = plt.subplots(figsize=(10, 5), layout='constrained')
    original = read_mesh(args.directory/domain['comparisons'][0]['base'][0]/'mesh.mesh')
    p = np.asarray(original['vertices'])
    segments = [p[e['vertices']+[e['vertices'][0]]] for e in original['elements']]
    ax.add_collection(LineCollection(segments, colors='#888888', linewidths=.1, alpha=.35))
    for color_index,contrast in enumerate(domain['comparisons']):
        name = contrast['expanded'][0]
        mesh = read_mesh(args.directory/name/'mesh.mesh')
        points = np.asarray(mesh['vertices'])
        boundary = np.asarray([b['vertices'] for b in mesh['boundary']])
        ax.add_collection(LineCollection(points[boundary], linewidths=1.2, colors=f'C{color_index}', label=contrast['name']))
    ax.autoscale()
    ax.set_aspect('equal')
    ax.set(xlabel='Axial position z [m]', ylabel='Radius r [m]', title='Actual EM boundaries; original interior cells retained')
    ax.legend(fontsize=8)
    figure.savefig(args.output/'px-snapshot-domain-layout.png', dpi=170)
    plt.close(figure)

    import pyvista as pv
    material = json.loads(args.material.read_text())
    grid = pv.read(material['source']['path'])[0][study['zone']]['Internal']
    nx, ny, _ = grid.dimensions
    points = np.asarray(grid.points).reshape(ny, nx, 3)
    axial = points[0, :, 0]+study['axial_shift_m']
    centers = (axial[:-1]+axial[1:])/2
    radial = points[:, 0, 1]
    map_contrasts = [c for c in domain['comparisons'] if result['comparisons'][c['name']]['fine'] is not None]
    if not map_contrasts:
        raise ValueError('No converged refined source data available for spatial difference maps')
    figure, map_axes = plt.subplots(3, len(map_contrasts),
                                    figsize=(max(7,4*len(map_contrasts)),8), layout='constrained', squeeze=False)
    components = [(11, 'Heating'), (12, 'Axial force'), (13, 'Radial force')]
    for row, (component, label) in enumerate(components):
        maps = []
        for contrast in map_contrasts:
            if result['comparisons'][contrast['name']]['fine'] is None:
                maps.append(None)
                continue
            base = load_mode(args.directory/contrast['base'][1]/'solution', 'power')
            expanded = load_mode(args.directory/contrast['expanded'][1]/'solution', 'power')
            ids = base[:, 0].astype(int)
            weights = np.bincount(ids, weights=base[:, 4], minlength=(nx-1)*(ny-1))
            baseline = np.bincount(ids, weights=base[:, 4]*base[:, component], minlength=len(weights))/weights
            delta = np.bincount(ids, weights=base[:, 4]*(expanded[:, component]-base[:, component]),
                                minlength=len(weights))/weights
            peak = np.max(np.abs(baseline))
            if peak == 0 and np.any(delta != 0):
                raise ValueError('Cannot normalize a nonzero source change by a zero baseline peak')
            maps.append((100*delta/peak if peak > 0 else np.zeros_like(delta)).reshape(ny-1, nx-1))
        color_limit = max((float(np.max(np.abs(values))) for values in maps if values is not None),default=0.)
        color_limit = color_limit if color_limit > 0 else 1.
        artist = None
        for column, (contrast, values) in enumerate(zip(map_contrasts, maps)):
            ax = map_axes[row, column]
            if values is None:
                ax.text(.5,.5,'No converged refined result',ha='center',transform=ax.transAxes,fontsize=8)
                ax.set_title(f'{contrast["name"]}: {label}')
                ax.set_axis_off()
                continue
            artist = ax.pcolormesh(axial, radial, values, shading='flat', cmap='RdBu_r',
                                   vmin=-color_limit, vmax=color_limit)
            ax.set(xlabel='z [m]', ylabel='r [m]', title=f'{contrast["name"]}: {label}')
        if artist is not None:
            figure.colorbar(artist, ax=list(map_axes[row, :]), label='% of baseline peak')
    figure.suptitle(f'Actual80 kW source differences\nExpanded minus legacy, refined interior; {result["status"]}')
    figure.savefig(args.output/'px-snapshot-domain-source-differences.png', dpi=170)
    plt.close(figure)

    figure, axes = plt.subplots(3, 1, figsize=(11, 9), layout='constrained')
    cases = list(dict.fromkeys([c['base'][1] for c in domain['comparisons']]+[c['expanded'][1] for c in domain['comparisons']]))
    for name in cases:
        if not (args.directory/name/'solution/summary.json').is_file():
            continue
        samples = load_mode(args.directory/name/'solution', 'power')
        ids = samples[:, 0].astype(int)
        for ax, component, label in zip(axes, (11, 12, 13), ('Heating [W/m]', 'Axial force [N/m]', 'Radial force [N/m]')):
            integrated = np.bincount(ids, weights=samples[:, 4]*samples[:, component], minlength=(nx-1)*(ny-1))
            profile = integrated.reshape(ny-1, nx-1).sum(axis=0)/np.diff(axial)
            ax.plot(centers, profile, label=name)
            ax.set(xlabel='Axial position z [m]', ylabel=label)
            ax.legend(fontsize=8,loc='upper right')
    figure.suptitle(f'Available converged80 kW source profiles, refined interior; study {result["status"]}')
    figure.savefig(args.output/'px-snapshot-domain-sources.png', dpi=170)
    plt.close(figure)


if __name__ == '__main__':
    main()
