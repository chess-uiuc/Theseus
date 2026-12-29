#!/usr/bin/env python3
"""Plot measured PX EM study budgets, convergence changes and axial heat profiles."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.collections import LineCollection
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tests'))
from compare_px_em_study import load_mode


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,required=True)
    parser.add_argument('--study',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    study=json.loads(args.study.read_text())
    ids=[case['id'] for case in study['cases']]
    summaries={}
    for name in ids:
        path=args.directory/name/'solution/summary.json'
        if path.is_file():
            summaries[name]=json.loads(path.read_text())
    figure,axes=plt.subplots(2,1,figsize=(12,7),layout='constrained')
    x=np.arange(len(ids))
    for i,name in enumerate(ids):
        if name in summaries:
            summary=summaries[name]
            axes[0].bar(i,summary['modes']['current']['power_W']/1000,color='#527c9d')
            axes[1].bar(i,abs(summary['modes']['power']['coil_current_A']),color='#cf8237')
        else:
            for ax in axes:
                ax.text(i,.02,'No result',ha='center',rotation=90,transform=ax.get_xaxis_transform(),fontsize=8)
    axes[0].set(ylabel='Deposited power [kW]',title=f'Actual deposited power at fixed current {study["fixed_current_A"]:g} A')
    axes[1].set(ylabel='|Coil current| [A]',title='Actual current required by the fixed-power solves')
    for ax in axes:
        ax.set_xticks(x,ids,rotation=25,ha='right')
    figure.savefig(args.output/'px-em-study-budgets.png',dpi=170)
    plt.close(figure)
    comparison=args.directory/'comparison.json'
    if comparison.is_file():
        result=json.loads(comparison.read_text())
        names=list(study['sequences'])
        figure,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained')
        limit=100*study['acceptance']['relative_change']
        for ax,mode,last in zip(axes,['current','power'],['power','current']):
            fields=['E','B','heating','force',last]
            matrix=np.asarray([[100*result['sequences'][name]['pairs'][-1]['metrics'][mode][field]
                                for name in names] for field in fields])
            norm=TwoSlopeNorm(vmin=0,vcenter=limit,vmax=max(limit*1.01,np.max(matrix)))
            artist=ax.imshow(matrix,cmap='RdYlGn_r',norm=norm,aspect='auto')
            for row in range(len(fields)):
                for column in range(len(names)):
                    ax.text(column,row,f'{matrix[row,column]:.3g}%',ha='center',va='center',fontsize=9)
            ax.set_xticks(np.arange(len(names)),names,rotation=20,ha='right')
            ax.set_yticks(np.arange(len(fields)),fields)
            ax.set_title(f'Fixed {mode}: final adjacent-pair changes')
            figure.colorbar(artist,ax=ax,label=f'Change [%]; required ≤ {limit:g}%')
        figure.suptitle(f'PX EM convergence: {result["status"]} — only final pairs determine this check')
        figure.savefig(args.output/'px-em-study-convergence.png',dpi=170)
        plt.close(figure)
    # Show every radial step, including earlier failures, against the same goal.
    if comparison.is_file() and 'radius' in result['sequences']:
        pairs = result['sequences']['radius']['pairs']
        figure, axes = plt.subplots(1, 2, figsize=(13, 5), layout='constrained')
        for ax, mode in zip(axes, ('current', 'power')):
            for field in pairs[0]['metrics'][mode]:
                changes = [100 * pair['metrics'][mode][field] for pair in pairs]
                ax.plot(range(len(pairs)), changes, 'o-', label=field)
            labels = []
            case_settings = {case['id']: case for case in study['cases']}
            for pair in pairs:
                before = case_settings[pair['earlier']]['radius']
                after = case_settings[pair['later']]['radius']
                labels.append(f'{before:g} → {after:g}')
            ax.axhline(limit, color='black', linestyle='--', label=f'Required ≤ {limit:g}%')
            ax.set_xticks(range(len(pairs)), labels)
            ax.set(xlabel='Requested radius comparison [m]', ylabel='Relative change [%]',
                   title=f'Fixed {mode}: every measured radial comparison')
            ax.legend(fontsize=8)
            ax.grid(alpha=.2)
        figure.suptitle('Radial convergence: earlier failures remain visible; final pair is the acceptance check')
        figure.savefig(args.output / 'px-em-study-radius.png', dpi=170)
        plt.close(figure)

    radial_cases = study['sequences'].get('radius', [])
    if radial_cases:
        figure, axes = plt.subplots(1, len(radial_cases),
                                   figsize=(3.5 * len(radial_cases), 5), layout='constrained',
                                   squeeze=False)
        for ax, name in zip(axes.flat, radial_cases):
            directory = args.directory / name
            geometry_path = directory / 'fluid-geometry.json'
            exterior_path = directory / 'exterior.json'
            if not geometry_path.is_file() or not exterior_path.is_file():
                ax.set_title(f'{name}: no geometry')
                continue
            geometry = json.loads(geometry_path.read_text())
            exterior = json.loads(exterior_path.read_text())
            vertices = np.asarray(exterior['vertices'])
            fluid_edges = [edge['vertices'] for edge in geometry['boundary']]
            ax.add_collection(LineCollection(vertices[np.asarray(fluid_edges)],
                                            colors='#777777', linewidths=.7, label='Original fluid boundary'))
            ax.add_collection(LineCollection(vertices[np.asarray(exterior['outer_edges'])],
                                            colors='#157eab', linewidths=1.5, label='EM exterior boundary'))
            ax.autoscale()
            ax.set_aspect('equal')
            ax.set(xlabel='Axial position z [m]', ylabel='Radius r [m]', title=name)
        axes.flat[0].legend(fontsize=7, loc='upper right')
        figure.suptitle('Actual radial study domains: fluid geometry stays fixed')
        figure.savefig(args.output / 'px-em-study-domains.png', dpi=170)
        plt.close(figure)

    interval=study['profile']['active_axial_interval_m']
    bins=np.linspace(interval[0],interval[1],41)
    centers=(bins[:-1]+bins[1:])/2
    for mode in ('current','power'):
        figure,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
        for ax,(sequence,names) in zip(axes.flat,study['sequences'].items()):
            for name in names:
                if name not in summaries:
                    continue
                values=load_mode(args.directory/name/'solution',mode)
                profile=np.histogram(values[:,2],bins=bins,weights=values[:,4]*values[:,11])[0]/np.diff(bins)
                ax.plot(centers,profile,label=name,linewidth=1.5)
            ax.set(xlabel='Axial position [m]',ylabel='Deposited power per axial length [W/m]',title=sequence)
            ax.legend(fontsize=8)
        figure.suptitle(f'Fixed {mode}: measured axial heating profiles in the same conducting cells')
        figure.savefig(args.output/f'px-em-study-{mode}-profiles.png',dpi=170)
        plt.close(figure)
    print(f'Plotted {len(summaries)}/{len(ids)} completed cases in {args.output}')


if __name__=='__main__':
    main()
