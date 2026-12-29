#!/usr/bin/env python3
"""Plot CPU-executed device-ready sampling and a nonlinear sequencing example."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    rows=[]
    for path in sorted((args.build/'tests').glob('compact-conductivity-*rank/compact-conductivity.csv')):
        with path.open() as f:
            rows.extend({k:(v if k in ('table','location') else float(v)) for k,v in r.items()} for r in csv.DictReader(f))
    if not rows:
        raise ValueError('No sampler results')
    fig,axes=plt.subplots(1,2,figsize=(12,4.5))
    for i,model in enumerate(['legacy','helmholtz']):
        values=[row['max_fraction_of_limit'] for row in rows if row['table']==model]
        axes[i].plot(np.arange(len(values)),values,marker='o',ls='none',markersize=3,color=['#27859b','#b67427'][i],label='Measured cases')
        axes[i].text(.5,.55,f'{len(values)} measured cases\nmax error fraction = {max(values):.3g}',transform=axes[i].transAxes,ha='center')
        axes[i].axhline(1,color='black',ls='--',label='Required ≤ 1')
        axes[i].set_yscale('symlog',linthresh=1e-7)
        axes[i].set(title=f'{model.capitalize()} LTE table',xlabel='Order/storage/rank-count/update case',ylabel='Maximum error / allowed pointwise error')
        axes[i].legend()
    fig.suptitle('Device-ready sampler on CPU: conserved-state-first versus host LTE\nP1/P3, corners and non-nodal points, both storage orderings; 1/2/3 ranks')
    fig.tight_layout();fig.savefig(args.output/'compact-conductivity-equivalence.png',dpi=180);plt.close(fig)
    path=args.build/'tests/compact-conductivity-1rank/sequencing.csv'
    with path.open() as f:seq=list(csv.DictReader(f))
    actual=[float(r['actual']) for r in seq]
    expected=[float(r['expected']) for r in seq]
    fig,ax=plt.subplots(figsize=(8,5))
    bars=ax.bar(['Interpolate conserved state\nthen evaluate conductivity','Evaluate endpoint conductivity\nthen interpolate'],actual,color=['#27859b','#b67427'])
    ax.scatter([0,1],expected,marker='_',s=180,c='black',label='Independent exact expectation')
    for bar,value in zip(bars,actual):
        ax.text(bar.get_x()+bar.get_width()/2,value+500,f'{value:,.0f} S/m',ha='center')
    ax.set(ylabel='Conductivity at the midpoint [S/m]',ylim=(0,60000),title='Non-nodal sampling: the two sequences differ\nSynthetic table σ=T² at 100/200/300 K; not a PX material law')
    ax.legend()
    fig.text(.5,.015,'Constant density; endpoint T=100/300 K and e=500+2T. State interpolation gives T=200 K.\nAt the current shared Q1/GLL corner nodes, both sequences coincide.',ha='center',fontsize=9)
    fig.tight_layout(rect=[0,.1,1,1]);fig.savefig(args.output/'conductivity-sequencing.png',dpi=180);plt.close(fig)
    (args.output/'measurements.json').write_text(json.dumps(dict(records=rows,sequencing=seq),indent=2)+'\n')


if __name__=='__main__':
    main()
