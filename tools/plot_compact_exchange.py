#!/usr/bin/env python3
"""Plot measured compact-buffer sizes and CPU equivalence checks."""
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
    parser.add_argument('--reference-result',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    rows=[]
    for path in sorted((args.build/'tests').glob('*compact-exchange-*rank/compact-exchange.csv')):
        with path.open() as stream:
            rows.extend({k:float(v) for k,v in row.items()} for row in csv.DictReader(stream))
    if not rows:
        raise ValueError('No compact equivalence measurements to plot')
    reference=json.loads(args.reference_result.read_text())
    args.output.mkdir(parents=True,exist_ok=True)
    px=[row for row in rows if row['px']==1 and row['ranks']==1][0]
    fig,axes=plt.subplots(1,2,figsize=(11,4))
    for ax,title,old,new in [(axes[0],'GPU → CPU: conductivity input','fluid_state_bytes','conductivity_bytes'),
                             (axes[1],'CPU → GPU: heating and force','dense_source_bytes','compact_source_bytes')]:
        values=[px[old]/1048576,px[new]/1048576]
        bars=ax.bar(['Whole-fluid payload','Overlap-only payload'],values,color=['#888888','#2b839c'])
        for bar,value in zip(bars,values):
            ax.text(bar.get_x()+bar.get_width()/2,bar.get_height(),f'{value:.4f} MiB',ha='center',va='bottom')
        ax.set(ylabel='Double-precision payload per refresh [MiB]',title=title,ylim=(0,max(values)*1.2))
    fig.suptitle('Measured layouts: 3,966 fluid cells; 1,373 overlap cells; fluid p=3\nPayload sizes only — GPU transfers and speedup are not measured here')
    fig.tight_layout();fig.savefig(args.output/'compact-exchange-payload.png',dpi=180);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,4.5))
    axes[0].axis('off')
    table=[['Material samples',max(row['material_error'] for row in rows)],
           ['Electric field',max(row['field_error'] for row in rows)],
           ['Source rates',max(row['source_error'] for row in rows)],
           ['Fluid source RHS',max(row['rhs_error'] for row in rows)],
           ['Committed CPU rates',max(row['maximum_difference'] for row in reference['comparisons'])]]
    artist=axes[0].table(cellText=[[a,f'{b:.3g}'] for a,b in table],colLabels=['Compared quantity','Maximum absolute difference'],loc='center',cellLoc='center')
    artist.auto_set_font_size(False);artist.set_fontsize(10);artist.scale(1,1.8)
    axes[0].set_title('Compact versus dense/committed CPU results\nEach value must meet 1e−12 + 1e−8 × |reference|')
    errors=[abs(row['power_W']/(80000 if row['px'] else 20)-1) for row in rows]
    axes[1].bar(np.arange(len(errors)),errors,color='#2b839c')
    axes[1].axhline(1e-10,color='black',ls='--',label='Required ≤ 1e−10')
    axes[1].set(yscale='symlog',xlabel='Straight/curved/PX case and refresh',ylabel='Relative deposited-power error',title='Projected sources must deliver the requested power')
    axes[1].set_yscale('symlog',linthresh=1e-16);axes[1].legend()
    fig.suptitle(f'CPU compact-buffer equivalence: {reference["status"]}; one/two/three ranks')
    fig.tight_layout();fig.savefig(args.output/'compact-exchange-equivalence.png',dpi=180);plt.close(fig)
    (args.output/'measurements.json').write_text(json.dumps(dict(cases=rows,committed_reference=reference),indent=2)+'\n')


if __name__=='__main__':
    main()
