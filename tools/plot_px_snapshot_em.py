#!/usr/bin/env python3
"""Plot actual legacy-domain mesh sensitivity and source distributions."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tests'))
from compare_px_em_study import load_mode


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,required=True)
    parser.add_argument('--study',type=Path,required=True)
    parser.add_argument('--material',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();study=json.loads(args.study.read_text());settings=study['em']
    args.output.mkdir(parents=True,exist_ok=True)
    result=json.loads((args.directory/'comparison.json').read_text())
    pair=result['mesh_pairs'][-1]
    figure,axes=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    for ax,mode in zip(axes,('current','power')):
        fields=pair['metrics'][mode]
        ax.bar(list(fields),[100*v for v in fields.values()],color='#447c96')
        limit=100*settings['relative_change']
        ax.axhline(limit,color='black',linestyle='--',label=f'Required ≤ {limit:g}%')
        ax.set(ylabel='Physical-volume L2 / scalar change [%]',title=f'Fixed {mode}')
        ax.legend()
    figure.suptitle(f'Unchanged legacy domain: {pair["earlier"]} → {pair["later"]}; mesh check {pair["status"]}')
    figure.savefig(args.output/'px-snapshot-em-mesh.png',dpi=170);plt.close(figure)
    data=json.loads(args.material.read_text());g=data['groups'][settings['material_group']]
    # Integrate complete source cells instead of splitting a few quadrature
    # points among arbitrary bins, which aliases a nonuniform mesh profile.
    import pyvista as pv
    grid=pv.read(data['source']['path'])[0][study['zone']]['Internal']
    nx,ny,_=grid.dimensions
    geometry=np.asarray(grid.points).reshape(ny,nx,3)
    bins=geometry[0,:,0]+study['axial_shift_m']
    centers=(bins[:-1]+bins[1:])/2
    figure,axes=plt.subplots(3,2,figsize=(12,10),layout='constrained')
    for column,mode in enumerate(('current','power')):
        for case in settings['cases']:
            samples=load_mode(args.directory/case['id']/'solution',mode)
            for row,(component,label) in enumerate([(11,'Heating [W/m]'),(12,'Axial force [N/m]'),(13,'Radial force [N/m]')]):
                cell_ids=samples[:,0].astype(int)
                if cell_ids.min()<0 or cell_ids.max()>=(nx-1)*(ny-1):
                    raise ValueError('Profile source-cell IDs differ from snapshot geometry')
                integrated=np.bincount(cell_ids,weights=samples[:,4]*samples[:,component],
                                       minlength=(nx-1)*(ny-1)).reshape(ny-1,nx-1)
                profile=integrated.sum(axis=0)/np.diff(bins)
                axes[row,column].plot(centers,profile,label=case['id'])
                axes[row,column].set(xlabel='Axial position z [m]',ylabel=label)
                axes[row,column].legend(fontsize=8)
        axes[0,column].set_title(f'Fixed {mode}')
    figure.suptitle('Physical heat/force averaged over original axial cells: same LTE material and legacy domain')
    figure.savefig(args.output/'px-snapshot-em-sources.png',dpi=170);plt.close(figure)


if __name__=='__main__':main()
