#!/usr/bin/env python3
"""Plot actual frozen-snapshot temperature, conductivity and material checks."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--material',type=Path,required=True)
    parser.add_argument('--study',type=Path,required=True)
    parser.add_argument('--comparison',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    data=json.loads(args.material.read_text());study=json.loads(args.study.read_text())
    result=json.loads(args.comparison.read_text());args.output.mkdir(parents=True,exist_ok=True)
    native=data['groups']['nodes-1'];final=data['groups'][f'nodes-{study["material_refinements"][-1]}']
    figure,axes=plt.subplots(2,1,figsize=(11,5.5),layout='constrained')
    for ax,group,field,title,units in [(axes[0],native,'temperature','Torch temperature reconstructed from the supplied LTE samples','K'),
                                       (axes[1],final,'conductivity','Electrical conductivity evaluated from the LTE density/temperature','S/m')]:
        values=np.asarray(group[field]).reshape(len(group['axis_r']),len(group['axis_z']))
        artist=ax.pcolormesh(group['axis_z'],group['axis_r'],values,shading='auto',cmap='inferno')
        ax.set(xlabel='Axial position z [m]',ylabel='Radius r [m]',title=title)
        figure.colorbar(artist,ax=ax,label=units)
    figure.suptitle('Frozen PX material: measured thermodynamic field, equilibrium air11 conductivity')
    figure.savefig(args.output/'px-snapshot-material.png',dpi=170);plt.close(figure)
    figure,axes=plt.subplots(1,3,figsize=(14,4.5),layout='constrained')
    states=data['groups']['native']
    reference=np.asarray(states['reference_pressure']);pressure=np.asarray(states['pressure'])
    axes[0].scatter(reference/1000,pressure/1000,s=2,alpha=.3)
    limits=[min(reference.min(),pressure.min())/1000,max(reference.max(),pressure.max())/1000]
    axes[0].plot(limits,limits,'k--',label='Expected equality')
    axes[0].set(xlabel='Snapshot pressure [kPa]',ylabel='EOS pressure from rho,T [kPa]',title='Native snapshot states')
    axes[0].legend(fontsize=8)
    axes[1].scatter(states['temperature'],100*np.abs(pressure/reference-1),s=2,alpha=.3)
    limit=100*study['acceptance']['native_pressure_relative_error']
    axes[1].axhline(limit,color='black',linestyle='--',label=f'Required ≤ {limit:g}%')
    axes[1].set(xlabel='Snapshot temperature [K]',ylabel='Absolute relative pressure difference [%]',title=f'EOS consistency: {result["pressure"]["status"]}')
    axes[1].legend(fontsize=8)
    rows=result['interpolation'];x=np.arange(len(rows))
    axes[2].bar(x,[100*row['relative_L2_error'] for row in rows],color=['#42778f' if row['status']=='PASS' else '#c57335' for row in rows])
    axes[2].set_xticks(x,[f'Factor {row["refinement"]}' for row in rows])
    limit=100*study['acceptance']['conductivity_relative_L2_error']
    axes[2].axhline(limit,color='black',linestyle='--',label=f'Required final ≤ {limit:g}%')
    axes[2].set(ylabel='Physical-volume L2 conductivity error [%]',title='Interpolation versus direct LTE evaluation')
    axes[2].legend(fontsize=8)
    figure.suptitle(f'Material checks: {result["status"]}; independent physical quadrature points')
    figure.savefig(args.output/'px-snapshot-checks.png',dpi=170);plt.close(figure)


if __name__=='__main__':main()
