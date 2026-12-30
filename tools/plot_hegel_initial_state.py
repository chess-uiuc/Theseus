#!/usr/bin/env python3
"""Show source coverage, deliberate adaptation and actual initialized fields."""
import argparse
import json
from pathlib import Path
import numpy as np
import pyvista as pv
import vtk
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit',type=Path,required=True)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    audit=json.loads(args.audit.read_text());points=np.asarray(audit['points'])
    source=np.asarray(audit['source']);mapped=np.asarray(audit['mapped'])
    pieces=[pv.read(p) for p in sorted(args.run.glob('ParaView/Cycle000000/proc*.vtu'))]
    if not pieces:raise ValueError('No actual initial field output')
    mesh=pv.merge(pieces,merge_points=False)
    locator=vtk.vtkStaticPointLocator();locator.SetDataSet(mesh);locator.BuildLocator()
    idx=np.array([locator.FindClosestPoint([z,r,0.]) for z,r in points])
    actual_t=mesh.point_data['Temperature'][idx]
    actual_speed=np.linalg.norm(mesh.point_data['Velocity'][idx],axis=1)
    actual_rho=mesh.point_data['Density'][idx]
    source_speed=np.linalg.norm(source[:,3:5],axis=1)
    fig,axes=plt.subplots(2,2,figsize=(13,7),sharex=True,sharey=True)
    entries=[(source[:,2],'Hegel temperature (background where uncovered)',LogNorm(280,12000),'K'),
             (actual_t,'Actual initialized temperature',LogNorm(280,12000),'K'),
             (source_speed,'Interpolated Hegel meridional speed',None,'m/s'),
             (actual_speed,'Actual initialized speed after adaptation',None,'m/s')]
    for ax,(value,title,norm,unit) in zip(axes.ravel(),entries):
        image=ax.scatter(points[:,0],points[:,1],c=value,s=2,norm=norm,
                         vmin=None if norm else 0,vmax=None if norm else float(source_speed.max()),cmap='inferno')
        ax.set_title(title);ax.set_xlabel('Axial z [m]');ax.set_ylabel('Radius [m]')
        ax.set_aspect('equal');fig.colorbar(image,ax=ax,label=unit)
    fig.suptitle('Optional Hegel hot start on the curved PX mesh — actual initial field, not a steady result')
    fig.tight_layout();fig.savefig(args.output/'hegel-initial-fields.png',dpi=170)
    fig,axes=plt.subplots(1,3,figsize=(15,4.5))
    blend=np.asarray(audit['source_blend']);zone=np.asarray(audit['zone_ids'])
    coverage=np.where(zone<0,0,np.where(blend<1,1,2))
    image=axes[0].scatter(points[:,0],points[:,1],c=coverage,s=2,cmap='viridis',vmin=0,vmax=2)
    fig.colorbar(image,ax=axes[0],ticks=[0,1,2],label='0 background / 1 blend / 2 Hegel')
    image=axes[1].scatter(points[:,0],points[:,1],c=np.asarray(audit['velocity_factor']),s=2,vmin=0,vmax=1,cmap='viridis')
    fig.colorbar(image,ax=axes[1],label='Velocity multiplier: 0 resting, 1 retained')
    inside=(zone>=0)&(blend==1.)
    difference=100*(actual_rho/source[:,0]-1)
    shown=np.where(inside,difference,np.nan)
    image=axes[2].scatter(points[:,0],points[:,1],c=shown,s=2,cmap='coolwarm')
    fig.colorbar(image,ax=axes[2],label='Density change [%]')
    for ax,title in zip(axes,['Data coverage and downstream transition','Weak-flow / wall velocity treatment',
                              'Density difference in unmodified Hegel coverage']):
        ax.set_title(title,fontsize=10);ax.set_xlabel('Axial z [m]');ax.set_ylabel('Radius [m]');ax.set_aspect('equal')
    fig.tight_layout();fig.savefig(args.output/'hegel-initial-treatment.png',dpi=170)
    weights=np.asarray(audit['weights_m3'])
    measured=dict(density_change_max_percent=float(np.max(np.abs(difference[inside]))),
                  density_relative_volume_L2=float(np.sqrt(np.sum(weights[inside]*(actual_rho[inside]-source[inside,0])**2)/np.sum(weights[inside]*source[inside,0]**2))),
                  maximum_source_speed_m_s=float(source_speed.max()),maximum_initialized_speed_m_s=float(actual_speed.max()))
    (args.output/'field-comparison.json').write_text(json.dumps(measured,indent=2)+'\n')
    print(json.dumps(measured,indent=2))


if __name__=='__main__':main()
