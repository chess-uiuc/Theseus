#!/usr/bin/env python3
"""Compare the actual initial primitive output with supplied physical node samples."""
import argparse
import json
from pathlib import Path
import numpy as np
import pyvista as pv
import vtk


def check(samples_file, output, coordinate_tolerance=1e-10):
    source=json.loads(Path(samples_file).read_text());samples=np.asarray(source['samples'])
    cloud=pv.PolyData(np.column_stack([samples[:,:2],np.zeros(len(samples))]))
    locator=vtk.vtkStaticPointLocator();locator.SetDataSet(cloud);locator.BuildLocator()
    files=sorted(Path(output).glob('ParaView/Cycle000000/proc*.vtu'))
    if not files:raise ValueError('Initial primitive visualization is required')
    if source['thermodynamics'] not in ['pressure_temperature','density_temperature']:
        raise ValueError('Unsupported thermodynamic input pair')
    thermo='Pressure' if source['thermodynamics']=='pressure_temperature' else 'Density'
    seen=set();maximum={'thermodynamic_fraction':0.,'temperature_fraction':0.,'velocity_fraction':0.,'coordinate_m':0.}
    bounds=dict(density=[float('inf'),0.],temperature=[float('inf'),0.])
    count=0
    for file in files:
        grid=pv.read(file)
        if not grid.n_points:continue
        indices=np.array([locator.FindClosestPoint(point) for point in grid.points]);seen.update(indices.tolist())
        target=samples[indices];distance=np.linalg.norm(grid.points[:,:2]-target[:,:2],axis=1)
        maximum['coordinate_m']=max(maximum['coordinate_m'],float(distance.max()))
        if distance.max()>coordinate_tolerance:raise AssertionError('Output nodes differ from the imported sample coordinates')
        for field,key,column in [(thermo,'thermodynamic_fraction',2),('Temperature','temperature_fraction',3),('Velocity','velocity_fraction',slice(4,6))]:
            actual=np.asarray(grid.point_data[field]);expected=target[:,column]
            if not np.isfinite(actual).all():raise AssertionError('Nonfinite initialized '+field)
            fraction=float(np.max(np.abs(actual-expected)/(1e-10+1e-10*np.abs(expected))))
            maximum[key]=max(maximum[key],fraction)
            if fraction>1:raise AssertionError(f'Initialized {field} differs from physical input: bound fraction {fraction}')
        for field,key in [('Density','density'),('Temperature','temperature')]:
            data=grid.point_data[field]
            if np.any(data<=0):raise AssertionError('Nonpositive initialized '+field)
            bounds[key]=[min(bounds[key][0],float(data.min())),max(bounds[key][1],float(data.max()))]
        count+=grid.n_points
    if len(seen)!=len(samples):raise AssertionError('Some imported samples have no corresponding output node')
    return dict(status='PASS',nodes=count,unique_samples=len(samples),maximum=maximum,ranges=bounds)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples',type=Path,required=True);p.add_argument('--run',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    result=check(args.samples,args.run)
    args.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
