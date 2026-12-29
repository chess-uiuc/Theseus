#!/usr/bin/env python3
"""Prepare an MFEM legacy EM refinement and cache physical probe locations."""
import argparse
import json
from pathlib import Path
import subprocess
import shutil
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk


def locate(geometry, validation, tolerance):
    points=vtk.vtkPoints()
    xyz=np.column_stack([np.asarray(geometry['vertices']),np.zeros(len(geometry['vertices']))])
    points.SetData(numpy_to_vtk(xyz,deep=True))
    grid=vtk.vtkUnstructuredGrid();grid.SetPoints(points)
    for element in geometry['elements']:
        ids=vtk.vtkIdList()
        for index in element['vertices']:ids.InsertNextId(index)
        if element['geometry'] not in (2,3):raise ValueError('Probe locator supports triangles/quads')
        grid.InsertNextCell(vtk.VTK_TRIANGLE if element['geometry']==2 else vtk.VTK_QUAD,ids)
    locator=vtk.vtkStaticCellLocator();locator.SetDataSet(grid);locator.BuildLocator()
    cell=vtk.vtkGenericCell();coordinates=[0.,0.,0.];weights=[0.]*4
    for name in ('z', 'r', 'weights'):
        values = np.asarray(validation[name])
        if not np.isfinite(values).all():
            raise ValueError('Physical probe data must be finite')
    if len({len(validation[name]) for name in ('z', 'r', 'weights')}) != 1:
        raise ValueError('Physical probe arrays must have matching lengths')
    if (np.asarray(validation['weights']) <= 0).any():
        raise ValueError('Physical probe weights must be positive')
    count=len(validation['z'])
    if count == 0 or count%4:raise ValueError('Expected four physical quadrature samples per source cell')
    cells=count//4;records=[];maximum=0.
    for index,(z,r,weight) in enumerate(zip(validation['z'],validation['r'],validation['weights'])):
        point=[z,r,0.]
        element=locator.FindCell(point,tolerance*tolerance,cell,coordinates,weights)
        if element<0:raise ValueError(f'Physical sample {index} is outside the EM mesh')
        reconstructed=np.sum(np.asarray([cell.GetPoints().GetPoint(j) for j in range(cell.GetNumberOfPoints())])*np.asarray(weights[:cell.GetNumberOfPoints()])[:,None],axis=0)
        error=float(np.max(np.abs(reconstructed-point)));maximum=max(maximum,error)
        if error>tolerance:raise ValueError('Cached probe does not reconstruct its physical position')
        records.append(dict(source_cell=index%cells,point=index//cells,element=element,
                            xi=coordinates[0],eta=coordinates[1],z=z,r=r,weight=weight))
    return dict(samples=records,maximum_position_error_m=maximum)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--mesh',type=Path,required=True)
    parser.add_argument('--study',type=Path,required=True)
    parser.add_argument('--material',type=Path,required=True)
    parser.add_argument('--case',required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();study=json.loads(args.study.read_text())
    cases=study['em']['cases']+study['em'].get('domain_study',{}).get('cases',[])
    case=next(c for c in cases if c['id']==args.case)
    args.output.mkdir(parents=True,exist_ok=True)
    subprocess.run([str(args.executable),'--prepare',str(args.mesh),str(args.study),
                    str(case['uniform_refinements']),str(args.material),str(args.output)],check=True)
    if 'extent' in case:
        from px_em_exterior import read_mesh, extend, write_mesh
        mesh_path=args.output/'mesh.mesh'
        shutil.copy2(mesh_path,args.output/'interior.mesh')
        grading=case.get('grading',study['em']['domain_study']['grading'])
        mesh,report=extend(read_mesh(mesh_path),case['extent'],grading['initial_spacing_m'],
                           grading['growth'],study['coordinate_tolerance_m'])
        write_mesh(mesh_path,mesh)
        subprocess.run([str(args.executable),'--audit',str(mesh_path),str(args.output/'interior.mesh'),
                        str(args.output/'geometry-audit.json')],check=True)
        geometry=dict(vertices=mesh['vertices'],elements=mesh['elements'],
                      active_elements=sum(e['attribute']==1 for e in mesh['elements']),
                      elements_count=len(mesh['elements']))
        (args.output/'geometry.json').write_text(json.dumps(geometry)+'\n')
        (args.output/'exterior-report.json').write_text(json.dumps(report,indent=2)+'\n')
    geometry=json.loads((args.output/'geometry.json').read_text())
    data=json.loads(args.material.read_text())
    if data.get('evaluation_status')!='PASS':raise ValueError('Material evaluation incomplete')
    records=locate(geometry,data['groups']['validation'],study['em']['physical_sample_match_m'])
    (args.output/'probes.json').write_text(json.dumps(records)+'\n')
    print(f'Prepared {args.case}: {geometry["elements_count"]} cells, {len(records["samples"])} physical probes',flush=True)


if __name__=='__main__':main()
