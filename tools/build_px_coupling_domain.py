#!/usr/bin/env python3
"""Attach a conforming upstream EM exterior without remeshing fluid cells."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import vtk


def inside(point, polygon):
    x,y=point
    a=polygon
    b=np.roll(a,-1,axis=0)
    direction=b-a
    length2=np.sum(direction*direction,axis=1)
    t=np.clip(np.sum((point-a)*direction,axis=1)/length2,0,1)
    distance=np.min(np.linalg.norm(point-(a+t[:,None]*direction),axis=1))
    if distance<1e-10:
        return False
    crossings=((a[:,1]>y)!=(b[:,1]>y)) & (x<(b[:,0]-a[:,0])*(y-a[:,1])/(b[:,1]-a[:,1]+1e-300)+a[:,0])
    return bool(np.count_nonzero(crossings)%2)


def inside_boundary_edge_disk(point, midpoints, radii_squared):
    """Keep interior refinement points outside physical-edge diameter disks.

    An empty diameter disk makes an edge a Delaunay edge. Long, fixed fluid
    edges therefore need local clearance from the independently refined cloud.
    Physical boundary vertices are preserved; only added interior points move.
    """
    distance_squared = np.sum((midpoints - point) ** 2, axis=1)
    roundoff_margin = 64 * np.finfo(float).eps
    return bool(np.any(distance_squared < radii_squared * (1 - roundoff_margin)))


def exterior_join(vertices, chain, radius, downstream):
    """Snap the first radial/downstream exit to an existing fluid boundary vertex."""
    start = np.asarray(vertices[chain[0]])
    if radius <= start[1] or downstream <= start[0]:
        raise ValueError('Exterior cuts must lie beyond the upstream fluid endpoint')
    for index in range(1, len(chain)):
        before = np.asarray(vertices[chain[index - 1]])
        after = np.asarray(vertices[chain[index]])
        crossings = []
        for coordinate, cut, name in ((1, radius, 'radius'), (0, downstream, 'downstream')):
            if before[coordinate] < cut <= after[coordinate]:
                fraction = (cut - before[coordinate]) / (after[coordinate] - before[coordinate])
                crossings.append((fraction, name))
        if not crossings:
            continue
        fraction, cut_name = min(crossings)
        join_index = index - 1 if fraction < 0.5 else index
        if join_index == 0:
            raise ValueError('Exterior cuts leave no fluid boundary to attach')
        join = np.asarray(vertices[chain[join_index]])
        outer_radius = float(join[1]) if cut_name == 'radius' else radius
        if outer_radius < join[1]:
            raise ValueError('Snapped downstream join lies beyond the requested radius')
        return join_index, outer_radius, cut_name
    raise ValueError('Requested cuts must intersect the non-axis fluid boundary')


def build(fluid, output, executable, left, radius, downstream, spacing):
    output.mkdir(parents=True,exist_ok=True)
    metadata=output/'fluid-geometry.json'
    subprocess.run([str(executable),'export',str(fluid),str(metadata)],check=True)
    data=json.loads(metadata.read_text())
    vertices=[list(p) for p in data['vertices']]
    boundary=data['boundary']
    names=data['boundary_names']
    for required in ('Axis','Panel','PrimaryInjection','SecondaryInjection'):
        if required not in names:
            raise ValueError(f'PX fluid mesh requires boundary name {required}')
    axis=set(names['Axis'])
    adjacent={}
    physical={}
    for edge in boundary:
        a,b=edge['vertices']
        physical[tuple(sorted((a,b)))]=edge
        if edge['attribute'] not in axis:
            adjacent.setdefault(a,[]).append(b)
            adjacent.setdefault(b,[]).append(a)
    endpoints=[i for i,neighbors in adjacent.items() if len(neighbors)==1]
    if len(endpoints)!=2 or any(len(neighbors)>2 for neighbors in adjacent.values()):
        raise ValueError('Expected one non-axis boundary chain for the PX fluid')
    first=min(endpoints,key=lambda i:vertices[i][0])
    chain=[first]
    previous=None
    while len(chain)==1 or len(adjacent[chain[-1]])>1:
        next_vertices=[i for i in adjacent[chain[-1]] if i!=previous]
        previous=chain[-1]
        chain.append(next_vertices[0])
        if len(chain)>len(adjacent):
            raise ValueError('Fluid boundary chain does not terminate')
    join_index, outer_radius, join_cut = exterior_join(vertices, chain, radius, downstream)
    end = chain[join_index]
    path = chain[:join_index + 1]
    A = np.asarray(vertices[first])
    B = np.asarray(vertices[end])
    if left >= A[0] or B[1] <= 0:
        raise ValueError('Exterior left extent must be upstream of the fluid domain')
    lookup={tuple(np.round(p,13)):i for i,p in enumerate(vertices)}
    def vertex(point):
        key=tuple(np.round(point,13))
        if key not in lookup:
            lookup[key]=len(vertices)
            vertices.append(list(map(float,point)))
        return lookup[key]
    outer=[first]
    corners=[A,np.array([left,0.]),np.array([left,outer_radius]),
             np.array([B[0],outer_radius]),B]
    for a,b in zip(corners,corners[1:]):
        if np.array_equal(a, b):
            continue
        steps=max(1,math.ceil(np.linalg.norm(b-a)/spacing))
        outer.extend(vertex(a+(b-a)*j/steps) for j in range(1,steps+1))
    polygon_ids=outer+path[-2:0:-1]
    polygon=np.asarray([vertices[i] for i in polygon_ids])
    signed_area=np.sum(polygon[:,0]*np.roll(polygon[:,1],-1)-polygon[:,1]*np.roll(polygon[:,0],-1))/2
    if signed_area<0:
        polygon_ids.reverse()
        polygon=polygon[::-1]
    interface_points = np.asarray([vertices[index] for index in path])
    edge_midpoints = (interface_points[:-1] + interface_points[1:]) / 2
    edge_radii_squared = np.sum(np.diff(interface_points, axis=0) ** 2, axis=1) / 4
    cloud_ids=list(polygon_ids)
    cloud_set=set(cloud_ids)
    def add(point):
        point = np.asarray(point)
        if inside_boundary_edge_disk(point, edge_midpoints, edge_radii_squared):
            return
        if inside(point,polygon):
            index=vertex(point)
            if index not in cloud_set:
                cloud_set.add(index)
                cloud_ids.append(index)
    for x in np.arange(left+spacing/2,B[0],spacing):
        for y in np.arange(spacing/2,outer_radius,spacing):
            add([x,y])
    # Add layers near short fluid edges, without adding nodes on those edges.
    for a,b in zip(polygon,np.roll(polygon,-1,axis=0)):
        tangent=b-a
        length=np.linalg.norm(tangent)
        normal=np.array([-tangent[1],tangent[0]])/length
        for factor in (.5,1.,2.,4.,8.):
            distance=length*factor
            if distance<=2*spacing:
                add((a+b)/2+distance*normal)
    points=vtk.vtkPoints();points.SetDataTypeToDouble()
    for index in cloud_ids:
        points.InsertNextPoint(*vertices[index],0.)
    cloud=vtk.vtkPolyData();cloud.SetPoints(points)
    constraints=vtk.vtkPolyData();constraints.SetPoints(points)
    polygons=vtk.vtkCellArray();polygons.InsertNextCell(len(polygon_ids))
    for i in range(len(polygon_ids)):
        polygons.InsertCellPoint(i)
    constraints.SetPolys(polygons)
    triangulator=vtk.vtkDelaunay2D()
    triangulator.SetInputData(cloud);triangulator.SetSourceData(constraints)
    triangulator.SetTolerance(1e-12);triangulator.SetOffset(10.)
    warnings=[]
    @vtk.calldata_type(vtk.VTK_STRING)
    def vtk_message(obj,event,message):
        warnings.append(str(message))
    triangulator.AddObserver('WarningEvent',vtk_message)
    triangulator.AddObserver('ErrorEvent',vtk_message)
    triangulator.Update()
    result=triangulator.GetOutput()
    triangles=[]
    for i in range(result.GetNumberOfCells()):
        cell=result.GetCell(i)
        if cell.GetNumberOfPoints()!=3:
            raise ValueError('Exterior triangulator returned a non-triangle')
        ids=[cloud_ids[cell.GetPointId(j)] for j in range(3)]
        a,b,c=np.asarray([vertices[v] for v in ids])
        area=np.linalg.det(np.array([b-a,c-a]))/2
        if area<0:
            ids[1],ids[2]=ids[2],ids[1]
        if abs(area)<=1e-18:
            raise ValueError('Degenerate exterior triangle')
        triangles.append(ids)
    counts=Counter(tuple(sorted((a,b))) for triangle in triangles
                   for a,b in zip(triangle,triangle[1:]+triangle[:1]))
    expected_edges={tuple(sorted((a,b))) for a,b in zip(polygon_ids,polygon_ids[1:]+polygon_ids[:1])}
    if {edge for edge,count in counts.items() if count==1}!=expected_edges:
        raise ValueError('Constrained triangulation did not preserve every exterior/fluid boundary edge')
    if any(count>2 for count in counts.values()) or warnings:
        raise ValueError(f'Invalid exterior triangulation: {warnings}')
    interface=[list(edge) for edge in expected_edges if edge in physical]
    outer_edges=[list(edge) for edge in expected_edges if edge not in physical]
    edge_owner={tuple(sorted((a,b))):e for e,cell in enumerate(data['elements'])
                for a,b in zip(cell['vertices'],cell['vertices'][1:]+cell['vertices'][:1])}
    selected={e for e,cell in enumerate(data['elements'])
              if cell['center'][0]<=downstream and cell['center'][1]<=outer_radius}
    selected.update(edge_owner[tuple(edge)] for edge in interface)
    used={v for triangle in triangles for v in triangle}
    if set(cloud_ids)-used:
        raise ValueError('Triangulation discarded input vertices; isolated root vertices are forbidden')
    total_area=sum(abs(np.linalg.det(np.array([np.asarray(vertices[b])-vertices[a],
                                               np.asarray(vertices[c])-vertices[a]])))/2
                   for a,b,c in triangles)
    polygon_area=abs(signed_area)
    if abs(total_area-polygon_area)>1e-10*polygon_area:
        raise ValueError('Exterior triangles do not cover the constrained polygon area')
    exterior=output/'exterior.json'
    exterior.write_text(json.dumps(dict(vertices=vertices,triangles=triangles,
                                        outer_edges=outer_edges,fluid_interface_edges=interface,
                                        overlap_elements=sorted(selected)),indent=2)+'\n')
    mesh=output/'px-shared-root-q3.mesh'
    subprocess.run([str(executable),'assemble',str(fluid),str(exterior),str(mesh)],check=True)
    report=dict(fluid_mesh=str(fluid),fluid_sha256=hashlib.sha256(fluid.read_bytes()).hexdigest(),
                requested_left=left,requested_radius=radius,actual_exterior_radius=outer_radius,
                fluid_boundary_join_zr=B.tolist(),join_cut=join_cut,
                requested_downstream_cut=downstream,exterior_spacing=spacing,
                fluid_cells=len(data['elements']),overlap_cells=len(selected),
                exterior_triangles=len(triangles),root_mesh=str(mesh),
                root_sha256=hashlib.sha256(mesh.read_bytes()).hexdigest(),
                vtk_version=vtk.vtkVersion.GetVTKVersion(),warnings=warnings,
                fluid_attributes=[1,2],em_attributes=[1,3],exterior_conductivity=0.)
    (output/'generation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fluid-mesh',type=Path,required=True)
    parser.add_argument('--mesh-tool',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--left',type=float,default=-.5)
    parser.add_argument('--radius',type=float,default=.2)
    parser.add_argument('--downstream',type=float,default=.05)
    parser.add_argument('--spacing',type=float,default=.01)
    args=parser.parse_args()
    if not all(math.isfinite(value) for value in (args.left,args.radius,args.downstream,args.spacing)):
        parser.error("All geometric parameters must be finite")
    if args.spacing<=0:
        parser.error('--spacing must be positive')
    build(args.fluid_mesh.resolve(),args.output.resolve(),args.mesh_tool.resolve(),
          args.left,args.radius,args.downstream,args.spacing)


if __name__=='__main__':
    main()
