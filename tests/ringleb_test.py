#!/usr/bin/env python3
"""Planar subsonic Ringleb exact steady Euler refinement on a straight rectangle."""
import argparse,csv,json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import meshio
import pyvista as pv


def exact(x,y):
    x,y=np.broadcast_arrays(np.asarray(x,dtype=float),np.asarray(y,dtype=float))
    def quantities(q):
        c=np.sqrt(1-q*q/5);rho=c**5
        J=1/c+1/(3*c**3)+1/(5*c**5)-np.arctanh(c)
        residual=(x-J/2)**2+y*y-1/(4*rho*rho*q**4)
        return c,rho,J,residual
    lo=np.full(x.shape,.05);hi=np.full(x.shape,.9)
    if np.any(quantities(lo)[3]>=0) or np.any(quantities(hi)[3]<=0):raise ValueError('Unbracketed subsonic Ringleb root')
    for _ in range(65):
        q=(lo+hi)/2;positive=quantities(q)[3]>0
        hi=np.where(positive,q,hi);lo=np.where(positive,lo,q)
    q=(lo+hi)/2;c,rho,J,_=quantities(q)
    shifted=x-J/2;distance=np.sqrt(shifted**2+y*y)
    u=q*np.sqrt((1+shifted/distance)/2);v=q*np.sqrt((1-shifted/distance)/2)
    pressure=c**7/1.4;temperature=pressure/rho
    state=np.stack((rho,rho*u,rho*v,pressure/.4+.5*rho*q*q),axis=-1)
    return state,pressure,temperature,u,v,q/c


def nodes(degree):
    roots=np.polynomial.legendre.Legendre.basis(degree).deriv().roots()
    if np.max(np.abs(np.imag(roots)))>1e-13:raise ValueError('Nonreal Lobatto nodes')
    return np.r_[-1.,np.sort(np.real(roots)),1.]


def prepare(source,results):
    results.mkdir(parents=True,exist_ok=True);base=json.loads((source/'TestCases/Axisymmetric/Euler/UniformFlow/config.json').read_text());cases=[]
    for degree in [2,3]:
        for n in ([4,8,16,32,64] if degree==2 else [4,8,16,32]):
            cases.append({'name':f'p{degree}-n{n}','degree':degree,'cells_per_direction':n,'dt':.001*4/n})
    cases.append({'name':'p3-n32-halfdt','degree':3,'cells_per_direction':32,'dt':.0000625})
    for row in cases:
        degree,n,dt=row['degree'],row['cells_per_direction'],row['dt'];case=results/row['name'];case.mkdir(exist_ok=True)
        node=lambda i,j:i+(n+1)*j
        points=np.array([[.5+.5*i/n,1.+.5*j/n,0] for j in range(n+1) for i in range(n+1)])
        edges=[];tags=[]
        for tag,pairs in [(1,[(node(i,0),node(i+1,0)) for i in range(n)]),(2,[(node(n,j),node(n,j+1)) for j in range(n)]),(3,[(node(i+1,n),node(i,n)) for i in range(n)]),(4,[(node(0,j+1),node(0,j)) for j in range(n)])]:edges.extend(pairs);tags.extend([tag]*len(pairs))
        quads=np.array([[node(i,j),node(i+1,j),node(i+1,j+1),node(i,j+1)] for j in range(n) for i in range(n)])
        mesh=meshio.Mesh(points,[('line',np.array(edges)),('quad',quads)],cell_data={key:[np.array(tags),np.full(len(quads),5)] for key in ['gmsh:physical','gmsh:geometrical']},field_data={key:np.array(value) for key,value in {'bottom':[1,1],'right':[2,1],'top':[3,1],'left':[4,1],'fluid':[5,2]}.items()})
        mesh_file=case/'mesh.msh';meshio.write(mesh_file,mesh,file_format='gmsh22',binary=False)
        locations=np.unique(np.round(np.concatenate([.5+(i+(nodes(degree)+1)/2)*.5/n for i in range(n)]),14))
        boundary=np.unique(np.array([[x,y] for x in locations for y in [1.,1.5]]+[[x,y] for x in [.5,1.] for y in locations+.5]),axis=0)
        _,p,T,u,v,_=exact(boundary[:,0],boundary[:,1]);table=case/'boundary.dat'
        with table.open('w') as f:
            f.write(f'{len(boundary)} 2\n')
            for xy,pp,tt,uu,vv in zip(boundary,p,T,u,v):f.write(' '.join(f'{value:.17g}' for value in [*xy,pp,tt,uu,vv])+'\n')
        config=json.loads(json.dumps(base));config['compileTime']['AXISYMMETRIC']=False
        r=config['runTime'];r.update(mesh_file=str(mesh_file.resolve()),output_file_path=str(case.resolve()),flow_model='euler',gas_model='cpg',gamma=1.4,R_gas=1.,order=degree,alpha_max=0.,variable_dt=False,dt=dt,final_time=.1,nsteps_max=round(.1/dt)+2,ode_solver='RK4',visualize=True,paraview=True,visit=False,vis_steps=1000000,initial_save_dt=.1,refined_save_dt=.1,print_interval=1000,nancheck_steps=1,visualization={'mesh_mode':'gll_subcells','fields':['density','velocity','pressure','temperature','specific_total_energy']})
        r['conditions']={'initial_conditions':{'signature':0,'function':'RinglebIC'},'boundary_conditions':{name:{'type':'point-exterior-state','file':str(table.resolve()),'tolerance':1e-12} for name in ['bottom','right','top','left']}}
        (case/'config.json').write_text(json.dumps(config,indent=2)+'\n')
    (results/'cases.json').write_text(json.dumps(cases,indent=2)+'\n')


def errors(file,degree):
    mesh=pv.read(file);d=degree+1;n=len(mesh.points)//(d*d)
    xy=np.asarray(mesh.points)[:,:2].reshape(n,d,d,2)
    rho=np.asarray(mesh['Density']);v=np.asarray(mesh['Velocity']);e=np.asarray(mesh['Specific Total Energy'])
    state=np.column_stack((rho,rho*v[:,0],rho*v[:,1],rho*e)).reshape(n,d,d,4)
    if not np.isfinite(state).all() or min(rho.min(),np.asarray(mesh['Pressure']).min())<=0:raise ValueError('Nonphysical saved state')
    q,w=np.polynomial.legendre.leggauss(degree+4);grid=nodes(degree)
    L=np.array([[np.prod([(x-grid[k])/(grid[j]-grid[k]) for k in range(d) if k!=j]) for j in range(d)] for x in q])
    numerical=np.einsum('nyxc,ay,bx->nabc',state,L,L)
    hx=xy[:,0,-1,0]-xy[:,0,0,0];hy=xy[:,-1,0,1]-xy[:,0,0,1]
    if np.any(hx<=0) or np.any(hy<=0):raise ValueError('Unexpected tensor point ordering')
    x=xy[:,0,0,0,None,None]+hx[:,None,None]*(q[None,None,:]+1)/2
    y=xy[:,0,0,1,None,None]+hy[:,None,None]*(q[None,:,None]+1)/2
    reference,_,_,_,_,mach=exact(x,y)
    measure=hx[:,None,None]*hy[:,None,None]/4*w[None,:,None]*w[None,None,:]
    area=np.sum(measure);delta=numerical-reference
    l2=np.sqrt(np.sum(measure[:,:,:,None]*delta**2,axis=(0,1,2))/area)
    pressure=.4*(numerical[:,:,:,3]-.5*np.sum(numerical[:,:,:,1:3]**2,axis=-1)/numerical[:,:,:,0])
    if not np.isfinite(numerical).all() or min(numerical[:,:,:,0].min(),pressure.min())<=0:
        raise ValueError('Nonphysical reconstructed quadrature state')
    entropy=pressure/numerical[:,:,:,0]**1.4
    enthalpy=(numerical[:,:,:,3]+pressure)/numerical[:,:,:,0]
    return {'conservative_l2_rms':l2.tolist(),'entropy_linf':float(np.max(abs(entropy-1/1.4))),'enthalpy_linf':float(np.max(abs(enthalpy-2.5))),'exact_mach_range':[float(mach.min()),float(mach.max())],'area':float(area)}


def check(results):
    records=[]
    for row in json.loads((results/'cases.json').read_text()):
        case=results/row['name'];log=(case/'run.log').read_text()
        if 'Simulation is Axisymmetric' in log or 'FlowModel: Euler' not in log:raise ValueError('Expected Cartesian Euler')
        series=list(case.rglob('ParaView.pvd'))
        if len(series)!=1:raise ValueError('Missing PVD')
        data=ET.parse(series[0]).getroot().findall('.//DataSet')
        if abs(float(data[-1].attrib['timestep'])-.1)>1e-10:raise ValueError('Incomplete evolution')
        first=errors(series[0].parent/data[0].attrib['file'],row['degree']);last=errors(series[0].parent/data[-1].attrib['file'],row['degree'])
        if abs(last['area']-.25)>1e-12:raise ValueError('Wrong area')
        records.append({**row,'initial':first,'final':last})
    rates={}
    for p in [2,3]:
        group=[r for r in records if r['degree']==p and 'halfdt' not in r['name']]
        values=np.array([r['final']['conservative_l2_rms'] for r in group]);rates[str(p)]=(np.log(values[:-1]/values[1:])/np.log(2)).tolist()
    control=(np.abs(np.array(records[-2]['final']['conservative_l2_rms'])-np.array(records[-1]['final']['conservative_l2_rms']))/np.array(records[-1]['final']['conservative_l2_rms'])).tolist()
    checks={'p2_finest_component_orders_at_least_2_5':min(rates['2'][-1])>=2.5,'p3_finest_component_orders_at_least_3_5':min(rates['3'][-1])>=3.5,'finest_halfstep_changes_below_one_percent':max(control)<.01}
    summary={'passed':all(checks.values()),'checks':checks,'records':records,'rates':rates,'halfdt_relative_change':control,'scope':'planar subsonic Ringleb, exact initialization and point exterior states, fixed-time unforced Euler accuracy'}
    (results/'assessment.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
    if not summary['passed']:raise SystemExit('Ringleb convergence criteria FAILED; see assessment.json')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare','check']);p.add_argument('--source',type=Path,required=True);p.add_argument('--results',type=Path,required=True);a=p.parse_args()
    if a.action=='prepare':prepare(a.source.resolve(),a.results.resolve())
    else:check(a.results.resolve())
