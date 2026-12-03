#!/usr/bin/env python3
"""Axisymmetric Euler/CNS MMS with parity-regular nonzero geometric sources."""
import argparse,csv,json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import meshio
import pyvista as pv
from ringleb_test import nodes


def exact(z,r):
    z,r=np.broadcast_arrays(z,r)
    C=np.cos(np.pi*r);c=np.cos(2*np.pi*z);s=np.sin(2*np.pi*z)
    rho=1+.1*C*c;u=.3*(1+.2*C*c);v=.07*r*C*s;p=1/1.4+.05*C*s
    U=np.stack((rho,rho*u,rho*v,p/.4+.5*rho*(u*u+v*v)),axis=-1)
    return U,p,p/rho,u,v


def write_case(source,results,model,degree,n,rmin=0.,halfdt=False):
    region='axis' if rmin==0 else 'annulus'
    name=f'{model}-{region}-p{degree}-n{n}'+('-halfdt' if halfdt else '')
    case=results/name;case.mkdir(parents=True,exist_ok=True)
    dt=.0005*4/n/(2 if halfdt else 1)
    vertex=lambda i,j:i+(n+1)*j
    points=np.array([[i/n,rmin+(1-rmin)*j/n,0] for j in range(n+1) for i in range(n+1)])
    edges=[];tags=[]
    for tag,pairs in [(1,[(vertex(i,0),vertex(i+1,0)) for i in range(n)]),(2,[(vertex(n,j),vertex(n,j+1)) for j in range(n)]),(3,[(vertex(i+1,n),vertex(i,n)) for i in range(n)]),(4,[(vertex(0,j+1),vertex(0,j)) for j in range(n)])]:edges.extend(pairs);tags.extend([tag]*len(pairs))
    quads=np.array([[vertex(i,j),vertex(i+1,j),vertex(i+1,j+1),vertex(i,j+1)] for j in range(n) for i in range(n)])
    mesh=meshio.Mesh(points,[('line',np.array(edges)),('quad',quads)],cell_data={key:[np.array(tags),np.full(len(quads),5)] for key in ['gmsh:physical','gmsh:geometrical']},field_data={key:np.array(value) for key,value in {'bottom':[1,1],'right':[2,1],'outer':[3,1],'left':[4,1],'fluid':[5,2]}.items()})
    mesh_file=case/'mesh.msh';meshio.write(mesh_file,mesh,file_format='gmsh22',binary=False)
    positions=np.unique(np.round(np.concatenate([(i+(nodes(degree)+1)/2)/n for i in range(n)]),14))
    radii=rmin+(1-rmin)*positions
    boundary=np.unique(np.array([[z,r] for z in positions for r in [rmin,1.]]+[[z,r] for z in [0.,1.] for r in radii]),axis=0)
    _,p,T,u,v=exact(boundary[:,0],boundary[:,1]);table=case/'boundary.dat'
    with table.open('w') as f:
        f.write(f'{len(boundary)} 2\n')
        for xy,pp,tt,uu,vv in zip(boundary,p,T,u,v):f.write(' '.join(f'{value:.17g}' for value in [*xy,pp,tt,uu,vv])+'\n')
    config=json.loads((source/'TestCases/Axisymmetric/NavierStokes/UniformFlow/config.json').read_text())
    config['compileTime']['PARABOLIC']=model=='cns'
    runtime=config['runTime'];runtime.update(mesh_file=str(mesh_file.resolve()),output_file_path=str(case.resolve()),flow_model='navier-stokes' if model=='cns' else 'euler',gas_model='cpg',R_gas=1.,gamma=1.4,mu=.01,Pr=.72,order=degree,alpha_max=0.,variable_dt=False,dt=dt,final_time=.1,nsteps_max=round(.1/dt)+2,ode_solver='RK4',visualize=True,paraview=True,visit=False,vis_steps=1000000,initial_save_dt=.1,refined_save_dt=.1,print_interval=1000,nancheck_steps=1,visualization={'mesh_mode':'gll_subcells','fields':['density','velocity','pressure','temperature','specific_total_energy']})
    runtime['sources']=[{'type':'axisymmetric-cns-mms' if model=='cns' else 'axisymmetric-euler-mms'}]
    bcs={name:{'type':'point-exterior-state','file':str(table.resolve()),'tolerance':1e-12} for name in ['bottom','right','outer','left']}
    if rmin==0:bcs['bottom']={'type':'axis'}
    runtime['conditions']={'initial_conditions':{'signature':0,'function':'AxisymmetricCNSMMS'},'boundary_conditions':bcs}
    (case/'config.json').write_text(json.dumps(config,indent=2)+'\n')
    return {'name':name,'model':model,'degree':degree,'cells_per_direction':n,'rmin':rmin,'dt':dt}


def prepare(source,results,qualification=False):
    results.mkdir(parents=True,exist_ok=True)
    if qualification:
        cases=[write_case(source,results,model,2,4,rmin) for rmin in [.25,0.] for model in ['euler','cns']]
    else:
        cases=[write_case(source,results,'cns',p,n) for p in [2,3] for n in [4,8,16,32]]
        cases.append(write_case(source,results,'cns',3,32,halfdt=True))
    (results/'cases.json').write_text(json.dumps(cases,indent=2)+'\n')


def errors(file,degree,rmin):
    mesh=pv.read(file);d=degree+1;n=len(mesh.points)//(d*d)
    xy=np.asarray(mesh.points)[:,:2].reshape(n,d,d,2)
    rho=np.asarray(mesh['Density']);vel=np.asarray(mesh['Velocity']);e=np.asarray(mesh['Specific Total Energy']);p=np.asarray(mesh['Pressure'])
    state=np.column_stack((rho,rho*vel[:,0],rho*vel[:,1],rho*e)).reshape(n,d,d,4)
    if not np.isfinite(state).all() or min(rho.min(),p.min())<=0:raise ValueError('Nonphysical saved state')
    q,w=np.polynomial.legendre.leggauss(degree+4);grid=nodes(degree)
    L=np.array([[np.prod([(x-grid[k])/(grid[j]-grid[k]) for k in range(d) if k!=j]) for j in range(d)] for x in q])
    numerical=np.einsum('nyxc,ay,bx->nabc',state,L,L)
    hz=xy[:,0,-1,0]-xy[:,0,0,0];hr=xy[:,-1,0,1]-xy[:,0,0,1]
    z=xy[:,0,0,0,None,None]+hz[:,None,None]*(q[None,None,:]+1)/2
    r=xy[:,0,0,1,None,None]+hr[:,None,None]*(q[None,:,None]+1)/2
    reference,pressure,T,u,v=exact(z,r)
    measure=hz[:,None,None]*hr[:,None,None]/4*w[None,:,None]*w[None,None,:]*2*np.pi*r
    volume=np.sum(measure)
    if abs(volume-np.pi*(1-rmin*rmin))>1e-11:raise ValueError('Incorrect cylindrical volume')
    delta=numerical-reference
    l2=np.sqrt(np.sum(measure[:,:,:,None]*delta**2,axis=(0,1,2))/volume)
    kinetic=.5*np.sum(numerical[:,:,:,1:3]**2,axis=-1)/numerical[:,:,:,0]
    pn=.4*(numerical[:,:,:,3]-kinetic);Tn=pn/numerical[:,:,:,0]
    if min(numerical[:,:,:,0].min(),pn.min())<=0:raise ValueError('Nonphysical reconstructed state')
    temperature=float(np.sqrt(np.sum(measure*(Tn-T)**2)/volume))
    axis=np.abs(np.asarray(mesh.points)[:,1])<=1e-12
    exact_nodes=exact(np.asarray(mesh.points)[:,0],np.asarray(mesh.points)[:,1])[0]
    nodal_state=state.reshape(-1,4)
    scales=np.array([1.,.3,.3,(1/1.4)/.4+.045])
    return {'conservative_l2_rms':l2.tolist(),'normalized_l2_rms':(l2/scales).tolist(),
            'normalized_nodal_linf':np.max(abs((nodal_state-exact_nodes)/scales),axis=0).tolist(),
            'temperature_l2_rms':temperature,'axis_max_abs_ur_over_Uz0':float(np.max(abs(vel[axis,1]))/.3) if np.any(axis) else None,'volume':float(volume)}


def check(results,qualification=False):
    records=[]
    for row in json.loads((results/'cases.json').read_text()):
        case=results/row['name'];log=(case/'run.log').read_text()
        expected='NavierStokes' if row['model']=='cns' else 'Euler'
        if 'Simulation is Axisymmetric' not in log or f'FlowModel: {expected}' not in log:raise ValueError('Runtime geometry/model mismatch')
        series=list(case.rglob('ParaView.pvd'))
        if len(series)!=1:raise ValueError('Missing PVD')
        data=ET.parse(series[0]).getroot().findall('.//DataSet')
        if abs(float(data[-1].attrib['timestep'])-.1)>1e-10:raise ValueError('Incomplete run')
        records.append({**row,'initial':errors(series[0].parent/data[0].attrib['file'],row['degree'],row['rmin']),'final':errors(series[0].parent/data[-1].attrib['file'],row['degree'],row['rmin'])})
    if qualification:
        summary={'passed':all(max(x['final']['normalized_l2_rms'])<.1 for x in records),'records':records,'scope':'qualification only; not convergence evidence'}
    else:
        rates={}
        for p in [2,3]:
            group=[x for x in records if x['degree']==p and 'halfdt' not in x['name']]
            values=np.array([x['final']['conservative_l2_rms'] for x in group]);rates[str(p)]=(np.log(values[:-1]/values[1:])/np.log(2)).tolist()
        control=(abs(np.array(records[-2]['final']['conservative_l2_rms'])-np.array(records[-1]['final']['conservative_l2_rms']))/np.array(records[-1]['final']['conservative_l2_rms'])).tolist()
        checks={'p2_finest_component_rates_at_least_2_5':min(rates['2'][-1])>=2.5,'p3_finest_component_rates_at_least_3_5':min(rates['3'][-1])>=3.5,'finest_halfstep_changes_below_one_percent':max(control)<.01,'finest_p3_axis_velocity_below_1e_6_Uz0':records[-2]['final']['axis_max_abs_ur_over_Uz0']<1e-6}
        summary={'passed':all(checks.values()),'checks':checks,'records':records,'rates':rates,'halfdt_relative_change':control,'scope':'axis-inclusive constant-transport CNS MMS; physical cylindrical norms'}
    (results/'assessment.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
    if not summary['passed']:raise SystemExit('Axisymmetric MMS criteria FAILED; see assessment.json')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare','check']);p.add_argument('--source',type=Path,required=True);p.add_argument('--results',type=Path,required=True);p.add_argument('--qualification',action='store_true');a=p.parse_args()
    if a.action=='prepare':prepare(a.source.resolve(),a.results.resolve(),a.qualification)
    else:check(a.results.resolve(),a.qualification)
