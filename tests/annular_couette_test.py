#!/usr/bin/env python3
"""Unforced exact axial annular Couette refinement, including viscous heating."""
import argparse,json,math,csv
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import meshio
import pyvista as pv


def exact(radius):
    fraction = np.log(radius) / np.log(2.)
    velocity = 1. - fraction
    temperature = 1. + .72 / 7. * fraction * (1. - fraction)
    density = 1. / temperature
    state = np.column_stack((density, density*velocity, np.zeros_like(radius), 2.5+.5*density*velocity**2))
    return state, velocity, temperature


def prepare(source, results):
    results.mkdir(parents=True,exist_ok=True)
    radius=np.linspace(1.,2.,65537)
    _,speed,temperature=exact(radius)
    profile=results/'exact-profile.dat'
    with profile.open('w') as f:
        f.write(f'{len(radius)} 1\n')
        for r,u,t in zip(radius,speed,temperature):f.write(f'{r:.17g} 0 {t:.17g} {u:.17g} 0 0\n')
    base=json.loads((source/'TestCases/Axisymmetric/NavierStokes/UniformFlow/config.json').read_text())
    cases=[]
    for nr,dt,name in [(8,.001,'n8'),(16,.0005,'n16'),(32,.00025,'n32'),(64,.0000625,'n64'),(64,.00003125,'n64-halfdt')]:
        case=results/name;case.mkdir(exist_ok=True);nz=4
        points=np.array([[i/nz,1+j/nr,0] for j in range(nr+1) for i in range(nz+1)])
        node=lambda i,j:i+(nz+1)*j
        lines=[];tags=[]
        for tag,pairs in [(1,[(node(i,0),node(i+1,0)) for i in range(nz)]),(2,[(node(nz,j),node(nz,j+1)) for j in range(nr)]),(3,[(node(i+1,nr),node(i,nr)) for i in range(nz)]),(4,[(node(0,j+1),node(0,j)) for j in range(nr)])]:
            lines.extend(pairs);tags.extend([tag]*len(pairs))
        cells=np.array([[node(i,j),node(i+1,j),node(i+1,j+1),node(i,j+1)] for j in range(nr) for i in range(nz)])
        mesh=meshio.Mesh(points,[('line',np.array(lines)),('quad',cells)],cell_data={key:[np.array(tags),np.full(len(cells),5)] for key in ['gmsh:physical','gmsh:geometrical']},field_data={key:np.array(value) for key,value in {'inner':[1,1],'right':[2,1],'outer':[3,1],'left':[4,1],'fluid':[5,2]}.items()})
        mesh_file=case/'mesh.msh';meshio.write(mesh_file,mesh,file_format='gmsh22',binary=False)
        config=json.loads(json.dumps(base));runtime=config['runTime']
        runtime.update(mesh_file=str(mesh_file.resolve()),output_file_path=str(case.resolve()),flow_model='cns',gas_model='cpg',gamma=1.4,R_gas=1.,mu=.01,Pr=.72,order=2,alpha_max=0.,variable_dt=False,dt=dt,final_time=.1,nsteps_max=round(.1/dt)+2,visualize=True,paraview=True,visit=False,initial_save_dt=.1,refined_save_dt=.1,vis_steps=1000000,print_interval=1000,nancheck_steps=1,visualization={'mesh_mode':'gll_subcells','fields':['density','velocity','pressure','temperature','specific_total_energy']})
        wall=lambda speed:{'type':'no-slip-isothermal','velocity':{'value':[speed,0.]},'temperature':{'value':1.}}
        boundary={'inner':wall(1.),'outer':wall(0.)}
        for end in ['left','right']:boundary[end]={'type':'cpg-radial-profile','file':str(profile.resolve()),'flag':0,'pressure':1.}
        runtime['conditions']={'initial_conditions':{'signature':5,'function':'AnnularCouetteIC','params':{'x1':1.,'x2':2.,'x3':1.,'x4':0.,'x5':1.}},'boundary_conditions':boundary}
        (case/'config.json').write_text(json.dumps(config,indent=2)+'\n');cases.append({'name':name,'radial_cells':nr,'dt':dt})
    (results/'cases.json').write_text(json.dumps(cases,indent=2)+'\n')


def errors(file, reference=exact, wall_radii=(1., 2.), wall_reference=None):
    mesh=pv.read(file);points=np.asarray(mesh.points);n=len(points)//9
    if len(points)!=9*n:raise ValueError('Expected P2 GLL traces')
    xy=points[:,:2].reshape(n,3,3,2)
    rho=np.asarray(mesh['Density']);v=np.asarray(mesh['Velocity']);energy=np.asarray(mesh['Specific Total Energy']);T=np.asarray(mesh['Temperature'])
    state=np.column_stack((rho,rho*v[:,0],rho*v[:,1],rho*energy)).reshape(n,3,3,4)
    temperature=T.reshape(n,3,3)
    if not np.isfinite(state).all() or min(rho.min(),T.min(),np.asarray(mesh['Pressure']).min())<=0:raise ValueError('Nonfinite/nonpositive state')
    hz=xy[:,0,2,0]-xy[:,0,0,0];hr=xy[:,2,0,1]-xy[:,0,0,1]
    if np.any(hz<=0) or np.any(hr<=0):raise ValueError('Unexpected parent point ordering')
    integral=np.zeros(4);u_integral=0.;t_integral=0.;volume=0.;flow=0.;mass_flow=0.
    q,w=np.polynomial.legendre.leggauss(6)
    shape=lambda x:np.array([x*(x-1)/2,1-x*x,x*(x+1)/2])
    for z,wz in zip(q,w):
        for r,wr in zip(q,w):
            radius=xy[:,0,0,1]+(r+1)*hr/2
            exact_state,u,t=reference(radius)
            numerical=np.einsum('nrzc,r,z->nc',state,shape(r),shape(z))
            kinetic_energy = .5 * (numerical[:,1]**2 + numerical[:,2]**2) / numerical[:,0]
            numerical_temperature = .4 * (numerical[:,3] - kinetic_energy) / numerical[:,0]
            measure=wz*wr*2*np.pi*radius*hz*hr/4
            integral+=np.sum(measure[:,None]*(numerical-exact_state)**2,axis=0)
            u_integral+=np.sum(measure*(numerical[:,1]/numerical[:,0]-u)**2)
            t_integral+=np.sum(measure*(numerical_temperature-t)**2)
            volume+=np.sum(measure)
            flow+=np.sum(measure*numerical[:,1]/numerical[:,0])
            mass_flow+=np.sum(measure*numerical[:,1])
    axial_length = float(np.ptp(points[:,0]))
    wall_diagnostics = {}
    axial_weights = np.array([1/6, 2/3, 1/6])
    for name, radius, derivative in [('inner', wall_radii[0], np.array([-1.5, 2., -.5])),
                                      ('outer', wall_radii[1], np.array([.5, -2., 1.5]))]:
        boundary = np.isclose(xy[:,0,0,1] if name == 'inner' else xy[:,2,0,1], radius)
        velocity = v[:,0].reshape(n,3,3)
        du = np.einsum('nrz,r,z->n', velocity, derivative, axial_weights) * 2 / hr
        dT = np.einsum('nrz,r,z->n', temperature, derivative, axial_weights) * 2 / hr
        shear = float(.01 * np.sum(du[boundary] * hz[boundary]) / axial_length)
        heat = float(-.01 * 3.5 / .72 * np.sum(dT[boundary] * hz[boundary]) / axial_length)
        exact_shear, exact_heat = wall_reference(radius) if wall_reference else (-.01/(radius*np.log(2.)), (-1 if name == 'inner' else 1)*.005/(radius*np.log(2.)))
        wall_diagnostics[name] = {'tau_zr': shear, 'exact_tau_zr': exact_shear,
                                  'radial_heat_flux': heat, 'exact_radial_heat_flux': exact_heat}
    axis = np.abs(points[:,1]) <= 1e-12
    axis_velocity = float(np.max(abs(v[axis,1]))) if np.any(axis) else None
    return {'axis_radial_velocity_linf': axis_velocity, 'axial_length': axial_length, 'volume_flow': float(flow/axial_length), 'mass_flow': float(mass_flow/axial_length), 'wall_diagnostics': wall_diagnostics, 'conservative_l2_rms':np.sqrt(integral/volume).tolist(),'velocity_l2_rms':float(np.sqrt(u_integral/volume)),'temperature_l2_rms':float(np.sqrt(t_integral/volume)),'radial_velocity_linf':float(np.max(abs(v[:,1]))),'pressure_linf':float(np.max(abs(np.asarray(mesh['Pressure'])-1.))),'temperature_max':float(T.max()),'volume':float(volume)}


def check(results):
    records=[]
    for case in json.loads((results/'cases.json').read_text()):
        folder=results/case['name']
        log = (folder/'run.log').read_text()
        if 'Simulation is Axisymmetric' not in log or 'FlowModel: NavierStokes' not in log:
            raise ValueError('Expected axisymmetric CNS runtime')
        series=list(folder.rglob('ParaView.pvd'))
        if len(series)!=1:raise ValueError(f'{folder}: missing/ambiguous PVD')
        datasets=ET.parse(series[0]).getroot().findall('.//DataSet')
        if abs(float(datasets[-1].attrib['timestep'])-.1)>1e-10:raise ValueError('Incomplete integration')
        first=errors(series[0].parent/datasets[0].attrib['file']);last=errors(series[0].parent/datasets[-1].attrib['file'])
        records.append({**case,'initial':first,'final':last})
    rates={}
    for key in ['velocity_l2_rms','temperature_l2_rms']:
        rates[key]=[float(np.log(records[i]['final'][key]/records[i+1]['final'][key])/np.log(2)) for i in range(3)]
    rates['conservative_l2_rms']=(np.log(np.array([r['final']['conservative_l2_rms'] for r in records[:3]])/np.array([r['final']['conservative_l2_rms'] for r in records[1:4]]))/np.log(2)).tolist()
    control={key:abs(records[3]['final'][key]-records[4]['final'][key])/records[4]['final'][key] for key in ['velocity_l2_rms','temperature_l2_rms']}
    control['conservative_l2_rms'] = (np.abs(np.array(records[3]['final']['conservative_l2_rms']) - np.array(records[4]['final']['conservative_l2_rms'])) / np.array(records[4]['final']['conservative_l2_rms'])).tolist()
    checks = {
        'velocity_finest_rate_at_least_2_5': rates['velocity_l2_rms'][-1] >= 2.5,
        'temperature_finest_rate_at_least_2_5': rates['temperature_l2_rms'][-1] >= 2.5,
        'nonzero_conservative_components_finest_rate_at_least_2_5': all(rates['conservative_l2_rms'][-1][q] >= 2.5 for q in [0,1,3]),
        'temporal_control_below_one_percent': max(control['velocity_l2_rms'], control['temperature_l2_rms'], *control['conservative_l2_rms']) < .01,
        'finest_velocity_and_temperature_error_below_1e_4': max(records[3]['final'][key] for key in ['velocity_l2_rms','temperature_l2_rms']) < 1e-4,
        'radial_velocity_decreases_on_last_two_refinements': all(records[i+1]['final']['radial_velocity_linf'] < records[i]['final']['radial_velocity_linf'] for i in [1,2])
    }
    summary={'passed': all(checks.values()), 'checks': checks, 'records':records,'rates':rates,'halfdt_relative_change':control,'interpretation':'fixed-time preservation/evolution of a known exact steady solution; not a startup-to-steady claim'}
    (results/'assessment.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
    if not summary['passed']:raise SystemExit('Annular Couette convergence criteria FAILED; see assessment.json')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('action',choices=['prepare','check']);parser.add_argument('--source',type=Path,required=True);parser.add_argument('--results',type=Path,required=True);a=parser.parse_args()
    if a.action=='prepare':prepare(a.source.resolve(),a.results.resolve())
    else:check(a.results.resolve())
