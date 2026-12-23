#!/usr/bin/env python3
"""Body-force-driven exact Hagen–Poiseuille profile with viscous heating."""
import argparse,json
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import meshio
import annular_couette_test as annular


def exact(radius):
    velocity=1.-radius**2
    temperature=1.+.72/14.*(1.-radius**4)
    density=1./temperature
    state=np.column_stack((density,density*velocity,np.zeros_like(radius),2.5+.5*density*velocity**2))
    return state,velocity,temperature


def prepare(source,results):
    # Reuse the same radial-refinement/time-control settings and rectangular grids.
    # Replace the annular geometry, boundaries, initial field and driving physics.
    annular.prepare(source,results)
    radius=np.linspace(0.,1.,65537)
    _,velocity,temperature=exact(radius)
    profile=results/'exact-profile.dat'
    with profile.open('w') as f:
        f.write(f'{len(radius)} 1\n')
        for r,u,t in zip(radius,velocity,temperature):f.write(f'{r:.17g} 0 {t:.17g} {u:.17g} 0 0\n')
    for record in json.loads((results/'cases.json').read_text()):
        case=results/record['name'];mesh=meshio.read(case/'mesh.msh');mesh.points[:,1]-=1.
        mesh.field_data['axis']=mesh.field_data.pop('inner')
        mesh.field_data['wall']=mesh.field_data.pop('outer')
        meshio.write(case/'mesh.msh',mesh,file_format='gmsh22',binary=False)
        path=case/'config.json';config=json.loads(path.read_text());runtime=config['runTime']
        runtime['conditions']['initial_conditions']={'signature':0,'function':'PipePoiseuilleIC'}
        boundary=runtime['conditions']['boundary_conditions']
        boundary.pop('inner');boundary['axis']={'type':'axis'}
        boundary['wall']=boundary.pop('outer')
        runtime['sources']=[{'type':'constant-force','force':[.04,0.]}]
        path.write_text(json.dumps(config,indent=2)+'\n')


def errors(file):
    record=annular.errors(file,reference=exact,wall_radii=(0.,1.),wall_reference=lambda r:(-.02*r,.01*r**3))
    record['axis_unprojected_primitive_gradient']=record['wall_diagnostics'].pop('inner')
    return record


def check(results):
    records=[]
    for case in json.loads((results/'cases.json').read_text()):
        folder=results/case['name'];log=(folder/'run.log').read_text()
        if 'Simulation is Axisymmetric' not in log or 'FlowModel: NavierStokes' not in log:raise ValueError('Expected axisymmetric CNS')
        series=list(folder.rglob('ParaView.pvd'))
        if len(series)!=1:raise ValueError('Expected one PVD')
        data=ET.parse(series[0]).getroot().findall('.//DataSet')
        if abs(float(data[-1].attrib['timestep'])-.1)>1e-10:raise ValueError('Incomplete run')
        first=errors(series[0].parent/data[0].attrib['file']);last=errors(series[0].parent/data[-1].attrib['file'])
        if abs(last['volume']-np.pi)>1e-11:raise ValueError('Wrong physical pipe volume')
        last['flow_rate_relative_error']=abs(last['volume_flow']/(np.pi/2)-1.)
        last['wall_force_balance_relative_error']=abs(last['wall_diagnostics']['outer']['tau_zr']/(-.02)-1.)
        last['wall_heat_balance_relative_error']=abs(last['wall_diagnostics']['outer']['radial_heat_flux']/.01-1.)
        records.append({**case,'initial':first,'final':last})
    rates={key:[float(np.log(records[i]['final'][key]/records[i+1]['final'][key])/np.log(2)) for i in range(3)] for key in ['velocity_l2_rms','temperature_l2_rms']}
    rates['conservative_l2_rms']=(np.log(np.array([x['final']['conservative_l2_rms'] for x in records[:3]])/np.array([x['final']['conservative_l2_rms'] for x in records[1:4]]))/np.log(2)).tolist()
    control={key:abs(records[3]['final'][key]-records[4]['final'][key])/records[4]['final'][key] for key in ['velocity_l2_rms','temperature_l2_rms']}
    control['conservative_l2_rms']=(np.abs(np.array(records[3]['final']['conservative_l2_rms'])-np.array(records[4]['final']['conservative_l2_rms']))/np.array(records[4]['final']['conservative_l2_rms'])).tolist()
    final=records[3]['final']
    checks={'velocity_finest_order_at_least_2_5':rates['velocity_l2_rms'][-1]>=2.5,
            'temperature_finest_order_at_least_2_5':rates['temperature_l2_rms'][-1]>=2.5,
            'nonzero_conservative_finest_orders_at_least_2_5':all(rates['conservative_l2_rms'][-1][q]>=2.5 for q in [0,1,3]),
            'temporal_error_control_below_one_percent':max(control['velocity_l2_rms'],control['temperature_l2_rms'],*control['conservative_l2_rms'])<.01,
            'finest_axis_velocity_below_1e_6':final['axis_radial_velocity_linf']<1e-6,
            'finest_flow_rate_error_below_1e_4':final['flow_rate_relative_error']<1e-4,
            'finest_force_and_heat_balance_below_one_percent':max(final['wall_force_balance_relative_error'],final['wall_heat_balance_relative_error'])<.01}
    summary={'passed':all(checks.values()),'checks':checks,'records':records,'rates':rates,'halfdt_relative_change':control,
             'exact':{'volume_flow':float(np.pi/2),'wall_tau_zr':-.02,'wall_radial_heat_flux':.01,'axis_temperature':1+.72/14},
             'scope':'body-force-driven constant-pressure compressible pipe, exact initialization, fixed-time accuracy; not literal inlet-to-outlet pressure-drop or startup-to-steady verification'}
    (results/'assessment.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
    if not summary['passed']:raise SystemExit('Pipe convergence criteria FAILED; see assessment.json')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare','check']);p.add_argument('--source',type=Path,required=True);p.add_argument('--results',type=Path,required=True);a=p.parse_args()
    if a.action=='prepare':prepare(a.source.resolve(),a.results.resolve())
    else:check(a.results.resolve())
