"""Check nodal physical initialization and restart in the actual executable."""
import argparse
import copy
import json
from pathlib import Path
import shutil
import subprocess
import numpy as np
from fluid_domain_integration_test import write_parent, read_state
from integration_support import work_directory, run_simulation


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,required=True)
    parser.add_argument('--executable',type=Path,required=True)
    parser.add_argument('--device',default='cpu')
    args=parser.parse_args()
    records=[]
    with work_directory(prefix='sampled-initialization-') as folder:
        root=Path(folder);mesh=root/'parent.msh';write_parent(mesh)
        runtime=dict(order=2,dim=2,num_equations=4,precision=17,mesh_file=str(mesh),use_nc_mesh=False,
                     fluid_domain={'attributes':[1],'cut_boundary_name':'Wall'},
                     visualization={'enabled':False},checkpoint={'enabled':True,'step_interval':1},
                     nancheck=True,nancheck_steps=1,clock_simulation=False,variable_dt=False,
                     dt=1e-12,final_time=1e-12,nsteps_max=1,print_interval=1,cfl_check_interval=1,
                     flow_model='euler',gas_model='cpg',gamma=1.4,R_gas=287.05,
                     numerical_flux='LFR',ode_solver='RK4',
                     conditions={'initial_conditions':{'sampled_state':{'file':'samples.json'}},
                                 'boundary_conditions':{'Wall':{'type':'slip'}}})
        config={'compileTime':{'AXISYMMETRIC':True},'runTime':runtime}
        path=root/'base.json';path.write_text(json.dumps(config))
        subprocess.run([str(args.executable.parent/'initial_state_nodes'),str(mesh),str(path),str(root/'nodes.json')],check=True)
        xy=np.asarray(json.loads((root/'nodes.json').read_text())['points'])
        z,r=xy.T;p=10000+1000*z;temperature=300+10*r;uz=2*z;ur=-r
        density=p/(287.05*temperature)
        expected=np.array([density,density*uz,density*ur,
                           density*(287.05*temperature/.4+.5*(uz*uz+ur*ur))])
        samples=dict(thermodynamics='pressure_temperature',samples=np.column_stack([xy,p,temperature,uz,ur]).tolist())
        for ranks in [1,2]:
            (root/'samples.json').write_text(json.dumps(samples))
            output=root/f'run-{ranks}';output.mkdir()
            case=copy.deepcopy(config);case['runTime']['output_file_path']=str(output)
            path=root/f'case-{ranks}.json';path.write_text(json.dumps(case))
            result=run_simulation(args.executable,path,ranks,args.device)
            if result.returncode:raise RuntimeError(result.stdout)
            values=[]
            for rank in range(ranks):
                state,count=read_state(output/f'Checkpoints/Cycle0/checkpoint_cycle_0.{rank:08d}.chk')
                values.append(np.asarray(state).reshape(4,count))
            observed=np.concatenate(values,axis=1)
            np.testing.assert_allclose(observed,expected,rtol=1e-12,atol=1e-12)
            # Restart must use the conserved checkpoint, even if the IC file is gone.
            (root/'samples.json').unlink()
            resumed=root/f'restart-{ranks}'
            shutil.copytree(output/'Checkpoints/Cycle0',resumed/'Checkpoints/Cycle0')
            case['runTime']['output_file_path']=str(resumed)
            case['runTime']['checkpoint']['restart_cycle']=0
            path=root/f'restart-{ranks}.json';path.write_text(json.dumps(case))
            result=run_simulation(args.executable,path,ranks,args.device)
            if result.returncode:raise RuntimeError(result.stdout)
            for rank in range(ranks):
                name=f'Checkpoints/Cycle1/checkpoint_cycle_1.{rank:08d}.chk'
                if (output/name).read_bytes()!=(resumed/name).read_bytes():
                    raise AssertionError('Restart from imported state changed conserved evolution')
            records.append(dict(ranks=ranks,maximum_initial_difference=float(np.max(np.abs(observed-expected))),restart_exact=True))
    Path('sampled-initialization-results.json').write_text(json.dumps(dict(status='PASS',device=args.device,records=records),indent=2)+'\n')
    print('PASS: physical node import, analytic conserved energy, MPI ownership and restart without IC file')


if __name__=='__main__':main()
