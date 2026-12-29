#!/usr/bin/env python3
"""Independently check boundary-change norms and resolution-error cancellation."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from compare_px_snapshot_domain import stability, evaluate
from compare_px_em_study import COLUMNS


class DomainTests(unittest.TestCase):
    def test_common_mesh_error_cancels_and_domain_error_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            cases=[dict(id=name,uniform_refinements=level) for name,level in [('e0',0),('e1',1),('g1',1)]]
            study=dict(em=dict(relative_change=.01,physical_sample_match_m=1e-12,relative_partition_agreement=1e-8,
                               domain_study=dict(cases=cases,comparisons=[dict(name='radial',base=['b0','b1'],expanded=['e0','e1'])],
                                                 exterior_refinement=['e1','g1'],mpi_control='e0')),
                       acceptance=dict(conductivity_relative_L2_error=.01))
            def write(name,value,axial=None,radial=None):
                path=root/name
                path.mkdir(parents=True,exist_ok=True)
                a=np.ones((2,14));a[:,0]=[0,1];a[:,1]=0;a[:,4]=[1,3];a[:,5:]=value
                if axial is not None:a[:,12]=axial
                if radial is not None:a[:,13]=radial
                for mode in ('current','power'):
                    header=dict(format_version=1,columns=COLUMNS,rows=2,dtype='<f8')
                    (path/f'{mode}-rank-0.samples').write_bytes((json.dumps(header)+'\n').encode()+a.astype('<f8').tobytes())
                (path/'summary.json').write_text(json.dumps(dict(modes={mode:dict(power_W=80.,coil_current_A=-10.,material_projection_L2_error=0.) for mode in ('current','power')})))
            # Coarse meshes have a common +0.1 error. The boundary contributes
            # +0.002 at either resolution, so its resolution discrepancy is zero.
            for name,value in [('b0',1.1),('b1',1.),('e0',1.102),('e1',1.002),('g1',1.002)]:
                write(name+'/solution',value)
            write('e0/solution-mpi2',1.102)
            result=evaluate(root,study)
            self.assertEqual(result['status'],'PASS')
            self.assertLess(result['comparisons']['radial']['maximum_stability_relative_change'],1e-14)
            self.assertAlmostEqual(result['comparisons']['radial']['fine']['power']['heating'],.002/1.002,places=14)
            write('e0/solution',1.5)
            self.assertEqual(evaluate(root,study)['status'],'FAIL')
            # Both resolutions now show the same large boundary effect.
            write('e0/solution',2.1);write('e0/solution-mpi2',2.1)
            write('e1/solution',2.);write('g1/solution',2.)
            result=evaluate(root,study)
            self.assertEqual(result['comparisons']['radial']['source_goal_status'],'FAIL')
            self.assertEqual(result['status'],'FAIL')
            # A large radial component must not hide a three-percent change
            # in the smaller axial component.
            for name in ('b0','b1'):
                write(name+'/solution',1.,axial=1.,radial=1000.)
            for name in ('e0','e1','g1'):
                write(name+'/solution',1.,axial=1.03,radial=1000.)
            write('e0/solution-mpi2',1.,axial=1.03,radial=1000.)
            result=evaluate(root,study)
            metrics=result['comparisons']['radial']['fine']['power']
            self.assertLess(metrics['force'],.01)
            self.assertGreater(metrics['axial_force'],.01)
            self.assertEqual(result['comparisons']['radial']['source_goal_status'],'FAIL')
            self.assertEqual(result['status'],'FAIL')


if __name__=='__main__':unittest.main()
