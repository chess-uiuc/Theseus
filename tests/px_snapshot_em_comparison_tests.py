#!/usr/bin/env python3
"""Verify mesh/partition/material gates reject independently constructed errors."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from compare_px_snapshot_em import evaluate
from compare_px_em_study import COLUMNS


class ComparisonTests(unittest.TestCase):
    def test_rejects_redistributed_heat_at_equal_integrated_power(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory=Path(tmp)
            settings=dict(em=dict(cases=[dict(id='coarse'),dict(id='fine')],physical_sample_match_m=1e-12,
                                  relative_change=.01,relative_partition_agreement=1e-8),
                          acceptance=dict(conductivity_relative_L2_error=.01))
            samples=np.ones((2,14));samples[:,0]=[0,1];samples[:,1]=0;samples[:,4]=[1,3]
            def write(path,data):
                header=dict(format_version=1,columns=COLUMNS,rows=2,dtype='<f8')
                path.write_bytes((json.dumps(header)+'\n').encode()+data.astype('<f8').tobytes())
            summary=dict(modes={mode:dict(power_W=80.,coil_current_A=-10.,material_projection_L2_error=0.) for mode in ('current','power')})
            for name in ('coarse/solution','fine/solution','coarse/solution-mpi2'):
                path=directory/name;path.mkdir(parents=True)
                (path/'summary.json').write_text(json.dumps(summary))
                for mode in ('current','power'):
                    write(path/f'{mode}-rank-0.samples',samples)
            self.assertEqual(evaluate(directory,settings)['status'],'PASS')
            wrong=samples.copy();wrong[0,11]+=3;wrong[1,11]-=1
            self.assertEqual(np.dot(wrong[:,4],wrong[:,11]),np.dot(samples[:,4],samples[:,11]))
            target=directory/'fine/solution/power-rank-0.samples';write(target,wrong)
            self.assertEqual(evaluate(directory,settings)['status'],'FAIL')
            write(target,samples)
            path=directory/'fine/solution/summary.json'
            summary['modes']['power']['material_projection_L2_error']=.1
            path.write_text(json.dumps(summary))
            self.assertEqual(evaluate(directory,settings)['status'],'FAIL')
            summary['modes']['power']['material_projection_L2_error']=0.
            path.write_text(json.dumps(summary))
            wrong=samples.copy();wrong[0,5]+=1
            write(directory/'coarse/solution-mpi2/current-rank-0.samples',wrong)
            self.assertEqual(evaluate(directory,settings)['status'],'FAIL')


if __name__=='__main__':unittest.main()
