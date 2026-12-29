#!/usr/bin/env python3
"""Independent physical norms and malformed-input tests for the PX study reader."""
import json
from pathlib import Path
import tempfile
import unittest
import numpy as np
from compare_px_em_study import COLUMNS,compare_samples,read_samples,evaluate


class SamplesTests(unittest.TestCase):
    def sample(self):
        a=np.zeros((2,len(COLUMNS)))
        a[:,0]=[0,1];a[:,2]=[.1,.2];a[:,3]=[.01,.02];a[:,4]=[1.,3.]
        a[:,5:]=[1.,2.,3.,4.,5.,6.,7.,8.,9.]
        return a

    def test_equal_and_scaled_fields(self):
        a=self.sample()
        self.assertEqual(compare_samples(a,a,1e-12),dict(E=0.,B=0.,heating=0.,force=0.))
        b=a.copy();b[:,5:]*=2
        for value in compare_samples(a,b,1e-12).values():
            self.assertAlmostEqual(value,.5,places=14)

    def test_independent_weighted_norm(self):
        a=self.sample();b=a.copy();a[0,11]+=2;a[1,11]+=4
        expected=np.sqrt((1*4+3*16)/(4*7*7))
        self.assertAlmostEqual(compare_samples(a,b,1e-12)['heating'],expected,places=14)

    def test_moved_or_missing_samples_rejected(self):
        a=self.sample()
        for column in (0,1,2,3,4):
            b=a.copy();b[0,column]+=1
            with self.assertRaises(AssertionError):
                compare_samples(a,b,1e-12)
        with self.assertRaises(AssertionError):
            compare_samples(a,a[:1],1e-12)

    def test_convergence_gate_rejects_field_changes_even_at_equal_power(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            study=dict(sequences={'resolution':['coarse','reference','fine']},mpi_control_case='reference',
                       acceptance=dict(relative_change=.01,physical_sample_match_m=1e-12,
                                       relative_partition_agreement=1e-8))
            for name in ('coarse','reference','fine','reference-mpi2'):
                directory=root/name/'solution';directory.mkdir(parents=True)
                for mode in ('current','power'):
                    data=self.sample()
                    header=dict(format_version=1,columns=COLUMNS,rows=len(data),dtype='<f8')
                    (directory/f'{mode}-rank-0.samples').write_bytes((json.dumps(header)+'\n').encode()+data.astype('<f8').tobytes())
                (directory/'summary.json').write_text(json.dumps(dict(modes={mode:dict(power_W=80.,coil_current_A=-10.) for mode in ('current','power')})))
            self.assertEqual(evaluate(root,study)['status'],'PASS')
            path=root/'fine/solution/power-rank-0.samples'
            data=self.sample();data[0,11]+=3;data[1,11]-=1
            header=dict(format_version=1,columns=COLUMNS,rows=len(data),dtype='<f8')
            path.write_bytes((json.dumps(header)+'\n').encode()+data.astype('<f8').tobytes())
            self.assertEqual(evaluate(root,study)['status'],'FAIL')

    def test_binary_roundtrip_and_invalid_data(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'data.samples';a=self.sample()
            header=dict(format_version=1,columns=COLUMNS,rows=2,dtype='<f8')
            def write(values,tail=b''):
                path.write_bytes((json.dumps(header)+'\n').encode()+values.astype('<f8').tobytes()+tail)
            write(a);np.testing.assert_array_equal(read_samples(path),a)
            write(a,b'x')
            with self.assertRaises((AssertionError,ValueError)):
                read_samples(path)
            for column,value in [(4,0.),(5,float('nan')),(0,-1.)]:
                b=a.copy();b[0,column]=value;write(b)
                with self.assertRaises(AssertionError):
                    read_samples(path)
            b=a.copy();b[1,:2]=b[0,:2];write(b)
            with self.assertRaises(AssertionError):
                read_samples(path)


if __name__=='__main__':
    unittest.main()
