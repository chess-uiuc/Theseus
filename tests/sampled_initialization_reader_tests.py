"""Reject physical-field mismatches in the optional initialization checker."""
from pathlib import Path
import json
import sys
import tempfile
import unittest
import numpy as np
import pyvista as pv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from check_sampled_initialization import check


class ReaderTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(dir=Path.cwd());self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.output=self.root/'ParaView/Cycle000000';self.output.mkdir(parents=True)
        self.samples=self.root/'samples.json'
        self.data=dict(thermodynamics='pressure_temperature',samples=[[0.,.2,10000.,300.,1.,2.],[.1,.3,11000.,310.,2.,1.]])
        self.samples.write_text(json.dumps(self.data))
        self.grid=pv.PolyData(np.array([[0.,.2,0.],[.1,.3,0.]])).cast_to_unstructured_grid()
        for key,values in {'Pressure':[10000.,11000.],'Temperature':[300.,310.],
                           'Density':[1.,2.],'Velocity':[[1.,2.],[2.,1.]]}.items():
            self.grid.point_data[key]=np.asarray(values,dtype=float)
        self.save()

    def save(self):
        self.grid.save(self.output/'proc000000.vtu')

    def test_physical_values_match(self):
        self.assertEqual(check(self.samples,self.root)['status'],'PASS')

    def test_changed_state_is_rejected(self):
        for key in ['Temperature','Pressure','Velocity']:
            old=self.grid.point_data[key].copy();self.grid.point_data[key][0]+=1.;self.save()
            with self.assertRaises(AssertionError):check(self.samples,self.root)
            self.grid.point_data[key]=old
        self.grid.points[0,0]+=.001;self.save()
        with self.assertRaises(AssertionError):check(self.samples,self.root)

    def test_density_temperature_pair(self):
        self.data['thermodynamics']='density_temperature'
        for row,rho in zip(self.data['samples'],[1.,2.]):row[2]=rho
        self.samples.write_text(json.dumps(self.data))
        self.assertEqual(check(self.samples,self.root)['status'],'PASS')


if __name__=='__main__':unittest.main()
