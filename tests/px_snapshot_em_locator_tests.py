#!/usr/bin/env python3
"""Check cached reference coordinates on independently known triangle/quad maps."""
from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from prepare_px_snapshot_em import locate


class LocatorTests(unittest.TestCase):
    def test_quadrilateral_and_triangle_reference_coordinates(self):
        for geometry,points in [(3,[[0.,0.],[2.,0.],[2.,1.],[0.,1.]]),
                                (2,[[0.,0.],[2.,0.],[0.,1.]])]:
            mesh=dict(vertices=points,elements=[dict(geometry=geometry,vertices=list(range(len(points))))])
            data=dict(z=[.2,.3,.4,.5],r=[.2,.2,.2,.2],weights=[1.]*4)
            result=locate(mesh,data,1e-12)
            for i,record in enumerate(result['samples']):
                self.assertEqual(record['element'],0)
                self.assertAlmostEqual(record['xi'],data['z'][i]/2,places=14)
                self.assertAlmostEqual(record['eta'],data['r'][i],places=14)
            self.assertLessEqual(result['maximum_position_error_m'],1e-12)

    def test_missing_samples_are_rejected(self):
        mesh=dict(vertices=[[0.,0.],[1.,0.],[0.,1.]],elements=[dict(geometry=2,vertices=[0,1,2])])
        with self.assertRaises(ValueError):
            locate(mesh,dict(z=[2.]*4,r=[.2]*4,weights=[1.]*4),1e-12)

    def test_invalid_probe_arrays_rejected(self):
        mesh=dict(vertices=[[0.,0.],[1.,0.],[0.,1.]],elements=[dict(geometry=2,vertices=[0,1,2])])
        for bad in ('length', 'weight', 'finite'):
            data=dict(z=[.2]*4,r=[.2]*4,weights=[1.]*4)
            if bad == 'length':
                data['r'].pop()
            elif bad == 'weight':
                data['weights'][0] = 0.
            else:
                data['z'][0] = float('nan')
            with self.assertRaises(ValueError):
                locate(mesh,data,1e-12)


if __name__=='__main__':unittest.main()
