#!/usr/bin/env python3
"""Independent interpolation, coverage, physical norm and failure-gate tests."""
from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tools'))
from prepare_px_snapshot import bilinear, refined_axis, prepare
from check_px_snapshot import relative_norm, evaluate


class Grid:
    dimensions = (3, 2, 1)
    def __init__(self):
        z, r = np.meshgrid([0., .2, 1.], [0., .5])
        self.points = np.column_stack([z.ravel(), r.ravel(), np.zeros(z.size)])
        self.fields = {'rho': np.ones(z.size)*.01, 'T': 1000+100*z.ravel(),
                       'p': np.ones(z.size)*10000}
        self.point_data = self.fields
        self.cell_data = {}
    def __getitem__(self, name):
        return self.fields[name]


class SnapshotTests(unittest.TestCase):
    def study(self):
        return dict(axial_shift_m=-.4,coordinate_tolerance_m=1e-12,
                    material_refinements=[1,2],mixture='air11',
                    acceptance=dict(native_pressure_relative_error=.01,conductivity_relative_L2_error=.01))

    def test_exact_bilinear_field_on_nonuniform_axes(self):
        az=np.array([-.4,-.1,.2]); ar=np.array([0.,.01,.05]);z,r=np.meshgrid(az,ar)
        field=2+3*z+4*r+5*z*r
        zz=np.array([-.4,-.2,.15,.2]);rr=np.array([0.,.02,.04,.05])
        np.testing.assert_allclose(bilinear(az,ar,field,zz,rr),2+3*zz+4*rr+5*zz*rr,rtol=0,atol=1e-14)

    def test_invalid_grids_and_extrapolation_rejected(self):
        for az,ar,field,z,r in [([0.,1.],[0.,1.],np.ones((2,2)),1.1,.2),
                               ([1.,0.],[0.,1.],np.ones((2,2)),.2,.2),
                               ([0.,1.],[0.,1.],np.ones((3,2)),.2,.2),
                               ([0.,1.],[0.,1.],np.ones((2,2)),float('nan'),.2)]:
            with self.assertRaises(ValueError):
                bilinear(az,ar,field,z,r)
        with self.assertRaises(ValueError):
            refined_axis([0.,1.],0)

    def test_preparation_preserves_nodes_and_revolved_volume(self):
        data=prepare(Grid(),self.study());g=data['groups']['nodes-1']
        np.testing.assert_allclose(g['axis_z'],[-.4,-.2,.6],atol=1e-15)
        np.testing.assert_array_equal(g['temperature'],Grid()['T'])
        self.assertAlmostEqual(sum(data['groups']['validation']['weights']),np.pi*.5**2,places=14)
        self.assertEqual(len(data['groups']['nodes-2']['rho']),15)

    def test_nontensor_or_invalid_snapshot_is_rejected(self):
        for change in ('coordinate','density'):
            grid=Grid()
            if change=='coordinate': grid.points[-1,0]+=.01
            else: grid.fields['rho'][0]=-1
            with self.assertRaises(ValueError): prepare(grid,self.study())

    def test_cell_centered_field_preserves_centers_and_boundary_strips(self):
        grid = Grid()
        grid.point_data = {}
        grid.cell_data = {'rho': np.array([2., 4.]), 'T': np.array([1000., 2000.]),
                          'p': np.array([10000., 10000.])}
        data = prepare(grid, self.study())
        self.assertEqual(data['source_field_location'], 'CellCenter')
        np.testing.assert_array_equal(data['groups']['native']['rho'], [2., 4.])
        material = data['groups']['nodes-1']
        values = np.asarray(material['rho']).reshape(len(material['axis_r']), len(material['axis_z']))
        sample_z = np.array([-.4, -.3, -.05, .2, .6])
        actual = bilinear(material['axis_z'], material['axis_r'], values, sample_z, .25)
        np.testing.assert_allclose(actual, [2., 2., 3., 4., 4.], rtol=0, atol=1e-14)
        self.assertAlmostEqual(sum(data['groups']['validation']['weights']), np.pi*.5**2, places=14)

    def test_mixed_field_locations_rejected(self):
        grid = Grid()
        grid.cell_data = {'rho': np.array([2., 4.])}
        del grid.point_data['rho']
        with self.assertRaises(ValueError):
            prepare(grid, self.study())

    def test_known_physical_norm(self):
        a=np.array([3.,5.]);b=np.array([1.,1.]);w=np.array([1.,3.])
        self.assertAlmostEqual(relative_norm(a,b,w),np.sqrt(13),places=14)
        with self.assertRaises(ValueError): relative_norm(a,b,np.array([0.,1.]))

    def test_failure_gates_reject_pressure_or_material_disagreement(self):
        study=self.study();data=prepare(Grid(),study);data['evaluation_status']='PASS'
        validation=data['groups']['validation']
        validation['conductivity']=[1.]*len(validation['rho'])
        for name,g in data['groups'].items():
            if name.startswith('nodes-') or name == 'native':
                g['pressure']=list(g['reference_pressure']);g['conductivity']=[1.]*len(g['rho'])
        self.assertEqual(evaluate(data,study)['status'],'PASS')
        data['groups']['nodes-2']['conductivity'][0]=100.
        self.assertEqual(evaluate(data,study)['status'],'FAIL')
        data['groups']['nodes-2']['conductivity']=[1.]*len(data['groups']['nodes-2']['rho'])
        data['groups']['native']['pressure'][0]*=1.1
        self.assertEqual(evaluate(data,study)['status'],'FAIL')


if __name__=='__main__': unittest.main()
