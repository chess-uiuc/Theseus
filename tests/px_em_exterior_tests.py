#!/usr/bin/env python3
"""Check graded exterior conformity and exact preservation of interior cells."""
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from px_em_exterior import extend, levels, read_mesh, write_mesh


class ExteriorTests(unittest.TestCase):
    def mesh(self):
        return dict(vertices=[[0.,0.],[1.,0.],[1.,1.],[0.,1.]],
                    elements=[dict(attribute=1,geometry=2,vertices=[0,1,2]),
                              dict(attribute=2,geometry=2,vertices=[0,2,3])],
                    boundary=[dict(attribute=1,vertices=[0,1]),dict(attribute=4,vertices=[1,2]),
                              dict(attribute=3,vertices=[2,3]),dict(attribute=2,vertices=[3,0])])

    def test_each_side_and_combined_extension_preserve_interior(self):
        for bounds in [dict(left=0.,downstream=1.,radius=2.),
                       dict(left=-1.,downstream=1.,radius=1.),
                       dict(left=0.,downstream=2.,radius=1.),
                       dict(left=-1.,downstream=2.,radius=2.)]:
            original=self.mesh()
            result,report=extend(original,bounds,.2,1.5,1e-12)
            self.assertEqual(result['vertices'][:4],original['vertices'])
            self.assertEqual(result['elements'][:2],original['elements'])
            self.assertTrue(all(e['attribute']==2 for e in result['elements'][2:]))
            self.assertAlmostEqual(report['area_m2'],(bounds['downstream']-bounds['left'])*bounds['radius'],places=13)
            self.assertGreater(report['added_elements'],0)
            self.assertEqual(original,self.mesh())

    def test_no_extension_and_roundtrip(self):
        original=self.mesh()
        result,report=extend(original,dict(left=0.,downstream=1.,radius=1.),.2,1.5,1e-12)
        self.assertEqual(result,original)
        self.assertEqual(report['added_elements'],0)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'mesh.mesh'
            write_mesh(path,result)
            self.assertEqual(read_mesh(path),original)

    def test_grading_reaches_boundary_with_positive_widths(self):
        for end in (2.,-2.):
            data=np.asarray([0.]+levels(0.,end,.1,1.5))
            self.assertEqual(data[-1],end)
            widths=np.abs(np.diff(data))
            self.assertTrue((widths>0).all())
            np.testing.assert_allclose(widths[1:]/widths[:-1],1.5,rtol=1e-13)

    def test_shrinking_invalid_grading_and_broken_boundary_rejected(self):
        with self.assertRaises(ValueError):
            extend(self.mesh(),dict(left=.1,downstream=1.,radius=1.),.2,1.5,1e-12)
        for spacing,growth in ((0.,1.5),(.1,.5)):
            with self.assertRaises(ValueError):levels(0.,1.,spacing,growth)
        mesh=self.mesh();mesh['boundary'].pop()
        with self.assertRaises(ValueError):
            extend(mesh,dict(left=-1.,downstream=1.,radius=1.),.2,1.5,1e-12)


if __name__=='__main__':unittest.main()
