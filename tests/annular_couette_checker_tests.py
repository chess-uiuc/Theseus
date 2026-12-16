#!/usr/bin/env python3
import tempfile
from pathlib import Path
import unittest
import numpy as np
import pyvista as pv
import annular_couette_test as couette


class AnnularCouetteCheckerTests(unittest.TestCase):
    def test_continuous_momentum_energy_and_nonzero_geometric_terms(self):
        r=np.array([1.07,1.31,1.73,1.96])
        logarithm=np.log(2.)
        s=np.log(r)/logarithm
        _,u,T=couette.exact(r)
        A=-1/logarithm
        du=A/r
        ddu=-A/r**2
        C=.72/7
        lapT=-2*C/(r**2*logarithm**2)
        kappa=.01*3.5/.72
        np.testing.assert_allclose(ddu+du/r,0,atol=2e-15)
        np.testing.assert_allclose(kappa*lapT+.01*du**2,0,atol=2e-17)
        self.assertTrue(np.all(abs(.01*du/r)>0))
        dT=C*(1-2*s)/(r*logarithm)
        radial_energy_flux=.01*u*du+kappa*dT
        np.testing.assert_allclose(r*radial_energy_flux,-.005/logarithm,atol=1e-17)
        self.assertTrue(np.all(T>1))

    def sample_interpolant(self,nr,path):
        points=[];cells=[]
        for j in range(nr):
            offset=len(points)
            points.extend([[z,1+(j+r)/nr,0] for r in [0,.5,1] for z in [0,.5,1]])
            for quad in [[0,1,4,3],[1,2,5,4],[3,4,7,6],[4,5,8,7]]:
                cells.extend([4]+[offset+i for i in quad])
        points=np.array(points)
        mesh=pv.UnstructuredGrid(np.array(cells),np.full(4*nr,9),points)
        state,u,T=couette.exact(points[:,1])
        mesh['Density']=state[:,0]
        mesh['Velocity']=np.column_stack((u,np.zeros_like(u),np.zeros_like(u)))
        mesh['Temperature']=T
        mesh['Pressure']=np.ones_like(T)
        mesh['Specific Total Energy']=state[:,3]/state[:,0]
        mesh.save(path)

    def test_norm_sees_between_node_interpolation_and_third_order(self):
        with tempfile.TemporaryDirectory() as directory:
            errors=[]
            for n in [4,8]:
                path=Path(directory)/f'n{n}.vtu'
                self.sample_interpolant(n,path)
                record=couette.errors(path)
                self.assertAlmostEqual(record['volume'],3*np.pi,places=13)
                self.assertEqual(record['radial_velocity_linf'],0)
                errors.append(record['velocity_l2_rms'])
            self.assertGreater(errors[0]/errors[1],7)
            self.assertLess(errors[0]/errors[1],9)
            self.assertGreater(errors[1],0)


if __name__=='__main__':unittest.main()
