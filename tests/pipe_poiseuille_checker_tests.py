#!/usr/bin/env python3
import contextlib,io,json,tempfile,unittest
from pathlib import Path
import numpy as np
import pipe_poiseuille_test as pipe

class PipeCheckerTests(unittest.TestCase):
    def test_continuous_momentum_thermal_and_energy_balances(self):
        r=np.array([.00001,.13,.49,.81,1.])
        _,u,T=pipe.exact(r)
        mu=.01;kappa=mu*3.5/.72;C=.72/14
        du=-2*r;ddu=np.full_like(r,-2.)
        np.testing.assert_allclose(mu*(ddu+du/r)+.04,0,atol=1e-17)
        lapT=-16*C*r*r
        np.testing.assert_allclose(kappa*lapT+mu*du**2,0,atol=1e-17)
        # Independent total viscous flux: qv = -2mu*r + mu*r^3.
        divergence=-4*mu+4*mu*r*r
        np.testing.assert_allclose(divergence+.04*u,0,atol=1e-17)
        self.assertTrue(np.all(T>=1))

    def test_axis_parity_limits_and_integral_identities(self):
        r=np.array([0.,1e-9,1e-6,.1,.7])
        positive,u,T=pipe.exact(r);negative,un,Tn=pipe.exact(-r)
        np.testing.assert_array_equal(positive,negative)
        np.testing.assert_array_equal(u,un);np.testing.assert_array_equal(T,Tn)
        self.assertAlmostEqual(T[0],1+.72/14)
        # Axial viscous source limit mu*u'/r=-2mu; energy source limit=-2mu.
        mu=.01
        self.assertAlmostEqual(-2*mu-2*mu+.04,0)
        q,w=np.polynomial.legendre.leggauss(16);rr=(q+1)/2
        flow=np.sum(w/2*2*np.pi*rr*(1-rr*rr))
        self.assertAlmostEqual(flow,np.pi/2,places=14)
        self.assertAlmostEqual(.04*flow,2*np.pi*.01,places=14)
        self.assertAlmostEqual(.04*np.pi,-2*np.pi*(-.02),places=14)

    def test_pipe_setup_has_axis_stationary_wall_and_mechanical_work_source(self):
        with tempfile.TemporaryDirectory() as directory:
            with contextlib.redirect_stdout(io.StringIO()):
                pipe.prepare(Path(__file__).resolve().parents[1],Path(directory))
            for path in Path(directory).glob('*/config.json'):
                r=json.loads(path.read_text())['runTime']
                self.assertEqual(r['conditions']['boundary_conditions']['axis']['type'],'axis')
                self.assertEqual(r['conditions']['boundary_conditions']['wall']['velocity']['value'],[0.,0.])
                self.assertEqual(r['sources'],[{'type':'constant-force','force':[.04,0.]}])
                self.assertEqual(r['conditions']['initial_conditions']['function'],'PipePoiseuilleIC')

if __name__=='__main__':unittest.main()
