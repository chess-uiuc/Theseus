#!/usr/bin/env python3
import argparse,contextlib,io,json,subprocess,sys,tempfile,unittest
from pathlib import Path
import numpy as np
from axisymmetric_mms_reference import reference
import axisymmetric_mms_test as mms

PROBE=None
AUDIT=None

class AxisymmetricMMSCheckerTests(unittest.TestCase):
    def test_forcing_against_independent_high_precision_flux_divergence(self):
        points=[(z,r,mu,Pr) for z in [.137,.271,.649,.83] for r in [0.,1e-20,1e-16,1e-12,1e-8,1e-4,.2,.7,1.] for mu,Pr in [(0.,.72),(.01,.72),(.03,1.1)]]
        text=''.join(' '.join(map(str,point))+'\n' for point in points)
        rows=np.loadtxt(subprocess.check_output([str(PROBE)],input=text,text=True).splitlines())
        errors=[]
        for point,row in zip(points,rows):
            expected=reference(*point);errors.append(float(np.max(abs(row-np.array(expected['state']+expected['forcing'])))))
        audit={'cases':len(points),'maximum_absolute_error':max(errors),'passed':max(errors)<2e-12,'radii':[0,1e-20,1e-16,1e-12,1e-8,1e-4,.2,.7,1.]}
        if AUDIT:Path(AUDIT).write_text(json.dumps(audit,indent=2)+'\n')
        self.assertTrue(audit['passed'],audit)

    def test_prescribed_fields_positive_and_axis_parity(self):
        z,r=np.meshgrid(np.linspace(0,1,37),np.linspace(0,1,41));positive=mms.exact(z,r);negative=mms.exact(z,-r)
        self.assertGreater(positive[0][...,0].min(),0);self.assertGreater(positive[1].min(),0)
        for q in range(4):np.testing.assert_array_equal(positive[0][...,q],(-1 if q==2 else 1)*negative[0][...,q])
        axis=reference('.17','0','.01','.72')
        self.assertGreater(abs(axis['inviscid_geometric_mass']),.01)
        self.assertGreater(abs(axis['hoop_stress']),.001)
        self.assertEqual(axis['forcing'][2],0)

    def test_qualification_has_axis_and_annulus_and_exact_outer_data(self):
        with tempfile.TemporaryDirectory() as directory:
            with contextlib.redirect_stdout(io.StringIO()):mms.prepare(Path(__file__).resolve().parents[1],Path(directory),True)
            cases=json.loads((Path(directory)/'cases.json').read_text());self.assertEqual(len(cases),4)
            for row in cases:
                config=json.loads((Path(directory)/row['name']/'config.json').read_text())['runTime']
                bcs=config['conditions']['boundary_conditions']
                self.assertEqual(bcs['bottom']['type'],'axis' if row['rmin']==0 else 'point-exterior-state')
                self.assertEqual(bcs['outer']['type'],'point-exterior-state')
                self.assertIn('axisymmetric-',config['sources'][0]['type'])
                self.assertEqual(config['alpha_max'],0)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--probe',type=Path,required=True);parser.add_argument('--audit-output',type=Path);args,remaining=parser.parse_known_args();PROBE=args.probe.resolve();AUDIT=args.audit_output
    unittest.main(argv=[sys.argv[0]]+remaining)
