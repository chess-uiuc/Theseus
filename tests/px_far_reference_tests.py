#!/usr/bin/env python3
"""Independent exact-field tests of fixed-power farther-reference acceptance."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'tools'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_px_far_reference import evaluate
from compare_px_em_study import COLUMNS


class FarReferenceTests(unittest.TestCase):
    def setUp(self):
        self.storage = tempfile.TemporaryDirectory()
        self.addCleanup(self.storage.cleanup)
        self.root = Path(self.storage.name)
        self.study = dict(em=dict(
            fixed_current_A=-10., relative_change=.01, physical_sample_match_m=1e-12,
            relative_power_budget=1e-8, relative_amplitude_scaling=1e-10,
            domain_study=dict(far_reference=dict(candidate='candidate',
                                                near_reference='near', far_reference='far'))))
        for name in ('candidate', 'near', 'far'):
            self.write(name)

    def write(self, name, heating=1., axial=1., radial=1., residual=5e-14, power=80.):
        path = self.root/name/'solution'
        path.mkdir(parents=True, exist_ok=True)
        samples = np.ones((2, 14))
        samples[:, 0] = [0, 1]
        samples[:, 1] = 0
        samples[:, 4] = [1, 3]
        samples[:, 11] = heating
        samples[:, 12] = axial
        samples[:, 13] = radial
        header = dict(format_version=1, columns=COLUMNS, rows=2, dtype='<f8')
        modes = {}
        for mode in ('current', 'power'):
            (path/f'{mode}-rank-0.samples').write_bytes(
                (json.dumps(header)+'\n').encode()+samples.astype('<f8').tobytes())
            report = dict(converged=True, relative_residual=residual,
                          absolute_residual=1e-10, relative_tolerance=1e-13,
                          absolute_tolerance=1e-13)
            (path/f'{mode}-linear-solve.json').write_text(json.dumps(report))
            modes[mode] = dict(power_W=power, coil_current_A=-10.,
                               position_error_m=0., amplitude_scaling_error=0.)
        (path/'summary.json').write_text(json.dumps(dict(modes=modes)))

    def result(self):
        return evaluate(self.root, self.study, dict(absorbed_power=80.))

    def test_small_measured_changes_pass(self):
        self.write('candidate', heating=1.002, axial=1.003, radial=.999)
        self.write('near', heating=1.001, axial=1.001)
        result = self.result()
        self.assertEqual(result['status'], 'PASS')
        self.assertAlmostEqual(result['comparisons']['candidate_to_far']['power']['axial_force'], .003, places=14)

    def test_heating_above_goal_fails(self):
        self.write('candidate', heating=1.02)
        self.assertEqual(self.result()['status'], 'FAIL')

    def test_each_force_component_is_required(self):
        for name in ('candidate', 'near', 'far'):
            self.write(name, radial=1000.)
        self.write('candidate', axial=1.03, radial=1000.)
        result = self.result()
        self.assertLess(result['comparisons']['candidate_to_far']['power']['force'], .01)
        self.assertEqual(result['source_goals']['candidate_to_far']['status'], 'FAIL')
        self.assertEqual(result['status'], 'FAIL')
        self.write('candidate', radial=1020.)
        self.assertEqual(self.result()['status'], 'FAIL')

    def test_unstable_reference_fails_even_if_candidate_agrees(self):
        self.write('near', axial=1.04)
        result = self.result()
        self.assertEqual(result['source_goals']['candidate_to_far']['status'], 'PASS')
        self.assertEqual(result['source_goals']['near_to_far']['status'], 'FAIL')
        self.assertEqual(result['status'], 'FAIL')

    def test_convergence_flag_cannot_override_actual_residual(self):
        self.write('far', residual=2e-13)
        result = self.result()
        self.assertEqual(result['cases']['far_reference']['status'], 'FAIL')
        self.assertEqual(result['status'], 'FAIL')

    def test_wrong_power_or_nonfinite_metadata_fails(self):
        self.write('far', power=81.)
        self.assertEqual(self.result()['status'], 'FAIL')
        self.write('far', residual=float('nan'))
        self.assertEqual(self.result()['status'], 'FAIL')


if __name__ == '__main__':
    unittest.main()
