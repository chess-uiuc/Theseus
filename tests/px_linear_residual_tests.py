#!/usr/bin/env python3
"""The convergence flag must not override a residual above the requested goal."""
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools'))
from check_px_linear_residuals import check


class ResidualTests(unittest.TestCase):
    def test_true_residual_required_even_with_converged_flag(self):
        data=dict(converged=True,absolute_residual=2e-10,relative_residual=2e-13,
                  absolute_tolerance=1e-13,relative_tolerance=1e-13)
        self.assertFalse(check(data))
        data['relative_residual']=.5e-13
        self.assertTrue(check(data))
        data['converged']=False
        self.assertFalse(check(data))

    def test_absolute_alternative_and_nonfinite_rejection(self):
        data=dict(converged=True,absolute_residual=.5e-13,relative_residual=2e-13,
                  absolute_tolerance=1e-13,relative_tolerance=1e-13)
        self.assertTrue(check(data))
        data['relative_residual']=float('nan')
        self.assertFalse(check(data))


if __name__ == '__main__':
    unittest.main()
