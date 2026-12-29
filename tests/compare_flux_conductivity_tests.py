"""Reader regressions: malformed or incomplete evidence must fail, not be compared as other quantities."""
import tempfile
import unittest
from pathlib import Path
from compare_flux_conductivity import rows, budgets


class ReaderTests(unittest.TestCase):
    def test_column_count_mismatch(self):
        for contents in ['x,y\n1,2,3\n', 'x,y\n1\n']:
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)/'values.csv'
                path.write_text(contents)
                with self.assertRaisesRegex(ValueError, 'column counts differ'):
                    list(rows(path, ['x','y']))

    def test_nonfinite_and_missing_columns(self):
        for contents in ['x,y\n1,nan\n', 'x,y\n1,inf\n', 'x,z\n1,2\n']:
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp)/'values.csv'
                path.write_text(contents)
                with self.assertRaises(ValueError):
                    list(rows(path, ['x','y']))

    def test_duplicate_and_empty_budget_cases(self):
        header = 'table,geometry,ownership,update,heat_W,axial_N,radial_N\n'
        for contents in [header, header+'0,0,0,0,1,2,3\n0,0,0,0,1,2,3\n']:
            with tempfile.TemporaryDirectory() as tmp:
                (Path(tmp)/'conductivity-summary.csv').write_text(contents)
                with self.assertRaises(ValueError):
                    budgets(tmp)

    def test_named_diagnostics_are_allowed(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'values.csv'
            path.write_text('x,diagnostic,y\n1,0.001,2\n')
            self.assertEqual(list(rows(path, ['x','y']))[0]['y'], '2')


if __name__ == '__main__':
    unittest.main()
