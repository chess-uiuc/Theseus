#!/usr/bin/env python3
"""Regression checks for freestream error measurement and incomplete-run rejection."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import pyvista as pv
import axisymmetric_freestream_test as preservation


class FreestreamCheckerTests(unittest.TestCase):
    def uniform_mesh(self):
        points = np.array([[0.,0.,0.], [1.,0.,0.], [1.,.5,0.], [0.,.5,0.]])
        mesh = pv.UnstructuredGrid(np.array([4,0,1,2,3]), np.array([9]), points)
        mesh['Density'] = np.ones(4)
        mesh['Velocity'] = np.tile([2.,0.,0.], (4,1))
        mesh['Pressure'] = np.full(4, 1/1.4)
        mesh['Specific Total Energy'] = np.full(4, preservation.EXACT_STATE[3])
        return mesh

    def test_growth_report_distinguishes_noise_floor_from_accumulation(self):
        constant = [{'time':t, 'linf':[1e-14]*4} for t in np.linspace(0.,5.,11)]
        growing = [{'time':t, 'linf':[t*1e-13]*4} for t in np.linspace(0.,5.,11)]
        floor = preservation.growth_diagnostics(constant)
        drift = preservation.growth_diagnostics(growing)
        np.testing.assert_allclose(floor['late_window_slope_per_time'],0.,atol=1e-28)
        np.testing.assert_allclose(drift['late_window_slope_per_time'],1e-13,rtol=1e-12)
        self.assertTrue(all(x>0 for x in drift['late_minus_early_max']))
        self.assertLess(max(drift['maximum_error']),preservation.LINF_TOLERANCE)

    def test_exact_state_and_cylindrical_volume(self):
        errors = preservation.field_errors(self.uniform_mesh())
        np.testing.assert_array_equal(errors['linf'], np.zeros(4))
        np.testing.assert_array_equal(errors['cylindrical_l2_rms'], np.zeros(4))
        self.assertAlmostEqual(errors['cylindrical_volume'], np.pi/4, places=14)

    def test_radial_and_energy_errors_are_not_hidden_by_constant_pressure(self):
        mesh = self.uniform_mesh()
        mesh['Velocity'][0,1] = 2e-4
        mesh['Specific Total Energy'][:] *= 1.001
        errors = preservation.field_errors(mesh)
        self.assertAlmostEqual(errors['linf'][2], 1e-4)
        self.assertAlmostEqual(errors['linf'][3], .001)
        self.assertAlmostEqual(errors['axis_max_abs_ur_over_Uinf'], 1e-4)
        self.assertGreater(errors['cylindrical_l2_rms'][2], 0)
        self.assertEqual(errors['pressure_linf_relative'], 0)

    def test_nonfinite_and_missing_axis_rejected(self):
        mesh = self.uniform_mesh()
        mesh['Velocity'][0,1] = np.nan
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            preservation.field_errors(mesh)
        mesh = self.uniform_mesh()
        mesh.points[:,1] += 1
        with self.assertRaisesRegex(ValueError, 'axis'):
            preservation.field_errors(mesh)

    def test_short_run_rejected_even_with_exact_fields(self):
        with tempfile.TemporaryDirectory() as directory:
            case = Path(directory)
            (case/'ParaView.pvd').write_text('<VTKFile><Collection><DataSet timestep="0" file="unused"/><DataSet timestep="0.1" file="unused"/></Collection></VTKFile>')
            with self.assertRaisesRegex(ValueError, 'incomplete time coverage'):
                preservation.check_case(case)

    def test_complete_history_with_final_drift_fails_acceptance(self):
        with tempfile.TemporaryDirectory() as directory:
            case = Path(directory)
            datasets = []
            for index in range(11):
                mesh = self.uniform_mesh()
                if index == 10:
                    mesh['Velocity'][0,1] = 2e-4
                mesh.save(case / f'state-{index}.vtu')
                datasets.append(f'<DataSet timestep="{index*.5}" file="state-{index}.vtu"/>')
            (case/'ParaView.pvd').write_text('<VTKFile><Collection>' + ''.join(datasets) + '</Collection></VTKFile>')
            assessment = preservation.check_case(case)
            self.assertFalse(assessment['passed'])
            self.assertEqual(assessment['saved_states'], 11)

    def test_cartesian_measure_and_transverse_error(self):
        mesh = self.uniform_mesh()
        mesh.points[:, 1] += 2  # No axis is required in Cartesian geometry.
        mesh['Velocity'][0, 1] = 2e-4
        errors = preservation.field_errors(mesh, axisymmetric=False)
        self.assertAlmostEqual(errors['physical_volume'], .5, places=14)
        self.assertAlmostEqual(errors['linf'][2], 1e-4)
        self.assertAlmostEqual(errors['max_transverse_velocity_over_Uinf'], 1e-4)
        self.assertNotIn('axis_max_abs_ur_over_Uinf', errors)
        self.assertGreater(errors['cartesian_l2_rms'][2], 0)

    def test_cartesian_preparation_uses_slip_and_disables_axisymmetric_metadata(self):
        source = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as directory:
            preservation.prepare(source, Path(directory), axisymmetric=False)
            for path in Path(directory).glob('*/config.json'):
                config = json.loads(path.read_text())
                self.assertFalse(config['compileTime']['AXISYMMETRIC'])
                self.assertEqual(config['runTime']['conditions']['boundary_conditions']['bottom']['type'], 'slip')

    def test_runtime_geometry_mismatch_cannot_pass(self):
        with tempfile.TemporaryDirectory() as directory:
            results = Path(directory)
            for model in ['euler', 'cns']:
                for geometry in ['straight', 'distorted']:
                    case = results / f'{model}-{geometry}'
                    case.mkdir()
                    flow = 'Euler' if model == 'euler' else 'NavierStokes'
                    (case/'run.log').write_text(f'FlowModel: {flow}\n')
            with patch.object(preservation, 'check_case') as checker:
                with self.assertRaises(SystemExit):
                    preservation.check(results, axisymmetric=True)
                checker.assert_not_called()
            report = json.loads((results/'assessment.json').read_text())
            self.assertFalse(report['passed'])
            self.assertTrue(all('runtime geometry' in record['error'] for record in report['cases'].values()))

    def test_preparation_covers_both_models_and_meshes_for_ten_transits(self):
        source = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as directory:
            results = Path(directory)
            preservation.prepare(source, results)
            self.assertEqual(len(list(results.glob('*/config.json'))), 4)
            for config_path in results.glob('*/config.json'):
                runtime = json.loads(config_path.read_text())['runTime']
                self.assertEqual(runtime['final_time']*2, 10)
                self.assertEqual(round(runtime['final_time']/runtime['dt']), 5000)
                self.assertEqual(runtime['conditions']['boundary_conditions']['bottom']['type'], 'axis')
                self.assertEqual(runtime['alpha_max'], 0)


if __name__ == '__main__':
    unittest.main()
