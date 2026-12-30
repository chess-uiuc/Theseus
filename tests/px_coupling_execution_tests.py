"""PX test execution selection and actual client/worker device evidence."""
import json
from pathlib import Path
import tempfile
import unittest

from px_coupling_startup_test import configure_execution, inspect_placement


class PXExecutionTests(unittest.TestCase):
    def test_device_backends_select_cpu_workers(self):
        for device in ['cuda', 'debug']:
            runtime = {'em_coupling': {'absorbed_power': 7.25}}
            self.assertEqual(configure_execution(runtime, device), 'cpu_workers')
            self.assertEqual(runtime['em_coupling']['absorbed_power'], 7.25)
            self.assertTrue(runtime['em_coupling']['write_device_report'])

    def test_cpu_reference_and_explicit_worker_paths(self):
        runtime = {'em_coupling': {}}
        self.assertEqual(configure_execution(runtime, 'cpu'), 'in_process')
        self.assertEqual(configure_execution(runtime, 'cpu', 'cpu_workers'), 'cpu_workers')
        with self.assertRaises(ValueError):
            configure_execution(runtime, 'cuda', 'in_process')

    def test_observed_cpu_fluid_cannot_count_as_cuda(self):
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as name:
            root = Path(name)
            fluid = dict(backend='cuda', fluid_rank=0, role='fluid',
                         paired_worker_world_rank=1, hostname='node', gpu_uuid='GPU-sample')
            worker = dict(backend='cpu', mfem_device_enabled=False, hypre_host_execution=True,
                          identity_matches=True, world_rank=1, hostname='node')
            def write():
                (root/'fluid-device-rank-0.json').write_text(json.dumps(fluid))
                (root/'em-worker-setup-rank-0.json').write_text(json.dumps(worker))
            write()
            self.assertEqual(len(inspect_placement(root, 1, 'cuda')), 1)
            fluid['backend'] = 'cpu'
            write()
            with self.assertRaises(AssertionError):
                inspect_placement(root, 1, 'cuda')
            fluid['backend'] = 'cuda'
            worker['mfem_device_enabled'] = True
            write()
            with self.assertRaises(AssertionError):
                inspect_placement(root, 1, 'cuda')


if __name__ == '__main__':
    unittest.main()
