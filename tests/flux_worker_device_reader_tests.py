"""Reject false device evidence and numerical discrepancies."""
import unittest
from flux_worker_device_integration_test import compare_values, verify_devices

class DeviceEvidence(unittest.TestCase):
    def pair(self):
        client = dict(backend='cuda', fluid_rank=0, role='fluid',
                      paired_worker_world_rank=1, hostname='node', gpu_uuid='GPU-a')
        worker = dict(backend='cpu', mfem_device_enabled=False,
                      hypre_host_execution=True, identity_matches=True,
                      world_rank=1, hostname='node')
        return client, worker

    def test_actual_device_and_host_worker(self):
        client, worker = self.pair()
        self.assertTrue(verify_devices([client], [worker], 'cuda')[0]['colocated'])
        worker['hostname'] = 'other-node'
        self.assertFalse(verify_devices([client], [worker], 'cuda')[0]['colocated'])
        for field, value in [('backend', 'cuda'), ('mfem_device_enabled', True),
                             ('hypre_host_execution', False), ('identity_matches', False)]:
            client, worker = self.pair()
            worker[field] = value
            with self.assertRaises(AssertionError):
                verify_devices([client], [worker], 'cuda')

    def test_cpu_is_not_cuda_and_duplicate_gpu_rejected(self):
        client, worker = self.pair()
        client['backend'] = 'cpu'
        with self.assertRaises(AssertionError):
            verify_devices([client], [worker], 'cuda')
        client, worker = self.pair()
        second = dict(client, fluid_rank=1, paired_worker_world_rank=3)
        with self.assertRaises(AssertionError):
            verify_devices([client, second], [worker, dict(worker, world_rank=3)], 'cuda')

    def test_comparison_limits_and_invalid_data(self):
        self.assertEqual(compare_values([1.], [1.])['maximum_difference'], 0.)
        self.assertLess(compare_values([1.], [1.+1e-10])['maximum_fraction'], 1.)
        for reference, candidate in [([1.], [1.+1e-8]), ([1.], []), ([float('nan')], [1.])]:
            with self.assertRaises(AssertionError):
                compare_values(reference, candidate)

if __name__ == '__main__':
    unittest.main()
