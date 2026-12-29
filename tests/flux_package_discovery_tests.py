#!/usr/bin/env python3
"""Check installed Flux consumption and Theseus's optional/required dependency."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--prefix', required=True)
parser.add_argument('--mfem-dir', required=True)
parser.add_argument('--flux-dir', required=True)
parser.add_argument('--cc', required=True)
parser.add_argument('--cxx', required=True)
options, unittest_args = parser.parse_known_args()
SOURCE = Path(__file__).resolve().parents[1]


class FluxPackageDiscoveryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=Path.cwd())
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.common = ['-DCMAKE_PREFIX_PATH=' + options.prefix,
                       '-DMFEM_DIR=' + options.mfem_dir,
                       '-DCMAKE_C_COMPILER=' + options.cc,
                       '-DCMAKE_CXX_COMPILER=' + options.cxx,
                       '-DCMAKE_FIND_USE_PACKAGE_REGISTRY=OFF']

    def run_command(self, command, success=True):
        result = subprocess.run(command, text=True, capture_output=True, timeout=180)
        if success:
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def configure_theseus(self, enabled):
        command = ['cmake', '-S', str(SOURCE), '-B', str(self.root / 'theseus'),
                   *self.common, '-DAXISYMMETRIC=ON', '-DENABLE_CUDA=OFF',
                   '-DBUILD_TESTING=OFF', '-DTHESEUS_WITH_PLATO=OFF',
                   '-DCMAKE_DISABLE_FIND_PACKAGE_Flux=TRUE',
                   '-DTHESEUS_WITH_FLUX=' + ('ON' if enabled else 'OFF')]
        return self.run_command(command, success=not enabled)

    def test_coupling_disabled_configures_without_flux(self):
        self.configure_theseus(False)

    def test_coupling_enabled_rejects_unavailable_flux(self):
        result = self.configure_theseus(True)
        self.assertIn('Flux', result.stdout + result.stderr)
        self.assertIn('REQUIRED', result.stdout + result.stderr)

    def test_installed_package_links_and_runs_ordinary_cpp_consumer(self):
        source = self.root / 'consumer'
        source.mkdir()
        (source / 'CMakeLists.txt').write_text('''cmake_minimum_required(VERSION 3.18)
project(InstalledFluxConsumer LANGUAGES CXX C)
find_package(Flux REQUIRED CONFIG)
add_executable(consumer main.cpp)
target_link_libraries(consumer PRIVATE Flux::Axisymmetric)
''')
        (source / 'main.cpp').write_text('''#include <flux/AxisymmetricSolver.hpp>
int main()
{
  flux::PlasmaRegion region;
  mfem::Vector point(2);
  point[0] = 0.25;
  point[1] = 0.04;
  if (!region.Contains(point)) { return 1; }
  point[1] = 0.2;
  return region.Contains(point) ? 2 : 0;
}
''')
        build = self.root / 'build'
        self.run_command(['cmake', '-S', str(source), '-B', str(build),
                          *self.common, '-DFlux_DIR=' + options.flux_dir])
        self.run_command(['cmake', '--build', str(build), '--parallel', '2'])
        self.run_command([str(build / 'consumer')])


if __name__ == '__main__':
    unittest.main(argv=[sys.argv[0], *unittest_args])
