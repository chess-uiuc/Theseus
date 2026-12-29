"""Build recipes must honor the compiler and runtime environment supplied by the site."""
import json
import os
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class HPCBuildEnvironment(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.log = self.root/'cmake-calls.jsonl'
        cmake = self.root/'cmake'
        cmake.write_text('#!'+sys.executable+'\n'+'''
import json, os, sys
with open(os.environ['CMAKE_CALL_LOG'], 'a') as stream:
    stream.write(json.dumps(dict(args=sys.argv[1:], environment={
        key: os.environ.get(key) for key in ['CC', 'CXX', 'FC', 'F77', 'F90',
        'MPICH_GPU_SUPPORT_ENABLED', 'MFEM_GPU_AWARE_MPI']}))+'\\n')
''')
        cmake.chmod(0o755)
        self.environment = dict(os.environ, PATH=str(self.root)+os.pathsep+os.environ['PATH'],
                                CMAKE_CALL_LOG=str(self.log), THESEUS_SOURCE=str(self.root/'fluid'),
                                FLUX_SOURCE=str(self.root/'em'), TPL_PATH=str(self.root/'tpl'),
                                CUDA_ARCH='90', PYTHON=sys.executable,
                                CAMPAIGN_ROOT=str(self.root/'campaign'),
                                CC='site-c-wrapper', CXX='site-cxx-wrapper', FC='site-fortran-wrapper',
                                F77='site-fortran-wrapper', F90='site-fortran-wrapper',
                                MPICH_GPU_SUPPORT_ENABLED='1', MFEM_GPU_AWARE_MPI='YES')
        self.script = Path(__file__).resolve().parents[1]/'scripts/build-flux-worker-cuda.sh'

    def test_both_projects_receive_selected_compilers_and_environment(self):
        result = subprocess.run(['bash', str(self.script)], env=self.environment,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        calls = [json.loads(line) for line in self.log.read_text().splitlines()]
        configure = [call for call in calls if '-S' in call['args']]
        self.assertEqual(len(configure), 2)
        for call in configure:
            self.assertIn('-DCMAKE_C_COMPILER='+self.environment['CC'], call['args'])
            self.assertIn('-DCMAKE_CXX_COMPILER='+self.environment['CXX'], call['args'])
        for call in calls:
            for key, value in call['environment'].items():
                self.assertEqual(value, self.environment[key])

    def test_installed_package_discovery_supports_lib_and_lib64(self):
        result = subprocess.run(['bash', str(self.script)], env=self.environment,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        calls = [json.loads(line) for line in self.log.read_text().splitlines()]
        args = next(call['args'] for call in calls
                    if '-S' in call['args'] and self.environment['THESEUS_SOURCE'] in call['args'])
        discovery = [arg for arg in args if arg.startswith(('-DCMAKE_PREFIX_PATH=', '-DFlux_DIR='))]
        project = self.root/'package-probe'
        project.mkdir()
        (project/'CMakeLists.txt').write_text('''cmake_minimum_required(VERSION 3.18)
project(PackageProbe NONE)
set(CMAKE_SIZEOF_VOID_P 8)
set_property(GLOBAL PROPERTY FIND_LIBRARY_USE_LIB64_PATHS TRUE)
find_package(Flux REQUIRED CONFIG)
if(NOT FLUX_DISCOVERY_PROBE)
  message(FATAL_ERROR "Found an unrelated Flux package")
endif()
''')
        prefix = Path(self.environment['CAMPAIGN_ROOT'])/'flux-install'
        for layout in ['lib', 'lib64']:
            with self.subTest(layout=layout):
                package = prefix/layout/'cmake/Flux'
                package.mkdir(parents=True)
                config = package/'FluxConfig.cmake'
                config.write_text('set(FLUX_DISCOVERY_PROBE TRUE)\n')
                result = subprocess.run([shutil.which('cmake'), '-S', str(project),
                                         '-B', str(self.root/('probe-'+layout)), *discovery],
                                        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
                self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
                config.unlink()

    def test_missing_compiler_environment_stops_before_build(self):
        del self.environment['CXX']
        result = subprocess.run(['bash', str(self.script)], env=self.environment,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(self.log.exists())


if __name__ == '__main__':
    unittest.main()
