#!/usr/bin/env python3
"""Exercise package selection using local fetch/build stand-ins."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

INSTALLER = Path(__file__).resolve().parents[1] / 'scripts/install-deps.sh'
PACKAGES = {'GKLIB': 'GKlib', 'METIS': 'METIS', 'HYPRE': 'hypre',
            'MFEM': 'mfem', 'PLATO': 'plato', 'DATABASE': 'database', 'FLUX': 'Flux'}
TOOL = r'''
import json, os, sys
from pathlib import Path
name = Path(sys.argv[0]).name
with open(os.environ['CALLS'], 'a') as stream:
    stream.write(json.dumps([name, os.getcwd(), sys.argv[1:]]) + '\n')
if name == 'git':
    if sys.argv[1] == 'clone':
        directory = Path(sys.argv[3])
        (directory / '.git').mkdir(parents=True)
        for relative in ('autogen.sh', 'configure', 'src/configure'):
            path = directory / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text('#!/bin/sh\nexit 0\n')
            path.chmod(0o755)
    elif 'rev-parse' in sys.argv:
        print('fixture-sha')
if name == 'make' and Path.cwd().name == 'GKlib' and 'install' in sys.argv:
    path = Path(os.environ['PREFIX']) / 'include/GKlib.h'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('fixture')
print('fixture tool')
'''


class DependencyInstallTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=Path.cwd())
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        tools = self.root / 'tools'
        tools.mkdir()
        self.calls = self.root / 'calls.jsonl'
        self.prefix = self.root / 'install'
        self.env = dict(os.environ, ROOT_DIR=str(self.root), PREFIX=str(self.prefix),
                        CALLS=str(self.calls), PATH=str(tools) + os.pathsep + os.environ['PATH'],
                        CC='compiler', CXX='compiler', FC='compiler',
                        FLUX_REPO=str(self.root / 'local-flux'), FLUX_REF='test-revision')
        for key in PACKAGES:
            self.env.pop('INSTALL_' + key, None)
        for name in ('git', 'make', 'cmake', 'compiler', 'nvcc', 'hipcc'):
            path = tools / name
            path.write_text('#!' + sys.executable + '\n' + TOOL)
            path.chmod(0o755)

    def run_installer(self, action='all', arguments=(), **settings):
        return subprocess.run(['bash', str(INSTALLER), action, *arguments], cwd=self.root,
                              env=dict(self.env, **settings), text=True, capture_output=True,
                              timeout=30)

    def calls_read(self):
        return [json.loads(line) for line in self.calls.read_text().splitlines()] if self.calls.exists() else []

    def test_default_installation_uses_no_private_repositories(self):
        result = self.run_installer()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        clones = [c[2][2] for c in self.calls_read() if c[0] == 'git' and c[2][0] == 'clone']
        self.assertTrue(clones)
        self.assertFalse(any('plato' in name or 'database' in name for name in clones))
        self.assertFalse((self.prefix / 'database').exists())

    def test_each_package_can_be_installed_independently(self):
        for selected, directory in PACKAGES.items():
            with self.subTest(selected=selected):
                self.calls.write_text('')
                settings = {'INSTALL_' + key: 'NO' for key in PACKAGES}
                settings['INSTALL_' + selected] = 'YES'
                external = self.root / 'external-gklib'
                (external / 'include').mkdir(parents=True, exist_ok=True)
                (external / 'include/GKlib.h').write_text('fixture')
                settings['GKLIB_PREFIX'] = str(external)
                result = self.run_installer(**settings)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                fetched = [Path(c[1]).name for c in self.calls_read()
                           if c[0] == 'git' and c[2][0] == 'fetch']
                self.assertEqual(fetched, [directory])

    def test_no_selected_packages_performs_no_fetch_or_build(self):
        result = self.run_installer(**{'INSTALL_' + key: 'NO' for key in PACKAGES})
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertFalse(any(c[0] == 'make' or
                             (c[0] == 'git' and c[2][0] in ('clone', 'fetch', 'checkout'))
                             for c in self.calls_read()))

    def test_external_paths_reach_mfem_configuration(self):
        result = self.run_installer(INSTALL_GKLIB='NO', INSTALL_METIS='NO', INSTALL_HYPRE='NO',
            CMAKE_PREFIX_PATH='/external/common', METIS_DIR='/external/metis', HYPRE_DIR='/external/hypre')
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        args = next(c[2] for c in self.calls_read() if c[0] == 'cmake' and '-DMFEM_USE_MPI=YES' in c[2])
        self.assertIn('-DCMAKE_PREFIX_PATH=' + str(self.prefix) + ';/external/common', args)
        self.assertIn('-DMETIS_DIR=/external/metis', args)
        self.assertIn('-DHYPRE_DIR=/external/hypre', args)

    def test_build_only_reports_missing_source_without_fetching(self):
        settings = {'INSTALL_' + key: 'NO' for key in PACKAGES}
        settings['INSTALL_MFEM'] = 'YES'
        result = self.run_installer('build', **settings)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Missing prepared sources for mfem', result.stderr)
        self.assertFalse(any(c[0] == 'git' and c[2][0] in ('clone', 'fetch', 'checkout')
                             for c in self.calls_read()))

    def test_flux_only_uses_existing_dependencies_and_selected_compilers(self):
        result = self.run_installer(arguments=('--only', 'flux'),
            CMAKE_PREFIX_PATH='/existing/dependencies', FLUX_BUILD_TYPE='Debug',
            DEVICE='cuda', CC='site-cc', CXX='site-CC')
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        calls = self.calls_read()
        fetched = [c for c in calls if c[0] == 'git' and c[2][0] == 'fetch']
        self.assertEqual(len(fetched), 1)
        self.assertEqual(Path(fetched[0][1]).name, 'Flux')
        self.assertIn('test-revision', fetched[0][2])
        configure = next(c[2] for c in calls if c[0] == 'cmake' and '-S' in c[2])
        self.assertIn('-DCMAKE_PREFIX_PATH=' + str(self.prefix) + ';/existing/dependencies', configure)
        self.assertIn('-DCMAKE_BUILD_TYPE=Debug', configure)
        self.assertIn('-DCMAKE_C_COMPILER=site-cc', configure)
        self.assertIn('-DCMAKE_CXX_COMPILER=site-CC', configure)
        self.assertFalse(any(c[0] == 'make' for c in calls))
        self.assertTrue(any(c[0] == 'cmake' and '--install' in c[2] for c in calls))

    def test_prepared_flux_build_does_not_fetch(self):
        prepared = self.run_installer('prepare', arguments=('--only', 'flux'))
        self.assertEqual(prepared.returncode, 0, prepared.stdout + prepared.stderr)
        self.calls.write_text('')
        built = self.run_installer('build', arguments=('--only', 'flux'), FLUX_REPO='')
        self.assertEqual(built.returncode, 0, built.stdout + built.stderr)
        self.assertFalse(any(c[0] == 'git' and c[2][0] in ('clone', 'fetch', 'checkout')
                             for c in self.calls_read()))
        self.assertTrue(any(c[0] == 'cmake' and '--build' in c[2] for c in self.calls_read()))

    def test_flux_build_reports_missing_prepared_source_without_fetching(self):
        result = self.run_installer('build', arguments=('--only', 'flux'), FLUX_REPO='')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Missing prepared sources for Flux', result.stderr)
        self.assertFalse(any(c[0] == 'git' and c[2][0] in ('clone', 'fetch', 'checkout')
                             for c in self.calls_read()))

    def test_flux_update_fetches_requested_repository_and_revision(self):
        first = self.run_installer('prepare', arguments=('--only', 'flux'))
        self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
        self.calls.write_text('')
        repository = str(self.root / 'other-local-flux')
        updated = self.run_installer('prepare', arguments=('--only', 'flux'),
                                     FLUX_REPO=repository, FLUX_REF='next-revision')
        self.assertEqual(updated.returncode, 0, updated.stdout + updated.stderr)
        fetched = [c[2] for c in self.calls_read() if c[0] == 'git' and c[2][0] == 'fetch']
        self.assertEqual(fetched, [['fetch', repository, 'next-revision']])
        self.assertFalse(any(c[0] == 'git' and c[2][0] == 'clone' for c in self.calls_read()))

    def test_prepare_flux_requires_repository_before_any_work(self):
        result = self.run_installer('prepare', arguments=('--only', 'flux'), FLUX_REPO='')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Set FLUX_REPO', result.stderr)
        self.assertFalse(self.calls.exists())

    def test_only_unknown_package_rejected_before_any_work(self):
        result = self.run_installer(arguments=('--only', 'misspelled'))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('Unknown package', result.stderr)
        self.assertFalse(self.calls.exists())

    def test_only_multiple_packages_skips_unselected_packages(self):
        result = self.run_installer(arguments=('--only', 'flux,mfem'))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        fetched = [Path(c[1]).name for c in self.calls_read()
                   if c[0] == 'git' and c[2][0] == 'fetch']
        self.assertEqual(fetched, ['mfem', 'Flux'])

    def test_invalid_selection_is_rejected_before_fetching(self):
        result = self.run_installer(INSTALL_MFEM='perhaps')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('INSTALL_MFEM must be YES or NO', result.stderr)
        self.assertFalse(self.calls.exists())


if __name__ == '__main__':
    unittest.main()
