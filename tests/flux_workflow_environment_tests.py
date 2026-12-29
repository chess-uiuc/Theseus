"""Source the workflow settings in a child shell and check the exported paths/environment."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest


class WorkflowEnvironment(unittest.TestCase):
    def test_source_imports_site_settings_and_exports_consistent_paths(self):
        source = Path(__file__).resolve().parents[1]/'scripts/flux-worker-deltaai.env'
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            site = root/'site.env'
            site.write_text('''export CC=site-c
export CXX=site-cxx
export FC=site-fortran
export F77=site-fortran
export F90=site-fortran
export DEVICE=cuda
export CUDA_ARCH=90
export MPICH_GPU_SUPPORT_ENABLED=1
export MFEM_GPU_AWARE_MPI=YES
''')
            # Exercise editable locations without imposing a fixed user's pathname.
            text = re.sub(r'^export CHESS_THESEUS=.*$',
                          'export CHESS_THESEUS="'+str(root/'reference tree')+'"',
                          source.read_text(), flags=re.MULTILINE)
            text = re.sub(r'^export HPC_WORK=.*$',
                          'export HPC_WORK="'+str(root/'workflow tree')+'"',
                          text, flags=re.MULTILINE)
            # Probe user edits to all derived locations, rather than requiring
            # the sample's folder names or campaign identifier to stay fixed.
            edits = {
                'CAMPAIGN_ROOT': '$HPC_WORK/chosen campaign',
                'THESEUS_SOURCE': '$HPC_WORK/chosen fluid',
                'FLUX_SOURCE': '$HPC_WORK/chosen em',
                'TPL_PATH': '$CHESS_THESEUS/chosen tpl',
                'THESEUS_BUILD': '$CAMPAIGN_ROOT/chosen build',
            }
            for key, expression in edits.items():
                text = re.sub(r'^export '+key+r'=.*$',
                              'export '+key+'="'+expression+'"', text, flags=re.MULTILINE)
            settings = root/'workflow.env'
            settings.write_text(text)
            keys = ['CHESS_THESEUS', 'HPC_WORK', 'CAMPAIGN_ROOT', 'THESEUS_SOURCE',
                    'FLUX_SOURCE', 'TPL_PATH', 'THESEUS_BUILD', 'BUILD_JOBS', 'PYTHON',
                    'CC', 'CXX', 'FC', 'F77', 'F90', 'DEVICE', 'CUDA_ARCH',
                    'MPICH_GPU_SUPPORT_ENABLED', 'MFEM_GPU_AWARE_MPI']
            command = ('source "$1" || exit $?; source "$1" || exit $?; '
                       '"$2" -c \'import json,os,sys; '
                       'print(json.dumps({k:os.environ.get(k) for k in sys.argv[1:]}))\' "${@:3}"')
            env = dict(os.environ, THESEUS_SITE_ENV=str(site),
                       THESEUS_BUILD='old-build', THESEUS_SOURCE='old-source')
            result = subprocess.run(['bash', '--noprofile', '--norc', '-c', command,
                                     'environment-test', str(settings), sys.executable, *keys],
                                    env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            self.assertEqual(result.returncode, 0, result.stderr)
            values = json.loads(result.stdout)
            self.assertEqual(values['HPC_WORK'], str(root/'workflow tree'))
            self.assertEqual(values['THESEUS_SOURCE'], str(Path(values['HPC_WORK'])/'chosen fluid'))
            self.assertEqual(values['FLUX_SOURCE'], str(Path(values['HPC_WORK'])/'chosen em'))
            self.assertEqual(values['TPL_PATH'], str(Path(values['CHESS_THESEUS'])/'chosen tpl'))
            self.assertEqual(values['THESEUS_BUILD'], str(Path(values['CAMPAIGN_ROOT'])/'chosen build'))
            for key in ['BUILD_JOBS', 'PYTHON']:
                self.assertTrue(values[key])
            self.assertTrue(Path(values['PYTHON']).is_absolute())
            for key, value in [('CC','site-c'), ('CXX','site-cxx'), ('FC','site-fortran'),
                               ('F77','site-fortran'), ('F90','site-fortran'), ('DEVICE','cuda'),
                               ('CUDA_ARCH','90'), ('MPICH_GPU_SUPPORT_ENABLED','1'),
                               ('MFEM_GPU_AWARE_MPI','YES')]:
                self.assertEqual(values[key], value)

    def test_missing_site_file_is_reported(self):
        source = Path(__file__).resolve().parents[1]/'scripts/flux-worker-deltaai.env'
        with tempfile.TemporaryDirectory() as temporary:
            missing = str(Path(temporary)/'missing-site.env')
            result = subprocess.run(['bash', '-c', 'source "$1"', 'environment-test', str(source)],
                                    env=dict(os.environ, THESEUS_SITE_ENV=missing),
                                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(missing, result.stderr)


if __name__ == '__main__':
    unittest.main()
