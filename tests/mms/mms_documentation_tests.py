"""Check that MMS documentation links resolve and Bash examples parse."""
from mms_paths import REPOSITORY_ROOT
import hashlib
import json
import re
import subprocess
import unittest

ROOT = REPOSITORY_ROOT
DOCUMENTS = tuple(ROOT/'docs'/name for name in (
    'mms-verification.md', 'mms-evaluations.md', 'mms-hpc.md', 'mms-inventory.md', 'mms-mesh-sensitivity.md'))


class MMSDocumentationTests(unittest.TestCase):

    def test_local_document_links_exist(self):
        for document in DOCUMENTS:
            targets = re.findall(r'!?\[[^\]\n]*\]\(([^)\n]+)\)', document.read_text())
            for target in targets:
                if re.match(r'^[a-z]+://', target) or target.startswith('#'):
                    continue
                path = target.split('#', 1)[0]
                with self.subTest(document=document.name, target=target):
                    self.assertTrue((document.parent/path).is_file())

    def test_bash_examples_have_valid_syntax(self):
        for document in DOCUMENTS:
            blocks = re.findall(r'```bash\n(.*?)```', document.read_text(), re.S)
            for index, block in enumerate(blocks):
                with self.subTest(document=document.name, block=index):
                    result = subprocess.run(['bash', '-n'], input=block, text=True,
                                            capture_output=True)
                    self.assertEqual(result.returncode, 0, result.stderr)


class ArchivedEvidenceTests(unittest.TestCase):
    """Explicit audit of saved files, separate from routine solver testing."""

    def test_archived_assets_match_recorded_hashes(self):
        for study in ('three-regime-matrix', 'mesh-sensitivity', 'hpc-matrix'):
            assets = ROOT/'docs/assets/mms'/study
            provenance = json.loads((assets/'provenance.json').read_text())
            for filename, digest in provenance['files'].items():
                with self.subTest(study=study, asset=filename):
                    actual = hashlib.sha256((assets/filename).read_bytes()).hexdigest()
                    self.assertEqual(actual, digest)


if __name__ == '__main__':
    unittest.main(defaultTest='MMSDocumentationTests')
