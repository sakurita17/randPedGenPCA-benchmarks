"""Submission guards only. Uses fake qsub; never contacts a scheduler."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]

class SubmissionGuards(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="gx-prepared-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        folder = self.root / "validation/genomic_prepared"
        folder.mkdir(parents=True)
        shutil.copy(ROOT / "validation/genomic_prepared/submit.sh", folder)
        payload = self.root / "payload.txt"
        payload.write_text("frozen test source\n")
        digest = hashlib.sha256(payload.read_bytes()).hexdigest()
        (self.root / "SHA256SUMS.txt").write_text(f"{digest}  payload.txt\n")
        bindir = self.root / "bin"
        bindir.mkdir()
        fake = bindir / "qsub"
        fake.write_text('#!/bin/bash\necho called >> "$FAKE_QSUB_RECORD"\n'
                        'if [[ "${FAKE_QSUB_FAIL:-0}" == 1 ]]; then exit 1; fi\n'
                        'echo 999001\n')
        fake.chmod(0o755)
        self.record = self.root / "calls"
        self.env = dict(os.environ, PATH=str(bindir)+os.pathsep+os.environ["PATH"],
                        FAKE_QSUB_RECORD=str(self.record))

    def run_submit(self):
        return subprocess.run(["bash", "validation/genomic_prepared/submit.sh"],
                              cwd=self.root, env=self.env, text=True, capture_output=True)

    def test_once_and_duplicate(self):
        self.assertEqual(self.run_submit().returncode, 0)
        self.assertEqual((self.root / "submitted/job_id.txt").read_text().strip(), "999001")
        self.assertNotEqual(self.run_submit().returncode, 0)
        self.assertEqual(self.record.read_text().splitlines(), ["called"])

    def test_tamper_never_submits(self):
        (self.root / "payload.txt").write_text("modified\n")
        self.assertNotEqual(self.run_submit().returncode, 0)
        self.assertFalse(self.record.exists())

    def test_failed_submission_is_preserved(self):
        self.env["FAKE_QSUB_FAIL"] = "1"
        self.assertNotEqual(self.run_submit().returncode, 0)
        self.assertTrue((self.root / "submitted").exists())
        self.assertNotEqual(self.run_submit().returncode, 0)
        self.assertEqual(self.record.read_text().splitlines(), ["called"])

if __name__ == "__main__":
    unittest.main()
