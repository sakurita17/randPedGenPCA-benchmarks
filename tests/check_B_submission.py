"""Phase gates and duplicate handling; no scheduler is contacted."""
from pathlib import Path
import hashlib
import os
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]

class BSubmission(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="B-submit-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        dest = self.root / "validation/eddie_B"
        dest.mkdir(parents=True)
        shutil.copy(ROOT / "validation/eddie_B/submit.sh", dest)
        (self.root / "payload").write_text("frozen\n")
        digest = hashlib.sha256((self.root / "payload").read_bytes()).hexdigest()
        (self.root / "SHA256SUMS.txt").write_text(f"{digest}  payload\n")
        binary = self.root / "bin"
        binary.mkdir()
        qsub = binary / "qsub"
        qsub.write_text('#!/bin/bash\necho "$*" >> "$CALLS"\n'
                        'if [[ "${FAIL:-0}" == 1 ]]; then exit 1; fi\necho 999B\n')
        qsub.chmod(0o755)
        self.calls = self.root / "calls"
        self.env = dict(os.environ, PATH=str(binary)+os.pathsep+os.environ["PATH"], CALLS=str(self.calls))

    def run_phase(self, phase):
        return subprocess.run(["bash", "validation/eddie_B/submit.sh", phase],
                              cwd=self.root, env=self.env, capture_output=True, text=True)

    def test_pilot_submits_once(self):
        self.assertEqual(self.run_phase("pilot").returncode, 0)
        self.assertIn("PCA_B_PHASE=pilot", self.calls.read_text())
        self.assertEqual((self.root / "submitted/pilot/job_id.txt").read_text().strip(), "999B")
        self.assertNotEqual(self.run_phase("pilot").returncode, 0)
        self.assertEqual(len(self.calls.read_text().splitlines()), 1)

    def test_full_requires_pilot(self):
        self.assertNotEqual(self.run_phase("full").returncode, 0)
        self.assertFalse(self.calls.exists())
        marker = self.root / "study/pilot/PASSED"
        marker.parent.mkdir(parents=True)
        marker.write_text("passed\n")
        self.assertEqual(self.run_phase("full").returncode, 0)
        self.assertIn("PCA_B_PHASE=full", self.calls.read_text())
        self.assertNotEqual(self.run_phase("full").returncode, 0)

    def test_tamper_and_invalid_phase(self):
        self.assertNotEqual(self.run_phase("everything").returncode, 0)
        (self.root / "payload").write_text("changed\n")
        self.assertNotEqual(self.run_phase("pilot").returncode, 0)
        self.assertFalse(self.calls.exists())

    def test_failed_submission_remains_locked(self):
        self.env["FAIL"] = "1"
        self.assertNotEqual(self.run_phase("pilot").returncode, 0)
        self.assertNotEqual(self.run_phase("pilot").returncode, 0)
        self.assertEqual(len(self.calls.read_text().splitlines()), 1)

if __name__ == "__main__":
    unittest.main()
