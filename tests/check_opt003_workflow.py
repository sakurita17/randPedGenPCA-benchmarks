"""Exercise the actual OPT003 submission guards with a fake scheduler."""
import shutil
import subprocess
import unittest
from check_genomic_prepared_workflow import SubmissionGuards, ROOT

class OPT003SubmissionGuards(SubmissionGuards):
    def setUp(self):
        super().setUp()
        source = self.root / "validation/genomic_prepared"
        target = self.root / "validation/eddie_opt003"
        source.rename(target)
        shutil.copy(ROOT / "validation/eddie_opt003/submit.sh", target / "submit.sh")

    def run_submit(self):
        return subprocess.run(["bash", "validation/eddie_opt003/submit.sh"],
                              cwd=self.root, env=self.env, text=True, capture_output=True)

if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(OPT003SubmissionGuards)
    result = unittest.TextTestRunner().run(suite)
    raise SystemExit(not result.wasSuccessful())
