"""Installer rejection paths: never compile, install, or touch real libraries."""
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]

class InstallGuards(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="opt003-install-guards-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.baseline = self.root / "baseline"
        self.baseline.mkdir()
        self.shared = self.root / "shared"
        self.shared.mkdir()
        self.lib = self.root / "candidate"
        self.lib.mkdir()
        shutil.copy(ROOT / "validation/eddie_opt003/install.R", self.root / "install.R")
        (self.root / "source_versions.csv").write_text(
            'package,commit,version\npedigreeTools,expected1,0.2.0.9004\n'
            'randPedGenPCA,expected2,0.0.0.9004\n')

    def run_install(self):
        return subprocess.run(["Rscript", "--vanilla", "install.R", str(self.lib),
                               str(self.baseline), str(self.shared)], cwd=self.root,
                              text=True, capture_output=True)

    def test_incomplete_library_preserved(self):
        sentinel = self.lib / "original.txt"
        sentinel.write_text("preserve\n")
        result = self.run_install()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Incomplete", result.stderr)
        self.assertEqual(sentinel.read_text(), "preserve\n")

    def test_wrong_source_version_rejected(self):
        (self.lib / "OPT003_READY").write_text("ready\n")
        (self.lib / "OPT003_source_versions.csv").write_text(
            'package,commit,version\npedigreeTools,wrong,0.2.0.9004\n')
        result = self.run_install()
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse((self.lib / "pedigreeTools").exists())

    def test_modified_installed_file_rejected(self):
        (self.lib / "OPT003_READY").write_text("ready\n")
        shutil.copy(self.root / "source_versions.csv", self.lib / "OPT003_source_versions.csv")
        changed = self.lib / "changed.txt"
        changed.write_text("changed\n")
        (self.lib / "OPT003_installed_files.csv").write_text(
            f'file,md5\n{changed},00000000000000000000000000000000\n')
        result = self.run_install()
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(changed.read_text(), "changed\n")

if __name__ == "__main__":
    unittest.main()
