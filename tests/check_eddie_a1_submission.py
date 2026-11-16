"""Test A1 submission wiring with a fake qsub; never contact a scheduler."""
from pathlib import Path
import os
import shutil
import subprocess
import tempfile

source = Path(__file__).resolve().parents[1] / "validation/eddie_scalability/submit.sh"
with tempfile.TemporaryDirectory(prefix="pca_a1_submission_") as temporary:
    root = Path(temporary)
    script = root / "validation/eddie_scalability/submit.sh"
    script.parent.mkdir(parents=True)
    shutil.copyfile(source, script)
    (root / "source_manifest.csv").write_text("file,md5\n")
    binary = root / "bin"
    binary.mkdir()
    mock = binary / "qsub"
    mock.write_text('#!/bin/bash\nprintf "%s\\n" "$*" >> "$QSUB_LOG"\necho 999999\n')
    mock.chmod(0o700)
    log = root / "qsub.log"
    environment = dict(os.environ, PATH=str(binary) + os.pathsep + os.environ["PATH"], QSUB_LOG=str(log))

    def run(*args):
        return subprocess.run(["bash", str(script), *args], cwd=root, env=environment,
                              capture_output=True, text=True)

    assert run("full").returncode != 0
    assert not log.exists(), "Full submission must be gated before qsub."
    assert run("pilot").returncode == 0
    calls = log.read_text().splitlines()
    assert len(calls) == 2
    assert "prepare_job.sh" in calls[0] and "h_vmem=64G,h_rt=48:00:00" in calls[0]
    assert "-hold_jid 999999" in calls[1] and "-t 1 -tc 1" in calls[1]
    assert "-m ea -M s2745345@ed.ac.uk" in calls[1]
    assert run("pilot").returncode != 0
    assert len(log.read_text().splitlines()) == 2, "Duplicate pilot must not reach qsub."
    (root / "study").mkdir()
    (root / "study/PILOT_READY").write_text("verified pilot\n")
    assert run("full").returncode == 0
    assert "-t 1-5 -tc 1" in log.read_text().splitlines()[-1]
    assert run("full").returncode != 0
    assert len(log.read_text().splitlines()) == 3
    assert run("pilot", "../invalid").returncode != 0
print("PASS: A1 pilot/full gates, hold, resources, serial array and duplicate guards; no real qsub used.")
