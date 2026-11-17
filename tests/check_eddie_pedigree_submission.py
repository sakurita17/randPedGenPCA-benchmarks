"""Exercise the complete A2-A7 dependency chain with fake qsub/qstat only."""
from pathlib import Path
import os
import shutil
import subprocess
import tempfile

source = Path(__file__).resolve().parents[1] / "validation/eddie_pedigree/submit.sh"
with tempfile.TemporaryDirectory(prefix="pedigree_chain_") as tmp:
    root = Path(tmp)
    (root / "source_manifest.csv").write_text("file,md5\n")
    script = root / "submit.sh"
    shutil.copyfile(source, script)
    base = root / "a1"
    (base / "study").mkdir(parents=True)
    (base / "study/PILOT_READY").write_text("passed\n")
    binary = root / "bin"
    binary.mkdir()
    log = root / "calls.txt"
    log.write_text("")
    qsub = binary / "qsub"
    qsub.write_text('#!/bin/bash\nprintf "%s\\n" "$*" >> "$QSUB_LOG"\n'
                    'count=$(wc -l < "$QSUB_LOG")\necho $((900000 + count))\n')
    qsub.chmod(0o700)
    qstat = binary / "qstat"
    qstat.write_text('#!/bin/bash\nexit 0\n')
    qstat.chmod(0o700)
    env = dict(os.environ, PATH=str(binary) + os.pathsep + os.environ["PATH"],
               QSUB_LOG=str(log), PCA_BASE_ROOT=str(base))

    def run(*args):
        return subprocess.run(["bash", str(script), *args], cwd=root, env=env,
                              capture_output=True, text=True)

    assert run("all").returncode == 0
    calls = log.read_text().splitlines()
    assert len(calls) == 13
    assert "-hold_jid 62242996" in calls[0] and "prepare_job.sh" in calls[0]
    for i, n in enumerate([50000, 100000, 250000, 500000, 750000, 1000000]):
        index = 1 + 2 * i
        array, summary = calls[index:index + 2]
        assert f"PCA_CASE_N={n}" in array and "-t 1-5 -tc 1" in array
        assert "h_vmem=64G,h_rt=48:00:00" in array and "pair_job.sh pair attempt1" in array
        assert f"-hold_jid {900000 + index}" in array
        assert f"-hold_jid {900001 + index}" in summary
        assert "pair_job.sh summary attempt1" in summary
        assert "h_vmem=4G,h_rt=01:00:00" in summary
    assert run("all").returncode != 0
    assert len(log.read_text().splitlines()) == 13
    qstat.write_text('#!/bin/bash\nexit 1\n')
    assert run("all", "attempt2").returncode != 0
    assert not (root / "submitted_all_attempt2").exists()
    for r in range(1, 6):
        p = base / f"study/runs/full/attempt1/g10000_rep{r}/COMPLETE"
        p.parent.mkdir(parents=True)
        p.write_text("passed\n")
    assert run("all", "attempt2").returncode == 0
    assert "-hold_jid" not in log.read_text().splitlines()[13]
    assert run("all", "../invalid").returncode != 0
print("PASS: 13-job chain, six sequential arrays, whole-array summaries, A1 gates and duplicate guards; no scheduler contacted.")
