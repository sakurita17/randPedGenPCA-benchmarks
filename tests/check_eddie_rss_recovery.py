"""Test real recovery planning/archival against small saved runs; fake scheduler."""
from pathlib import Path
import csv
import hashlib
import os
import shutil
import subprocess
import tempfile

repo = Path(__file__).resolve().parents[1]
fixture = repo / "output/pedigree_A_local_check_20261117"
if not (fixture / "smoke/data/READY").exists():
    raise SystemExit("Requires the completed small pedigree-series fixture documented in reports/pedigree_A_preparation_20261117.")

def digest(path):
    return hashlib.md5(path.read_bytes()).hexdigest()

with tempfile.TemporaryDirectory(prefix="rss_recovery_") as tmp:
    root = Path(tmp)
    original = root / "original"
    shutil.copytree(fixture, original)
    cases = sorted((original / "smoke/experiments").iterdir())
    # Emulate the reported state: A2 passed; A3 rep1-4 passed; rep5 incomplete;
    # subsequent scenarios have no successful pairs. Preserve failed bytes.
    for i, case in enumerate(cases[1:], 1):
        run = case / "runs/full/attempt1"
        (run / "CASE_PASSED").unlink()
        for r in ([5] if i == 1 else range(1, 6)):
            (run / f"g100_rep{r}/COMPLETE").unlink()
    (original / "submitted_all_attempt1").mkdir()
    (original / "submitted_all_attempt1/jobs.tsv").write_text(
        "stage\tn\tjob_id\tmemory\twalltime\nprepare\tall\t62244388\t64G\t48:00:00\n")
    accepted = {}
    for case in cases:
        for complete in case.glob("runs/full/attempt1/*/COMPLETE"):
            for f in complete.parent.rglob("*"):
                if f.is_file():
                    accepted[f] = digest(f)
    failed_task = cases[1] / "runs/full/attempt1/g100_rep5"
    failed_bytes = {str(p.relative_to(failed_task)): digest(p) for p in failed_task.rglob("*") if p.is_file()}
    recovery = root / "recovery"
    scripts = recovery / "validation/eddie_recovery"
    shutil.copytree(repo / "validation/eddie_recovery", scripts)
    shutil.copyfile(original / "source_manifest.csv", recovery / "original_manifest.csv")
    with (recovery / "source_manifest.csv").open("w") as stream:
        writer = csv.writer(stream)
        writer.writerow(["file", "md5"])
        for p in sorted(recovery.rglob("*")):
            if p.is_file() and p.name != "source_manifest.csv":
                writer.writerow([str(p.relative_to(recovery)), digest(p)])
    binary = root / "bin"
    binary.mkdir()
    log = root / "qsub.log"
    log.write_text("")
    qsub = binary / "qsub"
    qsub.write_text('#!/bin/bash\nprintf "%s\\n" "$*" >> "$QSUB_LOG"\n'
                    'count=$(wc -l < "$QSUB_LOG")\necho $((900000 + count))\n')
    qsub.chmod(0o700)
    qstat = binary / "qstat"
    qstat.write_text('#!/bin/bash\nif [[ "$2" == "${MOCK_ACTIVE_JOB:-}" ]]; then exit 0; fi\n'
                     'if [[ "$2" == 900* ]]; then echo "hard_resource_list: h_rss=64G"; exit 0; fi\nexit 1\n')
    qstat.chmod(0o700)
    env = dict(os.environ, PATH=str(binary) + os.pathsep + os.environ["PATH"],
               QSUB_LOG=str(log), PCA_ORIGINAL_ROOT=str(original), PCA_SMOKE_TEST="1")

    def submit(extra=None):
        return subprocess.run(["bash", str(scripts / "submit.sh")], cwd=recovery,
                              env=dict(env, **(extra or {})), capture_output=True, text=True)

    active = submit({"MOCK_ACTIVE_JOB": "62244388"})
    assert active.returncode != 0 and "still active" in active.stderr
    assert not (recovery / "record").exists()
    assert log.read_text() == ""
    invalid_memory = submit({"PCA_JOB_MEMORY": "invalid"})
    assert invalid_memory.returncode != 0 and not (recovery / "record").exists()
    completed = submit()
    if completed.returncode:
        raise AssertionError(completed.stdout + completed.stderr)
    plan = list(csv.DictReader((recovery / "record/plan.csv").open()))
    assert sum(x["action"] == "REUSE_PASSED" for x in plan) == 9
    assert sum(x["action"] == "RETRY_PAIR" for x in plan) == 6
    calls = log.read_text().splitlines()
    assert len(calls) == 4  # one retry+summary at600; one full array+summary at1000
    assert "-t 5 -tc 1" in calls[0] and "PCA_CASE_N=600" in calls[0]
    assert "-t 1-5 -tc 1" in calls[2] and "PCA_CASE_N=1000" in calls[2]
    assert "-hold_jid 900002" in calls[2]
    assert all("h_rss=" in c and "h_vmem=" not in c for c in calls)
    assert "h_rss=64G,h_rt=48:00:00" in calls[0]
    assert "h_rss=4G,h_rt=01:00:00" in calls[1]
    assert all(digest(p) == h for p, h in accepted.items())
    archived = recovery / "failed" / cases[1].name / "g100_rep5"
    assert not failed_task.exists()
    assert all(digest(archived / p) == h for p, h in failed_bytes.items())
    assert (recovery / "record/archived_failed_files.csv").exists()
    assert submit().returncode != 0 and len(log.read_text().splitlines()) == 4
print("PASS: active-job guard, RSS requests, selective retry, source/input/library checks, accepted-run preservation, failed-byte archival and duplicate guard; no scheduler contacted.")
