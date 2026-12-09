#!/bin/bash
set -euo pipefail
test -f SHA256SUMS.txt || { echo 'Run from the extracted bundle root.' >&2; exit 1; }
sha256sum -c SHA256SUMS.txt > pre_submission_source_check.log
action="${1:-}"
case "$action" in
  install)
    attempt="${2:-attempt1}"
    [[ "$attempt" =~ ^[A-Za-z0-9_-]+$ ]] || { echo 'Attempt label may contain letters, numbers, _ and - only.' >&2; exit 2; }
    source_id=$(cat source_id.txt)
    if grep -Fq "$source_id" study/abc_benchmarks/INSTALL_PASSED 2>/dev/null; then
      echo "Frozen packages already installed for source $source_id."
      exit 0
    fi
    mkdir -p logs submitted
    guard="submitted/install_${source_id}_${attempt}"
    mkdir "$guard" || { echo "Install attempt already submitted; inspect its job/log." >&2; exit 4; }
    job_id=$(qsub -terse -w e -N abc_install -m ea -M s2745345@ed.ac.uk \
      -l h_rss=16G,h_vmem=16G,h_rt=04:00:00 \
      -v "ABC_PHASE=install,ABC_ATTEMPT=$attempt" \
      -o logs -j y validation/eddie_abc_benchmark/job.sh) || { rmdir "$guard"; exit 1; }
    printf '%s\n' "$job_id" > "$guard/job_id.txt"
    printf 'install\t%s\t%s\t%s\n' "$source_id" "$job_id" '16G/4h' >> submitted/jobs.tsv
    echo "Submitted frozen package installation ($attempt) as job $job_id. Inspect its logs and INSTALL_PASSED before pilots."
    exit 0 ;;
  pilot)
    attempt="${3:-attempt1}"
    [[ "$attempt" =~ ^[A-Za-z0-9_-]+$ ]] || { echo 'Invalid attempt label.' >&2; exit 2; }
    family="${2:-}"
    case "$family" in
      A) scenario=A_n200000_g10000_m50000 ;;
      B) scenario=B_n1200000_g500_m50000 ;;
      C) scenario=C_n1200000_g10000_m50000 ;;
      *) echo 'Use: submit.sh install OR submit.sh pilot A|B|C [ATTEMPT]' >&2; exit 2 ;;
    esac
    phase=pilot; rep=1
    ;;
  full)
    attempt="${4:-attempt1}"
    [[ "$attempt" =~ ^[A-Za-z0-9_-]+$ ]] || { echo 'Invalid attempt label.' >&2; exit 2; }
    scenario="${2:-}"; rep="${3:-}"
    [[ "$scenario" =~ ^(A_n(200000|400000|600000|800000|1000000|1200000)_g10000_m50000|B_n1200000_g(500|2000|5000|10000|25000|50000|100000|200000|500000|700000)_m50000|C_n1200000_g10000_m(50000|170000|500000|800000|1000000|2000000|3000000|4000000|5000000))$ ]] || { echo 'Unrecognized A/B/C scenario name.' >&2; exit 2; }
    [[ "$rep" =~ ^[1-5]$ ]] || { echo 'Replicate must be 1..5.' >&2; exit 2; }
    phase=full ;;
  *) echo 'Use: submit.sh install; pilot A|B|C [ATTEMPT]; or full SCENARIO REP(1..5) [ATTEMPT]' >&2; exit 2 ;;
esac
test -f "study/abc_inputs/attempt1/$scenario/READY" || {
  echo "Input scenario is not READY: study/abc_inputs/attempt1/$scenario" >&2; exit 3;
}
test ! -e "study/abc_benchmarks/$phase/$attempt/$scenario/rep$rep" || {
  echo "Preserving existing output: study/abc_benchmarks/$phase/$attempt/$scenario/rep$rep" >&2; exit 3;
}
mkdir -p logs submitted
guard="submitted/${phase}_${attempt}_${scenario}_rep${rep}"
mkdir "$guard" || { echo "Already submitted/attempted: $guard; inspect output and logs." >&2; exit 4; }
job_id=$(qsub -terse -w e -m ea -M s2745345@ed.ac.uk \
  -l h_rss=64G,h_vmem=64G,h_rt=48:00:00 \
  -v "ABC_SCENARIO=$scenario,ABC_REP=$rep,ABC_PHASE=$phase,ABC_ATTEMPT=$attempt" \
  -o logs -j y validation/eddie_abc_benchmark/job.sh) || { rmdir "$guard"; exit 1; }
printf '%s\n' "$job_id" > "$guard/job_id.txt"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$phase" "$attempt" "$scenario" "$rep" "$job_id" '64G/48h' >> submitted/jobs.tsv
echo "Submitted $phase/$attempt $scenario replicate $rep as job $job_id (64G RSS, 48h)."
