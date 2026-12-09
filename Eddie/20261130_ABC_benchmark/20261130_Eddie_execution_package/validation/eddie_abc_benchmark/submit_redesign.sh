#!/bin/bash
set -euo pipefail
test -f SHA256SUMS.txt || { echo 'Run from the extracted bundle root.' >&2; exit 1; }
sha256sum -c SHA256SUMS.txt > pre_submission_redesign_source_check.log
if [[ "${1:-}" != full || $# -ne 3 ]]; then
  echo 'Usage: bash validation/eddie_abc_benchmark/submit_redesign.sh full SCENARIO REPLICATE(1..10)' >&2
  exit 2
fi
scenario="$2"; rep="$3"; attempt=redesign1
case "$scenario" in
  baseline_n100000_g10000_m50000|A_n200000_g10000_m50000|A_n500000_g10000_m50000|A_n1000000_g10000_m50000|B_n100000_g25000_m50000|B_n100000_g50000_m50000|B_n100000_g100000_m50000|C_n100000_g10000_m500000|C_n100000_g10000_m1000000|C_n100000_g10000_m2000000) ;;
  *) echo "Unknown redesign scenario: $scenario" >&2; exit 2 ;;
esac
[[ "$rep" =~ ^([1-9]|10)$ ]] || { echo 'Replicate must be 1..10.' >&2; exit 2; }
grep -Fq "$(cat source_id.txt)" study/abc_benchmarks/INSTALL_PASSED || {
  echo 'Verify the frozen package installation before submitting runs.' >&2; exit 3;
}
input="study/abc_inputs/redesign_attempt2/$scenario"
test -f "$input/READY" || { echo "Scenario is not READY: $input" >&2; exit 3; }
out="study/abc_benchmarks/full/$attempt/$scenario/rep$rep"
test ! -e "$out" || { echo "Preserving existing output: $out" >&2; exit 3; }
mkdir -p logs submitted
guard="submitted/redesign_${scenario}_rep${rep}"
mkdir "$guard" || { echo "Already submitted/attempted: $guard" >&2; exit 4; }
job_id=$(qsub -terse -w e -m ea -M s2745345@ed.ac.uk \
  -l h_rss=64G,h_vmem=64G,h_rt=48:00:00 \
  -v "ABC_SCENARIO=$scenario,ABC_REP=$rep,ABC_RESULT_ATTEMPT=$attempt" \
  -o logs -j y validation/eddie_abc_benchmark/job_redesign.sh) || { rmdir "$guard"; exit 1; }
printf '%s\n' "$job_id" > "$guard/job_id.txt"
printf 'full\t%s\t%s\t%s\t%s\t%s\n' "$attempt" "$scenario" "$rep" "$job_id" '64G/48h' >> submitted/jobs.tsv
echo "Submitted $scenario replicate $rep as job $job_id. Results go to $out."
