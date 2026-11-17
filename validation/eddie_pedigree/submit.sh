#!/bin/bash
# Send all six descendant-expansion scenarios in a guarded sequential chain.
set -eo pipefail
[[ "${1:-}" == all ]] || { echo "Usage: bash validation/eddie_pedigree/submit.sh all [attempt1]" >&2; exit 1; }
attempt="${2:-attempt1}"
[[ "$attempt" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "Invalid attempt label" >&2; exit 1; }
test -f source_manifest.csv || { echo "Run from the extracted pedigree-series bundle root." >&2; exit 1; }
base="${PCA_BASE_ROOT:-$HOME/HighlanderLab/jortiz/pca-benchmark/eddie_A1_n20k_g10k_m50k_20261116}"
test -f "$base/study/PILOT_READY" || { echo "A1 pilot must already have passed." >&2; exit 1; }
mail="${PCA_NOTIFY_EMAIL:-s2745345@ed.ac.uk}"
memory="${PCA_JOB_MEMORY:-64G}"
wall="${PCA_JOB_TIME:-48:00:00}"
budget="${PCA_MEMORY_BUDGET_GIB:-56}"
prior="${PCA_A1_JOB_ID:-62242996}"
hold=()
if qstat -j "$prior" >/dev/null 2>&1; then
  hold=(-hold_jid "$prior")
else
  for r in 1 2 3 4 5; do
    test -f "$base/study/runs/full/attempt1/g10000_rep$r/COMPLETE" || {
      echo "A1 full job is not active and its five COMPLETE markers are missing. Inspect A1 before sending larger jobs." >&2; exit 1;
    }
  done
fi
marker="submitted_all_$attempt"
mkdir "$marker" || { echo "Already submitted. Inspect jobs.tsv; do not duplicate jobs." >&2; exit 1; }
printf 'stage\tn\tjob_id\tmemory\twalltime\n' > "$marker/jobs.tsv"
prep=$(qsub -terse -w e -l "h_vmem=$memory,h_rt=$wall" -m ea -M "$mail" "${hold[@]}" \
  -v "PCA_BASE_ROOT=$base,PCA_MEMORY_BUDGET_GIB=$budget" validation/eddie_pedigree/prepare_job.sh)
printf 'prepare\tall\t%s\t%s\t%s\n' "$prep" "$memory" "$wall" >> "$marker/jobs.tsv"
previous="${prep%%.*}"
for n in 50000 100000 250000 500000 750000 1000000; do
  job=$(qsub -terse -w e -l "h_vmem=$memory,h_rt=$wall" -N "pedA_n$n" \
    -t 1-5 -tc 1 -hold_jid "$previous" -m ea -M "$mail" \
    -v "PCA_BASE_ROOT=$base,PCA_CASE_N=$n,PCA_MEMORY_BUDGET_GIB=$budget" \
    validation/eddie_pedigree/pair_job.sh pair "$attempt")
  printf 'paired\t%s\t%s\t%s\t%s\n' "$n" "$job" "$memory" "$wall" >> "$marker/jobs.tsv"
  # A separate check job waits for the WHOLE array; task completion order is not assumed.
  check=$(qsub -terse -w e -l h_vmem=4G,h_rt=01:00:00 -N "pedA_check$n" \
    -hold_jid "${job%%.*}" -m ea -M "$mail" \
    -v "PCA_BASE_ROOT=$base,PCA_CASE_N=$n" \
    validation/eddie_pedigree/pair_job.sh summary "$attempt")
  printf 'summary\t%s\t%s\t4G\t01:00:00\n' "$n" "$check" >> "$marker/jobs.tsv"
  previous="${check%%.*}"
done
cat "$marker/jobs.tsv"
echo 'All six scenarios submitted in sequence. Monitor with: qstat -u "$USER"'
