#!/bin/bash
# Replay only missing pairs using ORIGINAL frozen workers plus explicit h_rss.
set -eo pipefail
recovery=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
original="${PCA_ORIGINAL_ROOT:-$HOME/HighlanderLab/jortiz/pca-benchmark/02_A_pedigree_g10k_m50k_20261117}"
original=$(cd "$original" && pwd)
test ! -e "$recovery/record" || { echo "Recovery already prepared/submitted. Inspect record/jobs.tsv; do not repeat." >&2; exit 1; }
# Refuse to move output while any original series job might still be running.
while IFS=$'\t' read -r stage n id memory wall; do
  [[ "$stage" == stage ]] && continue
  if qstat -j "${id%%.*}" >/dev/null 2>&1; then
    echo "Original job ${id%%.*} is still active. Wait for the old chain to exit before recovery." >&2; exit 1
  fi
done < "$original/submitted_all_attempt1/jobs.tsv"
memory="${PCA_JOB_MEMORY:-64G}"
[[ "$memory" =~ ^[0-9]+G$ ]] || { echo "Use an integer GiB memory request, for example 64G." >&2; exit 1; }
memory_gib="${memory%G}"
[[ "$memory_gib" -ge 4 ]] || { echo "Memory request is too small." >&2; exit 1; }
budget=$((memory_gib * 7 / 8))
wall="${PCA_JOB_TIME:-48:00:00}"
mail="${PCA_NOTIFY_EMAIL:-s2745345@ed.ac.uk}"
if [[ "${PCA_SMOKE_TEST:-0}" != 1 ]]; then
  source /etc/profile
  module load R/4.4
fi
Rscript --vanilla "$recovery/validation/eddie_recovery/preflight.R" plan "$original" "$recovery"
Rscript --vanilla "$recovery/validation/eddie_recovery/preflight.R" archive "$original" "$recovery"
IFS= read -r base < "$recovery/record/base_root.txt"
printf 'stage\tn\ttasks\tjob_id\th_rss\th_rt\n' > "$recovery/record/jobs.tsv"
cd "$original"
previous=""
while IFS=$'\t' read -r n ranges; do
  [[ "$n" == n ]] && continue
  hold=()
  [[ -n "$previous" ]] && hold=(-hold_jid "$previous")
  if [[ "$ranges" != NONE ]]; then
    IFS=',' read -r -a segments <<< "$ranges"
    for tasks in "${segments[@]}"; do
      job=$(qsub -terse -w e -l "h_rss=$memory,h_rt=$wall" -N "pedR_n$n" \
        -t "$tasks" -tc 1 "${hold[@]}" -m ea -M "$mail" \
        -v "PCA_BASE_ROOT=$base,PCA_CASE_N=$n,PCA_MEMORY_BUDGET_GIB=$budget" \
        validation/eddie_pedigree/pair_job.sh pair attempt1)
      printf 'retry\t%s\t%s\t%s\t%s\t%s\n' "$n" "$tasks" "$job" "$memory" "$wall" >> "$recovery/record/jobs.tsv"
      qstat -j "${job%%.*}" > "$recovery/record/job_${job%%.*}_request.txt" 2>&1 || true
      previous="${job%%.*}"
      hold=(-hold_jid "$previous")
    done
  fi
  summary=$(qsub -terse -w e -l h_rss=4G,h_rt=01:00:00 -N "pedR_check$n" \
    "${hold[@]}" -m ea -M "$mail" -v "PCA_BASE_ROOT=$base,PCA_CASE_N=$n" \
    validation/eddie_pedigree/pair_job.sh summary attempt1)
  printf 'summary\t%s\tall\t%s\t4G\t01:00:00\n' "$n" "$summary" >> "$recovery/record/jobs.tsv"
  previous="${summary%%.*}"
done < "$recovery/record/jobs_plan.tsv"
cat "$recovery/record/jobs.tsv"
echo 'Recovery submitted. Original passed pairs and all scientific inputs are preserved.'
