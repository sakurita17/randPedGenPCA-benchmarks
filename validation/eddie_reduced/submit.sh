#!/bin/bash
set -eo pipefail
original="$HOME/HighlanderLab/jortiz/pca-benchmark/02_A_pedigree_g10k_m50k_20261117"
test -f source_manifest.csv || { echo 'Run from the extracted reduced-only bundle.' >&2; exit 1; }
# Do not overlap another costly full-method process.
status=$(qstat -u "$USER")
if echo "$status" | awk '$1 ~ /^622955/ {found=1} END {exit !found}'; then
  echo 'Old series jobs are still queued or running. Cancel only the superseded chain before sending this series.' >&2; exit 1
fi
mkdir submitted || { echo 'Already submitted; inspect submitted/jobs.tsv.' >&2; exit 1; }
printf 'n\tstage\tjob_id\th_rss\n' > submitted/jobs.tsv
previous=""
for n in 250000 500000 750000 1000000; do
  hold=(); [[ -n "$previous" ]] && hold=(-hold_jid "$previous")
  job=$(qsub -terse -w e -N "redA_n$n" -l h_rss=64G,h_rt=48:00:00 -t 1-5 -tc 1 \
    "${hold[@]}" -m ea -M s2745345@ed.ac.uk validation/eddie_reduced/job.sh fit "$n")
  printf '%s\tfit\t%s\t64G\n' "$n" "$job" >> submitted/jobs.tsv
  summary=$(qsub -terse -w e -N "redA_check$n" -l h_rss=4G,h_rt=01:00:00 \
    -hold_jid "${job%%.*}" -m ea -M s2745345@ed.ac.uk validation/eddie_reduced/job.sh summary "$n")
  printf '%s\tsummary\t%s\t4G\n' "$n" "$summary" >> submitted/jobs.tsv
  previous="${summary%%.*}"
done
cat submitted/jobs.tsv
