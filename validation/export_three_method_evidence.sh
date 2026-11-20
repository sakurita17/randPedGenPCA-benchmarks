#!/bin/bash
# Read-only evidence collection on Eddie; no qsub, qdel, installation or simulation.
set -eo pipefail
cd "$HOME/HighlanderLab/jortiz/pca-benchmark"
name=evidence_three_methods_20261120
test ! -e "$name" && test ! -e "$name.tar.gz" || { echo 'Evidence export exists; preserve it and inspect before repeating.' >&2; exit 1; }
roots=(eddie_A1_n20k_g10k_m50k_20261116 02_A_pedigree_g10k_m50k_20261117 03_A_recovery_h_rss_20261117 04_A4_stage_diagnostic_20261118_v2 05_A_reduced_only_20261119)
for root in "${roots[@]}"; do test -d "$root" || { echo "Missing experiment: $root" >&2; exit 1; }; done
mkdir -p "$name/files" "$name/accounting"
find "${roots[@]}" \
  -type d \( -name R-library -o -name packages -o -name profile_files \) -prune -o \
  -type f \( -name '*.csv' -o -name '*.tsv' -o -name '*.txt' -o -name '*.log' -o -name '*.Rprof' \
  -o -name '*.o[0-9]*' -o -name protocol.rds -o -name solver_diagnostics.rds \
  -o -name config.rds -o -name reference.rds -o -name '*exit_status*' \
  -o -name COMPLETE -o -name CASE_PASSED -o -name SUMMARY_PASSED -o -name READY -o -name VALIDATED \) \
  -print0 > "$name/file_list.nul"
tar --null -T "$name/file_list.nul" -cf - | tar -xf - -C "$name/files"
for job in 61340204 61345890 62242996 62244391 62295534 62295538 62400511 62401075 62486337 62486340 62486342 62486345 62486347 62486350 62486352 62486354; do
  qacct -j "$job" > "$name/accounting/qacct_$job.txt" 2>&1 || true
done
qstat -u "$USER" > "$name/accounting/qstat_at_export.txt" 2>&1 || true
printf 'Exported UTC: %s\nInput genotype matrices and fit.rds excluded. No compute jobs were submitted.\nAccounting files may state unavailable if old records expired.\n' "$(date -u)" > "$name/EXPORT_INFO.txt"
find "$name/files" "$name/accounting" -type f -print0 | xargs -0 sha256sum > "$name/SHA256SUMS.txt"
tar -czf "$name.tar.gz" "$name"
echo "Download: $HOME/HighlanderLab/jortiz/pca-benchmark/$name.tar.gz"
ls -lh "$name.tar.gz"
