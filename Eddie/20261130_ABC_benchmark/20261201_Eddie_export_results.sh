#!/usr/bin/env bash
set -euo pipefail

ROOT="$HOME/HighlanderLab/jortiz/pca-benchmark/eddie_abc_scenarios_20261129"
cd "$ROOT"

source_runs="study/abc_benchmarks/full/redesign1"
source_inputs="study/abc_inputs/redesign_attempt2"
export_root="study/exports/20261130_cattle_pedigree_genotype_marker_scalability"
archive="study/exports/20261130_cattle_pedigree_genotype_marker_scalability.tar.gz"

test -f "$source_runs/all_runs.csv" || { echo "Falta all_runs.csv; corre primero summarise.R." >&2; exit 2; }
test -f "$source_runs/all_stage_timings.csv" || { echo "Falta all_stage_timings.csv; corre primero summarise.R." >&2; exit 2; }
test ! -e "$export_root" || { echo "Ya existe $export_root; no se sobrescribió." >&2; exit 3; }
test ! -e "$archive" || { echo "Ya existe $archive; no se sobrescribió." >&2; exit 3; }

mkdir -p "$export_root/tables" "$export_root/run_results" "$export_root/scenario_inputs" \
  "$export_root/eddie_job_records" "$export_root/software_provenance"

cp "$source_runs/summary.csv" "$source_runs/all_runs.csv" \
  "$source_runs/all_stage_timings.csv" "$export_root/tables/"
cp "$source_inputs/scenario_design.csv" "$source_inputs/scenario_manifest.csv" \
  "$export_root/tables/"

for run in "$source_runs"/*/rep[0-9]*; do
  test -f "$run/COMPLETE" || continue
  scenario=$(basename "$(dirname "$run")")
  rep=$(basename "$run")
  dest="$export_root/run_results/$scenario/$rep"
  mkdir -p "$dest"
  for f in pca_result.rds summary.csv stage_timings.csv COMPLETE \
           run_manifest.txt session_info.txt POSTRUN_VALIDATION_NOTE.txt; do
    test ! -f "$run/$f" || cp "$run/$f" "$dest/"
  done
  for ext in time stdout stderr; do
    test ! -f "$run.$ext" || cp "$run.$ext" "$dest/"
  done
done

for d in "$source_inputs"/*; do
  test -d "$d" || continue
  scenario=$(basename "$d")
  dest="$export_root/scenario_inputs/$scenario"
  mkdir -p "$dest"
  for f in individuals.txt pedigree.txt genotyped_ids.txt marker_ids.txt \
           validation_summary.csv scenario_manifest.csv genotypes.fam genotypes.bim; do
    test ! -f "$d/$f" || cp "$d/$f" "$dest/"
  done
done

if test -f submitted/jobs.tsv; then
  cp submitted/jobs.tsv "$export_root/eddie_job_records/"
  awk -F '\t' '$1=="full" && $2=="redesign1" {print $5}' submitted/jobs.tsv |
    sort -u | while read -r job; do
      test -n "$job" || continue
      qacct -j "$job" > "$export_root/eddie_job_records/qacct_${job}.txt" 2>&1 || true
    done
fi
qacct -j 63308105 > "$export_root/eddie_job_records/qacct_63308105_recovery.txt" 2>&1 || true

for f in source_id.txt benchmark_source.txt package_source_manifest.txt; do
  test ! -f "$f" || cp "$f" "$export_root/software_provenance/"
done
test ! -f study/abc_benchmarks/INSTALL_PASSED || \
  cp study/abc_benchmarks/INSTALL_PASSED "$export_root/software_provenance/"
test ! -f SHA256SUMS.txt || \
  cp SHA256SUMS.txt "$export_root/software_provenance/package_source_checksums_sha256.txt"

pca_count=$(find "$export_root/run_results" -type f -name pca_result.rds | wc -l | tr -d ' ')
complete_count=$(find "$export_root/run_results" -type f -name COMPLETE | wc -l | tr -d ' ')
input_count=$(find "$export_root/scenario_inputs" -mindepth 1 -maxdepth 1 -type d | wc -l | tr -d ' ')
printf 'PCA results: %s\nCompleted runs: %s\nScenario metadata folders: %s\n' \
  "$pca_count" "$complete_count" "$input_count"
test "$pca_count" -eq 100
test "$complete_count" -eq 100
test "$input_count" -eq 10

(cd "$export_root" && find . -type f ! -name file_checksums_sha256.txt -print0 | sort -z | xargs -0 sha256sum > file_checksums_sha256.txt)
tar -czf "$archive" -C "$export_root" .
du -sh "$export_root"
ls -lh "$archive"
echo "Export finished: $ROOT/$archive"
