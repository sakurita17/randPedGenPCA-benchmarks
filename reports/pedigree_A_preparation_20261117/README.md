# Pedigree series preparation checks, 17 November 2026

No A2-A7 task has been sent to Eddie by the assistant. Local checks used n=400,
600 and 1,000, g=100, m=80, five paired repetitions per size: **30 PCAs**, all
paired accuracy, CHOLMOD, score-row and constant-reduced-closure checks passed.
The source of input genotypes and installed packages was the existing small A1
fixture/library, not another simulation or installation. These timings are
not large-study results. Source/measurement scripts match the committed version.

Preparation verified nested parent prefixes and exact preservation of existing
relationships in a small explicit fixture. Memory-budget and missing-predecessor
gates were tested and rejected work before measured PCAs. A fake qsub/qstat test
verified all 13 job dependencies, arrays tc1, whole-array summaries, duplicate
guards, and both active/completed A1 handling. No scheduler was contacted.

The final archive also completed small preparation with the updated loader for
the saved 200-animal A1 validation fixture. All 13 source-manifest entries passed;
the archive includes no large input, compiled library or local smoke results.
Actual Linux memory behavior, million-animal factor fill-in and real scheduler
execution remain untested. Do not infer feasibility from the small timings.

Reproduce the small checks in a NEW bundle:

```bash
Rscript --vanilla validation/make_eddie_pedigree_bundle.R NEW_CHECK_BUNDLE
cd output/NEW_CHECK_BUNDLE
export PCA_SMOKE_TEST=1
export PCA_BASE_ROOT=/absolute/path/to/a/completed/small/A1/bundle
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla validation/eddie_pedigree/prepare.R
for n in 400 600 1000; do
  export PCA_CASE_N="$n"
  for r in 1 2 3 4 5; do
    Rscript --vanilla validation/eddie_pedigree/pair.R full "$r" || exit "$?"
  done
  Rscript --vanilla validation/eddie_pedigree/summarise.R full || exit "$?"
done
```

The full local run is under output/pedigree_A_local_check_20261117. Final bundle
source is commit479e26e. After creating its final archive the guide and archive
are preserved unchanged; this report records evidence without editing that
archive. The small Mac /usr/bin/time -l checks required system process statistics
access outside a restricted sandbox.
