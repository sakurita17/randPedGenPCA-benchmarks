# Reduced-only continuation checks

Two small sizes (n600/1000, g100/m80), five runs each, passed process completion,
score-row, CHOLMOD factor, orthogonality, score scaling and five-run eigenvalue/
aligned-score agreement checks. These are local infrastructure results, not
large-N results or exact-eigenvalue validation. No full solver is measured.

Existing frozen reduced fit.R, genotype/pedigree data and A1 private library
were reused. The Mac memory measurement required system process statistics
access. Mock scheduler checks verified four arrays/four summaries, tc1, correct
RSS requests, previous-summary dependency, duplicate protection and refusal
while obsolete old jobs remain queued/running. No scheduler was contacted.

The archive hashes were verified; it contains no data or installed packages.
Large execution and old-chain cancellation have not been confirmed by user.
Source commit91aa2ad. Build via validation/make_eddie_reduced_bundle.R with a
NEW name. Small checks from a NEW test bundle use:

```bash
export PCA_SMOKE_TEST=1
for n in 600 1000; do
  for r in 1 2 3 4 5; do
    Rscript --vanilla validation/eddie_reduced/run.R fit /absolute/path/to/small/original "$n" "$r" || exit "$?"
  done
  Rscript --vanilla validation/eddie_reduced/run.R summary /absolute/path/to/small/original "$n" 0 || exit "$?"
done
```

Anchor original_manifest.csv must match that small original's frozen manifest,
with source_manifest.csv regenerated BEFORE running the test. No production
input should be substituted silently for a small fixture.
