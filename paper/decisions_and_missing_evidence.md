# Decisions and missing evidence before submission

Status at23November2026. These items define limits of the current claims; they
are not a reason to discard the completed implementation work.

## Scientific definitions to keep explicit

- The target is the leading eigenspectrum of H(or JHJ), not prcomp(H) with its
  default data centering/scaling. Small exact references should use the symmetric
  eigendecomposition of the intended operator.
- Existing scores follow the supplied algorithm:X=U*lambda. Spectral proportions
  lambda/trace(K) are not the empirical variance fractions of those coordinates.
  Confirm the reporting/plotting convention with the supervisor before finalizing
  terminology. Do not change saved outputs or relabel legacy scores silently.
- q counts single K applications in subspace iteration. It is not interchangeable
  with the q parameter in a general SVD implementation applying both A and A'.
- numVectorsTrace50 draws17sketch+33residual probes and uses up to67logical vector
  products through three block operator calls. Do not write a50-matvec budget.
- Reduced auxiliary precision is derived from a dependency-closed inverse factor.
  It is not a principal-block deletion of the full precision. All n PCA rows stay.
- Cached sparse factorization,Schur complements,ancestral dependency ideas and
  Hutch++ have prior literature. The current audit does not establish priority or
  justify claims of a novel mathematical identity or the first such method.

## Statistical and numerical validation still to consolidate

- Summarize the existing small exact-PCA runs only after auditing their raw
  settings,score conventions and trace normalization. Files exist in
  eddie_results/followup_exact_20261031_182613_143735/ but were not reanalyzed for
  this writing draft. They are not automatically publication-ready.
- Run the proposed independent-seed study of Hutch++ against explicit trace(K)
  on feasible small matrices. Separate trace-estimation error,eigenvalue
  approximation error and their combined effect on spectral proportions.
- Assess nearly repeated eigenvalues using subspaces or principal angles rather
  than demanding component-wise identity. Sign alignment alone is not enough
  for arbitrary rotations within a degenerate eigenspace.
- Same-seed runtime repetitions are not independent accuracy trials or confidence
  intervals for the randomized method. Timing IQR is not a confidence interval.

## Raw evidence to collect

- OPT003 job62620969:original study/summary.csv,measurements.csv,checks.csv,
  shared_setup.csv,worker session files,solver diagnostics,protocol/checksum records
  and scheduler accounting. Current local result tables are faithful user-pasted
  transcriptions,not a downloaded raw evidence bundle.
- Current A1/A2/A3 m50k paired raw summaries and completion/accounting records.
  Do not fill missing controlled three-method cells using historical m1000 runs.
- Exact CPU model,OS,resolved R patch version,Matrix and BLAS/LAPACK versions,
  scientific package commits,thread settings and node/job mappings from the
  actual saved sessions. The R/4.4 module label is not a complete environment.
- Details of interrupted full-system factorization attempts. Preserve censored
  times and scheduler causes; never invent a completed time or intrinsic size
  boundary. An h_rss request error is not proof of algorithmic infeasibility.

## Experiment status and design limitations

- Experiment B pilot62638433 is submitted;last observed qw. Await its PASSED,
  numerical tables and measured memory before full B1-B4 submission. Full B1-B4
  has five planned repeats per g. Higher g requires additional transmitted
  genotypes and measured resource gates. No results are available yet.
- Experiment A increases pedigree depth as n increases and keeps the original
  genotyped cohort. This is not an n-only effect with age/depth held constant.
- Initial B subsets are nested within that original cohort; larger B scenarios
  must document how generation/ancestry coverage changes when adding genotypes.
- Markers are synthetic and independent. Do not describe them as empirical WGS,
  realistic linkage disequilibrium,or a validated real-population application.
- Full Li construction is still dominated by inbreeding at n1m. Caching avoids
  repeated setup but does not accelerate the first construction. Report cold
  preparation separately from repeated operator/PCA costs.
- Prepared blocks retain all Z in RAM. Lowest time and lowest memory occur in
  different variants in the matched test; do not claim both universal optima.

## Publication and packaging

Finalize journal,author/contributor list,novelty positioning,data/software access,
release/DOI and license statements. Source commits currently provide local
traceability; remote publication and archival availability must be verified and
performed only with authorization. Choose final tables/figures after raw-evidence
collection. The working PDF is a draft and should not be presented as a completed
paper or proof that pending experiments succeeded.
