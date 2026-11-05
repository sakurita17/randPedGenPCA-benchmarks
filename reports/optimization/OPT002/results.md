# OPT-002 measured results

Mac, 24 GiB physical RAM; one computational thread; fixed 20,000-animal pedigree, 1,000 markers, seed 123, rho=5, q=4, l=20 and 50 trace vectors. Each final entry is the median of three fresh-process runs.

| Genotyped | Strategy | Median PCA (s) | Median peak RSS (MiB) | Speed vs cached Cholesky |
|---:|---|---:|---:|---:|
| 500 | cholesky | 7.752 | 783.3 | 1.00x |
| 500 | pcg | 17.606 | 715.1 | 0.44x |
| 500 | reduced | 2.982 | 616.4 | 2.60x |
| 4,000 | cholesky | 6.221 | 1038.2 | 1.00x |
| 4,000 | pcg | 14.616 | 1080.5 | 0.43x |
| 4,000 | reduced | 5.343 | 873.5 | 1.16x |

All 18 final runs passed convergence and the declared eigenvalue, aligned-score, subspace, trace and variance-proportion accuracy checks (threshold 1e-6 against cached Cholesky). The maximum PCG relative eigenvalue error was below 1.7e-11 and the maximum aligned-score error below 7.1e-11. Reduction is algebraically exact; remaining differences are floating-point effects.

## Interpretation

* For these two saved datasets, use the explicit `solver="reduced"` option when prioritizing measured end-to-end runtime. It also had the lowest median process peak RSS here. Cholesky was the default in the measured version; the subsequent production version uses this same reduced implementation by default for all sizes.
* With 500 genotyped, the reduced solver was 2.60x as fast as cached Cholesky; with 4,000 it was 1.16x as fast. This does not establish a universal winner for other pedigrees.
* This Jacobi-PCG implementation at tolerance 1e-10 was slower in both cases. It used less median RSS than Cholesky at 500 genotyped, but more at 4,000. Avoiding a factorization does not guarantee lower whole-process peak RSS; R allocations, RHS and genomic operations also matter.
* Prototype measurements and the separate ancestor-traversal improvement are retained. The optimized traversal selected exactly the same individuals; it removed repeated named-list searches and queue copying.

## Component review

A separate native profvis run of the final reduced strategy sampled 2.78 s (500 genotyped) and 4.84 s (4,000). In the 4,000 case, getGx accounted for 1.82 sampled seconds (37.6%), while the one-time Cholesky preparation accounted for 2.10 s (43.4%). oraculumLi accounted for 0.02 s in that profile. These are inclusive sampled times and must not be summed with their parents; short-function estimates have coarse sampling resolution.

getGx is now a substantial candidate for a later optimization, alongside remaining one-time factorization cost. The oraculumLi implementation computes A X correctly and did not dominate these profiles; only its misleading comment was corrected. No genomic-kernel rewrite was mixed into the solver study.

## Artifacts

* `comparison.html`: self-contained English comparison tables and component review.
* `change_record.json`: source commits/hashes, settings, prototype/final measurements and native-profile hashes.
* `final/g500/` and `final/g4000/`: all repetitions, accuracy checks, RSS logs and representative solver histories.
* `component_profile_times.csv`: selected native-profile sampled times.
* Full native HTML profiles: `output/profvis_OPT002_final_20261105/reduced_g500/profile.html` and corresponding `reduced_g4000/`.

The native profiles are separate from unprofiled timings. Results apply to this machine, implementation, input and configuration. No code or report was pushed to GitHub by this work.
