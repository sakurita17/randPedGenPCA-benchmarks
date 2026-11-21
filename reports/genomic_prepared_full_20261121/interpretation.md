# Prepared genotypes: local end-to-end validation and Eddie handoff

21 November2026. Numerical package sources unchanged. Experimental source lives
in validation/genomic_prepared/. All comparison metadata and checks are preserved.

36 fresh R workers completed:24 small correctness workers (three distinct seeds,
both H centering settings, two Masuda solvers, two variants) and12 medium workers
(three same-seed matched repetitions per solver/variant). All18 paired comparisons
passed Hx, Hutch++trace, eigenvalues, sign-aligned scores, explained proportions,
subspaces, full row IDs and final RNG-state checks. Independent earlier explicit
small-G/operator tests also passed44checks. This validates numerical comparability
to the existing randomized algorithm; it does not validate exact large-PCA accuracy.

Medium n2000/g1000/m4000: cached-full total2.005→1.202s, peakRSS547.83→384.56MiB;
reduced total1.952→1.212s, peakRSS549.72→389.89MiB (medians of3 independent processes).
Totals include preparation + Hutch++ + PCA but not shared Li construction. Tiny
n200/g100/m251 cases were slower with the new preparation due to overhead; no
universal performance claim is made. Large Eddie performance is still unmeasured.

Bundle07_A1_genomic_prepared_20261121 is prepared for a single sequential Eddie job
comparing saved n20k/g10k/m50k A1 inputs. No simulation or installation. Two solvers,
two genomic variants, three matched repetitions. Reuses one full Li with pedigree/
input/source/library hashes and records initial Li construction separately. The
same genotype matrix feeds the completed n1m study. This test isolates genomic
changes and does not pretend to rerun the million-animal end-to-end pipeline.

Inbreeding remains a separate known dominant setup cost for new large pedigrees.
No alternative inbreeding algorithm has been implemented or validated. Caching
only avoids repeating setup for an identical immutable pedigree; it does not
accelerate first construction or change the full H operator.
