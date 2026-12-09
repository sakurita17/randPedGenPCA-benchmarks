# randPedGenPCA 0.0.0.9003

* Use one production route for every pedigree/genotyping size: exact dependency
  reduction followed by one cached direct factorization shared by Hutch++ and PCA.
* Select reduced by default in PCA, standalone Hutch++ and implicit operators.
* Cholesky and PCG remain explicit experimental/reference options; no size-based
  strategy switch is introduced. Public calls need no solver selection.

# randPedGenPCA 0.0.0.9002

* OPT-002: expose solver, solver_tol, solver_maxiter and solver_preconditioner
  controls for PCA and Hutch++. Cached Cholesky remains the default.
* Add matrix-free PCG (approximate) and exact factor-dependency reduction options.
* Save plain solver diagnostics in the PCA diagnostic attribute.
* Require pedigreeTools >= 0.2.0.9002. No solver silently replaces a failed PCG run.

# randPedGenPCA 0.0.0.9001

* OPT-001 (2026-11-05): prepare one bound Masuda factorization per fixed H/CHC
  operator and share it between Hutch++ trace estimation and PCA iterations.
* Require pedigreeTools >= 0.2.0.9001 for the prepared-cache API.
* Preserve Gaussian/Rademacher draw order and the original U*d score convention.
* No target-population speedup has been claimed; see the benchmark change record.
