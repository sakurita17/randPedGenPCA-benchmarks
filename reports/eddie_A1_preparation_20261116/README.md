# A1 preparation checks, 16 November 2026

These files document infrastructure tests on the Mac with **200 pedigree animals,
100 genotyped animals and 80 markers**. They are not measurements of A1 or Eddie.
Twelve small explicit-reference operator checks, one paired pilot and five paired
repetitions passed. Each measured method used one CHOLMOD factor, retained all
PCA rows and passed the numerical agreement checks. Source checks confirm the
measured/accuracy/summary code matches the final source archive.

The final archive separately passed private scientific-package installation and
small explicit-reference validation. All 83 archived source hashes were verified;
no Mac binaries, input data or local results are included. Submission wiring was
tested with a fake qsub, including serial execution, holds, full-phase gating and
duplicate protection. No connection to Eddie or remote submission was made.

The first local build exposed a private-library path initialization issue; it was
fixed before freezing the final archive. Real Linux memory behavior, SGE resource
availability, and the full 20,000/10,000/50,000 experiment remain unmeasured.

Reproducible build and small check sequence from the repository root:

```bash
Rscript --vanilla validation/make_eddie_a1_bundle.R NEW_TEST_BUNDLE
cd output/NEW_TEST_BUNDLE
export PCA_SMOKE_TEST=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla validation/eddie_scalability/prepare.R
Rscript --vanilla validation/eddie_scalability/validate.R
Rscript --vanilla validation/eddie_scalability/pair.R pilot 1
Rscript --vanilla validation/eddie_scalability/summarise.R pilot
for task in 1 2 3 4 5; do
  Rscript --vanilla validation/eddie_scalability/pair.R full "$task" || break
done
Rscript --vanilla validation/eddie_scalability/summarise.R full
```

On macOS /usr/bin/time -l may require access to system process statistics outside
a restricted sandbox. Mock submission: python3 tests/check_eddie_a1_submission.py
from the repository root. Do not set PCA_SMOKE_TEST when running actual A1 on Eddie.
