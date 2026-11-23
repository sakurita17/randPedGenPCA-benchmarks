# B4 million-animal pilot

One run per variant, both reduced + cached CHOLMOD. User-transcribed evidence.

- Total measured algorithm time: 620.266 to 134.197 s; 4.622x speedup, 78.36% reduction. Includes prepared-genotype setup.
- Median claims are not appropriate: only one run per variant.
- Peak RSS: 20.566 to 11.086 GiB.
- Shared full Li construction: 7159.086 s, reported separately; saved for full-phase reuse.
- Operator and spectral agreement gates passed; max subspace error 2.776e-14.
- This is a reference-versus-prepared genomic comparison, not repeated-original-Masuda versus reduced.
- Full B1-B4 remains unsubmitted as of last user output.
