# Implicit computation of the genomic relationship matrix-vector product (Gx)

Following VanRaden (2008), the genomic relationship matrix is defined as
G = ZZ'/k, where Z = M - 2P is the centred genotype matrix obtained by
subtracting from the marker incidence matrix M (coded 0/1/2 for the
reference-allele dosage) the matrix of expected genotype contents
P = 2p1', with p the vector of allele frequencies, and k = 2 * sum_j
p_j(1 - p_j) the scaling constant. Three centring conventions are
supported: a fixed conceptual base of p = 0.5 (the convention required by
the metafounder framework of Legarra et al., 2009/2015, for which
Z = M - 1 and k = m/2 with m the number of markers), the observed sample
frequencies p = colMeans(M)/2, and externally supplied frequencies (e.g.
from a reference population).

For large marker panels, forming G explicitly (an n x n dense matrix,
with n the number of genotyped individuals) is often unnecessary: most
downstream operations only require the product G %*% X for some matrix
X (e.g. solving mixed-model equations, computing the single-step matrix
H, or estimating metafounder parameters by AI-REML). `getGx()`
implements this product implicitly as

  Gx = (Z Z' X) / k + epsilon * X,

without ever materialising the full Z or G matrices. The marker set is
processed in column blocks of size `blockSize`: for each block, the
corresponding columns of Z are centred on the fly
(`center_genotype_block()`), the partial product Z_block %*%
crossprod(Z_block, X) is accumulated, and the global scaling by k and
the ridge term epsilon * X are applied once, after the loop, to the
accumulated sum. This block-wise strategy makes `getGx()` applicable to
file-backed genotype sources (`big.matrix`, `BEDMatrix`) that do not fit
in memory, since only one block of M and the running accumulator need to
be held at a time (`blockOperation()`).

## Alignment with Aguilar et al. (2011)

Aguilar, Misztal, Legarra & Tsuruta (2011, J. Anim. Breed. Genet. 128,
422-428) benchmarked alternative implementations of G = ZZ'/k in
Fortran and showed that the fastest strategy (their "OPTML" variant) is
to (i) build the centred matrix Z first, using a small precomputed table
of centring coefficients indexed by genotype dosage (0, 1, 2), (ii)
delegate the matrix product Z Z' to an optimised BLAS routine (DGEMM, as
provided by ATLAS or MKL), and (iii) apply the scaling by k as a single
pass at the end, rather than interleaving centring and scaling inside
the multiplication loop. They reported speed-ups of 4-15x over naive
nested-loop code from this separation alone, and noted that linking
against an optimised BLAS library yielded the largest additional gain
with no extra programming effort.

`getGx()` follows the same separation of concerns translated to R: each
block is centred explicitly before any multiplication
(`center_genotype_block()`), the products Z_block %*% crossprod(Z_block,
X) are computed through R's native matrix-multiplication operators
(`%*%`/`crossprod`), which dispatch to the BLAS library linked to R --
exactly the routines Aguilar et al. found to dominate performance -- and
the division by k and addition of the ridge term epsilon * X are
deferred to a single operation after the block loop. As a consequence,
the performance of `getGx()` for large genotype panels benefits directly
from linking R against an optimised BLAS implementation (e.g. OpenBLAS
or MKL), without any change to the R code itself, mirroring the
conclusion of Aguilar et al. (2011) that the choice of BLAS backend is
the single largest determinant of computing time for this operation.

One difference from Aguilar et al. (2011) concerns missing genotypes:
they scale each individual i by its own k_i = 2 * sum over non-missing
loci of p_j(1 - p_j) (following VanRaden, 2008), whereas the current
implementation zero-imputes centred missing values
(`center_genotype_block()`) and divides by a single global k computed as
if no genotypes were missing. This is noted as an open point (see TODO
in `getGx()`) that has not yet been resolved.

# Use of getGx() inside getHx()

`getHx()` computes the matrix-vector product H %*% X, where H is
Legarra et al.'s (2009) single-step relationship matrix combining
pedigree and genomic information for a population split into genotyped
and non-genotyped individuals, without ever forming H, A, A22 or G
explicitly. The computation follows the Woodbury/Schur-complement
identity that expresses H in terms of A and the contrast (G - A22) on
the genotyped subset:

  H = A + A[, g] A22^{-1} (G - A22) A22^{-1} A[g, ],

with g the index set of genotyped individuals.

Implicitly, `getHx()`:

1. Obtains A %*% X via `oraculumLi()`, which solves the system (L L') Y
   = X using the (sparse, lower-triangular) Cholesky factor `Li` of
   A^{-1}, and splits the result into the non-genotyped block Z1 and the
   genotyped block Z2.
2. Computes A22^{-1} Z2 implicitly with `implicitMasuda()` (the
   Schur-complement / Colleau-style algorithm of Masuda et al., which --
   in the spirit of the same paper's treatment of A22 -- avoids forming
   A22 or its inverse and only operates on the genotyped subset).
3. Feeds the result into `getGx()` to obtain Y2 = G %*% (A22^{-1} Z2)
   (with the requested centring/epsilon/blockSize), implicitly applying
   the genomic relationship matrix to that intermediate product. This is
   the step where the implicit-G machinery described above plugs into
   the single-step recursion.
4. Forms the contrast D2 = Y2 - Z2 = (G - A22) A22^{-1} Z2, propagates it
   back through another implicit A22^{-1} product and then through
   `oraculumLi()` to obtain its contribution D1 to the non-genotyped
   block, and assembles the final result as
   HX[non-genotyped] = Z1 + D1 and HX[genotyped] = Y2.

In this way, `getGx()` supplies the only point at which genomic
information enters the single-step product H %*% X, and the efficient,
block-wise, BLAS-backed implicit evaluation of G %*% X described above
propagates directly into the efficiency of `getHx()` (and, in turn, of
`getGammaL()`, which relies on `getHx()` for AI-REML estimation of
metafounder parameters).
