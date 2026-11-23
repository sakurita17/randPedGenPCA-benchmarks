# Source and implementation audit

Checked23November2026. Draft equations and implementation descriptions were traced
to the local source commits and benchmark scripts, not inferred from profiler
parent-function names. External references establish background, not authorship
or novelty of this specific code.

| Reference key | Primary source / metadata | Role |
| --- | --- | --- |
| halko2011 | [Author preprint](https://arxiv.org/abs/0909.4061), [published DOI](https://doi.org/10.1137/090771806) | Randomized range-finding framework |
| meyer2021 | [Author preprint](https://arxiv.org/abs/2010.09649), [published DOI](https://doi.org/10.1137/1.9781611976496.14) | Hutch++ trace framework |
| vanraden2008 | [PubMed record](https://pubmed.ncbi.nlm.nih.gov/18946147/), [DOI](https://doi.org/10.3168/jds.2007-0980) | Genomic relationship scaling background |
| masuda2017 | [PubMed metadata](https://pubmed.ncbi.nlm.nih.gov/28177357/), [publisher record](https://academic.oup.com/jas/article/95/1/49/4703174), [DOI](https://doi.org/10.2527/jas.2016.0699) | Indirect genotyped inverse-block product;author list/DOI verified;full publisher retrieval unavailable in this audit |
| stranden2017 | [Publisher full text](https://onlinelibrary.wiley.com/doi/10.1111/jbg.12257) | Prior sparse/direct Cholesky strategies in ssGBLUP;not the same application as randomized PCA |
| chen2008 | [Author-hosted paper](https://people.clas.ufl.edu/hager/files/cholmod_alg.pdf), [DOI](https://doi.org/10.1145/1391989.1391995) | CHOLMOD numerical library;the present code requests simplicial LDL' even though the cited paper title mentions supernodal factorization |

The Masuda bibliography entry uses the main title without the introductory
Technical note label. Final reference-manager import can restore publisher
formatting. The literature check is targeted and is not a systematic novelty
review.

## Implementation-specific audit points

- pedigreeTools:getLInv/relfactorInv and Dmat/inbreeding match the recorded
  full-factor preparation chain;inbreeding already calls compiled C.
- prepareMasuda uses Matrix::Cholesky(perm=TRUE,LDL=TRUE,super=FALSE),with an LU
  fallback. Study workers require one CHOLMOD factor;do not call the fallback
  a successful CHOLMOD run.
- masuda_dependency_closure follows actual nonzero row dependencies in Li.
  The mathematical argument in methods.tex derives the marginal covariance
  from a block-triangular factor and retains full outer AX products.
- getGx and prepareGx preserve one global denominator and epsilon*X,including
  the software's existing zero-imputed centered missingness convention.
- randRangeFinderHx makes one K application per q iteration;randHxSVD outputs
  x=u*d,sdev=sqrt(d/(n-1)),and spectral varProps=d/trace. Those sdev/varProps
  fields should not be inferred from the empirical covariance of x=u*d.
- hutchHxOracle uses s=round(numVectors*sketchFrac/2),t=numVectors-s;
  at50,this is17/33 with up to67logical vector products,not50.
- validation/eddie_pedigree/fit.R times rhpca(pedigree,M),including Li.
  validation/eddie_opt003/worker.R times stages after loading a shared Li.
  validation/eddie_B separates persistent Li preparation from per-fit stages.

No scientific source or benchmark parameters were changed during this writing
step. The working draft captures the implementation as it exists.
