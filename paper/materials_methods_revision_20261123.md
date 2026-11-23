# Revision of the supplied Materials and Methods

23November2026. Canonical manuscript source:methods.tex. The single current document is methodology_working_draft.pdf, containing both
Materials and Methods and verified results. The superseded methods-only preview
is preserved in archive/materials_methods_revised_20261123.pdf. Both sections
are compiled through main_draft.tex; methods.tex remains the methodology source.

## Input and preservation

The later supplied attachment5b8224a3-7997-49b9-a312-951094ed4f98 contains the
actual Methods text. It is preserved byte-for-byte in
archive/user_methods_original_20261123.tex,including its truncated initial section
command. The prior generated Methods version is preserved in
archive/methods_before_user_text_20261123.tex and in git history.

The earlier Desktop HTML was inspected but contained only the initial ChatGPT
interface,not the manuscript body. No manuscript content was inferred from it.

## Substantive revisions

| Original point | Revision and reason |
| --- | --- |
| Hx obtained by solving a full H-inverse system | State the equivalent identity but describe the implemented closed-form pedigree/genomic correction sequence;there is no generic outer H-inverse solve |
| Ainv22 notation | Distinguish inverse(A22) from the22principal block of inverse(A) |
| Ainv=Tinv*Dinv*Tinv' | Correct to Ainv=Tinv'*Dinv*Tinv for A=TDT' |
| Li described as a Cholesky factor of Ainv | Define inverse relationship factor F=Li with F'F=Ainv;avoid the incorrect FF'=Ainv orientation |
| Globally triangular Li with metafounders | Define upper R_gamma=chol(Gamma_inv) and F=blockdiag(R_gamma,D_N^-1/2)*Tinv;F need not be globally lower triangular |
| Ordinary inbreeding attributed to Meuwissen1992 | Match the actual pedigreeTools source citation:Sargolzaei/Iwaisaki2005;do not attribute code to another algorithm |
| G products without preparation details | Specify global scaling,epsilon,centering0.5 versus observed/supplied frequencies,NA policy,ordinary-matrix blocking and explicit prepared-genotype reuse |
| Repeated solves in the H oracle | Describe one cached auxiliary CHOLMOD factor reused across both inverse-block products and the shared trace/PCA operator |
| Reduced model scope | Explain exact dependency-closed factor marginalization and preserve full pedigree AX products/allnoutputs |
| Vector-only embedding in a block algorithm | Use n-by-r zero embedding,distinct genotypeZ and workingBblocks,and a dimensionally consistent genomic correction |
| Inconsistent masuda/masuda2016/masuda2017 keys | Use verified masuda2017;retain verified Colleau2002/2017,Lee2025,and Legarra2015 references |
| RCoreTeam2026 from the original text | Omit the unverified year-specific key;final R citation should come from citation() in the actual analysis environment,not the current calendar year |

The revised source retains the author's oracle-first structure,then continues
with randomized PCA,Hutch++,simulation,validation and performance accounting.
The score convention remains U*lambda and the trace parameter50 retains its
actual17/33allocation;no scientific implementation was changed.

## Numerical factor audit

check_factor_identities.R checks the precision-factor orientation,the correct
T/D inverse order and the AX sparse-solve identity against explicit small
covariances. Both ordinary and two-correlated-metafounder cases passed below
1e-12,with observed errors below3e-16. Results:revision_factor_checks.csv.
These checks substantiate algebraic notation;they are not new scalability runs
or a large-metafounder performance benchmark.

Large completed experiments used no supplied Gamma. The metafounder section
describes supported functionality and its factor convention,not measured
million-individual metafounder performance. Current B output remains pending.

## Bibliography and compilation

Added primary references for Colleau2002/2017,Lee2025,Legarra2015,
Sargolzaei/Iwaisaki2005,and Aguilar2011. Author/year/DOI metadata were checked
against publisher records and/or author-hosted material. Both previews use
natbib,algorithm and algpseudocode. To incorporate methods.tex in another
manuscript,provide these packages plus amsmath/amssymb and hyperref (the oracle
heading uses texorpdfstring). Bibliography style can be changed to journal rules.
