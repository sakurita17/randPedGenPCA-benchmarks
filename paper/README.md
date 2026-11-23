# Paper writing workspace

Working record:23November2026. Revised from the supplied manuscript Methods text. Documents are in English. This is a methods and
verified-results draft, not a complete submission-ready paper. No running job,
scientific package or benchmark input was changed to produce it.

## Start here

- methodology_working_draft.pdf:the single current document, containing revised Materials and Methods and verified results, including the pedigree series up to one million animals.
- archive/:historical inputs and the superseded methods-only PDF; use the main document above for review.
- materials_methods_revision_20261123.md:exact changes from the supplied text and their reasons.
- methods.tex:copy/adapt the methodology into the manuscript.
- results_verified.tex:available numerical findings, with timing boundaries.
- references.bib:reference entries with verified author/year/DOI metadata.
- evidence_register.csv:what supports each claim and what remains pending.
- decisions_and_missing_evidence.md:items to settle before journal submission.
- research_log.csv:append a dated entry whenever code, tests or results change.
- source_audit.md:scientific literature links and the code/implementation audit.

## The scientific story

The main task is obtaining leading spectral components of a hybrid relationship
operator without constructing a dense H. Three layers support that task:

1. Mathematical target:the exact H/G definitions and implicit pedigree/genomic
   products. Exact auxiliary reduction preserves these products.
2. Randomized approximation:the range finder approximates the leading spectrum;
   Hutch++ estimates the trace used for spectral proportions.
3. Implementation efficiency:reuse sparse factors, reduce the auxiliary system,
   block genotype operations and prepare centered blocks once.

The third layer accelerates evaluation of the same operator. Passing numerical
agreement tests does not establish accuracy against exact PCA. Repeating seed123
measures runtime variability, not statistical approximation uncertainty.

## Outline for the paper

1. Introduction:why full hybrid-matrix decomposition becomes expensive and why
   both leading components and spectral proportions are needed.
2. Methods:matrix definitions; implicit H operator; randomized PCA; Hutch++;
   sparse solve reuse/reduction; prepared genomic products.
3. Numerical validation:explicit small references, operator errors, eigenvalues,
   subspaces and coordinate conventions. Separate equivalence and approximation.
4. Scalability:Experiment A,pedigree size; Experiment B,genotyped count. Later
   marker-size studies must remain protocols until actually run.
5. Results:completed matched studies with the correct source versions and timing
   definitions. Treat failed/censored runs and resource errors explicitly.
6. Discussion:memory/time tradeoff,inbreeding setup,cohort/depth confounding,
   applicability to real data and remaining limitations.

## Implementation map

Paths below refer to local scientific repositories; the commit IDs are the
traceable versions. Public availability of these branches has not been verified.

| Paper component | Source | Version/evidence |
| --- | --- | --- |
| Full inverse pedigree factor | pedigreeTools/R/pedigree.R:getLInv / relfactorInv | 3f1fbc4;same factor logic as9003 |
| Inbreeding | pedigreeTools/R/pedigree.R:inbreeding;src/pedigree.c | Existing compiled implementation;not rewritten in OPT003 |
| Implicit AX | pedigreeTools/R/utils.R:oraculumLi | Full n-row pedigree products |
| Masuda setup and product | pedigreeTools/R/utils.R:prepareMasuda,implicitMasuda | Cached precision-block solve |
| Dependency closure | pedigreeTools/R/masuda-solvers.R:masuda_dependency_closure | Retained inverse-factor dependencies |
| Cached solve and diagnostics | pedigreeTools/R/masuda-solvers.R:solve_masuda,masudaDiagnostics | Factor reuse/class/count |
| Raw block iteration | pedigreeTools/R/utils.R:blockOperation | OPT003 honors blockSize for ordinary matrices too |
| Prepared genotypes | pedigreeTools/R/prepared-genotypes.R:prepareGx | 3f1fbc4,version0.2.0.9004 |
| Genomic and hybrid products | pedigreeTools/R/genomic.R:getGx,getHx | Same G/H;optional prepared input |
| Shared oracle and QR/reduced matrix | randPedGenPCA/R/utils.R:makeHxOperator,orthHx,reducedSVDHx | 44af2a2,version0.0.0.9004 |
| Randomized PCA | randPedGenPCA/R/rhpca.R:randRangeFinderHx,randHxSVD | Single K application per subspace iteration |
| Trace estimator | randPedGenPCA/R/hutchH.R:hutchHxOracle | 17sketch+33residual random vectors at setting50 |
| Matched OPT003 benchmarks | validation/eddie_opt003/ | Workflow65754e8;job62620969 |
| Experiment B initial stages | validation/eddie_B/ | Workflow012e04f;pilot62638433 and full62660508 passed |

## A paragraph to begin the implementation description

We implemented randomized spectral decomposition of the hybrid pedigree--genomic
relationship matrix through a reusable matrix-product operator. Pedigree products
were evaluated using the sparse inverse relationship factor, and genotyped inverse-
block products were evaluated through a Schur-complement solve. Sparse factors
were prepared once and reused; an exact dependency closure reduced only the
auxiliary system while retaining every individual in the outer PCA. Genomic
products were accumulated over marker blocks without forming G. An optional
prepared representation validated and centered genotypes once and shared these
blocks between Hutch++ trace estimation and randomized PCA. The mathematical
operator, marker scaling and ridge regularization were unchanged by these
optimizations. Numerical comparisons and fresh-process timing experiments were
used to assess agreement, runtime and memory separately.

## How to update the record after each run

Append to research_log.csv:date,question,input sizes,source commits,job ID,stage,
change tested,status,evidence files and permitted conclusion. Download original
CSVs/session metadata before upgrading a user-transcribed result to archived raw
evidence. Update results_verified.tex only when the required output/markers are
available. Do not overwrite earlier algorithms or reinterpret old timing columns.

Current B status:pilot62638433 and full62660508 passed. The full series contains
20 prepared/reduced workers (four genotyped sizes times five repetitions),
with median totals70.074/82.836/98.032/133.087s. Shared full Li construction
is excluded from these totals. Transcribed evidence is under
reports/B_pilot_results_20261123/ and reports/B_full_results_20261123/.
Counts above10,000 genotyped (1% of the pedigree) remain untested.

## Rebuild the readable draft

Run from this directory with a local LaTeX installation:

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build_revised main_draft.tex
cp build_revised/main_draft.pdf methodology_working_draft.pdf
```

Compile after editing the source. The preview uses a generic article style; the
journal template,author list,full introduction/discussion and data/software
availability statements still need to be supplied. Use the bibliography manager
or DOI records to adopt the target journal's citation formatting.
