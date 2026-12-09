# Runbook: revised cattle A/B/C benchmark

## Design

Use the existing AlphaSimR cattle population; do not simulate another one. The
same 100,000 pedigree IDs form the core for A's baseline, all B settings, and
all C settings. This core is exactly the first 100,000 IDs in the previously
validated nested genotype order. Consequently, B's 100,000-genotype setting
has all animals in its fixed 100,000-animal pedigree genotyped.

| Setting | Pedigree | Genotyped | SNPs | Variable |
|---|---:|---:|---:|---|
| Shared baseline | 100,000 | 10,000 | 50,000 | Reference for A, B and C |
| A2 | 200,000 | 10,000 | 50,000 | Pedigree size |
| A3 | 500,000 | 10,000 | 50,000 | Pedigree size |
| A4 | 1,000,000 | 10,000 | 50,000 | Pedigree size |
| B2 | 100,000 | 25,000 | 50,000 | Genotyped count |
| B3 | 100,000 | 50,000 | 50,000 | Genotyped count |
| B4 | 100,000 | 100,000 | 50,000 | Genotyped count |
| C2 | 100,000 | 10,000 | 500,000 | Marker count |
| C3 | 100,000 | 10,000 | 1,000,000 | Marker count |
| C4 | 100,000 | 10,000 | 2,000,000 | Marker count |

There are 10 unique settings because the 100k/10k/50k baseline is shared. Ten
independent replicates per setting give 100 benchmark runs. B genotype IDs are
nested prefixes (10k, 25k, 50k, 100k); C uses the existing nested SNP lists.
Larger A pedigrees retain every core animal, add known ancestors first, and
then fill in source pedigree order. Parent links to animals outside a derived
pedigree are set to unknown and counted in each manifest. This keeps the
requested fixed pedigree size and makes the boundary truncation visible.

## Input preparation

The previous preparation produced validated B700k × 50k and C10k × 5m PLINK
packages. The redesign derives its smaller packages from those files, so it
does not reread the 815-GiB master BED. The original cattle data, old input
packages, and old benchmark results remain untouched. The failed first redesign
preparation is preserved under `redesign_attempt1`; the corrected run uses
`redesign_attempt2`. Ten standalone scenario
directories are written under `study/abc_inputs/redesign_attempt2/`.

On Eddie, from the extracted bundle root, inspect the two preparation files:

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark/eddie_abc_scenarios_20261129
sha256sum -c SHA256SUMS.txt
less validation/eddie_abc_scenarios/prepare_redesign.R
less validation/eddie_abc_scenarios/prepare_redesign.sh
```

After reviewing them, submit only the input preparation job (no PCA is run):

```bash
mkdir -p logs
qsub -cwd -N abc_redesign_prep -o logs -j y \
  -l h_rss=16G,h_vmem=32G,h_rt=04:00:00 \
  validation/eddie_abc_scenarios/prepare_redesign.sh
qstat -u "$USER"
```

After it exits, check the accounting record for exit status 0 and inspect:

```bash
cat study/abc_inputs/redesign_attempt2/PREPARATION_PASSED.txt
cat study/abc_inputs/redesign_attempt2/scenario_design.csv
cat study/abc_inputs/redesign_attempt2/scenario_manifest.csv
cat study/abc_inputs/redesign_attempt2/preparation_timings.csv
```

The gate is ten `READY` files, exact pedigree/genotype/SNP dimensions, the same
100k pedigree ID list for baseline/B/C, correct nested inputs, and sampled
PLINK raw-code equality against the validated input packages.

## Benchmark execution

Once the preparation gate passes and the frozen package installation is
verified, inspect the new submitter and worker:

```bash
less validation/eddie_abc_benchmark/submit_redesign.sh
less validation/eddie_abc_benchmark/job_redesign.sh
```

Submit one run at a time initially, for example the first baseline replicate:

```bash
bash validation/eddie_abc_benchmark/submit_redesign.sh full baseline_n100000_g10000_m50000 1
qstat -u "$USER"
```

Continue with replicates 2–10 of the baseline and replicates 1–10 of the other
nine settings. The submitter accepts only the ten listed names and replicate
numbers 1–10. Each replicate has a fresh R process and recomputes `Li` and the
solver; outputs are isolated under
`study/abc_benchmarks/full/redesign1/SCENARIO/repN/`. Do not mix these with the
canceled former design in `full/attempt2`.

After all 100 outputs have `COMPLETE`, summarize:

```bash
module load R/4.4
Rscript --vanilla validation/eddie_abc_benchmark/summarise.R full redesign1
```

The summary script writes run-level and stage-level tables plus medians and
quartiles under `study/abc_benchmarks/full/redesign1/`.
