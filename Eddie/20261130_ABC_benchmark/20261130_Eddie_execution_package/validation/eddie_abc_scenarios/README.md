# A/B/C scenario feasibility check on Eddie

This is **stage 1 only**. It reads the reported cattle-700k metadata and
master BIM, computes whether A pedigree targets can contain one common nested
10,000-genotype set and all recorded ancestors, verifies B's deterministic
nested genotype order and C's nine nested marker panels, and estimates the
size of materialized PLINK subsets. It does not modify the cattle source or
write any BED/genotype subset. Its only outputs are reports under
`study/diagnostic/attempt2/`.

The diagnostic is submitted as a Grid Engine job, rather than run on the login
node. It uses one thread, requests 8 GiB RSS/virtual memory and up to two hours.
The report records R 4.4 session details, source file sizes, elapsed/user/system
time for metadata and marker-list reads, Linux `rchar`/physical-read counters,
and peak RSS from `/usr/bin/time -v`. It checks that the BED exists and records
its size; it does not read or hash the 815-GiB BED. Attempt 1 stopped before
reading the population because marker-list names were formatted in scientific
notation. The corrected script uses integer names and writes attempt 2, keeping
the first failure evidence intact.

## Transfer from Mac to Eddie

From the benchmark repository on the Mac:

```bash
scp output/eddie_abc_scenarios_20261129.tar.gz \
  s2745345@eddie.ecdf.ed.ac.uk:~/HighlanderLab/jortiz/pca-benchmark/
ssh s2745345@eddie.ecdf.ed.ac.uk
```

On Eddie:

```bash
cd ~/HighlanderLab/jortiz/pca-benchmark
tar -xzf eddie_abc_scenarios_20261129.tar.gz
cd eddie_abc_scenarios_20261129
sha256sum -c SHA256SUMS.txt
```

Review the scripts before submitting. The job writes only into this extracted
bundle's `study/` directory:

```bash
mkdir -p logs
qsub -cwd -N abc_inspect -o logs -j y \
  -l h_rss=8G,h_vmem=8G,h_rt=02:00:00 \
  validation/eddie_abc_scenarios/inspect.sh
qstat -u "$USER"
```

When the job leaves `qstat`, check accounting and inspect the log before
reading the report:

```bash
qacct -j JOB_ID | grep -E 'jobnumber|failed|exit_status|ru_wallclock|ru_maxrss|maxvmem'
cat study/diagnostic/attempt2.stdout
cat study/diagnostic/attempt2/A_pedigree_size_feasibility.csv
cat study/diagnostic/attempt2/B_genotype_scenarios.csv
cat study/diagnostic/attempt2/C_marker_scenarios.csv
cat study/diagnostic/attempt2/derived_BED_storage_estimate.csv
```

`A_pedigree_size_feasibility.csv` decides whether requested A sizes are
compatible with a common 10,000-genotyped-animal set and a parent-closed
pedigree. If the 10,000 focal genotypes require more than a target number of
pedigree animals, that target is marked unattainable; no parents are silently
discarded. B ordering is stratified by cohort, population and sex with seed
123. C panel IDs are checked against BIM order and for nesting.

The diagnostic estimates approximately 57.12 GiB of BEDs when A's common
10k x 50k genotype set is stored once. The preparation stage below instead
copies that PLINK triplet into all six standalone A scenario folders, raising
the BED-only estimate to approximately 57.70 GiB. It also writes each B and C
scenario as its own PLINK package. Allow additional space for pedigrees,
FAM/BIM files, manifests, and temporary filesystem overhead. Eddie's last
reported group quota had more than 5 TiB free.

## Prepare standalone A/B/C inputs

`BEDMatrix` 2.0.4 is a reader for PLINK BED files, not the genotype data. It has
been installed into the Eddie project R library at
`~/HighlanderLab/jortiz/pca-benchmark/R-library/4.4` and remains available for
later analysis. The preparation script does **not** open the 815-GiB master BED
as a mapped matrix: that could reserve an enormous virtual address range. It
instead reads the source BED sequentially in small marker blocks and uses
Rcpp to select and repack the requested two-bit genotype calls. The master
cattle files are read only. No PCA or population simulation runs in this stage.

Each scenario folder contains its own `genotypes.bed`, `genotypes.bim`,
`genotypes.fam`, `genotyped_ids.txt`, `marker_ids.txt`, `pedigree.txt`,
`individuals.txt`, `validation_summary.csv`, and `scenario_manifest.csv`.
Every folder is checked by comparing sampled raw PLINK genotype codes with the
corresponding source codes before a `READY` file is written. The 815-GiB source
is never memory-mapped. The maximum temporary/output BEDs are 700k x 50k
(about 4.4 GB) and 10k x 5m (about 12.5 GB); smaller B scenarios use sample
prefixes, while smaller C scenarios select markers at their stored nested
positions in the 5m panel. C panels are not marker prefixes.
The six A folders each contain a copy of the common 10k x 50k genotype
triplet, so an A folder can be archived and reused by itself. B has ten
independent genotype sizes and C has nine independent marker panels.

Review `validation/eddie_abc_scenarios/prepare_inputs.R` and `prepare.sh`, then
submit one preparation job from the extracted bundle root. Rcpp must be
available in R 4.4; it is normally installed with the AlphaSimR toolchain.
The BEDMatrix installation is not used by this extraction job.

```bash
mkdir -p logs
qsub -cwd -N abc_prepare -o logs -j y \
  -l h_rss=16G,h_vmem=32G,h_rt=48:00:00 \
  validation/eddie_abc_scenarios/prepare.sh attempt1
qstat -u "$USER"
```

The R output and `/usr/bin/time -v` report are written to
`study/abc_inputs/attempt1.stdout` and `.time`. When the job exits, inspect
`qacct`, `study/abc_inputs/attempt1/PREPARATION_PASSED.txt`,
`scenario_manifest.csv`, and `preparation_timings.csv`. A failed attempt is
preserved; retry only with a new label, such as `attempt2`.
