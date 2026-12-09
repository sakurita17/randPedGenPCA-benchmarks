# Small example: PCA with and without metafounders (Figure 1)

A 3 x 5 figure of the first two principal components of pedigree (a–c),
genomic (d–g) and hybrid (h–l) relationship matrices, for a simulated
two-population pedigree (`data/rhpca_large.rds`). Panels b, j and k use one
metafounder; panels c and l use two.

## Scripts

Run from the repository root (in RStudio, set the working directory there and
click Source), or with `Rscript test/small/R/<script>.R`. Each takes under a
minute.

| Script | Output folder | Gamma |
|---|---|---|
| `R/recreate_fig1_estimated_gamma.R` | `results/estimated_gamma/` | estimated with `getGammaL()`: 1.2251 (one metafounder); 1.258, 0.764, 1.294 (two) |
| `R/recreate_fig1_scaling.R` | `results/fixed_gamma_recreated/` | fixed, historical: 0.0286 (one metafounder); 0.408, 0.367, 0.412 (two) |

**The article figure (`fig_metafounders_pca.png`) is the estimated-gamma
figure.** The fixed-gamma figure only recreates the earlier version. Its
one-metafounder Gamma (0.0286) came from the cubic equation as printed in
Legarra et al. (2024), whose e2 coefficient has a misprint; `getGammaL()` was
corrected in pedigreeTools 0.2.0.9006. The fixed-gamma script also keeps the
earlier two-metafounder setup (see the header of the estimated-gamma script
for the differences).

`recreate_fig1_scaling.R` compares its panels with saved manual reference
scores (`Fig1_PCA_3x5_scaling_comparison.csv`). Panels b, j and k do not match
the reference exactly because the manual code gave the metafounder a base
variance of 1 instead of Gamma.

## Software

```r
remotes::install_github("sakurita17/pedigreeTools", ref = "optimization/opt002-masuda-solvers")
remotes::install_github("sakurita17/RandPedGenPCA", subdir = "KinPCA", ref = "rename/kinpca")
remotes::install_github("sakurita17/RandPedGenPCA", subdir = "randPedPCA", ref = "rename/kinpca")
install.packages(c("Matrix", "RSpectra", "spam"))
```

The stored results were made with pedigreeTools 0.3.0.9002, KinPCA 0.0.0.9008,
randPedPCA 1.1.4 and R 4.4.2; each `*_provenance.txt` lists the full session.
Both scripts are deterministic: two runs give bit-identical figures and tables.
