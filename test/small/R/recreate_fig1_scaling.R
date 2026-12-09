# Recreate the historical fixed-gamma 3 x 5 PCA figure using the benchmark
# packages. Gamma is fixed: 0.0286 for one metafounder and the typed-in values
# for two metafounders, so the result does not depend on getGammaL().
# The saved reference scores are used only to fix the arbitrary signs of PCs.
# Requires current pedigreeTools, KinPCA, randPedPCA, RSpectra and Matrix.

suppressPackageStartupMessages({
  library(Matrix)
  library(randPedPCA)
  library(pedigreeTools)
  library(KinPCA)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg)) {
  script_path <- sub("^--file=", "", script_arg[[1L]])
} else {
  candidates <- c(file.path(getwd(), "test/small/R/recreate_fig1_scaling.R"),
                  file.path(getwd(), "R/recreate_fig1_scaling.R"))
  script_path <- candidates[file.exists(candidates)][1L]
}
if (is.na(script_path) || !file.exists(script_path))
  stop("Run this script from the benchmark root or with Rscript.")
script_path <- normalizePath(script_path, mustWork = TRUE)
small_dir <- dirname(dirname(script_path))
out_dir <- file.path(small_dir, "results/fixed_gamma_recreated")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

score_file <- file.path(out_dir, "Fig1_PCA_3x5_scaling_scores.rds")
if (!file.exists(score_file))
  stop("Missing saved reference scores: ", score_file)
saved_scores <- readRDS(score_file)
reference <- saved_scores$manual_reference
if (is.null(reference) || length(reference) != 12L)
  stop("Saved PCA score file does not contain the 12 reference panels.")

set.seed(123)
sim <- readRDS(file.path(small_dir, "data/rhpca_large.rds"))
ped_meta <- sim$pedigree
geno <- sim$genoIBS

remove_ids <- c(
  ped_meta$id[ped_meta$generation == 0],
  ped_meta$id[ped_meta$generation %in% 1:6 &
                ped_meta$population %in% c("A", "B")]
)
ped_meta <- ped_meta[!(ped_meta$id %in% remove_ids), , drop = FALSE]
ped_meta$fid[ped_meta$fid %in% remove_ids] <- 0
ped_meta$mid[ped_meta$mid %in% remove_ids] <- 0
ped_ids <- as.character(ped_meta$id)
geno_ped <- geno[ped_ids, , drop = FALSE]
stopifnot(!anyNA(geno_ped))

genotyped_meta <- subset(ped_meta, generation %in% 16:20 &
                           population %in% c("A", "B", "AB"))
genotyped_ids <- unlist(lapply(
  split(genotyped_meta, list(genotyped_meta$generation,
                            genotyped_meta$population), drop = TRUE),
  function(group) sample(group$id, floor(0.5 * nrow(group)), replace = FALSE)
), use.names = FALSE)
M <- as.matrix(geno[rownames(geno) %in% genotyped_ids, , drop = FALSE])
rownames(M) <- as.character(rownames(M))
geno_ids <- rownames(M)

ped <- pedigree(sire = ped_meta$fid, dam = ped_meta$mid, label = ped_meta$id)
Li <- pedigreeTools::getLInv(ped)

ped_mf <- pedigree(
  sire = c("0", ifelse(ped_meta$fid == 0, "MF", ped_meta$fid)),
  dam = c("0", ifelse(ped_meta$mid == 0, "MF", ped_meta$mid)),
  label = c("MF", ped_meta$id)
)
# Gamma for one metafounder is fixed at its historical value (0.0286). It was
# estimated with the cubic equation as printed in Legarra et al. (2024), whose
# e2 coefficient has a misprint. getGammaL() was corrected in pedigreeTools
# 0.2.0.9006 and now gives 1.2251 for these data; the figure with the corrected
# Gamma is recreate_fig1_estimated_gamma.R (the one used in the article).
gamma_one <- matrix(0.02857410590139395, 1, 1, dimnames = list("MF", "MF"))
Li_one <- pedigreeTools::getLInv(ped_mf, gamma = gamma_one)

data_dir <- file.path(small_dir, "data/Legarra_metafounders")
ped_two_data <- read.table(file.path(data_dir, "ped2pop.txt"), header = FALSE)
names(ped_two_data) <- c("label", "sire", "dam")
mapping_data <- read.table(file.path(data_dir, "df_match.txt"), header = FALSE)
names(mapping_data) <- c("id", "id_match", "population")
ped_two <- pedigree(sire = ped_two_data$sire, dam = ped_two_data$dam,
                    label = ped_two_data$label)
gamma_two <- matrix(c(0.408, 0.367, 0.367, 0.412), 2, byrow = TRUE)
Li_two <- pedigreeTools::getLInv(ped_two, gamma = gamma_two)
mf_rows <- seq_len(nrow(gamma_two))
Li_two_pedigree <- Li_two
Li_two_pedigree[mf_rows, mf_rows] <- solve(t(chol(gamma_two)))
stopifnot(isTRUE(all.equal(crossprod(Li_two_pedigree), crossprod(Li_two),
                           check.attributes = FALSE)))

mapping <- setNames(as.character(mapping_data$id_match), mapping_data$id)
stopifnot(!anyDuplicated(mapping_data$id), !anyDuplicated(mapping_data$id_match),
          setequal(names(mapping), c("1", "2", ped_ids)),
          setequal(unname(mapping), ped_two@label))
M_two <- as.matrix(geno[rownames(geno) %in% names(mapping), , drop = FALSE])
rownames(M_two) <- unname(mapping[rownames(M_two)])
two_ids <- unname(mapping[c("1", "2", ped_ids)])

align_rows <- function(scores, ids) {
  stopifnot(!is.null(rownames(scores)), all(ids %in% rownames(scores)))
  as.matrix(scores)[ids, , drop = FALSE]
}

ped_scores <- function(X, ids) {
  set.seed(42)
  if (inherits(X, "pedigree")) {
    scores <- randPedPCA::rppca(X)$x
    labels <- X@label
  } else {
    scores <- randPedPCA::rppca(randPedPCA::sparse2spam(X))$x
    labels <- rownames(X)
  }
  rownames(scores) <- labels
  align_rows(scores, ids)
}

gen_scores <- function(genotypes, centering) {
  gx <- function(x) as.numeric(pedigreeTools::getGx(
    genotypes, x, centred = centering, epsilon = 0.01,
    blockSize = 500L, na.rm = FALSE
  ))
  fit <- RSpectra::svds(
    function(x, args) { y <- gx(x); y - mean(y) },
    k = 2L,
    Atrans = function(x, args) gx(x - mean(x)),
    dim = rep(nrow(genotypes), 2L),
    opts = list(tol = 1e-12)
  )
  stopifnot(length(fit$d) == 2L, all(is.finite(fit$d)))
  scores <- sweep(fit$u, 2, fit$d, "*")
  dimnames(scores) <- list(rownames(genotypes), c("PC1", "PC2"))
  scores
}

hybrid_scores <- function(X, genotypes, centering, ids) {
  set.seed(42)
  scores <- KinPCA::rhpca(
    X, genotypes, rho = 5L, q = 10L, l = 50L, centredH = FALSE,
    centred = centering, epsilon = 0.01, blockSize = 500L,
    na.rm = FALSE, solver = "reduced"
  )$x
  align_rows(scores, ids)
}

message("Calculating PCA panels with pedigreeTools and KinPCA")
current <- list(
  a = ped_scores(Li, ped_ids),
  b = ped_scores(Li_one, c("MF", ped_ids)),
  c = ped_scores(Li_two_pedigree, two_ids),
  d = gen_scores(geno_ped, "0.5"),
  e = gen_scores(geno_ped, "observed"),
  f = gen_scores(M, "0.5"),
  g = gen_scores(M, "observed"),
  h = hybrid_scores(Li, M, "0.5", ped_ids),
  i = hybrid_scores(Li, M, "observed", ped_ids),
  j = hybrid_scores(Li_one, M, "0.5", ped_ids),
  k = hybrid_scores(Li_one, M, "observed", ped_ids),
  l = hybrid_scores(Li_two, M_two, "0.5", two_ids)
)
for (panel in c("c", "l"))
  rownames(current[[panel]]) <- c("1", "2", ped_ids)

compare_panels <- function(reference, current) {
  do.call(rbind, lapply(names(reference), function(panel) {
    ref <- reference[[panel]][, 1:2, drop = FALSE]
    got <- current[[panel]][, 1:2, drop = FALSE]
    stopifnot(identical(rownames(ref), rownames(got)),
              all(is.finite(ref)), all(is.finite(got)))
    correlation <- diag(cor(ref, got))
    got <- sweep(got, 2, ifelse(correlation < 0, -1, 1), "*")
    delta <- got - ref
    data.frame(
      panel = panel,
      pc1_abs_correlation = abs(correlation[1]),
      pc2_abs_correlation = abs(correlation[2]),
      pc1_relative_l2_error = sqrt(sum(delta[, 1]^2) / sum(ref[, 1]^2)),
      pc2_relative_l2_error = sqrt(sum(delta[, 2]^2) / sum(ref[, 2]^2)),
      max_abs_score_diff = max(abs(delta))
    )
  }))
}
metrics <- compare_panels(reference, current)
comparison_file <- file.path(out_dir, "Fig1_PCA_3x5_scaling_comparison.csv")
write.csv(metrics, comparison_file, row.names = FALSE)

align_plot_signs <- function(scores, reference) {
  for (panel in names(scores)) {
    for (pc in 1:2) {
      if (cor(reference[[panel]][, pc], scores[[panel]][, pc]) < 0)
        scores[[panel]][, pc] <- -scores[[panel]][, pc]
    }
  }
  scores
}
scaling_scores <- align_plot_signs(current, reference)

add_grid_bw <- function() {
  xt <- axTicks(1); yt <- axTicks(2)
  if (length(xt) > 1) abline(v = sort(c(xt, (head(xt, -1) + tail(xt, -1)) / 2)),
                             col = "grey93", lwd = 0.6)
  if (length(yt) > 1) abline(h = sort(c(yt, (head(yt, -1) + tail(yt, -1)) / 2)),
                             col = "grey93", lwd = 0.6)
  abline(v = xt, col = "grey88", lwd = 0.8)
  abline(h = yt, col = "grey88", lwd = 0.8)
}
pca_panel <- function(scores, label, col_vec, cex_point = 0.42) {
  plot(scores[, 1], scores[, 2], pch = 16, cex = cex_point, col = col_vec,
       xlab = "PC1", ylab = "PC2", bty = "n", xaxs = "r", yaxs = "r",
       axes = TRUE, panel.first = add_grid_bw())
  box(lwd = 1.2)
  mtext(label, side = 3, adj = 0, line = 0.20, font = 2, cex = 1.15)
}

colors <- c(A = "orange", B = "blue", AB = "purple")
population <- setNames(as.character(ped_meta$population), ped_ids)
ped_col <- adjustcolor(colors[population[ped_ids]], alpha.f = 0.30)
geno_col <- adjustcolor(colors[population[geno_ids]], alpha.f = 0.85)
mf_col <- adjustcolor("grey40", alpha.f = 0.15)
panel_colors <- list(ped_col, c(mf_col, ped_col), c(rep(mf_col, 2), ped_col),
                     ped_col, ped_col, geno_col, geno_col, ped_col, ped_col,
                     ped_col, ped_col, c(rep(mf_col, 2), ped_col))

scaling_file <- file.path(out_dir, "Fig1_PCA_3x5_scaling_fixed_gamma.png")
png(scaling_file, width = 12500, height = 7800, res = 700, type = "cairo-png")
layout(matrix(c(1, 2, 3, 0, 0, 4, 5, 6, 7, 0,
                8, 9, 10, 11, 12), nrow = 3, byrow = TRUE),
       widths = rep(1, 5), heights = rep(1, 3))
par(mar = c(3.4, 3.6, 2.4, 0.8), oma = c(0.5, 0.5, 3.2, 0.2),
    mgp = c(1.9, 0.55, 0), tck = -0.02, las = 1, cex.axis = 0.95,
    cex.lab = 1.00)
for (i in seq_along(scaling_scores)) {
  panel <- names(scaling_scores)[i]
  pca_panel(scaling_scores[[i]], panel, panel_colors[[i]],
            cex_point = if (panel %in% c("f", "g")) 0.52 else 0.42)
}
dev.off()

plot_components <- function(panels)
  lapply(panels, function(scores) scores[, 1:2, drop = FALSE])
saveRDS(list(manual_reference = reference,
             scaling = plot_components(scaling_scores)), score_file)

source_id <- file.path(small_dir, "results/software_provenance/source_id.txt")
source_manifest <- file.path(small_dir, "results/software_provenance/package_source_manifest.txt")
file_hash <- function(path) digest::digest(path, algo = "sha256", file = TRUE)
packages <- c("pedigreeTools", "KinPCA", "randPedPCA", "RSpectra", "Matrix")
package_files <- unlist(lapply(packages, function(pkg) {
  home <- system.file(package = pkg)
  c(file.path(home, "R", paste0(pkg, ".rdb")),
    list.files(file.path(home, "libs"), pattern = "\\.(so|dylib|dll)$",
               full.names = TRUE))
}), use.names = FALSE)
writeLines(c(
  "Fixed-gamma PCA scaling figure, recomputed with benchmark package implementations.",
  paste("Benchmark source ID =", readLines(source_id)),
  paste("pedigreeTools =", as.character(packageVersion("pedigreeTools"))),
  paste("KinPCA =", as.character(packageVersion("KinPCA"))),
  "PCA signs are aligned to the saved manual_reference scores; no manual solver is run.",
  "All new pedigree and genomic calculations use pedigreeTools and KinPCA.",
  "Sampling seed = 123; hybrid PCA seed = 42; rho = 5; q = 10; l = 50.",
  "Gamma, one metafounder (fixed, historical) = 0.02857410590139395.",
  paste("SHA-256 figure =", file_hash(scaling_file)),
  paste("SHA-256 package files =", paste(vapply(package_files, file_hash, ""),
                                            basename(package_files), collapse = "\n")),
  "", readLines(source_manifest), "", capture.output(sessionInfo())
), file.path(out_dir, "Fig1_PCA_3x5_scaling_provenance.txt"))
message("Figure, score comparison and provenance saved to ", out_dir)
