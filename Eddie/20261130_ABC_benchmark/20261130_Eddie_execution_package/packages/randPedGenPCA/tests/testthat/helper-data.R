# ── Setup note ────────────────────────────────────────────────────────────────
# These tests require the DEVELOPMENT version of pedigreeTools (not CRAN).
# Two functions must be exported from it before installing:
#
#   getGx  — pedigreeTools/R/genomic.R  →  add  #' @export
#   getHx  — pedigreeTools/R/genomic.R  →  add  #' @export
#
# Then regenerate the NAMESPACE:
#   devtools::document()          # inside the pedigreeTools project
#   devtools::install_local(...)  # install the updated package
#
# Full instructions: randPedGenPCA/tests/README.md
# ─────────────────────────────────────────────────────────────────────────────

# ── Shared test data (mirrors pedigreeTools/tests/testthat/test-genomic.R) ────
#
# 26-animal pedigree, 14 genotyped (animals 13–26), 10 SNPs.
# Used for getH / getHx in pedigreeTools; reused here to verify that rhpca
# produces the same PCA as eigen(H).

ped26 <- pedigreeTools::pedigree(
  sire  = c(rep(0, 14), 13, 15, 15, 14, 14, 14,  1, 14, 14, 14, 14, 14),
  dam   = c(rep(0, 14),  4,  2,  5,  6,  9,  9,  3,  8, 11, 10,  7, 12),
  label = as.character(1:26)
)

M26 <- matrix(c(
  2, 0, 1, 1, 0, 0, 0, 2, 1, 2,  # 13
  1, 0, 0, 0, 0, 2, 0, 2, 1, 0,  # 14
  1, 1, 2, 1, 1, 0, 0, 2, 1, 2,  # 15
  0, 0, 2, 1, 0, 1, 0, 2, 2, 1,  # 16
  0, 1, 1, 2, 0, 0, 0, 2, 1, 2,  # 17
  1, 1, 0, 1, 0, 2, 0, 2, 2, 1,  # 18
  0, 0, 1, 1, 0, 2, 0, 2, 2, 0,  # 19
  0, 1, 1, 0, 0, 1, 0, 2, 2, 0,  # 20
  2, 0, 0, 0, 0, 1, 2, 2, 1, 2,  # 21
  0, 0, 0, 1, 1, 2, 0, 2, 0, 0,  # 22
  0, 1, 1, 0, 0, 1, 0, 2, 2, 1,  # 23
  1, 0, 0, 0, 1, 1, 0, 2, 0, 0,  # 24
  0, 0, 0, 1, 1, 2, 0, 2, 1, 0,  # 25
  1, 0, 1, 1, 0, 2, 0, 1, 0, 0   # 26
), nrow = 14L, byrow = TRUE,
dimnames = list(as.character(13:26), paste0("SNP", 1:10)))

geno26     <- as.character(13:26)
non_geno26 <- as.character(1:12)

# Use source files for development and isolated namespace copies for R CMD check.
load_pkg_env <- function() {
  pkg_R <- Sys.getenv("RPGPCA_ROOT", "")
  if (nzchar(pkg_R)) {
    env <- new.env(parent = asNamespace("pedigreeTools"))
    for (f in c("utils.R", "rhpca.R", "hutchH.R"))
      sys.source(file.path(pkg_R, f), envir = env)
  } else {
    ns <- asNamespace("randPedGenPCA")
    env <- new.env(parent = ns)
    for (name in ls(ns, all.names = TRUE)) {
      obj <- get(name, ns)
      if (is.function(obj) && identical(environment(obj), ns)) {
        environment(obj) <- env
        assign(name, obj, env)
      }
    }
  }
  env
}

# ── Sign-alignment helper ─────────────────────────────────────────────────────
# Flip columns of `mat` so they correlate positively with `ref`.
align_signs <- function(mat, ref) {
  signs <- sign(colSums(mat * ref))
  signs[signs == 0] <- 1L
  sweep(mat, 2L, signs, `*`)
}
