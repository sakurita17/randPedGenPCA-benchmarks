library(pedigreeTools)

# ── Build explicit H once (used across all tests) ─────────────────────────────

# H with p = 0.5 centering (epsilon ≈ 0 to test structure; use 1e-12 not 0)
H_05 <- as.matrix(pedigreeTools::getH(ped26, M26, centred = "0.5",    epsilon = 1e-12))
H_ob <- as.matrix(pedigreeTools::getH(ped26, M26, centred = "observed", epsilon = 1e-12))

eig_05 <- eigen(H_05, symmetric = TRUE)
eig_ob <- eigen(H_ob, symmetric = TRUE)

Li26 <- pedigreeTools::getLInv(ped26)


# ── Output structure ──────────────────────────────────────────────────────────

test_that("rhpca.pedigree returns correctly shaped list", {
  pkg <- load_pkg_env()
  set.seed(1)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 1L, l = 6L,
                   centred = "0.5", epsilon = 1e-12)

  expect_named(res, c("x", "sdev", "center", "scale", "rotation", "u", "d"))

  # u and x: one row per individual (all 26), one column per PC
  expect_equal(dim(res$u), c(26L, 3L))
  expect_equal(dim(res$x), c(26L, 3L))

  # d and sdev: one value per PC
  expect_length(res$d, 3L)
  expect_length(res$sdev, 3L)

  # center / scale slots
  expect_false(res$center)
  expect_false(res$scale)

  # row / column names
  expect_identical(rownames(res$u), ped26@label)
  expect_identical(rownames(res$x), ped26@label)
  expect_identical(names(res$d),    paste0("PC", 1:3))
  expect_identical(names(res$sdev), paste0("PC", 1:3))
  expect_identical(colnames(res$u), paste0("PC", 1:3))
  expect_identical(colnames(res$x), paste0("PC", 1:3))
})

test_that("rhpca returns class 'rhpca'", {
  pkg <- load_pkg_env()
  set.seed(1)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 1L, l = 6L,
                   centred = "0.5", epsilon = 1e-12)
  expect_s3_class(res, "rhpca")
})

test_that("sdev = sqrt(d / (n - 1))", {
  pkg <- load_pkg_env()
  set.seed(2)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 1L, l = 6L,
                   centred = "0.5", epsilon = 1e-12)
  nn <- 26L
  expect_equal(unname(res$sdev), sqrt(unname(res$d) / (nn - 1L)), tolerance = 1e-12)
})

test_that("x = u %*% diag(d) invariant holds", {
  pkg <- load_pkg_env()
  set.seed(2)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = 4L, q = 2L, l = 8L,
                   centred = "0.5", epsilon = 1e-12)

  expect_equal(res$x, sweep(res$u, 2L, res$d, `*`), tolerance = 1e-12)
})


# ── PCA vs explicit eigen(H) — centred = "0.5" ───────────────────────────────

test_that("rhpca eigenvalues match eigen(H) with centred='0.5' (rho=3, high q)", {
  # Top 3 PCs: λ1≈10.2, λ2≈4.7, λ3≈3.7.  q=5 + l=26 (=n).
  # Randomized SVD is an approximation; 2% relative tolerance is informative
  # for the dominant PCs while accounting for finite-q convergence.
  pkg <- load_pkg_env()
  rho <- 3L
  set.seed(10)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 5L, l = 26L,
                   centred = "0.5", epsilon = 1e-12)

  rel_err <- abs(unname(res$d) - eig_05$values[seq_len(rho)]) /
             abs(eig_05$values[seq_len(rho)])
  expect_lt(max(rel_err), 0.02)
})

test_that("rhpca eigenvectors align with eigen(H) with centred='0.5' (rho=3, high q)", {
  pkg <- load_pkg_env()
  rho <- 3L
  set.seed(10)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 5L, l = 26L,
                   centred = "0.5", epsilon = 1e-12)

  # |correlation| between each rhpca PC and the corresponding eigenvector of H.
  # PC3 has a smaller spectral gap (λ3≈3.7 vs λ4≈2.3), so corr ~0.995 is expected.
  corrs <- abs(diag(cor(res$u, eig_05$vectors[, seq_len(rho)])))
  expect_true(all(corrs > 0.99))
})

test_that("rhpca PC scores agree with eigen(H) with centred='0.5' (oversampled)", {
  # Practical settings: l = 5*rho, q = 4.
  pkg <- load_pkg_env()
  rho <- 3L
  set.seed(42)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 4L, l = 15L,
                   centred = "0.5", epsilon = 1e-12)

  # Eigenvalues: within 5 % relative error
  rel_err <- abs(unname(res$d) - eig_05$values[seq_len(rho)]) /
             abs(eig_05$values[seq_len(rho)])
  expect_lt(max(rel_err), 0.05)

  # Eigenvector alignment: |correlation| > 0.9.
  corrs <- abs(diag(cor(res$u, eig_05$vectors[, seq_len(rho)])))
  expect_true(all(corrs > 0.9))
})


# ── PCA vs explicit eigen(H) — centred = "observed" ──────────────────────────

test_that("rhpca eigenvalues match eigen(H) with centred='observed' (rho=3, high q)", {
  pkg <- load_pkg_env()
  rho <- 3L
  set.seed(20)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 5L, l = 26L,
                   centred = "observed", epsilon = 1e-12)

  rel_err <- abs(unname(res$d) - eig_ob$values[seq_len(rho)]) /
             abs(eig_ob$values[seq_len(rho)])
  expect_lt(max(rel_err), 0.02)
})

test_that("rhpca eigenvectors align with eigen(H) with centred='observed' (rho=3, high q)", {
  pkg <- load_pkg_env()
  rho <- 3L
  set.seed(20)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 5L, l = 26L,
                   centred = "observed", epsilon = 1e-12)

  corrs <- abs(diag(cor(res$u, eig_ob$vectors[, seq_len(rho)])))
  expect_true(all(corrs > 0.999))
})


# ── centred = "alleleFreq" pre-computed == centred = "observed" ───────────────

test_that("pre-supplied alleleFreq gives same PCA as centred='observed'", {
  pkg  <- load_pkg_env()
  p_obs <- colMeans(M26, na.rm = TRUE) / 2   # same formula as computeAlleleFreq

  set.seed(77)
  res_obs <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 2L, l = 10L,
                       centred = "observed", epsilon = 1e-12)
  set.seed(77)
  res_af  <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 2L, l = 10L,
                       centred = "alleleFreq", alleleFreq = p_obs,
                       epsilon = 1e-12)

  expect_equal(res_obs$d, res_af$d, tolerance = 1e-10)
  expect_equal(res_obs$u, res_af$u, tolerance = 1e-10)
})


# ── rhpca.default (Li matrix) matches rhpca.pedigree ─────────────────────────

test_that("rhpca.default with Li gives same result as rhpca.pedigree", {
  pkg <- load_pkg_env()

  set.seed(55)
  res_ped <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 2L, l = 10L,
                       centred = "0.5", epsilon = 1e-12)
  set.seed(55)
  res_Li  <- pkg$rhpca.default(Li26,  M26, rho = 3L, q = 2L, l = 10L,
                       centred = "0.5", epsilon = 1e-12)

  expect_equal(res_ped$d, res_Li$d, tolerance = 1e-10)
  expect_equal(
    align_signs(res_Li$u, res_ped$u),
    res_ped$u,
    tolerance = 1e-10
  )
})


# ── rhpca ≈ svd(H) for the top-k components ──────────────────────────────────
#
# H is symmetric PSD, so svd(H) = eigen(H):
#   H = U diag(d) U'   with U orthonormal, d = eigenvalues (≥ 0)
#
# rhpca approximates this decomposition WITHOUT forming H, using only H·x
# products (getHx).  The equivalences are:
#
#   rhpca$d  ≈  eigen(H)$values[1:k]          (eigenvalues of H)
#   rhpca$u  ≈  eigen(H)$vectors[, 1:k]       (left singular / eigen vectors)
#   rhpca$x  =  rhpca$u * rhpca$d             (PC scores = u scaled by d)
#   rhpca$rotation  ≠  eigen(H)$vectors       (right singular vectors of B = Q'HQ,
#                                               l × rho subspace coords)

test_that("rhpca$d approximates eigenvalues of H (svd(H) = eigen(H) for symmetric H)", {
  pkg  <- load_pkg_env()
  rho <- 3L
  set.seed(10)
  res  <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 5L,
                              l = 26L, centred = "0.5", epsilon = 0.01)

  rel_err <- abs(unname(res$d) - eig_05$values[seq_len(rho)]) /
             abs(eig_05$values[seq_len(rho)])
  expect_lt(max(rel_err), 0.02,
    label = "eigenvalue relative error < 2%")
})

test_that("rhpca$u approximates eigenvectors of H (column alignment up to sign)", {
  pkg  <- load_pkg_env()
  rho <- 3L
  set.seed(10)
  res  <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 5L,
                              l = 26L, centred = "0.5", epsilon = 0.01)

  corrs <- abs(diag(cor(res$u, eig_05$vectors[, seq_len(rho)])))
  expect_true(all(corrs > 0.99),
    label = "|cor(rhpca$u, eigen(H)$vectors)| > 0.99 for each PC")
})

test_that("rhpca$x equals rhpca$u scaled by rhpca$d (PC scores definition)", {
  pkg <- load_pkg_env()
  set.seed(10)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 2L,
                             l = 10L, centred = "0.5", epsilon = 0.01)

  expect_equal(res$x, sweep(res$u, 2L, res$d, `*`), tolerance = 1e-12,
    label = "x = u %*% diag(d)")
})

test_that("rhpca$rotation is l × rho (subspace coords), NOT n × n like svd(H)$v", {
  pkg  <- load_pkg_env()
  rho <- 3L
  set.seed(10)
  res  <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 2L,
                              l = 10L, centred = "0.5", epsilon = 0.01)
  n    <- nrow(H_05)   # 26

  expect_equal(dim(res$rotation), c(10L, rho))
  expect_false(isTRUE(all.equal(dim(res$rotation), c(n, n))),
    label = "rhpca$rotation is NOT the same object as svd(H)$v")
})


# ── varProps via numVectorsTrace ──────────────────────────────────────────────

test_that("numVectorsTrace adds varProps to output and varProps sum to ≤ 1", {
  pkg <- load_pkg_env()
  set.seed(99)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 2L, l = 10L,
                   centred = "0.5", epsilon = 1e-12, numVectorsTrace = 30L)

  expect_true(!is.null(res$varProps))
  expect_length(res$varProps, 3L)
  expect_true(all(res$varProps > 0))
  expect_lte(sum(res$varProps), 1 + 1e-6)  # rounding tolerance
})

test_that("varProps = d / totVar where totVar = hutchH estimate", {
  pkg <- load_pkg_env()
  set.seed(7)
  tv <- pkg$hutchH(ped26, M26, numVectors = 20L, centred = "0.5", epsilon = 1e-12)
  set.seed(7)
  res <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, q = 2L, l = 10L,
                   centred = "0.5", epsilon = 1e-12, numVectorsTrace = 20L)

  expect_equal(unname(res$varProps), unname(res$d / as.numeric(tv)), tolerance = 1e-10)
})


# ── Input validation errors ───────────────────────────────────────────────────

test_that("rhpca stops on invalid rho / q / l", {
  pkg <- load_pkg_env()

  expect_error(
    pkg$rhpca.pedigree(ped26, M26, rho = 0L,  q = 1L, l = 5L),
    "rho must be a positive integer"
  )
  expect_error(
    pkg$rhpca.pedigree(ped26, M26, rho = 3L,  q = -1L, l = 5L),
    "q must be a non-negative integer"
  )
  expect_error(
    pkg$rhpca.pedigree(ped26, M26, rho = 3L,  q = 1L,  l = 2L),
    "l must be greater than or equal to rho"
  )
  expect_error(
    pkg$rhpca.pedigree(ped26, M26, rho = 3L,  q = 1L,  l = 5L,
              epsilon = -1),
    "epsilon must be a single positive number"
  )
})
