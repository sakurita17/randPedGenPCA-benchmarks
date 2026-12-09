test_that("implicit operators and Ritz pairs match explicit H and CHC", {
  pkg <- load_pkg_env()
  Li <- pedigreeTools::getLInv(ped26)
  n <- nrow(Li)
  C <- diag(n) - matrix(1 / n, n, n)
  for (mode in c("0.5", "observed", "alleleFreq")) {
    af <- if (mode == "alleleFreq") colMeans(M26) / 2 else NULL
    # Reverse genotype order to exercise alignment of genotyped IDs.
    M <- M26[nrow(M26):1, , drop = FALSE]
    H <- as.matrix(pedigreeTools::getH(ped26, M, centred = mode, alleleFreq = af))
    for (center in c(FALSE, TRUE)) {
      K <- if (center) C %*% H %*% C else H
      op <- pkg$makeHxOperator(pkg$inputHx(Li, M), center, mode, af, 0.01, TRUE, 1000L)
      set.seed(456)
      V <- matrix(rnorm(n * 5), n)
      rownames(V) <- rownames(Li)
      expect_equal(unname(op(V)), unname(K %*% V), tolerance = 1e-9)
      if (center) expect_lt(max(abs(op(matrix(1, n, 1)))), 1e-12)
      set.seed(123)
      Q <- pkg$randRangeFinderHx(op, rownames(Li), center, 3L, 0L, n)
      expect_equal(unname(crossprod(Q)), diag(ncol(Q)), tolerance = 1e-12)
      expect_equal(ncol(Q), n - as.integer(center))
      B <- crossprod(Q, op(Q))
      err <- norm(B - t(B), "F") / max(norm(B, "F"), .Machine$double.eps)
      expect_lt(err, 1e-10, label = paste(mode, center, "symmetry error", format(err)))
      exact <- eigen(K, symmetric = TRUE)
      for (q in c(0L, 2L)) {
        set.seed(123)
        fit <- pkg$rhpca.pedigree(ped26, M, rho = 3L, q = q, l = n,
                                  centredH = center, centred = mode, alleleFreq = af)
        expect_equal(unname(fit$d), exact$values[1:3], tolerance = 1e-8)
        U <- exact$vectors[, 1:3]
        expect_equal(unname(tcrossprod(fit$u)), tcrossprod(U), tolerance = 1e-8)
        target <- tcrossprod(sweep(U, 2, exact$values[1:3], `*`))
        expect_equal(unname(tcrossprod(fit$x)), target, tolerance = 1e-8)
        expect_lt(attr(fit, "diagnostics")$symmetry_error, 1e-10)
        expect_true(all(diff(fit$d) <= 0))
        if (center) expect_lt(max(abs(colMeans(fit$x))), 1e-12)
      }
    }
  }
})

test_that("symmetry and PSD checks distinguish rounding from invalid operators", {
  pkg <- load_pkg_env()
  B <- diag(c(3, 2, 1))
  B[1, 2] <- 1e-12
  fit <- pkg$reducedSVDHx(B)
  expect_gt(fit$sym_error, 0)
  expect_lt(fit$sym_error, 1e-8)
  expect_equal(fit$d, c(3, 2, 1), tolerance = 1e-10)
  expect_equal(fit$u %*% diag(fit$d) %*% t(fit$v), (B + t(B)) / 2, tolerance = 1e-12)
  B[1, 2] <- 0.1
  expect_error(pkg$reducedSVDHx(B), "not numerically symmetric.*relative error")
  expect_error(pkg$reducedSVDHx(diag(c(3, 2, -1))), "not positive semidefinite")
  expect_error(pkg$reducedSVDHx(diag(c(3, 2, -3))), "not positive semidefinite")
  tiny <- pkg$reducedSVDHx(diag(c(3, 2, -1e-15)))
  expect_gte(tiny$d[3], 0)
  expect_lt(tiny$d[3], tiny$eigen_tol)
  expect_error(pkg$reducedSVDHx(B, symmetryTol = NA_real_), "symmetryTol")
})

test_that("rank-deficient sketches are not completed by arbitrary QR columns", {
  pkg <- load_pkg_env()
  Y <- cbind(1:6, 2 * (1:6), rep(0, 6))
  expect_equal(ncol(pkg$orthHx(Y)), 1L)
  expect_equal(ncol(pkg$orthHx(matrix(0, 6, 3))), 0L)
  expect_error(pkg$randRangeFinderHx(function(V) V * 0, as.character(1:6),
                                     FALSE, 1L, 0L, 3L), "numerical sketch rank 0")
  expect_error(pkg$rhpca.pedigree(ped26, M26, rho = 26L, l = 26L, centredH = TRUE),
               "operator rank bound 25")
  op <- function(V) {
    out <- V * 0
    out[1:2, ] <- V[1:2, ]
    out
  }
  for (q in c(0L, 2L)) {
    set.seed(11)
    Q <- pkg$randRangeFinderHx(op, as.character(1:6), FALSE, 2L, q, 6L)
    expect_equal(ncol(Q), 2L)
    expect_equal(unname(tcrossprod(Q)), diag(c(1, 1, 0, 0, 0, 0)), tolerance = 1e-12)
  }
})

test_that("tiny negative eigenvalues have finite scores and invalid traces are explicit", {
  pkg <- load_pkg_env()
  pkg$randRangeFinderHx <- function(...) diag(3)
  target <- diag(c(3, 2, -1e-15))
  local_mocked_bindings(getHx = function(Li, M, X, ...) target %*% X,
                         .package = "pedigreeTools")
  Li <- diag(3); dimnames(Li) <- list(as.character(1:3), as.character(1:3))
  M <- matrix(0, 3, 2, dimnames = list(as.character(1:3), NULL))
  fit <- pkg$randHxSVD(Li, M, rho = 3L, q = 0L, l = 3L)
  expect_gte(fit$d[3], 0)
  expect_true(all(is.finite(fit$x)))
  expect_equal(fit$x[, 3], fit$u[, 3] * fit$d[3], tolerance = 1e-20)
  for (trace in c(0, -1, NA_real_, Inf, 1e-20, 4)) {
    expect_warning(bad <- pkg$randHxSVD(Li, M, rho = 2L, q = 0L, l = 3L,
                                        totVar = trace), "varProps set to NA")
    expect_true(all(is.na(bad$varProps)))
  }
  good <- pkg$randHxSVD(Li, M, rho = 2L, q = 0L, l = 3L, totVar = 5)
  expect_equal(unname(good$varProps), c(3, 2) / 5)
  target[3, 3] <- -1
  expect_error(pkg$randHxSVD(Li, M, rho = 2L, q = 0L, l = 3L), "not positive semidefinite")
  target[3, 3] <- 1; target[1, 2] <- 0.1
  expect_error(pkg$randHxSVD(Li, M, rho = 2L, q = 0L, l = 3L), "not numerically symmetric")
})

test_that("Hutch++ and PCA use the same centred operator and trace", {
  pkg <- load_pkg_env()
  n <- length(ped26@label)
  C <- diag(n) - matrix(1 / n, n, n)
  for (mode in c("0.5", "observed")) {
    H <- as.matrix(pedigreeTools::getH(ped26, M26, centred = mode))
    Kc <- C %*% H %*% C
    expect_equal(sum(diag(Kc)), sum(diag(H)) - sum(H) / n, tolerance = 1e-12)
    for (center in c(FALSE, TRUE)) {
      exact <- sum(diag(if (center) Kc else H))
      estimates <- vapply(seq_len(20), function(seed) {
        set.seed(seed)
        as.numeric(pkg$hutchH(ped26, M26, centred = mode, centredH = center, numVectors = 30))
      }, numeric(1))
      expect_lt(abs(mean(estimates) - exact), 4 * sd(estimates) / sqrt(length(estimates)) + 1e-10)
      expect_lt(abs(mean(estimates) / exact - 1), 0.05)
      set.seed(32)
      trace <- pkg$hutchH(ped26, M26, centred = mode, centredH = center, numVectors = 30)
      set.seed(32)
      fit <- pkg$rhpca.pedigree(ped26, M26, rho = 3L, l = 15L,
                                centred = mode, centredH = center, numVectorsTrace = 30)
      expect_equal(unname(fit$varProps), unname(fit$d) / as.numeric(trace), tolerance = 1e-12)
    }
  }
})

test_that("rank-deficient Hutch++ and PCA keep operator call counts bounded", {
  pkg <- load_pkg_env()
  calls <- 0L
  target <- diag(c(3, 3, 0, 0))
  local_mocked_bindings(getHx = function(Li, M, X, ...) {
    calls <<- calls + 1L
    target %*% X
  }, .package = "pedigreeTools")
  ids <- as.character(1:4)
  Li <- diag(4); dimnames(Li) <- list(ids, ids)
  M <- matrix(0, 4, 2, dimnames = list(ids, NULL))
  for (q in c(0L, 2L)) {
    calls <- 0L
    set.seed(1)
    fit <- pkg$randHxSVD(Li, M, rho = 2L, q = q, l = 4L)
    expect_equal(calls, q + 2L)
    # Equal eigenvalues: compare the full eigenspace, not individual vectors.
    expect_equal(unname(tcrossprod(fit$u)), diag(c(1, 1, 0, 0)), tolerance = 1e-12)
    expect_equal(unname(tcrossprod(fit$x)), target %*% target, tolerance = 1e-12)
  }
  calls <- 0L
  set.seed(12)
  estimate <- pkg$hutchH(Li, M, numVectors = 30)
  expect_equal(as.numeric(estimate), 6, tolerance = 1e-12)
  expect_equal(calls, 3L)
  target <- target * 0
  set.seed(12)
  expect_equal(as.numeric(pkg$hutchH(Li, M, numVectors = 30)), 0)
})
