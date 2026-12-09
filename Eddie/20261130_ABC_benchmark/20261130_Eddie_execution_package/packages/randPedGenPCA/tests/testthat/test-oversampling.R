test_that("full oversampling recovers the leading H eigenpairs without iteration", {
  pkg <- load_pkg_env()
  H <- as.matrix(pedigreeTools::getH(ped26, M26, centred = "0.5",
                                    epsilon = 0.01))
  n <- nrow(H)
  for (center in c(FALSE, TRUE)) {
    P <- diag(n) - matrix(1 / n, n, n)
    target <- if (center) P %*% H %*% P else H
    for (rho in c(1L, 3L)) {
      set.seed(123)
      fit <- pkg$rhpca.pedigree(ped26, M26, rho = rho, q = 0L,
                               l = n, centredH = center)
      expect_equal(unname(fit$d), eigen(target, symmetric = TRUE)$values[seq_len(rho)],
                   tolerance = 1e-8)
      expect_equal(dim(fit$u), c(n, rho))
      expect_equal(dim(fit$rotation), c(n - as.integer(center), rho))
      expect_equal(unname(target %*% fit$u),
                   unname(sweep(fit$u, 2, fit$d, `*`)), tolerance = 1e-8)
    }
  }
})
