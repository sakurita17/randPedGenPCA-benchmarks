test_that("PCA solver alternatives agree on H and CHC", {
  pkg <- load_pkg_env()
  for (center in c(FALSE, TRUE)) {
    run <- function(method) {
      set.seed(123)
      pkg$rhpca.pedigree(ped26, M26, rho = 3, q = 2, l = 8,
        centredH = center, numVectorsTrace = 30, solver = method, solver_tol = 1e-12)
    }
    reference <- run("cholesky")
    for (method in c("pcg", "reduced")) {
      fit <- run(method)
      expect_equal(fit$d, reference$d, tolerance = 1e-8)
      expect_equal(fit$x, reference$x, tolerance = 1e-8)
      expect_equal(fit$varProps, reference$varProps, tolerance = 1e-8)
      info <- attr(fit, "diagnostics")$solver
      expect_identical(info$method, method)
      expect_true(all(info$history$converged))
    }
  }
})
