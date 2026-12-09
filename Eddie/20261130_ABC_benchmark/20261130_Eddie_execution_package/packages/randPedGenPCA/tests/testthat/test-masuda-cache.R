test_that("PCA and Hutch++ share one prepared Masuda context", {
  pkg <- load_pkg_env()
  prepare <- pedigreeTools::prepareMasuda
  calls <- 0L
  local_mocked_bindings(prepareMasuda = function(...) {
    calls <<- calls + 1L
    prepare(...)
  }, .package = "pedigreeTools")
  set.seed(123)
  fit <- pkg$rhpca.pedigree(ped26, M26, rho = 3, q = 2, l = 8,
                            numVectorsTrace = 30, centred = "0.5")
  expect_equal(calls, 1L)
  expect_true(all(is.finite(fit$x)))
  expect_equal(fit$x, sweep(fit$u, 2, fit$d, `*`))
  calls <- 0L
  set.seed(123)
  fit_li <- pkg$rhpca.default(pedigreeTools::getLInv(ped26), M26,
                              rho = 3, q = 2, l = 8, numVectorsTrace = 30,
                              centred = "0.5")
  expect_equal(calls, 1L)
  expect_equal(fit_li$d, fit$d, tolerance = 1e-12)
  expect_equal(fit_li$x, fit$x, tolerance = 1e-12)
  calls <- 0L
  set.seed(123)
  pkg$hutchH(ped26, M26, numVectors = 30)
  expect_equal(calls, 1L)
})
