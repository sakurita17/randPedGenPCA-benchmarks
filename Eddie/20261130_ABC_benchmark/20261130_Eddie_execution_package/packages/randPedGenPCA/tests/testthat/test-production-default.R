test_that("one production default applies to different genotype subsets", {
  pkg <- load_pkg_env()
  for (rows in list(1:6, seq_len(nrow(M26)))) {
    for (center in c(FALSE, TRUE)) {
      run <- function(...) {
        set.seed(123)
        pkg$rhpca.pedigree(ped26, M26[rows, , drop = FALSE], rho = 3,
                           q = 2, l = 8, centredH = center, ...)
      }
      automatic <- run()
      explicit <- run(solver = "reduced")
      expect_identical(attr(automatic, "diagnostics")$solver$method, "reduced")
      for (field in c("d", "u", "x", "sdev"))
        expect_identical(automatic[[field]], explicit[[field]])
    }
  }
})

test_that("Hutch++ and direct factor-input PCA use the same production route", {
  pkg <- load_pkg_env()
  set.seed(123)
  default_trace <- pkg$hutchH(ped26, M26, numVectors = 30)
  set.seed(123)
  explicit_trace <- pkg$hutchH(ped26, M26, numVectors = 30, solver = "reduced")
  expect_identical(default_trace, explicit_trace)
  set.seed(123)
  fit <- pkg$rhpca.default(pedigreeTools::getLInv(ped26), M26,
                           rho = 3, q = 2, l = 8, numVectorsTrace = 30)
  expect_identical(attr(fit, "diagnostics")$solver$method, "reduced")
  expect_equal(attr(fit, "diagnostics")$solver$factorization_count, 1L)
})
