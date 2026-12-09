solver_example <- function() {
  ped <- pedigree(sire = c(NA,NA,1,1,3,3,1,7,NA),
                  dam = c(NA,NA,2,2,4,4,2,2,NA), label = as.character(1:9))
  list(ped = ped, Li = getLInv(ped), genotyped = c("5", "3"))
}

test_that("all solver strategies preserve the Masuda product", {
  z <- solver_example()
  A <- as.matrix(getA(z$ped))
  inverse <- solve(A[z$genotyped, z$genotyped, drop = FALSE])
  for (method in c("cholesky", "pcg", "reduced")) {
    cache <- prepareMasuda(z$Li, z$genotyped, method = method, tol = 1e-12)
    for (columns in c(1L, 4L)) {
      x <- matrix(seq_len(2 * columns), 2, dimnames = list(z$genotyped, NULL))
      expect_equal(as.matrix(pedigreeTools:::implicitMasuda(x, z$Li, z$genotyped, cache)),
                   inverse %*% x, tolerance = 1e-10)
    }
    info <- masudaDiagnostics(cache)
    expect_true(all(info$history$converged))
    if (method == "pcg") {
      expect_null(cache$factor)
      expect_equal(info$factorization_count, 0L)
      expect_true(all(info$history$relative_residual <= 1e-12))
    }
    if (method == "reduced") {
      expect_equal(rownames(cache$work_Li), as.character(1:5))
      expect_equal(info$system_dimension, 3L)
    }
  }
})

test_that("PCG checks true residuals and does not silently fall back", {
  z <- solver_example()
  x <- matrix(c(1, 2), 2)
  cache <- prepareMasuda(z$Li, z$genotyped, method = "pcg", tol = 1e-14, maxiter = 1)
  expect_error(pedigreeTools:::implicitMasuda(x, z$Li, z$genotyped, cache),
               class = "masuda_convergence_error")
  expect_false(all(masudaDiagnostics(cache)$history$converged))
  expect_null(cache$factor)
  expect_error(prepareMasuda(z$Li, z$genotyped, tol = 0), "tol")
  expect_error(prepareMasuda(z$Li, z$genotyped, maxiter = 1.5), "maxiter")
})

test_that("PCG handles zero RHS and either preconditioner", {
  z <- solver_example()
  for (preconditioner in c("jacobi", "none")) {
    cache <- prepareMasuda(z$Li, z$genotyped, method = "pcg", preconditioner = preconditioner)
    x <- matrix(0, 2, 3)
    expect_equal(unname(as.matrix(pedigreeTools:::implicitMasuda(x, z$Li, z$genotyped, cache))),
                   matrix(0, 2, 3))
    expect_true(all(masudaDiagnostics(cache)$history$iterations == 0))
  }
})

test_that("dependency closure accounts for cycles and dense factors", {
  z <- solver_example()
  Li <- as.matrix(z$Li)
  # An invertible non-triangular factor makes this a general closure test,
  # rather than relying on generation order or dropping arbitrary animals.
  Li[1, 9] <- 0.1
  Li[9, 1] <- 0.05
  A <- solve(crossprod(Li))
  cache <- prepareMasuda(Li, z$genotyped, method = "reduced")
  x <- matrix(1:4, 2)
  expect_equal(unname(as.matrix(pedigreeTools:::implicitMasuda(x, Li, z$genotyped, cache))),
               unname(solve(A[z$genotyped, z$genotyped]) %*% x), tolerance = 1e-10)
  expect_true("9" %in% rownames(cache$work_Li))
})

test_that("all-genotyped cases and empty RHS avoid unnecessary solves", {
  z <- solver_example()
  for (method in c("cholesky", "pcg", "reduced")) {
    ids <- rownames(z$Li)
    cache <- prepareMasuda(z$Li, ids, method = method)
    expect_null(cache$factor)
    x <- matrix(1:18, 9)
    expect_equal(as.matrix(pedigreeTools:::implicitMasuda(x, z$Li, ids, cache)),
                   as.matrix(Matrix::crossprod(z$Li, z$Li %*% x)))
    cache <- prepareMasuda(z$Li, z$genotyped, method = method)
    empty <- matrix(numeric(), 2, 0)
    result <- pedigreeTools:::implicitMasuda(empty, z$Li, z$genotyped, cache)
    expect_equal(dim(result), c(2L, 0L))
  }
})

test_that("oraculumLi is an A product, not an A-inverse product", {
  z <- solver_example()
  X <- matrix(1:18, 9, dimnames = list(rownames(z$Li), NULL))
  expect_equal(as.matrix(pedigreeTools:::oraculumLi(z$Li, X)),
               as.matrix(getA(z$ped)) %*% X, tolerance = 1e-12)
})
