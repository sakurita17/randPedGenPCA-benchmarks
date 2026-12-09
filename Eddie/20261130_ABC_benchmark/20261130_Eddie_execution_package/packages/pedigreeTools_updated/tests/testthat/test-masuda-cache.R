cache_example <- function() {
  ped <- pedigree(sire = c(NA, NA, 1, 1, 3, 3),
                  dam = c(NA, NA, 2, 2, 4, 4), label = as.character(1:6))
  list(ped = ped, Li = getLInv(ped), genotyped = c("6", "3", "5"))
}

test_that("cached Masuda products equal inverse(A22) products", {
  z <- cache_example()
  A <- as.matrix(getA(z$ped))
  expected_inverse <- solve(A[z$genotyped, z$genotyped, drop = FALSE])
  for (Li in list(z$Li, as.matrix(z$Li))) {
    cache <- prepareMasuda(Li, z$genotyped)
    for (columns in c(1L, 3L)) {
      x <- matrix(seq_len(3L * columns), 3L,
                  dimnames = list(z$genotyped, paste0("v", seq_len(columns))))
      expected <- expected_inverse %*% x
      expect_equal(as.matrix(pedigreeTools:::implicitMasuda(x, Li, z$genotyped, cache)),
                   expected, tolerance = 1e-12)
      expect_equal(as.matrix(pedigreeTools:::implicitMasuda(x, Li, z$genotyped)),
                   expected, tolerance = 1e-12)
    }
  }
})

test_that("cache is rejected when Li values or genotype order change", {
  z <- cache_example()
  cache <- prepareMasuda(z$Li, z$genotyped)
  x <- matrix(1, 3L, 1L)
  expect_error(pedigreeTools:::implicitMasuda(x, z$Li, rev(z$genotyped), cache),
               "does not match")
  other_Li <- z$Li
  other_Li[1, 1] <- other_Li[1, 1] + 0.1
  expect_error(pedigreeTools:::implicitMasuda(x, other_Li, z$genotyped, cache),
               "does not match")
  expect_error(prepareMasuda(z$Li, c("3", "3")), "unique IDs")
  expect_error(prepareMasuda(z$Li, "missing"), "unique IDs")
})

test_that("all-genotyped pedigrees require no non-genotyped solve", {
  z <- cache_example()
  ids <- rownames(z$Li)
  cache <- prepareMasuda(z$Li, ids)
  expect_null(cache$factor)
  x <- matrix(1:12, 6L, dimnames = list(ids, NULL))
  expect_equal(as.matrix(pedigreeTools:::implicitMasuda(x, z$Li, ids, cache)),
               as.matrix(Matrix::crossprod(z$Li, z$Li %*% x)), tolerance = 1e-12)
})

test_that("a fixed getHx context performs exactly one sparse factorization", {
  z <- cache_example()
  M <- matrix(c(0,1,2, 1,2,0, 2,0,1, 1,0,2), 3L,
              dimnames = list(z$genotyped, NULL))
  X <- matrix(seq_len(12), 6L, dimnames = list(rownames(z$Li), NULL))
  factorize <- Matrix::Cholesky
  calls <- 0L
  local_mocked_bindings(Cholesky = function(...) {
    calls <<- calls + 1L
    factorize(...)
  }, .package = "Matrix")
  cache <- prepareMasuda(z$Li, z$genotyped)
  for (i in 1:3) {
    actual <- getHx(z$Li, M, X, z$genotyped, cache$non_genotyped, masuda = cache)
    expect_true(all(is.finite(actual)))
  }
  expect_equal(calls, 1L)
  M[1L, 1L] <- NA_real_
  expect_error(getHx(z$Li, M, X, z$genotyped, cache$non_genotyped, masuda = cache),
               "missing genotypes")
})
