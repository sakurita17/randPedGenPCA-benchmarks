# Three animals: two have identical genotypes, the third has opposite genotypes.
M <- matrix(c(0, 2, 0, 2, 2, 0), nrow = 3, byrow = TRUE,
            dimnames = list(c("3", "4", "5"), c("SNP1", "SNP2")))

test_that("G reflects identical and opposite genotypes", {
  # With allele frequencies of 0.5, relationships are 2 or -2.
  expected <- matrix(c(2.01, 2, -2,
                       2, 2.01, -2,
                       -2, -2, 2.01), nrow = 3, byrow = TRUE,
                     dimnames = list(rownames(M), rownames(M)))

  expect_equal(getG(M, method = "VR1"), expected)
  expect_equal(getG(M, method = "VR2"), expected)
})

test_that("G is symmetric and regularization increases only the diagonal", {
  G <- getG(M, centred = "observed")
  G_ridge <- getG(M, centred = "observed", epsilon = 0.11)

  expect_true(isSymmetric(G))
  expect_true(all(is.finite(G)))
  expect_true(all(eigen(G, symmetric = TRUE)$values > 0))
  expect_equal(unname(G_ridge - G), diag(0.1, 3))
  # Centering on observed frequencies makes each row sum to the ridge.
  expect_equal(unname(rowSums(G)), rep(0.01, 3))
})

test_that("getGx gives the same result as multiplying by G", {
  X <- matrix(1:6, nrow = 3, dimnames = list(rownames(M), NULL))

  expect_equal(getGx(M, X), getG(M) %*% X)
})

test_that("getGx handles partial blocks and preserves validation and RHS semantics", {
  genotypes <- matrix(c(2, 0, 1, 1, 2, 0, 1, 0, 1, 2, 0, 0, 2, 1, 2),
                      nrow = 5, dimnames = list(letters[1:5], NULL))
  X <- matrix(1:10, 5, dimnames = list(rev(letters[1:5]), c("x", "y")))
  for (M in list(genotypes, Matrix::Matrix(genotypes, sparse = TRUE))) {
    expect_equal(getGx(M, X, centred = "observed", blockSize = 2),
                 getGx_reference(M, X, centred = "observed", blockSize = 2),
                 tolerance = 1e-12)
  }
  genotypes[1L, 3L] <- NaN
  expect_error(getGx(genotypes, X, blockSize = 2), "missing genotypes")
  expect_error(getGx(Matrix::Matrix(genotypes, sparse = TRUE), X, centred = "observed"),
               "missing genotypes")
  genotypes[1L, 3L] <- 3
  expect_error(getGx(genotypes, X), "must be coded")

  genotypes[1L, 3L] <- 1
  X[1L, 1L] <- Inf
  expect_identical(getGx(genotypes, X), getGx_reference(genotypes, X))
})

test_that("getGx decodes BED genotypes in mapped order, including padded rows", {
  skip_if_not_installed("BEDMatrix")
  genotypes <- matrix(c(2L, 0L, 1L, 1L, 2L, 0L, 1L, 0L, 1L, 2L, 0L, 0L, 2L, 1L, 2L),
                      nrow = 5)
  paths <- paste0(tempfile(), c(".clean.bed", ".missing.bed", ".tail.bed"))
  on.exit(unlink(paths))
  # The extra PLINK positions in a final byte are padding and can be ignored.
  write_bed <- function(values, path) {
    codes <- matrix(1L, 8L, ncol(values))
    codes[1:5, ] <- match(values, c(2L, NA, 1L, 0L)) - 1L
    bytes <- codes[c(1, 5), ] + 4L * codes[c(2, 6), ] +
      16L * codes[c(3, 7), ] + 64L * codes[c(4, 8), ]
    writeBin(as.raw(c(0x6c, 0x1b, 0x01, bytes)), path)
    bed <- BEDMatrix::BEDMatrix(path, n = nrow(values), p = ncol(values))
    rownames(bed) <- rownames(values)
    bed
  }
  rownames(genotypes) <- letters[1:5]
  bed <- write_bed(genotypes, paths[1L])
  X <- matrix(1:10, 5, dimnames = list(letters[1:5], c("x", "y")))
  for (rule in c("0.5", "observed", "alleleFreq")) {
    p <- if (rule == "alleleFreq") c(0.2, 0.9, 0.6) else NULL
    expect_equal(getGx(bed, X, rule, p, blockSize = 2),
                 getGx_reference(genotypes, X, rule, p, blockSize = 2),
                 tolerance = 1e-12)
  }
  genotypes[3L, 1L] <- NA_integer_
  expect_error(getGx(write_bed(genotypes, paths[2L]), X), "missing genotypes")
  genotypes[3L, 1L] <- 1L
  genotypes[5L, 3L] <- NA_integer_
  expect_error(getGx(write_bed(genotypes, paths[3L]), X, centred = "observed",
                     blockSize = 2, na.rm = FALSE), "missing genotypes")
})

test_that("H preserves genomic relationships and an unrelated animal", {
  ped <- pedigree(c("0", "0", "3", "0"), c("0", "0", "4", "0"), c("3", "4", "5", "6"))
  H <- getH(ped, M)

  expect_identical(dimnames(H), list(ped@label, ped@label))
  expect_true(isSymmetric(H))
  expect_true(all(is.finite(H)))
  expect_equal(H[rownames(M), rownames(M)], getG(M))
  expect_equal(unname(H["6", ]), c(0, 0, 0, 1))
})

test_that("H preserves genomic relationships with one or two metafounders", {
  ped_single <- pedigree(c("0", "1", "1", "3"), c("0", "1", "1", "4"),
                         c("1", "3", "4", "5"))
  ped_two <- pedigree(c("0", "0", "1", "2", "3"),
                      c("0", "0", "1", "2", "4"),
                      c("1", "2", "3", "4", "5"))

  H_single <- getH(ped_single, M, gamma = matrix(0.2))
  H_two <- getH(ped_two, M, gamma = matrix(c(0.2, 0.05, 0.05, 0.2), 2))

  expect_identical(dimnames(H_single), list(ped_single@label, ped_single@label))
  expect_identical(dimnames(H_two), list(ped_two@label, ped_two@label))
  expect_true(isSymmetric(H_single))
  expect_true(isSymmetric(H_two))
  expect_true(all(is.finite(H_single)))
  expect_true(all(is.finite(H_two)))
  expect_equal(H_single[rownames(M), rownames(M)], getG(M))
  expect_equal(H_two[rownames(M), rownames(M)], getG(M))
})
