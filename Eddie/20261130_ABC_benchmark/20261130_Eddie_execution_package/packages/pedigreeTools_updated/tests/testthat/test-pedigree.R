test_that("pedigree preserves label order and normalizes unknown parents", {
  ids <- c("z", "a", "child", "self")
  p <- pedigree(c(0, NA, "z", "child"), c(NA, 0, "a", "child"), ids)
  expect_s4_class(p, "pedigree")
  expect_identical(p@label, ids)
  expect_identical(p@sire, c(NA_integer_, NA_integer_, 1L, 3L))
  expect_identical(p@dam, c(NA_integer_, NA_integer_, 2L, 3L))
  expect_equal(pedigree(factor(c(0, NA, "z", "child")),
                        factor(c(NA, 0, "a", "child")), ids), p)
  expect_equal(unname(inbreeding(p)), c(0, 0, 0, 0.5))
  expect_length(pedigree(integer(), integer(), character())@label, 0)
})

test_that("pedigree rejects inconsistent labels and parent order", {
  expect_error(pedigree(0, 0, 0), "0 is not an allowed label")
  expect_error(pedigree(c(0, 0), 0, 1:2), "length")
  expect_error(pedigree(0, 0, 1:2), "length")
  expect_error(pedigree(c(0, 9), c(0, 0), 1:2), "sire")
  expect_error(pedigree(c(0, 0), c(0, 9), 1:2), "dam")
  expect_error(pedigree(c(0, 0), c(0, 0), c("a", "a")), "duplicated")
  expect_error(pedigree(c(2, 0), c(0, 0), 1:2), "precede")
  expect_error(pedigree(1, 0, 1), "precede")
})

test_that("pedigree conversions and display retain parent labels", {
  p <- pedigree(c(0, 0, "z"), c(0, 0, "a"), c("z", "a", "c"))
  df <- ped2DF(p)
  expect_identical(rownames(df), p@label)
  expect_identical(as.character(df$sire), c(NA_character_, NA_character_, "z"))
  expect_identical(levels(df$dam), p@label)
  expect_equal(as(p, "data.frame"), data.frame(sire = p@sire, dam = p@dam,
                                               row.names = p@label))
  expect_equal(head(p, 2), head(df, 2))
  expect_equal(tail(p, 1), tail(df, 1))
  expect_output(show(p), "sire")
  expect_error(ped2DF(df), "pedigree")
})

test_that("relationship matrices match a hand calculated selfing pedigree", {
  p <- pedigree(c(0, 0, 1, 3), c(0, 0, 2, 3), 1:4)
  A <- matrix(c(1, 0, .5, .5, 0, 1, .5, .5,
                .5, .5, 1, 1, .5, .5, 1, 1.5), 4,
              dimnames = list(p@label, p@label))
  expect_equal(as.matrix(getA(p)), A)
  expect_equal(as.matrix(getAInv(p)), solve(A))
  for (labs in list(c("4", "1"), "3", factor(c("4", "2")))) {
    expected <- A[as.character(labs), as.character(labs), drop = FALSE]
    expect_equal(as.matrix(getASubset(p, labs)), expected)
    expect_equal(as.matrix(getA(p, labs = labs)), expected)
    expect_equal(as.matrix(Matrix::crossprod(getL(p, labs = labs))), expected)
  }
  expect_error(getASubset(p, "unknown"), "labs")
  expect_error(getL(p, labs = "unknown"), "labs")
  expect_error(getASubset(p), "labs")
  expect_identical(getD, Dmat)
  expect_identical(getDInv, DInvmat)
  expect_identical(getL, relfactor)
  expect_identical(getLInv, relfactorInv)
})

test_that("metafounder-only matrices and singular gamma are supported", {
  p <- pedigree(c(0, 0), c(0, 0), 1:2)
  gamma <- matrix(c(.4, .1, .1, .3), 2, dimnames = list(p@label, p@label))
  expect_equal(as.matrix(getD(p, gamma, vector = FALSE)), gamma)
  expect_equal(as.matrix(getDInv(p, gamma, vector = FALSE)), solve(gamma))
  expect_equal(as.matrix(getA(p, gamma)), gamma)
  expect_equal(as.matrix(getAInv(p, gamma)), solve(gamma))
  expect_equal(as.matrix(Matrix::crossprod(getLInv(p, gamma))), solve(gamma))
  expect_equal(as.matrix(getASubset(p, "2", gamma)), gamma[2, 2, drop = FALSE])
  expect_error(getD(p, gamma), "vector = FALSE")
  expect_error(getDInv(p, gamma), "vector = FALSE")
  singular <- matrix(.2, 2, 2)
  expect_equal(unname(as.matrix(getDInv(p, singular, vector = FALSE))), MASS::ginv(singular))
})

test_that("editPed adds missing parents and orders generations", {
  edited <- editPed(c("child", "father"), c(NA, "mother"), c("grandchild", "child"))
  expect_identical(edited$label, c("father", "mother", "child", "grandchild"))
  expect_equal(edited$generation, c(0, 0, 1, 2))
  expect_s4_class(with(edited, pedigree(sire, dam, label)), "pedigree")
  expect_output(editPed(NA, NA, "founder", verbose = TRUE), "1")
  expect_error(editPed(NA, c(NA, NA), "a"), "same length")
  expect_error(editPed(NA, NA, c("a", "b")), "same length")
})

test_that("getGenAncestors reuses known generations and handles one parent", {
  df <- data.frame(id = 1:4, sire = c(NA, NA, 1, 3),
                   dam = c(NA, NA, 2, NA), generation = NA_real_)
  result <- getGenAncestors(df, 4)
  expect_equal(result$generation, c(0, 0, 1, 2))
  expect_equal(getGenAncestors(result, 4), result)
})

test_that("prunePed keeps selected individuals and the requested ancestors", {
  df <- data.frame(label = as.character(1:5), sire = c(NA, NA, "1", "3", "3"),
                   dam = c(NA, NA, "2", "2", "2"))
  expect_setequal(prunePed(df, c("4", "5"), ngen = 0)$label, c("4", "5"))
  expect_setequal(prunePed(df, "4", ngen = 1)$label, c("4", "3", "2"))
  expect_setequal(prunePed(df, "4", ngen = 2)$label, c("1", "2", "3", "4"))
})


# Gene flow: getT and getTInv ------------------------------------------------

# Gene flow from a pedigree with and without metafounders

test_that("gene_flow", {

  ped <- pedigree(
    sire  = c(NA, NA, 1, 1, 4, 5),
    dam   = c(NA, NA, 2, NA, 3, 2),
    label = 1:6
  )

  TEsp <- getT(ped)
  TExp <- matrix(data =
    c(
    1.00, 0.000, 0.00, 0.00, 0.0, 0,
    0.00, 1.000, 0.00, 0.00, 0.0, 0,
    0.50, 0.500, 1.00, 0.00, 0.0, 0,
    0.50, 0.000, 0.00, 1.00, 0.0, 0,
    0.50, 0.250, 0.50, 0.50, 1.0, 0,
    0.25, 0.625, 0.25, 0.25, 0.5, 1
  ), byrow = TRUE, nrow = 6)

  TExp <- as(TExp, "dtCMatrix")
  dimnames(TExp) <- list(ped@label, ped@label)


  expect_equal(TEsp, TExp, tolerance = .Machine$double.eps)

  # with metafounders
  ped_multi <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = 1:8
  )

  TEsp <- getT(ped_multi)
  TExp <- matrix(data =
    c(
    1.00, 0.000, 0.00, 0.00, 0.0, 0.0, 0.0, 0.0,
    0.00, 1.000, 0.00, 0.00, 0.0, 0.0, 0.0, 0.0,
    1.00, 0.000, 1.00, 0.00, 0.0, 0.0, 0.0, 0.0,
    0.00, 1.000, 0.00, 1.00, 0.0, 0.0, 0.0, 0.0,
    0.50, 0.500, 0.50, 0.50, 1.0, 0.0, 0.0, 0.0,
    0.50, 0.500, 0.50, 0.50, 0.0, 1.0, 0.0, 0.0,
    0.50, 0.500, 0.50, 0.50, 0.5, 0.5, 1.0, 0.0,
    0.25, 0.750, 0.25, 0.75, 0.5, 0.0, 0.0, 1.0
  ), byrow = TRUE, nrow = 8)

  TExp <- as(TExp, "dtCMatrix")
  dimnames(TExp) <- list(ped_multi@label, ped_multi@label)

  expect_equal(TEsp, TExp, tolerance = .Machine$double.eps)

})



# Gene flow from a pedigree with and without metafounders
test_that("gene_flow_inv", {

  ped <- pedigree(
    sire  = c(NA, NA, 1, 1, 4, 5),
    dam   = c(NA, NA, 2, NA, 3, 2),
    label = 1:6
  )

  TInvEsp <- getTInv(ped)
  TInvExp <- matrix(
    c(
      1.0,  0.0,  0.0,  0.0,  0.0,  0.0,
      0.0,  1.0,  0.0,  0.0,  0.0,  0.0,
     -0.5, -0.5,  1.0,  0.0,  0.0,  0.0,
     -0.5,  0.0,  0.0,  1.0,  0.0,  0.0,
      0.0,  0.0, -0.5, -0.5,  1.0,  0.0,
      0.0, -0.5,  0.0,  0.0, -0.5,  1.0
    ),
    byrow = TRUE,
    nrow = 6
  )
  dimnames(TInvExp) <- list(as.character(ped@label), as.character(ped@label))

  expect_equal(
    as.matrix(TInvEsp),
    TInvExp,
    tolerance = .Machine$double.eps
  )

  ped_multi <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = 1:8
  )

  TInvEsp <- getTInv(ped_multi)
  TInvExp <- matrix(
    c(
      1.00,  0.00,  0.00,  0.00,  0.0,  0.0,  0.0,  0.0,
      0.00,  1.00,  0.00,  0.00,  0.0,  0.0,  0.0,  0.0,
     -1.00,  0.00,  1.00,  0.00,  0.0,  0.0,  0.0,  0.0,
      0.00, -1.00,  0.00,  1.00,  0.0,  0.0,  0.0,  0.0,
      0.00,  0.00, -0.50, -0.50,  1.0,  0.0,  0.0,  0.0,
      0.00,  0.00, -0.50, -0.50,  0.0,  1.0,  0.0,  0.0,
      0.00,  0.00,  0.00,  0.00, -0.5, -0.5,  1.0,  0.0,
      0.00,  0.00,  0.00, -0.50, -0.5,  0.0,  0.0,  1.0
    ),
    byrow = TRUE,
    nrow = 8
  )
  dimnames(TInvExp) <- list(as.character(ped_multi@label), as.character(ped_multi@label))

  expect_equal(
    as.matrix(TInvEsp),
    TInvExp,
    tolerance = .Machine$double.eps
  )
})


# Inbreeding coefficients ----------------------------------------------------

# Case 1: Without metafounders

test_that("inbreeding - Case 1: Without metafounders", {

    ped <- pedigree(
        sire  = c(NA, NA, 1, 1, 4, 5),
        dam   = c(NA, NA, 2, NA, 3, 2),
        label = 1:6
    )

    FEst <- inbreeding(ped)
    FExp <- c(0.000, 0.000, 0.000, 0.000, 0.125, 0.125)

    expect_equal(FEst, FExp, tolerance = .Machine$double.eps)

})


# Single metafounder

test_that("inbreeding - Case 2: Single metafounder", {

    ped_single <- pedigree(
        sire  = c(0, 1, 1, 2, 2, 4, 4),
        dam   = c(0, 1, 1, 3, 3, 5, 3),
        label = 1:7
    )

    gamma_single <- matrix(0.02)

    FEst <- inbreeding(ped_single, gamma = gamma_single)
    FExp <- c(-0.9800, 0.0100, 0.0100, 0.0100, 0.0100, 0.2575, 0.2575)

    expect_equal(FEst, FExp, tolerance = 1e-8)

})

# Two metafounders

test_that("inbreeding - Case 3: Two metafounders", {

    ped_multi <- pedigree(
        sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    FEst <- inbreeding(ped_multi, gamma = gamma_multi)
    FExp <- c(-0.990000, -0.980000, 0.005000, 0.010000, 0.025000, 0.025000, 0.264375, 0.265000)

    expect_equal(FEst, FExp, tolerance = 1e-8)
})

test_that("inbreeding - Case 3: Two metafounders with special gamma structures", {

    ped_multi <- pedigree(
        sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_zero <- matrix(0, nrow = 2, ncol = 2)
    gamma_diag <- diag(2)
    gamma_ones <- matrix(1, nrow = 2, ncol = 2)

    expect_equal(
        inbreeding(ped_multi, gamma = gamma_zero),
        c(-1.00, -1.00, 0.00, 0.00, 0.00, 0.00, 0.25, 0.25),
        tolerance = 1e-8
    )

    expect_equal(
        inbreeding(ped_multi, gamma = gamma_diag),
        c(0.000, 0.000, 0.500, 0.500, 0.000, 0.000, 0.375, 0.375),
        tolerance = 1e-8
    )

    expect_equal(
        inbreeding(ped_multi, gamma = gamma_ones),
        c(0.000, 0.000, 0.500, 0.500, 0.500, 0.500, 0.625, 0.625),
        tolerance = 1e-8
    )
})

# Two metafounders crosses between them

test_that("inbreeding - Case 4: Two metafounders crosses between them", {

    ped_cross <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    FEst <- inbreeding(ped_cross, gamma = gamma_multi)
    FExp <- c(-0.99000, -0.98000, 0.00500, 0.02500, 0.01500, 0.01500, 0.26125, 0.26375)

    expect_equal(FEst, FExp, tolerance = 1e-9)
})

test_that("inbreeding - Case 4: Crossing pedigree with special gamma structures", {

    ped_cross <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_zero <- matrix(0, nrow = 2, ncol = 2)
    gamma_diag <- diag(2)
    gamma_ones <- matrix(1, nrow = 2, ncol = 2)

    expect_equal(
        inbreeding(ped_cross, gamma = gamma_zero),
        c(-1.00, -1.00, 0.00, 0.00, 0.00, 0.00, 0.25, 0.25),
        tolerance = 1e-8
    )

    expect_equal(
        inbreeding(ped_cross, gamma = gamma_diag),
        c(0.0000, 0.0000, 0.5000, 0.0000, 0.2500, 0.2500, 0.4375, 0.3750),
        tolerance = 1e-8
    )

    expect_equal(
        inbreeding(ped_cross, gamma = gamma_ones),
        c(0.000, 0.000, 0.500, 0.500, 0.500, 0.500, 0.625, 0.625),
        tolerance = 1e-8
    )
})

# Two metafounders crosses between metafounder and indviduals

test_that("inbreeding - Case 5: Two metafounders crosses between metafounder and indvidual", {

    ped_cross_ind <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 2, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    FEst <- inbreeding(ped_cross_ind, gamma = gamma_multi)
    FExp <- c(-0.99000, -0.98000, 0.00500, 0.02500, 0.01500, 0.02500, 0.14000, 0.26375)

    expect_equal(FEst, FExp, tolerance = 1e-5)
})

test_that("inbreeding - Case 5: Mixed crossing pedigree with special gamma structures", {

    ped_cross_ind <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 2, 6, 4),
        label = 1:8
    )

    gamma_zero <- matrix(0, nrow = 2, ncol = 2)
    gamma_diag <- diag(2)
    gamma_ones <- matrix(1, nrow = 2, ncol = 2)

    expect_equal(
        inbreeding(ped_cross_ind, gamma = gamma_zero),
        c(-1.000, -1.000, 0.000, 0.000, 0.000, 0.000, 0.125, 0.250),
        tolerance = 1e-8
    )

    expect_equal(
        inbreeding(ped_cross_ind, gamma = gamma_diag),
        c(0.0000, 0.0000, 0.5000, 0.0000, 0.2500, 0.0000, 0.3125, 0.3750),
        tolerance = 1e-8
    )

    expect_equal(
        inbreeding(ped_cross_ind, gamma = gamma_ones),
        c(0.0000, 0.0000, 0.5000, 0.5000, 0.5000, 0.5000, 0.5625, 0.6250),
        tolerance = 1e-8
    )
})


# Mendelian sampling variance: getD ------------------------------------------

# Mendelian sampling variance (MS)

# Case 1: Without metafounders
test_that("case_1_", {

    ped <- pedigree(
        sire  = c(NA, NA, 1, 1, 4, 5),
        dam   = c(NA, NA, 2, NA, 3, 2),
        label = 1:6
    )

    DEst <- getD(ped)
    DExp <- c(1.00000, 1.00000, 0.50000, 0.75000, 0.50000, 0.46875)
    names(DExp) <- ped@label

    expect_equal(DEst, DExp, tolerance = .Machine$double.eps)
})


# Case 2: Single metafounder
test_that("case_2_msv", {

    ped_single <- pedigree(
        sire  = c(0, 1, 1, 2, 2, 4, 4),
        dam   = c(0, 1, 1, 3, 3, 5, 3),
        label = 1:7
    )

    gamma_single <- matrix(0.02)

    DEst <- getD(ped_single, gamma = gamma_single, vector = FALSE)
    DExp <- Matrix::Diagonal(
        n = length(ped_single@label),
        x = c(0.0, 0.99, 0.99, 0.495, 0.495, 0.495, 0.495))
    DExp[1, 1] <- gamma_single[1, 1]
    dimnames(DExp) <- list(ped_single@label, ped_single@label)

    expect_equal(DEst, DExp, tolerance = 1e-8)

})

# Case 3: Two metafounders
test_that("case_3_mvs", {

    ped_multi <- pedigree(
        sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    DEst <- getD(ped_multi, gamma = gamma_multi, vector = FALSE)
    DExp <- Matrix::Diagonal(
        n = length(ped_multi@label),
        x = c(0, 0, 0.995, 0.99, 0.49625, 0.49625, 0.4875, 0.49125))
    DExp[1:2, 1:2] <- gamma_multi
    dimnames(DExp) <- list(ped_multi@label, ped_multi@label)

    expect_equal(DEst, DExp, tolerance = 1e-8)
})

# Case 4: Two metafounders crosses between them
test_that("case_4_mvs", {

    ped_cross <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    DEst <- getD(ped_cross, gamma = gamma_multi, vector = FALSE)
    DExp <- Matrix::Diagonal(
        n = length(ped_cross@label),
        x = c(0.0, 0.0, 0.995, 0.9924999999999999, 0.4925, 0.4925, 0.4925, 0.49))
    DExp[1:2, 1:2] <- gamma_multi
    dimnames(DExp) <- list(ped_cross@label, ped_cross@label)

    expect_equal(DEst, DExp, tolerance = 1e-8)
})


# Case 5: Two metafounders crosses between metafounder and indviduals
test_that("case_5_mvs", {

    ped_cross_ind <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 2, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    DEst <- getD(ped_cross_ind, gamma = gamma_multi, vector = FALSE)
    DExp <- Matrix::Diagonal(
        n = length(ped_cross_ind@label),
        x = c(0.0, 0.0, 0.995, 0.9924999999999999, 0.4925, 0.74375, 0.49, 0.49))
    DExp[1:2, 1:2] <- gamma_multi
    dimnames(DExp) <- list(ped_cross_ind@label, ped_cross_ind@label)

    expect_equal(DEst, DExp, tolerance = 1e-8)
})


# Mendelian sampling precision: getDInv --------------------------------------

# Mendelian sampling variance - precision

# Case 1: Without metafounders

test_that("case_1_msvi", {

    # Case 1: without gamma
    ped <- pedigree(
        sire  = c(NA, NA, 1, 1, 4, 5),
        dam   = c(NA, NA, 2, NA, 3, 2),
        label = 1:6
    )

    # Lo ajuste adicionando dos decimales a los valores esperados

    # Testing Vector = TRUE
    DInvEst <- getDInv(ped, vector = TRUE)
    DInvExp <- c(1.0000, 1.0000, 2.0000, 1.3333, 2.0000, 2.1333)
    names(DInvExp) <- ped@label
    expect_equal(DInvEst, DInvExp, tolerance = 1e-4, ignore_attr = TRUE)

    # Testing Vector = FALSE
    DInvEst <- getDInv(ped, vector = FALSE)
    DInvExp <- Matrix::Diagonal(
        n = length(ped@label),
        x = c(1.0000, 1.0000, 2.0000, 1.3333, 2.0000, 2.1333))
    dimnames(DInvExp) <- list(ped@label, ped@label)
    expect_equal(DInvEst, DInvExp, tolerance = 1e-4, ignore_attr = TRUE)

})

# Case 2: Single metafounder
test_that("case_2_msvi", {

    ped_single <- pedigree(
        sire  = c(0, 1, 1, 2, 2, 4, 4),
        dam   = c(0, 1, 1, 3, 3, 5, 3),
        label = 1:7
    )

    gamma_single <- matrix(0.02)

    DInvEst <- getDInv(ped_single, gamma = gamma_single, vector = FALSE)
    DInvExp <- Matrix::Diagonal(
        n = length(ped_single@label),
        x = c(0, 1.010101, 1.010101, 2.020202, 2.020202, 2.020202, 2.020202))
    DInvExp[1, 1] <- solve(gamma_single)
    dimnames(DInvExp) <- list(ped_single@label, ped_single@label)

    expect_equal(DInvEst, DInvExp, tolerance = 1e-6)

})

# Case 3: Two metafounders
test_that("case_2_msvi", {

    ped_multi <- pedigree(
        sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    DInvEst <- getDInv(ped_multi, gamma = gamma_multi, vector = FALSE)
    DInvExp <- Matrix::Diagonal(
        n = length(ped_multi@label),
        x = c(0, 0, 1.005025, 1.010101, 2.015113, 2.015113, 2.051282, 2.035623))
    DInvExp[1:2, 1:2] <- solve(gamma_multi)
    dimnames(DInvExp) <- list(ped_multi@label, ped_multi@label)

    expect_equal(DInvEst, DInvExp, tolerance = 1e-6)

})

# Case 4: Two metafounders crosses between them
test_that("case_4_mvs", {

    ped_cross <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    DInvEst <- getDInv(ped_cross, gamma = gamma_multi, vector = FALSE)
    DInvExp <- solve(getD(ped_cross, gamma_multi, vector = FALSE))
    dimnames(DInvExp) <- list(ped_cross@label, ped_cross@label)

    expect_equal(DInvEst, DInvExp, tolerance = 1e-8)
})

# Case 5: Two metafounders crosses between metafounder and indviduals
test_that("case_5_mvs", {

    ped_cross_ind <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 2, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.01, 0.05,
          0.05, 0.02),
        nrow = 2,
        byrow = TRUE
    )

    DInvEst <- getDInv(ped_cross_ind, gamma = gamma_multi, vector = FALSE)
    DInvExp <- solve(getD(ped_cross_ind, gamma_multi, vector = FALSE))
    dimnames(DInvExp) <- list(ped_cross_ind@label, ped_cross_ind@label)

    expect_equal(DInvEst, DInvExp, tolerance = 1e-8)}
)


# Relationship factor: getL --------------------------------------------------

test_that("getL - Case 1: Without metafounders", {

  ped <- pedigree(
    sire  = c(NA, NA, 1, 1, 4, 5),
    dam   = c(NA, NA, 2, NA, 3, 2),
    label = 1:6
  )

  LEst <- getL(ped)
  LExp <- matrix(data = c(
    1.0000, 0.0000, 0.5000, 0.5000, 0.5000, 0.2500,
    0.0000, 1.0000, 0.5000, 0.0000, 0.2500, 0.6250,
    0.0000, 0.0000, 0.7071, 0.0000, 0.3536, 0.1768,
    0.0000, 0.0000, 0.0000, 0.8660, 0.4330, 0.2165,
    0.0000, 0.0000, 0.0000, 0.0000, 0.7071, 0.3536,
    0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.6847),
    byrow = TRUE, nrow = 6)

  expect_equal(unname(as.matrix(LEst)), unname(as.matrix(LExp)), tolerance = 1e-4)
  expect_equal(unname(as.matrix(LEst)), unname(as.matrix(chol(getA(ped)))), tolerance = 1e-4)
})


test_that("getL - Case 2: Single metafounder", {

    ped_single <- pedigree(
        sire  = c(0, 1, 1, 2, 2, 4, 4),
        dam   = c(0, 1, 1, 3, 3, 5, 3),
        label = 1:7
    )

    gamma_single <- matrix(0.02)

    LEst <- getL(ped_single, gamma = gamma_single)
    A <- matrix(c(
        0.02000, 0.020000, 0.02000, 0.02000, 0.02000, 0.02000, 0.02000,
        0.02000, 1.01000, 0.02000, 0.51500, 0.515000, 0.51500, 0.26750,
        0.02000, 0.02000, 1.01000, 0.515000, 0.51500, 0.51500, 0.76250,
        0.02000, 0.51500, 0.51500, 1.01000, 0.51500, 0.76250, 0.76250,
        0.02000, 0.51500, 0.51500, 0.51500, 1.01000, 0.76250, 0.51500,
        0.02000, 0.51500, 0.51500, 0.76250, 0.76250, 1.25750, 0.63875,
        0.02000, 0.26750, 0.76250, 0.76250, 0.51500, 0.63875, 1.25750
    ), nrow = 7, byrow = TRUE)

    dimnames(A) <- list(ped_single@label, ped_single@label)
    expect_equal(unname(as.matrix(crossprod(LEst))), unname(as.matrix(A)), tolerance = 1e-6)
})

test_that("getL - Case 3: Two metafounders", {

    ped_multi <- pedigree(
        sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.1, 0.05,
          0.05, 0.2),
        nrow = 2,
        byrow = TRUE
    )

    LEst <- getL(ped_multi, gamma = gamma_multi)
    A <- matrix(c(
        0.100000, 0.050000, 0.100000, 0.050000, 0.075000, 0.075000, 0.075000, 0.062500,
        0.050000, 0.200000, 0.050000, 0.200000, 0.125000, 0.125000, 0.125000, 0.162500,
        0.100000, 0.050000, 1.050000, 0.050000, 0.550000, 0.550000, 0.550000, 0.300000,
        0.050000, 0.200000, 0.050000, 1.100000, 0.575000, 0.575000, 0.575000, 0.837500,
        0.075000, 0.125000, 0.550000, 0.575000, 1.025000, 0.562500, 0.793750, 0.800000,
        0.075000, 0.125000, 0.550000, 0.575000, 0.562500, 1.025000, 0.793750, 0.568750,
        0.075000, 0.125000, 0.550000, 0.575000, 0.793750, 0.793750, 1.281250, 0.684375,
        0.062500, 0.162500, 0.300000, 0.837500, 0.800000, 0.568750, 0.684375, 1.287500),
        nrow = 8,
        byrow = TRUE
    )

    dimnames(A) <- list(ped_multi@label, ped_multi@label)
    expect_equal(unname(as.matrix(crossprod(LEst))), unname(as.matrix(A)), tolerance = 1e-6)
})

test_that("getL - Case 4: Two metafounders crosses between them", {

    ped_cross <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.1, 0.05,
          0.05, 0.2),
        nrow = 2,
        byrow = TRUE
    )

    LEst <- getL(ped_cross, gamma = gamma_multi)
    A <- Matrix::Matrix(c(
        0.100000, 0.050000, 0.100000, 0.075000, 0.087500, 0.087500, 0.087500, 0.081250,
        0.050000, 0.200000, 0.050000, 0.125000, 0.087500, 0.087500, 0.087500, 0.106250,
        0.100000, 0.050000, 1.050000, 0.075000, 0.562500, 0.562500, 0.562500, 0.318750,
        0.075000, 0.125000, 0.075000, 1.025000, 0.550000, 0.550000, 0.550000, 0.787500,
        0.087500, 0.087500, 0.562500, 0.550000, 1.037500, 0.556250, 0.796875, 0.793750,
        0.087500, 0.087500, 0.562500, 0.550000, 0.556250, 1.037500, 0.796875, 0.553125,
        0.087500, 0.087500, 0.562500, 0.550000, 0.796875, 0.796875, 1.278120, 0.673437,
        0.081250, 0.106250, 0.318750, 0.787500, 0.793750, 0.553125, 0.673437, 1.275000
    ), nrow = 8, byrow = TRUE)

    dimnames(A) <- list(ped_cross@label, ped_cross@label)
    expect_equal(unname(as.matrix(crossprod(LEst))), unname(as.matrix(A)), tolerance = 1e-6)
})

test_that("getL - Case 5: Two metafounders crosses between metafounder and individual", {

    ped_cross_ind <- pedigree(
        sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
        dam   = c(0, 0, 1, 2, 4, 2, 6, 4),
        label = 1:8
    )

    gamma_multi <- matrix(
        c(0.1, 0.05,
          0.05, 0.2),
        nrow = 2,
        byrow = TRUE
    )

    LEst <- getL(ped_cross_ind, gamma = gamma_multi)
    A <- matrix(c(
        0.100000, 0.050000, 0.100000, 0.075000, 0.087500, 0.075000, 0.081250, 0.081250,
        0.050000, 0.200000, 0.050000, 0.125000, 0.087500, 0.125000, 0.106250, 0.106250,
        0.100000, 0.050000, 1.050000, 0.075000, 0.562500, 0.550000, 0.556250, 0.318750,
        0.075000, 0.125000, 0.075000, 1.025000, 0.550000, 0.100000, 0.325000, 0.787500,
        0.087500, 0.087500, 0.562500, 0.550000, 1.037500, 0.325000, 0.681250, 0.793750,
        0.075000, 0.125000, 0.550000, 0.100000, 0.325000, 1.025000, 0.675000, 0.212500,
        0.081250, 0.106250, 0.556250, 0.325000, 0.681250, 0.675000, 1.162500, 0.503125,
        0.081250, 0.106250, 0.318750, 0.787500, 0.793750, 0.212500, 0.503125, 1.275000),
        nrow = 8,
        byrow = TRUE
    )

    dimnames(A) <- list(ped_cross_ind@label, ped_cross_ind@label)
    expect_equal(unname(as.matrix(crossprod(LEst))), unname(as.matrix(A)), tolerance = 1e-6)
})

# TODO: Test if getL with gamma = chol(A)?


# Inverse relationship factor: getLInv ---------------------------------------

test_that("getLInv - Case 1: Without metafounders", {

  ped <- pedigree(
    sire  = c(NA, NA, 1, 1, 4, 5),
    dam   = c(NA, NA, 2, NA, 3, 2),
    label = 1:6
  )

  LInvEsp <- getLInv(ped)
  LInvExp <- matrix(data = c(
    1.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000,
    0.0000,  1.0000,  0.0000,  0.0000,  0.0000, 0.0000,
    -0.7071, -0.7071,  1.4142,  0.0000,  0.0000, 0.0000,
    -0.5774,  0.0000,  0.0000,  1.1547,  0.0000, 0.0000,
    0.0000,  0.0000, -0.7071, -0.7071,  1.4142, 0.0000,
    0.0000, -0.7303,  0.0000,  0.0000, -0.7303, 1.4606),
    byrow = TRUE, nrow = 6)

  expect_equal(unname(as.matrix(LInvEsp)), unname(as.matrix(LInvExp)), tolerance = 1e-4)
  expect_equal(unname(as.matrix(crossprod(LInvEsp))), unname(as.matrix(getAInv(ped))), tolerance = 1e-6)
})

test_that("getLInv - Case 2: Single metafounder pedigree", {

  ped_single <- pedigree(
    sire  = c(0, 1, 1, 2, 2, 4, 4),
    dam   = c(0, 1, 1, 3, 3, 5, 3),
    label = 1:7
  )

  gamma_single <- matrix(0.02)

  LInvEst <- getLInv(ped_single, gamma = gamma_single)
  Ai <- matrix(c(
    52.020200, -1.010100, -1.010100,  0.000000,  0.000000,  0.000000,  0.000000,
    -1.010100,  2.020200,  1.010100, -1.010100, -1.010100,  0.000000,  0.000000,
    -1.010100,  1.010100,  2.525250, -0.505051, -1.010100,  0.000000, -1.010100,
    0.000000, -1.010100, -0.505051,  3.030300,  0.505051, -1.010100, -1.010100,
    0.000000, -1.010100, -1.010100,  0.505051,  2.525250, -1.010100,  0.000000,
    0.000000,  0.000000,  0.000000, -1.010100, -1.010100,  2.020200,  0.000000,
    0.000000,  0.000000, -1.010100, -1.010100,  0.000000,  0.000000,  2.020200
    ), nrow = 7, byrow = TRUE)

    dimnames(LInvEst) <- list(ped_single@label, ped_single@label)
    expect_equal(unname(as.matrix(crossprod(LInvEst))), unname(as.matrix(Ai)), tolerance = 1e-6)
})

test_that("getLInv - Case 3: Two metafounders pedigree", {
  ped_multi <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = 1:8
  )

  gamma_multi <- matrix(c(0.1, 0.05, 0.05, 0.2), nrow = 2, byrow = TRUE)

  Ai <- matrix(c(
    12.481200, -2.857140, -1.052630,  0.000000,  0.000000,  0.000000,  0.000000,  0.000000,
    -2.857140,  6.825400,  0.000000, -1.111110,  0.000000,  0.000000,  0.000000,  0.000000,
    -1.052630,  0.000000,  2.133710,  1.081080, -1.081080, -1.081080,  0.000000,  0.000000,
    0.000000, -1.111110,  1.081080,  2.725530, -0.547748, -1.081080,  0.000000, -1.066670,
    0.000000,  0.000000, -1.081080, -0.547748,  3.208320,  0.512821, -1.025640, -1.066670,
    0.000000,  0.000000, -1.081080, -1.081080,  0.512821,  2.674980, -1.025640,  0.000000,
    0.000000,  0.000000,  0.000000,  0.000000, -1.025640, -1.025640,  2.051280,  0.000000,
    0.000000,  0.000000,  0.000000, -1.066670, -1.066670,  0.000000,  0.000000,  2.133330
  ), nrow = 8, byrow = TRUE)

  LInvEst <- getLInv(ped = ped_multi, gamma = gamma_multi)
  dimnames(LInvEst) <- list(ped_multi@label, ped_multi@label)
  expect_equal(unname(as.matrix(crossprod(LInvEst))), unname(as.matrix(Ai)), tolerance = 1e-5)

})

test_that("getLInv - Case 4: Two metafounders crosses between them", {

  ped_cross <- pedigree(
    sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = 1:8
  )

  gamma_multi <- matrix(c(0.1, 0.05, 0.05, 0.2), nrow = 2, byrow = TRUE)

  LInvEst <- getLInv(ped = ped_cross, gamma = gamma_multi)
  Ai <- matrix(c(
    12.751500, -2.586870, -1.052630, -0.540541,  0.000000,  0.000000,  0.000000,  0.000000,
    -2.586870,  5.984560,  0.000000, -0.540541,  0.000000,  0.000000,  0.000000,  0.000000,
    -1.052630,  0.000000,  2.091590,  1.038960, -1.038960, -1.038960,  0.000000,  0.000000,
    -0.540541, -0.540541,  1.038960,  2.636170, -0.522832, -1.038960,  0.000000, -1.032260,
    0.000000,  0.000000, -1.038960, -0.522832,  3.113530,  0.519481, -1.038960, -1.032260,
    0.000000,  0.000000, -1.038960, -1.038960,  0.519481,  2.597400, -1.038960,  0.000000,
    0.000000,  0.000000,  0.000000,  0.000000, -1.038960, -1.038960,  2.077920,  0.000000,
    0.000000,  0.000000,  0.000000, -1.032260, -1.032260,  0.000000,  0.000000,  2.064520
  ), nrow = 8, byrow = TRUE)

  dimnames(LInvEst) <- list(ped_cross@label, ped_cross@label)
  expect_equal(unname(as.matrix(crossprod(LInvEst))), unname(as.matrix(Ai)), tolerance = 1e-5)
})

test_that("getLInv - Case 5: Two metafounders crosses between metafounder and individual", {

  ped_cross_ind <- pedigree(
    sire  = c(0, 0, 1, 1, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 2, 6, 4),
    label = 1:8
  )

  gamma_multi <- matrix(c(0.1, 0.05, 0.05, 0.2), nrow =
     2, byrow = TRUE)

  LInvEst <- getLInv(ped = ped_cross_ind, gamma = gamma_multi)
  Ai <- matrix(c(
    12.751500, -2.586870, -1.052630, -0.540541,  0.000000,  0.000000,  0.000000,  0.000000,
    -2.586870,  6.348190,  0.363636, -0.540541,  0.000000, -0.727273,  0.000000,  0.000000,
    -1.052630,  0.363636,  1.935750,  0.519481, -1.038960, -0.727273,  0.000000,  0.000000,
    -0.540541, -0.540541,  0.519481,  2.116690, -0.522832,  0.000000,  0.000000, -1.032260,
    0.000000,  0.000000, -1.038960, -0.522832,  3.110180,  0.516129, -1.032260, -1.032260,
    0.000000, -0.727273, -0.727273,  0.000000,  0.516129,  1.970670, -1.032260,  0.000000,
    0.000000,  0.000000,  0.000000,  0.000000, -1.032260, -1.032260,  2.064520,  0.000000,
    0.000000,  0.000000,  0.000000, -1.032260, -1.032260,  0.000000,  0.000000,  2.064520
  ), nrow = 8, byrow = TRUE)

  dimnames(LInvEst) <- list(ped_cross_ind@label, ped_cross_ind@label)
  expect_equal(unname(as.matrix(crossprod(LInvEst))), unname(as.matrix(Ai)), tolerance = 1e-5)

})

# TODO: Test if getLInv with gamma = chol(AInv), this is not because something..
