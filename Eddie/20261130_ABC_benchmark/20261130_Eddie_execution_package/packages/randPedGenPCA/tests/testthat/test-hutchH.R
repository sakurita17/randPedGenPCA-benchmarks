library(pedigreeTools)

# ── Build explicit H once ─────────────────────────────────────────────────────

H_05 <- as.matrix(pedigreeTools::getH(ped26, M26, centred = "0.5",    epsilon = 1e-12))
H_ob <- as.matrix(pedigreeTools::getH(ped26, M26, centred = "observed", epsilon = 1e-12))

trace_05 <- sum(diag(H_05))
trace_ob <- sum(diag(H_ob))


# ── Output type ───────────────────────────────────────────────────────────────

test_that("hutchH returns a single numeric with a 'centred' attribute", {
  pkg <- load_pkg_env()
  set.seed(1)
  est <- pkg$hutchH(ped26, M26, numVectors = 20L, centred = "0.5", epsilon = 1e-12)

  expect_true(is.numeric(est))
  expect_length(est, 1L)
  expect_identical(attr(est, "centred"), "0.5")
})


# ── Trace estimation accuracy ─────────────────────────────────────────────────
# Hutch++ is a randomized estimator — run several seeds and check the mean.

test_that("hutchH mean estimate is within 5% of trace(H) with centred='0.5'", {
  pkg <- load_pkg_env()

  estimates <- vapply(seq_len(10L), function(i) {
    set.seed(100L + i)
    as.numeric(pkg$hutchH(
      ped26, M26,
      numVectors = 60L, sketchFrac = 2 / 3,
      centred    = "0.5",
      epsilon    = 1e-12
    ))
  }, numeric(1L))

  rel_err <- abs(mean(estimates) - trace_05) / abs(trace_05)
  expect_lt(rel_err, 0.05)
})

test_that("hutchH mean estimate is within 5% of trace(H) with centred='observed'", {
  pkg <- load_pkg_env()

  estimates <- vapply(seq_len(10L), function(i) {
    set.seed(200L + i)
    as.numeric(pkg$hutchH(
      ped26, M26,
      numVectors = 60L, sketchFrac = 2 / 3,
      centred    = "observed",
      epsilon    = 1e-12
    ))
  }, numeric(1L))

  rel_err <- abs(mean(estimates) - trace_ob) / abs(trace_ob)
  expect_lt(rel_err, 0.05)
})

test_that("hutchH with Li matrix gives same mean as hutchH with pedigree", {
  pkg  <- load_pkg_env()
  Li26 <- pedigreeTools::getLInv(ped26)

  seeds <- 1L:5L
  est_ped <- vapply(seeds, function(s) {
    set.seed(s); as.numeric(pkg$hutchH(ped26, M26, numVectors = 40L,
                                       centred = "0.5", epsilon = 1e-12))
  }, numeric(1L))
  est_Li  <- vapply(seeds, function(s) {
    set.seed(s); as.numeric(pkg$hutchH(Li26,  M26, numVectors = 40L,
                                       centred = "0.5", epsilon = 1e-12))
  }, numeric(1L))

  # Same seed → same random draws → identical results
  expect_equal(est_ped, est_Li, tolerance = 1e-10)
})


# ── Input validation ──────────────────────────────────────────────────────────

test_that("hutchH stops on invalid numVectors or sketchFrac", {
  pkg <- load_pkg_env()

  expect_error(
    pkg$hutchH(ped26, M26, numVectors = 1L),
    "numVectors must be.*greater than or equal to 2"
  )
  expect_error(
    pkg$hutchH(ped26, M26, numVectors = 10L, sketchFrac = 0),
    "sketchFrac must be.*between 0 and 1"
  )
  expect_error(
    pkg$hutchH(ped26, M26, numVectors = 10L, sketchFrac = 1),
    "sketchFrac must be.*between 0 and 1"
  )
})
