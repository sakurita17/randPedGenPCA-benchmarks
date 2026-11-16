# Dense reference ONLY for a fixed 200-animal fixture, never the A1 population.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "common.R"))
check_ready()
dest <- file.path(study_home, "validation")
if (dir.exists(dest)) stop("Validation output exists; preserve it and inspect its status.")
dir.create(dest)
source(file.path(study_root, "validation/eddie_scalability/simulate.R"))
small <- cfg; small$n <- 200L; small$g <- 100L; small$markers <- 80L
small$generation_block_markers <- 20L
data <- simulate_a1(small)
A <- as.matrix(pedigreeTools::getA(data$ped))
Z <- data$M - 1
G <- tcrossprod(Z) / (ncol(Z) / 2) + diag(cfg$epsilon, nrow(Z))
g <- rownames(data$M); Agg <- A[g, g, drop = FALSE]
W <- solve(Agg, A[g, , drop = FALSE])
H <- A + t(W) %*% (G - Agg) %*% W
Li <- pedigreeTools::getLInv(data$ped)
input <- get("inputHx", asNamespace("randPedGenPCA"))(Li, data$M)
make_op <- get("makeHxOperator", asNamespace("randPedGenPCA"))
results <- list()
for (seed in c(123L, 124L, 125L)) {
  set.seed(seed)
  Xg <- matrix(rnorm(length(g) * 3L), length(g), 3L,
    dimnames = list(g, paste0("v", 1:3)))
  X <- matrix(rnorm(nrow(Li) * 3L), nrow(Li), 3L,
    dimnames = list(rownames(Li), paste0("v", 1:3)))
  for (method in cfg$methods) {
    op <- make_op(input, FALSE, "0.5", NULL, cfg$epsilon, TRUE, 1000L, solver = method)
    cache <- attr(op, "masuda")
    Y <- pedigreeTools:::implicitMasuda(Xg, Li, g, masuda = cache)
    for (operator in c("A_gg_inverse_X", "H_X")) {
      reference <- if (operator == "A_gg_inverse_X") solve(Agg, Xg) else H %*% X
      candidate <- if (operator == "A_gg_inverse_X") Y else op(X)
      results[[length(results) + 1L]] <- cbind(data.frame(seed = seed, method = method,
        operator = operator), relative_error(reference, candidate))
    }
  }
}
results <- do.call(rbind, results)
write.csv(results, file.path(dest, "dense_operator_checks.csv"), row.names = FALSE)
saveRDS(list(config = small, data = data, A = A, H = H), file.path(dest, "fixture.rds"))
if (!all(results$pass)) stop("Small explicit-reference validation failed.")
writeLines("Small explicit Masuda and H operator checks passed.", file.path(study_home, "VALIDATED"))
cat("VALIDATED:", nrow(results), "explicit-reference checks passed.\n")
