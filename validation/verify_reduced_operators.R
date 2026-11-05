# Rscript validation/verify_reduced_operators.R NEW_OUTPUT_FOLDER [DATASET ...]
# Direct operator validation, distinct from timing or PCA-coordinate comparison.
args <- commandArgs(TRUE)
if (!length(args)) stop("Specify NEW_OUTPUT_FOLDER [DATASET ...]")
output <- args[1]
datasets <- if (length(args) > 1L) args[-1] else file.path(
  "eddie_results/followup_genotyped_20261031_182624_492600", c("data_g500.rds", "data_g4000.rds"))
if (file.exists(output)) stop("Use a new output folder: ", output)
# Fixed before results are observed. No absolute floor masks a nonzero reference.
relative_tolerance <- 1e-10
zero_reference_absolute_tolerance <- 1e-12
seeds <- c(123L, 124L, 125L)
dir.create(output, recursive = TRUE)
output <- normalizePath(output)
ns <- asNamespace("pedigreeTools")
pc_ns <- asNamespace("randPedGenPCA")
current_masuda <- get("implicitMasuda", ns)
load_reference <- function(folder) {
  env <- new.env(parent = ns)
  for (file in c("utils.R", "genomic.R"))
    sys.source(file.path(folder, "R", file), envir = env)
  env
}
original <- load_reference("archive/optimization_20261105/reference/pedigreeTools")
full <- load_reference("archive/optimization_OPT002_20261105/reference/pedigreeTools")
saveRDS(list(relative_tolerance = relative_tolerance,
  zero_reference_absolute_tolerance = zero_reference_absolute_tolerance,
  seeds = seeds, rng_kind = RNGkind(), dense_reference_max_n = 200L,
  original_reference_commit = "3d8914d37fbe56fa82d58fab4dad72fe67799f6e",
  cached_full_reference_commit = "2977ee94e68004d0b046c7c6a50fdf500dc6deb6",
  current_dependency_version = as.character(packageVersion("pedigreeTools")),
  current_PCA_version = as.character(packageVersion("randPedGenPCA"))),
  file.path(output, "protocol.rds"))
writeLines(capture.output(sessionInfo()), file.path(output, "session_info.txt"))

probes <- function(n, ids, seed) {
  set.seed(seed)
  gaussian <- matrix(rnorm(n * 20L), n, 20L)
  coordinate <- matrix(0, n, 2L)
  coordinate[1, 1] <- 1; coordinate[n, 2] <- 1
  out <- list(gaussian_1 = matrix(rnorm(n), n, 1L), gaussian_20 = gaussian,
    rademacher_17 = matrix(sample(c(-1, 1), n * 17L, replace = TRUE), n, 17L),
    ones = matrix(1, n, 1L), zero = matrix(0, n, 1L),
    scaled_gaussian_20 = gaussian * 1e-8, coordinates = coordinate)
  lapply(out, function(X) {dimnames(X) <- list(ids, paste0("v", seq_len(ncol(X)))); X})
}
center <- function(X) sweep(as.matrix(X), 2L, colMeans(X), `-`)
metrics <- function(reference, candidate) {
  reference <- as.matrix(reference); candidate <- as.matrix(candidate)
  stopifnot(identical(dim(reference), dim(candidate)),
            identical(dimnames(reference), dimnames(candidate)),
            all(is.finite(reference)), all(is.finite(candidate)))
  norm_reference <- norm(reference, "F")
  absolute <- norm(candidate - reference, "F")
  relative <- if (norm_reference == 0) NA_real_ else absolute / norm_reference
  data.frame(reference_norm_fro = norm_reference, absolute_error_fro = absolute,
    relative_error_fro = relative, zero_reference = norm_reference == 0,
    pass = if (norm_reference == 0) absolute <= zero_reference_absolute_tolerance else relative <= relative_tolerance)
}
results <- list(); structures <- list()
add <- function(case, operator, comparison, seed, kind, X, reference, candidate) {
  results[[length(results) + 1L]] <<- cbind(data.frame(case = case, operator = operator,
    comparison = comparison, seed = seed, probe = kind, rhs_columns = ncol(X)), metrics(reference, candidate))
  write.csv(do.call(rbind, results), file.path(output, "operator_errors.csv"), row.names = FALSE)
}

verify_case <- function(data, name, dense = FALSE) {
  cat("Checking", name, ":", data$n, "individuals;", nrow(data$M), "genotyped\n")
  dir <- file.path(output, name); dir.create(dir)
  Li <- pedigreeTools::getLInv(data$ped)
  ids <- rownames(Li); genotyped <- rownames(data$M)
  non_genotyped <- setdiff(ids, genotyped)
  reference_cache <- full$prepareMasuda(Li, genotyped)
  input <- get("inputHx", pc_ns)(Li, data$M)
  make_operator <- get("makeHxOperator", pc_ns)
  actual_H <- make_operator(input, FALSE, "0.5", NULL, 0.01, TRUE, 1000L)
  actual_CHC <- make_operator(input, TRUE, "0.5", NULL, 0.01, TRUE, 1000L)
  reduced_cache <- attr(actual_H, "masuda")
  stopifnot(identical(reduced_cache$method, "reduced"),
            identical(attr(actual_CHC, "masuda")$method, "reduced"))
  kept <- rownames(reduced_cache$work_Li); dropped <- setdiff(ids, kept)
  cross_block_nnz <- Matrix::nnzero(Li[kept, dropped, drop = FALSE])
  upper_nnz <- Matrix::nnzero(Matrix::triu(Li, 1L))
  min_diagonal <- min(abs(Matrix::diag(Li)))
  stopifnot(cross_block_nnz == 0, upper_nnz == 0, is.finite(min_diagonal), min_diagonal > 0,
            all(genotyped %in% kept))
  structures[[length(structures) + 1L]] <<- data.frame(case = name, n = data$n,
    genotyped = length(genotyped), retained = length(kept), dropped = length(dropped),
    factor_outside_closure_nnz = cross_block_nnz, factor_upper_nnz = upper_nnz,
    min_abs_factor_diagonal = min_diagonal, all_genotyped_retained = TRUE)
  write.csv(do.call(rbind, structures), file.path(output, "structure_checks.csv"), row.names = FALSE)
  saveRDS(list(kept = kept, dropped = dropped), file.path(dir, "retained_ids.rds"))
  apply_Agg <- function(Y) {
    embedded <- matrix(0, nrow(Li), ncol(Y), dimnames = list(ids, colnames(Y)))
    embedded[genotyped, ] <- Y
    as.matrix(full$oraculumLi(Li, embedded))[genotyped, , drop = FALSE]
  }
  apply_H <- function(env, cache, X) as.matrix(env$getHx(Li = Li, M = data$M, X = X,
    genotyped = genotyped, non_genotyped = non_genotyped, centred = "0.5", epsilon = 0.01,
    masuda = cache))
  if (dense) {
    stopifnot(data$n <= 200L)
    A <- as.matrix(pedigreeTools::getA(data$ped))
    Agg <- A[genotyped, genotyped, drop = FALSE]
    Z <- data$M - 1
    G <- tcrossprod(Z) / (0.5 * ncol(Z)) + diag(0.01, nrow(Z))
    W <- solve(Agg, A[genotyped, , drop = FALSE])
    H <- A + t(W) %*% (G - Agg) %*% W
    dimnames(H) <- list(ids, ids)
  }
  for (seed in seeds) {
    Gprobes <- probes(length(genotyped), genotyped, seed)
    Hprobes <- probes(length(ids), ids, seed + 100000L)
    saveRDS(list(seed = seed, genotype_probes = Gprobes, pedigree_probes = Hprobes),
            file.path(dir, paste0("probes_", seed, ".rds")), compress = FALSE)
    for (kind in names(Gprobes)) {
      Xg <- Gprobes[[kind]]; X <- Hprobes[[kind]]
      Yoriginal <- as.matrix(full$implicitMasuda(Xg, Li, genotyped, masuda = reference_cache))
      Yreduced <- as.matrix(current_masuda(Xg, Li, genotyped, masuda = reduced_cache))
      add(name, "A_gg_inverse_X", "reduced_vs_frozen_full", seed, kind, Xg, Yoriginal, Yreduced)
      add(name, "A_gg_Y_equals_X", "full_equation_residual", seed, kind, Xg, Xg, apply_Agg(Yoriginal))
      add(name, "A_gg_Y_equals_X", "reduced_equation_residual", seed, kind, Xg, Xg, apply_Agg(Yreduced))
      HXoriginal <- apply_H(full, reference_cache, X)
      HXreduced <- as.matrix(actual_H(X))
      add(name, "H_X", "reduced_vs_frozen_full", seed, kind, X, HXoriginal, HXreduced)
      CX <- center(X)
      CHCoriginal <- center(apply_H(full, reference_cache, CX))
      CHCreduced <- as.matrix(actual_CHC(X))
      add(name, "C_H_C_X", "reduced_vs_frozen_full", seed, kind, X, CHCoriginal, CHCreduced)
      if (dense) {
        expected_Y <- solve(Agg, Xg)
        add(name, "A_gg_inverse_X", "full_vs_independent_dense", seed, kind, Xg, expected_Y, Yoriginal)
        add(name, "A_gg_inverse_X", "reduced_vs_independent_dense", seed, kind, Xg, expected_Y, Yreduced)
        add(name, "H_X", "full_vs_independent_dense", seed, kind, X, H %*% X, HXoriginal)
        add(name, "H_X", "reduced_vs_independent_dense", seed, kind, X, H %*% X, HXreduced)
        add(name, "C_H_C_X", "full_vs_independent_dense", seed, kind, X, center(H %*% CX), CHCoriginal)
        add(name, "C_H_C_X", "reduced_vs_independent_dense", seed, kind, X, center(H %*% CX), CHCreduced)
      }
      # A representative untouched pre-cache baseline also checks the frozen
      # cached full-system reference. Avoid refactorizing it for every probe.
      if (seed == seeds[1] && kind == "gaussian_20") {
        legacy_Y <- as.matrix(original$implicitMasuda(Xg, Li, genotyped))
        legacy_HX <- as.matrix(original$getHx(Li = Li, M = data$M, X = X,
          genotyped = genotyped, non_genotyped = non_genotyped, centred = "0.5", epsilon = 0.01))
        add(name, "A_gg_inverse_X", "cached_full_vs_untouched_original", seed, kind, Xg, legacy_Y, Yoriginal)
        add(name, "H_X", "cached_full_vs_untouched_original", seed, kind, X, legacy_HX, HXoriginal)
        saveRDS(list(Xg = Xg, X = X, Yoriginal = legacy_Y, Yreduced = Yreduced,
          HXoriginal = legacy_HX, HXreduced = HXreduced), file.path(dir, "representative_products.rds"), compress = FALSE)
      }
    }
  }
  cat("Finished", name, "\n")
}

# Small independent dense references only; marker values are algebraic test data.
set.seed(123)
sire <- dam <- rep(NA_character_, 80)
for (generation in 2:4) {
  current <- ((generation - 1L) * 20L + 1L):(generation * 20L)
  previous <- ((generation - 2L) * 20L + 1L):((generation - 1L) * 20L)
  sire[current] <- as.character(sample(previous[1:10], 20, replace = TRUE))
  dam[current] <- as.character(sample(previous[11:20], 20, replace = TRUE))
}
ped <- pedigreeTools::pedigree(sire, dam, as.character(1:80))
small <- function(ids) list(ped = ped, n = 80L, M = matrix(rbinom(length(ids) * 40L, 2, 0.35),
  length(ids), 40L, dimnames = list(as.character(ids), paste0("m", 1:40))))
fixtures <- list(small_last_generation = small(69:80), small_reordered = small(80:69),
                 small_founders = small(1:5), small_all_genotyped = small(1:80))
saveRDS(fixtures, file.path(output, "small_fixtures.rds"))
for (name in names(fixtures)) verify_case(fixtures[[name]], name, dense = TRUE)
for (file in datasets) {
  data <- readRDS(file)
  verify_case(data, paste0("n", data$n, "_g", nrow(data$M)), dense = FALSE)
}
all <- do.call(rbind, results)
summary <- do.call(rbind, lapply(split(all, interaction(all$case, all$operator, all$comparison, drop = TRUE)), function(rows) {
  data.frame(case = rows$case[1], operator = rows$operator[1], comparison = rows$comparison[1],
    tests = nrow(rows), max_relative_error_fro = if (any(!is.na(rows$relative_error_fro))) max(rows$relative_error_fro, na.rm = TRUE) else NA_real_,
    max_absolute_error_fro = max(rows$absolute_error_fro), zero_reference_tests = sum(rows$zero_reference),
    all_pass = all(rows$pass))
}))
rownames(summary) <- NULL
write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
if (!all(all$pass)) stop("Operator verification failed; inspect operator_errors.csv. Tolerances were not relaxed.")
cat("All", nrow(all), "operator/equation checks passed the predeclared tolerances.\n")
cat("Reports:", output, "\n")
