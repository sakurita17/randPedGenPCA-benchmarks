# Shared configuration and integrity checks for the frozen Eddie study.
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
study_root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), "../.."))
smoke <- identical(Sys.getenv("PCA_SMOKE_TEST"), "1")
cfg <- list(n = if (smoke) 400L else 100000L,
  markers = if (smoke) 40L else 1000L, generations = 10L, genotype_generations = 6L,
  counts = if (smoke) c(2L, 4L, 8L, 16L, 40L, 80L, 160L, 240L) else
    c(500L, 1000L, 2000L, 4000L, 10000L, 20000L, 40000L, 60000L),
  repeats = 3L, simulation_seed = 100123L, subset_seed = 123L, pca_seed = 123L,
  rho = 5L, q = 4L, l = 20L, trace_vectors = if (smoke) 10L else 50L,
  centredH = FALSE, operator_tolerance = 1e-10, zero_tolerance = 1e-12,
  pca_tolerance = 1e-6, methods = c("cholesky", "reduced"), smoke_test = smoke,
  population_policy="reuse_saved_pedigree_and_original_genotypes_via_verified_replay")
study_home <- file.path(study_root, if (smoke) "smoke" else "study")
data_dir <- file.path(study_home, "data")
private_library <- file.path(study_root, "R-library", paste(R.version$major, strsplit(R.version$minor, "[.]")[[1]][1], sep = "."))
.libPaths(c(private_library, .libPaths()))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
for (name in c("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"))
  do.call(Sys.setenv, setNames(list("1"), name))
Sys.setenv(LC_ALL = "C")
check_sources <- function() {
  manifest <- read.csv(file.path(study_root, "source_manifest.csv"), stringsAsFactors = FALSE)
  paths <- file.path(study_root, manifest$file)
  if (!all(file.exists(paths)) || !identical(unname(tools::md5sum(paths)), manifest$md5))
    stop("Frozen source integrity check failed. Use an unchanged bundle.")
}
check_sources()
check_ready <- function() {
  if (!file.exists(file.path(data_dir, "READY"))) stop("Population preparation did not finish; inspect pca100_prepare output.")
  stopifnot(identical(cfg, readRDS(file.path(data_dir, "config.rds"))))
}
task_grid <- function(phase) {
  if (phase == "pilot") data.frame(count = cfg$counts[c(1L, length(cfg$counts))], replicate = 1L)
  else if (phase == "full") expand.grid(count = cfg$counts, replicate = seq_len(cfg$repeats))
  else stop("Phase must be pilot or full.")
}
task_path <- function(phase, task, attempt = "attempt1") {
  if (!grepl("^[A-Za-z0-9_-]+$", attempt)) stop("Invalid attempt label.")
  row <- task_grid(phase)[task, ]
  file.path(study_home, "runs", phase, attempt, sprintf("g%d_rep%d", row$count, row$replicate))
}
relative_error <- function(reference, candidate) {
  # These are small-width product blocks, never pedigree coefficient matrices.
  reference <- as.matrix(reference); candidate <- as.matrix(candidate)
  stopifnot(identical(dim(reference), dim(candidate)), identical(dimnames(reference),dimnames(candidate)),
    all(is.finite(reference)), all(is.finite(candidate)))
  denominator <- norm(reference, "F"); absolute <- norm(candidate - reference, "F")
  data.frame(relative_error_fro = if (denominator == 0) NA_real_ else absolute / denominator,
    absolute_error_fro = absolute, pass = if (denominator == 0) absolute <= cfg$zero_tolerance else
      absolute / denominator <= cfg$operator_tolerance)
}
