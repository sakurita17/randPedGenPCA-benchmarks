# A1 only: benchmark infrastructure, not a replacement scientific algorithm.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
study_root <- normalizePath(file.path(dirname(script), "../.."))
smoke <- identical(Sys.getenv("PCA_SMOKE_TEST"), "1")
cfg <- list(scenario = if (smoke) "A1_small_validation" else "A1",
  n = if (smoke) 200L else 20000L,
  g = if (smoke) 100L else 10000L,
  markers = if (smoke) 80L else 50000L,
  generations = 10L, genotype_generations = 5L,
  generation_block_markers = if (smoke) 20L else 500L,
  repeats = 5L, simulation_seed = 100123L, pca_seed = 123L,
  rho = 5L, q = 4L, l = 20L, trace_vectors = 50L,
  centredH = FALSE, centred = "0.5", epsilon = 0.01,
  methods = c("cholesky", "reduced"),
  operator_tolerance = 1e-10, zero_tolerance = 1e-12,
  pca_tolerance = 1e-6, smoke_test = smoke)
study_home <- file.path(study_root, if (smoke) "smoke" else "study")
data_dir <- file.path(study_home, "data")
private_library <- file.path(study_root, "R-library",
  paste(R.version$major, strsplit(R.version$minor, "[.]")[[1]][1], sep = "."))
.libPaths(c(private_library, .libPaths()))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
for (key in c("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"))
  do.call(Sys.setenv, setNames(list("1"), key))
check_sources <- function() {
  manifest <- read.csv(file.path(study_root, "source_manifest.csv"))
  paths <- file.path(study_root, manifest$file)
  if (!all(file.exists(paths)) || !identical(unname(tools::md5sum(paths)), manifest$md5))
    stop("Frozen source integrity check failed. Preserve this attempt and use an unchanged bundle.")
}
check_sources()
check_packages <- function() {
  for (pkg in c("pedigreeTools", "randPedGenPCA")) {
    stopifnot(requireNamespace(pkg, quietly = TRUE))
    expected <- read.dcf(file.path(study_root, "packages", pkg, "DESCRIPTION"))[1, "Version"]
    stopifnot(as.character(packageVersion(pkg)) == expected,
      startsWith(normalizePath(find.package(pkg)), paste0(normalizePath(private_library), "/")))
  }
}
check_ready <- function() {
  stopifnot(file.exists(file.path(data_dir, "READY")),
    identical(cfg, readRDS(file.path(data_dir, "config.rds"))$config))
  manifest <- read.csv(file.path(data_dir, "datasets.csv"))
  stopifnot(identical(unname(tools::md5sum(file.path(data_dir, manifest$file))), manifest$md5))
  check_packages()
}
task_grid <- function(phase) {
  if (!phase %in% c("pilot", "full")) stop("Specify pilot or full.")
  data.frame(count = rep(cfg$g, if (phase == "pilot") 1L else cfg$repeats),
    replicate = seq_len(if (phase == "pilot") 1L else cfg$repeats))
}
task_path <- function(phase, task, attempt = "attempt1") {
  if (!grepl("^[A-Za-z0-9_-]+$", attempt)) stop("Invalid attempt label.")
  grid <- task_grid(phase)
  stopifnot(length(task) == 1L, !is.na(task), task >= 1L, task <= nrow(grid))
  file.path(study_home, "runs", phase, attempt, sprintf("g%d_rep%d", cfg$g, grid$replicate[task]))
}
relative_error <- function(reference, candidate) {
  reference <- as.matrix(reference); candidate <- as.matrix(candidate)
  stopifnot(identical(dim(reference), dim(candidate)),
    identical(dimnames(reference), dimnames(candidate)),
    all(is.finite(reference)), all(is.finite(candidate)))
  absolute <- norm(candidate - reference, "F"); denominator <- norm(reference, "F")
  data.frame(relative_error_fro = if (denominator == 0) NA_real_ else absolute / denominator,
    absolute_error_fro = absolute, pass = if (denominator == 0) absolute <= cfg$zero_tolerance else
      absolute / denominator <= cfg$operator_tolerance)
}
