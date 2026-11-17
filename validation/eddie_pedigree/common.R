# Experiment A extension. Uses the frozen A1 library and genotype file read-only.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
study_root <- normalizePath(file.path(dirname(script), "../.."))
smoke <- identical(Sys.getenv("PCA_SMOKE_TEST"), "1")
study_home <- file.path(study_root, if (smoke) "smoke" else "study")
data_dir <- file.path(study_home, "data")
scenario_sizes <- if (smoke) c(400L, 600L, 1000L) else c(50000L, 100000L, 250000L, 500000L, 750000L, 1000000L)
base_root <- Sys.getenv("PCA_BASE_ROOT", file.path(dirname(study_root), "eddie_A1_n20k_g10k_m50k_20261116"))
reference_file <- file.path(data_dir, "reference.rds")
if (file.exists(reference_file)) base_root <- readRDS(reference_file)$base_root
base_root <- normalizePath(base_root, mustWork = TRUE)
base_home <- file.path(base_root, if (smoke) "smoke" else "study")
private_library <- file.path(base_root, "R-library", paste(R.version$major,
  strsplit(R.version$minor, "[.]")[[1]][1], sep = "."))
.libPaths(c(private_library, .libPaths()))
for (key in c("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"))
  do.call(Sys.setenv, setNames(list("1"), key))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
scenario_n <- as.integer(Sys.getenv("PCA_CASE_N", scenario_sizes[1]))
stopifnot(scenario_n %in% scenario_sizes)
cfg <- list(scenario = paste0("A", match(scenario_n, scenario_sizes) + 1L), n = scenario_n,
  g = if (smoke) 100L else 10000L, markers = if (smoke) 80L else 50000L,
  base_n = if (smoke) 200L else 20000L, extension_cohort = if (smoke) 200L else 20000L,
  extension_seed = 200123L, repeats = 5L, pca_seed = 123L,
  rho = 5L, q = 4L, l = 20L, trace_vectors = 50L, centredH = FALSE,
  methods = c("cholesky", "reduced"), operator_tolerance = 1e-10,
  zero_tolerance = 1e-12, pca_tolerance = 1e-6, smoke_test = smoke)
scenario_name <- function(n) {
  i <- match(n, scenario_sizes)
  label <- if (smoke) as.character(n) else if (n == 1000000L) "1m" else paste0(n / 1000L, "k")
  sprintf("%02d_A%d_n%s_g%s_m%s_20261117", i + 1L, i + 1L, label,
    if (smoke) "100" else "10k", if (smoke) "80" else "50k")
}
case_home <- file.path(study_home, "experiments", scenario_name(cfg$n))
check_sources <- function() {
  x <- read.csv(file.path(study_root, "source_manifest.csv"))
  p <- file.path(study_root, x$file)
  stopifnot(all(file.exists(p)), identical(unname(tools::md5sum(p)), x$md5))
}
check_sources()
check_packages <- function() {
  expected <- read.csv(file.path(study_root, "base_package_sources.csv"))
  paths <- file.path(base_root, expected$file)
  stopifnot(all(file.exists(paths)), identical(unname(tools::md5sum(paths)), expected$md5))
  for (pkg in c("pedigreeTools", "randPedGenPCA")) {
    stopifnot(requireNamespace(pkg, quietly = TRUE),
      startsWith(normalizePath(find.package(pkg)), paste0(normalizePath(private_library), "/")),
      as.character(packageVersion(pkg)) == read.dcf(file.path(base_root,"packages",pkg,"DESCRIPTION"))[1,"Version"])
  }
  # Once frozen by preparation, also verify the actual installed library files.
  p <- file.path(data_dir, "installed_library_files.csv")
  if (file.exists(p)) {
    x <- read.csv(p); stopifnot(identical(unname(tools::md5sum(x$file)), x$md5))
  }
}
check_ready <- function() {
  stopifnot(file.exists(file.path(data_dir, "READY")))
  ref <- readRDS(reference_file)
  stopifnot(ref$base_n == cfg$base_n, ref$g == cfg$g, ref$markers == cfg$markers,
    identical(unname(tools::md5sum(ref$data_file)), ref$data_md5))
  x <- read.csv(file.path(data_dir, "pedigrees.csv"))
  row <- x[x$n == cfg$n, ]; stopifnot(nrow(row) == 1L,
    identical(unname(tools::md5sum(file.path(study_home, row$file))), row$md5))
  check_packages()
}
load_data <- function(n = cfg$n) {
  ref <- readRDS(reference_file)
  x <- read.csv(file.path(data_dir, "pedigrees.csv")); row <- x[x$n == n, ]
  stopifnot(nrow(row) == 1L)
  data <- readRDS(ref$data_file)
  data$ped <- readRDS(file.path(study_home, row$file)); data$n <- n
  stopifnot(length(data$ped@label) == n, nrow(data$M) == cfg$g, ncol(data$M) == cfg$markers)
  data
}
task_grid <- function(phase) {
  stopifnot(phase == "full")
  data.frame(count = rep(cfg$g, cfg$repeats), replicate = seq_len(cfg$repeats))
}
task_path <- function(phase, task, attempt = "attempt1") {
  stopifnot(grepl("^[A-Za-z0-9_-]+$", attempt), phase == "full", task %in% seq_len(cfg$repeats))
  file.path(case_home, "runs", phase, attempt, sprintf("g%d_rep%d", cfg$g, task))
}
predecessor_check <- function(attempt) {
  i <- match(cfg$n,scenario_sizes)
  if (i>1L) {
    previous <- file.path(study_home,"experiments",scenario_name(scenario_sizes[i-1L]),"runs/full",attempt)
    if (!file.exists(file.path(previous,"CASE_PASSED")))
      stop("Previous scenario did not pass. Preserve logs; do not claim later scenarios ran.")
  }
}
relative_error <- function(reference, candidate) {
  reference <- as.matrix(reference); candidate <- as.matrix(candidate)
  stopifnot(identical(dim(reference),dim(candidate)), identical(dimnames(reference),dimnames(candidate)),
    all(is.finite(reference)), all(is.finite(candidate)))
  absolute <- norm(candidate-reference,"F"); denominator <- norm(reference,"F")
  data.frame(relative_error_fro=if (denominator == 0) NA_real_ else absolute/denominator,
    absolute_error_fro=absolute, pass=if (denominator == 0) absolute <= cfg$zero_tolerance else
      absolute/denominator <= cfg$operator_tolerance)
}
resource_check <- function(output) {
  # Planning heuristic only: not an upper bound on sparse factor fill-in.
  planned_gib <- (64 * as.double(cfg$g) * cfg$markers + 64 * as.double(cfg$n) * cfg$l + 512 * as.double(cfg$n)) / 1024^3
  budget <- as.numeric(Sys.getenv("PCA_MEMORY_BUDGET_GIB", "56"))
  available <- Inf
  if (file.exists("/proc/meminfo")) {
    info <- readLines("/proc/meminfo"); writeLines(info,file.path(output,"node_meminfo.txt"))
    line <- grep("^MemAvailable:",info,value=TRUE)
    if (length(line)==1L) available <- as.numeric(sub("^MemAvailable:\\s*([0-9]+).*$","\\1",line))/1024^2
  }
  write.csv(data.frame(n=cfg$n,g=cfg$g,markers=cfg$markers,planned_gib=planned_gib,
    budget_gib=budget,available_node_gib=available),file.path(output,"memory_plan.csv"),row.names=FALSE)
  if (!is.finite(budget) || budget <= 0 || planned_gib > budget || planned_gib > available) {
    writeLines("NOT_RUN_RESOURCE_LIMIT: working allowance exceeds budget or available node RAM.",
      file.path(output,"NOT_RUN_RESOURCE_LIMIT"))
    stop("Resource planning gate failed. No measured performance is claimed.")
  }
}
