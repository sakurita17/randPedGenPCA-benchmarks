source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "common.R"))
if (file.exists(file.path(data_dir, "READY"))) { check_ready(); cat("Data already verified.\n"); quit(status = 0) }
if (dir.exists(data_dir)) stop("Incomplete preparation exists. Preserve it and use a fresh extracted bundle directory.")
dir.create(data_dir, recursive = TRUE)
saveRDS(list(config = cfg, started = Sys.time(), hostname = Sys.info()[["nodename"]]),
  file.path(data_dir, "config.rds"))
dir.create(private_library, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(private_library, .libPaths()))
missing <- c("MASS", "Matrix", "Rcpp", "spam", "ggplot2")
missing <- missing[!vapply(missing, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing dependencies: ", paste(missing, collapse = ", "))
for (pkg in c("pedigreeTools", "randPedGenPCA")) {
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--clean", "--with-keep.source",
    "-l", shQuote(private_library), shQuote(file.path(study_root, "packages", pkg))))
  if (status != 0L) stop("Frozen package installation failed: ", pkg)
}
check_packages()
Sys.setenv(R_LIBS_USER = paste(.libPaths(), collapse = .Platform$path.sep))
# Conservative planning allowance, not a measured peak and not a general bound
# on sparse factor fill-in. The real pilot will establish feasibility.
estimate <- data.frame(component = c("integer_input", "double_input_equivalent", "working_allowance"),
  estimated_gib = c(4, 8, 64) * as.double(cfg$g) * cfg$markers / 1024^3)
write.csv(estimate, file.path(data_dir, "memory_plan.csv"), row.names = FALSE)
budget <- as.numeric(Sys.getenv("PCA_MEMORY_BUDGET_GIB", "56"))
if (!is.finite(budget) || budget <= 0) stop("Invalid PCA_MEMORY_BUDGET_GIB.")
if (max(estimate$estimated_gib) > budget) {
  writeLines("NOT_RUN_RESOURCE_LIMIT: planned working allowance exceeds configured budget.",
    file.path(data_dir, "NOT_RUN_RESOURCE_LIMIT"))
  stop("Resource planning gate rejected this preparation.")
}
if (file.exists("/proc/meminfo")) {
  info <- readLines("/proc/meminfo")
  writeLines(info, file.path(data_dir, "node_meminfo.txt"))
  available <- grep("^MemAvailable:", info, value = TRUE)
  if (length(available) == 1L) {
    available_gib <- as.numeric(sub("^MemAvailable:\\s*([0-9]+).*$", "\\1", available)) / 1024^2
    if (available_gib < max(estimate$estimated_gib)) {
      writeLines("NOT_RUN_RESOURCE_LIMIT: node MemAvailable is below the planned working allowance.",
        file.path(data_dir, "NOT_RUN_RESOURCE_LIMIT"))
      stop("Insufficient currently available node RAM for the planning allowance.")
    }
  }
}
source(file.path(study_root, "validation/eddie_scalability/simulate.R"))
simulation <- system.time(data <- simulate_a1(cfg))[["elapsed"]]
data$simulation_sec <- simulation
target <- file.path(data_dir, sprintf("data_g%d.rds", cfg$g))
serialization <- system.time(saveRDS(data, target, compress = FALSE))[["elapsed"]]
write.csv(data.frame(file = basename(target), n = cfg$n, genotyped = cfg$g, markers = cfg$markers,
  md5 = unname(tools::md5sum(target)), simulation_sec = simulation,
  serialization_sec = serialization), file.path(data_dir, "datasets.csv"), row.names = FALSE)
write.csv(data.frame(id = rownames(data$M)), file.path(data_dir, "genotyped_ids.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(data_dir, "session_info.txt"))
check_sources()
writeLines("Data prepared once. Small explicit validation is still required.", file.path(data_dir, "READY"))
cat("READY:", data_dir, "\n")
