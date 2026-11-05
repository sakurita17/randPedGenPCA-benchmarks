# Rscript validation/compare_pca_versions.R DATASET REF_ROOT REF_LIBRARY NEW_ROOT NEW_LIBRARY OUTPUT [REPEATS CENTER SEED]
# Reuses saved data. Measures fresh, alternating R processes without a profiler.
args <- commandArgs(TRUE)
if (length(args) < 6L) stop("Specify DATASET REF_ROOT REF_LIBRARY NEW_ROOT NEW_LIBRARY OUTPUT [REPEATS CENTER SEED]")
dataset <- normalizePath(args[1], mustWork = TRUE)
roots <- setNames(vapply(args[c(2, 4)], normalizePath, character(1), mustWork = TRUE), c("reference", "candidate"))
libs <- setNames(vapply(args[c(3, 5)], normalizePath, character(1), mustWork = TRUE), names(roots))
output <- args[6]
repeats <- if (length(args) >= 7L) as.integer(args[7]) else 3L
center <- if (length(args) >= 8L) as.logical(args[8]) else FALSE
seed <- if (length(args) >= 9L) as.integer(args[9]) else 123L
stopifnot(repeats >= 1L, !is.na(center), seed > 0L)
if (file.exists(output)) stop("Output folder must be new: ", output)
worker <- normalizePath("validation/measure_pca.R", mustWork = TRUE)
dir.create(output, recursive = TRUE)
output <- normalizePath(output)
source_files <- unlist(lapply(roots, function(root)
  file.path(root, "R", c("utils.R", "rhpca.R", "hutchH.R"))), use.names = FALSE)
before_hashes <- tools::md5sum(c(dataset, source_files))
write.csv(data.frame(file = names(before_hashes), md5 = unname(before_hashes)),
          file.path(output, "input_source_md5.csv"), row.names = FALSE)
write.csv(data.frame(version = names(roots), root = unname(roots), library = unname(libs)),
          file.path(output, "versions.csv"), row.names = FALSE)
mac <- identical(Sys.info()[["sysname"]], "Darwin")
time_bin <- "/usr/bin/time"
if (!file.exists(time_bin)) stop("/usr/bin/time is required to measure peak process RSS.")
rows <- list()
for (rep in seq_len(repeats)) {
  versions <- if (rep %% 2L) names(roots) else rev(names(roots))
  for (version in versions) {
    run_dir <- file.path(output, paste0(version, "_", rep))
    command <- c(if (mac) "-l" else "-v", shQuote(file.path(R.home("bin"), "Rscript")),
      shQuote(worker), shQuote(dataset), shQuote(roots[[version]]), shQuote(run_dir),
      as.character(center), as.character(seed))
    env <- c(paste0("R_LIBS=", shQuote(libs[[version]])), "OMP_NUM_THREADS=1",
      "MKL_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "VECLIB_MAXIMUM_THREADS=1")
    wall <- system.time(log <- suppressWarnings(system2(time_bin, command,
      stdout = TRUE, stderr = TRUE, env = env)))[["elapsed"]]
    writeLines(log, paste0(run_dir, ".log"))
    if (!is.null(attr(log, "status"))) stop("Measurement failed; see ", run_dir, ".log")
    rss_line <- grep("maximum resident set size", log, value = TRUE, ignore.case = TRUE)
    if (!length(rss_line)) stop("Peak RSS missing in ", run_dir, ".log")
    rss <- if (mac) as.numeric(sub("^\\s*([0-9]+).*$", "\\1", rss_line[1])) / 1024^2 else
      as.numeric(sub("^.*:\\s*([0-9]+).*$", "\\1", rss_line[1])) / 1024
    measurement <- read.csv(file.path(run_dir, "measurement.csv"))
    measurement$version <- version; measurement$replicate <- rep
    measurement$process_wall_sec <- wall; measurement$peak_process_rss_mib <- rss
    rows[[length(rows) + 1L]] <- measurement
    write.csv(do.call(rbind, rows), file.path(output, "measurements.csv"), row.names = FALSE)
    cat(version, "replicate", rep, ":", measurement$pca_elapsed_sec, "s;", round(rss, 1), "MiB peak RSS\n")
  }
}
if (!identical(before_hashes, tools::md5sum(c(dataset, source_files))))
  stop("Input or source changed during the comparison.")
checks <- list()
for (rep in seq_len(repeats)) {
  reference <- readRDS(file.path(output, paste0("reference_", rep), "fit.rds"))
  candidate <- readRDS(file.path(output, paste0("candidate_", rep), "fit.rds"))
  fields <- c("d", "u", "x", "sdev", "varProps")
  for (field in fields) {
    pass <- isTRUE(all.equal(reference[[field]], candidate[[field]], tolerance = 1e-8))
    difference <- if (is.null(reference[[field]]) && is.null(candidate[[field]])) 0 else
      max(abs(reference[[field]] - candidate[[field]]), na.rm = TRUE)
    checks[[length(checks) + 1L]] <- data.frame(replicate = rep, field = field,
      tolerance = 1e-8, max_absolute_difference = difference, pass = pass)
  }
}
checks <- do.call(rbind, checks)
write.csv(checks, file.path(output, "correctness.csv"), row.names = FALSE)
if (!all(checks$pass)) stop("Numerical comparison failed; inspect correctness.csv before claiming improvement.")
all <- do.call(rbind, rows)
summary <- aggregate(cbind(pca_elapsed_sec, process_wall_sec, peak_process_rss_mib) ~ version, all, median)
ref <- summary[summary$version == "reference", ]; new <- summary[summary$version == "candidate", ]
summary$speedup_vs_reference <- ref$pca_elapsed_sec / summary$pca_elapsed_sec
summary$peak_rss_reduction_pct <- 100 * (1 - summary$peak_process_rss_mib / ref$peak_process_rss_mib)
write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
print(summary)
cat("Numerical comparisons passed. These measurements apply only to this dataset and environment.\n")
