# Rscript validation/compare_masuda_solvers.R DATASET ROOT OUTPUT [REPEATS TOL MAXITER CENTER]
args <- commandArgs(TRUE)
if (length(args) < 3L) stop("Specify DATASET ROOT OUTPUT [REPEATS TOL MAXITER CENTER]")
dataset <- normalizePath(args[1], mustWork = TRUE)
root <- normalizePath(args[2], mustWork = TRUE)
output <- args[3]
repeats <- if (length(args) >= 4L) as.integer(args[4]) else 3L
tol <- if (length(args) >= 5L) as.numeric(args[5]) else 1e-10
maxiter <- if (length(args) >= 6L) as.integer(args[6]) else 1000L
center <- if (length(args) >= 7L) as.logical(args[7]) else FALSE
stopifnot(repeats >= 1L, tol > 0, tol < 1, maxiter >= 1L, !is.na(center))
if (file.exists(output)) stop("Use a new output directory: ", output)
dir.create(output, recursive = TRUE)
output <- normalizePath(output)
worker <- normalizePath("validation/solver_experiment_worker.R", mustWork = TRUE)
stopifnot(file.copy(worker, file.path(output, "worker.R")))
worker <- file.path(output, "worker.R")
files <- c(dataset, file.path(root, "R", c("utils.R", "rhpca.R", "hutchH.R")))
before <- tools::md5sum(files)
write.csv(data.frame(file = names(before), md5 = unname(before)), file.path(output, "input_source_md5.csv"), row.names = FALSE)
mac <- identical(Sys.info()[["sysname"]], "Darwin")
ram <- if (mac) suppressWarnings(as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE, stderr = FALSE))) else NA_real_
saveRDS(list(physical_ram_bytes = ram, system = Sys.info(), R = R.version.string,
  timestamp = format(Sys.time(), tz = "Europe/London"), tol = tol, maxiter = maxiter,
  repeats = repeats, centered = center, accuracy_tolerance = 1e-6,
  pedigreeTools_version = as.character(packageVersion("pedigreeTools"))),
  file.path(output, "environment.rds"))
methods <- c("cholesky", "pcg", "reduced")
rows <- list()
for (rep in seq_len(repeats)) {
  order <- ((seq_along(methods) + rep - 2L) %% length(methods)) + 1L
  for (method in methods[order]) {
    dest <- file.path(output, paste0(method, "_", rep))
    argv <- c(if (mac) "-l" else "-v", shQuote(file.path(R.home("bin"), "Rscript")),
      shQuote(worker), shQuote(dataset), shQuote(root), shQuote(dest), method,
      as.character(center), as.character(tol), as.character(maxiter))
    wall <- system.time(log <- suppressWarnings(system2("/usr/bin/time", argv,
      stdout = TRUE, stderr = TRUE,
      env = c("OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "VECLIB_MAXIMUM_THREADS=1"))))[["elapsed"]]
    writeLines(log, paste0(dest, ".log"))
    if (!is.null(attr(log, "status"))) stop("Worker/process measurement failed; inspect ", dest, ".log")
    rss_line <- grep("maximum resident set size", log, value = TRUE, ignore.case = TRUE)
    if (!length(rss_line)) stop("Peak process RSS was not recorded: ", dest)
    rss <- if (mac) as.numeric(sub("^\\s*([0-9]+).*$", "\\1", rss_line[1])) / 1024^2 else
      as.numeric(sub("^.*:\\s*([0-9]+).*$", "\\1", rss_line[1])) / 1024
    row <- read.csv(file.path(dest, "measurement.csv"))
    row$replicate <- rep; row$process_wall_sec <- wall; row$peak_process_rss_mib <- rss
    rows[[length(rows) + 1L]] <- row
    write.csv(do.call(rbind, rows), file.path(output, "measurements.csv"), row.names = FALSE)
    cat(method, "replicate", rep, row$status, ":", row$pca_elapsed_sec, "s;", round(rss, 1), "MiB peak RSS\n")
  }
}
if (!identical(before, tools::md5sum(files))) stop("Input or scientific source changed during measurements.")
measurements <- do.call(rbind, rows)
if (length(unique(measurements$dependency_source_md5)) != 1L ||
    length(unique(measurements$pedigreeTools_version)) != 1L)
  stop("Dependency implementation changed during the comparison.")
accuracy <- list()
for (rep in seq_len(repeats)) {
  base <- file.path(output, paste0("cholesky_", rep), "fit.rds")
  for (method in methods) {
    candidate <- file.path(output, paste0(method, "_", rep), "fit.rds")
    if (!file.exists(base) || !file.exists(candidate)) {
      accuracy[[length(accuracy) + 1L]] <- data.frame(method = method, replicate = rep,
        eigenvalue_relative_error = NA_real_, aligned_score_relative_error = NA_real_,
        subspace_distance = NA_real_, trace_relative_error = NA_real_,
        variance_proportion_relative_error = NA_real_, accuracy_pass = FALSE)
      next
    }
    a <- readRDS(base); b <- readRDS(candidate)
    eigen_error <- max(abs(a$d - b$d) / pmax(abs(a$d), .Machine$double.eps))
    decomposition <- svd(crossprod(b$u, a$u))
    rotation <- decomposition$u %*% t(decomposition$v)
    score_error <- norm(b$x %*% rotation - a$x, "F") / max(norm(a$x, "F"), .Machine$double.eps)
    distance <- sqrt(max(0, 1 - sum(crossprod(a$u, b$u)^2) / ncol(a$u)))
    ta <- as.numeric(attr(a, "diagnostics")$trace_estimate)
    tb <- as.numeric(attr(b, "diagnostics")$trace_estimate)
    trace_error <- abs(ta - tb) / max(abs(ta), .Machine$double.eps)
    vp_error <- if (all(is.finite(a$varProps)) && all(is.finite(b$varProps)))
      max(abs(a$varProps - b$varProps) / pmax(abs(a$varProps), .Machine$double.eps)) else
      if (identical(is.na(a$varProps), is.na(b$varProps))) 0 else Inf
    accuracy[[length(accuracy) + 1L]] <- data.frame(method = method, replicate = rep,
      eigenvalue_relative_error = eigen_error, aligned_score_relative_error = score_error,
      subspace_distance = distance, trace_relative_error = trace_error,
      variance_proportion_relative_error = vp_error,
      accuracy_pass = eigen_error <= 1e-6 && score_error <= 1e-6 && distance <= 1e-6 && trace_error <= 1e-6 && vp_error <= 1e-6)
  }
}
accuracy <- do.call(rbind, accuracy)
write.csv(accuracy, file.path(output, "accuracy.csv"), row.names = FALSE)
combined <- merge(measurements, accuracy, by = c("method", "replicate"), sort = FALSE)
combined$valid <- combined$status == "ok" & combined$all_rhs_converged & combined$accuracy_pass
write.csv(combined, file.path(output, "comparison.csv"), row.names = FALSE)
summary <- do.call(rbind, lapply(methods, function(method) {
  r <- combined[combined$method == method, ]
  data.frame(method = method, runs = nrow(r), valid_runs = sum(r$valid),
    median_pca_sec = if (all(r$valid)) median(r$pca_elapsed_sec) else NA_real_,
    median_peak_rss_mib = if (all(r$valid)) median(r$peak_process_rss_mib) else NA_real_,
    retained_n = r$retained_n[1], system_dimension = r$system_dimension[1],
    factorization_count = r$factorization_count[1],
    max_eigenvalue_relative_error = if (any(is.finite(r$eigenvalue_relative_error))) max(r$eigenvalue_relative_error, na.rm = TRUE) else NA_real_,
    max_aligned_score_relative_error = if (any(is.finite(r$aligned_score_relative_error))) max(r$aligned_score_relative_error, na.rm = TRUE) else NA_real_)
}))
summary$speedup_vs_cached_cholesky <- summary$median_pca_sec[summary$method == "cholesky"] / summary$median_pca_sec
write.csv(summary, file.path(output, "summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output, "coordinator_session.txt"))
cat("Accuracy thresholds: eigenvalue/score/trace/variance-proportion errors and subspace distance <= 1e-6.\n")
print(summary)
cat("Reports:", output, "\n")
