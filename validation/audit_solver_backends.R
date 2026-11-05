# Rscript validation/audit_solver_backends.R NEW_OUTPUT.csv RUN_FOLDER [RUN_FOLDER ...]
# Inspect saved diagnostics from the measured processes; do not rerun or relabel timings.
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("Specify NEW_OUTPUT.csv RUN_FOLDER [RUN_FOLDER ...]")
output <- args[1]
if (file.exists(output)) stop("Use a new output filename: ", output)
loadNamespace("Matrix")
rows <- list()
for (folder in args[-1]) {
  runs <- read.csv(file.path(folder, "comparison.csv"))
  for (i in seq_len(nrow(runs))) {
    run <- runs[i, ]
    path <- file.path(folder, paste0(run$method, "_", run$replicate), "solver_diagnostics.rds")
    d <- readRDS(path)
    stopifnot(identical(d$method, run$method), d$system_dimension == run$system_dimension,
              d$factorization_count == run$factorization_count)
    cholmod <- methods::extends(d$factor_class, "CHMfactor")
    backend <- if (cholmod) "CHOLMOD" else if (d$method == "pcg") "matrix-free R PCG" else "other/none"
    if (run$status == "ok" && run$method %in% c("cholesky", "reduced") && d$system_dimension > 0)
      stopifnot(cholmod, d$factorization_count == 1L)
    rows[[length(rows) + 1L]] <- data.frame(n = run$n, n_genotyped = run$n_genotyped,
      method = run$method, replicate = run$replicate, backend = backend,
      factor_class = d$factor_class, factorization_count = d$factorization_count,
      solve_calls = d$solve_calls, system_dimension = d$system_dimension,
      diagnostics_md5 = unname(tools::md5sum(path)),
      saved_run_folder = normalizePath(folder),
      evidence = "saved diagnostics from original timed process")
  }
}
result <- do.call(rbind, rows)
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
write.csv(result, output, row.names = FALSE)
print(result[, 1:9], row.names = FALSE)
