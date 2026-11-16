source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "common.R"))
args <- commandArgs(TRUE)
phase <- match.arg(args[1], c("pilot", "full"))
attempt <- if (length(args) >= 2L) args[2] else "attempt1"
check_ready()
stopifnot(file.exists(file.path(study_home, "VALIDATED")))
rows <- list(); missing <- character()
grid <- task_grid(phase)
for (task in seq_len(nrow(grid))) {
  folder <- task_path(phase, task, attempt)
  if (!file.exists(file.path(folder, "COMPLETE"))) {
    missing <- c(missing, basename(folder)); next
  }
  x <- read.csv(file.path(folder, "measurements.csv"))
  a <- read.csv(file.path(folder, "pca_accuracy.csv"))
  stopifnot(nrow(x) == 2L, setequal(x$method, cfg$methods), all(x$status == "ok"),
    all(x$n == cfg$n), all(x$n_genotyped == cfg$g), all(x$markers == cfg$markers),
    all(x$score_rows == cfg$n), all(x$factor_backend == "CHOLMOD"),
    all(x$factorization_count == 1L), isTRUE(a$pass))
  if (phase == "pilot" || task == 1L)
    stopifnot(all(read.csv(file.path(folder, "operator_accuracy.csv"))$pass))
  rows[[length(rows) + 1L]] <- x
}
if (length(missing)) stop("Incomplete study: ", paste(missing, collapse = ", "))
measurements <- do.call(rbind, rows)
summary <- do.call(rbind, lapply(cfg$methods, function(method) {
  x <- measurements[measurements$method == method, ]
  data.frame(n = cfg$n, genotyped = cfg$g, markers = cfg$markers, method = method,
    runs = nrow(x), median_pca_sec = median(x$pca_elapsed_sec),
    pca_q25_sec = unname(quantile(x$pca_elapsed_sec, 0.25)),
    pca_q75_sec = unname(quantile(x$pca_elapsed_sec, 0.75)),
    pca_iqr_sec = IQR(x$pca_elapsed_sec),
    median_preparation_sec = median(x$preparation_sec),
    median_peak_rss_mib = median(x$peak_process_rss_mib),
    peak_rss_iqr_mib = IQR(x$peak_process_rss_mib),
    retained_n = x$retained_n[1], internal_dimension = x$system_dimension[1],
    factor_class = x$factor_class[1])
}))
summary$speedup_vs_cached_full <- summary$median_pca_sec[summary$method == "cholesky"] / summary$median_pca_sec
dest <- file.path(study_home, "runs", phase, attempt)
write.csv(measurements, file.path(dest, "measurements.csv"), row.names = FALSE)
write.csv(summary, file.path(dest, "summary.csv"), row.names = FALSE)
escape <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
display <- summary
for (key in names(display)[vapply(display, is.numeric, logical(1))]) display[[key]] <- round(display[[key]], 3)
table <- paste0("<table><tr>", paste0("<th>", escape(names(display)), "</th>", collapse = ""), "</tr>",
  paste(apply(display, 1L, function(r) paste0("<tr>", paste0("<td>", escape(r), "</td>", collapse = ""), "</tr>")), collapse = ""), "</table>")
writeLines(paste0("<!doctype html><html lang='en'><meta charset='utf-8'><title>A1 benchmark</title>",
  "<style>body{font:16px system-ui;margin:30px}table{border-collapse:collapse}td,th{border:1px solid #ccd;padding:8px}</style>",
  "<h1>A1: cached full versus reduced Cholesky — ", phase, "</h1>",
  "<p>New synthetic pedigree: ", cfg$n, " animals, ", cfg$g, " genotyped animals, ", cfg$markers,
  " independent markers. Ten equal generations; all animals in the final five generations are genotyped. ",
  "This is not the historical Eddie population and does not reuse its genotypes.</p>",
  "<p>Uncentered H; genotype centering 0.5; epsilon 0.01; rho=5, q=4, l=20, 50 Hutch++ vectors, PCA seed 123. ",
  "One thread; fresh processes; sequential matched pairs; method order alternates across repetitions. ",
  "PCA elapsed includes getLInv, solver preparation, trace estimation and randomized PCA. Loading inputs, saving fits ",
  "and separate correctness checks are excluded. RSS is whole-process peak, not object size.</p>", table,
  "<p>Small explicit references and larger paired operator/PCA checks must pass before COMPLETE. ",
  "Agreement between optimized methods is not an exact-eigenvalue accuracy benchmark. Full PCA outputs retain every pedigree animal. ",
  "Five full repetitions measure runtime variation on the same data and PCA seed. The one-pair pilot is separate. ",
  "The IQR of a one-run pilot is zero by construction and provides no variability estimate.</p>",
  "<p>No new solver, C++ backend or profiling instrumentation is included. getGx and linear-solve component times ",
  "are not separately measured here; a later profiling run would be needed for those costs.</p></html>"),
  file.path(dest, "comparison.html"))
if (phase == "pilot") writeLines(normalizePath(dest), file.path(study_home, "PILOT_READY"))
print(summary, row.names = FALSE)
cat("PASSED:", normalizePath(dest), "\n")
