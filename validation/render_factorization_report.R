# Rscript validation/render_factorization_report.R REPORT_FOLDER RUN_FOLDER [RUN_FOLDER ...]
# Original versus frozen OPT-001: no pedigree reduction, unprofiled total PCA.
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("Specify REPORT_FOLDER RUN_FOLDER [RUN_FOLDER ...]")
output <- args[1]
if (file.exists(output)) stop("Use a new report folder: ", output)
dir.create(output, recursive = TRUE)
escape <- function(x) as.character(htmltools::htmlEscape(as.character(x)))
table_html <- function(x) paste0("<table><thead><tr>",
  paste0("<th>", escape(names(x)), "</th>", collapse = ""), "</tr></thead><tbody>",
  paste(apply(x, 1L, function(r) paste0("<tr>", paste0("<td>", escape(r), "</td>", collapse = ""), "</tr>")), collapse = ""),
  "</tbody></table>")
rows <- list()
for (folder in args[-1]) {
  m <- read.csv(file.path(folder, "measurements.csv"))
  checks <- read.csv(file.path(folder, "correctness.csv"))
  s <- read.csv(file.path(folder, "summary.csv"))
  stopifnot(all(checks$pass), all(m$score_rows == m$n), all(m$score_columns == m$rho))
  inputs <- read.csv(file.path(folder, "input_source_md5.csv"))
  data <- readRDS(inputs$file[1])
  expected_ids <- as.character(data$ped@label)
  for (i in seq_len(nrow(m))) {
    fit <- readRDS(file.path(folder, paste0(m$version[i], "_", m$replicate[i]), "fit.rds"))
    stopifnot(identical(rownames(fit$x), expected_ids), identical(rownames(fit$u), expected_ids))
  }
  ref <- s[s$version == "reference", ]; candidate <- s[s$version == "candidate", ]
  rows[[length(rows) + 1L]] <- data.frame(n = m$n[1], n_genotyped = m$n_genotyped[1],
    repetitions_per_version = sum(m$version == "reference"),
    original_median_pca_sec = ref$pca_elapsed_sec,
    cached_median_pca_sec = candidate$pca_elapsed_sec,
    speedup = ref$pca_elapsed_sec / candidate$pca_elapsed_sec,
    time_reduction_pct = 100 * (1 - candidate$pca_elapsed_sec / ref$pca_elapsed_sec),
    original_peak_rss_mib = ref$peak_process_rss_mib,
    cached_peak_rss_mib = candidate$peak_process_rss_mib,
    max_absolute_output_difference = max(checks$max_absolute_difference),
    correctness_pass = all(checks$pass), score_rows = m$score_rows[1])
}
x <- do.call(rbind, rows)
write.csv(x, file.path(output, "summary.csv"), row.names = FALSE)
display <- data.frame(`Pedigree animals` = x$n, Genotyped = x$n_genotyped,
  `Repeats per version` = x$repetitions_per_version,
  `Original PCA (s)` = sprintf("%.3f", x$original_median_pca_sec),
  `Cached PCA (s)` = sprintf("%.3f", x$cached_median_pca_sec),
  Speedup = sprintf("%.2fx", x$speedup),
  `Time reduction` = sprintf("%.1f%%", x$time_reduction_pct),
  `Original peak RSS (MiB)` = sprintf("%.1f", x$original_peak_rss_mib),
  `Cached peak RSS (MiB)` = sprintf("%.1f", x$cached_peak_rss_mib), check.names = FALSE)
html <- paste0("<!doctype html><html lang='en'><head><meta charset='utf-8'>",
  "<title>OPT-001 — Original versus cached factorization</title><style>",
  "body{font:16px/1.5 system-ui,sans-serif;max-width:1400px;margin:30px auto;padding:0 20px;color:#183047}",
  "table{border-collapse:collapse}td,th{padding:10px;border:1px solid #ccd7e0;text-align:left}th{background:#edf3f8}",
  ".note{background:#fff3d8;padding:16px}code{font-size:14px}</style></head><body>",
  "<h1>Original versus cached factorization — total PCA runtime</h1>",
  "<p>Neither version applies pedigree reduction. Each retains the complete non-genotyped system. ",
  "This comparison isolates the OPT-001 implementation package: prepare the fixed sparse block/factor once and share it across Hutch++ and PCA.</p>",
  table_html(display),
  "<h2>Protocol</h2><p>Same saved simulated pedigree, markers and genotype subset per comparison; n=20,000, ",
  "1,000 markers, 10 generations. rho=5, q=4, l=20, trace vectors=50, seed=123, uncentered H. ",
  "Single computational thread, fresh R process per run, alternating original/cached order. ",
  "All reported times and RSS values are medians. No profiler is active.</p>",
  "<p>PCA elapsed time includes inverse pedigree factor construction, trace estimation and randomized PCA, including preparation of the cached factor. ",
  "It excludes loading input/source files, dependency installation and saving outputs. Peak RSS is the operating-system maximum for the whole R process, not object.size(). ",
  "Physical RAM is 24 GiB on this Mac.</p>",
  "<h2>Versions and correctness</h2>",
  "<p>Frozen original: pedigreeTools 3d8914d and randPedGenPCA f1b8a45. ",
  "Frozen cached OPT-001: pedigreeTools 2977ee9 and randPedGenPCA b12eb49. ",
  "Both are evaluated in the current R/Matrix environment, with isolated temporary dependency libraries. ",
  "The user's installed packages are unchanged. Per-run sources, dependency function bodies, library paths and session information are saved.</p>",
  "<p>For every paired run, d, u, x, sdev and varProps pass all.equal at tolerance 1e-8. ",
  "All saved score matrices have 20,000 rows and five columns. Maximum observed absolute differences: ",
  escape(paste(format(x$max_absolute_output_difference, scientific = TRUE), collapse = ", ")), ".</p>",
  "<h2>Original solve dispatch</h2><p>In the recorded Matrix 1.7.1 environment, ",
  "selectMethod('solve', c(a='dsCMatrix', b='matrix')) requests Cholesky(a, perm=TRUE, LDL=TRUE, super=FALSE), ",
  "with LU fallback, then solves using that factor. It is not dispatching to a dense coefficient-matrix solve. ",
  "The original Masuda code reconstructs the block for each call; OPT-001 retains the factor between products. ",
  "The <a href='solve_dispatch.txt'>saved method definition</a> documents dispatch selection; it is not a per-call runtime trace.</p>",
  "<div class='note'><b>Do not mix optimization stages.</b> These results measure repeated preparation/solve versus one-time preparation and reuse. ",
  "The earlier 7.752-to-2.982-second result adds dependency reduction to an already cached implementation; it answers a different question. ",
  "Do not combine measurements from different days/versions into one overall speedup.</div>",
  "<h2>Does reduction change the population analysed?</h2>",
  "<p>The separate reduced production implementation only reduces the auxiliary Masuda solve for inverse(Agg) X. ",
  "The full pedigree factor is still used for A products and all H input/output rows. Full H products have been checked against the unreduced reference, ",
  "not merely the number of output rows. It does not run PCA on a pedigree subset. ",
  "The existing solver='cholesky' and solver='reduced' arguments expose the choice.</p>",
  "<p>Raw run folders: ", escape(paste(normalizePath(args[-1]), collapse = "; ")), ".</p></body></html>")
writeLines(enc2utf8(html), file.path(output, "comparison.html"), useBytes = TRUE)
print(x)
