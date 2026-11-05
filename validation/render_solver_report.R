# Rscript validation/render_solver_report.R REPORT.html RUN_FOLDER [RUN_FOLDER ...]
# Self-contained comparison report; native profiling remains in profvis HTML.
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("Specify REPORT.html RUN_FOLDER [RUN_FOLDER ...]")
output <- args[1]; folders <- args[-1]
escape <- function(x) as.character(htmltools::htmlEscape(as.character(x)))
number <- function(x, digits = 3L) ifelse(is.na(x), "—", formatC(x, format = "f", digits = digits))
table_html <- function(data) {
  cells <- apply(data, 1, function(row) paste0("<tr>", paste0("<td>", escape(row), "</td>", collapse = ""), "</tr>"))
  paste0("<div class='scroll'><table><thead><tr>", paste0("<th>", escape(names(data)), "</th>", collapse = ""),
         "</tr></thead><tbody>", paste(cells, collapse = ""), "</tbody></table></div>")
}
parts <- character()
for (folder in folders) {
  summary <- read.csv(file.path(folder, "summary.csv"))
  runs <- read.csv(file.path(folder, "comparison.csv"))
  setting <- runs[1, ]
  overview <- data.frame(
    Strategy = summary$method, Runs = summary$runs, Valid = summary$valid_runs,
    `Median PCA (s)` = number(summary$median_pca_sec),
    `Median peak RSS (MiB)` = number(summary$median_peak_rss_mib, 1),
    `Retained individuals in Masuda` = summary$retained_n,
    `Internal system dimension` = summary$system_dimension,
    `Factorizations per PCA` = summary$factorization_count,
    `Speed vs cached Cholesky` = number(summary$speedup_vs_cached_cholesky, 2), check.names = FALSE)
  detail <- data.frame(
    Strategy = runs$method, Repeat = runs$replicate, Status = runs$status,
    `Accuracy passed` = runs$accuracy_pass, `PCA (s)` = number(runs$pca_elapsed_sec),
    `Peak RSS (MiB)` = number(runs$peak_process_rss_mib, 1),
    `Max PCG iterations / RHS` = ifelse(is.na(runs$max_pcg_iterations), "—", runs$max_pcg_iterations),
    `Max true PCG residual` = ifelse(is.na(runs$max_true_relative_residual), "—", format(runs$max_true_relative_residual, scientific = TRUE, digits = 3)),
    `Relative eigenvalue error` = format(runs$eigenvalue_relative_error, scientific = TRUE, digits = 3),
    `Aligned score error` = format(runs$aligned_score_relative_error, scientific = TRUE, digits = 3),
    `Trace error` = format(runs$trace_relative_error, scientific = TRUE, digits = 3),
    `Variance-proportion error` = format(runs$variance_proportion_relative_error, scientific = TRUE, digits = 3),
    Error = ifelse(is.na(runs$error), "", runs$error), check.names = FALSE)
  parts <- c(parts, paste0("<section><h2>", setting$n, " pedigree individuals; ", setting$n_genotyped,
    " genotyped</h2><p>", setting$markers, " markers; centered H: ", setting$centredH,
    "; q=", setting$q, "; l=", setting$l, "; rho=", setting$rho,
    "; trace vectors=", setting$trace_vectors, "; seed=", setting$seed,
    "; PCG tolerance=", setting$pcg_tolerance, "; maximum iterations=", setting$pcg_maxiter,
    "; preconditioner=", setting$preconditioner, ".</p>",
    table_html(overview), "<details><summary>Every repetition and accuracy check</summary>", table_html(detail),
    "</details><p>Saved run folder: <code>", escape(normalizePath(folder)), "</code></p></section>"))
}
component <- file.path(dirname(output), "component_profile_times.csv")
if (file.exists(component)) {
  x <- read.csv(component)
  x <- x[!is.na(x$inclusive_sampled_sec), ]
  table <- data.frame(`Genotyped animals` = x$n_genotyped, Function = x$function_name,
    `Inclusive sampled seconds` = number(x$inclusive_sampled_sec, 2),
    `% of sampled time` = number(x$percent_sampled, 1), check.names = FALSE)
  parts <- c(parts, paste0("<section><h2>Component review with native profvis</h2>",
    "<p>One additional profile of the final reduced solver per case, with 20 ms sampling. ",
    "These are selected function totals; the native reports contain the full call structure.</p>",
    table_html(table), "<p><b>Inclusive times overlap.</b> Preparation includes Cholesky, so do not sum those rows. ",
    "Short functions have coarse sampling estimates. These profiled times are separate from the unprofiled medians above.</p>",
    "<p>Local native reports (share these HTML files separately): ",
    "<a href='../../../output/profvis_OPT002_final_20261105/reduced_g500/profile.html'>500 genotyped</a> · ",
    "<a href='../../../output/profvis_OPT002_final_20261105/reduced_g4000/profile.html'>4,000 genotyped</a></p></section>"))
}
html <- paste0("<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>",
  "<title>OPT-002 — Masuda solver comparison</title><style>",
  "body{font:16px/1.5 system-ui,sans-serif;color:#183047;max-width:1500px;margin:32px auto;padding:0 24px;background:#f7f9fb}",
  "section{background:white;border:1px solid #d4dfe8;padding:22px;margin:24px 0;border-radius:8px}.scroll{overflow:auto}",
  "table{border-collapse:collapse;width:100%;font-size:14px}td,th{padding:10px;border-bottom:1px solid #dce5ec;text-align:left}th{background:#edf3f8}",
  "summary{cursor:pointer;font-weight:600;margin:16px 0}.note{background:#fff3d8;padding:16px}code{font-size:13px}",
  "@media print{body{background:white}.scroll{overflow:visible}}</style></head><body>",
  "<h1>OPT-002 — Three Masuda solver strategies</h1>",
  "<p>Unprofiled PCA measurements on unchanged saved data. No explicit precision-block inverse is formed.</p>",
  "<ul><li><b>cholesky:</b> form the sparse non-genotyped A-inverse block once and reuse its factorization.</li>",
  "<li><b>pcg:</b> apply that block as Li_non-genotyped' (Li_non-genotyped V), with Jacobi-preconditioned CG and checked true residuals. Approximate solves must converge.</li>",
  "<li><b>reduced:</b> retain genotyped individuals and the full dependency closure in the pedigree factor, then cache the smaller direct factorization. This preserves the genotype relationship block; final PCA still covers all pedigree individuals.</li></ul>",
  "<div class='note'><b>Interpretation.</b> Time and memory are separate objectives. Peak RSS is measured by the operating system for each fresh R process, not inferred from allocated bytes. ",
  "All methods use one computational thread and identical data, seed and PCA settings. Accuracy is checked against cached Cholesky: eigenvalue, aligned-score, trace and variance-proportion relative errors and subspace distance must be at most 1e-6. ",
  "Failed or inaccurate runs remain visible and receive no reported speedup. PCG's inner residual tolerance alone does not guarantee PCA accuracy.</div>",
  paste(parts, collapse = ""),
  "<p>The native profvis reports are separate artifacts used to inspect getHx, oraculumLi, getGx, solver preparation and repeated solves. This table is not a profiling flame graph.</p>",
  "<p>Hardware and package versions are recorded alongside the measurements. Physical RAM is not a guaranteed available job budget; other applications also consume memory.</p>",
  "</body></html>")
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
writeLines(enc2utf8(html), output, useBytes = TRUE)
cat("Saved comparison report:", normalizePath(output), "\n")
