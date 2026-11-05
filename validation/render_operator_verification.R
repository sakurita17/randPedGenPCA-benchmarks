# Rscript validation/render_operator_verification.R RUN_FOLDER OUTPUT.html
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
folder <- normalizePath(args[1], mustWork = TRUE); output <- args[2]
summary <- read.csv(file.path(folder, "summary.csv"))
errors <- read.csv(file.path(folder, "operator_errors.csv"))
structure <- read.csv(file.path(folder, "structure_checks.csv"))
protocol <- readRDS(file.path(folder, "protocol.rds"))
esc <- function(x) as.character(htmltools::htmlEscape(as.character(x)))
table_html <- function(x) {
  rows <- apply(x, 1, function(row) paste0("<tr>", paste0("<td>", esc(row), "</td>", collapse = ""), "</tr>"))
  paste0("<div class='scroll'><table><tr>", paste0("<th>", esc(names(x)), "</th>", collapse = ""),
    "</tr>", paste(rows, collapse = ""), "</table></div>")
}
real <- summary[grepl("^n20000_", summary$case) & summary$comparison == "reduced_vs_frozen_full", ]
display <- data.frame(Case = real$case, Operator = real$operator, `Probe blocks` = real$tests,
  `Maximum relative Frobenius error` = format(real$max_relative_error_fro, scientific = TRUE, digits = 5),
  Pass = real$all_pass, check.names = FALSE)
all_table <- summary
all_table$max_relative_error_fro <- ifelse(is.na(all_table$max_relative_error_fro), "undefined (zero reference)",
  format(all_table$max_relative_error_fro, scientific = TRUE, digits = 5))
all_table$max_absolute_error_fro <- format(all_table$max_absolute_error_fro, scientific = TRUE, digits = 5)
html <- paste0("<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>",
  "<title>Reduced operator equivalence verification</title><style>body{font:16px/1.5 system-ui,sans-serif;max-width:1300px;margin:32px auto;padding:0 24px;color:#193047}",
  "table{border-collapse:collapse;width:100%;font-size:14px}td,th{border-bottom:1px solid #d6e0e9;padding:9px;text-align:left}th{background:#edf3f8}.scroll{overflow:auto}",
  ".note{background:#fff3d8;padding:16px}pre{background:#f3f6f8;padding:16px;overflow:auto}summary{cursor:pointer;font-weight:600;margin-top:20px}</style></head><body>",
  "<h1>Direct verification of reduced Masuda and H operators</h1><p><b>", nrow(errors), " product/equation checks; all passed: ", all(errors$pass), ".</b></p>",
  "<p>This checks products directly, independently of PCA-coordinate agreement or runtime improvement.</p>",
  "<pre>relative error = ||Y_reduced - Y_original||F / ||Y_original||F\nY = inverse(A_gg) X; also checked: H X and C H C X</pre>",
  "<p>Predeclared relative tolerance: <b>", protocol$relative_tolerance, "</b>. For exactly zero references only, absolute tolerance: <b>", protocol$zero_reference_absolute_tolerance,
  "</b>. No denominator floor conceals relative errors for nonzero products.</p>",
  "<h2>20,000-animal cases</h2>", table_html(display),
  "<p>Each operator uses 21 probe blocks: three seeds and seven Gaussian, Rademacher, constant, zero, scaled and coordinate probe types. Identical inputs and ordering are used within each original/reduced comparison.</p>",
  "<h2>Why the reduction is algebraically exact</h2><p>Retained indices K include the genotyped individuals and every row dependency of the inverse factor Li. Dropped indices D satisfy Li[K,D]=0.</p>",
  "<pre>Li = [ P  0 ]     A = inverse(Li) inverse(Li)'\n     [ R  S ]\n\nA[K,K] = inverse(P) inverse(P)' = inverse(P' P)</pre>",
  "<p>For nonsingular Li this preserves the genotyped covariance block, hence its inverse products. Full-pedigree A products and G are unchanged, so the H operator is preserved as well. This is not arbitrary deletion from the original precision block.</p>",
  table_html(structure),
  "<h2>Independent checks</h2><p>Four small 80-animal fixtures compare against dense solves and an independently assembled dense H. The full reference uses frozen unreduced source from commit 2977ee9; representative blocks also check untouched source from 3d8914d. Real-case H/CHC products call the actual production PCA operator factory.</p>",
  "<p>Additionally, inverse(A_gg)X outputs are checked through the equation A_gg Y=X using full-pedigree sparse triangular solves. No dense A or H is formed for the real cases.</p>",
  "<details><summary>All grouped error measurements</summary>", table_html(all_table), "</details>",
  "<div class='note'><b>Paper interpretation.</b> The proof establishes equivalence under its assumptions; finite-precision checks validate this implementation on tested inputs. These results do not establish scientific novelty. ",
  "Ancestral restriction and reusable sparse factors are already described by <a href='https://doi.org/10.2527/jas.2016.0699'>Masuda et al. (2017)</a>. ",
  "Indirect Hx and ancestral restriction are also discussed by <a href='https://doi.org/10.1186/s12711-017-0363-9'>Colleau et al. (2017)</a>. ",
  "Any contribution of the complete randomized-PCA workflow must be positioned against that prior work.</div>",
  "<p>Input probes, original/reduced representative products, protocol, source versions and full errors are saved for reproduction. Production code and prior performance measurements were not changed by this verification.</p></body></html>")
dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
writeLines(enc2utf8(html), output, useBytes = TRUE)
cat("Saved:", normalizePath(output), "\n")
