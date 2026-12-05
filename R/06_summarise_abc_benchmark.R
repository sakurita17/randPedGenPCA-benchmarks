args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Step 6. Usage: R/06_summarise_abc_benchmark.R pilot|full ATTEMPT")
phase <- match.arg(args[[1L]], c("pilot", "full"))
attempt <- args[[2L]]
root <- file.path("study", "abc_benchmarks", phase, attempt)
if (!dir.exists(root)) stop("Missing benchmark output root: ", root)
files <- list.files(root, pattern = "^summary\\.csv$", recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No per-run summary.csv files found under ", root)

read_peak <- function(out_dir) {
  path <- paste0(out_dir, ".time")
  if (!file.exists(path)) return(NA_real_)
  z <- readLines(path, warn = FALSE)
  hit <- grep("Maximum resident set size", z, value = TRUE)
  if (length(hit) != 1L) return(NA_real_)
  as.numeric(sub("^.*: *", "", hit)) / 1024
}
rows <- lapply(files, function(f) {
  z <- read.csv(f, stringsAsFactors = FALSE)
  out_dir <- dirname(f)
  z$process_peak_rss_mib <- read_peak(out_dir)
  z$complete <- file.exists(file.path(out_dir, "COMPLETE"))
  z
})
# A recovered run can have a slightly different CSV schema from a normally
# completed run. Bind by column name and preserve the union of recorded fields.
bind_rows_union <- function(xs) {
  columns <- unique(unlist(lapply(xs, names), use.names = FALSE))
  xs <- lapply(xs, function(x) {
    for (nm in setdiff(columns, names(x))) x[[nm]] <- NA
    x[, columns, drop = FALSE]
  })
  out <- do.call(rbind, xs)
  rownames(out) <- NULL
  out
}
runs <- bind_rows_union(rows)
if (!all(runs$complete)) stop("At least one result lacks COMPLETE; inspect failed runs.")
if (nrow(runs) != length(files)) stop("Expected one summary row per completed run.")
timing_files <- file.path(dirname(files), "stage_timings.csv")
stage_rows <- lapply(seq_along(files), function(i) {
  if (!file.exists(timing_files[[i]]))
    stop("Missing stage_timings.csv for ", files[[i]])
  x <- read.csv(timing_files[[i]], stringsAsFactors = FALSE)
  x$scenario <- runs$scenario[[i]]
  x$replicate <- runs$replicate[[i]]
  x
})
stage <- bind_rows_union(stage_rows)
utils::write.csv(runs, file.path(root, "all_runs.csv"), row.names = FALSE)
utils::write.csv(stage, file.path(root, "all_stage_timings.csv"), row.names = FALSE)

measure_cols <- c("end_to_end_core_elapsed_sec", "diagnostic_getGx_elapsed_sec",
  "diagnostic_getHx_elapsed_sec", "result_save_elapsed_sec", "process_peak_rss_mib")
input_stages <- c("load_validation_summary", "load_pedigree_file",
  "load_individual_metadata", "load_genotyped_IDs", "load_marker_IDs",
  "load_PLINK_FAM", "load_PLINK_BIM", "validate_scenario_counts_and_ID_order",
  "open_memory_mapped_BEDMatrix")
stage_field_map <- c(
  load_packages_sec = "load_and_check_R_packages",
  input_loading_sec = "__INPUT_SUM__",
  pedigree_object_sec = "construct_pedigree_object",
  Li_sec = "compute_Li_from_pedigree",
  solver_setup_sec = "prepare_reduced_Masuda_CHOLMOD_solver",
  HutchPP_sec = "HutchPP_50_vectors",
  PCA_sec = "randomized_PCA_rho5_q4_l20",
  getGx_probe_sec = "diagnostic_getGx_8_rhs",
  getHx_probe_sec = "diagnostic_getHx_8_rhs",
  result_save_sec = "save_PCA_result")
groups <- split(runs, runs$scenario)
summary <- do.call(rbind, lapply(groups, function(x) {
  scenario <- x$scenario[[1L]]
  result <- data.frame(scenario = x$scenario[[1L]], runs = nrow(x),
    pedigree_n = x$pedigree_n[[1L]], genotyped_n = x$genotyped_n[[1L]],
    markers = x$markers[[1L]], stringsAsFactors = FALSE)
  for (nm in measure_cols) {
    result[[paste0("median_", nm)]] <- median(x[[nm]], na.rm = TRUE)
    result[[paste0("q25_", nm)]] <- unname(stats::quantile(x[[nm]], 0.25, na.rm = TRUE))
    result[[paste0("q75_", nm)]] <- unname(stats::quantile(x[[nm]], 0.75, na.rm = TRUE))
  }
  sx <- stage[stage$scenario == scenario, , drop = FALSE]
  for (field in names(stage_field_map)) {
    key <- unname(stage_field_map[[field]])
    if (identical(key, "__INPUT_SUM__")) {
      per_rep <- aggregate(elapsed_sec ~ replicate,
        sx[sx$stage %in% input_stages, , drop = FALSE], sum)
      value <- median(per_rep$elapsed_sec)
    } else {
      value <- median(sx$elapsed_sec[sx$stage == key])
    }
    result[[field]] <- value
  }
  result
}))
utils::write.csv(summary, file.path(root, "summary.csv"), row.names = FALSE)
cat("Summarised", nrow(runs), "completed independent runs from", root, "\n")
print(summary, row.names = FALSE)
