#!/usr/bin/env Rscript

# Step 7: Generate compact summary tables and plots from the completed benchmark.
# Usage: Rscript R/07_generate_abc_summary_report.R EXPORT_DIR OUTPUT_DIR

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L)
  stop("Usage: Rscript R/07_generate_abc_summary_report.R EXPORT_DIR OUTPUT_DIR")
input_dir <- normalizePath(args[[1L]], mustWork = TRUE)
output_dir <- args[[2L]]
tables_out <- file.path(output_dir, "tables")
figures_out <- file.path(output_dir, "figures")
summary_out <- file.path(output_dir, "analysis_summary")
for (path in c(tables_out, figures_out, summary_out))
  dir.create(path, recursive = TRUE, showWarnings = FALSE)

tables_dir <- if (dir.exists(file.path(input_dir, "tables"))) {
  file.path(input_dir, "tables")
} else {
  input_dir
}
runs_path <- file.path(tables_dir, "all_runs.csv")
stages_path <- file.path(tables_dir, "all_stage_timings.csv")
if (!file.exists(runs_path) || !file.exists(stages_path))
  stop("Export must contain all_runs.csv and all_stage_timings.csv")
runs <- read.csv(runs_path, stringsAsFactors = FALSE, check.names = FALSE)
stages <- read.csv(stages_path, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("scenario", "replicate", "pedigree_n", "genotyped_n", "markers",
           "end_to_end_core_elapsed_sec", "diagnostic_getGx_elapsed_sec",
           "diagnostic_getHx_elapsed_sec", "process_peak_rss_mib", "complete") %in% names(runs)))
  stop("all_runs.csv is missing expected columns")
if (!all(runs$complete %in% TRUE)) stop("At least one run lacks a COMPLETE marker")
if (nrow(runs) != 100L || anyDuplicated(runs[c("scenario", "replicate")]))
  stop("Expected exactly 100 unique scenario/replicate results")

stage_labels <- c(
  compute_Li_from_pedigree = "Li construction",
  prepare_reduced_Masuda_CHOLMOD_solver = "Reduced solver setup",
  HutchPP_50_vectors = "Hutch++",
  randomized_PCA_rho5_q4_l20 = "Randomized PCA",
  diagnostic_getGx_8_rhs = "getGx diagnostic",
  diagnostic_getHx_8_rhs = "getHx diagnostic"
)
stages <- stages %>%
  mutate(stage = as.character(stage)) %>%
  filter(stage %in% names(stage_labels)) %>%
  mutate(stage_label = unname(stage_labels[stage]))

qfun <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE, names = FALSE))

scenario_stats <- runs %>%
  group_by(scenario, pedigree_n, genotyped_n, markers) %>%
  summarise(
    replicates = n(),
    median_core_sec = median(end_to_end_core_elapsed_sec),
    q25_core_sec = qfun(end_to_end_core_elapsed_sec, .25),
    q75_core_sec = qfun(end_to_end_core_elapsed_sec, .75),
    median_getGx_sec = median(diagnostic_getGx_elapsed_sec),
    median_getHx_sec = median(diagnostic_getHx_elapsed_sec),
    median_peak_rss_mib = median(process_peak_rss_mib, na.rm = TRUE),
    q25_peak_rss_mib = qfun(process_peak_rss_mib, .25),
    q75_peak_rss_mib = qfun(process_peak_rss_mib, .75),
    median_bed_bytes = median(bed_bytes),
    median_package_bytes = median(bed_bytes + bim_bytes + fam_bytes +
      pedigree_bytes + individuals_bytes + genotype_IDs_bytes + marker_IDs_bytes),
    .groups = "drop"
  )

stage_stats <- stages %>%
  group_by(scenario, stage, stage_label) %>%
  summarise(
    replicates = n(),
    median_elapsed_sec = median(elapsed_sec),
    q25_elapsed_sec = qfun(elapsed_sec, .25),
    q75_elapsed_sec = qfun(elapsed_sec, .75),
    median_user_cpu_sec = median(user_cpu_sec),
    median_system_cpu_sec = median(system_cpu_sec),
    median_process_hwm_rss_mib = median(process_hwm_rss_mib, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(scenario_stats, file.path(tables_out, "table_scenario_statistics.csv"), row.names = FALSE)
write.csv(stage_stats, file.path(tables_out, "table_stage_statistics.csv"), row.names = FALSE)

# Explicitly test PLINK 2-bit BED storage against its expected size.
storage_stats <- scenario_stats %>%
  mutate(expected_bed_bytes = 3 + as.double(markers) * ceiling(genotyped_n / 4),
         bed_size_matches_PLINK_formula = median_bed_bytes == expected_bed_bytes,
         genotype_matrix_cells = as.double(genotyped_n) * markers,
         dense_double_matrix_bytes = 8 * genotype_matrix_cells)
write.csv(storage_stats, file.path(tables_out, "table_storage.csv"), row.names = FALSE)
storage_reference <- data.frame(genotype_matrix_cells = range(storage_stats$genotype_matrix_cells)) %>%
  mutate(expected_bed_bytes = genotype_matrix_cells / 4)
p_storage <- ggplot(storage_stats, aes(x = genotype_matrix_cells,
    y = median_bed_bytes, colour = scenario)) +
  geom_line(data = storage_reference, aes(x = genotype_matrix_cells, y = expected_bed_bytes),
    inherit.aes = FALSE, linetype = "dashed", colour = "grey40") +
  geom_point(size = 2.5) +
  geom_text(aes(label = scenario), check_overlap = TRUE, hjust = 0, nudge_x = .04) +
  scale_x_log10() + scale_y_log10() +
  labs(title = "PLINK BED storage versus genotype matrix dimensions",
    subtitle = "Dashed line: approximately one quarter byte per genotype (2-bit PLINK encoding)",
    x = "Genotyped animals × SNP markers (cells; log scale)",
    y = "Median BED file size (bytes; log scale)") +
  theme_minimal(base_size = 11) + theme(legend.position = "none")
ggsave(file.path(figures_out, "bed_storage_vs_matrix_size.png"),
  p_storage, width = 9, height = 6, dpi = 300)

baseline <- "baseline_n100000_g10000_m50000"
make_series <- function(series_name, scenario_prefix, x_field, x_label) {
  scenario_names <- c(baseline, scenario_stats$scenario[grepl(scenario_prefix, scenario_stats$scenario)])
  run_part <- scenario_stats[match(scenario_names, scenario_stats$scenario), , drop = FALSE]
  stage_part <- stage_stats %>% filter(scenario %in% scenario_names)
  run_part <- run_part %>% mutate(series = series_name,
    x = .data[[x_field]], x_label = x_label)
  stage_part <- stage_part %>% left_join(run_part %>% select(scenario, series, x, x_label),
    by = "scenario")
  list(runs = run_part, stages = stage_part)
}
series_data <- list(
  make_series("A: pedigree size", "^A_", "pedigree_n", "Pedigree animals"),
  make_series("B: genotyped animals", "^B_", "genotyped_n", "Genotyped animals"),
  make_series("C: marker count", "^C_", "markers", "SNP markers")
)
names(series_data) <- c("A", "B", "C")

# Attach each median stage to the x-axis for its series, duplicating the shared
# baseline into A/B/C for display without duplicating the benchmark run itself.
plot_stage_data <- bind_rows(lapply(series_data, `[[`, "stages"))
plot_run_data <- bind_rows(lapply(series_data, `[[`, "runs"))
write.csv(plot_stage_data, file.path(tables_out, "table_series_stage_statistics.csv"), row.names = FALSE)

for (series in names(series_data)) {
  d <- series_data[[series]]
  p_time <- ggplot(d$stages, aes(x = x, y = median_elapsed_sec,
      colour = stage_label, group = stage_label)) +
    geom_line(linewidth = .7) +
    geom_point(size = 2) +
    geom_errorbar(aes(ymin = q25_elapsed_sec, ymax = q75_elapsed_sec), width = 0) +
    scale_x_log10() + scale_y_log10() +
    labs(title = paste("Stage time scaling:", series), x = d$runs$x_label[1],
      y = "Median elapsed time (seconds; log scale)", colour = "Stage") +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom")
  ggsave(file.path(figures_out, paste0("runtime_scaling_", series, ".png")),
    p_time, width = 8, height = 5, dpi = 300)

  p_rss <- ggplot(d$runs, aes(x = x, y = median_peak_rss_mib)) +
    geom_line(linewidth = .7, colour = "#2166AC") +
    geom_point(size = 2, colour = "#2166AC") +
    geom_errorbar(aes(ymin = q25_peak_rss_mib, ymax = q75_peak_rss_mib),
      width = 0, colour = "#2166AC") +
    scale_x_log10() + scale_y_log10() +
    labs(title = paste("Peak process RSS:", series), x = d$runs$x_label[1],
      y = "Median peak RSS (MiB; log scale)") +
    theme_minimal(base_size = 12)
  ggsave(file.path(figures_out, paste0("memory_scaling_", series, ".png")),
    p_rss, width = 7, height = 5, dpi = 300)
}

metrics <- c("median_core_sec", "median_getGx_sec", "median_getHx_sec",
  "median_peak_rss_mib", "median_bed_bytes", "median_package_bytes")
axis_fields <- c(A = "pedigree_n", B = "genotyped_n", C = "markers")
axis_labels <- c(A = "pedigree animals", B = "genotyped animals", C = "SNP markers")
scaling_rows <- list()
for (series in names(series_data)) {
  d <- series_data[[series]]$runs
  for (metric in metrics) {
    x <- d$x; y <- d[[metric]]
    ok <- is.finite(x) & is.finite(y) & x > 0 & y > 0
    fit <- if (sum(ok) >= 3L) lm(log10(y[ok]) ~ log10(x[ok])) else NULL
    scaling_rows[[length(scaling_rows) + 1L]] <- data.frame(
      series = series, x_dimension = axis_labels[[series]], metric = metric,
      scenarios_used = sum(ok), empirical_power_law_slope = if (is.null(fit)) NA_real_ else unname(coef(fit)[2L]),
      r_squared = if (is.null(fit)) NA_real_ else summary(fit)$r.squared,
      interpretation = "Descriptive slope over tested sizes; not a proof of asymptotic Big-O.",
      stringsAsFactors = FALSE)
  }
}
write.csv(do.call(rbind, scaling_rows), file.path(tables_out,
  "table_empirical_scaling_slopes.csv"), row.names = FALSE)

writeLines(c("A/B/C redesign statistical summaries generated from 100 independent run records.",
  "Medians and quartiles are across replicates within each scenario.",
  "Empirical log-log slopes describe only the tested size range and are not asymptotic Big-O proofs.",
  "PLINK BED storage is compared with 3 + markers * ceiling(genotyped_n / 4) bytes.",
  "Peak RSS is process resident memory; virtual BED mapping size is not treated as resident RAM."),
  file.path(summary_out, "README_analysis.txt"))
cat("Tables:", normalizePath(tables_out), "\nFigures:", normalizePath(figures_out), "\n")
