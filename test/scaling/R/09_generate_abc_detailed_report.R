#!/usr/bin/env Rscript

# Step 9: Generate detailed scalability, storage and PCA reports from the completed benchmark.
# Usage: Rscript R/09_generate_abc_detailed_report.R EXPORT_DIR [OUTPUT_DIR]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) %in% c(1L, 2L)) {
  input <- normalizePath(args[1L], mustWork = TRUE)
  output <- if (length(args) == 2L) args[2L] else input
} else if (interactive() && length(args) == 0L) {
  # In RStudio, set the working directory to the extracted complete bundle
  # and source this file. Outputs are written to ./tables, ./figures and ./analysis_summary.
  input <- normalizePath(getwd(), mustWork = TRUE)
  output <- input
} else {
  stop("Use Rscript R/09_generate_abc_detailed_report.R EXPORT_DIR [OUTPUT_DIR], or source it in RStudio from the bundle directory.")
}
dir.create(file.path(output, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output, "analysis_summary"), recursive = TRUE, showWarnings = FALSE)

need <- c("ggplot2", "dplyr", "tidyr")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages first: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })

first_existing <- function(...) {
  p <- c(...); p <- p[file.exists(p)]
  if (!length(p)) stop("Required input not found: ", paste(c(...), collapse = " or "))
  p[[1L]]
}
tables_dir <- if (dir.exists(file.path(input, "tables"))) file.path(input, "tables") else input
runs <- read.csv(first_existing(file.path(tables_dir, "all_runs.csv")), check.names = FALSE)
stages <- read.csv(first_existing(file.path(tables_dir, "all_stage_timings.csv")), check.names = FALSE)
design_path <- first_existing(file.path(tables_dir, "scenario_design.csv"),
                              file.path(input, "scenario_design.csv"))
design <- read.csv(design_path, check.names = FALSE)
if (nrow(runs) != 100L || anyDuplicated(runs[c("scenario", "replicate")]) ||
    !all(runs$complete %in% TRUE)) stop("Expected 100 unique completed scenario/replicate runs.")
if (length(unique(runs$scenario)) != 10L) stop("Expected 10 unique scenarios.")
if (!all(c("elapsed_sec", "stage", "scenario", "replicate") %in% names(stages)))
  stop("Stage data is missing required fields.")

baseline <- "baseline_n100000_g10000_m50000"
if (!baseline %in% runs$scenario) stop("Common baseline scenario is absent.")
series_for <- function(s) if (s == baseline) "Baseline" else if (grepl("^A_", s)) "A" else
  if (grepl("^B_", s)) "B" else if (grepl("^C_", s)) "C" else NA_character_
runs$series <- vapply(runs$scenario, series_for, character(1))
runs$input_loading_sec <- NA_real_
input_stages <- c("load_validation_summary", "load_pedigree_file", "load_individual_metadata",
  "load_genotyped_IDs", "load_marker_IDs", "load_PLINK_FAM", "load_PLINK_BIM",
  "validate_scenario_counts_and_ID_order", "open_memory_mapped_BEDMatrix")
stages$stage <- as.character(stages$stage)
input_by_run <- stages %>% filter(stage %in% input_stages) %>%
  group_by(scenario, replicate) %>% summarise(input_loading_sec = sum(elapsed_sec), .groups = "drop")
runs <- runs %>% select(-input_loading_sec) %>% left_join(input_by_run, by = c("scenario", "replicate"))

q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE, names = FALSE))
scenario_stats <- runs %>% group_by(scenario, series, pedigree_n, genotyped_n, markers) %>%
  summarise(replicates = n(),
    median_core_sec = median(end_to_end_core_elapsed_sec),
    q25_core_sec = q(end_to_end_core_elapsed_sec, .25), q75_core_sec = q(end_to_end_core_elapsed_sec, .75),
    median_peak_rss_mib = median(process_peak_rss_mib, na.rm = TRUE),
    q25_peak_rss_mib = q(process_peak_rss_mib, .25), q75_peak_rss_mib = q(process_peak_rss_mib, .75),
    median_getGx_sec = median(diagnostic_getGx_elapsed_sec),
    q25_getGx_sec = q(diagnostic_getGx_elapsed_sec, .25), q75_getGx_sec = q(diagnostic_getGx_elapsed_sec, .75),
    median_getHx_sec = median(diagnostic_getHx_elapsed_sec),
    q25_getHx_sec = q(diagnostic_getHx_elapsed_sec, .25), q75_getHx_sec = q(diagnostic_getHx_elapsed_sec, .75),
    median_input_loading_sec = median(input_loading_sec, na.rm = TRUE),
    q25_input_loading_sec = q(input_loading_sec, .25),
    q75_input_loading_sec = q(input_loading_sec, .75),
    median_package_loading_sec = median(stages$elapsed_sec[stages$scenario == first(scenario) &
      stages$stage == "load_and_check_R_packages"], na.rm = TRUE), .groups = "drop")

stage_stats <- stages %>% group_by(scenario, stage) %>% summarise(replicates = n(),
  median_elapsed_sec = median(elapsed_sec), q25_elapsed_sec = q(elapsed_sec, .25),
  q75_elapsed_sec = q(elapsed_sec, .75), median_user_cpu_sec = median(user_cpu_sec),
  median_system_cpu_sec = median(system_cpu_sec), median_process_hwm_rss_mib = median(process_hwm_rss_mib, na.rm = TRUE),
  .groups = "drop")

product_stats <- scenario_stats %>% transmute(scenario, pedigree_n, genotyped_n, markers,
  median_getGx_sec, q25_getGx_sec, q75_getGx_sec, median_getHx_sec, q25_getHx_sec, q75_getHx_sec,
  median_Hx_minus_Gx_sec = median_getHx_sec - median_getGx_sec,
  median_Hx_to_Gx_ratio = median_getHx_sec / median_getGx_sec)
loading_stats <- scenario_stats %>% transmute(scenario, pedigree_n, genotyped_n, markers,
  median_package_loading_sec, median_input_loading_sec, q25_input_loading_sec, q75_input_loading_sec,
  median_core_sec, q25_core_sec, q75_core_sec,
  input_loading_percent_of_core = 100 * median_input_loading_sec / median_core_sec)

plot_series <- function(series, xvar) {
  bind_rows(lapply(series, function(s) {
    keep <- if (s == "A") c(baseline, scenario_stats$scenario[grepl("^A_", scenario_stats$scenario)]) else
      if (s == "B") c(baseline, scenario_stats$scenario[grepl("^B_", scenario_stats$scenario)]) else
      c(baseline, scenario_stats$scenario[grepl("^C_", scenario_stats$scenario)])
    x <- scenario_stats %>% filter(scenario %in% keep) %>% mutate(series_plot = s, x = .data[[xvar]])
    x
  }))
}
plot_abc <- bind_rows(plot_series("A", "pedigree_n"), plot_series("B", "genotyped_n"),
                      plot_series("C", "markers"))
save_plot <- function(p, name, width = 9, height = 6) {
  ggsave(file.path(output, "figures", paste0(name, ".pdf")), p, width = width, height = height)
  ggsave(file.path(output, "figures", paste0(name, ".svg")), p, width = width, height = height)
  ggsave(file.path(output, "figures", paste0(name, ".png")), p, width = width, height = height, dpi = 600)
}
theme_set(theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom"))
pal <- c(A = "#0072B2", B = "#D55E00", C = "#009E73", Baseline = "#555555")

# Table 1: overall per-scenario performance.
table1 <- scenario_stats %>% transmute(scenario, replicates, pedigree_n, genotyped_n, markers,
  median_core_sec, q25_core_sec, q75_core_sec,
  median_peak_rss_gib = median_peak_rss_mib / 1024,
  q25_peak_rss_gib = q25_peak_rss_mib / 1024, q75_peak_rss_gib = q75_peak_rss_mib / 1024)
write.csv(table1, file.path(output, "tables/table1_overall.csv"), row.names = FALSE)
write.csv(stage_stats, file.path(output, "tables/table2_stage_times.csv"), row.names = FALSE)
write.csv(product_stats, file.path(output, "tables/table3_matrix_products.csv"), row.names = FALSE)
write.csv(loading_stats, file.path(output, "tables/table4_input_loading.csv"), row.names = FALSE)

# Table 5 and empirical slopes use independent per-run records; slopes are descriptive.
metric_map <- c(core = "end_to_end_core_elapsed_sec", getGx = "diagnostic_getGx_elapsed_sec",
  getHx = "diagnostic_getHx_elapsed_sec", peak_rss_mib = "process_peak_rss_mib",
  input_loading = "input_loading_sec")
x_map <- c(A = "pedigree_n", B = "genotyped_n", C = "markers")
scaling <- list(); slope_rows <- list()
for (s in names(x_map)) {
  xfield <- x_map[[s]]
  d <- runs %>% filter(scenario == baseline | series == s) %>% mutate(input_dimension = .data[[xfield]])
  med <- d %>% group_by(scenario, input_dimension) %>% summarise(across(all_of(unname(metric_map)), median, na.rm = TRUE), .groups = "drop")
  names(med)[match(unname(metric_map), names(med))] <- names(metric_map)
  b <- med %>% filter(scenario == baseline)
  for (metric in names(metric_map)) {
    vals <- data.frame(series = s, scenario = med$scenario,
      input_dimension = med$input_dimension, metric = metric,
      median_value = med[[metric]],
      dimension_ratio_to_baseline = med$input_dimension / b$input_dimension[1],
      response_ratio_to_baseline = med[[metric]] / b[[metric]][1],
      stringsAsFactors = FALSE)
    scaling[[length(scaling) + 1L]] <- vals
    ok <- is.finite(d$input_dimension) & is.finite(d[[metric_map[[metric]]]]) &
      d$input_dimension > 0 & d[[metric_map[[metric]]]] > 0
    fit <- if (sum(ok) >= 10L) lm(log(d[[metric_map[[metric]]]][ok]) ~ log(d$input_dimension[ok])) else NULL
    ci <- if (is.null(fit)) c(NA_real_, NA_real_) else confint(fit)[2L, ]
    slope_rows[[length(slope_rows) + 1L]] <- data.frame(series = s, metric = metric,
      n_independent_runs = sum(ok), exponent = if (is.null(fit)) NA_real_ else unname(coef(fit)[2L]),
      ci95_low = ci[1L], ci95_high = ci[2L], r_squared = if (is.null(fit)) NA_real_ else summary(fit)$r.squared)
  }
}
table5 <- bind_rows(scaling)
write.csv(table5, file.path(output, "tables/table5_empirical_scalability.csv"), row.names = FALSE)
write.csv(bind_rows(slope_rows), file.path(output, "tables/table9_loglog_slopes.csv"), row.names = FALSE)

# Figure 1: core runtime and peak RSS, with replicate quartiles.
f1 <- bind_rows(
  plot_abc %>% transmute(series_plot, x, scenario, metric = "Core runtime (s)",
    median = median_core_sec, q25 = q25_core_sec, q75 = q75_core_sec),
  plot_abc %>% transmute(series_plot, x, scenario, metric = "Peak RSS (GiB)",
    median = median_peak_rss_mib / 1024, q25 = q25_peak_rss_mib / 1024, q75 = q75_peak_rss_mib / 1024))
p1 <- ggplot(f1, aes(x, median, colour = series_plot, group = series_plot)) +
  geom_line() + geom_point(size = 2) + geom_errorbar(aes(ymin = q25, ymax = q75), width = 0) +
  facet_grid(metric ~ series_plot, scales = "free") + scale_colour_manual(values = pal) +
  scale_x_log10() + scale_y_log10() + labs(title = "Overall computational scalability",
    x = "Scenario dimension", y = NULL, colour = "Series")
save_plot(p1, "figure1_overall_scalability", 11, 7)

# Figure 2: per-run stage categories. Percentages are computed within run before averaging.
core <- c("load_and_check_R_packages", "load_validation_summary", "load_pedigree_file",
  "load_individual_metadata", "load_genotyped_IDs", "load_marker_IDs", "load_PLINK_FAM",
  "load_PLINK_BIM", "validate_scenario_counts_and_ID_order", "open_memory_mapped_BEDMatrix",
  "clean_parent_ID_fields", "construct_pedigree_object", "compute_Li_from_pedigree",
  "build_Hx_input", "prepare_reduced_Masuda_CHOLMOD_solver", "HutchPP_50_vectors",
  "randomized_PCA_rho5_q4_l20")
stage_cat <- function(x) ifelse(x == "load_and_check_R_packages", "R package loading",
  ifelse(x %in% input_stages, "Input loading",
  ifelse(x == "construct_pedigree_object", "Pedigree object",
  ifelse(x == "compute_Li_from_pedigree", "getLInv / pedigree factor",
  ifelse(x == "prepare_reduced_Masuda_CHOLMOD_solver", "Masuda solver setup",
  ifelse(x == "HutchPP_50_vectors", "Hutch++",
  ifelse(x == "randomized_PCA_rho5_q4_l20", "Randomized PCA", "Other core operations")))))))
core_raw <- stages %>% filter(stage %in% core) %>% mutate(category = stage_cat(stage)) %>%
  group_by(scenario, replicate, category) %>% summarise(sec = sum(elapsed_sec), .groups = "drop") %>%
  group_by(scenario, replicate) %>% mutate(percent = 100 * sec / sum(sec)) %>% ungroup()
stage_plot <- bind_rows(
  core_raw %>% group_by(scenario, category) %>% summarise(value = median(sec), .groups = "drop") %>% mutate(scale = "Seconds"),
  core_raw %>% group_by(scenario, category) %>% summarise(value = mean(percent), .groups = "drop") %>% mutate(scale = "Mean within-run percent")) %>%
  left_join(scenario_stats %>% select(scenario, series), by = "scenario") %>%
  filter(series %in% c("A", "B", "C", "Baseline"))
write.csv(stage_plot, file.path(output, "tables/table2_stage_decomposition.csv"), row.names = FALSE)
p2 <- ggplot(stage_plot, aes(scenario, value, fill = category)) + geom_col() +
  facet_wrap(~scale, scales = "free_y", ncol = 1) + coord_flip() +
  labs(title = "Measured computational time by stage", x = NULL, y = NULL, fill = "Stage")
save_plot(p2, "figure2_stage_decomposition", 10, 8)

# Figure 3: matrix-vector diagnostic probes.
p3d <- product_stats %>% select(scenario, median_getGx_sec, q25_getGx_sec, q75_getGx_sec,
  median_getHx_sec, q25_getHx_sec, q75_getHx_sec) %>% pivot_longer(-scenario,
  names_to = c("stat", "operator"), names_pattern = "(median|q25|q75)_get(Gx|Hx)_sec",
  values_to = "seconds") %>% pivot_wider(names_from = stat, values_from = seconds) %>%
  left_join(scenario_stats %>% select(scenario, pedigree_n, genotyped_n, markers), by = "scenario")
p3d <- bind_rows(
  p3d %>% filter(grepl("^A_", scenario)) %>% mutate(series = "A", x = pedigree_n),
  p3d %>% filter(grepl("^B_", scenario)) %>% mutate(series = "B", x = genotyped_n),
  p3d %>% filter(grepl("^C_", scenario)) %>% mutate(series = "C", x = markers),
  p3d %>% filter(scenario == baseline) %>% mutate(series = "A", x = 100000),
  p3d %>% filter(scenario == baseline) %>% mutate(series = "B", x = 10000),
  p3d %>% filter(scenario == baseline) %>% mutate(series = "C", x = 50000))
p3 <- ggplot(p3d, aes(x, median, colour = operator, group = operator)) + geom_line() + geom_point() +
  geom_errorbar(aes(ymin = q25, ymax = q75), width = 0) + facet_wrap(~series, scales = "free_x") +
  scale_x_log10() + scale_y_log10() + labs(title = "Matrix-vector product diagnostics",
    x = "Varied dimension", y = "Elapsed time for 8 right-hand sides (s)", colour = "Operator")
save_plot(p3, "figure3_matrix_products", 10, 5)

# Figure 4: empirical getGx against a theoretical linear g*m reference.
f4 <- table5 %>% filter(metric == "getGx") %>% mutate(reference = median_value[scenario == baseline][1] * dimension_ratio_to_baseline,
  model = "Observed")
theory <- f4 %>% distinct(series, scenario, input_dimension, dimension_ratio_to_baseline, reference) %>%
  mutate(median_value = reference, model = "Linear reference O(g x m)")
p4 <- ggplot(bind_rows(f4, theory), aes(input_dimension, median_value, colour = model,
    group = interaction(series, model), linetype = model)) +
  geom_line() +
  geom_point() + facet_wrap(~series, scales = "free_x") + scale_x_log10() + scale_y_log10() +
  labs(title = "Observed getGx time and linear input-size reference", x = "Varied dimension",
    y = "getGx diagnostic elapsed time (s)", colour = NULL,
    caption = "Reference scales with g x m; agreement is not proof of asymptotic complexity.")
save_plot(p4, "figure4_getGx_linear_reference", 10, 5)

# Figure 5: input loading against core runtime.
p5 <- plot_abc %>%
  select(scenario, series_plot, x, median_input_loading_sec, q25_input_loading_sec,
    q75_input_loading_sec, median_core_sec, q25_core_sec, q75_core_sec) %>%
  pivot_longer(c(median_input_loading_sec, median_core_sec), names_to = "measure", values_to = "seconds") %>%
  ggplot(aes(x, seconds, colour = series_plot, group = series_plot)) + geom_line() + geom_point() +
  geom_errorbar(aes(ymin = ifelse(measure == "median_input_loading_sec", q25_input_loading_sec, q25_core_sec),
    ymax = ifelse(measure == "median_input_loading_sec", q75_input_loading_sec, q75_core_sec)), width = 0) +
  facet_grid(measure ~ series_plot, scales = "free") + scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal) + labs(title = "Input loading and core runtime", x = "Varied dimension",
    y = "Median elapsed time (s)", colour = "Series")
save_plot(p5, "figure5_input_loading", 10, 5)

# Figure 6: actual per-run variability, not reconstructed from quartiles.
f6 <- bind_rows(
  runs %>% transmute(scenario, series, measure = "Core runtime (s)", value = end_to_end_core_elapsed_sec),
  runs %>% transmute(scenario, series, measure = "Peak RSS (GiB)", value = process_peak_rss_mib / 1024))
p6 <- ggplot(f6, aes(scenario, value, fill = series)) + geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = .15, alpha = .35, size = .7) + facet_wrap(~measure, scales = "free_y", ncol = 1) +
  coord_flip() + scale_fill_manual(values = pal) + labs(title = "Run-to-run reproducibility",
    x = NULL, y = NULL, fill = "Series")
save_plot(p6, "figure6_run_variability", 10, 9)

# Figure 7: runtime-memory trade-off.
p7 <- ggplot(scenario_stats, aes(median_peak_rss_mib / 1024, median_core_sec, colour = series, label = scenario)) +
  geom_point(size = 2.5) + geom_text(check_overlap = TRUE, nudge_y = .04) + scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal) + labs(title = "Runtime-memory trade-off", x = "Median peak RSS (GiB)",
    y = "Median core runtime (s)", colour = "Series")
save_plot(p7, "figure7_runtime_memory", 9, 6)

# Figure 8: theoretical storage; BED size is also measured from files.
bed_measured <- runs %>% group_by(scenario) %>% summarise(bed_measured_bytes = median(bed_bytes), .groups = "drop")
storage <- scenario_stats %>% left_join(bed_measured, by = "scenario") %>% mutate(cells = as.double(genotyped_n) * markers,
  bed_theoretical_bytes = 3 + as.double(markers) * ceiling(genotyped_n / 4),
  dense_integer_bytes = 4 * cells, dense_double_bytes = 8 * cells,
  one_double_block_bytes = 8 * as.double(genotyped_n) * 500)
storage_long <- storage %>% select(scenario, bed_measured_bytes, bed_theoretical_bytes,
  dense_integer_bytes, dense_double_bytes, one_double_block_bytes) %>% pivot_longer(-scenario,
  names_to = "representation", values_to = "bytes") %>% mutate(GiB = bytes / 1024^3)
write.csv(storage_long, file.path(output, "tables/table8_storage_requirements.csv"), row.names = FALSE)
p8 <- ggplot(storage_long, aes(scenario, GiB, fill = representation)) + geom_col(position = "dodge") +
  coord_flip() + scale_y_log10() + labs(title = "Genotype storage and working-memory estimates",
    subtitle = "BED measured and formula-based; dense matrices and a 500-marker double block are theoretical",
    x = NULL, y = "GiB (log scale)", fill = "Representation")
save_plot(p8, "figure8_storage_requirements", 11, 8)

# Figure 9: log-log empirical relationships, using scenario medians.
p9scale <- table5 %>% filter(metric %in% c("core", "getGx", "getHx", "peak_rss_mib", "input_loading")) %>%
  mutate(metric = recode(metric, core = "Core runtime", getGx = "getGx diagnostic",
    getHx = "getHx diagnostic", peak_rss_mib = "Peak RSS", input_loading = "Input loading")) %>%
  filter(is.finite(median_value), median_value > 0, input_dimension > 0)
p9 <- ggplot(p9scale, aes(input_dimension, median_value, colour = series, group = series)) +
  geom_point() + geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = .5) +
  facet_grid(metric ~ series, scales = "free") + scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal) + labs(title = "Empirical log-log scaling",
    x = "Varied input dimension (log scale)", y = "Scenario median (log scale)", colour = "Series",
    caption = "Fitted slopes are descriptive for the tested range, not asymptotic complexity proofs.")
save_plot(p9, "figure9_empirical_loglog_scaling", 11, 12)

# Table of theoretical complexity; empirical slopes remain separate.
complexity <- data.frame(operation = c("Dense full eigendecomposition", "Dense relationship matrix storage",
  "Implicit pedigree product", "Implicit genomic product", "Implicit hybrid product",
  "PLINK BED genotype storage", "Genotype block working memory", "Randomized PCA working matrices",
  "Auxiliary Cholesky storage"), order = c("O(n^3)", "O(n^2)", "O(n)", "O(g m)",
  "O(n + g m + s), conditional", "O(g m)", "O(g b)", "O(n l)", "O(s)"),
  definition = c("Full dense eigendecomposition", "Store an n by n dense matrix",
  "Pedigree operator application", "Genomic operator application", "Depends on auxiliary-system operations",
  "Two-bit genotypes", "One block of b markers", "Sketch and basis work arrays", "s non-zero factor entries"),
  evidence_status = c("Theoretical", "Theoretical", "Theoretical operator bound", "Theoretical operator bound",
  "Conditional; verify auxiliary operations", "Storage formula", "Implementation blockSize = 500",
  "Algorithmic working-array bound", "Depends on sparsity/fill") )
write.csv(complexity, file.path(output, "tables/table_complexity_framework.csv"), row.names = FALSE)

# PCA display data: first replicate per scenario, population-stratified sample.
pca_rows <- list(); eigen_rows <- list()
input_dir <- file.path(input, "scenario_inputs")
if (!dir.exists(input_dir)) input_dir <- input
for (scenario in unique(runs$scenario)) {
  result_path <- file.path(input, "run_results", scenario, "rep1", "pca_result.rds")
  if (!file.exists(result_path)) next
  meta_path <- file.path(input_dir, scenario, "individuals.txt")
  if (!file.exists(meta_path)) next
  fit <- readRDS(result_path)
  scores <- fit$scores
  ids <- rownames(scores)
  if (is.null(ids)) stop("PCA scores lack row IDs in ", result_path)
  meta <- read.delim(meta_path, stringsAsFactors = FALSE)
  idx <- match(ids, meta$id)
  if (anyNA(idx)) stop("Some PCA score IDs do not match individual metadata in ", scenario)
  eigen_rows[[length(eigen_rows) + 1L]] <- data.frame(scenario = scenario,
    component = seq_along(fit$eigenvalues), eigenvalue = fit$eigenvalues,
    variance_proportion = fit$variance_proportions)
  set.seed(9417)
  groups <- split(seq_along(ids), meta$population[idx])
  keep <- unlist(lapply(groups, function(ii) sample(ii, min(length(ii), 1500L))), use.names = FALSE)
  pca_rows[[length(pca_rows) + 1L]] <- data.frame(scenario = scenario, replicate = 1L,
    id = ids[keep], population = meta$population[idx][keep], cohort = meta$cohort[idx][keep],
    PC1 = scores[keep, 1L], PC2 = scores[keep, 2L])
}
if (length(pca_rows)) {
  pca_sample <- bind_rows(pca_rows)
  pca_eigen <- bind_rows(eigen_rows)
  write.csv(pca_sample, file.path(output, "analysis_summary/pca_rep1_stratified_sample.csv"), row.names = FALSE)
  write.csv(pca_eigen, file.path(output, "tables/pca_eigenvalues_rep1.csv"), row.names = FALSE)
  p10 <- ggplot(pca_sample, aes(PC1, PC2, colour = population)) + geom_point(alpha = .55, size = .45) +
    facet_wrap(~scenario, scales = "free", ncol = 2) +
    labs(title = "Randomized PCA scores by scenario (replicate 1)",
      subtitle = "Up to 1,500 animals sampled per population group and scenario; axes are scenario-specific",
      x = "PC1 score", y = "PC2 score", colour = "Population")
  save_plot(p10, "figure10_pca_scores_rep1", 12, 16)
}

# Basic HTML exports alongside CSVs.
html_table <- function(csv) {
  x <- read.csv(csv, check.names = FALSE)
  esc <- function(z) gsub("&", "&amp;", gsub("<", "&lt;", as.character(z), fixed = TRUE), fixed = TRUE)
  headers <- paste0("<th>", esc(names(x)), "</th>", collapse = "")
  rows <- apply(x, 1L, function(r) paste0("<tr>", paste0("<td>", esc(r), "</td>", collapse = ""), "</tr>"))
  html_path <- file.path(dirname(csv), paste0(tools::file_path_sans_ext(basename(csv)), ".html"))
  writeLines(c("<!doctype html><meta charset='utf-8'><style>body{font-family:Arial}table{border-collapse:collapse}th,td{border:1px solid #ccc;padding:5px;text-align:right}th:first-child,td:first-child{text-align:left}</style>",
    paste0("<table><thead><tr>", headers, "</tr></thead><tbody>", paste(rows, collapse = ""), "</tbody></table>")), html_path)
}
for (f in list.files(file.path(output, "tables"), pattern = "\\.csv$", full.names = TRUE)) html_table(f)

writeLines(c("A/B/C analysis generated from the 100 completed independent runs.",
  "The common baseline is reused for series comparisons but counted once in total-run counts.",
  "Core time is the recorded end-to-end stage sum through PCA; diagnostics and result saving are reported separately.",
  "getGx/getHx durations are diagnostic calls with eight right-hand sides, not isolated algorithmic constants.",
  "BEDMatrix opening time is separate from genotype access during Hutch++/PCA; physical disk reads were not inferred from zeros.",
  "Empirical log-log slopes describe the tested sizes and are not proofs of asymptotic Big-O complexity.",
  "PCA display uses replicate 1 and a population-stratified sample; raw scores for every replicate remain in run_results/*/rep*/pca_result.rds.",
  "Theoretical storage estimates are distinct from measured process peak RSS."),
  file.path(output, "analysis_summary/analysis_notes.txt"))
cat("Report analysis complete. Tables:", normalizePath(file.path(output, "tables")),
  " Figures:", normalizePath(file.path(output, "figures")), "\n")
