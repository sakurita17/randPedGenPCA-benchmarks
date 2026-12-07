# Step 7: Generate compact summary tables and plots from the completed benchmark.
#
# How to use it in RStudio:
#   1. Session > Set Working Directory > choose the folder test/scaling
#   2. Click Source
#
# It reads all_runs.csv and all_stage_timings.csv (made by step 6).
# The plots are saved as PNG and also shown in the Plots panel.

library(dplyr)
library(tidyr)
library(ggplot2)

# ---- Settings (the only part you need to edit) ----

results_dir <- "results/20261130_cattle_pedigree_genotype_marker_scalability"

tables_dir  <- file.path(results_dir, "tables")            # input tables
tables_out  <- file.path(results_dir, "tables")            # new tables
figures_out <- file.path(results_dir, "figures")           # new plots
summary_out <- file.path(results_dir, "analysis_summary")  # notes

# This script does not create folders: they must already exist.
for (folder in c(tables_dir, tables_out, figures_out, summary_out))
  if (!dir.exists(folder))
    stop("Folder not found: ", folder, ". Is the working directory test/scaling?")

# ---- Read and check the data ----

runs_path <- file.path(tables_dir, "all_runs.csv")
stages_path <- file.path(tables_dir, "all_stage_timings.csv")
if (!file.exists(runs_path) || !file.exists(stages_path))
  stop("all_runs.csv or all_stage_timings.csv not found in ", tables_dir)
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

# Tables and plots report the mean and the standard deviation (sd) of the runs.
scenario_stats <- runs %>%
  group_by(scenario, pedigree_n, genotyped_n, markers) %>%
  summarise(
    replicates = n(),
    mean_core_sec = mean(end_to_end_core_elapsed_sec),
    sd_core_sec = sd(end_to_end_core_elapsed_sec),
    mean_getGx_sec = mean(diagnostic_getGx_elapsed_sec),
    mean_getHx_sec = mean(diagnostic_getHx_elapsed_sec),
    mean_peak_rss_mib = mean(process_peak_rss_mib, na.rm = TRUE),
    sd_peak_rss_mib = sd(process_peak_rss_mib),
    mean_bed_bytes = mean(bed_bytes),
    mean_package_bytes = mean(bed_bytes + bim_bytes + fam_bytes +
      pedigree_bytes + individuals_bytes + genotype_IDs_bytes + marker_IDs_bytes),
    .groups = "drop"
  )

stage_stats <- stages %>%
  group_by(scenario, stage, stage_label) %>%
  summarise(
    replicates = n(),
    mean_elapsed_sec = mean(elapsed_sec),
    sd_elapsed_sec = sd(elapsed_sec),
    mean_user_cpu_sec = mean(user_cpu_sec),
    mean_system_cpu_sec = mean(system_cpu_sec),
    mean_process_hwm_rss_mib = mean(process_hwm_rss_mib, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(scenario_stats, file.path(tables_out, "table_scenario_statistics.csv"), row.names = FALSE)
write.csv(stage_stats, file.path(tables_out, "table_stage_statistics.csv"), row.names = FALSE)

# Explicitly test PLINK 2-bit BED storage against its expected size.
storage_stats <- scenario_stats %>%
  mutate(expected_bed_bytes = 3 + as.double(markers) * ceiling(genotyped_n / 4),
         bed_size_matches_PLINK_formula = mean_bed_bytes == expected_bed_bytes,
         genotype_matrix_cells = as.double(genotyped_n) * markers,
         dense_double_matrix_bytes = 8 * genotype_matrix_cells)
write.csv(storage_stats, file.path(tables_out, "table_storage.csv"), row.names = FALSE)
storage_reference <- data.frame(genotype_matrix_cells = range(storage_stats$genotype_matrix_cells)) %>%
  mutate(expected_bed_bytes = genotype_matrix_cells / 4)
p_storage <- ggplot(storage_stats, aes(x = genotype_matrix_cells,
    y = mean_bed_bytes, colour = scenario)) +
  geom_line(data = storage_reference, aes(x = genotype_matrix_cells, y = expected_bed_bytes),
    inherit.aes = FALSE, linetype = "dashed", colour = "grey40") +
  geom_point(size = 2.5) +
  geom_text(aes(label = scenario), check_overlap = TRUE, hjust = 0, nudge_x = .04) +
  scale_x_log10() + scale_y_log10() +
  labs(title = "PLINK BED storage versus genotype matrix dimensions",
    subtitle = "Dashed line: approximately one quarter byte per genotype (2-bit PLINK encoding)",
    x = "Genotyped individuals × SNP markers (cells; log scale)",
    y = "BED file size (bytes; log scale)") +
  theme_minimal(base_size = 11) + theme(legend.position = "none")
if (interactive()) print(p_storage)  # show it in RStudio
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
  make_series("A: pedigree size", "^A_", "pedigree_n", "Pedigree individuals"),
  make_series("B: genotyped individuals", "^B_", "genotyped_n", "Genotyped individuals"),
  make_series("C: marker count", "^C_", "markers", "SNP markers")
)
names(series_data) <- c("A", "B", "C")

# Attach each mean stage time to the x-axis for its series, duplicating the shared
# baseline into A/B/C for display without duplicating the benchmark run itself.
plot_stage_data <- bind_rows(lapply(series_data, `[[`, "stages"))
plot_run_data <- bind_rows(lapply(series_data, `[[`, "runs"))
write.csv(plot_stage_data, file.path(tables_out, "table_series_stage_statistics.csv"), row.names = FALSE)

for (series in names(series_data)) {
  d <- series_data[[series]]
  p_time <- ggplot(d$stages, aes(x = x, y = mean_elapsed_sec,
      colour = stage_label, group = stage_label)) +
    geom_line(linewidth = .7) +
    geom_point(size = 2) +
    geom_errorbar(aes(ymin = mean_elapsed_sec - sd_elapsed_sec,
        ymax = mean_elapsed_sec + sd_elapsed_sec), width = 0) +
    scale_x_log10() + scale_y_log10() +
    labs(title = paste("Stage time scaling:", series), x = d$runs$x_label[1],
      y = "Elapsed time (seconds; mean ± SD; log scale)", colour = "Stage") +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom")
  if (interactive()) print(p_time)  # show it in RStudio
  ggsave(file.path(figures_out, paste0("runtime_scaling_", series, ".png")),
    p_time, width = 8, height = 5, dpi = 300)

  p_rss <- ggplot(d$runs, aes(x = x, y = mean_peak_rss_mib)) +
    geom_line(linewidth = .7, colour = "#2166AC") +
    geom_point(size = 2, colour = "#2166AC") +
    geom_errorbar(aes(ymin = mean_peak_rss_mib - sd_peak_rss_mib,
        ymax = mean_peak_rss_mib + sd_peak_rss_mib),
      width = 0, colour = "#2166AC") +
    scale_x_log10() + scale_y_log10() +
    labs(title = paste("Peak process RSS:", series), x = d$runs$x_label[1],
      y = "Peak RSS (MiB; mean ± SD; log scale)") +
    theme_minimal(base_size = 12)
  if (interactive()) print(p_rss)  # show it in RStudio
  ggsave(file.path(figures_out, paste0("memory_scaling_", series, ".png")),
    p_rss, width = 7, height = 5, dpi = 300)
}

metrics <- c("mean_core_sec", "mean_getGx_sec", "mean_getHx_sec",
  "mean_peak_rss_mib", "mean_bed_bytes", "mean_package_bytes")
axis_fields <- c(A = "pedigree_n", B = "genotyped_n", C = "markers")
axis_labels <- c(A = "pedigree individuals", B = "genotyped individuals", C = "SNP markers")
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

# ---- Figures and tables for the article ----
# Saved as PDF, with names that start with "article_".

article_theme <- theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_blank(), strip.text = element_text(face = "bold"),
        panel.spacing.x = unit(5, "mm"))
short_numbers <- scales::label_number(scale_cut = scales::cut_short_scale())  # 100K, 1M
plain_numbers <- scales::label_number(drop0trailing = TRUE, big.mark = ",")

# One row per scenario and series. The baseline appears in the three series.
article_data <- plot_run_data %>%
  mutate(panel = case_match(x_label,
    "Pedigree individuals" ~ "A: pedigree individuals (n)",
    "Genotyped individuals" ~ "B: genotyped individuals (g)",
    "SNP markers" ~ "C: SNP markers (m)"))

# Article figure 1: PCA of the scenario with one million individuals (replicate 1).
# To keep the plot readable, it shows up to 1,500 individuals per population.
pca_scenario <- "A_n1000000_g10000_m50000"
pca <- readRDS(file.path(results_dir, "run_results", pca_scenario, "rep1", "pca_result.rds"))
individuals <- read.delim(file.path(results_dir, "scenario_inputs", pca_scenario, "individuals.txt"))
individuals <- individuals[match(rownames(pca$scores), individuals$id), ]
if (anyNA(individuals$id)) stop("Some individuals in the PCA are not in individuals.txt")
set.seed(9417)
pca_data <- data.frame(population = individuals$population,
                       PC1 = pca$scores[, 1], PC2 = pca$scores[, 2]) %>%
  group_by(population) %>%
  slice_sample(n = 1500) %>%
  ungroup() %>%
  slice_sample(prop = 1)  # mix the order, so no population hides another
pc_percent <- round(100 * pca$variance_proportions, 1)

article_fig1 <- ggplot(pca_data, aes(PC1, PC2, colour = population, shape = population)) +
  geom_point(size = 1, alpha = .6) +
  scale_colour_manual(values = c(A = "#0072B2", B = "#D55E00", AB = "#009E73"),
                      breaks = c("A", "B", "AB")) +
  scale_shape_manual(values = c(A = 16, B = 17, AB = 15), breaks = c("A", "B", "AB")) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(x = paste0("PC1 (", pc_percent[1], "%)"), y = paste0("PC2 (", pc_percent[2], "%)"),
       colour = "Population", shape = "Population") +
  article_theme
if (interactive()) print(article_fig1)
ggsave(file.path(figures_out, "article_figure1_pca.pdf"), article_fig1, width = 6, height = 4.5)

# Article figure 2: time and memory when n, g or m grows (mean and SD of 10 runs).
# Dashed line = linear reference (slope = 1): twice the data, twice the time or memory.
# The SD bars have no caps. For RAM the SD is so small that the point hides it.
fig2_data <- bind_rows(
  article_data %>% transmute(panel, x, measure = "Time (s)",
                             mean = mean_core_sec, sd = sd_core_sec),
  article_data %>% transmute(panel, x, measure = "Peak RAM (GiB)",
                             mean = mean_peak_rss_mib / 1024, sd = sd_peak_rss_mib / 1024)
) %>%
  mutate(measure = factor(measure, levels = c("Time (s)", "Peak RAM (GiB)"))) %>%
  group_by(panel, measure) %>%
  mutate(linear_reference = mean[which.min(x)] * x / min(x)) %>%
  ungroup()

article_fig2 <- ggplot(fig2_data, aes(x, mean)) +
  geom_line(aes(y = linear_reference, linetype = "Linear reference (slope = 1)"), colour = "grey50") +
  geom_line(aes(linetype = "Measured (mean ± SD)"), colour = "#0072B2") +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0, linewidth = .7, colour = "#0072B2") +
  geom_point(size = 1.6, colour = "#0072B2") +
  facet_grid(measure ~ panel, scales = "free", switch = "y") +
  scale_x_log10(labels = short_numbers) +
  scale_y_log10(labels = plain_numbers) +
  scale_linetype_manual(breaks = c("Measured (mean ± SD)", "Linear reference (slope = 1)"),
                        values = c("Measured (mean ± SD)" = "solid",
                                   "Linear reference (slope = 1)" = "dashed")) +
  guides(linetype = guide_legend(
    override.aes = list(colour = c("#0072B2", "grey50")))) +
  labs(x = "Size (log scale)", y = NULL, linetype = NULL) +
  article_theme + theme(strip.placement = "outside")
if (interactive()) print(article_fig2)
ggsave(file.path(figures_out, "article_figure2_time_memory.pdf"), article_fig2,
       width = 7.5, height = 5)

# Writes the memory as text, for example "4.0 GiB" or "7,451 GiB".
gib_label <- function(x) {
  paste(ifelse(x < 10, sprintf("%.1f", x), format(round(x), big.mark = ",", trim = TRUE)), "GiB")
}

# Article figure 3: memory to store the full H matrix against RAM used with Hx.
# H was NEVER built: the method only computes products Hx. The size of H is
# calculated (n x n numbers, 8 bytes each), to show the memory that is avoided.
# It uses series A: the pedigree grows, with 10,000 genotyped individuals and 50,000 SNPs.
fig3_data <- series_data$A$runs %>%
  transmute(pedigree_n,
            "Storing the full H matrix (calculated)" = 8 * as.double(pedigree_n)^2 / 1024^3,
            "Using Hx (measured)" = mean_peak_rss_mib / 1024) %>%
  pivot_longer(-pedigree_n, names_to = "method", values_to = "GiB") %>%
  mutate(method = factor(method, levels = unique(method)),
         label = gib_label(GiB))

article_fig3 <- ggplot(fig3_data, aes(pedigree_n, GiB, colour = method, shape = method)) +
  geom_line(linewidth = .8) +
  geom_point(size = 2.5) +
  geom_text(aes(label = label), colour = "grey20", size = 3, vjust = -1.2) +
  scale_x_log10(breaks = unique(fig3_data$pedigree_n), labels = short_numbers,
                expand = expansion(mult = .1)) +
  scale_y_log10(labels = plain_numbers, expand = expansion(mult = c(.08, .12))) +
  scale_colour_manual(values = c("#D55E00", "#0072B2")) +
  scale_shape_manual(values = c(15, 16)) +
  labs(x = "Individuals in the pedigree", y = "Memory (GiB, log scale)",
       colour = NULL, shape = NULL) +
  article_theme + theme(legend.position = "top")
if (interactive()) print(article_fig3)
ggsave(file.path(figures_out, "article_figure3_storage.pdf"), article_fig3,
       width = 6, height = 4)

# Article figure 4: memory when the genotyped individuals or the markers grow.
# The full genotype matrix was NEVER loaded in R: the genotypes are read in blocks.
# Its size is calculated (g x m numbers, 8 bytes each).
# The pedigree always has 100,000 individuals.
fig4_data <- bind_rows(
  series_data$B$runs %>% mutate(panel = "Genotyped individuals (50,000 markers)"),
  series_data$C$runs %>% mutate(panel = "SNP markers (10,000 genotyped individuals)")
) %>%
  transmute(panel, x,
            "Storing the full genotype matrix (calculated)" =
              8 * as.double(genotyped_n) * markers / 1024^3,
            "Using Hx (measured)" = mean_peak_rss_mib / 1024) %>%
  pivot_longer(-c(panel, x), names_to = "method", values_to = "GiB") %>%
  mutate(method = factor(method, levels = unique(method)), label = gib_label(GiB))

# Show the tested sizes on the x axis of each panel.
fig4_breaks <- function(limits) {
  if (max(limits) > 300000) unique(series_data$C$runs$x) else unique(series_data$B$runs$x)
}

article_fig4 <- ggplot(fig4_data, aes(x, GiB, colour = method, shape = method)) +
  geom_line(linewidth = .8) +
  geom_point(size = 2.5) +
  geom_text(aes(label = label), colour = "grey20", size = 2.8, hjust = .85, vjust = -1.1) +
  facet_wrap(~ panel, scales = "free_x", strip.position = "bottom") +
  scale_x_log10(breaks = fig4_breaks, labels = short_numbers, expand = expansion(mult = c(.17, .06))) +
  scale_y_log10(labels = plain_numbers, expand = expansion(mult = c(.08, .12))) +
  scale_colour_manual(values = c("#CC79A7", "#0072B2")) +
  scale_shape_manual(values = c(17, 16)) +
  labs(x = NULL, y = "Memory (GiB, log scale)", colour = NULL, shape = NULL) +
  article_theme +
  theme(legend.position = "top", strip.placement = "outside",
        strip.text = element_text(face = "plain", size = 10))
if (interactive()) print(article_fig4)
ggsave(file.path(figures_out, "article_figure4_genotype_memory.pdf"), article_fig4,
       width = 7.5, height = 4)

# Article table 1: theoretical complexity.
# n = pedigree individuals, g = genotyped individuals, m = markers, l = PCA sketch size,
# b = markers per block (500), s = non-zero values in the Cholesky factor.
article_table1 <- tribble(
  ~type,     ~operation,                                   ~exact_PCA, ~randPedGenPCA,
  "Time",    "Eigendecomposition of H",                    "O(n^3)",   "Not needed",
  "Time",    "H times one vector",                         "O(n^2)",   "O(n + g m + s)",
  "Time",    "Orthogonalisation of the sketch (QR)",       "Not needed", "O(n l^2)",
  "Storage", "Relationship matrix H (rows x columns)",     "O(n^2)",   "Not stored",
  "Storage", "Inverse pedigree factor",                    "Not needed", "O(n)",
  "Storage", "Genotypes (rows x columns)",                 "O(g m), 8 bytes each", "O(g m), 2 bits each (BED)",
  "Storage", "Genotype block in memory",                   "Not needed", "O(g b)",
  "Storage", "PCA working matrices",                       "O(n^2)",   "O(n l)",
  "Storage", "Cholesky factor of the auxiliary system",    "Not needed", "O(s), depends on the pedigree"
)
write.csv(article_table1, file.path(tables_out, "article_table1_complexity.csv"), row.names = FALSE)

# Article table 2: time and memory of each scenario (mean and SD).
article_table2 <- scenario_stats %>%
  mutate(series = ifelse(scenario == baseline, "Baseline", substr(scenario, 1, 1)),
         series = factor(series, levels = c("Baseline", "A", "B", "C"))) %>%
  arrange(series, pedigree_n, genotyped_n, markers) %>%
  transmute(series, pedigree_n, genotyped_n, markers, runs = replicates,
            time_mean_sec = round(mean_core_sec, 1), time_sd_sec = round(sd_core_sec, 1),
            ram_mean_GiB = round(mean_peak_rss_mib / 1024, 3),
            ram_sd_GiB = round(sd_peak_rss_mib / 1024, 4))
write.csv(article_table2, file.path(tables_out, "article_table2_time_memory.csv"), row.names = FALSE)

# Article table 3: time to load the data against time of the methods (mean and SD).
# Loading reads the pedigree, IDs, FAM and BIM files, and only OPENS the BED file.
# The genotypes are read later, in blocks, during Hutch++ and the PCA.
loading_stages <- c(
  "load_validation_summary", "load_pedigree_file", "load_individual_metadata",
  "load_genotyped_IDs", "load_marker_IDs", "load_PLINK_FAM", "load_PLINK_BIM",
  "validate_scenario_counts_and_ID_order", "open_memory_mapped_BEDMatrix")
preparation_stages <- c(
  "clean_parent_ID_fields", "construct_pedigree_object", "compute_Li_from_pedigree",
  "build_Hx_input", "prepare_reduced_Masuda_CHOLMOD_solver")

article_table3 <- read.csv(stages_path) %>%  # read again: "stages" has only some stages
  group_by(scenario, replicate) %>%
  summarise(
    R_packages  = sum(elapsed_sec[stage == "load_and_check_R_packages"]),
    loading     = sum(elapsed_sec[stage %in% loading_stages]),
    preparation = sum(elapsed_sec[stage %in% preparation_stages]),
    HutchPP     = sum(elapsed_sec[stage == "HutchPP_50_vectors"]),
    PCA         = sum(elapsed_sec[stage == "randomized_PCA_rho5_q4_l20"]),
    .groups = "drop") %>%
  mutate(total = R_packages + loading + preparation + HutchPP + PCA,
         loading_percent = 100 * loading / total) %>%
  group_by(scenario) %>%
  summarise(
    across(c(R_packages, loading, preparation, HutchPP, PCA, total),
           list(mean_sec = ~ round(mean(.x), 2), sd_sec = ~ round(sd(.x), 2))),
    loading_percent_of_total = round(mean(loading_percent), 1)) %>%
  left_join(select(scenario_stats, scenario, pedigree_n, genotyped_n, markers), by = "scenario") %>%
  mutate(series = ifelse(scenario == baseline, "Baseline", substr(scenario, 1, 1)),
         series = factor(series, levels = c("Baseline", "A", "B", "C"))) %>%
  arrange(series, pedigree_n, genotyped_n, markers) %>%
  select(series, pedigree_n, genotyped_n, markers, everything(), -scenario)
write.csv(article_table3, file.path(tables_out, "article_table3_loading_vs_methods.csv"),
          row.names = FALSE)

# ---- Notes ----

writeLines(c("A/B/C redesign statistical summaries generated from 100 independent run records.",
  "Means and standard deviations are across replicates within each scenario.",
  "Empirical log-log slopes describe only the tested size range and are not asymptotic Big-O proofs.",
  "PLINK BED storage is compared with 3 + markers * ceiling(genotyped_n / 4) bytes.",
  "Peak RSS is process resident memory; virtual BED mapping size is not treated as resident RAM."),
  file.path(summary_out, "README_analysis.txt"))
cat("Tables:", normalizePath(tables_out), "\nFigures:", normalizePath(figures_out), "\n")
