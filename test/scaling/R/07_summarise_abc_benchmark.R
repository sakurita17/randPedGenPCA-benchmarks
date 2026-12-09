# Step 7: Put all benchmark runs together and summarise them by scenario.
#
# How to use it in RStudio:
#   1. Session > Set Working Directory > choose the folder test/scaling
#   2. Click Source
#
# Each run has its own folder: run_results/<scenario>/<rep>/
# This script reads those folders and writes three tables:
#   all_runs.csv           one row per run (total time and memory)
#   all_stage_timings.csv  one row per stage of each run
#   summary.csv            one row per scenario (median, mean, sd and quartiles)

library(dplyr)

# ---- 0. Settings (the only part you need to edit) ----

results_dir <- "results/20261130_cattle_pedigree_genotype_marker_scalability"

# The tables go here. This script does not create folders: it must already exist.
output_dir <- file.path(results_dir, "tables")
if (!dir.exists(output_dir))
  stop("Folder not found: ", output_dir, ". Is the working directory test/scaling?")

# ---- 1. Find the runs and check that they all finished ----

runs_dir <- file.path(results_dir, "run_results")
if (!dir.exists(runs_dir))
  stop("Folder not found: ", runs_dir, ". Is the working directory test/scaling?")

run_folders <- dirname(list.files(runs_dir, pattern = "^summary\\.csv$",
                                  recursive = TRUE, full.names = TRUE))
if (length(run_folders) == 0) stop("No runs found in ", runs_dir)

# A run that finished correctly has a file called COMPLETE.
unfinished <- run_folders[!file.exists(file.path(run_folders, "COMPLETE"))]
if (length(unfinished) > 0)
  stop("These runs did not finish:\n", paste(unfinished, collapse = "\n"))

# ---- 2. Read the total time and the peak memory of each run ----

# The peak memory (RAM) is in the file <rep>.time, in KiB. We convert it to MiB.
read_peak_memory <- function(folder) {
  time_file <- file.path(folder, paste0(basename(folder), ".time"))
  if (!file.exists(time_file)) stop("Missing memory file: ", time_file)
  memory_line <- grep("Maximum resident set size", readLines(time_file), value = TRUE)
  if (length(memory_line) != 1) stop("Cannot read the peak memory in ", time_file)
  as.numeric(sub("^.*: *", "", memory_line)) / 1024
}

read_run <- function(folder) {
  run <- read.csv(file.path(folder, "summary.csv"))
  if (nrow(run) != 1) stop("Expected one row in summary.csv of ", folder)
  run |>
    mutate(process_peak_rss_mib = read_peak_memory(folder),
           complete = TRUE)  # already checked in part 1
}

# bind_rows() fills with NA any column that a run does not have.
all_runs <- bind_rows(lapply(run_folders, read_run))

# ---- 3. Read the time of each stage ----

read_stages <- function(folder) {
  run <- read.csv(file.path(folder, "summary.csv"))
  read.csv(file.path(folder, "stage_timings.csv")) |>
    mutate(scenario = run$scenario, replicate = run$replicate)
}

all_stages <- bind_rows(lapply(run_folders, read_stages))

# ---- 4. Summarise by scenario ----

# 4a. Total times and memory: median, mean, standard deviation (sd)
#     and quartiles (25% and 75%).
run_summary <- all_runs |>
  group_by(scenario) |>
  summarise(
    runs        = n(),
    pedigree_n  = first(pedigree_n),
    genotyped_n = first(genotyped_n),
    markers     = first(markers),
    across(
      c(end_to_end_core_elapsed_sec, diagnostic_getGx_elapsed_sec,
        diagnostic_getHx_elapsed_sec, result_save_elapsed_sec,
        process_peak_rss_mib),
      list(median = ~ median(.x, na.rm = TRUE),
           mean   = ~ mean(.x, na.rm = TRUE),
           sd     = ~ sd(.x, na.rm = TRUE),
           q25    = ~ quantile(.x, 0.25, na.rm = TRUE, names = FALSE),
           q75    = ~ quantile(.x, 0.75, na.rm = TRUE, names = FALSE)),
      .names = "{.fn}_{.col}"
    )
  )

# 4b. Loading the input has several small stages.
#     First add them up within each run, then take the median of the runs.
input_stages <- c(
  "load_validation_summary", "load_pedigree_file", "load_individual_metadata",
  "load_genotyped_IDs", "load_marker_IDs", "load_PLINK_FAM", "load_PLINK_BIM",
  "validate_scenario_counts_and_ID_order", "open_memory_mapped_BEDMatrix"
)

input_summary <- all_stages |>
  filter(stage %in% input_stages) |>
  group_by(scenario, replicate) |>
  summarise(seconds = sum(elapsed_sec), .groups = "drop") |>
  group_by(scenario) |>
  summarise(input_loading_sec = median(seconds))

# 4c. All the other stages: median time of each one.
stage_summary <- all_stages |>
  group_by(scenario) |>
  summarise(
    load_packages_sec   = median(elapsed_sec[stage == "load_and_check_R_packages"]),
    pedigree_object_sec = median(elapsed_sec[stage == "construct_pedigree_object"]),
    Li_sec              = median(elapsed_sec[stage == "compute_Li_from_pedigree"]),
    solver_setup_sec    = median(elapsed_sec[stage == "prepare_reduced_Masuda_CHOLMOD_solver"]),
    HutchPP_sec         = median(elapsed_sec[stage == "HutchPP_50_vectors"]),
    PCA_sec             = median(elapsed_sec[stage == "randomized_PCA_rho5_q4_l20"]),
    getGx_probe_sec     = median(elapsed_sec[stage == "diagnostic_getGx_8_rhs"]),
    getHx_probe_sec     = median(elapsed_sec[stage == "diagnostic_getHx_8_rhs"]),
    result_save_sec     = median(elapsed_sec[stage == "save_PCA_result"])
  )

# 4d. Join the three parts in one table.
scenario_summary <- run_summary |>
  left_join(stage_summary, by = "scenario") |>
  left_join(input_summary, by = "scenario") |>
  relocate(input_loading_sec, .after = load_packages_sec)

# ---- 5. Save the tables ----

write.csv(all_runs, file.path(output_dir, "all_runs.csv"), row.names = FALSE)
write.csv(all_stages, file.path(output_dir, "all_stage_timings.csv"), row.names = FALSE)
write.csv(scenario_summary, file.path(output_dir, "summary.csv"), row.names = FALSE)

cat("Done:", nrow(all_runs), "runs,", nrow(scenario_summary), "scenarios.\n")
cat("Tables saved in", output_dir, "\n")
