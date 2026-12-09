args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: recover_full_genotyped_run.R SCENARIO_INPUT_DIR PARTIAL_RUN_DIR")
input <- normalizePath(args[[1L]], mustWork = TRUE)
out <- normalizePath(args[[2L]], mustWork = TRUE)
if (basename(input) != "B_n100000_g100000_m50000")
  stop("Recovery is only for the all-genotyped B100 scenario.")
if (file.exists(file.path(out, "summary.csv")) || file.exists(file.path(out, "COMPLETE")))
  stop("Summary or COMPLETE already exists; preserving existing run output.")
stderr <- paste0(out, ".stderr")
if (!file.exists(stderr) || !any(grepl("Expected one reduced CHOLMOD factorization reused in the run",
  readLines(stderr, warn = FALSE), fixed = TRUE)))
  stop("The partial run did not stop at the known all-genotyped factorization assertion.")

meta <- read.csv(file.path(input, "validation_summary.csv"), stringsAsFactors = FALSE)
ped <- read.delim(file.path(input, "pedigree.txt"), colClasses = "character", stringsAsFactors = FALSE)
ids <- readLines(file.path(input, "genotyped_ids.txt"), warn = FALSE)
fam <- read.table(file.path(input, "genotypes.fam"), header = FALSE,
  colClasses = "character", stringsAsFactors = FALSE)
bim <- read.table(file.path(input, "genotypes.bim"), header = FALSE, sep = "\t",
  quote = "", comment.char = "", colClasses = "character", stringsAsFactors = FALSE)
if (nrow(meta) != 1L || meta$pedigree[[1L]] != 100000L ||
    meta$genotyped[[1L]] != 100000L || meta$markers[[1L]] != 50000L ||
    nrow(ped) != 100000L || nrow(fam) != 100000L || nrow(bim) != 50000L ||
    !identical(fam[[2L]], ids) || !setequal(ped$id, ids))
  stop("Scenario inputs do not confirm that every pedigree animal is genotyped.")

result_path <- file.path(out, "pca_result.rds")
stage_path <- file.path(out, "stage_timings.csv")
manifest_path <- file.path(out, "run_manifest.txt")
if (!file.exists(result_path) || !file.exists(stage_path) || !file.exists(manifest_path))
  stop("The PCA result or run evidence is missing; cannot recover this run.")
fit <- readRDS(result_path)
if (!is.matrix(fit$scores) || nrow(fit$scores) != nrow(ped) ||
    !identical(rownames(fit$scores), ped$id) ||
    any(!is.finite(fit$scores)) || any(!is.finite(fit$eigenvalues)) ||
    !all(is.finite(fit$variance_proportions)) || !is.finite(fit$trace_estimate))
  stop("Saved PCA output failed dimension, ID-order, or finite-value checks.")

stages <- read.csv(stage_path, stringsAsFactors = FALSE)
needed <- c("load_and_check_R_packages", "load_validation_summary", "load_pedigree_file",
  "load_individual_metadata", "load_genotyped_IDs", "load_marker_IDs", "load_PLINK_FAM",
  "load_PLINK_BIM", "validate_scenario_counts_and_ID_order", "open_memory_mapped_BEDMatrix",
  "clean_parent_ID_fields", "construct_pedigree_object", "compute_Li_from_pedigree",
  "build_Hx_input", "prepare_reduced_Masuda_CHOLMOD_solver", "HutchPP_50_vectors",
  "randomized_PCA_rho5_q4_l20", "diagnostic_getGx_8_rhs", "diagnostic_getHx_8_rhs",
  "save_PCA_result")
if (!all(needed %in% stages$stage)) stop("Some required stage timings are missing.")
core <- needed[!needed %in% c("diagnostic_getGx_8_rhs", "diagnostic_getHx_8_rhs", "save_PCA_result")]
one <- function(stage) stages$elapsed_sec[match(stage, stages$stage)]
manifest_lines <- readLines(manifest_path, warn = FALSE)
manifest_value <- function(key) {
  line <- grep(paste0("^", key, ":"), manifest_lines, value = TRUE)
  if (length(line) != 1L) return(NA_real_)
  suppressWarnings(as.numeric(sub("^[^:]+:[[:space:]]*", "", line)))
}
summary <- data.frame(scenario = basename(input), replicate = as.integer(sub("^rep", "", basename(out))),
  pedigree_n = 100000L, genotyped_n = 100000L, markers = 50000L,
  genotype_percent_of_pedigree = 100,
  solver = "reduced; no non-genotyped auxiliary system or CHOLMOD factorization",
  factor_class = "none (zero-dimensional auxiliary system)", factorization_count = 0L,
  hutchpp_vectors = 50L, pca_components = length(fit$eigenvalues),
  end_to_end_core_elapsed_sec = sum(stages$elapsed_sec[match(core, stages$stage)]),
  diagnostic_getGx_elapsed_sec = one("diagnostic_getGx_8_rhs"),
  diagnostic_getHx_elapsed_sec = one("diagnostic_getHx_8_rhs"),
  result_save_elapsed_sec = one("save_PCA_result"),
  bed_bytes = file.info(file.path(input, "genotypes.bed"))$size,
  bim_bytes = file.info(file.path(input, "genotypes.bim"))$size,
  fam_bytes = file.info(file.path(input, "genotypes.fam"))$size,
  pedigree_bytes = file.info(file.path(input, "pedigree.txt"))$size,
  individuals_bytes = file.info(file.path(input, "individuals.txt"))$size,
  genotype_IDs_bytes = file.info(file.path(input, "genotyped_ids.txt"))$size,
  marker_IDs_bytes = file.info(file.path(input, "marker_ids.txt"))$size,
  Li_object_bytes = manifest_value("Li object bytes"),
  BEDMatrix_wrapper_bytes = manifest_value("BEDMatrix wrapper bytes"),
  stringsAsFactors = FALSE)
utils::write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
writeLines(c("PCA/Hutch++ outputs and all stages validated after recovery.",
  "The original job exited 1 only because its post-run check incorrectly required one factorization.",
  "All pedigree animals are genotyped; the reduced auxiliary system has dimension zero.",
  "Zero CHOLMOD factorizations is the correct result for this scenario.",
  "The original stderr and time/accounting evidence are preserved."),
  file.path(out, "POSTRUN_VALIDATION_NOTE.txt"))
writeLines("Recovered after validating saved PCA output and corrected zero-dimensional solver expectation.",
  file.path(out, "COMPLETE"))
print(summary, row.names = FALSE)
