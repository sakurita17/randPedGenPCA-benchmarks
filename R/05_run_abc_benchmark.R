args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Step 5. Usage: R/05_run_abc_benchmark.R SCENARIO_DIR OUTPUT_DIR REP")
scenario_dir <- normalizePath(args[[1L]], mustWork = TRUE)
out <- args[[2L]]
replicate_id <- as.integer(args[[3L]])
stopifnot(length(replicate_id) == 1L, !is.na(replicate_id), replicate_id >= 1L)
if (dir.exists(out)) stop("Output exists; preserve it and choose a new attempt: ", out)
dir.create(out, recursive = TRUE)

proc_io <- function() {
  keys <- c("rchar", "wchar", "syscr", "syscw", "read_bytes", "write_bytes")
  p <- "/proc/self/io"
  if (!file.exists(p)) return(setNames(rep(NA_real_, length(keys)), keys))
  z <- readLines(p, warn = FALSE)
  v <- as.numeric(sub("^[^:]+:[[:space:]]*", "", z))
  names(v) <- sub(":.*$", "", z)
  v[keys]
}
proc_mem <- function() {
  keys <- c("VmRSS", "VmHWM", "VmPeak")
  p <- "/proc/self/status"
  if (!file.exists(p)) return(setNames(rep(NA_real_, length(keys)), keys))
  z <- readLines(p, warn = FALSE)
  vapply(keys, function(k) {
    line <- grep(paste0("^", k, ":"), z, value = TRUE)
    if (length(line) != 1L) return(NA_real_)
    as.numeric(sub("[^0-9].*$", "", sub("^[^:]+:[[:space:]]*", "", line)))
  }, numeric(1L))
}
timings <- list()
measure <- function(stage, expr) {
  cat("START", stage, format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
  flush.console()
  io0 <- proc_io()
  tm <- system.time(value <- force(expr))
  io1 <- proc_io(); mem <- proc_mem(); dio <- io1 - io0
  row <- data.frame(stage = stage,
    elapsed_sec = unname(tm[["elapsed"]]),
    user_cpu_sec = unname(tm[["user.self"]]),
    system_cpu_sec = unname(tm[["sys.self"]]),
    end_stage_rss_mib = unname(mem[["VmRSS"]]) / 1024,
    process_hwm_rss_mib = unname(mem[["VmHWM"]]) / 1024,
    process_vpeak_mib = unname(mem[["VmPeak"]]) / 1024,
    rchar_bytes = unname(dio[["rchar"]]),
    wchar_bytes = unname(dio[["wchar"]]),
    physical_read_bytes = unname(dio[["read_bytes"]]),
    physical_write_bytes = unname(dio[["write_bytes"]]))
  timings[[length(timings) + 1L]] <<- row
  utils::write.table(row, file.path(out, "stage_timings.csv"), sep = ",",
    row.names = FALSE, col.names = !file.exists(file.path(out, "stage_timings.csv")),
    append = file.exists(file.path(out, "stage_timings.csv")))
  cat("END", stage, format(tm[["elapsed"]], digits = 7), "elapsed seconds\n")
  flush.console()
  value
}

measure("load_and_check_R_packages", {
  if (!requireNamespace("BEDMatrix", quietly = TRUE) ||
      as.character(packageVersion("BEDMatrix")) != "2.0.4")
    stop("This benchmark requires BEDMatrix 2.0.4.")
  if (!requireNamespace("pedigreeTools", quietly = TRUE) ||
      !requireNamespace("randPedGenPCA", quietly = TRUE))
    stop("Install pedigreeTools and randPedGenPCA before submitting benchmarks.")
  suppressPackageStartupMessages({ library(pedigreeTools); library(randPedGenPCA) })
  TRUE
})
writeLines(c(capture.output(sessionInfo()),
  paste("BLAS:", extSoftVersion()[["BLAS"]]),
  paste("R_LIBS_USER:", Sys.getenv("R_LIBS_USER")),
  paste("OMP_NUM_THREADS:", Sys.getenv("OMP_NUM_THREADS")),
  paste("MKL_NUM_THREADS:", Sys.getenv("MKL_NUM_THREADS")),
  paste("OPENBLAS_NUM_THREADS:", Sys.getenv("OPENBLAS_NUM_THREADS"))),
  file.path(out, "session_info.txt"))

name <- basename(scenario_dir)
meta <- measure("load_validation_summary", read.csv(
  file.path(scenario_dir, "validation_summary.csv"), stringsAsFactors = FALSE))
ped <- measure("load_pedigree_file", read.delim(file.path(scenario_dir, "pedigree.txt"),
  colClasses = "character", stringsAsFactors = FALSE))
individuals <- measure("load_individual_metadata", read.delim(
  file.path(scenario_dir, "individuals.txt"),
  colClasses = c("character", "character", "character", "integer", "logical"),
  stringsAsFactors = FALSE))
ids <- measure("load_genotyped_IDs", readLines(file.path(scenario_dir,
  "genotyped_ids.txt"), warn = FALSE))
marker_ids <- measure("load_marker_IDs", readLines(file.path(scenario_dir,
  "marker_ids.txt"), warn = FALSE))
fam <- measure("load_PLINK_FAM", read.table(file.path(scenario_dir, "genotypes.fam"),
  header = FALSE, colClasses = "character", stringsAsFactors = FALSE))
bim <- measure("load_PLINK_BIM", read.table(file.path(scenario_dir, "genotypes.bim"),
  header = FALSE, sep = "\t", quote = "", comment.char = "",
  colClasses = "character", stringsAsFactors = FALSE))
n <- nrow(fam); m <- nrow(bim); nped <- nrow(ped)
measure("validate_scenario_counts_and_ID_order", {
  if (n != as.integer(meta$genotyped[[1L]]) ||
    m != as.integer(meta$markers[[1L]]) ||
    nped != as.integer(meta$pedigree[[1L]]) ||
    !identical(fam[[2L]], ids) || !identical(bim[[2L]], marker_ids) ||
    !all(ids %in% individuals$id) || !all(ids %in% ped$id) ||
    sum(individuals$genotyped) != n ||
    file.info(file.path(scenario_dir, "genotypes.bed"))$size !=
      3 + as.double(m) * ceiling(n / 4))
    stop("Scenario files disagree on counts or individual/marker ordering.")
  TRUE
})

M <- measure("open_memory_mapped_BEDMatrix", {
  z <- BEDMatrix::BEDMatrix(file.path(scenario_dir, "genotypes.bed"), n = n, p = m)
  rownames(z) <- fam[[2L]]
  z
})
ped <- measure("clean_parent_ID_fields", {
  ped$id <- as.character(ped$id)
  ped$sire <- as.character(ped$sire); ped$dam <- as.character(ped$dam)
  ped$sire[is.na(ped$sire) | ped$sire == "" | !ped$sire %in% ped$id] <- NA_character_
  ped$dam[is.na(ped$dam) | ped$dam == "" | !ped$dam %in% ped$id] <- NA_character_
  ped
})
ped_object <- measure("construct_pedigree_object", pedigreeTools::pedigree(
  sire = ped$sire, dam = ped$dam, label = ped$id))
rm(ped, individuals, ids, marker_ids, fam, bim, meta); gc(verbose = FALSE)

Li <- measure("compute_Li_from_pedigree", pedigreeTools::getLInv(ped_object))
rm(ped_object); gc(verbose = FALSE)
if (nrow(Li) != nped || !identical(as.character(rownames(Li)),
                                    as.character(colnames(Li))))
  stop("Li size or row/column IDs failed validation.")
writeLines(c(paste("scenario:", name), paste("replicate:", replicate_id),
  paste("benchmark_source_id:", paste(readLines("source_id.txt", warn = FALSE), collapse = "")),
  paste("pedigree_n:", nped), paste("genotyped_n:", n), paste("markers:", m),
  "Li recomputed in this R process: TRUE", "Li reused from prior runs: FALSE",
  paste("Li object bytes:", as.numeric(object.size(Li))),
  paste("BEDMatrix wrapper bytes:", as.numeric(object.size(M)))),
  file.path(out, "run_manifest.txt"))

hx_input <- measure("build_Hx_input", randPedGenPCA:::inputHx(Li, M))
oracle <- measure("prepare_reduced_Masuda_CHOLMOD_solver",
  randPedGenPCA:::makeHxOperator(hx_input, FALSE, "0.5", NULL, 0.01, FALSE,
    500L, solver = "reduced"))
set.seed(123L + replicate_id)
trace <- measure("HutchPP_50_vectors", randPedGenPCA:::hutchHxOracle(
  oracle, rownames(Li), 50L, centredH = FALSE, sketchFrac = 0.5))
set.seed(123L + replicate_id)
fit <- measure("randomized_PCA_rho5_q4_l20", randPedGenPCA:::randHxSVD(
  Li = Li, M = M, centredH = FALSE, centred = "0.5", epsilon = 0.01,
  totVar = trace, rho = 5L, q = 4L, l = 20L, oracle = oracle,
  blockSize = 500L, na.rm = FALSE))
if (!identical(rownames(fit$x), rownames(Li)) || any(!is.finite(fit$x)) ||
    any(!is.finite(fit$d))) stop("PCA outputs failed ID/finite-value checks.")

# These diagnostics run after PCA so they do not prewarm the BED first.
set.seed(100123L + replicate_id)
X_g <- matrix(rnorm(n * 8L), nrow = n, ncol = 8L,
  dimnames = list(rownames(M), paste0("probe", seq_len(8L))))
gx <- measure("diagnostic_getGx_8_rhs", pedigreeTools::getGx(
  M, X_g, centred = "0.5", blockSize = 500L, na.rm = FALSE))
if (!all(is.finite(gx))) stop("getGx diagnostic returned non-finite values.")
X_h <- matrix(rnorm(nped * 8L), nrow = nped, ncol = 8L,
  dimnames = list(rownames(Li), paste0("probe", seq_len(8L))))
hx <- measure("diagnostic_getHx_8_rhs", oracle(X_h))
if (!all(is.finite(hx))) stop("getHx diagnostic returned non-finite values.")
measure("save_PCA_result", saveRDS(list(eigenvalues = fit$d, scores = fit$x,
  variance_proportions = fit$varProps, trace_estimate = trace),
  file.path(out, "pca_result.rds"), compress = FALSE))

diag <- pedigreeTools::masudaDiagnostics(attr(oracle, "masuda"))
expected_factorizations <- as.integer(diag$system_dimension > 0L)
if (diag$factorization_count != expected_factorizations)
  stop("Reduced solver factorization count does not match its auxiliary-system dimension.")
factor_class <- if (diag$factorization_count == 0L)
  "none (zero-dimensional auxiliary system)" else diag$factor_class
times <- do.call(rbind, timings)
utils::write.csv(times, file.path(out, "stage_timings.csv"), row.names = FALSE)
core <- c("load_and_check_R_packages", "load_validation_summary", "load_pedigree_file", "load_individual_metadata",
  "load_genotyped_IDs", "load_marker_IDs", "load_PLINK_FAM", "load_PLINK_BIM",
  "validate_scenario_counts_and_ID_order", "open_memory_mapped_BEDMatrix",
  "clean_parent_ID_fields", "construct_pedigree_object",
  "compute_Li_from_pedigree", "build_Hx_input",
  "prepare_reduced_Masuda_CHOLMOD_solver", "HutchPP_50_vectors",
  "randomized_PCA_rho5_q4_l20")
utils::write.csv(data.frame(scenario = name, replicate = replicate_id,
  pedigree_n = nped, genotyped_n = n, markers = m,
  genotype_percent_of_pedigree = 100 * n / nped,
  solver = if (diag$factorization_count == 0L)
    "reduced; no non-genotyped auxiliary system or CHOLMOD factorization" else
    "reduced + one CHOLMOD factorization reused within this run",
  factor_class = factor_class, factorization_count = diag$factorization_count,
  hutchpp_vectors = 50L, pca_components = length(fit$d),
  end_to_end_core_elapsed_sec = sum(times$elapsed_sec[match(core, times$stage)]),
  diagnostic_getGx_elapsed_sec = times$elapsed_sec[times$stage == "diagnostic_getGx_8_rhs"],
  diagnostic_getHx_elapsed_sec = times$elapsed_sec[times$stage == "diagnostic_getHx_8_rhs"],
  result_save_elapsed_sec = times$elapsed_sec[times$stage == "save_PCA_result"],
  bed_bytes = file.info(file.path(scenario_dir, "genotypes.bed"))$size,
  bim_bytes = file.info(file.path(scenario_dir, "genotypes.bim"))$size,
  fam_bytes = file.info(file.path(scenario_dir, "genotypes.fam"))$size,
  pedigree_bytes = file.info(file.path(scenario_dir, "pedigree.txt"))$size,
  individuals_bytes = file.info(file.path(scenario_dir, "individuals.txt"))$size,
  genotype_IDs_bytes = file.info(file.path(scenario_dir, "genotyped_ids.txt"))$size,
  marker_IDs_bytes = file.info(file.path(scenario_dir, "marker_ids.txt"))$size,
  Li_object_bytes = as.numeric(object.size(Li)),
  BEDMatrix_wrapper_bytes = as.numeric(object.size(M))),
  file.path(out, "summary.csv"), row.names = FALSE)
writeLines("Independent A/B/C analysis passed; Li and solver recomputed in this process.",
  file.path(out, "COMPLETE"))
print(read.csv(file.path(out, "summary.csv")), row.names = FALSE)
