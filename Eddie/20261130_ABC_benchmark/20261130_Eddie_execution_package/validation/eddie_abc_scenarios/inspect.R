args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: inspect.R CATTLE_DATA_ROOT OUTPUT_DIR")
data_root <- normalizePath(args[[1L]], mustWork = TRUE)
out <- args[[2L]]
if (dir.exists(out)) stop("Output directory already exists; preserve it and use a new attempt.")
dir.create(out, recursive = TRUE)
timings <- list()
proc_io <- function() {
  keys <- c("rchar", "wchar", "read_bytes", "write_bytes")
  path <- "/proc/self/io"
  if (!file.exists(path)) return(setNames(rep(NA_real_, length(keys)), keys))
  x <- readLines(path, warn = FALSE)
  value <- as.numeric(sub("^[^:]+:[[:space:]]*", "", x))
  names(value) <- sub(":.*$", "", x)
  value[keys]
}
read_timed <- function(label, expr) {
  io0 <- proc_io()
  t0 <- proc.time()
  value <- force(expr)
  t1 <- proc.time()
  d <- proc_io() - io0
  timings[[length(timings) + 1L]] <<- data.frame(stage = label,
    elapsed_sec = unname(t1[["elapsed"]] - t0[["elapsed"]]),
    user_cpu_sec = unname(t1[["user.self"]] - t0[["user.self"]]),
    system_cpu_sec = unname(t1[["sys.self"]] - t0[["sys.self"]]),
    rchar_bytes = unname(d[["rchar"]]),
    physical_read_bytes = unname(d[["read_bytes"]]),
    physical_write_bytes = unname(d[["write_bytes"]]))
  value
}
process_io_start <- proc_io()
process_time_start <- proc.time()

required <- c("validation_summary.csv", "pedigree.txt", "individuals.txt",
  "genotyped_ids.txt", "genotypes.bed", "genotypes.fam", "genotypes.bim",
  paste0("markers_", c(50000L, 170000L, 500000L, 800000L, 1000000L,
    2000000L, 3000000L, 4000000L, 5000000L), ".txt"))
missing <- required[!file.exists(file.path(data_root, required))]
if (length(missing)) stop("Missing expected inputs: ", paste(missing, collapse = ", "))

summary <- read_timed("read_validation_summary",
  read.csv(file.path(data_root, "validation_summary.csv"), stringsAsFactors = FALSE))
if (nrow(summary) != 1L || summary$pedigree != 1200000L ||
    summary$genotyped != 700000L || summary$markers != 5000000L)
  stop("Population summary differs from the documented 1.2m / 700k / 5m base.")

cat("Reading pedigree and individual metadata...\n")
ped <- read_timed("read_pedigree_txt", read.delim(file.path(data_root, "pedigree.txt"),
  colClasses = "character", stringsAsFactors = FALSE))
meta <- read_timed("read_individuals_txt", read.delim(file.path(data_root, "individuals.txt"),
  colClasses = c("character", "character", "character", "integer", "logical"),
  stringsAsFactors = FALSE))
geno_ids <- read_timed("read_genotyped_ids_txt",
  readLines(file.path(data_root, "genotyped_ids.txt"), warn = FALSE))
fam <- read_timed("read_genotypes_fam",
  read.table(file.path(data_root, "genotypes.fam"), header = FALSE,
    colClasses = "character", stringsAsFactors = FALSE))
if (!identical(names(ped)[1:3], c("id", "sire", "dam")))
  stop("Unexpected pedigree columns: ", paste(names(ped), collapse = ", "))
if (!all(c("id", "population", "sex", "cohort", "genotyped") %in% names(meta)))
  stop("Unexpected individuals.txt columns: ", paste(names(meta), collapse = ", "))
if (nrow(ped) != 1200000L || anyDuplicated(ped$id) ||
    length(geno_ids) != 700000L || nrow(fam) != 700000L ||
    !identical(fam[[2L]], geno_ids) || anyDuplicated(geno_ids) ||
    sum(meta$genotyped) != 700000L)
  stop("Pedigree/FAM/genotyped ID consistency check failed.")
if (!all(geno_ids %in% ped$id) || !all(geno_ids %in% meta$id))
  stop("Some genotype IDs are absent from pedigree or individuals metadata.")

# Recreate the documented deterministic cohort x population x sex ordering.
z <- meta[match(geno_ids, meta$id), , drop = FALSE]
if (anyNA(z$id) || any(!z$genotyped)) stop("Genotyped metadata alignment failed.")
stratum <- interaction(z$cohort, z$population, z$sex, drop = TRUE, lex.order = TRUE)
groups <- split(z$id, stratum)
set.seed(123L)
groups <- lapply(groups, sample)
parts <- lapply(names(groups), function(g) {
  x <- groups[[g]]
  data.frame(id = x, stratum = g, within_stratum = seq_along(x),
    fraction = (seq_along(x) - 0.5) / length(x), stringsAsFactors = FALSE)
})
geno_order <- do.call(rbind, parts)
geno_order <- geno_order[order(geno_order$fraction, geno_order$stratum,
                               geno_order$within_stratum), , drop = FALSE]
rownames(geno_order) <- NULL
geno_order$rank <- seq_len(nrow(geno_order))
common_g <- 10000L
focal_ids <- geno_order$id[seq_len(common_g)]

# Compute the complete known-ancestor closure of the fixed 10k genotyped set.
n <- nrow(ped)
idx <- seq_len(n)
id_index <- seq_len(n); names(id_index) <- ped$id
normalise_parent <- function(x) {
  x <- trimws(x)
  x[is.na(x) | x == "" | x == "0"] <- NA_character_
  x
}
sire_id <- normalise_parent(ped$sire)
dam_id <- normalise_parent(ped$dam)
sire_idx <- unname(id_index[sire_id])
dam_idx <- unname(id_index[dam_id])
names(sire_idx) <- names(dam_idx) <- NULL
bad_order <- (!is.na(sire_idx) & sire_idx >= idx) | (!is.na(dam_idx) & dam_idx >= idx)
if (any(bad_order)) stop("Pedigree is not parent-before-offspring ordered; review before constructing A.")
focal_idx <- match(focal_ids, ped$id)
if (anyNA(focal_idx)) stop("A fixed genotyped focal ID was not found in pedigree.")
included <- logical(n)
included[focal_idx] <- TRUE
for (i in rev(idx)) if (included[i]) {
  s <- sire_idx[i]; d <- dam_idx[i]
  if (!is.na(s)) included[s] <- TRUE
  if (!is.na(d)) included[d] <- TRUE
}
closure_n <- sum(included)

# Test whether exact target sizes can be reached while keeping every included
# animal's recorded parents in the subset. Candidate additions follow source
# pedigree order; no files are written by this diagnostic.
targets <- c(200000L, 400000L, 600000L, 800000L, 1000000L, 1200000L)
attainable <- rep(FALSE, length(targets))
reached <- rep(NA_integer_, length(targets))
for (j in seq_along(targets)) if (closure_n <= targets[j]) {
  if (closure_n == targets[j]) { attainable[j] <- TRUE; reached[j] <- closure_n }
}
current <- closure_n
for (i in idx) {
  if (included[i]) next
  s <- sire_idx[i]; d <- dam_idx[i]
  sire_ok <- is.na(s) || included[s]
  dam_ok <- is.na(d) || included[d]
  if (sire_ok && dam_ok) {
    included[i] <- TRUE
    current <- current + 1L
    hit <- which(targets == current)
    if (length(hit)) { attainable[hit] <- TRUE; reached[hit] <- current }
  }
}
a_report <- data.frame(target_pedigree_n = targets,
  common_genotyped_n = common_g,
  minimum_parent_closed_n = closure_n,
  exact_target_attainable = attainable,
  actual_n_if_attainable = reached,
  stringsAsFactors = FALSE)
write.csv(a_report, file.path(out, "A_pedigree_size_feasibility.csv"), row.names = FALSE)
write.table(geno_order[seq_len(common_g), ],
  file.path(out, "A_common_genotype_order_10k.tsv"), sep = "\t",
  row.names = FALSE, quote = FALSE)

# Verify B's nested genotype counts against the same deterministic order.
b_sizes <- c(500L, 2000L, 5000L, 10000L, 25000L, 50000L,
             100000L, 200000L, 500000L, 700000L)
write.csv(data.frame(n_pedigree = 1200000L, n_genotyped = b_sizes,
  markers = 50000L, nested_prefix = TRUE,
  estimated_bed_bytes = as.double(b_sizes) * 50000 / 4),
  file.path(out, "B_genotype_scenarios.csv"), row.names = FALSE)
write.table(geno_order, file.path(out, "B_nested_genotype_order_700k.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE)

# Validate the supplied marker panels are exact, ordered subsets of BIM.
cat("Reading master BIM marker IDs and checking nested panels...\n")
bim <- read_timed("read_genotypes_bim", read.table(file.path(data_root, "genotypes.bim"), header = FALSE,
  sep = "\t", quote = "", comment.char = "",
  colClasses = c("NULL", "character", "NULL", "NULL", "NULL", "NULL"),
  stringsAsFactors = FALSE)[[1L]])
marker_sizes <- c(50000L, 170000L, 500000L, 800000L, 1000000L,
                  2000000L, 3000000L, 4000000L, 5000000L)
panels <- lapply(marker_sizes, function(m) read_timed(paste0("read_markers_", m, "_txt"), {
  x <- readLines(file.path(data_root, paste0("markers_", m, ".txt")), warn = FALSE)
  if (length(x) != m || anyDuplicated(x)) stop("Invalid marker list for m=", m)
  pos <- match(x, bim)
  if (anyNA(pos) || any(diff(pos) <= 0L)) stop("Marker list is not a BIM-ordered subset for m=", m)
  x
}))
for (j in 2:length(panels)) if (!all(panels[[j - 1L]] %in% panels[[j]]))
  stop("Marker panels are not nested between sizes ", marker_sizes[j - 1L], " and ", marker_sizes[j])
write.csv(data.frame(n_pedigree = 1200000L, n_genotyped = 10000L,
  markers = marker_sizes, nested_markers = TRUE,
  estimated_bed_bytes = 10000 * as.double(marker_sizes) / 4),
  file.path(out, "C_marker_scenarios.csv"), row.names = FALSE)
rm(panels, bim); gc()

# Estimate disk needed if each B and C cell is materialized as its own BED.
b_bytes <- sum(as.double(b_sizes) * 50000 / 4)
c_bytes <- sum(10000 * as.double(marker_sizes) / 4)
a_bytes <- 10000 * 50000 / 4
write.csv(data.frame(series = c("A_common_genotypes", "B_all_nested_BEDs",
  "C_all_marker_panel_BEDs", "TOTAL_estimated_BED_storage"),
  bytes = c(a_bytes, b_bytes, c_bytes, a_bytes + b_bytes + c_bytes),
  GiB = c(a_bytes, b_bytes, c_bytes, a_bytes + b_bytes + c_bytes) / 1024^3),
  file.path(out, "derived_BED_storage_estimate.csv"), row.names = FALSE)

file_info <- file.info(file.path(data_root, required))
write.csv(data.frame(file = required, size_bytes = as.numeric(file_info$size)),
          file.path(out, "source_file_sizes.csv"), row.names = FALSE)
process_io_end <- proc_io()
process_time_end <- proc.time()
process_delta <- process_io_end - process_io_start
timings[[length(timings) + 1L]] <- data.frame(stage = "TOTAL_diagnostic_process",
  elapsed_sec = unname(process_time_end[["elapsed"]] - process_time_start[["elapsed"]]),
  user_cpu_sec = unname(process_time_end[["user.self"]] - process_time_start[["user.self"]]),
  system_cpu_sec = unname(process_time_end[["sys.self"]] - process_time_start[["sys.self"]]),
  rchar_bytes = unname(process_delta[["rchar"]]),
  physical_read_bytes = unname(process_delta[["read_bytes"]]),
  physical_write_bytes = unname(process_delta[["write_bytes"]]))
write.csv(do.call(rbind, timings), file.path(out, "file_read_timings.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
writeLines(c("Diagnostic only: no source data modified and no BED subsets written.",
  paste("A common genotype IDs:", common_g),
  paste("A minimum parent-closed pedigree size:", closure_n),
  paste("A exact target sizes feasible:", paste(targets[attainable], collapse = ", ")),
  paste("B nested genotype order rows:", nrow(geno_order)),
  paste("C nested marker panels validated:", length(marker_sizes))),
  file.path(out, "DIAGNOSTIC_PASSED.txt"))
cat(readLines(file.path(out, "DIAGNOSTIC_PASSED.txt")), sep = "\n")
