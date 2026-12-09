args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: redesign_preflight.R CATTLE_DATA_ROOT OUTPUT_DIR")
data_root <- normalizePath(args[[1L]], mustWork = TRUE)
out <- args[[2L]]
if (dir.exists(out)) stop("Output directory already exists; preserve it and choose a fresh attempt.")
dir.create(out, recursive = TRUE)

required <- c("validation_summary.csv", "pedigree.txt", "individuals.txt",
  "genotyped_ids.txt", "genotypes.fam", "genotypes.bim",
  paste0("markers_", c(50000L, 500000L, 1000000L, 2000000L), ".txt"))
missing <- required[!file.exists(file.path(data_root, required))]
if (length(missing)) stop("Missing cattle source files: ", paste(missing, collapse = ", "))

cat("Reading cattle pedigree, animal IDs, and marker metadata...\n")
summary <- read.csv(file.path(data_root, "validation_summary.csv"), stringsAsFactors = FALSE)
if (nrow(summary) != 1L || summary$pedigree != 1200000L ||
    summary$genotyped != 700000L || summary$markers != 5000000L)
  stop("Expected cattle-700k base (1.2m pedigree, 700k genotyped, 5m markers).")
ped <- read.delim(file.path(data_root, "pedigree.txt"),
  colClasses = "character", stringsAsFactors = FALSE)
meta <- read.delim(file.path(data_root, "individuals.txt"),
  colClasses = c("character", "character", "character", "integer", "logical"),
  stringsAsFactors = FALSE)
geno_ids <- readLines(file.path(data_root, "genotyped_ids.txt"), warn = FALSE)
fam <- read.table(file.path(data_root, "genotypes.fam"), header = FALSE,
  colClasses = "character", stringsAsFactors = FALSE)
if (!identical(names(ped)[1:3], c("id", "sire", "dam")) ||
    !all(c("id", "population", "sex", "cohort", "genotyped") %in% names(meta)))
  stop("Unexpected pedigree or individual metadata columns.")
if (nrow(ped) != 1200000L || anyDuplicated(ped$id) ||
    length(geno_ids) != 700000L || nrow(fam) != 700000L ||
    !identical(fam[[2L]], geno_ids) || anyDuplicated(geno_ids) ||
    sum(meta$genotyped) != 700000L || !all(geno_ids %in% ped$id) ||
    !all(geno_ids %in% meta$id))
  stop("Pedigree, FAM, and genotyped-ID consistency check failed.")

# Reproduce the deterministic genotype ordering used for nested B scenarios.
z <- meta[match(geno_ids, meta$id), , drop = FALSE]
if (anyNA(z$id) || any(!z$genotyped)) stop("Genotype metadata alignment failed.")
stratum <- interaction(z$cohort, z$population, z$sex,
  drop = TRUE, lex.order = TRUE)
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

# Map parents once, then compute known-ancestor closure for each nested prefix.
n_source <- nrow(ped)
idx <- seq_len(n_source)
id_index <- seq_len(n_source); names(id_index) <- ped$id
parent_ids <- function(x) {
  x <- trimws(x)
  x[is.na(x) | x == "" | x == "0"] <- NA_character_
  x
}
sire_idx <- unname(id_index[parent_ids(ped$sire)])
dam_idx <- unname(id_index[parent_ids(ped$dam)])
bad_order <- (!is.na(sire_idx) & sire_idx >= idx) | (!is.na(dam_idx) & dam_idx >= idx)
if (any(bad_order)) stop("Pedigree is not parent-before-offspring ordered.")
closure_for <- function(ids) {
  focal <- match(ids, ped$id)
  if (anyNA(focal)) stop("A requested genotype ID is absent from the pedigree.")
  included <- logical(n_source)
  included[focal] <- TRUE
  for (i in rev(idx)) if (included[i]) {
    s <- sire_idx[i]; d <- dam_idx[i]
    if (!is.na(s)) included[s] <- TRUE
    if (!is.na(d)) included[d] <- TRUE
  }
  included
}
pad_closed <- function(included, target) {
  if (sum(included) > target) return(NULL)
  current <- sum(included)
  if (current == target) return(included)
  for (i in idx) {
    if (included[i]) next
    s <- sire_idx[i]; d <- dam_idx[i]
    if ((is.na(s) || included[s]) && (is.na(d) || included[d])) {
      included[i] <- TRUE
      current <- current + 1L
      if (current == target) return(included)
    }
  }
  NULL
}

ped_target <- 100000L
g_targets <- c(10000L, 25000L, 50000L, 100000L)
a_targets <- c(100000L, 200000L, 500000L, 1000000L)
g_closures <- lapply(g_targets, function(g) closure_for(geno_order$id[seq_len(g)]))
b_report <- do.call(rbind, lapply(seq_along(g_targets), function(i) {
  g <- g_targets[i]; closure <- g_closures[[i]]
  fixed <- pad_closed(closure, ped_target)
  data.frame(n_pedigree = ped_target, n_genotyped = g,
    minimum_parent_closed_n = sum(closure),
    exact_100k_parent_closed_pedigree_feasible = !is.null(fixed),
    stringsAsFactors = FALSE)
}))
write.csv(b_report, file.path(out, "B_parent_closure_feasibility.csv"), row.names = FALSE)

# Build only animal-ID rosters for feasibility/reuse checks; no genotype BED is written.
base_10k <- pad_closed(g_closures[[1L]], ped_target)
base_100k <- pad_closed(g_closures[[length(g_targets)]], ped_target)
baseline <- if (!is.null(base_100k)) base_100k else base_10k
baseline_ok <- !is.null(baseline)
if (baseline_ok) {
  writeLines(ped$id[baseline], file.path(out, "pedigree_ids_n100000.txt"))
  writeLines(geno_order$id[seq_len(100000L)], file.path(out, "nested_genotyped_ids_100000.txt"))
}

a_rows <- list()
for (target in a_targets) {
  start <- if (baseline_ok) baseline else closure_for(geno_order$id[seq_len(10000L)])
  roster <- pad_closed(start, target)
  a_rows[[length(a_rows) + 1L]] <- data.frame(n_pedigree = target,
    n_genotyped = 10000L, markers = 50000L,
    exact_parent_closed_subset_feasible = !is.null(roster))
  if (!is.null(roster)) writeLines(ped$id[roster],
    file.path(out, sprintf("pedigree_ids_n%d.txt", target)))
}
a_report <- do.call(rbind, a_rows)
write.csv(a_report, file.path(out, "A_pedigree_size_feasibility.csv"), row.names = FALSE)

# Check nested marker lists against the master BIM order.
cat("Checking requested marker panels against the master BIM...\n")
bim_ids <- read.table(file.path(data_root, "genotypes.bim"), header = FALSE,
  sep = "\t", quote = "", comment.char = "",
  colClasses = c("NULL", "character", "NULL", "NULL", "NULL", "NULL"),
  stringsAsFactors = FALSE)[[1L]]
marker_sizes <- c(50000L, 500000L, 1000000L, 2000000L)
panels <- lapply(marker_sizes, function(m) {
  x <- readLines(file.path(data_root, paste0("markers_", m, ".txt")), warn = FALSE)
  pos <- match(x, bim_ids)
  if (length(x) != m || anyDuplicated(x) || anyNA(pos) || any(diff(pos) <= 0L))
    stop("Invalid or unordered nested marker list for m=", m)
  x
})
for (j in 2:length(panels)) if (!all(panels[[j - 1L]] %in% panels[[j]]))
  stop("Marker panels are not nested for sizes ", marker_sizes[j - 1L], " and ", marker_sizes[j])
c_report <- data.frame(n_pedigree = ped_target, n_genotyped = 10000L,
  markers = marker_sizes, nested_in_master_BIM_order = TRUE,
  estimated_bed_bytes = 3 + as.double(marker_sizes) * ceiling(10000 / 4))
write.csv(c_report, file.path(out, "C_marker_panel_check.csv"), row.names = FALSE)

# Ten unique cells: the 100k/10k/50k baseline is shared across A, B, and C.
design <- data.frame(
  scenario = c("baseline_n100000_g10000_m50000",
    "A_n200000_g10000_m50000", "A_n500000_g10000_m50000",
    "A_n1000000_g10000_m50000", "B_n100000_g25000_m50000",
    "B_n100000_g50000_m50000", "B_n100000_g100000_m50000",
    "C_n100000_g10000_m500000", "C_n100000_g10000_m1000000",
    "C_n100000_g10000_m2000000"),
  pedigree_n = c(100000L, 200000L, 500000L, 1000000L, 100000L, 100000L,
    100000L, 100000L, 100000L, 100000L),
  genotyped_n = c(10000L, 10000L, 10000L, 10000L, 25000L, 50000L,
    100000L, 10000L, 10000L, 10000L),
  markers = c(50000L, 50000L, 50000L, 50000L, 50000L, 50000L,
    50000L, 500000L, 1000000L, 2000000L),
  stringsAsFactors = FALSE)
design$estimated_bed_bytes <- 3 + as.double(design$markers) * ceiling(design$genotyped_n / 4)
write.csv(design, file.path(out, "proposed_10_scenario_design.csv"), row.names = FALSE)
write.csv(data.frame(total_unique_scenarios = nrow(design), repetitions_per_scenario = 10L,
  total_runs = nrow(design) * 10L,
  baseline_100k_pedigree_feasible = baseline_ok,
  B_100k_genotyped_feasible = b_report$exact_100k_parent_closed_pedigree_feasible[4L],
  stringsAsFactors = FALSE), file.path(out, "design_gate.csv"), row.names = FALSE)

writeLines(c("Read-only preflight complete; source population and PLINK files were not modified.",
  paste("A target sizes parent-closed feasible:", paste(a_report$n_pedigree[a_report$exact_parent_closed_subset_feasible], collapse = ", ")),
  paste("B genotype sizes fitting a fixed 100k parent-closed pedigree:",
    paste(b_report$n_genotyped[b_report$exact_100k_parent_closed_pedigree_feasible], collapse = ", ")),
  paste("C nested marker panels validated:", length(panels)),
  paste("Proposed unique scenarios:", nrow(design)),
  paste("Proposed total runs at 10 repeats:", nrow(design) * 10L)),
  file.path(out, "PREFLIGHT_COMPLETE.txt"))
cat(readLines(file.path(out, "PREFLIGHT_COMPLETE.txt")), sep = "\n")
