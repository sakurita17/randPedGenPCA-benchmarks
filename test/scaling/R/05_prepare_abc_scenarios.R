args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Step 5. Usage: R/05_prepare_abc_scenarios.R CATTLE_DATA_ROOT EXISTING_INPUT_ROOT OUTPUT_ROOT")
data_root <- normalizePath(args[[1L]], mustWork = TRUE)
existing_root <- normalizePath(args[[2L]], mustWork = TRUE)
out_root <- args[[3L]]
if (dir.exists(out_root)) stop("Output exists; preserve it and choose a new redesign attempt.")
if (!requireNamespace("Rcpp", quietly = TRUE)) stop("Rcpp is required.")

geno_n <- c(10000L, 25000L, 50000L, 100000L)
marker_n <- c(50000L, 500000L, 1000000L, 2000000L)
ped_n <- c(100000L, 200000L, 500000L, 1000000L)
old_b <- file.path(existing_root, "B_n1200000_g700000_m50000")
old_c <- file.path(existing_root, "C_n1200000_g10000_m5000000")
for (p in c(file.path(old_b, "READY"), file.path(old_c, "READY"),
            file.path(old_b, "genotypes.bed"), file.path(old_c, "genotypes.bed")))
  if (!file.exists(p)) stop("Required validated reusable input is missing: ", p)
if (!file.exists(file.path(old_b, "READY")) || !file.exists(file.path(old_c, "READY")))
  stop("The old B700k and C5m packages must both have READY markers.")

dir.create(out_root, recursive = TRUE)
timings <- list()
io_read <- function() {
  if (!file.exists("/proc/self/io")) return(NA_real_)
  z <- readLines("/proc/self/io", warn = FALSE)
  as.numeric(sub("^[^:]+:[[:space:]]*", "", grep("^read_bytes:", z, value = TRUE)))
}
timed <- function(label, expr) {
  t <- system.time(value <- force(expr));
  timings[[length(timings) + 1L]] <<- data.frame(stage = label,
    elapsed_sec = unname(t[["elapsed"]]), user_cpu_sec = unname(t[["user.self"]]),
    system_cpu_sec = unname(t[["sys.self"]]))
  value
}
read_text <- function(path) readLines(path, warn = FALSE)

cat("Loading source pedigree and metadata...\n")
ped <- timed("read_source_pedigree", read.delim(file.path(data_root, "pedigree.txt"),
  colClasses = "character", stringsAsFactors = FALSE))
individuals <- timed("read_source_individuals", read.delim(file.path(data_root,
  "individuals.txt"), colClasses = c("character", "character", "character", "integer", "logical"),
  stringsAsFactors = FALSE))
if (nrow(ped) != 1200000L || !all(c("id", "sire", "dam") %in% names(ped)) ||
    nrow(individuals) != 1200000L || !all(c("id", "population", "sex", "cohort", "genotyped") %in% names(individuals)) ||
    anyDuplicated(ped$id) || anyDuplicated(individuals$id)) stop("Unexpected source pedigree/metadata.")

# Use the already validated nested genotype order from the previous input build.
# This avoids reading the 815-GiB master BED again. The old BED packages are read-only.
b700_ids <- read_text(file.path(old_b, "genotyped_ids.txt"))
b700_fam <- timed("read_reusable_B700_FAM", read.table(file.path(old_b,
  "genotypes.fam"), header = FALSE, colClasses = "character", stringsAsFactors = FALSE))
b700_bim <- timed("read_reusable_B50k_BIM", read.table(file.path(old_b,
  "genotypes.bim"), header = FALSE, sep = "\t", quote = "", comment.char = "",
  colClasses = "character", stringsAsFactors = FALSE))
c5_ids <- read_text(file.path(old_c, "genotyped_ids.txt"))
c5_fam <- read.table(file.path(old_c, "genotypes.fam"), header = FALSE,
  colClasses = "character", stringsAsFactors = FALSE)
c5_bim <- timed("read_reusable_C5m_BIM", read.table(file.path(old_c,
  "genotypes.bim"), header = FALSE, sep = "\t", quote = "", comment.char = "",
  colClasses = "character", stringsAsFactors = FALSE))
if (length(b700_ids) != 700000L || nrow(b700_fam) != 700000L ||
    !identical(b700_fam[[2L]], b700_ids) || nrow(b700_bim) != 50000L ||
    length(c5_ids) != 10000L || !identical(c5_ids, b700_ids[seq_len(10000L)]) ||
    !identical(c5_fam[[2L]], c5_ids) || nrow(c5_bim) != 5000000L)
  stop("Reusable B700/C5m inputs do not have expected dimensions/order.")
if (!identical(read_text(file.path(old_b, "marker_ids.txt")), b700_bim[[2L]]) ||
    !identical(read_text(file.path(old_c, "marker_ids.txt")), c5_bim[[2L]]))
  stop("Reusable input marker IDs disagree with their BIM order.")
geno_ids <- b700_ids[seq_len(100000L)]
if (!all(geno_ids %in% ped$id) || !all(geno_ids %in% individuals$id) ||
    any(!individuals$genotyped[match(geno_ids, individuals$id)]))
  stop("The shared 100k genotype roster does not map to source pedigree and metadata.")

# The fixed 100k pedigree roster for A baseline, B and C is exactly the 100k
# animals in the B100 genotype series. Ancestry outside a scenario is censored
# to unknown and counted; this does not prevent the requested n-by-g design.
id_index <- seq_len(nrow(ped)); names(id_index) <- ped$id
parent_idx <- function(x) {
  x <- trimws(x); x[is.na(x) | x %in% c("", "0")] <- NA_character_
  unname(id_index[x])
}
sire_i <- parent_idx(ped$sire); dam_i <- parent_idx(ped$dam)
if (any((!is.na(sire_i) & sire_i >= id_index) | (!is.na(dam_i) & dam_i >= id_index)))
  stop("Source pedigree is not ordered with parents before offspring.")
core_idx <- match(geno_ids, ped$id)
if (anyNA(core_idx)) stop("Shared 100k roster is absent from pedigree.")
ancestors <- logical(nrow(ped)); ancestors[core_idx] <- TRUE
for (i in rev(id_index)) if (ancestors[i]) {
  if (!is.na(sire_i[i])) ancestors[sire_i[i]] <- TRUE
  if (!is.na(dam_i[i])) ancestors[dam_i[i]] <- TRUE
}
extra_ancestors <- which(ancestors & !seq_len(nrow(ped)) %in% core_idx)
extra_other <- which(!ancestors & !seq_len(nrow(ped)) %in% core_idx)
priority <- c(extra_ancestors, extra_other)
if (length(priority) < max(ped_n) - length(core_idx)) stop("Not enough source animals to extend A series.")
rosters <- lapply(ped_n, function(n) sort(c(core_idx, priority[seq_len(n - length(core_idx))])))
names(rosters) <- as.character(ped_n)
if (!all(vapply(rosters, length, integer(1L)) == ped_n) ||
    !all(vapply(rosters[-1L], function(x) all(rosters[[1L]] %in% x), logical(1L))))
  stop("A pedigree rosters are not exact-size nested extensions of the shared core.")

design <- data.frame(
 scenario = c("baseline_n100000_g10000_m50000", "A_n200000_g10000_m50000",
   "A_n500000_g10000_m50000", "A_n1000000_g10000_m50000",
   "B_n100000_g25000_m50000", "B_n100000_g50000_m50000",
   "B_n100000_g100000_m50000", "C_n100000_g10000_m500000",
   "C_n100000_g10000_m1000000", "C_n100000_g10000_m2000000"),
 pedigree_n = c(100000L, 200000L, 500000L, 1000000L, 100000L, 100000L,
   100000L, 100000L, 100000L, 100000L),
 genotyped_n = c(10000L, 10000L, 10000L, 10000L, 25000L, 50000L,
   100000L, 10000L, 10000L, 10000L),
 markers = c(50000L, 50000L, 50000L, 50000L, 50000L, 50000L,
   50000L, 500000L, 1000000L, 2000000L), stringsAsFactors = FALSE)
write.csv(design, file.path(out_root, "scenario_design.csv"), row.names = FALSE)

marker_sizes_all <- c(50000L, 500000L, 1000000L, 2000000L)
marker_ids <- lapply(marker_sizes_all, function(m) read_text(file.path(data_root,
  paste0("markers_", m, ".txt"))))
names(marker_ids) <- as.character(marker_sizes_all)
for (j in 2:length(marker_ids)) if (!all(marker_ids[[j - 1L]] %in% marker_ids[[j]]))
  stop("Marker panels are not nested.")
c_pos <- lapply(marker_ids, function(x) match(x, c5_bim[[2L]]))
if (any(vapply(c_pos, anyNA, logical(1L))) ||
    any(vapply(c_pos, function(x) any(diff(x) <= 0L), logical(1L))))
  stop("Marker panel order does not match reusable C5m BIM.")

names_scenarios <- design$scenario
scenario_dir <- function(nm) file.path(out_root, nm)
write_tab <- function(x, f) write.table(x, f, sep = "\t", row.names = FALSE,
  col.names = FALSE, quote = FALSE)
write_ids <- function(x, f) writeLines(x, f, useBytes = TRUE)
make_fam <- function(ids, fam) {
  x <- fam[match(ids, fam[[2L]]), , drop = FALSE]
  if (anyNA(x[[2L]])) stop("Genotyped ID absent from reusable FAM.")
  x[[3L]][!x[[3L]] %in% ids] <- "0"; x[[4L]][!x[[4L]] %in% ids] <- "0"
  x
}
write_metadata <- function(nm, n, g, m, roster, ids, fam, bim, mids, series) {
  d <- scenario_dir(nm); dir.create(d, recursive = TRUE)
  p <- ped[roster, , drop = FALSE]
  selected <- p$id
  sire <- p$sire; dam <- p$dam
  sire_missing <- !is.na(sire) & !sire %in% selected
  dam_missing <- !is.na(dam) & !dam %in% selected
  sire[sire_missing] <- NA_character_; dam[dam_missing] <- NA_character_
  p$sire <- sire; p$dam <- dam
  write.table(p, file.path(d, "pedigree.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
  ind <- individuals[match(selected, individuals$id), , drop = FALSE]
  ind$genotyped <- ind$id %in% ids
  write.table(ind, file.path(d, "individuals.txt"), sep = "\t", row.names = FALSE, quote = FALSE)
  write_tab(make_fam(ids, fam), file.path(d, "genotypes.fam"))
  write_tab(bim, file.path(d, "genotypes.bim"))
  write_ids(ids, file.path(d, "genotyped_ids.txt")); write_ids(mids, file.path(d, "marker_ids.txt"))
  write.csv(data.frame(pedigree = n, genotyped = g, markers = m),
    file.path(d, "validation_summary.csv"), row.names = FALSE)
  write.csv(data.frame(scenario = nm, series = series, pedigree_n = n,
    genotyped_n = g, markers = m, sire_links_censored = sum(sire_missing),
    dam_links_censored = sum(dam_missing), shared_core = "same 100k roster",
    source_population = "cattle-700k; AlphaSimR job 63094223",
    extraction_source = "previously validated B700 and C5m scenario BEDs"),
    file.path(d, "scenario_manifest.csv"), row.names = FALSE)
}

# Write all metadata, sharing the exact same 100k pedigree IDs in baseline/B/C.
for (i in seq_len(nrow(design))) {
  z <- design[i, ]; g <- z$genotyped_n; m <- z$markers; n <- z$pedigree_n
  roster <- rosters[[as.character(n)]]
  ids <- geno_ids[seq_len(g)]
  if (!all(ids %in% ped$id[roster])) stop("A scenario genotype is outside its pedigree: ", z$scenario)
  if (m == 50000L) { fam <- b700_fam; bim <- b700_bim } else { fam <- c5_fam; bim <- c5_bim[c_pos[[as.character(m)]], , drop = FALSE] }
  write_metadata(z$scenario, n, g, m, roster, ids, fam, bim,
    if (m == 50000L) b700_bim[[2L]] else marker_ids[[as.character(m)]],
    if (grepl("^A_", z$scenario)) "A" else if (grepl("^B_", z$scenario)) "B" else if (grepl("^C_", z$scenario)) "C" else "shared_baseline")
}

bed_header <- as.raw(c(0x6c, 0x1b, 0x01))
Rcpp::cppFunction(code = '
Rcpp::RawVector prefix_bed_block(Rcpp::RawVector x, int source_n,
  int keep_n, int n_markers) {
  int src_bpm = (source_n + 3) / 4, dst_bpm = (keep_n + 3) / 4;
  if (keep_n > source_n || keep_n % 4 != 0) Rcpp::stop("invalid prefix size");
  Rcpp::RawVector out((R_xlen_t)dst_bpm * n_markers);
  for (int m = 0; m < n_markers; ++m)
    for (int b = 0; b < dst_bpm; ++b)
      out[(R_xlen_t)m * dst_bpm + b] = x[(R_xlen_t)m * src_bpm + b];
  return out;
}', includes = '#include <Rcpp.h>')

bed_file <- function(d) file.path(d, "genotypes.bed")
open_out_bed <- function(path) { con <- file(path, "wb"); writeBin(bed_header, con); con }
close_many <- function(xs) for (x in xs) if (isOpen(x)) close(x)

# B: one pass over the existing 700k x 50k BED, writing nested sample prefixes.
timed("derive_B_nested_genotype_BEDs_from_validated_B700", {
  bnames <- design$scenario[design$genotyped_n >= 10000L & design$markers == 50000L]
  bnames <- unique(c("baseline_n100000_g10000_m50000", bnames))
  bnames <- bnames[!duplicated(bnames)]
  keep <- c(10000L, 25000L, 50000L, 100000L)
  outcons <- lapply(keep, function(g) open_out_bed(bed_file(scenario_dir(
    if (g == 10000L) "baseline_n100000_g10000_m50000" else
      design$scenario[design$genotyped_n == g & design$markers == 50000L][1L]))))
  in_con <- file(file.path(old_b, "genotypes.bed"), "rb")
  seek(in_con, 3L, "start"); source_bpm <- 700000L / 4L; block <- 64L
  for (first in seq.int(1L, 50000L, by = block)) {
    count <- min(block, 50000L - first + 1L)
    raw <- readBin(in_con, "raw", n = as.integer(source_bpm * count))
    if (length(raw) != source_bpm * count) stop("Unexpected EOF in reusable B700 BED.")
    for (j in seq_along(keep)) writeBin(prefix_bed_block(raw, 700000L, keep[j], count), outcons[[j]])
  }
  close(in_con); close_many(outcons)
})

# Baseline and A scenarios use an independent copy of B's 10k x 50k BED.
# Their FAM/BIM and ID-list metadata were already written for each scenario
# above, so only the BED is copied here.
base_dir <- scenario_dir("baseline_n100000_g10000_m50000")
for (nm in design$scenario[grepl("^A_", design$scenario)]) {
  bed_source <- file.path(base_dir, "genotypes.bed")
  bed_target <- file.path(scenario_dir(nm), "genotypes.bed")
  if (!file.copy(bed_source, bed_target)) stop("Could not copy shared BED to ", nm)
}

# C: scan the existing 10k x 5m BED once and select actual marker IDs, not prefixes.
timed("derive_C_nested_marker_BEDs_from_validated_C5m", {
  c_scen <- design[grepl("^C_", design$scenario), , drop = FALSE]
  outcons <- lapply(seq_len(nrow(c_scen)), function(i) open_out_bed(bed_file(scenario_dir(c_scen$scenario[i]))))
  in_con <- file(file.path(old_c, "genotypes.bed"), "rb")
  seek(in_con, 3L, "start"); bpm <- 10000L / 4L; block <- 4096L
  c_sizes <- c_scen$markers
  positions <- lapply(c_sizes, function(m) c_pos[[as.character(m)]])
  for (first in seq.int(1L, 5000000L, by = block)) {
    count <- min(block, 5000000L - first + 1L)
    raw <- readBin(in_con, "raw", n = as.integer(bpm * count))
    if (length(raw) != bpm * count) stop("Unexpected EOF in reusable C5m BED.")
    mat <- matrix(raw, nrow = bpm, ncol = count)
    last <- first + count - 1L
    for (j in seq_along(c_sizes)) {
      pos <- positions[[j]]; lo <- findInterval(first - 1L, pos) + 1L; hi <- findInterval(last, pos)
      if (lo <= hi) writeBin(as.raw(as.vector(mat[, pos[seq.int(lo, hi)] - first + 1L, drop = FALSE])), outcons[[j]])
    }
  }
  close(in_con); close_many(outcons)
})

# Verify counts, consistent shared pedigree core, nested dimensions, and sampled raw BED codes.
read_codes <- function(path, n, rows, cols) {
  con <- file(path, "rb"); on.exit(close(con)); bpm <- ceiling(n / 4)
  ans <- matrix(NA_integer_, length(rows), length(cols))
  for (j in seq_along(cols)) {
    seek(con, 3 + (as.double(cols[j]) - 1) * bpm, "start"); x <- readBin(con, "raw", n = bpm)
    ix <- as.integer(rows) - 1L
    ans[, j] <- bitwAnd(bitwShiftR(as.integer(x[ix %/% 4L + 1L]), 2L * (ix %% 4L)), 3L)
  }
  ans
}
for (i in seq_len(nrow(design))) {
  z <- design[i, ]; d <- scenario_dir(z$scenario); n <- z$genotyped_n; m <- z$markers
  fam <- read.table(file.path(d, "genotypes.fam"), header = FALSE, colClasses = "character")
  bim <- read.table(file.path(d, "genotypes.bim"), header = FALSE, sep = "\t", quote = "", comment.char = "", colClasses = "character")
  p <- read.delim(file.path(d, "pedigree.txt"), colClasses = "character", stringsAsFactors = FALSE)
  meta <- read.delim(file.path(d, "individuals.txt"), colClasses = c("character", "character", "character", "integer", "logical"), stringsAsFactors = FALSE)
  expected_ids <- geno_ids[seq_len(n)]
  expected_markers <- if (m == 50000L) b700_bim[[2L]] else marker_ids[[as.character(m)]]
  expected <- 3 + as.double(m) * ceiling(n / 4)
  if (nrow(fam) != n || nrow(bim) != m || nrow(p) != z$pedigree_n ||
      file.info(bed_file(d))$size != expected || !all(read_text(file.path(d, "genotyped_ids.txt")) %in% p$id) ||
      sum(meta$genotyped) != n || !identical(fam[[2L]], expected_ids) ||
      !identical(read_text(file.path(d, "genotyped_ids.txt")), expected_ids) ||
      !identical(bim[[2L]], expected_markers) ||
      !identical(read_text(file.path(d, "marker_ids.txt")), expected_markers))
    stop("Scenario dimension, IDs, or metadata check failed: ", z$scenario)
  if (z$pedigree_n == 100000L && !identical(p$id, ped$id[rosters[["100000"]]]))
    stop("The fixed 100k pedigree roster changed in ", z$scenario)
  if (nrow(p) > 100000L && !all(ped$id[core_idx] %in% p$id)) stop("Expanded A roster lost a core animal.")
  if (z$markers == 50000L) {
    source_path <- file.path(old_b, "genotypes.bed")
    out_cols <- unique(as.integer(round(seq(1, m, length.out = 13))))
    source_cols <- match(bim[[2L]][out_cols], b700_bim[[2L]])
    source_rows <- unique(as.integer(round(seq(1, n, length.out = min(17L, n)))))
    source_n <- 700000L
  } else {
    source_path <- file.path(old_c, "genotypes.bed")
    out_cols <- unique(as.integer(round(seq(1, m, length.out = 13))))
    source_cols <- c_pos[[as.character(m)]][out_cols]
    source_rows <- unique(as.integer(round(seq(1, n, length.out = min(17L, n)))))
    source_n <- 10000L
  }
  if (!identical(unname(read_codes(bed_file(d), n, source_rows, out_cols)),
      unname(read_codes(source_path, source_n, source_rows, source_cols))))
    stop("Raw genotype code check failed: ", z$scenario)
  writeLines(c("Standalone scenario input passed dimensions and sampled raw-code checks.",
    paste("scenario:", z$scenario), "shared 100k core roster: verified",
    "source population files were read-only; no 815-GiB BED reread."), file.path(d, "READY"))
}

utils::write.csv(data.frame(scenario = design$scenario,
  pedigree_n = design$pedigree_n, genotyped_n = design$genotyped_n,
  markers = design$markers, bed_bytes = vapply(design$scenario, function(nm) file.info(bed_file(scenario_dir(nm)))$size, numeric(1L))),
  file.path(out_root, "scenario_manifest.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, timings), file.path(out_root, "preparation_timings.csv"), row.names = FALSE)
writeLines(c("Redesigned A/B/C inputs prepared from the existing cattle-700k population.",
  "Ten unique scenarios; the 100k/10k/50k baseline is shared once.",
  "A, B and C use the exact same 100k pedigree roster; B100k has all roster animals genotyped.",
  "A larger pedigrees preserve that core and add ancestors first, then source-order animals.",
  "Out-of-scenario sire/dam links are set to unknown and counted in each scenario manifest.",
  "Input BEDs were derived from previously validated B700 and C5m packages; master 815-GiB BED was not read."),
  file.path(out_root, "PREPARATION_PASSED.txt"))
cat(readLines(file.path(out_root, "PREPARATION_PASSED.txt")), sep = "\n")
