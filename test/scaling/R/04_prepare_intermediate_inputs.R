# Step 4: build the intermediate PLINK input packages (including B700k x 50k and
# C10k x 5M) from the step 3 population. Step 5 derives the ten A/B/C scenarios
# from these packages. Copied unchanged from the Eddie bundle
# (validation/eddie_abc_scenarios/prepare_inputs.R, run as attempt1).
# Usage: Rscript R/04_prepare_intermediate_inputs.R CATTLE_DATA_ROOT OUTPUT_ROOT
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: prepare_inputs.R CATTLE_DATA_ROOT OUTPUT_ROOT")
data_root <- normalizePath(args[[1L]], mustWork = TRUE)
out_root <- args[[2L]]
if (dir.exists(out_root)) stop("Output root exists; preserve it and choose a new attempt.")
if (!requireNamespace("Rcpp", quietly = TRUE))
  stop("This preparation requires Rcpp in R_LIBS_USER.")

bed_header <- as.raw(c(0x6c, 0x1b, 0x01))
sample_sizes <- c(500L, 2000L, 5000L, 10000L, 25000L, 50000L,
                  100000L, 200000L, 500000L, 700000L)
marker_sizes <- c(50000L, 170000L, 500000L, 800000L, 1000000L,
                  2000000L, 3000000L, 4000000L, 5000000L)
pedigree_sizes <- c(200000L, 400000L, 600000L, 800000L, 1000000L, 1200000L)
common_n <- 10000L
master_bed <- file.path(data_root, "genotypes.bed")

required <- c("validation_summary.csv", "pedigree.txt", "individuals.txt",
  "genotyped_ids.txt", "genotypes.bed", "genotypes.fam", "genotypes.bim",
  paste0("markers_", marker_sizes, ".txt"))
missing <- required[!file.exists(file.path(data_root, required))]
if (length(missing)) stop("Missing population files: ", paste(missing, collapse = ", "))

dir.create(out_root, recursive = TRUE)
timings <- list()
process_time_start <- proc.time()
proc_io <- function() {
  keys <- c("rchar", "wchar", "read_bytes", "write_bytes")
  path <- "/proc/self/io"
  if (!file.exists(path)) return(setNames(rep(NA_real_, length(keys)), keys))
  x <- readLines(path, warn = FALSE)
  value <- as.numeric(sub("^[^:]+:[[:space:]]*", "", x))
  names(value) <- sub(":.*$", "", x)
  value[keys]
}
process_io_start <- proc_io()
timed <- function(label, expr) {
  io0 <- proc_io(); t0 <- proc.time(); value <- force(expr); t1 <- proc.time()
  d <- proc_io() - io0
  timings[[length(timings) + 1L]] <<- data.frame(stage = label,
    elapsed_sec = unname(t1[["elapsed"]] - t0[["elapsed"]]),
    user_cpu_sec = unname(t1[["user.self"]] - t0[["user.self"]]),
    system_cpu_sec = unname(t1[["sys.self"]] - t0[["sys.self"]]),
    rchar_bytes = unname(d[["rchar"]]), physical_read_bytes = unname(d[["read_bytes"]]),
    physical_write_bytes = unname(d[["write_bytes"]]))
  value
}

summary <- timed("read_population_summary", read.csv(file.path(data_root,
  "validation_summary.csv"), stringsAsFactors = FALSE))
if (nrow(summary) != 1L || summary$pedigree != 1200000L ||
    summary$genotyped != 700000L || summary$markers != 5000000L)
  stop("Expected cattle-700k base (1.2m pedigree, 700k genotyped, 5m SNP).")

ped <- timed("read_pedigree", read.delim(file.path(data_root, "pedigree.txt"),
  colClasses = "character", stringsAsFactors = FALSE))
individuals <- timed("read_individuals", read.delim(file.path(data_root,
  "individuals.txt"), colClasses = c("character", "character", "character",
  "integer", "logical"), stringsAsFactors = FALSE))
fam <- timed("read_FAM", read.table(file.path(data_root, "genotypes.fam"),
  header = FALSE, colClasses = "character", stringsAsFactors = FALSE))
bim <- timed("read_BIM", read.table(file.path(data_root, "genotypes.bim"),
  header = FALSE, sep = "\t", quote = "", comment.char = "",
  colClasses = "character", stringsAsFactors = FALSE))
geno_ids <- timed("read_genotyped_IDs", readLines(file.path(data_root,
  "genotyped_ids.txt"), warn = FALSE))
if (nrow(ped) != 1200000L || !identical(names(ped)[1:3], c("id", "sire", "dam")) ||
    nrow(individuals) != 1200000L || nrow(fam) != 700000L || nrow(bim) != 5000000L ||
    !identical(fam[[2L]], geno_ids) || anyDuplicated(ped$id) ||
    anyDuplicated(fam[[2L]]) || anyDuplicated(bim[[2L]]))
  stop("Population pedigree/FAM/BIM counts or IDs do not match the validated base.")
source_bytes_per_marker <- ceiling(nrow(fam) / 4)
bed_expected <- 3 + as.double(nrow(bim)) * source_bytes_per_marker
if (file.info(master_bed)$size != bed_expected) stop("Unexpected master BED size.")
con <- file(master_bed, "rb"); magic <- readBin(con, "raw", 3L); close(con)
if (!identical(magic, bed_header)) stop("Master BED is not PLINK SNP-major BED.")

# Deterministic nested animal order, stratified by cohort, population and sex.
z <- individuals[match(geno_ids, individuals$id), , drop = FALSE]
if (anyNA(z$id) || any(!z$genotyped)) stop("Genotyped metadata alignment failed.")
stratum <- interaction(z$cohort, z$population, z$sex, drop = TRUE, lex.order = TRUE)
groups <- split(z$id, stratum)
set.seed(123L)
groups <- lapply(groups, sample)
order_parts <- lapply(names(groups), function(g) {
  x <- groups[[g]]
  data.frame(id = x, stratum = g, within_stratum = seq_along(x),
    fraction = (seq_along(x) - 0.5) / length(x), stringsAsFactors = FALSE)
})
geno_order <- do.call(rbind, order_parts)
geno_order <- geno_order[order(geno_order$fraction, geno_order$stratum,
  geno_order$within_stratum), , drop = FALSE]
rownames(geno_order) <- NULL
geno_order$rank <- seq_len(nrow(geno_order))
write.table(geno_order, file.path(out_root, "nested_genotype_order_700k.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE)
geno_source_rows <- match(geno_order$id, fam[[2L]])
if (anyNA(geno_source_rows) || anyDuplicated(geno_source_rows))
  stop("Nested genotype order does not map one-to-one to source FAM.")

panels <- lapply(marker_sizes, function(m) {
  ids <- readLines(file.path(data_root, paste0("markers_", m, ".txt")), warn = FALSE)
  pos <- match(ids, bim[[2L]])
  if (length(ids) != m || anyDuplicated(ids) || anyNA(pos) || any(diff(pos) <= 0L))
    stop("Invalid marker panel: ", m)
  list(size = m, ids = ids, pos = pos)
})
names(panels) <- as.character(marker_sizes)
for (j in 2:length(panels)) if (!all(panels[[j - 1L]]$ids %in% panels[[j]]$ids))
  stop("Marker panels are not nested.")
panel50 <- panels[["50000"]]
panel5m <- panels[["5000000"]]
for (j in seq_along(panels)) {
  if (!identical(panels[[j]]$ids, panel5m$ids[match(panels[[j]]$ids, panel5m$ids)]))
    stop("Marker order differs from the 5m master panel.")
}
relative_panels <- lapply(panels, function(x) match(x$ids, panel5m$ids))
panel50_master_pos <- panel50$pos

# Construct exact-size parent-closed A pedigrees containing the common 10k IDs.
ped_index <- seq_len(nrow(ped)); names(ped_index) <- ped$id
parent_index <- function(x) {
  x <- trimws(x); missing <- is.na(x) | x == "" | x == "0"; x[missing] <- NA_character_
  answer <- unname(ped_index[x])
  if (any(!missing & is.na(answer))) stop("Pedigree contains an unrecognized parent ID.")
  answer
}
sire <- parent_index(ped$sire); dam <- parent_index(ped$dam)
if (any((!is.na(sire) & sire >= ped_index) | (!is.na(dam) & dam >= ped_index)))
  stop("Pedigree is not parent-before-offspring ordered.")
common_ids <- geno_order$id[seq_len(common_n)]
focal <- match(common_ids, ped$id)
if (anyNA(focal)) stop("A/C genotype IDs are absent from the pedigree.")
included <- logical(nrow(ped)); included[focal] <- TRUE
for (i in rev(ped_index)) if (included[i]) {
  if (!is.na(sire[i])) included[sire[i]] <- TRUE
  if (!is.na(dam[i])) included[dam[i]] <- TRUE
}
if (sum(included) != 45089L) stop("Unexpected common-genotype ancestor closure size.")
a_members <- vector("list", length(pedigree_sizes)); names(a_members) <- as.character(pedigree_sizes)
current_n <- sum(included)
for (j in seq_along(pedigree_sizes)) if (pedigree_sizes[j] == current_n)
  a_members[[j]] <- included
for (i in ped_index) {
  if (included[i]) next
  sire_ok <- is.na(sire[i]) || included[sire[i]]
  dam_ok <- is.na(dam[i]) || included[dam[i]]
  if (sire_ok && dam_ok) {
    included[i] <- TRUE; current_n <- current_n + 1L
    hit <- match(current_n, pedigree_sizes)
    if (!is.na(hit)) a_members[[hit]] <- included
    if (current_n == max(pedigree_sizes)) break
  }
}
if (any(vapply(a_members, is.null, logical(1L))))
  stop("Could not construct all exact-size parent-closed A pedigrees.")

scenario_dir <- function(name) file.path(out_root, name)
write_text <- function(x, path) writeLines(as.character(x), path, useBytes = TRUE)
write_plink_table <- function(x, path) utils::write.table(x, path, sep = "\t",
  row.names = FALSE, col.names = FALSE, quote = FALSE)
make_fam <- function(ids) {
  x <- fam[match(ids, fam[[2L]]), , drop = FALSE]
  if (anyNA(x[[2L]])) stop("Scenario genotype ID missing from source FAM.")
  keep <- x[[2L]]; x[[3L]][!x[[3L]] %in% keep] <- "0"; x[[4L]][!x[[4L]] %in% keep] <- "0"
  x
}
write_scenario_metadata <- function(name, kind, nped, ids, panel, ped_rows = NULL) {
  dir <- scenario_dir(name); dir.create(dir, recursive = TRUE)
  write_plink_table(make_fam(ids), file.path(dir, "genotypes.fam"))
  write_plink_table(bim[panel$pos, , drop = FALSE], file.path(dir, "genotypes.bim"))
  write_text(ids, file.path(dir, "genotyped_ids.txt"))
  write_text(panel$ids, file.path(dir, "marker_ids.txt"))
  if (is.null(ped_rows)) {
    if (!file.copy(file.path(data_root, "pedigree.txt"), file.path(dir, "pedigree.txt")))
      stop("Could not copy full pedigree for ", name)
    indiv <- individuals
  } else {
    selected_ids <- ped$id[ped_rows]; ped_out <- ped[ped_rows, , drop = FALSE]
    a_mask <- logical(nrow(ped)); a_mask[ped_rows] <- TRUE
    parent_is_kept <- function(p) {
      ok <- is.na(p); present <- !is.na(p); ok[present] <- a_mask[p[present]]; ok
    }
    if (any(!parent_is_kept(sire[ped_rows])) || any(!parent_is_kept(dam[ped_rows])))
      stop("A pedigree selection omitted a recorded parent.")
    write.table(ped_out, file.path(dir, "pedigree.txt"), sep = "\t",
      row.names = FALSE, quote = FALSE)
    indiv <- individuals[match(selected_ids, individuals$id), , drop = FALSE]
  }
  indiv$genotyped <- indiv$id %in% ids
  write.table(indiv, file.path(dir, "individuals.txt"), sep = "\t",
    row.names = FALSE, quote = FALSE)
  utils::write.csv(data.frame(pedigree = nped, genotyped = length(ids),
    markers = panel$size), file.path(dir, "validation_summary.csv"), row.names = FALSE)
  utils::write.csv(data.frame(scenario = name, series = kind, pedigree = nped,
    genotyped = length(ids), markers = panel$size, seed = 123L,
    source = "cattle-700k / AlphaSimR job 63094223",
    source_bed = basename(master_bed), extraction = "sequential PLINK BED bit extraction"),
    file.path(dir, "scenario_manifest.csv"), row.names = FALSE)
}

b_scenarios <- lapply(sample_sizes, function(g) list(g = g,
  name = sprintf("B_n1200000_g%d_m50000", g)))
c_scenarios <- lapply(marker_sizes, function(m) list(m = m,
  name = sprintf("C_n1200000_g10000_m%d", m), panel = panels[[as.character(m)]]))
for (x in b_scenarios) write_scenario_metadata(x$name, "B", 1200000L,
  geno_order$id[seq_len(x$g)], panel50)
for (x in c_scenarios) write_scenario_metadata(x$name, "C", 1200000L,
  common_ids, x$panel)
for (j in seq_along(pedigree_sizes)) write_scenario_metadata(
  sprintf("A_n%d_g10000_m50000", pedigree_sizes[j]), "A", pedigree_sizes[j],
  common_ids, panel50, ped_rows = which(a_members[[j]]))

# Extract packed 2-bit PLINK genotypes from SNP-major raw BED bytes. This reads
# the 815-GiB source sequentially; it never maps/materialises the full BED.
Rcpp::cppFunction(code = '
Rcpp::RawVector pack_selected(Rcpp::RawVector src, Rcpp::IntegerVector rows,
                              int source_n, int n_markers) {
  int source_bpm = (source_n + 3) / 4;
  int n = rows.size();
  if (n % 4 != 0) Rcpp::stop("selected sample count must be divisible by four");
  int out_bpm = n / 4;
  Rcpp::RawVector out((R_xlen_t)out_bpm * n_markers);
  std::fill(out.begin(), out.end(), (Rbyte)0);
  for (int m = 0; m < n_markers; ++m) {
    R_xlen_t src_base = (R_xlen_t)m * source_bpm;
    R_xlen_t out_base = (R_xlen_t)m * out_bpm;
    for (int j = 0; j < n; ++j) {
      int row = rows[j] - 1;
      unsigned int byte = (unsigned char)src[src_base + row / 4];
      unsigned int code = (byte >> (2 * (row % 4))) & 3U;
      if (code == 1U) Rcpp::stop("missing genotype encountered in master BED");
      out[out_base + j / 4] = (Rbyte)((unsigned char)out[out_base + j / 4] |
        (code << (2 * (j % 4))));
    }
  }
  return out;
}', includes = '#include <Rcpp.h>\n#include <algorithm>')
Rcpp::cppFunction(code = '
Rcpp::RawVector prefix_samples(Rcpp::RawVector packed, int max_n,
                               int keep_n, int n_markers) {
  int max_bpm = max_n / 4, keep_bpm = keep_n / 4;
  Rcpp::RawVector out((R_xlen_t)keep_bpm * n_markers);
  for (int m = 0; m < n_markers; ++m)
    for (int b = 0; b < keep_bpm; ++b)
      out[(R_xlen_t)m * keep_bpm + b] = packed[(R_xlen_t)m * max_bpm + b];
  return out;
}', includes = '#include <Rcpp.h>')

bed_path <- function(name) file.path(scenario_dir(name), "genotypes.bed")
write_header <- function(path) { c <- file(path, "wb"); writeBin(bed_header, c); c }
close_con <- function(c) if (isOpen(c)) close(c)
b700_name <- b_scenarios[[length(b_scenarios)]]$name
c5m_name <- c_scenarios[[length(c_scenarios)]]$name
b700_con <- write_header(bed_path(b700_name))
c5m_con <- write_header(bed_path(c5m_name))
source_con <- file(master_bed, "rb"); seek(source_con, where = 3, origin = "start")
block_markers <- 64L
read_stream <- function(nmarkers) readBin(source_con, "raw",
  n = as.integer(source_bytes_per_marker * nmarkers))
timed("stream_source_and_write_maximum_B_C_BED", {
  for (first in seq.int(1L, nrow(bim), by = block_markers)) {
    count <- min(block_markers, nrow(bim) - first + 1L)
    raw_block <- read_stream(count)
    if (length(raw_block) != source_bytes_per_marker * count)
      stop("Unexpected end of master BED at marker ", first)
    last <- first + count - 1L
    b_first <- findInterval(first - 1L, panel50_master_pos) + 1L
    b_last <- findInterval(last, panel50_master_pos)
    if (b_first <= b_last) {
      b_local <- panel50_master_pos[b_first:b_last] - first + 1L
      raw_mat <- matrix(raw_block, nrow = source_bytes_per_marker, ncol = count)
      block_b <- as.raw(as.vector(raw_mat[, b_local, drop = FALSE]))
      packed_b <- pack_selected(block_b, as.integer(geno_source_rows), nrow(fam), length(b_local))
      writeBin(packed_b, b700_con)
    }
    c_first <- findInterval(first - 1L, panel5m$pos) + 1L
    c_last <- findInterval(last, panel5m$pos)
    if (c_first <= c_last) {
      c_local <- panel5m$pos[c_first:c_last] - first + 1L
      raw_mat <- matrix(raw_block, nrow = source_bytes_per_marker, ncol = count)
      block_c <- as.raw(as.vector(raw_mat[, c_local, drop = FALSE]))
      selected_c <- pack_selected(block_c,
        as.integer(geno_source_rows[seq_len(common_n)]), nrow(fam), length(c_local))
      writeBin(selected_c, c5m_con)
    }
    if (first == 1L || first %% 100000L < block_markers || first + count - 1L == nrow(bim))
      cat("Streamed master markers", first + count - 1L, "of", nrow(bim), "\n")
    rm(raw_block)
    if (b_first <= b_last) rm(raw_mat, block_b, packed_b)
    if (c_first <= c_last) rm(raw_mat, block_c, selected_c)
    if (first %% 8192L < block_markers) gc(verbose = FALSE)
  }
})
close_con(source_con); close_con(b700_con); close_con(c5m_con)

# Derive all smaller B packages from one read of the 700k BED.
timed("write_nested_B_genotype_subsets", {
  in_con <- file(bed_path(b700_name), "rb"); seek(in_con, where = 3, origin = "start")
  out_cons <- lapply(b_scenarios[-length(b_scenarios)], function(x) write_header(bed_path(x$name)))
  max_bpm <- 700000L / 4L
  for (first in seq.int(1L, panel50$size, by = block_markers)) {
    count <- min(block_markers, panel50$size - first + 1L)
    x <- readBin(in_con, "raw", n = as.integer(max_bpm * count))
    for (j in seq_along(out_cons)) {
      packed <- prefix_samples(x, 700000L, b_scenarios[[j]]$g, count)
      writeBin(packed, out_cons[[j]])
    }
  }
  close_con(in_con); lapply(out_cons, close_con)
})

# Derive all smaller C packages from one read of the maximum 10k x 5m BED.
timed("write_nested_C_marker_subsets", {
  in_con <- file(bed_path(c5m_name), "rb"); seek(in_con, where = 3, origin = "start")
  out_cons <- lapply(c_scenarios[-length(c_scenarios)], function(x) write_header(bed_path(x$name)))
  bytes_per_marker <- common_n / 4L
  for (first in seq.int(1L, panel5m$size, by = 4096L)) {
    count <- min(4096L, panel5m$size - first + 1L)
    x <- readBin(in_con, "raw", n = as.integer(bytes_per_marker * count))
    raw_mat <- matrix(x, nrow = bytes_per_marker, ncol = count)
    last <- first + count - 1L
    for (j in seq_along(out_cons)) {
      rel <- relative_panels[[as.character(c_scenarios[[j]]$m)]]
      lo <- findInterval(first - 1L, rel) + 1L
      hi <- findInterval(last, rel)
      if (lo <= hi) {
        local <- rel[seq.int(lo, hi)] - first + 1L
        writeBin(as.raw(as.vector(raw_mat[, local, drop = FALSE])), out_cons[[j]])
      }
    }
  }
  close_con(in_con); lapply(out_cons, close_con)
})

# A has its own byte-identical copies of the shared 10k x 50k B genotype triplet.
# Its BIM/FAM files were already written as scenario metadata above; only the
# BED is missing here. Re-copying BIM/FAM would fail because those files exist.
b10_name <- "B_n1200000_g10000_m50000"
for (n in pedigree_sizes) {
  name <- sprintf("A_n%d_g10000_m50000", n)
  for (ext in c("bim", "fam")) {
    expected <- readLines(file.path(scenario_dir(b10_name), paste0("genotypes.", ext)),
      warn = FALSE)
    observed <- readLines(file.path(scenario_dir(name), paste0("genotypes.", ext)),
      warn = FALSE)
    if (!identical(expected, observed))
      stop("A scenario ", ext, " differs from its common B 10k package: ", name)
  }
  bed_source <- file.path(scenario_dir(b10_name), "genotypes.bed")
  bed_target <- file.path(scenario_dir(name), "genotypes.bed")
  if (!file.copy(bed_source, bed_target, overwrite = TRUE))
    stop("Could not copy A genotype BED: ", name)
}

# Compare raw PLINK genotype codes for sampled cells in every output with the
# corresponding source bytes. No source mapping and no full source read-in.
read_codes <- function(path, n, rows, cols) {
  con <- file(path, "rb"); on.exit(close_con(con)); bpm <- ceiling(n / 4)
  ans <- matrix(NA_integer_, length(rows), length(cols))
  for (j in seq_along(cols)) {
    seek(con, where = 3 + (as.double(cols[j]) - 1) * bpm, origin = "start")
    bytes <- readBin(con, "raw", n = bpm)
    ix <- as.integer(rows) - 1L
    ans[, j] <- bitwAnd(bitwShiftR(as.integer(bytes[ix %/% 4L + 1L]),
      2L * (ix %% 4L)), 3L)
  }
  ans
}
check_one <- function(name, source_rows, source_cols, n, m) {
  dir <- scenario_dir(name); bed <- bed_path(name)
  expected_size <- 3 + as.double(m) * ceiling(n / 4)
  if (file.info(bed)$size != expected_size) stop("Wrong BED length: ", name)
  f <- read.table(file.path(dir, "genotypes.fam"), header = FALSE,
    colClasses = "character", stringsAsFactors = FALSE)
  b <- read.table(file.path(dir, "genotypes.bim"), header = FALSE,
    sep = "\t", quote = "", comment.char = "", colClasses = "character")
  if (nrow(f) != n || nrow(b) != m) stop("Wrong FAM/BIM count: ", name)
  rr <- unique(as.integer(round(seq(1, n, length.out = min(17L, n)))))
  cc <- unique(as.integer(round(seq(1, m, length.out = min(13L, m)))))
  if (!identical(unname(read_codes(bed, n, rr, cc)),
                 unname(read_codes(master_bed, 700000L, source_rows[rr], source_cols[cc]))))
    stop("BED round-trip raw-code mismatch: ", name)
  invisible(TRUE)
}
for (x in b_scenarios) check_one(x$name, geno_source_rows[seq_len(x$g)],
  panel50$pos, x$g, panel50$size)
for (x in c_scenarios) check_one(x$name, geno_source_rows[seq_len(common_n)],
  x$panel$pos, common_n, x$m)
for (n in pedigree_sizes) check_one(sprintf("A_n%d_g10000_m50000", n),
  geno_source_rows[seq_len(common_n)], panel50$pos, common_n, panel50$size)

scenario_names <- c(vapply(b_scenarios, `[[`, character(1L), "name"),
  vapply(c_scenarios, `[[`, character(1L), "name"),
  sprintf("A_n%d_g10000_m50000", pedigree_sizes))
for (name in scenario_names) writeLines(c(
  "Standalone PLINK BED/BIM/FAM and pedigree package verified.",
  paste("scenario:", name), "master population: cattle-700k",
  "master BED was streamed read-only; no source population files were modified."),
  file.path(scenario_dir(name), "READY"))
utils::write.csv(data.frame(scenario = scenario_names,
  path = file.path("study/abc_inputs/attempt1", scenario_names),
  bed_bytes = vapply(scenario_names, function(nm)
    file.info(bed_path(nm))$size, numeric(1L)),
  package_bytes = vapply(scenario_names, function(nm) {
    files <- list.files(scenario_dir(nm), full.names = TRUE, recursive = TRUE)
    sum(file.info(files)$size, na.rm = TRUE)
  }, numeric(1L))), file.path(out_root, "scenario_manifest.csv"), row.names = FALSE)

process_time_end <- proc.time(); process_io_delta <- proc_io() - process_io_start
timings[[length(timings) + 1L]] <- data.frame(stage = "TOTAL_prepare_process",
  elapsed_sec = unname(process_time_end[["elapsed"]] - process_time_start[["elapsed"]]),
  user_cpu_sec = unname(process_time_end[["user.self"]] - process_time_start[["user.self"]]),
  system_cpu_sec = unname(process_time_end[["sys.self"]] - process_time_start[["sys.self"]]),
  rchar_bytes = unname(process_io_delta[["rchar"]]),
  physical_read_bytes = unname(process_io_delta[["read_bytes"]]),
  physical_write_bytes = unname(process_io_delta[["write_bytes"]]))
utils::write.csv(do.call(rbind, timings), file.path(out_root,
  "preparation_timings.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_root, "session_info.txt"))
writeLines(c("A/B/C input preparation complete; all 25 standalone scenarios passed raw-code checks.",
  "All A scenarios contain independent copies of the common 10k x 50k genotype triplet.",
  "All B and C scenarios have their own PLINK BED/BIM/FAM files.",
  "The 815-GiB master BED was streamed sequentially and never mapped/materialised.",
  "No PCA, Hutch++, or population simulation was run."),
  file.path(out_root, "PREPARATION_PASSED.txt"))
cat(readLines(file.path(out_root, "PREPARATION_PASSED.txt")), sep = "\n")
