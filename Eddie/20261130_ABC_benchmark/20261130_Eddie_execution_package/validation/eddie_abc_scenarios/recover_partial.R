args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: recover_partial.R CATTLE_DATA_ROOT EXISTING_OUTPUT_ROOT")
data_root <- normalizePath(args[[1L]], mustWork = TRUE)
out_root <- args[[2L]]
if (!dir.exists(out_root)) stop("Partial output root does not exist: ", out_root)
if (file.exists(file.path(out_root, "PREPARATION_PASSED.txt")))
  stop("This output already has a PREPARATION_PASSED marker; preserving it.")

sample_sizes <- c(500L, 2000L, 5000L, 10000L, 25000L, 50000L,
  100000L, 200000L, 500000L, 700000L)
marker_sizes <- c(50000L, 170000L, 500000L, 800000L, 1000000L,
  2000000L, 3000000L, 4000000L, 5000000L)
pedigree_sizes <- c(200000L, 400000L, 600000L, 800000L, 1000000L, 1200000L)
common_n <- 10000L
master_bed <- file.path(data_root, "genotypes.bed")
timings <- list(); t_all <- proc.time()

timed <- function(label, expr) {
  t0 <- proc.time(); force(expr); t1 <- proc.time()
  timings[[length(timings) + 1L]] <<- data.frame(stage = label,
    elapsed_sec = unname(t1[["elapsed"]] - t0[["elapsed"]]),
    user_cpu_sec = unname(t1[["user.self"]] - t0[["user.self"]]),
    system_cpu_sec = unname(t1[["sys.self"]] - t0[["sys.self"]]))
}
scenario_dir <- function(name) file.path(out_root, name)
bed_path <- function(name) file.path(scenario_dir(name), "genotypes.bed")
must_exist <- function(path) if (!file.exists(path)) stop("Missing expected file: ", path)

ped <- read.delim(file.path(data_root, "pedigree.txt"), colClasses = "character",
  stringsAsFactors = FALSE)
individuals <- read.delim(file.path(data_root, "individuals.txt"),
  colClasses = c("character", "character", "character", "integer", "logical"),
  stringsAsFactors = FALSE)
fam <- read.table(file.path(data_root, "genotypes.fam"), header = FALSE,
  colClasses = "character", stringsAsFactors = FALSE)
bim <- read.table(file.path(data_root, "genotypes.bim"), header = FALSE,
  sep = "\t", quote = "", comment.char = "", colClasses = "character",
  stringsAsFactors = FALSE)
geno_ids <- readLines(file.path(data_root, "genotyped_ids.txt"), warn = FALSE)
if (nrow(ped) != 1200000L || nrow(individuals) != 1200000L ||
    nrow(fam) != 700000L || nrow(bim) != 5000000L ||
    !identical(fam[[2L]], geno_ids)) stop("Source population counts/IDs changed.")

# Recreate the exact seed-123 genotype ordering used by the original attempt.
z <- individuals[match(geno_ids, individuals$id), , drop = FALSE]
stratum <- interaction(z$cohort, z$population, z$sex, drop = TRUE, lex.order = TRUE)
groups <- split(z$id, stratum); set.seed(123L); groups <- lapply(groups, sample)
parts <- lapply(names(groups), function(g) {
  ids <- groups[[g]]
  data.frame(id = ids, stratum = g, within_stratum = seq_along(ids),
    fraction = (seq_along(ids) - 0.5) / length(ids), stringsAsFactors = FALSE)
})
geno_order <- do.call(rbind, parts)
geno_order <- geno_order[order(geno_order$fraction, geno_order$stratum,
  geno_order$within_stratum), , drop = FALSE]
rownames(geno_order) <- NULL
source_rows <- match(geno_order$id, fam[[2L]])
if (anyNA(source_rows) || anyDuplicated(source_rows)) stop("Genotype order does not map to source FAM.")

panels <- lapply(marker_sizes, function(m) {
  ids <- readLines(file.path(data_root, paste0("markers_", m, ".txt")), warn = FALSE)
  pos <- match(ids, bim[[2L]])
  if (length(ids) != m || anyNA(pos) || any(diff(pos) <= 0L))
    stop("Invalid source marker list for m=", m)
  list(size = m, ids = ids, pos = pos)
})
names(panels) <- as.character(marker_sizes)
for (j in 2:length(panels)) if (!all(panels[[j - 1L]]$ids %in% panels[[j]]$ids))
  stop("Source marker panels are no longer nested.")
panel50 <- panels[["50000"]]
panel5m <- panels[["5000000"]]
relative_panels <- lapply(panels, function(x) match(x$ids, panel5m$ids))
if (any(vapply(relative_panels, anyNA, logical(1L))))
  stop("A marker panel contains markers absent from the 5m panel.")
common_ids <- geno_order$id[seq_len(common_n)]

# The failed attempt created all A metadata. Its first A BED may already be
# present; copy the common B10 BED to all A folders and leave A BIM/FAM intact.
b10_name <- "B_n1200000_g10000_m50000"
must_exist(bed_path(b10_name))
for (n in pedigree_sizes) {
  name <- sprintf("A_n%d_g10000_m50000", n)
  must_exist(file.path(scenario_dir(name), "genotypes.bim"))
  must_exist(file.path(scenario_dir(name), "genotypes.fam"))
  if (!file.copy(bed_path(b10_name), bed_path(name), overwrite = TRUE))
    stop("Could not finish copying common BED into ", name)
}

read_codes <- function(path, n, rows, cols) {
  con <- file(path, "rb"); on.exit(close(con)); bpm <- ceiling(n / 4)
  ans <- matrix(NA_integer_, length(rows), length(cols))
  for (j in seq_along(cols)) {
    seek(con, where = 3 + (as.double(cols[j]) - 1) * bpm, origin = "start")
    bytes <- readBin(con, "raw", n = bpm); ix <- as.integer(rows) - 1L
    ans[, j] <- bitwAnd(bitwShiftR(as.integer(bytes[ix %/% 4L + 1L]),
      2L * (ix %% 4L)), 3L)
  }
  ans
}

# The first preparation attempt incorrectly treated each smaller C marker
# panel as a prefix of the 5m panel. Preserve those rejected BEDs and rebuild
# them by selecting their actual nested marker positions from the valid C5m BED.
timed("repair_nested_C_marker_BEDs_from_C5m", {
  c5m_name <- "C_n1200000_g10000_m5000000"
  must_exist(bed_path(c5m_name))
  rejected_dir <- file.path(out_root, "rejected_C_prefix_BEDs_recovery1")
  dir.create(rejected_dir, recursive = TRUE, showWarnings = FALSE)
  rejected <- character()
  for (m in marker_sizes[-length(marker_sizes)]) {
    name <- sprintf("C_n1200000_g10000_m%d", m)
    src <- bed_path(name)
    if (file.exists(src)) {
      dst <- file.path(rejected_dir, paste0(name, ".bed"))
      if (file.exists(dst)) stop("Refusing to overwrite preserved rejected file: ", dst)
      if (!file.rename(src, dst)) stop("Could not preserve rejected C BED: ", src)
      rejected <- c(rejected, name)
    }
  }
  writeLines(c(
    "Rejected C BED files from failed attempt 1.",
    "These files were incorrectly generated as marker prefixes of the 5m panel.",
    "They are preserved here for traceability and must not be used for analysis.",
    paste("Preserved scenarios:", paste(rejected, collapse = ", "))
  ), file.path(rejected_dir, "README.txt"))

  in_con <- file(bed_path(c5m_name), "rb"); on.exit(close(in_con), add = TRUE)
  seek(in_con, where = 3, origin = "start")
  out_cons <- lapply(marker_sizes[-length(marker_sizes)], function(m) {
    name <- sprintf("C_n1200000_g10000_m%d", m)
    write_header <- function(path) {
      con <- file(path, "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con); con
    }
    write_header(bed_path(name))
  })
  on.exit(lapply(out_cons, close), add = TRUE)
  bytes_per_marker <- common_n / 4L
  block_markers <- 4096L
  for (first in seq.int(1L, panel5m$size, by = block_markers)) {
    count <- min(block_markers, panel5m$size - first + 1L)
    raw_block <- readBin(in_con, "raw", n = as.integer(bytes_per_marker * count))
    raw_mat <- matrix(raw_block, nrow = bytes_per_marker, ncol = count)
    last <- first + count - 1L
    for (j in seq_along(out_cons)) {
      rel <- relative_panels[[as.character(marker_sizes[j])]]
      lo <- findInterval(first - 1L, rel) + 1L
      hi <- findInterval(last, rel)
      if (lo <= hi) {
        local <- rel[seq.int(lo, hi)] - first + 1L
        writeBin(as.raw(as.vector(raw_mat[, local, drop = FALSE])), out_cons[[j]])
      }
    }
  }
  lapply(out_cons, flush)
  cat("Rebuilt C BED marker subsets; preserved", length(rejected),
      "incorrect prefix BEDs in", rejected_dir, "\n")
})

check_one <- function(name, ids, marker_ids, source_sample_rows, source_marker_pos,
                      n, m, expected_pedigree) {
  dir <- scenario_dir(name)
  for (f in c("genotypes.bed", "genotypes.bim", "genotypes.fam", "genotyped_ids.txt",
              "marker_ids.txt", "pedigree.txt", "individuals.txt", "validation_summary.csv",
              "scenario_manifest.csv")) must_exist(file.path(dir, f))
  if (file.info(bed_path(name))$size != 3 + as.double(m) * ceiling(n / 4))
    stop("Incorrect BED file length in ", name)
  f <- read.table(file.path(dir, "genotypes.fam"), header = FALSE,
    colClasses = "character", stringsAsFactors = FALSE)
  b <- read.table(file.path(dir, "genotypes.bim"), header = FALSE, sep = "\t",
    quote = "", comment.char = "", colClasses = "character")
  if (nrow(f) != n || !identical(f[[2L]], ids) || nrow(b) != m ||
      !identical(b[[2L]], marker_ids) ||
      !identical(readLines(file.path(dir, "genotyped_ids.txt"), warn = FALSE), ids) ||
      !identical(readLines(file.path(dir, "marker_ids.txt"), warn = FALSE), marker_ids))
    stop("FAM/BIM/ID lists do not agree in ", name)
  ped_s <- read.delim(file.path(dir, "pedigree.txt"), colClasses = "character",
    stringsAsFactors = FALSE)
  if (nrow(ped_s) != expected_pedigree || !all(ids %in% ped_s$id))
    stop("Pedigree size or genotyped IDs do not agree in ", name)
  info <- read.delim(file.path(dir, "individuals.txt"),
    colClasses = c("character", "character", "character", "integer", "logical"),
    stringsAsFactors = FALSE)
  if (nrow(info) != expected_pedigree || sum(info$genotyped) != n ||
      !setequal(info$id[info$genotyped], ids)) stop("Individual metadata mismatch in ", name)
  rr <- unique(as.integer(round(seq(1, n, length.out = min(17L, n)))))
  cc <- unique(as.integer(round(seq(1, m, length.out = min(13L, m)))))
  if (!identical(unname(read_codes(bed_path(name), n, rr, cc)),
      unname(read_codes(master_bed, 700000L, source_sample_rows[rr], source_marker_pos[cc]))))
    stop("Source/output genotype code mismatch in ", name)
  invisible(TRUE)
}

timed("finish_A_BED_copies_and_verify_25_packages", {
  for (g in sample_sizes) {
    name <- sprintf("B_n1200000_g%d_m50000", g)
    check_one(name, geno_order$id[seq_len(g)], panel50$ids,
      source_rows[seq_len(g)], panel50$pos, g, panel50$size, 1200000L)
  }
  for (m in marker_sizes) {
    p <- panels[[as.character(m)]]
    name <- sprintf("C_n1200000_g10000_m%d", m)
    check_one(name, common_ids, p$ids, source_rows[seq_len(common_n)], p$pos,
      common_n, m, 1200000L)
  }
  for (n in pedigree_sizes) {
    name <- sprintf("A_n%d_g10000_m50000", n)
    check_one(name, common_ids, panel50$ids, source_rows[seq_len(common_n)],
      panel50$pos, common_n, panel50$size, n)
  }
})

scenario_names <- c(sprintf("B_n1200000_g%d_m50000", sample_sizes),
  sprintf("C_n1200000_g10000_m%d", marker_sizes),
  sprintf("A_n%d_g10000_m50000", pedigree_sizes))
for (name in scenario_names) {
  unlink(file.path(scenario_dir(name), "SCENARIO_METADATA_READY"))
  writeLines(c("Standalone PLINK BED/BIM/FAM and pedigree package verified.",
    paste("scenario:", name), "master population: cattle-700k",
    "source was read-only; no source population files were modified."),
    file.path(scenario_dir(name), "READY"))
}
utils::write.csv(data.frame(scenario = scenario_names,
  path = file.path("study/abc_inputs/attempt1", scenario_names),
  bed_bytes = vapply(scenario_names, function(nm) file.info(bed_path(nm))$size, numeric(1L)),
  package_bytes = vapply(scenario_names, function(nm) {
    fs <- list.files(scenario_dir(nm), full.names = TRUE, recursive = TRUE)
    sum(file.info(fs)$size, na.rm = TRUE)
  }, numeric(1L))), file.path(out_root, "scenario_manifest.csv"), row.names = FALSE)
utils::write.csv(do.call(rbind, timings), file.path(out_root, "recovery_timings.csv"),
  row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_root, "recovery_session_info.txt"))
writeLines(c("Partial scenario preparation recovered without re-reading the 815-GiB master BED.",
  "All 25 standalone A/B/C scenario packages passed file-count and sampled raw-code checks.",
  "A genotype BED files were copied from the already prepared B 10k x 50k package."),
  file.path(out_root, "PREPARATION_PASSED.txt"))
cat(readLines(file.path(out_root, "PREPARATION_PASSED.txt")), sep = "\n")
