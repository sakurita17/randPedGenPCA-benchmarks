args <- commandArgs(TRUE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "common.R"))
if (file.exists(file.path(data_dir, "READY"))) {check_ready(); cat("Prepared data already verified.\n"); quit(status=0)}
if (dir.exists(data_dir)) stop("An incomplete data folder exists. Preserve it and use a fresh bundle directory for a new preparation.")
dir.create(data_dir, recursive = TRUE)
saveRDS(cfg, file.path(data_dir, "config.rds"))
skip_install <- "--skip-install" %in% args
if (skip_install && !smoke) stop("Skipping installation is allowed only for the small local smoke test.")
if (!skip_install) {
  dir.create(private_library, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(private_library, .libPaths()))
  required <- c("MASS", "Matrix", "Rcpp", "spam", "ggplot2")
  missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) stop("Missing dependencies in Eddie R libraries: ", paste(missing, collapse=", "))
  for (pkg in c("pedigreeTools", "randPedGenPCA")) {
    status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--clean", "--with-keep.source",
      "-l", shQuote(private_library), shQuote(file.path(study_root, "packages", pkg))))
    if (status != 0) stop("Package installation failed: ", pkg)
  }
}
stopifnot(requireNamespace("pedigreeTools", quietly=TRUE), requireNamespace("randPedGenPCA", quietly=TRUE))
if (as.character(packageVersion("pedigreeTools")) != "0.2.0.9003" ||
    as.character(packageVersion("randPedGenPCA")) != "0.0.0.9003") stop("Unexpected scientific package versions.")
Sys.setenv(R_LIBS_USER = paste(.libPaths(), collapse=.Platform$path.sep))
master_file <- file.path(data_dir, "master.rds")
legacy_file <- Sys.getenv("PCA_EXISTING_DATASET")
if (!nzchar(legacy_file) && smoke) {
  legacy_file <- file.path(data_dir,"legacy_test_fixture.rds")
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla",
    shQuote(file.path(study_root,"validation/large_population.R")),"prepare",shQuote(legacy_file),
    cfg$n,cfg$markers,cfg$generations,2,0.5,cfg$simulation_seed))
  if (status!=0) stop("Small legacy fixture creation failed.")
}
if (!nzchar(legacy_file) || !file.exists(legacy_file)) stop("Specify the existing population through PCA_EXISTING_DATASET.")
legacy_file <- normalizePath(legacy_file)
legacy_hash <- unname(tools::md5sum(legacy_file))
legacy <- readRDS(legacy_file)
stopifnot(legacy$n==cfg$n,ncol(legacy$M)==cfg$markers,
  legacy$generation_count==cfg$generations,legacy$seed==cfg$simulation_seed)
source(file.path(study_root,"validation/eddie_100k/recover_legacy.R"))
recovery_elapsed <- system.time(master <- recover_legacy_population(legacy,cfg$genotype_generations))[["elapsed"]]
stopifnot(identical(master$ped,legacy$ped),unname(tools::md5sum(legacy_file))==legacy_hash)
saveRDS(master,master_file,compress=FALSE)
saveRDS(list(source_file=legacy_file,source_md5=legacy_hash,original_n=legacy$n,
  original_genotyped=nrow(legacy$M),recovered_genotyped=nrow(master$M),
  recovery_elapsed_sec=recovery_elapsed,checks=master$recovery),file.path(data_dir,"population_reuse.rds"))
write.csv(data.frame(check=c("saved_pedigree_identical","saved_genotypes_and_IDs_identical","source_file_unchanged"),
  pass=TRUE),file.path(data_dir,"recovery_checks.csv"),row.names=FALSE)
stopifnot(master$n == cfg$n, nrow(master$M) == max(cfg$counts))
set.seed(cfg$subset_seed)
original_index <- match(rownames(legacy$M),rownames(master$M))
stopifnot(!anyNA(original_index),!anyDuplicated(original_index))
additional_index <- setdiff(seq_len(nrow(master$M)),original_index)
permutation <- c(original_index[sample.int(length(original_index))],
  additional_index[sample.int(length(additional_index))])
saveRDS(permutation, file.path(data_dir, "nested_permutation.rds"))
hashes <- list()
for (count in cfg$counts) {
  index <- sort(permutation[seq_len(count)])
  subset <- master
  subset$M <- master$M[index, , drop=FALSE]
  stopifnot(identical(subset$ped, master$ped), identical(subset$M, master$M[index, , drop=FALSE]))
  if (count==nrow(legacy$M)) stopifnot(identical(subset$M,legacy$M))
  if (count>=nrow(legacy$M)) stopifnot(identical(subset$M[rownames(legacy$M),,drop=FALSE],legacy$M))
  path <- file.path(data_dir, sprintf("data_g%d.rds", count))
  saveRDS(subset, path, compress=FALSE)
  write.csv(data.frame(id=rownames(subset$M)), sub("[.]rds$", "_ids.csv", path), row.names=FALSE)
  hashes[[length(hashes)+1L]] <- data.frame(n=cfg$n, genotyped=count, pedigree_percent=100*count/cfg$n,
    file=basename(path), md5=unname(tools::md5sum(path)))
  cat("Saved nested subset:", count, "genotyped;", cfg$n, "pedigree animals\n")
}
write.csv(do.call(rbind, hashes), file.path(data_dir, "datasets.csv"), row.names=FALSE)
writeLines(capture.output(sessionInfo()), file.path(data_dir, "session_info.txt"))
check_sources()
writeLines("Preparation and nested-subset checks passed.", file.path(data_dir, "READY"))
cat("READY:", data_dir, "\n")
