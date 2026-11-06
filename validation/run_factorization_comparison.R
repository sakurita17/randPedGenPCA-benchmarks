# Rscript validation/run_factorization_comparison.R DATASET OUTPUT [REPEATS CENTER CANDIDATE]
# Rebuilds the frozen reference and snapshots the current candidate in temporary
# libraries, then compares unprofiled PCA in separate processes. No global install.
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("Specify DATASET OUTPUT [REPEATS CENTER]")
dataset <- normalizePath(args[1], mustWork = TRUE)
output <- args[2]
if (file.exists(output)) stop("Output must be new: ", output)
repeats <- if (length(args) >= 3L) as.integer(args[3]) else 3L
center <- if (length(args) >= 4L) as.logical(args[4]) else FALSE
candidate_mode <- if (length(args) >= 5L) match.arg(args[5], c("working", "frozen_opt001")) else "working"
stopifnot(repeats >= 1L, !is.na(center))
benchmark_root <- normalizePath(".")
dep_root <- normalizePath("../pedigreeTools", mustWork = TRUE)
pkg_root <- normalizePath("../RandPedGenPCA", mustWork = TRUE)
scratch <- tempfile("OPT001_")
dir.create(scratch)
ref <- file.path(scratch, "reference"); new <- file.path(scratch, "candidate")
dir.create(ref); dir.create(new)
run <- function(command, arguments) {
  log <- suppressWarnings(system2(command, vapply(arguments, shQuote, character(1)),
                                  stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(log, "status"))) stop(paste(log, collapse = "\n"))
  log
}
archive <- function(repo, commit, target, path = NULL) {
  tar <- paste0(target, ".tar")
  dir.create(target, recursive = TRUE, showWarnings = FALSE)
  run("git", c("-C", repo, "archive", "--format=tar", paste0("--output=", tar), commit, path))
  utils::untar(tar, exdir = target)
}
dep_commit <- "3d8914d37fbe56fa82d58fab4dad72fe67799f6e"
pkg_commit <- "f1b8a45826dd62d209fd3851133b22768ebc0531"
archive(dep_root, dep_commit, file.path(ref, "pedigreeTools"))
archive(pkg_root, pkg_commit, ref, "randPedGenPCA")
# Snapshot only package material; omit unrelated repositories and compiled files.
snapshot <- function(src, dest) {
  dir.create(dest, recursive = TRUE)
  parts <- c("DESCRIPTION", "NAMESPACE", "R", "src", "man", "inst", "LICENSE", "COPYING")
  for (part in parts) {
    path <- file.path(src, part)
    if (!file.exists(path)) next
    if (dir.exists(path)) {
      files <- list.files(path, recursive = TRUE, all.files = TRUE, full.names = TRUE)
      files <- files[!grepl("[.](o|so|dll|dylib)$|[.]DS_Store$", files)]
      for (file in files) {
        relative <- substring(file, nchar(src) + 2L)
        target <- file.path(dest, relative)
        dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
        stopifnot(file.copy(file, target))
      }
    } else stopifnot(file.copy(path, file.path(dest, part)))
  }
}
candidate_dep <- "2977ee94e68004d0b046c7c6a50fdf500dc6deb6"
candidate_pkg <- "b12eb49e5ecab86ebebd2c0c41f9f698415b5c1b"
if (candidate_mode == "frozen_opt001") {
  archive(dep_root, candidate_dep, file.path(new, "pedigreeTools"))
  archive(pkg_root, candidate_pkg, new, "randPedGenPCA")
} else {
  snapshot(dep_root, file.path(new, "pedigreeTools"))
  snapshot(file.path(pkg_root, "randPedGenPCA"), file.path(new, "randPedGenPCA"))
}
libraries <- file.path(c(ref, new), "library")
logs <- character()
for (i in 1:2) {
  dir.create(libraries[i])
  cat("Installing", c("reference", "candidate")[i], "dependency in a temporary library...\n")
  logs <- c(logs, paste0("# ", c("reference", "candidate")[i]),
    run(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--with-keep.source",
       "-l", libraries[i], file.path(c(ref, new)[i], "pedigreeTools"))))
}
log <- run(file.path(R.home("bin"), "Rscript"), c(
  file.path(benchmark_root, "validation", "compare_pca_versions.R"), dataset,
  file.path(ref, "randPedGenPCA"), libraries[1],
  file.path(new, "randPedGenPCA"), libraries[2], output,
  as.character(repeats), as.character(center), "123"))
writeLines(logs, file.path(output, "installation.log"))
writeLines(c(
  paste("candidate_mode", candidate_mode),
  if (candidate_mode == "frozen_opt001") c(paste("measured_candidate_pedigreeTools", candidate_dep),
    paste("measured_candidate_randPedGenPCA", candidate_pkg)),
  paste("candidate_pedigreeTools_HEAD", run("git", c("-C", dep_root, "rev-parse", "HEAD"))),
  paste("candidate_randPedGenPCA_HEAD", run("git", c("-C", pkg_root, "rev-parse", "HEAD"))),
  paste("benchmark_HEAD", run("git", c("-C", benchmark_root, "rev-parse", "HEAD"))),
  "HEAD does not include uncommitted edits; saved source hashes/function dumps identify the actual measured code."
), file.path(output, "candidate_versions.txt"))
writeLines(c(paste("reference_pedigreeTools", dep_commit),
             paste("reference_randPedGenPCA", pkg_commit),
             if (candidate_mode == "frozen_opt001") paste("candidate: frozen commits", candidate_dep, candidate_pkg) else
               "candidate: working source snapshots, identified by hashes and function dumps"),
           file.path(output, "reference_versions.txt"))
cat(log, sep = "\n")
