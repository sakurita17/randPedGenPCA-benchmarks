# Internal worker for compare_pca_versions.R. One unprofiled PCA per R process.
args <- commandArgs(TRUE)
if (length(args) != 5L) stop("Specify DATASET PACKAGE_ROOT OUTPUT CENTER SEED")
dataset <- normalizePath(args[1], mustWork = TRUE)
root <- normalizePath(args[2], mustWork = TRUE)
out <- args[3]
center <- as.logical(args[4]); seed <- as.integer(args[5])
stopifnot(!is.na(center), seed > 0L, !file.exists(out))
dir.create(file.path(out, "source"), recursive = TRUE)
out <- normalizePath(out)
data <- readRDS(dataset)
files <- file.path(root, "R", c("utils.R", "rhpca.R", "hutchH.R"))
stopifnot(all(file.copy(files, file.path(out, "source"))))
files <- file.path(out, "source", basename(files))
pkg <- new.env(parent = asNamespace("pedigreeTools"))
for (file in files) sys.source(file, envir = pkg)
write.csv(data.frame(file = files, md5 = unname(tools::md5sum(files))),
          file.path(out, "sources_md5.csv"), row.names = FALSE)
writeLines(unlist(lapply(c("getLInv", "getHx", "implicitMasuda", "prepareMasuda"), function(n) {
  ns <- asNamespace("pedigreeTools")
  if (!exists(n, ns, inherits = FALSE)) return(c(paste0("# ", n, " unavailable"), ""))
  c(paste0("# ", n), deparse(get(n, ns)), "")
})), file.path(out, "dependency_functions.R"))
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
gc()
set.seed(seed)
arguments <- list(X = data$ped, M = data$M,
  rho = 5L, q = 4L, l = 20L, centredH = center, centred = "0.5",
  epsilon = 0.01, numVectorsTrace = 50L)
# OPT-001 is a historical uncached-versus-cached-Cholesky comparison. Pin the
# reference backend explicitly when the newer API supports solver selection.
if ("solver" %in% names(formals(pkg$rhpca.pedigree))) arguments$solver <- "cholesky"
elapsed <- system.time(fit <- do.call(pkg$rhpca.pedigree, arguments))[["elapsed"]]
saveRDS(fit, file.path(out, "fit.rds"), compress = FALSE)
diagnostics <- attr(fit, "diagnostics")$solver
saveRDS(diagnostics, file.path(out, "solver_diagnostics.rds"))
write.csv(data.frame(n = data$n, n_genotyped = nrow(data$M), markers = ncol(data$M),
  centredH = center, rho = 5L, q = 4L, l = 20L, trace_vectors = 50L, seed = seed,
  input_md5 = unname(tools::md5sum(dataset)),
  pedigreeTools_version = as.character(packageVersion("pedigreeTools")),
  pedigreeTools_library = find.package("pedigreeTools"), pca_elapsed_sec = elapsed,
  score_rows = nrow(fit$x), score_columns = ncol(fit$x),
  factor_class = if (is.null(diagnostics$factor_class)) NA_character_ else diagnostics$factor_class,
  factorization_count = if (is.null(diagnostics$factorization_count)) NA_integer_ else diagnostics$factorization_count),
  file.path(out, "measurement.csv"), row.names = FALSE)
