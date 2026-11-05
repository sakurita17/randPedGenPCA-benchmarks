# One unprofiled PCA; solver failure is recorded explicitly, not silently replaced.
# Rscript solver_experiment_worker.R DATASET ROOT OUTPUT METHOD CENTER TOL MAXITER
args <- commandArgs(TRUE)
stopifnot(length(args) == 7L)
dataset <- normalizePath(args[1], mustWork = TRUE)
root <- normalizePath(args[2], mustWork = TRUE)
out <- args[3]; method <- match.arg(args[4], c("cholesky", "pcg", "reduced"))
center <- as.logical(args[5]); tol <- as.numeric(args[6]); maxiter <- as.integer(args[7])
stopifnot(!file.exists(out), !is.na(center))
dir.create(file.path(out, "source"), recursive = TRUE)
data <- readRDS(dataset)
files <- file.path(root, "R", c("utils.R", "rhpca.R", "hutchH.R"))
stopifnot(all(file.copy(files, file.path(out, "source"))))
pkg <- new.env(parent = asNamespace("pedigreeTools"))
for (file in file.path(out, "source", basename(files))) sys.source(file, envir = pkg)
write.csv(data.frame(file = files, md5 = unname(tools::md5sum(files))),
          file.path(out, "source_md5.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
writeLines(unlist(lapply(c("getHx", "implicitMasuda", "prepareMasuda", "solve_masuda", "masuda_pcg", "masuda_dependency_closure", "oraculumLi", "getGx"), function(n)
  c(paste0("# ", n), deparse(get(n, envir = asNamespace("pedigreeTools"))), ""))),
  file.path(out, "dependency_functions.R"))
dependency_md5 <- unname(tools::md5sum(file.path(out, "dependency_functions.R")))
failure <- NULL; warnings <- character(); fit <- NULL
gc(); set.seed(123)
elapsed <- system.time(tryCatch({
  fit <- withCallingHandlers(pkg$rhpca.pedigree(data$ped, data$M,
    rho = 5L, q = 4L, l = 20L, centredH = center, centred = "0.5", epsilon = 0.01,
    numVectorsTrace = 50L, solver = method, solver_tol = tol, solver_maxiter = maxiter),
    warning = function(w) {warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")})
}, error = function(e) failure <<- e))[["elapsed"]]
diagnostics <- if (!is.null(fit)) attr(fit, "diagnostics")$solver else
  if (inherits(failure, "masuda_convergence_error")) failure$diagnostics else NULL
saveRDS(diagnostics, file.path(out, "solver_diagnostics.rds"))
if (!is.null(diagnostics)) write.csv(diagnostics$history, file.path(out, "solver_history.csv"), row.names = FALSE)
if (!is.null(fit)) saveRDS(fit, file.path(out, "fit.rds"), compress = FALSE)
pick <- function(name, default = NA_real_) if (!is.null(diagnostics[[name]])) diagnostics[[name]] else default
history <- diagnostics$history
maximum <- function(x) if (length(x) && any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
write.csv(data.frame(method = method, status = if (is.null(failure)) "ok" else "error",
  error = if (is.null(failure)) "" else conditionMessage(failure), warnings = paste(warnings, collapse = "; "),
  n = data$n, n_genotyped = nrow(data$M), markers = ncol(data$M), centredH = center,
  rho = 5L, q = 4L, l = 20L, trace_vectors = 50L, seed = 123L,
  pcg_tolerance = tol, pcg_maxiter = maxiter, preconditioner = "jacobi",
  pca_elapsed_sec = elapsed, preparation_sec = pick("preparation_sec"),
  retained_n = pick("retained_n"), system_dimension = pick("system_dimension"),
  factorization_count = pick("factorization_count"), factor_mib = pick("factor_bytes") / 1024^2,
  factor_class = pick("factor_class", NA_character_),
  factor_backend = if (!is.null(diagnostics$factor_class) &&
    methods::extends(diagnostics$factor_class, "CHMfactor")) "CHOLMOD" else
    if (method == "pcg") "matrix-free R PCG" else "other/none",
  max_pcg_iterations = maximum(history$iterations), max_true_relative_residual = maximum(history$relative_residual),
  all_rhs_converged = if (is.null(diagnostics)) FALSE else all(history$converged),
  input_md5 = unname(tools::md5sum(dataset)), dependency_source_md5 = dependency_md5,
  pedigreeTools_version = as.character(packageVersion("pedigreeTools"))),
  file.path(out, "measurement.csv"), row.names = FALSE)
cat(method, if (is.null(failure)) "ok" else "FAILED", ":", elapsed, "s\n")
