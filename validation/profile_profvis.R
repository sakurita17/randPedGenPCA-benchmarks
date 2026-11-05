# Rscript validation/profile_profvis.R DATASET PACKAGE_ROOT OUTPUT [CENTER Q L TRACE SEED SOLVER TOL MAXITER]
# Profiles one PCA in R and exports the unmodified native profvis HTML widget.
options(keep.source = TRUE)
driver <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
source(file.path(dirname(driver), "profvis_utils.R"), keep.source = TRUE)
args <- commandArgs(TRUE)
if (length(args) < 3L) stop("Specify DATASET PACKAGE_ROOT OUTPUT [CENTER Q L TRACE SEED]")
for (p in c("profvis", "htmlwidgets", "rmarkdown", "pedigreeTools")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing package: ", p, ". Install it before profiling.")
}
if (packageVersion("profvis") < "0.4.0") stop("Use profvis >= 0.4.0.")
refs <- profvis_source_status()
if (!all(refs$source_available)) {
  stop("pedigreeTools has no source references for: ",
       paste(refs$function_name[!refs$source_available], collapse = ", "),
       ". In the Mac terminal, run: R CMD INSTALL --with-keep.source ../pedigreeTools . Then start a fresh R session.")
}
if (!profvis_find_pandoc()) stop("Pandoc was not found. Open RStudio or set RSTUDIO_PANDOC before profiling.")
dataset <- normalizePath(args[1], mustWork = TRUE)
package_root <- normalizePath(args[2], mustWork = TRUE)
output <- args[3]
center <- if (length(args) >= 4L) as.logical(args[4]) else FALSE
q <- if (length(args) >= 5L) as.integer(args[5]) else 4L
l <- if (length(args) >= 6L) as.integer(args[6]) else 20L
trace_vectors <- if (length(args) >= 7L) as.integer(args[7]) else 50L
seed <- if (length(args) >= 8L) as.integer(args[8]) else 123L
solver <- if (length(args) >= 9L) match.arg(args[9], c("cholesky", "pcg", "reduced")) else "cholesky"
solver_tol <- if (length(args) >= 10L) as.numeric(args[10]) else 1e-10
solver_maxiter <- if (length(args) >= 11L) as.integer(args[11]) else 1000L
stopifnot(!is.na(center), q >= 0L, l >= 5L,
          trace_vectors == 0L || trace_vectors >= 2L, seed > 0L)
if (file.exists(output)) stop("Output folder must be new: ", output)
data <- readRDS(dataset)
stopifnot(!is.null(data$ped), is.matrix(data$M), data$n > 0L)
files <- file.path(package_root, "R", c("utils.R", "rhpca.R", "hutchH.R"))
stopifnot(all(file.exists(files)))
dir.create(file.path(output, "source"), recursive = TRUE)
output <- normalizePath(output, mustWork = TRUE)
stopifnot(all(file.copy(files, file.path(output, "source"))))
files <- file.path(output, "source", basename(files))
pkg <- new.env(parent = asNamespace("pedigreeTools"))
for (file in files) sys.source(file, envir = pkg, keep.source = TRUE)
write.csv(data.frame(file = files, md5 = unname(tools::md5sum(files))),
          file.path(output, "sources_md5.csv"), row.names = FALSE)
write.csv(data.frame(file = dataset, md5 = unname(tools::md5sum(dataset))),
          file.path(output, "input_md5.csv"), row.names = FALSE)
git_version <- function(path) {
  if (!nzchar(Sys.which("git"))) return(NA_character_)
  result <- suppressWarnings(system2("git", c("-C", shQuote(path), "rev-parse", "HEAD"),
                                     stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(result, "status")) || !length(result)) return(NA_character_)
  result[1]
}
write.csv(data.frame(component = c("benchmarks", "randPedGenPCA"),
  commit = c(git_version(dirname(dirname(driver))), git_version(package_root)),
  note = "Commit identifies history; source snapshots/hashes also capture uncommitted scientific code."),
  file.path(output, "code_versions.csv"), row.names = FALSE)
write.csv(refs, file.path(output, "dependency_source_status.csv"), row.names = FALSE)
writeLines(unlist(lapply(refs$function_name, function(n) {
  c(paste0("# ", n), deparse(get(n, envir = asNamespace("pedigreeTools"))), "")
})), file.path(output, "pedigreeTools_functions.R"))
# Save the actual dependency source files too; HTML embeds their source text.
dep_files <- unique(unlist(lapply(refs$function_name, function(n)
  getSrcFilename(get(n, envir = asNamespace("pedigreeTools")), full.names = TRUE))))
dep_files <- dep_files[file.exists(dep_files)]
dir.create(file.path(output, "source", "pedigreeTools"))
if (length(dep_files)) {
  stopifnot(all(file.copy(dep_files, file.path(output, "source", "pedigreeTools"))))
  write.csv(data.frame(file = dep_files, md5 = unname(tools::md5sum(dep_files))),
            file.path(output, "dependency_sources_md5.csv"), row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(output, "session_info.txt"))
saveRDS(list(profiler = "profvis", profiler_version = as.character(packageVersion("profvis")),
  dataset = dataset, package_root = package_root, seed = seed, rng_kind = RNGkind(),
  solver = solver, solver_tol = solver_tol, solver_maxiter = solver_maxiter,
  interval = 0.02, timing = "elapsed", simplify = FALSE, rerun = FALSE,
  threads = Sys.getenv(c("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"))),
  file.path(output, "settings.rds"))

state <- new.env(parent = emptyenv())
state$completed <- FALSE; state$fit <- NULL; state$error <- ""; state$warnings <- character()
run_pca <- function() {
  withCallingHandlers({
    state$fit <- pkg$rhpca.pedigree(data$ped, data$M, rho = 5L, q = q, l = l,
      centredH = center, centred = "0.5", epsilon = 0.01,
      numVectorsTrace = if (trace_vectors == 0L) NULL else trace_vectors,
      solver = solver, solver_tol = solver_tol, solver_maxiter = solver_maxiter)
    state$completed <- TRUE
  }, warning = function(w) {
    state$warnings <- c(state$warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, error = function(e) state$error <- conditionMessage(e))
  invisible(NULL)
}
cat("profvis:", data$n, "pedigree individuals;", nrow(data$M), "genotyped\n")
gc()
set.seed(seed)
timing <- system.time(profile <- profvis::profvis(run_pca(), interval = 0.02,
  prof_output = file.path(output, "profile.Rprof"), timing = "elapsed",
  simplify = FALSE, rerun = FALSE, torture = 0))
write.csv(data.frame(n = data$n, n_genotyped = nrow(data$M), markers = ncol(data$M),
  centredH = center, q = q, l = l, rho = 5L, trace_vectors = trace_vectors, seed = seed,
  profiler = "profvis", solver = solver, solver_tol = solver_tol,
  solver_maxiter = solver_maxiter, profiled_elapsed_sec = unname(timing["elapsed"]),
  status = if (state$completed) "ok" else "error",
  warnings = paste(state$warnings, collapse = "; "), error = state$error),
  file.path(output, "timing.csv"), row.names = FALSE)
saveRDS(profile, file.path(output, "profvis.rds"))
if (state$completed) saveRDS(state$fit, file.path(output, "fit.rds"), compress = FALSE)
# Keep the underlying measurements for rebuilding reports without rerunning PCA.
summary <- summaryRprof(file.path(output, "profile.Rprof"), lines = "hide")
write.csv(summary$by.total, file.path(output, "functions_by_total.csv"))
write.csv(summary$by.self, file.path(output, "functions_by_self.csv"))
writeLines(capture.output(print(summary)), file.path(output, "summary.txt"))
save_profvis_report(profile, file.path(output, "profile.html"))
if (!state$completed) stop("PCA did not finish: ", state$error)
cat("Finished. Open the native profvis report:", file.path(output, "profile.html"), "\n")
