# One unprofiled PCA in a fresh process. Preparation is included in PCA elapsed time.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "common.R"))
args <- commandArgs(TRUE)
stopifnot(length(args)==3L)
count <- as.integer(args[1]); stopifnot(count == cfg$g); method <- match.arg(args[2], cfg$methods); out <- args[3]
check_ready()
stopifnot(file.exists(file.path(study_home, "VALIDATED")))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
path <- file.path(data_dir, sprintf("data_g%d.rds", count))
expected <- read.csv(file.path(data_dir, "datasets.csv"))
stopifnot(unname(tools::md5sum(path)) == expected$md5[expected$genotyped==count])
data <- readRDS(path)
stopifnot(data$n==cfg$n,nrow(data$M)==count,ncol(data$M)==cfg$markers)
stopifnot(requireNamespace("randPedGenPCA",quietly=TRUE))
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
gc(); set.seed(cfg$pca_seed)
saveRDS(.Random.seed, file.path(out, "rng_before_pca.rds"))
failure <- NULL; fit <- NULL
elapsed <- system.time(tryCatch({
  fit <- randPedGenPCA::rhpca(data$ped, data$M, rho=cfg$rho, q=cfg$q, l=cfg$l,
    centredH=cfg$centredH, centred="0.5", epsilon=0.01,
    numVectorsTrace=cfg$trace_vectors, solver=method)
}, error=function(e) failure <<- e))[["elapsed"]]
d <- if (!is.null(fit)) attr(fit,"diagnostics")$solver else NULL
saveRDS(d, file.path(out,"solver_diagnostics.rds"))
pick <- function(name) if (is.null(d[[name]])) NA else d[[name]]
if (!is.null(fit)) {
  stopifnot(identical(rownames(fit$x), as.character(data$ped@label)), nrow(fit$x)==cfg$n, ncol(fit$x)==cfg$rho)
  saveRDS(fit, file.path(out,"fit.rds"), compress=FALSE)
}
cholmod <- !is.null(d) && methods::extends(d$factor_class,"CHMfactor")
write.csv(data.frame(scenario=cfg$scenario, markers=cfg$markers, n=cfg$n, n_genotyped=count, pedigree_percent=100*count/cfg$n,
  method=method, status=if (is.null(failure)) "ok" else "error",
  error=if (is.null(failure)) "" else conditionMessage(failure),
  pca_elapsed_sec=elapsed, preparation_sec=pick("preparation_sec"),
  retained_n=pick("retained_n"), system_dimension=pick("system_dimension"),
  factor_class=pick("factor_class"), factor_backend=if (cholmod) "CHOLMOD" else "other/none",
  factorization_count=pick("factorization_count"), factor_mib=pick("factor_bytes")/1024^2,
  solve_calls=pick("solve_calls"), score_rows=if (is.null(fit)) NA_integer_ else nrow(fit$x),
  pedigreeTools_version=as.character(packageVersion("pedigreeTools")),
  randPedGenPCA_version=as.character(packageVersion("randPedGenPCA")),
  hostname=Sys.info()[["nodename"]], job_id=Sys.getenv("JOB_ID"),
  array_task=Sys.getenv("SGE_TASK_ID")), file.path(out,"measurement.csv"), row.names=FALSE)
if (!is.null(failure)) stop(conditionMessage(failure))
if (!cholmod || d$factorization_count != 1L) stop("The measured run did not use one cached CHOLMOD factor.")
cat(method, "PCA completed:", elapsed, "seconds\n")
