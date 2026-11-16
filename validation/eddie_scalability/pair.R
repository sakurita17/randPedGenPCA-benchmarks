# One matched pair per array task; both methods run on the same allocated node.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "common.R"))
args <- commandArgs(TRUE)
phase <- match.arg(args[1], c("pilot","full"))
task <- as.integer(args[2]); attempt <- if (length(args)>=3L) args[3] else "attempt1"
grid <- task_grid(phase)
stopifnot(length(task)==1L, !is.na(task), task>=1L, task<=nrow(grid))
check_ready()
stopifnot(file.exists(file.path(study_home, "VALIDATED")))
if (phase=="full" && !file.exists(file.path(study_home,"PILOT_READY")))
  stop("Summarise and pass the pilot pair before submitting the full study.")
out <- task_path(phase,task,attempt)
if (dir.exists(out)) stop("Task output exists. Preserve it; use a different attempt label for a retry: ",out)
dir.create(out, recursive=TRUE)
count <- grid$count[task]; rep <- grid$replicate[task]
saveRDS(list(config=cfg, phase=phase,task=task,replicate=rep,
  hostname=Sys.info()[["nodename"]],started=Sys.time()),file.path(out,"protocol.rds"))
mac <- identical(Sys.info()[["sysname"]],"Darwin")
methods <- if (rep %% 2L) cfg$methods else rev(cfg$methods)
rows <- list()
for (method in methods) {
  dest <- file.path(out,method)
  command <- c(if (mac) "-l" else "-v",shQuote(file.path(R.home("bin"),"Rscript")),"--vanilla",
    shQuote(file.path(study_root,"validation/eddie_scalability/fit.R")),count,method,shQuote(dest))
  elapsed <- system.time(log <- suppressWarnings(system2("/usr/bin/time",command,
    stdout=TRUE,stderr=TRUE)))[["elapsed"]]
  writeLines(log,file.path(out,paste0(method,".log")))
  if (!is.null(attr(log,"status"))) stop("Measured process failed; inspect ",method,".log")
  rss <- grep("maximum resident set size",log,value=TRUE,ignore.case=TRUE)
  if (length(rss)!=1L) stop("Missing peak RSS measurement.")
  rss <- if (mac) as.numeric(sub("^\\s*([0-9]+).*$","\\1",rss))/1024^2 else
    as.numeric(sub("^.*:\\s*([0-9]+).*$","\\1",rss))/1024
  row <- read.csv(file.path(dest,"measurement.csv"))
  stopifnot(row$status=="ok",is.finite(rss))
  row$replicate <- rep; row$process_wall_sec <- elapsed; row$peak_process_rss_mib <- rss
  rows[[length(rows)+1L]] <- row
  write.csv(do.call(rbind,rows),file.path(out,"measurements.csv"),row.names=FALSE)
  cat(count,"genotyped;",method,":",row$pca_elapsed_sec,"s; peak RSS",round(rss,1),"MiB\n")
}
stopifnot(identical(readRDS(file.path(out,"cholesky/rng_before_pca.rds")),
  readRDS(file.path(out,"reduced/rng_before_pca.rds"))))
a <- readRDS(file.path(out,"cholesky/fit.rds")); b <- readRDS(file.path(out,"reduced/fit.rds"))
stopifnot(identical(rownames(a$x),rownames(b$x)),nrow(a$x)==cfg$n,nrow(b$x)==cfg$n)
rotation <- svd(crossprod(b$u,a$u)); rotation <- rotation$u %*% t(rotation$v)
relative_scalar <- function(x,y) max(abs(x-y)/pmax(abs(x),.Machine$double.eps))
accuracy <- data.frame(eigenvalue_relative_error=relative_scalar(a$d,b$d),
  aligned_score_relative_error=norm(b$x %*% rotation-a$x,"F")/norm(a$x,"F"),
  max_principal_angle_rad=acos(min(1, max(0, min(svd(crossprod(a$u,b$u), nu=0, nv=0)$d)))),
  trace_relative_error=relative_scalar(attr(a,"diagnostics")$trace_estimate,attr(b,"diagnostics")$trace_estimate),
  variance_proportion_relative_error=relative_scalar(a$varProps,b$varProps))
values <- unlist(accuracy,use.names=FALSE)
accuracy$pass <- all(is.finite(values)) && all(values<=cfg$pca_tolerance)
write.csv(accuracy,file.path(out,"pca_accuracy.csv"),row.names=FALSE)
if (!accuracy$pass) stop("PCA comparison failed the predeclared tolerance.")
rm(a,b);gc()
# Direct operator checks are separate from the PCA timings and run once per
# genotype count (pilot and first full repetition). No dense A or H is formed.
if (phase=="pilot" || rep==1L) {
  data <- readRDS(file.path(data_dir,sprintf("data_g%d.rds",count)))
  Li <- pedigreeTools::getLInv(data$ped)
  ns <- asNamespace("randPedGenPCA")
  input <- get("inputHx",ns)(Li,data$M)
  set.seed(99123L)
  Xg <- matrix(rnorm(count*3L),count,3L,dimnames=list(rownames(data$M),paste0("v",1:3)))
  X <- matrix(rnorm(cfg$n*3L),cfg$n,3L,dimnames=list(rownames(Li),paste0("v",1:3)))
  apply_probe <- function(method) {
    op <- get("makeHxOperator",ns)(input,FALSE,"0.5",NULL,0.01,TRUE,1000L,solver=method)
    cache <- attr(op,"masuda")
    kept <- rownames(cache$work_Li);dropped <- setdiff(rownames(Li),kept)
    stopifnot(all(rownames(data$M) %in% kept),Matrix::nnzero(Li[kept,dropped,drop=FALSE])==0)
    list(Y=pedigreeTools:::implicitMasuda(Xg,Li,rownames(data$M),masuda=cache),HX=op(X))
  }
  ref <- apply_probe("cholesky");gc()
  reduced <- apply_probe("reduced");gc()
  check <- rbind(cbind(operator="A_gg_inverse_X",relative_error(ref$Y,reduced$Y)),
    cbind(operator="H_X",relative_error(ref$HX,reduced$HX)))
  write.csv(check,file.path(out,"operator_accuracy.csv"),row.names=FALSE)
  saveRDS(list(Xg=Xg,X=X,reference=ref,reduced=reduced),file.path(out,"operator_probes.rds"))
  if (!all(check$pass)) stop("Direct operator comparison failed the predeclared tolerance.")
}
check_sources()
writeLines("Matched measurements and accuracy checks passed.",file.path(out,"COMPLETE"))
cat("COMPLETE:",out,"\n")
