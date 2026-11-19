# Reduced-only unprofiled measurements using the unchanged original fit worker.
a <- commandArgs(TRUE); stopifnot(length(a)==4L)
mode <- match.arg(a[1],c("fit","summary")); original <- normalizePath(a[2]); n <- as.integer(a[3]); r <- as.integer(a[4])
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
root <- normalizePath(file.path(dirname(script),"../.."))
own <- read.csv(file.path(root,"source_manifest.csv"))
stopifnot(identical(unname(tools::md5sum(file.path(root,own$file))),own$md5))
small <- identical(Sys.getenv("PCA_SMOKE_TEST"),"1")
sizes <- if (small) c(600L,1000L) else c(250000L,500000L,750000L,1000000L)
stopifnot(n %in% sizes)
source_manifest <- read.csv(file.path(root,"original_manifest.csv"))
stopifnot(identical(unname(tools::md5sum(file.path(original,source_manifest$file))),source_manifest$md5))
ref <- readRDS(file.path(original,if(small) "smoke/data/reference.rds" else "study/data/reference.rds"))
.libPaths(c(file.path(ref$base_root,"R-library",paste(R.version$major,strsplit(R.version$minor,"[.]")[[1]][1],sep=".")),
  file.path(dirname(ref$base_root),"R-library",paste(R.version$major,strsplit(R.version$minor,"[.]")[[1]][1],sep=".")),.libPaths()))
home <- file.path(root,if(small) "smoke" else "study")
case <- function(x) file.path(home,paste0("n",x,"_g",ref$g,"_m",ref$markers))
folder <- case(n)
Sys.setenv(PCA_CASE_N=n)
if (mode=="fit") {
  stopifnot(r %in% 1:5)
  i <- match(n,sizes)
  if(i>1L) stopifnot(file.exists(file.path(case(sizes[i-1]),"SUMMARY_PASSED")))
  out <- file.path(folder,paste0("rep",r))
  if(dir.exists(out)) stop("Output exists; preserve it and inspect before retry.")
  dir.create(out,recursive=TRUE)
  planned <- (64*as.double(ref$g)*ref$markers+64*as.double(n)*20+512*as.double(n))/1024^3
  available <- Inf
  if(file.exists("/proc/meminfo")) {
    info <- readLines("/proc/meminfo");writeLines(info,file.path(out,"node_meminfo.txt"))
    line <- grep("^MemAvailable:",info,value=TRUE)
    if(length(line)==1L) available <- as.numeric(sub("^MemAvailable:\\s*([0-9]+).*$","\\1",line))/1024^2
  }
  write.csv(data.frame(planning_gib=planned,budget_gib=56,available_node_gib=available),
    file.path(out,"memory_plan.csv"),row.names=FALSE)
  if(planned>56 || planned>available) {
    writeLines("NOT_RUN_RESOURCE_LIMIT: planning allowance exceeds budget or node availability.",file.path(out,"NOT_RUN_RESOURCE_LIMIT"))
    stop("Memory planning gate failed. This is not a measured result.")
  }
  saveRDS(list(original=original,n=n,genotyped=ref$g,markers=ref$markers,method="reduced",replicate=r,
    seed=123L,rho=5L,q=4L,l=20L,trace_vectors=50L,started=Sys.time(),
    job_id=Sys.getenv("JOB_ID"),task=Sys.getenv("SGE_TASK_ID")),file.path(out,"protocol.rds"))
  mac <- identical(Sys.info()[["sysname"]],"Darwin")
  command <- c(if(mac) "-l" else "-v",shQuote(file.path(R.home("bin"),"Rscript")),"--vanilla",
    shQuote(file.path(original,"validation/eddie_pedigree/fit.R")),ref$g,"reduced",shQuote(file.path(out,"reduced")))
  log <- suppressWarnings(system2("/usr/bin/time",command,stdout=TRUE,stderr=TRUE))
  writeLines(log,file.path(out,"process.log"))
  if(!is.null(attr(log,"status"))) stop("PCA process failed; see process.log.")
  rss <- grep("maximum resident set size",log,value=TRUE,ignore.case=TRUE)
  stopifnot(length(rss)==1L)
  rss <- if(mac) as.numeric(sub("^\\s*([0-9]+).*$","\\1",rss))/1024^2 else as.numeric(sub("^.*:\\s*([0-9]+).*$","\\1",rss))/1024
  row <- read.csv(file.path(out,"reduced/measurement.csv"))
  fit <- readRDS(file.path(out,"reduced/fit.rds"))
  orth <- norm(crossprod(fit$u)-diag(ncol(fit$u)),"F")
  score_error <- norm(fit$x-sweep(fit$u,2,fit$d,`*`),"F")/norm(fit$x,"F")
  stopifnot(row$status=="ok",row$method=="reduced",row$score_rows==n,row$factor_backend=="CHOLMOD",
    row$factorization_count==1L,is.finite(rss),all(is.finite(fit$d)),all(fit$d>=0),
    orth<1e-8,score_error<1e-10,all(is.finite(fit$varProps)))
  write.csv(data.frame(orthogonality_error=orth,score_scaling_error=score_error,pass=TRUE),
    file.path(out,"checks.csv"),row.names=FALSE)
  row$replicate <- r;row$peak_process_rss_mib <- rss
  write.csv(row,file.path(out,"measurement.csv"),row.names=FALSE)
  writeLines("Reduced-only process and output checks passed; not a full-method comparison.",file.path(out,"COMPLETE"))
  cat(n,"reduced PCA",row$pca_elapsed_sec,"seconds; RSS",rss,"MiB\n")
} else {
  rows <- lapply(1:5,function(i) {
    p <- file.path(folder,paste0("rep",i));stopifnot(file.exists(file.path(p,"COMPLETE")),
      isTRUE(read.csv(file.path(p,"checks.csv"))$pass));read.csv(file.path(p,"measurement.csv"))
  })
  x <- do.call(rbind,rows)
  # Same-seed repeat agreement is a reproducibility check, not exact eigenvalue validation.
  baseline <- readRDS(file.path(folder,"rep1/reduced/fit.rds"))
  agreement <- lapply(1:5,function(i) {
    b <- readRDS(file.path(folder,paste0("rep",i),"reduced/fit.rds"))
    rot <- svd(crossprod(b$u,baseline$u));rot <- rot$u %*% t(rot$v)
    err <- max(abs(b$d-baseline$d)/pmax(abs(baseline$d),.Machine$double.eps))
    scores <- norm(b$x %*% rot-baseline$x,"F")/norm(baseline$x,"F")
    stopifnot(is.finite(err),is.finite(scores),err<=1e-6,scores<=1e-6)
    data.frame(replicate=i,eigenvalue_relative_error=err,aligned_score_relative_error=scores,pass=TRUE)
  })
  write.csv(do.call(rbind,agreement),file.path(folder,"repeat_agreement.csv"),row.names=FALSE)
  summary <- data.frame(n=n,genotyped=ref$g,markers=ref$markers,method="reduced",runs=5,
    median_pca_sec=median(x$pca_elapsed_sec),pca_iqr_sec=IQR(x$pca_elapsed_sec),
    median_preparation_sec=median(x$preparation_sec),median_peak_rss_mib=median(x$peak_process_rss_mib),
    retained_n=x$retained_n[1],internal_dimension=x$system_dimension[1])
  write.csv(x,file.path(folder,"measurements.csv"),row.names=FALSE)
  write.csv(summary,file.path(folder,"summary.csv"),row.names=FALSE)
  writeLines("Five reduced-only repetitions passed.",file.path(folder,"SUMMARY_PASSED"))
  print(summary,row.names=FALSE)
}
