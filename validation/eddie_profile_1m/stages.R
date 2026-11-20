# Diagnostic only: existing numerical functions with durable stage logs and Rprof.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
root <- normalizePath(args[1]); n <- as.integer(args[2])
method <- match.arg(args[3],c("cholesky","reduced")); out <- args[4]
if (dir.exists(out)) stop("Diagnostic output exists; preserve it.")
dir.create(out,recursive=TRUE)
home <- file.path(root,if (identical(Sys.getenv("PCA_SMOKE_TEST"),"1")) "smoke" else "study")
manifest <- read.csv(file.path(root,"source_manifest.csv"))
stopifnot(identical(unname(tools::md5sum(file.path(root,manifest$file))),manifest$md5))
ref <- readRDS(file.path(home,"data/reference.rds"))
lib <- file.path(ref$base_root,"R-library",paste(R.version$major,strsplit(R.version$minor,"[.]")[[1]][1],sep="."))
shared <- file.path(dirname(ref$base_root),"R-library",basename(lib))
.libPaths(c(lib,shared,.libPaths()))
writeLines(.libPaths(),file.path(out,"library_paths.txt"))
installed <- read.csv(file.path(home,"data/installed_library_files.csv"))
stopifnot(identical(unname(tools::md5sum(installed$file)),installed$md5))
for (p in c("pedigreeTools","randPedGenPCA")) {
  tryCatch(loadNamespace(p),error=function(e) stop("Cannot load ",p,": ",conditionMessage(e),
    "; inspect library_paths.txt"))
  stopifnot(startsWith(normalizePath(find.package(p)),paste0(normalizePath(lib),"/")))
}
for (key in c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
  do.call(Sys.setenv,setNames(list("1"),key))
RNGkind("Mersenne-Twister","Inversion","Rejection")
saveRDS(list(n=n,genotyped=ref$g,markers=ref$markers,method=method,seed=123L,rho=5L,q=4L,l=20L,
 trace_vectors=50L,profile_interval_sec=0.05,profiled=TRUE,job_id=Sys.getenv("JOB_ID"),
 host=Sys.info()[["nodename"]]),file.path(out,"profile_protocol.rds"))
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
stage <- function(name,code) {
  message <- paste(format(Sys.time(),tz="UTC"),"START",name)
  cat(message,"\n");flush.console()
  cat(message,"\n",file=file.path(out,"progress.log"),append=TRUE)
  Rprof(file.path(out,paste0(name,".Rprof")),interval=0.05)
  started <- proc.time()[["elapsed"]]
  result <- tryCatch(force(code),error=function(e) {
    Rprof(NULL)
    cat("ERROR",name,conditionMessage(e),"\n",file=file.path(out,"progress.log"),append=TRUE)
    stop(e)
  })
  Rprof(NULL)
  elapsed <- proc.time()[["elapsed"]]-started
  cat(paste(format(Sys.time(),tz="UTC"),"END",name,elapsed,"seconds"),"\n",
      file=file.path(out,"progress.log"),append=TRUE)
  cat("END",name,elapsed,"seconds\n");flush.console()
  write.table(data.frame(stage=name,elapsed_sec=elapsed),file.path(out,"timings.csv"),
    sep=",",row.names=FALSE,col.names=!file.exists(file.path(out,"timings.csv")),append=file.exists(file.path(out,"timings.csv")))
  result
}
index <- read.csv(file.path(home,"data/pedigrees.csv")); row <- index[index$n==n,]
stopifnot(nrow(row)==1L)
data <- stage("01_load_input",{
  stopifnot(unname(tools::md5sum(ref$data_file))==ref$data_md5,
    unname(tools::md5sum(file.path(home,row$file)))==row$md5)
  x <- readRDS(ref$data_file);x$ped <- readRDS(file.path(home,row$file));x$n <- n;x
})
gc();set.seed(123L)
ns <- asNamespace("randPedGenPCA")
Li <- stage("02_getLInv",pedigreeTools::getLInv(data$ped))
input <- get("inputHx",ns)(Li,data$M)
op <- stage("03_prepare_Masuda",get("makeHxOperator",ns)(input,FALSE,"0.5",NULL,0.01,TRUE,1000L,solver=method))
trace <- stage("04_Hutch_plus_plus",get("hutchHxOracle",ns)(op,input$nind,50L,centredH=FALSE,centred="0.5"))
fit <- stage("05_randomized_PCA",get("randHxSVD",ns)(Li=Li,M=data$M,centredH=FALSE,
  centred="0.5",epsilon=0.01,totVar=trace,rho=5L,q=4L,l=20L,oracle=op))
saveRDS(list(n=n,method=method,d=fit$d,trace=trace,solver=pedigreeTools::masudaDiagnostics(attr(op,"masuda"))),
  file.path(out,"diagnostic_result.rds"))
writeLines("Diagnostic finished; profiled timings are not benchmark measurements.",file.path(out,"DIAGNOSTIC_COMPLETE"))
