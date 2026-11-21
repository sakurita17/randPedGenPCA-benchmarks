# Local end-to-end checks or a matched Eddie A1 comparison. No simulation on Eddie.
a <- commandArgs(TRUE);stopifnot(length(a)>=2L)
mode <- match.arg(a[1],c("local","medium","eddie"));out <- a[2]
if(file.exists(out)) stop("Output exists; preserve the prior attempt.")
dir.create(out,recursive=TRUE);out <- normalizePath(out)
for(key in c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
 do.call(Sys.setenv,setNames(list("1"),key))
libpaths <- character();manifest <- data.frame(file=character(),md5=character())
if(mode=="eddie") {
 stopifnot(length(a)==3L);base <- normalizePath(a[3])
 expected <- read.csv("original_manifest.csv")
 stopifnot(identical(unname(tools::md5sum(file.path(base,expected$file))),expected$md5),
 file.exists(file.path(base,"study/data/READY")))
 lib <- file.path(base,"R-library/4.4");shared <- file.path(dirname(base),"R-library/4.4")
 libpaths <- c(lib,shared);.libPaths(c(libpaths,.libPaths()))
 old_manifest <- read.csv(file.path(dirname(base),"02_A_pedigree_g10k_m50k_20261117/study/data/installed_library_files.csv"))
 stopifnot(identical(unname(tools::md5sum(old_manifest$file)),old_manifest$md5))
 for(pkg in c("pedigreeTools","randPedGenPCA")) {
  loadNamespace(pkg)
  stopifnot(startsWith(normalizePath(find.package(pkg)),paste0(lib,"/")))
 }
 paths <- unlist(lapply(c("pedigreeTools","randPedGenPCA"),function(pkg)
  list.files(find.package(pkg),recursive=TRUE,full.names=TRUE)))
 manifest <- data.frame(file=paths,md5=unname(tools::md5sum(paths)))
 datasets <- read.csv(file.path(base,"study/data/datasets.csv"))
 stopifnot(nrow(datasets)==1L)
 input <- normalizePath(file.path(base,"study/data",datasets$file))
 stopifnot(identical(unname(tools::md5sum(input)),datasets$md5))
} else {
 # Small synthetic validation only; fixed input, no relation to large timing estimates.
 set.seed(100123);n <- if(mode=="medium") 2000L else 200L;sire <- dam <- rep(NA_integer_,n)
 for(i in 21:n) {sire[i] <- sample.int(i-1L,1L);dam[i] <- sample.int(i-1L,1L)}
 ped <- pedigreeTools::pedigree(sire=sire,dam=dam,label=as.character(seq_len(n)))
 markers <- if(mode=="medium") 4000L else 251L
 ids <- as.character(seq(2,n,by=2));M <- matrix(sample(0:2,length(ids)*markers,TRUE),length(ids),markers,
 dimnames=list(ids,NULL));M[1,1] <- NA_integer_
 input <- file.path(out,"input.rds");saveRDS(list(ped=ped,M=M),input)
}
sources <- list.files("validation/genomic_prepared", pattern="[.](R|sh|md)$",full.names=TRUE)
dir.create(file.path(out,"source"));file.copy(sources,file.path(out,"source"))
write.csv(data.frame(file=sources,md5=unname(tools::md5sum(sources))),file.path(out,"sources.csv"),row.names=FALSE)
if(!nrow(manifest)) {
 paths <- unlist(lapply(c("pedigreeTools","randPedGenPCA"),function(pkg)
  list.files(find.package(pkg),recursive=TRUE,full.names=TRUE)))
 manifest <- data.frame(file=paths,md5=unname(tools::md5sum(paths)))
}
write.csv(manifest,file.path(out,"installed_library_files.csv"),row.names=FALSE)
data <- readRDS(input)
if(mode=="eddie") stopifnot(nrow(data$M)==10000L,ncol(data$M)==50000L,length(data$ped@label)==20000L)
t <- proc.time()[["elapsed"]];Li <- pedigreeTools::getLInv(data$ped)
li_sec <- proc.time()[["elapsed"]]-t
lipath <- file.path(out,"Li.rds");saveRDS(Li,lipath)
reference <- list(input=input,input_md5=unname(tools::md5sum(input)),Li=lipath,
 Li_md5=unname(tools::md5sum(lipath)),Li_construction_sec=li_sec,
 library_paths=libpaths,library_manifest=manifest,mode=mode)
saveRDS(reference,file.path(out,"reference.rds"))
write.csv(data.frame(Li_construction_sec=li_sec,n=nrow(Li)),file.path(out,"shared_setup.csv"),row.names=FALSE)
rm(data,Li);gc()
# Local: three seeds and both H settings for correctness. Eddie: three matched
# repetitions at seed123, uncentered H, same specification as the saved A1 study.
grid <- expand.grid(solver=c("cholesky","reduced"),rep=1:3,
 centered=if(mode=="local") c(FALSE,TRUE) else FALSE,stringsAsFactors=FALSE)
records <- list();checks <- list()
rel <- function(x,y) sqrt(sum((x-y)^2))/max(sqrt(sum(x^2)),.Machine$double.eps)
for(i in seq_len(nrow(grid))) {
 cell <- grid[i,];seed <- if(mode=="local") c(123L,456L,789L)[cell$rep] else 123L
 set.seed(2000+i);order <- sample(c("existing","prepared"))
 stem <- sprintf("%s_rep%d_c%s",cell$solver,cell$rep,cell$centered)
 for(variant in order) {
  folder <- file.path(out,paste0(stem,"_",variant));log <- paste0(folder,".time.txt")
  args <- c(if(Sys.info()[["sysname"]]=="Darwin") "-l" else "-v",
   shQuote(file.path(R.home("bin"),"Rscript")),"--vanilla","validation/genomic_prepared/worker.R",
   shQuote(file.path(out,"reference.rds")),variant,cell$solver,seed,cell$centered,shQuote(folder))
  status <- system2("/usr/bin/time",args,stdout=paste0(folder,".log"),stderr=log)
  if(status!=0L) stop("Worker failed: ",folder,"; inspect .log and .time.txt. Status ",status)
  m <- read.csv(file.path(folder,"measurement.csv"))
  line <- grep("maximum resident set size|Maximum resident set size",readLines(log),value=TRUE)
  stopifnot(length(line)==1L)
  bytes <- if(Sys.info()[["sysname"]]=="Darwin") as.numeric(sub("^ *([0-9]+).*$","\\1",line)) else
    as.numeric(sub("^.*: *","",line))*1024
  m$rep <- cell$rep;m$peak_rss_mib <- bytes/1024^2
  records[[length(records)+1L]] <- m
  write.csv(do.call(rbind,records),file.path(out,"measurements.csv"),row.names=FALSE)
  cat(stem,variant,"total",m$total_sec,"s; peak RSS",m$peak_rss_mib,"MiB\n");flush.console()
 }
 original <- readRDS(file.path(out,paste0(stem,"_existing"),"result.rds"))
 candidate <- readRDS(file.path(out,paste0(stem,"_prepared"),"result.rds"))
 # Sign ambiguity is removed per component. Subspace distance is sign-invariant
 # and computed without constructing an n-by-n projector.
 signs <- sign(colSums(original$fit$u*candidate$fit$u));signs[signs==0] <- 1
 aligned <- sweep(candidate$fit$x,2,signs,"*")
 # Stable sin(theta) residual avoids cancellation in 2r-2||U'V||^2.
 U <- original$fit$u;W <- candidate$fit$u
 subspace <- sqrt(sum((W-U%*%crossprod(U,W))^2))/sqrt(ncol(U))
 ck <- data.frame(solver=cell$solver,rep=cell$rep,seed,centredH=cell$centered,
 Hx_error=rel(original$Hx,candidate$Hx),trace_error=rel(original$trace,candidate$trace),
 eigenvalue_error=rel(original$fit$d,candidate$fit$d),score_error=rel(original$fit$x,aligned),
 variance_error=rel(original$fit$varProps,candidate$fit$varProps),subspace_error=subspace,
 row_ids_equal=identical(rownames(original$fit$x),rownames(candidate$fit$x)),
 rng_equal=identical(readRDS(file.path(out,paste0(stem,"_existing"),"rng_after.rds")),
 readRDS(file.path(out,paste0(stem,"_prepared"),"rng_after.rds"))))
 checks[[length(checks)+1L]] <- ck
 write.csv(do.call(rbind,checks),file.path(out,"checks.csv"),row.names=FALSE)
 errors <- unlist(ck[c("Hx_error","trace_error","eigenvalue_error","score_error","variance_error","subspace_error")])
 stopifnot(all(is.finite(errors)),ck$Hx_error<1e-10,all(errors<1e-6),ck$row_ids_equal,ck$rng_equal)
}
measured <- do.call(rbind,records)
summary <- aggregate(measured[c("preparation_sec","trace_sec","pca_sec","total_sec","peak_rss_mib")],
 measured[c("variant","solver","centredH")],median)
write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
writeLines("All paired workers and numerical checks passed.",file.path(out,"PASSED"))
print(summary,row.names=FALSE)
