# Fresh-process worker: preparation, Hutch++ and PCA measured separately.
a <- commandArgs(TRUE);stopifnot(length(a)==6L)
reference <- readRDS(a[1]); variant <- match.arg(a[2],c("existing","prepared"))
solver <- match.arg(a[3],c("cholesky","reduced")); seed <- as.integer(a[4])
center_H <- identical(a[5],"TRUE");out <- a[6]
if(file.exists(out)) stop("Worker output exists.")
dir.create(out,recursive=TRUE)
for(key in c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
 do.call(Sys.setenv,setNames(list("1"),key))
if(length(reference$library_paths)) .libPaths(c(reference$library_paths,.libPaths()))
for(pkg in c("pedigreeTools","randPedGenPCA")) loadNamespace(pkg)
stopifnot(identical(unname(tools::md5sum(reference$input)),reference$input_md5),
 identical(unname(tools::md5sum(reference$Li)),reference$Li_md5))
if(nrow(reference$library_manifest)) stopifnot(identical(
 unname(tools::md5sum(reference$library_manifest$file)),reference$library_manifest$md5))
source("validation/genomic_prepared/operator.R")
source("validation/genomic_prepared/full_operator.R")
data <- readRDS(reference$input);Li <- readRDS(reference$Li)
M <- data$M;rm(data);gc()
ns <- asNamespace("randPedGenPCA")
input <- get("inputHx",ns)(Li,M)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(seed);saveRDS(.Random.seed,file.path(out,"rng_before.rds"))
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
clock <- function(code) {t <- proc.time()[["elapsed"]];value <- force(code);list(value=value,sec=proc.time()[["elapsed"]]-t)}
prep <- clock(if(variant=="existing") get("makeHxOperator",ns)(input,center_H,"0.5",NULL,.01,TRUE,500L,solver=solver)
 else make_prepared_hx(input,center_H,solver,500L))
op <- prep$value
trace <- clock(get("hutchHxOracle",ns)(op,input$nind,50L,centredH=center_H,centred="0.5"))
fit <- clock(get("randHxSVD",ns)(Li=Li,M=M,centredH=center_H,centred="0.5",epsilon=.01,
 totVar=trace$value,rho=5L,q=4L,l=20L,oracle=op))
saveRDS(.Random.seed,file.path(out,"rng_after.rds"))
# Extra operator checks outside the timed algorithm, never included in speedups.
set.seed(991L);V <- matrix(rnorm(nrow(Li)*7),nrow(Li),7,dimnames=list(rownames(Li),NULL))
probe <- op(V)
stopifnot(nrow(fit$value$x)==nrow(Li),identical(rownames(fit$value$x),rownames(Li)),
 all(is.finite(fit$value$d)),all(is.finite(fit$value$x)))
saveRDS(list(fit=fit$value,trace=trace$value,Hx=probe),file.path(out,"result.rds"))
write.csv(data.frame(variant,solver,seed,centredH=center_H,n=nrow(Li),g=nrow(M),markers=ncol(M),
 preparation_sec=prep$sec,trace_sec=trace$sec,pca_sec=fit$sec,
 total_sec=prep$sec+trace$sec+fit$sec,cache_bytes=if(variant=="prepared") attr(op,"cache_bytes") else 0),
 file.path(out,"measurement.csv"),row.names=FALSE)
writeLines("Worker completed; paired numerical checks still required.",file.path(out,"COMPLETE"))
