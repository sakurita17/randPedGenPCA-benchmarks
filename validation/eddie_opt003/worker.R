# One fresh process per variant/solver/repetition. No namespace patching.
a <- commandArgs(TRUE);stopifnot(length(a)==5L)
ref <- readRDS(a[1]);variant <- match.arg(a[2],c("reference","blocked","prepared"))
solver <- match.arg(a[3],c("cholesky","reduced"));seed <- as.integer(a[4]);out <- a[5]
if(file.exists(out)) stop("Worker output already exists.")
dir.create(out,recursive=TRUE)
key <- if(variant=="reference") "reference" else "updated"
lib <- ref$libraries[[key]]
.libPaths(c(lib,ref$dependency_libraries,.libPaths()))
for(pkg in c("pedigreeTools","randPedGenPCA")) {
 loadNamespace(pkg)
 expected <- if(key=="reference") c(pedigreeTools="0.2.0.9003",randPedGenPCA="0.0.0.9003") else
  c(pedigreeTools="0.2.0.9004",randPedGenPCA="0.0.0.9004")
 stopifnot(as.character(packageVersion(pkg))==expected[[pkg]],
 startsWith(normalizePath(find.package(pkg)),paste0(normalizePath(lib),"/")))
}
check <- function(files,md5) stopifnot(identical(unname(tools::md5sum(files)),md5))
manifest <- ref$library_manifests[[key]];check(manifest$file,manifest$md5)
check(c(ref$input,ref$Li),c(ref$input_md5,ref$Li_md5))
clock <- function(code) {t<-proc.time()[["elapsed"]];value<-force(code);list(value=value,sec=proc.time()[["elapsed"]]-t)}
load <- clock({data<-readRDS(ref$input);Li<-readRDS(ref$Li);M<-data$M;rm(data)})
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
gc();RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(seed)
saveRDS(.Random.seed,file.path(out,"rng_before.rds"))
ns <- asNamespace("randPedGenPCA")
genotypes <- clock(if(variant=="prepared") pedigreeTools::prepareGx(M,centred="0.5",blockSize=500L) else M)
Z <- genotypes$value
setup <- clock({
 input <- get("inputHx",ns)(Li,Z)
 get("makeHxOperator",ns)(input,FALSE,"0.5",NULL,.01,TRUE,500L,solver=solver)
})
op <- setup$value
trace <- clock(get("hutchHxOracle",ns)(op,input$nind,50L,centredH=FALSE,centred="0.5"))
fit <- clock(get("randHxSVD",ns)(Li=Li,M=Z,centredH=FALSE,centred="0.5",epsilon=.01,
 totVar=trace$value,rho=5L,q=4L,l=20L,oracle=op))
saveRDS(.Random.seed,file.path(out,"rng_after.rds"))
# Independent fixed probes after timing. Peak RSS covers these checks too.
set.seed(991);V <- matrix(rnorm(nrow(Li)*7),nrow(Li),7,dimnames=list(rownames(Li),NULL))
gx_probe <- clock(pedigreeTools::getGx(Z,V[rownames(M),,drop=FALSE],centred="0.5",blockSize=500L))
hx_probe <- clock(op(V))
GX <- gx_probe$value;HX <- hx_probe$value
stopifnot(nrow(fit$value$x)==nrow(Li),identical(rownames(fit$value$x),rownames(Li)),
 all(is.finite(fit$value$d)),all(is.finite(fit$value$x)))
diagnostics <- pedigreeTools::masudaDiagnostics(attr(op,"masuda"))
stopifnot(diagnostics$factorization_count==1L,grepl("^dCHM",diagnostics$factor_class))
saveRDS(diagnostics,file.path(out,"solver_diagnostics.rds"))
saveRDS(list(fit=fit$value,trace=trace$value,Gx=GX,Hx=HX),file.path(out,"result.rds"))
write.csv(data.frame(variant,solver,seed,n=nrow(Li),g=nrow(M),markers=ncol(M),host=Sys.info()[["nodename"]],
 input_loading_sec=load$sec,genotype_preparation_sec=genotypes$sec,solver_preparation_sec=setup$sec,
 trace_sec=trace$sec,pca_sec=fit$sec,Gx_probe_sec=gx_probe$sec,Hx_probe_sec=hx_probe$sec,total_sec=genotypes$sec+setup$sec+trace$sec+fit$sec,
 cache_bytes=if(variant=="prepared") Z$cache_bytes else 0,
 retained_n=diagnostics$retained_n,internal_dimension=diagnostics$system_dimension,
 factor_class=diagnostics$factor_class,factorization_count=diagnostics$factorization_count),file.path(out,"measurement.csv"),row.names=FALSE)
writeLines("Worker completed; paired numerical comparison still required.",file.path(out,"COMPLETE"))
