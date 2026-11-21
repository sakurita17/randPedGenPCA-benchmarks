# Local controlled prototype. No package edits, installation or Eddie submission.
# Run from repository root: Rscript --vanilla validation/genomic_prepared/evaluate.R [new_output]
for (key in c("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"))
  do.call(Sys.setenv, setNames(list("1"), key))
args <- commandArgs(TRUE)
out <- if (length(args)) args[1] else "output/genomic_prepared_20261121"
if (file.exists(out)) stop("Choose a new output path; previous evidence is preserved.")
dir.create(out, recursive = TRUE)
source("validation/genomic_prepared/operator.R")
src <- normalizePath("../pedigreeTools/R")
e <- new.env(parent = asNamespace("pedigreeTools"))
for (f in c("utils.R", "masuda-solvers.R", "genomic.R")) source(file.path(src, f), local = e)
files <- c(file.path(src, c("utils.R", "masuda-solvers.R", "genomic.R")),
           "validation/genomic_prepared/operator.R", "validation/genomic_prepared/evaluate.R")
dir.create(file.path(out, "source"))
file.copy(files, file.path(out, "source"))
write.csv(data.frame(file = files, md5 = unname(tools::md5sum(files))),
          file.path(out, "sources.csv"), row.names = FALSE)
writeLines(c(capture.output(sessionInfo()), capture.output(Sys.info())), file.path(out, "session_info.txt"))
rel <- function(x, y) sqrt(sum((x-y)^2)) / max(sqrt(sum(y^2)), .Machine$double.eps)
checks <- list()
add <- function(label, x, y) {
  er <- rel(x,y)
  checks[[length(checks)+1L]] <<- data.frame(check=label, relative_frobenius_error=er,
    dimensions_equal=identical(dim(x),dim(y)), dimnames_equal=identical(dimnames(x),dimnames(y)))
  stopifnot(er < 1e-10, identical(dim(x),dim(y)), identical(dimnames(x),dimnames(y)))
}
set.seed(123)
# IDs deliberately nonlexical; one-column RHS and short final blocks included.
M <- matrix(sample(0:2, 31*47, TRUE), 31, 47,
            dimnames=list(paste0("animal", sample(1:31)), NULL))
for (missing in c(FALSE, TRUE)) for (b in c(1L, 13L, 100L)) {
  m <- M; if (missing) m[cbind(1:5,1:5)] <- NA_integer_
  prepared <- prepare_genomic_half(m,b)
  z <- m - 1; z[is.na(z)] <- 0
  for (width in c(1L, 7L)) {
    x <- matrix(rnorm(nrow(m)*width),nrow(m),width,
                dimnames=list(rownames(m),paste0("v",seq_len(width))))
    actual <- prepared$apply(x)
    add(paste("Gx baseline", missing,b,width), actual, e$getGx(m,x,centred="0.5"))
    reference <- (tcrossprod(z)/(ncol(m)/2)+diag(.01,nrow(m))) %*% x
    add(paste("Gx explicit", missing,b,width),actual,reference)
  }
}
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr), error=identity),"error"))
expect_error(prepare_genomic_half(matrix(3,2,2)))
expect_error(prepare_genomic_half(matrix(NA_real_,2,2),na.rm=FALSE))
expect_error(prepared$apply(x[rev(seq_len(nrow(x))),,drop=FALSE]))
# Full-H validation uses an isolated function environment, never a namespace patch.
n <- 80L; sire <- dam <- rep(NA_integer_, n)
for (i in 11:n) {sire[i] <- sample.int(i-1L,1L);dam[i] <- sample.int(i-1L,1L)}
ped <- pedigreeTools::pedigree(sire=sire,dam=dam,label=as.character(seq_len(n)))
Li <- pedigreeTools::getLInv(ped)
g <- rownames(Li)[seq(2L,n,by=2L)]; u <- setdiff(rownames(Li),g)
M <- matrix(sample(0:2,length(g)*83,TRUE),length(g),83,dimnames=list(g,NULL))
M[1,1] <- NA_integer_
prepared <- prepare_genomic_half(M,17L)
candidate <- new.env(parent=e)
candidate$getGx <- function(M, X, ...) prepared$apply(X)
hx <- e$getHx; environment(hx) <- candidate
for (solver in c("cholesky","reduced")) {
 cache <- e$prepareMasuda(Li,g,method=solver)
 for (seed in 1:5) {
  set.seed(seed); x <- matrix(rnorm(n*5),n,5,dimnames=list(rownames(Li),NULL))
  for (center_H in c(FALSE,TRUE)) {
   if (center_H) x <- sweep(x,2,colMeans(x),"-")
   baseline <- e$getHx(Li,M,x,g,u,centred="0.5",masuda=cache)
   actual <- hx(Li,M,x,g,u,centred="0.5",masuda=cache)
   if (center_H) {baseline <- sweep(baseline,2,colMeans(baseline),"-");actual <- sweep(actual,2,colMeans(actual),"-")}
   add(paste("Hx",solver,seed,center_H),actual,baseline)
  }
 }
}
write.csv(do.call(rbind,checks),file.path(out,"checks.csv"),row.names=FALSE)
# Three paired local repetitions; include preparation, change RHS each call.
# Same-process timings are exploratory; no process peak-RSS comparison claimed.
set.seed(100123);M <- matrix(sample(0:2,1000*4000,TRUE),1000,4000)
xs <- lapply(1:6,function(i) matrix(rnorm(1000*20),1000,20))
times <- list()
for (rep in 1:3) for (method in sample(c("existing","prepared"))) {
 invisible(gc())
 prep <- system.time({if (method=="prepared") p <- prepare_genomic_half(M,500L)})[["elapsed"]]
 calls <- system.time({for (x in xs) y <- if(method=="prepared") p$apply(x) else e$getGx(M,x,centred="0.5")})[["elapsed"]]
 times[[length(times)+1L]] <- data.frame(rep,method,preparation_sec=prep,products_sec=calls,
   total_sec=prep+calls,cache_bytes=if(method=="prepared") p$cache_bytes else 0)
 if (method=="prepared") rm(p)
}
write.csv(do.call(rbind,times),file.path(out,"measurements.csv"),row.names=FALSE)
cat("PASS:",length(checks),"operator checks; local timing results:",normalizePath(out),"\n")
print(do.call(rbind,times),row.names=FALSE)
