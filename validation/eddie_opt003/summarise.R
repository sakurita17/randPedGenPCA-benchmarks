# Pairwise equivalence; never construct a full n-by-n PCA projector.
compare_pair <- function(reference,candidate) {
 a<-readRDS(file.path(reference,"result.rds"));b<-readRDS(file.path(candidate,"result.rds"))
 rel<-function(x,y) {
  if(!identical(dim(x),dim(y))||any(!is.finite(x))||any(!is.finite(y))) return(Inf)
  sqrt(sum((x-y)^2))/max(sqrt(sum(x^2)),.Machine$double.eps)
 }
 signs<-sign(colSums(a$fit$u*b$fit$u));signs[signs==0]<-1
 aligned<-sweep(b$fit$x,2,signs,"*")
 U<-a$fit$u;W<-b$fit$u
 da <- attr(a$fit,"diagnostics")$solver;db <- attr(b$fit,"diagnostics")$solver
 data.frame(solver_structure_equal=identical(da$retained_n,db$retained_n)&&identical(da$system_dimension,db$system_dimension),
 factor_class_equal=identical(da$factor_class,db$factor_class),
 Gx_error=rel(a$Gx,b$Gx),Hx_error=rel(a$Hx,b$Hx),trace_error=rel(a$trace,b$trace),
 eigenvalue_error=rel(a$fit$d,b$fit$d),score_error=rel(a$fit$x,aligned),
 variance_error=rel(a$fit$varProps,b$fit$varProps),
 subspace_error=sqrt(sum((W-U%*%crossprod(U,W))^2))/sqrt(ncol(U)),
 score_scaling_error=rel(b$fit$x,sweep(b$fit$u,2,b$fit$d,"*")),
 row_ids_equal=identical(rownames(a$fit$x),rownames(b$fit$x)),
 rng_equal=identical(readRDS(file.path(reference,"rng_after.rds")),readRDS(file.path(candidate,"rng_after.rds"))))
}
require_pass <- function(x) {
 errors<-unlist(x[grepl("_error$",names(x))])
 stopifnot(all(is.finite(errors)),all(errors<1e-6),x$Gx_error<1e-10,x$Hx_error<1e-10,
           x$score_scaling_error<1e-10,x$row_ids_equal,x$rng_equal,x$solver_structure_equal,x$factor_class_equal)
 invisible(TRUE)
}
