# Small independent numerical checks for the manuscript's factor conventions.
# Uses frozen OPT003 test installation; no scientific source is modified.
.libPaths(c("output/production_genomic_20261121/R-library",.libPaths()))
library(pedigreeTools)
stopifnot(as.character(packageVersion("pedigreeTools")) == "0.2.0.9004")
ped <- pedigree(sire=c(NA,NA,1,1,3),dam=c(NA,NA,2,2,4),label=as.character(1:5))
set.seed(123);X<-matrix(rnorm(5*3),5,3)
rel<-function(x,y)norm(as.matrix(x-y),"F")/norm(as.matrix(y),"F")
rows<-list()
for(meta in c(FALSE,TRUE)){
 gamma<-if(meta)matrix(c(.6,.2,.2,.7),2)else NULL
 F<-getLInv(ped,gamma=gamma);A<-getA(ped,gamma=gamma)
 Tinv<-getTInv(ped);D<-getD(ped,gamma=gamma,vector=FALSE)
 expected_precision<-Matrix::t(Tinv)%*%Matrix::solve(D)%*%Tinv
 inverse_error<-rel(Matrix::crossprod(F),Matrix::solve(A))
 order_error<-rel(expected_precision,Matrix::solve(A))
 Y<-Matrix::solve(Matrix::t(F),X);AX<-Matrix::solve(F,Y)
 product_error<-rel(AX,A%*%X)
 stopifnot(inverse_error<1e-12,order_error<1e-12,product_error<1e-12)
 rows[[length(rows)+1L]]<-data.frame(metafounders=meta,inverse_factor_error=inverse_error,
  precision_order_error=order_error,pedigree_product_error=product_error)
}
write.csv(do.call(rbind,rows),"paper/revision_factor_checks.csv",row.names=FALSE)
print(do.call(rbind,rows),row.names=FALSE)
