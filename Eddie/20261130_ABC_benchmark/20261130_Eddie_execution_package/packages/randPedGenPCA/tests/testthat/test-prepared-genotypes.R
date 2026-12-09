test_that("one genotype snapshot is reused by trace and PCA for both solvers", {
    set.seed(100123)
    n <- 80L;sire <- dam <- rep(NA_integer_,n)
    for(i in 11:n) {sire[i] <- sample.int(i-1L,1L);dam[i] <- sample.int(i-1L,1L)}
    ped <- pedigreeTools::pedigree(sire=sire,dam=dam,label=as.character(seq_len(n)))
    Li <- pedigreeTools::getLInv(ped)
    ids <- rownames(Li)[seq(2,n,by=2)]
    M <- matrix(sample(0:2,length(ids)*73,TRUE),length(ids),73,dimnames=list(ids,NULL))
    M[1,1] <- NA_integer_
    for(rule in c("0.5","observed","alleleFreq")) {
        freq <- if(rule=="alleleFreq") seq(.1,.9,length.out=ncol(M)) else NULL
        prepared <- pedigreeTools::prepareGx(M,centred=rule,alleleFreq=freq,blockSize=13L)
        for(solver in c("cholesky","reduced")) for(center in c(FALSE,TRUE)) {
            run <- function(data) {
                set.seed(123)
                rhpca(Li,M=data,centredH=center,centred=rule,alleleFreq=freq,
                      numVectorsTrace=50,rho=5,q=4,l=20,solver=solver,blockSize=13L)
            }
            reference <- run(M);rng <- .Random.seed
            actual <- run(prepared)
            expect_identical(.Random.seed,rng)
            expect_equal(actual$d,reference$d,tolerance=1e-8)
            expect_equal(actual$varProps,reference$varProps,tolerance=1e-8)
            signs <- sign(colSums(actual$u*reference$u));signs[signs==0] <- 1
            expect_equal(sweep(actual$x,2,signs,"*"),reference$x,tolerance=1e-6)
            expect_identical(rownames(actual$x),rownames(Li))
            expect_equal(attr(actual,"diagnostics")$trace_estimate,
                         attr(reference,"diagnostics")$trace_estimate,tolerance=1e-8)
        }
    }
})
