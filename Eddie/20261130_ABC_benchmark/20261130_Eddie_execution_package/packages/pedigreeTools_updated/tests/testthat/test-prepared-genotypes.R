test_that("ordinary and sparse matrices honor block sizes and global scaling", {
    set.seed(13)
    M <- matrix(sample(0:2, 9*17, TRUE), 9, 17,
                dimnames=list(paste0("a",1:9),NULL))
    seen <- list()
    blockOperation(M,function(block,cols) {seen[[length(seen)+1L]] <<- cols},5L)
    expect_equal(lengths(seen),c(5L,5L,5L,2L))
    expect_identical(unlist(seen,use.names=FALSE),seq_len(ncol(M)))
    sparse <- Matrix::Matrix(M,sparse=TRUE)
    widths <- integer()
    blockOperation(sparse,function(block,cols) {widths <<- c(widths,ncol(block));expect_true(is.matrix(block))},5L)
    expect_identical(widths,c(5L,5L,5L,2L))
    X <- matrix(rnorm(9*3),9,3)
    expect_equal(getGx(M,X,blockSize=5L),getG(M,blockSize=7L)%*%X,tolerance=1e-12)
    for (bad in list(0,-1,NA,Inf,1.5,c(1,2)))
        expect_error(blockOperation(M,function(...) NULL,bad),"block_size")
})

test_that("prepared products match independent dense references for every centering rule", {
    set.seed(123)
    M <- matrix(sample(0:2,11*19,TRUE),11,19,
                dimnames=list(paste0("id",sample(1:11)),NULL))
    for(rule in c("0.5","observed","alleleFreq")) {
        mat <- M
        supplied <- seq(.1,.9,length.out=ncol(mat))
        p <- switch(rule,"0.5"=rep(.5,ncol(mat)),"observed"=colMeans(mat)/2,
                    "alleleFreq"=supplied)
        Z <- sweep(mat,2,2*p,"-")
        G <- tcrossprod(Z)/(2*sum(p*(1-p)))+diag(.01,nrow(mat))
        for(block in c(1L,7L,100L)) {
            prepared <- prepareGx(mat,centred=rule,
                alleleFreq=if(rule=="alleleFreq") supplied else NULL,blockSize=block)
            expect_identical(dim(prepared),dim(mat))
            expect_identical(rownames(prepared),rownames(mat))
            expect_true(all(vapply(prepared$blocks,ncol,integer(1))<=block))
            for(width in c(1L,4L)) {
                X <- matrix(rnorm(nrow(mat)*width),nrow(mat),width,
                            dimnames=list(rownames(mat),paste0("p",seq_len(width))))
                expect_equal(getGx(prepared,X),G%*%X,tolerance=1e-12)
                expect_equal(getGx(prepared,X),getGx(mat,X,centred=rule,
                    alleleFreq=if(rule=="alleleFreq") supplied else NULL),tolerance=1e-12)
            }
        }
    }
})

test_that("prepared snapshots cannot silently change data or settings", {
    M <- matrix(c(0,1,2,2,1,0),3,dimnames=list(letters[1:3],NULL))
    prepared <- prepareGx(M,blockSize=1L)
    X <- matrix(1,3,1,dimnames=list(rownames(M),NULL))
    reference <- getGx(prepared,X)
    M[,] <- 2
    expect_equal(getGx(prepared,X),reference)
    expect_error(prepared$blocks <- list(),"locked")
    expect_error(getGx(prepared,X,centred="alleleFreq",alleleFreq=c(.1,.2)),"differ")
    expect_error(getGx(prepared,X,centred="observed"),"observed")
    expect_equal(getGx(prepared,X,na.rm=FALSE),reference)
    expect_error(getGx(prepared,X[3:1,,drop=FALSE]),"IDs")
    expect_error(prepareGx(prepared),"already")
    expect_error(prepareGx(matrix(3,2,2)),"coded")
    expect_error(prepareGx(matrix(NA_real_,2,2),na.rm=FALSE),"missing genotypes")
    expect_error(prepareGx(matrix(NA_real_,2,2),centred="observed"),"missing genotypes")
    expect_error(prepareGx(matrix(0,2,2),centred="observed"),"positive")
    tmp <- tempfile(fileext=".rds");on.exit(unlink(tmp))
    saveRDS(prepared,tmp)
    restored <- readRDS(tmp)
    expect_equal(getGx(restored,X),reference)
    expect_error(restored$blocks <- list(),"locked")
})

test_that("prepared snapshots require evidence their genotypes were complete", {
    M <- matrix(c(0, 1, 2, 2, 0, 1), 3)
    X <- matrix(1:3, 3)
    expect_error(prepareGx(replace(M, 1, NA_real_)), "missing genotypes")
    for (na.rm in c(TRUE, FALSE)) {
        old <- as.list.environment(prepareGx(M, na.rm = na.rm))
        old$complete_genotypes <- NULL
        old <- structure(list2env(old, parent = emptyenv()), class = "prepared_genotypes")
        if (na.rm) {
            expect_error(getGx(old, X), "Rebuild it from cleaned data")
        } else {
            expect_equal(getGx(old, X), getGx(M, X))
        }
    }
})
