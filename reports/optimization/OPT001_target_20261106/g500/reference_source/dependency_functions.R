# getLInv
function (ped, gamma = NULL) 
{
    stopifnot(is(ped, "pedigree"))
    TInv <- getTInv(ped)
    if (is.null(gamma)) {
        DSqInv <- Matrix::Diagonal(x = sqrt(getDInv(ped)))
        LInv <- DSqInv %*% TInv
        dimnames(LInv) <- list(ped@label, ped@label)
        return(LInv)
    }
    DInv <- getDInv(ped, gamma = gamma, vector = FALSE)
    nmf <- nrow(gamma)
    nind <- length(ped@label)
    CInv <- Matrix::Matrix(0, nrow = nind, ncol = nind, sparse = TRUE)
    CInv[seq_len(nmf), seq_len(nmf)] <- Matrix::chol(Matrix::solve(gamma))
    if (nmf < nind) {
        idx <- (nmf + 1):nind
        dInv <- Matrix::diag(DInv)[idx]
        CInv[cbind(idx, idx)] <- sqrt(dInv)
    }
    LInv <- CInv %*% TInv
    dimnames(LInv) <- list(ped@label, ped@label)
    LInv
}

# getHx
function (Li, M, X, genotyped, non_genotyped, centred = c("0.5", 
    "observed", "alleleFreq"), alleleFreq = NULL, epsilon = 0.01, 
    blockSize = 1000L, na.rm = TRUE) 
{
    centred_missing <- missing(centred)
    if (!is.null(alleleFreq) && centred_missing) {
        centred <- "alleleFreq"
    }
    centred <- match.arg(centred)
    validate_epsilon(epsilon)
    validate_na_rm(na.rm)
    if (is.vector(X)) {
        X <- matrix(X, nrow = nrow(Li), ncol = 1)
    }
    X <- as.matrix(X)
    if (nrow(X) != nrow(Li)) {
        stop("X must have nrow(Li) rows.", call. = FALSE)
    }
    if (is.null(rownames(X))) {
        rownames(X) <- rownames(Li)
    }
    if (!identical(rownames(X), rownames(Li))) {
        stop("rownames(X) must be identical to rownames(Li).", 
            call. = FALSE)
    }
    n <- nrow(Li)
    numVectors <- ncol(X)
    AX <- oraculumLi(Li, X)
    Z1 <- AX[non_genotyped, , drop = FALSE]
    Z2 <- AX[genotyped, , drop = FALSE]
    A22inv_Z2 <- implicitMasuda(Z2, Li, genotyped)
    Y2 <- getGx(M = M, X = A22inv_Z2, epsilon = epsilon, blockSize = blockSize, 
        centred = centred, alleleFreq = alleleFreq, na.rm = na.rm)
    D2 <- Y2 - Z2
    A22inv_D2 <- implicitMasuda(D2, Li, genotyped)
    tmp <- matrix(0, nrow = n, ncol = numVectors, dimnames = list(rownames(Li), 
        colnames(X)))
    tmp[genotyped, ] <- as.matrix(A22inv_D2)
    A_tmp <- oraculumLi(Li, tmp)
    D1 <- A_tmp[non_genotyped, , drop = FALSE]
    HX <- matrix(0, nrow = n, ncol = numVectors, dimnames = list(rownames(Li), 
        colnames(X)))
    HX[non_genotyped, ] <- as.matrix(Z1 + D1)
    HX[genotyped, ] <- as.matrix(Y2)
    HX
}

# implicitMasuda
function (x, Li, genotyped) 
{
    x <- as.matrix(x)
    all_idx <- rownames(Li)
    non_genotyped <- setdiff(all_idx, genotyped)
    if (nrow(x) != length(genotyped)) {
        stop("x must have length(genotyped) rows.")
    }
    sub_matrix <- matrix(0, nrow = length(all_idx), ncol = ncol(x), 
        dimnames = list(all_idx, colnames(x)))
    sub_matrix[genotyped, ] <- x
    full <- Matrix::crossprod(Li, Li %*% sub_matrix)
    y <- full[genotyped, , drop = FALSE]
    if (length(non_genotyped) == 0L) {
        return(y)
    }
    v <- full[non_genotyped, , drop = FALSE]
    Li11 <- Li[, non_genotyped, drop = FALSE]
    A11 <- Matrix::crossprod(Li11)
    w <- as.matrix(Matrix::solve(A11, v))
    sub_matrix[, ] <- 0
    sub_matrix[non_genotyped, ] <- w
    tmp <- Matrix::crossprod(Li, Li %*% sub_matrix)
    x <- tmp[genotyped, , drop = FALSE]
    y - x
}

# prepareMasuda unavailable

