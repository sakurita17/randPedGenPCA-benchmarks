# Generic helpers --------------------------------------------------------------

#' @noRd
centerCols <- function(x) {
    if (is.vector(x)) x <- matrix(x, ncol = 1L)
    sweep(x, 2L, colMeans(x), FUN = "-")
}

#' @noRd
computeAlleleFreq <- function(Z, na.rm = TRUE, blockSize = 1000L) {
    if (inherits(Z, "prepared_genotypes")) {
        if (Z$centred != "observed")
            stop("Prepare with observed frequencies before requesting observed centering.", call. = FALSE)
        return(Z$p)
    }
    src  <- if (inherits(Z, "legarra_Z_bigmemory")) Z$source else Z
    nsnp <- if (inherits(Z, "legarra_Z_bigmemory")) Z$nsnp   else ncol(Z)

    blockMatrix <- inherits(src, "big.matrix") ||
        inherits(src, "BEDMatrix") ||
        (isS4(src) && is(src, "BEDMatrix"))

    if (!blockMatrix) return(colMeans(src, na.rm = na.rm) / 2)

    p     <- numeric(nsnp)
    chunk <- min(as.integer(blockSize), nsnp)
    for (k in seq_len(ceiling(nsnp / chunk))) {
        cols    <- seq(((k - 1L) * chunk) + 1L, min(k * chunk, nsnp))
        block   <- as.matrix(src[, cols, drop = FALSE])
        p[cols] <- colMeans(block, na.rm = na.rm) / 2
    }
    p
}

#' @noRd
inputHx <- function(Li, Z, genotyped = NULL) {
    nind <- rownames(Li)
    if (is.null(nind))
        stop("rownames(Li) must be provided.", call. = FALSE)
    if (!identical(as.character(colnames(Li)), as.character(nind)))
        stop("Li must have identical rownames and colnames.", call. = FALSE)
    if (is.null(rownames(Z)))
        stop("rownames(Z) must be provided.", call. = FALSE)

    if (is.null(genotyped)) genotyped <- rownames(Z)
    genotyped <- as.character(genotyped)

    if (!all(genotyped %in% nind))
        stop("Some genotyped IDs are not in rownames(Li).", call. = FALSE)

    list(
        Li            = Li,
        Z             = Z,
        nind          = as.character(nind),
        genotyped     = genotyped,
        non_genotyped = setdiff(nind, genotyped)
    )
}


# Apply exactly the same operator in PCA and Hutch++, without forming H or C.
#' @noRd
makeHxOperator <- function(input, centredH, centred, alleleFreq, epsilon,
                           na.rm, blockSize, solver = "reduced", solver_tol = 1e-10,
                           solver_maxiter = 1000L, solver_preconditioner = "jacobi") {
    solver <- match.arg(solver, c("reduced", "cholesky", "pcg"))
    solver_preconditioner <- match.arg(solver_preconditioner, c("jacobi", "none"))
    if (!is.logical(centredH) || length(centredH) != 1L || is.na(centredH))
        stop("centredH must be TRUE or FALSE.", call. = FALSE)
    if (identical(centred, "observed")) {
        alleleFreq <- computeAlleleFreq(input$Z, na.rm, blockSize)
        centred <- "alleleFreq"
    }
    # One context per fixed operator, shared by trace estimation and PCA.
    masuda <- pedigreeTools::prepareMasuda(input$Li, input$genotyped,
        method = solver, tol = solver_tol, maxiter = solver_maxiter,
        preconditioner = solver_preconditioner)
    force(input); force(centredH); force(centred); force(alleleFreq); force(masuda)
    oracle <- function(V) {
        V <- as.matrix(V)
        if (!ncol(V)) return(V)
        if (centredH) V <- centerCols(V)
        ans <- pedigreeTools::getHx(
            Li = input$Li, M = input$Z, X = V,
            genotyped = input$genotyped, non_genotyped = input$non_genotyped,
            centred = centred, alleleFreq = alleleFreq, epsilon = epsilon,
            na.rm = na.rm, blockSize = blockSize, masuda = masuda
        )
        if (centredH) ans <- centerCols(ans)
        ans
    }
    attr(oracle, "masuda") <- masuda
    oracle
}

# Pivoted QR avoids completing a rank-deficient sketch with arbitrary columns.
#' @noRd
orthHx <- function(Y, centredH = FALSE) {
    Y <- as.matrix(Y)
    if (any(!is.finite(Y))) stop("Non-finite values in H sketch.", call. = FALSE)
    if (centredH) Y <- centerCols(Y)
    if (!ncol(Y)) return(Y)
    z <- qr(Y, LAPACK = TRUE)
    diagonal <- abs(diag(qr.R(z)))
    tol <- 100 * .Machine$double.eps * max(dim(Y))
    rank <- if (!length(diagonal) || max(diagonal) == 0) 0L else
        sum(diagonal > tol * max(diagonal))
    rank <- min(rank, nrow(Y) - as.integer(centredH))
    Q <- qr.Q(z)[, seq_len(rank), drop = FALSE]
    rownames(Q) <- rownames(Y)
    Q
}

# Diagnostics only use the reduced matrix, never additional H products.
#' @noRd
reducedSVDHx <- function(B, symmetryTol = 1e-8) {
    B <- as.matrix(B)
    if (length(symmetryTol) != 1L || !is.finite(symmetryTol) || symmetryTol <= 0)
        stop("symmetryTol must be a finite positive scalar.", call. = FALSE)
    if (any(!is.finite(B))) stop("Reduced matrix contains non-finite values.", call. = FALSE)
    sym_error <- norm(B - t(B), "F") / max(norm(B, "F"), .Machine$double.eps)
    if (sym_error > symmetryTol)
        stop(sprintf(paste0("Reduced matrix is not numerically symmetric: relative error %.3e exceeds %.3e. ",
                            "Check getHx, pedigree/genotype alignment, factorisations and centring."),
                     sym_error, symmetryTol), call. = FALSE)
    B <- (B + t(B)) / 2
    dec <- svd(B)
    eigen_tol <- 100 * .Machine$double.eps * nrow(B) *
        max(dec$d, .Machine$double.eps)
    # A shifted Cholesky check prevents SVD from hiding negative eigenvalues.
    psd <- tryCatch({
        chol(B + diag(eigen_tol, nrow(B)))
        TRUE
    }, error = function(e) FALSE)
    if (!psd)
        stop(paste0("Reduced relationship matrix is not positive semidefinite within numerical tolerance. ",
                    "Check H construction and numerical conditioning."), call. = FALSE)
    list(u = dec$u, d = dec$d, v = dec$v,
         sym_error = sym_error, eigen_tol = eigen_tol)
}
