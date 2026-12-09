# Internal range finder --------------------------------------------------------

#' @noRd
randRangeFinderHx <- function(
    oracle,
    all_idx,
    centredH,
    rho,
    q,
    l) {

    Omega <- matrix(
        stats::rnorm(length(all_idx) * l),
        nrow = length(all_idx),
        ncol          = l,
        dimnames = list(all_idx, paste0("omega", seq_len(l)))
    )

    Y <- oracle(Omega)

    for (i in seq_len(q)) {
        Q <- orthHx(Y, centredH)
        rownames(Q) <- all_idx

        if (ncol(Q) < rho)
            stop(sprintf("Requested rho = %d exceeds numerical sketch rank %d.", rho, ncol(Q)), call. = FALSE)
        Y <- oracle(Q)
    }

    Q <- orthHx(Y, centredH)
    if (ncol(Q) < rho)
        stop(sprintf("Requested rho = %d exceeds numerical sketch rank %d.", rho, ncol(Q)), call. = FALSE)
    rownames(Q) <- all_idx
    colnames(Q) <- paste0("basis", seq_len(ncol(Q)))
    # Keep the oversampled basis; select PCs after decomposing Q' H Q.
    Q
}


# Main SVD driver --------------------------------------------------------------

#' @noRd
randHxSVD <- function(
    Li,
    M,
    centredH   = FALSE,
    centred    = c("0.5", "observed", "alleleFreq"),
    alleleFreq = NULL,
    epsilon    = 0.01,
    na.rm      = TRUE,
    blockSize  = 1000L,
    totVar     = NULL,
    rho,
    q,
    l,
    symmetryTol = 1e-8,
    oracle = NULL) {

    centred    <- match.arg(centred)
    for (name in c("rho", "q", "l")) {
        value <- get(name)
        lower <- if (name == "q") 0 else 1
        if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
            value < lower || value != floor(value) || value > .Machine$integer.max)
            stop(name, " must be a ", if (lower == 0) "non-negative" else "positive",
                 " integer.", call. = FALSE)
    }
    rho        <- as.integer(rho)
    q          <- as.integer(q)
    l          <- as.integer(l)

    if (is.na(rho) || rho < 1L)
        stop("rho must be a positive integer.", call. = FALSE)
    if (is.na(q) || q < 0L)
        stop("q must be a non-negative integer.", call. = FALSE)
    if (is.na(l) || l < rho)
        stop("l must be greater than or equal to rho.", call. = FALSE)
    if (length(epsilon) != 1L || !is.finite(epsilon) || epsilon <= 0)
        stop("epsilon must be a single positive number.", call. = FALSE)

    if (is.matrix(Li))
        Li <- Matrix::Matrix(Li, sparse = TRUE)

    if (is.null(rownames(M)))
        stop("M must have rownames.", call. = FALSE)

    input         <- inputHx(Li = Li, Z = M, genotyped = rownames(M))
    all_idx       <- input$nind

    if (is.null(oracle))
        oracle <- makeHxOperator(input, centredH, centred, alleleFreq,
                                 epsilon, na.rm, blockSize)
    max_rank <- length(all_idx) - as.integer(centredH)
    if (rho > max_rank)
        stop(sprintf("Requested rho = %d exceeds operator rank bound %d.", rho, max_rank), call. = FALSE)

    Q <- randRangeFinderHx(
        oracle     = oracle,
        all_idx    = all_idx,
        centredH   = centredH,
        rho        = rho,
        q          = q,
        l          = l
    )

    HQ <- oracle(Q)
    B <- crossprod(Q, HQ)
    e <- reducedSVDHx(B, symmetryTol)
    idx      <- seq_len(rho)
    nn       <- length(all_idx)
    u        <- as.matrix(Q %*% e$u[, idx, drop = FALSE])
    d        <- e$d[idx]                  # singular values of the reduced operator
    rotation <- e$v[, idx, drop = FALSE]
    x        <- sweep(u, 2L, d, FUN = "*")  # Original PC scores = u * eigenvalue
    sdev     <- sqrt(pmax(d, 0) / max(1L, nn - 1L))  # sqrt(eigenvalue / (n-1))

    pc_names <- paste0("PC", idx)
    rownames(u) <- rownames(x) <- all_idx
    colnames(u) <- colnames(x) <- colnames(rotation) <- pc_names
    names(d) <- names(sdev) <- pc_names

    out <- list(
        x        = x,
        sdev     = sdev,
        center   = centredH,
        scale    = FALSE,
        rotation = rotation,
        u        = u,
        d        = d
    )

    attr(out, "diagnostics") <- list(
        symmetry_error = e$sym_error, symmetry_tolerance = symmetryTol,
        eigenvalue_tolerance = e$eigen_tol, sketch_rank = ncol(Q),
        trace_estimate = totVar
    )
    context <- attr(oracle, "masuda")
    if (!is.null(context)) {
        diagnostic <- attr(out, "diagnostics")
        diagnostic$solver <- pedigreeTools::masudaDiagnostics(context)
        attr(out, "diagnostics") <- diagnostic
    }
    if (!is.null(totVar)) {
        if (length(totVar) != 1L || !is.finite(totVar) || totVar <= e$eigen_tol ||
            totVar < sum(pmax(d, 0)) - e$eigen_tol) {
            warning(paste0("Hutch++ trace estimate is non-positive, non-finite, or below the retained spectral sum; ",
                           "varProps set to NA. Increase numVectorsTrace and inspect conditioning."), call. = FALSE)
            vp <- rep(NA_real_, length(d))
        } else {
            vp <- pmax(d, 0) / as.numeric(totVar)
        }
        names(vp) <- pc_names
        out$varProps <- vp
    }

    out
}


# Public S3 interface ----------------------------------------------------------

#' Fast PCA for the implicit H matrix
#'
#' Uses randomized linear algebra to approximate the principal components of the
#' implicit H matrix without building H explicitly.
#'
#' @param X A pedigree object or a pedigree's \eqn{L^{-1}} matrix.  When
#'   \code{X} is already an \eqn{L^{-1}} matrix it must have identical row and
#'   column names.
#' @param M Genotype matrix with one row per genotyped individual.  Row names
#'   are treated as the genotyped IDs.
#' @param centredH Logical.  If \code{TRUE}, applies implicit double-centering
#'   of H before PCA; otherwise uses H itself. This is separate from genotype
#'   centring controlled by \code{centred}.
#' @param centred Genotype centering method: \code{"0.5"} (metafounder base),
#'   \code{"observed"} (sample allele frequencies), or \code{"alleleFreq"}
#'   (externally supplied via \code{alleleFreq}).
#' @param alleleFreq Optional numeric vector with one allele frequency per
#'   marker.  Required when \code{centred = "alleleFreq"}.
#' @param epsilon Numeric regularization value added to the diagonal of G
#'   (default \code{0.01}).
#' @param na.rm Logical.  If \code{TRUE}, missing genotypes are ignored when
#'   computing observed allele frequencies.
#' @param blockSize Number of markers processed per block, including ordinary
#'   matrices. To reuse genotype preparation, pass a snapshot from
#'   \code{pedigreeTools::prepareGx()} as \code{M}, using the same centering rule.
#'   This keeps all centered blocks in RAM and shares them between trace and PCA.
#' @param gamma Optional value passed to \code{pedigreeTools::getLInv()} when
#'   \code{X} is a pedigree object.
#' @param numVectorsTrace Optional integer.  If supplied, \code{hutchH} is called
#'   with this many random vectors to estimate the trace of the selected
#'   operator (H or CHC), which enables
#'   variance proportions (\code{varProps}) in the output.
#' @param rho Integer.  Number of principal components to return.
#' @param q Integer.  Number of power iterations (default \code{2}).  Higher
#'   values improve accuracy when the eigenvalues of H decay slowly, at the cost
#'   of additional \code{getHx()} calls.
#' @param l Integer. Total random vectors used for the range finder
#'   (default \code{rho + 10}). Must be at least \code{rho}; oversampling is
#'   \code{l - rho}.
#' @param solver The production default is exact dependency reduction followed
#'   by cached Cholesky for every pedigree size. Unreduced cached Cholesky and
#'   matrix-free PCG remain explicit reference/experimental alternatives.
#' @param solver_tol Relative true-residual tolerance for PCG. PCG is approximate.
#' @param solver_maxiter Maximum PCG iterations per right-hand side. Failure to
#'   converge is an error; no silent direct-solver fallback is used.
#' @param solver_preconditioner Jacobi diagonal scaling (default) or none for PCG.
#' @param symmetryTol Relative Frobenius symmetry tolerance for the reduced
#'   matrix (default \code{1e-8}). This diagnostic threshold is not universal;
#'   investigate conditioning and alignment before changing it.
#' @param ... Additional arguments passed to methods.
#'
#' @details The selected operator K is H or CHC, where C subtracts column
#' means. Every product applies K implicitly, including the Hutch++ trace.
#' A pivoted QR keeps only numerically independent sketch columns, using a
#' relative threshold of 100 times machine epsilon times the maximum sketch
#' dimension. Requests exceeding the numerical sketch rank fail explicitly;
#' centred PCA has rank at most n-1. Oversampling is retained until projection.
#'
#' Before SVD, the relative Frobenius asymmetry of B = Q'KQ is checked
#' against \code{symmetryTol}. Only accepted matrices are symmetrised.
#' A Cholesky check after adding a diagonal tolerance of 100 times machine
#' epsilon times the reduced dimension times its largest singular value
#' rejects materially indefinite matrices. The returned \code{d} contains
#' non-negative singular values, equal to eigenvalues for a PSD operator.
#'
#' Scores use the original eigenvalue scaling \code{U * d}, consistent with the
#' \code{U * Lambda} convention in rppca. \code{tcrossprod(x)} approximates the
#' dominant low-rank part of K squared. The reported \code{sdev} and
#' \code{varProps} retain their relationship-eigenvalue definitions.
#' The \code{diagnostics} attribute records symmetry error and tolerance,
#' eigenvalue tolerance, numerical sketch rank and the optional trace estimate.
#' If the trace is non-finite, numerically non-positive, or below the retained
#' non-negative spectral sum, \code{varProps} is NA with a warning. Otherwise
#' it is the eigenvalue divided by the Hutch++ trace, not a squared eigenvalue.
#' Positive trace estimates still have stochastic uncertainty.
#'
#' @return An object of class \code{rhpca} with components:
#' \describe{
#'   \item{\code{x}}{PC scores \eqn{U \Lambda}, \eqn{n \times \text{rho}}}
#'   \item{\code{sdev}}{\eqn{\sqrt{\lambda_k / (n-1)}}, where \eqn{\lambda_k} is the
#'     k-th eigenvalue of the selected operator K}
#'   \item{\code{center}}{Logical: whether H was implicitly double-centred}
#'   \item{\code{scale}}{Always \code{FALSE}}
#'   \item{\code{rotation}}{Right singular vectors of \eqn{B = Q^T K Q},
#'     r by rho, where r is the number of numerically independent columns
#'     in the oversampled basis (at most the number of individuals)}
#'   \item{\code{u}}{Approximate orthonormal eigenvectors of K, \eqn{n \times \text{rho}}}
#'   \item{\code{d}}{Approximate singular values of K (eigenvalues for PSD K) in descending order, length \code{rho}}
#'   \item{\code{varProps}}{Variance proportions \eqn{\lambda_k / \text{trace}(K)}.
#'     Only present when \code{numVectorsTrace} is supplied.}
#' }
#'
#' @export
rhpca <- function(X, ...) {
    UseMethod("rhpca")
}

#' @rdname rhpca
#' @method rhpca default
#' @export
rhpca.default <- function(
    X,
    M,
    centredH        = FALSE,
    centred         = c("0.5", "observed", "alleleFreq"),
    alleleFreq      = NULL,
    epsilon         = 0.01,
    na.rm           = TRUE,
    blockSize       = 1000L,
    numVectorsTrace = NULL,
    rho,
    q               = 2,
    l               = rho + 10L,
    symmetryTol     = 1e-8,
    solver          = c("reduced", "cholesky", "pcg"),
    solver_tol      = 1e-10,
    solver_maxiter  = 1000L,
    solver_preconditioner = c("jacobi", "none"),
    ...) {

    centred    <- match.arg(centred)

    if (is.matrix(X)) X <- Matrix::Matrix(X, sparse = TRUE)
    input <- inputHx(Li = X, Z = M, genotyped = rownames(M))
    oracle <- makeHxOperator(input, centredH, centred, alleleFreq,
                             epsilon, na.rm, blockSize, solver, solver_tol,
                             solver_maxiter, solver_preconditioner)
    totVar <- if (!is.null(numVectorsTrace)) {
        hutchHxOracle(oracle, input$nind, numVectorsTrace,
                      centredH = centredH, centred = centred)
    } else NULL

    pc <- randHxSVD(
        Li         = X,
        M          = M,
        centredH   = centredH,
        centred    = centred,
        alleleFreq = alleleFreq,
        epsilon    = epsilon,
        na.rm      = na.rm,
        blockSize  = blockSize,
        totVar     = totVar,
        rho        = rho,
        q          = q,
        l          = l,
        symmetryTol = symmetryTol,
        oracle     = oracle
    )

    class(pc) <- "rhpca"
    pc
}

#' @rdname rhpca
#' @method rhpca pedigree
#' @export
rhpca.pedigree <- function(
    X,
    M,
    centredH        = FALSE,
    centred         = c("0.5", "observed", "alleleFreq"),
    alleleFreq      = NULL,
    epsilon         = 0.01,
    na.rm           = TRUE,
    blockSize       = 1000L,
    gamma           = NULL,
    numVectorsTrace = NULL,
    rho,
    q               = 2,
    l               = rho + 10L,
    symmetryTol     = 1e-8,
    solver          = c("reduced", "cholesky", "pcg"),
    solver_tol      = 1e-10,
    solver_maxiter  = 1000L,
    solver_preconditioner = c("jacobi", "none"),
    ...) {

    centred    <- match.arg(centred)

    Li <- if (is.null(gamma)) {
        pedigreeTools::getLInv(X)
    } else {
        pedigreeTools::getLInv(X, gamma = gamma)
    }

    rhpca.default(
        X = Li, M = M, centredH = centredH, centred = centred,
        alleleFreq = alleleFreq, epsilon = epsilon, na.rm = na.rm,
        blockSize = blockSize, numVectorsTrace = numVectorsTrace,
        rho = rho, q = q, l = l, symmetryTol = symmetryTol,
        solver = solver, solver_tol = solver_tol, solver_maxiter = solver_maxiter,
        solver_preconditioner = solver_preconditioner
    )
}



#' @method summary rhpca
#' @export
summary.rhpca <- function(object, ...) {
    if (is.null(object$varProps)) {
        importance <- rbind("Standard deviation" = object$sdev)
    } else {
        importance <- rbind(
            "Standard deviation"     = object$sdev,
            "Proportion of Variance" = object$varProps,
            "Cumulative Proportion"  = cumsum(object$varProps)
        )
    }
    colnames(importance) <- names(object$sdev)
    object$importance    <- importance
    class(object)        <- "summary.prcomp"
    object
}

#' @method print rhpca
#' @export
print.rhpca <- function(x, ...) {
    cat(sprintf("rhpca: %d individuals, %d PCs  (centredH = %s)\n",
                nrow(x$x), ncol(x$x), x$center))
    cat("sdev:    ", paste(round(x$sdev, 4), collapse = "  "), "\n")
    if (!is.null(x$varProps))
        cat("varProps:", paste(round(x$varProps, 4), collapse = "  "), "\n")
    invisible(x)
}
