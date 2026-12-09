#' Hutch++ trace estimator for the implicit H matrix
#'
#' Estimates the trace of the implicit H matrix using the Hutch++ algorithm
#' (Meyer, Musco, Musco & Woodruff, 2021), which combines a low-rank sketch
#' with a randomized Hutchinson estimator on the residual.  H is never formed
#' explicitly; all matrix-vector products are evaluated through
#' \code{pedigreeTools::getHx()}.
#'
#' @param X A pedigree object or a pedigree's \eqn{L^{-1}} matrix.  When
#'   \code{X} is already an \eqn{L^{-1}} matrix it must have identical row
#'   and column names.
#' @param M Genotype matrix with one row per genotyped individual.  Row names
#'   are treated as the genotyped IDs.
#' @param centredH Logical.  If \code{TRUE}, applies implicit double-centering
#'   of H before estimating the trace of CHC; otherwise estimates the trace of H.
#'   This is separate from genotype centring via \code{centred}.
#' @param centred Genotype centering method: \code{"0.5"}, \code{"observed"},
#'   or \code{"alleleFreq"}.
#' @param alleleFreq Optional allele frequency vector.  Required when
#'   \code{centred = "alleleFreq"}.
#' @param epsilon Numeric regularization added to the diagonal of G
#'   (default \code{0.01}).
#' @param na.rm Logical.  If \code{TRUE}, missing genotypes are ignored.
#' @param blockSize Markers processed per block (default \code{1000L}).
#' @param gamma Optional metafounder relationship matrix passed to \code{pedigreeTools::getLInv()}.
#' @param genotyped Optional character vector of genotyped IDs.  If \code{NULL},
#'   \code{rownames(M)} is used.
#' @param numVectors Total number of random vectors (must be \eqn{\ge 2}).
#' @param solver Exact dependency reduction followed by cached Cholesky is the
#'   production default for every size. Other options are explicit references.
#' @param solver_tol Relative true-residual PCG tolerance.
#' @param solver_maxiter Maximum PCG iterations per right-hand side.
#' @param solver_preconditioner Jacobi diagonal scaling or none for PCG.
#' @param sketchFrac Allocation parameter strictly between 0 and 1 (default
#'   \code{2/3}). The sketch has s = round(numVectors * sketchFrac / 2)
#'   vectors and the residual has t = numVectors - s. This convention is
#'   preserved; numVectors is not a strict matrix-vector product budget.
#'
#' @details Uses the same implicit H or CHC operator as \code{rhpca}.
#' Rademacher sketch and residual vectors are independent. Pivoted QR removes
#' dependent sketch columns before projecting residual vectors. The estimator
#' is tr(Q'KQ) + tr(G'KG)/t. It makes up to three block operator calls, with
#' s + ncol(Q) + t vector products. A zero-rank sketch contributes zero to the
#' first term. The returned stochastic estimate has no confidence interval;
#' \code{rhpca} validates it before reporting spectral proportions.
#'
#' @return A single numeric: the estimated trace of H or CHC.  Carries attributes
#'   \code{centred} and \code{centredH} recording the settings used.
#'
#' @references
#' Meyer, R. A., Musco, C., Musco, C., & Woodruff, D. P. (2021).
#' Hutch++: Optimal Stochastic Trace Estimation.
#' \emph{SIAM Symposium on Simplicity in Algorithms (SOSA)}, 142–155.
#' \doi{10.1137/1.9781611976496.14}
#'
#' @export
hutchH <- function(
    X,
    M,
    centredH   = FALSE,
    centred    = c("0.5", "observed", "alleleFreq"),
    alleleFreq = NULL,
    epsilon    = 0.01,
    na.rm      = TRUE,
    blockSize  = 1000L,
    gamma      = NULL,
    genotyped  = NULL,
    numVectors = 10,
    sketchFrac = 2 / 3,
    solver = c("reduced", "cholesky", "pcg"), solver_tol = 1e-10,
    solver_maxiter = 1000L, solver_preconditioner = c("jacobi", "none")) {

    centred    <- match.arg(centred)
    numVectors <- as.integer(numVectors)

    if (is.na(numVectors) || numVectors < 2L)
        stop("numVectors must be greater than or equal to 2.", call. = FALSE)
    if (!is.numeric(sketchFrac) || sketchFrac <= 0 || sketchFrac >= 1)
        stop("sketchFrac must be between 0 and 1.", call. = FALSE)

    Li <- if (is(X, "pedigree")) {
        if (is.null(gamma)) pedigreeTools::getLInv(X) else pedigreeTools::getLInv(X, gamma = gamma)
    } else if (is.matrix(X)) {
        Matrix::Matrix(X, sparse = TRUE)
    } else {
        X
    }

    input         <- inputHx(Li = Li, Z = M, genotyped = genotyped)
    nind          <- input$nind

    oracle <- makeHxOperator(input, centredH, centred, alleleFreq,
                             epsilon, na.rm, blockSize, solver, solver_tol,
                             solver_maxiter, solver_preconditioner)
    hutchHxOracle(oracle, nind, numVectors, sketchFrac, centredH, centred)
}

# Apply Hutch++ to an existing fixed operator without creating another cache.
#' @noRd
hutchHxOracle <- function(oracle, nind, numVectors, sketchFrac = 2 / 3,
                           centredH = FALSE, centred = "0.5") {
    numVectors <- as.integer(numVectors)
    if (length(numVectors) != 1L || is.na(numVectors) || numVectors < 2L)
        stop("numVectors must be greater than or equal to 2.", call. = FALSE)
    if (!is.numeric(sketchFrac) || length(sketchFrac) != 1L ||
        !is.finite(sketchFrac) || sketchFrac <= 0 || sketchFrac >= 1)
        stop("sketchFrac must be between 0 and 1.", call. = FALSE)

    dimension      <- length(nind)
    sketchQueries  <- round(numVectors * sketchFrac / 2)
    hutchQueries   <- numVectors - sketchQueries

    if (sketchQueries < 1L || hutchQueries < 1L)
        stop("numVectors and sketchFrac must leave at least one vector per Hutch++ step.",
             call. = FALSE)

    S <- matrix(
        sample(c(-1L, 1L), size = dimension * sketchQueries, replace = TRUE),
        nrow = dimension,
        ncol = sketchQueries
    )
    rownames(S) <- nind
    HS <- oracle(S)
    Q <- orthHx(HS, centredH)

    G <- matrix(
        sample(c(-1L, 1L), size = dimension * hutchQueries, replace = TRUE),
        nrow = dimension,
        ncol = hutchQueries
    )
    rownames(G) <- nind
    G <- G - Q %*% crossprod(Q, G)

    HQ <- oracle(Q)
    HG <- oracle(G)

    trace_est <- sum(Q * HQ) +
        sum(G * HG) / hutchQueries

    attr(trace_est, "centred")  <- centred
    attr(trace_est, "centredH") <- centredH
    trace_est
}

