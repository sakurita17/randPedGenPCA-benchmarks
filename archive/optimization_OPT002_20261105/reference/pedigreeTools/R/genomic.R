#' Genomic Relationship Matrix Using VanRaden Methods 1 and 2
#'
#' Compute the genomic relationship matrix \eqn{G} from a genotype matrix coded
#' as 0, 1, or 2 copies of a reference allele using VanRaden (2008).
#'
#' @param M Numeric matrix, \code{big.matrix}, or
#'   \code{BEDMatrix} with individuals in rows and markers in columns, coded as
#'   0, 1, or 2.
#' @param alleleFreq Optional numeric vector with one allele frequency per
#'   marker. When supplied, markers are centered using these frequencies.
#' @param centred Character string indicating how markers are centered.
#'   \code{"0.5"} centers each marker at 0.5, \code{"observed"} uses the
#'   observed allele frequencies \code{colMeans(M) / 2}, and
#'   \code{"alleleFreq"} uses the vector supplied in \code{alleleFreq}.
#' @param method Character string indicating whether to use VanRaden method 1
#'   (\code{"VR1"}) or method 2 (\code{"VR2"}).
#' @param epsilon Positive ridge value added to the diagonal of \eqn{G}.
#'   Defaults to \code{0.01}.
#' @param blockSize Number of marker columns processed per block. Only
#'   relevant for file-backed matrices (\code{big.matrix}, \code{BEDMatrix});
#'   ignored for ordinary in-memory matrices.
#'
#' @details
#' The function first chooses allele frequencies \eqn{p} and centers the
#' genotype matrix as \eqn{Z = M - 2p}. With \code{method = "VR1"}, all markers
#' share the same global denominator \eqn{2 \sum p_i (1 - p_i)}. With
#' \code{method = "VR2"}, each marker is standardized by its expected variance
#' through weights \eqn{1 / [2 p_i (1 - p_i)]} before averaging across markers.
#' If row names are present, they are expected to be character and are copied to
#' the output matrix. \code{getG()} currently requires complete genotypes and stops
#' if \code{M} contains \code{NA}.
#'
#' @return A dense numeric matrix with the genomic relationship coefficients.
#' @references VanRaden, P. M. (2008). Efficient Methods to Compute Genomic
#'   Predictions. \emph{Journal of Dairy Science}, 91(11), 4414-4423.
#'
#' @export
#' 
#' 
#' 
getG <- function(
    M,
    centred = c("0.5", "observed", "alleleFreq"),
    alleleFreq = NULL,
    method = c("VR1", "VR2"),
    epsilon = 0.01,
    blockSize = 1000L) {

    centred_missing <- missing(centred)

    method <- match.arg(method)
    
    if (!is.null(alleleFreq) && !is.numeric(alleleFreq)) {
        stop("alleleFreq must be NULL or a numeric vector.")
    }
    if (!is.null(alleleFreq) && centred_missing) {
        centred <- "alleleFreq"
    }
    centred <- match.arg(centred)
    if (centred == "alleleFreq" && is.null(alleleFreq)) {
        stop("alleleFreq must be supplied when centred = 'alleleFreq'.")
    }
    if (centred != "alleleFreq" && !is.null(alleleFreq)) {
        stop("centred must be 'alleleFreq' when alleleFreq is supplied.")
    }

    blockMatrix <- is_block_matrix(M)

    if (!blockMatrix && !is.numeric(M)) {
        stop("M must be a numeric matrix, big.matrix, or BEDMatrix.")
    }
    if (!is.numeric(epsilon) || length(epsilon) != 1L || is.na(epsilon) || epsilon <= 0) {
        stop("epsilon must be a single positive numeric value.")
    }

    genotyped <- rownames(M)
    if (!is.null(genotyped)) {
        genotyped <- as.character(genotyped)
        if (anyNA(genotyped) || any(genotyped == "")) {
            stop("rownames(M) must not contain NA or empty values.")
        }
        if (anyDuplicated(genotyped)) {
            stop("rownames(M) must be unique.")
        }
    }
    nsnp <- ncol(M)

    blockOperation(M, function(block, cols) {
        if (anyNA(block)) {
            stop("M must not contain NA values.")
        }
        if (any(!(block %in% c(0, 1, 2)))) {
            stop("M must be coded as 0, 1, or 2.")
        }
    }, block_size = blockSize)

    # -------------------------
    # Step 1: choose allele frequencies
    # -------------------------
    if (centred == "observed") {
        p <- numeric(nsnp)
        blockOperation(M, function(block, cols) {
            p[cols] <<- colMeans(block) / 2
        }, block_size = blockSize)
    } else if (centred == "0.5") {
        p <- rep(0.5, nsnp)
    } else {
        if (length(alleleFreq) != nsnp) {
            stop("alleleFreq must have length nsnp.")
        }
        p <- alleleFreq
    }

    if (anyNA(p) || any(p < 0 | p > 1)) {
        stop("alleleFreq values must be between 0 and 1.")
    }

    # -------------------------
    # Step 2: initialize G
    # -------------------------
    G <- matrix(0, nrow = nrow(M), ncol = nrow(M))

    # -------------------------
    # Step 3: accumulate G by blocks
    # -------------------------
    if (method == "VR1") {
        denominator <- 2 * sum(p * (1 - p))
        if (!is.finite(denominator) || denominator <= 0) {
            stop("VR1 requires a positive scaling denominator.")
        }

        blockOperation(M, function(block, cols) {
            z_block <- sweep(block, 2L, 2 * p[cols], FUN = "-")
            G <<- G + tcrossprod(z_block)
        }, block_size = blockSize)
        G <- G / denominator
    } else {
        if (any(p <= 0 | p >= 1)) {
            stop("VR2 requires allele frequencies strictly between 0 and 1.")
        }

        marker_weights <- 1 / (2 * p * (1 - p))
        blockOperation(M, function(block, cols) {
            z_block <- sweep(block, 2L, 2 * p[cols], FUN = "-")
            weighted_z <- sweep(z_block, 2L, sqrt(marker_weights[cols]), FUN = "*")
            G <<- G + tcrossprod(weighted_z)
        }, block_size = blockSize)
        G <- G / nsnp
    }

    # -------------------------
    # Step 4: add ridge and labels
    # -------------------------
    diag(G) <- diag(G) + epsilon
    dimnames(G) <- list(genotyped, genotyped)

    G
}


#' Implicit Genomic Matrix-Vector Product
#'
#' Compute \eqn{G \cdot X + \epsilon X} without forming \eqn{G} explicitly,
#' by accumulating \eqn{Z_{\text{block}} Z_{\text{block}}' X} over marker blocks.
#' Used internally by \code{\link{getHx}}.
#'
#' @param M Genotype matrix or \code{block_genotype_matrix} object with
#'   individuals in rows and markers in columns, coded as 0, 1, or 2.
#' @param X Numeric matrix with the same number of rows as \code{M}.
#' @param centred Centering rule: \code{"0.5"} (metafounder base),
#'   \code{"observed"} (sample allele frequencies), or \code{"alleleFreq"}
#'   (externally supplied frequencies via \code{alleleFreq}).
#' @param alleleFreq Optional numeric vector with one allele frequency per
#'   marker. Required when \code{centred = "alleleFreq"}.
#' @param epsilon Ridge added to the diagonal before returning.
#' @param blockSize Number of marker columns processed per block.
#' @param na.rm If \code{FALSE}, missing genotypes trigger an error.
#'
#' @return Numeric matrix of the same dimensions as \code{X}.
#' @keywords internal
#' @export
getGx <- function(
    M,
    X,
    centred = c("0.5", "observed", "alleleFreq"),
    alleleFreq = NULL,
    epsilon = 0.01,
    blockSize = 1000L,
    na.rm = TRUE) {

    centred_missing <- missing(centred)

    if (!is.null(alleleFreq) && !is.numeric(alleleFreq)) {
        stop("alleleFreq must be NULL or a numeric vector.", call. = FALSE)
    }
    if (!is.null(alleleFreq) && centred_missing) {
        centred <- "alleleFreq"
    }
    centred <- match.arg(centred)
    if (centred == "alleleFreq" && is.null(alleleFreq)) {
        stop("alleleFreq must be supplied when centred = 'alleleFreq'.", call. = FALSE)
    }
    if (centred != "alleleFreq" && !is.null(alleleFreq)) {
        stop("centred must be 'alleleFreq' when alleleFreq is supplied.", call. = FALSE)
    }

    validate_epsilon(epsilon)
    validate_na_rm(na.rm)
    if (is.vector(X)) {
        X <- matrix(X, ncol = 1)
    }
    X <- as.matrix(X)
    zdim <- dims(M)
    ngeno     <- zdim$nrow
    nsnp      <- zdim$ncol
    geno_ids  <- zdim$rownames

    if (ngeno != nrow(X)) {
        stop("nrow(M) must match nrow(X).", call. = FALSE)
    }

    p <- if (identical(centred, "0.5")) {
        # Legarra/metafounders use a fixed conceptual base p = 0.5:
        # Z = M - 1 and G = 2ZZ'/k. This preserves historical divergence and
        # is the only centering used by Gamma estimation.
        rep(0.5, nsnp)
    } else if (identical(centred, "alleleFreq")) {
        if (length(alleleFreq) != nsnp) {
            stop("alleleFreq must have length equal to the number of markers.", call. = FALSE)
        }
        alleleFreq
    } else {
        # Exploratory genomic PCA can instead recenter on the observed sample:
        # Z = M - 2p and G = ZZ' / (2 * sum(p * (1 - p))).
        p_observed <- numeric(nsnp)
        add_frequency <- function(M_block, cols) {
            if (!is.numeric(M_block)) {
                stop("M must be numeric and coded as 0, 1, or 2, with optional NA values.", call. = FALSE)
            }
            if (!na.rm && anyNA(M_block)) {
                stop("M must not contain NA values when na.rm = FALSE.", call. = FALSE)
            }
            values <- M_block[!is.na(M_block)]
            if (length(values) > 0L && any(!(values %in% c(0, 1, 2)))) {
                stop("M must be coded as 0, 1, or 2, with optional NA values.", call. = FALSE)
            }
            p_observed[cols] <<- colMeans(M_block, na.rm = na.rm) / 2
        }
        blockOperation(M, add_frequency, block_size = blockSize)
        p_observed
    }

    if (anyNA(p) || any(!is.finite(p))) {
        stop("Allele frequencies contain NA or non-finite values.", call. = FALSE)
    }
    if (any(p < 0 | p > 1)) {
        stop("Allele frequencies must be between 0 and 1.", call. = FALSE)
    }
    # TODO: VanRaden (2008) / Aguilar et al. (2011) scale each animal by its
    # own k_i = 2 * sum_{j not missing for i} p_j(1-p_j), since the set of
    # non-missing loci differs per individual. Here we zero-impute centered
    # values (center_genotype_block) and divide by a single global
    # denominator computed as if no genotype were missing, which can bias
    # Gx for individuals with many NAs. Not yet decided how to handle this
    # (per-individual k vector vs. current global denominator).
    denominator <- if (identical(centred, "0.5")) {
        nsnp / 2
    } else {
        2 * sum(p * (1 - p))
    }
    if (!is.finite(denominator) || denominator <= 0) {
        stop("getGx requires a positive scaling denominator.", call. = FALSE)
    }

    out <- matrix(
        0,
        nrow = ngeno,
        ncol = ncol(X),
        dimnames = list(geno_ids, colnames(X))
    )

    add_block <- function(M_block, cols) {
        if (!is.numeric(M_block)) {
            stop("M must be numeric and coded as 0, 1, or 2, with optional NA values.", call. = FALSE)
        }
        if (!na.rm && anyNA(M_block)) {
            stop("M must not contain NA values when na.rm = FALSE.", call. = FALSE)
        }
        Z_block <- center_genotype_block(M_block, p[cols])
        out <<- out + Z_block %*% crossprod(Z_block, X)
    }
    blockOperation(M, add_block, block_size = blockSize)

    out / denominator + epsilon * X
}

#' Combined Pedigree and Genomic Relationship Matrix
#'
#' Build the explicit single-step relationship matrix \eqn{H} from a pedigree
#' relationship matrix \eqn{A} and a genomic relationship matrix \eqn{G}.
#'
#' @param ped A \code{\link{pedigree}} object.
#' @param M Numeric genotype matrix with genotyped individuals in rows and
#'   markers in columns, coded as 0, 1, or 2. \code{rownames(M)} must identify
#'   individuals present in \code{ped}.
#' @param gamma Optional metafounder relationship matrix passed to
#'   \code{getA()}.
#' @param centred Character string passed to \code{getG()}.
#' @param alleleFreq Optional numeric vector passed to \code{getG()} when
#'   \code{centred = "alleleFreq"}.
#' @param epsilon Positive ridge value added to the diagonal of \eqn{G}.
#'
#' @details
#' \code{getH()} always computes \eqn{G} with VanRaden method 1 by calling
#' \code{getG(..., method = "VR1")}. The explicit matrix is
#' \deqn{H = A + A_{.2} A_{22}^{-1} (G - A_{22}) A_{22}^{-1} A_{2.}.}
#'
#' @return A dense numeric matrix with row and column names matching
#'   \code{ped@label}.
#' @export
getH <- function(
    ped,
    M,
    gamma = NULL,
    centred = c("0.5", "observed", "alleleFreq"),
    alleleFreq = NULL,
    epsilon = 0.01) {

    stopifnot(is(ped, "pedigree"))
    centred <- match.arg(centred)

    if (is.null(M)) {
        stop("M must be provided.", call. = FALSE)
    }
    genotyped <- validate_row_ids(M, "M")
    if (!all(genotyped %in% ped@label)) {
        missing_ids <- genotyped[!genotyped %in% ped@label]
        stop(
            "All rownames(M) must be present in ped@label. Unknown IDs: ",
            paste(missing_ids, collapse = ", "),
            call. = FALSE
        )
    }

    A <- as.matrix(getA(ped = ped, gamma = gamma))
    A22 <- A[genotyped, genotyped, drop = FALSE]
    G <- getG(
        M = M,
        centred = centred,
        alleleFreq = alleleFreq,
        method = "VR1",
        epsilon = epsilon
    )
    G <- G[genotyped, genotyped, drop = FALSE]

    A22_inv <- solve(A22)
    H <- A +
        A[, genotyped, drop = FALSE] %*%
        A22_inv %*%
        (G - A22) %*%
        A22_inv %*%
        A[genotyped, , drop = FALSE]

    H <- as.matrix(Matrix::forceSymmetric(H, uplo = "U"))
    dimnames(H) <- list(ped@label, ped@label)
    H
}

#' Implicit Single-Step Matrix-Vector Product
#'
#' Compute \eqn{H \cdot X} without forming \eqn{H} explicitly, using the
#' Woodbury identity via \code{\link{getGx}} and \code{implicitMasuda}.
#' Used internally by \code{\link{getGammaL}}.
#'
#' @param Li Lower-triangular Cholesky factor of \eqn{A^{-1}} (sparse matrix).
#' @param M Genotype matrix or \code{block_genotype_matrix} object.
#' @param X Numeric matrix with \code{nrow(Li)} rows.
#' @param genotyped Character vector of genotyped individual IDs.
#' @param non_genotyped Character vector of non-genotyped individual IDs.
#' @param epsilon Ridge passed to \code{\link{getGx}}.
#' @param blockSize Number of marker columns processed per block.
#' @param centred Centering rule passed to \code{\link{getGx}}.
#' @param alleleFreq Optional numeric vector passed to \code{\link{getGx}}
#'   when \code{centred = "alleleFreq"}.
#' @param na.rm Passed to \code{\link{getGx}}.
#' @param masuda Optional cache from \code{\link{prepareMasuda}} for the same
#'   Li and genotyped IDs. Reuse across calls with fixed inputs. If NULL, one
#'   cache is prepared for the two Masuda products in this call.
#'
#' @return Numeric matrix of the same dimensions as \code{X}.
#' @keywords internal
#' @export
getHx <- function(
    Li,
    M,
    X,
    genotyped,
    non_genotyped,
    centred = c("0.5", "observed", "alleleFreq"),
    alleleFreq = NULL,
    epsilon = 0.01,
    blockSize = 1000L,
    na.rm = TRUE,
    masuda = NULL) {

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
        stop("rownames(X) must be identical to rownames(Li).", call. = FALSE)
    }

    n <- nrow(Li)
    numVectors <- ncol(X)

    if (is.null(masuda)) masuda <- prepareMasuda(Li, genotyped)
    validate_masuda_cache(masuda, Li, genotyped)

    AX <- oraculumLi(Li, X)
    Z1 <- AX[non_genotyped, , drop = FALSE]
    Z2 <- AX[genotyped, , drop = FALSE]

    A22inv_Z2 <- implicitMasuda(Z2, Li, genotyped, masuda = masuda)
    Y2 <- getGx(
        M = M,
        X = A22inv_Z2,
        epsilon = epsilon,
        blockSize = blockSize,
        centred = centred,
        alleleFreq = alleleFreq,
        na.rm = na.rm
    )
    D2 <- Y2 - Z2

    A22inv_D2 <- implicitMasuda(D2, Li, genotyped, masuda = masuda)
    tmp <- matrix(
        0,
        nrow = n,
        ncol = numVectors,
        dimnames = list(rownames(Li), colnames(X))
    )
    tmp[genotyped, ] <- as.matrix(A22inv_D2)

    A_tmp <- oraculumLi(Li, tmp)
    D1 <- A_tmp[non_genotyped, , drop = FALSE]

    HX <- matrix(
        0,
        nrow = n,
        ncol = numVectors,
        dimnames = list(rownames(Li), colnames(X))
    )
    HX[non_genotyped, ] <- as.matrix(Z1 + D1)
    HX[genotyped, ] <- as.matrix(Y2)
    HX
}

# TODO: Agregar de output?? vsf?
