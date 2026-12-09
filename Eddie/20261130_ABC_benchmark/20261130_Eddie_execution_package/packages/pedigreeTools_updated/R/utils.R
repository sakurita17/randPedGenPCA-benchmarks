# Shared infrastructure -------------------------------------------------------
# Low-level helpers used by genomic.R (getG, getGx, getH, getHx) and
# metafounders.R. Nothing here is metafounder- or gamma-specific.

# Input validators -------------------------------------------------------------

# Check that rownames(M) exist, are character, non-NA, non-empty, and unique.
# Returns the IDs as a character vector.
validate_row_ids <- function(M, arg = "M") {
    ids <- rownames(M)
    if (is.null(ids))
        stop("rownames(", arg, ") must identify individuals.", call. = FALSE)
    ids <- as.character(ids)
    if (anyNA(ids) || any(ids == ""))
        stop("rownames(", arg, ") must not be NA or empty.", call. = FALSE)
    if (anyDuplicated(ids))
        stop("rownames(", arg, ") must be unique.", call. = FALSE)
    ids
}

# Check that epsilon is a single finite positive number (ridge parameter).
validate_epsilon <- function(epsilon) {
    if (!is.numeric(epsilon) || length(epsilon) != 1L || !is.finite(epsilon) || epsilon <= 0)
        stop("epsilon must be a single positive number.", call. = FALSE)
}

# Check that na.rm is exactly TRUE or FALSE (not NA, not a vector).
validate_na_rm <- function(na.rm) {
    if (!is.logical(na.rm) || length(na.rm) != 1L || is.na(na.rm))
        stop("na.rm must be TRUE or FALSE.", call. = FALSE)
}

# Genotype centering -----------------------------------------------------------

# Validate and center a raw genotype block (0/1/2) using allele frequencies p.
# Each column j is shifted by 2*p[j], so the centered value is M - 2p.
# With the default p = 0.5 this reduces to M - 1, i.e. {0->-1, 1->0, 2->+1}.
# Missing genotypes are imputed as 0 (neutral / mean contribution) after centering.
# Used by getGx (genomic.R) and the gamma estimators (metafounders.R).
center_genotype_block <- function(block, p = 0.5, arg = "M", na.rm = TRUE) {
    values <- if (na.rm) block[!is.na(block)] else {
        require_complete_genotypes(block)
        block
    }
    if (any(!(values %in% c(0, 1, 2))))
        stop(arg, " must be coded as 0, 1, or 2, with optional NA values.", call. = FALSE)
    z <- sweep(block, 2L, 2 * p, FUN = "-")
    if (na.rm) z[is.na(z)] <- 0
    z
}

require_complete_genotypes <- function(block) {
    if (anyNA(block))
        stop("M must not contain missing genotypes (NA or NaN). Clean the genotype data before PCA.",
             call. = FALSE)
}

# Block matrix class -----------------------------------------------------------

# Detect whether M is a file-backed matrix (big.matrix or BEDMatrix).
# These types store data on disk and must be read in column chunks.
is_block_matrix <- function(M) {
    inherits(M, "big.matrix") || inherits(M, "BEDMatrix") ||
        (isS4(M) && is(M, "BEDMatrix"))
}

# Constructor for the internal block_genotype_matrix class.
# Wraps a file-backed matrix (source) together with the genotyped individual
# IDs and the total number of SNPs, so both can be passed around together.
block_genotype_matrix <- function(source, genotyped, nsnp) {
    structure(
        list(source = source, genotyped = genotyped, nsnp = nsnp),
        class = "block_genotype_matrix"
    )
}

# Check whether M is a block_genotype_matrix wrapper object.
is_block_genotype_matrix <- function(M) {
    inherits(M, "block_genotype_matrix")
}

# Return nrow, ncol, and rownames of a genotype matrix regardless of type
# (ordinary matrix or block_genotype_matrix wrapper).
# Abstracts away the difference between a plain matrix and a block_genotype_matrix.
dims <- function(Z) {
    if (is_block_genotype_matrix(Z)) {
        list(nrow = length(Z$genotyped), ncol = Z$nsnp, rownames = Z$genotyped)
    } else {
        list(nrow = nrow(Z), ncol = ncol(Z), rownames = rownames(Z))
    }
}

# Block iteration --------------------------------------------------------------

# Apply FUN(block, cols) over column-blocks of a genotype matrix.
# Accepts ordinary matrices, big.matrix, BEDMatrix, and block_genotype_matrix.
# All supported matrix classes use chunks of block_size SNPs to bound
# temporary dense blocks, including ordinary and sparse in-memory matrices.
#
# FUN receives two arguments every call:
#   block — numeric matrix with all individuals and the current chunk of SNPs.
#   cols  — integer vector of column indices of this chunk in the full matrix,
#           used to index into SNP-length vectors (e.g. p[cols], alleleFreq[cols]).
blockOperation <- function(M, FUN, block_size = 1024L) {
    if (is_block_genotype_matrix(M)) {
        M <- M$source
    }
    blockMatrix <- inherits(M, "big.matrix") ||
        inherits(M, "BEDMatrix") ||
        (isS4(M) && is(M, "BEDMatrix"))
    if (!is.numeric(block_size) || length(block_size) != 1L ||
        !is.finite(block_size) || block_size < 1 || block_size != floor(block_size))
        stop("block_size must be a positive finite integer.", call. = FALSE)
    nsnp <- ncol(M)
    if (is.null(nsnp) || nsnp < 1L)
        stop("M must have at least one marker column.", call. = FALSE)
    chunkSize <- min(block_size, nsnp)
    nChunks <- ceiling(nsnp / chunkSize)

    for (curChunk in seq_len(nChunks)) {
        range <- seq(
            ((curChunk - 1L) * chunkSize) + 1L,
            min(curChunk * chunkSize, nsnp)
        )
        block <- M[, range, drop = FALSE]
        if (blockMatrix || (isS4(block) && is(block, "Matrix"))) {
            block <- as.matrix(block)
        }
        FUN(block, range)
    }

    invisible(NULL)
}

# Implicit linear algebra ------------------------------------------------------

# Implicit A X product when Li = inverse(L), A = L L'.
# Solves Li' Y = X followed by Li Z = Y, giving Z = A X.
# Supports both spam and Matrix sparse formats.
# If center = TRUE, columns of X and the result are mean-centered before/after.
oraculumLi <- function(Li, X, center = FALSE) {
    if (center) {
        if (is.array(X)) X <- apply(X, 2, function(col) col - mean(col))
        if (is.vector(X)) X <- cbind(X) - mean(X)
    }

    if (inherits(Li, "spam")) {
        Y <- spam::backsolve(t(Li), X)
        Y <- spam::forwardsolve(Li, Y)
    } else {
        Li <- methods::as(Li, "CsparseMatrix")
        Y <- Matrix::solve(Matrix::t(Li), X)
        Y <- Matrix::solve(Li, Y)
    }

    if (center) {
        if (is.array(Y))  return(apply(Y, 2, function(col) col - mean(col)))
        if (is.vector(Y)) return(Y - mean(Y))
    }

    Y
}

#' Prepare the fixed sparse solve used by the Masuda product
#'
#' @param Li Inverse lower relationship factor, with identical row and column
#'   individual IDs. Ordinary matrices and Matrix objects are accepted.
#' @param genotyped Unique genotyped individual IDs in genotype-row order.
#' @param method Cached direct solve, matrix-free PCG, or exact dependency
#'   reduction followed by a cached direct solve.
#' @param tol Relative true-residual tolerance for PCG.
#' @param maxiter Maximum PCG iterations per right-hand side.
#' @param preconditioner Jacobi diagonal scaling or no preconditioning for PCG.
#' @return A cache bound to the supplied Li and genotyped IDs. Rebuild it when
#'   either changes. No dense relationship matrix or explicit inverse is formed.
#' @details The coefficient matrix is the non-genotyped principal block of
#'   A inverse, not the corresponding block of A. Its factorization is reused
#'   for changing right-hand sides. All-genotyped pedigrees need no factor.
#' @export
prepareMasuda <- function(Li, genotyped, method = c("cholesky", "pcg", "reduced"),
                          tol = 1e-10, maxiter = 1000L,
                          preconditioner = c("jacobi", "none")) {
    started <- proc.time()[["elapsed"]]
    method <- match.arg(method)
    preconditioner <- match.arg(preconditioner)
    if (length(tol) != 1L || !is.finite(tol) || tol <= 0 || tol >= 1)
        stop("tol must be finite and strictly between 0 and 1.", call. = FALSE)
    if (length(maxiter) != 1L || !is.finite(maxiter) || maxiter < 1 ||
        maxiter != floor(maxiter) || maxiter > .Machine$integer.max)
        stop("maxiter must be a positive integer.", call. = FALSE)
    if (!(is.matrix(Li) || is(Li, "Matrix")) || nrow(Li) != ncol(Li))
        stop("Li must be a square matrix or Matrix object.", call. = FALSE)
    all_idx <- rownames(Li)
    if (is.null(all_idx) || anyNA(all_idx) || any(all_idx == "") ||
        anyDuplicated(all_idx) || !identical(all_idx, colnames(Li)))
        stop("Li must have identical, unique, non-missing row and column IDs.", call. = FALSE)
    genotyped <- as.character(genotyped)
    if (anyNA(genotyped) || anyDuplicated(genotyped) ||
        !all(genotyped %in% all_idx))
        stop("genotyped must contain unique IDs present in Li.", call. = FALSE)
    non_genotyped <- setdiff(all_idx, genotyped)
    keep <- if (method == "reduced") masuda_dependency_closure(Li, genotyped) else seq_len(nrow(Li))
    work_Li <- Li[keep, keep, drop = FALSE]
    work_non_genotyped <- setdiff(rownames(work_Li), genotyped)
    factor <- NULL
    L_non_genotyped <- NULL
    inverse_diagonal <- NULL
    if (length(work_non_genotyped) && method == "pcg") {
        L_non_genotyped <- work_Li[, work_non_genotyped, drop = FALSE]
        diagonal <- as.numeric(Matrix::colSums(L_non_genotyped^2))
        if (any(!is.finite(diagonal)) || any(diagonal <= 0))
            stop("PCG requires a positive finite diagonal.", call. = FALSE)
        inverse_diagonal <- if (preconditioner == "jacobi") 1 / diagonal else rep(1, length(diagonal))
    } else if (length(work_non_genotyped)) {
        Li_non_genotyped <- work_Li[, work_non_genotyped, drop = FALSE]
        Ainv11 <- Matrix::crossprod(Li_non_genotyped)
        # Match Matrix's sparse symmetric solve: permuted simplicial LDL'.
        factor <- if (is(Ainv11, "sparseMatrix")) {
            tryCatch(Matrix::Cholesky(Ainv11, perm = TRUE, LDL = TRUE, super = FALSE),
                     error = function(e) Matrix::lu(Ainv11, errSing = TRUE))
        } else Matrix::Cholesky(Ainv11)
    }
    records <- new.env(parent = emptyenv())
    records$calls <- 0L; records$matvec_calls <- 0L; records$history <- list()
    structure(list(Li = Li, genotyped = genotyped,
                   non_genotyped = non_genotyped, factor = factor,
                   work_Li = work_Li, work_non_genotyped = work_non_genotyped,
                   L_non_genotyped = L_non_genotyped, inverse_diagonal = inverse_diagonal,
                   method = method, tol = tol, maxiter = as.integer(maxiter),
                   preconditioner = preconditioner, records = records,
                   preparation_sec = proc.time()[["elapsed"]] - started),
              class = "masuda_cache")
}

validate_masuda_cache <- function(cache, Li, genotyped) {
    if (!inherits(cache, "masuda_cache") ||
        !identical(cache$genotyped, as.character(genotyped)) ||
        !identical(cache$Li, Li))
        stop("Masuda cache does not match Li and genotyped IDs; rebuild it with prepareMasuda().",
             call. = FALSE)
    invisible(NULL)
}

# Implicit A22^{-1} x product using the Masuda et al. algorithm.
# Uses the Schur-complement identity to compute the product for genotyped
# individuals only, without forming A22 or its inverse explicitly.
implicitMasuda <- function(x, Li, genotyped, masuda = NULL) {
    if (!is.matrix(x)) x <- as.matrix(x)

    if (nrow(x) != length(genotyped)) {
        stop("x must have length(genotyped) rows.")
    }
    if (!is.null(masuda)) validate_masuda_cache(masuda, Li, genotyped)
    if (is.null(masuda)) masuda <- prepareMasuda(Li, genotyped)
    Li <- masuda$work_Li
    all_idx <- rownames(Li)
    non_genotyped <- masuda$work_non_genotyped

    sub_matrix <- matrix(
        0,
        nrow = length(all_idx),
        ncol = ncol(x),
        dimnames = list(all_idx, colnames(x))
    )

    sub_matrix[genotyped, ] <- x
    full <- Matrix::crossprod(Li, Li %*% sub_matrix)
    y <- full[genotyped, , drop = FALSE]

    if (length(non_genotyped) == 0L) {
        return(y)
    }

    v <- full[non_genotyped, , drop = FALSE]

    # Ainv11 is the non-genotyped block of A inverse. A prepared cache avoids
    # rebuilding and refactorizing it for each new right-hand side v.
    w <- solve_masuda(masuda, v)

    sub_matrix[,] <- 0
    sub_matrix[non_genotyped, ] <- w

    # Second full A^{-1} multiply for the correction term.
    tmp <- Matrix::crossprod(Li, Li %*% sub_matrix)
    x <- tmp[genotyped, , drop = FALSE]

    y - x
}
