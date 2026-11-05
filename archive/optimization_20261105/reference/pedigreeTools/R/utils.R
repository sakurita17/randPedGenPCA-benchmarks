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
center_genotype_block <- function(block, p = 0.5, arg = "M") {
    values <- block[!is.na(block)]
    if (any(!(values %in% c(0, 1, 2))))
        stop(arg, " must be coded as 0, 1, or 2, with optional NA values.", call. = FALSE)
    z <- sweep(block, 2L, 2 * p, FUN = "-")
    z[is.na(z)] <- 0
    z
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
# For ordinary matrices one block covers all columns; for file-backed types
# the loop fragments the data into chunks of block_size SNPs to limit RAM use.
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
    nsnp <- ncol(M)
    chunkSize <- if (blockMatrix) min(block_size, nsnp) else nsnp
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

# Implicit A^{-1} X product via the Cholesky factor L of A.
# Solves (L L')^{-1} X = L^{-T} (L^{-1} X) without forming A^{-1} explicitly.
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

# Implicit A22^{-1} x product using the Masuda et al. algorithm.
# Uses the Schur-complement identity to compute the product for genotyped
# individuals only, without forming A22 or its inverse explicitly.
implicitMasuda <- function(x, Li, genotyped) {
    x <- as.matrix(x)

    all_idx <- rownames(Li)
    non_genotyped <- setdiff(all_idx, genotyped)

    if (nrow(x) != length(genotyped)) {
        stop("x must have length(genotyped) rows.")
    }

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

    # Main repeated cost: rebuild A11 and solve A11 w = v.
    Li11 <- Li[, non_genotyped, drop = FALSE]
    A11 <- Matrix::crossprod(Li11)
    w <- as.matrix(Matrix::solve(A11, v))

    sub_matrix[,] <- 0
    sub_matrix[non_genotyped, ] <- w

    # Second full A^{-1} multiply for the correction term.
    tmp <- Matrix::crossprod(Li, Li %*% sub_matrix)
    x <- tmp[genotyped, , drop = FALSE]

    y - x
}
