#' Prepare reusable centered genotype blocks
#'
#' @param M Ordinary, sparse, or file-backed genotype matrix coded 0/1/2 with
#'   no missing genotypes.
#' @param centred Fixed 0.5, observed, or externally supplied allele frequencies.
#' @param alleleFreq Numeric marker frequencies for centred = "alleleFreq".
#' @param blockSize Positive integer number of markers per preparation block.
#' @param na.rm Retained for compatibility. Missing genotypes trigger an error
#'   for either setting. Clean genotype data before PCA.
#' @return A fixed prepared_genotypes snapshot accepted as M by getGx, getHx,
#'   rhpca and hutchH. The object contains all centered blocks in RAM, allele
#'   frequencies, a global denominator, dimensions and IDs; no raw source is retained.
#' @details Preparation validates and centers once. Rebuild when genotypes,
#'   marker order, row IDs or centering change. Each product still scans all
#'   prepared blocks; blocking bounds temporaries, not total persistent cache RAM.
#'   Rebuild older snapshots prepared with \code{na.rm = TRUE} from cleaned genotypes.
#'   Ridge epsilon is applied per product and is not cached.
#'   Internal bindings are locked against accidental modification. Serialization
#'   preserves the prepared snapshot. An observed-frequency snapshot requires
#'   the same observed rule (or its exact supplied frequencies) in downstream calls.
#' @examples
#' M <- matrix(c(0, 1, 2, 2, 1, 0), 3, dimnames = list(letters[1:3], NULL))
#' prepared <- prepareGx(M, blockSize = 1L)
#' getGx(prepared, matrix(1, 3, 1))
#' @export
prepareGx <- function(M, centred = c("0.5", "observed", "alleleFreq"),
                      alleleFreq = NULL, blockSize = 1000L, na.rm = TRUE) {
    if (!is.null(alleleFreq) && missing(centred)) centred <- "alleleFreq"
    centred <- match.arg(centred)
    validate_na_rm(na.rm)
    shape <- dims(M)
    if (is.null(shape$nrow) || is.null(shape$ncol) || shape$nrow < 1L || shape$ncol < 1L)
        stop("M must have at least one individual and one marker.", call. = FALSE)
    ids <- shape$rownames
    if (!is.null(ids) && (anyNA(ids) || any(ids == "") || anyDuplicated(ids)))
        stop("Genotype row IDs must be unique and nonempty.", call. = FALSE)
    if (inherits(M, "prepared_genotypes"))
        stop("M is already prepared; retain that snapshot or prepare the raw source again.", call. = FALSE)
    if (centred == "alleleFreq") {
        if (!is.numeric(alleleFreq) || length(alleleFreq) != shape$ncol)
            stop("alleleFreq must have one numeric frequency per marker.", call. = FALSE)
        p <- alleleFreq
    } else {
        if (!is.null(alleleFreq)) stop("Use centred = 'alleleFreq' with alleleFreq.", call. = FALSE)
        p <- rep(0.5, shape$ncol)
        if (centred == "observed") {
            blockOperation(M, function(block, cols) {
                if (!is.numeric(block)) stop("M must be numeric.", call. = FALSE)
                require_complete_genotypes(block)
                p[cols] <<- colMeans(block) / 2
            }, block_size = blockSize)
        }
    }
    if (anyNA(p) || any(!is.finite(p)) || any(p < 0 | p > 1))
        stop("Allele frequencies must be finite and between zero and one.", call. = FALSE)
    denominator <- if (centred == "0.5") shape$ncol / 2 else 2 * sum(p * (1 - p))
    if (!is.finite(denominator) || denominator <= 0)
        stop("Genomic scaling denominator must be positive.", call. = FALSE)
    blocks <- list()
    blockOperation(M, function(block, cols) {
        if (!is.numeric(block)) stop("M must be numeric.", call. = FALSE)
        blocks[[length(blocks) + 1L]] <<- center_genotype_block(block, p[cols], na.rm = FALSE)
    }, block_size = blockSize)
    cache <- new.env(parent = emptyenv())
    cache$blocks <- blocks
    cache$p <- as.numeric(p)
    cache$denominator <- denominator
    cache$centred <- centred
    cache$na.rm <- na.rm
    cache$complete_genotypes <- TRUE
    cache$shape <- shape
    cache$blockSize <- blockSize
    cache$cache_bytes <- sum(vapply(blocks, function(b) as.numeric(object.size(b)), numeric(1)))
    class(cache) <- "prepared_genotypes"
    lockEnvironment(cache, bindings = TRUE)
    cache
}

#' @export
#' @noRd
dim.prepared_genotypes <- function(x) c(x$shape$nrow, x$shape$ncol)

#' @export
#' @noRd
dimnames.prepared_genotypes <- function(x) list(x$shape$rownames, NULL)

apply_prepared_gx <- function(M, X, centred, alleleFreq, epsilon, na.rm) {
    validate_epsilon(epsilon)
    validate_na_rm(na.rm)
    if (!isTRUE(M$complete_genotypes) && !identical(M$na.rm, FALSE))
        stop("This prepared snapshot may contain imputed genotypes. Rebuild it from cleaned data with prepareGx().",
             call. = FALSE)
    p <- switch(centred, "0.5" = rep(0.5, ncol(M)),
        "observed" = {
            if (M$centred != "observed") stop("Prepare with observed frequencies first.", call. = FALSE)
            M$p
        }, "alleleFreq" = if (is.null(alleleFreq) && M$centred == "alleleFreq") M$p else alleleFreq)
    if (centred != "alleleFreq" && !is.null(alleleFreq))
        stop("Use centred = 'alleleFreq' with alleleFreq.", call. = FALSE)
    if (!is.numeric(p) || !identical(as.numeric(p), M$p))
        stop("Allele frequencies differ from the prepared snapshot; rebuild it.", call. = FALSE)
    if (is.vector(X)) X <- matrix(X, ncol = 1L)
    X <- as.matrix(X)
    if (!is.numeric(X) || nrow(X) != nrow(M) || any(!is.finite(X)))
        stop("X must be finite, numeric, with nrow(M) rows.", call. = FALSE)
    if (!is.null(rownames(X)) && !is.null(rownames(M)) && !identical(rownames(X), rownames(M)))
        stop("RHS IDs must match the prepared genotype order.", call. = FALSE)
    out <- matrix(0, nrow(M), ncol(X), dimnames = list(rownames(M), colnames(X)))
    for (block in M$blocks) out <- out + block %*% crossprod(block, X)
    out / M$denominator + epsilon * X
}
