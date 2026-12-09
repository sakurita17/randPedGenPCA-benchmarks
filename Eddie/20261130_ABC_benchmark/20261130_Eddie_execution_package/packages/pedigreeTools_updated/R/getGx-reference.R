# Reference for the block BLAS implementation. Original getGx() from
# commit 3f1fbc45cb3413ba4f446e17846c6962eaeed40e, renamed for internal use.
getGx_reference <- function(
    M,
    X,
    centred = c("0.5", "observed", "alleleFreq"),
    alleleFreq = NULL,
    epsilon = 0.01,
    blockSize = 1000L,
    na.rm = TRUE) {

    if (inherits(M, "prepared_genotypes")) {
        rule <- if (missing(centred)) {
            if (is.null(alleleFreq)) M$centred else "alleleFreq"
        } else match.arg(centred)
        missing_policy <- if (missing(na.rm)) M$na.rm else na.rm
        return(apply_prepared_gx(M, X, rule, alleleFreq, epsilon, missing_policy))
    }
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
