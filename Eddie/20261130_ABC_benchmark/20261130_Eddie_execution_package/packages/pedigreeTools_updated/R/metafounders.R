# Gamma internals -------------------------------------------------------------
# Internal helpers used exclusively by the Legarra and Garcia-Baccino gamma
# estimators below. None of these are exported.
# log|A22| via the Schur-complement determinant identity.
# Used in logLikeGamma (multiple-MF path).


logdetA22FromLi <- function(Li, genotyped, non_genotyped) {
    Ainv <- Matrix::crossprod(Li)
    logdet_Ainv <- 2 * sum(log(abs(Matrix::diag(Li))))

    if (length(non_genotyped) == 0L) {
        return(-logdet_Ainv)
    }

    Ainv11 <- Ainv[non_genotyped, non_genotyped, drop = FALSE]
    logdet_Ainv11 <- as.numeric(
        Matrix::determinant(Ainv11, logarithm = TRUE)$modulus
    )

    -logdet_Ainv + logdet_Ainv11
}

# log|A22| via L^{-1} column extraction.
# Used in realRoots (single-MF path).
logdetBlockA22FromLi <- function(Li, genotyped) {
    if (is.null(rownames(Li)) || is.null(colnames(Li))) {
        stop("Li must have rownames and colnames corresponding to individual IDs.")
    }

    all_ids <- rownames(Li)
    genotyped <- as.character(genotyped)
    if (length(genotyped) < 1L) {
        stop("genotyped must contain at least one ID.")
    }
    if (!all(genotyped %in% all_ids)) {
        missing_ids <- genotyped[!genotyped %in% all_ids]
        stop("Some genotyped are not present: ", paste(missing_ids, collapse = ", "))
    }
    non_genotyped <- setdiff(all_ids, genotyped)

    Li_diag <- as.numeric(Matrix::diag(Li))
    if (any(!is.finite(Li_diag)) || any(Li_diag <= 0)) {
        stop("Li must have a finite positive diagonal.")
    }
    logdet_Ainv <- 2 * sum(log(Li_diag))

    if (length(non_genotyped) == 0L) {
        return(-logdet_Ainv)
    }

    Li11 <- Li[, non_genotyped, drop = FALSE]
    A11 <- Matrix::crossprod(Li11)
    det_A11 <- determinant(A11, logarithm = TRUE)
    if (det_A11$sign <= 0) {
        stop("The non-genotyped precision block is not positive definite.")
    }

    -logdet_Ainv + as.numeric(det_A11$modulus)
}

# Log-likelihood of gamma given pedigree (Li) and genotype matrix (Z).
# Z must be pre-centered (M-1) for regular matrices, or a block_genotype_matrix
# object with raw 0/1/2 genotypes (centering is applied per block in that case).
logLikeGamma <- function(Li, Z, genotyped,
                         method = c("byMarker", "byIndividual"),
                         epsilon = 0.01,
                         blockSize = 1000L) {
    method <- match.arg(method)
    validate_epsilon(epsilon)

    nind <- validate_row_ids(Li, "Li")
    if (is.null(colnames(Li)) || !identical(as.character(colnames(Li)), nind))
        stop("Li must have identical rownames and colnames.", call. = FALSE)
    missing_idx <- genotyped[!genotyped %in% nind]
    if (length(missing_idx) > 0L)
        stop("Some genotyped IDs are not present in Li: ",
             paste(missing_idx, collapse = ", "), call. = FALSE)
    non_genotyped <- setdiff(nind, genotyped)
    is_block_Z    <- is_block_genotype_matrix(Z)
    nsnp         <- dims(Z)$ncol
    ngeno        <- length(genotyped)

    logdetA22 <- logdetA22FromLi(
        Li = Li,
        genotyped = genotyped,
        non_genotyped = non_genotyped
    )

    if (method == "byMarker") {
        mAm <- 0
        add_marker <- function(Z_block, cols) {
            # Block-backed inputs arrive as raw 0/1/2; pre-centered matrix arrives
            # as M-1 already (see getGammaMultipleLegarra). Center only when raw.
            if (is_block_Z) Z_block <- center_genotype_block(Z_block, arg = "M")
            A22inv_Z <- implicitMasuda(x = Z_block, Li = Li, genotyped = genotyped)
            mAm <<- mAm + sum(Z_block * A22inv_Z)
        }
        blockOperation(Z, add_marker, block_size = blockSize)
        return(as.numeric(-(nsnp / 2) * logdetA22 - mAm))
    }

    G <- matrix(0, nrow = ngeno, ncol = ngeno,
                dimnames = list(genotyped, genotyped))
    add_g <- function(Z_block, cols) {
        if (is_block_Z) Z_block <- center_genotype_block(Z_block, arg = "M")
        G <<- G + tcrossprod(Z_block)
    }
    blockOperation(Z, add_g, block_size = blockSize)

    G <- G / (nsnp / 2)
    diag(G) <- diag(G) + epsilon
    A22inv_G <- implicitMasuda(x = G, Li = Li, genotyped = genotyped)
    trAG <- sum(diag(A22inv_G))

    as.numeric(-(nsnp / 2) * logdetA22 - (nsnp / 2) * trAG)
}

# Garcia-Baccino estimator: estimate Gamma from per-metafounder allele
# frequencies, then apply the (8/m) * (p - 0.5)(p - 0.5)' formula.
garciaBaccinoNaive <- function(M, metMatch) {
    if (nrow(M) < 1L) {
        stop("M must contain at least one individual row.")
    }

    nsnp <- ncol(M)
    matrix_ids <- validate_row_ids(M, "M")

    if (is.null(metMatch)) {
        stop("metMatch must be provided.")
    }
    if (length(metMatch) < 1L) {
        stop("metMatch must contain at least one metafounder assignment.")
    }
    metMatch_ids <- names(metMatch)
    if (is.null(metMatch_ids) || anyNA(metMatch_ids) || any(metMatch_ids == "")) {
        stop("metMatch must be a named vector whose names match rownames(M).")
    }
    if (anyDuplicated(metMatch_ids)) {
        stop("names(metMatch) must be unique.")
    }
    ids_not_in_matrix <- setdiff(metMatch_ids, matrix_ids)
    if (length(ids_not_in_matrix) > 0L) {
        stop(
            "All IDs in metMatch must be present in rownames(M). Unknown IDs: ",
            paste(ids_not_in_matrix, collapse = ", "),
            "."
        )
    }
    ids_without_metafounder <- setdiff(matrix_ids, metMatch_ids)
    if (length(ids_without_metafounder) > 0L) {
        stop(
            "metMatch must include one metafounder assignment for each row of M. Missing IDs: ",
            paste(ids_without_metafounder, collapse = ", "),
            "."
        )
    }
    metMatch <- as.character(metMatch[matrix_ids])
    if (anyNA(metMatch) || any(metMatch == "")) {
        stop("metMatch must not contain NA or empty metafounder assignments.")
    }
    metafounders <- unique(metMatch)

    # For each metafounder, estimate marker allele frequencies by averaging the
    # genotypes of the individuals assigned to that metafounder.
    alleleFrequencies <- matrix(NA_real_, nrow = length(metafounders), ncol = nsnp)
    for (metafounder_idx in seq_along(metafounders)) {
        idx <- which(metMatch == metafounders[metafounder_idx])
        blockOperation(M, function(block, cols) {
            alleleFrequencies[metafounder_idx, cols] <<-
                colMeans(block[idx, , drop = FALSE], na.rm = TRUE) / 2
        })
    }

    if (any(!is.finite(alleleFrequencies))) {
        stop("Non-finite metafounder frequencies detected. Check for empty groups or markers with only missing values.")
    }

    rownames(alleleFrequencies) <- metafounders
    colnames(alleleFrequencies) <- colnames(M)

    # Garcia-Baccino works with allele frequencies centered at the conceptual
    # base p = 0.5. This quantity is analogous to the metafounder "Z" term,
    # but on the allele-frequency scale: pCentered = p - 0.5 = (2p - 1) / 2.
    pCentered <- alleleFrequencies - 0.5
    Gamma <- (8 / nsnp) * tcrossprod(pCentered)

    list(
        gamma = Gamma,
        alleleFrequencies = alleleFrequencies,
        pCentered = pCentered,
        frequencies = alleleFrequencies,
        alleFrequency = pCentered,
        metafounders = metafounders,
        estimator = "naive"
    )
}

# Find the exact ML roots of the single-metafounder cubic equation (Legarra).
realRoots <- function(Li, genotyped, Z, nsnp, lower = 0, upper = 1) {
    ngeno <- length(genotyped)
    ones_vec <- matrix(1, nrow = ngeno, ncol = 1)
    A22inv_1 <- implicitMasuda(ones_vec, Li, genotyped)

    a <- sum(A22inv_1)
    qprime <- as.numeric(A22inv_1[, 1])
    logdetA22 <- logdetBlockA22FromLi(Li, genotyped)

    quad_sum <- 0
    t_sum_sq <- 0

    if (inherits(Z, "legarra_Z_centered")) {
        blockOperation(Z$source, function(Z_block, cols) {
            Z_block[is.na(Z_block)] <- 0
            rownames(Z_block) <- Z$genotyped
            A22inv_Z_block <- implicitMasuda(Z_block, Li, genotyped)
            quad_sum <<- quad_sum + sum(Z_block * A22inv_Z_block)
            t_block <- as.numeric(crossprod(qprime, Z_block))
            t_sum_sq <<- t_sum_sq + sum(t_block^2)
        })
    } else if (is_block_genotype_matrix(Z)) {
        blockOperation(Z$source, function(Z_block, cols) {
            Z_block <- center_genotype_block(Z_block, arg = "M")
            rownames(Z_block) <- Z$genotyped
            A22inv_Z_block <- implicitMasuda(Z_block, Li, genotyped)
            quad_sum <<- quad_sum + sum(Z_block * A22inv_Z_block)
            t_block <- as.numeric(crossprod(qprime, Z_block))
            t_sum_sq <<- t_sum_sq + sum(t_block^2)
        })
    } else {
        A22inv_Z_block <- implicitMasuda(Z, Li, genotyped)
        quad_sum <- quad_sum + sum(Z * A22inv_Z_block)
        t_block <- as.numeric(crossprod(qprime, Z))
        t_sum_sq <- t_sum_sq + sum(t_block^2)
    }

    b <- (2 / nsnp) * quad_sum
    c <- (2 / nsnp) * t_sum_sq

    e3 <- -ngeno * (-1/2 + a)^2 / 2
    e2 <- ngeno * (((-3/2 + a) + a - b * (-1/2 + a) + c) * (-1/2 + a))
    e1 <- (ngeno - 1) * (-3/2 + 2 * a) - (-1 + 2 * a) * (-3/2 + a + b)
    e0 <- ngeno - 2 * a - b + 2 * c

    sLogLikeGamma <- function(gamma_value) {
        denom1 <- 1 - gamma_value / 2
        denom2 <- 1 - gamma_value / 2 + gamma_value * a

        -(nsnp / 2) * logdetA22 -
            (nsnp / 2) * (ngeno - 1) * log(denom1) -
            (nsnp / 2) * log(denom2) -
            (nsnp / 2) * b / denom1 +
            (nsnp / 2) * c * gamma_value / (denom1 * denom2)
    }

    roots <- polyroot(c(e0, e1, e2, e3))

    # polyroot returns complex values; roots with tiny imaginary parts are
    # numerical real roots.
    real_roots <- sort(Re(roots[abs(Im(roots)) < 1e-8]))

    # Roots inside the parametric interval are the exact ML estimates. If all
    # real roots are outside, Legarra's single-MF solution is at the boundary.
    admissible_roots <- real_roots[real_roots >= lower & real_roots <= upper]
    values <- if (length(admissible_roots) == 0L) c(lower, upper) else admissible_roots
    logLik <- vapply(values, sLogLikeGamma, numeric(1))
    selected <- which.max(logLik)

    list(
        gamma = values[selected],
        logLik = logLik[selected],
        real_roots = real_roots,
        admissible_roots = admissible_roots
    )
}


# Legarra ---------------------------------------------------------------------

getGammaSingleLegarra <- function(Li, Z, genotyped,
                                  interval = c(0, 1)) {
    nsnp <- if (is_block_genotype_matrix(Z) || inherits(Z, "legarra_Z_centered")) Z$nsnp else ncol(Z)
    exactMl <- realRoots(
        Li = Li,
        genotyped = genotyped,
        Z = Z,
        nsnp = nsnp,
        lower = interval[1],
        upper = interval[2]
    )
    list(
        gamma = exactMl$gamma,
        logLik = exactMl$logLik
    )
}

getGammaMultipleLegarra <- function(ped,
                                    M,
                                    nmf,
                                    epsilon = 0.01,
                                    tol = 1e-6,
                                    maxit = 100,
                                    blockSize = 1000L,
                                    computeLogLik = TRUE,
                                    verbose = FALSE,
                                    likelihood = c("byMarker", "byIndividual"),
                                    start = NULL) {

    stopifnot(is(ped, "pedigree"))
    likelihood <- match.arg(likelihood)
    validate_epsilon(epsilon)

    if (!is.numeric(nmf) ||
        length(nmf) != 1L ||
        is.na(nmf) ||
        nmf < 1 ||
        nmf != as.integer(nmf)) {
        stop("nmf must be a positive integer.", call. = FALSE)
    }

    nmf <- as.integer(nmf)
    mf <- ped@label[seq_len(nmf)]

    if (is.null(start)) {
        Gamma <- diag(0.1, nmf)
    } else {
        Gamma <- as.matrix(start)
        if (!is.numeric(Gamma) || !all(is.finite(Gamma))) {
            stop("control$start must be a finite numeric matrix.", call. = FALSE)
        }
        if (!identical(dim(Gamma), c(nmf, nmf))) {
            stop("control$start must be an nmf by nmf matrix.", call. = FALSE)
        }
        if (!isTRUE(all.equal(Gamma, t(Gamma), tolerance = 1e-10))) {
            stop("control$start must be symmetric.", call. = FALSE)
        }
        if (min(eigen(Gamma, symmetric = TRUE, only.values = TRUE)$values) < -1e-10) {
            stop("control$start must be positive semidefinite.", call. = FALSE)
        }
    }
    rownames(Gamma) <- mf
    colnames(Gamma) <- mf

    genotyped <- if (is_block_genotype_matrix(M)) M$genotyped else rownames(M)

    Li0 <- relfactorInv(ped = ped, gamma = Gamma)

    nind <- validate_row_ids(Li0, "Li")
    if (is.null(colnames(Li0)) || !identical(as.character(colnames(Li0)), nind))
        stop("Li must have identical rownames and colnames.", call. = FALSE)
    missing_idx <- genotyped[!genotyped %in% nind]
    if (length(missing_idx) > 0L)
        stop("Some genotyped IDs are not present in Li: ",
             paste(missing_idx, collapse = ", "), call. = FALSE)
    non_genotyped <- setdiff(nind, genotyped)

    Xmf <- matrix(
        0,
        nrow = length(nind),
        ncol = nmf,
        dimnames = list(nind, mf)
    )
    Xmf[cbind(mf, mf)] <- 1

    diff <- Inf
    for (it in seq_len(maxit)) {
        Li <- relfactorInv(ped = ped, gamma = Gamma)

        HX <- getHx(
            Li = Li,
            M = M,
            X = Xmf,
            genotyped = genotyped,
            non_genotyped = non_genotyped,
            # Legarra/metafounder Gamma is defined from the fixed base coding
            # Z = M - 1, i.e. centred = "0.5". The observed-sample
            # centering is reserved for exploratory PCA/Hutch calculations.
            centred = "0.5",
            epsilon = epsilon,
            blockSize = blockSize
        )
        Gamma_new <- as.matrix(HX[mf, mf, drop = FALSE])
        Gamma_new <- as.matrix(Matrix::forceSymmetric(Gamma_new, uplo = "U"))
        rownames(Gamma_new) <- mf
        colnames(Gamma_new) <- mf

        denom <- sqrt(sum(Gamma_new^2))
        diff <- if (denom > 0) sqrt(sum((Gamma_new - Gamma)^2)) / denom else 0

        if (verbose) {
            message("Iteration ", it, " | diff = ", signif(diff, 5))
        }

        Gamma <- Gamma_new

        if (diff < tol) break
    }

    Z_legarra <- M
    if (!is_block_genotype_matrix(M)) {
        Z_legarra <- M - 1
        Z_legarra[is.na(Z_legarra)] <- 0
        rownames(Z_legarra) <- genotyped
    }

    list(
        gamma = Gamma,
        logLik = if (computeLogLik) logLikeGamma(
            Li = relfactorInv(ped = ped, gamma = Gamma),
            Z = Z_legarra,
            genotyped = genotyped,
            method = likelihood,
            epsilon = epsilon,
            blockSize = blockSize
        ) else NULL,
        metafounders = mf,
        iterations = it,
        diff = diff
    )
}


#' Estimate Gamma by the Legarra method
#'
#' @param ped A \code{pedigree} object.
#' @param M Genotype matrix with individuals in rows and markers in columns.
#'   Supported inputs are \code{matrix}, \code{Matrix}, \code{big.matrix}, and
#'   \code{BEDMatrix}. Genotyped individuals are read from \code{rownames(M)}.
#' @param nmf Number of metafounders. The first \code{nmf} labels in
#'   \code{ped@label} are used as metafounders.
#' @param likelihood Log-likelihood calculation, \code{"byMarker"} or
#'   \code{"byIndividual"}.
#' @param epsilon Positive ridge value added to the genomic matrix before
#'   inversion in the multiple-metafounder update. Defaults to \code{0.01}.
#' @param control Optional named list with \code{tol}, \code{maxit},
#'   \code{blockSize}, \code{computeLogLik}, \code{verbose}, and \code{start}.
#'
#' @details
#' For \code{nmf = 1}, the exact single-metafounder cubic equation is used as
#' in Legarra's implementation: the inverse relationship factor is computed
#' with \code{getLInv()} without supplying \code{gamma}. If \code{ped} includes
#' one explicit metafounder as the first label and genotyped animals start after
#' it, that first label is kept as the output metafounder name while the
#' equivalent base pedigree is used for the cubic equation. If the root is
#' outside the parametric space, the estimate is set to the best boundary.
#'
#' Missing genotypes in \code{M} are currently handled as zero contribution
#' after centering: \code{Z = M - 1} and then \code{NA} values in \code{Z} are
#' set to \code{0}. This is equivalent to assuming the missing genotype is
#' heterozygous in the original \code{0/1/2} coding, i.e. \code{1 - 1 = 0}.
#'
#' @return A list with \code{gamma}, \code{logLik}, and \code{metafounders}.
#'   For multiple metafounders it also includes \code{iterations} and
#'   \code{diff}.
#' @export
getGammaL <- function(ped, M = NULL, nmf = NULL,
                      likelihood = c("byMarker", "byIndividual"),
                      epsilon = 0.01,
                      control = NULL) {
    stopifnot(is(ped, "pedigree"))
    likelihood <- match.arg(likelihood)

    if (is.null(M)) {
        stop("M must be provided for method = 'legarra'.", call. = FALSE)
    }
    if (is.null(nmf) || !is.numeric(nmf) || length(nmf) != 1L ||
        is.na(nmf) || nmf < 1 || nmf != as.integer(nmf)) {
        stop("nmf must be a single positive integer for method = 'legarra'.", call. = FALSE)
    }
    validate_epsilon(epsilon)
    nmf <- as.integer(nmf)

    blockMatrix <- is_block_matrix(M)
    genotyped <- validate_row_ids(M, "M")
    if (!all(genotyped %in% ped@label)) {
        missing_ids <- genotyped[!genotyped %in% ped@label]
        stop(
            "All rownames(M) must be present in ped@label. Unknown IDs: ",
            paste(missing_ids, collapse = ", "),
            call. = FALSE
        )
    }

    nsnp <- ncol(M)
    if (blockMatrix) {
        M_raw <- block_genotype_matrix(M, as.character(genotyped), nsnp)
    } else {
        if (any(!(M[!is.na(M)] %in% c(0, 1, 2)))) {
            stop("M must be coded as 0, 1, or 2.", call. = FALSE)
        }
        M_raw <- M
        rownames(M_raw) <- genotyped
    }

    if (nmf == 1L) {
        mf <- ped@label[1L]
        ped_for_single <- ped
        explicit_single_mf <-
            !mf %in% genotyped &&
            is.na(ped@sire[1L]) &&
            is.na(ped@dam[1L]) &&
            any(c(ped@sire[-1L], ped@dam[-1L]) == 1L, na.rm = TRUE) &&
            !any(is.na(ped@sire[-1L]) | is.na(ped@dam[-1L]))

        if (explicit_single_mf) {
            parent_label <- function(parent) {
                out <- rep(NA_character_, length(parent))
                keep <- !is.na(parent) & parent > 1L
                out[keep] <- ped@label[parent[keep]]
                out
            }
            ped_for_single <- pedigree(
                sire = parent_label(ped@sire[-1L]),
                dam  = parent_label(ped@dam[-1L]),
                label = ped@label[-1L]
            )
        }
        Li <- getLInv(ped_for_single)
        exactMl <- getGammaSingleLegarra(
            Li = Li,
            Z = if (is_block_genotype_matrix(M_raw)) M_raw else {
                Z_legarra <- M_raw - 1
                Z_legarra[is.na(Z_legarra)] <- 0
                rownames(Z_legarra) <- genotyped
                Z_legarra
            },
            genotyped = as.character(genotyped),
            interval = c(0, 1)
        )
        gamma <- matrix(exactMl$gamma, nrow = 1L, dimnames = list(mf, mf))

        return(list(
            gamma = gamma,
            logLik = exactMl$logLik,
            metafounders = mf
        ))
    }

    defaults <- list(
        tol = 1e-6,
        maxit = 100L,
        blockSize = 1000L,
        computeLogLik = TRUE,
        verbose = FALSE,
        start = NULL
    )
    if (!is.null(control)) {
        if (!is.list(control) || is.null(names(control))) {
            stop("control must be a named list.", call. = FALSE)
        }
        unknown <- setdiff(names(control), names(defaults))
        if (length(unknown) > 0L) {
            stop("Unknown control entries: ", paste(unknown, collapse = ", "), call. = FALSE)
        }
        defaults[names(control)] <- control
    }

    getGammaMultipleLegarra(
        ped = ped,
        M = M_raw,
        nmf = nmf,
        epsilon = epsilon,
        tol = defaults$tol,
        maxit = defaults$maxit,
        blockSize = defaults$blockSize,
        computeLogLik = defaults$computeLogLik,
        verbose = defaults$verbose,
        likelihood = likelihood,
        start = defaults$start
    )
}


# Garcia-Baccino --------------------------------------------------------------

#' Estimate Gamma by the Garcia-Baccino method
#'
#' @param M Genotype matrix with individuals in rows and markers in columns.
#'   Supported inputs are \code{matrix}, \code{Matrix}, \code{big.matrix}, and
#'   \code{BEDMatrix}.
#' @param metMatch Named vector assigning each row of \code{M} to a
#'   metafounder. Names must match \code{rownames(M)}.
#'
#' @return A list with \code{gamma}, \code{alleleFrequencies},
#'   \code{pCentered}, and \code{metafounders}.
#' @export
getGammaGB <- function(M, metMatch) {
    if (is.null(M)) {
        stop("M must be provided for method = 'garcia-baccino'.")
    }

    gb <- garciaBaccinoNaive(M, metMatch = metMatch)

    list(
        gamma = gb$gamma,
        alleleFrequencies = gb$alleleFrequencies,
        pCentered = gb$pCentered,
        metafounders = gb$metafounders
    )
}

# TODO: como estan entrando allele frequ y M como es la interaccion entre ellas
