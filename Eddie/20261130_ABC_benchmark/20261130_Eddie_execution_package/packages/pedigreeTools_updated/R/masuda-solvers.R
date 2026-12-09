# Exact dependency closure of retained individuals in the inverse factor.
# For ordinary pedigree factors these dependencies are the parents/ancestors.
# Rows in K have no entries in columns outside K, so marginalizing the other
# innovations leaves precision Li[K,K]' Li[K,K], preserving A[genotyped,genotyped].
masuda_dependency_closure <- function(Li, genotyped) {
    entries <- summary(methods::as(Matrix::Matrix(Li, sparse = TRUE), "generalMatrix"))
    off <- entries$i != entries$j & entries$x != 0
    # Integer indexing avoids repeated linear searches of named list elements.
    by_row <- split(entries$j[off], entries$i[off])
    parents <- vector("list", nrow(Li))
    parents[as.integer(names(by_row))] <- unname(by_row)
    retained <- rep(FALSE, nrow(Li))
    start <- match(genotyped, rownames(Li))
    queue <- integer(nrow(Li))
    tail <- length(start)
    queue[seq_len(tail)] <- start
    retained[start] <- TRUE
    head <- 1L
    while (head <= tail) {
        next_ids <- parents[[queue[head]]]
        fresh <- unique(next_ids[!retained[next_ids]])
        if (length(fresh)) {
            retained[fresh] <- TRUE
            queue[tail + seq_along(fresh)] <- fresh
            tail <- tail + length(fresh)
        }
        head <- head + 1L
    }
    which(retained)
}

masuda_vector_norm <- function(x) {
    scale <- max(abs(x))
    if (scale == 0) return(0)
    scale * sqrt(sum((x / scale)^2))
}

# Independent preconditioned CG for one RHS; true residual verifies convergence.
# No precision block or explicit inverse is formed. Jacobi is a vector scaling.
masuda_pcg <- function(apply_B, b, inverse_diagonal, tol, maxiter) {
    norm_b <- masuda_vector_norm(b)
    x <- numeric(length(b))
    if (norm_b == 0) return(list(x = x, iterations = 0L, residual = 0, converged = TRUE))
    r <- b
    z <- inverse_diagonal * r
    p <- z
    rz <- sum(r * z)
    residual <- Inf
    for (iteration in seq_len(maxiter)) {
        Bp <- as.numeric(apply_B(matrix(p, ncol = 1L)))
        curvature <- sum(p * Bp)
        if (!is.finite(curvature) || curvature <= 0 || !is.finite(rz) || rz <= 0) {
            residual <- masuda_vector_norm(b - as.numeric(apply_B(matrix(x, ncol = 1L)))) / norm_b
            return(list(x = x, iterations = iteration - 1L, residual = residual,
                        converged = FALSE, reason = "non-positive curvature or numerical breakdown"))
        }
        alpha <- rz / curvature
        x <- x + alpha * p
        r <- r - alpha * Bp
        if (masuda_vector_norm(r) <= tol * norm_b || iteration == maxiter) {
            r <- b - as.numeric(apply_B(matrix(x, ncol = 1L)))
            residual <- masuda_vector_norm(r) / norm_b
            if (is.finite(residual) && residual <= tol)
                return(list(x = x, iterations = iteration, residual = residual, converged = TRUE))
            # Reliable restart if a recursive residual understates the true one.
            z <- inverse_diagonal * r
            p <- z
            rz <- sum(r * z)
            next
        }
        z <- inverse_diagonal * r
        next_rz <- sum(r * z)
        p <- z + (next_rz / rz) * p
        rz <- next_rz
    }
    list(x = x, iterations = maxiter, residual = residual, converged = FALSE,
         reason = "iteration limit reached")
}

solve_masuda <- function(cache, v) {
    v <- as.matrix(v)
    if (any(!is.finite(v))) stop("Masuda right-hand side must be finite.", call. = FALSE)
    if (!ncol(v)) return(v)
    cache$records$calls <- cache$records$calls + 1L
    call <- cache$records$calls
    if (cache$method != "pcg") {
        result <- as.matrix(Matrix::solve(cache$factor, v))
        cache$records$history[[call]] <- data.frame(call = call, rhs = seq_len(ncol(v)),
            iterations = NA_integer_, relative_residual = NA_real_, converged = TRUE)
        return(result)
    }
    apply_B <- function(V) {
        cache$records$matvec_calls <- cache$records$matvec_calls + 1L
        Matrix::crossprod(cache$L_non_genotyped, cache$L_non_genotyped %*% V)
    }
    result <- matrix(0, nrow(v), ncol(v), dimnames = dimnames(v))
    history <- list()
    for (j in seq_len(ncol(v))) {
        answer <- masuda_pcg(apply_B, v[, j], cache$inverse_diagonal, cache$tol, cache$maxiter)
        result[, j] <- answer$x
        history[[j]] <- data.frame(call = call, rhs = j, iterations = answer$iterations,
                                  relative_residual = answer$residual, converged = answer$converged)
        cache$records$history[[call]] <- do.call(rbind, history)
        if (!answer$converged) {
            condition <- structure(list(message = paste0("PCG did not converge for RHS ", j,
                ": relative residual ", signif(answer$residual, 4), " (tolerance ", cache$tol,
                "); ", answer$reason), call = NULL, diagnostics = masudaDiagnostics(cache)),
                class = c("masuda_convergence_error", "error", "condition"))
            stop(condition)
        }
    }
    result
}

#' Inspect a prepared Masuda solver
#' @param cache A context returned by \code{prepareMasuda}.
#' @return Plain diagnostic metadata and per-right-hand-side PCG convergence.
#'   Object sizes describe stored solver components, not peak process RSS.
#' @export
masudaDiagnostics <- function(cache) {
    if (!inherits(cache, "masuda_cache")) stop("Expected a Masuda context.", call. = FALSE)
    history <- if (length(cache$records$history)) do.call(rbind, cache$records$history) else
        data.frame(call = integer(), rhs = integer(), iterations = integer(),
                   relative_residual = numeric(), converged = logical())
    list(method = cache$method, tolerance = cache$tol, maxiter = cache$maxiter,
         preconditioner = cache$preconditioner,
         original_n = nrow(cache$Li), retained_n = nrow(cache$work_Li),
         original_non_genotyped = length(cache$non_genotyped),
         system_dimension = length(cache$work_non_genotyped),
         factorization_count = as.integer(!is.null(cache$factor)),
         factor_class = class(cache$factor)[1], matvec_calls = cache$records$matvec_calls,
         factor_bytes = as.numeric(object.size(cache$factor)),
         matrix_free_factor_bytes = as.numeric(object.size(cache$L_non_genotyped)),
         preparation_sec = cache$preparation_sec, solve_calls = cache$records$calls,
         history = history)
}
