# Experimental fixed-p=0.5 genomic operator, independent of the package API.
# Owns centered blocks; raw M must remain unchanged throughout a comparison.
# Stores ALL centered blocks in RAM. Blocking bounds preparation temporaries,
# not persistent cache memory. Complete or NA-containing ordinary matrices only.
prepare_genomic_half <- function(M, block_size = 500L, epsilon = 0.01,
                                 na.rm = TRUE) {
  if (!is.matrix(M) || !is.numeric(M) || !all(dim(M) > 0L))
    stop("M must be a nonempty ordinary numeric/integer matrix.")
  if (length(block_size) != 1L || !is.finite(block_size) ||
      block_size < 1 || block_size != as.integer(block_size)) stop("Invalid block size.")
  if (length(epsilon) != 1L || !is.finite(epsilon) || epsilon <= 0)
    stop("epsilon must be positive and finite.")
  if (!is.logical(na.rm) || length(na.rm) != 1L || is.na(na.rm)) stop("Invalid na.rm.")
  ids <- rownames(M)
  if (!is.null(ids) && (anyNA(ids) || any(ids == "") || anyDuplicated(ids)))
    stop("Genotyped IDs must be unique and nonempty.")
  ng <- nrow(M); nm <- ncol(M)
  indices <- split(seq_len(nm), ceiling(seq_len(nm) / block_size))
  blocks <- lapply(indices, function(j) {
    z <- M[, j, drop = FALSE]
    if (!na.rm && anyNA(z)) stop("Missing genotypes are not allowed.")
    values <- z[!is.na(z)]
    if (any(!values %in% c(0, 1, 2))) stop("Invalid genotype dosage.")
    z <- z - 1
    z[is.na(z)] <- 0
    z
  })
  # Subtracting integer 1 above may retain integer storage; require doubles
  # for an explicit, conservative cache-memory accounting contract.
  blocks <- lapply(blocks, function(z) {storage.mode(z) <- "double"; z})
  cache_bytes <- sum(vapply(blocks, function(z) as.numeric(object.size(z)), numeric(1)))
  # Drop raw M and temporary index lists from the closure's environment.
  rm(M, indices)
  apply <- function(X) {
    # Dense RHS from Matrix solvers is small (g by probe count); keep the
    # large genotype cache unchanged. This does not densify sparse pedigree factors.
    if (inherits(X, "Matrix")) X <- as.matrix(X)
    if (is.numeric(X) && is.null(dim(X))) X <- matrix(X, ncol = 1L)
    if (!is.matrix(X) || !is.numeric(X) || nrow(X) != ng || any(!is.finite(X)))
      stop("X must be finite, numeric and have one row per genotyped animal.")
    if (!is.null(ids) && !is.null(rownames(X)) && !identical(ids, rownames(X)))
      stop("RHS IDs must match the prepared genotype order.")
    y <- matrix(0, ng, ncol(X), dimnames = list(ids, colnames(X)))
    for (z in blocks) y <- y + z %*% crossprod(z, X)
    y / (nm / 2) + epsilon * X
  }
  list(apply = apply, cache_bytes = cache_bytes, ids = ids,
       n_genotyped = ng, markers = nm, block_size = block_size,
       centred = "0.5", epsilon = epsilon, na.rm = na.rm)
}
