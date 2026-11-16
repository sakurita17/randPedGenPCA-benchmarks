# Generate a fixed pedigree first, then transmit independent markers in blocks.
# This is a NEW synthetic A1 population; it does not replay the legacy dataset.
simulate_a1 <- function(config) {
  n <- config$n; m <- config$markers; generations <- config$generations
  stopifnot(n %% generations == 0L, config$g == n / 2L,
    config$genotype_generations == 5L, generations == 10L)
  size <- as.integer(n / generations); stopifnot(size >= 4L)
  ids <- as.character(seq_len(n))
  set.seed(config$simulation_seed)
  sire_index <- dam_index <- integer(n)
  for (generation in 2:generations) {
    index <- (generation - 1L) * size + seq_len(size)
    previous <- (generation - 2L) * size
    split <- size %/% 2L
    sire_index[index] <- previous + sample.int(split, size, replace = TRUE)
    dam_index[index] <- previous + split + sample.int(size - split, size, replace = TRUE)
  }
  sire <- dam <- rep(NA_character_, n)
  sire[sire_index > 0] <- ids[sire_index[sire_index > 0]]
  dam[dam_index > 0] <- ids[dam_index[dam_index > 0]]
  ped <- pedigreeTools::pedigree(sire = sire, dam = dam, label = ids)
  genotyped_index <- seq.int(n - config$g + 1L, n)
  M <- matrix(0L, config$g, m,
    dimnames = list(ids[genotyped_index], paste0("SNP", seq_len(m))))
  starts <- seq.int(1L, m, by = config$generation_block_markers)
  for (block in seq_along(starts)) {
    columns <- seq.int(starts[block], min(m, starts[block] + config$generation_block_markers - 1L))
    # Independent deterministic stream per block; no methods draw simulation RNG.
    set.seed(config$simulation_seed + block)
    frequency <- runif(length(columns), 0.1, 0.9)
    previous <- NULL
    for (generation in seq_len(generations)) {
      index <- (generation - 1L) * size + seq_len(size)
      if (generation == 1L) {
        current <- matrix(rbinom(size * length(columns), 2L,
          rep(frequency, each = size)), size, length(columns))
      } else {
        previous_offset <- (generation - 2L) * size
        fathers <- sire_index[index] - previous_offset
        mothers <- dam_index[index] - previous_offset
        paternal <- matrix(rbinom(size * length(columns), 1L,
          as.vector(previous[fathers, , drop = FALSE]) / 2), size, length(columns))
        maternal <- matrix(rbinom(size * length(columns), 1L,
          as.vector(previous[mothers, , drop = FALSE]) / 2), size, length(columns))
        current <- paternal + maternal
        rm(paternal, maternal)
      }
      if (generation > generations - config$genotype_generations) {
        rows <- index - (n - config$g)
        M[rows, columns] <- current
      }
      previous <- current
    }
    if (block == 1L || block %% 10L == 0L || block == length(starts))
      cat("Prepared marker block", block, "of", length(starts), "\n")
  }
  stopifnot(typeof(M) == "integer", identical(dim(M), c(config$g, config$markers)))
  list(ped = ped, M = M, n = n, seed = config$simulation_seed,
    generation_count = generations, generation_sizes = rep(size, generations),
    geno_generations = config$genotype_generations,
    generation_policy = "all animals in the final five generations; new independent-marker simulation")
}
