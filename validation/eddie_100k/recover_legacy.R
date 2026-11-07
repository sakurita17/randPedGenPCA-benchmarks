# Recover unretained marker states by replaying the original generator exactly.
# This repeats the original RNG computation; it is not a new independent pedigree.
recover_legacy_population <- function(legacy, genotype_generations) {
  n <- legacy$n; markers <- ncol(legacy$M); generations <- legacy$generation_count
  old_generations <- legacy$geno_generations; old_fraction <- legacy$geno_fraction
  stopifnot(length(old_fraction)==1L,is.finite(old_fraction),old_fraction>0,old_fraction<=1,
    genotype_generations>=old_generations,genotype_generations<=generations,
    !is.null(legacy$seed),!is.null(rownames(legacy$M)))
  set.seed(legacy$seed)
  sizes <- rep(n %/% generations,generations)
  sizes[seq_len(n %% generations)] <- sizes[seq_len(n %% generations)]+1L
  stopifnot(identical(sizes,legacy$generation_sizes))
  ids <- as.character(seq_len(n))
  sire <- dam <- rep(NA_character_,n)
  frequency <- runif(markers,0.1,0.9)
  recovered <- old_retained <- list(); recovered_ids <- old_ids <- list()
  previous <- NULL; previous_ids <- NULL; offset <- 0L
  for (generation in seq_len(generations)) {
    size <- sizes[generation]; current_ids <- ids[offset+seq_len(size)]
    if (generation==1L) {
      current <- matrix(rbinom(size*markers,2L,rep(frequency,each=size)),size,markers)
    } else {
      split <- nrow(previous) %/% 2L
      fathers <- sample.int(split,size,replace=TRUE)
      mothers <- split+sample.int(nrow(previous)-split,size,replace=TRUE)
      sire[offset+seq_len(size)] <- previous_ids[fathers]
      dam[offset+seq_len(size)] <- previous_ids[mothers]
      paternal <- matrix(rbinom(size*markers,1L,as.vector(previous[fathers,,drop=FALSE])/2),size,markers)
      maternal <- matrix(rbinom(size*markers,1L,as.vector(previous[mothers,,drop=FALSE])/2),size,markers)
      current <- paternal+maternal
      rm(paternal,maternal)
    }
    # Store additional states without drawing anything from the RNG.
    if (generation>generations-genotype_generations) {
      recovered[[length(recovered)+1L]] <- current
      recovered_ids[[length(recovered_ids)+1L]] <- current_ids
    }
    # Preserve the ORIGINAL sampling calls: they affect every later RNG draw.
    if (generation>generations-old_generations) {
      sampled <- sort(sample.int(size,max(1L,ceiling(size*old_fraction))))
      old_retained[[length(old_retained)+1L]] <- current[sampled,,drop=FALSE]
      old_ids[[length(old_ids)+1L]] <- current_ids[sampled]
    }
    previous <- current; previous_ids <- current_ids; offset <- offset+size
  }
  replay_ped <- pedigreeTools::pedigree(sire=sire,dam=dam,label=ids)
  replay_M <- do.call(rbind,old_retained)
  dimnames(replay_M) <- list(unlist(old_ids,use.names=FALSE),colnames(legacy$M))
  if (!identical(replay_ped,legacy$ped))
    stop("Replay did NOT reproduce the saved pedigree. No new study data are accepted.")
  if (!identical(replay_M,legacy$M))
    stop("Replay did NOT reproduce the saved marker matrix and IDs. No new study data are accepted.")
  pool <- do.call(rbind,recovered)
  dimnames(pool) <- list(unlist(recovered_ids,use.names=FALSE),colnames(legacy$M))
  stopifnot(identical(pool[rownames(legacy$M),,drop=FALSE],legacy$M))
  master <- legacy
  # Keep the ACTUAL saved pedigree object; the replay pedigree only verifies it.
  master$ped <- legacy$ped
  master$M <- pool
  master$geno_generations <- genotype_generations;master$geno_fraction <- 1
  master$recovery <- list(original_genotyped=nrow(legacy$M),original_genotype_generations=old_generations,
    pedigree_identical=TRUE,original_markers_and_ids_identical=TRUE,
    method="Exact original RNG replay; original sampling calls retained; no new RNG draws for additional storage")
  master
}
