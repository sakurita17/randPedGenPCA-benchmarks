# Step 3: simulate A/B/AB breeding cohorts and write the validated population.
allocate_counts <- function(total, desired, capacity) {
  counts <- as.integer(floor(desired))
  stopifnot(all(counts <= capacity), sum(counts) <= total, total <= sum(capacity))
  order <- order(desired - counts, decreasing = TRUE)
  while (sum(counts) < total) {
    take <- order[counts[order] < capacity[order]]
    take <- head(take, total - sum(counts))
    counts[take] <- counts[take] + 1L
  }
  counts
}

allocate_sires <- function(births, capacity, limit) {
  capacity <- pmin(capacity, births)
  counts <- setNames(as.integer(births > 0L), names(births))
  total <- min(limit, sum(capacity))
  if (any(counts > capacity) || sum(counts) > total) {
    stop("Each breeding group needs an eligible sire within the annual cap.")
  }
  # Give each breeding group one sire, then allocate by births per next sire.
  for (slot in seq_len(total - sum(counts))) {
    eligible <- which(counts < capacity)
    group <- eligible[which.max(births[eligible] / (counts[eligible] + 1L))]
    counts[group] <- counts[group] + 1L
  }
  counts
}

# AlphaSimR assigns sex alternately. Even cohort sizes give exact 50:50
# counts and let the schedule reserve at most one calf per eligible dam.
breeding_schedule <- function(p) {
  stopifnot(p$nFounders %% 4L == 0L, (p$nPed - p$nFounders) %% 2L == 0L,
            p$nPed %% 4L == 0L, p$sampleBlock %% 4L == 0L,
            p$nPed > p$nFounders,
            p$firstAB > 1L, p$firstAB <= p$nGen)
  cohorts <- 0:p$nGen
  plan <- function(fraction) {
    born <- matrix(0L, length(cohorts), 3L, dimnames = list(NULL, c("A", "B", "AB")))
    born[1L, 1:2] <- p$nFounders %/% 2L
    for (year in seq_len(p$nGen)) {
      ages <- year - cohorts
      ages[1L] <- year + p$founderAge
      dams <- colSums(born[ages %in% p$damAges, , drop = FALSE]) %/% 2L
      if (year == p$firstAB) {
        dams["AB"] <- 2L * floor(dams["A"] * p$hybridDamFraction / 2)
        dams["A"] <- dams["A"] - dams["AB"]
      }
      capacity <- floor(dams / 2)
      births <- floor(capacity * fraction)
      if (year == p$nGen) {
        wanted <- (p$nPed - sum(born)) / 2
        if (wanted >= sum(births) && wanted <= sum(capacity)) {
          extra <- capacity - births
          if (sum(extra) > 0L) {
            births <- births + allocate_counts(wanted - sum(births),
              (wanted - sum(births)) * extra / sum(extra), extra)
          }
        }
      }
      born[year + 1L, ] <- 2L * births
    }
    born
  }
  low <- 0
  high <- 1
  for (iteration in seq_len(60L)) {
    fraction <- (low + high) / 2
    born <- plan(fraction)
    if (sum(born) == p$nPed) break
    if (sum(born) < p$nPed) low <- fraction else high <- fraction
  }
  # The first AB-born dams are two years old before producing calves.
  ab_years <- c(p$firstAB, seq.int(p$firstAB + min(p$damAges), p$nGen))
  if (sum(born) != p$nPed || any(born[-1L, 1:2] < 2L) ||
      any(born[ab_years + 1L, "AB"] < 2L)) {
    stop("No feasible schedule found with these dam ages and population targets.")
  }
  born
}

genotyping_schedule <- function(born, n) {
  quota <- 0L * born
  remaining <- n
  for (row in rev(seq_len(nrow(born)))) {
    if (remaining == 0L) break
    available <- born[row, ]
    size <- min(remaining, sum(available))
    if (size == sum(available)) {
      quota[row, ] <- available
    } else {
      # Allocate pairs so the partial cohort stays balanced by sex in each group.
      pairs <- size / 2L
      capacity <- available / 2L
      quota[row, ] <- 2L * allocate_counts(pairs, pairs * capacity / sum(capacity), capacity)
    }
    remaining <- remaining - size
  }
  stopifnot(remaining == 0L)
  quota
}

sample_genotyping_positions <- function(born, quota, seed) {
  partial <- which(quota > 0L & quota < born)
  selected <- vector("list", length(born))
  if (!length(partial)) return(selected)
  saved_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (is.null(saved_seed)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    }
  })
  set.seed(seed)
  for (i in partial) {
    size <- born[i] %/% 2L
    wanted <- quota[i] %/% 2L
    selected[[i]] <- lapply(c("F", "M"), function(sex) {
      positions <- logical(size)
      positions[sample.int(size, wanted)] <- TRUE
      positions
    })
    names(selected[[i]]) <- c("F", "M")
  }
  selected
}

initialize_population <- function(genomes, p, remaining) {
  SP <- AlphaSimR::SimParam$new(genomes)
  SP$nThreads <- p$nThreads
  SP$setSexes("yes_sys")
  SP$setTrackPed(p$trackPedigree)
  SP$setTrackRec(FALSE)
  SP$restrSegSites(overlap = FALSE)
  SP$addTraitA(p$qtlPerChr, mean = p$traitMean, var = p$varA, corA = p$corA)
  SP$setVarE(varE = p$varE, corE = p$corE)
  counts <- allocate_counts(p$nSNP, p$nSNP * (remaining / sum(remaining)), remaining)
  SP$addSnpChip(counts, name = "master")
  SP
}

selection_score <- function(pheno, group, index) {
  if (group == "AB") {
    if (nrow(pheno) == 1L) return(0)
    as.vector(AlphaSimR::selIndex(pheno, b = index, scale = TRUE))
  } else {
    pheno[, match(group, c("A", "B"))]
  }
}

# Translate positions in a virtual concatenation into bounded Pop subsets.
take_from_parts <- function(parts, indices, boundaries) {
  if (length(parts) == 1L) return(parts[[1L]][indices])
  part <- findInterval(indices - 1L, boundaries)
  selected <- split(seq_along(indices), part)
  subsets <- lapply(selected, function(take) {
    k <- part[take[1L]]
    parts[[k]][indices[take] - boundaries[k]]
  })
  if (length(subsets) == 1L) return(subsets[[1L]])
  merged <- do.call(c, unname(subsets))
  positions <- unlist(selected, use.names = FALSE)
  if (is.unsorted(positions)) merged[order(positions)] else merged
}

part_boundaries <- function(parts) {
  c(0L, cumsum(vapply(parts, function(pop) pop@nInd, integer(1L))))
}

# Rcpp is already used by AlphaSimR. Pack and count calls in one pass over
# the raw block, avoiding an additional integer genotype matrix.
genotype_packer <- function() {
  Rcpp::cppFunction('
    Rcpp::List pack_genotypes(Rcpp::RawMatrix calls) {
      static const unsigned char code[] = {3, 2, 0};
      const int rows = calls.nrow();
      const int cols = calls.ncol();
      if (rows % 4 != 0) Rcpp::stop("Genotype blocks must align to four samples.");
      Rcpp::RawVector packed(static_cast<R_xlen_t>(rows / 4) * cols);
      Rcpp::IntegerVector totals(cols);
      R_xlen_t pos = 0;
      for (int j = 0; j < cols; ++j) {
        for (int i = 0; i < rows; i += 4) {
          const auto a = calls(i, j);
          const auto b = calls(i + 1, j);
          const auto c = calls(i + 2, j);
          const auto d = calls(i + 3, j);
          if (a > 2 || b > 2 || c > 2 || d > 2) {
            Rcpp::stop("Expected diploid dosages of 0, 1 or 2.");
          }
          packed[pos++] = code[a] | (code[b] << 2) | (code[c] << 4) | (code[d] << 6);
          totals[j] += a + b + c + d;
        }
      }
      return Rcpp::List::create(Rcpp::Named("bytes") = packed,
                                Rcpp::Named("totals") = totals);
    }', env = environment())
  pack_genotypes
}

write_table <- function(x, path, append = FALSE, header = TRUE) {
  utils::write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE,
                     col.names = header && !append, append = append)
}

read_bed_subset <- function(path, n, samples, markers) {
  file <- file(path, "rb")
  on.exit(close(file))
  stopifnot(identical(readBin(file, "raw", 3L), as.raw(c(108, 27, 1))))
  bytes <- ceiling(n / 4)
  byte <- (samples - 1L) %/% 4L + 1L
  shift <- 2L * ((samples - 1L) %% 4L)
  vapply(markers, function(marker) {
    seek(file, 3 + (marker - 1) * bytes)
    codes <- as.integer(readBin(file, "raw", bytes))[byte]
    c(2L, NA_integer_, 1L, 0L)[1L + bitwAnd(bitwShiftR(codes, shift), 3L)]
  }, integer(length(samples)))
}

# Staging stores one marker-major byte block per batch and chromosome.
# Reorder these blocks by marker before publishing the final BED.
assemble_bed <- function(stage, path, counts, sample_blocks, marker_block) {
  temp <- paste0(path, ".tmp")
  out <- file(temp, "wb")
  on.exit(close(out), add = TRUE)
  writeBin(as.raw(c(108, 27, 1)), out)
  bytes <- sample_blocks %/% 4L
  boundaries <- c(0L, cumsum(bytes))
  for (chr in which(counts > 0L)) {
    input <- file(file.path(stage, paste0(chr, ".bin")), "rb")
    tryCatch({
      offsets <- head(boundaries, -1L) * as.double(counts[chr])
      for (start in seq.int(1L, counts[chr], by = marker_block)) {
        width <- min(marker_block, counts[chr] - start + 1L)
        buffer <- matrix(raw(tail(boundaries, 1L) * width), ncol = width)
        for (batch in seq_along(bytes)) {
          seek(input, offsets[batch] + (start - 1) * bytes[batch])
          piece <- readBin(input, "raw", bytes[batch] * width)
          if (length(piece) != bytes[batch] * width) stop("Incomplete genotype staging file.")
          buffer[seq.int(boundaries[batch] + 1L, boundaries[batch + 1L]), ] <- piece
        }
        writeBin(as.vector(buffer), out)
      }
    }, finally = close(input))
  }
  close(out)
  on.exit(NULL, add = FALSE)
  if (file.info(temp)$size != 3 + sum(counts) * as.double(sum(bytes))) {
    stop("Unexpected BED file size.")
  }
  if (!file.rename(temp, path)) stop("Could not publish ", path)
}

rss_kib <- function() {
  if (file.exists("/proc/self/status")) {
    line <- grep("^VmHWM:", readLines("/proc/self/status", warn = FALSE), value = TRUE)
    return(as.numeric(gsub("[^0-9]", "", line)))
  }
  rss <- suppressWarnings(as.numeric(system2(
    "ps", c("-o", "rss=", "-p", Sys.getpid()), stdout = TRUE, stderr = FALSE)))
  if (length(rss)) rss[1L] else NA_real_
}

breed_population <- function(p, genomes, remaining, work, dir, peak_rss, log) {
  born <- breeding_schedule(p)
  quota <- genotyping_schedule(born, p$nGenotyped)
  selected <- sample_genotyping_positions(born, quota, p$seed)
  seen <- 0L * born
  cross_block <- p$crossBlock
  stopifnot(length(cross_block) == 1L, is.finite(cross_block),
            cross_block >= 4L, cross_block %% 4L == 0L)
  groups <- colnames(born)
  SP <- initialize_population(genomes, p, remaining)
  map <- AlphaSimR::getSnpMap("master", simParam = SP)
  qtl <- AlphaSimR::getQtlMap(1L, simParam = SP)
  stopifnot(nrow(map) == p$nSNP, nrow(qtl) == p$qtlPerChr * p$nChr,
            identical(SP$traits[[1L]]@lociLoc, SP$traits[[2L]]@lociLoc),
            !anyDuplicated(map$id), !any(map$id %in% qtl$id))
  write_table(qtl, file.path(dir, "qtl_map.txt"))
  write_table(data.frame(id = qtl$id, trait1 = SP$traits[[1L]]@addEff,
                         trait2 = SP$traits[[2L]]@addEff), file.path(dir, "qtl_effects.txt"))
  # AlphaSimR exposes genetic positions. Use the original locus index as
  # a synthetic base-pair coordinate and preserve genetic positions in cM.
  write_table(data.frame(map$chr, map$id, map$pos * 100, map$site, "A", "C"),
              file.path(dir, "genotypes.bim"), header = FALSE)
  ranks <- sample.int(p$nSNP)
  for (size in marker_panels(p)) {
    writeLines(map$id[ranks <= size], file.path(dir, paste0("markers_", size, ".txt")))
  }
  varG <- diag(sqrt(p$varA)) %*% p$corA %*% diag(sqrt(p$varA))
  varE <- diag(sqrt(p$varE)) %*% p$corE %*% diag(sqrt(p$varE))
  index <- AlphaSimR::smithHazel(p$indexWeights, varG, varG + varE)
  pack <- genotype_packer()
  counts <- SP$snpChips[[1L]]@lociPerChr
  totals <- lapply(counts, integer)
  sample_blocks <- integer(ceiling(p$nGenotyped / p$sampleBlock) +
                             2L * sum(ceiling(born / cross_block)))
  batch_count <- 0L
  sample_count <- 0L
  pending <- NULL
  reference <- list()
  recorded <- FALSE
  summaries <- vector("list", length(born))
  one_row <- 0L
  chromosomes <- which(counts > 0L)
  reference_chromosomes <- range(chromosomes)
  stage_batch <- function(batch) {
    first <- sample_count + 1L
    last <- sample_count + batch@nInd
    for (chr in chromosomes) {
      calls <- AlphaSimR::pullSnpGeno(batch, "master", chr = chr, asRaw = TRUE, simParam = SP)
      packed <- pack(calls)
      totals[[chr]] <<- totals[[chr]] + packed$totals
      writeBin(packed$bytes, connections[[chr]])
      if (chr %in% reference_chromosomes) {
        columns <- unique(c(1L, ncol(calls)))
        reference[[length(reference) + 1L]] <<- list(
          sample = c(first, last),
          ids = batch@id[c(1L, batch@nInd)],
          markers = sum(head(counts, chr - 1L)) + columns,
          dosage = matrix(as.integer(calls[c(1L, batch@nInd), columns]), nrow = 2L)
        )
      }
    }
    batch_count <<- batch_count + 1L
    sample_blocks[batch_count] <<- batch@nInd
    sample_count <<- last
  }

  stage <- function(pop, year, group) {
    pop_n <- pop@nInd
    row <- year + 1L
    slot <- row + (match(group, groups) - 1L) * nrow(born)
    target <- quota[slot]
    genotyped <- rep(target == born[slot], pop_n)
    if (!is.null(selected[[slot]])) {
      for (sex in c("F", "M")) {
        rows <- which(pop@sex == sex)
        genotyped[rows] <- selected[[slot]][[sex]][seen[slot] + seq_along(rows)]
      }
      seen[slot] <<- seen[slot] + pop_n %/% 2L
    }
    cohort <- if (year == 0L) -p$founderAge else year
    ped <- data.frame(id = pop@id, sire = pop@father, dam = pop@mother)
    members <- data.frame(id = pop@id, population = group, sex = pop@sex,
                          cohort = cohort, genotyped = genotyped)
    gv <- AlphaSimR::gv(pop)
    pheno <- AlphaSimR::pheno(pop)

    write_table(ped, file.path(dir, "pedigree.txt"), append = recorded)
    write_table(members, file.path(dir, "individuals.txt"), append = recorded)
    write_table(data.frame(id = pop@id, trait1 = gv[, 1L], trait2 = gv[, 2L]),
                file.path(dir, "breeding_values.txt"), append = recorded)
    write_table(data.frame(id = pop@id, trait1 = pheno[, 1L], trait2 = pheno[, 2L]),
                file.path(dir, "phenotypes.txt"), append = recorded)
    recorded <<- TRUE

    if (!any(genotyped)) return(gv)
    if (!all(genotyped)) pop <- pop[genotyped]
    pop_n <- pop@nInd
    write_table(data.frame(fid = 0L, iid = pop@id, sire = pop@father,
                           dam = pop@mother, sex = ifelse(pop@sex == "M", 1L, 2L),
                           phenotype = -9L),
                file.path(work, "sample_order.tsv"), append = TRUE, header = FALSE)

    # A BED byte contains four animals. Carry a partial byte to the next
    # population or cohort so the packed sample order matches the pedigree.
    first <- 1L
    if (!is.null(pending)) {
      needed <- min(pop_n, 4L - pending@nInd)
      pending <<- c(pending, pop[seq_len(needed)])
      if (pending@nInd < 4L) return(gv)
      stage_batch(pending)
      pending <<- NULL
      first <- needed + 1L
    }
    last <- pop_n - (pop_n - first + 1L) %% 4L
    if (last >= first) {
      for (start in seq.int(first, last, by = p$sampleBlock)) {
        end <- min(last, start + p$sampleBlock - 1L)
        stage_batch(pop[seq.int(start, end)])
      }
    }
    if (last < pop_n) pending <<- pop[seq.int(last + 1L, pop_n)]
    gv
  }

  summarize_births <- function(gv, year, group) {
    cohort <- if (year == 0L) -p$founderAge else year
    one_row <<- one_row + 1L
    summaries[[one_row]] <<- data.frame(
      cohort = cohort, population = group, n = nrow(gv), genotyped = quota[year + 1L, group],
      genetic_mean_1 = mean(gv[, 1L]), genetic_mean_2 = mean(gv[, 2L]),
      genetic_var_1 = stats::var(gv[, 1L]), genetic_var_2 = stats::var(gv[, 2L]),
      genetic_cor = suppressWarnings(stats::cor(gv[, 1L], gv[, 2L]))
    )
  }

  # The stage connections stay open for append; every batch writes a contiguous block.
  connections <- lapply(seq_along(counts), function(chr) {
    if (counts[chr] > 0L) file(file.path(work, paste0(chr, ".bin")), "wb")
  })
  on.exit(for (con in Filter(Negate(is.null), connections)) {
    if (isOpen(con)) close(con)
  }, add = TRUE)

  founders <- AlphaSimR::newPop(genomes, simParam = SP)
  split_A <- unlist(lapply(c("F", "M"), function(sex) {
    matching <- which(founders@sex == sex)
    sample(matching, length(matching) / 2L)
  }), use.names = FALSE)
  herds <- setNames(lapply(groups, function(group) vector("list", nrow(born))), groups)
  for (group in c("A", "B")) {
    pop <- if (group == "A") founders[split_A] else founders[-split_A]
    summarize_births(stage(pop, 0L, group), 0L, group)
    males <- which(pop@sex == "M")
    ranked <- order(selection_score(pop@pheno, group, index)[males], decreasing = TRUE)
    sires <- males[head(ranked, p$maxSires)]
    herds[[group]][[1L]] <- list(F = list(pop[pop@sex == "F"]), M = pop[sort(sires)])
  }
  rm(founders, pop)

  for (year in seq_len(p$nGen)) {
    ages <- year - (0:p$nGen)
    ages[1L] <- year + p$founderAge
    eligible_parts <- function(group, sex, eligible) {
      slots <- herds[[group]][which(ages %in% eligible)]
      parts <- Filter(Negate(is.null), lapply(slots, `[[`, sex))
      if (sex == "F") do.call(c, parts) else parts
    }
    roster <- function(parts, group, sex) {
      if (!length(parts)) stop("No eligible ", sex, " in ", group, " at cohort ", year)
      if (length(parts) == 1L) return(parts[[1L]])
      do.call(c, parts)
    }
    sire_births <- born[year + 1L, ]
    if (year == p$firstAB) {
      sire_births["B"] <- sire_births["B"] + sire_births["AB"]
      sire_births["AB"] <- 0L
    }
    sire_parts <- setNames(lapply(groups, function(group) {
      eligible_parts(group, "M", p$sireAges)
    }), groups)
    capacity <- vapply(sire_parts, function(parts) {
      sum(vapply(parts, function(pop) pop@nInd, integer(1L)))
    }, integer(1L))
    sire_counts <- allocate_sires(sire_births, capacity, p$maxSires)
    sire_groups <- groups[sire_counts > 0L]
    sires <- setNames(lapply(sire_groups, function(group) {
      males <- roster(sire_parts[[group]], group, "M")
      ranked <- order(selection_score(males@pheno, group, index), decreasing = TRUE)
      males[head(ranked, sire_counts[group])]
    }), sire_groups)
    neonatal <- function(group, dams, boundaries, sires, indices) {
      sire_plan <- rep(sample.int(sires@nInd), length.out = length(indices))
      # Visit dam blocks in storage order, keeping each dam's assigned sire.
      by_dam <- order(findInterval(indices - 1L, boundaries))
      indices <- indices[by_dam]
      sire_plan <- sire_plan[by_dam]
      starts <- seq.int(1L, length(indices), by = cross_block)
      values <- vector("list", length(starts))
      keep_females <- year + min(p$damAges) <= p$nGen
      keep_males <- year + min(p$sireAges) <= p$nGen
      females <- males <- vector("list", length(starts))
      male_rows <- phenotypes <- vector("list", length(starts))
      for (batch in seq_along(starts)) {
        start <- starts[batch]
        take <- seq.int(start, min(start + cross_block - 1L, length(indices)))
        mothers <- take_from_parts(dams, indices[take], boundaries)
        plan <- cbind(seq_along(take), sire_plan[take])
        calves <- AlphaSimR::makeCross2(mothers, sires, plan, simParam = SP)
        values[[batch]] <- stage(calves, year, group)
        if (keep_females) females[[batch]] <- calves[calves@sex == "F"]
        if (keep_males) {
          boys <- which(calves@sex == "M")
          phenotypes[[batch]] <- calves@pheno
          males[[batch]] <- calves[boys]
          male_rows[[batch]] <- start - 1L + boys
        }
      }
      summarize_births(do.call(rbind, values), year, group)
      retained_sires <- NULL
      if (keep_males) {
        score <- selection_score(do.call(rbind, phenotypes), group, index)
        ranked <- order(score[unlist(male_rows, use.names = FALSE)], decreasing = TRUE)
        retained_sires <- take_from_parts(males, sort(head(ranked, p$maxSires)),
                                           part_boundaries(males))
      }
      herds[[group]][[year + 1L]] <<- list(
        F = if (keep_females) females else NULL, M = retained_sires
      )
    }

    # A and B are selected independently. At introduction reserve distinct A
    # dams for A x B; later AB mates internally using the two-trait index.
    for (group in groups) {
      n <- born[year + 1L, group]
      if (n == 0L || (group == "AB" && year == p$firstAB)) next
      dams <- eligible_parts(group, "F", p$damAges)
      boundaries <- part_boundaries(dams)
      pheno <- do.call(rbind, lapply(dams, function(pop) pop@pheno))
      ranked <- order(selection_score(pheno, group, index), decreasing = TRUE)
      hybrid <- if (group == "A" && year == p$firstAB) born[year + 1L, "AB"] else 0L
      stopifnot(n + hybrid <= length(ranked))
      neonatal(group, dams, boundaries, sires[[group]], head(ranked, n))
      if (hybrid > 0L) {
        neonatal("AB", dams, boundaries, sires[["B"]], ranked[n + seq_len(hybrid)])
      }
      rm(dams)
    }
    rm(sire_parts, sires)
    # Release expired animals, including sires that have aged out before dams.
    for (group in groups) {
      for (slot in which(ages >= max(p$sireAges))) {
        if (ages[slot] >= max(p$damAges)) {
          herds[[group]][slot] <- list(NULL)
        } else if (!is.null(herds[[group]][[slot]])) {
          herds[[group]][[slot]]$M <- NULL
        }
      }
    }
    invisible(gc())
    peak_rss(rss_kib())
    log(sprintf("Cohort %02d births A/B/AB %s", year, paste(born[year + 1L, ], collapse = "/")))
  }

  for (con in Filter(Negate(is.null), connections)) close(con)
  on.exit(NULL, add = FALSE)
  stopifnot(is.null(pending), sample_count == p$nGenotyped)
  summary <- do.call(rbind, summaries)
  summary$genotype_rate <- summary$genotyped / summary$n
  utils::write.csv(summary, file.path(dir, "population_summary.csv"), row.names = FALSE)
  list(work = work, counts = counts, sample_blocks = sample_blocks[seq_len(batch_count)],
       totals = unlist(totals, use.names = FALSE), map = map,
       reference = reference, cohorts = born)
}

validate_population <- function(p, dir, state) {
  ped <- utils::read.delim(file.path(dir, "pedigree.txt"), colClasses = "character")
  members <- utils::read.delim(file.path(dir, "individuals.txt"),
                              colClasses = c("character", "character", "character", "integer", "logical"))
  fam <- utils::read.table(file.path(state$work, "sample_order.tsv"), colClasses = "character")
  n <- nrow(ped)
  dam <- match(ped$dam, ped$id)
  sire <- match(ped$sire, ped$id)
  founders <- members$cohort < 0L
  born <- which(!founders)
  genotyped <- which(members$genotyped)
  stopifnot(n == p$nPed, sum(founders) == p$nFounders, !anyDuplicated(ped$id),
            identical(ped$id, members$id), length(genotyped) == p$nGenotyped,
            identical(fam[[2L]], ped$id[genotyped]),
            identical(fam[[3L]], ped$sire[genotyped]),
            identical(fam[[4L]], ped$dam[genotyped]),
            all(ped$sire[founders] == "0"), all(ped$dam[founders] == "0"),
            all(dam[born] < born), all(sire[born] < born),
            all(members$sex[sire[born]] == "M"), all(members$sex[dam[born]] == "F"),
            !anyDuplicated(data.frame(dam = dam[born], cohort = members$cohort[born])))
  dam_age <- members$cohort[born] - members$cohort[dam[born]]
  sire_age <- members$cohort[born] - members$cohort[sire[born]]
  group <- members$population
  cohort <- members$cohort
  sires_per_cohort <- table(cohort[born][!duplicated(data.frame(
    cohort = cohort[born], sire = sire[born]
  ))])
  stopifnot(all(sires_per_cohort <= p$maxSires))
  first_AB <- born[group[born] == "AB" & cohort[born] == p$firstAB]
  same_group <- setdiff(born, first_AB)
  stopifnot(all(dam_age %in% p$damAges), all(sire_age %in% p$sireAges),
            length(first_AB) > 0L, min(cohort[group == "AB"]) == p$firstAB,
            all(group[dam[first_AB]] == "A"), all(group[sire[first_AB]] == "B"),
            all(group[dam[same_group]] == group[same_group]),
            all(group[sire[same_group]] == group[same_group]))
  years <- c(-p$founderAge, seq_len(p$nGen))
  cohorts <- table(factor(cohort, levels = years), factor(group, levels = colnames(state$cohorts)))
  stopifnot(all(cohorts == state$cohorts))
  quota <- genotyping_schedule(state$cohorts, p$nGenotyped)
  for (sex in c("F", "M")) {
    rows <- genotyped[members$sex[genotyped] == sex]
    selected <- table(factor(cohort[rows], levels = years),
                      factor(group[rows], levels = colnames(quota)))
    stopifnot(all(selected == quota / 2L))
  }
  writeLines(fam[[2L]], file.path(dir, "genotyped_ids.txt"))
  # PLINK parent IDs refer to samples present in this fileset.
  fam[[3L]][!fam[[3L]] %in% fam[[2L]]] <- "0"
  fam[[4L]][!fam[[4L]] %in% fam[[2L]]] <- "0"
  write_table(fam, file.path(dir, "genotypes.fam"), header = FALSE)

  map <- state$map
  bim <- utils::read.table(file.path(dir, "genotypes.bim"), colClasses = c(
    "character", "character", "numeric", "integer", "character", "character"))
  stopifnot(identical(bim[[1L]], as.character(map$chr)), identical(bim[[2L]], map$id),
            isTRUE(all.equal(bim[[3L]], map$pos * 100)), identical(bim[[4L]], map$site),
            all(bim[[5L]] == "A"), all(bim[[6L]] == "C"))
  previous <- character()
  for (size in marker_panels(p)) {
    ids <- readLines(file.path(dir, paste0("markers_", size, ".txt")))
    matched <- match(ids, map$id)
    stopifnot(length(ids) == size, !anyNA(matched), all(diff(matched) > 0L),
              all(previous %in% ids))
    previous <- ids
  }
  path <- file.path(dir, "genotypes.bed")
  references <- split(state$reference, vapply(state$reference, function(check) {
    paste(check$markers, collapse = "/")
  }, character(1L)))
  for (checks in references) {
    samples <- unlist(lapply(checks, `[[`, "sample"), use.names = FALSE)
    ids <- unlist(lapply(checks, `[[`, "ids"), use.names = FALSE)
    dosage <- do.call(rbind, lapply(checks, `[[`, "dosage"))
    observed <- read_bed_subset(path, p$nGenotyped, samples, checks[[1L]]$markers)
    dim(observed) <- dim(dosage)
    stopifnot(identical(fam[[2L]][samples], ids), identical(observed, dosage))
  }
  maf <- pmin(state$totals, 2 * p$nGenotyped - state$totals) / (2 * p$nGenotyped)
  stopifnot(length(maf) == p$nSNP, all(maf >= 0 & maf <= 0.5))
  polymorphic <- sum(maf > 0)
  metrics <- data.frame(
    pedigree = n, genotyped = nrow(fam), markers = length(maf),
    polymorphic = polymorphic, monomorphic = length(maf) - polymorphic,
    max_sires_per_cohort = max(as.integer(sires_per_cohort)),
    dam_age_mean = mean(dam_age), sire_age_mean = mean(sire_age),
    generation_interval_years = mean(c(dam_age, sire_age))
  )
  utils::write.csv(metrics, file.path(dir, "validation_summary.csv"), row.names = FALSE)
  metrics
}

simulate_population <- function(p, dir) {
  validate_population_parameters(p)
  if (!dir.exists(dir)) stop("Run directory missing. Run 2-base.R first: ", dir)
  dir <- normalizePath(dir, mustWork = TRUE)
  if (file.exists(file.path(dir, "simulation_benchmark.csv"))) {
    stop("Completed run already exists in ", dir, ". Choose a new output directory.")
  }
  lock <- file.path(dir, ".running")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Run lock exists: ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  log <- function(message) {
    line <- paste(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), message)
    cat(line, "\n")
    cat(line, "\n", file = file.path(dir, "simulation.log"), append = TRUE)
  }
  elapsed <- function() unname(proc.time()[["elapsed"]])
  start <- elapsed()
  peak <- rss_kib()
  peak_rss <- function(value) {
    if (is.finite(value) && (is.na(peak) || value > peak)) peak <<- value
  }
  disk_bytes <- function(exclude = character()) {
    paths <- list.files(dir, full.names = TRUE, recursive = TRUE, all.files = TRUE)
    for (path in exclude) paths <- paths[paths != path & !startsWith(paths, paste0(path, "/"))]
    sum(file.info(paths)$size, na.rm = TRUE)
  }

  stage_path <- file.path(dir, "breeding_checkpoint.rds")
  if (file.exists(stage_path)) {
    state <- readRDS(stage_path)
    saved <- state$parameters
    if (is.null(saved$nGenotyped)) {
      saved <- append(saved, list(nGenotyped = saved$nPed), after = match("nPed", names(saved)))
    }
    fixed <- c(founder_settings(p)[c("segSites", "ploidy", "inbred")], list(trackIBD = FALSE))
    previous <- intersect(names(saved), names(fixed))
    if (!identical(saved[previous], fixed[previous]) ||
        !identical(saved[setdiff(names(saved), previous)], p)) {
      stop("Breeding checkpoint uses different parameters.")
    }
    log("Resuming from the breeding checkpoint.")
  } else {
    log("Starting A/B/AB population simulation.")
    founder_start <- elapsed()
    genomes <- read_founder_checkpoint(p, dir)
    remaining <- check_founder_sites(genomes, p, dir)
    founder_time <- elapsed() - founder_start
    peak_rss(rss_kib())
    work <- tempfile("genotypes-stage-", tmpdir = dir)
    if (!dir.create(work)) stop("Could not create genotype staging directory.")
    log(paste("Founder sites after QTL reservation:", sum(remaining)))
    breed_start <- elapsed()
    set.seed(p$seed)
    state <- breed_population(p, genomes, remaining, work, dir, peak_rss, log)
    rm(genomes)
    state$parameters <- p
    state$founder_time <- founder_time
    state$breeding_time <- elapsed() - breed_start
    state$breeding_peak <- peak
    stage_tmp <- paste0(stage_path, ".tmp")
    saveRDS(state, stage_tmp, compress = FALSE)
    if (!file.rename(stage_tmp, stage_path)) stop("Could not publish the breeding checkpoint.")
  }
  export_start <- elapsed()
  log("Assembling marker-major PLINK BED.")
  assemble_bed(state$work, file.path(dir, "genotypes.bed"), state$counts,
               state$sample_blocks, p$markerBlock)
  peak_rss(rss_kib())
  high_disk <- disk_bytes()
  export_time <- elapsed() - export_start

  validation_start <- elapsed()
  metrics <- validate_population(p, dir, state)
  log(paste("Validated", p$nPed, "pedigree records,", p$nGenotyped, "genotyped animals and", p$nSNP, "SNP."))
  peak_rss(rss_kib())
  saveRDS(p, file.path(dir, "simulation_parameters.rds"))
  writeLines(capture.output(utils::sessionInfo()), file.path(dir, "sessionInfo.txt"))
  peak_rss(state$breeding_peak)
  benchmark_path <- file.path(dir, "simulation_benchmark.csv")
  benchmark_tmp <- paste0(benchmark_path, ".tmp")
  utils::write.csv(data.frame(
    current_elapsed_seconds = elapsed() - start,
    founders_seconds = state$founder_time, breeding_seconds = state$breeding_time,
    bed_seconds = export_time, validation_seconds = elapsed() - validation_start,
    peak_rss_kib = peak,
    rss_method = if (is.na(peak)) "unavailable" else if (file.exists("/proc/self/status")) {
      "Linux VmHWM"
    } else "sampled ps RSS",
    assembly_disk_bytes = high_disk,
    output_disk_bytes = disk_bytes(exclude = c(state$work, stage_path, benchmark_tmp))
  ), benchmark_tmp, row.names = FALSE)
  if (!file.rename(benchmark_tmp, benchmark_path)) stop("Could not publish the benchmark.")
  unlink(state$work, recursive = TRUE)
  unlink(stage_path)
  log("Finished.")
  invisible(metrics)
}

if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1L]])))
  source(file.path(script_dir, "01_cattle_parameters.R"))
  source(file.path(script_dir, "02_simulate_cattle_founders.R"))
  dir <- run_directory(commandArgs(TRUE), "03_simulate_cattle_population.R")
  tryCatch(simulate_population(parameters, dir), error = function(err) {
    if (dir.exists(dir)) {
      cat("ERROR:", conditionMessage(err), "\n",
          file = file.path(dir, "simulation.log"), append = TRUE)
    }
    stop(err)
  })
}
