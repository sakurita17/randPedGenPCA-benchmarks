# Step 2: generate founder genomes and check the available SNP sites.
run_directory <- function(args, script) {
  if (length(args) != 1L || !nzchar(args[[1L]])) {
    stop("Usage: Rscript ", script, " <run_dir>", call. = FALSE)
  }
  args[[1L]]
}

marker_panels <- function(p) c(p$markerPanels, master = p$nSNP)

validate_population_parameters <- function(p) {
  panels <- marker_panels(p)
  stopifnot(p$nFounders > 0L, p$nChr > 0L, p$nGen > 0L, p$nThreads > 0L,
            p$nPed > p$nFounders, p$nSNP > 0L, p$qtlPerChr > 0L,
            p$nGenotyped > 0L, p$nGenotyped <= p$nPed, p$nGenotyped %% 4L == 0L,
            p$sampleBlock > 0L, p$markerBlock > 0L, p$maxSires > 0L,
            all(panels > 0L), all(diff(panels) > 0L))
}

founder_settings <- function(p) {
  # Preserve the effective MaCS settings in founder checkpoints.
  list(especie = p$especie, nFounders = p$nFounders, nChr = p$nChr,
       segSites = NULL, ploidy = 2L, inbred = FALSE, seed = p$seed)
}

simulate_founders <- function(parameters) {
  settings <- founder_settings(parameters)
  set.seed(settings$seed)
  AlphaSimR::runMacs(
    nInd = settings$nFounders, nChr = settings$nChr, species = settings$especie,
    segSites = settings$segSites, ploidy = settings$ploidy, inbred = settings$inbred,
    nThreads = parameters$nThreads
  )
}

read_founder_checkpoint <- function(p, dir) {
  path <- file.path(dir, "founders.rds")
  if (!file.exists(path)) {
    stop("Missing ", path, ". Run 2-base.R with the same run directory.")
  }
  checkpoint <- readRDS(path)
  version <- as.character(utils::packageVersion("AlphaSimR"))
  if (!identical(checkpoint$settings, founder_settings(p)) ||
      !identical(checkpoint$version, version)) {
    stop("Founder checkpoint uses different settings or AlphaSimR version: ", path)
  }
  checkpoint$genomes
}

founder_checkpoint <- function(p, dir) {
  validate_population_parameters(p)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, "founders.rds")
  if (file.exists(path)) {
    return(read_founder_checkpoint(p, dir))
  }
  genomes <- simulate_founders(p)
  temp <- tempfile(tmpdir = dir)
  on.exit(unlink(temp), add = TRUE)
  settings <- founder_settings(p)
  version <- as.character(utils::packageVersion("AlphaSimR"))
  saveRDS(list(settings = settings, version = version, genomes = genomes), temp, compress = FALSE)
  if (!file.rename(temp, path)) stop("Could not publish founder checkpoint: ", path)
  genomes
}

check_founder_sites <- function(genomes, p, dir) {
  available <- genomes@nLoci
  remaining <- available - p$qtlPerChr
  utils::write.csv(data.frame(chromosome = seq_along(available), available,
                             qtl = p$qtlPerChr, remaining),
                   file.path(dir, "founder_sites.csv"), row.names = FALSE)
  if (any(remaining < 0L)) {
    stop("Fewer than ", p$qtlPerChr, " QTL sites on chromosomes ",
         paste(which(remaining < 0L), collapse = ", "), ". See founder_sites.csv.")
  }
  if (sum(remaining) < p$nSNP) {
    stop(sprintf(paste("Founder genomes supply %s sites after reserving %s QTL;",
                       "%s SNP are required. See founder_sites.csv."),
                 format(sum(remaining), big.mark = ",", scientific = FALSE),
                 format(p$nChr * p$qtlPerChr, big.mark = ","),
                 format(p$nSNP, big.mark = ",")))
  }
  invisible(remaining)
}

if (sys.nframe() == 0L) {
  script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1L]])))
  source(file.path(script_dir, "01_cattle_parameters.R"))
  dir <- run_directory(commandArgs(TRUE), "02_simulate_cattle_founders.R")
  founderGenomes <- founder_checkpoint(parameters, dir)
  cat("Simulated or loaded", founderGenomes@nInd, "founders across",
      founderGenomes@nChr, "chromosomes.\n")
  check_founder_sites(founderGenomes, parameters, dir)
}
