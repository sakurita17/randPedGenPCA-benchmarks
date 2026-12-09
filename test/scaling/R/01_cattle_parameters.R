# Step 1: parameters for the AlphaSimR cattle A/B/AB base population.
parameters <- list(
  especie = "CATTLE",
  nFounders = 1000L,
  nChr = 29L,
  nGen = 25L,
  firstAB = 11L,
  nPed = 1200000L,
  nGenotyped = 700000L,  # Fill the genotype quota from the most recent cohorts.
  nSNP = 5000000L,
  markerPanels = c(low = 50000L, medium = 170000L, snp500k = 500000L,
                   high = 800000L, snp1m = 1000000L, snp2m = 2000000L,
                   snp3m = 3000000L, snp4m = 4000000L),
  nThreads = as.integer(Sys.getenv("NSLOTS", Sys.getenv("SLURM_CPUS_PER_TASK", "4"))),
  seed = 42L,
  qtlPerChr = 100L,
  traitMean = c(0, 0),
  varA = c(1, 1),
  corA = matrix(c(1, -0.30, -0.30, 1), 2L),
  varE = c(1, 1),
  corE = diag(2L),
  indexWeights = c(1, 1),
  trackPedigree = TRUE,
  founderAge = 1L,          # Initial age in the synthetic calendar.
  # First calving rounded to 2 years (Storli et al., 2017).
  # https://doi.org/10.3168/jds.2016-12018
  damAges = 2:8,
  # Earliest sire age at offspring birth, informed by Geno (2025).
  # https://www.norwegianred.com/news/from-calf-to-elite-bull-how-genos-new-barn-and-facilities-accelerate-success/
  sireAges = 2:6,
  # Annual cap across A/B/AB, informed by Geno (2021).
  # https://www.norwegianred.com/about-norwegian-red/norwegian-red-breeding-program/
  maxSires = 50L,
  hybridDamFraction = 0.20, # Share reserved for the synthetic A x B cross.
  sampleBlock = 512L,
  crossBlock = 4096L,
  markerBlock = 4096L
)
