# Check whether AlphaSimR::runMacs() gives the same founders after the same seed.
# How to run in RStudio: click Source. Takes a few seconds.
# With AlphaSimR 2.1.0 the two runs differ (even in the number of sites), so
# step 02 cannot be repeated exactly; use the archived founders.rds instead.

suppressMessages(library(AlphaSimR))

# Same seed, one chromosome, one thread
run <- function() {
  set.seed(42)
  runMacs(nInd = 20, nChr = 1, nThreads = 1L)
}
a <- run()
b <- run()

cat("AlphaSimR", as.character(packageVersion("AlphaSimR")), "\n")
cat("Segregating sites, run 1 and run 2:", a@nLoci, b@nLoci, "\n")
cat("Identical genetic map:", identical(a@genMap, b@genMap), "\n")
cat("Identical haplotypes: ",
    identical(pullSegSiteHaplo(a), pullSegSiteHaplo(b)), "\n")

# The R random stream itself is the same after each run: the seed passed to
# MaCS is drawn identically, but MaCS output still differs.
next_draw <- function() { set.seed(42); invisible(runMacs(20, 1, nThreads = 1L)); runif(1) }
cat("Next R random number after each run:", next_draw(), next_draw(), "\n")
