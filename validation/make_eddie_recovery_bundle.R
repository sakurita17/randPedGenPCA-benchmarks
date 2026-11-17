# Freeze a scheduler-only recovery overlay. Original numerical workers are reused.
args <- commandArgs(TRUE)
name <- if (length(args)) args[1] else "03_A_recovery_h_rss_20261117"
original <- if (length(args)>1L) args[2] else "output/02_A_pedigree_g10k_m50k_20261117"
stopifnot(grepl("^[A-Za-z0-9_-]+$",name))
dest <- file.path(normalizePath("."),"output",name)
if (file.exists(dest) || file.exists(paste0(dest,".tar.gz"))) stop("Use a new bundle name.")
anchor <- read.csv(file.path(original,"source_manifest.csv"))
stopifnot(identical(unname(tools::md5sum(file.path(original,anchor$file))),anchor$md5))
dir.create(file.path(dest,"validation"),recursive=TRUE)
stopifnot(file.copy("validation/eddie_recovery",file.path(dest,"validation"),recursive=TRUE),
  file.copy("validation/make_eddie_recovery_bundle.R",file.path(dest,"validation")),
  file.copy("docs/eddie_rss_recovery.md",file.path(dest,"RUN_ON_EDDIE.md")))
write.csv(anchor,file.path(dest,"original_manifest.csv"),row.names=FALSE)
writeLines(c("Scheduler recovery only. Original workers, data and library are unchanged.",
  system2("git",c("rev-parse","HEAD"),stdout=TRUE),system2("git",c("status","--short"),stdout=TRUE)),
  file.path(dest,"source_versions.txt"))
paths <- list.files(dest,recursive=TRUE,full.names=TRUE)
write.csv(data.frame(file=substring(paths,nchar(dest)+2L),md5=unname(tools::md5sum(paths))),
  file.path(dest,"source_manifest.csv"),row.names=FALSE)
previous <- setwd(dirname(dest));on.exit(setwd(previous))
utils::tar(paste0(name,".tar.gz"),files=name,compression="gzip",tar=Sys.which("tar"))
cat("Bundle:",paste0(dest,".tar.gz"),"\n")
