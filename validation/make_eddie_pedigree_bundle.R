# Freeze benchmark infrastructure only; reuse the unchanged A1 input and library.
args <- commandArgs(TRUE)
name <- if (length(args)) args[1] else "02_A_pedigree_g10k_m50k_20261117"
base <- if (length(args)>1L) args[2] else "output/eddie_A1_n20k_g10k_m50k_20261116"
stopifnot(grepl("^[A-Za-z0-9_-]+$",name),file.exists(file.path(base,"source_manifest.csv")))
dest <- file.path(normalizePath("."),"output",name)
if (file.exists(dest) || file.exists(paste0(dest,".tar.gz"))) stop("Use a new bundle name.")
dir.create(file.path(dest,"validation"),recursive=TRUE)
stopifnot(file.copy("validation/eddie_pedigree",file.path(dest,"validation"),recursive=TRUE),
  file.copy("validation/make_eddie_pedigree_bundle.R",file.path(dest,"validation")),
  file.copy("docs/eddie_pedigree_series.md",file.path(dest,"RUN_ON_EDDIE.md")))
anchor <- read.csv(file.path(base,"source_manifest.csv"))
anchor <- anchor[startsWith(anchor$file,"packages/"),]
stopifnot(nrow(anchor)>0L,identical(unname(tools::md5sum(file.path(base,anchor$file))),anchor$md5))
write.csv(anchor,file.path(dest,"base_package_sources.csv"),row.names=FALSE)
writeLines(c("A1 installed library is reused read-only. Exact A1 source files are identified by base_package_sources.csv.",
  "New benchmark working files are identified by source_manifest.csv.",
  system2("git",c("rev-parse","HEAD"),stdout=TRUE),system2("git",c("status","--short"),stdout=TRUE)),
  file.path(dest,"source_versions.txt"))
paths <- list.files(dest,recursive=TRUE,full.names=TRUE)
write.csv(data.frame(file=substring(paths,nchar(dest)+2L),md5=unname(tools::md5sum(paths))),
  file.path(dest,"source_manifest.csv"),row.names=FALSE)
previous <- setwd(dirname(dest));on.exit(setwd(previous))
utils::tar(paste0(name,".tar.gz"),files=name,compression="gzip",tar=Sys.which("tar"))
cat("Bundle:",paste0(dest,".tar.gz"),"\n")
