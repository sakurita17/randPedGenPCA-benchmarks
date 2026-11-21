a <- commandArgs(TRUE)
name <- if(length(a)) a[1] else "07_A1_genomic_prepared_20261121"
stopifnot(grepl("^[A-Za-z0-9_-]+$",name))
root <- normalizePath(".");dest <- file.path(root,"output",name)
if(file.exists(dest)||file.exists(paste0(dest,".tar.gz"))) stop("Choose a new bundle name.")
dir.create(file.path(dest,"validation"),recursive=TRUE)
stopifnot(file.copy("validation/genomic_prepared",file.path(dest,"validation"),recursive=TRUE),
 file.copy("validation/make_genomic_prepared_bundle.R",file.path(dest,"validation")),
 file.copy("output/eddie_A1_n20k_g10k_m50k_20261116/source_manifest.csv",file.path(dest,"original_manifest.csv")))
writeLines(c("Experimental prepared-genotype comparison; no packages/data included.",
 system2("git",c("rev-parse","HEAD"),stdout=TRUE),system2("git",c("status","--short"),stdout=TRUE)),file.path(dest,"source_versions.txt"))
old <- setwd(dest)
files <- list.files(".",recursive=TRUE)
writeLines(system2("shasum",c("-a","256",shQuote(files)),stdout=TRUE),"SHA256SUMS.txt")
setwd(dirname(dest))
utils::tar(paste0(name,".tar.gz"),files=name,compression="gzip",tar=Sys.which("tar"))
setwd(old)
cat("Bundle:",paste0(dest,".tar.gz"),"\n")
