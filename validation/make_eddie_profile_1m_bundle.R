args <- commandArgs(TRUE)
name <- if(length(args)) args[1] else "06_n1m_g10k_m50k_profile_20261120"
stopifnot(grepl("^[A-Za-z0-9_-]+$",name))
dest <- file.path(normalizePath("."),"output",name)
if(file.exists(dest)||file.exists(paste0(dest,".tar.gz"))) stop("Use a new bundle name.")
dir.create(file.path(dest,"validation"),recursive=TRUE)
stopifnot(file.copy("validation/eddie_profile_1m",file.path(dest,"validation"),recursive=TRUE),
 file.copy("validation/make_eddie_profile_1m_bundle.R",file.path(dest,"validation")),
 file.copy("output/02_A_pedigree_g10k_m50k_20261117/source_manifest.csv",file.path(dest,"original_manifest.csv")))
writeLines(c("One reduced-only million-animal profile. No data or installed libraries included.",
 system2("git",c("rev-parse","HEAD"),stdout=TRUE),system2("git",c("status","--short"),stdout=TRUE)),file.path(dest,"source_versions.txt"))
old <- setwd(dest);on.exit(setwd(old))
files <- list.files(".",recursive=TRUE)
write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),"source_manifest.csv",row.names=FALSE)
files <- list.files(".",recursive=TRUE)
hashes <- system2("shasum",c("-a","256",shQuote(files)),stdout=TRUE)
stopifnot(length(hashes)==length(files));writeLines(hashes,"SHA256SUMS.txt")
setwd(dirname(dest))
utils::tar(paste0(name,".tar.gz"),files=name,compression="gzip",tar=Sys.which("tar"))
cat("Bundle:",paste0(dest,".tar.gz"),"\n")
