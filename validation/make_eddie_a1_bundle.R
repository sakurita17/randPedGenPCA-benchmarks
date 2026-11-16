# Rscript validation/make_eddie_a1_bundle.R NEW_BUNDLE_NAME
# Freeze source, not compiled Mac libraries; no remote job is submitted here.
args <- commandArgs(TRUE)
name <- if (length(args)) args[1] else "eddie_A1_n20k_g10k_m50k_20261116"
if (!grepl("^[A-Za-z0-9_-]+$",name)) stop("Use a plain bundle name.")
root <- normalizePath(".")
dest <- file.path(root,"output",name)
if (file.exists(dest) || file.exists(paste0(dest,".tar.gz"))) stop("Use a new bundle name.")
dir.create(dest,recursive=TRUE)
copy_package <- function(src,pkg) {
  target <- file.path(dest,"packages",pkg);dir.create(target,recursive=TRUE)
  for (part in c("DESCRIPTION","NAMESPACE","R","src","man","inst","LICENSE","COPYING")) {
    path <- file.path(src,part)
    if (!file.exists(path)) next
    if (dir.exists(path)) {
      files <- list.files(path,recursive=TRUE,full.names=TRUE,all.files=TRUE)
      files <- files[!grepl("[.](o|so|dll|dylib)$|[.]DS_Store$",files)]
      for (file in files) {
        relative <- substring(file,nchar(src)+2L)
        output <- file.path(target,relative);dir.create(dirname(output),recursive=TRUE,showWarnings=FALSE)
        stopifnot(file.copy(file,output))
      }
    } else stopifnot(file.copy(path,file.path(target,part)))
  }
}
copy_package(normalizePath("../pedigreeTools"),"pedigreeTools")
copy_package(normalizePath("../RandPedGenPCA/randPedGenPCA"),"randPedGenPCA")
dir.create(file.path(dest,"validation"))
stopifnot(file.copy("validation/eddie_scalability",file.path(dest,"validation"),recursive=TRUE),
          file.copy("docs/eddie_A1_pilot.md",file.path(dest,"RUN_ON_EDDIE.md")))
stopifnot(file.copy("validation/make_eddie_a1_bundle.R", file.path(dest,"validation")))
repos <- c(benchmarks=root,pedigreeTools=normalizePath("../pedigreeTools"),randPedGenPCA=normalizePath("../RandPedGenPCA"))
record <- unlist(lapply(names(repos),function(n)c(paste(n,"HEAD",system2("git",c("-C",shQuote(repos[n]),"rev-parse","HEAD"),stdout=TRUE)),
  paste(n,"status"),system2("git",c("-C",shQuote(repos[n]),"status","--short"),stdout=TRUE))))
writeLines(c("Frozen working source is identified by the manifest, including any uncommitted changes.",record),file.path(dest,"source_versions.txt"))
paths <- list.files(dest,recursive=TRUE,full.names=TRUE)
relative <- substring(paths,nchar(dest)+2L)
write.csv(data.frame(file=relative,md5=unname(tools::md5sum(paths))),file.path(dest,"source_manifest.csv"),row.names=FALSE)
previous <- setwd(dirname(dest));on.exit(setwd(previous))
utils::tar(paste0(name,".tar.gz"),files=name,compression="gzip",tar=Sys.which("tar"))
cat("Bundle:",paste0(dest,".tar.gz"),"\n")
