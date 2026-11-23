a<-commandArgs(TRUE);name<-if(length(a))a[1]else"09_B_n1m_genotyped_20261123"
stopifnot(grepl("^[A-Za-z0-9_-]+$",name));root<-normalizePath(".");dest<-file.path(root,"output",name)
if(file.exists(dest)||file.exists(paste0(dest,".tar.gz")))stop("Use a new bundle name.")
dir.create(file.path(dest,"validation/eddie_opt003"),recursive=TRUE)
stopifnot(file.copy("validation/eddie_B",file.path(dest,"validation"),recursive=TRUE),
 file.copy("validation/make_eddie_B_bundle.R",file.path(dest,"validation")),
 file.copy("output/02_A_pedigree_g10k_m50k_20261117/source_manifest.csv",file.path(dest,"original_manifest.csv")),
 file.copy("output/08_A1_OPT003_genomic_20261121/source_versions.csv",file.path(dest,"source_versions.csv")))
for(f in c("worker.R","summarise.R")){
 value<-system2("git",c("show",paste0("65754e8:validation/eddie_opt003/",f)),stdout=TRUE)
 stopifnot(is.null(attr(value,"status")));writeLines(value,file.path(dest,"validation/eddie_opt003",f))
}
writeLines(c("B1-B4 nested inputs; full n1m Li cache; reference/prepared reduced B4 pilot.",
 system2("git",c("rev-parse","HEAD"),stdout=TRUE),system2("git",c("status","--short"),stdout=TRUE)),file.path(dest,"benchmark_source.txt"))
old<-setwd(dest);files<-list.files(".",recursive=TRUE)
hashes<-system2("shasum",c("-a","256",shQuote(files)),stdout=TRUE);stopifnot(length(hashes)==length(files));writeLines(hashes,"SHA256SUMS.txt")
setwd(dirname(dest));Sys.setenv(COPYFILE_DISABLE="1")
utils::tar(paste0(name,".tar.gz"),files=name,compression="gzip",tar=Sys.which("tar"));setwd(old)
cat("Bundle:",paste0(dest,".tar.gz"),"\n")
