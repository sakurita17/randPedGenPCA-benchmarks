a<-commandArgs(TRUE);name<-if(length(a))a[1] else "08_A1_OPT003_genomic_20261121"
stopifnot(grepl("^[A-Za-z0-9_-]+$",name))
root<-normalizePath(".");dest<-file.path(root,"output",name)
if(file.exists(dest)||file.exists(paste0(dest,".tar.gz")))stop("Use a new bundle name.")
dir.create(file.path(dest,"packages"),recursive=TRUE)
dir.create(file.path(dest,"validation"))
stopifnot(file.copy("validation/eddie_opt003",file.path(dest,"validation"),recursive=TRUE),
 file.copy("validation/make_eddie_opt003_bundle.R",file.path(dest,"validation")),
 file.copy("output/eddie_A1_n20k_g10k_m50k_20261116/source_manifest.csv",file.path(dest,"original_manifest.csv")))
versions<-data.frame(package=c("pedigreeTools","randPedGenPCA"),
 commit=c("3f1fbc4","44af2a2"),version=c("0.2.0.9004","0.0.0.9004"))
for(i in 1:nrow(versions)) {
 repo<-normalizePath(if(i==1L)"../pedigreeTools" else "../RandPedGenPCA")
 hash<-system2("git",c("-C",shQuote(repo),"rev-parse",versions$commit[i]),stdout=TRUE)
 stopifnot(length(hash)==1L,nchar(hash)==40L)
 versions$commit[i]<-hash
 archive<-tempfile(fileext=".tar")
 tree<-if(i==1L)hash else paste0(hash,":randPedGenPCA")
 stopifnot(system2("git",c("-C",shQuote(repo),"archive","--format=tar",paste0("--output=",shQuote(archive)),tree))==0L)
 folder<-file.path(dest,"packages",versions$package[i]);dir.create(folder)
 utils::untar(archive,exdir=folder);unlink(archive)
 stopifnot(read.dcf(file.path(folder,"DESCRIPTION"))[1,"Version"]==versions$version[i])
}
write.csv(versions,file.path(dest,"source_versions.csv"),row.names=FALSE)
writeLines(c(system2("git",c("rev-parse","HEAD"),stdout=TRUE),system2("git",c("status","--short"),stdout=TRUE)),file.path(dest,"benchmark_source.txt"))
old<-setwd(dest);files<-list.files(".",recursive=TRUE)
hashes<-system2("shasum",c("-a","256",shQuote(files)),stdout=TRUE)
stopifnot(length(hashes)==length(files));writeLines(hashes,"SHA256SUMS.txt")
setwd(dirname(dest));Sys.setenv(COPYFILE_DISABLE="1")
utils::tar(paste0(name,".tar.gz"),files=name,compression="gzip",tar=Sys.which("tar"));setwd(old)
cat("Bundle:",paste0(dest,".tar.gz"),"\n")
