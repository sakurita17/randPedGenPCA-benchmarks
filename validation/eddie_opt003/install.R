# Install once per frozen OPT003 version, never overwrite an existing library.
a<-commandArgs(TRUE);stopifnot(length(a)==3L)
lib<-a[1];baseline<-normalizePath(a[2]);shared<-a[3]
versions<-read.csv("source_versions.csv",stringsAsFactors=FALSE)
check_manifest<-function(x) stopifnot(identical(unname(tools::md5sum(x$file)),x$md5))
if(dir.exists(lib)) {
 if(!file.exists(file.path(lib,"OPT003_READY"))) stop("Incomplete versioned library exists; preserve and inspect it.")
 stopifnot(identical(read.csv(file.path(lib,"OPT003_source_versions.csv")),versions))
 check_manifest(read.csv(file.path(lib,"OPT003_installed_files.csv")))
 cat("Verified existing OPT003 versioned library.\n");quit(save="no")
}
dir.create(lib,recursive=TRUE);lib<-normalizePath(lib)
.libPaths(c(lib,baseline,shared,.libPaths()))
Sys.setenv(R_LIBS_USER=paste(.libPaths(),collapse=.Platform$path.sep))
for(pkg in c("pedigreeTools","randPedGenPCA")) {
 expected<-versions[versions$package==pkg,];stopifnot(nrow(expected)==1L)
 source<-file.path("packages",pkg)
 stopifnot(read.dcf(file.path(source,"DESCRIPTION"))[1,"Version"]==expected$version)
 status<-system2(file.path(R.home("bin"),"R"),c("CMD","INSTALL","--clean","--with-keep.source",
   "-l",shQuote(lib),shQuote(source)))
 if(status!=0L) stop("Installation failed: ",pkg,"; partial library retained.")
}
for(pkg in c("pedigreeTools","randPedGenPCA")) {
 loadNamespace(pkg)
 stopifnot(startsWith(normalizePath(find.package(pkg)),paste0(lib,"/")),
 as.character(packageVersion(pkg))==versions$version[versions$package==pkg])
}
files<-unlist(lapply(c("pedigreeTools","randPedGenPCA"),function(pkg)list.files(file.path(lib,pkg),recursive=TRUE,full.names=TRUE)))
write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),file.path(lib,"OPT003_installed_files.csv"),row.names=FALSE)
write.csv(versions,file.path(lib,"OPT003_source_versions.csv"),row.names=FALSE)
writeLines("Frozen OPT003 scientific library installed once.",file.path(lib,"OPT003_READY"))
