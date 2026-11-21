# Compare frozen original, newly blocked, and newly prepared production getGx.
a <- commandArgs(TRUE)
if(length(a) && a[1]=="worker") {
 stopifnot(length(a)==5L)
 mode <- a[2];folder <- a[3];lib <- a[4];dest <- a[5]
 .libPaths(c(lib,.libPaths()));library(pedigreeTools)
 source_version <- as.character(packageVersion("pedigreeTools"))
 stopifnot(source_version==if(mode=="original") "0.2.0.9003" else "0.2.0.9004")
 dat <- readRDS(file.path(folder,"input.rds"));M <- dat$M;xs <- dat$xs
 prep <- system.time({if(mode=="prepared") cache <- prepareGx(M,blockSize=500L)})[["elapsed"]]
 calls <- system.time(ys <- lapply(xs,function(x) getGx(if(mode=="prepared") cache else M,x,
 centred="0.5",blockSize=500L)))[["elapsed"]]
 saveRDS(list(ys=ys,version=source_version,library=find.package("pedigreeTools"),
 prep_sec=prep,products_sec=calls,total_sec=prep+calls),dest)
 quit(save="no")
}
stopifnot(length(a)==1L);out <- a[1]
if(file.exists(out)) stop("Preserve previous output; use a new name.")
dir.create(out,recursive=TRUE);out <- normalizePath(out)
for(key in c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
 do.call(Sys.setenv,setNames(list("1"),key))
old <- normalizePath("output/eddie_A1_n20k_g10k_m50k_20261116/R-library/4.4")
new <- normalizePath("output/production_genomic_20261121/R-library")
script <- normalizePath("validation/genomic_prepared/compare_packages.R")
file.copy(script,file.path(out,"driver.R"))
set.seed(100123);M <- matrix(sample(0:2,1000*4000,TRUE),1000,4000)
xs <- lapply(1:6,function(i) matrix(rnorm(1000*20),1000,20))
saveRDS(list(M=M,xs=xs),file.path(out,"input.rds"));rm(M,xs);gc()
rows <- checks <- list()
for(rep in 1:3) {
 set.seed(900+rep)
 for(mode in sample(c("original","blocked","prepared"))) {
  stem <- file.path(out,paste0(mode,"_",rep));dest <- paste0(stem,".rds")
  args <- c(if(Sys.info()[["sysname"]]=="Darwin") "-l" else "-v",
   shQuote(file.path(R.home("bin"),"Rscript")),"--vanilla",shQuote(script),"worker",mode,
   shQuote(out),shQuote(if(mode=="original") old else new),shQuote(dest))
  status <- system2("/usr/bin/time",args,stdout=paste0(stem,".log"),stderr=paste0(stem,".time.txt"))
  stopifnot(status==0L)
  x <- readRDS(dest)
  line <- grep("maximum resident set size|Maximum resident set size",readLines(paste0(stem,".time.txt")),value=TRUE)
  stopifnot(length(line)==1L)
  rss <- if(Sys.info()[["sysname"]]=="Darwin") as.numeric(sub("^ *([0-9]+).*$","\\1",line))/1024^2 else
   as.numeric(sub("^.*: *","",line))/1024
  rows[[length(rows)+1L]] <- data.frame(rep,mode,version=x$version,prep_sec=x$prep_sec,
   products_sec=x$products_sec,total_sec=x$total_sec,peak_rss_mib=rss)
 }
 ref <- readRDS(file.path(out,paste0("original_",rep,".rds")))$ys
 for(mode in c("blocked","prepared")) {
  ys <- readRDS(file.path(out,paste0(mode,"_",rep,".rds")))$ys
  errors <- vapply(seq_along(ys),function(i) norm(ys[[i]]-ref[[i]],"F")/norm(ref[[i]],"F"),numeric(1))
  stopifnot(all(errors<1e-10))
  checks[[length(checks)+1L]] <- data.frame(rep,mode,max_relative_error=max(errors))
 }
}
x <- do.call(rbind,rows);summary <- aggregate(x[c("prep_sec","products_sec","total_sec","peak_rss_mib")],x["mode"],median)
write.csv(x,file.path(out,"measurements.csv"),row.names=FALSE)
write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(out,"checks.csv"),row.names=FALSE)
libs <- list(original=old,updated=new)
manifest <- do.call(rbind,lapply(names(libs),function(mode) {
 files <- list.files(file.path(libs[[mode]],"pedigreeTools"),recursive=TRUE,full.names=TRUE)
 data.frame(mode,file=files,md5=unname(tools::md5sum(files)))
}))
write.csv(manifest,file.path(out,"installed_library_files.csv"),row.names=FALSE)
writeLines("Production package comparison passed.",file.path(out,"PASSED"))
print(summary,row.names=FALSE)
