# Driver: same data, one full Li, all scientific work in independent processes.
a <- commandArgs(TRUE);stopifnot(length(a)==4L)
mode <- match.arg(a[1],c("local","eddie"));out <- a[2]
if(file.exists(out)) stop("Output exists; preserve the previous attempt.")
dir.create(out,recursive=TRUE);out <- normalizePath(out)
for(k in c("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
 do.call(Sys.setenv,setNames(list("1"),k))
new <- normalizePath(a[4]);dependencies <- character()
if(mode=="eddie") {
 base <- normalizePath(a[3]);old <- file.path(base,"R-library/4.4")
 expected <- read.csv("original_manifest.csv")
 stopifnot(identical(unname(tools::md5sum(file.path(base,expected$file))),expected$md5),
 file.exists(file.path(base,"study/data/READY")))
 original_library <- read.csv(file.path(dirname(base),"02_A_pedigree_g10k_m50k_20261117/study/data/installed_library_files.csv"))
 stopifnot(identical(unname(tools::md5sum(original_library$file)),original_library$md5))
 dependencies <- file.path(dirname(base),"R-library/4.4")
 datasets <- read.csv(file.path(base,"study/data/datasets.csv"));stopifnot(nrow(datasets)==1L)
 input <- normalizePath(file.path(base,"study/data",datasets$file))
 stopifnot(identical(unname(tools::md5sum(input)),datasets$md5))
 stopifnot(file.exists(file.path(new,"OPT003_READY")))
 installed <- read.csv(file.path(new,"OPT003_installed_files.csv"))
 stopifnot(identical(unname(tools::md5sum(installed$file)),installed$md5))
} else {
 old <- normalizePath(a[3]);.libPaths(c(old,.libPaths()))
 set.seed(100123);n<-200L;sire<-dam<-rep(NA_integer_,n)
 for(i in 21:n) {sire[i]<-sample.int(i-1L,1L);dam[i]<-sample.int(i-1L,1L)}
 ped<-pedigreeTools::pedigree(sire=sire,dam=dam,label=as.character(seq_len(n)))
 ids<-as.character(seq(2,n,by=2));M<-matrix(sample(0:2,length(ids)*251,TRUE),length(ids),251,dimnames=list(ids,NULL))
 M[1,1]<-NA_integer_
 input<-file.path(out,"input.rds");saveRDS(list(ped=ped,M=M),input)
}
.libPaths(c(old,dependencies,.libPaths()))
for(pkg in c("pedigreeTools","randPedGenPCA")) {
 loadNamespace(pkg)
 stopifnot(startsWith(normalizePath(find.package(pkg)),paste0(normalizePath(old),"/")))
}
libraries<-list(reference=old,updated=new)
manifests<-lapply(libraries,function(lib) {
 files<-unlist(lapply(c("pedigreeTools","randPedGenPCA"),function(pkg)list.files(file.path(lib,pkg),recursive=TRUE,full.names=TRUE)))
 stopifnot(length(files)>0L,all(file.exists(files)))
 data.frame(file=files,md5=unname(tools::md5sum(files)))
})
data<-readRDS(input)
if(mode=="eddie") stopifnot(nrow(data$M)==10000L,ncol(data$M)==50000L,length(data$ped@label)==20000L)
t<-proc.time()[["elapsed"]];Li<-pedigreeTools::getLInv(data$ped);li_sec<-proc.time()[["elapsed"]]-t
lipath<-file.path(out,"Li.rds");saveRDS(Li,lipath)
ref<-list(input=input,input_md5=unname(tools::md5sum(input)),Li=lipath,Li_md5=unname(tools::md5sum(lipath)),
 libraries=libraries,library_manifests=manifests,dependency_libraries=dependencies,mode=mode)
saveRDS(ref,file.path(out,"reference.rds"))
write.csv(data.frame(n=nrow(Li),Li_construction_sec=li_sec,input_md5=ref$input_md5,Li_md5=ref$Li_md5),file.path(out,"shared_setup.csv"),row.names=FALSE)
rm(data,Li);gc()
source("validation/eddie_opt003/summarise.R")
rows<-list();pairs<-list()
for(rep in 1:3) for(solver in c("cholesky","reduced")) {
 seed<-if(mode=="local") c(123L,456L,789L)[rep] else 123L
 set.seed(2000+rep+if(solver=="reduced") 20L else 0L)
 stem<-paste0(solver,"_rep",rep)
 for(variant in sample(c("reference","blocked","prepared"))) {
  folder<-file.path(out,paste0(stem,"_",variant));log<-paste0(folder,".time.txt")
  args<-c(if(Sys.info()[["sysname"]]=="Darwin") "-l" else "-v",
   shQuote(file.path(R.home("bin"),"Rscript")),"--vanilla","validation/eddie_opt003/worker.R",
   shQuote(file.path(out,"reference.rds")),variant,solver,seed,shQuote(folder))
  status<-system2("/usr/bin/time",args,stdout=paste0(folder,".log"),stderr=log)
  if(status!=0L) stop("Worker failed: ",folder,". Inspect .log and .time.txt; status=",status)
  row<-read.csv(file.path(folder,"measurement.csv"));row$rep<-rep
  line<-grep("maximum resident set size|Maximum resident set size",readLines(log),value=TRUE);stopifnot(length(line)==1L)
  row$peak_rss_mib<-if(Sys.info()[["sysname"]]=="Darwin") as.numeric(sub("^ *([0-9]+).*$","\\1",line))/1024^2 else as.numeric(sub("^.*: *","",line))/1024
  rows[[length(rows)+1L]]<-row
  write.csv(do.call(rbind,rows),file.path(out,"measurements.csv"),row.names=FALSE)
  cat(stem,variant,row$total_sec,"s;",row$peak_rss_mib,"MiB RSS\n");flush.console()
 }
 for(variant in c("blocked","prepared")) {
  check<-compare_pair(file.path(out,paste0(stem,"_reference")),file.path(out,paste0(stem,"_",variant)))
  check$variant<-variant;check$solver<-solver;check$rep<-rep;check$seed<-seed
  pairs[[length(pairs)+1L]]<-check
  write.csv(do.call(rbind,pairs),file.path(out,"checks.csv"),row.names=FALSE)
  require_pass(check)
 }
}
x<-do.call(rbind,rows)
metrics<-c("genotype_preparation_sec","solver_preparation_sec","trace_sec","pca_sec","Gx_probe_sec","Hx_probe_sec","total_sec","peak_rss_mib")
summary<-aggregate(x[metrics],x[c("variant","solver")],median)
iqr<-aggregate(x[c("total_sec","peak_rss_mib")],x[c("variant","solver")],IQR)
names(iqr)[3:4]<-c("total_iqr_sec","peak_rss_iqr_mib")
summary<-merge(summary,iqr,by=c("variant","solver"));summary$runs<-3L
baseline<-summary[summary$variant=="reference",c("solver","total_sec")]
summary$speedup_vs_reference<-baseline$total_sec[match(summary$solver,baseline$solver)]/summary$total_sec
write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
writeLines("18 workers and 12 paired comparisons passed; results may be interpreted.",file.path(out,"PASSED"))
print(summary,row.names=FALSE)
