# Pilot B4, then optionally five prepared reduced runs for each B1-B4 scenario.
a<-commandArgs(TRUE);stopifnot(length(a)==1L);phase<-match.arg(a[1],c("pilot","full"))
source("validation/eddie_opt003/summarise.R")
root<-file.path("study",phase);if(file.exists(root))stop("Output exists; preserve the prior attempt.")
stopifnot(file.exists("study/preparation/READY"))
if(phase=="full")stopifnot(file.exists("study/pilot/PASSED"))
dir.create(root,recursive=TRUE);root<-normalizePath(root)
ref<-readRDS("study/preparation/reference.rds");inputs<-read.csv("study/preparation/inputs.csv")
rows<-list();checks<-list()
worker<-function(reference,variant,folder){
 log<-paste0(folder,".time.txt")
 args<-c(if(Sys.info()[["sysname"]]=="Darwin")"-l"else"-v",shQuote(file.path(R.home("bin"),"Rscript")),"--vanilla",
 "validation/eddie_opt003/worker.R",shQuote(reference),variant,"reduced",123L,shQuote(folder))
 status<-system2("/usr/bin/time",args,stdout=paste0(folder,".log"),stderr=log)
 if(status!=0L)stop("Worker failed: ",folder,"; inspect .log/.time.txt, status=",status)
 row<-read.csv(file.path(folder,"measurement.csv"));row$genotyped_percent<-100*row$g/row$n
 line<-grep("maximum resident set size|Maximum resident set size",readLines(log),value=TRUE);stopifnot(length(line)==1L)
 row$peak_rss_mib<-if(Sys.info()[["sysname"]]=="Darwin")as.numeric(sub("^ *([0-9]+).*$","\\1",line))/1024^2 else as.numeric(sub("^.*: *","",line))/1024
 cat(variant,"g",row$g,"total",row$total_sec,"s; RSS",row$peak_rss_mib,"MiB\n");flush.console();row
}
if(phase=="pilot"){
 reference<-file.path(root,"reference.rds");saveRDS(ref,reference)
 for(v in c("reference","prepared")){
  rows[[length(rows)+1L]]<-worker(reference,v,file.path(root,v))
  write.csv(do.call(rbind,rows),file.path(root,"measurements.csv"),row.names=FALSE)
 }
 ck<-compare_pair(file.path(root,"reference"),file.path(root,"prepared"));require_pass(ck)
 write.csv(ck,file.path(root,"checks.csv"),row.names=FALSE)
 # Resource gate for the planned full series on the current allocation.
 budget<-as.numeric(Sys.getenv("PCA_B_SAFE_RSS_GIB","56"));stopifnot(is.finite(budget),budget>0)
 if(max(vapply(rows,function(x)x$peak_rss_mib,numeric(1)))/1024>budget){
  writeLines("NOT_RUN_RESOURCE_LIMIT: pilot peak RSS exceeds safe budget.",file.path(root,"NOT_RUN_RESOURCE_LIMIT"));stop("Pilot resource gate failed.")
 }
 write.csv(do.call(rbind,rows),file.path(root,"summary.csv"),row.names=FALSE)
 writeLines("B4 full-n pilot equivalence and memory gates passed; one run per variant, not a five-run benchmark.",file.path(root,"PASSED"))
}else{
 for(i in seq_len(nrow(inputs))){
  case<-inputs[i,];home<-file.path(root,case$scenario);dir.create(home)
  ref$input<-case$input;ref$input_md5<-case$md5;reference<-file.path(home,"reference.rds");saveRDS(ref,reference)
  for(rep in 1:5){
   folder<-file.path(home,paste0("rep",rep));row<-worker(reference,"prepared",folder)
   row$rep<-rep;row$scenario<-case$scenario;rows[[length(rows)+1L]]<-row
   result<-readRDS(file.path(folder,"result.rds"));fit<-result$fit
   stopifnot(row$n==case$n,row$g==case$g,row$markers==case$markers,all(is.finite(fit$varProps)),
             norm(crossprod(fit$u)-diag(ncol(fit$u)),"F")<1e-8)
   ck<-compare_pair(file.path(home,"rep1"),folder);require_pass(ck)
   ck$scenario<-case$scenario;ck$rep<-rep;checks[[length(checks)+1L]]<-ck
   write.csv(do.call(rbind,rows),file.path(root,"measurements.csv"),row.names=FALSE)
   write.csv(do.call(rbind,checks),file.path(root,"repeat_checks.csv"),row.names=FALSE)
  }
 }
 x<-do.call(rbind,rows);metrics<-c("genotype_preparation_sec","solver_preparation_sec","trace_sec","pca_sec","total_sec","peak_rss_mib","retained_n","internal_dimension")
 summary<-aggregate(x[metrics],x[c("scenario","n","g","markers")],median)
 spreads<-aggregate(x[c("total_sec","peak_rss_mib")],x["scenario"],IQR);names(spreads)[2:3]<-c("total_iqr_sec","peak_rss_iqr_mib")
 summary<-merge(summary,spreads,by="scenario");summary$runs<-5L;summary$genotyped_percent<-100*summary$g/summary$n
 write.csv(summary,file.path(root,"summary.csv"),row.names=FALSE)
 writeLines("B1-B4: 20 prepared reduced workers and same-scenario reproducibility checks passed.",file.path(root,"PASSED"))
}
