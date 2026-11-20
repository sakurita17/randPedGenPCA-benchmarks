# Inclusive and self sampling times must not be summed across nested functions.
a <- commandArgs(TRUE);stopifnot(length(a)==1L)
folder <- a[1];files <- list.files(folder,pattern="[.]Rprof$",full.names=TRUE)
if(!length(files)) stop("No profiles found; inspect process.log for a startup error.")
rows <- list();status <- list()
for(file in files) {
 stage <- sub("[.]Rprof$","",basename(file))
 s <- tryCatch(summaryRprof(file),error=function(e)e)
 if(inherits(s,"error")) {
  status[[length(status)+1L]] <- data.frame(stage=stage,status="PROFILE_PARSE_ERROR",detail=conditionMessage(s));next
 }
 if(is.null(s$by.total)||!nrow(s$by.total)) {
  status[[length(status)+1L]] <- data.frame(stage=stage,status="NO_SAMPLES",detail="Stage may be shorter than sampling interval; see timings.csv.");next
 }
 total <- data.frame(function_name=gsub('"','',rownames(s$by.total)),s$by.total,row.names=NULL,check.names=FALSE)
 self <- data.frame(function_name=gsub('"','',rownames(s$by.self)),s$by.self,row.names=NULL,check.names=FALSE)
 write.csv(total,file.path(folder,paste0(stage,"_by_total.csv")),row.names=FALSE)
 write.csv(self,file.path(folder,paste0(stage,"_by_self.csv")),row.names=FALSE)
 normalized <- sub("^.*::+","",total$function_name)
 selected <- total[normalized %in% c("getGx","getHx","oraculumLi","implicitMasuda","solve_masuda",
  "center_genotype_block","prepareMasuda","Cholesky","crossprod","%*%"),,drop=FALSE]
 if(nrow(selected)) rows[[length(rows)+1L]] <- cbind(stage=stage,selected)
 status[[length(status)+1L]] <- data.frame(stage=stage,status="SAMPLED",detail=paste("Sampled seconds",s$sampling.time))
}
write.csv(do.call(rbind,status),file.path(folder,"profile_status.csv"),row.names=FALSE)
if(length(rows)) write.csv(do.call(rbind,rows),file.path(folder,"component_times.csv"),row.names=FALSE)
if(file.exists(file.path(folder,"timings.csv"))) print(read.csv(file.path(folder,"timings.csv")),row.names=FALSE)
cat("Inclusive costs overlap with their children. Profile times are not benchmark medians.\n")
