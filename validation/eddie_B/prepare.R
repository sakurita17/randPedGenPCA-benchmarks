# Persistent full-Li and nested genotype-input cache. No genotype simulation.
a<-commandArgs(TRUE);stopifnot(length(a)==5L)
original<-normalizePath(a[1]);lib<-normalizePath(a[2]);cache<-a[3];out<-a[4];small<-match.arg(a[5],c("local","eddie"))=="local"
if(file.exists(out))stop("Preparation output exists; preserve the previous attempt.")
dir.create(out,recursive=TRUE)
stage<-function(name,code){cat("START",name,"\n");flush.console();t<-proc.time()[["elapsed"]];value<-force(code);sec<-proc.time()[["elapsed"]]-t;cat("END",name,sec,"seconds\n");flush.console();write.table(data.frame(stage=name,sec),file.path(out,"timings.csv"),sep=",",row.names=FALSE,col.names=!file.exists(file.path(out,"timings.csv")),append=file.exists(file.path(out,"timings.csv")));value}
check<-function(files,md5)stopifnot(identical(unname(tools::md5sum(files)),md5))
expected<-read.csv("original_manifest.csv");check(file.path(original,expected$file),expected$md5)
home<-file.path(original,if(small)"smoke"else"study")
base<-readRDS(file.path(home,"data/reference.rds"))
index<-read.csv(file.path(home,"data/pedigrees.csv"));n<-if(small)1000L else 1000000L
row<-index[index$n==n,];stopifnot(nrow(row)==1L)
pedfile<-normalizePath(file.path(home,row$file))
check(pedfile,row$md5);check(base$data_file,base$data_md5)
old<-file.path(base$base_root,"R-library/4.4")
old_manifest<-read.csv(file.path(home,"data/installed_library_files.csv"));check(old_manifest$file,old_manifest$md5)
stopifnot(file.exists(file.path(lib,"OPT003_READY")),identical(read.csv(file.path(lib,"OPT003_source_versions.csv")),read.csv("source_versions.csv")))
updated<-read.csv(file.path(lib,"OPT003_installed_files.csv"));check(updated$file,updated$md5)
shared<-file.path(dirname(base$base_root),"R-library/4.4")
.libPaths(c(old,shared,.libPaths()))
for(pkg in c("pedigreeTools","randPedGenPCA")){loadNamespace(pkg);stopifnot(startsWith(normalizePath(find.package(pkg)),paste0(normalizePath(old),"/")))}
counts<-if(small)c(5L,20L,50L,100L)else c(500L,2000L,5000L,10000L)
stopifnot(base$g==max(counts),base$markers==if(small)80L else 50000L)
identity<-list(pedigree_file=pedfile,pedigree_md5=row$md5,genotype_file=base$data_file,genotype_md5=base$data_md5,
 n=n,counts=counts,markers=base$markers,selection_seed=500123L,
 library_manifest=old_manifest)
if(dir.exists(cache)){
 stopifnot(file.exists(file.path(cache,"READY")))
 stored<-readRDS(file.path(cache,"identity.rds"));stopifnot(identical(stored,identity))
 files<-read.csv(file.path(cache,"cache_files.csv"));stage("verify_saved_Li_and_inputs",check(file.path(cache,files$file),files$md5))
 cat("REUSED verified full Li; inbreeding was not recalculated.\n")
}else{
 dir.create(cache,recursive=TRUE)
 saveRDS(identity,file.path(cache,"identity.rds"))
 ped<-stage("load_saved_million_pedigree",readRDS(pedfile))
 stopifnot(length(ped@label)==n)
 Li<-stage("build_full_Li_including_inbreeding_once",pedigreeTools::getLInv(ped))
 stopifnot(identical(rownames(Li),ped@label),identical(colnames(Li),ped@label),inherits(Li,"sparseMatrix"))
 stage("save_full_Li",saveRDS(Li,file.path(cache,"Li.rds"),compress=FALSE));rm(Li,ped);gc()
 data<-stage("load_saved_genotypes",readRDS(base$data_file));stopifnot(nrow(data$M)==max(counts),ncol(data$M)==base$markers)
 stage("save_nested_genotype_inputs",{
 RNGkind("Mersenne-Twister","Inversion","Rejection");set.seed(500123L);order<-sample.int(nrow(data$M))
 saveRDS(order,file.path(cache,"master_genotyped_order.rds"))
 inputs<-list()
 for(i in seq_along(counts)){
  g<-counts[i];take<-sort(head(order,g));ids<-rownames(data$M)[take]
  if(g==base$g){path<-base$data_file;hash<-base$data_md5}else{
   path<-normalizePath(cache);path<-file.path(path,paste0("data_g",g,".rds"))
   saveRDS(list(M=data$M[take,,drop=FALSE],n=n,pedigree_file=pedfile,selection_seed=500123L),path,compress=FALSE)
   hash<-unname(tools::md5sum(path))
  }
  write.csv(data.frame(id=ids),file.path(cache,paste0("ids_g",g,".csv")),row.names=FALSE)
  inputs[[i]]<-data.frame(scenario=paste0("B",i),n=n,g=g,markers=base$markers,input=path,md5=hash)
 }
 rm(data);gc();write.csv(do.call(rbind,inputs),file.path(cache,"inputs.csv"),row.names=FALSE)
 })
 files<-list.files(cache,recursive=TRUE);write.csv(data.frame(file=files,md5=unname(tools::md5sum(file.path(cache,files)))),file.path(cache,"cache_files.csv"),row.names=FALSE)
 writeLines("Full Li and B1-B4 nested inputs saved; no new genotype values simulated.",file.path(cache,"READY"))
}
cache<-normalizePath(cache);inputs<-read.csv(file.path(cache,"inputs.csv"))
libraries<-list(reference=normalizePath(old),updated=lib)
manifest<-lapply(libraries,function(x){files<-unlist(lapply(c("pedigreeTools","randPedGenPCA"),function(pkg)list.files(file.path(x,pkg),recursive=TRUE,full.names=TRUE)));data.frame(file=files,md5=unname(tools::md5sum(files)))})
ref<-list(input=inputs$input[nrow(inputs)],input_md5=inputs$md5[nrow(inputs)],Li=file.path(cache,"Li.rds"),
 Li_md5=unname(tools::md5sum(file.path(cache,"Li.rds"))),libraries=libraries,library_manifests=manifest,
 dependency_libraries=shared,mode=if(small)"B_local"else"B_n1m",pedigree_file=pedfile,pedigree_md5=row$md5)
saveRDS(ref,file.path(out,"reference.rds"));write.csv(inputs,file.path(out,"inputs.csv"),row.names=FALSE)
writeLines(cache,file.path(out,"cache_path.txt"));writeLines("Prepared and verified full Li and nested B1-B4 inputs.",file.path(out,"READY"))
