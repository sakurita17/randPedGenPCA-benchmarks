source(file.path(dirname(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])),"common.R"))
if (file.exists(file.path(data_dir,"READY"))) {check_ready();cat("Pedigrees already verified.\n");quit(status=0)}
if (dir.exists(data_dir)) stop("Incomplete preparation exists. Preserve it and use a fresh bundle directory.")
stopifnot(file.exists(file.path(base_home,"PILOT_READY")))
# A1's five repetitions must have completed before the larger series starts.
for (r in seq_len(cfg$repeats)) stopifnot(file.exists(file.path(base_home,"runs/full/attempt1",
  sprintf("g%d_rep%d",cfg$g,r),"COMPLETE")))
check_packages()
dir.create(data_dir,recursive=TRUE)
original_manifest <- read.csv(file.path(base_root,"source_manifest.csv"))
stopifnot(identical(unname(tools::md5sum(file.path(base_root,original_manifest$file))),original_manifest$md5))
datasets <- read.csv(file.path(base_home,"data/datasets.csv"))
stopifnot(nrow(datasets)==1L)
path <- normalizePath(file.path(base_home,"data",datasets$file))
hash <- unname(tools::md5sum(path)); stopifnot(identical(hash,datasets$md5))
data <- readRDS(path)
stopifnot(data$n==cfg$base_n,nrow(data$M)==cfg$g,ncol(data$M)==cfg$markers)
saveRDS(list(base_root=base_root,data_file=path,data_md5=hash,base_n=cfg$base_n,g=cfg$g,
  markers=cfg$markers,extension_seed=cfg$extension_seed,extension_cohort=cfg$extension_cohort,
  reduced_retained=readRDS(file.path(base_home,"runs/pilot/attempt1",sprintf("g%d_rep1",cfg$g),
    "reduced/solver_diagnostics.rds"))$retained_n,
  source_manifest=original_manifest,created=Sys.time()),reference_file)
installed <- unlist(lapply(c("pedigreeTools","randPedGenPCA"),function(pkg)
  list.files(find.package(pkg),full.names=TRUE,recursive=TRUE)))
write.csv(data.frame(file=installed,md5=unname(tools::md5sum(installed))),
  file.path(data_dir,"installed_library_files.csv"),row.names=FALSE)
source(file.path(study_root,"validation/eddie_pedigree/extend.R"))
time <- system.time(master <- extend_pedigree(data$ped,max(scenario_sizes),cfg$extension_cohort,cfg$extension_seed))[["elapsed"]]
stopifnot(identical(prefix_pedigree(master,cfg$base_n),data$ped))
rows <- list()
for (n in scenario_sizes) {
  home <- file.path(study_home,"experiments",scenario_name(n),"data")
  dir.create(home,recursive=TRUE)
  ped <- prefix_pedigree(master,n)
  stopifnot(identical(prefix_pedigree(ped,cfg$base_n),data$ped))
  target <- file.path(home,"pedigree.rds"); saveRDS(ped,target,compress=FALSE)
  rows[[length(rows)+1L]] <- data.frame(scenario=paste0("A",match(n,scenario_sizes)+1L),n=n,
    genotyped=cfg$g,markers=cfg$markers,g_percent=100*cfg$g/n,
    file=substring(target,nchar(study_home)+2L),md5=unname(tools::md5sum(target)),
    extension_generation_count=ceiling((n-cfg$base_n)/cfg$extension_cohort))
  cat("Saved",scenario_name(n),"; same original genotype file\n")
}
write.csv(do.call(rbind,rows),file.path(data_dir,"pedigrees.csv"),row.names=FALSE)
saveRDS(list(config=cfg,sizes=scenario_sizes,extension_sec=time),file.path(data_dir,"config.rds"))
# Small independent dense validation of the descendant-extension design.
small <- readRDS(file.path(base_home,"validation/fixture.rds"))$data$ped
small_n <- length(small@label)
stopifnot(small_n==200L)
expanded <- extend_pedigree(small,small_n*2L,small_n,cfg$extension_seed)
A <- as.matrix(pedigreeTools::getA(small)); Ae <- as.matrix(pedigreeTools::getA(expanded))
err <- norm(Ae[seq_len(small_n),seq_len(small_n)]-A,"F")/norm(A,"F")
stopifnot(err<=cfg$operator_tolerance,identical(unname(tools::md5sum(path)),hash))
write.csv(data.frame(check=c("original_parent_prefix_identical","shared_genotype_file_unchanged",
  "small_dense_original_relationships_preserved"),pass=TRUE,
  relative_error=c(0,0,err)),file.path(data_dir,"extension_checks.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(data_dir,"session_info.txt"))
check_sources()
writeLines("Nested descendant pedigrees prepared; original A1 input is read-only.",file.path(data_dir,"READY"))
cat("READY:",data_dir,"\n")
