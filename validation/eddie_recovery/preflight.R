# Inspect and preserve the original series; never change scientific source/data.
args <- commandArgs(TRUE)
stopifnot(length(args)==3L, args[1] %in% c("plan","archive"))
mode <- args[1]; original <- normalizePath(args[2]); recovery <- normalizePath(args[3])
verify_manifest <- function(root, manifest) {
  paths <- file.path(root,manifest$file)
  stopifnot(all(file.exists(paths)),identical(unname(tools::md5sum(paths)),manifest$md5))
}
verify_manifest(recovery,read.csv(file.path(recovery,"source_manifest.csv")))
anchor <- read.csv(file.path(recovery,"original_manifest.csv"))
verify_manifest(original,anchor)
stopifnot(identical(read.csv(file.path(original,"source_manifest.csv")),anchor))
small <- identical(Sys.getenv("PCA_SMOKE_TEST"),"1")
home <- file.path(original,if (small) "smoke" else "study")
g <- if (small) 100L else 10000L
m <- if (small) 80L else 50000L
index <- read.csv(file.path(home,"data/pedigrees.csv"))
index <- index[order(index$n),]
stopifnot(identical(as.integer(index$n),if (small) c(400L,600L,1000L) else
  c(50000L,100000L,250000L,500000L,750000L,1000000L)))
reference <- readRDS(file.path(home,"data/reference.rds"))
stopifnot(reference$g==g, reference$markers==m,
  identical(unname(tools::md5sum(reference$data_file)),reference$data_md5))
verify_manifest(home,data.frame(file=index$file,md5=index$md5))
installed <- read.csv(file.path(home,"data/installed_library_files.csv"))
stopifnot(identical(unname(tools::md5sum(installed$file)),installed$md5))
case_dir <- function(row) file.path(home,dirname(dirname(row$file)))
stopifnot(file.exists(file.path(case_dir(index[1,]),"runs/full/attempt1/CASE_PASSED")))
valid_pair <- function(folder,n,r) {
  if (!file.exists(file.path(folder,"COMPLETE"))) return(FALSE)
  x <- read.csv(file.path(folder,"measurements.csv"))
  a <- read.csv(file.path(folder,"pca_accuracy.csv"))
  protocol <- readRDS(file.path(folder,"protocol.rds"))
  c <- protocol$config
  stopifnot(nrow(x)==2L,setequal(x$method,c("cholesky","reduced")),all(x$status=="ok"),
    all(x$n==n),all(x$n_genotyped==g),all(x$markers==m),all(x$replicate==r),
    all(x$score_rows==n),all(x$factor_backend=="CHOLMOD"),all(x$factorization_count==1L),
    nrow(a)==1L,isTRUE(a$pass),c$n==n,c$g==g,c$markers==m,
    c$pca_seed==123L,c$rho==5L,c$q==4L,c$l==20L,c$trace_vectors==50L,!c$centredH,
    all(file.exists(file.path(folder,c("cholesky/fit.rds","reduced/fit.rds")))))
  if (r==1L) stopifnot(all(read.csv(file.path(folder,"operator_accuracy.csv"))$pass))
  TRUE
}
for (r in 1:5) stopifnot(valid_pair(file.path(case_dir(index[1,]),"runs/full/attempt1",
  sprintf("g%d_rep%d",g,r)),index$n[1],r))
record <- file.path(recovery,"record")
if (mode=="plan") {
  if (dir.exists(record)) stop("Recovery record already exists. Inspect it; do not overwrite or resubmit.")
  if (!dir.create(record)) stop("Cannot create an exclusive recovery record.")
  plans <- list(); inventory <- list()
  for (i in seq_len(nrow(index))) {
    row <- index[i,]; folder <- case_dir(row)
    for (r in 1:5) {
      task <- file.path(folder,"runs/full/attempt1",sprintf("g%d_rep%d",g,r))
      accepted <- valid_pair(task,row$n,r)
      if (accepted) {
        files <- list.files(task,recursive=TRUE,full.names=TRUE)
        inventory[[length(inventory)+1L]] <- data.frame(file=files,md5=unname(tools::md5sum(files)))
      }
      plans[[length(plans)+1L]] <- data.frame(n=row$n,scenario=row$scenario,replicate=r,
        action=if (accepted) "REUSE_PASSED" else "RETRY_PAIR",task_folder=task,
        failed_archive=file.path(recovery,"failed",basename(folder),basename(task)))
    }
  }
  plan <- do.call(rbind,plans)
  stopifnot(all(plan$action[plan$n==index$n[1]]=="REUSE_PASSED"))
  for (i in seq.int(2L,nrow(index))) {
    if (any(plan$action[plan$n==index$n[i]]=="RETRY_PAIR") &&
        file.exists(file.path(case_dir(index[i,]),"runs/full/attempt1/CASE_PASSED")))
      stop("A CASE_PASSED marker conflicts with missing successful pairs; inspect before recovery.")
  }
  write.csv(plan,file.path(record,"plan.csv"),row.names=FALSE)
  write.csv(do.call(rbind,inventory),file.path(record,"accepted_files_before.csv"),row.names=FALSE)
  writeLines(reference$base_root,file.path(record,"base_root.txt"))
  writeLines(original,file.path(record,"original_root.txt"))
  saveRDS(reference,file.path(record,"input_reference.rds"))
  jobs <- list()
  for (i in seq.int(2L,nrow(index))) {
    row <- index[i,]; missing <- plan$replicate[plan$n==row$n & plan$action=="RETRY_PAIR"]
    ranges <- if (length(missing)) vapply(split(missing,cumsum(c(TRUE,diff(missing)!=1))),
      function(x) if (length(x)==1L) as.character(x) else paste0(min(x),"-",max(x)),character(1)) else "NONE"
    jobs[[length(jobs)+1L]] <- data.frame(n=row$n,ranges=paste(ranges,collapse=","))
  }
  write.table(do.call(rbind,jobs),file.path(record,"jobs_plan.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(record,"preflight_session.txt"))
  print(with(plan,table(n,action)))
} else {
  plan <- read.csv(file.path(record,"plan.csv"))
  # Hash preservation is checked before moving any incomplete output.
  accepted <- read.csv(file.path(record,"accepted_files_before.csv"))
  stopifnot(identical(unname(tools::md5sum(accepted$file)),accepted$md5))
  moves <- list()
  for (i in which(plan$action=="RETRY_PAIR")) {
    row <- plan[i,]
    if (dir.exists(row$task_folder)) {
      stopifnot(!file.exists(file.path(row$task_folder,"COMPLETE")),!file.exists(row$failed_archive))
      files <- list.files(row$task_folder,recursive=TRUE,full.names=TRUE)
      relative <- substring(files,nchar(row$task_folder)+2L)
      hashes <- unname(tools::md5sum(files))
      dir.create(dirname(row$failed_archive),recursive=TRUE,showWarnings=FALSE)
      if (!file.rename(row$task_folder,row$failed_archive)) stop("Cannot archive failed task safely; stop and inspect.")
      stopifnot(identical(unname(tools::md5sum(file.path(row$failed_archive,relative))),hashes))
      if (length(files)) moves[[length(moves)+1L]] <- data.frame(original_file=files,
        archived_file=file.path(row$failed_archive,relative),md5=hashes)
    }
  }
  write.csv(if (length(moves)) do.call(rbind,moves) else data.frame(original_file=character(),
    archived_file=character(),md5=character()),file.path(record,"archived_failed_files.csv"),row.names=FALSE)
  writeLines("Incomplete task directories preserved; passed tasks unchanged.",file.path(record,"ARCHIVED"))
}
