source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "common.R"))
args <- commandArgs(TRUE)
phase <- match.arg(args[1],c("pilot","full")); attempt <- if (length(args)>=2L) args[2] else "attempt1"
check_ready(); grid <- task_grid(phase)
missing <- character(); rows <- list()
for (task in seq_len(nrow(grid))) {
  dir <- task_path(phase,task,attempt)
  if (!file.exists(file.path(dir,"COMPLETE"))) {missing<-c(missing,basename(dir));next}
  x <- read.csv(file.path(dir,"measurements.csv")); a <- read.csv(file.path(dir,"pca_accuracy.csv"))
  stopifnot(nrow(x)==2L,all(x$status=="ok"),isTRUE(a$pass),all(x$score_rows==cfg$n),
    all(x$factor_backend=="CHOLMOD"),all(x$factorization_count==1L))
  if (phase=="pilot" || grid$replicate[task]==1L) {
    ops <- read.csv(file.path(dir,"operator_accuracy.csv"));stopifnot(all(ops$pass))
  }
  rows[[length(rows)+1L]] <- x
}
if (length(missing)) stop("Incomplete tasks (not a successful study): ",paste(missing,collapse=", "))
measurements <- do.call(rbind,rows)
summary <- do.call(rbind,lapply(split(measurements,interaction(measurements$n_genotyped,measurements$method,drop=TRUE)),function(x)
  data.frame(n=x$n[1],genotyped=x$n_genotyped[1],pedigree_percent=x$pedigree_percent[1],method=x$method[1],
    runs=nrow(x),median_pca_sec=median(x$pca_elapsed_sec),median_peak_rss_mib=median(x$peak_process_rss_mib),
    retained_n=x$retained_n[1],internal_dimension=x$system_dimension[1],factor_class=x$factor_class[1])))
summary$speedup_vs_cached_full <- vapply(seq_len(nrow(summary)),function(i)
  summary$median_pca_sec[summary$genotyped==summary$genotyped[i] & summary$method=="cholesky"] /
    summary$median_pca_sec[i],numeric(1))
summary <- summary[order(summary$genotyped,summary$method),]
dest <- file.path(study_home,"runs",phase,attempt)
write.csv(measurements,file.path(dest,"measurements.csv"),row.names=FALSE)
write.csv(summary,file.path(dest,"summary.csv"),row.names=FALSE)
escape <- function(x) {
  x <- gsub("&","&amp;",as.character(x),fixed=TRUE)
  x <- gsub("<","&lt;",x,fixed=TRUE)
  gsub(">","&gt;",x,fixed=TRUE)
}
display <- summary
for (n in c("median_pca_sec","median_peak_rss_mib","speedup_vs_cached_full")) display[[n]] <- round(display[[n]],3)
table <- paste0("<table><tr>",paste0("<th>",escape(names(display)),"</th>",collapse=""),"</tr>",
  paste(apply(display,1,function(r)paste0("<tr>",paste0("<td>",escape(r),"</td>",collapse=""),"</tr>")),collapse=""),"</table>")
writeLines(paste0("<!doctype html><html lang='en'><meta charset='utf-8'><title>Fixed-pedigree genotyping study</title>",
  "<style>body{font:16px system-ui;margin:30px}table{border-collapse:collapse}td,th{border:1px solid #ccd;padding:9px}</style>",
  "<h1>Fixed-pedigree genotyping study: ",phase,"</h1><p>Pedigree size: ",cfg$n,"; markers: ",cfg$markers,
  "; last six generations eligible; original 10% cohort preserved; nested genotype subsets; all pedigree animals retained in PCA.</p>",
  "<p>Subsets through 10% come from the original cohort. Larger subsets retain that cohort and add recovered animals. ",
  "This is not uniform sampling across all six generations at every fraction. Missing marker states are recovered ",
  "by original RNG replay, with exact pedigree and original-genotype equality checks.</p>",
  "<p>Uncentered H, rho=5, q=4, l=20, trace vectors=",cfg$trace_vectors,"; PCA seed=123. ",
  "Both cached direct strategies run in fresh single-threaded processes within the same allocation per pair. ",
  "PCA time includes preparation; input loading and separate correctness checks are excluded. RSS is whole-process peak memory. ",
  "Raw CSVs include hostname, source package versions and scheduler job IDs.</p>",table,
  "<p>PCA error tolerance: 1e-6. Direct Masuda/HX relative Frobenius tolerance: 1e-10 (zero reference absolute tolerance 1e-12). ",
  "The direct checks are one three-column random probe per genotype count, not a universal proof. ",
  "Three full repetitions measure runtime variation, not independent simulated populations or PCA seeds.</p></html>"),
  file.path(dest,"comparison.html"))
if (phase=="pilot") writeLines(normalizePath(dest),file.path(study_home,"PILOT_READY"))
print(summary)
cat("PASSED:",normalizePath(dest),"\n")
