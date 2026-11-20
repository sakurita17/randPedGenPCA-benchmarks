# Rebuild an English offline report from verified local and user-transcribed data.
# Never pool unmatched studies or impute runtimes for unfinished experiments.
out <- "reports/three_method_comparison_20261120"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
escape <- function(x) {
 x <- gsub("&","&amp;",as.character(x),fixed=TRUE)
 x <- gsub("<","&lt;",x,fixed=TRUE);gsub(">","&gt;",x,fixed=TRUE)
}
table_html <- function(x) {
 for(k in names(x)) if(is.numeric(x[[k]])) x[[k]] <- round(x[[k]],3)
 x[is.na(x)] <- "Not available"
 paste0("<div class='scroll'><table><tr>",paste0("<th>",escape(names(x)),"</th>",collapse=""),"</tr>",
 paste(apply(x,1,function(r)paste0("<tr>",paste0("<td>",escape(r),"</td>",collapse=""),"</tr>")),collapse=""),"</table></div>")
}
original_cache <- read.csv("reports/optimization/OPT001_target_20261106/summary.csv")
cache_reduced <- do.call(rbind,lapply(c(500,4000),function(g) {
 x <- read.csv(sprintf("reports/optimization/OPT002/final/g%d/summary.csv",g))
 x <- x[x$method %in% c("cholesky","reduced"),]
 data.frame(n=20000,genotyped=g,markers=1000,method=x$method,runs=x$runs,
   median_pca_sec=x$median_pca_sec,median_peak_rss_mib=x$median_peak_rss_mib,
   retained_n=x$retained_n,system_dimension=x$system_dimension,
   max_eigenvalue_relative_error=x$max_eigenvalue_relative_error,
   max_aligned_score_relative_error=x$max_aligned_score_relative_error)
}))
large <- read.csv("reports/reduced_only_results_20261120/summary.csv")
stopifnot(nrow(large)==4L,all(large$runs==5L),all(large$genotyped==10000),all(large$markers==50000))
large$median_pca_min <- large$median_pca_sec/60
large$median_rss_gib <- large$median_peak_rss_mib/1024
write.csv(cache_reduced,file.path(out,"matched_cached_vs_reduced_local.csv"),row.names=FALSE)
# The full current paired medians are not locally downloaded yet.
paired <- expand.grid(n=c(20000,50000,100000),method=c("cholesky","reduced"),stringsAsFactors=FALSE)
paired$genotyped <- 10000;paired$markers <- 50000;paired$runs <- 5
paired$status <- "COMPLETED_REPORTED_RAW_CSV_PENDING"
paired$median_pca_sec <- NA_real_
raw <- "eddie_results/evidence_three_methods_20261120/files"
locations <- c(
 "eddie_A1_n20k_g10k_m50k_20261116/study/runs/full/attempt1",
 "02_A_pedigree_g10k_m50k_20261117/study/experiments/02_A2_n50k_g10k_m50k_20261117/runs/full/attempt1",
 "02_A_pedigree_g10k_m50k_20261117/study/experiments/03_A3_n100k_g10k_m50k_20261117/runs/full/attempt1")
for(i in seq_along(locations)) {
 folder <- file.path(raw,locations[i]); file <- file.path(folder,"summary.csv")
 if(file.exists(file)) {
  x <- read.csv(file)
  stopifnot(nrow(x)==2L,all(x$runs==5L),all(x$n==c(20000,50000,100000)[i]),
   all(x$genotyped==10000),all(x$markers==50000),setequal(x$method,c("cholesky","reduced")),
   all(file.exists(file.path(folder,paste0("g10000_rep",1:5),"COMPLETE"))))
  for(j in seq_len(nrow(x))) {
   k <- which(paired$n==x$n[j] & paired$method==x$method[j])
   paired$median_pca_sec[k] <- x$median_pca_sec[j]
   paired$status[k] <- "COMPLETED_DOWNLOADED_SUMMARY"
   paired$median_peak_rss_mib[k] <- x$median_peak_rss_mib[j]
  }
 }
}
write.csv(paired,file.path(out,"current_eddie_paired_summaries.csv"),row.names=FALSE)
reference <- read.csv("eddie_results/large_20261029_122040_658611/n100000_cFALSE_q4_l20_rep1.csv")
historical <- data.frame(n=reference$n,genotyped=reference$n_genotyped,markers=reference$markers,
 method="original_historical",runs=1,pca_sec=reference$pca_elapsed_sec,q=reference$q,l=reference$l,
 seed=reference$seed)
events <- read.csv(file.path(out,"events.csv"))
# Scientific artifact: only comparable reduced m50000 cases, no mixed-marker curves.
pdf(file.path(out,"reduced_scalability.pdf"),width=10,height=4.5)
par(mfrow=c(1,2),mar=c(4.4,4.5,2.8,1))
plot(large$n/1000,large$median_pca_min,type="b",pch=19,xlab="Pedigree animals (thousands)",
 ylab="Median PCA time (minutes)",main="Reduced + cached Cholesky",ylim=c(0,max(large$median_pca_min)*1.08))
plot(large$n/1000,large$median_rss_gib,type="b",pch=19,xlab="Pedigree animals (thousands)",
 ylab="Median process peak RSS (GiB)",main="10,000 genotyped / 50,000 markers",ylim=c(0,25))
dev.off()
html <- c("<!doctype html><html lang='en'><meta charset='utf-8'><title>Three-method evidence review</title>",
 "<style>body{font:16px/1.5 system-ui;max-width:1250px;margin:35px auto;padding:0 20px;color:#182534}table{border-collapse:collapse}th,td{border:1px solid #bbc9d5;padding:9px;text-align:left}.scroll{overflow-x:auto}h2{margin-top:35px}.note{background:#fff4da;padding:18px;border-left:5px solid #a66a00}</style>",
 "<h1>Three-method comparison and scalability evidence</h1><p>20 November 2026. Working report from local measured outputs and explicitly user-transcribed Eddie evidence.</p>",
 "<div class='note'><strong>What can be concluded now:</strong> factor reuse improved the tested original implementation; reduction improved the tested cached solver; reduced-only completed five repetitions through one million animals. This is <strong>not one controlled three-method experiment</strong>. Current m50,000 paired rows explicitly identify whether their raw summary has been downloaded; missing values remain unavailable. Unfinished timings are never replaced by zero or treated as completed results.</div>",
 "<h2>1. Three implementations</h2><ul><li><strong>Original:</strong> repeated auxiliary construction and solve/factorization requests.</li><li><strong>Cached full Cholesky:</strong> one full non-genotyped factor reused for changing right-hand sides.</li><li><strong>Reduced + cached Cholesky:</strong> exact dependency closure, smaller auxiliary factor, reused. H/PCA retain all original pedigree animals.</li></ul>",
 "<h2>2. Matched original versus cached full — local OPT001</h2><p>Mac, n20,000; 1,000 markers; three fresh single-thread runs per version. Same data/settings within each paired comparison. Both versions here have no reduction. These timings must not be pooled with OPT002 as if all three methods shared one allocation.</p>",table_html(original_cache),
 "<h2>3. Matched cached full versus reduced — local OPT002</h2><p>Separate experiment, same saved datasets, three fresh single-thread runs per method. PCG is excluded from the requested three-method review. Numerical differences shown are relative to the cached reference, not proof of exact leading eigenvalues at large n.</p>",table_html(cache_reduced),
 "<h2>4. Historical original on Eddie</h2>",table_html(historical),
 "<p>Single historical run with 1,000 markers. The known score-scaling diagnostic was nonzero; raw historical score conventions must be checked before an output-equality claim. A 48-hour parent-job termination does not invalidate this completed first PCA. Do not compare its runtime directly with 50,000-marker cases or label the sum of other scenarios/diagnostics as its PCA time.</p>",
 "<h2>5. Current Eddie comparison at 50,000 markers</h2>",table_html(paired),
 "<p>Completion was reported for both methods at n20k,50k,100k. The A1 one-run pilot is not substituted for its five-run median. The old n100k/m1000 user-reported speedups are not substituted for these m50000 cases.</p>",
 "<h2>6. Completed reduced-only scalability</h2><p>Five fresh unprofiled runs per size; same10,000 genotyped animals,50,000 markers, seed123, rho5,q4,l20,50 trace vectors, uncentered H, one thread. PCA elapsed includes Li construction and solver/trace/PCA setup; loading, checks and saving are excluded. RSS is whole-process peak. IQR is dispersion of the middle half of the observations, not a confidence interval.</p>",table_html(large),
 "<p>Retained dependencies18,208; auxiliary dimension8,208 throughout. Preparation stays6.1–8.6s while total PCA grows. Parent depth also grows with the appended descendant cohorts; this is not a pure fixed-depth n-only experiment. The remaining bottleneck is not identified by these aggregate timings.</p><p><a href='reduced_scalability.pdf'>Exportable scalability figure (PDF)</a></p>",
 "<h2>7. Failures, stops, recovery and diagnostic budgets</h2>",table_html(events),
 "<p>TIMEOUT_INTERNAL, TIMEOUT_SCHEDULER, MEMORY_LIMIT, STARTUP_ERROR, STOPPED_INCOMPLETE and NOT_RUN are distinct. A summary job exit1 is not proof that a million-animal numerical algorithm failed. The25-minute diagnostic stops in full-factor preparation; its factor sample time is a censored observation, not final factor/PCA time. Exact cancellation accounting for62295538.1 is pending.</p>",
 "<h2>8. Practical boundary and decision</h2><p>The largest completed paired current scenario reported is100,000 animals. At250,000, the full auxiliary system has240,000 unknowns and preparation was dominated by Matrix::Cholesky (1359.72 sampled seconds,99.96%, before diagnostic termination). Reduced preparation finished in8.748s in the separate diagnostic. This supports continuing the measured large-size study with reduced, not an intrinsic maximum-size claim for full Cholesky. Full500k–1m comparisons were not completed and are not assigned invented timings or speedups.</p>",
 "<h2>9. Accuracy and provenance limits</h2><p>Local original/cache output checks passed at1e-8, and reduced operator validation used1e-10 relative Frobenius checks with small dense references. New large reduced-only checks verify score rows, factor reuse, orthogonality, score scaling, finite outputs and same-seed repeat agreement. Repeat agreement is not exact-eigenvalue validation. Source versions, node variation, requested/granted memory and recovery lineage must accompany final results. Download original per-run CSVs, correctness logs and qacct before publication.</p>",
 "<p>Frozen production references: pedigreeTools4820a1e; randPedGenPCAa85ab85. Original frozen references:3d8914d/f1b8a45; OPT001 reuse references2977ee9/b12eb49. Historical October runtime is not proven to be exactly that later November frozen source. See repository docs/EXPERIMENT_INDEX.md for job/archive hashes.</p></html>")
writeLines(html,file.path(out,"comparison.html"))
cat("Report:",normalizePath(file.path(out,"comparison.html")),"\n")
