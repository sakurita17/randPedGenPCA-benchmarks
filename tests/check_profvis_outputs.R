# Rscript tests/check_profvis_outputs.R PROFILE_FOLDER [PREVIOUS_FIT]
args <- commandArgs(TRUE)
if (!length(args)) stop("Specify PROFILE_FOLDER [PREVIOUS_FIT]")
folder <- normalizePath(args[1], mustWork = TRUE)
required <- c("profile.html", "profile.Rprof", "profvis.rds", "fit.rds", "timing.csv",
              "settings.rds", "input_md5.csv", "sources_md5.csv", "dependency_source_status.csv")
stopifnot(all(file.exists(file.path(folder, required))))
timing <- read.csv(file.path(folder, "timing.csv"))
refs <- read.csv(file.path(folder, "dependency_source_status.csv"))
widget <- readRDS(file.path(folder, "profvis.rds"))
fit <- readRDS(file.path(folder, "fit.rds"))
stopifnot(inherits(widget, "profvis"), inherits(widget, "htmlwidget"),
          identical(timing$status, "ok"), identical(timing$profiler, "profvis"),
          all(refs$source_available), all(is.finite(fit$x)), all(is.finite(fit$d)),
          nrow(fit$x) == timing$n, ncol(fit$x) == timing$rho,
          isTRUE(all.equal(fit$x, sweep(fit$u, 2L, fit$d, `*`), tolerance = 1e-12)))
html <- paste(readLines(file.path(folder, "profile.html"), warn = FALSE), collapse = "\n")
stopifnot(grepl("profvis", html, fixed = TRUE), nchar(html) > 10000)
if (length(args) >= 2L) {
  previous <- readRDS(args[2])
  comparisons <- vapply(c("d", "u", "x"), function(field)
    isTRUE(all.equal(fit[[field]], previous[[field]], tolerance = 1e-8)), logical(1))
  print(comparisons)
  if (!all(comparisons)) stop("Previous fit differs beyond tolerance 1e-8; investigate before attributing differences to profiling.")
}
cat("Native profvis files, successful PCA and score convention verified.\n")
