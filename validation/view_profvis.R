# Source in RStudio, then call view_profvis("output/profvis_local_20261104/g500").
# Reads saved data; never executes PCA.
view_profvis <- function(folder, open = TRUE) {
  if (!requireNamespace("profvis", quietly = TRUE)) stop("Install profvis first.")
  folder <- normalizePath(folder, mustWork = TRUE)
  rds <- file.path(folder, "profvis.rds")
  source("validation/profvis_utils.R", local = TRUE)
  profile <- if (file.exists(rds)) readRDS(rds) else profvis_from_snapshots(folder)
  if (!inherits(profile, "profvis")) stop("This is not a native profvis profile.")
  html <- file.path(folder, "profile.html")
  if (!file.exists(html)) {
    source("validation/profvis_utils.R", local = TRUE)
    save_profvis_report(profile, html)
  }
  if (open) utils::browseURL(html)
  invisible(profile)
}
