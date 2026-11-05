# Helpers for native profvis reports. No PCA or installation occurs on sourcing.
profvis_source_status <- function() {
  ns <- asNamespace("pedigreeTools")
  functions <- c("getLInv", "getHx", "implicitMasuda", "oraculumLi")
  data.frame(function_name = functions, source_available = vapply(functions, function(n) {
    f <- get(n, envir = ns)
    length(getSrcFilename(f, full.names = TRUE)) > 0L &&
      nzchar(getSrcFilename(f, full.names = TRUE)[1])
  }, logical(1)), row.names = NULL)
}

profvis_find_pandoc <- function() {
  if (rmarkdown::pandoc_available()) return(invisible(TRUE))
  arch <- if (grepl("aarch64|arm64", R.version$arch)) "aarch64" else "x86_64"
  candidates <- c(
    file.path("/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools", arch, "pandoc"),
    "/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/pandoc",
    "/Applications/RStudio.app/Contents/MacOS/pandoc/pandoc"
  )
  found <- candidates[file.exists(candidates)]
  if (length(found)) {
    Sys.setenv(RSTUDIO_PANDOC = dirname(found[1]))
    return(invisible(rmarkdown::pandoc_available()))
  }
  invisible(FALSE)
}

save_profvis_report <- function(profile, file) {
  if (!inherits(profile, "profvis")) stop("Expected a native profvis object.")
  if (!profvis_find_pandoc())
    stop("Pandoc is needed for a self-contained HTML. Open RStudio or set RSTUDIO_PANDOC, then use view_profvis() to export the saved object.")
  htmlwidgets::saveWidget(profile, file = file, selfcontained = TRUE,
                          title = "randPedGenPCA — profvis profile")
  invisible(file)
}
