# Helpers for native profvis reports. No PCA or installation occurs on sourcing.
profvis_source_status <- function() {
  ns <- asNamespace("pedigreeTools")
  functions <- c("getLInv", "getHx", "implicitMasuda", "oraculumLi")
  if (exists("prepareMasuda", envir = ns, inherits = FALSE))
    functions <- c(functions, "prepareMasuda")
  optional <- c("solve_masuda", "masuda_pcg", "masuda_dependency_closure", "getGx")
  functions <- c(functions, optional[vapply(optional, exists, logical(1), envir = ns, inherits = FALSE)])
  data.frame(function_name = functions, source_available = vapply(functions, function(n) {
    f <- get(n, envir = ns)
    length(getSrcFilename(f, full.names = TRUE)) > 0L &&
      nzchar(getSrcFilename(f, full.names = TRUE)[1])
  }, logical(1)), row.names = NULL)
}

# A raw profile stores source paths. Use its saved snapshots when rebuilding,
# since the working package source may have changed after the measurement.
profvis_from_snapshots <- function(folder) {
  raw <- readLines(file.path(folder, "profile.Rprof"), warn = FALSE)
  mapping <- character()
  for (entry in list(c("sources_md5.csv", "source"),
                     c("dependency_sources_md5.csv", "source/pedigreeTools"))) {
    manifest <- file.path(folder, entry[1])
    if (!file.exists(manifest)) next
    records <- read.csv(manifest)
    for (i in seq_len(nrow(records))) {
      snapshot <- file.path(folder, entry[2], basename(records$file[i]))
      if (!file.exists(snapshot) ||
          unname(tools::md5sum(snapshot)) != records$md5[i])
        stop("Missing or modified source snapshot: ", snapshot)
      mapping[records$file[i]] <- normalizePath(snapshot)
    }
  }
  for (i in grep("^#File [0-9]+: ", raw)) {
    prefix <- sub("^(#File [0-9]+: ).*$", "\\1", raw[i])
    path <- substring(raw[i], nchar(prefix) + 1L)
    if (!nzchar(path)) next
    if (!path %in% names(mapping)) stop("No verified source snapshot for: ", path)
    raw[i] <- paste0(prefix, mapping[[path]])
  }
  input <- tempfile(fileext = ".Rprof")
  on.exit(unlink(input))
  writeLines(raw, input)
  profvis::profvis(prof_input = input)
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
