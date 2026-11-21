# Experimental integration in a private environment, no installed namespace edits.
make_prepared_hx <- function(input, centredH = FALSE, solver = "reduced", block_size = 500L) {
  ns <- asNamespace("pedigreeTools")
  genomic <- prepare_genomic_half(input$Z, block_size, epsilon = .01)
  masuda <- pedigreeTools::prepareMasuda(input$Li, input$genotyped, method = solver)
  env <- new.env(parent = ns)
  env$getGx <- function(M, X, centred, alleleFreq, epsilon, blockSize, na.rm) {
    stopifnot(identical(centred, "0.5"), is.null(alleleFreq), epsilon == .01,
              isTRUE(na.rm), identical(dim(M), dim(input$Z)),
              identical(rownames(M), genomic$ids))
    genomic$apply(X)
  }
  hx <- get("getHx", ns); environment(hx) <- env
  oracle <- function(V) {
    V <- as.matrix(V)
    if (!ncol(V)) return(V)
    if (centredH) V <- sweep(V, 2L, colMeans(V), "-")
    ans <- hx(input$Li, input$Z, V, input$genotyped, input$non_genotyped,
              centred = "0.5", alleleFreq = NULL, epsilon = .01,
              blockSize = block_size, na.rm = TRUE, masuda = masuda)
    if (centredH) ans <- sweep(ans, 2L, colMeans(ans), "-")
    ans
  }
  attr(oracle, "masuda") <- masuda
  attr(oracle, "cache_bytes") <- genomic$cache_bytes
  oracle
}
