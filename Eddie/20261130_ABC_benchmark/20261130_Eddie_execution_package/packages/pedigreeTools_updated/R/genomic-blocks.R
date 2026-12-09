# BEDMatrix publishes the mapped pointer layout in its installed BEDMatrix.h.
# Only use the layout for the release it was verified against. Other classes
# and releases keep their own subsetting methods.
gx_bed_pointer <- function(source) {
    cls <- class(source)
    if (isS4(source) && identical(as.character(cls), "BEDMatrix") &&
        identical(attr(cls, "package"), "BEDMatrix") &&
        getNamespaceVersion("BEDMatrix") == "2.0.4") {
        ptr <- methods::slot(source, "xptr")
        if (.Call(gx_valid_bed, ptr, as.integer(dim(source)))) return(ptr)
    }
    NULL
}

gx_block_size <- function(n, rhs, markers, requested, copies_source) {
    # Keep the tile bounded even when the host reports no memory estimate.
    # Leave room for the output, R's product temporaries and the pedigree/PCA workspace.
    bytes_per_marker <- 8 * (as.double(n) * (1 + copies_source) + rhs)
    available <- .Call(gx_available_memory)
    budget <- min(64 * 1024^2, max(0, available - 24 * as.double(n) * rhs) / 8)
    as.integer(min(markers, requested, max(1, floor(budget / bytes_per_marker))))
}
