utils::globalVariables(c("PCx", "PCy", "colour"))

# Internal helper: projection planes for plot3DWithProj
.makeProjList <- function(A, offsets, ff = 0.1) {
    x <- A[, 1:3, drop = FALSE]
    if (missing(offsets)) {
        rr      <- apply(A, 2, range)
        dd      <- apply(rr, 2, diff)
        offsets <- c(max(rr[, 1]) + dd[1] * ff,
                     min(rr[, 2]) - dd[2] * ff,
                     min(rr[, 3]) - dd[3] * ff)
    }
    xyProj <- xzProj <- yzProj <- x
    xyProj[, 3] <- offsets[3]
    xzProj[, 2] <- offsets[2]
    yzProj[, 1] <- offsets[1]
    list(xyProj, xzProj, yzProj)
}


#' 3D scatter plot of rhpca PC scores
#'
#' Wrapper around \code{rgl::plot3d}.  Requires the \pkg{rgl} package.
#'
#' @param x An object of class \code{rhpca}.
#' @param dims Integer vector of length 3.  Which PCs to plot (default \code{c(1,2,3)}).
#' @param xlab,ylab,zlab Optional axis labels.
#' @param ... Additional arguments passed to \code{rgl::plot3d}.
#'
#' @return Invisibly \code{NULL} (called for its side effects).
#' @export
plot3D <- function(x, dims = c(1, 2, 3), xlab = NULL, ylab = NULL, zlab = NULL, ...) {
    if (!requireNamespace("rgl", quietly = TRUE))
        stop("Package 'rgl' must be installed to use this function.", call. = FALSE)

    ss      <- suppressWarnings(summary(x)$importance)
    has_var <- nrow(ss) == 3L

    lbl <- function(i)
        if (has_var) paste0("PC", dims[i], " (", signif(100 * ss[2L, dims[i]], 3), "%)")
        else paste0("PC", dims[i])

    rgl::plot3d(
        x$x[, dims],
        xlab = if (!is.null(xlab)) xlab else lbl(1),
        ylab = if (!is.null(ylab)) ylab else lbl(2),
        zlab = if (!is.null(zlab)) zlab else lbl(3),
        ...
    )
    invisible(NULL)
}


#' 3D plot of PC scores with projections on coordinate planes
#'
#' @param pc An object of class \code{rhpca}.
#' @param dims Integer vector of length 3.  Which PCs to plot.
#' @param plotProj Logical.  Whether to draw the shadow projections.
#' @param grid Logical.  Whether to draw grid planes.
#' @param col Colour(s) for the points.
#' @param ff Numeric offset for projections as a proportion of the axis range.
#' @param theta,phi Polar coordinates (degrees) for the viewing angle.
#'
#' @return Invisibly \code{NULL} (called for its side effects).
#' @export
plot3DWithProj <- function(pc, dims = c(1, 2, 3), plotProj = TRUE,
                           grid = TRUE, col = 1, ff = 0.5,
                           theta = -45, phi = 25) {
    if (!requireNamespace("rgl", quietly = TRUE))
        stop("Package 'rgl' must be installed to use this function.", call. = FALSE)

    plot3D(pc, dims = dims, col = col, size = 10)
    if (plotProj) {
        sh <- .makeProjList(pc$x[, dims], ff = ff)
        rgl::points3d(sh[[1]], col = col, size = 3)
        rgl::points3d(sh[[2]], col = col, size = 3)
        rgl::points3d(sh[[3]], col = col, size = 3)
    }
    if (grid) {
        rgl::grid3d("x+")
        rgl::grid3d("y-")
        rgl::grid3d("z-")
    }
    rgl::view3d(theta = theta, phi = phi)
    invisible(NULL)
}


#' Add a downsampling index to an rhpca object
#'
#' Stores a subset index in the \code{ds} slot so that \code{plot.rhpca} only
#' draws a manageable number of points.
#'
#' @param pc An object of class \code{rhpca}.
#' @param to Downsampling target.  Interpreted as follows:
#'   \itemize{
#'     \item \code{NA} — keep all individuals.
#'     \item scalar in \eqn{(0, 1)} — proportion to retain.
#'     \item scalar \eqn{\ge 1} — number of individuals to sample.
#'     \item logical or integer vector — used directly for indexing.
#'   }
#'
#' @return Invisibly, the \code{rhpca} object with a \code{ds} slot added.
#' @export
dspc <- function(pc, to = 10000) {
    stopifnot(inherits(pc, "rhpca"))
    nr <- nrow(pc$x)
    if (length(to) == 1L) {
        if (is.na(to)) {
            pc$ds <- seq_len(nr)
            return(invisible(pc))
        }
        stopifnot(to > 0)
        n <- if (to < 1) ceiling(nr * to) else min(as.integer(to), nr)
        pc$ds <- if (n < nr) {
            message("Downsampling to ", n, " individuals.")
            sample.int(nr, n)
        } else {
            seq_len(nr)
        }
    } else {
        pc$ds <- seq_len(nr)[to]
        message("Downsampling to ", length(pc$ds), " individuals.")
    }
    invisible(pc)
}


#' Plot an rhpca object
#'
#' Scatter plot of two principal components.  If the object contains
#' \code{varProps}, the axis labels include the percentage of variance explained.
#' Large datasets can be pre-thinned with \code{\link{dspc}}.
#'
#' @param x An object of class \code{rhpca}.
#' @param dims Integer vector of length 2.  Which PCs to plot (default
#'   \code{c(1, 2)}).
#' @param col Colour(s) for the points.  A vector is subset using the
#'   downsampling index when present.
#' @param xlab,ylab Optional axis labels.
#' @param ... Additional arguments passed to \code{plot}.
#'
#' @return Invisibly \code{NULL} (called for its side effects).
#' @method plot rhpca
#' @export
plot.rhpca <- function(x, dims = c(1, 2), col = NULL, xlab = NULL, ylab = NULL, ...) {
    ss     <- suppressWarnings(summary(x)$importance)
    scores <- x$x
    idx    <- if (!is.null(x$ds)) x$ds else seq_len(nrow(scores))

    pcol    <- if (!is.null(col) && length(col) > 1L) col[idx] else if (!is.null(col)) col else 1L
    has_var <- nrow(ss) == 3L

    xl <- if (!is.null(xlab)) xlab else
        if (has_var) paste0("PC", dims[1], " (", signif(100 * ss[2L, dims[1]], 3), "%)")
        else paste0("PC", dims[1])
    yl <- if (!is.null(ylab)) ylab else
        if (has_var) paste0("PC", dims[2], " (", signif(100 * ss[2L, dims[2]], 3), "%)")
        else paste0("PC", dims[2])

    plot(scores[idx, dims], xlab = xl, ylab = yl, col = pcol, ...)
    invisible(NULL)
}


#' ggplot2 scatter plot of rhpca PC scores
#'
#' Produces a \pkg{ggplot2} scatter plot of two principal components.
#' Axis labels include the percentage of variance explained when \code{varProps}
#' is present.  Large datasets can be pre-thinned with \code{\link{dspc}}.
#'
#' @param x An object of class \code{rhpca}.
#' @param dims Integer vector of length 2.  Which PCs to plot (default
#'   \code{c(1, 2)}).
#' @param colour Colour specification.  Either a single colour string applied to
#'   all points, or a vector with one value per individual used for grouping
#'   (produces a colour legend).
#' @param xlab,ylab Optional axis labels.
#' @param ... Additional arguments passed to \code{ggplot2::geom_point}.
#'
#' @return A \code{ggplot} object.
#' @importFrom ggplot2 autoplot ggplot aes geom_point labs
#' @method autoplot rhpca
#' @export
autoplot.rhpca <- function(x, dims = c(1, 2), colour = NULL,
                           xlab = NULL, ylab = NULL, ...) {
    if (!requireNamespace("ggplot2", quietly = TRUE))
        stop("Package 'ggplot2' must be installed to use autoplot.rhpca.",
             call. = FALSE)

    ss      <- suppressWarnings(summary(x)$importance)
    scores  <- x$x
    idx     <- if (!is.null(x$ds)) x$ds else seq_len(nrow(scores))
    has_var <- nrow(ss) == 3L

    xl <- if (!is.null(xlab)) xlab else
        if (has_var) paste0("PC", dims[1], " (", signif(100 * ss[2L, dims[1]], 3), "%)")
        else paste0("PC", dims[1])
    yl <- if (!is.null(ylab)) ylab else
        if (has_var) paste0("PC", dims[2], " (", signif(100 * ss[2L, dims[2]], 3), "%)")
        else paste0("PC", dims[2])

    df        <- as.data.frame(scores[idx, dims, drop = FALSE])
    names(df) <- c("PCx", "PCy")

    if (!is.null(colour) && length(colour) > 1L) {
        df$colour <- colour[idx]
        p <- ggplot2::ggplot(df, ggplot2::aes(x = PCx, y = PCy,
                                               colour = colour)) +
            ggplot2::geom_point(...)
    } else if (!is.null(colour)) {
        p <- ggplot2::ggplot(df, ggplot2::aes(x = PCx, y = PCy)) +
            ggplot2::geom_point(colour = colour, ...)
    } else {
        p <- ggplot2::ggplot(df, ggplot2::aes(x = PCx, y = PCy)) +
            ggplot2::geom_point(...)
    }

    p + ggplot2::labs(x = xl, y = yl)
}
