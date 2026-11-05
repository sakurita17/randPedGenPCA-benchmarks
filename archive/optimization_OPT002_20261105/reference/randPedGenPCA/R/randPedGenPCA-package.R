#' randPedGenPCA: Randomized PCA for Pedigree-Based Genomic Relationship Matrices
#'
#' Fast randomized PCA and Hutch++ trace estimation for the implicit H matrix
#' arising in animal breeding, without ever forming H explicitly.  Uses
#' randomized linear algebra (range finder + reduced singular value decomposition) operating through
#' matrix-vector products supplied by \pkg{pedigreeTools}.
#'
#' @keywords internal
#' @importFrom Matrix Matrix qr
#' @importFrom methods is
"_PACKAGE"
