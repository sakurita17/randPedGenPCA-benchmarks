# Small reproducible example; explicit matrices are for validation only.
library(randPedGenPCA)
set.seed(42)
ped <- pedigreeTools::pedigree(
    sire = c(0, 0, 1, 1, 3, 3), dam = c(0, 0, 2, 2, 4, 4),
    label = as.character(1:6)
)
M <- matrix(sample(0:2, 120, replace = TRUE), 6,
            dimnames = list(as.character(1:6), NULL))
H <- as.matrix(pedigreeTools::getH(ped, M, centred = "0.5"))
for (center in c(FALSE, TRUE)) {
    K <- H
    if (center) {
        K <- sweep(K, 2, colMeans(K))
        K <- sweep(K, 1, rowMeans(K))
    }
    set.seed(123)
    fit <- rhpca(ped, M, rho = 3, q = 0, l = 6,
                 centredH = center, numVectorsTrace = 50)
    exact <- eigen(K, symmetric = TRUE)
    stopifnot(isTRUE(all.equal(unname(fit$d), exact$values[1:3], tolerance = 1e-8)))
    print(attr(fit, "diagnostics"))
}
