rm(list = ls())

if (file.exists("DESCRIPTION") && requireNamespace("pkgload", quietly = TRUE)) {
    pkgload::load_all(".", quiet = TRUE)
} else {
    library(pedigreeTools)
}

make_ped_case <- function(ped, M, nmf, parents, file = NULL) {
    new_ids <- as.character(seq.int(nmf + 1L, nrow(ped) + nmf))
    id_map <- setNames(new_ids, ped$id)

    sire <- ped$fid
    dam <- ped$mid
    known_sire <- sire != "0"
    known_dam <- dam != "0"
    sire[known_sire] <- id_map[sire[known_sire]]
    dam[known_dam] <- id_map[dam[known_dam]]

    founder <- ped$fid == "0" & ped$mid == "0"
    sire[founder] <- parents$sire[founder]
    dam[founder] <- parents$dam[founder]

    ped_file <- rbind(
        cbind(
            label = as.character(seq_len(nmf)),
            sire = "0",
            dam = "0"
        ),
        cbind(label = new_ids, sire = sire, dam = dam)
    )

    M_case <- M
    rownames(M_case) <- id_map[rownames(M_case)]

    stopifnot(all(rownames(M_case) %in% ped_file[, "label"]))

    if (!is.null(file)) {
        write.table(
            ped_file,
            file = file,
            quote = FALSE,
            row.names = FALSE,
            col.names = FALSE
        )
    }

    list(
        ped_file = ped_file,
        ped = pedigreeTools::pedigree(
            sire = ped_file[, "sire"],
            dam = ped_file[, "dam"],
            label = ped_file[, "label"]
        ),
        M = M_case
    )
}

select_genotypes <- function(ped, M, generations = 16:20,
                             populations = c("A", "B", "AB"),
                             seed = 123) {
    set.seed(seed)
    candidates <- subset(
        ped,
        generation %in% generations & population %in% populations
    )
    ids <- unlist(
        lapply(split(candidates, list(candidates$generation, candidates$population), drop = TRUE), function(x) {
            sample(x$id, floor(0.5 * nrow(x)))
        }),
        use.names = FALSE
    )
    M[ids, , drop = FALSE]
}

data_dir <- "/Users/s2745345/Documents/jortiz_phd/code/jortiz_randpedgenpca/Code/randpedgenpca"
data <- readRDS(file.path(data_dir, "data", "rhpca_large.rds"))

ped <- data$pedigree
M <- data$genoIBS

removed <- ped[ped$generation %in% 0:6, ]$id
ped <- ped[!ped$id %in% removed, ]
ped$fid[ped$fid %in% removed] <- "0"
ped$mid[ped$mid %in% removed] <- "0"
ped$population <- as.character(ped$population)

M <- M[!rownames(M) %in% removed, , drop = FALSE]
M_genotyped <- select_genotypes(ped, M)

out_dir <- file.path("inst", "examples", "gamma_pedigrees")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

founder <- ped$fid == "0" & ped$mid == "0"
pop_A <- ped$population == "A"
pop_B <- ped$population == "B"

# 1) Without Gamma
ped_without_file <- cbind(label = ped$id, sire = ped$fid, dam = ped$mid)
M_without <- M_genotyped
write.table(
    ped_without_file,
    file = file.path(out_dir, "ped_without.ped"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
)
ped_without <- pedigreeTools::pedigree(
    sire = ped_without_file[, "sire"],
    dam = ped_without_file[, "dam"],
    label = ped_without_file[, "label"]
)

# 2) Single metafounder
single_parents <- list(sire = rep("0", nrow(ped)), dam = rep("0", nrow(ped)))
single_parents$sire[founder] <- "1"
single_parents$dam[founder] <- "1"
single <- make_ped_case(
    ped = ped,
    M = M_genotyped,
    nmf = 1,
    parents = single_parents,
    file = file.path(out_dir, "ped_single.ped")
)
ped_single_file <- single$ped_file
ped_single <- single$ped
M_single <- single$M

# 3.1) A from MF1, B from MF2
parents_1 <- list(sire = rep("0", nrow(ped)), dam = rep("0", nrow(ped)))
parents_1$sire[founder & pop_A] <- "1"
parents_1$dam[founder & pop_A] <- "1"
parents_1$sire[founder & pop_B] <- "2"
parents_1$dam[founder & pop_B] <- "2"
multiple1 <- make_ped_case(
    ped = ped,
    M = M_genotyped,
    nmf = 2,
    parents = parents_1,
    file = file.path(out_dir, "ped_multiple1.ped")
)
ped_multiple1 <- multiple1$ped
M_multiple1 <- multiple1$M

# 3.2) A and B from MF1 x MF2
parents_2 <- list(sire = rep("0", nrow(ped)), dam = rep("0", nrow(ped)))
parents_2$sire[founder] <- "1"
parents_2$dam[founder] <- "2"
multiple2 <- make_ped_case(
    ped = ped,
    M = M_genotyped,
    nmf = 2,
    parents = parents_2,
    file = file.path(out_dir, "ped_multiple2.ped")
)
ped_multiple2 <- multiple2$ped
M_multiple2 <- multiple2$M

gamma_single <- getGammaL(ped = ped_single, M = M_single, nmf = 1)
gamma_multiple1 <- getGammaL(ped = ped_multiple1, M = M_multiple1, nmf = 2)
gamma_multiple2 <- getGammaL(ped = ped_multiple2, M = M_multiple2, nmf = 2)
