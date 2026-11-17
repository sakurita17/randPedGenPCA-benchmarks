# Nested descendant extension; no original parent or genotype is changed.
extend_pedigree <- function(base, max_n, cohort, seed) {
  b <- length(base@label)
  stopifnot(identical(base@label,as.character(seq_len(b))), max_n>b, cohort>=4L)
  sire <- dam <- rep(NA_integer_,max_n)
  sire[seq_len(b)] <- base@sire; dam[seq_len(b)] <- base@dam
  # Parents of the first extension cohort come from the final A1 generation.
  previous <- seq.int(b-b/10L+1L,b)
  set.seed(seed)
  for (start in seq.int(b+1L,max_n,by=cohort)) {
    index <- seq.int(start,min(max_n,start+cohort-1L))
    split <- length(previous) %/% 2L
    sire[index] <- previous[sample.int(split,length(index),replace=TRUE)]
    dam[index] <- previous[split+sample.int(length(previous)-split,length(index),replace=TRUE)]
    previous <- index
  }
  labels <- as.character(seq_len(max_n))
  # Parent indices remain valid for every prefix and earlier than the offspring.
  stopifnot(all(sire[!is.na(sire)] < which(!is.na(sire))),
    all(dam[!is.na(dam)] < which(!is.na(dam))))
  methods::new("pedigree",sire=sire,dam=dam,label=labels)
}
prefix_pedigree <- function(ped,n) {
  methods::new("pedigree",sire=ped@sire[seq_len(n)],dam=ped@dam[seq_len(n)],label=ped@label[seq_len(n)])
}
