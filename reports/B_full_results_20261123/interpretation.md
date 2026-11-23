# Completed B1-B4 genotype-count series

All 20 prepared/reduced workers passed. Five fresh-process same-seed repetitions per scenario; median timings. Pedigree fixed at one million animals and 50,000 markers.

| Scenario | Genotyped | Percent | Total (s) | IQR (s) | Peak RSS (GiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| B1 | 500 | 0.05 | 70.074 | 6.273 | 4.16 |
| B2 | 2,000 | 0.2 | 82.836 | 1.218 | 4.82 |
| B3 | 5,000 | 0.5 | 98.032 | 0.365 | 6.98 |
| B4 | 10,000 | 1 | 133.087 | 0.182 | 11.09 |

The shared full Li cost (7159.086 s in pilot preparation) is excluded and the saved factor is reused. These are not cold-start end-to-end runtimes. Component medians need not sum to total medians. Peak RSS covers each whole worker.

Checks establish same-seed agreement within each scenario, not equality across different genotyped subsets or accuracy against exact PCA. Zero measured errors do not establish byte-for-byte equality of every saved object. All million output rows are retained.

Genotype preparation increases with g; auxiliary internal dimensions are 10237,11965,11235,8208 and are not monotonic. Do not infer linear scaling or one cause of runtime from four scenarios. Counts above 10,000 (1% of the pedigree) are not yet tested.
