# OPT-002 reference and incremental patches

reference/ contains code captured before adding the three solver strategies, with original SHA-256 hashes.
patches/ preserves the initial backend implementation, the PCA interface change, and the separate indexed-ancestor traversal improvement.
Prototype and final measurements remain separate in reports/optimization/OPT002/.
Full native profiles/fits and every measurement stay in output/; downloaded genotype data are unchanged.
No explicit precision-block inverse is formed in production code. Tiny dense matrices are used only as numerical test references.
