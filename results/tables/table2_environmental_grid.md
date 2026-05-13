**Table 2.** Adjusted Rand Index across the five environmental axes
and the seed-control floor, evaluated with Seurat 5's exact-KNN
backend (RANN). Comparisons are pairwise: each row aggregates
every ordered pair within its axis at the standard `dims = 1:30`
and (for environmental axes) at fixed seed. KNN-graph identity is
the fraction of pairs in which the post-`FindNeighbors` adjacency
matrix is bit-identical between the two configurations.
Sources: `results/csv/{blas_exact,isa_knn_identity,coretype_rann,threading_exact,host_vs_docker_rann,seeds_annoy_vs_rann,*_knn_identity}.csv`.

| Perturbation axis | Comparator (KNN backend) | N pairs | ARI = 1.000 | % ARI = 1.000 | Median ARI | Min ARI | KNN-graph identical |
| --- | --- | --- | --- | --- | --- | --- | --- |
| BLAS (NETLIB / OpenBLAS / MKL) | RANN (exact KD-tree) | 360 | 360 | 100.0% | 1.000 | 1.000 | 100.0% |
| ISA (SSE 4.2 / AVX2 / AVX-512) | RANN (exact KD-tree) | 240 | 240 | 100.0% | 1.000 | 1.000 | 100.0% |
| Coretype (Prescott / Nehalem / Haswell / Zen vs SkylakeX) | RANN (exact KD-tree) | 480 | 480 | 100.0% | 1.000 | 1.000 | 100.0% |
| Threading (1 / 2 / 4) | RANN (exact KD-tree) | 240 | 240 | 100.0% | 1.000 | 1.000 | 100.0% |
| Host vs Docker | RANN (exact KD-tree) | 240 | 240 | 100.0% | 1.000 | 1.000 | 100.0% |
| Seed (30 seeds, fixed environment) | RANN (exact KD-tree) | 116 | 0 | 0.0% | 0.9878 | 0.7934 | 100.0% |
