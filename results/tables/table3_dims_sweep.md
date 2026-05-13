**Table 3.** Sensitivity of clustering agreement to the `dims`
parameter passed to `FindNeighbors`. Each row aggregates BLAS-pair
comparisons (NETLIB / OpenBLAS / MKL) across all four datasets
and 30 seeds at the indicated `dims` cut. RANN is Seurat's exact
KD-tree backend; Annoy is the default approximate backend.
Sources: `results/csv/sensitivity_dims_ari.csv` (RANN) and
`results/csv/sensitivity_dims_annoy_ari.csv` (Annoy).

| KNN backend | `dims` | N pairs | % ARI = 1.000 | Median ARI | Min ARI |
| --- | --- | --- | --- | --- | --- |
| Annoy (approximate) | 1:50 | 360 | 17.8% | 0.9678 | 0.6919 |
| RANN (exact) | 1:10 | 360 | 100.0% | 1.000 | 1.000 |
| RANN (exact) | 1:20 | 360 | 100.0% | 1.000 | 1.000 |
| RANN (exact) | 1:30 | 360 | 100.0% | 1.000 | 1.000 |
| RANN (exact) | 1:40 | 360 | 100.0% | 1.000 | 1.000 |
| RANN (exact) | 1:50 | 360 | 55.0% | 1.000 | 0.7226 |
