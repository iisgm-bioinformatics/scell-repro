**Table 4.** Seed-control floor: pairwise ARI between Louvain
clusterings produced under 30 different seeds with the environment
held constant (host, NETLIB, single-thread, `dims = 1:30`). Each
dataset row aggregates the 29 comparisons of seeds 2–30 against
seed 1, evaluated with both Seurat KNN backends. KNN-graph
identity is reported for the RANN backend; the Annoy graph is
stochastic by construction.
Source: `results/csv/seeds_annoy_vs_rann.csv`.

| Dataset | N seed pairs | Median ARI (RANN) | Min ARI (RANN) | IQR (RANN) | Median ARI (Annoy) | Min ARI (Annoy) | IQR (Annoy) | KNN identical (RANN) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PBMC 5K | 29 | 0.9943 | 0.9828 | 0.0061 | 0.9947 | 0.9740 | 0.0016 | 100.0% |
| PBMC 10K | 29 | 0.9824 | 0.9582 | 0.0077 | 0.9799 | 0.9506 | 0.0084 | 100.0% |
| Mouse Brain | 29 | 0.9318 | 0.7934 | 0.0457 | 0.9476 | 0.8707 | 0.0543 | 100.0% |
| Heart E18 | 29 | 0.9924 | 0.9648 | 0.0033 | 0.9965 | 0.9581 | 0.0033 | 100.0% |
