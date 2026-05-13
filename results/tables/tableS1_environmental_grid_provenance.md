**Table S1.** Provenance of the 3,120 environmental-comparison
total reported in the abstract and in Results. Each row covers
one of the five environmental axes; columns give the pair
definition, the design factor counts (datasets × seeds × pairs),
the resulting comparison counts under both KNN backends (RANN
exact KD-tree and Annoy approximate), and the committed CSV from
which each cell is traceable. Every cell traces to a CSV row dump.
Sum check: 1,560 RANN + 1,560 Annoy = 3,120 environmental
comparisons.

| Axis | Pair definition | N pairs | Datasets | Seeds | RANN n | Annoy n | Subtotal | Source (RANN) | Source (Annoy) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BLAS | NETLIB-OpenBLAS, NETLIB-MKL, OpenBLAS-MKL | 3 | 4 | 30 | 360 | 360 | 720 | `results/csv/blas_exact_results.csv` | `results/csv/blas_annoy_results.csv` |
| ISA | AVX-512 vs AVX2, AVX-512 vs SSE 4.2 | 2 | 4 | 30 | 240 | 240 | 480 | `results/csv/isa_rann_results.csv` | `results/csv/isa_annoy_results.csv` |
| Coretype | SkylakeX vs Prescott / Nehalem / Haswell / Zen | 4 | 4 | 30 | 480 | 480 | 960 | `results/csv/coretype_rann.csv` | `results/csv/coretype_annoy.csv` |
| Threading | t1 vs t2, t1 vs t4 | 2 | 4 | 30 | 240 | 240 | 480 | `results/csv/threading_exact_results.csv` | `results/csv/threading_annoy_results.csv` |
| Host vs Docker | host-NETLIB vs Docker-NETLIB, host-OpenBLAS vs Docker-OpenBLAS | 2 | 4 | 30 | 240 | 240 | 480 | `results/csv/host_vs_docker_rann.csv` | `results/csv/host_vs_docker_annoy.csv` |
| **Total environmental** |  |  |  |  | **1560** | **1560** | **3120** |  |  |
