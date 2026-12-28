# Label-permutation null summary

200 label shuffles per dataset, one stratified 5-fold CV per shuffle, k=50, lambda=1. Honest pipeline fits selection in-fold; leaky pipeline selects top-50 genes on the full (shuffled-label) data before splitting. Source: `permutation_null.csv`; figure: `figures/fig6_permutation_null.png`.

| dataset | honest mean | honest 95th pct | honest max | leaky mean | leaky 95th pct | leaky max | leaky > 0.7 | leaky > 0.8 |
|---|---|---|---|---|---|---|---|---|
| simulation | 0.500 | 0.587 | 0.641 | 0.901 | 0.941 | 0.972 | 1.00 | 1.00 |
| GSE2034 | 0.503 | 0.594 | 0.665 | 0.853 | 0.922 | 0.958 | 1.00 | 0.84 |
| GSE7390 | 0.493 | 0.571 | 0.672 | 0.881 | 0.942 | 0.973 | 1.00 | 0.94 |
