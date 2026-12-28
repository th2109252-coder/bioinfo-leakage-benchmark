# Sensitivity grid summary

One factor at a time around baseline k=50, lambda=1, n=full, duplicate fraction=0.5; paired within repeat (same data/splits); 10 repeats x stratified 5-fold CV. Simulation draws fresh data per repeat; real cohorts are fixed with resampled splits/subsamples. Source: `sensitivity_grid.csv`; figure: `figures/fig5_sensitivity.png`.

## Retained genes k (feature-selection leak)

| dataset | k | honest AUC | leaky AUC | inflation (mean ± 95% CI) |
|---|---|---|---|---|
| GSE2034 | 10 | 0.672 | 0.785 | +0.113 ± 0.007 |
| GSE2034 | 25 | 0.648 | 0.782 | +0.135 ± 0.015 |
| GSE2034 | 50 | 0.633 | 0.744 | +0.111 ± 0.021 |
| GSE2034 | 100 | 0.606 | 0.773 | +0.166 ± 0.018 |
| GSE2034 | 200 | 0.610 | 0.797 | +0.186 ± 0.016 |
| GSE7390 | 10 | 0.487 | 0.805 | +0.318 ± 0.025 |
| GSE7390 | 25 | 0.508 | 0.843 | +0.335 ± 0.032 |
| GSE7390 | 50 | 0.538 | 0.894 | +0.356 ± 0.019 |
| GSE7390 | 100 | 0.552 | 0.953 | +0.400 ± 0.023 |
| GSE7390 | 200 | 0.574 | 0.977 | +0.403 ± 0.027 |
| simulation | 10 | 0.816 | 0.895 | +0.079 ± 0.022 |
| simulation | 25 | 0.799 | 0.936 | +0.137 ± 0.026 |
| simulation | 50 | 0.777 | 0.960 | +0.183 ± 0.040 |
| simulation | 100 | 0.749 | 0.976 | +0.227 ± 0.035 |
| simulation | 200 | 0.714 | 0.991 | +0.277 ± 0.041 |

## Ridge lambda (feature-selection leak)

| dataset | lambda | honest AUC | leaky AUC | inflation (mean ± 95% CI) |
|---|---|---|---|---|
| GSE2034 | 0.1 | 0.619 | 0.716 | +0.097 ± 0.023 |
| GSE2034 | 1 | 0.633 | 0.744 | +0.111 ± 0.021 |
| GSE2034 | 10 | 0.661 | 0.796 | +0.135 ± 0.015 |
| GSE2034 | 100 | 0.685 | 0.816 | +0.131 ± 0.010 |
| GSE7390 | 0.1 | 0.538 | 0.870 | +0.331 ± 0.018 |
| GSE7390 | 1 | 0.538 | 0.894 | +0.356 ± 0.019 |
| GSE7390 | 10 | 0.538 | 0.918 | +0.379 ± 0.021 |
| GSE7390 | 100 | 0.538 | 0.912 | +0.374 ± 0.024 |
| simulation | 0.1 | 0.768 | 0.951 | +0.184 ± 0.040 |
| simulation | 1 | 0.777 | 0.960 | +0.183 ± 0.040 |
| simulation | 10 | 0.794 | 0.971 | +0.177 ± 0.036 |
| simulation | 100 | 0.805 | 0.977 | +0.172 ± 0.031 |

## Sample-size fraction (feature-selection leak)

| dataset | n_fraction | honest AUC | leaky AUC | inflation (mean ± 95% CI) |
|---|---|---|---|---|
| GSE2034 | 0.5 | 0.652 | 0.876 | +0.224 ± 0.057 |
| GSE2034 | 0.75 | 0.633 | 0.790 | +0.157 ± 0.040 |
| GSE2034 | 1 | 0.633 | 0.744 | +0.111 ± 0.021 |
| GSE7390 | 0.5 | 0.534 | 0.956 | +0.422 ± 0.051 |
| GSE7390 | 0.75 | 0.542 | 0.932 | +0.390 ± 0.027 |
| GSE7390 | 1 | 0.538 | 0.894 | +0.356 ± 0.019 |
| simulation | 0.5 | 0.692 | 0.984 | +0.292 ± 0.056 |
| simulation | 0.75 | 0.746 | 0.975 | +0.228 ± 0.029 |
| simulation | 1 | 0.777 | 0.960 | +0.183 ± 0.040 |

## Duplicate fraction (duplicate leak)

| dataset | dup_fraction | honest AUC | leaky AUC | inflation (mean ± 95% CI) |
|---|---|---|---|---|
| GSE2034 | 0 | 0.633 | 0.633 | +0.000 ± 0.000 |
| GSE2034 | 0.25 | 0.633 | 0.708 | +0.075 ± 0.018 |
| GSE2034 | 0.5 | 0.633 | 0.769 | +0.135 ± 0.019 |
| GSE2034 | 1 | 0.633 | 0.902 | +0.268 ± 0.022 |
| GSE7390 | 0 | 0.538 | 0.538 | +0.000 ± 0.000 |
| GSE7390 | 0.25 | 0.538 | 0.671 | +0.133 ± 0.021 |
| GSE7390 | 0.5 | 0.538 | 0.796 | +0.258 ± 0.018 |
| GSE7390 | 1 | 0.538 | 0.990 | +0.452 ± 0.021 |
| simulation | 0 | 0.777 | 0.777 | +0.000 ± 0.000 |
| simulation | 0.25 | 0.777 | 0.860 | +0.083 ± 0.019 |
| simulation | 0.5 | 0.777 | 0.919 | +0.142 ± 0.026 |
| simulation | 1 | 0.777 | 1.000 | +0.222 ± 0.040 |

