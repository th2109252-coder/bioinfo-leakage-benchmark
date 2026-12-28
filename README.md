# bioinfo-leakage-benchmark

**Quantifying data-leakage inflation in transcriptomic machine-learning benchmarks**

Analysis code for a benchmark study measuring how much four common pipeline
mistakes inflate apparent AUC in gene-expression classification, relative to an
honest cross-validation pipeline. The repository is organized for
reproducibility: every number and figure in the associated manuscript can be
regenerated from the scripts in `src/` (outputs are written to `results/`
and `figures/` locally; they are not committed).

## Overview

Transcriptomic classifiers typically work with n ≈ 10² samples and
p ≈ 10³–10⁴ genes — exactly the regime where evaluation mistakes are most
rewarding. We quantify four leaks:

- **(a) Feature selection on the full data** before train/test splitting
- **(b) Normalization/scaling fit on the full data**
- **(c) Duplicate / near-duplicate samples** leaking across the split
- **(d) Batch confounded with the label**, evaluated with random CV instead of
  leave-one-batch-out

Design: a controlled simulation with known ground truth, five public GEO
cohorts (breast, lung, colon), four classifiers (ridge logistic regression,
Gaussian naive Bayes, nearest centroid, linear SVM), a sensitivity grid
(k, λ, n, duplicate fraction), and a label-permutation null test.
All pipelines use 5-fold CV × 20 repeats, top-50 genes by |t|, fixed seeds.

## Key findings

| Setting | Honest AUC | Leaky AUC | Inflation |
|---|---|---|---|
| Simulation, feature-selection leak | 0.784 | 0.962 | **+0.177** |
| GSE2034 (breast, bone metastasis) | 0.608 | 0.744 | **+0.136** |
| GSE7390 (breast, relapse-free survival) | 0.523 | 0.890 | **+0.367** |
| GSE7390, across 4 classifiers | — | — | +0.367 … +0.400 |
| Permuted labels (pure noise), 3 datasets | ≈ 0.50 | 0.85–0.90 | all 600 permutations > 0.7 |
| Full-data scaling leak, 24 cohort×classifier cells | — | — | ≤ 0.001 (negligible) |

Three conclusions: (1) leakage inflation is largest where the honest signal is
weakest — a near-random cohort can be manufactured into an apparently strong
predictor; (2) inflation is classifier-independent and grows with the number
of selected genes and with p/n, and is not fixed by stronger regularization;
(3) under shuffled labels the leaky pipeline still reports AUC 0.85–0.90,
i.e. it measures selection noise, not biology. A near-ceiling cohort
(GSE19188, honest AUC ≈ 0.978) bounds the claim: where signal is saturating,
leakage has almost no room to inflate.

## Repository structure

```
src/        Experiment scripts (numpy / pandas / matplotlib only, no sklearn)
results/    Generated locally by the scripts (not committed)
figures/    Generated locally by the scripts (not committed)
data/       Cohort provenance, inclusion criteria, exclusion log
Makefile    One-command reproduction of all results
```

## System requirements

- Python ≥ 3.10; numpy ≥ 1.26, pandas ≥ 2.1, matplotlib ≥ 3.6
  (see `requirements.txt`)
- No GPU, no non-standard hardware. Tested on Linux.
- Runtimes on a standard laptop CPU: simulation ~5 s, real cohorts ~1 min,
  sensitivity + permutation ~5 min, expanded cohort×classifier grid ~3 min.

## Installation

```bash
git clone https://github.com/th2109252-coder/bioinfo-leakage-benchmark.git
cd bioinfo-leakage-benchmark
pip install -r requirements.txt
```

## Quick start (demo)

```bash
python3 src/run_experiment.py   # simulation only, ~5 s, no downloads
```

This regenerates `results/metrics_summary.csv` and Figures 1–3. Expected
headline output: honest AUC ≈ 0.784 vs feature-selection-leak AUC ≈ 0.962.

## Reproducing all results

```bash
make all
```

Raw GEO series matrices (~257 MB total) are not committed; scripts download
them from NCBI GEO on first run and cache them under `data/`. All runs use
fixed seeds and are deterministic — reruns reproduce the same CSVs exactly.

### Figure / result → code

| Output | Script | Generated result |
|---|---|---|
| Fig. 1–3, simulation metrics | `src/run_experiment.py` | `results/metrics_summary.csv` |
| Fig. 4, GSE2034/GSE7390 | `src/run_real_data.py` | `results/real_data_summary.csv` |
| Fig. 5 sensitivity, Fig. 6 permutation null | `src/run_sensitivity_permutation.py` | `results/sensitivity_grid.csv`, `results/permutation_null.csv` |
| Fig. 7, 5 cohorts × 4 classifiers | `src/run_expanded.py` | `results/expanded_summary.csv` |

## Data availability

All cohorts are public GEO series, downloaded from NCBI GEO:
GSE2034 and GSE7390 (breast cancer), GSE31210 (lung adenocarcinoma),
GSE17536 (colon cancer), GSE19188 (NSCLC tumour vs healthy). Inclusion
criteria were declared before running contrasts (series matrix available
without login, < 100 MB, parseable binary label, n ≥ 100, ≥ 20 per class);
every attempted candidate and exclusion reason is logged in `data/README.md`.
No human-subject data were collected for this study.

## Citation

If you use this benchmark, please cite the repository (see `CITATION.cff`).
A manuscript describing the study is in preparation; the citation will be
updated with the article DOI on publication.

## License

MIT — see `LICENSE`.

## Contact

Please open a GitHub issue for questions about the code or results.
