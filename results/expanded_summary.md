# Expanded cohorts + multi-classifier results

Script: `src/run_expanded.py` (~175 s, deterministic). Simulation + 5 GEO
cohorts x 4 classifiers (ridge logistic, Gaussian NB, nearest centroid,
linear SVM) x variants (honest, FS leak, scaling leak, duplicate leak),
top-50 |t| genes, stratified 5-fold CV x 20 repeats.
Full numbers: `results/expanded_summary.csv` (CIs), per-fold:
`results/expanded_per_fold.csv`. Figure: `figures/fig7_cohort_classifier_inflation.png`.

New cohorts: GSE31210 lung relapse n=226 (64/162), GSE17536 colon death
n=177 (73/104), GSE19188 NSCLC tumour/healthy n=156 (91/65); all GPL570
p=54,675. Inclusion/exclusion log in `data/README.md`.

Headline (inflation vs honest, range across 4 classifiers):
- Feature-selection leak: simulation +0.166..+0.183; GSE2034 +0.120..+0.136;
  GSE7390 +0.367..+0.400; GSE31210 +0.044..+0.090; GSE17536 +0.146..+0.174;
  GSE19188 -0.000..+0.002 (honest AUC ~0.978, near ceiling).
- Near-duplicate leak: simulation +0.119..+0.143; GSE2034 +0.074..+0.160;
  GSE7390 +0.237..+0.265; GSE31210 +0.026..+0.080; GSE17536 +0.092..+0.157;
  GSE19188 +0.002..+0.007.
- Scaling leak: |inflation| <= 0.001 in all 24 dataset x classifier cells.

Interpretation: inflation is classifier-independent in direction and
similar in magnitude; largest where honest signal is weakest; negligible
only on the near-ceiling tumour-vs-healthy task. No RNA-seq cohort met
the pre-declared series-matrix inclusion criteria (limitation).
