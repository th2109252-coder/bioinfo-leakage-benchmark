# Pilot results summary — data-leakage inflation (simulated data)

All numbers are from actually running `src/run_experiment.py`
(deterministic seeds; runtime ≈ 10 s). Data are **simulated**
(n = 200, p = 2,000 genes, 20 signal genes shifted 0.5 SD, batch shift
0.8 SD on 200 genes), model = ridge logistic regression on top-50 |t| genes,
stratified 5-fold CV × 20 repeats. Source tables:
`metrics_summary.csv` (means/CIs), `metrics_per_fold.csv` (per-fold AUCs),
`fs_leakage_vs_p.csv` (sweep).

## Findings

| Pipeline | Mean AUC | SD across repeats | 95% CI | Inflation |
|---|---|---|---|---|
| Honest CV | 0.784 | 0.037 | 0.768–0.801 | — |
| (a) Feature selection on full data | 0.962 | 0.014 | 0.955–0.968 | **+0.177** |
| (b) Scaling fit on full data | 0.784 | 0.037 | 0.768–0.800 | −0.000 |
| (c) Near-duplicates across split (50% of test copied, noise SD 0.10) | 0.926 | 0.020 | 0.917–0.935 | **+0.142** |
| (d) Batch confounded — leave-one-batch-out | 0.630 | 0.097 | 0.587–0.672 | — |
| (d) Batch confounded — random CV | 0.870 | 0.030 | 0.857–0.883 | **+0.240** vs LOBO |

1. **Feature-selection leakage is the largest single-step leak in the main
   scenario** (+0.177 AUC): selecting top-50 genes using all 200 samples
   before CV turns an honest 0.784 into an apparent 0.962. The leaky
   estimate is also *less variable* across repeats (SD 0.014 vs 0.037),
   i.e. leakage manufactures false confidence as well as false accuracy.
2. **Scaling leakage is negligible here** (−0.000): fitting mean/SD on the
   full data barely moves AUC, because scaling is unsupervised and the
   per-gene statistics are stable at n = 200. This is a useful negative
   result — not all "leaks" matter equally, and review effort should be
   prioritized accordingly (while still fitting preprocessing inside folds
   as a matter of hygiene, since other preprocessing, e.g. supervised
   batch correction or imputation using labels, can leak much more).
3. **Near-duplicates inflate strongly** (+0.142) even with added noise
   (SD 0.10) and only half the test set duplicated. In real cohorts this
   corresponds to technical replicates, repeated samples from the same
   patient, or augmented copies split across folds — group-aware splitting
   is essential.
4. **Batch–label confounding + random CV gives the largest contrast**
   (+0.240 vs leave-one-batch-out). Caveat: this contrast combines leakage
   (the model exploits batch-shifted genes that correlate with the label)
   with genuine distribution shift (a held-out batch is a harder test), so
   it should be read as "random CV overstates transportability by ~0.24 AUC
   in this scenario", not as pure leakage. Leave-one-batch-out AUC (0.630)
   is also below the unconfounded honest AUC (0.784), reflecting smaller,
   class-imbalanced training batches.
5. **Feature-selection inflation grows with p/n** (sweep, n = 200):
   +0.056 (p=200), +0.103 (p=500), +0.203 (p=2,000), +0.284 (p=8,000).
   This is the regime transcriptomics lives in (p ≫ n), which is why this
   leak is especially dangerous there. (Sweep uses 10 repeats and its own
   seeds; its p=2,000 inflation, +0.203, differs from the main
   experiment's +0.177 for that reason.)

## Effect-size interpretation

Inflations of 0.14–0.24 AUC are larger than the improvements typically
claimed between competing methods in benchmark papers (often 0.01–0.05).
Under pilot conditions, pipeline hygiene dominates model choice: a leaky
simple model (0.96) "beats" an honest one (0.78) by far more than any
plausible algorithmic gain. Rankings produced by leaky benchmarks therefore
need not reflect true generalization rankings.

## Limitations

- **Simulated data only**: independent Gaussian genes; no gene–gene
  correlation, count/overdispersion structure, or real batch complexity.
  Absolute AUCs and inflations will differ on real data.
- Single classifier (ridge logistic), single selection rule (top-50 |t|),
  single main (n, p, signal-strength) regime; leak severities are chosen
  scenarios, not measured prevalences.
- Duplicate scenario is stylized (exact fraction/noise); real near-duplicates
  vary in similarity.
- Batch contrast conflates leakage with distribution shift (see finding 4).
- CIs are across simulated repeats (dataset + split resampling), not
  patient-population inference.
- No real-data validation yet — that is the required next step before any
  submission (public GEO cohorts; see `../paper/outline.md`).
