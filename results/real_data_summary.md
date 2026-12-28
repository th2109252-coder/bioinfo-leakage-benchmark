# Real-data validation summary — leakage inflation on public GEO cohorts

All numbers from actually running `src/run_real_data.py` (deterministic
seeds, runtime ≈ 52 s). Same pipeline as the simulation pilot: top-50 genes
by |t|-statistic, ridge logistic regression (λ = 1.0), stratified 5-fold CV
× 20 repeats. Datasets: see `../data/README.md`. Source tables:
`real_data_summary.csv`, `real_data_per_fold.csv`. Figure:
`../figures/fig4_real_vs_simulated_inflation.png`.

## Results

### GSE2034 (n = 286, p = 22,283, bone relapse 69 pos / 217 neg)

| Pipeline | Mean AUC | 95% CI (across repeats) | Inflation vs honest |
|---|---|---|---|
| Honest CV | 0.608 | 0.595–0.622 | — |
| (a) Feature selection on full data | 0.744 | 0.736–0.752 | **+0.136** |
| (b) Scaling fit on full data | 0.608 | 0.595–0.622 | +0.000 |
| (c) Near-duplicates across split | 0.766 | 0.756–0.775 | **+0.157** |
| (d) Batch contrast | unavailable — no batch metadata in series matrix | | |

### GSE7390 (n = 198, p = 22,283, RFS event 91 pos / 107 neg)

| Pipeline | Mean AUC | 95% CI | Inflation vs honest |
|---|---|---|---|
| Honest CV (random splits) | 0.523 | 0.509–0.536 | — |
| (a) Feature selection on full data | 0.890 | 0.885–0.895 | **+0.367** |
| (b) Scaling fit on full data | 0.523 | 0.509–0.537 | +0.000 |
| (c) Near-duplicates across split | 0.780 | 0.766–0.793 | **+0.257** |
| (d) Leave-one-hospital-out (5 sites) | 0.484 | 0.374–0.594 (across sites) | −0.039 vs random CV |

Per-site leave-one-hospital-out AUCs: GUY 0.461, IGR 0.372, JRH 0.601,
KAR 0.627, RH 0.358 — wide site-to-site variation, mean below random-CV.

## Comparison with the simulation pilot

| Leak | Simulation (n=200, p=2,000) | GSE2034 | GSE7390 |
|---|---|---|---|
| (a) Feature selection | +0.177 | +0.136 | **+0.367** |
| (b) Scaling | −0.000 | +0.000 | +0.000 |
| (c) Near-duplicates | +0.142 | +0.157 | +0.257 |
| (d) Batch/site | +0.240 (confounded scenario) | n/a | random CV exceeds leave-site-out by 0.039 |

Findings:
1. **Feature-selection leakage is at least as large on real data as in
   simulation, and much larger when the honest signal is weak.** GSE7390's
   honest AUC is near chance (0.523) yet full-data selection manufactures
   0.890 (+0.367) — screening 22,283 probes with all labels finds a
   50-probe set that separates the full sample by construction. This is
   consistent with the pilot's p/n scaling (real p/n ≈ 78–113 vs pilot
   p/n = 10 at p = 2,000, where inflation was +0.177; the sweep reached
   +0.284 at p/n = 40).
2. **Near-duplicate leakage replicates** (+0.157, +0.257 vs +0.142 simulated)
   at the same constructed severity (50% of test copied with noise
   SD = 0.10 × per-probe SD).
3. **Scaling leakage is negligible on real data too** (+0.000 in both),
   confirming the pilot's negative result.
4. **Site transportability gap is real but smaller than the simulated
   confounded scenario**: random CV (0.523) overstates leave-one-hospital-out
   performance (0.484) by 0.039 on GSE7390, with large per-site spread
   (0.358–0.627). Unlike the simulation, site is not strongly confounded
   with the label here, so this is mostly distribution shift, not leakage
   exploitation — reported as such.

## Caveats

- Honest AUCs are low (0.61, 0.52): a top-50 |t| + ridge-logistic pipeline
  is a deliberately simple, fixed benchmark model, not a tuned prognostic
  signature; GSE7390's binary use of a censored endpoint further depresses
  its level. The estimand is the *inflation contrast*, which is unaffected
  by model quality to first order.
- Two cohorts, both breast cancer, same platform (GPL96): generalization
  to other diseases/platforms (RNA-seq) remains to be shown.
- Duplicate severity is constructed, as in the pilot; real duplicate
  prevalence/similarity varies.
- CIs are across CV repeats (split resampling) or sites, not
  patient-population inference.
