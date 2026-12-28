#!/usr/bin/env python3
"""
Quantifying data-leakage inflation in transcriptomic ML benchmarks (pilot).

Simulated gene-expression-like data. Compares an honest cross-validation
pipeline against four leaky variants:
  (a) feature selection on the full data before splitting
  (b) scaling (mean/SD) fit on the full data
  (c) near-duplicate samples leaking across the split
  (d) batch confounded with the label (random CV vs leave-one-batch-out)

Logistic regression (ridge, IRLS/Newton) and AUC (rank statistic) are
implemented with numpy only. Deterministic: all randomness from fixed seeds.

Outputs (relative to repo root):
  results/metrics_per_fold.csv
  results/metrics_summary.csv
  results/fs_leakage_vs_p.csv
  figures/fig1_auc_by_pipeline.png
  figures/fig2_inflation.png
  figures/fig3_fs_leakage_vs_p.png
"""
import os
import time

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")

# ----------------------------- simulation ---------------------------------
N_SAMPLES = 200          # samples
N_GENES = 2000           # genes (features)
N_SIGNAL = 20            # truly differentially expressed genes
EFFECT = 0.5             # per-gene mean shift (SD units) for signal genes
N_BATCH_GENES = 200      # genes shifted by batch
BATCH_SHIFT = 0.8        # batch mean shift (SD units)
TOP_K = 50               # features selected
RIDGE = 1.0              # L2 penalty (on standardized features)
N_REPEATS = 20           # repeated CV with different data + splits
N_FOLDS = 5
DUP_FRACTION = 0.5       # fraction of test samples copied (noisily) into train
DUP_NOISE = 0.10         # SD of noise added to duplicated samples
BASE_SEED = 20261228


def simulate(rng, n_genes=N_GENES, confounded=False):
    """Return X (n x p), y (n,), batch (n,). Balanced labels."""
    n = N_SAMPLES
    y = np.array([0] * (n // 2) + [1] * (n - n // 2))
    rng.shuffle(y)
    if confounded:
        # Batch strongly associated with label: P(batch=1|y=1)=0.85,
        # P(batch=1|y=0)=0.15.
        p_batch = np.where(y == 1, 0.85, 0.15)
        batch = (rng.random(n) < p_batch).astype(int)
    else:
        batch = rng.integers(0, 2, n)
    X = rng.standard_normal((n, n_genes))
    # true signal: first N_SIGNAL genes shifted in cases
    X[y == 1, :N_SIGNAL] += EFFECT
    # batch effect on a disjoint block of genes
    b0, b1 = N_SIGNAL, N_SIGNAL + N_BATCH_GENES
    X[batch == 1, b0:b1] += BATCH_SHIFT
    return X, y, batch


# ------------------------- model: ridge logistic ---------------------------
def fit_logistic(X, y, ridge=RIDGE, iters=50):
    """IRLS/Newton ridge logistic regression. X assumed standardized."""
    n, d = X.shape
    Xb = np.hstack([np.ones((n, 1)), X])
    w = np.zeros(d + 1)
    pen = np.eye(d + 1) * ridge
    pen[0, 0] = 0.0  # do not penalize intercept
    for _ in range(iters):
        z = Xb @ w
        p = 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))
        g = Xb.T @ (p - y) + pen @ w
        s = np.clip(p * (1 - p), 1e-9, None)
        H = (Xb.T * s) @ Xb + pen
        step = np.linalg.solve(H, g)
        w -= step
        if np.max(np.abs(step)) < 1e-8:
            break
    return w


def predict_score(X, w):
    return np.hstack([np.ones((X.shape[0], 1)), X]) @ w


def auc(y, score):
    """Rank-based AUC (Mann-Whitney), ties handled by average ranks."""
    order = np.argsort(score, kind="mergesort")
    ranks = np.empty(len(score), dtype=float)
    s_sorted = score[order]
    i = 0
    while i < len(score):
        j = i
        while j + 1 < len(score) and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    n_pos = int(y.sum())
    n_neg = len(y) - n_pos
    return float((ranks[y == 1].sum() - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg))


def t_stats(X, y):
    """Two-sample t-statistic per feature (vectorized)."""
    X1, X0 = X[y == 1], X[y == 0]
    m1, m0 = X1.mean(0), X0.mean(0)
    v1, v0 = X1.var(0, ddof=1), X0.var(0, ddof=1)
    denom = np.sqrt(v1 / len(X1) + v0 / len(X0) + 1e-12)
    return (m1 - m0) / denom


def select_top_k(X, y, k=TOP_K):
    return np.argsort(-np.abs(t_stats(X, y)))[:k]


def stratified_folds(y, n_folds, rng):
    idx0 = np.where(y == 0)[0]; rng.shuffle(idx0)
    idx1 = np.where(y == 1)[0]; rng.shuffle(idx1)
    folds = []
    for f in range(n_folds):
        test = np.sort(np.concatenate([idx0[f::n_folds], idx1[f::n_folds]]))
        train = np.setdiff1d(np.arange(len(y)), test)
        folds.append((train, test))
    return folds


# ------------------------------ pipelines ----------------------------------
def run_fold(X, y, train, test, variant, rng, precomp):
    """Fit on train, return test AUC for one pipeline variant."""
    Xtr, ytr = X[train].copy(), y[train].copy()
    Xte, yte = X[test], y[test]

    if variant == "leaky_duplicates":
        # Noisy copies of a fraction of TEST samples enter training.
        n_dup = int(DUP_FRACTION * len(test))
        dup_idx = rng.choice(test, size=n_dup, replace=False)
        Xtr = np.vstack([Xtr, X[dup_idx] + DUP_NOISE * rng.standard_normal((n_dup, X.shape[1]))])
        ytr = np.concatenate([ytr, y[dup_idx]])

    # scaling
    if variant == "leaky_scaling":
        mu, sd = precomp["full_mu"], precomp["full_sd"]
    else:
        mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-12
    Xtr_s = (Xtr - mu) / sd
    Xte_s = (Xte - mu) / sd

    # feature selection
    if variant == "leaky_feature_selection":
        feats = precomp["full_feats"]
    else:
        feats = select_top_k(Xtr_s, ytr)

    w = fit_logistic(Xtr_s[:, feats], ytr)
    return auc(yte, predict_score(Xte_s[:, feats], w))


def honest_fold(X, y, train, test):
    """Honest pipeline: everything fit inside the training fold."""
    mu, sd = X[train].mean(0), X[train].std(0) + 1e-12
    Xtr_s = (X[train] - mu) / sd
    Xte_s = (X[test] - mu) / sd
    feats = select_top_k(Xtr_s, y[train])
    w = fit_logistic(Xtr_s[:, feats], y[train])
    return auc(y[test], predict_score(Xte_s[:, feats], w))


VARIANTS = ["honest", "leaky_feature_selection", "leaky_scaling",
            "leaky_duplicates"]


def main_experiment():
    rows = []
    for rep in range(N_REPEATS):
        rng = np.random.default_rng(BASE_SEED + rep)
        X, y, batch = simulate(rng)
        precomp = {
            "full_mu": X.mean(0),
            "full_sd": X.std(0) + 1e-12,
            "full_feats": select_top_k((X - X.mean(0)) / (X.std(0) + 1e-12), y),
        }
        folds = stratified_folds(y, N_FOLDS, rng)
        for f, (train, test) in enumerate(folds):
            for variant in VARIANTS:
                a = run_fold(X, y, train, test, variant, rng, precomp)
                rows.append(dict(experiment="main", repeat=rep, fold=f,
                                 variant=variant, auc=a))

        # (d) batch confounded with label: random CV vs leave-one-batch-out
        rng_c = np.random.default_rng(BASE_SEED + 10000 + rep)
        Xc, yc, bc = simulate(rng_c, confounded=True)
        for f, (train, test) in enumerate(stratified_folds(yc, N_FOLDS, rng_c)):
            a = honest_fold(Xc, yc, train, test)
            rows.append(dict(experiment="batch_confounded", repeat=rep, fold=f,
                             variant="leaky_batch_random_cv", auc=a))
        for b in (0, 1):
            test = np.where(bc == b)[0]
            train = np.where(bc != b)[0]
            # A batch may contain both classes (85/15 mix) so AUC is defined.
            a = honest_fold(Xc, yc, train, test)
            rows.append(dict(experiment="batch_confounded", repeat=rep, fold=b,
                             variant="honest_leave_one_batch_out", auc=a))
    return pd.DataFrame(rows)


def fs_leakage_sweep():
    """Feature-selection leakage inflation as a function of #genes p."""
    rows = []
    for n_genes in (200, 500, 2000, 8000):
        for rep in range(10):
            rng = np.random.default_rng(BASE_SEED + 20000 + rep)
            X, y, _ = simulate(rng, n_genes=n_genes)
            precomp = {
                "full_mu": X.mean(0), "full_sd": X.std(0) + 1e-12,
                "full_feats": select_top_k((X - X.mean(0)) / (X.std(0) + 1e-12), y),
            }
            for train, test in stratified_folds(y, N_FOLDS, rng):
                a_h = run_fold(X, y, train, test, "honest", rng, precomp)
                a_l = run_fold(X, y, train, test, "leaky_feature_selection",
                               rng, precomp)
                rows.append(dict(n_genes=n_genes, repeat=rep,
                                 auc_honest=a_h, auc_leaky_fs=a_l,
                                 inflation=a_l - a_h))
    return pd.DataFrame(rows)


# ------------------------------ reporting ----------------------------------
LABELS = {
    "honest": "Honest CV",
    "leaky_feature_selection": "(a) Feature selection\non full data",
    "leaky_scaling": "(b) Scaling fit\non full data",
    "leaky_duplicates": "(c) Near-duplicates\nacross split",
    "leaky_batch_random_cv": "(d) Batch confounded\nrandom CV",
    "honest_leave_one_batch_out": "(d) Batch confounded\nleave-batch-out",
}
ORDER = ["honest", "leaky_feature_selection", "leaky_scaling",
         "leaky_duplicates", "honest_leave_one_batch_out",
         "leaky_batch_random_cv"]


def summarize(df):
    # Per-repeat means first (folds within a repeat share one dataset),
    # then mean / SD / 95% CI across repeats.
    per_rep = df.groupby(["variant", "repeat"])["auc"].mean().reset_index()
    out = []
    for variant in ORDER:
        vals = per_rep.loc[per_rep.variant == variant, "auc"].values
        if len(vals) == 0:
            continue
        mean, sd = vals.mean(), vals.std(ddof=1)
        ci = 1.96 * sd / np.sqrt(len(vals))
        out.append(dict(variant=variant, n_repeats=len(vals),
                        auc_mean=mean, auc_sd_across_repeats=sd,
                        ci95_low=mean - ci, ci95_high=mean + ci))
    summ = pd.DataFrame(out)
    honest = summ.loc[summ.variant == "honest", "auc_mean"].iloc[0]
    lobo = summ.loc[summ.variant == "honest_leave_one_batch_out",
                    "auc_mean"].iloc[0]
    baseline = {v: honest for v in ORDER}
    baseline["leaky_batch_random_cv"] = lobo
    baseline["honest_leave_one_batch_out"] = lobo
    summ["baseline_auc"] = summ.variant.map(baseline)
    summ["inflation_vs_baseline"] = summ.auc_mean - summ.baseline_auc
    return summ, per_rep


def make_figures(df, summ, per_rep, sweep):
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False})
    colors = {"honest": "#2c7fb8", "honest_leave_one_batch_out": "#2c7fb8"}

    # Fig 1: AUC by pipeline (per-repeat means, jittered) + mean/CI
    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    rng = np.random.default_rng(0)
    for i, variant in enumerate(ORDER):
        vals = per_rep.loc[per_rep.variant == variant, "auc"].values
        c = colors.get(variant, "#d95f02")
        ax.scatter(i + rng.normal(0, 0.05, len(vals)), vals, s=28,
                   color=c, alpha=0.65, edgecolors="white", linewidths=0.5,
                   zorder=3)
        row = summ[summ.variant == variant].iloc[0]
        ax.errorbar(i, row.auc_mean,
                    yerr=[[row.auc_mean - row.ci95_low],
                          [row.ci95_high - row.auc_mean]],
                    color="black", capsize=5, lw=1.6, zorder=4)
        ax.plot([i - 0.22, i + 0.22], [row.auc_mean] * 2, color="black",
                lw=2.2, zorder=4)
    ax.axhline(0.5, color="grey", ls="--", lw=1)
    ax.text(len(ORDER) - 0.4, 0.505, "chance (0.5)", color="grey",
            fontsize=8, ha="right")
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([LABELS[v] for v in ORDER], fontsize=8.5)
    ax.set_ylabel("Test AUC (mean over 5 folds, per repeat)")
    ax.set_ylim(0.42, 1.02)
    ax.set_title("Apparent AUC by pipeline: honest vs leaky variants\n"
                 f"(simulated expression, n={N_SAMPLES}, p={N_GENES}, "
                 f"{N_REPEATS} repeats; points = repeats, bar = mean ± 95% CI)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig1_auc_by_pipeline.png"), dpi=300)
    plt.close(fig)

    # Fig 2: inflation vs honest baseline
    plot_variants = ["leaky_feature_selection", "leaky_scaling",
                     "leaky_duplicates", "leaky_batch_random_cv"]
    sub = summ.set_index("variant").loc[plot_variants]
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    bars = ax.barh([LABELS[v].replace("\n", " ") for v in plot_variants],
                   sub.inflation_vs_baseline, color="#d95f02", alpha=0.85)
    for bar, val in zip(bars, sub.inflation_vs_baseline):
        ax.text(val + 0.004, bar.get_y() + bar.get_height() / 2,
                f"+{val:.3f}", va="center", fontsize=10)
    ax.axvline(0, color="black", lw=1)
    ax.set_xlabel("AUC inflation vs honest baseline\n"
                  "(batch variant vs leave-one-batch-out; others vs honest CV)")
    ax.set_title("How much each leak inflates apparent AUC")
    ax.invert_yaxis()
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig2_inflation.png"), dpi=300)
    plt.close(fig)

    # Fig 3: FS leakage vs number of genes
    g = sweep.groupby("n_genes").agg(
        honest=("auc_honest", "mean"), leaky=("auc_leaky_fs", "mean"),
        infl=("inflation", "mean"),
        infl_sd=("inflation", "std")).reset_index()
    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    ax.errorbar(g.n_genes, g.infl, yerr=1.96 * g.infl_sd / np.sqrt(50),
                marker="o", color="#d95f02", capsize=4, lw=1.8)
    ax.axhline(0, color="grey", ls="--", lw=1)
    ax.set_xscale("log")
    ax.set_xticks(g.n_genes)
    ax.set_xticklabels([str(int(v)) for v in g.n_genes])
    ax.set_xlabel("Number of genes screened (p, log scale; n = 200 fixed)")
    ax.set_ylabel("AUC inflation from full-data\nfeature selection")
    ax.set_title("Feature-selection leakage grows with p/n\n"
                 "(mean over 10 repeats × 5 folds, ± 95% CI)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig3_fs_leakage_vs_p.png"), dpi=300)
    plt.close(fig)
    return g


def main():
    t0 = time.time()
    os.makedirs(RESULTS, exist_ok=True)
    os.makedirs(FIGURES, exist_ok=True)
    df = main_experiment()
    sweep = fs_leakage_sweep()
    summ, per_rep = summarize(df)
    g = make_figures(df, summ, per_rep, sweep)

    df.to_csv(os.path.join(RESULTS, "metrics_per_fold.csv"), index=False)
    summ.to_csv(os.path.join(RESULTS, "metrics_summary.csv"), index=False)
    sweep.to_csv(os.path.join(RESULTS, "fs_leakage_vs_p.csv"), index=False)

    pd.set_option("display.width", 120)
    print(summ.round(4).to_string(index=False))
    print("\nFS leakage sweep (means):")
    print(g.round(4).to_string(index=False))
    print(f"\nRuntime: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
