#!/usr/bin/env python3
"""
Real-data validation: honest vs leaky pipelines on two public GEO cohorts.

Datasets (series-matrix files cached in data/, see data/README.md):
  GSE2034  breast cancer, n=286, label = bone relapse (69 pos / 217 neg),
           GPL96, values on raw intensity scale -> log2(x+1) applied.
  GSE7390  breast cancer, n=198, label = relapse-free-survival event e.rfs
           (91 pos / 107 neg; binary use of a censored endpoint, caveat
           documented), GPL96, values already log-scale. Hospital site
           (5 sites) used as batch for leave-one-site-out evaluation.

Pipelines mirror the simulation pilot exactly (top-50 |t| genes, ridge
logistic, stratified 5-fold CV x 20 repeats, deterministic seeds):
  honest / (a) feature selection on full data / (b) scaling on full data /
  (c) near-duplicates across split / (d) GSE7390 only: random CV vs
  leave-one-hospital-out. GSE2034 has no batch metadata in the series
  matrix, so (d) is unavailable there (stated, not imputed).

Outputs: results/real_data_per_fold.csv, results/real_data_summary.csv,
figures/fig4_real_vs_simulated_inflation.png
"""
import gzip
import os
import sys
import time

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_experiment import (fit_logistic, predict_score, auc, select_top_k,
                            stratified_folds, TOP_K, DUP_FRACTION, DUP_NOISE)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")
BASE_SEED = 20261228
N_REPEATS = 20
N_FOLDS = 5


def parse_series_matrix(path):
    """Return (X samples x probes, characteristics dict key -> list)."""
    chars = {}
    header = None
    rows = []
    with gzip.open(path, "rt", errors="replace") as f:
        in_table = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            parts = line.rstrip("\n").split("\t")
            vals = [p.strip('"') for p in parts[1:]]
            if not in_table:
                if parts[0].startswith("!Sample_characteristics"):
                    if vals and ": " in vals[0]:
                        key = vals[0].split(": ")[0]
                        chars[key] = [v.split(": ", 1)[-1] for v in vals]
                continue
            if header is None:
                header = vals
                continue
            rows.append([float(v) if v not in ("", "null") else np.nan
                         for v in vals])
    X = np.array(rows, dtype=float).T  # samples x probes
    return X, chars


def load_dataset(acc):
    X, chars = parse_series_matrix(
        os.path.join(DATA, f"{acc}_series_matrix.txt.gz"))
    if acc == "GSE2034":
        y = np.array([int(v) for v in
                      chars["bone relapses (1=yes, 0=no)"]])
        batch = None
        X = np.log2(np.clip(X, 0, None) + 1.0)  # raw intensities
    elif acc == "GSE7390":
        y = np.array([int(v) for v in chars["e.rfs"]])
        batch = np.array(chars["hospital"])
    else:
        raise ValueError(acc)
    # Drop probes with any missing value (declared, unsupervised).
    keep = ~np.isnan(X).any(axis=0)
    return X[:, keep], y, batch


def run_fold(X, y, train, test, variant, rng, precomp):
    Xtr, ytr = X[train].copy(), y[train].copy()
    Xte, yte = X[test], y[test]
    if variant == "leaky_duplicates":
        n_dup = int(DUP_FRACTION * len(test))
        dup_idx = rng.choice(test, size=n_dup, replace=False)
        # Noise SD scaled to per-probe SD so severity matches the pilot's
        # standardized units (pilot noise SD was 0.10 on unit-variance data).
        sd = X.std(0)
        Xtr = np.vstack([Xtr, X[dup_idx] +
                         DUP_NOISE * sd * rng.standard_normal((n_dup, X.shape[1]))])
        ytr = np.concatenate([ytr, y[dup_idx]])
    if variant == "leaky_scaling":
        mu, sd = precomp["full_mu"], precomp["full_sd"]
    else:
        mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-12
    Xtr_s = (Xtr - mu) / sd
    Xte_s = (Xte - mu) / sd
    if variant == "leaky_feature_selection":
        feats = precomp["full_feats"]
    else:
        feats = select_top_k(Xtr_s, ytr)
    w = fit_logistic(Xtr_s[:, feats], ytr)
    return auc(yte, predict_score(Xte_s[:, feats], w))


def honest_fold(X, y, train, test):
    mu, sd = X[train].mean(0), X[train].std(0) + 1e-12
    Xtr_s = (X[train] - mu) / sd
    Xte_s = (X[test] - mu) / sd
    feats = select_top_k(Xtr_s, y[train])
    w = fit_logistic(Xtr_s[:, feats], y[train])
    return auc(y[test], predict_score(Xte_s[:, feats], w))


VARIANTS = ["honest", "leaky_feature_selection", "leaky_scaling",
            "leaky_duplicates"]


def run_dataset(acc):
    X, y, batch = load_dataset(acc)
    print(f"{acc}: n={X.shape[0]} p={X.shape[1]} pos={int(y.sum())} "
          f"neg={int((1-y).sum())} batch={None if batch is None else sorted(set(batch))}")
    precomp = {
        "full_mu": X.mean(0), "full_sd": X.std(0) + 1e-12,
        "full_feats": select_top_k((X - X.mean(0)) / (X.std(0) + 1e-12), y),
    }
    rows = []
    for rep in range(N_REPEATS):
        rng = np.random.default_rng(BASE_SEED + rep)
        for f, (train, test) in enumerate(stratified_folds(y, N_FOLDS, rng)):
            for variant in VARIANTS:
                a = run_fold(X, y, train, test, variant, rng, precomp)
                rows.append(dict(dataset=acc, repeat=rep, fold=f,
                                 variant=variant, auc=a))
    if batch is not None:
        # (d) leave-one-site-out (deterministic, one pass) vs honest random CV
        for site in sorted(set(batch)):
            test = np.where(batch == site)[0]
            train = np.where(batch != site)[0]
            if len(set(y[test])) < 2:
                continue
            a = honest_fold(X, y, train, test)
            rows.append(dict(dataset=acc, repeat=0, fold=site,
                             variant="leave_one_site_out", auc=a))
    return pd.DataFrame(rows), X.shape, int(y.sum())


def summarize(df):
    out = []
    for (acc, variant), sub in df.groupby(["dataset", "variant"]):
        if variant == "leave_one_site_out":
            vals = sub["auc"].values  # one value per site
            mean, sd = vals.mean(), vals.std(ddof=1)
            ci = 1.96 * sd / np.sqrt(len(vals))
            out.append(dict(dataset=acc, variant=variant, n_units=len(vals),
                            unit="site", auc_mean=mean, auc_sd=sd,
                            ci95_low=mean - ci, ci95_high=mean + ci))
        else:
            per_rep = sub.groupby("repeat")["auc"].mean().values
            mean, sd = per_rep.mean(), per_rep.std(ddof=1)
            ci = 1.96 * sd / np.sqrt(len(per_rep))
            out.append(dict(dataset=acc, variant=variant,
                            n_units=len(per_rep), unit="repeat",
                            auc_mean=mean, auc_sd=sd,
                            ci95_low=mean - ci, ci95_high=mean + ci))
    summ = pd.DataFrame(out)
    honest = summ[summ.variant == "honest"].set_index("dataset").auc_mean
    summ["inflation_vs_honest"] = summ.apply(
        lambda r: r.auc_mean - honest[r.dataset], axis=1)
    return summ


def make_figure(summ):
    sim = pd.read_csv(os.path.join(RESULTS, "metrics_summary.csv"))
    sim_infl = sim.set_index("variant").inflation_vs_baseline
    leaks = ["leaky_feature_selection", "leaky_scaling", "leaky_duplicates"]
    labels = ["(a) Feature selection\non full data", "(b) Scaling fit\non full data",
              "(c) Near-duplicates\nacross split"]
    fig, ax = plt.subplots(figsize=(8.5, 4.6))
    x = np.arange(len(leaks))
    width = 0.26
    series = [("Simulation pilot", [sim_infl[v] for v in leaks], "#999999")]
    for acc, color in [("GSE2034", "#2c7fb8"), ("GSE7390", "#d95f02")]:
        sub = summ[summ.dataset == acc].set_index("variant")
        series.append((acc, [sub.loc[v, "inflation_vs_honest"] for v in leaks],
                       color))
    for i, (name, vals, color) in enumerate(series):
        bars = ax.bar(x + (i - 1) * width, vals, width, label=name, color=color)
        for bar, v in zip(bars, vals):
            ax.text(bar.get_x() + bar.get_width() / 2, v + 0.006,
                    f"{v:+.3f}", ha="center", fontsize=8.5)
    ax.axhline(0, color="black", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylabel("AUC inflation vs honest CV")
    ax.set_title("Leakage inflation: simulation pilot vs real GEO cohorts\n"
                 "(same pipeline: top-50 |t| genes, ridge logistic, 5-fold CV x 20)")
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig4_real_vs_simulated_inflation.png"),
                dpi=300)
    plt.close(fig)


def main():
    t0 = time.time()
    os.makedirs(RESULTS, exist_ok=True)
    os.makedirs(FIGURES, exist_ok=True)
    frames = []
    for acc in ["GSE2034", "GSE7390"]:
        df, shape, npos = run_dataset(acc)
        frames.append(df)
    df = pd.concat(frames, ignore_index=True)
    summ = summarize(df)
    df.to_csv(os.path.join(RESULTS, "real_data_per_fold.csv"), index=False)
    summ.to_csv(os.path.join(RESULTS, "real_data_summary.csv"), index=False)
    make_figure(summ)
    pd.set_option("display.width", 140)
    print(summ.round(4).to_string(index=False))
    print(f"\nRuntime: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
