#!/usr/bin/env python3
"""
Sensitivity grid + label-permutation null test.

Sensitivity (one factor at a time around baseline k=50, lambda=1, n=full,
duplicate fraction=0.5; paired within repeat: same data and splits):
  k in {10,25,50,100,200}; lambda in {0.1,1,10,100};
  n fraction in {0.5,0.75,1.0}; duplicate fraction in {0,0.25,0.5,1.0}.
Datasets: simulation (fresh data per repeat), GSE2034, GSE7390.
10 repeats x stratified 5-fold CV per setting. Honest vs feature-selection
leakage (and duplicate leakage for the duplicate sweep).

Permutation null: 200 label shuffles per dataset, one stratified 5-fold CV
per shuffle, honest vs feature-selection-leaky pipeline (k=50, lambda=1).
Under the null, honest AUC should centre on 0.5; any excess in the leaky
pipeline is signal manufactured from noise by selection leakage.

Implementation note: t-statistics are invariant to per-feature affine
standardization, so selection rankings are computed on raw values and only
the selected columns are standardized (in-fold) for the classifier. This
is mathematically identical to the main pipeline and much faster at
p=22,283. Rankings are cached per fold/repeat and shared across settings.

Outputs: results/sensitivity_grid.csv, results/permutation_null.csv,
figures/fig5_sensitivity.png, figures/fig6_permutation_null.png
Summary markdown files are written from the CSVs by this script.
"""
import os
import sys
import time

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_experiment import (simulate, fit_logistic, predict_score, auc,
                            t_stats, stratified_folds, BASE_SEED, DUP_NOISE)
from run_real_data import load_dataset

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")

N_REPEATS = 10
N_FOLDS = 5
N_PERM = 200
BASE_K, BASE_LAM = 50, 1.0
K_GRID = [10, 25, 50, 100, 200]
LAM_GRID = [0.1, 1.0, 10.0, 100.0]
N_GRID = [0.5, 0.75, 1.0]
DUP_GRID = [0.0, 0.25, 0.5, 1.0]


def ranking(X, y):
    return np.argsort(-np.abs(t_stats(X, y)))


def eval_fold(X, y, train, test, feats, lam):
    mu = X[train][:, feats].mean(0)
    sd = X[train][:, feats].std(0) + 1e-12
    Xtr = (X[train][:, feats] - mu) / sd
    Xte = (X[test][:, feats] - mu) / sd
    w = fit_logistic(Xtr, y[train], ridge=lam)
    return auc(y[test], predict_score(Xte, w))


def eval_dup_fold(X, y, train, test, dup_frac, noise_sd, rng):
    """Honest selection/scaling, but noisy copies of dup_frac of the test
    fold are added to training (leak c at varying severity)."""
    if dup_frac > 0:
        n_dup = int(round(dup_frac * len(test)))
        dup_idx = rng.choice(test, size=n_dup, replace=False)
        Xtr_full = np.vstack([X[train], X[dup_idx] + noise_sd *
                              rng.standard_normal((n_dup, X.shape[1]))])
        ytr = np.concatenate([y[train], y[dup_idx]])
    else:
        Xtr_full, ytr = X[train], y[train]
    feats = ranking(Xtr_full, ytr)[:BASE_K]
    mu = Xtr_full[:, feats].mean(0)
    sd = Xtr_full[:, feats].std(0) + 1e-12
    w = fit_logistic((Xtr_full[:, feats] - mu) / sd, ytr, ridge=BASE_LAM)
    Xte = (X[test][:, feats] - mu) / sd
    return auc(y[test], predict_score(Xte, w))


def stratified_subsample(y, frac, rng):
    if frac >= 1.0:
        return np.arange(len(y))
    idx = []
    for c in (0, 1):
        pool = np.where(y == c)[0]
        rng.shuffle(pool)
        idx.append(pool[:int(round(frac * len(pool)))])
    return np.sort(np.concatenate(idx))


def sensitivity_dataset(name, get_Xy, noise_sd_fn):
    """get_Xy(rep) -> (X, y) for that repeat (fresh sim data, or fixed real)."""
    rows = []
    for rep in range(N_REPEATS):
        X, y = get_Xy(rep)
        noise_sd = noise_sd_fn(X)
        for n_frac in N_GRID:
            rng = np.random.default_rng(BASE_SEED + 50000 + rep)
            sub = stratified_subsample(y, n_frac, rng)
            Xs, ys = X[sub], y[sub]
            full_rank = ranking(Xs, ys)
            folds = stratified_folds(ys, N_FOLDS, rng)
            fold_ranks = [ranking(Xs[tr], ys[tr]) for tr, _ in folds]
            cache = {}

            def run(variant, k, lam):
                key = (variant, k, lam)
                if key not in cache:
                    vals = []
                    for (tr, te), fr in zip(folds, fold_ranks):
                        feats = (full_rank[:k] if variant == "fs"
                                 else fr[:k])
                        vals.append(eval_fold(Xs, ys, tr, te, feats, lam))
                    cache[key] = float(np.mean(vals))
                return cache[key]

            def record(factor, value, auc_h, auc_l, leak="fs"):
                rows.append(dict(dataset=name, factor=factor, value=value,
                                 repeat=rep, n_used=len(sub),
                                 auc_honest=auc_h, auc_leaky=auc_l,
                                 leak=leak, inflation=auc_l - auc_h))

            if n_frac == 1.0:
                for k in K_GRID:
                    record("k", k, run("honest", k, BASE_LAM),
                           run("fs", k, BASE_LAM))
                for lam in LAM_GRID:
                    record("lambda", lam, run("honest", BASE_K, lam),
                           run("fs", BASE_K, lam))
                auc_h = run("honest", BASE_K, BASE_LAM)
                for dup_frac in DUP_GRID:
                    rng_dup = np.random.default_rng(
                        BASE_SEED + 60000 + rep)
                    vals = [eval_dup_fold(Xs, ys, tr, te, dup_frac,
                                          noise_sd, rng_dup)
                            for tr, te in folds]
                    record("dup_fraction", dup_frac, auc_h,
                           float(np.mean(vals)), leak="duplicates")
            record("n_fraction", n_frac, run("honest", BASE_K, BASE_LAM),
                   run("fs", BASE_K, BASE_LAM))
        print(f"  {name} sensitivity repeat {rep + 1}/{N_REPEATS}",
              flush=True)
    return pd.DataFrame(rows)


def permutation_dataset(name, X, y):
    rows = []
    for perm in range(N_PERM):
        rng = np.random.default_rng(BASE_SEED + 70000 + perm)
        y_perm = rng.permutation(y)
        full_rank = ranking(X, y_perm)
        folds = stratified_folds(y_perm, N_FOLDS, rng)
        auc_h, auc_l = [], []
        for tr, te in folds:
            auc_h.append(eval_fold(X, y_perm, tr, te,
                                   ranking(X[tr], y_perm[tr])[:BASE_K],
                                   BASE_LAM))
            auc_l.append(eval_fold(X, y_perm, tr, te,
                                   full_rank[:BASE_K], BASE_LAM))
        rows.append(dict(dataset=name, perm=perm,
                         auc_honest=float(np.mean(auc_h)),
                         auc_leaky_fs=float(np.mean(auc_l))))
        if (perm + 1) % 50 == 0:
            print(f"  {name} permutation {perm + 1}/{N_PERM}", flush=True)
    return pd.DataFrame(rows)


def agg(df, group_cols):
    g = df.groupby(group_cols).agg(
        auc_honest=("auc_honest", "mean"), auc_leaky=("auc_leaky", "mean"),
        inflation=("inflation", "mean"),
        inflation_sd=("inflation", "std"),
        n_repeats=("repeat", "nunique")).reset_index()
    g["inflation_ci95"] = 1.96 * g.inflation_sd / np.sqrt(g.n_repeats)
    return g


def fmt_table(g, factor):
    sub = g[g.factor == factor]
    lines = [f"| dataset | {factor} | honest AUC | leaky AUC | inflation "
             f"(mean ± 95% CI) |", "|---|---|---|---|---|"]
    for _, r in sub.iterrows():
        lines.append(f"| {r.dataset} | {r.value:g} | {r.auc_honest:.3f} | "
                     f"{r.auc_leaky:.3f} | {r.inflation:+.3f} ± "
                     f"{r.inflation_ci95:.3f} |")
    return "\n".join(lines)


def main():
    t0 = time.time()
    os.makedirs(RESULTS, exist_ok=True)
    os.makedirs(FIGURES, exist_ok=True)

    datasets = {}
    # Simulation: fresh data per repeat for sensitivity; one fixed dataset
    # (labels then shuffled) for permutation.
    def sim_Xy(rep):
        rng = np.random.default_rng(BASE_SEED + rep)
        X, y, _ = simulate(rng)
        return X, y
    X_sim_fixed, y_sim_fixed = sim_Xy(0)
    datasets["simulation"] = (sim_Xy, lambda X: DUP_NOISE,
                              X_sim_fixed, y_sim_fixed)
    for acc in ["GSE2034", "GSE7390"]:
        X, y, _ = load_dataset(acc)
        print(f"{acc}: n={X.shape[0]} p={X.shape[1]} pos={int(y.sum())}")
        datasets[acc] = ((lambda X, y: lambda rep: (X, y))(X, y),
                         lambda X: DUP_NOISE * X.std(0), X, y)

    sens_frames, perm_frames = [], []
    for name, (get_Xy, noise_fn, X_fixed, y_fixed) in datasets.items():
        print(f"[{name}] sensitivity grid ...", flush=True)
        sens_frames.append(sensitivity_dataset(name, get_Xy, noise_fn))
        print(f"[{name}] permutation null ({N_PERM}) ...", flush=True)
        perm_frames.append(permutation_dataset(name, X_fixed, y_fixed))

    sens = pd.concat(sens_frames, ignore_index=True)
    perm = pd.concat(perm_frames, ignore_index=True)
    sens.to_csv(os.path.join(RESULTS, "sensitivity_grid.csv"), index=False)
    perm.to_csv(os.path.join(RESULTS, "permutation_null.csv"), index=False)
    g = agg(sens, ["dataset", "factor", "value", "leak"])

    # ---- figures ----
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False})
    colors = {"simulation": "#999999", "GSE2034": "#2c7fb8",
              "GSE7390": "#d95f02"}
    panels = [("k", "Retained genes k (log scale)", True),
              ("lambda", "Ridge lambda (log scale)", True),
              ("dup_fraction", "Duplicate fraction of test fold", False)]
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.2), sharey=True)
    for ax, (factor, xlabel, logx) in zip(axes, panels):
        for name, color in colors.items():
            sub = g[(g.dataset == name) & (g.factor == factor)]
            ax.errorbar(sub.value, sub.inflation,
                        yerr=sub.inflation_ci95, marker="o", color=color,
                        capsize=3, lw=1.8, label=name)
        ax.axhline(0, color="grey", ls="--", lw=1)
        if logx:
            ax.set_xscale("log")
            vals = sorted(g[g.factor == factor].value.unique())
            ax.set_xticks(vals)
            ax.set_xticklabels([f"{v:g}" for v in vals])
        ax.set_xlabel(xlabel)
    axes[0].set_ylabel("AUC inflation vs honest CV")
    axes[0].set_title("(a) Feature-selection leak vs k")
    axes[1].set_title("(b) Feature-selection leak vs lambda")
    axes[2].set_title("(c) Duplicate leak vs severity")
    axes[0].legend(frameon=False)
    fig.suptitle("Sensitivity of leakage inflation (10 repeats x 5-fold CV, "
                 "mean ± 95% CI)", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig5_sensitivity.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.2), sharex=True,
                             sharey=True)
    perm_stats = {}
    for ax, name in zip(axes, colors):
        sub = perm[perm.dataset == name]
        bins = np.linspace(0.3, 1.0, 36)
        ax.hist(sub.auc_honest, bins=bins, color="#2c7fb8", alpha=0.75,
                label="Honest")
        ax.hist(sub.auc_leaky_fs, bins=bins, color="#d95f02", alpha=0.75,
                label="Leaky feature selection")
        ax.axvline(0.5, color="black", ls="--", lw=1)
        ax.set_title(name)
        ax.set_xlabel("Mean CV AUC under shuffled labels")
        perm_stats[name] = sub
    axes[0].set_ylabel(f"Permutations (of {N_PERM})")
    axes[0].legend(frameon=False)
    fig.suptitle("Label-permutation null: leakage manufactures signal "
                 "from noise", y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "fig6_permutation_null.png"), dpi=300,
                bbox_inches="tight")
    plt.close(fig)

    # ---- summary markdown (numbers straight from the CSVs) ----
    with open(os.path.join(RESULTS, "sensitivity_summary.md"), "w") as f:
        f.write("# Sensitivity grid summary\n\n"
                "One factor at a time around baseline k=50, lambda=1, "
                "n=full, duplicate fraction=0.5; paired within repeat "
                "(same data/splits); 10 repeats x stratified 5-fold CV. "
                "Simulation draws fresh data per repeat; real cohorts are "
                "fixed with resampled splits/subsamples. Source: "
                "`sensitivity_grid.csv`; figure: "
                "`figures/fig5_sensitivity.png`.\n\n")
        for factor, title in [("k", "Retained genes k (feature-selection "
                                     "leak)"),
                              ("lambda", "Ridge lambda (feature-selection "
                                         "leak)"),
                              ("n_fraction", "Sample-size fraction "
                                             "(feature-selection leak)"),
                              ("dup_fraction", "Duplicate fraction "
                                               "(duplicate leak)")]:
            f.write(f"## {title}\n\n{fmt_table(g, factor)}\n\n")

    with open(os.path.join(RESULTS, "permutation_summary.md"), "w") as f:
        f.write("# Label-permutation null summary\n\n"
                f"{N_PERM} label shuffles per dataset, one stratified "
                "5-fold CV per shuffle, k=50, lambda=1. Honest pipeline "
                "fits selection in-fold; leaky pipeline selects top-50 "
                "genes on the full (shuffled-label) data before splitting. "
                "Source: `permutation_null.csv`; figure: "
                "`figures/fig6_permutation_null.png`.\n\n"
                "| dataset | honest mean | honest 95th pct | honest max | "
                "leaky mean | leaky 95th pct | leaky max | leaky > 0.7 | "
                "leaky > 0.8 |\n|---|---|---|---|---|---|---|---|---|\n")
        for name in colors:
            sub = perm_stats[name]
            f.write(
                f"| {name} | {sub.auc_honest.mean():.3f} | "
                f"{sub.auc_honest.quantile(0.95):.3f} | "
                f"{sub.auc_honest.max():.3f} | "
                f"{sub.auc_leaky_fs.mean():.3f} | "
                f"{sub.auc_leaky_fs.quantile(0.95):.3f} | "
                f"{sub.auc_leaky_fs.max():.3f} | "
                f"{(sub.auc_leaky_fs > 0.7).mean():.2f} | "
                f"{(sub.auc_leaky_fs > 0.8).mean():.2f} |\n")

    pd.set_option("display.width", 150)
    print("\nSensitivity (aggregated):")
    print(g.round(4).to_string(index=False))
    print("\nPermutation null:")
    for name in colors:
        sub = perm_stats[name]
        print(f"{name}: honest mean {sub.auc_honest.mean():.3f} "
              f"95th {sub.auc_honest.quantile(0.95):.3f} "
              f"max {sub.auc_honest.max():.3f} | leaky mean "
              f"{sub.auc_leaky_fs.mean():.3f} "
              f"95th {sub.auc_leaky_fs.quantile(0.95):.3f} "
              f"max {sub.auc_leaky_fs.max():.3f}")
    print(f"\nRuntime: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
