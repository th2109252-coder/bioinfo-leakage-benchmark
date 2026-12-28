#!/usr/bin/env python3
"""
Expanded validation: additional cohorts x multiple classifiers.

Cohorts (inclusion criteria declared before running leakage contrasts:
public GEO series matrix downloadable without login, <100 MB, binary label
parseable from sample characteristics, n>=100, >=20 per class):
  GSE31210 lung adenocarcinoma relapse (tumor samples only, 64/162)
  GSE17536 colon cancer overall death (73/104)
  GSE19188 NSCLC tumor vs healthy tissue (91/65)
plus the original GSE2034/GSE7390 and the simulation, for the
multi-classifier comparison. Attempted-and-excluded candidates are logged
in data/README.md.

Classifiers (numpy only): ridge logistic (original), Gaussian naive Bayes
(diagonal), nearest centroid with pooled diagonal variance (diagonal LDA),
linear SVM (SGD hinge). Variants: honest, (a) feature-selection leak,
(b) scaling leak, (c) near-duplicate leak. Same protocol otherwise:
top-50 |t| genes, stratified 5-fold CV x 20 repeats, deterministic seeds.

Note: per-feature affine scaling does not change |t| rankings, so feature
selection is computed on raw training values; classifiers receive the
selected 50 features standardized as in the original pipeline.

Outputs: results/expanded_per_fold.csv, results/expanded_summary.csv,
figures/fig7_cohort_classifier_inflation.png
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
                            stratified_folds, simulate, TOP_K, DUP_FRACTION,
                            DUP_NOISE)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")
BASE_SEED = 20261228
N_REPEATS = 20
N_FOLDS = 5

# --------------------------- classifiers ----------------------------------
def clf_logistic(Xtr, ytr, Xte, rng):
    return predict_score(Xte, fit_logistic(Xtr, ytr))

def clf_gnb(Xtr, ytr, Xte, rng):
    scores = []
    for c in (0, 1):
        Xc = Xtr[ytr == c]
        mu, var = Xc.mean(0), Xc.var(0) + 1e-6
        ll = -0.5 * (np.log(2 * np.pi * var) + (Xte - mu) ** 2 / var).sum(1)
        scores.append(ll + np.log(len(Xc) / len(ytr)))
    return scores[1] - scores[0]

def clf_centroid(Xtr, ytr, Xte, rng):
    mu1, mu0 = Xtr[ytr == 1].mean(0), Xtr[ytr == 0].mean(0)
    var = 0.5 * (Xtr[ytr == 1].var(0) + Xtr[ytr == 0].var(0)) + 1e-6
    w = (mu1 - mu0) / var
    return Xte @ w - 0.5 * ((mu1 ** 2 - mu0 ** 2) / var).sum()

def clf_svm(Xtr, ytr, Xte, rng, epochs=200, lam=1.0):
    """Linear SVM, full-batch subgradient descent on hinge loss (vectorized)."""
    y = 2.0 * ytr - 1.0
    Xb = np.hstack([np.ones((len(ytr), 1)), Xtr])
    w = np.zeros(Xb.shape[1])
    pen = np.ones_like(w); pen[0] = 0.0
    for ep in range(epochs):
        eta = 1.0 / (lam * (ep + 10))
        margin = y * (Xb @ w)
        active = margin < 1.0
        grad = lam * pen * w - ((Xb[active] * y[active, None]).mean(0) if active.any() else 0.0)
        w -= eta * grad
    return np.hstack([np.ones((len(Xte), 1)), Xte]) @ w

CLASSIFIERS = {
    "ridge_logistic": clf_logistic,
    "gaussian_nb": clf_gnb,
    "nearest_centroid": clf_centroid,
    "linear_svm": clf_svm,
}
VARIANTS = ["honest", "leaky_feature_selection", "leaky_scaling",
            "leaky_duplicates"]

# --------------------------- data loading ---------------------------------
def parse_series_matrix(path):
    """Return X (samples x probes) and per-sample characteristics dicts."""
    sample_chars = None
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
                    if sample_chars is None:
                        sample_chars = [dict() for _ in vals]
                    for d, v in zip(sample_chars, vals):
                        if ": " in v:
                            k, val = v.split(": ", 1)
                            d.setdefault(k, val)
                continue
            if header is None:
                header = vals
                continue
            rows.append([float(v) if v not in ("", "null") else np.nan
                         for v in vals])
    return np.array(rows, dtype=float).T, sample_chars

def load_cohort(acc):
    X, chars = parse_series_matrix(
        os.path.join(DATA, f"{acc}_series_matrix.txt.gz"))
    if acc == "GSE2034":
        y = np.array([int(c["bone relapses (1=yes, 0=no)"]) for c in chars])
        keep_s = np.ones(len(y), bool)
    elif acc == "GSE7390":
        y = np.array([int(c["e.rfs"]) for c in chars])
        keep_s = np.ones(len(y), bool)
    elif acc == "GSE31210":
        keep_s = np.array([c.get("tissue") == "primary lung tumor"
                           for c in chars])
        y = np.array([1 if c.get("relapse") == "relapsed" else 0
                      for c in chars])
    elif acc == "GSE17536":
        y = np.array([1 if c.get("overall_event (death from any cause)")
                      == "death" else 0 for c in chars])
        keep_s = np.ones(len(y), bool)
    elif acc == "GSE19188":
        y = np.array([1 if c.get("tissue type") == "tumor" else 0
                      for c in chars])
        keep_s = np.ones(len(y), bool)
    else:
        raise ValueError(acc)
    X, y = X[keep_s], y[keep_s]
    # Declared scale rule: raw-intensity scale (max > 100) -> log2(x+1);
    # already log-scale data used as-is. Fixed unsupervised transform.
    scale = "log2(x+1) applied" if np.nanmax(X) > 100 else "as-is (log scale)"
    if np.nanmax(X) > 100:
        X = np.log2(np.clip(X, 0, None) + 1.0)
    keep_p = ~np.isnan(X).any(axis=0)
    X = X[:, keep_p]
    print(f"{acc}: n={X.shape[0]} p={X.shape[1]} pos={int(y.sum())} "
          f"neg={int((1-y).sum())} scale={scale}")
    return X, y

# --------------------------- experiment -----------------------------------
def run_dataset(name, X, y, dup_noise_sd, n_repeats=None):
    """dup_noise_sd: per-probe SD array (real) or scalar (simulation)."""
    full_mu, full_sd = X.mean(0), X.std(0) + 1e-12
    full_feats = select_top_k(X, y)
    rows = []
    for rep in range(n_repeats or N_REPEATS):
        rng = np.random.default_rng(BASE_SEED + rep)
        folds = stratified_folds(y, N_FOLDS, rng)
        for f, (train, test) in enumerate(folds):
            # honest selection/scaling stats (shared across classifiers)
            mu_tr, sd_tr = X[train].mean(0), X[train].std(0) + 1e-12
            feats_h = select_top_k(X[train], y[train])
            # duplicate-augmented training set
            rng_dup = np.random.default_rng(BASE_SEED + 500000 + rep * 10 + f)
            n_dup = int(DUP_FRACTION * len(test))
            dup_idx = rng_dup.choice(test, size=n_dup, replace=False)
            X_aug = np.vstack([X[train], X[dup_idx] + DUP_NOISE * dup_noise_sd
                               * rng_dup.standard_normal((n_dup, X.shape[1]))])
            y_aug = np.concatenate([y[train], y[dup_idx]])
            mu_aug, sd_aug = X_aug.mean(0), X_aug.std(0) + 1e-12
            feats_dup = select_top_k(X_aug, y_aug)
            configs = {
                "honest": (X[train], y[train], mu_tr, sd_tr, feats_h),
                "leaky_feature_selection": (X[train], y[train], mu_tr, sd_tr,
                                            full_feats),
                "leaky_scaling": (X[train], y[train], full_mu, full_sd,
                                  feats_h),
                "leaky_duplicates": (X_aug, y_aug, mu_aug, sd_aug, feats_dup),
            }
            for variant, (Xtr_raw, ytr, mu, sd, feats) in configs.items():
                Xtr = (Xtr_raw[:, feats] - mu[feats]) / sd[feats]
                Xte = (X[test][:, feats] - mu[feats]) / sd[feats]
                for cname, clf in CLASSIFIERS.items():
                    rng_c = np.random.default_rng(
                        BASE_SEED + 900000 + rep * 100 + f)
                    score = clf(Xtr, ytr, Xte, rng_c)
                    rows.append(dict(dataset=name, classifier=cname,
                                     variant=variant, repeat=rep, fold=f,
                                     auc=auc(y[test], score)))
    return pd.DataFrame(rows)

def run_simulation():
    rows = []
    for rep in range(N_REPEATS):
        rng = np.random.default_rng(BASE_SEED + rep)
        X, y, _ = simulate(rng)
        df = run_dataset("simulation", X, y, dup_noise_sd=1.0, n_repeats=1)
        df["repeat"] = rep
        rows.append(df)
    return pd.concat(rows, ignore_index=True)

def summarize(df):
    per_rep = (df.groupby(["dataset", "classifier", "variant", "repeat"])
                 ["auc"].mean().reset_index())
    out = []
    for (ds, clf, var), sub in per_rep.groupby(
            ["dataset", "classifier", "variant"]):
        vals = sub["auc"].values
        mean, sd = vals.mean(), vals.std(ddof=1)
        ci = 1.96 * sd / np.sqrt(len(vals))
        out.append(dict(dataset=ds, classifier=clf, variant=var,
                        n_repeats=len(vals), auc_mean=mean, auc_sd=sd,
                        ci95_low=mean - ci, ci95_high=mean + ci))
    summ = pd.DataFrame(out)
    honest = summ[summ.variant == "honest"].set_index(
        ["dataset", "classifier"]).auc_mean
    summ["inflation_vs_honest"] = summ.apply(
        lambda r: r.auc_mean - honest[(r.dataset, r.classifier)], axis=1)
    return summ

def make_figure(summ):
    datasets = ["simulation", "GSE2034", "GSE7390", "GSE31210", "GSE17536",
                "GSE19188"]
    labels = ["Simulation", "GSE2034\nbreast relapse", "GSE7390\nbreast RFS",
              "GSE31210\nlung relapse", "GSE17536\ncolon death",
              "GSE19188\nNSCLC tumor"]
    clfs = list(CLASSIFIERS)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    for ax, variant, title in [
            (axes[0], "leaky_feature_selection",
             "(a) Feature-selection leakage inflation"),
            (axes[1], "leaky_duplicates",
             "(c) Near-duplicate leakage inflation")]:
        x = np.arange(len(datasets)); w = 0.19
        for i, clf in enumerate(clfs):
            vals = []
            for ds in datasets:
                sub = summ[(summ.dataset == ds) & (summ.classifier == clf)
                           & (summ.variant == variant)]
                vals.append(sub.inflation_vs_honest.iloc[0]
                            if len(sub) else np.nan)
            ax.bar(x + (i - 1.5) * w, vals, w, label=clf.replace("_", " "))
        ax.axhline(0, color="black", lw=1)
        ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
        ax.set_title(title, fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("AUC inflation vs honest CV")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Leakage inflation by cohort and classifier "
                 "(top-50 |t| genes, 5-fold CV x 20)", fontsize=11)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES,
                             "fig7_cohort_classifier_inflation.png"), dpi=300)
    plt.close(fig)

def main():
    t0 = time.time()
    os.makedirs(RESULTS, exist_ok=True)
    os.makedirs(FIGURES, exist_ok=True)
    frames = [run_simulation()]
    print(f"simulation done {time.time()-t0:.0f}s")
    for acc in ["GSE2034", "GSE7390", "GSE31210", "GSE17536", "GSE19188"]:
        X, y = load_cohort(acc)
        frames.append(run_dataset(acc, X, y, dup_noise_sd=X.std(0)))
        print(f"{acc} done {time.time()-t0:.0f}s")
        del X
    df = pd.concat(frames, ignore_index=True)
    summ = summarize(df)
    df.to_csv(os.path.join(RESULTS, "expanded_per_fold.csv"), index=False)
    summ.to_csv(os.path.join(RESULTS, "expanded_summary.csv"), index=False)
    make_figure(summ)
    pd.set_option("display.width", 160)
    print(summ.round(3).to_string(index=False))
    print(f"\nRuntime: {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
