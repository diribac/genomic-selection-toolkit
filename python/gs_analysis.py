"""
Genomic selection toolkit in Python
---------------------------------------------------------------------------
The same analysis as R/gs_analysis.R:
Models : GBLUP, RKHS (Gaussian kernel), GBLUP + top marker (fixed effect)
Tests  : random 5-fold CV repeated 5 times; leave-one-subpopulation-out
Metrics: predictive ability  = cor(prediction, observed phenotype)
         prediction accuracy = cor(prediction, true breeding value)  [simulation only]
Data   : data/*.csv (SIMULATED, made by python/simulate_gs_data.py)

Run from the project folder:   python python/gs_analysis.py
Packages: numpy, pandas, scipy, matplotlib
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.spatial.distance import pdist, squareform

Path("results").mkdir(exist_ok=True)
Path("figures").mkdir(exist_ok=True)

TRAITS = ["grain_yield_t_ha", "anthracnose_score"]
MODELS = ["GBLUP", "RKHS", "GBLUP + top marker"]

# ---------------------------------------------------------------------------
# 1. Data
# ---------------------------------------------------------------------------
geno = pd.read_csv("data/genotypes.csv")
pheno = pd.read_csv("data/phenotypes.csv")
tbv = pd.read_csv("data/true_breeding_values.csv")
folds = pd.read_csv("data/cv_folds.csv")
X = geno.iloc[:, 3:].T.to_numpy(dtype=float)          # lines in rows, SNPs in columns
assert list(geno.columns[3:]) == list(pheno["line"]) == list(folds["line"])
n = X.shape[0]
print(f"Panel: {n} lines x {X.shape[1]} SNPs")

# ---------------------------------------------------------------------------
# 2. Relationship kernels (markers only, no phenotype leakage)
# ---------------------------------------------------------------------------
p = X.mean(0) / 2
Z = X - 2 * p
K_gblup = Z @ Z.T / (2 * np.sum(p * (1 - p)))          # VanRaden (2008)

D2 = squareform(pdist(Z, "sqeuclidean"))
K_rkhs = np.exp(-D2 / np.median(D2[np.triu_indices(n, 1)]))   # Gaussian kernel


# ---------------------------------------------------------------------------
# 3. Model fitting: y = C*beta + g + e,  g ~ N(0, sigma2_g K)
# ---------------------------------------------------------------------------
def reml_delta(y, C, U, lam):
    """REML estimate of delta = sigma2_e / sigma2_g via the eigen-decomposition of K."""
    yt, Ct = U.T @ y, U.T @ C
    nk = len(y) - C.shape[1]

    def neg_loglik(log_delta):
        w = 1 / (lam + np.exp(log_delta))
        CtW = Ct * w[:, None]
        A = CtW.T @ Ct
        r = yt - Ct @ np.linalg.solve(A, CtW.T @ yt)
        return 0.5 * (nk * np.log(np.sum(w * r**2) / nk) - np.sum(np.log(w))
                      + np.linalg.slogdet(A)[1])

    grid = np.arange(-5, 5.0001, 0.05) * np.log(10)
    best = grid[np.argmin([neg_loglik(g) for g in grid])]
    opt = minimize_scalar(neg_loglik, bounds=(best - 0.1, best + 0.1),
                          method="bounded", options={"xatol": 1e-6})
    return np.exp(opt.x)


def fit_predict(y, C, K, train, test):
    """Fit on training lines; predict test lines with BLUP."""
    lam, U = np.linalg.eigh(K[np.ix_(train, train)])
    lam = np.maximum(lam, 0)
    Ctr = C[train]
    delta = reml_delta(y[train], Ctr, U, lam)
    w = 1 / (lam + delta)
    UC, Uy = U.T @ Ctr, U.T @ y[train]
    beta = np.linalg.solve((UC * w[:, None]).T @ UC, (UC * w[:, None]).T @ Uy)
    alpha = U @ (w * (U.T @ (y[train] - Ctr @ beta)))
    pred = C[test] @ beta + K[np.ix_(test, train)] @ alpha
    return pred, 1 / (1 + delta)


def top_marker(y, M):
    """SNP with the strongest single-marker association in the training lines."""
    Mc = M - M.mean(0)
    yc = y - y.mean()
    ss = np.sum(Mc**2, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        b = Mc.T @ yc / ss
        t2 = b**2 * ss / ((yc @ yc - b**2 * ss) / (len(y) - 2))
    return int(np.nanargmax(t2))


def predict_model(model, y, train, test):
    one = np.ones((n, 1))
    if model == "GBLUP":
        return fit_predict(y, one, K_gblup, train, test)
    if model == "RKHS":
        return fit_predict(y, one, K_rkhs, train, test)
    j = top_marker(y[train], X[train])
    return fit_predict(y, np.column_stack([one, X[:, j]]), K_gblup, train, test)


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


# ---------------------------------------------------------------------------
# 4A. Random cross-validation: 5 folds x 5 repetitions
# ---------------------------------------------------------------------------
rows = []
oof = pd.DataFrame({"line": pheno["line"]})
for rep in range(1, 6):
    for k in range(1, 6):
        test = np.where(folds[f"rep{rep}"] == k)[0]
        train = np.setdiff1d(np.arange(n), test)
        for trait in TRAITS:
            y = pheno[trait].to_numpy()
            for model in MODELS:
                pred, _ = predict_model(model, y, train, test)
                rows.append({"trait": trait, "model": model, "rep": rep, "fold": k,
                             "predictive_ability": corr(pred, y[test]),
                             "prediction_accuracy": corr(pred, tbv[f"tbv_{trait}"].to_numpy()[test])})
                if rep == 1 and model == "GBLUP":
                    oof.loc[test, trait] = pred
cv = pd.DataFrame(rows)
cv.to_csv("results/py_cv_by_fold.csv", index=False)

rep_means = cv.groupby(["trait", "model", "rep"], as_index=False)[
    ["predictive_ability", "prediction_accuracy"]].mean()
summary = rep_means.groupby(["trait", "model"])[["predictive_ability", "prediction_accuracy"]].agg(["mean", "std"])
summary.columns = [f"{a}.{b.replace('std', 'sd')}" for a, b in summary.columns]
summary = summary.round(3).reset_index()
print("\nRandom 5-fold CV (mean and SD over 5 repetitions):\n", summary.to_string(index=False))
summary.to_csv("results/py_cv_summary.csv", index=False)

# ---------------------------------------------------------------------------
# 4B. Leave-one-subpopulation-out
# ---------------------------------------------------------------------------
rows = []
for sp in sorted(pheno["subpopulation"].unique()):
    test = np.where(pheno["subpopulation"] == sp)[0]
    train = np.setdiff1d(np.arange(n), test)
    for trait in TRAITS:
        y = pheno[trait].to_numpy()
        for model in MODELS:
            pred, _ = predict_model(model, y, train, test)
            rows.append({"trait": trait, "model": model, "predicted_subpopulation": sp,
                         "predictive_ability": round(corr(pred, y[test]), 3),
                         "prediction_accuracy": round(corr(pred, tbv[f"tbv_{trait}"].to_numpy()[test]), 3)})
lopo = pd.DataFrame(rows)
print("\nLeave-one-subpopulation-out:\n", lopo.to_string(index=False))
lopo.to_csv("results/py_leave_one_subpop_out.csv", index=False)

h2 = {t: predict_model("GBLUP", pheno[t].to_numpy(), np.arange(n), np.array([0]))[1] for t in TRAITS}
print("\nGenomic heritability (GBLUP, all lines):", {k: round(float(v), 3) for k, v in h2.items()})
pd.DataFrame({"trait": TRAITS, "genomic_h2": [round(h2[t], 3) for t in TRAITS]}).to_csv(
    "results/py_genomic_heritability.csv", index=False)

# ---------------------------------------------------------------------------
# 5. Figures
# ---------------------------------------------------------------------------
colours = ["#F8766D", "#619CFF", "#00BA38"]
fig, axes = plt.subplots(1, 2, figsize=(10, 4.8))
for ax, trait in zip(axes, sorted(TRAITS)):
    data = [rep_means.query("trait == @trait and model == @m")["predictive_ability"] for m in MODELS]
    bp = ax.boxplot(data, patch_artist=True, widths=0.6)
    for patch, c in zip(bp["boxes"], colours):
        patch.set(facecolor=c, alpha=0.6)
    for i, d in enumerate(data, start=1):
        ax.scatter(np.full(len(d), i), d, color="black", s=12, zorder=3)
    ax.set_xticks(range(1, 4), MODELS, rotation=20)
    ax.set_title(trait)
axes[0].set_ylabel("Predictive ability, r(prediction, phenotype)")
fig.suptitle("Random 5-fold cross-validation (5 repetitions)")
fig.tight_layout(); fig.savefig("figures/py_cv_accuracy.png", dpi=150); plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
for ax, trait in zip(axes, sorted(TRAITS)):
    cv_m = [rep_means.query("trait == @trait and model == @m")["predictive_ability"].mean() for m in MODELS]
    lo_m = [lopo.query("trait == @trait and model == @m")["predictive_ability"].mean() for m in MODELS]
    x = np.arange(3)
    ax.bar(x - 0.2, lo_m, 0.38, color="#D6604D", label="Leave one subpopulation out")
    ax.bar(x + 0.2, cv_m, 0.38, color="#4393C3", label="Random 5-fold CV")
    ax.set_xticks(x, MODELS, rotation=20)
    ax.set_title(trait)
axes[0].set_ylabel("Mean predictive ability")
axes[0].legend(loc="upper left", frameon=False)
fig.suptitle("Predicting new lines vs a new subpopulation")
fig.tight_layout(); fig.savefig("figures/py_cv_vs_new_subpopulation.png", dpi=150); plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
for ax, trait in zip(axes, sorted(TRAITS)):
    for sp, d in pheno.assign(pred=oof[trait]).groupby("subpopulation"):
        ax.scatter(d["pred"], d[trait], s=14, alpha=0.7, label=sp)
    ax.set(title=trait, xlabel="GBLUP prediction (line not in the training set)")
axes[0].set_ylabel("Observed phenotype")
axes[1].legend(frameon=False)
fig.suptitle("Out-of-fold GBLUP predictions (repetition 1)")
fig.tight_layout(); fig.savefig("figures/py_predicted_vs_observed.png", dpi=150); plt.close(fig)

print("\nDone. Tables are in results/ and figures are in figures/.")
