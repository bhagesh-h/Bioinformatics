# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---


# %% [markdown]
# # Module 31: Statistical learning and biomarker prediction
#
# **Curriculum link:** `stats.md` -> Topic 31, equations (31.1)-(31.12a)
# ([Topic 31](../../../stats.md#topic-31-statistical-learning-and-biomarker-prediction))
# **Assumes:** `11`, `13`.
#
# **Next:** [Module 32 Causal inference](32_causal_inference.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | prediction risk and [overfitting](../../../glossary.md#overfitting), eq. (31.1)-(31.2) | polynomial fits, train vs test error |
# | K-fold [cross-validation](../../../glossary.md#cross-validation), eq. (31.3) | writing a fold loop by hand |
# | three kinds of [data leakage](../../../glossary.md#data-leakage) and nested CV, eq. (31.4) | keeping every fitted step inside the fold |
# | ridge, [lasso](../../../glossary.md#lasso-and-ridge-regression) and elastic net, eq. (31.5)-(31.7) | closed-form ridge; coordinate descent with soft-thresholding |
# | [AUC](../../../glossary.md#auc), Brier score, [calibration](../../../glossary.md#calibration) and net benefit, eq. (31.8)-(31.12) | ranks, [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio) on logit(p) |
# | events per variable, eq. (31.12a) | |
#
# The story: a biomarker model is judged only by how it performs on samples it
# has never seen. Every section below is a different way to fool yourself about
# that number, followed by the honest version.
#
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show`, and the fill-in
# tools `___`, `exercise` and `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *

OUT = setup("31_prediction_and_validation")
rng = np.random.default_rng(31)

# %% [markdown]
# ## 1. Risk, and why training error lies
#
# The quantity we care about is the **risk** (eq. (31.1)):
#
# $$R(\hat f) = \mathbb{E}_{(X,Y)\sim P}\big[L\big(Y,\hat f(X)\big)\big]$$
#
# where $\hat f$ is the fitted model, $(X, Y)$ a *new* sample from the same
# population $P$, and $L$ a loss (here squared error). Its [expected value](../../../glossary.md#expected-value) at a
# point splits into [bias](../../../glossary.md#bias)$^2$ + [variance](../../../glossary.md#variance) + irreducible noise (eq. (31.2)):
# flexible models have low bias but high variance.
#
# **What this cell does.** Fits polynomials of degree 1 to 12 to 30 noisy points
# from a sine curve, and computes the [mean squared error](../../../glossary.md#mean-squared-error) on the same 30 points
# (training error) and on 2,000 fresh points (an estimate of the risk).
# **Inputs:** degree. **Output:** a figure with both error curves.

# %%
f_true = lambda x: np.sin(2 * x)
x_tr = rng.uniform(0, 3, 30); y_tr = f_true(x_tr) + rng.normal(0, 0.4, 30)
x_te = rng.uniform(0, 3, 2000); y_te = f_true(x_te) + rng.normal(0, 0.4, 2000)
degrees = np.arange(1, 13); err_tr, err_te = [], []
for d in degrees:
    coef = np.polyfit(x_tr, y_tr, d)                 # least squares polynomial
    err_tr.append(np.mean((y_tr - np.polyval(coef, x_tr)) ** 2))
    err_te.append(np.mean((y_te - np.polyval(coef, x_te)) ** 2))
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.plot(degrees, err_tr, "o-", color=COLORS["blue"], label="training error (same 30 points)")
ax.plot(degrees, err_te, "o-", color=COLORS["red"], label="test error (new points) ~ risk (31.1)")
ax.axhline(0.4 ** 2, ls="--", color=COLORS["grey"], label="irreducible noise 0.16")
ax.set_yscale("log"); ax.set_xlabel("polynomial degree (flexibility)"); ax.set_ylabel("mean squared error")
ax.set_title("Training error always falls; test error does not"); ax.legend(fontsize=8)
show(fig, "train_vs_test")

# %% [markdown]
# **What you see.** The blue curve keeps dropping as the model bends to fit the
# noise; the red curve (the risk we care about) is lowest at a moderate degree
# and rises again. Reporting training error is the first and simplest way to
# overstate performance.
#
# ## 2. Cross-validation, and leak number 1: selecting features on all the data
#
# K-fold cross-validation (eq. (31.3)) estimates the risk without new data:
#
# $$\widehat{\mathrm{CV}} = \frac{1}{K}\sum_{k=1}^{K}\frac{1}{|F_k|}\sum_{i\in F_k} L\big(y_i, \hat f^{-k}(x_i)\big)$$
#
# where $F_k$ is fold $k$, $|F_k|$ its size and $\hat f^{-k}$ the model fitted
# **without** fold $k$. The rule: *every* step that looks at the outcome
# (feature selection, tuning, scaling fitted to data) must be inside
# $\hat f^{-k}$.
#
# Our model is deliberately simple so the code stays readable: rank features by
# Welch $t$, keep the top $k$, and score a sample by its projection on the
# difference of the two class centroids (a "nearest-centroid" classifier). We
# measure performance by the AUC (eq. (31.8)): the probability that a random
# case scores higher than a random control; 0.5 is a coin flip.
#
# **What this cell does.** Defines `auc`, `fit_centroid`, `predict_k`, stratified
# folds and `cv_auc`. **Inputs:** a samples x features matrix `X`, labels `y`
# (0/1), a list of $k$ values, a fold label per sample, and optionally a
# **fixed** feature order `sel` (used to simulate the leak). **Output:**
# functions only.

# %%
def auc(s, y):
    """AUC (31.8) via ranks: (sum of case ranks - n1(n1+1)/2) / (n1 n0)."""
    r = st.rankdata(s); n1 = (y == 1).sum(); n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

def fit_centroid(X, y, sel=None):
    """Class means, and features ordered by |Welch t| (or by a fixed order sel)."""
    a, b = X[y == 1], X[y == 0]
    m1, m0 = a.mean(0), b.mean(0)
    t = (m1 - m0) / np.sqrt(a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b))
    order = np.argsort(-np.abs(t)) if sel is None else np.asarray(sel)
    return order, m1, m0

def predict_k(model, X, k):
    """Score = (x - midpoint) . (m1 - m0) over the top k features."""
    order, m1, m0 = model; j = order[:k]
    return (X[:, j] - (m1[j] + m0[j]) / 2) @ (m1[j] - m0[j])

def strat_folds(y, K, rng):
    """Fold label 0..K-1 per sample, balanced within each class."""
    f = np.empty(len(y), int)
    for c in np.unique(y):
        i = np.flatnonzero(y == c); f[i] = rng.permutation(np.arange(len(i)) % K)
    return f

def cv_auc(X, y, ks, fold, sel=None):
    """Cross-validated AUC for each k in ks (scores pooled over the folds)."""
    S = np.empty((len(ks), len(y)))
    for f in np.unique(fold):
        te = fold == f
        m = fit_centroid(X[~te], y[~te], sel)            # fitted WITHOUT fold f
        for i, k in enumerate(ks):
            S[i, te] = predict_k(m, X[te], k)
    return np.array([auc(s, y) for s in S])

# %% [markdown]
# **What this cell does.** Twenty times: generates **pure noise** (60 samples x
# 2,000 features, labels unrelated to the data), then runs 5-fold CV of a
# 20-feature model in two ways: (a) the 20 features chosen once on all 60
# samples, before splitting (the leak); (b) the 20 features re-chosen inside
# each training fold. **Output:** a figure with 20 AUCs per method.

# %%
n, p = 60, 2000
y = np.repeat([0, 1], n // 2)
leak, honest = [], []
for rep in range(20):
    X = rng.normal(size=(n, p))                        # no signal at all
    fold = strat_folds(y, 5, rng)
    sel_all = fit_centroid(X, y)[0]                    # selection sees every label
    leak.append(cv_auc(X, y, [20], fold, sel_all)[0])
    honest.append(cv_auc(X, y, [20], fold)[0])
def strip(ax, groups, labels, cols):
    for i, (g, c) in enumerate(zip(groups, cols)):
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(g)), g, color=COLORS[c], alpha=0.7)
        ax.hlines(np.mean(g), i - 0.25, i + 0.25, color="black")
    ax.set_xticks(range(len(groups)), labels); ax.axhline(0.5, ls="--", color=COLORS["grey"])
    ax.set_ylabel("cross-validated AUC"); ax.set_ylim(0.2, 1.05)
fig, ax = plt.subplots(figsize=(6, 3.8))
strip(ax, [leak, honest], ["select on all data,\nthen CV (leak)", "select inside\neach fold"], ["red", "blue"])
ax.set_title("Pure noise: the leak manufactures an AUC near 1")
show(fig, "leak_selection")
print(f"mean AUC with leak {np.mean(leak):.2f}, honest {np.mean(honest):.2f}")

# %% [markdown]
# **What you see.** With no signal at all, choosing features on all samples
# gives cross-validated AUCs near 1; doing the selection inside each fold gives
# AUCs scattered around 0.5, the truth. Among 2,000 noise features, some
# separate these particular 60 labels by chance; the leak lets the test fold's
# labels choose them.
#
# ## 3. Leak number 2: the same donor in training and test
#
# In single-cell or repeated-measure data the unit of prediction is the
# **donor** (see [unit of replication](../../../glossary.md#unit-of-replication)).
# If cells from one donor are in both training and test folds, the model can
# recognise the donor instead of the disease.
#
# **What this cell does.** Simulates 12 donors (6 per class) x 40 cells x 200
# features, where each donor has its own random [offset](../../../glossary.md#offset) on every feature and the
# class has **no effect**. Compares 3-fold CV with cells split at random against
# folds that keep each donor's cells together. Repeats 10 times. **Output:** a
# figure.

# %%
nd, cells, p3 = 6, 40, 200
donor = np.repeat(np.arange(2 * nd), cells); y3 = (donor >= nd).astype(int)
cell_auc, donor_auc = [], []
for rep in range(10):
    U = rng.normal(0, 0.5, (2 * nd, p3))               # donor offsets; class does nothing
    X3 = U[donor] + rng.normal(size=(len(donor), p3))
    cell_auc.append(cv_auc(X3, y3, [p3], strat_folds(y3, 3, rng))[0])
    dfold = strat_folds(np.repeat([0, 1], nd), 3, rng)  # a fold per donor, both classes per fold
    donor_auc.append(cv_auc(X3, y3, [p3], dfold[donor])[0])
fig, ax = plt.subplots(figsize=(6, 3.8))
strip(ax, [cell_auc, donor_auc], ["cells split at random", "donors kept together"], ["red", "blue"])
ax.set_title("No disease effect: splitting donors across folds leaks")
show(fig, "leak_donor")

# %% [markdown]
# **What you see.** Random cell splits report a high AUC because each test cell
# sits near its own donor's training cells; grouped folds return the truth
# (about 0.5, with only 12 donors so it varies a lot). Split by the unit you will
# predict for: donor, patient, batch or study.
#
# ## 4. Leak number 3: tuning and reporting on the same folds
#
# Choosing a setting (here $k$, the number of features) by CV and reporting the
# best CV score is optimistic: the maximum of several noisy estimates is biased
# upwards. **Nested CV** (eq. (31.4)) tunes inside each outer training set:
#
# $$\widehat{\mathrm{CV}}_{\text{nested}} = \frac{1}{K}\sum_{k=1}^{K} L\Big(y_{F_k},\ \hat f^{-k}_{\hat\lambda^{-k}}(x_{F_k})\Big)$$
#
# where $\hat\lambda^{-k}$ is the tuning value chosen by an **inner** CV that
# uses only the data outside outer fold $F_k$.
#
# **What this cell does.** On 20 pure-noise data sets, compares "best of six $k$
# values on the same folds" with nested CV (5 outer x 5 inner folds).
# **Output:** a figure.

# %%
ks = [2, 5, 10, 20, 50, 100]
naive, nested = [], []
for rep in range(20):
    X = rng.normal(size=(n, p)); fold = strat_folds(y, 5, rng)
    naive.append(cv_auc(X, y, ks, fold).max())          # tune and report on the same folds
    s = np.empty(n)
    for f in range(5):
        te = fold == f; Xtr, ytr = X[~te], y[~te]
        inner = cv_auc(Xtr, ytr, ks, strat_folds(ytr, 5, rng))   # inner CV sees training data only
        s[te] = predict_k(fit_centroid(Xtr, ytr), X[te], ks[int(inner.argmax())])
    nested.append(auc(s, y))
fig, ax = plt.subplots(figsize=(6, 3.8))
strip(ax, [naive, nested], ["best k, same folds", "nested CV"], ["orange", "blue"])
ax.set_title("Reporting the best tuned score is optimistic")
show(fig, "nested_cv")

# %% [markdown]
# **What you see.** The best-of-six score sits above 0.5 on pure noise; nested
# CV centres on 0.5. The bias grows with the number of settings you try.
#
# ## 5. Ridge, lasso and elastic net
#
# With many correlated features, [least squares](../../../glossary.md#least-squares) is unstable. Penalised regression
# adds a cost for large coefficients. Ridge (eq. (31.5)) has a closed form:
#
# $$\hat{\boldsymbol\beta}_{\text{ridge}} = (\mathbf X^\top\mathbf X+\lambda\mathbf I)^{-1}\mathbf X^\top\mathbf y$$
#
# where $\mathbf X$ is the standardised $n\times p$ feature matrix, $\mathbf y$
# the centred outcome, $\mathbf I$ the identity and $\lambda \ge 0$ the penalty.
# The lasso (eq. (31.6)) minimises
# $\|\mathbf y-\mathbf X\boldsymbol\beta\|^2 + \lambda\|\boldsymbol\beta\|_1$,
# where $\|\boldsymbol\beta\|_1 = \sum_j|\beta_j|$; it sets some coefficients
# exactly to zero. The elastic net (eq. (31.7)) mixes the two with weight
# $\alpha$: $\lambda\big(\alpha\|\boldsymbol\beta\|_1 + \tfrac{1-\alpha}{2}\|\boldsymbol\beta\|_2^2\big)$.
#
# **What this cell does.** Builds 10 standardised features where $x_1$ carries
# the signal and $x_2$ is a near copy of it ($r = 0.95$); draws the ridge
# coefficient path over $\lambda$. **Output:** a figure.

# %%
n5 = 50
x1 = rng.normal(size=n5); x2 = 0.95 * x1 + np.sqrt(1 - 0.95 ** 2) * rng.normal(size=n5)
X5 = np.column_stack([x1, x2, rng.normal(size=(n5, 8))])
y5 = 1.0 * x1 + rng.normal(0, 1.5, n5)
standardise = lambda M: (M - M.mean(0)) / M.std(0)
Xs, yc = standardise(X5), y5 - y5.mean()
lams = np.logspace(-2, 3.5, 60)
B = np.array([np.linalg.solve(Xs.T @ Xs + lam * np.eye(10), Xs.T @ yc) for lam in lams])   # (31.5)
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for j in range(2, 10):
    ax.plot(lams, B[:, j], color=COLORS["grey"], lw=0.8)
ax.plot(lams, B[:, 0], color=COLORS["red"], lw=2, label="x1 (true signal)")
ax.plot(lams, B[:, 1], color=COLORS["orange"], lw=2, label="x2 (copy of x1, r = 0.95)")
ax.set_xscale("log"); ax.axhline(0, color="black", lw=0.5)
ax.set_xlabel("ridge penalty lambda"); ax.set_ylabel("coefficient")
ax.set_title("Ridge shrinks all coefficients smoothly towards 0"); ax.legend(fontsize=8)
show(fig, "ridge_path")

# %% [markdown]
# **What you see.** As $\lambda$ grows every coefficient moves smoothly to 0;
# none becomes exactly 0. Ridge keeps both $x_1$ and its copy.
#
# The lasso has no closed form. **Coordinate descent** updates one coefficient
# at a time with the **soft-threshold** operator
# $S(z, \gamma) = \operatorname{sign}(z)\max(|z|-\gamma, 0)$:
# $\beta_j \leftarrow S\big(\tfrac1n\mathbf x_j^\top\mathbf r_j,\ \lambda\alpha\big)/\big(1+\lambda(1-\alpha)\big)$,
# where $\mathbf r_j$ is the [residual](../../../glossary.md#residual) computed without feature $j$ (and features
# have variance 1). This is what `glmnet` and scikit-learn do, with the loss
# scaled by $1/(2n)$.
#
# **What this cell does.** Implements that update, then refits the lasso
# ($\alpha = 1$) and an elastic net ($\alpha = 0.3$) on 200 [bootstrap](../../../glossary.md#bootstrap) resamples
# and records how often each feature is selected (coefficient not 0).
# **Output:** a bar chart of selection frequencies.

# %%
def soft(z, g):
    return np.sign(z) * np.maximum(np.abs(z) - g, 0)
def enet_cd(X, y, lam, alpha=1.0, sweeps=100):
    """Minimise (1/2n)||y - Xb||^2 + lam(alpha|b|_1 + (1-alpha)/2 |b|_2^2); X standardised."""
    n, p = X.shape; b = np.zeros(p); r = y.copy()
    for _ in range(sweeps):
        for j in range(p):
            r += X[:, j] * b[j]                          # residual without feature j
            b[j] = soft(X[:, j] @ r / n, lam * alpha) / (1 + lam * (1 - alpha))
            r -= X[:, j] * b[j]
    return b
freq = np.zeros((2, 10))
for bt in range(200):
    i = rng.integers(0, n5, n5)                          # bootstrap resample
    Xb, yb = standardise(X5[i]), y5[i] - y5[i].mean()
    freq[0] += enet_cd(Xb, yb, 0.3, 1.0) != 0
    freq[1] += enet_cd(Xb, yb, 0.3, 0.3) != 0
freq /= 200
fig, ax = plt.subplots(figsize=(6.5, 3.8))
xpos = np.arange(10)
ax.bar(xpos - 0.2, freq[0], 0.4, color=COLORS["blue"], label="lasso (alpha = 1)")
ax.bar(xpos + 0.2, freq[1], 0.4, color=COLORS["green"], label="elastic net (alpha = 0.3)")
ax.set_xticks(xpos, [f"x{j + 1}" for j in range(10)]); ax.set_ylim(0, 1.15)
ax.set_ylabel("fraction of bootstraps selected"); ax.legend(fontsize=8, ncol=2, loc="upper right")
ax.set_title("Which of two near-identical features is kept is unstable")
show(fig, "selection_stability")
show_table(pd.DataFrame(freq[:, :2], index=["lasso", "elastic net"], columns=["x1", "x2"]))

# %% [markdown]
# **What you see.** The lasso keeps $x_1$ in most resamples but often drops it
# for (or keeps it alongside) its copy $x_2$, and occasionally picks noise
# features; a "signature" of selected genes is therefore not a stable biological
# finding. The elastic net keeps the correlated pair together more often. Report
# selection frequencies, not a single selected list.
#
# ## 6. Discrimination is not calibration, and neither is usefulness
#
# Three different questions about a risk model $\hat p$:
#
# - **Discrimination**: does it rank cases above controls? AUC (eq. (31.8)),
#   $\mathrm{AUC} = \Pr\big(\hat s(X_{\text{case}}) > \hat s(X_{\text{control}})\big)$.
# - **Accuracy of the probabilities**: the Brier score (eq. (31.9)),
#   $\frac1n\sum_i(\hat p_i - y_i)^2$, where $y_i \in \{0,1\}$; it decomposes
#   into reliability - resolution + uncertainty (eq. (31.10)), the last being
#   $\bar p(1-\bar p)$ with $\bar p$ the prevalence.
# - **Calibration**: regress the outcome on the model's logit (eq. (31.11)),
#   $\operatorname{logit}\Pr(Y=1) = a + b\cdot\operatorname{logit}(\hat p)$;
#   a calibrated model has intercept $a = 0$ and slope $b = 1$; $b < 1$ means
#   predictions are too extreme (overfitted).
# - **Clinical usefulness**: net benefit at a treatment threshold $p_t$
#   (eq. (31.12)), $\mathrm{NB}(p_t) = \frac{\mathrm{TP}}{n} - \frac{\mathrm{FP}}{n}\cdot\frac{p_t}{1-p_t}$,
#   where TP and FP count true and false positives among the $n$ samples when
#   everyone with $\hat p \ge p_t$ is treated.
#
# **What this cell does.** Simulates 3,000 patients with a true risk; model A
# reports the true risk, model B reports an over-confident, shifted version of
# the *same* ranking. Computes AUC, Brier, calibration $a$ and $b$ for both.
# **Output:** a table.

# %%
import statsmodels.api as sm
n6 = 3000
x6 = rng.normal(size=n6); lp = -1.5 + 1.2 * x6
p_true = 1 / (1 + np.exp(-lp)); y6 = rng.binomial(1, p_true)
models = {"A (calibrated)": p_true, "B (over-confident)": 1 / (1 + np.exp(-(2.5 * lp + 1.0)))}
logit = lambda q: np.log(q / (1 - q))
rows = []
for name, ph in models.items():
    a, b = sm.GLM(y6, sm.add_constant(logit(ph)), family=sm.families.Binomial()).fit().params   # (31.11)
    rows.append([name, auc(ph, y6), np.mean((ph - y6) ** 2), a, b])
show_table(pd.DataFrame(rows, columns=["model", "AUC (31.8)", "Brier (31.9)", "calib. intercept a", "calib. slope b"]))
print(f"uncertainty term pbar(1 - pbar) = {y6.mean() * (1 - y6.mean()):.3f}")

# %% [markdown]
# **What you see.** Both models have *identical* AUC (B is a monotone
# transformation of A, so the ranking is the same), yet B has a worse Brier
# score and a calibration slope near $1/2.5 = 0.4$: its probabilities are far
# too extreme.
#
# **What this cell does.** Draws the calibration plot (observed event rate
# against mean predicted risk, in 10 bins of predicted risk) and the decision
# curve (net benefit against threshold) for both models, with "treat all"
# ($\mathrm{NB} = \bar p - (1-\bar p)\frac{p_t}{1-p_t}$) and "treat none" (0).
# **Output:** a two-panel figure.

# %%
def net_benefit(ph, y, pt):
    treat = ph >= pt
    return np.mean(treat & (y == 1)) - np.mean(treat & (y == 0)) * pt / (1 - pt)   # (31.12)
pts = np.linspace(0.02, 0.6, 59); cols = {"A (calibrated)": "blue", "B (over-confident)": "red"}
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
for name, ph in models.items():
    bins = np.quantile(ph, np.linspace(0, 1, 11)); g = np.clip(np.digitize(ph, bins[1:-1]), 0, 9)
    ax1.plot([ph[g == k].mean() for k in range(10)], [y6[g == k].mean() for k in range(10)], "o-", color=COLORS[cols[name]], label=name)
    ax2.plot(pts, [net_benefit(ph, y6, t) for t in pts], color=COLORS[cols[name]], label=name)
ax1.plot([0, 1], [0, 1], "--", color=COLORS["grey"]); ax1.set_xlabel("mean predicted risk (bin)")
ax1.set_ylabel("observed event rate"); ax1.set_title("Calibration plot"); ax1.legend(fontsize=8)
pbar = y6.mean()
ax2.plot(pts, pbar - (1 - pbar) * pts / (1 - pts), color=COLORS["grey"], ls="--", label="treat all")
ax2.axhline(0, color="black", lw=0.8, label="treat none"); ax2.set_ylim(-0.05, pbar + 0.02)
ax2.set_xlabel("threshold probability p_t"); ax2.set_ylabel("net benefit (31.12)"); ax2.set_title("Decision curve")
ax2.legend(fontsize=8)
show(fig, "calibration_decision")

# %% [markdown]
# **What you see.** Left: A follows the diagonal; B's points form an S around
# it (too low at low risk, too high at high risk). Right: at most thresholds A
# has the higher net benefit even though the AUCs are equal. Report all three:
# discrimination, calibration and net benefit.
#
# # Problems
#
# ## Problem 1: AUC by counting pairs
#
# **Your task.** Eq. (31.8) says the AUC is the fraction of (case, control)
# pairs in which the case scores higher. Compute it by comparing every case
# score with every control score, and check it against the rank formula in
# `auc`.
#
# **What you should see.** 17 of 20 pairs, AUC = 0.85 both ways.
#
# **Hint.** Python: `s_case[:, None] > s_ctrl[None, :]` builds the 4 x 5 table of comparisons.

# %%
s_case = np.array([0.9, 0.8, 0.6, 0.4]); s_ctrl = np.array([0.7, 0.5, 0.3, 0.2, 0.1])
with exercise():
    wins = s_case[:, None] > ___[None, :]
    print(f"{wins.sum()} of {wins.size} pairs;  AUC = {wins.mean():.2f}")
    check(auc(np.r_[s_case, s_ctrl], np.r_[np.ones(4), np.zeros(5)]), wins.mean(), what="rank-formula AUC")
## SOLUTION (uncomment to check)
# wins = s_case[:, None] > s_ctrl[None, :]
# print(f"{wins.sum()} of {wins.size} pairs;  AUC = {wins.mean():.2f}")
# check(auc(np.r_[s_case, s_ctrl], np.r_[np.ones(4), np.zeros(5)]), wins.mean(), what="rank-formula AUC")

# %% [markdown]
# **Explanation.** The rank formula is the same count done efficiently (it is
# the [Mann-Whitney](../../../glossary.md#mann-whitney-test) $U$ divided by $n_1 n_0$). Ties would count one half.
#
# ## Problem 2: Net benefit at one threshold
#
# **Your task.** Of $n = 1000$ patients, a model flags those with
# $\hat p \ge 0.2$; among them 150 are true positives and 250 false positives.
# The prevalence is 0.2. Compute the model's net benefit (eq. (31.12)) and that
# of "treat all".
#
# **What you should see.** Model 0.0875; treat all 0.000.

# %%
with exercise():
    n_pat, TP, FP, pt, prev = 1000, 150, 250, 0.2, 0.2
    odds = pt / (1 - ___)
    nb_model = TP / n_pat - FP / n_pat * odds
    nb_all = prev - (1 - prev) * odds
    print(f"net benefit: model {nb_model:.4f}, treat all {nb_all:.3f}")
## SOLUTION (uncomment to check)
# n_pat, TP, FP, pt, prev = 1000, 150, 250, 0.2, 0.2
# odds = pt / (1 - pt)
# nb_model = TP / n_pat - FP / n_pat * odds
# nb_all = prev - (1 - prev) * odds
# print(f"net benefit: model {nb_model:.4f}, treat all {nb_all:.3f}")

# %% [markdown]
# **Explanation.** The factor $p_t/(1-p_t)$ is the exchange rate: choosing
# $p_t = 0.2$ says one true positive is worth four false positives. The model
# gives the benefit of 87.5 true positives per 1,000 with no false positives.
#
# ## Problem 3: Events per variable
#
# **Your task.** A study has 40 cases, 60 controls and 8 candidate predictors.
# Compute EPV (eq. (31.12a)); then do the same for a transcriptome study with 30
# cases, 30 controls and 20,000 genes.
#
# **What you should see.** 5.0 and 0.0015.

# %%
with exercise():
    def epv(cases, controls, predictors):
        return min(cases, controls) / ___
    print(f"clinical model EPV = {epv(40, 60, 8):.1f};  transcriptome EPV = {epv(30, 30, 20000):.4f}")
## SOLUTION (uncomment to check)
# def epv(cases, controls, predictors):
#     return min(cases, controls) / predictors
# print(f"clinical model EPV = {epv(40, 60, 8):.1f};  transcriptome EPV = {epv(30, 30, 20000):.4f}")

# %% [markdown]
# **Explanation.** Even the clinical model is below the crude EPV $\ge 10$
# heuristic; the transcriptome study is four orders of magnitude short, which
# is why sections 2 to 4 found so much apparent signal in noise.
#
# ## What to take away
#
# 1. Training error is not performance; estimate risk on unseen samples.
# 2. Every step that uses the data (selection, scaling, tuning) goes inside the
#    CV loop; tune with nested CV.
# 3. Split by the unit you will predict for (donor, patient, study).
# 4. Lasso-selected feature lists are unstable; report selection frequencies.
# 5. Report discrimination, calibration and net benefit, not AUC alone.
#
# **Next:** [Module 32](32_causal_inference.ipynb).
