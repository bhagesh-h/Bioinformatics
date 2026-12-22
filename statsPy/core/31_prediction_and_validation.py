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
# **Curriculum link:** Topic 31, equations (31.1)-(31.12a)
# ([Topic 31](../../../docs/topics/topic-31-statistical-learning-and-biomarker-prediction.md))
# **Assumes:** `11`, `13`.
# **Reading order:** step 35 of 72, about 120 minutes.
#
# **Next:** [Module 52 Trees, forests, embeddings and NMF](52_trees_embeddings_and_nmf.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Until now we asked questions like "is this gene different between
# patients and controls?" and answered with an estimate and an interval. Module 17
# ended with a warning: choose 20 genes with the help of the labels, and pure noise
# seems to separate the groups.
#
# Now the question changes: **given the genes of the next person, is this person
# ill?** This is prediction. A small [p-value](../../../docs/terms/p-value.md) is no answer to it. The only fair test
# is a person whom the model has never seen. That sounds easy, but there are several
# ways to break this rule without noticing. Most of this module is about them.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | error on old and on new data, eqs. (31.1)-(31.2) | `np.polyfit` |
# | [cross-validation](../../../docs/terms/cross-validation.md), eq. (31.3), and the [AUC](../../../docs/terms/auc.md), eq. (31.8) | a loop over folds |
# | three leaks, and nested cross-validation, eq. (31.4) | keep every step inside the fold |
# | ridge, [lasso](../../../docs/terms/lasso-and-ridge-regression.md) and elastic net, eqs. (31.5)-(31.7) | coordinate descent by hand |
# | right order, wrong probabilities: [calibration](../../../docs/terms/calibration.md), eqs. (31.9)-(31.11) | [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) on logit(p) |
# | is the model useful? net benefit, eq. (31.12) | |
# | how many patients? eq. (31.12a) | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: ranks
import statsmodels.api as sm             # statsmodels: logistic regression
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots                # course library

course.setup("31_prediction_and_validation")
rng = np.random.default_rng(31)

# %% [markdown]
# ## 1. Old data flatter the model
#
# Thirty points lie around a curve. We fit polynomials: a straight line (degree 1), a
# parabola (degree 2) and so on. A higher degree can bend more. What we want to know
# is the **risk**, the average error on *new* points (eq. (31.1)):
#
# $$R(\hat f) = \mathbb E\big[(Y - \hat f(X))^2\big]$$
#
# where $\hat f$ is the fitted curve and $(X, Y)$ a new point. We can measure it here,
# because we can simulate 5,000 new points. In real life we cannot.

# %%
def true_curve(x):
    return np.sin(2 * x)

x_old = rng.uniform(0, 3, 30)
y_old = true_curve(x_old) + rng.normal(0, 0.4, 30)
x_new = rng.uniform(x_old.min(), x_old.max(), 5000)
y_new = true_curve(x_new) + rng.normal(0, 0.4, 5000)

degrees = np.arange(1, 13)
curves = {degree: np.polynomial.Polynomial.fit(x_old, y_old, degree) for degree in degrees}
error_old = [np.mean((y_old - curves[degree](x_old)) ** 2) for degree in degrees]
error_new = [np.mean((y_new - curves[degree](x_new)) ** 2) for degree in degrees]

fig, axes = plt.subplots(1, 4, figsize=(16, 3.8))
grid = np.linspace(x_old.min(), x_old.max(), 300)
for ax, degree, title in zip(axes, [1, 4, 12], ["degree 1: too stiff", "degree 4", "degree 12: follows the noise"]):
    ax.plot(x_old, y_old, "o", color=plots.PALETTE["blue"], ms=5)
    ax.plot(grid, true_curve(grid), color="black", ls="--", label="truth")
    ax.plot(grid, curves[degree](grid), color=plots.PALETTE["red"], label="fitted")
    ax.set_ylim(-2, 2.2)
    ax.set_title(title)
    ax.legend(fontsize=8)
axes[3].plot(degrees, error_old, "o-", color=plots.PALETTE["blue"], label="the 30 old points")
axes[3].plot(degrees, error_new, "o-", color=plots.PALETTE["red"], label="5,000 new points")
axes[3].axhline(0.4**2, color="black", ls="--", label="noise, cannot be predicted")
axes[3].set_yscale("log")
axes[3].set_xlabel("degree")
axes[3].set_ylabel("average squared error")
axes[3].legend(fontsize=8)
course.show(fig, "old_and_new")

# %% [markdown]
# **What you see.** On the old points the error (blue) falls with every degree. On new
# points (red) it falls first and then rises again. The curve of degree 12 runs
# after single points. That is **[overfitting](../../../docs/terms/overfitting.md)**: it has learned the noise, and the
# noise of new points is different.
#
# The error on new points has three parts (eq. (31.2)): noise that nobody can predict,
# **[bias](../../../docs/terms/bias.md)** (the model is too stiff), and **[variance](../../../docs/terms/variance.md)** (the model would look different with 30 other points).
# A flexible model has little bias and much variance.

# %% [markdown]
# ## 2. Making "new" patients out of old ones: cross-validation
#
# We rarely have new patients. **Cross-validation** hides a part of the old ones. Cut
# the patients into $K$ groups, called folds. Fit the model without fold 1 and
# predict fold 1. Then do the same for fold 2, and so on. At the end every patient was predicted by a
# model that had not seen them (eq. (31.3)):
#
# $$\widehat{\mathrm{CV}} = \frac 1K\sum_{k=1}^K\frac{1}{|F_k|}\sum_{i \in F_k} L\big(y_i, \hat f^{-k}(\mathbf x_i)\big)$$
#
# where $F_k$ is fold $k$, $|F_k|$ its number of patients, $\hat f^{-k}$ the model fitted
# without fold $k$, $\mathbf x_i$ the genes of patient $i$, $y_i$ the true status, and $L$ the loss.
#
# To judge a score for "ill or not" we use the **AUC** (eq. (31.8)):
#
# $$\mathrm{AUC} = \Pr\big(s(\text{a random case}) > s(\text{a random control})\big)$$
#
# where $s$ is the score. 0.5 is a coin flip and 1 is perfect. It is the
# "probability of superiority" of Module 07 under another name.
#
# Our model is simple on purpose. Rank the genes by a t-statistic and keep the best $k$. A
# person gets a high score if these genes look more like the average case than the
# average control.

# %%
# Saved in the course library as biostat/prediction.py
def auc(score, y):
    """Chance that a random case (y = 1) scores higher than a random control (y = 0). A tie counts one half."""
    score, y = np.asarray(score), np.asarray(y)
    n_cases = np.sum(y == 1)
    n_controls = np.sum(y == 0)
    ranks = stats.rankdata(score)
    return (ranks[y == 1].sum() - n_cases * (n_cases + 1) / 2) / (n_cases * n_controls)


def stratified_folds(y, n_folds, rng):
    """A fold number for every sample, with cases and controls spread evenly."""
    fold = np.empty(len(y), dtype=int)
    for group in np.unique(y):
        members = np.flatnonzero(y == group)
        fold[members] = rng.permutation(np.arange(len(members)) % n_folds)
    return fold


def rank_genes(X, y):
    """Genes ordered by the size of Welch's t between cases and controls."""
    cases, controls = X[y == 1], X[y == 0]
    se = np.sqrt(cases.var(axis=0, ddof=1) / len(cases) + controls.var(axis=0, ddof=1) / len(controls))
    return np.argsort(-np.abs((cases.mean(axis=0) - controls.mean(axis=0)) / se))


def centroid_score(X_train, y_train, X_test, genes):
    """High if a test sample is closer to the average case than to the average control in these genes."""
    case, control = X_train[y_train == 1][:, genes].mean(axis=0), X_train[y_train == 0][:, genes].mean(axis=0)
    return (X_test[:, genes] - (case + control) / 2) @ (case - control)


def cross_validated_auc(X, y, fold, n_genes, genes_chosen_before=None):
    """AUC of the centroid model. The genes are chosen inside each fold, unless they are given (a leak!)."""
    score = np.empty(len(y))
    for k in np.unique(fold):
        test = fold == k
        genes = rank_genes(X[~test], y[~test]) if genes_chosen_before is None else genes_chosen_before
        score[test] = centroid_score(X[~test], y[~test], X[test], genes[:n_genes])
    return auc(score, y)


# %% [markdown]
# ### Example 1: The AUC by counting pairs
#
# **Goal.** Four cases and five controls have a score. Compare every case with every
# control. In how many pairs does the case score higher?

# %%
from biostat import prediction

case_scores = np.array([0.9, 0.8, 0.6, 0.4])
control_scores = np.array([0.7, 0.5, 0.3, 0.2, 0.1])
wins = case_scores[:, None] > control_scores[None, :]        # a 4 x 5 table of True and False
print(pd.DataFrame(wins.astype(int), index=case_scores, columns=control_scores))
print(f"{wins.sum()} of {wins.size} pairs: AUC = {wins.mean():.2f}")
course.check(prediction.auc(np.r_[case_scores, control_scores], np.repeat([1, 0], [4, 5])), wins.mean(), what="our function")

# %% [markdown]
# **What you see.** In 17 of 20 pairs the case is higher, so the AUC is 0.85. The case with
# 0.6 loses against one control, the case with 0.4 against two.
#
# **Why.** The function counts the same pairs with ranks, which is faster.

# %% [markdown]
# ## 3. Leak number 1: choosing genes before splitting
#
# Sixty people, 2,000 genes, and **no gene has anything to do with the disease**. An
# honest method must report an AUC of about 0.5. We compare two ways to do the
# same cross-validation:
#
# - choose the best 20 genes with all 60 people, *then* cross-validate;
# - choose the best 20 genes again inside every fold, without the hidden people.

# %%
def strip_plot(ax, groups, colours, truth=0.5):
    """One dot per simulated study, and a line at the average."""
    for position, (values, colour) in enumerate(zip(groups.values(), colours)):
        ax.scatter(position + rng.uniform(-0.12, 0.12, len(values)), values, color=plots.PALETTE[colour], alpha=0.6)
        ax.hlines(np.mean(values), position - 0.25, position + 0.25, color="black", lw=2)
    ax.axhline(truth, color="black", ls="--", lw=1)
    ax.set_xticks(range(len(groups)), groups.keys())
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("cross-validated AUC")

n_people = 60
n_genes = 2000
ill = np.repeat([0, 1], n_people // 2)
result = {"genes chosen\nwith everybody": [], "genes chosen\nin each fold": []}
for study in range(50):
    X = rng.normal(size=(n_people, n_genes))                 # pure noise
    fold = prediction.stratified_folds(ill, 5, rng)
    result["genes chosen\nwith everybody"].append(prediction.cross_validated_auc(X, ill, fold, 20, genes_chosen_before=prediction.rank_genes(X, ill)))
    result["genes chosen\nin each fold"].append(prediction.cross_validated_auc(X, ill, fold, 20))
print("average AUC on pure noise:", [f"{np.mean(values):.2f}" for values in result.values()])

fig, ax = plt.subplots(figsize=(6, 4))
strip_plot(ax, result, ["red", "blue"])
ax.set_title("50 studies of pure noise")
course.show(fig, "leak_selection")

# %% [markdown]
# **What you see.** With the leak, noise gives an almost perfect AUC. Without the leak, the
# average is close to 0.5.
#
# **Why.** Among 2,000 noise genes some separate *these* 60 people by luck. The hidden people
# helped to choose them, so they are not new any more. Ambroise and McLachlan (2002) showed this error in
# published gene-expression studies.
#
# Look also at the blue dots. A single honest study of 60 people can land far from 0.5. One AUC
# from a small study is not much evidence.

# %% [markdown]
# ## 4. Leak number 2: the same person on both sides
#
# We measure 40 cells from each of 12 donors, 6 of them ill. Every donor has their own
# pattern, as people do. The disease changes nothing. If we split the *cells* at random, the
# model sees cells of every donor in the training part.

# %%
n_donors = 12
donor = np.repeat(np.arange(n_donors), 40)
donor_ill = np.repeat([0, 1], n_donors // 2)
cell_ill = donor_ill[donor]
result = {"cells split\nat random": [], "whole donors\nin one fold": []}
for study in range(50):
    own_pattern = rng.normal(0, 0.5, (n_donors, 200))
    X = own_pattern[donor] + rng.normal(size=(len(donor), 200))
    result["cells split\nat random"].append(prediction.cross_validated_auc(X, cell_ill, prediction.stratified_folds(cell_ill, 3, rng), 200))
    result["whole donors\nin one fold"].append(prediction.cross_validated_auc(X, cell_ill, prediction.stratified_folds(donor_ill, 3, rng)[donor], 200))
print("average AUC without any disease effect:", [f"{np.mean(values):.2f}" for values in result.values()])

fig, ax = plt.subplots(figsize=(6, 4))
strip_plot(ax, result, ["red", "blue"])
ax.set_title("50 studies, 12 donors each")
course.show(fig, "leak_donor")

# %% [markdown]
# **What you see.** The random split reports a high AUC. The model recognises the *donor*, and
# a donor's status is known from the other cells. With whole donors in one fold the
# average is near 0.5. The dots are spread widely, because there are only
# 12 donors, however many cells we count (Module 01).
#
# Saeb et al. (2017) compared the two ways of splitting for data from wearable sensors and reviewed published
# studies. Splitting by record made the error look much too small. The rule: split by the unit for
# which you want to predict. For a new patient, split by patient. For a new hospital, split by
# hospital.

# %% [markdown]
# ## 5. Leak number 3: tuning and reporting with the same folds
#
# How many genes should the model use: 2, 5, 10, 20, 50 or 100? It is natural to try all six and
# keep the best. That is fine for *choosing*. But the best of six noisy numbers is
# too good on average, so it must not be the number we *report*.
#
# **Nested cross-validation** (eq. (31.4)) uses two loops. The outer loop hides a fold. The
# inner loop runs a full cross-validation on the rest to choose the number of
# genes. Only then is the hidden fold predicted.

# %%
def nested_auc(X, y, fold, choices, rng):
    """Outer folds for reporting; inside each, a second cross-validation to choose the number of genes."""
    score = np.empty(len(y))
    for k in np.unique(fold):
        test = fold == k
        X_train, y_train = X[~test], y[~test]
        inner_fold = prediction.stratified_folds(y_train, 5, rng)
        inner_auc = [prediction.cross_validated_auc(X_train, y_train, inner_fold, n) for n in choices]
        best = choices[int(np.argmax(inner_auc))]
        score[test] = prediction.centroid_score(X_train, y_train, X[test], prediction.rank_genes(X_train, y_train)[:best])
    return prediction.auc(score, y)

choices = [2, 5, 10, 20, 50, 100]
result = {"best of six,\nsame folds": [], "nested": []}
for study in range(50):
    X = rng.normal(size=(n_people, 500))                     # pure noise again
    fold = prediction.stratified_folds(ill, 5, rng)
    result["best of six,\nsame folds"].append(max(prediction.cross_validated_auc(X, ill, fold, n) for n in choices))
    result["nested"].append(nested_auc(X, ill, fold, choices, rng))
print("average AUC on pure noise:", [f"{np.mean(values):.2f}" for values in result.values()])

fig, ax = plt.subplots(figsize=(6, 4))
strip_plot(ax, result, ["orange", "blue"])
ax.set_title("50 studies of pure noise")
course.show(fig, "leak_tuning")

# %% [markdown]
# **What you see.** The best of six is above 0.5 on average, although there is nothing to find. The nested
# version is not. This leak is smaller than the first two, but it is easy to
# overlook. Varma and Simon (2006) described it for gene-expression data and
# recommend the nested loop. Vabalas et al. (2019) simulated both leaks and found the same order: choosing
# features with all the data does much more harm than tuning.
#
# Leaks are common. Kapoor and Narayanan (2023) found them in 17 fields of science,
# affecting 294 papers.

# %% [markdown]
# ## 6. Many genes at once: ridge, lasso and elastic net
#
# With more genes than patients, [least squares](../../../docs/terms/least-squares.md) has no unique answer (Module 16). The way out
# is to charge a price for large coefficients. For an outcome $\mathbf y$ (centred) and genes $\mathbf X$
# (each with mean 0 and SD 1), minimise (eqs. (31.5)-(31.7))
#
# $$\frac{1}{2n}\|\mathbf y - \mathbf X\boldsymbol\beta\|^2 + \lambda\Big(\alpha\sum_j|\beta_j| + \frac{1-\alpha}{2}\sum_j\beta_j^2\Big)$$
#
# where $n$ is the number of patients, $\boldsymbol\beta$ holds the coefficients, and $\lambda \ge 0$ is the
# price. $\alpha = 0$ is **ridge**, $\alpha = 1$ is the **lasso**, and
# anything between is the **elastic net**.
#
# The minimum is found one coefficient at a time (**coordinate descent**). Hold all others
# fixed, look at what is left to explain, and update $\beta_j$:
#
# $$\beta_j \leftarrow \frac{\mathcal S\big(\tfrac 1n\mathbf x_j^\top\mathbf r_j,\ \lambda\alpha\big)}{1 + \lambda(1 - \alpha)}, \qquad \mathcal S(z, g) = \operatorname{sign}(z)\max(|z| - g, 0)$$
#
# where $\mathbf r_j$ is the [residual](../../../docs/terms/residual.md) without gene $j$. The function $\mathcal S$ pulls $z$ towards 0 by
# $g$ and stops at exactly 0. That is why the lasso drops genes. Friedman et al. (2010)
# describe this algorithm for the package `glmnet`.

# %%
# Saved in the course library as biostat/prediction.py
def standardise(X):
    """Every column with mean 0 and SD 1."""
    return (X - X.mean(axis=0)) / X.std(axis=0)


def elastic_net(X, y, lam, alpha=1.0, n_rounds=100):
    """Penalised regression by coordinate descent. X standardised, y centred. alpha = 1: lasso, alpha = 0: ridge."""
    n, p = X.shape
    beta = np.zeros(p)
    residual = y.copy()
    for _ in range(n_rounds):
        for j in range(p):
            residual += X[:, j] * beta[j]                                 # take gene j out of the model
            z = X[:, j] @ residual / n
            beta[j] = np.sign(z) * max(abs(z) - lam * alpha, 0) / (1 + lam * (1 - alpha))
            residual -= X[:, j] * beta[j]                                 # and put it back
    return beta


# %% [markdown]
# We take 60 patients and 10 genes. Gene 1 has a real effect. Gene 2 is nearly a copy of gene 1
# ([correlation](../../../docs/terms/correlation.md) 0.95) and has no effect of its own. The other eight are noise. We raise the
# price $\lambda$ and watch the coefficients.

# %%
from biostat import prediction

n_patients = 60

def one_study():
    """60 patients: standardised genes and the centred outcome."""
    gene_1 = rng.normal(size=n_patients)
    gene_2 = 0.95 * gene_1 + np.sqrt(1 - 0.95**2) * rng.normal(size=n_patients)
    outcome = 0.7 * gene_1 + rng.normal(0, 1, n_patients)
    return prediction.standardise(np.column_stack([gene_1, gene_2, rng.normal(size=(n_patients, 8))])), outcome - outcome.mean()

X, y = one_study()
prices = np.logspace(-2, 1, 40)
fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
for ax, alpha, title in zip(axes, [0, 1], ["ridge: everything shrinks, nothing leaves", "lasso: coefficients become exactly 0"]):
    path = np.array([prediction.elastic_net(X, y, lam, alpha) for lam in prices])
    ax.plot(prices, path[:, 2:], color="grey", lw=0.8)
    ax.plot(prices, path[:, 0], color=plots.PALETTE["red"], lw=2.5, label="gene 1 (real)")
    ax.plot(prices, path[:, 1], color=plots.PALETTE["orange"], lw=2.5, label="gene 2 (copy)")
    ax.plot([], [], color="grey", label="noise genes")
    ax.set_xscale("log")
    ax.set_xlabel("price lambda")
    ax.set_title(title)
axes[0].set_ylabel("coefficient")
axes[0].legend()
course.show(fig, "penalty_paths")

ridge_formula = np.linalg.solve(X.T @ X / n_patients + 0.5 * np.eye(10), X.T @ y / n_patients)      # ridge also has a formula, eq. (31.5)
course.check(np.abs(prediction.elastic_net(X, y, 0.5, alpha=0) - ridge_formula).max(), 0, tol=1e-6, what="largest difference between descent and formula")

# %% [markdown]
# **What you see.** Ridge makes all coefficients smaller, and gene 1 and its copy become
# more and more alike. The lasso removes genes one after the other.
#
# A short list of genes is attractive. But is it *the* list? We repeat the whole study 200 times, each
# time with 60 new patients, and count how often each gene is chosen.

# %%
n_repeats = 200
picks = {"lasso": [], "elastic net": []}
for _ in range(n_repeats):
    X, y = one_study()
    picks["lasso"].append(prediction.elastic_net(X, y, 0.2, alpha=1) != 0)
    picks["elastic net"].append(prediction.elastic_net(X, y, 0.2, alpha=0.3) != 0)
rows = {}
for name in picks:
    picks[name] = np.array(picks[name])                      # studies x genes, True if chosen
    real, copy = picks[name][:, 0], picks[name][:, 1]
    rows[name] = {"only the real gene": np.mean(real & ~copy), "only the copy": np.mean(~real & copy), "both": np.mean(real & copy),
                  "noise genes per study": picks[name][:, 2:].sum(axis=1).mean()}
course.show_table(pd.DataFrame(rows).T, digits=2)

fig, ax = plt.subplots(figsize=(8, 3.8))
position = np.arange(10)
ax.bar(position - 0.2, picks["lasso"].mean(axis=0), 0.4, color=plots.PALETTE["blue"], label="lasso")
ax.bar(position + 0.2, picks["elastic net"].mean(axis=0), 0.4, color=plots.PALETTE["orange"], label="elastic net")
ax.set_xticks(position, ["1 (real)", "2 (copy)"] + [str(j) for j in range(3, 11)])
ax.set_xlabel("gene")
ax.set_ylabel("share of studies that choose it")
ax.legend()
course.show(fig, "unstable_choice")

# %% [markdown]
# **What you see.** Many lasso studies choose the copy, which has no effect of its own, and some choose *only* the
# copy. Noise genes get in too. The elastic net keeps the pair together in most studies, but
# it also lets in more noise genes at the same price.
#
# In a real project you have one study. Then draw [bootstrap](../../../docs/terms/bootstrap.md) samples from it (Module 05), repeat the
# choice, and report how often each gene is chosen.
#
# So a list of chosen genes is not a list of causes, and another study will give another list. This has happened. Ein-Dor
# et al. (2005) found that a well-known breast cancer data set gives many different gene
# lists that predict equally well, depending on which patients are used. Michiels et al. (2005) reanalysed the
# seven largest microarray studies of cancer outcome. The lists were highly unstable, and in five of the
# seven the prediction was no better than chance.

# %% [markdown]
# ## 7. Right order, wrong probabilities: calibration
#
# A doctor does not need a rank. They need to know: is the risk of this patient 5% or 40%? If a model says
# 40% to 100 patients, about 40 of them should get the disease. This is **calibration**.
#
# We simulate 3,000 patients whose true risk we know. Model A reports the true risk. Model B
# puts the patients in *exactly the same order*, but exaggerates. We measure
#
# - the AUC, which only sees the order;
# - the **Brier score** (eq. (31.9)), $\frac 1n\sum_i(\hat p_i - y_i)^2$, the average squared distance
#   between the predicted risk $\hat p_i$ and what happened ($y_i$ = 0 or 1);
# - the **calibration slope** $b$ (eq. (31.11)) from a logistic regression of the outcome on the predicted log-odds,
#   $\operatorname{logit}\Pr(Y = 1) = a + b\,\operatorname{logit}(\hat p)$. A perfect model has $a = 0$ and
#   $b = 1$. A slope below 1 means: too extreme.

# %%
def logit(p):
    return np.log(p / (1 - p))

def expit(x):
    return 1 / (1 + np.exp(-x))

n = 3000
log_odds = -1.5 + 1.2 * rng.normal(size=n)
true_risk = expit(log_odds)
disease = rng.binomial(1, true_risk)
models = {"A: true risk": true_risk, "B: exaggerates": expit(2.5 * log_odds + 1.0)}

rows = {}
for name, risk in models.items():
    a, b = sm.GLM(disease, sm.add_constant(logit(risk)), family=sm.families.Binomial()).fit().params
    rows[name] = {"AUC": prediction.auc(risk, disease), "Brier score": np.mean((risk - disease) ** 2), "intercept a": a, "slope b": b}
course.show_table(pd.DataFrame(rows).T, digits=3)

fig, ax = plt.subplots(figsize=(5, 4.6))
for (name, risk), colour in zip(models.items(), ["blue", "red"]):
    tenth = np.argsort(np.argsort(risk)) * 10 // n                        # ten groups from low to high risk
    ax.plot([risk[tenth == k].mean() for k in range(10)], [disease[tenth == k].mean() for k in range(10)], "o-", color=plots.PALETTE[colour], label=name)
ax.plot([0, 1], [0, 1], color="black", ls="--", label="perfect")
ax.set_xlabel("predicted risk (average of a tenth of the patients)")
ax.set_ylabel("share that got the disease")
ax.legend()
course.show(fig, "calibration")

# %% [markdown]
# **What you see.** Both models have the same AUC. But when model B says "very
# likely", far fewer patients get the disease. Its slope is close to $1/2.5 = 0.4$ and its Brier score is
# worse.
#
# Van Calster et al. (2019) call calibration the Achilles heel of prediction, because it is checked far less
# often than the AUC. They give a real example. Two models predict heart disease in British men, with nearly the same AUC (0.771 and
# 0.776). One of them overestimates the risk. With the same limit of 20% it selects 206 of 1,000 men for treatment, the
# other one 110. They also explain that an overfitted model gives risks that are too extreme, so its slope is below 1.

# %% [markdown]
# ## 8. Is the model useful?
#
# Two more things decide this: how common the disease is, and what an error costs.
#
# **How common.** The AUC does not change with the number of healthy people, but the share of false
# alarms does. Suppose the same test is used in a clinic, where 30% are ill, and in a screening
# programme, where 1% are ill. The **positive predictive value** is the share of alarms that
# are real (Module F2).

# %%
rows = {}
for place, share_ill in [("clinic, 30% ill", 0.30), ("screening, 1% ill", 0.01)]:
    ill_here = rng.random(200_000) < share_ill
    score = rng.normal(np.where(ill_here, 1.8, 0.0))         # the same test in both places
    alarm = score > 1.3
    rows[place] = {"AUC": prediction.auc(score, ill_here.astype(int)), "ill people found": alarm[ill_here].mean(), "alarms that are real": ill_here[alarm].mean()}
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.** The AUC is the same, 0.90, and the test finds the same share of the ill. But in screening
# more than nine of ten alarms are false. For rare outcomes look at the
# alarms themselves. Saito and Rehmsmeier (2015) recommend the precision-recall plot, which shows this share, over the ROC
# plot when one class is much rarer.
#
# **What an error costs.** Suppose patients are treated if their risk is at least $p_t$. Choosing
# $p_t = 0.2$ says: I accept four needless treatments for one that was needed, because $0.8/0.2 = 4$. The
# **net benefit** uses this exchange rate (eq. (31.12), Vickers and Elkin 2006):
#
# $$\mathrm{NB}(p_t) = \frac{\mathrm{TP}}{n} - \frac{\mathrm{FP}}{n}\cdot\frac{p_t}{1-p_t}$$
#
# where TP and FP are the numbers of treated patients with and without the disease, and $n$ is the number
# of all patients. We compare the models with two simple rules: treat everybody, treat nobody.

# %%
# Saved in the course library as biostat/prediction.py
def net_benefit(risk, y, threshold):
    """Benefit of treating everybody with risk >= threshold, in true positives per patient."""
    treated = np.asarray(risk) >= threshold
    y = np.asarray(y)
    return np.mean(treated & (y == 1)) - np.mean(treated & (y == 0)) * threshold / (1 - threshold)


# %%
from biostat import prediction

thresholds = np.linspace(0.02, 0.6, 59)
fig, ax = plt.subplots(figsize=(7, 4.2))
for (name, risk), colour in zip(models.items(), ["blue", "red"]):
    ax.plot(thresholds, [prediction.net_benefit(risk, disease, t) for t in thresholds], color=plots.PALETTE[colour], label=name)
ax.plot(thresholds, [prediction.net_benefit(np.ones(n), disease, t) for t in thresholds], color="grey", ls="--", label="treat everybody")
ax.axhline(0, color="black", label="treat nobody")
ax.set_ylim(-0.05, disease.mean() + 0.02)
ax.set_xlabel("treat from this risk on (threshold)")
ax.set_ylabel("net benefit")
ax.legend()
course.show(fig, "decision_curve")

# %% [markdown]
# **What you see.** The calibrated model A is at least as good as the simple rules at every threshold. Model B
# has the same AUC and is worth less at most thresholds, because its "20%" is not 20%. At very low thresholds the
# simple rule "treat everybody" is as good as any model.

# %% [markdown]
# ### Example 2: Net benefit by hand
#
# **Goal.** Of 1,000 patients, 200 have the disease. A model flags 400 at $p_t = 0.2$: 150 of
# them are ill and 250 are not. Is it better than treating everybody?

# %%
exchange_rate = 0.2 / (1 - 0.2)
model = 150 / 1000 - 250 / 1000 * exchange_rate
everybody = 200 / 1000 - 800 / 1000 * exchange_rate
print(f"exchange rate {exchange_rate:.2f};  net benefit: model {model:.4f}, treat everybody {everybody:.4f}")

# %% [markdown]
# **What you see.** The model gives 0.0875, treating everybody gives 0.
#
# **Why.** 250 false alarms cost as much as $250 \times 0.25 = 62.5$ true ones. So the model is worth
# $150 - 62.5 = 87.5$ correct treatments per 1,000 patients, without any needless one.

# %% [markdown]
# ### Example 3: How many patients does it take?
#
# **Goal.** Twenty of 1,000 genes really differ, by half a [standard deviation](../../../docs/terms/standard-deviation.md). Train the 20-gene model of section 2 on
# 40, 100, 300 and 1,000 people. Compare the AUC on the same people with the AUC on 2,000 new ones.

# %%
def simulate_people(n_people):
    status = np.repeat([0, 1], n_people // 2)
    X = rng.normal(size=(n_people, 1000))
    X[status == 1, :20] += 0.5
    return X, status

X_new, status_new = simulate_people(2000)
rows = {}
for n_people in [40, 100, 300, 1000]:
    results = []
    for _ in range(20):
        X, status = simulate_people(n_people)
        best = prediction.rank_genes(X, status)[:20]
        results.append([prediction.auc(prediction.centroid_score(X, status, X, best), status),
                        prediction.auc(prediction.centroid_score(X, status, X_new, best), status_new), np.sum(best < 20)])
    rows[f"{n_people} people"] = dict(zip(["AUC, same people", "AUC, new people", "real genes among the 20"], np.mean(results, axis=0)))
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.** With 40 people the model looks almost perfect on its own data and is poor on new people. Few of its genes are real. With more
# people the two numbers approach each other from both sides.
#
# **Why.** Small studies choose genes by luck. The number of events per candidate variable (eq. (31.12a)) is here
# 20 cases for 1,000 genes, so 0.02. An old rule asks for 10 or more. The rule is rough (Module 28a), but 0.02 is far from any
# rule. Notice that the smallest study shows the *best* AUC on its own data. Vabalas et al. (2019) saw the same in published studies: the
# smaller the sample, the higher the reported accuracy.

# %% [markdown]
# ## 9. The last step: other people's patients
#
# Cross-validation answers: how well does this *way of building a model* work for patients like these? It does not answer how the model
# will do in another hospital, with another machine and other patients. For this it must be tested
# there, unchanged. This is **external validation**.
#
# Siontis et al. (2015) followed 127 new risk models. Only 1 in 4 was ever validated externally. When it was, the
# AUC fell by 0.05 in the median. Expect such a drop when you read a paper that has no external validation.
#
# | Situation | Do this |
# |---|---|
# | you choose genes, fill in missing values, correct batches or scale | inside each fold, never before |
# | several cells, visits or samples per person | keep a person in one fold |
# | you tune anything | nested cross-validation, or a test set that is opened once |
# | you want a short list of genes | report how often each gene is chosen in bootstrap samples |
# | the model gives a risk | calibration plot and slope, not only the AUC |
# | the outcome is rare | share of alarms that are real |
# | the model should guide treatment | net benefit against "everybody" and "nobody" |
# | the model should work elsewhere | test it there, unchanged |

# %% [markdown]
# ## What to take away
#
# 1. The error on old data says nothing about new patients.
# 2. Everything that looks at the data belongs inside the fold.
# 3. Split by the unit for which you predict.
# 4. The best of several scores is for choosing, not for reporting.
# 5. A list of selected genes is one of many possible lists.
# 6. The AUC sees only the order. Check the probabilities and the usefulness too.
# 7. A model is proven in a place where it was not made.
#
# ## Sources
#
# - Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of microarray gene-expression data. *PNAS* 99(10):6562-6566. [doi](https://doi.org/10.1073/pnas.102102699)
# - Ein-Dor L, et al. (2005). Outcome signature genes in breast cancer: is there a unique set? *Bioinformatics* 21(2):171-178. [doi](https://doi.org/10.1093/bioinformatics/bth469)
# - Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software* 33(1):1-22. [PubMed](https://pubmed.ncbi.nlm.nih.gov/20808728/)
# - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
# - Michiels S, Koscielny S, Hill C (2005). Prediction of cancer outcome with microarrays: a multiple random validation strategy. *Lancet* 365:488-492. [doi](https://doi.org/10.1016/S0140-6736(05)17866-0)
# - Saeb S, Lonini L, Jayaraman A, Mohr DC, Kording KP (2017). The need to approximate the use-case in clinical machine learning. *GigaScience* 6(5):1-9. [doi](https://doi.org/10.1093/gigascience/gix019)
# - Saito T, Rehmsmeier M (2015). The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLoS One* 10(3):e0118432. [doi](https://doi.org/10.1371/journal.pone.0118432)
# - Siontis GCM, et al. (2015). External validation of new risk prediction models is infrequent and reveals worse prognostic discrimination. *Journal of Clinical Epidemiology* 68(1):25-34. [doi](https://doi.org/10.1016/j.jclinepi.2014.09.007)
# - Vabalas A, et al. (2019). Machine learning algorithm validation with a limited sample size. *PLoS One* 14(11):e0224365. [doi](https://doi.org/10.1371/journal.pone.0224365)
# - Van Calster B, et al. (2019). Calibration: the Achilles heel of predictive analytics. *BMC Medicine* 17:230. [doi](https://doi.org/10.1186/s12916-019-1466-7)
# - Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics* 7:91. [doi](https://doi.org/10.1186/1471-2105-7-91)
# - Vickers AJ, Elkin EB (2006). Decision curve analysis: a novel method for evaluating prediction models. *Medical Decision Making* 26(6):565-574. [doi](https://doi.org/10.1177/0272989X06295361)
#
# **Next:** [Module 52 Trees, forests, embeddings and NMF](52_trees_embeddings_and_nmf.ipynb).
