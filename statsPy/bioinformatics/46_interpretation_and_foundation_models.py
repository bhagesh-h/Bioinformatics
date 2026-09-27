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
# # Applied 46: Model interpretation and pretrained models
#
# **Curriculum link:** `stats.md` -> Topic 46, equations (46.1)-(46.3)
# ([Topic 46](../../../stats.md#topic-46-model-interpretation-and-pretrained-models))
# **Core modules used:** 19 (batch), 31 (validation), 39 (uncertainty), 21 (units)
#
# **Next:** the exercises, starting with [E1 Design audit](../exercises/E1_design_audit.ipynb).
#
# **The question.** The model predicts well. What is it using, and can the
# explanation be believed?
#
# **The claim to keep in mind.** An explanation describes the **model**, not
# the biology.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [permutation](../../../glossary.md#permutation-test) importance, eq. (46.1) | shuffling one column of the test set |
# | correlated features split the credit; stability of rankings | [bootstrap](../../../glossary.md#bootstrap) refits |
# | permutation leaves the data manifold | [scatter plots](../../../glossary.md#scatter-plot) |
# | Shapley values and additivity, eq. (46.2)-(46.3) | enumerating feature subsets |
# | explanations that are about batch | [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio); [AUC](../../../glossary.md#auc) on an external batch |
#
# **Where this fits.** The prediction story of Module 31 ends with
# interpretation: what a model is using, why explanations can mislead, and how
# to judge pretrained models. The exercises (E1-E4) then combine the whole
# course.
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
import sys, pathlib, itertools, math
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.api as sm

OUT = setup("46_interpretation_and_foundation_models")
rng = np.random.default_rng(46)

# %% [markdown]
# ## 1. Permutation importance, and what a copy does to it
#
# Eq. (46.1): $\text{PI}_j = \mathbb E[L(y,\hat f(x^{(j\text{-perm})}))] - \mathbb E[L(y,\hat f(x))]$,
# where $\hat f$ is the fitted model, $L$ the loss (squared error here), $x$
# the test features and $x^{(j\text{-perm})}$ the same with column $j$ shuffled.
#
# **What this cell does.** Five features; the outcome is
# $2x_1 + x_3 + 0.5x_4 + \text{noise}$; $x_2$ is a near-copy of $x_1$
# ($r = 0.95$). Fits a [linear model](../../../glossary.md#linear-regression) on 500 training samples, computes PI on 500
# test samples (20 shuffles each), with and without the copy in the model.
# **Output:** a two-panel figure.

# %%
def make(n_, cause=True):
    X_ = rng.normal(size=(n_, 5)); z = X_[:, 0].copy()
    X_[:, 1] = 0.95 * X_[:, 0] + np.sqrt(1 - 0.95 ** 2) * rng.normal(size=n_)
    if not cause:                                                         # both are proxies of a hidden driver z
        X_[:, 0] = 0.95 * z + np.sqrt(1 - 0.95 ** 2) * rng.normal(size=n_)
    y_ = 2 * z + X_[:, 2] + 0.5 * X_[:, 3] + rng.normal(size=n_)
    return X_, y_
def fit_lm(X_, y_):
    return np.linalg.lstsq(np.column_stack([np.ones(len(y_)), X_]), y_, rcond=None)[0]
predict = lambda b, X_: b[0] + X_ @ b[1:]
def perm_importance(b, X_, y_, reps=20):
    base = np.mean((y_ - predict(b, X_)) ** 2); out = []
    for j in range(X_.shape[1]):
        losses = []
        for _ in range(reps):
            Xp = X_.copy(); Xp[:, j] = rng.permutation(Xp[:, j]); losses.append(np.mean((y_ - predict(b, Xp)) ** 2))
        out.append(np.mean(losses) - base)                                   # (46.1)
    return np.array(out)
Xtr, ytr = make(500); Xte, yte = make(500)
pi_all = perm_importance(fit_lm(Xtr, ytr), Xte, yte)
keep = [0, 2, 3, 4]; pi_nocopy = perm_importance(fit_lm(Xtr[:, keep], ytr), Xte[:, keep], yte)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
axs[0].bar([f"x{j + 1}" for j in range(5)], pi_all, color=[COLORS["orange"] if j < 2 else COLORS["blue"] for j in range(5)])
axs[0].set_title("With the copy x2 in the model"); axs[0].set_ylabel("permutation importance (MSE increase)")
axs[1].bar([f"x{j + 1}" for j in keep], pi_nocopy, color=[COLORS["orange"]] + [COLORS["blue"]] * 3); axs[1].set_title("Without x2")
show(fig, "permutation_importance")

# %% [markdown]
# **What you see.** Without the copy, $x_1$ is by far the most important
# feature. With the copy, the model splits the coefficient between $x_1$ and
# $x_2$ and each looks much less important, although the information is the
# same. Interpret correlated features as a group.
#
# ## 2. Which of two correlated features comes top?
#
# **What this cell does.** 200 bootstrap refits, in two worlds: (a) $x_1$ is
# the true cause and $x_2$ a copy; (b) neither is the cause, both are noisy
# readouts of a hidden driver. Records how often $x_1$ beats $x_2$ in
# importance. **Output:** a figure.

# %%
frac = {}
for lab, cause in [("x1 is the cause", True), ("both are proxies", False)]:
    Xa, ya = make(500, cause); Xb, yb = make(500, cause); wins = 0
    for _ in range(200):
        i = rng.integers(0, 500, 500); pi_ = perm_importance(fit_lm(Xa[i], ya[i]), Xb, yb, reps=3); wins += pi_[0] > pi_[1]
    frac[lab] = wins / 200
fig, ax = plt.subplots(figsize=(5.5, 3.4))
ax.bar(list(frac), list(frac.values()), color=[COLORS["blue"], COLORS["grey"]]); ax.axhline(0.5, ls="--", color="black")
ax.set_ylim(0, 1.05); ax.set_ylabel("fraction of refits where x1 ranks above x2"); ax.set_title("Rank stability depends on the unseen truth")
show(fig, "rank_stability")

# %% [markdown]
# **What you see.** When $x_1$ is the cause it usually ranks first; when both
# are proxies the winner is close to a coin flip. "The top gene was X" is a
# draw from this distribution: report how often each feature ranks in the top
# across resamples.
#
# ## 3. Permutation leaves the data manifold
#
# **What this cell does.** Plots $x_1$ against $x_2$ in the test set before
# and after shuffling $x_2$. **Output:** a figure.

# %%
Xp = Xte.copy(); Xp[:, 1] = rng.permutation(Xp[:, 1])
fig, axs = plt.subplots(1, 2, figsize=(9, 3.8), sharex=True, sharey=True)
axs[0].scatter(Xte[:, 0], Xte[:, 1], s=6, color=COLORS["blue"]); axs[0].set_title("Real data: x1 and x2 agree")
axs[1].scatter(Xp[:, 0], Xp[:, 1], s=6, color=COLORS["red"]); axs[1].set_title("After shuffling x2: combinations never seen")
for ax in axs: ax.set_xlabel("x1")
axs[0].set_ylabel("x2")
show(fig, "off_manifold")

# %% [markdown]
# **What you see.** Shuffling creates samples with high $x_1$ and low $x_2$,
# which never occur. The importance reported is the model's behaviour in a
# region with no data, where a flexible model can do anything.
#
# ## 4. Shapley values
#
# Eq. (46.2)-(46.3):
#
# $$\phi_j = \sum_{S\subseteq F\setminus\{j\}}\frac{|S|!\,(|F|-|S|-1)!}{|F|!}\big[v(S\cup\{j\}) - v(S)\big],\qquad \hat f(x) = \phi_0 + \sum_j\phi_j$$
#
# where $F$ is the set of features, $S$ a subset without $j$, $v(S)$ the model's
# average prediction when the features in $S$ are fixed at this sample's values
# and the rest are averaged over background data, and $\phi_0 = v(\emptyset)$.
# The weight is the share of feature orderings in which exactly $S$ comes
# before $j$.
#
# **What this cell does.** For a model with an [interaction](../../../glossary.md#interaction),
# $\hat f(x) = x_1 + x_2 + 2x_1x_3$ (4 features, $x_4$ unused), computes exact
# Shapley values for one sample by enumerating all subsets, and checks
# additivity. **Output:** a figure.

# %%
f_ = lambda X_: X_[:, 0] + X_[:, 1] + 2 * X_[:, 0] * X_[:, 2]
bg = rng.normal(size=(300, 4)); x0 = np.array([1.5, -0.5, 1.0, 2.0]); Fs = range(4)
def v(S):
    Xb = bg.copy(); Xb[:, list(S)] = x0[list(S)]; return f_(Xb).mean()
phi = np.zeros(4)
for j in Fs:
    others = [k for k in Fs if k != j]
    for size in range(4):
        for S in itertools.combinations(others, size):
            wgt = math.factorial(size) * math.factorial(4 - size - 1) / math.factorial(4)
            phi[j] += wgt * (v(S + (j,)) - v(S))                               # (46.2)
phi0 = v(())
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.bar([f"x{j + 1}" for j in Fs], phi, color=[COLORS["red"] if p_ < 0 else COLORS["blue"] for p_ in phi])
ax.axhline(0, color="black", lw=0.8); ax.set_ylabel("Shapley value")
ax.set_title(f"phi0 {phi0:.2f} + sum(phi) {phi.sum():.2f} = {phi0 + phi.sum():.2f};  f(x) = {f_(x0[None, :])[0]:.2f}", fontsize=10)
show(fig, "shapley")

# %% [markdown]
# **What you see.** The values add up exactly to the prediction minus the
# average prediction (46.3). The interaction $2x_1x_3$ is split between $x_1$
# and $x_3$, and the unused $x_4$ gets 0. Shapley values explain the model's
# arithmetic; they inherit every problem of correlated inputs.
#
# ## 5. An explanation can be entirely about batch
#
# **What this cell does.** 200 training samples: most cases were processed in
# batch 2, and gene 10 responds only to batch. Genes 1-3 carry a weak real
# disease signal. Fits a logistic regression, computes permutation importance
# (increase in log-loss), then evaluates AUC on an external set where batch is
# balanced across cases and controls. **Output:** a two-panel figure.

# %%
def expr(n_, p_case_batch2, p_ctrl_batch2):
    y_ = rng.binomial(1, 0.5, n_); b_ = rng.binomial(1, np.where(y_ == 1, p_case_batch2, p_ctrl_batch2))
    X_ = rng.normal(size=(n_, 10)); X_[:, :3] += 0.5 * y_[:, None]; X_[:, 9] += 2.5 * b_
    return X_, y_
def auc(s, y_):
    r = st.rankdata(s); n1 = y_.sum(); return (r[y_ == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(y_) - n1))
Xtr5, ytr5 = expr(200, 0.9, 0.1); Xin, yin = expr(1000, 0.9, 0.1); Xex, yex = expr(1000, 0.5, 0.5)
lr = sm.Logit(ytr5, sm.add_constant(Xtr5)).fit(disp=0)
prob = lambda X_: lr.predict(sm.add_constant(X_, has_constant="add"))
logloss = lambda p_, y_: -np.mean(y_ * np.log(p_) + (1 - y_) * np.log(1 - p_))
base = logloss(prob(Xin), yin); imp = []
for j in range(10):
    Xp_ = Xin.copy(); Xp_[:, j] = rng.permutation(Xp_[:, j]); imp.append(logloss(prob(Xp_), yin) - base)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.bar([f"g{j + 1}" for j in range(10)], imp, color=[COLORS["green"]] * 3 + [COLORS["grey"]] * 6 + [COLORS["red"]])
ax1.set_ylabel("importance (log-loss increase)"); ax1.set_title("Top feature: the batch gene (red)")
aucs = {"same design\n(batch confounded)": auc(prob(Xin), yin), "external\n(batch balanced)": auc(prob(Xex), yex)}
ax2.bar(list(aucs), list(aucs.values()), color=[COLORS["orange"], COLORS["blue"]]); ax2.axhline(0.5, ls="--", color="black")
ax2.set_ylim(0.4, 1); ax2.set_ylabel("AUC"); ax2.set_title("Performance collapses when batch is balanced")
show(fig, "batch_explanation")

# %% [markdown]
# **What you see.** The most important "biomarker" is the batch gene, and
# the model's accuracy falls sharply on data where batch no longer tracks
# disease. For pretrained ("foundation") models the same logic applies with
# more force: check whether your test samples were in the pretraining data,
# whether the [embedding](../../../glossary.md#embedding) separates batch or site, and whether the model beats a
# simple baseline (a linear model on [pseudobulk](../../../glossary.md#pseudobulk)) on the same splits.
#
# # Problems
#
# ## Problem 1: A Shapley weight
#
# **Your task.** With $|F| = 4$ features, compute the weight
# $|S|!(|F|-|S|-1)!/|F|!$ for a subset of size 1.
#
# **What you should see.** $2/24 = 0.0833$.

# %%
with exercise():
    F1, S1 = 4, 1
    print(f"weight = {math.factorial(S1) * math.factorial(F1 - S1 - 1) / math.factorial(___):.4f}")
## SOLUTION (uncomment to check)
# F1, S1 = 4, 1
# print(f"weight = {math.factorial(S1) * math.factorial(F1 - S1 - 1) / math.factorial(F1):.4f}")

# %% [markdown]
# **Explanation.** Of the 24 orderings of 4 features, those where one specific
# other feature precedes $j$ and the remaining two follow number $1!\times2! = 2$.
#
# ## Problem 2: Permutation importance from two losses
#
# **Your task.** Test [MSE](../../../glossary.md#mean-squared-error) is 1.0; after shuffling feature $j$ it averages 1.2.
# What is $\text{PI}_j$ (eq. (46.1))?
#
# **What you should see.** 0.2.

# %%
with exercise():
    mse_base, mse_perm = 1.0, 1.2
    print(f"PI = {mse_perm - ___:.1f}")
## SOLUTION (uncomment to check)
# mse_base, mse_perm = 1.0, 1.2
# print(f"PI = {mse_perm - mse_base:.1f}")

# %% [markdown]
# **Explanation.** Importance is measured in the loss's units; always say which
# loss and which data (test, not training).
#
# ## Problem 3: Shapley values of a linear model
#
# **Your task.** For a linear model with independent features, the Shapley
# value is $\beta_j(x_j - \bar x_j)$. Compute it for $\beta = 2$, $x_j = 1.5$,
# $\bar x_j = 0.5$.
#
# **What you should see.** 2.0.

# %%
with exercise():
    beta3, xj, xbar = 2.0, 1.5, 0.5
    print(f"phi_j = {beta3 * (xj - ___):.1f}")
## SOLUTION (uncomment to check)
# beta3, xj, xbar = 2.0, 1.5, 0.5
# print(f"phi_j = {beta3 * (xj - xbar):.1f}")

# %% [markdown]
# **Explanation.** Compare $x_2$ in section 4: $1\times(-0.5 - 0) = -0.5$,
# exactly its Shapley value there.
#
# ## What to take away
#
# 1. Importance and Shapley values describe the model; state the method and
#    the data they were computed on.
# 2. Correlated features split credit; interpret groups and report ranking
#    stability.
# 3. Permutation evaluates the model off the data manifold.
# 4. A top feature can be a batch proxy; validate on data where batch is
#    balanced.
# 5. Pretrained models must beat simple baselines on uncontaminated test data.
#
# **Next:** [E1 Design audit](../exercises/E1_design_audit.ipynb).
