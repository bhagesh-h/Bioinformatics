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
# # Module 19: Batch effects and unwanted variation
#
# **Curriculum link:** `stats.md` -> Topic 19, equations (19.1)-(19.6)
# ([Topic 19](../../../stats.md#topic-19-batch-effects-and-unwanted-variation))
# **Assumes:** `11`, `17`.
#
# **Next:** [Module 28a Survival and longitudinal](28a_survival_and_longitudinal.ipynb) (reading order), or the applied modules from 20.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the location-scale [batch effect](../../../glossary.md#batch-effect) model, eq. (19.1) | simulating a gene x sample matrix |
# | diagnosing with [PCA](../../../glossary.md#principal-component-analysis) before correcting | |
# | identifiability and confounded designs, eq. (19.3) | matrix rank |
# | a ComBat-style correction, with and without the design, eq. (19.2) | per-batch means and SDs |
# | adjusting in the model instead, eq. (19.4); surrogate variables, eq. (19.5) | |
#
# **Where this fits.** PCA and [clustering](../../../glossary.md#clustering) (17-18) often reveal batch before
# biology. This module models batch effects, shows when they can be corrected
# and when a confounded design cannot be rescued (Module 01), and prepares the
# applied modules, where batch is everywhere.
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

OUT = setup("19_batch_effects")
rng = np.random.default_rng(19)

# %% [markdown]
# ## 1. The location-scale model
#
# For feature $g$ and sample $j$ in batch $i$ (eq. (19.1)):
#
# $$Y_{ijg} = \alpha_g + \mathbf{x}_j^\top\boldsymbol\beta_g + \gamma_{ig} + \delta_{ig}\varepsilon_{ijg}$$
#
# where $\alpha_g$ is the feature's baseline, $\mathbf x_j^\top\boldsymbol\beta_g$
# the biology (condition), $\gamma_{ig}$ a batch shift and $\delta_{ig}$ a batch
# scaling of the noise $\varepsilon$.
#
# **What this cell does.** Simulates 1,000 genes x 24 samples in 3 batches, a
# condition that changes 100 genes, crossed with batch (balanced design), and
# shows PCA before any correction. **Output:** a figure.

# %%
G, nb, per = 1000, 3, 8
batch = np.repeat(np.arange(nb), per); cond = np.tile([0, 1], nb * per // 2)
alpha = rng.normal(8, 2, G); beta = np.where(np.arange(G) < 100, 1.0, 0.0)
gamma = rng.normal(0, 1.0, (nb, G)); delta = rng.uniform(0.7, 1.5, (nb, G))
Y = alpha[:, None] + np.outer(beta, cond) + gamma[batch].T + delta[batch].T * rng.normal(0, 0.5, (G, nb * per))
def pca2(M):
    Mc = M - M.mean(1, keepdims=True); U, d, Vt = np.linalg.svd(Mc, full_matrices=False); return Vt[:2].T * d[:2]
def pca_plot(ax, Z, title, cnd=None):
    cnd = cond if cnd is None else cnd
    for b_, mk in zip(range(nb), ["o", "s", "^"]):
        for c_, col in [(0, "blue"), (1, "red")]:
            m = (batch == b_) & (cnd == c_); ax.scatter(Z[m, 0], Z[m, 1], marker=mk, color=COLORS[col], s=30)
    ax.set_title(title); ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
fig, ax = plt.subplots(figsize=(6, 4))
pca_plot(ax, pca2(Y), "Before correction: batch (shape) dominates, condition (colour) hidden")
show(fig, "pca_before")

# %% [markdown]
# **What you see.** Samples cluster by batch (marker shape); condition (colour)
# is invisible. Always look at this plot, coloured by every [covariate](../../../glossary.md#covariate), before
# any test.
#
# ## 2. Identifiability
#
# With condition column $\mathbf A$ and batch columns $\mathbf B$, the design is
# (eq. (19.3)) $\mathbf{X} = [\mathbf{1}\ \mathbf{A}\ \mathbf{B}]$. If every
# control is in one batch and every treated sample in another, $\mathbf A$ is a
# combination of the $\mathbf B$ columns, the rank drops, and the condition effect
# is not identifiable. Partial [confounding](../../../glossary.md#confounder) inflates the SE by $\sqrt{\mathrm{VIF}}$
# (eq. (11.12)).
#
# **What this cell does.** Checks the rank for the balanced design and for a
# fully confounded one. **Output:** two ranks.

# %%
for name, cnd in [("balanced", cond), ("confounded", (batch >= 1).astype(int))]:
    Xd = np.column_stack([np.ones(24), cnd, batch == 1, batch == 2]).astype(float)
    print(f"{name:<11} rank {np.linalg.matrix_rank(Xd)} of {Xd.shape[1]}")

# %% [markdown]
# **What you see.** In the confounded case the rank is 3 of 4 (with batches 2
# and 3 all treated the condition equals their sum): nothing can recover the
# condition effect. Design balanced experiments.
#
# %% [markdown]
# **What this cell does.** Draws which batch each condition's samples fall
# into, for the balanced and the fully confounded design. **Output:** a two-
# panel figure.

# %%
fig, axs = plt.subplots(1, 2, figsize=(9, 3))
for ax, (name, cnd) in zip(axs, [("balanced", cond), ("confounded", (batch >= 1).astype(int))]):
    tab_ = np.array([[np.sum((batch == b_) & (cnd == c_)) for b_ in range(nb)] for c_ in (0, 1)])
    ax.imshow(tab_, cmap="Blues", vmin=0); ax.grid(False)
    for i in range(2):
        for j in range(nb):
            ax.text(j, i, tab_[i, j], ha="center", va="center", fontsize=12)
    ax.set_xticks(range(nb), [f"batch {j + 1}" for j in range(nb)]); ax.set_yticks([0, 1], ["condition 0", "condition 1"]); ax.set_title(f"{name}: samples per cell")
show(fig, "ident_designs")

# %% [markdown]
# **What you see.** In the balanced design every batch contains both
# conditions, so batch and condition can be separated. In the confounded
# design each batch holds only one condition: the empty cells are exactly why
# the rank drops.
#
# ## 3. A ComBat-style correction, and why the design must go in
#
# The correction (eq. (19.2)) standardises each batch, *after* removing the
# biology the model knows about:
#
# $$Y^{*}_{ijg} = \frac{\hat\sigma_g}{\hat\delta_{ig}}\Big(Y_{ijg} - \hat\alpha_g - \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g - \hat\gamma_{ig}\Big) + \hat\alpha_g + \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g$$
#
# where hats are estimates, $\hat\sigma_g$ the pooled SD of feature $g$ and
# $\hat\delta_{ig}$ its SD within batch $i$. (Real ComBat also shrinks
# $\hat\gamma, \hat\delta$ across features.)
#
# **What this cell does.** Implements the correction (a) including condition in
# the model and (b) ignoring it, for an **unbalanced** design where batch 1 is
# mostly treated; compares the recovered condition effect for the 100 true genes.
# **Output:** a table and PCA after correction.

# %%
cond_u = np.r_[np.ones(6), np.zeros(2), np.tile([0, 1], 4), np.zeros(6), np.ones(2)].astype(int)
Yu = alpha[:, None] + np.outer(beta, cond_u) + gamma[batch].T + delta[batch].T * rng.normal(0, 0.5, (G, 24))
def combat(Ymat, cnd, use_design=True):
    Xd = np.column_stack([np.ones(24), cnd]) if use_design else np.ones((24, 1))
    Xb = np.column_stack([Xd] + [(batch == b_).astype(float) for b_ in range(1, nb)])
    coef = np.linalg.lstsq(Xb, Ymat.T, rcond=None)[0]
    bio = Xd @ coef[:Xd.shape[1]]                                     # biology + baseline, per sample
    R = Ymat.T - Xb @ coef                                            # residuals after batch and biology
    out = np.empty_like(Ymat.T)
    for b_ in range(nb):
        m = batch == b_
        out[m] = R[m] / R[m].std(0, ddof=1) * R.std(0, ddof=1)
    return (out + bio).T
rows = []
for name, M in [("uncorrected", Yu), ("corrected with the design", combat(Yu, cond_u)), ("corrected ignoring the design", combat(Yu, cond_u, False))]:
    eff = M[:100, cond_u == 1].mean(1) - M[:100, cond_u == 0].mean(1)
    rows.append({"data": name, "mean estimated effect (truth 1)": eff.mean()})
show_table(pd.DataFrame(rows))
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
pca_plot(ax[0], pca2(combat(Y, cond)), "Balanced design, corrected with design")
pca_plot(ax[1], pca2(combat(Yu, cond_u, False)), "Unbalanced, corrected WITHOUT design", cond_u)
show(fig, "pca_after")

# %% [markdown]
# **What you see.** With the design in the correction the effect is recovered
# (about 1). Ignoring the design in an unbalanced experiment removes part of the
# biology along with the batch, shrinking the effect. And even a good correction
# understates uncertainty: prefer adjusting in the model for testing.
#
# ## 4. Adjusting in the model, and surrogate variables
#
# Include batch as a covariate (eq. (19.4)); if batch is unrecorded, estimate it
# from the [residuals](../../../glossary.md#residual) (eq. (19.5)):
#
# $$\mathbb{E}[Y_{g}] = \beta_{0g} + \beta_{1g}\,\text{condition} + \sum_{b}\gamma_{bg}\,\mathbb{1}\{\text{batch}=b\}, \qquad \mathbf{R} = \mathbf{Y} - \hat{\mathbf{Y}}_{\text{bio}} = \mathbf{U}\mathbf{D}\mathbf{V}^\top$$
#
# where the top right singular vectors of the residual matrix $\mathbf R$
# (patterns across samples) are the surrogate variables.
#
# **What this cell does.** Fits, for each of the 100 true genes, $y \sim$
# condition, $y \sim$ condition + batch, and $y \sim$ condition + 2 surrogate
# variables; compares the average t statistic. Then plots the first surrogate
# variable against the true batch. **Output:** a table and a figure.

# %%
def mean_t(extra):
    Xd = np.column_stack([np.ones(24), cond_u] + extra)
    ts = []
    for g in range(100):
        b_, res, *_ = np.linalg.lstsq(Xd, Yu[g], rcond=None)
        s2 = np.sum((Yu[g] - Xd @ b_) ** 2) / (24 - Xd.shape[1])
        ts.append(b_[1] / np.sqrt(s2 * np.linalg.inv(Xd.T @ Xd)[1, 1]))
    return np.mean(ts)
Rres = Yu - np.linalg.lstsq(np.column_stack([np.ones(24), cond_u]), Yu.T, rcond=None)[0].T @ np.column_stack([np.ones(24), cond_u]).T
sv = np.linalg.svd(Rres - Rres.mean(1, keepdims=True), full_matrices=False)[2][:2].T
show_table(pd.DataFrame({"model": ["condition only", "condition + batch", "condition + 2 surrogate variables"],
                         "mean t of true genes": [mean_t([]), mean_t([(batch == 1).astype(float), (batch == 2).astype(float)]), mean_t([sv[:, 0], sv[:, 1]])]}))
fig, ax = plt.subplots(figsize=(6, 3.3))
ax.scatter(np.arange(24), sv[:, 0], c=[COLORS[["blue", "orange", "green"][b_]] for b_ in batch], s=40)
ax.set_xlabel("sample"); ax.set_ylabel("surrogate variable 1"); ax.set_title("The first SV recovers the unrecorded batch (colour)")
show(fig, "surrogate")

# %% [markdown]
# **What you see.** Ignoring batch leaves its variation in the residuals and
# weakens the tests; adding batch (or surrogate variables, when batch is
# unknown) restores [power](../../../glossary.md#power). The first surrogate variable separates the three
# batches without being told.
#
# # Problems
#
# ## Problem 1: How much does partial confounding cost?
#
# **Your task.** With condition regressed on batch giving $R^2 = 0.8$, compute the
# [VIF](../../../glossary.md#variance-inflation-factor) and the SE inflation factor.
#
# **What you should see.** VIF 5, SE 2.24 times larger.

# %%
with exercise():
    R2 = 0.8
    vif = 1 / (1 - ___)
    print(f"VIF = {vif:.1f};  SE inflated {np.sqrt(___):.2f}x")
## SOLUTION (uncomment to check)
# R2 = 0.8
# vif = 1 / (1 - R2)
# print(f"VIF = {vif:.1f};  SE inflated {np.sqrt(vif):.2f}x")

# %% [markdown]
# **Explanation.** Partial confounding is recoverable but expensive; full
# confounding ($R^2 = 1$) is not recoverable at all.
#
# ## Problem 2: Correlate the surrogate variable with batch
#
# **Your task.** Compute the $R^2$ of the first surrogate variable on batch
# (one-way [ANOVA](../../../glossary.md#anova): [variance](../../../glossary.md#variance) of the batch means of SV1 over the variance of SV1).
#
# **What you should see.** Close to 1.

# %%
with exercise():
    sv1 = sv[:, 0]
    means_b = np.array([sv1[batch == b_].mean() for b_ in range(nb)])[batch]
    print(f"R^2 of SV1 on batch: {np.var(means_b) / np.var(___):.3f}")
## SOLUTION (uncomment to check)
# sv1 = sv[:, 0]
# means_b = np.array([sv1[batch == b_].mean() for b_ in range(nb)])[batch]
# print(f"R^2 of SV1 on batch: {np.var(means_b) / np.var(sv1):.3f}")

# %% [markdown]
# **Explanation.** SVA recovers batch structure from the data; validate it
# against any recorded technical metadata before trusting it.
#
# ## What to take away
#
# 1. Diagnose first: PCA coloured by every covariate.
# 2. A confounded design cannot be corrected; balance batches across conditions.
# 3. Corrections must include the biological design, or they remove biology.
# 4. For inference, adjust for batch in the model; correct the matrix only for
#    visualisation and clustering.
# 5. Surrogate variables estimate unrecorded batches.
#
# **Next:** [Module 28a](28a_survival_and_longitudinal.ipynb).
