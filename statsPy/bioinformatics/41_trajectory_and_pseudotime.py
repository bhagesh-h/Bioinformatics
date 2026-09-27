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
# # Applied 41: Trajectory inference and pseudotime
#
# **Curriculum link:** `stats.md` -> Topic 41, equations (41.1)-(41.3)
# ([Topic 41](../../../stats.md#topic-41-trajectory-inference-and-pseudotime))
# **Core modules used:** 11 ([splines](../../../glossary.md#spline)), 13 ([GLMs](../../../glossary.md#generalised-linear-model)), 17 ([PCA](../../../glossary.md#principal-component-analysis)), 18 (double dipping), 21 (single cell)
#
# **Next:** [Applied 42 Deconvolution and integration](42_deconvolution_and_integration.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | [scRNA-seq](../../../glossary.md#single-cell-data) of a differentiation process (e.g. haematopoiesis) |
# | **Here** | 600 cells on a known time course, 100 genes (30 dynamic); cells dwell in a middle stage |
#
# **The single most important fact.** Each cell is observed once, at one
# moment. [Pseudotime](../../../glossary.md#pseudotime) is an ordering inferred from expression, and testing
# genes against it reuses the same data.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | pseudotime as projection onto a curve, eq. (41.1) | PCA, a fitted curve, nearest points |
# | testing genes along pseudotime, eq. (41.2) | [Poisson](../../../glossary.md#poisson-distribution) GLM with a polynomial basis, [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) ratio test |
# | double dipping and a gene-split defence | splitting genes |
# | pseudotime is not time | [rank correlation](../../../glossary.md#rank-correlation) |
# | RNA velocity steady state, eq. (41.3) | a phase portrait |
#
# **Where this fits.** Single cells (Applied 21) can be ordered along a
# biological process. This module shows how pseudotime is built from PCA
# (Module 17) and why testing genes against it repeats the double dipping of
# Module 18.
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
import statsmodels.api as sm

OUT = setup("41_trajectory_and_pseudotime")
rng = np.random.default_rng(41)

# %% [markdown]
# ## 1. Cells along a known trajectory
#
# **What this cell does.** Draws 600 cells at true times between 0 and 1,
# with more cells in the middle stage (0.35-0.65), as if cells dwell there.
# 30 genes change smoothly with time (rising, falling or peaking); 70 do not.
# Counts are Poisson around a [size factor](../../../glossary.md#size-factor) times the gene's mean. Then
# log-normalises and computes the first two principal components.
# **Output:** a figure.

# %%
n, G, n_dyn = 600, 100, 30
def cells(n_dyn_=n_dyn):
    t_ = np.where(rng.uniform(size=n) < 0.6, rng.uniform(0.35, 0.65, n), rng.uniform(0, 1, n))
    s_ = np.exp(rng.normal(0, 0.3, n)); base = np.exp(rng.normal(1, 0.5, G))
    shape = np.zeros((n, G))
    for g in range(n_dyn_):
        kind_ = g % 3
        shape[:, g] = [2.5 * t_, 2.5 * (1 - t_), 3 * np.exp(-((t_ - 0.5) / 0.15) ** 2)][kind_]
    Y_ = rng.poisson(s_[:, None] * base * np.exp(shape))
    return t_, s_, Y_
def pcs(Y_, genes=None):
    L = np.log1p(Y_ / Y_.sum(1, keepdims=True) * 1e3); L = L if genes is None else L[:, genes]
    L = (L - L.mean(0)) / (L.std(0) + 1e-9); U, d, _ = np.linalg.svd(L, full_matrices=False); return U[:, :2] * d[:2]
t_true, s, Y = cells()
Zc = pcs(Y)
fig, ax = plt.subplots(figsize=(5.5, 4.2))
sc_ = ax.scatter(Zc[:, 0], Zc[:, 1], c=t_true, cmap="viridis", s=8); fig.colorbar(sc_, ax=ax, label="true time")
ax.set_xlabel("PC1"); ax.set_ylabel("PC2"); ax.set_title("Cells form a curved path")
show(fig, "pca_time")

# %% [markdown]
# **What you see.** The cells trace a curved path whose colour runs from early
# to late: the structure a trajectory method tries to recover.
#
# ## 2. Pseudotime as a projection onto a curve
#
# Eq. (41.1): $t_i = \arg\min_t\|z_i - g(t)\|^2$, where $z_i$ is cell $i$'s
# position in PC space, $g(t)$ a curve through the cloud and $t_i$ the
# pseudotime: where on the curve the cell is closest. We fit a principal curve
# simply: start from PC1 ranks, fit a cubic polynomial for each PC as a
# function of $t$, re-project every cell onto the curve, and repeat.
#
# **What this cell does.** Fits the curve, rescales pseudotime to [0, 1] by
# arclength, orients it to start at the early cells' end, and compares it with
# true time. **Output:** a two-panel figure.

# %%
def pseudotime(Z_, iters=5):
    t_ = st.rankdata(Z_[:, 0]) / len(Z_); grid = np.linspace(0, 1, 300)
    for _ in range(iters):
        coefs = [np.polyfit(t_, Z_[:, k], 3) for k in range(2)]
        curve = np.column_stack([np.polyval(c, grid) for c in coefs])
        arc = np.r_[0, np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]; arc /= arc[-1]
        nearest = np.argmin(((Z_[:, None, :] - curve[None, :, :]) ** 2).sum(2), axis=1)   # (41.1)
        t_ = arc[nearest]
    return t_, curve
pt, curve = pseudotime(Zc)
if st.spearmanr(pt, t_true)[0] < 0:
    pt = 1 - pt                                                         # orientation needs outside knowledge (e.g. a known start marker)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
ax1.scatter(Zc[:, 0], Zc[:, 1], c=pt, cmap="plasma", s=8); ax1.plot(curve[:, 0], curve[:, 1], color="black", lw=2)
ax1.set_xlabel("PC1"); ax1.set_ylabel("PC2"); ax1.set_title("Fitted curve; colour = pseudotime")
ax2.scatter(t_true, pt, s=6, color=COLORS["blue"]); ax2.plot([0, 1], [0, 1], "k--", lw=0.8)
ax2.set_xlabel("true time"); ax2.set_ylabel("pseudotime"); ax2.set_title(f"Spearman {st.spearmanr(pt, t_true)[0]:.2f}; the middle is stretched")
show(fig, "pseudotime")

# %% [markdown]
# **What you see.** The ordering matches true time well (high rank
# [correlation](../../../glossary.md#correlation)), but the relation is S-shaped: the crowded middle stage takes up
# most of the pseudotime axis. Pseudotime is an ordering, not a clock. The
# direction (which end is "early") also had to be supplied from outside.
#
# ## 3. Testing genes along pseudotime
#
# Eq. (41.2): $\log\mathbb E[Y_{gi}] = \log s_i + \sum_{k=1}^K\beta_{gk}b_k(t_i)$,
# where $Y_{gi}$ is gene $g$'s count in cell $i$, $s_i$ its size factor and
# $b_k$ basis functions of pseudotime (here $t, t^2, t^3$; tradeSeq uses
# splines). Test $H_0: \beta_{g1} = \dots = \beta_{gK} = 0$ by a likelihood ratio
# test with $K = 3$ [degrees of freedom](../../../glossary.md#degrees-of-freedom).
#
# **What this cell does.** Tests all 100 genes and plots the [p-values](../../../glossary.md#p-value) of
# dynamic and static genes. **Output:** a figure.

# %%
def gene_tests(Y_, t_, s_):
    B = sm.add_constant(np.column_stack([t_, t_ ** 2, t_ ** 3])); off = np.log(s_)
    p_ = []
    for g in range(Y_.shape[1]):
        f1 = sm.GLM(Y_[:, g], B, family=sm.families.Poisson(), offset=off).fit()
        f0 = sm.GLM(Y_[:, g], np.ones((len(t_), 1)), family=sm.families.Poisson(), offset=off).fit()
        p_.append(st.chi2.sf(2 * (f1.llf - f0.llf), 3))
    return np.array(p_)
p_real = gene_tests(Y, pt, s)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.scatter(np.arange(G), -np.log10(np.maximum(p_real, 1e-300)), c=np.where(np.arange(G) < n_dyn, COLORS["red"], COLORS["grey"]), s=12)
ax.axhline(-np.log10(0.05 / G), ls="--", color=COLORS["blue"]); ax.set_xlabel("gene (first 30 dynamic)"); ax.set_ylabel("-log10 p (capped)")
ax.set_title(f"Static genes significant at 0.05: {np.mean(p_real[n_dyn:] < 0.05):.0%}")
show(fig, "gene_tests")

# %% [markdown]
# **What you see.** The dynamic genes (red) are extremely significant. Some
# static genes also pass 0.05, more than the 5% expected: the pseudotime was
# estimated from all genes, including these, so it has partly aligned with
# their noise.
#
# ## 4. Double dipping, and a defence
#
# **What this cell does.** Simulates cells with **no** dynamic genes at all,
# runs the same pipeline (PCA, curve, pseudotime, tests), and compares with a
# gene-split version: build the pseudotime from genes 1-50 and test only genes
# 51-100. **Output:** p-value [histograms](../../../glossary.md#histogram).

# %%
t0, s0, Y0 = cells(n_dyn_=0)
pt0, _ = pseudotime(pcs(Y0))
p_dd = gene_tests(Y0, pt0, s0)
pt_split, _ = pseudotime(pcs(Y0, genes=np.arange(50)))
p_split = gene_tests(Y0[:, 50:], pt_split, s0)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
for ax, pv, t, col in [(axs[0], p_dd, "same genes build and test", "red"), (axs[1], p_split, "trajectory from genes 1-50, test 51-100", "blue")]:
    ax.hist(pv, bins=10, range=(0, 1), color=COLORS[col]); ax.set_xlabel("p-value (no real trajectory)")
    ax.set_title(f"{t}: {np.mean(pv < 0.05):.0%} p < 0.05", fontsize=10)
axs[0].set_ylabel("genes")
show(fig, "double_dipping")

# %% [markdown]
# **What you see.** Without any trajectory, the pipeline still returns an
# ordering and "significant" genes when the same genes build and test it. With
# the genes split, the p-values of the held-out genes are roughly flat. The
# pipeline never says "there is no trajectory here": compare with a null.
#
# ## 5. RNA velocity: a steady-state phase portrait
#
# Eq. (41.3): $\frac{du}{dt} = \alpha - \beta u$,
# $\frac{ds}{dt} = \beta u - \gamma s$, where $u$ and $s$ are unspliced and
# spliced RNA, $\alpha$ the transcription rate, $\beta$ splicing and $\gamma$
# degradation. At steady state $s = (\beta/\gamma)u$, so the slope of $s$
# on $u$ in cells at the extremes estimates $\beta/\gamma$; cells above the line
# are being switched off, below it switched on.
#
# **What this cell does.** Solves the equations for a gene switched on then
# off (with $\beta = 1$, $\gamma = 0.5$), samples noisy cells along it, and
# draws the phase portrait. **Output:** a figure.

# %%
dt = 0.01; tt = np.arange(0, 20, dt); u, sp = np.zeros_like(tt), np.zeros_like(tt)
alpha = np.where(tt < 10, 2.0, 0.0)
for i in range(1, len(tt)):
    u[i] = u[i - 1] + dt * (alpha[i - 1] - 1.0 * u[i - 1]); sp[i] = sp[i - 1] + dt * (1.0 * u[i - 1] - 0.5 * sp[i - 1])
idx = rng.choice(len(tt), 400); uo, so = u[idx] * rng.lognormal(0, 0.1, 400), sp[idx] * rng.lognormal(0, 0.1, 400)
fig, ax = plt.subplots(figsize=(5.5, 4))
ax.scatter(so, uo, c=np.where(tt[idx] < 10, COLORS["red"], COLORS["blue"]), s=8)
ax.plot(sp, u, color="black", lw=0.8); ax.plot([0, 4.2], [0, 2.1], "--", color=COLORS["grey"], label="steady state u = (gamma/beta) s")
ax.set_xlabel("spliced s"); ax.set_ylabel("unspliced u"); ax.legend(fontsize=8)
ax.set_title("Induction (red) above, repression (blue) below")
show(fig, "velocity")

# %% [markdown]
# **What you see.** Cells being switched on have more unspliced RNA than the
# steady-state line predicts; cells being switched off have less. Velocity
# methods read direction from this, assuming constant rates for all cells,
# which is often false: treat velocity arrows as hypotheses.
#
# # Problems
#
# ## Problem 1: Steady state of the velocity model
#
# **Your task.** With $\alpha = 2$, $\beta = 1$, $\gamma = 0.5$, set both
# derivatives in eq. (41.3) to 0 and solve for $u^*$ and $s^*$.
#
# **What you should see.** $u^* = 2$, $s^* = 4$.

# %%
with exercise():
    a1, b1, g1 = 2.0, 1.0, 0.5
    u_star = a1 / b1
    print(f"u* = {u_star:.0f};  s* = {b1 * u_star / ___:.0f}")
## SOLUTION (uncomment to check)
# a1, b1, g1 = 2.0, 1.0, 0.5
# u_star = a1 / b1
# print(f"u* = {u_star:.0f};  s* = {b1 * u_star / g1:.0f}")

# %% [markdown]
# **Explanation.** The steady-state slope $s^*/u^* = \beta/\gamma = 2$ is what
# velocity estimates from extreme cells.
#
# ## Problem 2: The critical value of the trajectory test
#
# **Your task.** The [likelihood ratio test](../../../glossary.md#wald-and-likelihood-ratio-tests) of eq. (41.2) with $K = 3$ basis
# functions compares twice the log-likelihood gain with $\chi^2_3$. Find the
# 5% critical value.
#
# **What you should see.** 7.81.

# %%
with exercise():
    print(f"chi-square(3) 95% quantile: {st.chi2.ppf(0.95, ___):.2f}")
## SOLUTION (uncomment to check)
# print(f"chi-square(3) 95% quantile: {st.chi2.ppf(0.95, 3):.2f}")

# %% [markdown]
# **Explanation.** The degrees of freedom are the number of basis
# coefficients set to zero under $H_0$.
#
# ## Problem 3: Why the middle is stretched
#
# **Your task.** 60% of cells sit in a stage that lasts 30% of real time.
# How many times denser (cells per unit time) is that stage than the rest?
#
# **What you should see.** 3.5 times.

# %%
with exercise():
    frac_cells, frac_time = 0.6, 0.3
    ratio = (frac_cells / frac_time) / ((1 - frac_cells) / (1 - ___))
    print(f"density ratio = {ratio:.1f}")
## SOLUTION (uncomment to check)
# frac_cells, frac_time = 0.6, 0.3
# ratio = (frac_cells / frac_time) / ((1 - frac_cells) / (1 - frac_time))
# print(f"density ratio = {ratio:.1f}")

# %% [markdown]
# **Explanation.** Pseudotime follows the density of cells, so dense stages
# are stretched: "halfway through pseudotime" is not "halfway through time".
#
# ## What to take away
#
# 1. Pseudotime is an ordering fitted to the data, with an externally chosen
#    direction; it is not a clock.
# 2. Testing genes against a pseudotime built from them is double dipping;
#    split genes or cells, or compare with a null.
# 3. The pipeline always finds a trajectory; check that one exists.
# 4. RNA velocity rests on strong kinetic assumptions.
#
# **Next:** [Applied 42](42_deconvolution_and_integration.ipynb).
