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
# # Applied 42: Deconvolution, batch integration, and zero-inflation
#
# **Curriculum link:** `stats.md` -> Topic 42, equations (42.1)-(42.6)
# ([Topic 42](../../../stats.md#topic-42-deconvolution-integration-and-zero-inflation))
# **Core modules used:** 11 (collinearity), 13 (count models), 19 (batch), 26 (compositions)
#
# **Next:** [Applied 43 Statistical genetics](43_advanced_statistical_genetics.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | bulk RNA-seq of blood with a single-cell reference; two [scRNA-seq](../../../glossary.md#single-cell-data) batches; [UMI](../../../glossary.md#umi) counts |
# | **Here** | simulated signatures of 4 immune cell types (two of them similar); a 2-D toy for [batch integration](../../../glossary.md#batch-integration); [NB](../../../glossary.md#negative-binomial-distribution) counts with and without extra zeros |
#
# **Three claims to test.** Deconvolution recovers cell proportions;
# integration removes batch without removing biology; single-cell data are
# "zero-inflated".
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [deconvolution](../../../glossary.md#deconvolution) as constrained [least squares](../../../glossary.md#least-squares), eq. (42.1)-(42.2) | projected gradient onto the simplex |
# | collinear signatures and unstable estimates | [correlation](../../../glossary.md#correlation) of signatures |
# | mutual nearest neighbours integration, eq. (42.3) | nearest-neighbour search |
# | checking [zero-inflation](../../../glossary.md#zero-inflation) against the NB prediction, eq. (42.4)-(42.5) | moment estimates per gene |
# | ligand-receptor scores with a [permutation](../../../glossary.md#permutation-test) null, eq. (42.6) | shuffling labels |
#
# **Where this fits.** Three tools that sit on top of Applied 20-21: splitting
# bulk samples into cell types, integrating batches (Module 19) and checking
# whether counts really need zero-inflation (Module 13).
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

OUT = setup("42_deconvolution_and_integration")
rng = np.random.default_rng(42)

# %% [markdown]
# ## 1. Deconvolution is constrained regression
#
# A bulk profile is a weighted sum of cell-type signatures (eq. (42.1)):
# $y = Sw + \varepsilon$ with $w_k \ge 0$ and $\sum_k w_k = 1$, where $y$ is
# the bulk expression of $G$ genes, $S$ the $G\times K$ signature matrix (one
# column per cell type) and $w$ the proportions. Estimate (eq. (42.2)):
#
# $$\hat w = \arg\min_{w\ge0,\ \mathbf 1^\top w = 1}\|y - Sw\|_2^2$$
#
# We solve it by **projected gradient descent**: step against the gradient
# $S^\top(Sw - y)$, then project back onto the simplex (non-negative weights
# summing to 1).
#
# **What this cell does.** Builds signatures for T, NK, B cells and monocytes
# over 200 genes (NK is made similar to T), mixes 40 bulk samples with random
# proportions plus noise, deconvolves them, and plots estimated against true
# proportions. **Output:** a figure.

# %%
types = ["T", "NK", "B", "Mono"]; Gs = 200
base = rng.lognormal(2, 1, Gs)
S = np.column_stack([base * rng.lognormal(0, 0.8, Gs) for _ in range(4)])
S[:, 1] = S[:, 0] * rng.lognormal(0, 0.25, Gs)                           # NK resembles T
def proj_simplex(v):
    u = np.sort(v)[::-1]; css = np.cumsum(u); k = np.flatnonzero(u - (css - 1) / np.arange(1, len(v) + 1) > 0)[-1]
    return np.maximum(v - (css[k] - 1) / (k + 1), 0)
def deconvolve(y, S_, iters=3000):
    w = np.full(S_.shape[1], 1 / S_.shape[1]); step = 1 / np.linalg.norm(S_, 2) ** 2
    for _ in range(iters):
        w = proj_simplex(w - step * S_.T @ (S_ @ w - y))                   # (42.2)
    return w
W_true = rng.dirichlet([3, 2, 2, 3], 40)
Yb = (S @ W_true.T).T * rng.lognormal(0, 0.1, (40, Gs))                  # multiplicative noise
W_hat = np.array([deconvolve(y, S) for y in Yb])
fig, ax = plt.subplots(figsize=(5.5, 4.2))
for k, col in enumerate(["blue", "orange", "green", "red"]):
    ax.scatter(W_true[:, k], W_hat[:, k], s=18, color=COLORS[col], label=f"{types[k]}: r = {np.corrcoef(W_true[:, k], W_hat[:, k])[0, 1]:.2f}")
ax.plot([0, 0.8], [0, 0.8], "k--", lw=0.8); ax.set_xlabel("true proportion"); ax.set_ylabel("estimated (42.2)"); ax.legend(fontsize=8)
ax.set_title("Similar signatures (T, NK) are hard to separate")
show(fig, "deconvolution")

# %% [markdown]
# **What you see.** B cells and monocytes, with distinct signatures, are
# recovered well. T and NK scatter much more: with nearly collinear columns in
# $S$, the data cannot tell a little more T from a little more NK, exactly like
# collinear predictors in Module 11. The estimates are also [compositional](../../../glossary.md#compositional-data): an
# error in one type forces errors in others because they must sum to 1.
#
# **What this cell does.** Quantifies the link: correlation between each pair
# of signatures, and the estimation error per cell type. **Output:** a table.

# %%
show_table(pd.DataFrame({"RMSE": np.sqrt(((W_hat - W_true) ** 2).mean(0)),
                         "max corr of signature with another": [np.max(np.delete(np.corrcoef(np.log(S).T)[k], k)) for k in range(4)]}, index=types))

# %% [markdown]
# **What you see.** The two cell types whose signatures correlate most have
# by far the largest errors. Merge them, or report them jointly.
#
# ## 2. Batch integration with mutual nearest neighbours
#
# Eq. (42.3): for cell $i$ in one batch, with $\mathcal M_i$ its **mutual**
# nearest neighbours in the other batch (each is among the other's $k$ nearest),
#
# $$\delta_i = \frac{1}{|\mathcal M_i|}\sum_{j\in\mathcal M_i}(x_j - x_i)$$
#
# where $x_i$ is the cell's expression vector; $\delta_i$ estimates the batch
# shift at that point, and MNN subtracts a smoothed $\delta$. The mutual
# requirement stops it from pairing a population that exists in only one batch.
#
# **What this cell does.** A 2-D toy: three populations; batch 2 is shifted
# and **lacks population C**. Compares no correction, centring each batch on
# its mean, and a simple MNN correction ($k = 15$, shift averaged over MNN
# pairs with a [Gaussian](../../../glossary.md#normal-distribution) kernel). **Output:** a three-panel figure.

# %%
cent = np.array([[0, 0], [4, 0], [2, 3.5]])
def batch(npop, shift):
    X_, lab_ = [], []
    for p_, m_ in enumerate(npop):
        X_.append(cent[p_] + rng.normal(0, 0.5, (m_, 2)) + shift); lab_ += [p_] * m_
    return np.vstack(X_), np.array(lab_)
X1, l1 = batch([150, 150, 150], np.zeros(2)); X2, l2 = batch([150, 150, 0], np.array([2.5, -1.5]))
def knn(A, B, k):
    d = ((A[:, None, :] - B[None, :, :]) ** 2).sum(2); return np.argsort(d, axis=1)[:, :k]
n12, n21 = knn(X2, X1, 15), knn(X1, X2, 15)
pairs = [(i, j) for i in range(len(X2)) for j in n12[i] if i in n21[j]]      # mutual pairs (batch-2 cell i, batch-1 cell j)
P2 = np.array([X2[i] for i, j in pairs]); D = np.array([X1[j] - X2[i] for i, j in pairs])   # (42.3) shift vectors
wk = np.exp(-((X2[:, None, :] - P2[None, :, :]) ** 2).sum(2) / (2 * 1.0 ** 2))
X2_mnn = X2 + (wk @ D) / wk.sum(1, keepdims=True)
X2_mean = X2 - X2.mean(0) + X1.mean(0)
fig, axs = plt.subplots(1, 3, figsize=(12, 3.8), sharex=True, sharey=True)
for ax, X2c, t in zip(axs, [X2, X2_mean, X2_mnn], ["no correction", "centre each batch", f"MNN ({len(pairs)} mutual pairs)"]):
    for X_, l_, mk in [(X1, l1, "o"), (X2c, l2, "^")]:
        ax.scatter(X_[:, 0], X_[:, 1], c=[COLORS[["blue", "orange", "green"][q]] for q in l_], marker=mk, s=8, alpha=0.6)
    ax.set_title(t)
axs[0].set_ylabel("dimension 2"); axs[1].set_xlabel("dimension 1 (circles batch 1, triangles batch 2; colour = population)")
show(fig, "integration")

# %% [markdown]
# **What you see.** Uncorrected, batch 2 (triangles) sits away from batch 1.
# Centring each batch misaligns everything, because batch 2 lacks population
# C and its mean is in a different place. MNN pairs only cells of shared
# populations, so A and B line up and C is left alone. Report a mixing metric
# **and** a biology-preservation metric; if batch is confounded with biology,
# no correction can tell them apart (Module 19).
#
# ## 3. Is there really zero-inflation?
#
# The zero-inflated NB (eq. (42.4)) adds structural zeros with probability
# $\pi$: $\Pr(Y=0) = \pi + (1-\pi)\,\mathrm{NB}(0;\mu,\phi)$. Before adding
# $\pi$, check whether the plain NB already predicts the zeros (eq. (42.5)):
#
# $$\Pr(Y=0) = \left(\frac{1/\phi}{1/\phi + \mu}\right)^{1/\phi}$$
#
# where $\mu$ is the gene's mean and $\phi$ its [dispersion](../../../glossary.md#dispersion).
#
# **What this cell does.** Simulates 1,000 cells x 400 genes of NB counts with
# a wide range of means (no inflation), plus 40 genes with 30% extra zeros.
# Estimates $\mu$ and $\phi$ per gene by moments
# ($\hat\phi = (s^2 - \bar y)/\bar y^2$) and compares observed with predicted
# zero fractions. **Output:** a figure.

# %%
nc, G3 = 1000, 440
mu3 = np.exp(rng.uniform(np.log(0.05), np.log(20), G3)); phi3 = 0.5
Y3 = rng.negative_binomial(1 / phi3, 1 / (1 + phi3 * mu3), (nc, G3))
zi = np.arange(G3) >= 400; Y3[:, zi] *= rng.uniform(size=(nc, zi.sum())) > 0.3   # extra (structural) zeros
m_, v_ = Y3.mean(0), Y3.var(0, ddof=1)
ph_ = np.clip((v_ - m_) / m_ ** 2, 1e-3, None)
pred0 = (1 / ph_ / (1 / ph_ + m_)) ** (1 / ph_)                          # (42.5)
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.scatter(m_[~zi], (Y3[:, ~zi] == 0).mean(0), s=8, color=COLORS["grey"], label="NB genes: observed")
ax.scatter(m_[zi], (Y3[:, zi] == 0).mean(0), s=12, color=COLORS["red"], label="genes with 30% extra zeros")
o = np.argsort(m_); ax.plot(m_[o], np.exp(-m_[o]), color=COLORS["blue"], label="Poisson prediction")
ax.scatter(m_[~zi], pred0[~zi], s=3, color="black", label="NB prediction (42.5)")
ax.set_xscale("log"); ax.set_xlabel("gene mean"); ax.set_ylabel("fraction of zero counts"); ax.legend(fontsize=8)
ax.set_title("Most zeros are predicted by the NB itself")
show(fig, "zero_inflation")

# %% [markdown]
# **What you see.** Ordinary NB genes have many zeros, far more than a
# [Poisson](../../../glossary.md#poisson-distribution) would predict, yet they sit on the NB prediction: "mostly zeros" is
# not evidence of zero-inflation. The truly inflated genes (red) stand above the
# curve (their moment estimates of $\phi$ are also inflated, which partly hides
# them; a proper ZINB [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) comparison is sharper).
#
# ## 4. Cell-cell communication scores need a null
#
# Eq. (42.6): $C^{(a\to b)}_{LR} = f(\bar x^{(a)}_L, \bar x^{(b)}_R)$, a
# function (here the product) of the ligand's mean expression in sender type
# $a$ and the receptor's mean in receiver type $b$. High expression alone gives
# high scores, so compare with a null from shuffled cell-type labels.
#
# **What this cell does.** 600 cells of 3 types; the ligand is high in type 1
# and the receptor high in type 2. Scores the pair 1 to 2, and a pair of two
# broadly expressed genes, against 999 label permutations. **Output:** a figure.

# %%
ct = rng.integers(0, 3, 600)
lig = rng.poisson(np.where(ct == 0, 5.0, 1.0)); rec = rng.poisson(np.where(ct == 1, 5.0, 1.0))
hk1, hk2 = rng.poisson(6.0, 600), rng.poisson(6.0, 600)                  # broadly expressed genes
score = lambda L_, R_, lab: L_[lab == 0].mean() * R_[lab == 1].mean()    # (42.6), f = product
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4))
for ax, (L_, R_, t) in zip(axs, [(lig, rec, "specific ligand-receptor pair"), (hk1, hk2, "two broadly expressed genes")]):
    obs = score(L_, R_, ct); null = np.array([score(L_, R_, rng.permutation(ct)) for _ in range(999)])
    ax.hist(null, 30, color=COLORS["grey"]); ax.axvline(obs, color=COLORS["red"], lw=2)
    ax.set_title(f"{t}: score {obs:.1f}, p = {(1 + np.sum(null >= obs)) / 1000:.3f}", fontsize=10); ax.set_xlabel("score 1 -> 2")
axs[0].set_ylabel("permutations")
show(fig, "communication")

# %% [markdown]
# **What you see.** The specific pair's score is far outside its null. The
# broadly expressed pair has an even higher raw score (36 versus about 25) but
# is unremarkable against its null: raw scores rank abundance, not
# specificity. Communication claims are hypotheses for experiments.
#
# # Problems
#
# ## Problem 1: Zeros predicted by the NB
#
# **Your task.** Using eq. (42.5), compute the probability of a zero for a gene
# with $\mu = 0.1$ and $\phi = 0.5$, and compare with a Poisson ($e^{-\mu}$).
#
# **What you should see.** NB 0.907, Poisson 0.905: both near 91% with no
# inflation at all.

# %%
with exercise():
    mu1, phi1 = 0.1, 0.5
    r1 = 1 / phi1
    print(f"NB: {(r1 / (r1 + mu1)) ** ___:.3f};  Poisson: {np.exp(-mu1):.3f}")
## SOLUTION (uncomment to check)
# mu1, phi1 = 0.1, 0.5
# r1 = 1 / phi1
# print(f"NB: {(r1 / (r1 + mu1)) ** r1:.3f};  Poisson: {np.exp(-mu1):.3f}")

# %% [markdown]
# **Explanation.** Low-expressed genes are mostly zero whatever the model;
# only zeros beyond the fitted NB curve suggest inflation.
#
# ## Problem 2: Deconvolution by hand
#
# **Your task.** Two cell types have signatures over 3 genes $(10, 0, 5)$ and
# $(0, 10, 5)$; a bulk sample reads $(3, 7, 5)$. Solve for $w$ and check it
# sums to 1.
#
# **What you should see.** $w = (0.3, 0.7)$.

# %%
with exercise():
    S2 = np.array([[10.0, 0.0], [0.0, 10.0], [5.0, 5.0]]); y2 = np.array([3.0, 7.0, 5.0])
    w2 = deconvolve(___, S2)
    print(f"w = {np.round(w2, 3)};  sum = {w2.sum():.2f}")
## SOLUTION (uncomment to check)
# S2 = np.array([[10.0, 0.0], [0.0, 10.0], [5.0, 5.0]]); y2 = np.array([3.0, 7.0, 5.0])
# w2 = deconvolve(y2, S2)
# print(f"w = {np.round(w2, 3)};  sum = {w2.sum():.2f}")

# %% [markdown]
# **Explanation.** The third gene is uninformative (equal in both types); the
# first two identify the mixture exactly.
#
# ## Problem 3: One MNN shift vector
#
# **Your task.** A batch-2 cell has three mutual neighbours in batch 1 at
# [offsets](../../../glossary.md#offset) $(1, 2)$, $(1.2, 1.8)$ and $(0.8, 2.2)$ from it. Compute
# $\delta_i$ (eq. (42.3)).
#
# **What you should see.** $(1, 2)$.

# %%
with exercise():
    offsets = np.array([[1.0, 2.0], [1.2, 1.8], [0.8, 2.2]])
    print("delta =", np.round(offsets.mean(axis=___), 2))
## SOLUTION (uncomment to check)
# offsets = np.array([[1.0, 2.0], [1.2, 1.8], [0.8, 2.2]])
# print("delta =", np.round(offsets.mean(axis=0), 2))

# %% [markdown]
# **Explanation.** Averaging over several matches makes the local batch
# estimate robust to any single mismatched pair.
#
# ## What to take away
#
# 1. Deconvolution is constrained regression: collinear signatures give
#    unstable, compositional estimates; check the fit and match the reference.
# 2. Integration must preserve biology; MNN's mutual pairing protects
#    populations present in one batch only; report mixing and preservation.
# 3. Test zero-inflation against the NB prediction before modelling it.
# 4. Communication scores need a specificity null.
#
# **Next:** [Applied 43](43_advanced_statistical_genetics.ipynb).
