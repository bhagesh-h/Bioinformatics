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
# # Applied 30: Networks and multi-omics integration
#
# **Curriculum link:** `stats.md` -> Topic 30, equations (30.1)-(30.6)
# ([Topic 30](../../../stats.md#topic-30-networks-and-multivariate-integration))
# **Core modules used:** 10 (partial [correlation](../../../glossary.md#correlation)), 16-17 ([SVD](../../../glossary.md#eigenvalue-and-singular-value), [PCA](../../../glossary.md#principal-component-analysis)), 18 ([clustering](../../../glossary.md#clustering)), 19 (batch)
#
# **Next:** [Applied 41 Trajectories and pseudotime](41_trajectory_and_pseudotime.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | a cohort with RNA, protein and methylation on the same samples |
# | **Here** | 60 samples; 300 RNA, 100 protein, 200 methylation features, built from 3 known latent factors (one is a technical batch) |
#
# **The recurring failure.** Networks and factors are always found; the
# question is whether they are stable, and whether they are biology or
# technique.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | soft-thresholded co-expression and topological overlap, eq. (30.1)-(30.2) | matrix powers and products |
# | modules and eigengenes, eq. (30.3) | `scipy.cluster.hierarchy`; PC1 |
# | marginal versus [partial correlation](../../../glossary.md#precision-matrix-and-partial-correlation), eq. (30.4), (10.6) | inverting a [covariance](../../../glossary.md#covariance) matrix |
# | multi-block latent factors, eq. (30.6) | SVD of concatenated blocks |
# | stability and sample size | Rand index over repeated simulations |
#
# **Where this fits.** Beyond single genes, networks and multi-omics
# integration study joint structure: partial correlation (Module 10), SVD and
# latent factors (16-17), and the constant risk that a factor is batch (19).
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
from scipy.cluster.hierarchy import linkage, fcluster, leaves_list
from scipy.spatial.distance import squareform

OUT = setup("30_networks_and_multiomics")
rng = np.random.default_rng(30)

# %% [markdown]
# ## 1. A multi-omics cohort built from known factors
#
# The multi-block factor model (eq. (30.6)):
# $\mathbf Y^{(m)} = \mathbf Z\mathbf W^{(m)\top} + \mathbf E^{(m)}$, where
# $\mathbf Y^{(m)}$ is assay $m$ (samples x features), $\mathbf Z$ the factor
# values of each sample (shared by all assays), $\mathbf W^{(m)}$ the assay's
# loadings and $\mathbf E^{(m)}$ noise.
#
# **What this cell does.** Simulates 3 factors: factor 1 acts in all three
# assays, factor 2 in RNA and protein, factor 3 is a processing batch that
# affects only RNA. Each feature loads on at most one factor. **Output:** a
# figure of the true loadings.

# %%
def make_cohort(n_, rng=rng):
    Z = rng.normal(size=(n_, 3))
    spec = {"RNA": (300, [(0, 100, 0), (100, 200, 1), (200, 250, 2)]),
            "protein": (100, [(0, 50, 0), (50, 100, 1)]),
            "methylation": (200, [(0, 80, 0)])}
    Ys, Ws, lab = {}, {}, {}
    for a, (p_, blocks) in spec.items():
        W = np.zeros((p_, 3)); lb = np.full(p_, 3)
        for lo, hi, k in blocks:
            W[lo:hi, k] = rng.normal(0.8, 0.1, hi - lo); lb[lo:hi] = k
        Ys[a] = Z @ W.T + rng.normal(size=(n_, p_)); Ws[a] = W; lab[a] = lb
    return Z, Ys, Ws, lab
Z, Ys, Ws, lab = make_cohort(60)
fig, axs = plt.subplots(1, 3, figsize=(10, 3.4), sharey=True)
for ax, (a, W) in zip(axs, Ws.items()):
    ax.imshow(W, aspect="auto", cmap="Blues", vmin=0, vmax=1, interpolation="nearest")
    ax.set_xticks(range(3), ["F1", "F2", "F3 (batch)"]); ax.set_title(f"{a} loadings"); ax.set_xlabel("factor")
axs[0].set_ylabel("feature")
show(fig, "true_loadings")

# %% [markdown]
# **What you see.** Blocks of features respond to each factor. The truth is
# known, so we can check what each method recovers.
#
# ## 2. Co-expression networks and modules
#
# Soft thresholding (eq. (30.1)): $a_{ij} = |\operatorname{cor}(x_i,x_j)|^\beta$,
# with $x_i$ gene $i$'s profile and $\beta$ the power (6 here). Topological
# overlap (eq. (30.2)):
#
# $$\mathrm{TOM}_{ij} = \frac{\sum_{u\ne i,j}a_{iu}a_{uj} + a_{ij}}{\min(k_i,k_j) + 1 - a_{ij}},\qquad k_i = \sum_u a_{iu}$$
#
# where $k_i$ is gene $i$'s connectivity; TOM is high when two genes share many
# strong neighbours. Modules come from hierarchical clustering on
# $1 - \mathrm{TOM}$ (here Ward linkage cut into 4 groups; WGCNA itself uses
# average linkage with a dynamic tree cut); the module eigengene (eq. (30.3)) is the module's first
# principal component.
#
# **What this cell does.** Builds the RNA network, clusters it into 4
# modules, draws the adjacency transform and the TOM heatmap (ordered by the
# clustering), and correlates each eigengene with the true factors.
# **Output:** a two-panel figure and a table.

# %%
def tom_modules(Y, k=4, beta=6):
    A = np.abs(np.corrcoef(Y.T)) ** beta; np.fill_diagonal(A, 0)          # (30.1)
    kc = A.sum(1); T = (A @ A + A) / (np.minimum.outer(kc, kc) + 1 - A); np.fill_diagonal(T, 1)   # (30.2)
    L = linkage(squareform(1 - T, checks=False), "ward")
    return T, L, fcluster(L, k, "maxclust")
T, L, mods = tom_modules(Ys["RNA"])
o = leaves_list(L)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
r = np.linspace(0, 1, 100)
for b_, col in [(1, "grey"), (3, "orange"), (6, "red")]:
    ax1.plot(r, r ** b_, color=COLORS[col], label=f"beta = {b_}")
ax1.set_xlabel("|correlation|"); ax1.set_ylabel("adjacency a_ij"); ax1.legend(fontsize=8); ax1.set_title("Soft thresholding (30.1)")
ax2.imshow(T[np.ix_(o, o)], cmap="magma_r", vmax=np.quantile(T, 0.99)); ax2.set_title("TOM, genes ordered by clustering"); ax2.set_xticks([]); ax2.set_yticks([])
show(fig, "tom")
def eigengene(Ym):
    Yc = (Ym - Ym.mean(0)) / Ym.std(0); U, d, _ = np.linalg.svd(Yc, full_matrices=False); return U[:, 0] * d[0]   # (30.3)
eg = {f"module {k} ({np.sum(mods == k)} genes)": eigengene(Ys["RNA"][:, mods == k]) for k in np.unique(mods)}
show_table(pd.DataFrame({k: [abs(np.corrcoef(v, Z[:, f])[0, 1]) for f in range(3)] for k, v in eg.items()}, index=["|r| with F1", "|r| with F2", "|r| with F3 (batch)"]).T)

# %% [markdown]
# **What you see.** Raising correlations to the 6th power keeps strong ones
# and wipes out weak ones. The TOM heatmap shows three dark blocks (the three
# factor-driven gene groups) and a pale background module of noise genes. Each
# eigengene correlates strongly with one factor, including the batch factor: a
# module is not automatically biology.
#
# ## 3. Marginal versus partial correlation
#
# In a chain $A \to B \to C$, $A$ and $C$ are correlated only through $B$. The
# partial correlation removes that: from the precision matrix
# $\boldsymbol\Theta = \boldsymbol\Sigma^{-1}$ (eq. (10.6)),
# $\rho_{ij\cdot\text{rest}} = -\Theta_{ij}/\sqrt{\Theta_{ii}\Theta_{jj}}$, and
# $\Theta_{ij} = 0$ means no direct edge. The graphical [lasso](../../../glossary.md#lasso-and-ridge-regression) (eq. (30.4))
# estimates a sparse $\boldsymbol\Theta$ when features outnumber samples; here
# $n$ is large, so plain inversion suffices.
#
# **What this cell does.** Simulates a 5-gene chain and compares the
# correlation and partial-correlation matrices. **Output:** a two-panel figure.

# %%
n3 = 500; chain = np.empty((n3, 5)); chain[:, 0] = rng.normal(size=n3)
for k in range(1, 5):
    chain[:, k] = 0.8 * chain[:, k - 1] + 0.6 * rng.normal(size=n3)
Cm = np.corrcoef(chain.T); Th = np.linalg.inv(np.cov(chain.T))
Pc = -Th / np.sqrt(np.outer(np.diag(Th), np.diag(Th))); np.fill_diagonal(Pc, 1)
fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
for ax, M_, t in [(axs[0], Cm, "Correlation: everything connected"), (axs[1], Pc, "Partial correlation: only the chain")]:
    ax.imshow(M_, cmap="RdBu_r", vmin=-1, vmax=1)
    for i in range(5):
        for j in range(5):
            ax.text(j, i, f"{M_[i, j]:.2f}", ha="center", va="center", fontsize=8)
    ax.set_xticks(range(5), list("ABCDE")); ax.set_yticks(range(5), list("ABCDE")); ax.set_title(t, fontsize=10)
show(fig, "partial_correlation")

# %% [markdown]
# **What you see.** The correlation matrix links every pair (A and E are
# correlated through three intermediates); partial correlations are
# substantial only between neighbours in the chain. Networks from marginal
# correlation draw many indirect edges.
#
# ## 4. Multi-block latent factors
#
# A simple MOFA-like decomposition: standardise every feature, divide each
# assay by $\sqrt{p_m}$ (so a large assay does not dominate), concatenate, and
# take the SVD (Module 16); the left singular vectors estimate $\mathbf Z$.
#
# **What this cell does.** Extracts 3 factors, computes how much of each
# assay's [variance](../../../glossary.md#variance) each factor explains, and how well each matches a true
# factor. **Output:** a heatmap and a table.

# %%
blocks = {a: (Y - Y.mean(0)) / Y.std(0) / np.sqrt(Y.shape[1]) for a, Y in Ys.items()}
U, d, _ = np.linalg.svd(np.hstack(list(blocks.values())), full_matrices=False); Zh = U[:, :3] * d[:3]
def r2(Yb, f):
    B_ = np.linalg.lstsq(np.column_stack([np.ones(len(f)), f]), Yb, rcond=None)[0]
    return 1 - np.sum((Yb - np.column_stack([np.ones(len(f)), f]) @ B_) ** 2) / np.sum((Yb - Yb.mean(0)) ** 2)
VE = np.array([[r2(blocks[a], Zh[:, k]) for k in range(3)] for a in blocks])
fig, ax = plt.subplots(figsize=(5.5, 3.4))
im = ax.imshow(VE, cmap="Greens", vmin=0); fig.colorbar(im, ax=ax, label="variance explained")
for i in range(3):
    for k in range(3):
        ax.text(k, i, f"{VE[i, k]:.2f}", ha="center", va="center", fontsize=9)
ax.set_xticks(range(3), ["factor 1", "factor 2", "factor 3"]); ax.set_yticks(range(3), list(blocks)); ax.set_title("Which assays each factor explains")
show(fig, "factor_variance")
show_table(pd.DataFrame(np.abs(np.corrcoef(Zh.T, Z.T)[:3, 3:]), index=["est. factor 1", "est. factor 2", "est. factor 3"], columns=["true F1", "true F2", "true F3 (batch)"]))

# %% [markdown]
# **What you see.** One factor explains variance in all three assays (the
# shared biology), one mainly RNA and protein, and one only RNA: the batch.
# Nothing in the decomposition says which factor is technical; only recorded
# metadata (processing date, plate) can tell you that.
#
# ## 5. How many samples does a stable network need?
#
# **What this cell does.** For sample sizes 10 to 80, simulates new RNA data
# 10 times, finds 4 TOM modules, and measures agreement with the true gene
# groups by the Rand index (the fraction of gene pairs that are either grouped
# together in both or separated in both; 1 is perfect). **Output:** a figure.

# %%
def rand_index(a, b):
    same_a, same_b = a[:, None] == a[None, :], b[:, None] == b[None, :]
    iu = np.triu_indices(len(a), 1); return np.mean(same_a[iu] == same_b[iu])
ns = [10, 15, 20, 40, 80]
ri = [np.mean([rand_index(tom_modules(make_cohort(n_)[1]["RNA"])[2], lab["RNA"]) for _ in range(10)]) for n_ in ns]
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(ns, ri, "o-", color=COLORS["blue"]); ax.axvline(20, ls="--", color=COLORS["grey"], label="WGCNA guidance: n >= 20")
ax.set_xlabel("samples"); ax.set_ylabel("Rand index with true modules"); ax.set_ylim(0.4, 1.02); ax.legend(fontsize=8)
ax.set_title("Networks from few samples are unstable")
show(fig, "stability")

# %% [markdown]
# **What you see.** With 10-15 samples the modules only partly match the
# truth; agreement improves steadily with more samples. Check module stability
# ([bootstrap](../../../glossary.md#bootstrap), or preservation in an independent cohort) before naming a module
# a biological programme.
#
# # Problems
#
# ## Problem 1: Soft thresholding
#
# **Your task.** With $\beta = 6$ (eq. (30.1)), compute the adjacency for
# correlations 0.9 and 0.5.
#
# **What you should see.** 0.531 and 0.016.

# %%
with exercise():
    for r1 in (0.9, 0.5):
        print(f"|r| = {r1}: a = {r1 ** ___:.3f}")
## SOLUTION (uncomment to check)
# for r1 in (0.9, 0.5):
#     print(f"|r| = {r1}: a = {r1 ** 6:.3f}")

# %% [markdown]
# **Explanation.** A 0.5 correlation becomes almost 0: soft thresholding keeps
# only strong co-expression.
#
# ## Problem 2: Partial correlation from a precision matrix
#
# **Your task.** $\boldsymbol\Theta = \begin{pmatrix}2 & -1\\-1 & 2\end{pmatrix}$.
# Compute $\rho_{12} = -\Theta_{12}/\sqrt{\Theta_{11}\Theta_{22}}$.
#
# **What you should see.** 0.5.

# %%
with exercise():
    Th2 = np.array([[2.0, -1.0], [-1.0, 2.0]])
    print(f"partial correlation = {-Th2[0, 1] / np.sqrt(Th2[0, 0] * ___):.2f}")
## SOLUTION (uncomment to check)
# Th2 = np.array([[2.0, -1.0], [-1.0, 2.0]])
# print(f"partial correlation = {-Th2[0, 1] / np.sqrt(Th2[0, 0] * Th2[1, 1]):.2f}")

# %% [markdown]
# **Explanation.** A negative off-diagonal precision entry means a positive
# partial correlation; a zero entry means no direct edge.
#
# ## Problem 3: Variance explained
#
# **Your task.** An assay has total sum of squares 200; after regressing on a
# factor the [residual](../../../glossary.md#residual) sum of squares is 150. What fraction does the factor
# explain?
#
# **What you should see.** 0.25.

# %%
with exercise():
    ss_tot, ss_res = 200.0, 150.0
    print(f"variance explained = {1 - ___ / ss_tot:.2f}")
## SOLUTION (uncomment to check)
# ss_tot, ss_res = 200.0, 150.0
# print(f"variance explained = {1 - ss_res / ss_tot:.2f}")

# %% [markdown]
# **Explanation.** This is the $R^2$ of Module 11, computed per assay and
# factor.
#
# ## What to take away
#
# 1. Co-expression modules and eigengenes summarise correlated genes, but may
#    capture technique (batch) as easily as biology.
# 2. Marginal correlation networks are full of indirect edges; use partial
#    correlation or the graphical lasso.
# 3. Multi-block factors show which assays share variation; metadata decides
#    what a factor means.
# 4. Networks need enough samples; check stability and preservation.
#
# **Next:** [Applied 41](41_trajectory_and_pseudotime.ipynb).
