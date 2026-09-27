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
# # Module 18: Distances, clustering, and embeddings
#
# **Curriculum link:** `stats.md` -> Topic 18, equations (18.1)-(18.14)
# ([Topic 18](../../../stats.md#topic-18-distances-clustering-and-embeddings))
# **Assumes:** `16`, `17`.
#
# **Next:** [Module 19 Batch effects](19_batch_effects.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [distances](../../../glossary.md#distance): Euclidean, [correlation](../../../glossary.md#correlation), Bray-Curtis, eqs. (18.1)-(18.6) | `scipy.spatial.distance.pdist` |
# | the curse of dimensionality, eq. (18.7) | |
# | hierarchical [clustering](../../../glossary.md#clustering) and linkage, eqs. (18.8)-(18.9) | `scipy.cluster.hierarchy` |
# | [k-means](../../../glossary.md#k-means-and-silhouette) and the silhouette, eqs. (18.10)-(18.11) | `KMeans` |
# | double dipping: testing the features that made the clusters | |
#
# **Where this fits.** [PCA](../../../glossary.md#principal-component-analysis) (17) shows structure; distances and clustering turn
# it into groups. This module also shows the traps: scaling, choosing the
# number of clusters, and testing on clusters found from the same data (double
# dipping). Module 19 handles structure that is technical rather than
# biological.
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
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

OUT = setup("18_distances_and_clustering")
rng = np.random.default_rng(18)

# %% [markdown]
# ## 1. Different distances answer different questions
#
# (eqs. (18.1)-(18.2), (18.4), (18.6)):
#
# $$d_{\text{Euclid}} = \sqrt{\sum_k (x_k-y_k)^2}, \qquad d_{\text{corr}} = 1 - r_{\mathbf{x}\mathbf{y}}, \qquad d_{\text{BC}} = \frac{\sum_k |x_k - y_k|}{\sum_k (x_k + y_k)}, \qquad d^2_{\text{Euclid}}(\mathbf{z}_x,\mathbf{z}_y) = 2(p-1)(1 - r_{xy})$$
#
# where $\mathbf x, \mathbf y$ are two profiles over $p$ features, $r$ their
# correlation, BC the Bray-Curtis dissimilarity and $\mathbf z$ the profiles
# standardised to mean 0, SD 1.
#
# **What this cell does.** Three gene profiles over 10 time points: A, B (same
# shape as A, 10 times higher) and C (same level as A, opposite shape). Computes
# Euclidean and correlation distances, and checks identity (18.6). **Output:**
# a table and a figure.

# %%
t_ = np.arange(10)
A = 5 + np.sin(t_ / 1.5); B = 10 * A; C = 5 - np.sin(t_ / 1.5)
prof = np.vstack([A, B, C])
show_table(pd.DataFrame({"pair": ["A-B", "A-C"],
                         "Euclidean": [np.linalg.norm(A - B), np.linalg.norm(A - C)],
                         "correlation distance": [1 - np.corrcoef(A, B)[0, 1], 1 - np.corrcoef(A, C)[0, 1]]}), digits=3)
za = (A - A.mean()) / A.std(ddof=1); zc = (C - C.mean()) / C.std(ddof=1)
print(f"identity (18.6): {np.sum((za - zc) ** 2):.4f} = {2 * 9 * (1 - np.corrcoef(A, C)[0, 1]):.4f}")
fig, ax = plt.subplots(figsize=(7, 3.3))
for v, lab, c in [(A, "A", "blue"), (B / 10, "B / 10 (same shape as A)", "orange"), (C, "C (opposite shape)", "red")]:
    ax.plot(t_, v, "o-", color=COLORS[c], label=lab)
ax.set_xlabel("time point"); ax.set_ylabel("expression"); ax.legend(fontsize=8)
ax.set_title("Euclidean: A is nearer C; correlation: A is nearer B")
show(fig, "distances")

# %% [markdown]
# **What you see.** Euclidean distance cares about level, so A is closer to C;
# correlation distance cares about shape, so A is closer to B. For co-expression
# (same pattern) use correlation; for samples whose overall level matters,
# Euclidean on log scale. On z-scored profiles the two are equivalent.
#
# ## 2. The curse of dimensionality
#
# (eq. (18.7)):
#
# $$\frac{\max_j d(\mathbf{x},\mathbf{x}_j) - \min_j d(\mathbf{x},\mathbf{x}_j)}{\min_j d(\mathbf{x},\mathbf{x}_j)} \to 0 \quad \text{as } p \to \infty$$
#
# where $\mathbf x$ is a query point and $\mathbf x_j$ the others: nearest and
# farthest become almost equally far.
#
# **What this cell does.** Computes this ratio for 500 random points in 2 to
# 3,000 dimensions. **Output:** a figure.

# %%
dims = [2, 5, 10, 50, 200, 1000, 3000]; ratio = []
for p_ in dims:
    Xr = rng.normal(0, 1, (500, p_)); dd = np.linalg.norm(Xr[1:] - Xr[0], axis=1); ratio.append((dd.max() - dd.min()) / dd.min())
fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.plot(dims, ratio, "o-", color=COLORS["blue"]); ax.set_xscale("log")
ax.set_xlabel("number of features p"); ax.set_ylabel("(farthest - nearest) / nearest")
ax.set_title("Why neighbours are computed in the top PCs, not in 20,000 genes")
show(fig, "curse")

# %% [markdown]
# **What you see.** In 2 dimensions the farthest point is many times farther than
# the nearest; in thousands the ratio approaches 0.
#
# ## 3. Hierarchical clustering and linkage
#
# Merges are governed by a linkage rule (eqs. (18.8)-(18.9)); Ward's rule merges
# the pair that increases the within-cluster sum of squares least:
#
# $$d_{(ij),k} = \alpha_i d_{ik} + \alpha_j d_{jk} + \beta d_{ij} + \gamma|d_{ik}-d_{jk}|, \qquad \Delta_{ij} = \frac{n_i n_j}{n_i + n_j}\|\bar{\mathbf{x}}_i - \bar{\mathbf{x}}_j\|^2$$
#
# where $d_{ik}$ is the distance between clusters $i$ and $k$, and the constants
# $\alpha, \beta, \gamma$ define single, complete or average linkage.
#
# **What this cell does.** Three groups of samples, one elongated; clusters with
# single, complete and Ward linkage and draws the dendrograms. **Output:** a
# figure.

# %%
pts = np.vstack([rng.normal([0, 0], 0.4, (20, 2)), rng.normal([4, 0], 0.4, (20, 2)),
                 np.column_stack([np.linspace(0, 4, 20), np.full(20, 3)]) + rng.normal(0, 0.15, (20, 2))])
truth = np.repeat([0, 1, 2], 20)
fig, ax = plt.subplots(1, 3, figsize=(13, 3.4))
for a, meth in zip(ax, ["single", "complete", "ward"]):
    Lk = linkage(pts, method=meth)
    dendrogram(Lk, ax=a, no_labels=True, color_threshold=0)
    lab = fcluster(Lk, 3, "maxclust")
    agree = pd.crosstab(truth, lab).max(axis=1).sum() / len(truth)
    a.set_title(f"{meth} linkage: {agree:.0%} grouped as truth")
show(fig, "linkage")

# %% [markdown]
# **What you see.** The linkages build different trees from the same distances;
# single linkage tends to chain, Ward prefers compact groups. The choice of
# linkage is part of the analysis and must be reported.
#
# ## 4. k-means and choosing K with the silhouette
#
# (eqs. (18.10)-(18.11)):
#
# $$\min_{C_1,\dots,C_K}\sum_{k=1}^{K}\sum_{i\in C_k}\|\mathbf{x}_i - \boldsymbol\mu_k\|^2, \qquad s(i) = \frac{b(i)-a(i)}{\max\{a(i),b(i)\}}$$
#
# where $C_k$ are the clusters with centroids $\boldsymbol\mu_k$, $a(i)$ the mean
# distance of point $i$ to its own cluster and $b(i)$ to the nearest other
# cluster; $s$ near 1 means well separated.
#
# **What this cell does.** Runs k-means for $K = 2..7$ on 4 simulated groups and
# on pure noise, and plots the average silhouette. **Output:** a figure.

# %%
four = np.vstack([rng.normal(c, 0.6, (30, 2)) for c in [(0, 0), (4, 0), (0, 4), (4, 4)]])
noise = rng.normal(0, 1, (120, 2))
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
for dat, c, lab in [(four, "blue", "4 real groups"), (noise, "red", "no groups")]:
    sil = [silhouette_score(dat, KMeans(K, n_init=25, random_state=1).fit_predict(dat)) for K in range(2, 8)]
    ax[1].plot(range(2, 8), sil, "o-", color=COLORS[c], label=lab)
km = KMeans(4, n_init=25, random_state=1).fit(four)
ax[0].scatter(four[:, 0], four[:, 1], c=km.labels_, cmap="tab10", s=12); ax[0].scatter(*km.cluster_centers_.T, c="black", marker="x", s=80)
ax[0].set_title("k-means, K = 4 (x = centroids)")
ax[1].set_xlabel("K"); ax[1].set_ylabel("mean silhouette"); ax[1].legend(); ax[1].set_title("The silhouette peaks at the true K")
show(fig, "kmeans_silhouette")

# %% [markdown]
# **What you see.** With real groups the silhouette peaks at $K = 4$ at a high
# value; on pure noise it stays low for every $K$, yet k-means still returns the
# requested number of clusters. Clustering always finds clusters.
#
# ## 5. Double dipping
#
# **What this cell does.** Clusters pure-noise cells into 2 groups on 50 genes,
# then [t-tests](../../../glossary.md#t-test) every gene between the two clusters. **Output:** a [p-value](../../../glossary.md#p-value)
# [histogram](../../../glossary.md#histogram).

# %%
cells = rng.normal(0, 1, (300, 50))
cl = KMeans(2, n_init=10, random_state=0).fit_predict(cells)
pv = st.ttest_ind(cells[cl == 0], cells[cl == 1]).pvalue
fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.hist(pv, bins=20, range=(0, 1), color=COLORS["red"]); ax.axhline(2.5, color="black", ls="--")
ax.set_xlabel("p-value (cluster 1 vs 2)"); ax.set_title(f"Pure noise: {np.mean(pv < 0.05):.0%} of genes 'differ' between clusters")
show(fig, "double_dipping")

# %% [markdown]
# **What you see.** Far more than 5% of genes "differ", from pure noise, because
# the clusters were defined by those same genes. Marker-gene p-values between
# clusters found on the same data are not valid.
#
# # Problems
#
# ## Problem 1: Correlation distance by hand
#
# **Your task.** Compute the correlation distance between B and C and explain the
# value.
#
# **What you should see.** About 2: perfectly opposite shapes ($r = -1$).

# %%
with exercise():
    print(f"d_corr(B, C) = {1 - np.corrcoef(B, ___)[0, 1]:.3f}")
## SOLUTION (uncomment to check)
# print(f"d_corr(B, C) = {1 - np.corrcoef(B, C)[0, 1]:.3f}")

# %% [markdown]
# **Explanation.** Correlation distance runs from 0 (same shape) to 2 (mirror
# image), whatever the levels.
#
# ## Problem 2: Bray-Curtis for abundances
#
# **Your task.** For two samples of 4 taxa, (10, 0, 5, 5) and (8, 2, 5, 0),
# compute Bray-Curtis (eq. (18.4)).
#
# **What you should see.** 9 / 35 = 0.257.

# %%
with exercise():
    s1 = np.array([10, 0, 5, 5]); s2 = np.array([8, 2, 5, 0])
    bc = np.sum(np.abs(s1 - s2)) / np.sum(s1 + ___)
    print(f"Bray-Curtis = {bc:.3f};  scipy: {pdist(np.vstack([s1, s2]), 'braycurtis')[0]:.3f}")
## SOLUTION (uncomment to check)
# s1 = np.array([10, 0, 5, 5]); s2 = np.array([8, 2, 5, 0])
# bc = np.sum(np.abs(s1 - s2)) / np.sum(s1 + s2)
# print(f"Bray-Curtis = {bc:.3f};  scipy: {pdist(np.vstack([s1, s2]), 'braycurtis')[0]:.3f}")

# %% [markdown]
# **Explanation.** Bray-Curtis compares abundances relative to their total; it is
# the standard beta-diversity distance (Topic 26).
#
# ## What to take away
#
# 1. Choose the distance for the question: shape (correlation) or level
#    (Euclidean).
# 2. In high dimensions distances concentrate; work in a few PCs.
# 3. Linkage and $K$ are choices; report them and check stability.
# 4. Clustering always returns clusters; the silhouette helps judge them.
# 5. Never test features that defined the clusters on the same data.
#
# **Next:** [Module 19](19_batch_effects.ipynb).
