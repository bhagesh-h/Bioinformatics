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
# **Curriculum link:** Topic 18, equations (18.1)-(18.14)
# ([Topic 18](../../../docs/topics/topic-18-distances-clustering-and-embeddings.md))
# **Assumes:** `16`, `17`.
# **Reading order:** step 30 of 74, about 135 minutes.
#
# **Next:** [Module 51 Mixtures, the EM algorithm, and information](51_mixtures_and_information.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 17 drew 300 genes as one picture, and we saw groups
# with our eyes. It also showed that 40 random labels can be made to separate, if
# we choose the genes with the labels.
#
# **[Clustering](../../../docs/terms/clustering.md)** lets the computer form the groups. Give it a table and it
# returns a group number for every sample, gene or cell. New cell types and
# disease subtypes are proposed this way. But the computer *always* returns
# groups, also when there are none. So the question of this module is not only
# how clustering works, but when to believe it.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | what "similar" means: four [distances](../../../docs/terms/distance.md), eqs. (18.1)-(18.6) | `scipy.spatial.distance` |
# | why thousands of noisy genes hide the neighbours, eq. (18.7) | |
# | hierarchical clustering, built by hand, eqs. (18.8)-(18.9) | `scipy.cluster.hierarchy` |
# | [k-means](../../../docs/terms/k-means-and-silhouette.md), built by hand, eq. (18.10) | a function with a `while` loop |
# | how many clusters: silhouette and stability, eq. (18.11) | |
# | clustering on a graph, as in single-cell work, eq. (18.13) | |
# | pictures that distort | |
# | testing after clustering, and why the p-values lie | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, matrices, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: t-tests
from scipy.spatial.distance import pdist, squareform             # scipy: distances between all pairs
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram   # scipy: hierarchical clustering
import course                            # course helpers: course.show(), course.show_table()
from biostat import cluster, decompose, plots    # course library

course.setup("18_distances_and_clustering")
rng = np.random.default_rng(18)

# %% [markdown]
# ## 1. What does "similar" mean?
#
# A clustering puts similar things together. So we must first say what similar
# means, and there is more than one answer. Take three genes measured at 10 time
# points. A and B rise and fall together, but B is much more active. A and C are
# equally active, but move in opposite ways. Which gene is most like A?
#
# For two profiles $\mathbf x$ and $\mathbf y$ with $p$ values each (eqs.
# (18.1)-(18.2)):
#
# $$d_{\text{Euclid}} = \sqrt{\sum_k (x_k - y_k)^2}, \qquad d_{\text{corr}} = 1 - r_{\mathbf x\mathbf y}$$
#
# where $r_{\mathbf x\mathbf y}$ is their [correlation](../../../docs/terms/correlation.md). The Euclidean distance is
# the ordinary distance of a ruler. The correlation distance looks only at the
# shape: 0 for the same shape, 1 for unrelated and 2 for opposite shapes.

# %%
hours = np.arange(10)
gene_a = 5 + np.sin(hours / 1.5)
gene_b = gene_a + 6
gene_c = 5 - np.sin(hours / 1.5)

fig, ax = plt.subplots(figsize=(7, 3.6))
for gene, colour, name in [(gene_a, "blue", "A"), (gene_b, "orange", "B: same shape, higher"), (gene_c, "red", "C: same level, opposite shape")]:
    ax.plot(hours, gene, "o-", color=plots.PALETTE[colour], label=name)
ax.set_xlabel("hour")
ax.set_ylabel("log expression")
ax.set_title("Which gene is most like A?")
ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "three_genes")

def correlation_distance(x, y):
    return 1 - np.corrcoef(x, y)[0, 1]

course.show_table(pd.DataFrame({"Euclidean": [np.linalg.norm(gene_a - gene_b), np.linalg.norm(gene_a - gene_c)],
                                "correlation distance": [correlation_distance(gene_a, gene_b), correlation_distance(gene_a, gene_c)]},
                               index=["A to B", "A to C"]), digits=2)

# %% [markdown]
# **What you see.** The two distances disagree completely. By the ruler, C is
# closer to A. By shape, B is identical to A and C is as far away as possible.
# Neither is wrong. For "which genes are switched on together?" use the shape. For
# "which samples have the same levels?" use the ruler.
#
# The two are related. Give every gene mean 0 and SD 1 first (call the results
# $\mathbf z_x$ and $\mathbf z_y$). Then (eq. (18.6))
#
# $$d^2_{\text{Euclid}}(\mathbf z_x, \mathbf z_y) = 2(p-1)(1 - r_{\mathbf x\mathbf y})$$
#
# so on standardised genes both distances give the same ranking.

# %%
def standardise(x):
    return (x - x.mean()) / x.std(ddof=1)

print(f"left side:  {np.sum((standardise(gene_a) - standardise(gene_c)) ** 2):.4f}")
print(f"right side: {2 * (10 - 1) * correlation_distance(gene_a, gene_c):.4f}")

# %% [markdown]
# ### Example 1: Distances between two communities of bacteria
#
# **Goal.** Two gut samples hold four species, with the counts (10, 0, 5, 5) and
# (8, 2, 5, 0). How different are they? Two distances are common for such counts
# (eqs. (18.3)-(18.4)):
#
# $$d_{\text{Jaccard}} = 1 - \frac{\text{species in both}}{\text{species in either}}, \qquad d_{\text{BC}} = \frac{\sum_k|x_k - y_k|}{\sum_k(x_k + y_k)}$$
#
# The first only asks who is there. The second, **Bray-Curtis**, asks how many.

# %%
sample_1 = np.array([10, 0, 5, 5])
sample_2 = np.array([8, 2, 5, 0])
in_both = np.sum((sample_1 > 0) & (sample_2 > 0))
in_either = np.sum((sample_1 > 0) | (sample_2 > 0))
print(f"Jaccard:     1 - {in_both}/{in_either} = {1 - in_both / in_either:.3f}")
print(f"Bray-Curtis: {np.sum(np.abs(sample_1 - sample_2))}/{np.sum(sample_1 + sample_2)} = "
      f"{np.sum(np.abs(sample_1 - sample_2)) / np.sum(sample_1 + sample_2):.3f};  scipy: {pdist([sample_1, sample_2], 'braycurtis')[0]:.3f}")

# %% [markdown]
# **What you see.** 0.5 and 0.257.
#
# **Why.** Two of the four species are in only one of the samples, which Jaccard counts as
# half. Bray-Curtis sees that these species are rare, and calls the samples more
# alike. Module 26 uses it for the microbiome.

# %% [markdown]
# ## 2. In thousands of dimensions everybody is far away
#
# Distances behave strangely when there are many columns. For one point
# $\mathbf x$ compare its nearest and its farthest neighbour (eq. (18.7)):
#
# $$\frac{\text{farthest} - \text{nearest}}{\text{nearest}} \to 0 \quad\text{as the number of columns } p \text{ grows}$$
#
# Beyer et al. (1999) showed this under broad conditions, not only for
# independent columns. They add that it does not happen for every kind of data. It
# happens when most columns are noise. That is a good description of many
# omics tables.
#
# We look at it twice. First with pure noise. Then with 200 cells from two real
# cell types, which differ in 10 genes. We add more and more noise genes and ask how
# often the nearest neighbour of a cell is of the same type.

# %%
def nearest_neighbour_is_same_type(X, cell_type):
    """Share of cells whose nearest neighbour has the same type."""
    D = squareform(pdist(X))
    np.fill_diagonal(D, np.inf)                       # a cell is not its own neighbour
    return np.mean(cell_type[D.argmin(axis=1)] == cell_type)

n_columns = [2, 5, 10, 50, 200, 1000, 3000]
gap = []
for p in n_columns:
    cloud = rng.normal(0, 1, (500, p))
    distances = np.linalg.norm(cloud[1:] - cloud[0], axis=1)
    gap.append((distances.max() - distances.min()) / distances.min())

cell_type = np.repeat([0, 1], 100)
n_noise = [0, 50, 200, 1000, 5000]
correct_all, correct_pca = [], []
for extra in n_noise:
    X = rng.normal(0, 1, (200, 10 + extra))
    X[:, :10] += 2 * cell_type[:, None]
    correct_all.append(nearest_neighbour_is_same_type(X, cell_type))
    correct_pca.append(nearest_neighbour_is_same_type(decompose.pca(X)["scores"][:, :5], cell_type))

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
axes[0].plot(n_columns, gap, "o-", color=plots.PALETTE["blue"])
axes[0].set_xscale("log")
axes[0].set_yscale("log")
axes[0].set_xlabel("number of columns")
axes[0].set_ylabel("(farthest - nearest) / nearest")
axes[0].set_title("Pure noise: all points become equally far")
axes[1].plot(range(5), correct_all, "o-", color=plots.PALETTE["red"], label="distance in all genes")
axes[1].plot(range(5), correct_pca, "o-", color=plots.PALETTE["blue"], label="distance in the first 5 components")
axes[1].axhline(0.5, color="black", linestyle="--", label="guessing")
axes[1].set_xticks(range(5), n_noise)
axes[1].set_xlabel("noise genes added to the 10 useful ones")
axes[1].set_ylabel("nearest neighbour is the same type")
axes[1].set_title("Noise genes hide the neighbours, PCA finds them")
axes[1].legend(fontsize=8)
course.show(fig, "many_dimensions")

# %% [markdown]
# **What you see.** Left: with 2 columns the farthest point is many times farther
# than the nearest, with 3,000 they are almost equally far. Right: with only the
# 10 useful genes almost every neighbour is right. With 5,000 noise genes added,
# about one neighbour in three is wrong, and pure guessing would get one in two
# wrong. The first five components of a [PCA](../../../docs/terms/principal-component-analysis.md) keep the useful differences and drop most of
# the noise, so far more of the neighbours stay right.
#
# This is why single-cell pipelines compute a PCA first and look for neighbours
# there. Ronan et al. (2016) name the high dimension of biological data as the
# first of three common pitfalls of clustering. We will meet the other two:
# trying only one method, and not checking whether the result means anything.

# %% [markdown]
# ## 3. Hierarchical clustering: join the closest, again and again
#
# The simplest method needs no number of clusters. Start with every point as its
# own cluster. Join the two closest clusters. Repeat until one is left. The
# order of joining gives a tree, the **dendrogram**.
#
# One decision is needed: how far apart are two *clusters*? The rule is called
# the **linkage**.
#
# | Linkage | Distance between two clusters |
# |---|---|
# | single | their two closest members |
# | complete | their two farthest members |
# | average | the average over all pairs |
# | Ward | how much the scatter inside clusters grows if we join them, eq. (18.9) |
#
# $$\Delta_{ij} = \frac{n_i n_j}{n_i + n_j}\,\|\bar{\mathbf x}_i - \bar{\mathbf x}_j\|^2$$
#
# For Ward, $n_i$ and $n_j$ are the sizes of the two clusters and
# $\bar{\mathbf x}_i$, $\bar{\mathbf x}_j$ their centres. (All these rules can be
# written as one update formula, eq. (18.8), which is how software computes
# them.) We build single and complete linkage by hand for five patients.

# %%
patients = np.array([[1.0, 1.0], [1.5, 1.2], [4.0, 3.0], [4.2, 3.9], [2.6, 1.9]])
names = ["P1", "P2", "P3", "P4", "P5"]

def join_step_by_step(X, names, rule):
    """Hierarchical clustering by hand. rule: min (single) or max (complete)."""
    D = squareform(pdist(X))
    clusters = [[i] for i in range(len(X))]
    heights = []
    while len(clusters) > 1:
        pairs = [(rule(D[i, j] for i in one for j in other), a, b)
                 for a, one in enumerate(clusters) for b, other in enumerate(clusters) if a < b]
        height, a, b = min(pairs)                     # the closest pair of clusters
        print(f"  join {'+'.join(names[i] for i in clusters[a])} and {'+'.join(names[i] for i in clusters[b])} at distance {height:.2f}")
        heights.append(height)
        joined = clusters[a] + clusters[b]
        clusters = [c for k, c in enumerate(clusters) if k not in (a, b)] + [joined]
    return heights

fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
axes[0].scatter(patients[:, 0], patients[:, 1], color=plots.PALETTE["blue"])
for name, point in zip(names, patients):
    axes[0].annotate(name, point, xytext=(6, 4), textcoords="offset points")
axes[0].set_xlabel("gene 1")
axes[0].set_ylabel("gene 2")
axes[0].set_title("Five patients")
for ax, method, rule in zip(axes[1:], ["single", "complete"], [min, max]):
    print(f"{method} linkage:")
    by_hand = join_step_by_step(patients, names, rule)
    tree = linkage(patients, method=method)
    print("  same heights as scipy:", np.allclose(by_hand, tree[:, 2]))
    dendrogram(tree, labels=names, ax=ax, color_threshold=0, above_threshold_color=plots.PALETTE["blue"])
    ax.set_ylabel("distance at which they join")
    ax.set_title(f"{method} linkage")
course.show(fig, "by_hand_tree")

# %% [markdown]
# **What you see.** Read a dendrogram from the bottom. P1 and P2 join first,
# because they are closest. The height of a bar is the distance at which two
# clusters join. A long vertical line means a cluster that stays alone for a long
# time. Left and right have no meaning: branches can be turned around.
#
# Cutting the tree at some height gives clusters. Eisen et al. (1998) used such
# trees on yeast expression data, next to a coloured heatmap, and found that genes with known
# similar functions ended up together. The figure is still common.
#
# ### The linkage decides what a cluster looks like
#
# We give the same three rules two shapes: two long stripes, and two round clouds
# that touch. We cut each tree into two clusters.

# %%
def share_correct(truth, labels):
    """Share of points in the right one of two clusters, whatever the cluster numbers."""
    agree = np.mean(truth == labels)
    return max(agree, 1 - agree)

stripes = np.column_stack([np.tile(np.linspace(0, 10, 60), 2), np.repeat([0, 1.5], 60)]) + rng.normal(0, 0.15, (120, 2))
clouds = np.column_stack([np.repeat([0, 4], 60) + rng.normal(0, 1, 120), rng.normal(0, 1, 120)])
truth = np.repeat([0, 1], 60)

fig, axes = plt.subplots(2, 3, figsize=(12, 6))
for row, (shape, points) in enumerate([("stripes", stripes), ("clouds", clouds)]):
    for column, method in enumerate(["single", "complete", "ward"]):
        labels = fcluster(linkage(points, method=method), 2, criterion="maxclust") - 1
        ax = axes[row, column]
        ax.scatter(points[:, 0], points[:, 1], s=12, color=np.array([plots.PALETTE["blue"], plots.PALETTE["orange"]])[labels])
        ax.set_title(f"{shape}, {method}: {share_correct(truth, labels):.0%} right")
course.show(fig, "linkage_shapes")

# %% [markdown]
# **What you see.** No rule wins twice. Single linkage follows the long stripes
# perfectly, but on the touching clouds it finds one giant cluster and a stray
# point or two. Ward likes round clusters of similar size: good on the clouds, and wrong
# on the stripes, which it cuts across.
#
# So the method brings its own idea of what a cluster is. This is the second
# pitfall of Ronan et al. (2016): using one method and not asking what another one
# would say.
#
# `fcluster(tree, 2, criterion="maxclust")` cuts the tree into two clusters.

# %% [markdown]
# ## 4. k-means: move the centres
#
# If we know that we want $K$ clusters, there is a faster way. Look for $K$
# centres so that every point is close to its own centre (eq. (18.10)):
#
# $$\min_{C_1,\dots,C_K}\ \sum_{k=1}^K\sum_{i\in C_k}\|\mathbf x_i - \boldsymbol\mu_k\|^2$$
#
# where $C_k$ is cluster $k$ and $\boldsymbol\mu_k$ its centre, the mean of its
# points. **k-means** repeats two steps until nothing changes:
#
# 1. give every point to its nearest centre;
# 2. move every centre to the mean of its points.
#
# Each step can only make the sum smaller. But the end point depends on the
# start, so we start many times and keep the best.

# %%
# Saved in the course library as biostat/cluster.py
def k_means_once(X, centres):
    """k-means from given starting centres. Returns labels, centres and the sum of
    squared distances to the own centre."""
    labels = None
    while True:
        squared = np.sum((X[:, None, :] - centres[None, :, :]) ** 2, axis=2)     # points x centres
        new_labels = squared.argmin(axis=1)
        if labels is not None and np.array_equal(new_labels, labels):
            return labels, centres, squared.min(axis=1).sum()
        labels = new_labels
        centres = np.array([X[labels == k].mean(axis=0) if np.any(labels == k) else centres[k] for k in range(len(centres))])


def k_means(X, K, rng, n_starts=25):
    """k-means from many random starts; returns the best result (eq. (18.10))."""
    runs = [k_means_once(X, X[rng.choice(len(X), K, replace=False)]) for _ in range(n_starts)]
    return min(runs, key=lambda run: run[2])

# %%
corners = np.array([[0, 0], [4, 0], [0, 4], [4, 4]])
four_groups = np.vstack([rng.normal(corner, 0.6, (30, 2)) for corner in corners])
four_colours = np.array([plots.PALETTE[c] for c in ["blue", "orange", "green", "red"]])

centres = np.array([[0.5, 1.5], [2.5, 0.5], [1.5, 3.0], [3.0, 2.5]])      # a start near the middle
fig, axes = plt.subplots(1, 4, figsize=(15, 3.6))
for title, ax in zip(["round 1: points choose a centre", "round 2: the centres have moved", "the end: nothing changes"], axes):
    if title.startswith("the end"):
        centres = cluster.k_means_once(four_groups, centres)[1]
    labels = np.sum((four_groups[:, None] - centres[None]) ** 2, axis=2).argmin(axis=1)
    ax.scatter(four_groups[:, 0], four_groups[:, 1], s=12, color=four_colours[labels])
    ax.scatter(centres[:, 0], centres[:, 1], marker="X", s=130, color=four_colours, edgecolor="black")
    ax.set_title(title)
    centres = np.array([four_groups[labels == k].mean(axis=0) for k in range(4)])

runs = [cluster.k_means_once(four_groups, four_groups[rng.choice(120, 4, replace=False)]) for _ in range(50)]
worst = max(runs, key=lambda run: run[2])
axes[3].scatter(four_groups[:, 0], four_groups[:, 1], s=12, color=four_colours[worst[0]])
axes[3].scatter(worst[1][:, 0], worst[1][:, 1], marker="X", s=130, color=four_colours, edgecolor="black")
axes[3].set_title("the worst of 50 random starts")
course.show(fig, "k_means_steps")
totals = np.array([run[2] for run in runs])
print(f"sum of squares: best start {totals.min():.1f}, worst start {totals.max():.1f}")
print(f"starts that ended at the best result: {np.sum(np.isclose(totals, totals.min()))} of 50")

# %% [markdown]
# **What you see.** The crosses are the centres. In each round the points take
# the colour of the nearest cross, and then the crosses move. At the end each
# cross sits in one group. The last panel shows a start that went wrong: one
# centre has to serve two groups, while another group is split between two. The
# method stopped there, because no small step improves it. The sum of squares
# gives it away, so always use many starts.

# %% [markdown]
# ## 5. How many clusters, and are they real?
#
# k-means does whatever $K$ we ask for. Two checks help to choose.
#
# **The silhouette** asks for each point whether it sits well (eq. (18.11)):
#
# $$s(i) = \frac{b(i) - a(i)}{\max\{a(i), b(i)\}}$$
#
# where $a(i)$ is the mean distance of point $i$ to the others in its own
# cluster, and $b(i)$ the mean distance to the nearest other cluster. Near 1: at
# home. Near 0: on the border. Below 0: probably in the wrong cluster. We average
# over all points.
#
# **Stability** asks whether we would get the same clusters again. Take two random
# subsets with 80% of the points and cluster each. Look at pairs of points that
# are together in one of the results. In what share are they together in both?

# %%
# Saved in the course library as biostat/cluster.py
def silhouette(X, labels):
    """The silhouette of every point (eq. (18.11))."""
    D = np.sqrt(np.maximum(np.sum((X[:, None, :] - X[None, :, :]) ** 2, axis=2), 0))
    labels = np.asarray(labels)
    values = np.zeros(len(X))
    for i in range(len(X)):
        own = labels == labels[i]
        if own.sum() == 1:                            # alone in its cluster: silhouette 0 by convention
            continue
        a = D[i, own].sum() / (own.sum() - 1)         # the distance to itself is 0
        b = min(D[i, labels == k].mean() for k in np.unique(labels) if k != labels[i])
        values[i] = (b - a) / max(a, b)
    return values


def stability(X, K, rng, n_repeats=20, share=0.8):
    """How often pairs that are clustered together stay together in another subset."""
    kept = []
    for _ in range(n_repeats):
        first, second = [np.sort(rng.choice(len(X), int(share * len(X)), replace=False)) for _ in range(2)]
        both = np.intersect1d(first, second)
        together = []
        for subset in (first, second):
            labels = k_means(X[subset], K, rng, n_starts=10)[0][np.isin(subset, both)]
            together.append(labels[:, None] == labels[None, :])
        upper = np.triu_indices(len(both), 1)         # every pair once
        one, two = together[0][upper], together[1][upper]
        kept.append(np.sum(one & two) / np.sum(one | two))
    return float(np.mean(kept))

# %%
no_groups = rng.normal(0, 1, (120, 2))
n_clusters = range(2, 8)
fig, axes = plt.subplots(1, 3, figsize=(14, 4))
for data, colour, name in [(four_groups, "blue", "four real groups"), (no_groups, "red", "no groups")]:
    mean_silhouette = [cluster.silhouette(data, cluster.k_means(data, K, rng)[0]).mean() for K in n_clusters]
    stable = [cluster.stability(data, K, rng) for K in n_clusters]
    axes[1].plot(n_clusters, mean_silhouette, "o-", color=plots.PALETTE[colour], label=name)
    axes[2].plot(n_clusters, stable, "o-", color=plots.PALETTE[colour], label=name)
axes[0].scatter(no_groups[:, 0], no_groups[:, 1], s=12, color=four_colours[cluster.k_means(no_groups, 4, rng)[0]])
axes[0].set_title("No groups at all, and k-means finds four")
for ax, title in zip(axes[1:], ["mean silhouette", "stability"]):
    ax.set_xlabel("number of clusters K")
    ax.set_ylim(0, 1.05)
    ax.set_title(title)
    ax.legend(fontsize=8, loc="lower right")
course.show(fig, "how_many")

# %% [markdown]
# **What you see.** The left panel is the most important one. There is one
# round cloud, and k-means cuts it into four tidy pieces. Nothing in the output says
# that they mean nothing.
#
# The two checks do say it. With four real groups both measures are highest at
# $K = 4$, and the stability is close to 1. Without groups the silhouette is low
# for every $K$, and the stability never comes close to 1.
#
# Neither check is proof. They tell you when to doubt. Kiselev et al. (2019)
# discuss why this is hard for real single cells: there is the computing problem, and
# there is the question of what a cluster means in biology.

# %% [markdown]
# ### Example 2: One silhouette by hand
#
# **Goal.** Five points on a line: 1, 2 and 3 in cluster one, 7 and 8 in cluster
# two. Find the silhouette of the point at 3.

# %%
line = np.array([[1.0], [2.0], [3.0], [7.0], [8.0]])
labels = np.array([0, 0, 0, 1, 1])
a = np.mean([3 - 1, 3 - 2])
b = np.mean([7 - 3, 8 - 3])
print(f"a = {a}, b = {b}, silhouette = {(b - a) / max(a, b):.3f}")
print("all five, by the function:", np.round(cluster.silhouette(line, labels), 3))

# %% [markdown]
# **What you see.** $a = 1.5$, $b = 4.5$, silhouette 0.667.
#
# **Why.** Its own cluster is three times closer than the other one. The point at
# 2, in the middle of its cluster, does better.

# %% [markdown]
# ## 6. Clustering on a graph
#
# Single-cell tools mostly use a third idea. Join every cell to its nearest
# neighbours by a line. The result is a **graph**. Groups of cells are then parts
# of the graph with many lines inside and few lines going out.
#
# How do we measure "many"? Compare with chance. The **modularity** does that
# (eq. (18.13)):
#
# $$Q = \frac{1}{2m}\sum_{i,j}\Big(A_{ij} - \gamma\,\frac{k_i k_j}{2m}\Big)\,\delta(c_i, c_j)$$
#
# | Symbol | Meaning |
# |---|---|
# | $A_{ij}$ | 1 if cells $i$ and $j$ are joined, otherwise 0 |
# | $k_i$ | number of lines at cell $i$ |
# | $m$ | number of all lines |
# | $k_i k_j/2m$ | lines we expect between $i$ and $j$ if lines were drawn at random |
# | $\delta(c_i, c_j)$ | 1 if both cells are in the same cluster, otherwise 0 |
# | $\gamma$ (gamma) | the **resolution**: how strict the comparison is, usually 1 |

# %%
# Saved in the course library as biostat/cluster.py
def neighbour_graph(X, n_neighbours):
    """Joins every row of X to its nearest neighbours. Returns a matrix of 0 and 1."""
    D = np.sum((X[:, None, :] - X[None, :, :]) ** 2, axis=2)
    np.fill_diagonal(D, np.inf)
    nearest = np.argsort(D, axis=1)[:, :n_neighbours]
    A = np.zeros((len(X), len(X)))
    A[np.arange(len(X))[:, None], nearest] = 1
    return np.maximum(A, A.T)                         # a line has no direction


def modularity(A, labels, resolution=1.0):
    """How many more lines lie inside clusters than expected by chance (eq. (18.13))."""
    k = A.sum(axis=1)
    two_m = k.sum()
    labels = np.asarray(labels)
    same = labels[:, None] == labels[None, :]
    return float(np.sum((A - resolution * np.outer(k, k) / two_m) * same) / two_m)

# %% [markdown]
# ### Example 3: Two triangles
#
# **Goal.** Six cells form two triangles, joined by one line. Compute the
# modularity for three ways to group them.

# %%
triangles = np.zeros((6, 6))
for i, j in [(0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (2, 3)]:
    triangles[i, j] = triangles[j, i] = 1
for name, labels in [("the two triangles", [0, 0, 0, 1, 1, 1]), ("all in one cluster", [0] * 6), ("mixed", [0, 1, 0, 1, 0, 1])]:
    print(f"{name:<20} Q = {cluster.modularity(triangles, labels):.3f}")

# %% [markdown]
# **What you see.** The two triangles win with 0.357. One big cluster gives 0.
#
# **Why.** There are 7 lines, and 6 of them, 86%, lie inside the triangles. By
# chance we would expect 50%, because each triangle has half of all line ends.
# The difference is 0.357. With everything in one cluster both shares are 100%.
#
# ### The resolution chooses the number of clusters
#
# Now 160 cells of four types. The types come in two pairs, like two kinds of
# T cell and two kinds of B cell. Is the right answer 2 or 4? We cut a tree into 1
# to 12 clusters and let the modularity choose the best cut, for several
# resolutions.

# %%
type_centres = np.array([[0, 0], [2.4, 0], [9, 0], [11.4, 0]])
cells = np.vstack([rng.normal(centre, 0.6, (40, 2)) for centre in type_centres])
graph = cluster.neighbour_graph(cells, 15)
tree = linkage(cells, method="ward")
cuts = {K: fcluster(tree, K, criterion="maxclust") for K in range(1, 13)}

def best_cut(resolution):
    """The number of clusters with the highest modularity."""
    return max(cuts, key=lambda K: cluster.modularity(graph, cuts[K], resolution))

resolutions = np.round(np.arange(0.1, 3.01, 0.1), 1)
chosen = [best_cut(r) for r in resolutions]
fig, axes = plt.subplots(1, 3, figsize=(15, 3.8), width_ratios=[1.2, 1.2, 1])
for ax, resolution in zip(axes[:2], [0.1, 1.0]):
    K = best_cut(resolution)
    for i, j in zip(*np.nonzero(np.triu(graph))):
        ax.plot(cells[[i, j], 0], cells[[i, j], 1], color=plots.PALETTE["light"], linewidth=0.5, zorder=1)
    ax.scatter(cells[:, 0], cells[:, 1], s=14, c=cuts[K], cmap="tab10", vmin=1, vmax=10, zorder=2)
    ax.set_title(f"resolution {resolution}: {K} clusters")
axes[2].step(resolutions, chosen, where="mid", color=plots.PALETTE["blue"], linewidth=2)
axes[2].set_xlabel("resolution")
axes[2].set_ylabel("clusters chosen")
axes[2].set_title("The setting decides")
course.show(fig, "graph_resolution")

# %% [markdown]
# **What you see.** The grey lines are the graph. With a low resolution the method
# reports two clusters, the pairs. With the usual resolution it reports the four
# types. With a high one it starts to split types that are one group. The data did
# not change. **"We found 14 cell types" is partly a statement about the
# resolution**, so report it, and show what happens around it.
#
# Real tools do not cut a tree. They move single cells between clusters as long as
# the modularity rises. The two best known are Louvain and Leiden. Traag et al.
# (2019) showed that Louvain can return clusters whose cells are not even
# connected to each other, and proposed Leiden, which guarantees that they are.

# %% [markdown]
# ## 7. A picture in two dimensions must distort
#
# Clusters are usually shown in a t-SNE or UMAP plot, an **[embedding](../../../docs/terms/embedding.md)**. These
# methods try to keep neighbours together (eq. (18.14); Module 52 draws them). It is
# tempting to read distances from such a plot: "cluster 3 is close to cluster 5, so
# they are related". Here is why that is unsafe for *any* flat picture.
#
# Ten cell types. Each has one marker gene of its own, which is higher by 6. So every
# type is exactly as far from every other type. Can a flat picture show that?

# %%
ten_types = np.repeat(np.arange(10), 30)
marker_table = rng.normal(0, 1, (300, 10)) + 6 * np.eye(10)[ten_types]
flat = decompose.pca(marker_table)["scores"][:, :2]

def centre_distances(X):
    return pdist(np.array([X[ten_types == t].mean(axis=0) for t in range(10)]))

true_distances = centre_distances(marker_table)
flat_distances = centre_distances(flat)
fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
axes[0].scatter(flat[:, 0], flat[:, 1], s=8, c=ten_types, cmap="tab10")
axes[0].set_xlabel("PC1")
axes[0].set_ylabel("PC2")
axes[0].set_title("Ten types, all equally far apart")
bins = np.linspace(0, 11, 34)
axes[1].hist(true_distances, bins=bins, color=plots.PALETTE["blue"], alpha=0.7, label="in all 10 genes")
axes[1].hist(flat_distances, bins=bins, color=plots.PALETTE["orange"], alpha=0.7, label="in the flat picture")
axes[1].set_xlabel("distance between the centres of two types")
axes[1].set_ylabel("pairs of types")
axes[1].set_title("The picture invents near and far")
axes[1].legend(fontsize=8)
course.show(fig, "flat_picture")
print(f"distances between types, in all genes: {true_distances.min():.1f} to {true_distances.max():.1f};  in the picture: "
      f"{flat_distances.min():.1f} to {flat_distances.max():.1f}")

# %% [markdown]
# **What you see.** In all genes the 45 pairs of types have nearly the same
# distance. In the picture some types lie on top of each other and others are far
# apart. A flat page has room for three points with equal distances, not for
# ten. We used PCA here, because it is simple, but the lack of room is the same for every
# method.
#
# Chari and Pachter (2023) studied this for single-cell data. They conclude that
# going from hundreds or thousands of dimensions down to 2 inevitably causes
# strong distortion, and that such plots can be counter-productive for exploring
# data. So use the plot to *show* clusters. Compute them, and measure distances
# between them, in the components of a PCA.

# %% [markdown]
# ## 8. Testing after clustering
#
# A standard analysis goes like this. Cluster the cells. Then test every gene
# between cluster 1 and cluster 2, and report the "marker genes" with their
# [p-values](../../../docs/terms/p-value.md).
#
# We do this with 300 cells and 50 genes of pure noise: one cell type, no
# markers. p-values should be spread evenly between 0 and 1, with 5% below 0.05
# (Module 06). We also try two repairs that sound sensible:
#
# - **other cells:** cluster one half of the cells. Give each cell of the other half
#   to the nearest centre. Test only in the other half.
# - **other genes:** cluster with 50 genes, and test 50 genes that were not used.

# %%
def test_every_gene(X, labels):
    return stats.ttest_ind(X[labels == 0], X[labels == 1]).pvalue

p_values = {"same cells, same genes": [], "other cells, same genes": [], "same cells, other genes": []}
for _ in range(30):
    noise = rng.normal(0, 1, (300, 100))
    used, unused = noise[:, :50], noise[:, 50:]
    labels = cluster.k_means(used, 2, rng, n_starts=5)[0]
    p_values["same cells, same genes"].append(test_every_gene(used, labels))
    p_values["same cells, other genes"].append(test_every_gene(unused, labels))
    _, centres, _ = cluster.k_means(used[:150], 2, rng, n_starts=5)
    other_half = used[150:]
    nearest = np.sum((other_half[:, None] - centres[None]) ** 2, axis=2).argmin(axis=1)
    p_values["other cells, same genes"].append(test_every_gene(other_half, nearest))

fig, axes = plt.subplots(1, 3, figsize=(14, 3.6), sharey=True)
for ax, (name, values) in zip(axes, p_values.items()):
    values = np.concatenate(values)
    good = name.endswith("other genes")
    ax.hist(values, bins=20, range=(0, 1), density=True, color=plots.PALETTE["blue" if good else "red"])
    ax.axhline(1, color="black", linestyle="--")
    ax.set_xlabel("p-value")
    ax.set_title(f"{name}: {np.mean(values < 0.05):.0%} below 0.05")
axes[0].set_ylabel("density")
course.show(fig, "testing_after_clustering")

# %% [markdown]
# **What you see.**
#
# - **Same cells, same genes:** far more than 5% of the genes look like markers.
#   There is nothing there. The clustering cut the cloud where the genes differ, and
#   the test then "discovered" that they differ.
# - **Other cells, same genes:** still several times too many. This surprises many
#   people. But the new cells were sorted into clusters *by their values in these
#   genes*, so the values differ between the clusters again.
# - **Same cells, other genes:** the p-values are flat, as they should be.
#
# Zhang et al. (2019) describe the first problem: clustering forces a separation, and
# using the same data again gives p-values that are too low. Gao et al. (2024)
# show the second one, that a separate data set does not solve it, and give a test
# that corrects for the clustering.
#
# What to do in practice? Use marker p-values only to *rank* genes. For real claims
# rely on something that did not form the clusters: genes left out of the
# clustering (they must not simply copy the used ones), proteins, a known label,
# or the comparison of donors within one cell type (Module 21).

# %% [markdown]
# ## 9. Before you name a cluster
#
# | Ask | Tool |
# |---|---|
# | Does my distance fit the question? | shape: correlation; level: Euclidean; counts of species: Bray-Curtis |
# | Did I remove the noise first? | a few principal components |
# | Does another method agree? | another linkage, k-means, a graph |
# | Would I get it again? | stability in subsets, a second data set |
# | What if I change $K$ or the resolution? | show a range |
# | What evidence did *not* go into the clustering? | other genes, proteins, known labels |
#
# ## What to take away
#
# 1. Choose the distance for the question. Euclidean is about levels,
#    correlation is about shape.
# 2. Thousands of noisy columns hide the neighbours. Use a few components.
# 3. Hierarchical clustering joins the closest clusters. The linkage decides what
#    shape a cluster can have.
# 4. k-means needs $K$ and many starts.
# 5. Clustering always returns clusters. The silhouette and the stability tell
#    you when to doubt.
# 6. In graph clustering the resolution sets the number of clusters.
# 7. Do not read distances from a flat picture.
# 8. p-values from genes that made the clusters are too small, also in new cells.
#
# ## Sources
#
# - Beyer K, Goldstein J, Ramakrishnan R, Shaft U (1999). When is "nearest neighbor" meaningful? *Database Theory - ICDT'99*, 217-235. [doi](https://doi.org/10.1007/3-540-49257-7_15)
# - Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Computational Biology* 19(8):e1011288. [doi](https://doi.org/10.1371/journal.pcbi.1011288)
# - Eisen MB, Spellman PT, Brown PO, Botstein D (1998). Cluster analysis and display of genome-wide expression patterns. *PNAS* 95(25):14863-14868. [doi](https://doi.org/10.1073/pnas.95.25.14863)
# - Gao LL, Bien J, Witten D (2024). Selective inference for hierarchical clustering. *Journal of the American Statistical Association* 119(545):332-342. [doi](https://doi.org/10.1080/01621459.2022.2116331)
# - Kiselev VY, Andrews TS, Hemberg M (2019). Challenges in unsupervised clustering of single-cell RNA-seq data. *Nature Reviews Genetics* 20:273-282. [doi](https://doi.org/10.1038/s41576-018-0088-9)
# - Ronan T, Qi Z, Naegle KM (2016). Avoiding common pitfalls when clustering biological data. *Science Signaling* 9(432):re6. [doi](https://doi.org/10.1126/scisignal.aad1932)
# - Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9:5233. [doi](https://doi.org/10.1038/s41598-019-41695-z)
# - Zhang JM, Kamath GM, Tse DN (2019). Valid post-clustering differential analysis for single-cell RNA-seq. *Cell Systems* 9(4):383-392. [doi](https://doi.org/10.1016/j.cels.2019.07.012)
#
# **Next:** [Module 51 Mixtures, the EM algorithm, and information](51_mixtures_and_information.ipynb).
