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
# # Module 52: Trees, forests, embeddings and NMF
#
# **Curriculum link:** Topic 52, equations (52.1)-(52.5)
# ([Topic 52](../../../docs/topics/topic-52-trees-forests-embeddings-and-nmf.md))
# **Assumes:** `17`, `18`, `31`.
# **Reading order:** step 36 of 74, about 75 minutes.
#
# **Next:** [Module 32 Causal inference](32_causal_inference.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 31 built prediction models from [penalised regression](../../../docs/terms/lasso-and-ridge-regression.md) and taught
# the rules for judging them honestly ([cross-validation](../../../docs/terms/cross-validation.md), no [leakage](../../../docs/terms/data-leakage.md)). Two
# families of tools are used just as often in biology and were missing:
#
# - **trees and their ensembles** ([random forests](../../../docs/terms/random-forest.md), gradient boosting), which
#   find [interactions](../../../docs/terms/interaction.md) and thresholds without being told;
# - **[embeddings](../../../docs/terms/embedding.md)** (t-SNE, UMAP), the pictures in every single-cell paper,
#   and **[non-negative matrix factorisation](../../../docs/terms/non-negative-matrix-factorisation.md)** (NMF), which splits data into
#   additive parts such as mutational signatures.
#
# The same validation rules of Module 31 apply to all of them. The new
# lesson for embeddings is what *not* to read from the picture.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a decision tree and its split rule (Gini impurity), eq. (52.1) | `sklearn.tree.DecisionTreeClassifier` |
# | random forests: why averaging trees helps, eq. (52.2) | a forest by hand from [bootstrap](../../../docs/terms/bootstrap.md) trees; `RandomForestClassifier` |
# | gradient boosting: small trees fitted to [residuals](../../../docs/terms/residual.md), eq. (52.3) | |
# | t-SNE and UMAP: parameter sensitivity, and what distances mean | `sklearn.manifold.TSNE`, `umap.UMAP` |
# | NMF by multiplicative updates, eq. (52.4), compared with [PCA](../../../docs/terms/principal-component-analysis.md) | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib
import warnings

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from sklearn.tree import DecisionTreeClassifier, DecisionTreeRegressor   # scikit-learn: single trees
from sklearn.ensemble import RandomForestClassifier                       # scikit-learn: reference forest
from sklearn.manifold import TSNE                                         # scikit-learn: t-SNE
from sklearn.model_selection import cross_val_score                       # scikit-learn: cross-validation
warnings.filterwarnings("ignore", message="IProgress not found")   # a progress-bar notice, not about our data
import umap                              # umap-learn: UMAP embeddings
import course                            # course helpers: course.show(), course.check()
from biostat import plots                # course library

course.setup("52_trees_embeddings_and_nmf")
rng = np.random.default_rng(52)

# %% [markdown]
# ## 1. A decision tree
#
# A tree asks a series of yes/no questions: "is gene A above 0.3? then is
# gene B below -0.1?", and each final box (a **leaf**) predicts the majority
# class of the training samples that land in it. At each step it picks the
# question that makes the two resulting groups as pure as possible, measured
# by the **Gini impurity** (eq. (52.1)):
#
# $$G = 1 - \sum_{c} p_c^2$$
#
# where $p_c$ is the share of class $c$ in a group. A pure group has
# $G = 0$; a 50/50 group of two classes has $G = 0.5$. The best split is the
# one with the lowest size-weighted impurity of its two halves.
#
# Our data: 400 patients, 10 genes, and a disease status that depends on an
# **interaction**: disease is likely when genes A and B are both high or
# both low. [Logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) with straight-line terms cannot see this;
# a tree can.

# %%
def gini(labels):
    """Gini impurity of a set of class labels (eq. (52.1))."""
    _, counts = np.unique(labels, return_counts=True)
    shares = counts / counts.sum()
    return 1 - np.sum(shares ** 2)

n, n_genes = 400, 10
X = rng.normal(0, 1, (n, n_genes))
risk = 1 / (1 + np.exp(-6 * X[:, 0] * X[:, 1]))            # high when A and B have the same sign
y = (rng.random(n) < risk).astype(int)
print(f"Gini impurity of all patients: {gini(y):.3f};  of patients with A > 0 and B > 0: "
      f"{gini(y[(X[:, 0] > 0) & (X[:, 1] > 0)]):.3f}")

depth_rows = []
for depth in (1, 2, 4, 8, None):
    tree = DecisionTreeClassifier(max_depth=depth, random_state=0)
    cv_accuracy = cross_val_score(tree, X, y, cv=5).mean()
    train_accuracy = tree.fit(X, y).score(X, y)
    depth_rows.append({"maximum depth": "no limit" if depth is None else depth,
                       "training accuracy": train_accuracy, "5-fold CV accuracy": cv_accuracy})
course.show_table(pd.DataFrame(depth_rows), digits=3)

# %% [markdown]
# `DecisionTreeClassifier(max_depth=d)` limits how many questions in a row
# the tree may ask; `cross_val_score(model, X, y, cv=5)` gives the accuracy
# on each held-out fold (Module 31). **What you see.** A group with both
# genes high is much purer than the whole cohort. A deeper tree fits the
# training data better and better (an unlimited tree is perfect on it), but
# its cross-validated accuracy is far lower and gains much less, or even
# falls: much of what a deep tree learns is noise.

# %% [markdown]
# ## 2. Random forests: average many different trees
#
# A single deep tree is very variable: a slightly different sample gives a
# different tree. A **random forest** grows many deep trees, each on a
# bootstrap sample of the patients and allowed to consider only a random
# subset of genes at each split, and averages their votes. Averaging cuts the
# [variance](../../../docs/terms/variance.md), as long as the trees are not too alike (eq. (52.2)):
#
# $$\operatorname{Var}\Big(\frac{1}{B}\sum_{b=1}^{B} T_b\Big) = \rho\,\sigma^2 + \frac{1 - \rho}{B}\,\sigma^2$$
#
# where $B$ is the number of trees, $\sigma^2$ the variance of one tree's
# prediction and $\rho$ the [correlation](../../../docs/terms/correlation.md) between two trees. More trees shrink
# the second term; the random gene subsets lower $\rho$, which shrinks the
# first. We build a small forest by hand, then compare with scikit-learn's.

# %%
def forest_by_hand(X_train, y_train, X_test, n_trees, n_features, rng):
    """Bagged deep trees with random feature subsets at each split; returns the
    share of trees voting for class 1 for each test row."""
    votes = np.zeros(len(X_test))
    for b in range(n_trees):
        rows = rng.integers(0, len(y_train), len(y_train))            # bootstrap sample
        tree = DecisionTreeClassifier(max_features=n_features, random_state=b).fit(X_train[rows], y_train[rows])
        votes += tree.predict(X_test)
    return votes / n_trees

folds = np.array_split(rng.permutation(n), 5)
accuracy = {"one deep tree": [], "forest by hand (200 trees)": [], "scikit-learn forest": []}
for held_out in folds:
    train = np.setdiff1d(np.arange(n), held_out)
    accuracy["one deep tree"].append(DecisionTreeClassifier(random_state=0).fit(X[train], y[train]).score(X[held_out], y[held_out]))
    votes = forest_by_hand(X[train], y[train], X[held_out], 200, 3, rng)
    accuracy["forest by hand (200 trees)"].append(np.mean((votes > 0.5) == y[held_out]))
    reference = RandomForestClassifier(200, max_features=3, random_state=0).fit(X[train], y[train])
    accuracy["scikit-learn forest"].append(reference.score(X[held_out], y[held_out]))
course.show_table(pd.DataFrame({"model": list(accuracy), "5-fold CV accuracy": [np.mean(v) for v in accuracy.values()]}), digits=3)
importance = RandomForestClassifier(200, max_features=3, random_state=0).fit(X, y).feature_importances_
print("forest importance of each gene:", np.round(importance, 3))

# %% [markdown]
# **What you see.** The forest beats the single deep tree on held-out
# patients, and our hand-built forest performs like scikit-learn's. Its
# importance scores rank genes A and B (the first two) highest, though neither
# has any effect on its own: the forest found the interaction. Importance
# scores rank genes by how much they help this model; they do not say why,
# they can be shared or split between correlated genes (Topic 46), and the
# usual scores are unreliable when predictors differ in scale or in number of
# categories (Strobl et al. 2007).

# %% [markdown]
# ### Example 1: Choosing a split by hand
#
# **Goal.** For the 400 patients, compare the size-weighted Gini impurity
# after splitting on "gene A > 0" with that after splitting on "gene C > 0"
# (gene C has no effect).

# %%
for name, column in [("gene A > 0", 0), ("gene C > 0", 2)]:
    left_side = X[:, column] > 0
    weighted = (left_side.mean() * gini(y[left_side]) + (1 - left_side.mean()) * gini(y[~left_side]))
    print(f"{name}: weighted impurity {weighted:.4f} (before the split {gini(y):.4f})")

# %% [markdown]
# **What you see.** Neither split lowers the impurity much.
#
# **Why.** Gene A matters only together with gene B, so one split on A
# alone barely separates the classes; the tree has to find A and B one after
# the other. Greedy splitting can miss pure interactions, which is one
# reason forests (many trees, random gene subsets) do better than one tree.

# %% [markdown]
# ## 3. Gradient boosting: many small corrections
#
# Boosting builds trees one after another. Each new small tree is fitted to
# what the current model still gets wrong (the residuals), and only a small
# step of it is added (Friedman 2001; eq. (52.3)):
#
# $$F_m(x) = F_{m-1}(x) + \nu\, h_m(x), \qquad h_m \text{ fitted to the residuals } y_i - F_{m-1}(x_i)$$
#
# where $F_m$ is the model after $m$ trees, $h_m$ the new tree and $\nu$ the
# learning rate (a small number such as 0.1). We boost **stumps** (trees
# with one split) on a regression problem with a curved truth, and watch
# the error on new data.

# %%
def boost_stumps(x_train, y_train, x_test, n_rounds, learning_rate):
    """Gradient boosting with one-split trees for squared error (eq. (52.3)).
    Returns the test predictions after each round."""
    prediction_train = np.full(len(y_train), y_train.mean())
    prediction_test = np.full(len(x_test), y_train.mean())
    path = []
    for _ in range(n_rounds):
        stump = DecisionTreeRegressor(max_depth=1).fit(x_train[:, None], y_train - prediction_train)
        prediction_train += learning_rate * stump.predict(x_train[:, None])
        prediction_test += learning_rate * stump.predict(x_test[:, None])
        path.append(prediction_test.copy())
    return np.array(path)

x_train = rng.uniform(0, 10, 200)
y_train = np.sin(x_train) + 0.1 * x_train + rng.normal(0, 0.3, 200)
x_test = np.linspace(0, 10, 300)
y_test = np.sin(x_test) + 0.1 * x_test
path = boost_stumps(x_train, y_train, x_test, 300, 0.1)
test_error = np.mean((path - y_test) ** 2, axis=1)

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.6))
left.scatter(x_train, y_train, s=8, color=plots.PALETTE["light"])
for rounds, colour in [(5, "orange"), (50, "blue"), (300, "red")]:
    left.plot(x_test, path[rounds - 1], color=plots.PALETTE[colour], label=f"{rounds} stumps")
left.set_xlabel("x")
left.set_ylabel("y")
left.set_title("Boosting builds a curve from many small steps")
left.legend(fontsize=8)
right.plot(np.arange(1, 301), test_error, color=plots.PALETTE["blue"])
right.set_xlabel("number of stumps")
right.set_ylabel("mean squared error on new x")
right.set_title("Error on new data falls, then levels off")
course.show(fig, "boosting")

# %% [markdown]
# **What you see.** After 5 stumps the fit is a crude staircase; after 50 it
# follows the curve; after 300 it is close to the truth. Error on new data
# falls fast, then levels off. With many more rounds, or a large learning
# rate, boosting starts to fit noise, so the number of rounds is chosen by
# cross-validation, like the penalty of Module 31.

# %% [markdown]
# ## 4. t-SNE and UMAP: useful pictures, not maps
#
# t-SNE and UMAP place each cell on a 2-D page so that cells that are
# neighbours in the full data stay neighbours. They are good at showing
# clusters. They are bad at everything else: the size of a cluster on the
# page, the gap between clusters, and the axes carry no reliable meaning, and
# the picture changes with the settings (t-SNE's **perplexity**, UMAP's
# **number of neighbours**).
#
# Test data with known structure, 50 genes: a tight cluster of 300 cells, a
# loose cluster of 300 cells (four times the spread), and a small cluster
# of 60 cells placed far away from the other two.

# %%
centres = np.zeros((3, 50))
centres[1, :5] = 6
centres[2, :5] = -30
cells = np.vstack([centres[0] + rng.normal(0, 0.5, (300, 50)),
                   centres[1] + rng.normal(0, 2.0, (300, 50)),
                   centres[2] + rng.normal(0, 0.5, (60, 50))])
group = np.repeat([0, 1, 2], [300, 300, 60])
colours = np.array([plots.PALETTE["blue"], plots.PALETTE["orange"], plots.PALETTE["red"]])

fig, axes = plt.subplots(2, 3, figsize=(12, 7))
for ax, perplexity in zip(axes[0], (5, 30, 100)):
    embedding = TSNE(perplexity=perplexity, random_state=0, init="pca").fit_transform(cells)
    ax.scatter(*embedding.T, s=3, color=colours[group])
    ax.set_title(f"t-SNE, perplexity {perplexity}")
for ax, neighbours in zip(axes[1], (5, 15, 100)):
    embedding = umap.UMAP(n_neighbors=neighbours, random_state=0, n_jobs=1,
                          compatibility_layout=True).fit_transform(cells)   # the 0.5.x layout
    ax.scatter(*embedding.T, s=3, color=colours[group])
    ax.set_title(f"UMAP, {neighbours} neighbours")
for ax in axes.ravel():
    ax.set_xticks([])
    ax.set_yticks([])
fig.suptitle("Blue: tight cluster; orange: 4 times the spread; red: small and far away")
course.show(fig, "embeddings")

# %% [markdown]
# `TSNE(...).fit_transform(cells)` and `umap.UMAP(...).fit_transform(cells)`
# return one 2-D point per cell; `*embedding.T` passes the two columns as x
# and y. **What you see.** All six panels separate the three groups, but none
# shows that orange is four times as spread out as blue: the methods tend to
# even out cluster sizes. The far-away red cluster does not look far away in
# proportion. And the pictures change with the setting. Use these plots to
# look, colour by known labels, and check clusters; measure distances, sizes
# and differences on the original data (Topic 18). Published work agrees:
# t-SNE shows local structure well but not the global arrangement (Kobak and
# Berens 2019), and squeezing hundreds of dimensions into two always distorts
# distances (Chari and Pachter 2023).

# %% [markdown]
# ## 5. NMF: splitting data into additive parts
#
# Some data are sums of non-negative parts: a tumour's mutation counts are a
# mix of **mutational signatures** (some linked to age or to known mutagens;
# Alexandrov et al. 2013), and a bulk sample is a mix of cell types.
# **Non-negative matrix factorisation** writes a non-negative data matrix as a
# product of two non-negative matrices,
# $\mathbf V \approx \mathbf W\mathbf H$: here $\mathbf V$ is samples x
# mutation types, each row of $\mathbf H$ a signature, and $\mathbf W$ how
# much of each signature each sample has. Lee and Seung's (1999)
# **multiplicative updates** keep everything non-negative (eq. (52.4)):
#
# $$\mathbf H \leftarrow \mathbf H \odot \frac{\mathbf W^\top\mathbf V}{\mathbf W^\top\mathbf W\mathbf H}, \qquad \mathbf W \leftarrow \mathbf W \odot \frac{\mathbf V\mathbf H^\top}{\mathbf W\mathbf H\mathbf H^\top}$$
#
# where $\odot$ and the fraction bar act entry by entry. Each update lowers
# the squared error $\|\mathbf V - \mathbf W\mathbf H\|^2$ (eq. (52.5)).
# PCA (Topic 17) also factorises the data, but its components can
# be negative, so they mix additions and cancellations and rarely look like
# physical parts.

# %%
# Saved in the course library as biostat/decompose.py
def nmf(V, rank, rng, n_steps=2000):
    """Non-negative matrix factorisation V ~ W H by multiplicative updates (eq. (52.4))."""
    W = rng.uniform(0.1, 1, (V.shape[0], rank))
    H = rng.uniform(0.1, 1, (rank, V.shape[1]))
    for _ in range(n_steps):
        H *= (W.T @ V) / (W.T @ W @ H + 1e-12)
        W *= (V @ H.T) / (W @ H @ H.T + 1e-12)
    scale = H.sum(axis=1, keepdims=True)              # make each signature add up to 1
    return W * scale.T, H / scale

# %%
n_types = 24
true_signatures = np.zeros((2, n_types))
true_signatures[0, :14] = rng.dirichlet(np.ones(14))        # signature 1: mutation types 0-13
true_signatures[1, 8:] = rng.dirichlet(np.ones(16))         # signature 2: types 8-23 (they overlap)
exposure = rng.gamma(2, 50, (60, 2))                          # 60 tumours
counts = rng.poisson(exposure @ true_signatures)
W, H = nmf(counts.astype(float), 2, rng)
order = np.argsort(np.argmax(H, axis=1))
H = H[order]
centred = counts - counts.mean(axis=0)
pca_components = np.linalg.svd(centred, full_matrices=False)[2][:2]

fig, axes = plt.subplots(2, 2, figsize=(12, 5.5), sharex=True)
for k in range(2):
    axes[k, 0].bar(np.arange(n_types), true_signatures[k], color=plots.PALETTE["light"], label="true signature")
    axes[k, 0].plot(np.arange(n_types), H[k], "o", color=plots.PALETTE["blue"], markersize=4, label="NMF")
    axes[k, 0].set_ylabel(f"signature {k + 1}")
    axes[k, 1].bar(np.arange(n_types), pca_components[k], color=plots.PALETTE["orange"])
    axes[k, 1].axhline(0, color="black", linewidth=0.8)
    axes[k, 1].set_ylabel(f"PC{k + 1} loading")
axes[0, 0].legend(fontsize=8)
axes[0, 0].set_title("NMF recovers the two signatures")
axes[0, 1].set_title("PCA components mix signs")
axes[1, 0].set_xlabel("mutation type")
axes[1, 1].set_xlabel("mutation type")
course.show(fig, "nmf")

# %% [markdown]
# `H *= ...` updates the matrix in place, entry by entry. **What you see.**
# The NMF signatures (dots) sit on the true ones (bars): each is a set of
# non-negative weights over mutation types, readable as a process. The PCA
# components have positive and negative loadings, contrasting groups of
# mutation types rather than describing a source. NMF needs the number of
# parts chosen up front (try several and check stability) and finds the
# parts only up to their order.

# %% [markdown]
# ## What to take away
#
# 1. A tree splits to lower impurity; deep trees memorise noise, so limit
#    their depth by cross-validation.
# 2. Random forests average many decorrelated deep trees; boosting adds many
#    small trees fitted to residuals. Both need the validation discipline of
#    Module 31.
# 3. Importance scores say what helps the model, not why.
# 4. t-SNE and UMAP show neighbourhoods; cluster sizes, gaps and axes are not
#    measurements, and the picture depends on the settings.
# 5. NMF splits non-negative data into additive parts (signatures, cell
#    types); PCA gives signed [contrasts](../../../docs/terms/contrast.md).
#
# ## Sources
#
# - Alexandrov LB, et al. (2013). Signatures of mutational processes in human cancer. *Nature* 500:415-421. [doi](https://doi.org/10.1038/nature12477)
# - Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Computational Biology* 19(8):e1011288. [doi](https://doi.org/10.1371/journal.pcbi.1011288)
# - Friedman JH (2001). Greedy function approximation: a gradient boosting machine. *Annals of Statistics* 29(5):1189-1232. [doi](https://doi.org/10.1214/aos/1013203451)
# - Kobak D, Berens P (2019). The art of using t-SNE for single-cell transcriptomics. *Nature Communications* 10:5416. [doi](https://doi.org/10.1038/s41467-019-13056-x)
# - Lee DD, Seung HS (1999). Learning the parts of objects by non-negative matrix factorization. *Nature* 401:788-791. [doi](https://doi.org/10.1038/44565)
# - Strobl C, Boulesteix AL, Zeileis A, Hothorn T (2007). Bias in random forest variable importance measures: illustrations, sources and a solution. *BMC Bioinformatics* 8:25. [doi](https://doi.org/10.1186/1471-2105-8-25)
#
# **Next:** [Module 32 Causal inference](32_causal_inference.ipynb).
