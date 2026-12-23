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
# # Applied 30: Networks and several assays at once
#
# **Curriculum link:** Topic 30, equations (30.1)-(30.6)
# ([Topic 30](../../../docs/topics/topic-30-networks-and-multivariate-integration.md))
# **Core modules used:** 10 ([correlation](../../../docs/terms/correlation.md), [partial correlation](../../../docs/terms/precision-matrix-and-partial-correlation.md)), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 18 ([clustering](../../../docs/terms/clustering.md)), 19 (batches), 31 ([lasso](../../../docs/terms/lasso-and-ridge-regression.md), new data).
#
# **Reading order:** step 63 of 72, about 90 minutes.
# **Next:** [Case study C2 A differential expression analysis, end to end](../case_studies/C2_rnaseq_end_to_end.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 29 genes that move together were a problem for our tests. Now we turn the question around: *which* genes move together, and why? The answer may be a pathway. It may also be a batch, or a different mixture of cells.
#
# The same idea works across assays. Argelaguet et al. (2018) studied 200 patients with a blood cancer. For each they had mutations, RNA, DNA methylation and the response to drugs. A model with a few hidden **factors** found the main differences between the patients, among them an extra chromosome 12.
#
# Such methods *always* return something: a network, some modules, a few factors. So the main question of this module is: would we find the same in other samples, and is it biology?

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | co-expression networks, eqs. (30.1)-(30.2) | powers of correlations, shared neighbours |
# | modules and eigengenes, eq. (30.3) | clustering, first principal component |
# | direct or indirect links, eq. (30.4) | a lasso for each gene |
# | would we find it again? | the same genes in new samples |
# | hidden factors in several assays, eq. (30.6) | an [SVD](../../../docs/terms/eigenvalue-and-singular-value.md) of all assays together |
# | canonical correlation, eq. (30.5) | how it fools you with few samples |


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
from scipy import stats                  # scipy: distributions and tests
from scipy.cluster import hierarchy      # scipy: trees
from scipy.spatial.distance import squareform
import course                            # course helpers: course.show(), course.show_table()
from biostat import decompose, plots, prediction                # course library

course.setup("30_networks_and_multiomics")
rng = np.random.default_rng(30)

# %% [markdown]
# ## 1. A cohort where we know the truth
#
# We simulate 60 people with three assays: 300 genes (RNA), 100 proteins and 200 methylation sites. Three hidden things make features move together:
#
# - **growth** acts on all three assays,
# - **inflammation** acts on RNA and protein,
# - the **processing day** in the lab acts only on RNA. It is not biology.
#
# 50 genes, no protein and 120 methylation sites follow nothing.

# %%
people = 60
plan = {"RNA": (300, [(0, 100, 0), (100, 200, 1), (200, 250, 2)]), "protein": (100, [(0, 50, 0), (50, 100, 1)]), "methylation": (200, [(0, 80, 0)])}
truth = np.repeat([0, 1, 2, 3], [100, 100, 50, 50])                                     # the group of each gene; 3: follows nothing

def cohort(n):
    """Hidden values (people x 3) and a table for each assay (eq. (30.6))."""
    hidden = rng.normal(size=(n, 3))
    assays = {}
    for name, (features, parts) in plan.items():
        loading = np.zeros((features, 3))
        for start, stop, factor in parts:
            loading[start:stop, factor] = rng.uniform(0.6, 1.2, stop - start)
        assays[name] = hidden @ loading.T + rng.normal(size=(n, features))
    return hidden, assays

hidden, assays = cohort(people)
print({name: table.shape for name, table in assays.items()})

# %% [markdown]
# ## 2. From correlations to modules
#
# A **co-expression network** joins genes whose values go up and down together. The method WGCNA (Langfelder and Horvath 2008) does it in three steps.
#
# **Step 1: strength.** Do not cut the correlations at some value. Take a [power](../../../docs/terms/power.md), so that weak ones nearly vanish (Zhang and Horvath 2005, eq. (30.1)):
#
# $$a_{ij} = |\operatorname{cor}(x_i, x_j)|^{\beta}$$
#
# where $x_i$ are the values of gene $i$ in all samples, and $\beta$ is the power, often 6.
#
# **Step 2: shared neighbours.** Two genes belong together if they also have the same friends. This is the **topological overlap** (eq. (30.2)):
#
# $$\mathrm{TOM}_{ij} = \frac{\sum_{u \ne i,j} a_{iu}a_{uj} + a_{ij}}{\min(k_i, k_j) + 1 - a_{ij}}, \qquad k_i = \sum_{u \ne i} a_{iu}$$
#
# where $u$ runs over all other genes and $k_i$ is the sum of all links of gene $i$.
#
# **Step 3: modules.** Cluster the genes with $1 - \mathrm{TOM}$ as distance (Module 18).

# %% [markdown]
# ### Example 1: Two steps by hand
#
# **Goal.** Genes A and B have a correlation of 0.9. Genes A and C have 0.5. What is the strength for $\beta = 6$? Then take three genes that are all linked with a strength of 0.5, and compute the TOM of two of them.

# %%
print(f"0.9 becomes {0.9 ** 6:.2f}, 0.5 becomes {0.5 ** 6:.3f}")
print(f"TOM = ({0.5 * 0.5} + 0.5) / (1 + 1 - 0.5) = {(0.5 * 0.5 + 0.5) / (1 + 1 - 0.5):.2f}")

# %% [markdown]
# **What you see.** 0.53 and 0.016. The TOM is 0.5.
#
# **Why.** A correlation of 0.5 is not much smaller than 0.9, but after the power it is about 30 times weaker. For the TOM: the genes have one shared neighbour ($0.5 \times 0.5$) and their own link (0.5), and each has links of $0.5 + 0.5 = 1$.

# %%
def find_modules(table, count, beta=6):
    """TOM and module labels 1..count for the columns of a table."""
    a = np.abs(np.corrcoef(table.T)) ** beta
    np.fill_diagonal(a, 0)
    k = a.sum(axis=0)
    tom = (a @ a + a) / (np.minimum.outer(k, k) + 1 - a)
    np.fill_diagonal(tom, 1)
    tree = hierarchy.linkage(squareform(1 - tom, checks=False), "ward")
    return tom, hierarchy.fcluster(tree, count, "maxclust")

rna = assays["RNA"]
tom, module = find_modules(rna, 4)
eigengene = np.column_stack([decompose.pca(rna[:, module == m], scale=True)["scores"][:, 0] for m in range(1, 5)])
link = np.abs(np.corrcoef(eigengene.T, hidden.T)[:4, 4:])
table = pd.DataFrame(link, index=[f"module {m} ({np.sum(module == m)} genes)" for m in range(1, 5)], columns=["growth", "inflammation", "processing day"])

order = np.argsort(module, kind="stable")
fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
axes[0].imshow(tom[np.ix_(order, order)], cmap="magma_r", vmax=np.quantile(tom, 0.98))
axes[0].set(title="TOM, genes sorted by module", xticks=[], yticks=[])
axes[0].grid(False)
for m in range(4):
    axes[1].bar(np.arange(3) + 0.2 * m - 0.3, link[m], 0.19, color=plots.PALETTE[["blue", "red", "orange", "grey"][m]], label=table.index[m])
axes[1].set_xticks(range(3), table.columns)
axes[1].set_ylabel("|correlation| with the hidden value")
axes[1].legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncols=2)
course.show(fig, "modules")
course.show_table(table, digits=2)

# %% [markdown]
# **What you see.** Dark blocks are genes with many shared neighbours. We summarise each module by its first principal component, the **eigengene** (eq. (30.3)). Three modules follow the three hidden things nearly perfectly. The fourth collects the genes that follow nothing, with some weaker genes mixed in, so its eigengene also shows a link.
#
# One of these beautiful modules is the *processing day*. Nothing in the network tells you so. Compare every eigengene with everything you wrote down in the lab.
#
# **A note on the power.** WGCNA chooses $\beta$ so that the network looks "scale-free" (few genes with very many links). Broido and Clauset (2019) tested nearly 1000 real networks and found that a strong form of this is rare. So use the rule as a habit, not as a law of nature, and try another power.

# %% [markdown]
# ## 3. A module may be only a mixture of cells
#
# Tissue is a mixture. If some samples contain more immune cells, then *all* genes of immune cells go up together, even if no gene regulates another. Farahbod and Pavlidis (2020) showed for brain and blood that this explains a large part of the co-expression.
#
# We mix two cell types. Inside each cell type all 200 genes are independent. Only the part of the immune cells changes from sample to sample.

# %%
genes = 200
in_immune, in_other = np.exp(rng.normal(3, 1, (2, genes)))                              # typical level in the two cell types
immune = rng.uniform(0.1, 0.6, people)                                                  # part of immune cells in each sample
bulk = np.log(np.outer(immune, in_immune) + np.outer(1 - immune, in_other)) + rng.normal(0, 0.15, (people, genes))

design = np.column_stack([np.ones(people), immune])
without = bulk - design @ np.linalg.lstsq(design, bulk, rcond=None)[0]
sort = np.argsort(in_immune / in_other)
upper = np.triu_indices(genes, 1)
fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.4))
for ax, values, title in [(axes[0], bulk, "tissue"), (axes[1], without, "after removing the part of immune cells")]:
    r = np.corrcoef(values[:, sort].T)
    ax.imshow(r, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set(title=title, xticks=[], yticks=[], xlabel="genes, sorted by immune / other")
    ax.grid(False)
    print(f"{title}: average |r| {np.abs(r[upper]).mean():.2f}")
course.show(fig, "mixture")

# %% [markdown]
# **What you see.** Left: two large "modules" and strong links everywhere. Right: they are gone. The genes were never linked. (Independent values also give an average $|r|$ of about 0.1 with 60 samples.)
#
# In real life we must estimate the cell parts first (Module 27), and Farahbod and Pavlidis report mixed results with such a correction. Parsana et al. (2019) remove the first principal components before they build the network, which reduced false links. But this can also remove real biology that acts on many genes. If you can, use single cells of one type.

# %% [markdown]
# ## 4. Direct or indirect?
#
# A regulator controls seven genes. Then these seven are also correlated with each other. A correlation network draws all 28 links, but only 7 are direct. In Module 10 we used the **partial correlation**: what is left between two genes if all others are held fixed? It needs the inverse of the [covariance](../../../docs/terms/covariance.md) matrix, and this does not exist if we have more genes than samples.
#
# The way out is a penalty. The **graphical lasso** (Friedman et al. 2008, eq. (30.4)) looks for an inverse matrix $\Theta$ with many zeros:
#
# $$\hat\Theta = \arg\max_{\Theta}\ \log\det\Theta - \operatorname{tr}(S\Theta) - \lambda\sum_{i,j}|\Theta_{ij}|$$
#
# where $S$ is the covariance matrix of the data and $\lambda$ the strength of the penalty. A zero in $\Theta$ means: no direct link. A simpler relative does nearly the same: predict each gene from all others with a lasso (Module 31), and draw a link if both genes choose each other.

# %%
hubs, targets = 8, 7
total = hubs * (1 + targets)
hub_of = np.repeat(np.arange(hubs), 1 + targets)
is_hub = np.arange(total) % (1 + targets) == 0
direct = (hub_of[:, None] == hub_of[None, :]) & (is_hub[:, None] ^ is_hub[None, :])
indirect = (hub_of[:, None] == hub_of[None, :]) & ~is_hub[:, None] & ~is_hub[None, :]
pair = np.triu_indices(total, 1)

def regulated(n):
    values = rng.normal(size=(n, total))
    strength = rng.uniform(0.6, 0.9, total)
    for g in np.flatnonzero(~is_hub):
        values[:, g] = strength[g] * values[:, hub_of[g] * (1 + targets)] + np.sqrt(1 - strength[g] ** 2) * values[:, g]
    return prediction.standardise(values)

def two_networks(n=50, penalty=0.25):
    x = regulated(n)
    r = np.corrcoef(x.T)
    by_correlation = 2 * stats.t.sf(np.abs(r[pair]) * np.sqrt((n - 2) / (1 - r[pair] ** 2)), n - 2) < 0.05 / len(pair[0])
    chosen = np.zeros((total, total), dtype=bool)
    for g in range(total):
        rest = np.arange(total) != g
        chosen[g, rest] = prediction.elastic_net(x[:, rest], x[:, g], penalty, n_rounds=15) != 0
    by_lasso = (chosen & chosen.T)[pair]
    return [[np.sum(net & kind[pair]) for kind in (direct, indirect, ~(direct | indirect))] for net in (by_correlation, by_lasso)]

networks = pd.DataFrame(np.mean([two_networks() for _ in range(10)], axis=0), index=["correlation", "lasso"], columns=[f"direct (of {direct[pair].sum()})", f"indirect (of {indirect[pair].sum()})", "no link at all"])
course.show_table(networks, digits=1)

# %% [markdown]
# **What you see.** The table counts the links that were drawn, as an average of 10 datasets with 64 genes and only 50 samples. The correlation network finds nearly all direct links, but it draws even more indirect ones. The lasso keeps about 3 of 4 direct links and removes most of the indirect ones. It is not free: some direct links are lost, and a few links are pure chance.
#
# **Do not expect too much.** "Direct" means only: not explained by the *measured* genes. A regulator that you did not measure still makes false links. And real networks are hard: in a test of over 30 methods (Marbach et al. 2012) no method was the best everywhere, and even the combined networks for two bacteria were right for only about half of their links.

# %% [markdown]
# ### Example 2: A partial correlation from the inverse
#
# **Goal.** The inverse covariance of two genes is $\Theta = \begin{pmatrix}2 & -1\\ -1 & 2\end{pmatrix}$. Compute the partial correlation (eq. (10.6)).

# %%
theta = np.array([[2, -1], [-1, 2]])
print("partial correlation:", -theta[0, 1] / np.sqrt(theta[0, 0] * theta[1, 1]))

# %% [markdown]
# **What you see.** 0.5.
#
# **Why.** $-(-1)/\sqrt{2 \cdot 2} = 0.5$. Mind the sign: a negative number in the inverse means a positive link.

# %% [markdown]
# ## 5. Would we find it again?
#
# Two checks. First: how many samples do we need to get the true gene groups back? We measure the agreement with the **adjusted Rand index**: 1 is perfect, 0 is what random groups give.

# %%
def adjusted_rand(a, b):
    """Agreement of two groupings: 1 is perfect, 0 is chance."""
    pairs = lambda x: np.sum(x * (x - 1) / 2)
    both = pd.crosstab(a, b).to_numpy()
    rows, columns, everything = pairs(both.sum(axis=1)), pairs(both.sum(axis=0)), len(a) * (len(a) - 1) / 2
    expected = rows * columns / everything
    return (pairs(both) - expected) / ((rows + columns) / 2 - expected)

sizes = [6, 10, 15, 20, 40, 80]
agreement = np.array([[adjusted_rand(find_modules(cohort(n)[1]["RNA"], 4)[1], truth) for _ in range(10)] for n in sizes])
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.plot(np.repeat(sizes, 10), agreement.ravel(), "o", ms=4, alpha=0.5, color=plots.PALETTE["grey"], label="one dataset")
ax.plot(sizes, agreement.mean(axis=1), "o-", color=plots.PALETTE["blue"], label="average")
ax.set(xlabel="samples", ylabel="agreement with the truth", ylim=(-0.05, 1.05))
ax.legend(loc="lower right")
course.show(fig, "how_many_samples")
print(pd.Series(agreement.mean(axis=1), index=sizes).round(2).to_string())

# %% [markdown]
# **What you see.** With 6 or 10 samples the modules are mostly luck. With 20 they are half right, with 40 mostly right. Real modules are often weaker than ours, so they need more. Ballouz et al. (2015) looked at 1970 RNA-seq samples and found that more than 20 samples are a minimum, and thousands are needed for very good networks.
#
# Second check: take the genes of a module and look at them in **new samples**. Do they still move together? We do it for a real cohort and for pure noise.

# %%
def average_r(table):
    return np.abs(np.corrcoef(table.T)[np.triu_indices(table.shape[1], 1)]).mean()

def tightest(old, new):
    """Average |r| of the tightest module: in the old samples, in new samples, and of as many random genes in the new samples."""
    labels = find_modules(old, 4)[1]
    best = max(range(1, 5), key=lambda m: average_r(old[:, labels == m]))
    chosen = np.flatnonzero(labels == best)
    return [average_r(old[:, chosen]), average_r(new[:, chosen]), average_r(new[:, rng.choice(old.shape[1], len(chosen), replace=False)])]

real = np.mean([tightest(cohort(20)[1]["RNA"], cohort(20)[1]["RNA"]) for _ in range(20)], axis=0)
noise = np.mean([tightest(*rng.normal(size=(2, 20, 300))) for _ in range(20)], axis=0)
course.show_table(pd.DataFrame([real, noise], index=["real groups", "pure noise"], columns=["found here", "new samples", "random genes"]), digits=2)

# %% [markdown]
# **What you see.** Look at the first column. The best module of pure noise looks as tight as a real one! With 300 genes and 20 samples there are always some genes that fit together. In new samples the difference becomes clear: the real module still moves together, the noise module is not better than random genes.
#
# This idea is called module **preservation**. Langfelder et al. (2011) give several measures for it. It is the most important test for any network.

# %% [markdown]
# ## 6. Hidden factors in several assays
#
# Now we use all three assays. The model says (eq. (30.6)):
#
# $$Y^{(m)} = Z\, W^{(m)\top} + E^{(m)}$$
#
# where $Y^{(m)}$ is the table of assay $m$ (people x features), $Z$ holds the hidden factors of each person, the *same* for all assays, $W^{(m)}$ says how strongly each feature follows each factor, and $E^{(m)}$ is noise.
#
# We solve it in a simple way: scale each feature, divide each assay by the square root of its number of features (so that a large assay does not win only by size), put the tables side by side, and take the SVD (Module 16). MOFA (Argelaguet et al. 2018) does more: it can handle missing assays, counts and yes/no data.

# %%
scaled = {name: prediction.standardise(table) / np.sqrt(table.shape[1]) for name, table in assays.items()}
u, d, _ = np.linalg.svd(np.hstack(list(scaled.values())), full_matrices=False)
factors = u[:, :3]
explained = np.array([[np.sum((factors[:, k] @ table) ** 2) / np.sum(table ** 2) for k in range(3)] for table in scaled.values()])

fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
for ax, values, rows, columns, title in [(axes[0], explained, list(scaled), [f"factor {k}" for k in (1, 2, 3)], "part of the variance explained"),
                                          (axes[1], np.abs(np.corrcoef(hidden.T, factors.T)[:3, 3:]), ["growth", "inflammation", "processing day"], [f"factor {k}" for k in (1, 2, 3)], "|correlation| with the truth")]:
    ax.imshow(values, cmap="Greens", vmin=0, vmax=values.max() * 1.3)
    for i in range(3):
        for j in range(3):
            ax.text(j, i, f"{values[i, j]:.2f}", ha="center", va="center")
    ax.set_xticks(range(3), columns)
    ax.set_yticks(range(3), rows)
    ax.set_title(title)
    ax.grid(False)
course.show(fig, "factors")

# %% [markdown]
# **What you see.** Left: the table everybody looks at first. One factor explains something in all assays, one in RNA and protein, one only in RNA. Right: here we know the truth, and each factor fits one hidden thing.
#
# With real data you have only the left side. A factor seen in only one assay is suspicious: it is often technical. But a factor in all assays may also be technical, for example if all assays suffered from the same long transport. Compare the factors with your lab notes.
#
# Cantini et al. (2021) compared nine such methods on cancer data. Different methods were best for different goals. So first say what you want: groups of patients, a prediction, or an explanation.

# %% [markdown]
# ## 7. The method that always finds a link
#
# **Canonical correlation analysis** (CCA) takes two assays and looks for the combination of features in each that fit together best (eq. (30.5)):
#
# $$\max_{a, b}\ \operatorname{cor}(Xa,\ Yb)$$
#
# where $X$ and $Y$ are the two tables and $a$, $b$ the weights. This is a search over very many combinations. We know what that means (Module 31). Our two tables have 10 features each. Only the first feature of $X$ and the first of $Y$ are linked, with a correlation of 0.3.

# %%
def two_tables(n):
    x, y = rng.normal(size=(2, n, 10))
    y[:, 0] = 0.3 * x[:, 0] + np.sqrt(1 - 0.3 ** 2) * y[:, 0]
    return x - x.mean(axis=0), y - y.mean(axis=0)

def cca(x, y):
    """Weights of the best pair of combinations and their correlation."""
    qx, rx = np.linalg.qr(x)
    qy, ry = np.linalg.qr(y)
    u, d, vt = np.linalg.svd(qx.T @ qy)
    return np.linalg.solve(rx, u[:, 0]), np.linalg.solve(ry, vt[0]), d[0]

def cca_study(n):
    a, b, r = cca(*two_tables(n))
    new_x, new_y = two_tables(1000)
    return r, np.corrcoef(new_x @ a, new_y @ b)[0, 1]

sizes = [25, 50, 100, 300, 1000, 3000]
result = np.array([np.mean([cca_study(n) for _ in range(100)], axis=0) for n in sizes])
fig, ax = plt.subplots(figsize=(7.5, 3.8))
ax.plot(sizes, result[:, 0], "o-", color=plots.PALETTE["red"], label="in the same samples")
ax.plot(sizes, result[:, 1], "o-", color=plots.PALETTE["blue"], label="in new samples")
ax.axhline(0.3, color="black", ls="--", label="truth")
ax.set_xscale("log")
ax.set_xticks(sizes, sizes)
ax.set(xlabel="samples", ylabel="correlation", ylim=(0, 1))
ax.legend()
course.show(fig, "cca")
print(pd.DataFrame(result, index=sizes, columns=["same samples", "new samples"]).round(2).to_string())

# %% [markdown]
# **What you see.** The truth is 0.3. With 25 samples CCA reports a correlation above 0.95, and in new samples nothing is left. With 100 samples it still reports nearly twice the truth. Only with 1000 or more do the two lines meet.
#
# And these are only 10 features. With more features than samples CCA always gives a perfect correlation of 1. Helmer et al. (2024) found the same for brain scans and behaviour: with typical sizes the result is unstable, about 1000 people were not enough, 20,000 were. Versions with a penalty (Witten et al. 2009) work with many features, but the rule stays: report the correlation in new samples.

# %% [markdown]
# ## 8. What to do when
#
# | Situation | Do this |
# |---|---|
# | fewer than 20 samples | no network; use known [gene sets](../../../docs/terms/gene-set-and-enrichment.md) (Module 29) |
# | tissue samples | think about cell mixtures first |
# | a module or factor | compare with batch, day, sex, age, cell parts |
# | "gene A controls gene B" | partial correlation or a graphical lasso for hints; an experiment for proof |
# | several assays, same people | a factor model; look at the [variance](../../../docs/terms/variance.md) explained in each assay |
# | two assays, CCA | the correlation in new samples only |
# | any result here | show that it comes back in other data |

# %% [markdown]
# ## What to take away
#
# 1. Networks, modules and factors always appear, also in noise.
# 2. Genes move together for many reasons: a pathway, a mixture of cells, a batch.
# 3. A correlation network is full of indirect links.
# 4. The best test is new data.
# 5. The more combinations a method can try, the less its own correlation means.
#
# ## Sources
#
# - Argelaguet R, et al. (2018). Multi-Omics Factor Analysis - a framework for unsupervised integration of multi-omics data sets. *Molecular Systems Biology* 14(6):e8124. [doi](https://doi.org/10.15252/msb.20178124)
# - Ballouz S, Verleyen W, Gillis J (2015). Guidance for RNA-seq co-expression network construction and analysis: safety in numbers. *Bioinformatics* 31(13):2123-2130. [doi](https://doi.org/10.1093/bioinformatics/btv118)
# - Broido AD, Clauset A (2019). Scale-free networks are rare. *Nature Communications* 10:1017. [doi](https://doi.org/10.1038/s41467-019-08746-5)
# - Cantini L, et al. (2021). Benchmarking joint multi-omics dimensionality reduction approaches for the study of cancer. *Nature Communications* 12:124. [doi](https://doi.org/10.1038/s41467-020-20430-7)
# - Farahbod M, Pavlidis P (2020). Untangling the effects of cellular composition on coexpression analysis. *Genome Research* 30(6):849-859. [doi](https://doi.org/10.1101/gr.256735.119)
# - Friedman J, Hastie T, Tibshirani R (2008). Sparse inverse covariance estimation with the graphical lasso. *Biostatistics* 9(3):432-441. [doi](https://doi.org/10.1093/biostatistics/kxm045)
# - Helmer M, et al. (2024). On the stability of canonical correlation analysis and partial least squares with application to brain-behavior associations. *Communications Biology* 7:217. [doi](https://doi.org/10.1038/s42003-024-05869-4)
# - Langfelder P, Horvath S (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics* 9:559. [doi](https://doi.org/10.1186/1471-2105-9-559)
# - Langfelder P, Luo R, Oldham MC, Horvath S (2011). Is my network module preserved and reproducible? *PLoS Computational Biology* 7(1):e1001057. [doi](https://doi.org/10.1371/journal.pcbi.1001057)
# - Marbach D, et al. (2012). Wisdom of crowds for robust gene network inference. *Nature Methods* 9(8):796-804. [doi](https://doi.org/10.1038/nmeth.2016)
# - Parsana P, et al. (2019). Addressing confounding artifacts in reconstruction of gene co-expression networks. *Genome Biology* 20:94. [doi](https://doi.org/10.1186/s13059-019-1700-9)
# - Witten DM, Tibshirani R, Hastie T (2009). A penalized matrix decomposition, with applications to sparse principal components and canonical correlation analysis. *Biostatistics* 10(3):515-534. [doi](https://doi.org/10.1093/biostatistics/kxp008)
# - Zhang B, Horvath S (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology* 4:17. [doi](https://doi.org/10.2202/1544-6115.1128)
#
# **Next:** [Case study C2 A differential expression analysis, end to end](../case_studies/C2_rnaseq_end_to_end.ipynb).
