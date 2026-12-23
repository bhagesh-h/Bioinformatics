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
# # Applied 27: Spatial omics: when neighbours are alike
#
# **Curriculum link:** Topic 27, equations (27.1)-(27.5a)
# ([Topic 27](../../../docs/topics/topic-27-spatial-transcriptomics-and-spatial-omics.md))
# **Core modules used:** 01 (what is a replicate?), 07 ([permutation tests](../../../docs/terms/permutation-test.md)), 08 (many tests), 13 ([offsets](../../../docs/terms/offset.md)).
#
# **Reading order:** step 61 of 72, about 75 minutes.
# **Next:** [Applied 29 Functional enrichment and pathway statistics](29_gene_set_enrichment.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 21 we took the tissue apart and measured single cells. We learned: cells are not patients. But we lost the information where each cell was.
#
# Stahl et al. (2016) put a thin slice of tissue on a glass with thousands of small spots. Each spot catches the RNA above it and remembers its place. So we get a count table *and* a map. Maynard et al. (2021) used this on the human brain and found genes that mark its six layers.
#
# The map brings new questions: Does a gene have a pattern? Which cells live together? And it brings an old problem in a new form: neighbouring spots are alike, so they are not independent.
#
# Our example: slices of a tumour, each with 30 x 30 = 900 spots.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [Moran's I](../../../docs/terms/morans-i.md), eq. (27.1): are neighbours alike? | a matrix of neighbours |
# | is a pattern real? | shuffling the places |
# | total reads per spot: noise or biology? eq. (27.4) | dividing by the total |
# | 900 spots are not 900 independent values | shifting a whole map |
# | what cells are in a spot? eq. (27.5) | a mixture fitted by [maximum likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) |
# | which cells live together? eq. (27.5a) | counting pairs, shuffling labels |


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
from scipy import sparse, stats          # scipy: sparse matrices, distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots, testing                # course library

course.setup("27_spatial_omics")
rng = np.random.default_rng(27)

# %% [markdown]
# ## 1. One slice, four maps
#
# We build one slice. The tumour is a round area. Tumour spots have more RNA than the rest, and the slice becomes thicker from top to bottom, so the **total** number of reads differs a lot between spots. The *marker gene* is 3 times higher in the tumour. The *plain gene* is the same everywhere.

# %%
side = 30
place = np.array([(row, column) for row in range(side) for column in range(side)], dtype=float)
spots = len(place)
tumour = np.linalg.norm(place - 15, axis=1) < 8

def draw_genes(rate):
    """Counts for each spot (rows) and gene (columns); the extra gamma noise makes them negative binomial."""
    return rng.poisson(total[:, None] * rate * rng.gamma(10, 1 / 10, rate.shape))

total = 1500 * np.exp(0.3 * rng.normal(size=spots) + 0.7 * tumour + 0.8 * place[:, 0] / side)
marker, plain = draw_genes(0.002 * np.column_stack([np.where(tumour, 3, 1), np.ones(spots)])).T

def draw_map(ax, values, title):
    ax.imshow(values.reshape(side, side), cmap="viridis")
    ax.set(title=title, xticks=[], yticks=[])
    ax.grid(False)

fig, axes = plt.subplots(1, 4, figsize=(14, 3.8))
for ax, values, title in zip(axes, [total, marker / total, plain, plain / total], ["total reads", "marker gene / total", "plain gene, raw counts", "plain gene / total"]):
    draw_map(ax, values, title)
course.show(fig, "four_maps")

# %% [markdown]
# **What you see.** The marker gene shows the tumour. The raw counts of the plain gene *also* show the tumour, although this gene is the same everywhere. It only follows the total. After dividing by the total the pattern is gone.

# %% [markdown]
# ## 2. Are neighbours alike?
#
# Our eye sees patterns everywhere, so we need a number. **Moran's I** asks: if a spot is above the average, are its neighbours above the average too? (eq. (27.1))
#
# $$I = \frac{n}{W}\cdot\frac{\sum_i\sum_j w_{ij}(x_i-\bar x)(x_j-\bar x)}{\sum_i(x_i-\bar x)^2}$$
#
# where $x_i$ is the value in spot $i$, $\bar x$ the average, $n$ the number of spots, $w_{ij} = 1$ if the spots $i$ and $j$ are neighbours and 0 if not, and $W$ is the sum of all $w_{ij}$. It works like a [correlation](../../../docs/terms/correlation.md) between a spot and its neighbours: near 1 for smooth maps, near 0 without a pattern, below 0 if neighbours are opposites.

# %% [markdown]
# ### Example 1: Moran's I by hand
#
# **Goal.** Four spots stand in a line. Compute $I$ for the values 1, 2, 3, 4 and for 1, 4, 1, 4.

# %%
def moran(values, neighbours):
    """Moran's I (eq. (27.1)) for each column of `values`."""
    d = values - values.mean(axis=0)
    return len(d) / neighbours.sum() * np.sum(d * (neighbours @ d), axis=0) / np.sum(d ** 2, axis=0)

line = np.eye(4, k=1) + np.eye(4, k=-1)
print(line.astype(int))
for values in ([1, 2, 3, 4], [1, 4, 1, 4]):
    print(values, "I =", round(moran(np.array(values, dtype=float), line), 2))

# %% [markdown]
# **What you see.** 0.33 for the smooth line and $-1$ for the line that jumps.
#
# **Why.** In the first line the distances from the average 2.5 are $-1.5, -0.5, 0.5, 1.5$. The products of neighbours are $0.75, -0.25, 0.75$, together 1.25. Each pair counts twice, so 2.5. The sum of squares is 5. So $I = \frac{4}{6}\cdot\frac{2.5}{5} = 0.33$.

# %%
distance = np.linalg.norm(place[:, None, :] - place[None, :, :], axis=2)
neighbours = sparse.csr_matrix(((distance > 0) & (distance < 1.5)).astype(float))      # the 8 spots around each spot

maps = np.column_stack([np.log(total), np.log1p(marker), np.log1p(plain), np.log1p(1000 * marker / total), np.log1p(1000 * plain / total)])
names = ["total reads", "marker gene, raw", "plain gene, raw", "marker gene / total", "plain gene / total"]
print(pd.Series(moran(maps, neighbours), index=names).round(2).to_string())

# %% [markdown]
# **What you see.** The numbers agree with our eyes. The plain gene has a clear pattern in the raw counts and none after dividing.
#
# **But be careful.** The total itself has a strong pattern. It is not only noise: tumour spots really have more RNA. Bhuva et al. (2024) showed that the total is linked to the structure of the tissue, and that dividing by it makes it harder to find the areas of a tissue. So ask what you want to know:
#
# - Is this gene a larger *part* of the RNA here? Then use the total, as an offset (eq. (27.4)): $\ \log \mathbb{E}[Y_{gs}] = \log(\text{total}_s) + f_g(\text{place}_s)$, where $Y_{gs}$ is the count of gene $g$ in spot $s$ and $f_g$ its pattern.
# - Where are the areas of this tissue? Then the total is part of the answer. Look at it, and do not remove it blindly.

# %% [markdown]
# ## 3. Which genes have a real pattern?
#
# Without any pattern, Moran's I is not exactly 0 but scatters around $-1/(n-1)$. How much? We shuffle the values over the places. This keeps the tissue and the values, and destroys only the pattern (Module 7).
#
# We test 300 genes. 240 have no pattern. 60 have one: 20 follow the tumour, 20 follow a gradient, 20 are high only in one small patch. Some patterns are strong, some weak.

# %%
kind = np.repeat(["no pattern", "tumour", "gradient", "small patch"], [240, 20, 20, 20])
shapes = {"no pattern": np.zeros(spots), "tumour": tumour - tumour.mean(), "gradient": place[:, 1] / side - 0.5, "small patch": (np.linalg.norm(place - [6, 23], axis=1) < 3).astype(float)}
strength = rng.uniform(0.2, 1.5, 300)
rate = 0.001 * np.exp(np.column_stack([strength[g] * shapes[kind[g]] for g in range(300)]))
genes = np.log1p(1000 * draw_genes(rate) / total[:, None])

observed = moran(genes, neighbours)
shuffled = np.array([moran(genes[rng.permutation(spots)], neighbours) for _ in range(499)])
p = (1 + np.sum(shuffled >= observed, axis=0)) / 500
found = testing.bh_adjust(p) < 0.05
print(pd.DataFrame({"found": pd.Series(found).groupby(kind).sum(), "genes": pd.Series(found).groupby(kind).size()}).loc[list(shapes)].to_string())

fig, ax = plt.subplots(figsize=(8.5, 3.8))
for x, name in enumerate(shapes):
    for hit, colour in [(False, "grey"), (True, "red")]:
        use = (kind == name) & (found == hit)
        ax.scatter(x + rng.uniform(-0.2, 0.2, use.sum()), observed[use], s=18, color=plots.PALETTE[colour], label={False: "not found", True: "found"}[hit] if x == 1 else None)
ax.set_xticks(range(4), list(shapes))
ax.set_ylabel("Moran's I")
ax.legend(loc="upper left")
course.show(fig, "genes_with_pattern")

# %% [markdown]
# **What you see.** Nearly all genes that follow the tumour are found. The other two patterns are harder, above all the small patch: only a few spots carry the signal. Weak patterns stay hidden. Of the 240 genes without a pattern only one or two are called.
#
# **Special methods.** SpatialDE (Svensson et al. 2018), SPARK (Sun et al. 2020) and nnSVG (Weber et al. 2023) use a model: the [variance](../../../docs/terms/variance.md) of a gene has a part that is smooth in space and a part that is not (eq. (27.3)). Li et al. (2025) compared 14 methods on 96 datasets. SPARK-X (Zhu et al. 2021) was the best, and the simple
# Moran's I did well too. But the [p-values](../../../docs/terms/p-value.md) of most methods were not correct. So use such lists as a ranking, and check the top genes on the map.

# %% [markdown]
# ### Example 2: What counts as a neighbour?
#
# **Goal.** Compute Moran's I of one tumour gene and one patch gene with small and large neighbourhoods.

# %%
strong = [np.flatnonzero(kind == name)[np.argmax(strength[kind == name])] for name in ("tumour", "small patch")]
radii = [1.1, 1.5, 3, 5, 8]
sizes = pd.DataFrame([moran(genes[:, strong], (distance > 0) & (distance < r)) for r in radii], index=[f"radius {r}" for r in radii], columns=["tumour gene", "patch gene"])
print(sizes.round(2).to_string())

# %% [markdown]
# **What you see.** $I$ falls when the neighbourhood becomes larger, and the patch gene loses nearly everything.
#
# **Why.** With a large radius we compare spots from inside and outside of the area. So choose the neighbourhood before you see the results, fit it to the size of the pattern you look for, and report it.

# %% [markdown]
# ## 4. 900 spots are not 900 independent values
#
# Two genes have smooth maps. Are they related? The usual test for a correlation (Module 10) assumes independent values. We make pairs of smooth maps that have *nothing* to do with each other, and test them.
#
# A better test keeps both maps smooth: take map B, **shift** it as a whole over the slice in all possible ways, and see how strong the correlation becomes by chance. (What leaves on one side comes back on the other side. Our maps are made so that this fits; in real tissue, with its edges, it is only approximate.)

# %%
row, column = np.divmod(np.arange(spots), side)
around = lambda a: np.minimum(np.abs(a[:, None] - a[None, :]), side - np.abs(a[:, None] - a[None, :]))
smooth = np.exp(-(around(row) ** 2 + around(column) ** 2) / (2 * 3 ** 2))              # weights that fall with the distance
shifts = ((row[:, None] + row[None, :]) % side) * side + (column[:, None] + column[None, :]) % side

def two_maps():
    a, b = (smooth @ rng.normal(size=(spots, 2))).T
    return stats.zscore(a), stats.zscore(b)

def both_tests():
    a, b = two_maps()
    r = b[shifts] @ a / spots                                                           # the first shift is "no shift"
    return [stats.pearsonr(a, b).pvalue < 0.05, np.mean(np.abs(r) >= abs(r[0]) - 1e-12) < 0.05]

alarms = np.mean([both_tests() for _ in range(300)], axis=0)
print(f"false alarms: usual test {alarms[0]:.2f}, shift test {alarms[1]:.2f}")
pairs = [two_maps() for _ in range(40)]
a, b = max(pairs, key=lambda pair: abs(np.corrcoef(pair)[0, 1]))
print(f"most extreme of 40 pairs: r = {np.corrcoef(a, b)[0, 1]:.2f}, usual p-value {stats.pearsonr(a, b).pvalue:.0e}")

fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.6))
draw_map(axes[0], a, "map A")
draw_map(axes[1], b, "map B, made without A")
course.show(fig, "two_smooth_maps")

# %% [markdown]
# **What you see.** The usual test sees a relation in 8 of 10 pairs, although there is none. The shift test is wrong in only 6%. The two maps in the figure have nothing to do with each other, and still the usual p-value is smaller than $10^{-40}$.
#
# **Why.** A smooth map has only a few hills and valleys. Two such maps often fit by chance. The number of independent pieces of information is closer to the number of hills than to the number of spots. Viladomat et al. (2014) describe a test for real maps that also keeps the smoothness.

# %% [markdown]
# ## 5. One slice is one patient
#
# Now we compare two groups: 3 treated and 3 untreated patients, one slice each. There is no effect of the treatment, but patients differ, as always. We test once with all 5,400 spots, and once with one average per patient.

# %%
def two_groups():
    level = rng.normal(0, 0.4, 6)                                                       # each patient has an own level
    values = level[:, None] + rng.normal(0, 0.8, (6, spots))
    averages = values.mean(axis=1)
    return [stats.ttest_ind(values[:3].ravel(), values[3:].ravel()).pvalue < 0.05, stats.ttest_ind(averages[:3], averages[3:]).pvalue < 0.05]

wrong = np.mean([two_groups() for _ in range(1000)], axis=0)
print(f"false alarms: spots as replicates {wrong[0]:.2f}, patients as replicates {wrong[1]:.2f}")

# %% [markdown]
# **What you see.** With spots as replicates, nearly 9 of 10 studies find an effect that does not exist. With patients it is about 5%.
#
# This is the same error as in Module 21. Squair et al. (2021) showed it for single cells: methods that ignore the differences between patients find hundreds of genes where nothing happens. More spots make the map finer. They do not make the study larger. For differences between groups of patients there are methods such as
# C-SIDE (Cable et al. 2022a), which can use several slices.

# %% [markdown]
# ## 6. Which cells are in a spot?
#
# A spot often covers several cells. So its counts are a **mixture** (eq. (27.5)):
#
# $$\mathbb{E}[y_{sg}] = \text{total}_s \sum_c w_{sc}\,\theta_{cg}, \qquad w_{sc} \ge 0, \quad \sum_c w_{sc} = 1$$
#
# where $y_{sg}$ is the count of gene $g$ in spot $s$, $\theta_{cg}$ is the share of gene $g$ in the RNA of cell type $c$ (known from single-cell data), and $w_{sc}$ is what we want: the part of cell type $c$ in spot $s$. Finding $w$ is called **[deconvolution](../../../docs/terms/deconvolution.md)**.

# %% [markdown]
# ### Example 3: A mixture by hand
#
# **Goal.** Gene A makes up 10% of the RNA in tumour cells and 2% in immune cells. In a spot it makes up 4%. How large is the tumour part?

# %%
print(f"tumour part: {(0.04 - 0.02) / (0.10 - 0.02):.0%}")

# %% [markdown]
# **What you see.** 25%.
#
# **Why.** $0.10\,w + 0.02\,(1 - w) = 0.04$ gives $w = 0.02/0.08$. With many genes we have many such equations, all with noise. We look for the $w$ that makes the counts most likely (Module 28a). The next cell does this step by step: give each read to the cell types that could have made it, compute new parts, repeat.

# %%
types = ["tumour", "normal", "immune"]
profile = rng.gamma(0.5, 1, (3, 60))
profile = profile / profile.sum(axis=1, keepdims=True)                                  # 3 cell types x 60 genes
from_centre = np.linalg.norm(place - 15, axis=1)
weight = np.column_stack([np.where(tumour, 0.8, 0.05), np.full(spots, 0.3), np.where(np.abs(from_centre - 9) < 2, 0.8, 0.05)])
weight = weight / weight.sum(axis=1, keepdims=True)                                     # the immune cells sit around the tumour

def unmix(counts, profile, rounds=300):
    """Most likely part of each cell type in each spot."""
    w = np.full((len(counts), len(profile)), 1 / len(profile))
    for _ in range(rounds):
        w = w * ((counts / (w @ profile)) @ profile.T)
        w = w / w.sum(axis=1, keepdims=True)
    return w

estimates = {}
for reads in (1000, 50):
    counts = np.array([rng.multinomial(reads, mix) for mix in weight @ profile])
    estimates[reads] = unmix(counts, profile)
    print(f"{reads} reads per spot: average error of the immune part {np.mean(np.abs(estimates[reads] - weight)[:, 2]):.2f}")

fig, axes = plt.subplots(1, 3, figsize=(11, 3.8))
for ax, values, title in zip(axes, [weight, estimates[1000], estimates[50]], ["immune part, truth", "estimate, 1000 reads", "estimate, 50 reads"]):
    draw_map(ax, values[:, 2], title)
course.show(fig, "unmixed")

# %% [markdown]
# **What you see.** With 1000 reads the ring of immune cells is clear. With 50 reads the ring is still there, but single spots are often wrong.
#
# So an estimated part is not a measured value. It has an error, and the error depends on the reads. In real life the profiles are not exact either. RCTD (Cable et al. 2022b) corrects for differences between the technologies, and cell2location (Kleshchevnikov et al. 2022) is a Bayesian model. In a comparison of 16 methods both were among the best for
# this task (Li et al. 2022).

# %% [markdown]
# ## 7. Who lives together?
#
# Some methods give the place of each single cell. Then we ask: are immune cells close to tumour cells? We count the pairs with a distance of at most $r$. This is the idea of Ripley's cross-K (eq. (27.5a)):
#
# $$\hat K_{ab}(r) = \frac{|A|}{n_a n_b} \sum_{i \in a}\sum_{j \in b} \mathbb{1}\{d_{ij} \le r\}$$
#
# where $a$ and $b$ are two cell types with $n_a$ and $n_b$ cells, $|A|$ is the area, $d_{ij}$ the distance of two cells, and $\mathbb{1}\{\cdot\}$ is 1 if the statement is true. How many pairs would we expect by chance? Tissue has holes and crowded places. So we keep all cells where they are and shuffle only their **labels**.
#
# In our tissue of 1 x 1 mm there are 9 tumour nests. Immune cells stand around the nests but do not enter.

# %%
centres = np.array([(x, y) for x in (170, 500, 830) for y in (170, 500, 830)])
def around_nests(per_nest, radius, sd):
    angle, r = rng.uniform(0, 2 * np.pi, 9 * per_nest), rng.normal(radius, sd, 9 * per_nest)
    return np.repeat(centres, per_nest, axis=0) + np.column_stack([r * np.cos(angle), r * np.sin(angle)])

cells = np.vstack([around_nests(25, 0, 30), around_nests(15, 100, 12), rng.uniform(0, 1000, (400, 2))])
label = np.repeat(["tumour", "immune", "other"], [225, 135, 400])
gap = np.linalg.norm(cells[:, None, :] - cells[None, :, :], axis=2)

radii = np.array([20, 40, 60, 80, 100, 130, 160, 200, 300, 400])
labels = [label] + [rng.permutation(label) for _ in range(199)]                         # the first one is real
is_tumour, is_immune = (np.array([l == name for l in labels]).astype(float) for name in ("tumour", "immune"))
pairs = np.array([np.sum((is_tumour @ (gap <= r)) * is_immune, axis=1) for r in radii])
ratio = pairs / pairs[:, 1:].mean(axis=1, keepdims=True)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1, 1.5]})
for name, colour in [("other", "light"), ("tumour", "red"), ("immune", "blue")]:
    axes[0].scatter(*cells[label == name].T, s=8, color=plots.PALETTE[colour], label=name)
axes[0].set(xticks=[], yticks=[], aspect="equal")
axes[0].legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, 0), ncols=3)
axes[1].fill_between(radii, *np.quantile(ratio[:, 1:], [0.025, 0.975], axis=1), color=plots.PALETTE["light"], label="shuffled labels (95%)")
axes[1].plot(radii, ratio[:, 0], "o-", color=plots.PALETTE["blue"], label="tumour and immune cells")
axes[1].axhline(1, color="black", ls="--")
axes[1].set_xlabel("radius (micrometres)")
axes[1].set_ylabel("pairs, relative to chance")
axes[1].legend()
course.show(fig, "who_lives_together")
print(pd.Series(ratio[:, 0], index=radii).round(2).to_string())

# %% [markdown]
# **What you see.** At short distances there are far fewer pairs than by chance: the immune cells stay outside of the nests. Around 130 micrometres there are about 60% more pairs than by chance: they stand close around the nests. From 200 micrometres on nothing is special.
#
# So "do they live together?" has no answer without a distance. Always show the whole curve. CRAWDAD (Dos Santos Peixoto et al. 2025) does this for many cell types. And again: this is *one* slice. To compare patients with controls, compute one number per patient and compare those; spicyR (Canete et al. 2022) is made for this.

# %% [markdown]
# ## 8. What to do when
#
# | Question | Do this |
# |---|---|
# | does a gene have a pattern? | Moran's I or SPARK-X, with adjusted p-values; look at the map |
# | is it depth or biology? | map the total first; decide if you need parts or areas |
# | are two maps related? | never the usual correlation test; use one that keeps the maps smooth |
# | do patients differ from controls? | one value per patient, then test |
# | which cells are in a spot? | deconvolution with single-cell profiles; report the uncertainty |
# | which cells live together? | count pairs for many distances, shuffle the labels |

# %% [markdown]
# ## What to take away
#
# 1. Moran's I tells if neighbours are alike. Shuffling the places tells if this could be chance.
# 2. The total of a spot is depth *and* biology.
# 3. Smooth maps fit each other by chance. Spots are not independent.
# 4. One slice is one patient, no matter how many spots it has.
# 5. Neighbourhood and distance are choices. Show what happens with others.
#
# ## Sources
#
# - Bhuva DD, et al. (2024). Library size confounds biology in spatial transcriptomics data. *Genome Biology* 25:99. [doi](https://doi.org/10.1186/s13059-024-03241-7)
# - Cable DM, et al. (2022a). Cell type-specific inference of differential expression in spatial transcriptomics. *Nature Methods* 19(9):1076-1087. [doi](https://doi.org/10.1038/s41592-022-01575-3)
# - Cable DM, et al. (2022b). Robust decomposition of cell type mixtures in spatial transcriptomics. *Nature Biotechnology* 40(4):517-526. [doi](https://doi.org/10.1038/s41587-021-00830-w)
# - Canete NP, et al. (2022). spicyR: spatial analysis of in situ cytometry data in R. *Bioinformatics* 38(11):3099-3105. [doi](https://doi.org/10.1093/bioinformatics/btac268)
# - Dos Santos Peixoto R, et al. (2025). Characterizing cell-type spatial relationships across length scales in spatially resolved omics data. *Nature Communications* 16:350. [doi](https://doi.org/10.1038/s41467-024-55700-1)
# - Kleshchevnikov V, et al. (2022). Cell2location maps fine-grained cell types in spatial transcriptomics. *Nature Biotechnology* 40(5):661-671. [doi](https://doi.org/10.1038/s41587-021-01139-4)
# - Li B, et al. (2022). Benchmarking spatial and single-cell transcriptomics integration methods for transcript distribution prediction and cell type deconvolution. *Nature Methods* 19(6):662-670. [doi](https://doi.org/10.1038/s41592-022-01480-9)
# - Li Z, et al. (2025). Systematic benchmarking of computational methods to identify spatially variable genes. *Genome Biology* 26:285. [doi](https://doi.org/10.1186/s13059-025-03731-2)
# - Maynard KR, et al. (2021). Transcriptome-scale spatial gene expression in the human dorsolateral prefrontal cortex. *Nature Neuroscience* 24(3):425-436. [doi](https://doi.org/10.1038/s41593-020-00787-0)
# - Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
# - Stahl PL, et al. (2016). Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science* 353(6294):78-82. [doi](https://doi.org/10.1126/science.aaf2403)
# - Sun S, Zhu J, Zhou X (2020). Statistical analysis of spatial expression patterns for spatially resolved transcriptomic studies. *Nature Methods* 17(2):193-200. [doi](https://doi.org/10.1038/s41592-019-0701-7)
# - Svensson V, Teichmann SA, Stegle O (2018). SpatialDE: identification of spatially variable genes. *Nature Methods* 15(5):343-346. [doi](https://doi.org/10.1038/nmeth.4636)
# - Viladomat J, et al. (2014). Assessing the significance of global and local correlations under spatial autocorrelation: a nonparametric approach. *Biometrics* 70(2):409-418. [doi](https://doi.org/10.1111/biom.12139)
# - Weber LM, et al. (2023). nnSVG for the scalable identification of spatially variable genes using nearest-neighbor Gaussian processes. *Nature Communications* 14:4059. [doi](https://doi.org/10.1038/s41467-023-39748-z)
# - Zhu J, Sun S, Zhou X (2021). SPARK-X: non-parametric modeling enables scalable and robust detection of spatial expression patterns for large spatial transcriptomic studies. *Genome Biology* 22:184. [doi](https://doi.org/10.1186/s13059-021-02404-0)
#
# **Next:** [Applied 29 Functional enrichment and pathway statistics](29_gene_set_enrichment.ipynb).
