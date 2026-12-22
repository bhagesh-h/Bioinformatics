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
# # Module 17: Principal component analysis
#
# **Curriculum link:** Topic 17, equations (17.1)-(17.6)
# ([Topic 17](../../../docs/topics/topic-17-principal-component-analysis.md))
# **Assumes:** `10`, `16`.
# **Reading order:** step 29 of 72, about 90 minutes.
#
# **Next:** [Module 18 Distances and clustering](18_distances_and_clustering.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 16 gave us two ways to see the main patterns of a
# table. The eigenvectors of the [covariance](../../../docs/terms/covariance.md) matrix are the axes of the cloud of
# samples. The [SVD](../../../docs/terms/eigenvalue-and-singular-value.md) writes the table as a sum of layers, strongest first.
#
# **[Principal component analysis](../../../docs/terms/principal-component-analysis.md)** (PCA) puts them to work. A study
# measures 300 genes, or 20,000, in 40 samples. We cannot draw 300 axes. PCA
# finds the few directions in which the samples differ most, and draws those. It
# is usually the first picture of an omics study. It shows groups, [outliers](../../../docs/terms/outlier.md) and
# [batch effects](../../../docs/terms/batch-effect.md).
#
# It is also easy to read too much into it. So half of this module is about
# making the picture, and the other half about what it does not say.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the direction of largest variance, eq. (17.1) | |
# | scores, loadings and variance explained, eqs. (17.2)-(17.3) | a `pca` function built by hand |
# | why to centre always, and when to scale, eq. (17.4) | |
# | how many components are more than noise, eq. (17.5) | shuffling with `rng.permuted` |
# | what a component means, eq. (17.6) | an $R^2$ table |
# | real differences that PCA cannot see | repeating a study many times |
# | a separation that means nothing | |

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
import course                            # course helpers: course.show(), course.show_table()
from biostat import decompose, plots     # course library

course.setup("17_pca")
rng = np.random.default_rng(17)

# %% [markdown]
# ## 1. The direction in which samples differ most
#
# Start with two genes and 60 samples. We want to describe each sample with *one*
# number instead of two, and lose as little as possible. So we choose a line,
# drop every sample onto it (the shadow of Module 16), and keep its position
# on the line. A good line keeps the samples spread out.
#
# With $\mathbf v$ the direction of the line (length 1) and $\mathbf S$ the
# covariance matrix, the [variance](../../../docs/terms/variance.md) of the shadows is
# $\mathbf v^\top\mathbf S\mathbf v$. The **first principal component** is the
# direction that makes it largest (eq. (17.1)):
#
# $$\mathbf v_1 = \arg\max_{\|\mathbf v\| = 1}\ \mathbf v^\top\mathbf S\,\mathbf v$$
#
# ("arg max" means: the $\mathbf v$ at which the maximum is reached.) We try all
# angles from 0 to 180 degrees.

# %%
two_genes = rng.multivariate_normal([0, 0], [[1.5, 0.9], [0.9, 1.0]], 60)
two_genes = two_genes - two_genes.mean(axis=0)
S = np.cov(two_genes, rowvar=False)
angles = np.arange(0, 181)
directions = np.column_stack([np.cos(np.radians(angles)), np.sin(np.radians(angles))])
spread = np.array([v @ S @ v for v in directions])
best = angles[spread.argmax()]
eigenvalues, eigenvectors = np.linalg.eigh(S)

fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
for ax, angle, title in [(axes[0], (best + 60) % 180, "a poor line"), (axes[1], best, "the best line")]:
    v = directions[angle]
    shadows = np.outer(two_genes @ v, v)
    ax.plot([-3.5 * v[0], 3.5 * v[0]], [-3.5 * v[1], 3.5 * v[1]], color=plots.PALETTE["grey"], linewidth=1)
    for point, shadow in zip(two_genes, shadows):
        ax.plot([point[0], shadow[0]], [point[1], shadow[1]], color=plots.PALETTE["light"], linewidth=0.8)
    ax.scatter(two_genes[:, 0], two_genes[:, 1], s=12, color=plots.PALETTE["blue"], label="samples")
    ax.scatter(shadows[:, 0], shadows[:, 1], s=12, color=plots.PALETTE["orange"], label="their shadows")
    ax.set_xlim(-3.6, 3.6)
    ax.set_ylim(-3.6, 3.6)
    ax.set_aspect("equal")
    ax.set_xlabel("gene 1")
    ax.set_ylabel("gene 2")
    ax.set_title(f"{title}: variance {spread[angle]:.2f}")
    ax.legend(fontsize=8, loc="upper left")
axes[2].plot(angles, spread, color=plots.PALETTE["orange"], linewidth=2)
axes[2].axvline(best, color="black", linestyle="--")
axes[2].set_xlabel("angle of the line (degrees)")
axes[2].set_ylabel("variance of the shadows")
axes[2].set_title("Try every angle")
course.show(fig, "best_line")
first = eigenvectors[:, 1]
print(f"best angle by trying: {best};  angle of the first eigenvector: {np.degrees(np.arctan2(first[1], first[0])) % 180:.1f}")
print(f"largest variance by trying: {spread.max():.4f};  largest eigenvalue: {eigenvalues[1]:.4f}")

# %% [markdown]
# **What you see.** On the poor line the orange shadows crowd together and samples
# that were far apart land on the same spot. On the best line they stay spread
# out. The best angle is the angle of the first eigenvector, and the largest
# variance is the first eigenvalue. So we never have to search.
#
# The second component is the best direction *at a right angle to the first*, the
# third at a right angle to both, and so on.

# %% [markdown]
# ## 2. Three hundred genes
#
# Now a table with 40 samples and 300 genes. Half of the samples are patients.
# In them genes 0 to 14 are higher by 1.5 and genes 15 to 29 lower by 1.5. Half
# of the samples were processed in a second batch, where genes 30 to 49 are
# higher by 1.5. The other 250 genes are noise with a [standard deviation](../../../docs/terms/standard-deviation.md) of 1. Every gene has its own average level
# around 8, as in log expression data. Patients and batches are balanced: each
# batch holds as many patients as controls.
#
# With $\tilde{\mathbf X} = \mathbf U\mathbf D\mathbf V^\top$ the SVD of the centred
# table, everything we need is (eqs. (17.2)-(17.3)):
#
# $$\mathbf Z = \tilde{\mathbf X}\mathbf V = \mathbf U\mathbf D, \qquad \lambda_j = \frac{d_j^2}{n-1}, \qquad \mathrm{PVE}_j = \frac{\lambda_j}{\sum_m\lambda_m}$$
#
# | Symbol | Name | What it is |
# |---|---|---|
# | $\mathbf Z$ | **scores** | where each sample lies on each component |
# | $\mathbf V$ | **loadings** | how much each gene contributes to each component |
# | $\lambda_j$ | variance | the variance of the scores on component $j$ |
# | $\mathrm{PVE}_j$ | proportion of variance explained | its share of the total |

# %%
# Saved in the course library as biostat/decompose.py
def pca(X, scale=False):
    """Principal component analysis of a samples x genes table (eqs. (17.2)-(17.4)).

    scale  True divides every gene by its SD first (correlation PCA)
    Returns a dictionary: scores (samples x components), loadings
    (genes x components), variances and share (proportion of variance explained).
    """
    X = np.asarray(X, dtype=float)
    Z = X - X.mean(axis=0)
    if scale:
        Z = Z / Z.std(axis=0, ddof=1)
    U, d, Vt = np.linalg.svd(Z, full_matrices=False)
    variances = d ** 2 / (len(X) - 1)
    return {"scores": U * d, "loadings": Vt.T, "variances": variances, "share": variances / variances.sum()}

# %%
n_samples, n_genes = 40, 300
patient = np.repeat([0, 1], 20)
batch = np.tile([0, 1], 20)
levels = rng.normal(8, 2, n_genes)
X = levels + rng.normal(0, 1, (n_samples, n_genes))
X[:, :15] += 1.5 * patient[:, None]
X[:, 15:30] -= 1.5 * patient[:, None]
X[:, 30:50] += 1.5 * batch[:, None]

result = decompose.pca(X)

def score_plot(ax, result, title):
    """PC1 against PC2: colour shows the group, shape the batch."""
    for p, colour, group in [(0, "blue", "control"), (1, "red", "patient")]:
        for b, marker in [(0, "o"), (1, "^")]:
            chosen = (patient == p) & (batch == b)
            ax.scatter(result["scores"][chosen, 0], result["scores"][chosen, 1], s=30, marker=marker,
                       color=plots.PALETTE[colour], label=f"{group}, batch {b + 1}")
    ax.set_xlabel(f"PC1 ({result['share'][0]:.0%} of the variance)")
    ax.set_ylabel(f"PC2 ({result['share'][1]:.0%})")
    ax.set_title(title)

fig, ax = plt.subplots(figsize=(6.5, 4.6))
score_plot(ax, result, "40 samples, 300 genes, one picture")
ax.legend(fontsize=8, loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "scores")
from_covariance = np.linalg.eigvalsh(np.cov(X, rowvar=False))[::-1]
course.show_table(pd.DataFrame({"variance (from the SVD)": result["variances"][:3], "eigenvalue of the covariance matrix": from_covariance[:3],
                                "share": result["share"][:3]}, index=["PC1", "PC2", "PC3"]), digits=3)

# %% [markdown]
# **What you see.** PC1 (left to right) separates patients from controls. PC2
# (bottom to top) separates the batches. PCA was told about neither. The SVD and the covariance matrix give the same variances, as in
# Module 16.
#
# PC1 holds less than a tenth of the variance. Is that bad? No. Most of the 300
# genes are pure noise here, and noise spreads over all components. A small share
# can be a clear signal, and a large share can be a nuisance. The share says how
# *big* a pattern is, not how *important*.

# %% [markdown]
# ### Example 1: The share of variance by hand
#
# **Goal.** A small table has the singular values 6, 3 and 2. What share of the
# variance does each component hold?

# %%
small_d = np.array([6, 3, 2])
print("squares:", small_d ** 2, " total:", np.sum(small_d ** 2))
print("shares: ", np.round(small_d ** 2 / np.sum(small_d ** 2), 3))

# %% [markdown]
# **What you see.** 36, 9 and 4 out of 49: about 73%, 18% and 8%.
#
# **Why.** Variances go with the *square* of the singular values. The $n - 1$ is
# the same for all and cancels.

# %% [markdown]
# ### Example 2: Which genes make PC1?
#
# **Goal.** Find the 10 genes with the largest loadings on PC1, whatever their
# sign.

# %%
top = np.argsort(-np.abs(result["loadings"][:, 0]))[:10]
print("top genes of PC1:", np.sort(top))
print("how many are patient genes (0 to 29):", np.sum(top < 30))

# %% [markdown]
# **What you see.** They come from the block that differs in patients.
#
# **Why.** Scores tell you *which samples* differ, loadings tell you *in which
# genes*. A component without its loadings is an axis without a name.

# %% [markdown]
# ## 3. Centre always, scale with a reason
#
# `pca` subtracts each gene's mean first. What if we forget? And it can divide
# each gene by its standard deviation, which gives the PCA of the [correlation](../../../docs/terms/correlation.md)
# matrix instead of the covariance matrix (eq. (17.4)):
#
# $$\text{PCA of the correlations} = \text{PCA of the covariances, after every gene was given SD 1}$$
#
# To see when this matters we damage the table a little. Five of the noise genes
# (50 to 54) are reported in another unit, so their numbers are 20 times larger.

# %%
def without_centring(X):
    """The same calculation, but the means stay in."""
    U, d, Vt = np.linalg.svd(X, full_matrices=False)
    return {"scores": U * d, "loadings": Vt.T, "share": d ** 2 / np.sum(d ** 2)}

other_unit = X.copy()
other_unit[:, 50:55] *= 20
versions = [("not centred", without_centring(X)), ("centred, one unit differs", decompose.pca(other_unit)),
            ("centred and scaled, one unit differs", decompose.pca(other_unit, scale=True))]
fig, axes = plt.subplots(2, 3, figsize=(14, 7))
for column, (name, version) in enumerate(versions):
    score_plot(axes[0, column], version, name)
    colours = [plots.PALETTE["red"] if j < 30 else plots.PALETTE["orange"] if 50 <= j < 55 else plots.PALETTE["light"] for j in range(n_genes)]
    axes[1, column].bar(range(n_genes), np.abs(version["loadings"][:, 0]), width=1.0, color=colours)
    axes[1, column].set_xlabel("gene (red: patient genes, orange: other unit)")
    axes[1, column].set_ylabel("size of the loading on PC1")
course.show(fig, "centre_and_scale")

# %% [markdown]
# **What you see.**
#
# - **Not centred:** PC1 holds nearly all of the sum of squares and does not
#   separate the patients. Every gene has a loading. PC1 only says "genes have an
#   average level", which we knew.
# - **One unit differs, not scaled:** PC1 is made of orange genes. They have no
#   biology in them. They won because their numbers are large.
# - **Scaled:** the unit no longer matters, and the patient genes are back.
#
# So centre always. Scale when the columns have different units, for example
# blood pressure next to a hormone level. When all columns have the same unit, as
# in log expression, both choices make sense and answer different questions:
# without scaling, genes that vary more count more; with scaling, every gene has
# one vote, noisy genes included. Say in your report which one you used.

# %% [markdown]
# ## 4. How many components are more than noise?
#
# PCA always returns components, also from pure noise. And the first one of
# pure noise is always the largest. So how large must a variance be before we
# believe it?
#
# **Ask the data.** Shuffle each gene on its own, across the samples. Every gene
# keeps its values, but nothing links the genes any more. The PCA of the
# shuffled table shows what noise can do. Repeat this, and keep the components
# whose variance beats 95% of the shuffled ones. This is **parallel analysis**.
# Buja and Eyuboglu (1992) describe this version with shuffling, and show that
# it takes account of the luck of a small sample.
#
# **Ask theory.** For pure noise with $n$ samples and $p$ genes, all scaled to
# SD 1, the largest variance comes out near the **Marchenko-Pastur edge**
# (eq. (17.5)):
#
# $$\lambda_+ = \big(1 + \sqrt{p/n}\,\big)^2$$

# %%
# Saved in the course library as biostat/decompose.py
def parallel_analysis(X, rng, n_shuffles=50, level=0.95):
    """How many components of the scaled table beat shuffled data?

    Returns the observed variances, the threshold for each component and the
    number of leading components above their threshold.
    """
    observed = pca(X, scale=True)["variances"]
    shuffled = [pca(rng.permuted(X, axis=0), scale=True)["variances"] for _ in range(n_shuffles)]
    threshold = np.quantile(shuffled, level, axis=0)
    above = observed > threshold
    n_keep = len(above) if above.all() else int(np.argmin(above))       # position of the first failure
    return observed, threshold, n_keep

# %%
observed, threshold, n_keep = decompose.parallel_analysis(X, rng)
edge = (1 + np.sqrt(n_genes / n_samples)) ** 2
fig, ax = plt.subplots(figsize=(7.5, 4))
components = np.arange(1, 16)
ax.plot(components, observed[:15], "o-", color=plots.PALETTE["blue"], label="our table")
ax.plot(components, threshold[:15], "s--", color=plots.PALETTE["grey"], label="95% of the shuffled tables stay below")
ax.axhline(edge, color=plots.PALETTE["red"], linestyle=":", label=f"Marchenko-Pastur edge, {edge:.1f}")
ax.set_xlabel("component")
ax.set_ylabel("variance")
ax.set_title(f"{n_keep} components are more than noise")
ax.legend(fontsize=8)
course.show(fig, "parallel_analysis")

# %% [markdown]
# **What you see.** Two components rise above the shuffled tables: the patients
# and the batch, exactly what we put in. From the third on, our table looks like
# a shuffled one. The theoretical edge gives the same answer with one line of
# arithmetic.
#
# `rng.permuted(X, axis=0)` shuffles every column separately.
#
# ### Real, but invisible
#
# Does "below the line" mean "nothing there"? No. We repeat the study with
# smaller and smaller patient differences, and look at how well PC1 matches the
# patient label. The match is the squared correlation, between 0 and 1. We do
# this for 40 samples and for 160.

# %%
shifts = np.arange(0, 2.01, 0.2)

def match_with_label(n, shift, n_repeats=20):
    """Squared correlation of PC1 with the patient label, in repeated studies."""
    label = np.repeat([0, 1], n // 2)
    matches = []
    for _ in range(n_repeats):
        table = rng.normal(0, 1, (n, n_genes))
        table[:, :30] += shift * label[:, None]
        matches.append(np.corrcoef(decompose.pca(table)["scores"][:, 0], label)[0, 1] ** 2)
    return np.array(matches)

fig, ax = plt.subplots(figsize=(7.5, 4))
for n, colour in [(40, "blue"), (160, "orange")]:
    matches = np.array([match_with_label(n, shift) for shift in shifts])
    ax.plot(np.repeat(shifts, 20), matches.ravel(), ".", color=plots.PALETTE[colour], alpha=0.25)
    ax.plot(shifts, matches.mean(axis=1), "o-", color=plots.PALETTE[colour], label=f"{n} samples")
ax.set_xlabel("true difference in 30 of the 300 genes (in SDs)")
ax.set_ylabel("squared correlation of PC1 with the label")
ax.set_title("Below a threshold PC1 sees nothing, above it nearly everything")
ax.legend(fontsize=8)
course.show(fig, "threshold")

# %% [markdown]
# **What you see.** The curve does not rise evenly. It lies near 0, then climbs
# steeply. With 160 samples it climbs earlier. A real difference in 30 genes can
# be completely absent from PC1.
#
# Patterson et al. (2006) describe this for genetic data and call it a "phase
# change": below a threshold, a difference between two populations is
# essentially undetectable, and a little above it, detection is easy. The
# threshold depends on the size of the dataset.
#
# So **"we saw no separation in the PCA" does not show that groups are equal.**
# A test gene by gene (Module 08) can find what PCA misses, because it knows
# the labels.

# %% [markdown]
# ## 5. What does a component mean?
#
# A component is an axis without a name. To name it, compare its scores with
# everything you know about the samples: group, batch, age, sex, date. For a
# variable $w$ the measure is the squared correlation with the scores
# $\mathbf z_j$ of component $j$ (eq. (17.6)):
#
# $$R^2_{j,w} = \operatorname{cor}^2(\mathbf z_j, w)$$
#
# (For a variable with more than two groups, take the $R^2$ of a one-way [ANOVA](../../../docs/terms/anova.md),
# Module 12.) We add an age that has nothing to do with the genes.

# %%
known = {"patient": patient, "batch": batch, "age": rng.normal(50, 10, n_samples)}
r_squared = np.array([[np.corrcoef(result["scores"][:, j], w)[0, 1] ** 2 for j in range(5)] for w in known.values()])
fig, ax = plt.subplots(figsize=(7, 2.8))
plots.heatmap(ax, r_squared, list(known), [f"PC{j + 1}" for j in range(5)], cmap="Reds", vmin=0, vmax=1, annotate=True,
              title="Squared correlation of each component with what we know")
course.show(fig, "naming_components")

# %% [markdown]
# **What you see.** PC1 is the patients, PC2 is the batch, and age explains
# little of any component. Make this table for every variable you recorded, the
# technical ones above all. Leek et al. (2010) looked at published
# high-throughput studies and found batch effects to be widespread. Module 19
# deals with what to do then.

# %% [markdown]
# ### Example 3: Genes draw a map
#
# **Goal.** Take 300 people who live on a map, twice as wide as it is high. At
# each of 1,500 places in the genome, the frequency of a variant changes slowly
# across the map, in a random direction. Give PCA only the [genotypes](../../../docs/terms/genotype.md) (0, 1 or 2
# copies of the variant), not the homes. What do PC1 and PC2 show?

# %%
east = rng.uniform(0, 2, 300)
north = rng.uniform(0, 1, 300)
direction = rng.uniform(0, 2 * np.pi, 1500)
frequency = 0.5 + 0.2 * (np.outer(east - 1, np.cos(direction)) + np.outer(north - 0.5, np.sin(direction)))
genotypes = rng.binomial(2, frequency)
genetic = decompose.pca(genotypes)

home_colour = np.column_stack([east / 2, 0.35 + 0 * east, north])           # red grows to the east, blue to the north
fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
axes[0].scatter(east, north, c=home_colour, s=18)
axes[0].set_xlabel("east")
axes[0].set_ylabel("north")
axes[0].set_title("Where people live")
axes[1].scatter(genetic["scores"][:, 0], genetic["scores"][:, 1], c=home_colour, s=18)
axes[1].set_xlabel("PC1 of the genotypes")
axes[1].set_ylabel("PC2")
axes[1].set_title("What PCA draws from the genotypes")
course.show(fig, "genes_draw_a_map")
print(f"squared correlation: PC1 with east {np.corrcoef(genetic['scores'][:, 0], east)[0, 1] ** 2:.2f}, "
      f"PC2 with north {np.corrcoef(genetic['scores'][:, 1], north)[0, 1] ** 2:.2f}")

# %% [markdown]
# **What you see.** The colours keep their order: PCA has redrawn the map. It may
# be mirrored, because the sign of a component is free.
#
# **Why.** People who live close together share similar variant frequencies.
# This is our simulation, but it happens in real data. Novembre et al. (2008)
# found that the first two components of European genotypes look much like a map
# of Europe. In a genetic study such components are used as [covariates](../../../docs/terms/covariate.md), so
# that ancestry is not mistaken for disease (Module 24).

# %% [markdown]
# ## 6. A separation that means nothing
#
# A common figure in papers: the authors select the genes that differ most between
# two groups, run a PCA on those genes, and the groups separate beautifully. Is
# that evidence?
#
# We try it on pure noise. There are 40 samples, 2,000 genes, no groups at all.
# We hand out the labels "A" and "B" at random, pick the 20 genes with the
# largest [t statistic](../../../docs/terms/t-test.md) between them, and run PCA.

# %%
noise = rng.normal(0, 1, (40, 2000))
label = np.repeat([0, 1], 20)
t_values = stats.ttest_ind(noise[label == 0], noise[label == 1]).statistic
selected = noise[:, np.argsort(-np.abs(t_values))[:20]]

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for ax, data, title in [(axes[0], noise, "all 2,000 genes"), (axes[1], selected, "the 20 genes chosen with the labels")]:
    scores = decompose.pca(data)["scores"]
    for value, colour, name in [(0, "blue", "label A"), (1, "red", "label B")]:
        ax.scatter(scores[label == value, 0], scores[label == value, 1], s=28, color=plots.PALETTE[colour], label=name)
    match = np.corrcoef(scores[:, 0], label)[0, 1] ** 2
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")
    ax.set_title(f"{title}: match with PC1 {match:.2f}")
    ax.legend(fontsize=8)
course.show(fig, "circular_selection")

# %% [markdown]
# **What you see.** With all genes the labels are mixed, as they should be. With
# the selected genes they separate, and there is still nothing there. The labels
# were used to choose the genes, so the picture can only agree with the labels.
# This is **circular**.
#
# The honest order is the other way round: run the PCA on all genes, or on genes
# chosen without looking at the labels (for example the most variable ones), and
# only then colour the points. Module 18 meets the same trap in [clustering](../../../docs/terms/clustering.md) and
# Module 31 in prediction.

# %% [markdown]
# ## 7. Reading a PCA plot
#
# | You see | It can mean | Do this |
# |---|---|---|
# | groups separate | biology, or batch, or chosen genes | the $R^2$ table; ask how genes were chosen |
# | groups do not separate | no difference, or one below the threshold | a test per gene, with labels |
# | one point far away | a bad sample, or a special one | look at its quality measures before removing it |
# | PC1 has a small share | many noisy genes | parallel analysis |
# | PC1 has a huge share | one strong pattern, a forgotten centring, or one unit that dominates | look at the loadings |
#
# In a short guide to the method, Lever et al. (2017) put the limit into one
# sentence: PCA helps you interpret your data, but it will not always find the
# important patterns.
#
# ## What to take away
#
# 1. PC1 is the direction in which the samples differ most. It is the first
#    eigenvector of the covariance matrix.
# 2. Scores are about samples, loadings are about genes. Show the share of
#    variance on both axes.
# 3. Centre always. Scale when units differ, and say so.
# 4. PCA returns components even from noise. Compare them with shuffled data.
# 5. No separation is not proof of no difference.
# 6. Name components with a table of $R^2$, batch included.
# 7. Never choose genes with the labels and then show that the labels separate.
#
# ## Sources
#
# - Buja A, Eyuboglu N (1992). Remarks on parallel analysis. *Multivariate Behavioral Research* 27(4):509-540. [doi](https://doi.org/10.1207/s15327906mbr2704_2)
# - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
# - Lever J, Krzywinski M, Altman N (2017). Principal component analysis. *Nature Methods* 14:641-642. [doi](https://doi.org/10.1038/nmeth.4346)
# - Novembre J, et al. (2008). Genes mirror geography within Europe. *Nature* 456:98-101. [doi](https://doi.org/10.1038/nature07331)
# - Patterson N, Price AL, Reich D (2006). Population structure and eigenanalysis. *PLoS Genetics* 2(12):e190. [doi](https://doi.org/10.1371/journal.pgen.0020190)
#
# **Next:** [Module 18 Distances and clustering](18_distances_and_clustering.ipynb).
