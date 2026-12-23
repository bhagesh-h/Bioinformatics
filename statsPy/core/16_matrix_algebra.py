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
# # Module 16: Matrix algebra for statistics
#
# **Curriculum link:** Topic 16, equations (16.1)-(16.11)
# ([Topic 16](../../../docs/topics/topic-16-matrix-algebra-for-high-dimensional-biology.md))
# **Assumes:** `F7`, `11`.
# **Reading order:** step 28 of 74, about 120 minutes.
#
# **Next:** [Module 17 PCA](17_pca.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** F7 introduced vectors and matrices as a way to do many
# calculations at once. Module 11 used them to fit a [linear model](../../../docs/terms/linear-regression.md) with several
# predictors, and Module 10 measured how two genes move together.
#
# From here on we meet tables with thousands of genes and only a few samples.
# Looking at one gene, or one pair of genes, at a time is no longer enough. We
# need to ask questions about the whole table: which patterns does it contain?
# Which questions can it not answer at all? This module gives you five tools
# for that, and each one starts from a picture. [PCA](../../../docs/terms/principal-component-analysis.md) (17), [clustering](../../../docs/terms/clustering.md)
# (18) and batch correction (19) are built from them.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a gene as an arrow; correlation is an angle, eq. (16.1) | `a @ b`, `np.linalg.norm` |
# | regression is a shadow, eq. (16.2) | |
# | centring and covariance for all genes at once, eqs. (16.3)-(16.4) | `X.T @ X` |
# | eigenvectors: directions that are only stretched | `np.linalg.eigh` |
# | rank: designs that cannot answer the question, eq. (16.5) | `np.linalg.matrix_rank` |
# | the SVD: a table as a sum of simple patterns, eqs. (16.6)-(16.8) | `np.linalg.svd` |
# | shaky answers: condition number and pseudoinverse, eqs. (16.9)-(16.10) | `np.linalg.cond`, `np.linalg.pinv` |
# | why degrees of freedom are ranks, eq. (16.11) | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import time                              # time: how long a calculation takes
import warnings                          # warnings: catch and print warning messages
import numpy as np                       # numpy: arrays, matrices, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: the chi-square distribution
import statsmodels.formula.api as smf    # statsmodels: a standard regression, for comparison
import course                            # course helpers: course.show(), course.show_table()
from biostat import models, plots        # course library

course.setup("16_matrix_algebra")
rng = np.random.default_rng(16)

# %% [markdown]
# ## 1. A gene is an arrow, and correlation is an angle
#
# We measure a gene in 40 samples. That gives 40 numbers, a **vector**. Three
# numbers can be drawn as an arrow in a room, with one direction in the room
# for each number. Forty numbers are an arrow in a space with 40 directions.
# Nobody can picture that space, but two arrows always lie in one flat plane,
# and a plane we can draw.
#
# Two facts about arrows are all we need (eq. (16.1)):
#
# $$\mathbf a^\top\mathbf b = \sum_k a_k b_k = \|\mathbf a\|\,\|\mathbf b\|\cos\theta, \qquad \|\mathbf a\| = \sqrt{\mathbf a^\top\mathbf a}$$
#
# Here $a_k$ and $b_k$ are the values of the two genes in sample $k$,
# $\mathbf a^\top\mathbf b$ is their **inner product** (multiply sample by
# sample, then add), $\|\mathbf a\|$ is the length of the arrow and $\theta$
# (theta) the angle between the arrows.
#
# First we subtract from each gene its own mean, so an arrow shows only how the
# gene *varies*. We take one gene A and three others: B follows A, C has
# nothing to do with A, and D goes the other way.

# %%
def centred(values):
    """The values minus their mean."""
    return values - values.mean()

n_samples = 40
gene_a = centred(rng.normal(0, 1, n_samples))
others = {"B follows A": centred(0.9 * gene_a + rng.normal(0, 0.4, n_samples)),
          "C is unrelated": centred(rng.normal(0, 1, n_samples)),
          "D goes the other way": centred(-0.8 * gene_a + rng.normal(0, 0.6, n_samples))}

def cosine(a, b):
    return a @ b / (np.linalg.norm(a) * np.linalg.norm(b))      # eq. (16.1), solved for the cosine

def draw_arrow(ax, x, y, colour, label):
    ax.annotate("", xy=(x, y), xytext=(0, 0), arrowprops={"arrowstyle": "-|>", "color": colour, "linewidth": 2.5})
    ax.plot([], [], color=colour, linewidth=2.5, label=label)

fig, axes = plt.subplots(2, 3, figsize=(12, 6.4))
rows = []
for column, (name, gene) in enumerate(others.items()):
    angle = np.arccos(cosine(gene_a, gene))
    axes[0, column].scatter(gene_a, gene, s=14, color=plots.PALETTE["blue"])
    axes[0, column].set_xlabel("gene A (centred)")
    axes[0, column].set_ylabel("other gene (centred)")
    axes[0, column].set_title(name)
    flat = axes[1, column]
    draw_arrow(flat, np.linalg.norm(gene_a), 0, plots.PALETTE["blue"], "gene A")
    draw_arrow(flat, np.linalg.norm(gene) * np.cos(angle), np.linalg.norm(gene) * np.sin(angle), plots.PALETTE["red"], "other gene")
    flat.set_xlim(-8, 8)
    flat.set_ylim(-1, 9)
    flat.set_aspect("equal")
    flat.set_title(f"angle {np.degrees(angle):.0f} degrees")
    flat.legend(fontsize=8, loc="upper left")
    rows.append({"pair": name, "angle (degrees)": np.degrees(angle), "cosine of the angle": np.cos(angle),
                 "correlation": np.corrcoef(gene_a, gene)[0, 1]})
course.show(fig, "arrows")
course.show_table(pd.DataFrame(rows), digits=3)

# %% [markdown]
# **What you see.** The top row shows the usual [scatter plots](../../../docs/terms/scatter-plot.md), the bottom row
# the same genes as arrows. Genes that rise together point the same way. Genes
# with nothing in common stand at about a right angle. Genes that go opposite
# ways point apart. The last two columns of the table are equal: **the
# [correlation](../../../docs/terms/correlation.md) of two genes is the cosine of the angle between their centred
# arrows.**
#
# `a @ b` is the inner product and `np.linalg.norm` the length.

# %% [markdown]
# ## 2. Regression is a shadow
#
# Now predict gene B from gene A. We may only use multiples of A, that is, points
# on the line along A's arrow. Which point is closest to B? Shine a light
# straight down on that line. The shadow of B is the answer. It is called the
# **projection** of $\mathbf y$ onto $\mathbf x$ (eq. (16.2)):
#
# $$\mathrm{proj}_{\mathbf x}(\mathbf y) = \hat b\,\mathbf x, \qquad \hat b = \frac{\mathbf x^\top\mathbf y}{\mathbf x^\top\mathbf x}$$
#
# where $\hat b$ says how many times $\mathbf x$ we need. What is left over,
# $\mathbf y - \hat b\,\mathbf x$, is the [residual](../../../docs/terms/residual.md).

# %%
gene_b = others["B follows A"]
multiple = gene_a @ gene_b / (gene_a @ gene_a)
shadow = multiple * gene_a
residual = gene_b - shadow

angle = np.arccos(cosine(gene_a, gene_b))
length_b, length_shadow = np.linalg.norm(gene_b), np.linalg.norm(shadow)
fig, ax = plt.subplots(figsize=(7, 3.6))
draw_arrow(ax, np.linalg.norm(gene_a), 0, plots.PALETTE["blue"], "gene A")
draw_arrow(ax, length_b * np.cos(angle), length_b * np.sin(angle), plots.PALETTE["red"], "gene B")
ax.plot([0, length_shadow], [-0.12, -0.12], color=plots.PALETTE["orange"], linewidth=5, label="shadow of B: the fitted values")
ax.plot([length_shadow, length_shadow], [0, length_b * np.sin(angle)], color="black", linestyle="--", label="residual")
ax.set_xlim(-0.3, 1.5 * np.linalg.norm(gene_a))
ax.set_aspect("equal")
ax.set_title("The residual meets the line at a right angle")
ax.legend(fontsize=8, loc="center right")
course.show(fig, "shadow")

line = models.LinearModel(np.column_stack([np.ones(n_samples), gene_a]), gene_b, ["intercept", "gene A"])
print(f"multiple of A: {multiple:.4f};  regression slope: {line.coef[1]:.4f}")
print(f"A @ residual: {gene_a @ residual:.1e}")
print(f"squared lengths: shadow {shadow @ shadow:.3f} + residual {residual @ residual:.3f} = B {gene_b @ gene_b:.3f}")
print(f"shadow's share: {shadow @ shadow / (gene_b @ gene_b):.4f};  R squared: {line.r_squared():.4f}")

# %% [markdown]
# **What you see.** Four things you already know turn out to be one picture.
#
# - The multiple of A is the regression slope of Module 11.
# - A and the residual are at a right angle, because their inner product is 0
#   (the tiny number is rounding error). Nothing that A could explain is left in
#   the residual.
# - The triangle has a right angle, so the squared lengths add up. These are the
#   sums of squares of [ANOVA](../../../docs/terms/anova.md) (Module 12).
# - The shadow's share of the squared length is $R^2$.
#
# With several predictors nothing changes. The line becomes a flat sheet that
# contains all combinations of the predictors, and the fitted values are the
# shadow on that sheet.

# %% [markdown]
# ## 3. All genes at once: centring and covariance
#
# Put the genes side by side as columns and you have a matrix $\mathbf X$ with
# $n$ rows (samples) and $p$ columns (genes). One product now does all pairs.
# With $\tilde{\mathbf X}$ the table after each gene lost its mean (eqs.
# (16.3)-(16.4)):
#
# $$\tilde{\mathbf X} = \mathbf C\mathbf X, \quad \mathbf C = \mathbf I_n - \tfrac1n\mathbf 1_n\mathbf 1_n^\top, \qquad \mathbf S = \tfrac{1}{n-1}\tilde{\mathbf X}^\top\tilde{\mathbf X}$$
#
# where $\mathbf I_n$ is the identity matrix (1 on the diagonal, 0 elsewhere)
# and $\mathbf 1_n$ a column of $n$ ones. $\mathbf C$ is the **centring matrix**:
# multiplying by it subtracts the mean. $\mathbf S$ is the
# **[covariance](../../../docs/terms/covariance.md) matrix**. Its entry in row $j$ and column $k$ is the inner
# product of genes $j$ and $k$, divided by $n - 1$.

# %%
X = 5 + np.column_stack([gene_a] + list(others.values()))        # four genes, each around 5
gene_names = ["A", "B", "C", "D"]
C = np.eye(n_samples) - np.ones((n_samples, n_samples)) / n_samples
X_centred = C @ X
S = X_centred.T @ X_centred / (n_samples - 1)
print("same as np.cov:", np.allclose(S, np.cov(X, rowvar=False)))

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
plots.heatmap(axes[0], X_centred.T, row_labels=gene_names, vmin=-2.5, vmax=2.5, title="Centred table (turned, samples left to right)")
plots.heatmap(axes[1], S, gene_names, gene_names, vmin=-1.2, vmax=1.2, annotate=True, title="Covariance matrix: every pair at once")
course.show(fig, "covariance")

# %% [markdown]
# **What you see.** The diagonal holds the [variances](../../../docs/terms/variance.md). A and B share a positive
# covariance, A and D a negative one, and C is close to 0 with all of them. The
# matrix is a mirror image of itself, because the pair (A, B) is the same as
# (B, A).

# %% [markdown]
# ### Example 1: The centring matrix by hand
#
# **Goal.** Three samples have the values 2, 4 and 9. Multiply them by the
# centring matrix. Then centre a second time.

# %%
C3 = np.eye(3) - np.ones((3, 3)) / 3
once = C3 @ np.array([2, 4, 9])
print(np.round(C3, 2))
print("centred once: ", np.round(once, 6) + 0.0)
print("centred twice:", np.round(C3 @ once, 6) + 0.0)
print("rank of C:", np.linalg.matrix_rank(C3))

# %% [markdown]
# **What you see.** The result is -3, -1, 4: each value minus the mean of 5.
# Centring again changes nothing.
#
# **Why.** Row 1 of the matrix says "two thirds of value 1, minus one third of
# each of the others", which is value 1 minus the mean. Centring is itself a
# shadow: it removes the direction "all samples equal". What stays has only
# $n - 1 = 2$ free directions, and that number is called the **rank**. It is the
# reason why a variance is divided by $n - 1$. Section 8 returns to this.

# %% [markdown]
# ## 4. Eigenvectors: the directions of the cloud
#
# A covariance matrix describes a cloud of points. In which direction is the
# cloud longest? To find out, multiply arrows by $\mathbf S$. Most arrows come
# out turned. A few special ones keep their direction and are only stretched:
#
# $$\mathbf S\,\mathbf v = \lambda\,\mathbf v$$
#
# Such a $\mathbf v$ is an **[eigenvector](../../../docs/terms/eigenvalue-and-singular-value.md)** of $\mathbf S$ and the stretch
# $\lambda$ (lambda) its **eigenvalue**. For a covariance matrix the eigenvector
# with the largest $\lambda$ is the longest direction of the cloud, and $\lambda$
# is the variance along it.

# %%
S2 = np.array([[1.5, 0.9], [0.9, 1.0]])
cloud = rng.multivariate_normal([0, 0], S2, 400)
eigenvalues, eigenvectors = np.linalg.eigh(S2)                   # smallest eigenvalue first

fig, axes = plt.subplots(1, 2, figsize=(10, 4.6))
for turn in np.linspace(0, 2 * np.pi, 16, endpoint=False):
    before = np.array([np.cos(turn), np.sin(turn)])
    after = S2 @ before
    axes[0].plot(*np.column_stack([[0, 0], after]), color=plots.PALETTE["light"], linewidth=1)
    axes[0].plot(*np.column_stack([before, after]), color=plots.PALETTE["grey"], linestyle=":", linewidth=1)
    axes[0].scatter(*before, color=plots.PALETTE["blue"], s=18)
    axes[0].scatter(*after, color=plots.PALETTE["orange"], s=18)
axes[0].set_title("Blue: arrow tips before, orange: after times S")
axes[1].scatter(cloud[:, 0], cloud[:, 1], s=6, color=plots.PALETTE["light"])
axes[1].set_title("The red lines are the axes of the cloud")
for ax in axes:
    for value, vector in zip(eigenvalues, eigenvectors.T):
        reach = value if ax is axes[0] else 2 * np.sqrt(value)   # stretch; or 2 SDs of the cloud
        ax.plot([-reach * vector[0], reach * vector[0]], [-reach * vector[1], reach * vector[1]], color=plots.PALETTE["red"], linewidth=2.5)
    ax.set_xlabel("gene 1")
    ax.set_ylabel("gene 2")
    ax.set_aspect("equal")
course.show(fig, "eigenvectors")
longest = eigenvectors[:, 1]
print("S times v:     ", np.round(S2 @ longest, 3))
print("lambda times v:", np.round(eigenvalues[1] * longest, 3))
print(f"eigenvalues {eigenvalues[1]:.2f} and {eigenvalues[0]:.2f};  variance of the cloud along v: {np.var(cloud @ longest, ddof=1):.2f}")

# %% [markdown]
# **What you see.** Left: the dotted lines join each arrow tip before and after.
# The circle becomes an ellipse. Along the two red lines the tips move straight
# outwards or inwards, everywhere else they also turn. Right: the same two
# directions are the long and the short axis of the cloud. They stand at a right
# angle, as they always do for a covariance matrix.
#
# `np.linalg.eigh` returns the eigenvalues from small to large and the
# eigenvectors as columns.

# %% [markdown]
# ### Many genes, few samples
#
# With 1,000 genes $\mathbf S$ has a million entries. If we have only 8 samples,
# there is a shortcut. Multiply the table with itself the other way round
# (eq. (16.4)):
#
# $$\mathbf K = \tilde{\mathbf X}\tilde{\mathbf X}^\top \quad (n\times n), \qquad \text{next to} \qquad (n-1)\,\mathbf S = \tilde{\mathbf X}^\top\tilde{\mathbf X} \quad (p\times p)$$
#
# $\mathbf K$ is the **Gram matrix**. It compares samples instead of genes and
# has only 8 rows. The two matrices have the same non-zero eigenvalues.

# %%
wide = rng.normal(0, 1, (8, 1000))
wide = wide - wide.mean(axis=0)

start = time.perf_counter()
from_genes = np.linalg.eigvalsh(wide.T @ wide)[::-1]             # 1000 x 1000, largest first
seconds_genes = time.perf_counter() - start
start = time.perf_counter()
from_samples = np.linalg.eigvalsh(wide @ wide.T)[::-1]           # 8 x 8
seconds_samples = time.perf_counter() - start

print("7 largest, gene by gene:    ", np.round(from_genes[:7], 1))
print("7 largest, sample by sample:", np.round(from_samples[:7], 1))
print("eigenvalues of the gene matrix above 0:", np.sum(from_genes > 1e-6), "of", len(from_genes))
print("the small matrix was faster:", seconds_samples < seconds_genes)

# %% [markdown]
# **What you see.** The same seven numbers. Eight centred samples have only seven
# free directions, so the other 993 eigenvalues of the gene matrix are zero.
#
# This has a good and a bad side. Good: work with the small matrix and lose
# nothing. Bad: in 993 directions the data claim that there is no variation at
# all. That is not true of the genes, we just have too few samples to see it.
# For this reason Schafer and Strimmer (2005) call the usual covariance estimate
# ill-suited to data with few samples and many genes, and pull it towards a
# simpler matrix ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)).

# %% [markdown]
# ## 5. Rank: questions the data cannot answer
#
# The **rank** of a matrix is the number of columns that bring something new.
# A column that can be built from the others does not count. The rank cannot be
# larger than the number of rows or of columns (eq. (16.5)):
#
# $$\operatorname{rank}(\mathbf X) \le \min(n, p)$$
#
# This matters for the design of an experiment. Suppose all controls were
# processed on Monday and all treated samples on Tuesday. The column "treated"
# and the column "Tuesday" are then the same column. Compare this with a
# design where each day has both kinds. In both we simulate a treatment effect of
# 1 and a day effect of 1, and ask how well *every possible pair* of effects fits.

# %%
treated = np.repeat([0.0, 1.0], 8)
days = {"treated = Tuesday": treated, "both on each day": np.tile([0.0, 1.0], 8)}
effects = np.linspace(-2, 4, 121)
treatment_grid, day_grid = np.meshgrid(effects, effects)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
for ax, (name, tuesday) in zip(axes, days.items()):
    y = 5 + 1 * treated + 1 * tuesday + rng.normal(0, 0.5, 16)
    design = np.column_stack([np.ones(16), treated, tuesday])
    # residual sum of squares for every pair of effects, each with its best intercept
    left = y[:, None, None] - treated[:, None, None] * treatment_grid - tuesday[:, None, None] * day_grid
    rss = np.sum((left - left.mean(axis=0)) ** 2, axis=0)
    picture = ax.contourf(treatment_grid, day_grid, rss - rss.min(), levels=[0, 0.5, 1, 2, 4, 8, 16, 32, 200], cmap="viridis_r",
                          norm=plt.matplotlib.colors.PowerNorm(0.35))
    ax.plot(1, 1, "o", color=plots.PALETTE["red"], markersize=9)
    ax.set_xlabel("treatment effect")
    ax.set_ylabel("day effect")
    ax.set_title(f"{name}: rank {np.linalg.matrix_rank(design)} of 3")
course.show(fig, "rank_valley")

# %% [markdown]
# **What you see.** Yellow means "fits well", and the red dot is the truth. When
# each day has both kinds, there is one best place, close to the truth. When
# treatment and day are the same column, there is a long valley: 1 and 1 fit
# exactly as well as 2 and 0, or 0 and 2, or 4 and -2. The data only know the
# *sum*. We say the treatment effect is **not identifiable**.
#
# No statistical method can choose a point in the valley. Only a better design
# can. Leek et al. (2010) describe how often this goes wrong in practice: batch
# effects are widespread, and they are most harmful when they go together with
# the outcome you study.

# %% [markdown]
# ## 6. The SVD: a table as a sum of simple patterns
#
# The most useful tool of this module is the **[singular value
# decomposition](../../../docs/terms/eigenvalue-and-singular-value.md)**, SVD for short. It splits *any* table into layers. Each
# layer is simple: one pattern over the samples, times one weight per gene, times
# a strength (eqs. (16.6)-(16.7)):
#
# $$\mathbf X = \mathbf U\mathbf D\mathbf V^\top = d_1\mathbf u_1\mathbf v_1^\top + d_2\mathbf u_2\mathbf v_2^\top + \dots$$
#
# | Symbol | What it is |
# |---|---|
# | $\mathbf u_j$, a column of $\mathbf U$ | pattern $j$ over the samples |
# | $\mathbf v_j$, a column of $\mathbf V$ | the weight of each gene in pattern $j$ |
# | $d_j$, on the diagonal of $\mathbf D$ | the **singular value**: the strength of layer $j$, largest first |
#
# All patterns have length 1 and stand at right angles to each other. The SVD and
# section 4 are close relatives: the $\mathbf v_j$ are the eigenvectors of
# $\mathbf X^\top\mathbf X$, and its eigenvalues are $d_j^2$.
#
# Alter et al. (2000) used the SVD on yeast genes measured through the cell
# cycle, and got patterns that rise and fall with the cycle. We build a small
# imitation, so that we know what is inside: 24 samples, one per hour, and 60
# genes. Two patterns are hidden, a wave with a period of 12 hours and a slow
# rise. Every gene follows them with its own random weights, plus noise.

# %%
# Saved in the course library as biostat/decompose.py
def low_rank(X, k):
    """The best approximation of X by k layers (eq. (16.8)).

    Returns the approximation and all singular values of X.
    """
    U, d, Vt = np.linalg.svd(X, full_matrices=False)
    return U[:, :k] @ np.diag(d[:k]) @ Vt[:k], d

# %%
hours = np.arange(24)
wave = np.cos(2 * np.pi * hours / 12)
rise = (hours - hours.mean()) / hours.std()
table = 1.5 * np.outer(wave, rng.normal(0, 1, 60)) + 0.6 * np.outer(rise, rng.normal(0, 1, 60)) + rng.normal(0, 0.6, (24, 60))
table = table - table.mean(axis=0)

U, d, Vt = np.linalg.svd(table, full_matrices=False)
layer_1 = d[0] * np.outer(U[:, 0], Vt[0])
layer_2 = d[1] * np.outer(U[:, 1], Vt[1])
by_weight = np.argsort(Vt[0])                                     # genes in the order of their first weight

fig, axes = plt.subplots(1, 4, figsize=(15, 3.8))
for ax, part, title in zip(axes, [table, layer_1, layer_2, table - layer_1 - layer_2],
                           ["the table", "= layer 1", "+ layer 2", "+ the rest"]):
    ax.imshow(part[:, by_weight], aspect="auto", cmap="coolwarm", vmin=-4, vmax=4)
    ax.set_title(title)
    ax.set_xlabel("gene (sorted)")
    ax.set_ylabel("hour")
    ax.grid(False)
course.show(fig, "svd_layers")

# %% [markdown]
# **What you see.** Layer 1 has two waves from top to bottom, and genes on the
# left and right swing in opposite ways. Layer 2 changes slowly from the first
# hour to the last. The rest looks like noise, without stripes. Added together,
# the three parts give back the table exactly.
#
# Are these the patterns we put in? We draw them on top of each other. The sign
# of a pattern is free, because $(-\mathbf u)(-\mathbf v)^\top$ is the same as
# $\mathbf u\mathbf v^\top$, so we turn it to match.

# %%
fig, axes = plt.subplots(1, 3, figsize=(14, 3.6))
for ax, j, truth, name in zip(axes, [0, 1], [wave, rise], ["the wave", "the slow rise"]):
    pattern = U[:, j] * np.sign(U[:, j] @ truth)
    ax.plot(hours, truth / np.linalg.norm(truth), color="black", linestyle="--", label=f"{name} we put in")
    ax.plot(hours, pattern, "o-", color=plots.PALETTE["blue"], label=f"pattern {j + 1} of the SVD")
    ax.set_xlabel("hour")
    ax.legend(fontsize=8)
    ax.set_title(f"correlation with the truth {abs(np.corrcoef(U[:, j], truth)[0, 1]):.3f}")
axes[2].bar(range(1, 16), d[:15], color=[plots.PALETTE["red"]] * 2 + [plots.PALETTE["grey"]] * 13)
axes[2].set_xlabel("layer")
axes[2].set_ylabel("singular value")
axes[2].set_title("Two layers stand out")
course.show(fig, "svd_patterns")

# %% [markdown]
# **What you see.** The SVD found both patterns without being told anything about
# time. In the right panel two singular values stand out and the others form a
# gentle slope, which is what noise looks like.
#
# One warning. The SVD must keep its patterns at right angles. Our wave and our
# rise nearly are, so it finds them cleanly. If two real patterns overlap in
# time, the SVD returns mixtures of them.
#
# ### Keeping the first few layers
#
# If we keep only the first $k$ layers we get a simpler table, $\mathbf X_k$.
# Eckart and Young (1936) asked how to approximate a matrix by one of lower
# rank with the smallest squared error. The answer is exactly this (eq.
# (16.8)):
#
# $$\mathbf X_k = \sum_{j=1}^k d_j\mathbf u_j\mathbf v_j^\top, \qquad \|\mathbf X - \mathbf X_k\|_F^2 = \sum_{j>k} d_j^2$$
#
# where $\|\cdot\|_F^2$ means "square every entry and add them up". As a rival we
# take the two genes with the largest variance and predict the whole table from
# them.

# %%
best_two, singular_values = low_rank(table, 2)
two_genes = table[:, np.argsort(-table.var(axis=0))[:2]]
from_two_genes = two_genes @ np.linalg.lstsq(two_genes, table, rcond=None)[0]
course.show_table(pd.DataFrame(
    {"squared error": [np.sum((table - best_two) ** 2), np.sum(singular_values[2:] ** 2), np.sum((table - from_two_genes) ** 2)]},
    index=["2 layers of the SVD", "sum of the other squared singular values", "predicted from the 2 most variable genes"]), digits=2)

# %% [markdown]
# **What you see.** The first two rows agree, as the formula says. Two real genes
# do worse, although they are also "two patterns", because each gene carries its
# own noise.

# %% [markdown]
# ### Example 2: How much do two layers keep?
#
# **Goal.** From the singular values alone, compute the share of the table that
# the first two layers hold.

# %%
print(f"share kept by 2 layers: {np.sum(d[:2] ** 2) / np.sum(d ** 2):.3f}")

# %% [markdown]
# **What you see.** Two layers out of 24 hold most of the table.
#
# **Why.** The squared singular values add up to the sum of all squared entries,
# so each $d_j^2$ is a share of the whole. In Module 17 this share is called the
# "proportion of variance explained".

# %% [markdown]
# ## 7. Shaky answers: when columns are almost the same
#
# In section 5 two columns were equal. More often they are *almost* equal, for
# example two markers of the same cell type. The question can then be answered,
# but badly. The **condition number** $\kappa$ (kappa) measures how badly
# (eq. (16.10)):
#
# $$\kappa(\mathbf X) = \frac{d_1}{d_r}$$
#
# where $d_1$ is the largest and $d_r$ the smallest non-zero singular value of
# $\mathbf X$. It is 1 when all columns have the same length and stand at right
# angles, and grows without limit as two columns become equal.
#
# We repeat an experiment 300 times. The outcome is $x_1$ plus noise, so the true
# coefficients are 1 and 0. In one version $x_2$ is unrelated to $x_1$, in the
# other it is almost a copy.

# %%
def repeated_fits(copy, n=50, n_repeats=300):
    """Condition number and coefficients of x1 and x2 over repeated experiments."""
    x1 = rng.normal(0, 1, n)
    x2 = x1 + rng.normal(0, 0.1, n) if copy else rng.normal(0, 1, n)
    X = np.column_stack([np.ones(n), x1, x2])
    coefs = np.array([models.LinearModel(X, x1 + rng.normal(0, 0.5, n), ["intercept", "x1", "x2"]).coef for _ in range(n_repeats)])
    return np.linalg.cond(X), np.corrcoef(x1, x2)[0, 1], coefs[:, 1:]

fig, ax = plt.subplots(figsize=(6, 5))
rows = {}
for copy, colour, name in [(True, "orange", "x2 is almost a copy of x1"), (False, "blue", "x2 is unrelated to x1")]:
    kappa, r, coefs = repeated_fits(copy)
    ax.scatter(coefs[:, 0], coefs[:, 1], s=8, color=plots.PALETTE[colour], label=name)
    rows[name] = {"correlation": r, "condition number": kappa, "SD of coefficient 1": coefs[:, 0].std(ddof=1),
                  "SD of the sum": coefs.sum(axis=1).std(ddof=1)}
ax.plot(1, 0, "x", color="black", markersize=11, markeredgewidth=3, label="truth")
ax.set_xlabel("coefficient of x1")
ax.set_ylabel("coefficient of x2")
ax.set_title("300 experiments: only the sum is known well")
ax.legend(fontsize=8)
course.show(fig, "shaky")
course.show_table(pd.DataFrame(rows).T, digits=3)

# %% [markdown]
# **What you see.** With the near-copy, one experiment may say that $x_1$ has an
# effect of 2 and $x_2$ of -1, and the next one the opposite. The points lie on a
# line where the *sum* is about 1. It is the valley of section 5, now
# with a very gentle slope. The sum itself is known at least as well as in the
# other version.
#
# So predictions survive and single coefficients do not. When does it start to
# hurt? Dormann et al. (2013) compared many methods on simulated data and found
# that a correlation of about 0.7 between predictors is where the trouble gets
# serious.

# %% [markdown]
# ### Example 3: Why software avoids $\mathbf X^\top\mathbf X$
#
# **Goal.** Take two columns that differ only in the seventh digit, and an
# outcome that is exactly their sum. Solve for the coefficients in two ways:
# with $(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$ (Module 11), and
# with the SVD.

# %%
x1 = rng.normal(0, 1, 50)
twins = np.column_stack([x1, x1 + 1e-7 * rng.normal(0, 1, 50)])
total = twins.sum(axis=1)
print(f"condition number of X {np.linalg.cond(twins):.0e}, of X'X about {np.linalg.cond(twins) ** 2:.0e}")
print("through X'X:    ", np.round(np.linalg.solve(twins.T @ twins, twins.T @ total), 4))
print("through the SVD:", np.round(np.linalg.pinv(twins) @ total, 4))

# %% [markdown]
# **What you see.** The SVD gives 1 and 1. The way through
# $\mathbf X^\top\mathbf X$ does not.
#
# **Why.** Squaring the table squares the condition number:
# $\kappa(\mathbf X^\top\mathbf X) = \kappa(\mathbf X)^2$. A computer stores about
# 16 digits, and here the squared number uses up nearly all of them. Our class
# from Module 11 is fine for learning and for well-behaved designs. For real work use the
# standard software, which does not form $\mathbf X^\top\mathbf X$.

# %% [markdown]
# ### What software does with an impossible design
#
# The function `np.linalg.pinv` in the example is the **pseudoinverse**
# (eq. (16.9)):
#
# $$\mathbf X^+ = \mathbf V\mathbf D^{-1}\mathbf U^\top, \qquad \hat{\boldsymbol\beta} = \mathbf X^+\mathbf y$$
#
# where $\mathbf D^{-1}$ inverts only the singular values that are not zero. It
# always gives an answer, even in the valley of section 5: the point of the valley
# that is closest to zero. We give the impossible design to the pseudoinverse and
# to a standard regression function.

# %%
monday_tuesday = pd.DataFrame({"y": 5 + 1 * treated + 1 * treated + rng.normal(0, 0.5, 16), "treated": treated, "tuesday": treated})
design = np.column_stack([np.ones(16), treated, treated])
print("pseudoinverse:", np.round(np.linalg.pinv(design) @ monday_tuesday["y"].to_numpy(), 3))
with warnings.catch_warnings(record=True) as caught:             # collect warnings, so that we can print them
    warnings.simplefilter("always")
    fit = smf.ols("y ~ treated + tuesday", monday_tuesday).fit()
print("statsmodels:  ", np.round(fit.params.to_numpy(), 3))
print("its warning:  ", caught[0].message if caught else "none")

# %% [markdown]
# **What you see.** Both split the difference between the days into two equal
# halves, one for the treatment and one for the day. The halves are not a
# finding, they are a rule for picking one point in the valley. `statsmodels`
# warns about it, but the numbers look perfectly normal, and in a pipeline that
# fits 20,000 genes a warning is easy to miss. (R's `lm` picks another point: it
# gives the whole difference to the treatment and prints `NA` for the day.)
# **Check the rank yourself before you trust a coefficient.**

# %% [markdown]
# ## 8. Degrees of freedom are ranks
#
# Module 11 estimated the noise with
# $\hat\sigma^2 = \text{RSS}/(n-p)$, where RSS is the residual sum of squares. Why $n - p$ and not $n$? Now we can answer.
#
# The fitted values are a shadow, $\hat{\mathbf y} = \mathbf H\mathbf y$, with
# $\mathbf H = \mathbf X(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top$. So the
# residuals are $(\mathbf I - \mathbf H)\mathbf y$, a shadow too, on everything
# the predictors do not reach. If $n$ samples give $n$ free directions and the
# $p$ predictors use up $p$ of them, $n - p$ are left. That is the rank of
# $\mathbf I - \mathbf H$. And each free direction adds one squared normal
# value to the RSS (eq. (16.11)):
#
# $$\frac{\text{RSS}}{\sigma^2} = \frac{\mathbf y^\top(\mathbf I - \mathbf H)\,\mathbf y}{\sigma^2} \sim \chi^2_{\,n-p}$$
#
# where $\sigma^2$ is the true noise variance and $\chi^2_{n-p}$ the
# [chi-square distribution](../../../docs/terms/chi-square-distribution.md), which describes the sum of $n - p$ squared standard
# normal values. We test it with 20 samples and 3 columns, 20,000 times.

# %%
X3 = np.column_stack([np.ones(20), rng.normal(size=(20, 2))])
H = X3 @ np.linalg.inv(X3.T @ X3) @ X3.T
leftover = np.eye(20) - H
sigma = 2
noise = rng.normal(0, sigma, (20_000, 20))                       # one experiment per row
rss = np.sum((noise @ leftover) ** 2, axis=1) / sigma ** 2

grid = np.linspace(0, 45, 300)
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.hist(rss, bins=70, density=True, color=plots.PALETTE["blue"], alpha=0.5, label="20,000 simulated experiments")
ax.plot(grid, stats.chi2.pdf(grid, 17), color=plots.PALETTE["red"], linewidth=2, label="chi-square with 17 degrees of freedom")
ax.plot(grid, stats.chi2.pdf(grid, 20), color="black", linestyle="--", label="chi-square with 20")
ax.set_xlabel("RSS / sigma squared")
ax.set_ylabel("density")
ax.legend(fontsize=8)
ax.set_title("Three columns use up three directions")
course.show(fig, "degrees_of_freedom")
print(f"rank of I - H: {np.linalg.matrix_rank(leftover)};  mean of RSS / sigma squared: {rss.mean():.2f}")

# %% [markdown]
# **What you see.** The simulated values follow the curve for 17, not for 20.
# Their mean is 17, so dividing the RSS by 17 gives the right variance on average.
# **[Degrees of freedom](../../../docs/terms/degrees-of-freedom.md) count the directions that are still free.** (The true
# means do not appear in the code because $\mathbf I - \mathbf H$ removes them.)

# %% [markdown]
# ## 9. Which tool for which question?
#
# | Question | Tool |
# |---|---|
# | Do two genes move together? | the angle between centred arrows (correlation) |
# | How much of $y$ do these predictors explain? | the shadow (projection) |
# | In which direction do the samples vary most? | the eigenvectors of $\mathbf S$, or the SVD |
# | Can this design answer my question? | the rank |
# | Can it answer it *well*? | the condition number, the correlation between predictors |
# | Which few patterns make up this table? | the SVD, first layers |
#
# ## What to take away
#
# 1. Correlation is the cosine of an angle. Regression is a shadow. $R^2$ is the
#    shadow's share of the squared length.
# 2. An eigenvector is a direction that a matrix only stretches. For a
#    covariance matrix it is an axis of the cloud.
# 3. With few samples, work with the small samples-by-samples matrix.
# 4. If the rank is too low, the design cannot answer the question, even when
#    the software prints a number.
# 5. The SVD writes a table as a sum of simple layers. The first $k$ layers are
#    the best possible approximation of rank $k$.
# 6. Nearly equal columns give wild coefficients with a stable sum.
# 7. Degrees of freedom are the rank of what is left.
#
# ## Sources
#
# - Alter O, Brown PO, Botstein D (2000). Singular value decomposition for genome-wide expression data processing and modeling. *PNAS* 97(18):10101-10106. [doi](https://doi.org/10.1073/pnas.97.18.10101)
# - Dormann CF, et al. (2013). Collinearity: a review of methods to deal with it and a simulation study evaluating their performance. *Ecography* 36(1):27-46. [doi](https://doi.org/10.1111/j.1600-0587.2012.07348.x)
# - Eckart C, Young G (1936). The approximation of one matrix by another of lower rank. *Psychometrika* 1(3):211-218. [doi](https://doi.org/10.1007/BF02288367)
# - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
# - Schafer J, Strimmer K (2005). A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. *Statistical Applications in Genetics and Molecular Biology* 4(1):32. [doi](https://doi.org/10.2202/1544-6115.1175)
#
# **Next:** [Module 17 PCA](17_pca.ipynb).
