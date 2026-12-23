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
# # Module 19: Batch effects and unwanted variation
#
# **Curriculum link:** Topic 19, equations (19.1)-(19.6)
# ([Topic 19](../../../docs/topics/topic-19-batch-effects-and-unwanted-variation.md))
# **Assumes:** `11`, `16`, `17`.
# **Reading order:** step 32 of 74, about 90 minutes.
#
# **Next:** [Case study C1 Audit a confounded, pseudoreplicated experiment](../case_studies/C1_design_audit.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 17 the second component of our table was not
# biology. It was the day on which a sample was processed. Module 16 showed the
# worst case: when all controls run on Monday and all treated samples on
# Tuesday, no method can tell the treatment from the day.
#
# Most experiments lie between "no problem" and "hopeless". Samples are
# processed in groups, called **batches**: another day, another chip, another
# person. Each batch shifts the measurements a little. This is a **[batch
# effect](../../../docs/terms/batch-effect.md)**. Leek et al. (2010) argue from published studies and their own
# analyses that such effects are widespread. They warn that wrong conclusions
# follow when the batch goes together with the outcome of interest.
#
# This module shows what a batch does to a test, which repairs work, and which
# popular repair makes the p-values too small.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | what a batch does to a gene, eq. (19.1) | |
# | seeing it: components against known variables | the `pca` function of Module 17 |
# | when a design can be repaired, eq. (19.3) | rank and [VIF](../../../docs/terms/variance-inflation-factor.md) |
# | the batch in the model, eq. (19.4) | one regression per gene, all at once |
# | correcting the table for pictures, eq. (19.2) | a function built by hand |
# | why testing a corrected table is a trap | counting false positives |
# | batches nobody wrote down, eqs. (19.5)-(19.6) | the SVD again |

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
from scipy import stats                  # scipy: the t distribution
import course                            # course helpers: course.show(), course.show_table()
from biostat import decompose, models, plots    # course library

course.setup("19_batch_effects")
rng = np.random.default_rng(19)

# %% [markdown]
# ## 1. What a batch does
#
# A batch can do two things to a gene: shift all its values, and make them more or
# less noisy. For gene $g$, sample $j$ and batch $i$ (eq. (19.1)):
#
# $$Y_{ijg} = \alpha_g + x_j\,\beta_g + \gamma_{ig} + \delta_{ig}\,\varepsilon_{ijg}$$
#
# | Symbol | Meaning |
# |---|---|
# | $\alpha_g$ | the usual level of gene $g$ |
# | $x_j$ | 1 if sample $j$ is treated, otherwise 0 |
# | $\beta_g$ | the treatment effect, which we want to know |
# | $\gamma_{ig}$ (gamma) | the shift that batch $i$ gives to gene $g$ |
# | $\delta_{ig}$ (delta) | how much noisier batch $i$ makes gene $g$ |
# | $\varepsilon_{ijg}$ | ordinary noise |
#
# The shift is different for every gene. That is why dividing by the
# [library size](../../../docs/terms/library-size.md) (Module 20) does not remove it.
#
# We simulate 1,000 genes in 24 samples, three batches of eight. The treatment
# raises the first 100 genes by 1 and does nothing to the other 900. The
# experiment is not perfectly planned: batch 1 has 7 treated samples and 1 control,
# batch 2 has 4 and 4, batch 3 has 1 and 7.

# %%
n_genes, n_samples = 1000, 24
batch = np.repeat([0, 1, 2], 8)
treated = np.array([1] * 7 + [0] + [1] * 4 + [0] * 4 + [1] + [0] * 7)
effect = np.where(np.arange(n_genes) < 100, 1.0, 0.0)

level = rng.normal(8, 2, n_genes)
shift = rng.normal(0, 1, (3, n_genes))                 # one shift per batch and gene
noisier = rng.uniform(0.7, 1.4, (3, n_genes))

def measure(treated):
    """One experiment (eq. (19.1)): samples in rows, genes in columns."""
    noise = rng.normal(0, 0.5, (n_samples, n_genes))
    return level + np.outer(treated, effect) + shift[batch] + noisier[batch] * noise

Y = measure(treated)

fooled = 100 + np.argmax(shift[0, 100:] - shift[2, 100:])  # an unchanged gene that batch 1 raises and batch 3 lowers
sample_colours = np.array([plots.PALETTE["blue"], plots.PALETTE["red"]])[treated]
fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
axes[0].scatter(range(n_samples), Y[:, fooled], color=sample_colours)
for i in range(3):
    axes[0].plot([8 * i - 0.4, 8 * i + 7.4], [Y[batch == i, fooled].mean()] * 2, color="black", linewidth=2)
axes[0].set_xlabel("sample, in the order of processing (red: treated)")
axes[0].set_ylabel("log expression")
axes[0].set_title("One gene that the treatment does not change")
for t, colour, name in [(0, "blue", "control"), (1, "red", "treated")]:
    axes[1].scatter(rng.normal(t, 0.06, np.sum(treated == t)), Y[treated == t, fooled], color=plots.PALETTE[colour])
    axes[1].plot([t - 0.2, t + 0.2], [Y[treated == t, fooled].mean()] * 2, color="black", linewidth=2)
axes[1].set_xticks([0, 1], ["control", "treated"])
axes[1].set_title("The same values, batch forgotten")
course.show(fig, "one_gene")

# %% [markdown]
# **What you see.** Left: the gene has three levels, one per batch (black lines).
# Within a batch, red and blue are mixed. Right: we forget the batches and
# compare treated with control. Now there is a clear difference, and it is false.
# The gene is low in batch 3, and batch 3 holds seven controls but only one treated
# sample. The batch is a **[confounder](../../../docs/terms/confounder.md)** (Module 32).

# %% [markdown]
# ## 2. Look before you test
#
# One gene tells little. The [PCA](../../../docs/terms/principal-component-analysis.md) shows the whole table, and the $R^2$ table
# of Module 17 gives names to the components.

# %%
def share_explained(values, groups):
    """R squared of a one-way ANOVA: how much of `values` the groups explain."""
    fitted = pd.Series(values).groupby(np.asarray(groups)).transform("mean")
    return np.var(fitted, ddof=0) / np.var(values)

def batch_plot(ax, table, title):
    """PC1 against PC2: shape shows the batch, colour the treatment."""
    result = decompose.pca(table)
    for i, marker in enumerate(["o", "s", "^"]):
        ax.scatter(result["scores"][batch == i, 0], result["scores"][batch == i, 1], marker=marker, s=36, color=sample_colours[batch == i],
                   label=f"batch {i + 1}")
    ax.set_xlabel(f"PC1 ({result['share'][0]:.0%})")
    ax.set_ylabel(f"PC2 ({result['share'][1]:.0%})")
    ax.set_title(title)
    return result

fig, axes = plt.subplots(1, 2, figsize=(12, 4), width_ratios=[1, 1.1])
raw = batch_plot(axes[0], Y, "Three clusters: the batches")
axes[0].legend(fontsize=8)
named = np.array([[share_explained(raw["scores"][:, j], groups) for j in range(4)] for groups in (batch, treated)])
plots.heatmap(axes[1], named, ["batch", "treated"], [f"PC{j + 1}" for j in range(4)], cmap="Reds", vmin=0, vmax=1, annotate=True,
              title="Share of each component explained")
course.show(fig, "look_first")

# %% [markdown]
# **What you see.** The samples form three clusters, and the clusters are the
# batches (shapes). The table says the same in numbers: the batch explains nearly
# all of PC1 and PC2. The treatment seems to explain a part of them too, but only
# because it goes together with the batch. Its own pattern comes third, in PC3,
# where a plot of the first two components would never show it.

# %% [markdown]
# ## 3. Can this design be repaired?
#
# Count the samples in each combination of batch and treatment. Then check the
# [design matrix](../../../docs/terms/design-matrix.md) with a column of ones, the treatment $\mathbf A$ and the batch
# columns $\mathbf B$ (eq. (19.3)):
#
# $$\mathbf X = [\,\mathbf 1\ \ \mathbf A\ \ \mathbf B\,]$$
#
# If $\mathbf A$ can be built from the other columns, the rank is too low, and the
# treatment effect cannot be found (Module 16). If it can *almost* be built, the
# effect can be found, but less precisely. The price is the **[variance](../../../docs/terms/variance.md) inflation
# factor** of Module 11: $\text{VIF} = 1/(1 - R^2)$, with $R^2$ from predicting the
# treatment by the batch. The [standard error](../../../docs/terms/standard-error.md) grows by $\sqrt{\text{VIF}}$.

# %%
def design_with_batch(treated):
    """Columns: ones, treatment, batch 2, batch 3 (eq. (19.3))."""
    return np.column_stack([np.ones(n_samples), treated, batch == 1, batch == 2]).astype(float)

balanced = np.tile([0, 1], 12)
hopeless = (batch == 0).astype(int)
fig, axes = plt.subplots(1, 3, figsize=(14, 3))
for ax, (name, t) in zip(axes, [("balanced", balanced), ("ours", treated), ("hopeless", hopeless)]):
    counts = np.array([[np.sum((batch == i) & (t == value)) for i in range(3)] for value in (0, 1)])
    rank = np.linalg.matrix_rank(design_with_batch(t))
    r2 = share_explained(t, batch)
    price = f"SE x {np.sqrt(1 / (1 - r2)):.2f}" if rank == 4 else "no answer"
    plots.heatmap(ax, counts, ["control", "treated"], ["batch 1", "batch 2", "batch 3"], cmap="Blues", vmin=0, vmax=10, annotate=True,
                  number_format="{:.0f}", title=f"{name}: rank {rank} of 4, {price}")
course.show(fig, "three_designs")

# %% [markdown]
# **What you see.** In the balanced design the batch costs nothing. In ours the
# standard error is about a quarter larger than it had to be. In the third design each batch
# has only one kind of sample, and the rank is 3 of 4. The treatment is the
# same thing as "batch 1". No software can repair this.
#
# This table takes one minute to make, before the experiment. Spread the
# treatments evenly over the batches, and the rest of this module becomes easy.

# %% [markdown]
# ### Example 1: The price of an uneven design
#
# **Goal.** In a study the batch predicts 80% of the treatment ($R^2 = 0.8$). How
# much larger is the standard error? How many times more samples would make up
# for it?

# %%
vif = 1 / (1 - 0.8)
print(f"VIF {vif:.1f};  standard error x {np.sqrt(vif):.2f};  samples needed x {vif:.1f}")

# %% [markdown]
# **What you see.** The standard error is 2.24 times larger, and five times as many
# samples would be needed.
#
# **Why.** Only the part of the treatment that the batch does *not* predict can
# teach us something. That is 20% here. The standard error falls with the square
# root of the number of samples, so the factor for samples is the VIF itself.

# %% [markdown]
# ## 4. For testing: put the batch into the model
#
# We know the batch, so we can let the regression compare treated and control
# samples *within* batches. We add one column per batch (eq. (19.4)):
#
# $$\mathbb E[Y_g] = \beta_{0g} + \beta_{1g}\,\text{treated} + \sum_b \gamma_{bg}\,\mathbb 1\{\text{batch} = b\}$$
#
# where $\mathbb 1\{\cdot\}$ is 1 when the statement is true and 0 otherwise. The
# design matrix is the same for all genes, so 1,000 regressions are a
# single matrix calculation (Module 11).

# %%
# Saved in the course library as biostat/models.py
def fit_every_gene(Y, X, column=1):
    """The same linear model for every gene, all at once.

    Y       samples x genes
    X       design matrix, one row per sample
    column  the coefficient to test
    Returns a table with one row per gene: estimate, se, t, p.
    """
    xtx_inverse = np.linalg.inv(X.T @ X)
    coefs = xtx_inverse @ X.T @ Y                                   # one column of coefficients per gene
    df = len(X) - X.shape[1]
    sigma2 = np.sum((Y - X @ coefs) ** 2, axis=0) / df
    se = np.sqrt(sigma2 * xtx_inverse[column, column])
    t = coefs[column] / se
    return pd.DataFrame({"estimate": coefs[column], "se": se, "t": t, "p": 2 * stats.t.sf(np.abs(t), df)})

# %%
def scores_of_a_test(p):
    """Share of the unchanged genes, and of the changed genes, with p < 0.05."""
    return {"false positives (should be 5%)": np.mean(p[100:] < 0.05), "real changes found": np.mean(p[:100] < 0.05)}

def design_without_batch(treated):
    return np.column_stack([np.ones(n_samples), treated]).astype(float)

Y_balanced = measure(balanced)
rows = {}
p_shown = {}
for name, table, t in [("balanced", Y_balanced, balanced), ("our", Y, treated)]:
    for model, X in [("batch ignored", design_without_batch(t)), ("batch in the model", design_with_batch(t))]:
        p = models.fit_every_gene(table, X)["p"].to_numpy()
        rows[f"{name} design, {model}"] = scores_of_a_test(p)
        p_shown[f"{name} design, {model}"] = p[100:]
course.show_table(pd.DataFrame(rows).T, digits=2)

fig, axes = plt.subplots(1, 4, figsize=(15, 3.2), sharey=True)
for ax, (name, p) in zip(axes, p_shown.items()):
    ax.hist(p, bins=20, range=(0, 1), density=True, color=plots.PALETTE["blue" if "in the model" in name else "red"])
    ax.axhline(1, color="black", linestyle="--")
    ax.set_title(name, fontsize=10)
    ax.set_xlabel("p-value, unchanged genes")
axes[0].set_ylabel("density")
course.show(fig, "batch_in_the_model")

# %% [markdown]
# **What you see.** Ignoring the batch does two different kinds of damage.
#
# - **Balanced design:** hardly any false positives, but many real changes are missed. The
#   batch shifts go into the noise, so every standard error is too large. The
#   [p-values](../../../docs/terms/p-value.md) pile up near 1.
# - **Our uneven design:** a large share of the unchanged genes look changed, as
#   the gene in section 1 did.
#
# With the batch in the model the p-values are flat again, and nearly all real
# changes are found in both designs. When the batch is known, this is the repair
# to use for testing.

# %% [markdown]
# ## 5. For pictures: correct the table
#
# A PCA or a heatmap has no place for a batch column. For those we need a
# corrected table. Fit the model of section 4, take out the batch shift, bring the
# noise of every batch to the same size, and put everything else back (eq.
# (19.2)):
#
# $$Y^*_{ijg} = \frac{\hat\sigma_g}{\hat\delta_{ig}}\big(Y_{ijg} - \hat\alpha_g - x_j\hat\beta_g - \hat\gamma_{ig}\big) + \hat\alpha_g + x_j\hat\beta_g$$
#
# The hats mark estimates. $\hat\sigma_g$ is the overall noise of gene $g$ and
# $\hat\delta_{ig}$ its noise in batch $i$. The bracket is the [residual](../../../docs/terms/residual.md).
#
# This is the core of **ComBat** (Johnson et al. 2007). With few samples per batch the shifts and noise
# levels of a single gene are poorly known. ComBat therefore pulls
# them towards the average over all genes ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), Module 33). Our version
# leaves this step out.
#
# Note the term $x_j\hat\beta_g$: the treatment is in the model. What if we forget
# it?

# %%
# Saved in the course library as biostat/decompose.py
def remove_batch(Y, batch, keep=None):
    """A corrected samples x genes table (eq. (19.2), without ComBat's shrinkage).

    batch  the batch of every sample
    keep   columns to protect, such as the treatment. None protects nothing.
    """
    batch = np.asarray(batch)
    batches = np.unique(batch)
    wanted = np.ones((len(Y), 1)) if keep is None else np.column_stack([np.ones(len(Y)), keep])
    X = np.column_stack([wanted] + [batch == b for b in batches[1:]]).astype(float)
    # the batch columns are centred, so that the overall mean stays in `wanted`
    X[:, wanted.shape[1]:] -= X[:, wanted.shape[1]:].mean(axis=0)
    coefs = np.linalg.lstsq(X, Y, rcond=None)[0]
    residuals = Y - X @ coefs
    overall = residuals.std(axis=0, ddof=1)
    for b in batches:
        residuals[batch == b] *= overall / residuals[batch == b].std(axis=0, ddof=1)
    return wanted @ coefs[:wanted.shape[1]] + residuals

# %%
protected = decompose.remove_batch(Y, batch, keep=treated)
unprotected = decompose.remove_batch(Y, batch)

fig, axes = plt.subplots(1, 3, figsize=(15, 4))
batch_plot(axes[0], Y, "before")
batch_plot(axes[1], protected, "corrected, treatment protected")
batch_plot(axes[2], unprotected, "corrected, treatment forgotten")
axes[0].legend(fontsize=8)
course.show(fig, "corrected_pictures")

def mean_effect(table):
    """Treated minus control, averaged over the 100 changed genes (truth: 1)."""
    return (table[treated == 1].mean(axis=0) - table[treated == 0].mean(axis=0))[:100].mean()

course.show_table(pd.DataFrame({"mean effect of the 100 changed genes (truth 1)": [mean_effect(protected), mean_effect(unprotected)]},
                               index=["treatment protected", "treatment forgotten"]), digits=2)

# %% [markdown]
# **What you see.** Before, the three batches are apart. After the correction
# with the treatment protected, the batches (shapes) are mixed and the colours
# separate. When we forget the treatment, a part of it is removed together with
# the batch, because the two overlap: the effect shrinks from 1 to well below 1.

# %% [markdown]
# ## 6. The trap: testing the corrected table
#
# The middle picture looks perfect. It is tempting to hand this clean table to
# a simple [t-test](../../../docs/terms/t-test.md). Compare the false positives with those of section 4.

# %%
p_model = models.fit_every_gene(Y, design_with_batch(treated))["p"].to_numpy()
p_corrected = models.fit_every_gene(protected, design_without_batch(treated))["p"].to_numpy()
balanced_corrected = decompose.remove_batch(Y_balanced, batch, keep=balanced)
p_balanced = models.fit_every_gene(balanced_corrected, design_without_batch(balanced))["p"].to_numpy()
course.show_table(pd.DataFrame({"our design: batch in the model": scores_of_a_test(p_model),
                                "our design: test the corrected table": scores_of_a_test(p_corrected),
                                "balanced design: test the corrected table": scores_of_a_test(p_balanced)}).T, digits=2)

fig, ax = plt.subplots(figsize=(7, 3.6))
bins = np.linspace(0, 1, 21)
ax.hist(p_model[100:], bins=bins, density=True, histtype="step", linewidth=2, color=plots.PALETTE["blue"], label="batch in the model")
ax.hist(p_corrected[100:], bins=bins, density=True, histtype="step", linewidth=2, color=plots.PALETTE["red"], label="t-test on the corrected table")
ax.axhline(1, color="black", linestyle="--")
ax.set_xlabel("p-value of the 900 unchanged genes")
ax.set_ylabel("density")
ax.set_title("The corrected table forgets what the correction cost")
ax.legend(fontsize=8)
course.show(fig, "the_trap")

# %% [markdown]
# **What you see.** In our uneven design the t-test on the corrected table gives far more
# than 5% false positives. In the balanced design it stays close to 5%, a little
# above, because the t-test does not know that the correction used up two degrees
# of freedom.
#
# Why? The batch shifts were *estimated*, and in an uneven design they are hard
# to tell from the treatment. That uncertainty is the VIF of section 3. The
# corrected table does not carry it along. The t-test sees 24 clean samples and is
# too sure.
#
# Nygaard et al. (2016) describe this trap: when the groups are spread unevenly over
# the batches, protecting the group and then testing the corrected data gives
# exaggerated confidence and false discoveries. **Correct the table
# for pictures. Put the batch in the model for tests.**

# %% [markdown]
# ## 7. When nobody wrote the batch down
#
# Sometimes the lab notes are lost. But a batch moves hundreds of genes
# together, and such a joint movement can be found with the [SVD](../../../docs/terms/eigenvalue-and-singular-value.md). Where should
# we look? There are three ideas.
#
# **In the residuals.** Fit only the treatment. What is left over contains
# the batch. Take its strongest patterns over the samples (eq. (19.5)):
#
# $$\mathbf R = \mathbf Y - \hat{\mathbf Y}_{\text{treatment}} = \mathbf U\mathbf D\mathbf V^\top$$
#
# **In the genes that carry those patterns.** Use the residuals only to *choose*
# genes: the ones in which the patterns are strongest. Then go back to the
# original values of these genes and take *their* strongest patterns. This is
# the idea of **surrogate variable analysis**, SVA (Leek and Storey 2007).
#
# **In control genes.** Take genes that the treatment surely does not touch.
# Whatever moves them is unwanted (eq. (19.6)). With $\mathbf Y_{\text{ctl}}$ the
# columns of these genes:
#
# $$\mathbf Y_{\text{ctl}} = \mathbf W\boldsymbol\alpha + \text{noise}, \qquad \hat{\mathbf W}\ \text{from the SVD of } \mathbf Y_{\text{ctl}}$$
#
# In each case the first two columns of $\mathbf U$ go into the model in place of
# the batch. Two, because three batches differ in two ways. We take genes 900 to
# 999 as the controls.

# %%
def strongest_patterns(table, k=2):
    """The first k patterns over the samples of a centred table."""
    U, _, _ = np.linalg.svd(table - table.mean(axis=0), full_matrices=False)
    return U[:, :k]

def residuals_of_treatment(Y, treated):
    X = design_without_batch(treated)
    return Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]

def patterns_like_sva(Y, treated, n_chosen=200):
    """The idea of SVA: choose genes in the residuals, take patterns from the original values."""
    residuals = residuals_of_treatment(Y, treated)
    strength = np.sum((strongest_patterns(residuals).T @ residuals) ** 2, axis=0)      # per gene
    return strongest_patterns(Y[:, np.argsort(-strength)[:n_chosen]])

def three_ideas(Y, treated):
    return {"residuals": strongest_patterns(residuals_of_treatment(Y, treated)), "chosen genes (SVA idea)": patterns_like_sva(Y, treated),
            "control genes": strongest_patterns(Y[:, 900:])}

fig, axes = plt.subplots(1, 3, figsize=(15, 3.8), sharey=True)
shown = three_ideas(Y, treated)
for ax, (name, W) in zip(axes, shown.items()):
    for j, colour in enumerate(["blue", "orange"]):
        ax.plot(range(n_samples), W[:, j], "o-", color=plots.PALETTE[colour], label=f"pattern {j + 1}")
    for border in (7.5, 15.5):
        ax.axvline(border, color="black", linestyle=":")
    ax.set_xlabel("sample (dotted lines: the lost batch borders)")
    ax.set_title(f"patterns from the {name}")
    ax.legend(fontsize=8)
course.show(fig, "found_batches")

rows = {}
for name, table, t in [("balanced", Y_balanced, balanced), ("our", Y, treated)]:
    unwanted = {"nothing": np.empty((n_samples, 0)), **three_ideas(table, t), "the true batch": design_with_batch(t)[:, 2:]}
    for what, W in unwanted.items():
        p = models.fit_every_gene(table, np.column_stack([design_without_batch(t), W]))["p"].to_numpy()
        rows[f"{name} design: {what}"] = scores_of_a_test(p[:900])     # the control genes are not tested
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.** All three find patterns that jump at the lost borders. But the
# table separates them.
#
# - **Balanced design:** all three work about as well as knowing the batch.
# - **Our uneven design:** the patterns from the residuals *fail*. They are even
#   worse than adding nothing. The reason is in the recipe. Residuals are what is
#   left after the treatment, so these patterns stand at a right angle to it. They
#   cannot take away the part of the batch that looks like the treatment. They
#   only make the noise smaller, and the false effects look more certain.
# - The other two go back to original values, so their patterns may overlap with
#   the treatment. They bring the false positives back to about 5%.
#
# Leek and Storey (2007) give the same reason for building SVA the way they did.
# (The real method also tests how many patterns there are and how many genes
# carry each.) Control genes are the idea of Gagnon-Bartsch and Speed (2012). That
# method stands or falls with the controls: if the treatment does change them, a
# part of its effect is removed.

# %% [markdown]
# ### Example 2: Did we find the batch?
#
# **Goal.** The lab notes turn up after all. How much of each found pattern does
# the true batch explain?

# %%
for name, W in shown.items():
    print(f"{name:<25}", "  ".join(f"pattern {j + 1}: {share_explained(W[:, j], batch):.2f}" for j in range(2)))

# %% [markdown]
# **What you see.** The patterns from the chosen genes and from the control genes
# are almost completely the batch. The second pattern from the residuals is not.
#
# **Why.** There the treatment was taken out first, and with it a piece of the batch.
# When you use found patterns, compare them with everything the lab did write
# down: date, operator, position, quality measures.

# %% [markdown]
# ## 8. What to do when
#
# | Situation | For testing | For pictures and [clustering](../../../docs/terms/clustering.md) |
# |---|---|---|
# | not measured yet | spread the treatments evenly over the batches | |
# | batch known | batch in the model | corrected table, treatment protected |
# | batch unknown, good control genes | patterns from the controls in the model | the same patterns |
# | batch unknown, no controls | SVA; compare its variables with the lab notes | |
# | batch and treatment are the same | no answer: say so and repeat the experiment | |
#
# ## What to take away
#
# 1. A batch shifts every gene by its own amount. Normalising the whole sample does
#    not remove it.
# 2. Plot the components and give them names before any test.
# 3. Tabulate batch against treatment. If every batch holds only one kind of
#    sample, the experiment cannot answer the question.
# 4. Ignoring a batch hides real changes in a balanced design and invents changes in
#    an uneven one.
# 5. The batch goes into the model for tests. A corrected table is for pictures.
# 6. A correction must know the treatment, or it removes a part of it.
# 7. Hidden batches can be found. Patterns taken only from the residuals cannot
#    repair an uneven design; SVA and control genes can.
#
# ## Sources
#
# - Gagnon-Bartsch JA, Speed TP (2012). Using control genes to correct for unwanted variation in microarray data. *Biostatistics* 13(3):539-552. [doi](https://doi.org/10.1093/biostatistics/kxr034)
# - Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 8(1):118-127. [doi](https://doi.org/10.1093/biostatistics/kxj037)
# - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
# - Leek JT, Storey JD (2007). Capturing heterogeneity in gene expression studies by surrogate variable analysis. *PLoS Genetics* 3(9):1724-1735. [doi](https://doi.org/10.1371/journal.pgen.0030161)
# - Nygaard V, Rodland EA, Hovig E (2016). Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics* 17(1):29-39. [doi](https://doi.org/10.1093/biostatistics/kxv027)
#
# **Next:** [Case study C1 Audit a confounded, pseudoreplicated experiment](../case_studies/C1_design_audit.ipynb).
