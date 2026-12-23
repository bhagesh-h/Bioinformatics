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
# # Module 02: Data structures and measurement scales
#
# **Curriculum link:** Topic 2, equations (2.1)-(2.7)
# ([Topic 2](../../../docs/topics/topic-2-data-structures-and-measurement-scales.md))
# **Assumes:** `01`, `F3`.
# **Reading order:** step 10 of 74, about 105 minutes.
#
# **Next:** [Module 03 Exploratory data analysis](03_exploratory_data_analysis.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 01 decided what to estimate and from which units. This module looks
# at the data the experiment then produces. Two questions come first, before
# any plot or test. How are the numbers laid out, and can a label end up
# attached to the wrong sample? And what *kind* of numbers are they: counts,
# fractions, intensities, shares? The kind decides the scale to work on and,
# later, the model.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the assay triple (counts + sample table + feature table) and eq. (2.1) | a class that checks its own data, and `raise` |
# | wide and long tables | `pd.melt` and `pivot` |
# | support (the set of possible values) decides the model | an annotation strip for heatmaps |
# | [log transform](../../../docs/terms/log-transform.md) with a pseudocount and its [variance](../../../docs/terms/variance.md), eqs. (2.2)-(2.3) | the delta method checked by simulation |
# | [beta and M-values](../../../docs/terms/beta-value-and-m-value.md), eq. (2.4); arcsinh, eq. (2.5) | a `transforms` library file |
# | [compositional](../../../docs/terms/compositional-data.md) closure, eqs. (2.6)-(2.7) | row sums and proportions |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                  # numpy: arrays, maths, random numbers
import pandas as pd                 # pandas: tables
import matplotlib.pyplot as plt     # matplotlib: figures
import course                       # course helpers: course.show(), course.check()
from biostat import distributions, plots   # course library

course.setup("02_data_structures_and_scales")
rng = np.random.default_rng(11)

# %% [markdown]
# ## 1. The assay triple and the alignment contract
#
# Omics data come as three tables that belong together: the **assay**
# $\mathbf Y$ (features x samples, for example genes x samples of read
# counts), the **sample table** $\mathbf C$ (one row per sample: condition,
# batch, donor) and the **feature table** $\mathbf R$ (one row per gene).
# They must line up (eq. (2.1)):
#
# $$\text{colnames}(\mathbf{Y}) = \text{rownames}(\mathbf{C}), \qquad \text{rownames}(\mathbf{Y}) = \text{rownames}(\mathbf{R})$$
#
# where colnames and rownames are the column and row names. If someone sorts
# the sample table without reordering the assay, every label attaches to the
# wrong sample and the code still runs. Mix-ups are not rare: checking the
# recorded sex against sex-specific genes, Toker et al. (2016) found
# mislabelled samples in 46% of the human expression data sets they studied,
# and Westra et al. (2011) found on average 3% of samples with the wrong
# expression data. First, the accident itself.
#
# | Python | Meaning |
# |---|---|
# | `pd.DataFrame(values, index=rows, columns=cols)` | a table with row and column names |
# | `a.columns.equals(b.index)` | are the names identical and in the same order? |
# | `table.sort_values("batch")` | reorder the rows by a column |
# | `table.loc[names]` | the rows with these names, in this order |

# %%
genes = [f"GENE{i}" for i in range(6)]
samples = [f"S{i}" for i in range(8)]
counts = pd.DataFrame(rng.poisson(50, (6, 8)), index=genes, columns=samples)
sample_table = pd.DataFrame({"condition": ["ctrl"] * 4 + ["trt"] * 4,
                             "batch": ["b1", "b1", "b2", "b2"] * 2}, index=samples)

print("contract holds:", counts.columns.equals(sample_table.index))
sorted_table = sample_table.sort_values("batch")          # the classic spreadsheet accident
print("after sorting the sample table by batch:", counts.columns.equals(sorted_table.index))
print("label now in position 2:", sorted_table["condition"].iloc[2],
      "  true label of S2:", sample_table.loc["S2", "condition"])

# %% [markdown]
# **What you see.** After sorting, the check fails, and anything that pairs
# columns with rows by *position* would analyse sample S2 with a wrong label.
#
# The safe habit is to keep the three tables in one object that checks the
# contract every time it is made, and to select samples **by name**. That is
# what Bioconductor's `SummarizedExperiment` does in R. Our `Assay` class is a
# small version of it, and the bioinformatics modules use it.
#
# Two new pieces of Python. `raise ValueError("...")` stops the program with
# an error message: the right reaction when data break a rule, because a loud
# failure is better than a silently wrong answer. And `@property` makes a
# method readable like an attribute, so `assay.n_samples` needs no brackets.

# %%
# Saved in the course library as biostat/assay.py
class Assay:
    """An assay (features x samples) with its sample and feature tables.

    The contract of eq. (2.1) is checked when the object is made: the assay's
    column names must equal the sample table's row names, and its row names
    the feature table's row names, in the same order. Subsetting goes by
    name, so the three tables can never drift apart.
    """

    def __init__(self, values, samples, features=None):
        if features is None:
            features = pd.DataFrame(index=values.index)
        if not values.columns.equals(samples.index):
            raise ValueError("assay columns and sample table rows differ: match them by name first")
        if not values.index.equals(features.index):
            raise ValueError("assay rows and feature table rows differ: match them by name first")
        self.values = values
        self.samples = samples
        self.features = features

    def __repr__(self):
        return f"Assay: {self.n_features} features x {self.n_samples} samples"

    @property
    def n_samples(self):
        return self.values.shape[1]

    @property
    def n_features(self):
        return self.values.shape[0]

    def select_samples(self, names):
        """A new Assay with only these samples, in this order."""
        names = list(names)
        return Assay(self.values[names], self.samples.loc[names], self.features)

    def select_features(self, names):
        """A new Assay with only these features, in this order."""
        names = list(names)
        return Assay(self.values.loc[names], self.samples, self.features.loc[names])

# %% [markdown]
# The class refuses the scrambled table, and accepts it once it is matched
# by name. `try` / `except` catches the error so we can print it instead of
# stopping the notebook.

# %%
experiment = Assay(counts, sample_table)
print(experiment)

try:
    Assay(counts, sorted_table)
except ValueError as problem:
    print("refused:", problem)

fixed = Assay(counts, sorted_table.loc[counts.columns])
print("matched by name:", fixed)
treated_only = experiment.select_samples(experiment.samples.index[experiment.samples["condition"] == "trt"])
print("treated samples only:", treated_only, list(treated_only.values.columns))

# %% [markdown]
# **What you see.** The scrambled table is refused with a clear message;
# matched by name, it is accepted. Selecting the treated samples keeps the
# assay and the sample table in step automatically.
#
# A heatmap of the assay is the usual first look at such data, with the
# sample table drawn as coloured strips underneath, aligned sample by sample.
# The strip is a small library function, used again under the clustered
# heatmaps of Topics 18 and 20.

# %%
# Saved in the course library as biostat/plots.py
def annotation_strip(ax, labels, colours=None, name=""):
    """One row of coloured boxes, one per column of a heatmap, for a label
    such as condition or batch. Returns the colour used for each label."""
    levels = list(pd.unique(pd.Series(labels)))
    colours = colours or ["#2166ac", "#b2182b", "#1b7837", "#e08214", "#762a83", "#636363"]
    lookup = {level: colours[i % len(colours)] for i, level in enumerate(levels)}
    for column, label in enumerate(labels):
        ax.add_patch(plt.Rectangle((column - 0.5, -0.5), 1, 1, color=lookup[label]))
        ax.text(column, 0, str(label), ha="center", va="center", fontsize=7, color="white")
    ax.set_xlim(-0.5, len(labels) - 0.5)
    ax.set_ylim(-0.5, 0.5)
    ax.set_yticks([0], [name])
    ax.set_xticks([])
    ax.grid(False)
    for side in ["top", "right", "bottom", "left"]:
        ax.spines[side].set_visible(False)
    return lookup

# %%
fig, axes = plt.subplots(3, 1, figsize=(7.5, 4.6), sharex=True, height_ratios=[5, 1, 1])
plots.heatmap(axes[0], np.log2(experiment.values + 1), genes, None, cmap="viridis",
              colorbar_label="log2(count + 1)", title="assay Y: genes x samples")
annotation_strip(axes[1], experiment.samples["condition"], name="condition")
annotation_strip(axes[2], experiment.samples["batch"], colours=["#999999", "#444444"], name="batch")
for ax in axes[1:]:
    fig.colorbar(plt.cm.ScalarMappable(), ax=ax).remove()     # keep the strips as wide as the heatmap
axes[2].set_xticks(range(experiment.n_samples), samples)
course.show(fig, "assay_triple")

# %% [markdown]
# **What you see.** The heatmap and the strips share the sample axis. That
# alignment is exactly what eq. (2.1) guarantees and what the `Assay` class
# checks.

# %% [markdown]
# ### Example 1: Match by name, not by position
#
# The sample table below arrived sorted by batch.

# %%
course.show_table(sorted_table)

# %% [markdown]
# **Goal.** Reorder `sorted_table` to match the columns of `counts`, and
# build an `Assay` from the two.

# %%
matched = sorted_table.loc[counts.columns]
rebuilt = Assay(counts, matched)
print(rebuilt, "; S2 is", rebuilt.samples.loc["S2", "condition"])

# %% [markdown]
# **What you see.** The `Assay` is accepted, and S2 is labelled ctrl
# again.
#
# **Why.** Indexing by names cannot be scrambled by sorting; indexing
# by position can. The class makes the check impossible to forget.

# %% [markdown]
# ## 2. Wide and long tables
#
# The assay is a **wide** table: one row per gene, one column per sample. Many
# analyses and almost every plot want a **long** table instead: one row per
# *measurement*, with columns saying which gene, which sample, and the value,
# plus any sample information copied alongside. The SuperPlot of Module 01
# needed exactly that shape. Both hold the same numbers. (Wickham 2014 calls
# the layout with one row per observation "tidy data".)
#
# `pd.melt` turns wide into long; `pivot` turns long back into wide. After
# melting, `merge` copies the sample table's columns onto every row of the
# matching sample, again matching by name.

# %%
long_counts = (experiment.values
               .reset_index(names="gene")
               .melt(id_vars="gene", var_name="sample", value_name="count"))
long_counts = long_counts.merge(experiment.samples, left_on="sample", right_index=True)
print(f"wide: {experiment.values.shape[0]} x {experiment.values.shape[1]}   "
      f"long: {long_counts.shape[0]} rows x {long_counts.shape[1]} columns")
course.show_table(long_counts.head(6))

back_to_wide = long_counts.pivot(index="gene", columns="sample", values="count")
print("pivot gives back the assay:", back_to_wide.equals(experiment.values))

# %% [markdown]
# **What you see.** 6 genes x 8 samples become 48 rows. The long table
# carries condition and batch on every row, so a plot or a model can use them
# directly: here is one gene by condition, coloured by batch.

# %%
one_gene = long_counts[long_counts["gene"] == "GENE0"]
fig, ax = plt.subplots(figsize=(5, 3.2))
for batch, colour in [("b1", plots.PALETTE["blue"]), ("b2", plots.PALETTE["orange"])]:
    rows = one_gene[one_gene["batch"] == batch]
    x = (rows["condition"] == "trt").astype(int) + rng.uniform(-0.08, 0.08, len(rows))
    ax.scatter(x, rows["count"], color=colour, s=40, label=batch)
ax.set_xticks([0, 1], ["ctrl", "trt"])
ax.set_ylabel("count")
ax.set_title("GENE0 from the long table")
ax.legend(title="batch", fontsize=8)
course.show(fig, "long_table")

# %% [markdown]
# ## 3. Support decides the model
#
# With the layout settled, the next question is what kind of numbers fill the
# table. The **support** is the set of values a variable can take, and it
# points to the natural model:
#
# | Measurement | Support | Natural model |
# |---|---|---|
# | read counts | $0, 1, 2, \dots$ | [Poisson](../../../docs/terms/poisson-distribution.md) / [negative binomial](../../../docs/terms/negative-binomial-distribution.md) (F3) |
# | methylated reads out of total | $0, \dots, N$ | [binomial](../../../docs/terms/binomial-distribution.md) / [beta-binomial](../../../docs/terms/beta-binomial-distribution.md) |
# | log intensity | any real number | normal ([linear model](../../../docs/terms/linear-regression.md)) |
# | proportion of a cell type | $(0, 1)$, summing to 1 | compositional (Topic 26) |
# | time to event | $[0, \infty)$ with [censoring](../../../docs/terms/censoring.md) | survival (Topic 28) |
#
# The figure simulates one example of each. The counts come from the
# library's `NegativeBinomial`; the methylation fractions from a binomial
# count out of a random total; the cell-type shares from a Dirichlet
# distribution (random proportions that sum to 1); the times from an
# exponential, cut short (censored) when follow-up ends first.

# %%
fig, axes = plt.subplots(1, 5, figsize=(14, 2.8))
read_counts = distributions.NegativeBinomial(8, 0.5).sample(2000, rng)
axes[0].hist(read_counts, bins=range(0, 45), color=plots.PALETTE["blue"])
axes[0].set_title("counts: 0, 1, 2, ...")

total_reads = rng.integers(5, 40, 2000)
methylated = rng.binomial(total_reads, rng.beta(6, 4, 2000))
axes[1].hist(methylated / total_reads, bins=30, color=plots.PALETTE["green"])
axes[1].set_title("methylated / total: 0 to 1")

axes[2].hist(distributions.Normal(8, 1.5).sample(2000, rng), bins=40, color=plots.PALETTE["orange"])
axes[2].set_title("log intensity: any real")

shares = rng.dirichlet([4, 3, 2], 12)
bottom = np.zeros(12)
for k, colour in enumerate(["blue", "red", "green"]):
    axes[3].bar(range(12), shares[:, k], bottom=bottom, color=plots.PALETTE[colour])
    bottom += shares[:, k]
axes[3].set_title("proportions: sum to 1")

event_time = rng.exponential(5, 400)
follow_up_ends = rng.uniform(0, 8, 400)
observed_time = np.minimum(event_time, follow_up_ends)
had_event = event_time <= follow_up_ends
axes[4].hist([observed_time[had_event], observed_time[~had_event]], bins=25, stacked=True,
             color=[plots.PALETTE["purple"], plots.PALETTE["light"]], label=["event", "censored"])
axes[4].set_title("time to event, censored")
axes[4].legend(fontsize=7)
course.show(fig, "supports")

# %% [markdown]
# **What you see.** Each shape is fixed by its support: counts pile up at
# small whole numbers with a long right tail; fractions live between 0 and 1;
# log intensities are roughly bell-shaped; compositions always reach 1; and
# censored times stop early. A transformation can move data to a scale where
# a simpler model works, but it also changes what the numbers mean. The rest
# of this module looks at the four transformations biology uses most.

# %% [markdown]
# ## 4. Log with a pseudocount
#
# Counts vary multiplicatively (F3) and can be 0, where the logarithm is not
# defined. The usual fix is to add a small **pseudocount** $c$ first (eqs.
# (2.2)-(2.3)):
#
# $$y \mapsto \log_2(y + c), \qquad \operatorname{Var}\big[\log_2(Y + c)\big] \approx \frac{1}{(\ln 2)^2}\cdot\frac{\mu + \phi\mu^2}{(\mu + c)^2}$$
#
# where $\mu$ is the mean count and $\phi$ the NB
# [dispersion](../../../docs/terms/dispersion.md). The approximation is the
# **delta method** (Topic 5, eq. (5.9)): the variance of a transformed
# variable is about (slope of the transform)$^2$ times the variance.
#
# The transformations of this module go into a `transforms` library file,
# starting with this one and its delta-method variance.

# %%
# Saved in the course library as biostat/transforms.py
def log2_pseudocount(counts, pseudocount=1.0):
    """log2(count + c): the log scale for counts that can be 0 (eq. (2.2))."""
    return np.log2(np.asarray(counts, dtype=float) + pseudocount)

def log2_variance_delta(mean, dispersion, pseudocount=1.0):
    """Eq. (2.3): approximate variance of log2(Y + c) for NB counts."""
    return (mean + dispersion * mean ** 2) / ((mean + pseudocount) ** 2 * np.log(2) ** 2)

# %% [markdown]
# We check eq. (2.3) on negative binomial counts with $\phi = 0.1$ at several
# means, for $c = 1$ and $c = 0.1$.

# %%
PHI = 0.1
rows = []
for mean in [1, 5, 20, 100, 1000]:
    counts_at_mean = distributions.NegativeBinomial(mean, PHI).sample(200_000, rng)
    for pseudocount in [1, 0.1]:
        rows.append({"mean mu": mean, "pseudocount c": pseudocount,
                     "simulated Var": np.var(log2_pseudocount(counts_at_mean, pseudocount)),
                     "eq. (2.3)": log2_variance_delta(mean, PHI, pseudocount)})
log_variance = pd.DataFrame(rows)
course.show_table(log_variance)

fig, ax = plt.subplots()
for pseudocount, colour in [(1, "blue"), (0.1, "red")]:
    part = log_variance[log_variance["pseudocount c"] == pseudocount]
    ax.plot(part["mean mu"], part["simulated Var"], "o-", color=plots.PALETTE[colour],
            label=f"simulated, c = {pseudocount}")
    ax.plot(part["mean mu"], part["eq. (2.3)"], "x--", color=plots.PALETTE[colour],
            label=f"eq. (2.3), c = {pseudocount}")
ax.axhline(PHI / np.log(2) ** 2, color="black", linestyle=":", label="floor phi/(ln 2)^2")
ax.set_xscale("log")
ax.set_xlabel("mean count")
ax.set_ylabel("variance of log2(y + c)")
ax.set_title("Low counts are noisy on the log scale; c controls how noisy")
ax.legend(fontsize=8)
course.show(fig, "log_variance")

# %% [markdown]
# **What you see.** At high counts simulation and formula agree and settle at
# the biological floor $\phi/(\ln 2)^2$. At low counts the delta method breaks
# down (it assumes the transform is nearly straight over the spread of the
# data), and the variance depends strongly on $c$: a small $c$ spreads the
# zeros far below the ones. The choice of $c$ is a modelling decision, which
# is one reason count models (Topic 20) are preferred for testing. For other
# steps the log does well: in a benchmark on single-cell data, a log with a
# pseudocount followed by PCA did as well as or better than more complex
# transformations (Ahlmann-Eltze and Huber 2023).

# %% [markdown]
# ### Example 2: What the pseudocount does to zeros
#
# **Goal.** For counts 0, 1, 2, 10, 100 compute `log2_pseudocount` with
# $c = 1$ and $c = 0.01$, and the gap between the transformed 0 and 1.

# %%
small_counts = np.array([0, 1, 2, 10, 100])
table = pd.DataFrame({"count": small_counts,
                      "c = 1": log2_pseudocount(small_counts, 1),
                      "c = 0.01": log2_pseudocount(small_counts, 0.01)})
course.show_table(table)
print("gap between 0 and 1:", table["c = 1"][1] - table["c = 1"][0], "vs",
      round(table["c = 0.01"][1] - table["c = 0.01"][0], 2))

# %% [markdown]
# **What you see.** With $c = 1$ the gap is 1; with $c = 0.01$ it is
# about 6.7: a single read looks like a 100-fold change.
#
# **Why.** With a tiny pseudocount, zeros become extreme
# [outliers](../../../docs/terms/outlier.md) on the log scale and dominate
# distances and [PCA](../../../docs/terms/principal-component-analysis.md)
# (Topic 17). Report $c$, and check that conclusions survive changing it.

# %% [markdown]
# ## 5. Beta values and M-values
#
# Methylation data have the same problem in a different form. A methylation
# beta value $\beta$ (the fraction of copies methylated at a CpG) is bounded
# in $(0, 1)$, and its variance shrinks near 0 and 1. The M-value spreads the
# ends (eq. (2.4)):
#
# $$M = \log_2\!\left(\frac{\beta}{1-\beta}\right), \qquad \beta = \frac{2^M}{1 + 2^M}$$
#
# where $\beta/(1-\beta)$ is the odds that a copy is methylated; the second
# formula turns M back into beta.

# %%
# Saved in the course library as biostat/transforms.py
def beta_to_m(beta):
    """Methylation beta value -> M-value, eq. (2.4)."""
    beta = np.asarray(beta, dtype=float)
    return np.log2(beta / (1 - beta))

def m_to_beta(m_value):
    """M-value -> beta value (the inverse of eq. (2.4))."""
    m_value = np.asarray(m_value, dtype=float)
    return 2 ** m_value / (1 + 2 ** m_value)

# %% [markdown]
# We simulate 3,000 [CpGs](../../../docs/terms/cpg.md) in 6 samples with the
# *same* noise on the M scale, convert to beta, and plot the SD across samples
# against the mean on each scale.

# %%
cpg_level = rng.uniform(-6, 6, 3000)
m_values = cpg_level[:, None] + rng.normal(0, 0.6, (3000, 6))
beta_values = m_to_beta(m_values)

fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
axes[0].scatter(np.mean(beta_values, axis=1), np.std(beta_values, axis=1, ddof=1), s=3,
                color=plots.PALETTE["red"], alpha=0.4)
axes[0].set_xlabel("mean beta")
axes[0].set_ylabel("SD across samples")
axes[0].set_title("beta: spread depends on the mean")
axes[1].scatter(np.mean(m_values, axis=1), np.std(m_values, axis=1, ddof=1), s=3,
                color=plots.PALETTE["blue"], alpha=0.4)
axes[1].set_xlabel("mean M")
axes[1].set_title("M: roughly constant spread")
course.show(fig, "beta_vs_m")

# %% [markdown]
# **What you see.** On the beta scale the SD is a hump; on the M scale it is
# flat. Linear models assume a constant variance, so **model on M, report on
# beta** (Du et al. 2010; Topic 23).

# %% [markdown]
# ## 6. arcsinh for cytometry
#
# Cytometry intensities break the log in a third way: after compensation they
# can be negative. The arcsinh is linear near 0 and logarithmic far out (eq.
# (2.5)):
#
# $$y \mapsto \operatorname{arcsinh}\!\left(\frac{y}{c}\right) = \ln\!\left(\frac{y}{c} + \sqrt{\frac{y^2}{c^2} + 1}\right)$$
#
# where $c$ is the cofactor (5 is usual for mass cytometry, and 150 has been
# suggested for flow; Nowicka et al. 2019).

# %%
# Saved in the course library as biostat/transforms.py
def arcsinh_transform(intensity, cofactor=5.0):
    """Cytometry transform, eq. (2.5): linear near 0, log-like far out."""
    return np.arcsinh(np.asarray(intensity, dtype=float) / cofactor)

# %% [markdown]
# A negative population (centred on 0) and a positive one (around 800), raw
# and transformed with two cofactors:

# %%
intensity = np.concatenate([rng.normal(0, 20, 3000), rng.lognormal(np.log(800), 0.5, 3000)])
fig, axes = plt.subplots(1, 3, figsize=(12, 3.2))
axes[0].hist(intensity, bins=80, color=plots.PALETTE["grey"])
axes[0].set_title("raw intensity")
for ax, cofactor, colour in [(axes[1], 5, "purple"), (axes[2], 150, "orange")]:
    ax.hist(arcsinh_transform(intensity, cofactor), bins=80, color=plots.PALETTE[colour])
    ax.set_title(f"arcsinh(x / {cofactor})")
course.show(fig, "arcsinh")

# %% [markdown]
# **What you see.** Raw, the negative population is squashed against 0. After
# arcsinh the two populations separate; the cofactor sets how much of the
# low-intensity noise is stretched out, which changes the gates you would
# draw (Topic 22).

# %% [markdown]
# ## 7. Compositional closure
#
# The last kind of data is the most treacherous. Sequencing a microbiome or
# counting cell types often tells you only *relative* abundance: each sample's
# shares add to 1 (eqs. (2.6)-(2.7)):
#
# $$\sum_{d=1}^{D} x_d = 1, \qquad \sum_{d=1}^{D}\operatorname{Cov}(x_c, x_d) = 0 \ \text{ for every } c$$
#
# where $x_d$ is the share of part $d$ (a taxon, a cell type) and $D$ the
# number of parts. Since $\operatorname{Cov}(x_c, x_c)$ is a positive variance,
# the other [covariances](../../../docs/terms/covariance.md) of part $c$ must sum
# to a negative number: negative
# [correlations](../../../docs/terms/correlation.md) are manufactured by
# arithmetic.

# %%
# Saved in the course library as biostat/transforms.py
def close_composition(counts):
    """Divide each row by its total, so every row sums to 1 (eq. (2.6))."""
    counts = np.asarray(counts, dtype=float)
    return counts / np.sum(counts, axis=1, keepdims=True)

# %% [markdown]
# Five cell types with *independent* absolute counts in 500 samples, as
# counts and as shares. `np.corrcoef(matrix.T)` gives the correlations between
# the columns, drawn with the library heatmap.

# %%
absolute = rng.lognormal(np.log([100, 80, 60, 40, 20]), 0.5, (500, 5))
shares = close_composition(absolute)
type_names = [f"type {i + 1}" for i in range(5)]

fig, axes = plt.subplots(1, 2, figsize=(10, 3.9))
for ax, matrix, title in [(axes[0], absolute, "absolute counts"), (axes[1], shares, "shares (closed)")]:
    plots.heatmap(ax, np.corrcoef(matrix.T), type_names, type_names, vmin=-1, vmax=1,
                  annotate=True, colorbar_label="correlation", title=title)
course.show(fig, "closure")
print("covariances of type 1 with every type (sum):", round(np.cov(shares.T)[0].sum(), 6))

# %% [markdown]
# **What you see.** Independent counts give correlations near 0; the same data
# as shares show negative correlations everywhere, and the covariances of each
# part sum to 0 exactly. Correlation networks built on relative abundances are
# therefore misleading (Lovell et al. 2015; Gloor et al. 2017; Topics 10 and
# 26).
#
# With the data laid out and on a sensible scale,
# [Module 03](03_exploratory_data_analysis.ipynb) looks at them: the plots
# and summaries to make before any test.
#

# %% [markdown]
# ## What to take away
#
# 1. Keep assay, sample and feature tables aligned **by name** (eq. (2.1)); a
#    class that checks the contract makes mistakes loud.
# 2. Wide tables suit matrices; long tables suit plots and models.
# 3. The support of a measurement suggests its model.
# 4. $\log_2(y + c)$: low counts stay noisy and $c$ matters (eq. (2.3)).
# 5. Model methylation on M, report on beta; use arcsinh for cytometry.
# 6. Shares that sum to 1 manufacture negative correlations (eq. (2.7)).
#
# ## Sources
#
# - Ahlmann-Eltze C, Huber W (2023). Comparison of transformations for single-cell RNA-seq data. *Nature Methods* 20(5):665-672. [doi](https://doi.org/10.1038/s41592-023-01814-1)
# - Du P, et al. (2010). Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics* 11:587. [doi](https://doi.org/10.1186/1471-2105-11-587)
# - Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are compositional: and this is not optional. *Frontiers in Microbiology* 8:2224. [doi](https://doi.org/10.3389/fmicb.2017.02224)
# - Lovell D, et al. (2015). Proportionality: a valid alternative to correlation for relative data. *PLoS Computational Biology* 11(3):e1004075. [doi](https://doi.org/10.1371/journal.pcbi.1004075)
# - Nowicka M, et al. (2019). CyTOF workflow: differential discovery in high-throughput high-dimensional cytometry datasets. *F1000Research* 6:748. [doi](https://doi.org/10.12688/f1000research.11622.3)
# - Toker L, Feng M, Pavlidis P (2016). Whose sample is it anyway? Widespread misannotation of samples in transcriptomics studies. *F1000Research* 5:2103. [doi](https://doi.org/10.12688/f1000research.9471.2)
# - Westra HJ, et al. (2011). MixupMapper: correcting sample mix-ups in genome-wide datasets increases power to detect small genetic effects. *Bioinformatics* 27(15):2104-2111. [doi](https://doi.org/10.1093/bioinformatics/btr323)
# - Wickham H (2014). Tidy data. *Journal of Statistical Software* 59(10):1-23. [doi](https://doi.org/10.18637/jss.v059.i10)
#
# **Next:** [Module 03](03_exploratory_data_analysis.ipynb).
