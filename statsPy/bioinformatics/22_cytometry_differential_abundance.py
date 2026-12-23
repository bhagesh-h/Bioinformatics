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
# # Applied 22: Flow and mass cytometry: counting cells and measuring their state
#
# **Curriculum link:** Topic 22, equations (22.1)-(22.4)
# ([Topic 22](../../../docs/topics/topic-22-flow-mass-and-imaging-cytometry.md))
# **Core modules used:** 01 (what is n?), 02 (arcsinh), 13 ([offset](../../../docs/terms/offset.md)), 18 ([clustering](../../../docs/terms/clustering.md)), 19 ([batch effects](../../../docs/terms/batch-effect.md)), 33 (shrinking [variances](../../../docs/terms/variance.md)).
#
# **Reading order:** step 50 of 74, about 75 minutes.
# **Next:** [Applied 23 Methylation](23_methylation_epigenomics.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 21 we had hundreds of cells per sample and thousands of genes. We added up the cells of each sample, because the patients are the replicates.
#
# Cytometry turns the numbers around: many thousands of cells, but only some tens of proteins. The proteins are marked with antibodies, and the instrument reads one cell after the other. A flow cytometer reads fluorescent dyes. A mass cytometer (CyTOF) reads metals; the first
# large study measured 34 parameters in each cell (Bendall et al. 2011).
#
# Our example copies a well-known experiment. Bodenmiller et al. (2012) measured blood cells of eight donors, resting and after stimulation. We ask two questions:
#
# 1. Are there **more cells** of some type after stimulation?
# 2. Do the cells of some type **change their state**, for example switch on a signal?

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a scale for numbers around and below zero, eq. (2.5) | `transforms.arcsinh_transform` |
# | finding cell types | `cluster.k_means` |
# | from cells to one number per sample, eq. (22.1) | counts and medians |
# | how many cells are enough? eq. (22.4) | simulation |
# | more cells of a type? eq. (22.2) | a count model with an offset |
# | a changed state? eq. (22.3) | a [linear model](../../../docs/terms/linear-regression.md) with [shrunken](../../../docs/terms/shrinkage-and-empirical-bayes.md) variances |
# | the day of measurement | a batch term in the design |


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
import statsmodels.api as sm              # statsmodels: count models
import course                            # course helpers: course.show(), course.show_table()
from biostat import cluster, models, plots, testing, transforms              # course library

course.setup("22_cytometry_differential_abundance")
rng = np.random.default_rng(22)

# %% [markdown]
# ## 1. The experiment
#
# We simulate 8 donors with 2 samples each, resting and stimulated, and about 3,000 cells per sample. There are 5 cell types. Five proteins tell us the **type** of a cell (CD3, CD4, CD8, CD19, CD14). Two proteins tell us its **state**: pS6 and pERK are proteins with a
# phosphate group, a sign that a signal is switched on.
#
# We build in two real changes, both in B cells: the stimulation makes them 1.6 times as common, and it raises their pS6. Nothing else reacts.
#
# One more detail: the samples were measured on two days.

# %%
donors, samples = 8, 16
donor, stimulated = np.repeat(np.arange(donors), 2), np.tile([0, 1], donors)            # one entry per sample
day_2 = np.where(donor < 7, stimulated, 1 - stimulated)                                # who was measured on day 2
cell_types = ["CD4 T", "CD8 T", "B", "NK", "monocytes"]
type_markers, state_markers = ["CD3", "CD4", "CD8", "CD19", "CD14"], ["pS6", "pERK"]
profile = np.array([[4, 4, 0.5, 0.5, 0.5], [4, 0.5, 4, 0.5, 0.5], [0.5, 0.5, 0.5, 4, 0.5], [0.5, 0.5, 2, 0.5, 0.5], [0.5, 2, 0.5, 0.5, 4]])
B = 2                                                                                  # the row of the B cells

share = np.array([0.30, 0.20, 0.15, 0.10, 0.25]) * np.exp(rng.normal(0, 0.2, (donors, 5)))[donor]
share[stimulated == 1, B] *= 1.6
share = share / share.sum(axis=1, keepdims=True)
state = 1.5 + rng.normal(0, 0.2, (donors, 5, 2))[donor] + rng.normal(0, 0.1, (samples, 5, 2))   # donor and sample shifts
state[stimulated == 1, B, 0] += 1.0                                                    # pS6 in stimulated B cells
state[:, :, 1] += 0.6 * day_2[:, None]                                                 # the detail with the days

sample = np.repeat(np.arange(samples), rng.poisson(3000, samples))                     # the sample of each cell
true_type = np.array([rng.choice(5, p=share[i]) for i in sample])
signal = np.column_stack([profile[true_type] + rng.normal(0, 0.5, (len(sample), 5)), state[sample, true_type] + rng.normal(0, 0.6, (len(sample), 2))])
raw = 5 * np.sinh(signal) + rng.normal(0, 2, signal.shape)                             # what the instrument reports

print(f"{len(sample)} cells, {donors} donors")
print(f"readings from {raw.min():.0f} to {raw.max():.0f}; below zero: {np.mean(raw < 0):.0%}")

# %% [markdown]
# **What you see.** Almost 50,000 cells, but only eight donors. The readings run from below zero to several hundreds or more. Values below zero are no error: the software subtracts a background, and for cells without the protein the rest can be negative.

# %% [markdown]
# ## 2. A scale that can handle zero
#
# On the raw scale a few high values hide everything else. The logarithm would help, but it does not exist for zero and below. Cytometry uses the **arcsinh** (eq. (2.5)):
#
# $$z = \operatorname{arcsinh}\!\left(\frac{x}{c}\right) = \ln\!\left(\frac{x}{c} + \sqrt{\left(\frac{x}{c}\right)^2 + 1}\right)$$
#
# where $x$ is the reading and $c$ the **cofactor**. Around zero, up to about $c$, the scale is almost linear. Far above $c$ it is like a logarithm. Common choices are $c = 5$ for mass cytometry and about 150 for flow cytometry.

# %% [markdown]
# ### Example 1: Five readings by hand
#
# **Goal.** Transform the readings $-10$, 0, 5, 50 and 500 with $c = 5$.

# %%
for x in [-10, 0, 5, 50, 500]:
    print(f"reading {x:>4}: {np.arcsinh(x / 5):6.2f}")

# %% [markdown]
# **What you see.** $-1.44$, 0, 0.88, 3.00, 5.30.
#
# **Why.** From 50 to 500 is a factor of 10, and the scale goes up by 2.3, which is $\ln 10$. This is what a logarithm does. And $-10$ is no problem.
#
# What happens with another cofactor? We look at CD19, the protein that marks B cells.

# %%
fig, axes = plt.subplots(1, 3, figsize=(14, 3.6))
panels = [("raw readings", raw[:, 3]), ("cofactor 5", transforms.arcsinh_transform(raw[:, 3], 5)), ("cofactor 0.1", transforms.arcsinh_transform(raw[:, 3], 0.1))]
for ax, (name, values), colour in zip(axes, panels, ["grey", "blue", "red"]):
    ax.hist(values, bins=100, color=plots.PALETTE[colour])
    ax.set_title(name)
    ax.set_xlabel("CD19")
axes[0].set_ylabel("cells")
course.show(fig, "arcsinh")

# %% [markdown]
# **What you see.** Left: one spike at zero and a long flat tail. Middle: two groups, cells without CD19 and B cells with CD19. Right: with a cofactor that is much too small, the noise around zero is stretched, and the cells *without* CD19 fall into two groups. One of
# them is not real.
#
# So the scale is part of the analysis. Finak et al. (2010) compared transformations on flow cytometry data and found that the choice changes the result of automatic cell sorting. Look at the [histograms](../../../docs/terms/histogram.md) before you go on.

# %% [markdown]
# ## 3. Find the cell types
#
# For a long time people drew borders by hand on plots of two proteins ("gating"). With many proteins this is slow and hard to repeat, so programs do it by clustering. Weber and Robinson (2016) compared such methods; several worked well, and FlowSOM was also extremely fast. We use
# [k-means](../../../docs/terms/k-means-and-silhouette.md) from Module 18.
#
# **One rule:** cluster on the type proteins only. If we also used pS6, a B cell with high pS6 could land in another cluster than a B cell with low pS6. Then we could not ask how pS6 changes *in B cells*.

# %%
z = transforms.arcsinh_transform(raw, 5)
labels, centres, _ = cluster.k_means(z[:, :5], 5, rng, n_starts=10)
names = np.array([np.argmin(np.sum((profile - centre) ** 2, axis=1)) for centre in centres])      # compare with the known profiles
found_type = names[labels]
print(f"cells in the right group: {np.mean(found_type == true_type):.1%}")

fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
medians = np.array([np.median(z[found_type == k, :5], axis=0) for k in range(5)])
plots.heatmap(axes[0], medians, cell_types, type_markers, cmap="viridis", annotate=False, colorbar_label="median (arcsinh)", title="What each cluster looks like")
shown = rng.choice(len(z), 4000, replace=False)
for k, colour in enumerate(["blue", "purple", "green", "orange", "red"]):
    part = shown[found_type[shown] == k]
    axes[1].scatter(z[part, 1], z[part, 2], s=3, color=plots.PALETTE[colour], label=cell_types[k])
axes[1].set_xlabel("CD4 (arcsinh)")
axes[1].set_ylabel("CD8 (arcsinh)")
axes[1].legend(markerscale=4, fontsize=9)
axes[1].set_title("4,000 of the cells")
course.show(fig, "clusters")

# %% [markdown]
# **What you see.** Left: this table is how clusters get their names. High CD3 and CD4 means CD4 T cell, high CD19 means B cell. Right: two of the five proteins already separate most groups.
#
# Our groups are clean. Real ones are not, and the number of clusters is a choice. Repeat the analysis with another number and report whether the result stays.

# %% [markdown]
# ## 4. From cells to samples
#
# The donor is the replicate, not the cell. So we go from 48,000 cells to two small tables (eq. (22.1)):
#
# $$Y_{ci} = \text{number of cells of type } c \text{ in sample } i, \qquad \bar m_{cji} = \text{median of protein } j \text{ in these cells}$$
#
# The first table answers "more cells?", the second one "changed state?".

# %%
counts = np.array([[np.sum((found_type == k) & (sample == i)) for i in range(samples)] for k in range(5)])
state_median = np.array([[[np.median(z[(found_type == k) & (sample == i), 5 + j]) for i in range(samples)] for j in range(2)] for k in range(5)])
sample_names = [f"D{d + 1} {'stim' if s else 'rest'}" for d, s in zip(donor, stimulated)]
print(pd.DataFrame(counts, index=cell_types, columns=sample_names).iloc[:, :6].to_string())

# %% [markdown]
# **What you see.** The first three donors. B cells go up from "rest" to "stim" in each of them.

# %% [markdown]
# ### Example 2: How many cells are enough?
#
# **Goal.** Some cell types are rare. We count $Y$ cells of a type. How exact is this count?
#
# Counting alone gives a relative error of (eq. (22.4))
#
# $$\text{relative error} \approx \frac{1}{\sqrt{Y}}$$
#
# But the donors differ too. If the true share varies between donors by 20%, the relative error of one sample is $\sqrt{1/Y + 0.2^2}$. This is the same sum as in RNA-seq (Module 20): counting noise plus real variation.

# %%
for cells_counted in (25, 100, 400, 10000):
    print(f"{cells_counted:>6} cells: counting error {1 / np.sqrt(cells_counted):.0%}, with donors {np.sqrt(1 / cells_counted + 0.2 ** 2):.0%}")

fig, axes = plt.subplots(1, 2, figsize=(13, 3.8))
for total, colour in [(20_000, "orange"), (500_000, "blue")]:
    axes[0].hist(100 * rng.binomial(total, 0.001, 4000) / total, np.linspace(0, 0.2, 41), color=plots.PALETTE[colour], alpha=0.6, label=f"{total:,} cells measured")
axes[0].axvline(0.1, color="black", ls="--", label="truth")
axes[0].set_xlabel("measured share of a rare type (%)")
axes[0].set_ylabel("simulated samples")
axes[0].legend()
grid = np.geomspace(5, 10_000, 100)
axes[1].plot(grid, 100 / np.sqrt(grid), color=plots.PALETTE["grey"], label="counting error only")
axes[1].plot(grid, 100 * np.sqrt(1 / grid + 0.2 ** 2), color=plots.PALETTE["red"], label="counting error and donors")
axes[1].set_xscale("log")
axes[1].set_ylim(0, 50)
axes[1].set_xlabel("cells counted of this type")
axes[1].set_ylabel("relative error of one sample (%)")
axes[1].legend()
course.show(fig, "rare_cells")

# %% [markdown]
# **What you see.** Left: a cell type with a share of 0.1%. With 20,000 cells we count about 20 of them, and the result is anything between 0.05% and 0.15%. With 500,000 cells it is close to the truth. Right: beyond some hundreds of counted cells the red line is flat.
# More cells no longer help, only more donors do.
#
# **Why it matters.** Fix the smallest number of cells you accept *before* you look at the results.

# %% [markdown]
# ## 5. Are there more cells of some type?
#
# We model the counts with the total as offset (eq. (22.2)):
#
# $$\log \mathbb{E}[Y_{ci}] = \log(\text{all cells in sample } i) + \text{donor} + \beta_c\,\text{stimulated}$$
#
# $\beta_c$ is the change in the *share* of type $c$. The donor is in the model because each donor gave both samples. This is the count model of Modules 20 and 21. The program `diffcyt` (Weber et al. 2019) does the same kind of test: it makes many small clusters and
# uses methods from RNA-seq for each of them.

# %%
design = np.column_stack([np.ones(samples), stimulated] + [donor == d for d in range(1, donors)]).astype(float)
total = counts.sum(axis=0)
fits = [sm.GLM(row, design, family=sm.families.Poisson(), offset=np.log(total)).fit(scale="X2") for row in counts]      # quasi-Poisson
abundance = pd.DataFrame({"log2 change": [f.params[1] / np.log(2) for f in fits], "error": [f.bse[1] / np.log(2) for f in fits]}, index=cell_types)
abundance["p"] = [2 * stats.t.sf(abs(f.params[1] / f.bse[1]), f.df_resid) for f in fits]
abundance["p adjusted"] = testing.bh_adjust(abundance["p"].to_numpy())
course.show_table(abundance, digits=3)

fig, axes = plt.subplots(1, 2, figsize=(13, 3.8))
for d in range(donors):
    axes[0].plot([0, 1], 100 * (counts[B] / total)[donor == d], "o-", color=plots.PALETTE["green"], alpha=0.7)
axes[0].set_xticks([0, 1], ["resting", "stimulated"])
axes[0].set_xlim(-0.3, 1.3)
axes[0].set_ylabel("share of B cells (%)")
axes[0].set_title("One line per donor")
axes[1].errorbar(range(5), abundance["log2 change"], yerr=stats.t.ppf(0.975, 7) * abundance["error"], fmt="o", capsize=4, color=plots.PALETTE["purple"])
axes[1].axhline(0, color="black", ls="--")
axes[1].set_xticks(range(5), cell_types)
axes[1].set_ylabel("log2 change of the share")
axes[1].set_title("All types, with 95% intervals")
course.show(fig, "abundance")

# %% [markdown]
# **What you see.** The share of B cells goes up in every donor. The estimate is a bit below $\log_2 1.6 = 0.68$, and all other types go down a little.
#
# **Why.** We built in no loss of other cells. But the shares add up to 100%, so when B cells grow, the others must shrink (Module 21, section 6). With a counted volume of blood you could give numbers of cells instead of shares.

# %% [markdown]
# ## 6. Do the cells change their state?
#
# Now the medians. For each cell type and each state protein we fit a linear model (eq. (22.3)):
#
# $$\bar m_{cji} = \text{donor} + \beta_{cj}\,\text{stimulated} + \varepsilon$$
#
# This gives $5 \times 2 = 10$ tests. Each one estimates its variance from only 7 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). As in Module 33 we let the tests share information (Smyth 2004): each variance is pulled towards the typical one (eq. (20.6)),
#
# $$\tilde s^2 = \frac{d_0 s_0^2 + d s^2}{d_0 + d}$$
#
# where $s^2$ is the variance of one test with $d = 7$ degrees of freedom, $s_0^2$ the median variance of all tests, and $d_0$ says how strongly we pull. We take $d_0 = 4$; the package `limma` estimates it from the data.

# %%
def state_tests(design):
    result = models.fit_every_gene(state_median.reshape(10, samples).T, design)          # one column per test
    d, d0 = samples - design.shape[1], 4
    result["se"] = np.sqrt((d0 * np.median(result.se ** 2) + d * result.se ** 2) / (d0 + d))
    result["p"] = 2 * stats.t.sf(np.abs(result.estimate / result.se), d0 + d)
    result["p adjusted"] = testing.bh_adjust(result.p.to_numpy())
    result["half width"] = stats.t.ppf(0.975, d0 + d) * result.se
    result.index = [f"{name}, {marker}" for name in cell_types for marker in state_markers]
    return result

without_day = state_tests(design)
course.show_table(without_day[["estimate", "se", "p", "p adjusted"]], digits=3)

fig, ax = plt.subplots(figsize=(8, 3.8))
for j, colour in enumerate(["blue", "orange"]):
    part = without_day.iloc[j::2]
    ax.errorbar(np.arange(5) + 0.2 * j - 0.1, part.estimate, yerr=part["half width"], fmt="o", capsize=4, color=plots.PALETTE[colour], label=state_markers[j])
ax.axhline(0, color="black", ls="--")
ax.set_xticks(range(5), cell_types)
ax.set_ylabel("change after stimulation (arcsinh)")
ax.legend()
course.show(fig, "state")

# %% [markdown]
# **What you see.** pS6 goes up in B cells, as built in. But pERK goes up in **every** cell type, and we did not build in any reaction of pERK.
#
# When everything moves together, think of the instrument first.

# %% [markdown]
# ### Example 3: How many tests?
#
# **Goal.** A real panel has 20 clusters, 15 state proteins and 3 comparisons. How many tests is this? What would [Bonferroni](../../../docs/terms/bonferroni-correction.md) ask for?

# %%
tests = 20 * 15 * 3
print(f"{tests} tests, Bonferroni threshold {0.05 / tests:.6f}")

# %% [markdown]
# **What you see.** 900 tests, and a threshold of about 0.00006.
#
# **Why it matters.** Correct for all clusters, proteins and comparisons together, not for each protein alone. The usual choice is the [false discovery rate](../../../docs/terms/false-discovery-rate.md) over the whole table (Module 08).

# %% [markdown]
# ## 7. The day of measurement
#
# The samples were measured on two days. Let us look at who was measured when.

# %%
print(pd.crosstab(np.where(stimulated == 1, "stimulated", "resting"), np.where(day_2 == 1, "day 2", "day 1"), rownames=["samples"], colnames=["measured"]).to_string())

fig, ax = plt.subplots(figsize=(8, 3.8))
average = state_median[:, 1, :].mean(axis=0)                                           # pERK, average of the five types
for d in range(donors):
    rows = np.flatnonzero(donor == d)
    ax.plot([0, 1], average[rows], "-", color=plots.PALETTE["light"], zorder=1)
    for x, i in enumerate(rows):
        ax.scatter(x, average[i], s=60, color=plots.PALETTE["red" if day_2[i] else "blue"], zorder=2)
for label, colour in [("measured on day 1", "blue"), ("measured on day 2", "red")]:
    ax.scatter([], [], s=60, color=plots.PALETTE[colour], label=label)
ax.set_xticks([0, 1], ["resting", "stimulated"])
ax.set_xlim(-0.3, 1.9)
ax.set_ylabel("pERK, mean of the medians")
ax.legend(loc="center right")
course.show(fig, "days")

# %% [markdown]
# **What you see.** Seven of the eight stimulated samples were measured on day 2. In the one donor measured the other way round, pERK goes *down* after stimulation. So pERK follows the day, not the stimulation.
#
# Such shifts are common. Finck et al. (2013) followed one blood sample on a mass cytometer for a month. The median signal changed by up to 4.9-fold. After a correction with metal beads, which are measured together with the cells, it was 1.3-fold.
#
# We put the day into the model (Module 19).

# %%
with_day = state_tests(np.column_stack([design, day_2]))

fig, ax = plt.subplots(figsize=(8.5, 3.8))
for table, shift, colour, label in [(without_day, -0.1, "red", "without the day"), (with_day, 0.1, "blue", "with the day in the model")]:
    part = table.iloc[1::2]
    ax.errorbar(np.arange(5) + shift, part.estimate, yerr=part["half width"], fmt="o", capsize=4, color=plots.PALETTE[colour], label=label)
ax.axhline(0, color="black", ls="--")
ax.set_xticks(range(5), cell_types)
ax.set_ylabel("change of pERK (arcsinh)")
ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
course.show(fig, "day_in_model")
course.show_table(pd.DataFrame({"p adjusted, without day": without_day["p adjusted"], "p adjusted, with day": with_day["p adjusted"]}), digits=3)

# %% [markdown]
# **What you see.** The pERK changes are gone, and pS6 in B cells is still there. But the model could only do this because of one donor. If all stimulated samples had been measured on day 2, nobody could separate the two.

# %% [markdown]
# ### Example 4: Plan the days
#
# **Goal.** Eight donors, two samples each, two days. In $k$ donors the stimulated sample is measured on day 2, in the others on day 1. How exact is the effect of the stimulation when the day is in the model?
#
# The error follows from the design alone, before any measurement: it is $\sigma\sqrt{[(X^\top X)^{-1}]_{22}}$, with the [design matrix](../../../docs/terms/design-matrix.md) $X$ and the noise $\sigma$ of one sample.

# %%
for k in [4, 5, 6, 7, 8]:
    x = np.column_stack([design, np.where(donor < k, stimulated, 1 - stimulated)])
    if np.linalg.matrix_rank(x) < x.shape[1]:
        print(f"{k} and {8 - k} donors: not possible to estimate")
    else:
        print(f"{k} and {8 - k} donors: error {np.sqrt(np.linalg.inv(x.T @ x)[1, 1]):.2f} sigma")

# %% [markdown]
# **What you see.** The balanced plan (4 and 4) has the smallest error, 0.50. The plan with 7 and 1 has 0.76. With 8 and 0 there is no answer at all.
#
# **Why.** Only donors measured in different orders tell the day and the stimulation apart. An even better plan: measure both samples of a donor on the *same* day. Then the day cancels out in each donor.
#
# With more days than two, also measure the same reference sample every time. Schuyler et al. (2019) and Van Gassen et al. (2020, CytoNorm) use such shared samples to learn and remove the shift of each day.

# %% [markdown]
# ## 8. What to do when
#
# | Situation | Do this |
# |---|---|
# | raw readings | arcsinh with a cofactor for the instrument; look at the histograms |
# | signals leak from one channel into another (spillover) | correct it before everything else. It is smaller in mass cytometry, but it is there (Chevrier et al. 2018) |
# | cell types | cluster on type proteins only; check with another number of clusters |
# | "are there more cells?" | counts per sample, count model with offset |
# | "are the cells activated?" | medians per sample, linear model with shrunken variances |
# | cells change gradually, without clear groups | a method without fixed clusters, for example Milo, which uses small overlapping neighbourhoods (Dann et al. 2022) |
# | several days of measurement | both conditions on every day, a reference sample on every day, the day in the model |
# | images instead of single cells in liquid | imaging mass cytometry measures tens of proteins in tissue (Giesen et al. 2014). Many cells of one patient are still one patient |

# %% [markdown]
# ## What to take away
#
# 1. Donors are replicates. Cells are not, no matter how many.
# 2. arcsinh works for values around zero. The cofactor can create or hide groups.
# 3. Cluster on type proteins, test on state proteins.
# 4. Two tables carry the whole analysis: counts and medians per sample.
# 5. Rare cells need many measured cells: 100 counted cells give 10% counting error.
# 6. If one protein changes in all cell types, check the day of measurement.
#
# ## Sources
#
# - Bendall SC, et al. (2011). Single-cell mass cytometry of differential immune and drug responses across a human hematopoietic continuum. *Science* 332(6030):687-696. [doi](https://doi.org/10.1126/science.1198704)
# - Bodenmiller B, et al. (2012). Multiplexed mass cytometry profiling of cellular states perturbed by small-molecule regulators. *Nature Biotechnology* 30(9):858-867. [doi](https://doi.org/10.1038/nbt.2317)
# - Chevrier S, et al. (2018). Compensation of signal spillover in suspension and imaging mass cytometry. *Cell Systems* 6(5):612-620. [doi](https://doi.org/10.1016/j.cels.2018.02.010)
# - Dann E, Henderson NC, Teichmann SA, Morgan MD, Marioni JC (2022). Differential abundance testing on single-cell data using k-nearest neighbor graphs. *Nature Biotechnology* 40(2):245-253. [doi](https://doi.org/10.1038/s41587-021-01033-z)
# - Finak G, Perez JM, Weng A, Gottardo R (2010). Optimizing transformations for automated, high throughput analysis of flow cytometry data. *BMC Bioinformatics* 11:546. [doi](https://doi.org/10.1186/1471-2105-11-546)
# - Finck R, et al. (2013). Normalization of mass cytometry data with bead standards. *Cytometry Part A* 83(5):483-494. [doi](https://doi.org/10.1002/cyto.a.22271)
# - Giesen C, et al. (2014). Highly multiplexed imaging of tumor tissues with subcellular resolution by mass cytometry. *Nature Methods* 11(4):417-422. [doi](https://doi.org/10.1038/nmeth.2869)
# - Schuyler RP, et al. (2019). Minimizing batch effects in mass cytometry data. *Frontiers in Immunology* 10:2367. [doi](https://doi.org/10.3389/fimmu.2019.02367)
# - Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:Article3. [doi](https://doi.org/10.2202/1544-6115.1027)
# - Van Gassen S, Gaudilliere B, Angst MS, Saeys Y, Aghaeepour N (2020). CytoNorm: a normalization algorithm for cytometry data. *Cytometry Part A* 97(3):268-278. [doi](https://doi.org/10.1002/cyto.a.23904)
# - Weber LM, Robinson MD (2016). Comparison of clustering methods for high-dimensional single-cell flow and mass cytometry data. *Cytometry Part A* 89(12):1084-1096. [doi](https://doi.org/10.1002/cyto.a.23030)
# - Weber LM, Nowicka M, Soneson C, Robinson MD (2019). diffcyt: Differential discovery in high-dimensional cytometry via high-resolution clustering. *Communications Biology* 2:183. [doi](https://doi.org/10.1038/s42003-019-0415-5)
#
# **Next:** [Applied 23 Methylation](23_methylation_epigenomics.ipynb).
