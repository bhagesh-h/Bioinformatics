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
# # Applied 21: Single-cell RNA-seq: replicated inference
#
# **Curriculum link:** Topic 21, equations (21.1)-(21.4)
# ([Topic 21](../../../docs/topics/topic-21-single-cell-rna-seq-replicated-inference.md))
# **Core modules used:** 01 ([pseudoreplication](../../../docs/terms/pseudoreplication.md)), 14 ([mixed models](../../../docs/terms/mixed-model.md)), 18 (double dipping), 20 (bulk RNA-seq).
#
# **Reading order:** step 49 of 74, about 60 minutes.
# **Next:** [Applied 22 Cytometry](22_cytometry_differential_abundance.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 01 started with a trap: ten cells from one mouse are not ten mice. Module 20 compared eight bulk samples, and each sample was one column of counts.
#
# In single-cell RNA-seq, one sample is not one column but hundreds of cells, each with its own counts. Kang et al. (2018) measured blood cells of eight lupus patients, with and without interferon-beta. This gives thousands of
# cells, and a test on thousands of cells looks very strong. **But what is $n$?** It is still eight. We copy this design and see what happens if we forget it.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | why cells of one patient are alike | simulating patients, samples and cells |
# | what a test on cells reports, eq. (1.8) | one test per gene |
# | [pseudobulk](../../../docs/terms/pseudobulk.md), eq. (21.1) | adding up rows by sample |
# | the mixed model, eq. (21.2) | one mixed model per gene |
# | more cells or more patients? | [power](../../../docs/terms/power.md) by simulation |
# | does a cell type become more common? eqs. (21.3)-(21.4) | a count model with an [offset](../../../docs/terms/offset.md) |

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
import statsmodels.api as sm             # statsmodels: count models
import course                            # course helpers: course.show(), course.show_table()
from biostat import models, plots, rnaseq              # course library

course.setup("21_single_cell_pseudobulk")
rng = np.random.default_rng(21)

# %% [markdown]
# ## 1. The experiment
#
# There are 8 patients with 2 samples each: control and stimulated. We look at monocytes, one type of blood cell, and at 1,000 genes. The stimulation doubles the first 30 genes. It also doubles the *number* of monocytes; we come back to this in
# section 6.
#
# Each patient has its own expression level for each gene, and each sample a small extra shift, for example from handling. All cells of a sample share both. This is why cells of one sample are alike.

# %%
patients, genes = 8, 1000
patient, stimulated = np.repeat(np.arange(patients), 2), np.tile([0, 1], patients)     # one entry per sample
changed = np.arange(genes) < 30

per_patient = 400 * np.exp(rng.normal(0, 0.3, patients))[patient]
cell_types = ["monocytes", "T cells", "B cells"]
numbers = np.column_stack([rng.poisson(per_patient * share * (1 + stimulated * (name == "monocytes"))) for name, share in zip(cell_types, [0.3, 0.5, 0.2])])

level = rng.normal(-1, 1.2, genes) + rng.normal(0, 0.3, (patients, genes))[patient] + rng.normal(0, 0.2, (16, genes)) + np.log(2) * np.outer(stimulated, changed)
sample = np.repeat(np.arange(16), numbers[:, 0])                                       # the sample of each monocyte
depth = np.exp(rng.normal(0, 0.3, len(sample)))
cells = rng.poisson(depth[:, None] * np.exp(level[sample]) * rng.gamma(5, 1 / 5, (len(sample), genes)))
print(f"{len(sample)} monocytes from {patients} patients, {genes} genes")

logged = np.log1p(cells / (cells.sum(axis=1, keepdims=True) / cells.sum(axis=1).mean()))
typical = np.flatnonzero(~changed)[np.argmax(logged[:, ~changed].mean(axis=0) > 1)]

fig, ax = plt.subplots(figsize=(10, 4))
for i in range(16):
    values = logged[sample == i, typical]
    colour = plots.PALETTE["red" if stimulated[i] else "blue"]
    ax.scatter(i + rng.uniform(-0.3, 0.3, len(values)), values, s=4, color=colour, alpha=0.35)
    ax.hlines(values.mean(), i - 0.38, i + 0.38, color="black", lw=2.5)
ax.set_xticks(range(16), [f"P{p + 1}\n{'stim' if t else 'ctrl'}" for p, t in zip(patient, stimulated)], fontsize=9)
ax.set_ylabel("log expression in one cell")
ax.set_title("One gene that the stimulation does not change (black: mean of the sample)")
course.show(fig, "one_gene")

# %% [markdown]
# **What you see.** Each point is one cell. The black lines, the sample means, go up and down from patient to patient. This gene does not react to the stimulation at all.

# %% [markdown]
# ## 2. The wrong test: every cell counts
#
# We compare all stimulated cells with all control cells, gene by gene, with a [t-test](../../../docs/terms/t-test.md). We look only at the 970 genes that do *not* change. A correct test calls 5% of them significant at $p < 0.05$.

# %%
in_stimulated = stimulated[sample] == 1
p_cells = stats.ttest_ind(logged[in_stimulated], logged[~in_stimulated], equal_var=False).pvalue
print(f"test on cells: {np.mean(p_cells[~changed] < 0.05):.0%} of the unchanged genes are 'significant'")

# %% [markdown]
# **What you see.** About 3 in 10 instead of 1 in 20.
#
# **Why.** The test sees more than 2,000 values and thinks that the means are known very exactly. But the shift of a sample is one single random event, and it moves hundreds of cells together. If $m$ cells per sample have the [correlation](../../../docs/terms/correlation.md) $\rho$ within a sample (the intraclass
# correlation, Module 14), then the [test statistic](../../../docs/terms/test-statistic.md) is too large by about the factor $\sqrt{1+(m-1)\rho}$ (eq. (1.8)).

# %% [markdown]
# ### Example 1: A tiny correlation, a big error
#
# **Goal.** 2,000 cells per patient, and a correlation of only 0.02 between cells of one patient. An honest t statistic would be 0.5. What does the test on cells report?

# %%
factor = np.sqrt(1 + (2000 - 1) * 0.02)
print(f"factor {factor:.1f}, reported t {0.5 * factor:.1f}")

# %% [markdown]
# **What you see.** 3.2, which looks "highly significant".
#
# **Why.** More cells do not fix this. They make it worse.

# %% [markdown]
# ## 3. The simple cure: pseudobulk
#
# Add up the counts of all monocytes of one sample (eq. (21.1)):
#
# $$K^{\text{pb}}_{gi} = \sum_{k\,\in\,\text{cells of sample } i} K_{gk}$$
#
# where $K_{gk}$ is the count of gene $g$ in cell $k$. The result is a table with one column per sample, like in bulk RNA-seq. So we can use everything from Module 20, with the patient in the design.

# %%
pseudobulk = np.array([cells[sample == i].sum(axis=0) for i in range(16)]).T            # genes x samples
design = np.column_stack([np.ones(16), stimulated] + [patient == p for p in range(1, patients)]).astype(float)
keep = (pseudobulk >= 10).sum(axis=1) >= 8
p_bulk = rnaseq.differential_expression(pseudobulk[keep], design).p.to_numpy()
print(f"pseudobulk: {np.mean(p_bulk[~changed[keep]] < 0.05):.0%} of the unchanged genes are 'significant'")

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
for ax, p, name, colour in [(axes[0], p_cells[~changed], "test on cells", "red"), (axes[1], p_bulk[~changed[keep]], "pseudobulk", "blue")]:
    ax.hist(p, np.linspace(0, 1, 21), color=plots.PALETTE[colour], edgecolor="white")
    ax.axhline(len(p) / 20, color="black", ls="--", label="expected without any effect")
    ax.set_title(name)
    ax.set_xlabel("p-value of the unchanged genes")
    ax.legend()
axes[0].set_ylabel("genes")
course.show(fig, "cells_or_pseudobulk")

# %% [markdown]
# **What you see.** The [p-values](../../../docs/terms/p-value.md) from the test on cells pile up near 0, although nothing happens in these genes. With pseudobulk they are about flat, as they should be.
#
# This is not a problem of our simulation. Squair et al. (2021) showed on real data that widely used methods can report hundreds of genes when there is no biological difference. What decides is whether a method takes the variation between replicates into account.

# %% [markdown]
# ### Example 2: Pseudobulk by hand
#
# **Goal.** Five cells, two genes, two samples. Add up the counts per sample. Why the sum and not the mean?

# %%
table = pd.DataFrame({"sample": ["A", "A", "B", "B", "B"], "gene 1": [1, 2, 0, 5, 1], "gene 2": [4, 3, 1, 2, 0]})
print(table.groupby("sample").sum())

# %% [markdown]
# **What you see.** A: 3 and 7. B: 6 and 3.
#
# **Why the sum?** It is still a count, so the count model fits. And it remembers how much data there was: a sum from 500 cells is large and precise, a sum from 5 cells is small and noisy. A mean hides this.

# %% [markdown]
# ## 4. The other cure: a mixed model
#
# We can keep the single cells if the model knows about the samples. This is the [random intercept](../../../docs/terms/fixed-and-random-effects.md) of Module 14 (eq. (21.2)):
#
# $$\log \mathbb{E}[K_{gk}] = \log s_k + \text{patient} + \beta_g\,\text{stimulated} + u_{i(k)}, \qquad u_i \sim \mathcal{N}(0, \sigma_u^2)$$
#
# where $s_k$ is the [size factor](../../../docs/terms/size-factor.md) of cell $k$, $i(k)$ its sample, and $u_i$ the random shift of sample $i$. We fit the simpler version for log values, for the 30 changed genes and 200 others. The p-value needs a reference distribution: the [normal distribution](../../../docs/terms/normal-distribution.md), or the [t distribution](../../../docs/terms/t-distribution.md) with $8-1=7$ degrees
# of freedom, because there are only eight patients. We use our function from Module 14. General programs sometimes fail for genes in which the samples hardly differ, so always look at their warnings.

# %%
chosen = np.flatnonzero(keep & (np.arange(genes) < 230))
fits = [models.random_intercept_model(design[sample], logged[:, g], sample) for g in chosen]     # Module 14; column 1 is the stimulation

p_all_bulk = np.full(genes, np.nan)
p_all_bulk[keep] = p_bulk
methods = {"test on cells": p_cells[chosen], "mixed model, normal": np.array([fit["p_normal"][1] for fit in fits]),
           "mixed model, t with 7 df": np.array([fit["p"][1] for fit in fits]), "pseudobulk": p_all_bulk[chosen]}
rates = pd.DataFrame({name: {"changed genes found": np.mean(p[changed[chosen]] < 0.05), "false alarms": np.mean(p[~changed[chosen]] < 0.05)} for name, p in methods.items()}).T
course.show_table(rates, digits=2)

fig, ax = plt.subplots(figsize=(8.5, 3.6))
for i, (column, colour) in enumerate([("changed genes found", "green"), ("false alarms", "red")]):
    ax.barh(np.arange(4) + 0.4 * i - 0.2, rates[column], 0.4, color=plots.PALETTE[colour], label=column)
ax.axvline(0.05, color="black", ls="--", label="5%")
ax.set_yticks(range(4), rates.index)
ax.invert_yaxis()
ax.set_xlim(0, 1.6)
ax.set_xlabel("share of genes with p < 0.05")
ax.legend(loc="center right")
course.show(fig, "four_tests")

# %% [markdown]
# **What you see.** The test on cells finds the changed genes and many others. The three honest methods find the changed genes too, with far fewer false alarms. (With 200 unchanged genes, a false alarm rate is only known to about 1.5 points.)
#
# The mixed model with the normal distribution gives more false alarms than with the t distribution. Luke (2017) found this in simulations: with few groups, use [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) from Satterthwaite or Kenward-Roger. In R, the package `lmerTest` gives them.
#
# **Which one should you take?** Junttila et al. (2022) compared 18 methods. Pseudobulk methods were the best overall, and both pseudobulk and mixed models were better than tests on cells. Zimmerman et al. (2021) preferred mixed models, because pseudobulk was too
# careful in their study. Murphy and Skene (2022) repeated the comparison with a balanced measure and found pseudobulk better. For most studies pseudobulk is a safe and fast choice.

# %% [markdown]
# ## 5. More cells or more patients?
#
# Sequencing more cells is easy. Finding more patients is hard. What does each one bring? We simulate whole experiments in which 10% of the genes change by a factor of 1.5, and count how many of these genes we find with pseudobulk.

# %%
def share_found(n_patients, n_cells):
    person, treated = np.repeat(np.arange(n_patients), 2), np.tile([0, 1], n_patients)
    effect = np.where(np.arange(genes) < 100, np.log(1.5) * rng.choice([-1, 1], genes), 0)
    mean = np.exp(rng.normal(-1, 1.2, genes) + rng.normal(0, 0.3, (n_patients, genes))[person] + rng.normal(0, 0.2, (2 * n_patients, genes)) + np.outer(treated, effect))
    counts = rng.poisson(n_cells * mean).T
    kept = (counts >= 10).sum(axis=1) >= n_patients
    x = np.column_stack([np.ones(2 * n_patients), treated] + [person == p for p in range(1, n_patients)]).astype(float)
    return np.sum(rnaseq.differential_expression(counts[kept], x).p_adjusted.to_numpy()[(effect != 0)[kept]] < 0.05) / 100

cell_numbers = [10, 30, 100, 300, 1000]
found = pd.DataFrame({f"{n} patients": [np.mean([share_found(n, m) for _ in range(8)]) for m in cell_numbers] for n in (4, 8, 16)}, index=[f"{m} cells per sample" for m in cell_numbers])
course.show_table(found, digits=2)

fig, ax = plt.subplots(figsize=(8, 4))
for name, colour in zip(found.columns, ["grey", "orange", "blue"]):
    ax.plot(cell_numbers, found[name], "o-", color=plots.PALETTE[colour], label=name)
ax.set_xscale("log")
ax.set_xticks(cell_numbers, cell_numbers)
ax.set_ylim(0, 1)
ax.set_xlabel("cells per sample")
ax.set_ylabel("share of the changed genes found")
ax.legend()
course.show(fig, "cells_or_patients")

# %% [markdown]
# **What you see.** More cells help a lot at the beginning: with 10 cells per sample we find almost nothing. Later each step brings less, because the differences between patients remain. More patients help everywhere. 16 patients with 100 cells per sample find
# about as many genes as 8 patients with 1,000 cells per sample. That is one fifth of the cells.

# %% [markdown]
# ## 6. Is a cell type more common?
#
# There are three different questions in such a study (eq. (21.3)):
#
# - **Marker genes:** which genes differ between monocytes and T cells?
# - **Differential state:** which genes change *inside* monocytes after stimulation? This was the question so far.
# - **Differential abundance:** are there more monocytes after stimulation?
#
# For the last question the data is one number per sample: the cells of this type, $Y_{i}$. We model it with the total number of cells as offset (eq. (21.4)):
#
# $$\log \mathbb{E}[Y_i] = \log(\text{all cells in sample } i) + \text{patient} + \beta\,\text{stimulated}$$
#
# So $\beta$ is a change in the *share* of the cell type. We compare this with the same model without the offset, which describes the *number* of cells.

# %%
total = numbers.sum(axis=1)
rows = []
for j, name in enumerate(cell_types):
    for kind, offset in [("share", np.log(total)), ("number", None)]:
        fit = sm.GLM(numbers[:, j], design, family=sm.families.Poisson(), offset=offset).fit(scale="X2")
        rows.append({"cell type": name, "measure": kind, "log2 change": fit.params[1] / np.log(2), "error": fit.bse[1] / np.log(2)})
abundance = pd.DataFrame(rows)
course.show_table(abundance.pivot(index="cell type", columns="measure", values="log2 change").loc[cell_types], digits=2)

fig, axes = plt.subplots(1, 2, figsize=(13, 3.8))
left = np.zeros(2)
for j, colour in enumerate(["orange", "blue", "green"]):
    average = [numbers[stimulated == t, j].mean() for t in (0, 1)]
    axes[0].barh(["control", "stimulated"], average, left=left, color=plots.PALETTE[colour], label=cell_types[j])
    left = left + average
axes[0].invert_yaxis()
axes[0].set_xlabel("cells per sample (average)")
axes[0].legend(fontsize=9, loc="upper right")
for kind, colour, shift in [("share", "purple", -0.1), ("number", "grey", 0.1)]:
    part = abundance[abundance.measure == kind]
    axes[1].errorbar(np.arange(3) + shift, part["log2 change"], yerr=2 * part["error"], fmt="o", capsize=4, color=plots.PALETTE[colour], label=f"change in {kind}")
axes[1].axhline(0, color="black", ls="--")
axes[1].set_xticks(range(3), cell_types)
axes[1].set_ylabel("log2 change")
axes[1].legend()
course.show(fig, "abundance")

# %% [markdown]
# **What you see.** The number of monocytes doubles, and the numbers of T and B cells stay about the same. But the *shares* of T and B cells go down. They must, because all shares together are 100%.
#
# A single-cell experiment usually measures only shares: the machine loads a fixed number of cells. Then the data cannot tell "more monocytes" from "fewer of all others". This is the problem of **[compositional data](../../../docs/terms/compositional-data.md)** (Module 26). Buettner et al. (2021) built a method for cell types that takes it into account (scCODA).

# %% [markdown]
# ### Example 3: A share can fall without any loss
#
# **Goal.** A sample has 500 T cells, 200 B cells and 300 monocytes. The monocytes double. What happens to the share of the T cells?

# %%
print(f"before {500 / (500 + 200 + 300):.0%}, after {500 / (500 + 200 + 600):.0%}")

# %% [markdown]
# **What you see.** From 50% to 38%.
#
# **Why.** Not one T cell was lost. Only the total became larger.

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | two conditions, several patients each | pseudobulk per cell type and sample, then DESeq2, edgeR or limma |
# | the same patients in both conditions | put the patient into the design |
# | some samples have very few cells of a type | leave these samples out by a rule that you fix before you see results; at least 10 cells is common |
# | the question needs single cells (for example a value that differs from cell to cell) | mixed model with a random effect for the sample |
# | only one patient per condition | no test between conditions is possible; describe the data and call it a pilot |
# | p-values of marker genes for clusters | do not take them as evidence: the same data made the clusters, so the p-values are too small (Zhang et al. 2019; Module 18) |
# | cell type abundance | count model with offset or a compositional method; say that you measure shares |
# | planning | patients first, cells second |

# %% [markdown]
# ## What to take away
#
# 1. Patients are replicates. Cells are not.
# 2. A test on cells turns differences between patients into false discoveries.
# 3. Pseudobulk: add up the counts per sample and cell type, then use the bulk methods.
# 4. A mixed model also works. With few patients, use the t distribution.
# 5. More cells help less and less. More patients always help.
# 6. Shares of cell types cannot move alone.
#
# ## Sources
#
# - Buettner M, Ostner J, Mueller CL, Theis FJ, Schubert B (2021). scCODA is a Bayesian model for compositional single-cell data analysis. *Nature Communications* 12:6876. [doi](https://doi.org/10.1038/s41467-021-27150-6)
# - Junttila S, Smolander J, Elo LL (2022). Benchmarking methods for detecting differential states between conditions from multi-subject single-cell RNA-seq data. *Briefings in Bioinformatics* 23(5):bbac286. [doi](https://doi.org/10.1093/bib/bbac286)
# - Kang HM, et al. (2018). Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nature Biotechnology* 36(1):89-94. [doi](https://doi.org/10.1038/nbt.4042)
# - Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
# - Murphy AE, Skene NG (2022). A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. *Nature Communications* 13:7851. [doi](https://doi.org/10.1038/s41467-022-35519-4)
# - Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
# - Zhang JM, Kamath GM, Tse DN (2019). Valid post-clustering differential analysis for single-cell RNA-seq. *Cell Systems* 9(4):383-392. [doi](https://doi.org/10.1016/j.cels.2019.07.012)
# - Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications* 12:738. [doi](https://doi.org/10.1038/s41467-021-21038-1)
#
# **Next:** [Applied 22 Cytometry](22_cytometry_differential_abundance.ipynb).
