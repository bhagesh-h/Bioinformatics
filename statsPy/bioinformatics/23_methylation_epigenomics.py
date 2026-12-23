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
# # Applied 23: DNA methylation: scales, cell mixtures and regions
#
# **Curriculum link:** Topic 23, equations (23.1)-(23.3)
# ([Topic 23](../../../docs/topics/topic-23-dna-methylation-and-epigenomics.md))
# **Core modules used:** 02 (beta and [M-values](../../../docs/terms/beta-value-and-m-value.md)), 08 (many tests), 12 (regression), 13 (counts), 32 ([confounders](../../../docs/terms/confounder.md) and [mediators](../../../docs/terms/mediator.md)).
#
# **Reading order:** step 51 of 72, about 75 minutes.
# **Next:** [Module 58 Peaks: CUT&RUN, CUT&Tag and ChIP-seq](58_peaks_and_binding.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 22 the share of one cell type went up, and the shares of all others had to go down. Mixtures of cells come back here, and this time they are hidden inside every single number.
#
# DNA methylation is a small chemical mark on the letter C, mostly where a C is followed by a G (a **[CpG](../../../docs/terms/cpg.md)**). In one DNA molecule a CpG has the mark or not. In a blood sample with many cells we measure the **share** of molecules with the mark. Arrays measure this share
# at more than 450,000 CpGs (Phipson et al. 2016).
#
# We compare 30 patients and 30 controls. The question is simple: at which CpGs do they differ? The answer needs care at every step.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | a scale for shares, eq. (23.1) | `transforms.beta_to_m`, `transforms.m_to_beta` |
# | a sample is a mixture of cell types, eq. (23.3) | [least squares](../../../docs/terms/least-squares.md) on reference profiles |
# | the same test for each CpG, with and without cell shares | `models.fit_every_gene` |
# | counts of methylated reads, eq. (23.2) | `stats.betabinom` |
# | regions instead of single CpGs | [permutation](../../../docs/terms/permutation-test.md) |
# | groups that differ in spread | a [t-test](../../../docs/terms/t-test.md) on distances from the median |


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
from scipy.optimize import minimize       # scipy: maximum likelihood
import course                            # course helpers: course.show(), course.show_table()
from biostat import models, plots, testing, transforms              # course library

course.setup("23_methylation_epigenomics")
rng = np.random.default_rng(23)

# %% [markdown]
# ## 1. Two scales for one number
#
# An array reports two signals for each CpG: $M_{\text{int}}$ from methylated and $U_{\text{int}}$ from unmethylated molecules. From these we get two numbers (eq. (23.1)):
#
# $$\beta = \frac{M_{\text{int}}}{M_{\text{int}} + U_{\text{int}} + \alpha}, \qquad M = \log_2\frac{\beta}{1-\beta}$$
#
# The **beta value** $\beta$ is the share of methylated molecules, between 0 and 1. The constant $\alpha$ (often 100) keeps weak signals stable. The **M-value** has no limits; $M=0$ means $\beta=0.5$.
#
# We simulate 3,000 CpGs in 20 samples. On the M scale, all of them have the same noise.

# %%
centre = rng.normal(0, 2.5, 3000)
m_values = centre[:, None] + rng.normal(0, 0.4, (3000, 20))
beta_values = transforms.m_to_beta(m_values)

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
for ax, values, name, colour in [(axes[0], beta_values, "beta value", "orange"), (axes[1], m_values, "M-value", "blue")]:
    ax.scatter(values.mean(axis=1), values.std(axis=1, ddof=1), s=4, color=plots.PALETTE[colour], alpha=0.5)
    ax.set_xlabel(f"mean {name} of a CpG")
    ax.set_ylabel("standard deviation")
    ax.set_ylim(0)
course.show(fig, "beta_and_m")

# %% [markdown]
# **What you see.** Left: an arch. Near 0 and 1 the values are squeezed, in the middle they have room. Right: the spread is the same everywhere.
#
# **Why it matters.** A [linear model](../../../docs/terms/linear-regression.md) assumes equal spread. Du et al. (2010) mixed samples with known methylation and compared both scales: tests on M-values worked much better for CpGs near 0 and 1. Their advice is the rule until today: **test on M-values, report beta values.**

# %% [markdown]
# ### Example 1: Back to beta
#
# **Goal.** A CpG goes up by 1 on the M scale. What is this in beta, if we start at 0.5? And if we start at 0.9?

# %%
for start in (0.5, 0.9):
    after = transforms.m_to_beta(transforms.beta_to_m(start) + 1)
    print(f"from {start} to {after:.3f}: change {after - start:+.3f}")

# %% [markdown]
# **What you see.** $+0.167$ and $+0.047$.
#
# **Why.** The same step on the M scale is a small step in beta near the border. So always report the beta values of both groups, not only the change in M.

# %% [markdown]
# ## 2. Blood is a mixture
#
# Blood contains several cell types, and each type has its own methylation. So the beta value of a blood sample is an average over the types. With only two types, neutrophils and lymphocytes:
#
# $$\beta_{\text{blood}} = w\,\beta_{\text{neutrophil}} + (1-w)\,\beta_{\text{lymphocyte}}$$
#
# where $w$ is the share of neutrophils. If the patients have more neutrophils, for example from an inflammation, then every CpG that differs between the two cell types will differ between patients and controls.
#
# We simulate 2,000 CpGs. 300 of them differ between the cell types. The disease itself changes 60 others.

# %%
people, cpgs = 60, 2000
patient = np.repeat([0, 1], 30)
w = np.clip(rng.normal(0.50 + 0.16 * patient, 0.08), 0.2, 0.9)                          # share of neutrophils
kind = np.array(["differs between cell types"] * 300 + ["changed by the disease"] * 60 + ["nothing"] * 1640)

base, gap = rng.normal(0, 2, cpgs), np.where(kind == "differs between cell types", 1.5, 0)
neutrophil, lymphocyte = transforms.m_to_beta(base + gap), transforms.m_to_beta(base - gap)     # pure cell types
mixture = np.outer(w, neutrophil) + np.outer(1 - w, lymphocyte)
m_blood = transforms.beta_to_m(mixture) + 0.8 * np.outer(patient, kind == "changed by the disease") + rng.normal(0, 0.4, (people, cpgs))
beta_blood = transforms.m_to_beta(m_blood)

example = np.argmin(np.abs(base[:300]))                                                # a CpG in the middle of the scale
colours = np.where(patient == 1, plots.PALETTE["red"], plots.PALETTE["blue"])
fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
axes[0].scatter(patient + rng.uniform(-0.12, 0.12, people), w, s=18, color=colours)
axes[0].set_xticks([0, 1], ["controls", "patients"])
axes[0].set_xlim(-0.5, 1.5)
axes[0].set_ylabel("share of neutrophils")
axes[1].scatter(w, beta_blood[:, example], s=18, color=colours)
axes[1].set_xlabel("share of neutrophils")
axes[1].set_ylabel("beta value of one CpG")
axes[1].set_title("The disease does nothing to this CpG")
course.show(fig, "mixture")

# %% [markdown]
# **What you see.** Left: patients (red) have more neutrophils. Right: this CpG follows the share of neutrophils. The red points are higher because the *mixture* differs, not because any cell has changed.
#
# This is a real problem. Jaffe and Irizarry (2014) looked at five published blood studies of age. The mixture of cells changes with age, and it explained much of the variation in methylation.

# %% [markdown]
# ## 3. Read the mixture from the data
#
# Usually nobody counted the cells. But the methylation itself tells us the mixture, if we know the profiles of pure cell types. Houseman et al. (2012) had this idea. For each sample we look for the shares $\mathbf{w}$ that explain it best (eq. (23.3)):
#
# $$\hat{\mathbf{w}} = \arg\min_{\mathbf{w}\ge 0,\ \sum_c w_c = 1}\ \lVert\mathbf{y} - \mathbf{R}\,\mathbf{w}\rVert^2$$
#
# where $\mathbf{y}$ holds the beta values of the sample, and $\mathbf{R}$ has one column per pure cell type. With two types this is only a regression line without intercept: $y - \beta_{\text{lymphocyte}} = w\,(\beta_{\text{neutrophil}} - \beta_{\text{lymphocyte}})$. Module 42 treats more
# types.

# %%
marker = kind == "differs between cell types"                                          # known from pure cells
difference = neutrophil[marker] - lymphocyte[marker]
w_estimated = np.clip((beta_blood[:, marker] - lymphocyte[marker]) @ difference / np.sum(difference ** 2), 0, 1)
print(f"largest error: {np.max(np.abs(w_estimated - w)):.3f}")

fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.scatter(w, w_estimated, s=18, color=colours)
ax.plot([0.35, 0.85], [0.35, 0.85], color="black", ls="--")
ax.set_xlabel("true share of neutrophils")
ax.set_ylabel("share estimated from methylation")
course.show(fig, "estimated_shares")

# %% [markdown]
# **What you see.** The estimates are close to the truth. In real life this depends on good profiles of pure cells, from the same tissue.

# %% [markdown]
# ## 4. Test each CpG
#
# For each CpG we fit a linear model to the M-values, once without and once with the estimated share $\hat w$:
#
# $$M = b_0 + b_1\,\text{patient} + b_2\,\hat w + \varepsilon$$

# %%
designs = {"without cell shares": np.column_stack([np.ones(people), patient]),
           "with cell shares": np.column_stack([np.ones(people), patient, w_estimated])}
order = ["changed by the disease", "differs between cell types", "nothing"]
found = pd.DataFrame({name: pd.Series(testing.bh_adjust(models.fit_every_gene(m_blood, x).p.to_numpy()) < 0.05).groupby(kind).sum() for name, x in designs.items()}).T[order]
course.show_table(found, digits=0)

fig, ax = plt.subplots(figsize=(9, 3))
left = np.zeros(2)
for name, colour in zip(order, ["green", "orange", "grey"]):
    ax.barh(found.index, found[name], left=left, color=plots.PALETTE[colour], label=name)
    left = left + found[name].to_numpy()
ax.invert_yaxis()
ax.set_xlabel("CpGs found (adjusted p < 0.05)")
ax.legend(loc="lower right")
course.show(fig, "with_and_without_shares")

# %% [markdown]
# **What you see.** Without the shares, most of the "disease CpGs" are only marks of the neutrophils. With the shares, nearly all of these disappear, and nearly all of the 60 true ones stay.
#
# **Should you always do this?** Think first (Module 32):
#
# - The mixture differs for another reason, and you want changes *inside* cells: put the shares into the model.
# - The disease changes the mixture, and this is a part of its effect: the shares are a mediator. With them in the model you see only the rest of the effect.
# - The mixture itself is interesting: then the shares are your result.
#
# **How small must p be?** We tested 2,000 CpGs. The newer EPIC arrays have many more. Mansell et al. (2019) simulated studies without any effect and propose $p < 9\times10^{-8}$ for EPIC arrays.

# %% [markdown]
# ## 5. Counting reads
#
# Sequencing gives counts: of $N$ reads at a CpG, $y$ are methylated. The simplest test adds up all reads of a group and compares two shares. This makes the old mistake again: reads are not people. Two people differ in their true share, no matter how many reads we have.
#
# The **[beta-binomial](../../../docs/terms/beta-binomial-distribution.md) model** has both parts (eq. (23.2)):
#
# $$y \sim \mathrm{Binomial}(N, \pi), \qquad \pi \sim \mathrm{Beta}(a, b), \qquad \operatorname{logit}\frac{a}{a+b} = b_0 + b_1\,\text{group}$$
#
# Each person has an own share $\pi$. The [variance](../../../docs/terms/variance.md) of $y$ is $N\pi_0(1-\pi_0)\,[1+(N-1)\rho]$, with the mean share $\pi_0 = a/(a+b)$ and $\rho = 1/(a+b+1)$. The number $\rho$ says how much people differ.

# %% [markdown]
# ### Example 2: When do people matter more than reads?
#
# **Goal.** Let $\rho = 0.05$. By which factor is the variance larger than for a plain [binomial](../../../docs/terms/binomial-distribution.md), with 2 reads and with 200 reads?

# %%
for reads in (2, 200):
    print(f"{reads} reads: factor {1 + (reads - 1) * 0.05:.2f}")

# %% [markdown]
# **What you see.** 1.05 and 10.95.
#
# **Why.** With 2 reads, the few reads are the problem, and the binomial is nearly right. With 200 reads, the differences between people dominate, and the binomial is wrong by a factor of 11.
#
# Now we compare three tests on 10 against 10 people. The number of reads per person varies from 2 to 200. We use 300 CpGs without a difference, and 300 CpGs in which the share differs by 0.2.

# %%
group = np.repeat([0, 1], 10)

def beta_binomial_p(y, N):
    def loss(parameters, x):
        mean, total = 1 / (1 + np.exp(-x @ parameters[:-1])), np.exp(parameters[-1])      # total is a + b
        return -np.sum(stats.betabinom.logpmf(y, N, mean * total, (1 - mean) * total))
    one, two = np.ones((20, 1)), np.column_stack([np.ones(20), group])
    small = minimize(loss, [0, 2], args=(one,), method="Nelder-Mead").fun
    big = minimize(loss, [0, 0, 2], args=(two,), method="Nelder-Mead").fun
    return stats.chi2.sf(max(0, 2 * (small - big)), 1)                                    # likelihood ratio test

def three_tests(change):
    N = np.exp(rng.uniform(np.log(2), np.log(200), 20)).round().astype(int)
    middle = rng.uniform(0.3, 0.7)
    mean = middle + change * (group - 0.5)
    y = rng.binomial(N, rng.beta(19 * mean, 19 * (1 - mean)))                              # a + b = 19 gives rho = 0.05
    table = [[y[group == g].sum(), (N - y)[group == g].sum()] for g in (0, 1)]
    return [stats.chi2_contingency(table, correction=False).pvalue, stats.ttest_ind((y / N)[group == 1], (y / N)[group == 0]).pvalue, beta_binomial_p(y, N)]

rows = {name: np.mean(np.array([three_tests(change) for _ in range(300)]) < 0.05, axis=0) for name, change in [("false alarms", 0), ("true changes found", 0.2)]}
reads_table = pd.DataFrame(rows, index=["all reads added up", "t-test on shares", "beta-binomial"])
course.show_table(reads_table, digits=2)

fig, ax = plt.subplots(figsize=(8.5, 3.2))
for i, (name, colour) in enumerate([("true changes found", "green"), ("false alarms", "red")]):
    ax.barh(np.arange(3) + 0.4 * i - 0.2, reads_table[name], 0.4, color=plots.PALETTE[colour], label=name)
ax.axvline(0.05, color="black", ls="--", label="5%")
ax.set_yticks(range(3), reads_table.index)
ax.invert_yaxis()
ax.set_xlim(0, 1.4)
ax.set_xlabel("share of CpGs with p < 0.05")
ax.legend(loc="center right")
course.show(fig, "three_tests")

# %% [markdown]
# **What you see.** Adding up all reads gives false alarms in about one of three CpGs without a difference. The t-test on one share per person is honest, but it finds fewer changes, because it trusts a person with 2 reads as much as a person with 200. The beta-binomial
# finds many more. Its false alarms are near 9%, a bit too many: with 20 people the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio test is only an approximation (as in Module 21, few people need care).
#
# Programs for real data use this idea: Dolzhenko and Smith (2014) for beta-binomial regression, and Feng et al. (2014, DSS), who also share information between CpGs. This helps most with few replicates.

# %% [markdown]
# ## 6. Neighbours belong together
#
# CpGs close to each other often change together. A whole region with a small change is easier to believe than one CpG with a big one. So we can average the t statistics of 7 neighbours. But neighbours are also alike when nothing happens. If we treat them as independent, we fool
# ourselves again.
#
# The honest way: shuffle the group labels many times, and each time write down the largest average along the whole stretch. This keeps the likeness of the neighbours as it is. Jaffe et al. (2012) call the search "bump hunting".

# %%
positions, half = 200, 20
label = np.repeat([0, 1], half)
region = (np.arange(positions) >= 90) & (np.arange(positions) <= 110)

def t_statistics(labels, y):                                                            # one row of labels per shuffle
    labels = np.atleast_2d(labels)
    mean_difference = (labels @ y - (1 - labels) @ y) / half
    rest = np.sum((y - y.mean(axis=0)) ** 2, axis=0) - half / 2 * mean_difference ** 2
    return mean_difference / np.sqrt(rest / (2 * half - 2) * 2 / half)

def average_of_7(t):
    padded = np.cumsum(np.pad(t, ((0, 0), (1, 0))), axis=1)
    return (padded[:, 7:] - padded[:, :-7]) / 7

def one_stretch(change):
    y = np.zeros((2 * half, positions))
    y[:, 0] = rng.normal(size=2 * half)
    for k in range(1, positions):                                                       # each CpG is like its neighbour, correlation 0.7
        y[:, k] = 0.7 * y[:, k - 1] + np.sqrt(1 - 0.49) * rng.normal(size=2 * half)
    y = 0.5 * y + change * np.outer(label, region)
    t = t_statistics(label, y)
    shuffled = np.array([rng.permutation(label) for _ in range(200)])
    limit = np.quantile(np.abs(average_of_7(t_statistics(shuffled, y))).max(axis=1), 0.95)
    return t[0], average_of_7(t)[0], limit

line_single = stats.t.isf(0.025 / positions, 2 * half - 2)                               # Bonferroni for single CpGs
line_naive = stats.norm.isf(0.025 / positions) / np.sqrt(7)                              # as if 7 neighbours were independent
rows = {}
for name, change in [("false alarms", 0), ("region found", 0.4)]:
    runs = [one_stretch(change) for _ in range(300)]
    rows[name] = [np.mean([np.abs(t).max() > line_single for t, _, _ in runs]), np.mean([np.abs(a).max() > line_naive for _, a, _ in runs]), np.mean([np.abs(a).max() > limit for _, a, limit in runs])]
course.show_table(pd.DataFrame(rows, index=["single CpGs, Bonferroni", "average of 7, as if independent", "average of 7, shuffled labels"]), digits=2)

t, average, limit = next(run for run in runs if np.abs(run[0]).max() < line_single and np.abs(run[1]).max() > run[2])     # an example
fig, axes = plt.subplots(2, 1, figsize=(11, 5.4), sharex=True)
axes[0].scatter(np.arange(positions), t, s=10, color=plots.PALETTE["grey"])
axes[0].axhline(line_single, color=plots.PALETTE["red"], ls="--", label="limit (Bonferroni)")
axes[0].set_ylabel("t of single CpGs")
axes[0].set_ylim(-4, 6.5)
axes[1].plot(np.arange(3, positions - 3), average, color=plots.PALETTE["blue"])
axes[1].axhline(limit, color=plots.PALETTE["red"], ls="--", label="limit (shuffled labels)")
axes[1].set_ylabel("average t of 7 CpGs")
axes[1].set_ylim(-3, 5)
axes[1].set_xlabel("CpG along the DNA")
for ax in axes:
    ax.axvspan(90, 110, color=plots.PALETTE["orange"], alpha=0.2, label="true region")
    ax.legend(loc="upper left", fontsize=9)
course.show(fig, "regions")

# %% [markdown]
# **What you see.** The table: averages that treat neighbours as independent give a false alarm in most stretches without any change. With shuffled labels the false alarms are near 5%, and the region is found more often than with single CpGs.
#
# The figure shows a stretch in which only the average finds the region. No single CpG crosses its limit, but many neighbours point in the same direction.

# %% [markdown]
# ## 7. The same average, but another spread
#
# Sometimes the mean stays, but one group becomes more variable. Phipson and Oshlack (2014, DiffVar) test this with a simple trick: take the distance of each value from the median of its group, and compare these distances (eq. (23.3a)).

# %% [markdown]
# ### Example 3: Find the unsteady CpGs
#
# **Goal.** 1,000 CpGs, 30 controls and 30 patients. In the first 200 CpGs the values of the patients scatter twice as much, but the mean is the same. Which test sees it?

# %%
wide = np.arange(1000) < 200
values = rng.normal(0, 0.4, (people, 1000)) * np.where(np.outer(patient, wide), 2, 1)
distance = np.abs(values - np.where(patient[:, None] == 1, np.median(values[patient == 1], axis=0), np.median(values[patient == 0], axis=0)))
p_mean = stats.ttest_ind(values[patient == 1], values[patient == 0], equal_var=False).pvalue
p_spread = stats.ttest_ind(distance[patient == 1], distance[patient == 0], equal_var=False).pvalue
course.show_table(pd.DataFrame({"200 CpGs with more spread": [np.mean(p[wide] < 0.05) for p in (p_mean, p_spread)], "800 other CpGs": [np.mean(p[~wide] < 0.05) for p in (p_mean, p_spread)]}, index=["test of the mean", "test of the spread"]), digits=2)

fig, ax = plt.subplots(figsize=(8, 3.6))
for j in range(8):
    k = j if j < 4 else 200 + j
    for g, colour in [(0, "blue"), (1, "red")]:
        ax.scatter(j + 0.3 * g - 0.15 + rng.uniform(-0.05, 0.05, 30), values[patient == g, k], s=8, color=plots.PALETTE[colour], label=["controls", "patients"][g] if j == 0 else None)
ax.set_xticks(range(8), [f"wide {j + 1}" for j in range(4)] + [f"other {j + 1}" for j in range(4)], fontsize=9)
ax.set_ylabel("M-value")
ax.legend(loc="upper right", fontsize=9)
course.show(fig, "spread")

# %% [markdown]
# **What you see.** The test of the mean finds nothing beyond chance (5%). The test of the spread finds most of the 200 CpGs.

# %% [markdown]
# ## 8. From CpGs to genes: count the chances
#
# Often the last step is: "which pathways do the hits belong to?" Here waits one more trap.

# %% [markdown]
# ### Example 4: Genes with many probes
#
# **Goal.** Nothing is going on, and each CpG is "significant" by chance with probability 0.05. How likely is it that a gene has at least one such CpG, if the array has 1, 10 or 40 CpGs for this gene?

# %%
for probes in (1, 10, 40):
    print(f"{probes:>2} CpGs: {1 - 0.95 ** probes:.2f}")

# %% [markdown]
# **What you see.** 0.05, 0.40 and 0.87.
#
# **Why it matters.** Genes with many CpGs on the array are "hit" almost always. Pathways with such genes look important in every study. Geeleher et al. (2013) showed this on real data: several of their [gene sets](../../../docs/terms/gene-set-and-enrichment.md) would also be found with [randomised](../../../docs/terms/randomisation.md) data. Use a method that corrects for the number of CpGs, such as
# the gene set analysis in `missMethyl` (Phipson et al. 2016).

# %% [markdown]
# ## 9. What to do when
#
# | Situation | Do this |
# |---|---|
# | before any test | remove probes that failed, that bind to several places in the genome, or that lie on common DNA variants. On the 450K array 6% of the probes can bind elsewhere (Chen et al. 2013) |
# | array data | linear model on M-values, report beta values |
# | blood or another mixed tissue | estimate the cell shares; decide with a causal diagram if they belong in the model |
# | bisulfite sequencing | beta-binomial model; never add up the reads of a group |
# | small changes over many CpGs | regions, with shuffled labels |
# | one group is more variable | test the distances from the median |
# | pathways | correct for the number of CpGs per gene |
# | a complete workflow in R | Maksimovic et al. (2016); Module 53 goes through a whole study |
# | age from methylation | clocks (Horvath 2013), Module 54 |

# %% [markdown]
# ## What to take away
#
# 1. Test on M-values, report beta values.
# 2. Blood is a mixture. A changed mixture looks like changed methylation.
# 3. The mixture can be estimated from the methylation itself.
# 4. People are replicates. Reads are not.
# 5. Neighbouring CpGs help each other, but they are not independent.
# 6. Genes with many CpGs are hit by chance more often.
#
# ## Sources
#
# - Chen YA, et al. (2013). Discovery of cross-reactive probes and polymorphic CpGs in the Illumina Infinium HumanMethylation450 microarray. *Epigenetics* 8(2):203-209. [doi](https://doi.org/10.4161/epi.23470)
# - Dolzhenko E, Smith AD (2014). Using beta-binomial regression for high-precision differential methylation analysis in multifactor whole-genome bisulfite sequencing experiments. *BMC Bioinformatics* 15:215. [doi](https://doi.org/10.1186/1471-2105-15-215)
# - Du P, et al. (2010). Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics* 11:587. [doi](https://doi.org/10.1186/1471-2105-11-587)
# - Feng H, Conneely KN, Wu H (2014). A Bayesian hierarchical model to detect differentially methylated loci from single nucleotide resolution sequencing data. *Nucleic Acids Research* 42(8):e69. [doi](https://doi.org/10.1093/nar/gku154)
# - Geeleher P, et al. (2013). Gene-set analysis is severely biased when applied to genome-wide methylation data. *Bioinformatics* 29(15):1851-1857. [doi](https://doi.org/10.1093/bioinformatics/btt311)
# - Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)
# - Houseman EA, et al. (2012). DNA methylation arrays as surrogate measures of cell mixture distribution. *BMC Bioinformatics* 13:86. [doi](https://doi.org/10.1186/1471-2105-13-86)
# - Jaffe AE, et al. (2012). Bump hunting to identify differentially methylated regions in epigenetic epidemiology studies. *International Journal of Epidemiology* 41(1):200-209. [doi](https://doi.org/10.1093/ije/dyr238)
# - Jaffe AE, Irizarry RA (2014). Accounting for cellular heterogeneity is critical in epigenome-wide association studies. *Genome Biology* 15:R31. [doi](https://doi.org/10.1186/gb-2014-15-2-r31)
# - Maksimovic J, Phipson B, Oshlack A (2016). A cross-package Bioconductor workflow for analysing methylation array data. *F1000Research* 5:1281. [doi](https://doi.org/10.12688/f1000research.8839.3)
# - Mansell G, et al. (2019). Guidance for DNA methylation studies: statistical insights from the Illumina EPIC array. *BMC Genomics* 20:366. [doi](https://doi.org/10.1186/s12864-019-5761-7)
# - Phipson B, Oshlack A (2014). DiffVar: a new method for detecting differential variability with application to methylation in cancer and aging. *Genome Biology* 15:465. [doi](https://doi.org/10.1186/s13059-014-0465-4)
# - Phipson B, Maksimovic J, Oshlack A (2016). missMethyl: an R package for analyzing data from Illumina's HumanMethylation450 platform. *Bioinformatics* 32(2):286-288. [doi](https://doi.org/10.1093/bioinformatics/btv560)
#
# **Next:** [Module 58 Peaks: CUT&RUN, CUT&Tag and ChIP-seq](58_peaks_and_binding.ipynb).
