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
# # Module 08: Multiple testing and selective inference
#
# **Curriculum link:** Topic 8, equations (8.1)-(8.11a)
# ([Topic 8](../../../docs/topics/topic-8-multiple-testing-and-selective-inference.md))
# **Assumes:** `06`, `07`.
# **Reading order:** step 16 of 74, about 90 minutes.
#
# **Next:** [Module 47 Paired, ordered and many-group tests](47_paired_and_categorical_tests.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 07 tested one gene. A genomics experiment tests 20,000. F5 showed
# that with that many tests "at least one false positive" is certain; Module
# 06 showed that a [p-value](../../../docs/terms/p-value.md) says nothing about how often a significant result
# is real. Put together, a list of genes with $p < 0.05$ can be mostly noise.
# This module measures that problem with a screen whose truth we know, and
# controls it two ways: the family-wise error rate and the false discovery
# rate. Along the way we meet the most common figure in genomics, the
# **volcano plot**.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [FWER](../../../docs/terms/family-wise-error-rate.md) and [FDR](../../../docs/terms/false-discovery-rate.md), eqs. (8.1)-(8.2) | a gene-screen simulator for the library |
# | [Bonferroni](../../../docs/terms/bonferroni-correction.md), Holm, [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md), BY, eqs. (8.3)-(8.8) | BH and Holm written from their formulas; `multipletests` to check |
# | the volcano plot | a volcano plot function for the library |
# | Storey's $\hat\pi_0$ and [q-values](../../../docs/terms/q-value.md), eqs. (8.9)-(8.10) | sorting and running minima |
# | local fdr, eq. (8.11) | |
# | [independent filtering](../../../docs/terms/weighted-bh-and-independent-filtering.md), eq. (8.11a) | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                                     # numpy: arrays, maths, random numbers
import pandas as pd                                    # pandas: tables
import matplotlib.pyplot as plt                        # matplotlib: figures
from scipy import stats                                # scipy.stats: distributions and tests
from statsmodels.stats.multitest import multipletests  # statsmodels: reference multiple testing
import course                                          # course helpers: course.show(), course.check()
from biostat import plots                              # course library

course.setup("08_multiple_testing")
rng = np.random.default_rng(8)

# %% [markdown]
# ## 1. A screen with known truth
#
# To judge a procedure we need to know which discoveries are real, and in
# real data we never do. So we simulate a screen: 10,000 genes, 10% truly
# changed (by 1.5 to 3 SD, up or down), each measured in 8 control and 8
# treated samples and tested with a [t-test](../../../docs/terms/t-test.md). The library function returns one
# row per gene: whether it is truly changed, its true effect, the observed
# difference in means and the p-value. Module 36 reuses it.

# %%
# Saved in the course library as biostat/simulate.py
def gene_screen(n_genes, n_per_group, fraction_real, rng, effect_range=(1.5, 3.0)):
    """A simulated two-group screen with known truth.

    Each gene is Normal(0, 1) in controls and Normal(effect, 1) in treated
    samples; a fraction of genes has a non-zero effect, of random sign and
    size within effect_range. Each gene is tested with a pooled t-test.
    Returns a table: real, true_effect, difference (treated - control), p.
    """
    real = rng.random(n_genes) < fraction_real
    size = rng.uniform(effect_range[0], effect_range[1], n_genes)
    true_effect = np.where(real, rng.choice([-1, 1], n_genes) * size, 0.0)
    control = rng.normal(0, 1, (n_genes, n_per_group))
    treated = rng.normal(true_effect[:, None], 1, (n_genes, n_per_group))
    test = stats.ttest_ind(treated, control, axis=1)
    return pd.DataFrame({"real": real, "true_effect": true_effect,
                         "difference": np.mean(treated, axis=1) - np.mean(control, axis=1),
                         "p": test.pvalue})

# %%
screen = gene_screen(10_000, 8, 0.10, rng)
p = screen["p"].to_numpy()
real = screen["real"].to_numpy()
G = len(p)

fig, ax = plt.subplots()
bins = np.linspace(0, 1, 41)
ax.hist(p[~real], bins=bins, color=plots.PALETTE["grey"], alpha=0.8, label="null genes (flat)")
ax.hist(p[real], bins=bins, color=plots.PALETTE["red"], alpha=0.7, label="real effects (spike)")
ax.set_xlabel("p-value")
ax.set_ylabel("genes")
ax.set_title(f"{G:,} genes, {np.sum(real)} truly changed; {np.sum(p < 0.05)} have p < 0.05")
ax.legend()
course.show(fig, "screen")

# %% [markdown]
# **What you see.** About 450 null genes have $p < 0.05$ by chance (5% of
# 9,000), next to roughly twice as many real ones: "p < 0.05" alone gives a
# list in which about a third is false.

# %% [markdown]
# ## 2. Error rates and the procedures
#
# Two ways to define "too many false positives". With $V$ false rejections
# and $R$ rejections in total (eqs. (8.1)-(8.2)):
#
# $$\mathrm{FWER} = \Pr(V \ge 1), \qquad \mathrm{FDR} = \mathbb{E}\!\left[\frac{V}{\max(R,1)}\right]$$
#
# The FWER is the chance of *any* false positive; the FDR is the expected
# *share* of false positives on the list. Bonferroni controls the FWER by
# rejecting $p_g \le \alpha/G$ (eq. (8.3)); Holm does the same more
# efficiently, comparing the $j$-th smallest p-value with $\alpha/(G-j+1)$
# (eq. (8.4)). Benjamini-Hochberg (BH; Benjamini and Hochberg 1995) controls
# the FDR: find the largest $j$ with $p_{(j)} \le j\alpha/G$ and reject the
# $j$ smallest (eqs. (8.5)-(8.7)):
#
# $$k = \max\Big\{ j : p_{(j)} \le \frac{j}{G}\alpha \Big\}, \qquad \tilde{p}_{(j)} = \min_{m \ge j}\min\Big( \frac{G}{m} p_{(m)},\ 1 \Big)$$
#
# where $p_{(j)}$ is the $j$-th smallest p-value and $\tilde p$ the
# BH-adjusted p-value: reject a gene when $\tilde p \le \alpha$. BY divides
# the BH line by $H_G = \sum_{m=1}^G 1/m$ (eq. (8.8)) to allow any dependence
# between tests. BH itself is proven for independent tests and for a common
# kind of positive dependence (Benjamini and Yekutieli 2001).
#
# The adjusted p-values are computed on the sorted p-values and put back in
# the original order. Two numpy steps do the work: `np.argsort(p)` gives the
# positions that sort `p`, and a **running minimum** taken from the end,
# `np.minimum.accumulate(x[::-1])[::-1]`, enforces the "$\min_{m \ge j}$"
# (`x[::-1]` reverses an array).

# %%
# Saved in the course library as biostat/testing.py
def bh_adjust(pvalues):
    """Benjamini-Hochberg adjusted p-values (eq. (8.7)); reject where <= alpha."""
    pvalues = np.asarray(pvalues, dtype=float)
    m = len(pvalues)
    order = np.argsort(pvalues)
    scaled = pvalues[order] * m / np.arange(1, m + 1)
    running_min = np.minimum.accumulate(scaled[::-1])[::-1]
    adjusted = np.empty(m)
    adjusted[order] = np.minimum(running_min, 1)
    return adjusted

def holm_adjust(pvalues):
    """Holm step-down adjusted p-values (eq. (8.4)); controls the FWER."""
    pvalues = np.asarray(pvalues, dtype=float)
    m = len(pvalues)
    order = np.argsort(pvalues)
    scaled = pvalues[order] * (m - np.arange(m))
    running_max = np.maximum.accumulate(scaled)
    adjusted = np.empty(m)
    adjusted[order] = np.minimum(running_max, 1)
    return adjusted

# %% [markdown]
# Holm uses a running *maximum* from the start, because its thresholds get
# looser as $j$ grows. We check both against statsmodels, then apply every
# procedure at 5% and count true and false discoveries.

# %%
print("BH matches statsmodels:  ", np.allclose(bh_adjust(p), multipletests(p, method="fdr_bh")[1]))
print("Holm matches statsmodels:", np.allclose(holm_adjust(p), multipletests(p, method="holm")[1]))

rejections = {"none (p < 0.05)": p < 0.05,
              "Bonferroni": p <= 0.05 / G,
              "Holm": holm_adjust(p) <= 0.05,
              "BH": bh_adjust(p) <= 0.05,
              "BY": multipletests(p, 0.05, method="fdr_by")[0]}
rows = []
for name, rejected in rejections.items():
    false = np.sum(rejected & ~real)
    rows.append({"procedure": name, "rejections R": np.sum(rejected), "false V": false,
                 "false share V/R": false / max(np.sum(rejected), 1),
                 "power": np.sum(rejected & real) / np.sum(real)})
course.show_table(pd.DataFrame(rows))

# %% [markdown]
# The BH rule has a picture: sort the p-values, draw the line
# $j\alpha/G$, and reject everything up to the last point under the line. It
# returns in Module 36, so the plot goes into the library.

# %%
# Saved in the course library as biostat/plots.py
def bh_plot(ax, pvalues, alpha=0.05, show_first=None, title="BH rejects up to the last p-value under the line"):
    """Sorted p-values against rank, with the BH line j * alpha / G."""
    sorted_p = np.sort(np.asarray(pvalues, dtype=float))
    m = len(sorted_p)
    show_first = show_first or m
    ranks = np.arange(1, m + 1)
    under = np.nonzero(sorted_p <= ranks * alpha / m)[0]
    k = under[-1] + 1 if len(under) else 0
    ax.plot(ranks[:show_first], sorted_p[:show_first], ".", markersize=3, color="#2166ac",
            label="sorted p-values")
    ax.plot(ranks[:show_first], ranks[:show_first] * alpha / m, color="#b2182b",
            label=f"BH line j x {alpha} / G")
    ax.axvline(k, color="black", linestyle=":", label=f"k = {k} rejected")
    ax.set_xlabel("rank j")
    ax.set_ylabel("p-value")
    ax.set_title(title)
    ax.legend(fontsize=8)
    return k

# %%
fig, ax = plt.subplots()
bh_plot(ax, p, show_first=1500)
ax.set_ylim(0, 0.02)
course.show(fig, "bh")

# %% [markdown]
# **What you see.** No correction: hundreds of false positives. Bonferroni and
# Holm: almost no false positives but low [power](../../../docs/terms/power.md), because they guard against
# *any* error. BH: the false share stays below 5% while keeping far more
# power. BY is safer and weaker. For discovery screens, control the FDR
# (Goeman and Solari 2014 explain when to use which).

# %% [markdown]
# ### Example 1: Bonferroni by hand
#
# **Goal.** Count the genes with $p \le 0.05/G$, and check against
# statsmodels' Bonferroni rejections.

# %%
n_bonferroni = np.sum(p <= 0.05 / G)
print(f"by hand: {n_bonferroni};  statsmodels: {np.sum(multipletests(p, 0.05, method='bonferroni')[0])}")

# %% [markdown]
# **What you see.** The same count by hand and from statsmodels.
#
# **Why.** With 10,000 tests the threshold is $5 \times 10^{-6}$,
# which four samples per group can rarely reach.

# %% [markdown]
# ## 3. The volcano plot
#
# A list of significant genes hides two things a reader needs: how big each
# effect is, and how close each gene came to the threshold. The **volcano
# plot** shows both (Cui and Churchill 2003). Each gene is a point: its effect
# (here the difference in means; in RNA-seq the [log2 fold change](../../../docs/terms/fold-change-and-log-fold-change.md)) on the
# x-axis, and $-\log_{10} p$ on the y-axis (Module 06), so small p-values sit
# high. Significant genes with large effects fly out at the top left and
# right, like ash from a volcano.
#
# Two details make a volcano honest. The significance line should come from
# the multiple-testing procedure, not from $p = 0.05$: with BH, a gene is
# significant when its adjusted p is at most $\alpha$, which corresponds to
# the largest raw p-value on the BH list. And labelling a few top genes helps
# the reader find them. The library function takes the effects, the p-values,
# a True/False array of which genes are significant, and optional labels.

# %%
# Saved in the course library as biostat/plots.py
def volcano(ax, effects, pvalues, significant, effect_threshold=None, labels=None, n_labels=0,
            colors=("#bdbdbd", "#2166ac", "#b2182b"), title="Volcano plot", xlabel="effect"):
    """Volcano plot: effect against -log10 p.

    significant       True/False per gene (e.g. BH-adjusted p <= 0.05)
    effect_threshold  optional |effect| a significant gene must also exceed
    labels            optional gene names; the n_labels most significant
                      genes are labelled
    Down-regulated significant genes are drawn blue, up-regulated red.
    """
    effects = np.asarray(effects, dtype=float)
    height = -np.log10(np.asarray(pvalues, dtype=float))
    significant = np.asarray(significant, dtype=bool)
    if effect_threshold is not None:
        significant = significant & (np.abs(effects) >= effect_threshold)
        for side in (-1, 1):
            ax.axvline(side * effect_threshold, color="black", linestyle=":", linewidth=0.8)
    down = significant & (effects < 0)
    up = significant & (effects > 0)
    ax.scatter(effects[~significant], height[~significant], s=4, color=colors[0], label="not significant")
    ax.scatter(effects[down], height[down], s=6, color=colors[1], label=f"down ({np.sum(down)})")
    ax.scatter(effects[up], height[up], s=6, color=colors[2], label=f"up ({np.sum(up)})")
    if np.any(significant):
        ax.axhline(np.min(height[significant]), color="black", linestyle="--", linewidth=0.8)
    if labels is not None and n_labels > 0:
        for i in np.argsort(-height)[:n_labels]:
            ax.annotate(str(labels[i]), (effects[i], height[i]), fontsize=7,
                        xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("-log10 p")
    ax.set_title(title)
    ax.legend(fontsize=7, loc="upper left", markerscale=2)
    return ax

# %% [markdown]
# Two volcanoes of the same screen. Left: significance by BH, as a reader
# would see it. Right: the same plot coloured by the truth we know, which a
# reader never sees: red points are real discoveries, black points false
# ones. `np.where` builds the gene names.

# %%
gene_names = np.array([f"g{i}" for i in range(G)])
bh_significant = bh_adjust(p) <= 0.05

fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
volcano(axes[0], screen["difference"], p, bh_significant, labels=gene_names, n_labels=5,
        title="Volcano plot, BH 5%", xlabel="difference in means (treated - control)")
height = -np.log10(p)
truth_colour = np.where(bh_significant & real, plots.PALETTE["red"],
                        np.where(bh_significant & ~real, "black", plots.PALETTE["light"]))
axes[1].scatter(screen["difference"], height, s=4, c=truth_colour)
axes[1].axhline(np.min(height[bh_significant]), color="black", linestyle="--", linewidth=0.8)
axes[1].set_xlabel("difference in means (treated - control)")
axes[1].set_ylabel("-log10 p")
axes[1].set_title(f"The same, coloured by truth: {np.sum(bh_significant & ~real)} false discoveries (black)")
course.show(fig, "volcano")

# %% [markdown]
# **What you see.** Left: two arms of significant genes, down in blue and up
# in red, above the dashed BH line; the line sits far above $p = 0.05$
# ($-\log_{10} 0.05 = 1.3$). Right: the black false discoveries crowd just
# above the line, with modest effects. The genes high up and far out are
# almost all real. A volcano shows at a glance both the size of the effects
# and how near the edge the weakest hits are.

# %% [markdown]
# ## 4. Storey's $\hat\pi_0$ and q-values
#
# BH is slightly conservative: it controls the FDR at $\pi_0\alpha$, where
# $\pi_0$ is the fraction of genes that are truly null (eq. (8.6)), and it
# assumes the worst case $\pi_0 = 1$. If many genes change, we can estimate
# $\pi_0$ from the flat part of the p-value [histogram](../../../docs/terms/histogram.md), where only nulls live,
# and gain power (Storey and Tibshirani 2003) (eqs. (8.9)-(8.10)):
#
# $$\hat\pi_0(\lambda) = \frac{\#\{p_g > \lambda\}}{G(1-\lambda)}, \qquad \hat{q}(p_{(j)}) = \min_{t \ge p_{(j)}} \frac{\hat\pi_0 \, G \, t}{\#\{p_m \le t\}}$$
#
# where $\lambda \approx 0.5$ and $\hat q$ is the
# [q-value](../../../docs/terms/q-value.md), the smallest FDR at which a gene
# would be called. The q-value is $\hat\pi_0$ times the BH-adjusted p-value.

# %%
# Saved in the course library as biostat/testing.py
def storey_pi0(pvalues, lam=0.5):
    """Storey's estimate of the fraction of true nulls (eq. (8.9))."""
    pvalues = np.asarray(pvalues, dtype=float)
    return min(1.0, np.mean(pvalues > lam) / (1 - lam))

def qvalues(pvalues, lam=0.5):
    """Storey q-values: pi0-hat times the BH-adjusted p-values (eq. (8.10))."""
    return np.minimum(storey_pi0(pvalues, lam) * bh_adjust(pvalues), 1)

# %%
pi0 = storey_pi0(p)
q = qvalues(p)
print(f"estimated pi0 = {pi0:.3f} (truth {1 - np.mean(real):.3f})")
print(f"BH rejections: {np.sum(bh_adjust(p) <= 0.05)};  q-value rejections: {np.sum(q <= 0.05)};  "
      f"false share {np.mean(~real[q <= 0.05]):.3f}")

fig, ax = plt.subplots(figsize=(6.5, 3.4))
plots.pvalue_histogram(ax, p, title="The flat floor is the true nulls")
ax.axhline(pi0 * G / 20, color=plots.PALETTE["red"], linewidth=2,
           label=f"pi0-hat x G / 20 (pi0-hat = {pi0:.2f})")
ax.axvspan(0.5, 1, color=plots.PALETTE["grey"], alpha=0.15, label="region used to estimate pi0")
ax.legend(fontsize=8)
course.show(fig, "pi0")

# %% [markdown]
# **What you see.** $\hat\pi_0 \approx 0.9$: the red floor sits below the
# dashed "all null" line of the library histogram. q-values reject a few more
# genes while the false share stays near 5%. The gain is largest when many
# genes truly change.

# %% [markdown]
# ## 5. Local fdr: the gene at the threshold
#
# The FDR is an *average* over the list. The genes at the top of a volcano are
# almost certainly real; those just above the line are not. The **local fdr**
# is the probability that one particular gene is null (Efron et al. 2001) (eq.
# (8.11)):
#
# $$\mathrm{fdr}(z) = \frac{\pi_0 f_0(z)}{f(z)}, \qquad f = \pi_0 f_0 + (1 - \pi_0) f_1$$
#
# where $z$ is the [test statistic](../../../docs/terms/test-statistic.md), $f_0$
# its density for null genes, $f_1$ for real ones and $f$ the mixture of the
# two. Because we know the truth, we can measure it directly: split the genes
# on the BH list into 8 groups by p-value and count the nulls in each.

# %%
on_list = bh_adjust(p) <= 0.05
edges = np.quantile(p[on_list], np.linspace(0, 1, 9))
group_p = []
group_null_share = []
for low, high in zip(edges[:-1], edges[1:]):
    in_group = on_list & (p >= low) & (p <= high)
    group_p.append(np.median(p[in_group]))
    group_null_share.append(np.mean(~real[in_group]))

fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(group_p, group_null_share, "o-", color=plots.PALETTE["red"])
ax.axhline(np.mean(~real[on_list]), color="black", linestyle="--", label="average (the FDR)")
ax.set_xscale("log")
ax.set_xlabel("p-value of genes on the BH list")
ax.set_ylabel("fraction null (local fdr)")
ax.set_title("Genes near the threshold are far more likely false")
ax.legend()
course.show(fig, "local_fdr")

# %% [markdown]
# **What you see.** The list's average false share is below 5%, but the
# genes just inside the cut-off are null far more often. Rank by
# [effect size](../../../docs/terms/effect-size.md) and confidence, not by
# position on the list.

# %% [markdown]
# ## 6. Independent filtering
#
# One more way to gain power: test fewer genes. Removing genes that cannot be
# significant (for example, barely expressed ones) before BH shrinks the
# family. It is valid only if the filter is independent of the p-value for
# null genes (eq. (8.11a)):
#
# $$\Pr\big(p_g \le t \mid A_g > a,\ H_{0g}\big) = t \quad \text{for every } t$$
#
# where $A_g$ is the filter statistic (for example mean expression) and $a$
# the cut-off.
#
# Each gene gets a mean expression. A gene that is barely expressed carries
# no information even if its effect is real: too few reads to see anything,
# so its p-value behaves like a null one. Those are the genes worth removing.
# We filter out the lowest 40% by expression and compare BH before and after.
# We also show the wrong way: filtering on the observed difference, which
# uses the outcome.

# %%
expression = rng.lognormal(2, 1, G)
barely_expressed = expression < np.quantile(expression, 0.4)
p_with_expression = np.where(real & barely_expressed, rng.uniform(size=G), p)

filters = {"no filter": np.ones(G, dtype=bool),
           "filter on expression": ~barely_expressed,
           "filter on difference (wrong)": np.abs(screen["difference"]) > np.quantile(np.abs(screen["difference"]), 0.4)}
rows = []
for name, kept in filters.items():
    rejected = np.zeros(G, dtype=bool)
    rejected[kept] = bh_adjust(p_with_expression[kept]) <= 0.05
    rows.append({"strategy": name, "discoveries": np.sum(rejected),
                 "false share": np.mean(~real[rejected]) if np.any(rejected) else 0.0,
                 "null p < 0.05 among kept": np.mean(p_with_expression[kept & ~real] < 0.05)})
filtering = pd.DataFrame(rows)
course.show_table(filtering)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.4))
colours = [plots.PALETTE["grey"], plots.PALETTE["blue"], plots.PALETTE["red"]]
axes[0].barh(filtering["strategy"], filtering["discoveries"], color=colours)
axes[0].invert_yaxis()
axes[0].set_xlabel("discoveries")
axes[1].barh(filtering["strategy"], filtering["false share"], color=colours)
axes[1].invert_yaxis()
axes[1].axvline(0.05, linestyle="--", color="black")
axes[1].set_xlabel("share of discoveries that are false")
axes[1].set_yticks([])
course.show(fig, "filtering")

# %% [markdown]
# **What you see.** Filtering on expression keeps the null p-values [uniform](../../../docs/terms/uniform-distribution.md)
# (5% below 0.05) and adds discoveries. Filtering on the observed difference
# keeps exactly the null genes that happened to have small p-values (far more
# than 5% below 0.05), which breaks the FDR guarantee (Bourgon et al. 2010
# show both the gain and the danger).
#
# [Module 09](09_power_and_sample_size.ipynb) asks the question that comes
# before all of this: how many samples does a study need to find anything?
#

# %% [markdown]
# ### Example 2: How big is the family?
#
# A study tests 20,000 genes in 8 cell types for 3
# [contrasts](../../../docs/terms/contrast.md).
#
# **Goal.** Compute the number of hypotheses, the Bonferroni threshold,
# and the BY penalty $H_G$ for that many tests.

# %%
family_size = 20_000 * 8 * 3
harmonic = np.sum(1 / np.arange(1, family_size + 1))
print(f"hypotheses {family_size:,};  Bonferroni threshold {0.05 / family_size:.2e};  "
      f"H_G = {harmonic:.2f} (ln G + 0.5772 = {np.log(family_size) + 0.5772:.2f})")

# %% [markdown]
# **What you see.** 480,000 tests, a threshold of about $10^{-7}$ and
# $H_G \approx 13.6$.
#
# **Why.** Defining the family is a scientific choice: adjusting
# within each cell type answers a different question from adjusting
# globally. State which you did.

# %% [markdown]
# ## What to take away
#
# 1. Without correction, a list of "p < 0.05" genes can be mostly false.
# 2. FWER methods (Bonferroni, Holm) guard against any error; FDR methods
#    (BH) control the false share and keep power.
# 3. A volcano plot shows effect size and significance together; draw its
#    line at the adjusted threshold.
# 4. $\hat\pi_0$ and q-values recover power when many genes change.
# 5. Genes near the threshold are much more likely false than the FDR
#    suggests.
# 6. Filter only on statistics independent of the null p-values.
#
# ## Sources
#
# - Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57(1):289-300. [doi](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
# - Benjamini Y, Yekutieli D (2001). The control of the false discovery rate in multiple testing under dependency. *Annals of Statistics* 29(4):1165-1188. [doi](https://doi.org/10.1214/aos/1013699998)
# - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
# - Cui X, Churchill GA (2003). Statistical tests for differential expression in cDNA microarray experiments. *Genome Biology* 4:210. [doi](https://doi.org/10.1186/gb-2003-4-4-210)
# - Efron B, Tibshirani R, Storey JD, Tusher V (2001). Empirical Bayes analysis of a microarray experiment. *Journal of the American Statistical Association* 96(456):1151-1160. [doi](https://doi.org/10.1198/016214501753382129)
# - Goeman JJ, Solari A (2014). Multiple hypothesis testing in genomics. *Statistics in Medicine* 33(11):1946-1978. [doi](https://doi.org/10.1002/sim.6082)
# - Storey JD, Tibshirani R (2003). Statistical significance for genomewide studies. *PNAS* 100(16):9440-9445. [doi](https://doi.org/10.1073/pnas.1530509100)
#
# **Next:** [Module 47 Paired, ordered and many-group tests](47_paired_and_categorical_tests.ipynb).
