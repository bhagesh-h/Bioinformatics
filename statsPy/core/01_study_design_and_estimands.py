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
# # Module 01: Statistical thinking: units, estimands, and pseudoreplication
#
# **Curriculum link:** Topic 1, equations (1.1)-(1.9)
# ([Topic 1](../../../docs/topics/topic-1-statistical-thinking-for-biological-experiments.md))
# **Assumes:** `00`, `F1`-`F6`.
# **Reading order:** step 9 of 74, about 105 minutes.
#
# **Next:** [Module 02 Data structures and scales](02_data_structures_and_scales.ipynb).

# %% [markdown]
# ## Where we are
#
# The foundations met the same warning three times: the SuperPlot of F1, the
# welded coins of F2, the correlated measurements of F4. Measurements that
# share a mouse, a donor or a flask are not independent, and treating them as
# if they were makes results look far more certain than they are. This module
# turns that warning into equations, measures the damage by simulation, and
# then asks the question that comes before any analysis: what exactly are we
# trying to estimate, and can this design estimate it at all?
#
# Every later module assumes you know what $n$ is. This one shows that getting
# it wrong turns a 5% false-positive rate into 60% or more. If you take one
# module seriously, make it this one.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the two-level model $Y_{ij} = \mu + b_i + e_{ij}$ and eq. (1.5) | reusing `simulate.clustered_sample` from F2 |
# | the floor $\sigma_b^2/n$ that more cells cannot beat, eq. (1.6) | a `design` library file: variance, design effect, effective $n$ |
# | [ICC](../../../docs/terms/intraclass-correlation.md), [design effect](../../../docs/terms/design-effect.md), effective $n$, eqs. (1.7)-(1.9) | a SuperPlot function for the library |
# | naive per-cell tests vs [pseudobulk](../../../docs/terms/pseudobulk.md) | a unit-level [t-test](../../../docs/terms/t-test.md) for the library |
# | the [estimand](../../../docs/terms/estimand.md) and why [randomisation](../../../docs/terms/randomisation.md) identifies it, eqs. (1.1)-(1.3) | potential outcomes in a table |
# | designs that cannot answer the question (confounded batch) | the rank of a matrix (`np.linalg.matrix_rank`) |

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
from scipy import stats             # scipy.stats: distributions and tests
import course                       # course helpers: course.show(), course.check()
from biostat import plots, simulate # course library

course.setup("01_study_design_and_estimands")
rng = np.random.default_rng(101)

# %% [markdown]
# ## 1. The two-level model behind almost every experiment
#
# Start with the structure that keeps causing trouble. Donor (mouse, patient)
# $i$ has its own true level, and each measurement $j$ of it (a cell, a read,
# a technical replicate) adds noise (eq. (1.4)):
#
# $$Y_{ij} = \mu + b_i + e_{ij}, \qquad b_i \sim (0, \sigma_b^2), \quad e_{ij} \sim (0, \sigma_e^2)$$
#
# where $\mu$ is the population mean, $b_i$ donor $i$'s deviation (biological
# variation, SD $\sigma_b$), and $e_{ij}$ the measurement noise (technical
# variation, SD $\sigma_e$); "$\sim (0, \sigma^2)$" means "random with mean 0
# and [variance](../../../docs/terms/variance.md) $\sigma^2$".
#
# This is exactly the model `simulate.clustered_sample` from F2 draws from:
# `sd_between` is $\sigma_b$ and `sd_within` is $\sigma_e$. We put its output
# in a table with one row per measurement and summarise each donor with
# `groupby`.
#
# The SuperPlot of F1 is the right picture for these data, and it will be
# needed again (Topics 14, 21, 22), so here it becomes a library function. It
# takes the measurements, the unit each belongs to and, optionally, the group
# of each unit.

# %%
# Saved in the course library as biostat/plots.py
UNIT_COLOURS = ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
                "#e6ab02", "#a6761d", "#666666", "#1f78b4", "#b15928"]

def superplot(ax, values, units, groups=None, rng=None, point_size=6, title="", ylabel="value"):
    """SuperPlot (Lord et al. 2020): every measurement as a small dot coloured
    by its unit, and each unit's mean as a large outlined dot.

    values  one number per measurement (e.g. per cell)
    units   which unit (mouse, donor) each measurement belongs to
    groups  optional: the group of each measurement; units are placed side by
            side within their group. Without groups each unit gets its own column.
    """
    rng = rng or np.random.default_rng(0)
    data = pd.DataFrame({"value": values, "unit": units,
                         "group": groups if groups is not None else units})
    group_names = list(pd.unique(data["group"]))
    for u, (unit, one_unit) in enumerate(data.groupby("unit", sort=False)):
        group_index = group_names.index(one_unit["group"].iloc[0])
        units_in_group = list(pd.unique(data.loc[data["group"] == one_unit["group"].iloc[0], "unit"]))
        offset = 0.0 if groups is None else (units_in_group.index(unit) - (len(units_in_group) - 1) / 2) * 0.12
        colour = UNIT_COLOURS[u % len(UNIT_COLOURS)]
        x = group_index + offset + rng.uniform(-0.05, 0.05, len(one_unit))
        ax.scatter(x, one_unit["value"], s=point_size, alpha=0.35, color=colour)
        ax.scatter(group_index + offset, np.mean(one_unit["value"]), s=110, color=colour,
                   edgecolor="black", zorder=3)
    ax.set_xticks(range(len(group_names)), [str(g) for g in group_names])
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    return ax

# %%
values, donor = simulate.clustered_sample(5, 200, sd_between=1.0, sd_within=1.0, rng=rng)
demo = pd.DataFrame({"donor": donor, "value": values})
course.show_table(demo.groupby("donor")["value"].agg(["count", "mean", "std"]))

fig, ax = plt.subplots()
superplot(ax, demo["value"], demo["donor"], title="1,000 cells, but only 5 donors",
          ylabel="cell measurement")
ax.set_xlabel("donor")
course.show(fig, "hierarchy")

# %% [markdown]
# **What you see.** The donor means (large dots) differ far more than the
# noise of 200 cells would allow. That spread is $\sigma_b$, and no number of
# cells removes it.

# %% [markdown]
# ## 2. The pseudoreplication equation and its floor
#
# How much does that donor-to-donor spread cost? The variance of the overall
# mean of all $nm$ values is (eqs. (1.5)-(1.6))
#
# $$\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}, \qquad
# \lim_{m\to\infty}\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n}$$
#
# where $\bar Y_{\cdot\cdot}$ is the mean over all donors and measurements,
# $n$ the number of donors and $m$ the measurements per donor. More
# measurements shrink only the second term. The naive formula, which treats
# all $nm$ values as independent, is $(\sigma_b^2 + \sigma_e^2)/(nm)$.
#
# The formulas of this module are short, but they are used in Topics 9, 14,
# 21 and 44, so they go into a new library file, `design.py`: tools for
# planning a study before collecting data.

# %%
# Saved in the course library as biostat/design.py
def variance_of_grand_mean(n_units, per_unit, sigma_between, sigma_within):
    """Eq. (1.5): variance of the mean of n_units x per_unit clustered values."""
    return sigma_between ** 2 / n_units + sigma_within ** 2 / (n_units * per_unit)

def naive_variance_of_mean(n_units, per_unit, sigma_between, sigma_within):
    """What you get by pretending all n_units x per_unit values are independent."""
    return (sigma_between ** 2 + sigma_within ** 2) / (n_units * per_unit)

# %% [markdown]
# To check eq. (1.5) we simulate whole experiments: 4,000 per design, each
# with $n$ donors and $m$ cells, and take the variance of their grand means.
# `simulated_variance` does this with one matrix of donor effects and one
# three-dimensional array of noise (experiments x donors x cells);
# `np.mean(..., axis=(1, 2))` averages over donors and cells at once.

# %%
def simulated_variance(n_units, per_unit, rng, sigma_between=1.0, sigma_within=1.0, n_experiments=4000):
    """Variance of the grand mean over many simulated experiments."""
    donor_effects = rng.normal(0, sigma_between, (n_experiments, n_units, 1))
    noise = rng.normal(0, sigma_within, (n_experiments, n_units, per_unit))
    grand_means = np.mean(donor_effects + noise, axis=(1, 2))
    return np.var(grand_means, ddof=1)

rows = []
for n, m in [(3, 1), (3, 10), (3, 100), (3, 1000), (30, 1), (30, 100)]:
    theory = variance_of_grand_mean(n, m, 1, 1)
    naive = naive_variance_of_mean(n, m, 1, 1)
    rows.append({"donors n": n, "cells m": m, "eq. (1.5)": theory,
                 "simulated": simulated_variance(n, m, rng), "naive": naive,
                 "naive too small by": theory / naive})
course.show_table(pd.DataFrame(rows), digits=4)

cells_grid = np.logspace(0, 4, 100)
fig, ax = plt.subplots()
for n, colour in [(3, "red"), (6, "orange"), (12, "blue")]:
    ax.plot(cells_grid, variance_of_grand_mean(n, cells_grid, 1, 1), color=plots.PALETTE[colour],
            linewidth=2, label=f"n = {n} donors, eq. (1.5)")
    ax.plot(cells_grid, naive_variance_of_mean(n, cells_grid, 1, 1), color=plots.PALETTE[colour],
            linestyle=":", linewidth=1.5)
    ax.axhline(1 / n, color=plots.PALETTE[colour], linewidth=0.8, linestyle="--")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("cells per donor m")
ax.set_ylabel("variance of the grand mean")
ax.set_title("Solid: truth, flattening at sigma_b^2/n (dashed); dotted: naive formula")
ax.legend(fontsize=8)
course.show(fig, "variance_floor")

# %% [markdown]
# **What you see.** The simulation tracks eq. (1.5), not the naive formula.
# With 3 donors the true variance falls to $1/3$ and stops, however many cells
# you add; the naive line keeps falling towards 0, which is the lie. Only more
# donors lower the floor. (The functions accept an array for `per_unit`, so one
# call draws a whole curve.)

# %% [markdown]
# ## 3. ICC, design effect, effective sample size
#
# Section 2 compared variances. Three summary numbers make the same point
# without a simulation (eqs. (1.7)-(1.9)):
#
# $$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}, \qquad \mathrm{DE} = 1 + (m - 1)\rho, \qquad n_{\text{eff}} = \frac{nm}{1 + (m-1)\rho}$$
#
# where $\rho$ is the intraclass correlation (the share of the variance that
# lies between donors), DE the design effect, the factor by which clustering
# inflates the variance over the naive formula ($\sqrt{\mathrm{DE}}$ for the
# SE), and $n_{\text{eff}}$ the number of independent values the $nm$
# measurements are worth (Killip et al. 2004 explain all three with a worked
# study). Three more `design` functions:

# %%
# Saved in the course library as biostat/design.py
def intraclass_correlation(sigma_between, sigma_within):
    """Eq. (1.7): the share of the variance that lies between units."""
    return sigma_between ** 2 / (sigma_between ** 2 + sigma_within ** 2)

def design_effect(per_unit, rho):
    """Eq. (1.8): how much clustering inflates the variance of a mean."""
    return 1 + (per_unit - 1) * rho

def effective_sample_size(n_units, per_unit, rho):
    """Eq. (1.9): how many independent values n_units x per_unit measurements are worth."""
    return n_units * per_unit / design_effect(per_unit, rho)

# %%
rows = []
for rho in [0.01, 0.05, 0.2]:
    for m in [100, 500, 2000]:
        rows.append({"rho": rho, "cells m": m, "design effect": design_effect(m, rho),
                     "SE too small by": np.sqrt(design_effect(m, rho)),
                     "n_eff (n = 3)": effective_sample_size(3, m, rho), "rows n*m": 3 * m})
course.show_table(pd.DataFrame(rows), digits=2)

fig, ax = plt.subplots(figsize=(6.5, 3.8))
cells_grid = np.logspace(0, 3.5, 60)
ax.plot(cells_grid, 3 * cells_grid, linestyle=":", color=plots.PALETTE["grey"],
        label="rows n x m (what the naive test counts)")
for rho, colour in [(0.01, "green"), (0.05, "orange"), (0.2, "red")]:
    ax.plot(cells_grid, effective_sample_size(3, cells_grid, rho), color=plots.PALETTE[colour],
            linewidth=2, label=f"n_eff, rho = {rho}")
    ax.axhline(3 / rho, color=plots.PALETTE[colour], linewidth=0.6, linestyle="--")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("cells per donor m")
ax.set_ylabel("sample size")
ax.set_title("With 3 donors, n_eff can never exceed 3 / rho")
ax.legend(fontsize=7)
course.show(fig, "effective_n")

# %% [markdown]
# **What you see.** With 500 cells per donor and a modest $\rho = 0.05$ the
# naive SE is 5 times too small, and 1,500 rows are worth about 58 independent
# values. With $\rho = 0.2$ they are worth 15: essentially the 3 donors. In the
# figure the dotted line is what a per-cell analysis believes it has; the
# coloured curves flatten at $n/\rho$ (dashed). Past a few dozen cells per
# donor, more cells add almost nothing.

# %% [markdown]
# ## 4. The consequence: false positives from per-cell tests
#
# A [standard error](../../../docs/terms/standard-error.md) that is 5 times too small does not stay inside a table.
# It goes into a t statistic and a [p-value](../../../docs/terms/p-value.md). Two library test functions make
# the comparison: `naive_ttest` uses every measurement as if it were
# independent; `unit_level_ttest` first averages the measurements of each unit
# (this average is called a **[pseudobulk](../../../docs/terms/pseudobulk.md)**
# in single-cell work, Topic 21) and then compares the unit means.

# %%
# Saved in the course library as biostat/testing.py
def naive_ttest(values, groups):
    """Welch t-test treating every value as independent (the WRONG test for
    clustered data, kept here to show the damage). Returns the p-value."""
    values = np.asarray(values)
    groups = np.asarray(groups)
    first, second = pd.unique(groups)[:2]
    return stats.ttest_ind(values[groups == first], values[groups == second], equal_var=False).pvalue

def unit_level_ttest(values, units, groups):
    """Average the values of each unit, then Welch t-test on the unit means.

    This is the pseudobulk test: n is the number of units, not of values.
    Returns the p-value.
    """
    table = pd.DataFrame({"value": values, "unit": units, "group": groups})
    unit_means = table.groupby("unit").agg(value=("value", "mean"), group=("group", "first"))
    first, second = pd.unique(unit_means["group"])[:2]
    return stats.ttest_ind(unit_means.loc[unit_means["group"] == first, "value"],
                           unit_means.loc[unit_means["group"] == second, "value"],
                           equal_var=False).pvalue

# %% [markdown]
# Now many studies with **no real effect**: 4 donors per group, all drawn
# from the same distribution. Each study is tested both ways, and we count how
# often each says $p < 0.05$.

# %%
def false_positive_rates(sigma_between, sigma_within, per_unit, rng, units_per_group=4, n_studies=1500):
    """Share of null studies with p < 0.05, for the naive and the unit-level test."""
    naive_hits = 0
    unit_hits = 0
    for _ in range(n_studies):
        values, unit = simulate.clustered_sample(2 * units_per_group, per_unit,
                                                 sigma_between, sigma_within, rng)
        group = np.where(unit < units_per_group, "A", "B")
        naive_hits += naive_ttest(values, group) < 0.05
        unit_hits += unit_level_ttest(values, unit, group) < 0.05
    return naive_hits / n_studies, unit_hits / n_studies

rows = []
for sigma_between, per_unit in [(0.5, 200), (1.0, 200), (1.0, 1000)]:
    naive_rate, unit_rate = false_positive_rates(sigma_between, 1.0, per_unit, rng)
    rows.append({"setting": f"sigma_b={sigma_between}, m={per_unit}",
                 "rho": intraclass_correlation(sigma_between, 1.0),
                 "per-cell test": naive_rate, "donor-level test": unit_rate})
false_positives = pd.DataFrame(rows)
course.show_table(false_positives)

fig, ax = plt.subplots(figsize=(7, 3.4))
positions = np.arange(len(false_positives))
ax.bar(positions - 0.2, false_positives["per-cell test"], 0.4, color=plots.PALETTE["red"],
       label="per-cell test")
ax.bar(positions + 0.2, false_positives["donor-level test"], 0.4, color=plots.PALETTE["green"],
       label="donor-level test")
ax.axhline(0.05, color="black", linestyle="--")
ax.set_xticks(positions, false_positives["setting"])
ax.set_ylabel("false positive rate")
ax.set_title("No real effect in any study")
ax.legend()
course.show(fig, "false_positives")

# %% [markdown]
# **What you see.** The donor-level test keeps its 5%. The per-cell test
# rejects in most null studies: it is not "slightly liberal", it is broken.
# This is [pseudoreplication](../../../docs/terms/pseudoreplication.md) (Hurlbert 1984), and Aarts et al. (2014) report
# false-positive rates of up to 80% from it. This is the mechanism behind the
# false discoveries of naive single-cell differential expression (Squair et
# al. 2021; Zimmerman et al. 2021; Topic 21).

# %% [markdown]
# ### Example 1: How many cells, how many donors?
#
# Section 2 showed the variance floor. Suppose you can afford 1,200 cells in
# total.
#
# **Goal.** For the designs 3 x 400, 6 x 200, 12 x 100 and 24 x 50
# (donors x cells), compute eq. (1.5) with $\sigma_b = \sigma_e = 1$ using
# `variance_of_grand_mean`, and the SE.

# %%
rows = []
for n, m in [(3, 400), (6, 200), (12, 100), (24, 50)]:
    variance = variance_of_grand_mean(n, m, 1, 1)
    rows.append({"donors": n, "cells per donor": m, "Var of mean": variance,
                 "SE": np.sqrt(variance)})
course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** The same 1,200 cells give an SE of 0.58 with 3
# donors and 0.21 with 24.
#
# **Why.** The between-donor term dominates, so spreading the same
# cells across more donors is almost always better (Topic 9, eq. (9.7), and
# Topic 44).

# %% [markdown]
# ## 5. Estimands and randomisation
#
# Getting $n$ right protects the standard error. A second decision protects
# the estimate itself: being clear about *what* you are estimating. An
# **estimand** is the quantity the study is meant to estimate, written down
# before any data exist (Lundberg et al. 2021).
#
# For a treatment, the natural estimand is causal, and it is defined through
# **potential outcomes**. Each unit has two: $Y_i(1)$, its outcome if treated,
# and $Y_i(0)$, its outcome if not. We only ever see one of them (Holland
# 1986) (eqs. (1.1)-(1.3)):
#
# $$Y_i = A_i Y_i(1) + (1 - A_i) Y_i(0), \qquad \tau = \mathbb{E}[Y(1) - Y(0)] = \mathbb{E}[Y \mid A=1] - \mathbb{E}[Y \mid A=0] \ \text{(if randomised)}$$
#
# where $A_i$ is 1 if unit $i$ is treated, and $\tau$ ("tau") is the average
# treatment effect. The second equality, a plain difference in means, holds
# only when treatment is assigned at random.
#
# A simulation can do what no experiment can: give every patient *both*
# potential outcomes. Here the true effect is 2, and a severity score raises
# the outcome. We then assign treatment two ways: by coin flip, and
# observationally (sicker patients more likely to be treated, through the
# logistic function $1/(1 + e^{-1.5 \times \text{severity}})$). Each column of
# the table is one quantity for all patients.

# %%
def potential_outcomes(n, effect, rng):
    """Patients with a severity and BOTH potential outcomes y0 and y1 = y0 + effect."""
    severity = rng.normal(0, 1, n)
    y0 = 10 + 3 * severity + rng.normal(0, 1, n)
    return pd.DataFrame({"severity": severity, "y0": y0, "y1": y0 + effect})

def observed_outcome(patients, treated):
    """Eq. (1.1): we see y1 for the treated and y0 for the others."""
    return np.where(treated == 1, patients["y1"], patients["y0"])

patients = potential_outcomes(20_000, effect=2.0, rng=rng)
patients["A_random"] = rng.binomial(1, 0.5, len(patients))
patients["A_observed"] = rng.binomial(1, 1 / (1 + np.exp(-1.5 * patients["severity"])))
patients["Y_random"] = observed_outcome(patients, patients["A_random"])
patients["Y_observed"] = observed_outcome(patients, patients["A_observed"])
course.show_table(patients.head())

# %% [markdown]
# Three estimates of $\tau$: the randomised difference in means, the crude
# observational difference, and the observational difference adjusted for
# severity with [least squares](../../../docs/terms/least-squares.md) (`np.linalg.lstsq` solves the least-squares
# problem for a matrix of predictors; its second coefficient is the treatment
# effect at fixed severity, as in F6).

# %%
def difference_in_means(outcome, treated):
    return np.mean(outcome[treated == 1]) - np.mean(outcome[treated == 0])

predictors = np.column_stack([np.ones(len(patients)), patients["A_observed"], patients["severity"]])
adjusted_effect = np.linalg.lstsq(predictors, patients["Y_observed"], rcond=None)[0][1]

estimates = pd.DataFrame({
    "design": ["randomised", "observational, crude", "observational, adjusted"],
    "estimate": [difference_in_means(patients["Y_random"], patients["A_random"]),
                 difference_in_means(patients["Y_observed"], patients["A_observed"]),
                 adjusted_effect]})
course.show_table(estimates)

fig, axes = plt.subplots(1, 2, figsize=(11, 3.2), gridspec_kw={"width_ratios": [1, 2]})
plots.causal_diagram(axes[0], {"A": (0, 0), "Y": (2, 0), "S": (1, 1)},
                     [("S", "A"), ("S", "Y"), ("A", "Y")], highlight="S",
                     title="observational: severity S confounds")
axes[1].barh(estimates["design"], estimates["estimate"],
             color=[plots.PALETTE["blue"], plots.PALETTE["red"], plots.PALETTE["green"]])
axes[1].axvline(2.0, color="black", linewidth=2)
axes[1].set_xlabel("estimated treatment effect (truth = 2)")
axes[1].set_title("Randomisation identifies the estimand")
course.show(fig, "estimands")

# %% [markdown]
# **What you see.** The randomised difference recovers 2. The crude
# observational difference is badly [biased](../../../docs/terms/bias.md),
# because the treated group is sicker: the causal diagram (from F6) has an
# arrow from severity into treatment. Adjusting for the measured
# [confounder](../../../docs/terms/confounder.md) recovers the truth; an
# unmeasured one could not be adjusted for (F6, Topic 32).

# %% [markdown]
# ## 6. Designs that cannot answer the question
#
# Randomisation fixes confounding by people's choices. A lab can create the
# same problem with its own schedule. If every control sample is processed in
# batch 1 and every treated sample in batch 2, the
# [design matrix](../../../docs/terms/design-matrix.md) (one row per sample, one
# column per term of the model) has two identical columns, and the condition
# effect cannot be separated from the [batch effect](../../../docs/terms/batch-effect.md) by any analysis.
#
# The **rank** of a matrix is the number of its columns that are not
# combinations of the others; a model can estimate as many terms as the rank.
# `design_rank` builds the matrix [intercept, condition, batch] and returns it
# with its rank, and the library heatmap from Module 00 draws it.

# %%
# Saved in the course library as biostat/design.py
def design_rank(condition, batch):
    """Design matrix [intercept, condition, batch] and its rank. Full rank is 3;
    rank 2 means condition and batch cannot be told apart."""
    matrix = np.column_stack([np.ones(len(condition)), condition, batch])
    return matrix, int(np.linalg.matrix_rank(matrix))

# %%
layouts = {"confounded": ([0, 0, 0, 1, 1, 1], [0, 0, 0, 1, 1, 1]),
           "balanced": ([0, 0, 0, 1, 1, 1], [0, 1, 0, 1, 0, 1])}

fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
for ax, (name, (condition, batch)) in zip(axes, layouts.items()):
    matrix, rank = design_rank(condition, batch)
    print(f"{name:<11} condition {condition}  batch {batch}  rank {rank} of 3")
    plots.heatmap(ax, matrix, [f"sample {i + 1}" for i in range(6)], ["intercept", "condition", "batch"],
                  cmap="Blues", vmin=0, vmax=1.3, annotate=True, number_format="{:.0f}",
                  title=f"{name}: rank {rank} of 3")
course.show(fig, "design_matrices")

# %% [markdown]
# **What you see.** In the confounded design the condition and batch columns
# are identical, so the matrix has only two independent columns: rank 2 of 3.
# Crossing condition with batch restores full rank. Check this *before*
# collecting data (Leek et al. 2010; Topic 19).
#
# [Module 02](02_data_structures_and_scales.ipynb) moves from the design to
# the data it produces: what kind of numbers they are, and what that means for
# the analysis.
#

# %% [markdown]
# ### Example 2: Aggregate before testing
#
# Here is one null dataset of 4 versus 4 donors with 300 cells each, drawn
# with the library SuperPlot. There is no group difference at all.

# %%
cell_values, cell_donor = simulate.clustered_sample(8, 300, 1.0, 1.0, rng)
cell_group = np.where(cell_donor < 4, "group A", "group B")

fig, ax = plt.subplots(figsize=(7, 3.4))
superplot(ax, cell_values, cell_donor, cell_group, point_size=2,
          title="No true group difference", ylabel="cell value")
course.show(fig, "problem2_cells")

# %% [markdown]
# **Goal.** Compute the per-cell p-value with `naive_ttest` and the
# donor-level p-value with `unit_level_ttest`.

# %%
p_cell = naive_ttest(cell_values, cell_group)
p_donor = unit_level_ttest(cell_values, cell_donor, cell_group)
print(f"per-cell p = {p_cell:.2e};  donor-level p = {p_donor:.3f}")

# %% [markdown]
# **What you see.** The per-cell p-value is usually tiny; the
# donor-level one is usually unremarkable.
#
# **Why.** The donors differ by chance; the per-cell test mistakes
# that for a group effect because it thinks it has 2,400 independent values.
# The donor-level test knows it has 8.

# %% [markdown]
# ## What to take away
#
# 1. $n$ is the number of **independent units**; measurements within a unit
#    are sub-samples.
# 2. $\operatorname{Var}(\bar Y) = \sigma_b^2/n + \sigma_e^2/(nm)$: more
#    measurements cannot beat the donor floor.
# 3. The design effect $1 + (m - 1)\rho$ says how badly naive SEs lie.
# 4. Test at the level of the unit (pseudobulk), or model it (Topic 14).
# 5. Write the estimand down first. Randomisation identifies the causal
#    estimand; confounded designs cannot be rescued by analysis.
#
# ## Sources
#
# - Aarts E, et al. (2014). A solution to dependency: using multilevel analysis to accommodate nested data. *Nature Neuroscience* 17:491-496. [doi](https://doi.org/10.1038/nn.3648)
# - Holland PW (1986). Statistics and causal inference. *Journal of the American Statistical Association* 81(396):945-960. [doi](https://doi.org/10.1080/01621459.1986.10478354)
# - Hurlbert SH (1984). Pseudoreplication and the design of ecological field experiments. *Ecological Monographs* 54(2):187-211. [doi](https://doi.org/10.2307/1942661)
# - Killip S, Mahfoud Z, Pearce K (2004). What is an intracluster correlation coefficient? Crucial concepts for primary care researchers. *Annals of Family Medicine* 2(3):204-208. [doi](https://doi.org/10.1370/afm.141)
# - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
# - Lundberg I, Johnson R, Stewart BM (2021). What is your estimand? Defining the target quantity connects statistical evidence to theory. *American Sociological Review* 86(3):532-565. [doi](https://doi.org/10.1177/00031224211004187)
# - Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
# - Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications* 12:738. [doi](https://doi.org/10.1038/s41467-021-21038-1)
#
# **Next:** [Module 02](02_data_structures_and_scales.ipynb).
