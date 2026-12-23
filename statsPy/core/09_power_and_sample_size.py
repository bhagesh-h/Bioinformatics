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
# # Module 09: Power, sample size, and design
#
# **Curriculum link:** Topic 9, equations (9.1)-(9.10)
# ([Topic 9](../../../docs/topics/topic-9-power-sample-size-and-design-optimisation.md))
# **Assumes:** `01`, `04`, `06`, `07`, `08`.
# **Reading order:** step 18 of 74, about 90 minutes.
#
# **Next:** [Module 10 Correlation and dependence](10_correlation_and_dependence.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 08 ended with a list of genes. How long that list could ever be was
# decided before any data existed: with 8 samples per group the screen found
# most of the real genes, and with 4 per group the same screen finds far
# fewer. The chance that an experiment detects an effect that is really there
# is its [power](../../../docs/terms/power.md), $1 - \beta$ (F5 met it next to
# $\alpha$). It depends on three things known before the experiment: how big
# the effect is, how noisy the measurements are, and the design (how many
# samples, paired or not, donors or cells, replicates or reads).
#
# This module computes power three ways. First by simulation, which always
# works: make many fake experiments with the effect built in and count how
# often the test finds it. Then by formula, which turns the same curve into a
# sample-size rule. Then for the design choices biologists actually face.
# Each calculation becomes a library function, so later modules, and your own
# experiments, can be planned in one line.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | power by simulation, eq. (9.10) | a function that takes another function as an argument; `**settings` |
# | power and sample size by formula, eqs. (9.1)-(9.4) | the noncentral t, `stats.nct`; `statsmodels` to check |
# | why "observed power" adds nothing | |
# | pairing gains and the cost of nested (clustered) measurements, eqs. (9.5)-(9.6) | |
# | donors versus cells on a budget, eq. (9.7) | |
# | replicates versus sequencing depth, eqs. (9.8)-(9.9) | a power heatmap |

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
from statsmodels.stats.power import TTestIndPower      # statsmodels: reference power calculations
import course                                          # course helpers: course.show(), course.check()
from biostat import plots, design, simulate, testing   # course library

course.setup("09_power_and_sample_size")
rng = np.random.default_rng(9)

# %% [markdown]
# ## 1. Power is a rate you can simulate
#
# Take the simplest experiment: two groups of $n$ mice and a true difference
# of $d$ [standard deviations](../../../docs/terms/standard-deviation.md) between them ($d = 0.8$ is what Cohen 1992 calls
# a large effect). Run it once and the [t-test](../../../docs/terms/t-test.md) either rejects $H_0$ or it does
# not. Run it thousands of times on the computer, with the effect built in,
# and the share of rejections is the power (eq. (9.10)):
#
# $$\widehat{\text{power}} = \frac{1}{B}\sum_{b=1}^{B}\mathbb{1}\{\text{analysis of simulated dataset } b \text{ rejects}\}$$
#
# where $B$ is the number of simulated datasets and $\mathbb{1}\{\cdot\}$ is 1
# when the analysis rejects and 0 when it does not. The answer is itself an
# estimate from $B$ tries, so it has a Monte Carlo [standard error](../../../docs/terms/standard-error.md),
# $\sqrt{\widehat{\text{power}}\,(1 - \widehat{\text{power}})/B}$ (Topic 40).
#
# The library function below does not know what the experiment is. It is
# handed a function, `one_experiment`, that simulates and analyses one dataset
# and returns its p-value, and it simply calls it `n_simulations` times. Any
# extra named arguments (`n=10, d=0.8`) are collected by `**settings` and
# passed on to `one_experiment`. That is what makes it reusable: section 7
# hands it a single-cell experiment instead.

# %%
# Saved in the course library as biostat/design.py
def simulated_power(one_experiment, n_simulations, rng, alpha=0.05, **settings):
    """Power by simulation (eq. (9.10)): the share of simulated experiments
    whose p-value is below alpha.

    one_experiment  a function one_experiment(rng, **settings) that simulates
                    one dataset with the effect built in, analyses it and
                    returns its p-value
    settings        any named arguments for one_experiment (n=10, d=0.8, ...)
    Returns the estimated power and its Monte Carlo standard error.
    """
    pvalues = np.array([one_experiment(rng, **settings) for _ in range(n_simulations)])
    power = np.mean(pvalues < alpha)
    return power, np.sqrt(power * (1 - power) / n_simulations)

# %% [markdown]
# The experiment itself is a small function: two groups of $n$ Normal values,
# the treated group shifted by $d$, compared with a pooled t-test.

# %%
def two_group_experiment(rng, n, d):
    """One experiment: n controls and n treated, true difference d SDs; returns the t-test p-value."""
    control = rng.normal(0, 1, n)
    treated = rng.normal(d, 1, n)
    return stats.ttest_ind(treated, control).pvalue

power, mcse = simulated_power(two_group_experiment, 2000, rng, n=10, d=0.8)
print(f"n = 10 per group, d = 0.8: simulated power {power:.3f} (Monte Carlo SE {mcse:.3f})")

sizes = np.arange(4, 44, 4)
simulated = np.array([simulated_power(two_group_experiment, 2000, rng, n=n, d=0.8) for n in sizes])

fig, ax = plt.subplots()
ax.errorbar(sizes, simulated[:, 0], yerr=1.96 * simulated[:, 1], fmt="o", color=plots.PALETTE["blue"],
            capsize=3, label="simulated, 2,000 experiments each")
ax.axhline(0.8, color=plots.PALETTE["grey"], linestyle="--", label="80% power")
ax.set_xlabel("n per group")
ax.set_ylabel("power")
ax.set_ylim(0, 1)
ax.set_title("d = 0.8: the chance of a significant result grows with n")
ax.legend()
course.show(fig, "simulated_power")

# %% [markdown]
# **What you see.** With 10 mice per group a large effect is found in only
# about 4 experiments out of 10; it takes about 26 per group to reach the
# usual 80%. Each point is the share of 2,000 simulated experiments that
# rejected, with a 95% band for its [Monte Carlo](../../../docs/terms/monte-carlo-simulation.md) error.

# %% [markdown]
# ## 2. The same curve from a formula
#
# Simulation always works but is slow and a little noisy. For this simple
# design the curve has a formula. Under $H_0$ the t statistic is centred at 0;
# with a true difference it is centred at $d\sqrt{n/2}$, the difference
# divided by its standard error. Power is the share of that shifted
# distribution beyond the cut-off (eq. (9.1)):
#
# $$1 - \beta \approx \Phi\!\left( \frac{\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right), \qquad d = \frac{\delta}{\sigma}$$
#
# where $\delta$ is the true difference, $\sigma$ the SD, $\Phi$ the normal
# CDF and $z_{1-\alpha/2}$ its cut-off (1.96). This ignores the far tail on
# the wrong side, which is tiny. The exact version (eq. (9.4)) replaces the
# normal by the [t distribution](../../../docs/terms/t-distribution.md) with $2n - 2$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) and the
# shifted centre by a **noncentral t** with noncentrality
# $\lambda = d\sqrt{n/2}$; `stats.nct` gives it. Turning the formula round
# gives the sample size for a target power (eqs. (9.2)-(9.3)):
#
# $$n = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2}{d^{2}} \approx \frac{16}{d^2} \text{ per group}$$
#
# where 16 is $2(1.96 + 0.84)^2$, the value for 80% power at $\alpha = 0.05$
# (Lehr 1992).

# %%
# Saved in the course library as biostat/design.py
def power_two_groups(d, n, alpha=0.05):
    """Power of a two-sided, two-sample t-test with n per group and true
    standardised difference d (eq. (9.4)): the share of the noncentral t
    beyond the two critical values."""
    df = 2 * n - 2
    critical = stats.t.ppf(1 - alpha / 2, df)
    centre = d * np.sqrt(n / 2)
    return stats.nct.sf(critical, df, centre) + stats.nct.cdf(-critical, df, centre)

def sample_size_two_groups(d, power=0.8, alpha=0.05):
    """The smallest n per group whose exact power (power_two_groups) reaches
    `power`; the normal formula (9.2) gives the starting point."""
    guess = 2 * (stats.norm.ppf(1 - alpha / 2) + stats.norm.ppf(power)) ** 2 / d ** 2
    n = max(2, int(np.floor(guess)) - 2)
    while power_two_groups(d, n, alpha) < power:
        n += 1
    return n

# %% [markdown]
# `sample_size_two_groups` starts just below the normal-formula answer and
# counts up until the exact power reaches the target: a `while` loop runs for
# as long as its condition is true. Below, the formula curves are drawn over
# the simulated points of section 1, and the table checks the library against
# `statsmodels`.

# %%
grid = np.arange(3, 61)
fig, ax = plt.subplots()
for d, colour in [(0.5, "red"), (0.8, "orange"), (1.2, "blue")]:
    ax.plot(grid, power_two_groups(d, grid), color=plots.PALETTE[colour], label=f"d = {d}")
ax.plot(sizes, simulated[:, 0], "o", color=plots.PALETTE["orange"], markeredgecolor="black",
        label="simulated (d = 0.8)")
ax.axhline(0.8, color=plots.PALETTE["grey"], linestyle="--")
ax.set_xlabel("n per group")
ax.set_ylabel("power")
ax.set_title("Exact power (lines) agrees with simulation (points)")
ax.legend()
course.show(fig, "power_curves")

rows = []
for d in [0.5, 0.8, 1.2, 2.0]:
    rows.append({"d": d,
                 "16 / d^2": 16 / d ** 2,
                 "library: exact n": sample_size_two_groups(d),
                 "statsmodels n": TTestIndPower().solve_power(effect_size=d, power=0.8, alpha=0.05)})
course.show_table(pd.DataFrame(rows), digits=1)

# %% [markdown]
# **What you see.** The exact curve for $d = 0.8$ runs through the simulated
# points. A large effect needs 26 per group for 80% power and a medium one
# ($d = 0.5$) needs 64; the 16/$d^2$ rule is within one or two of the exact
# answer, and `statsmodels` agrees (it reports the unrounded $n$).
#
# One picture summarises what a design can see. Each square below is the
# power for one [effect size](../../../docs/terms/effect-size.md) and one $n$:

# %%
effects = np.array([0.2, 0.5, 0.8, 1.2, 1.5, 2.0, 3.0])
group_sizes = np.array([3, 4, 5, 6, 8, 10, 15, 20, 30, 50])
power_map = np.array([[power_two_groups(d, n) for n in group_sizes] for d in effects])

fig, ax = plt.subplots(figsize=(8, 3.8))
plots.heatmap(ax, power_map, row_labels=[f"d = {d}" for d in effects], column_labels=[str(n) for n in group_sizes],
              cmap="viridis", vmin=0, vmax=1, annotate=True, number_format="{:.0%}",
              colorbar_label="power", title="Power of a two-group t-test (columns: n per group)")
course.show(fig, "power_map")

# %% [markdown]
# **What you see.** Experiments with 3 to 6 animals per group sit in the left
# columns. They are common: across 703 physiology papers, the smallest group
# in a figure had a median of 4 [independent observations](../../../docs/terms/independence-of-observations.md), and half of the
# papers had 3 to 6 (Weissgerber et al. 2015). With 6 per group only effects
# of about 2 standard deviations are found reliably (88% of the time); with 3
# per group even $d = 2$ is found less than half the time, and $d = 1.2$ one
# time in five.

# %% [markdown]
# ## 3. "Observed power" adds nothing
#
# Papers sometimes report "post-hoc" power, computed by plugging the observed
# effect into the formula. It is a fixed function of the
# [p-value](../../../docs/terms/p-value.md): turn $p$ into its [z-score](../../../docs/terms/standard-normal-and-z-score.md) and the
# observed power follows, with nothing new in it. The curve below is that
# function, using the normal version of eq. (9.1).

# %%
pvalues = np.linspace(0.001, 0.5, 200)
z_observed = stats.norm.ppf(1 - pvalues / 2)
observed_power = stats.norm.cdf(z_observed - 1.96) + stats.norm.cdf(-z_observed - 1.96)

fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.plot(pvalues, observed_power, color=plots.PALETTE["purple"])
ax.axvline(0.05, color=plots.PALETTE["grey"], linestyle=":")
ax.set_xlabel("p-value")
ax.set_ylabel("'observed power'")
ax.set_title("p = 0.05 always gives an observed power of 0.5")
course.show(fig, "observed_power")

# %% [markdown]
# **What you see.** One p-value, one observed power: it restates the result
# and cannot explain a non-significant one (Hoenig and Heisey 2001). Plan
# power before the experiment, from an effect that would matter
# scientifically.

# %% [markdown]
# ## 4. Pairing gains, nested measurements cost
#
# The design changes the noise, and with it the sample size. Module 04 showed
# (eq. (4.3)) that the difference of two measurements on the same mouse has
# [variance](../../../docs/terms/variance.md) $2\sigma^2(1 - r)$, where $r$ is the [correlation](../../../docs/terms/correlation.md) between the two
# measurements. A paired design therefore needs (eq. (9.5))
#
# $$n_{\text{pairs}} = \frac{\big(z_{1-\alpha/2}+z_{1-\beta}\big)^2 \cdot 2(1-r)\sigma^2}{\delta^2},$$
#
# which is the per-group $n$ of an unpaired design times $(1 - r)$. Nested measurements
# work the other way. Module 01 showed that $m$ measurements on one unit,
# with [intraclass correlation](../../../docs/terms/intraclass-correlation.md) $\rho$, count as
# only $m / [1 + (m-1)\rho]$ independent ones, so (eq. (9.6))
#
# $$n_{\text{clustered}} = n_{\text{indep}} \times \big[1 + (m-1)\rho\big]$$
#
# measurements are needed, where the bracket is the
# [design effect](../../../docs/terms/design-effect.md) from the library.
# Dividing by $m$ gives the number of units. As $m$ grows, the units needed
# fall towards $n_{\text{indep}} \times \rho$ and never below it: extra cells
# cannot replace mice.

# %%
n_independent = sample_size_two_groups(0.8)
correlations = np.linspace(0, 0.9, 50)
cells_per_mouse = np.unique(np.round(np.logspace(0, 3, 40)).astype(int))
rho = 0.2
mice_needed = n_independent * design.design_effect(cells_per_mouse, rho) / cells_per_mouse

fig, (left, right) = plt.subplots(1, 2, figsize=(11, 3.8))
left.plot(correlations, n_independent * (1 - correlations), color=plots.PALETTE["green"])
left.axhline(n_independent, color=plots.PALETTE["grey"], linestyle="--", label="unpaired: n per group")
left.set_xlabel("correlation r between the two measurements")
left.set_ylabel("pairs needed")
left.set_title("Pairing: (1 - r) times the unpaired n")
left.legend()
right.plot(cells_per_mouse, mice_needed, color=plots.PALETTE["orange"])
right.axhline(n_independent * rho, color=plots.PALETTE["red"], linestyle="--", label=f"floor: n x rho = {n_independent * rho:.1f}")
right.set_xscale("log")
right.set_xlabel("cells measured per mouse, m")
right.set_ylabel("mice needed per group")
right.set_title(f"Clustering (rho = {rho}): cells cannot replace mice")
right.legend()
course.show(fig, "pairing_and_clustering")

# %% [markdown]
# **What you see.** With $d = 0.8$ an unpaired design needs 26 mice per group.
# Measuring each mouse before and after with $r = 0.8$ cuts that to about 5
# pairs. Measuring many cells per mouse helps only up to a point: with
# $\rho = 0.2$ no number of cells brings the mice needed below about 5 per
# group.
#
# The pairing formula is an approximation, so we check it by simulation with
# the library's `paired_measurements` (F3) and a paired t-test:

# %%
def paired_experiment(rng, n_pairs, d, correlation):
    """One paired experiment: before and after on n_pairs units; returns the paired t-test p-value."""
    before, after = simulate.paired_measurements(n_pairs, 1.0, correlation, rng, effect=d)
    return stats.ttest_rel(after, before).pvalue

for pairs in [5, 6, 7]:
    power, mcse = simulated_power(paired_experiment, 4000, rng, n_pairs=pairs, d=0.8, correlation=0.8)
    print(f"{pairs} pairs, r = 0.8: simulated power {power:.2f} (+/- {1.96 * mcse:.2f})")

# %% [markdown]
# **What you see.** The formula's 5 pairs give about 60% power, not 80%:
# with so few pairs the t distribution has only 4 degrees of freedom and its
# heavy tails cost power. Two more pairs restore it. With small numbers,
# check a formula's answer by simulation or use the exact t version.

# %% [markdown]
# ## 5. More donors or more cells, on a budget
#
# Single-cell studies pay twice: for every donor (recruitment, a sample, a
# library) and for every cell sequenced. With $n$ donors and $m$ cells each,
# the cost is $n(c_{\text{donor}} + m\,c_{\text{cell}})$ (eq. (44.2)) and
# the variance of the mean is $\sigma_b^2/n + \sigma_e^2/(nm)$ (eq. (1.5),
# `design.variance_of_grand_mean`). For a fixed budget the variance is
# smallest at (eq. (9.7))
#
# $$m^{*} = \sqrt{\frac{\sigma_e^2}{\sigma_b^2}\cdot\frac{c_{\text{donor}}}{c_{\text{cell}}}}$$
#
# where $\sigma_b^2$ is the between-donor and $\sigma_e^2$ the within-donor
# variance, and $c_{\text{donor}}$, $c_{\text{cell}}$ the costs of one donor
# and one cell. Expensive donors or noisy cells push $m^*$ up; a large
# donor-to-donor variance pushes it down.

# %%
# Saved in the course library as biostat/design.py
def best_cells_per_donor(var_between, var_within, cost_donor, cost_cell):
    """Cells per donor that make the variance of the mean smallest for a fixed
    budget (eq. (9.7))."""
    return np.sqrt(var_within / var_between * cost_donor / cost_cell)

# %%
budget, cost_donor, cost_cell = 50_000, 1_000, 2
var_between, var_within = 0.2, 4.0
m = np.arange(1, 1001)
donors = budget / (cost_donor + m * cost_cell)
variance = design.variance_of_grand_mean(donors, m, np.sqrt(var_between), np.sqrt(var_within))
m_star = best_cells_per_donor(var_between, var_within, cost_donor, cost_cell)

fig, ax = plt.subplots()
ax.plot(m, variance, color=plots.PALETTE["blue"])
ax.axvline(m_star, color=plots.PALETTE["red"], linestyle="--", label=f"m* = {m_star:.0f} cells per donor")
ax.set_xscale("log")
ax.set_xlabel("cells per donor, m (budget fixed at 50,000)")
ax.set_ylabel("variance of the estimate")
ax.set_title(f"The optimum: {m_star:.0f} cells x {budget / (cost_donor + m_star * cost_cell):.0f} donors")
ax.legend()
course.show(fig, "donors_vs_cells")

# %% [markdown]
# **What you see.** A flat-bottomed curve. Around 100 cells per donor is
# best here (with about 42 donors); 30 or 300 cells per donor cost only about
# 20% more variance, while 1,000 cells per donor doubles it by spending the
# budget on cells and leaving too few donors.

# %% [markdown]
# ## 6. Replicates or sequencing depth in RNA-seq
#
# For a gene with mean count $\mu$ and [dispersion](../../../docs/terms/dispersion.md) $\phi$
# (the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) of F3 and Topic 4), the log fold change between two
# groups of $n$ has variance (eq. (9.8))
#
# $$\operatorname{Var}(\hat\lambda) \approx \frac{2}{n}\left(\frac{1}{\mu} + \phi\right)$$
#
# where $\hat\lambda$ is the estimated [log fold change](../../../docs/terms/fold-change-and-log-fold-change.md).
# The $1/\mu$ part is counting noise and shrinks with sequencing depth; the
# $\phi$ part is real biological variation between samples and does not.
# Power follows as in eq. (9.1), and turning it round gives the replicates
# needed (eq. (9.9)):
#
# $$n \approx \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \left(\tfrac{1}{\mu} + \phi\right)}{\lambda^2}.$$

# %%
# Saved in the course library as biostat/design.py
def rnaseq_power(n_per_group, mean_count, dispersion, fold_change, alpha=0.05):
    """Approximate power to detect a fold change for a negative binomial gene
    (eq. (9.8)): the log fold change over its standard error
    sqrt((2 / n) (1 / mu + phi)), compared with the normal cut-off."""
    se = np.sqrt(2 / n_per_group * (1 / mean_count + dispersion))
    z = stats.norm.ppf(1 - alpha / 2)
    shift = np.log(fold_change) / se
    return stats.norm.cdf(shift - z) + stats.norm.cdf(-shift - z)

def rnaseq_sample_size(mean_count, dispersion, fold_change, power=0.8, alpha=0.05):
    """Replicates per group for the target power (eq. (9.9)), rounded up."""
    z_sum = stats.norm.ppf(1 - alpha / 2) + stats.norm.ppf(power)
    return int(np.ceil(2 * z_sum ** 2 * (1 / mean_count + dispersion) / np.log(fold_change) ** 2))

# %%
depths = np.logspace(-0.5, 3, 200)
fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.9))
for n, colour in [(3, "red"), (5, "orange"), (10, "blue"), (20, "green")]:
    left.plot(depths, rnaseq_power(n, depths, 0.1, 1.5), color=plots.PALETTE[colour], label=f"n = {n}")
left.axhline(0.8, color=plots.PALETTE["grey"], linestyle="--")
left.set_xscale("log")
left.set_xlabel("mean count of the gene (sequencing depth)")
left.set_ylabel("power")
left.set_title("Fold change 1.5, dispersion 0.1")
left.legend()

replicates = np.array([3, 4, 6, 8, 10, 15, 20])
mean_counts = np.array([1, 3, 10, 30, 100, 300, 1000])
grid_power = np.array([[rnaseq_power(n, mu, 0.1, 1.5) for mu in mean_counts] for n in replicates])
plots.heatmap(right, grid_power, row_labels=[f"n = {n}" for n in replicates], column_labels=[str(mu) for mu in mean_counts],
              cmap="viridis", vmin=0, vmax=1, annotate=True, number_format="{:.0%}",
              colorbar_label="power", title="Rows: replicates; columns: mean count")
course.show(fig, "depth_vs_replicates")

print("replicates for 80% power at mean count 100:", rnaseq_sample_size(100, 0.1, 1.5))

# %% [markdown]
# **What you see.** Every curve levels off: once a gene has about 100 reads,
# $1/\mu$ is small next to $\phi$ and more depth buys little (in a real
# cell-line experiment, reads beyond 10 million per sample added little power,
# while replicates always helped; Liu et al. 2014). The ceiling is set by the
# replicates. With 3 per group no depth gives more than about 35% power for a
# 1.5-fold change; 10 per group reach about 80% for well-expressed genes, and
# eq. (9.9) asks for 11. A yeast experiment with 48 replicates per condition
# agrees: with 3 replicates most tools found only 20% to 40% of the changed
# genes, and the authors advise at least 6, or 12 when small changes matter
# (Schurch et al. 2016).

# %% [markdown]
# ### Example 1: The 16/d^2 rule
#
# **Goal.** Use the rule to find $n$ per group for $d = 1$ and $d = 2$,
# then check the exact power at that $n$ with `power_two_groups`.

# %%
for d in [1.0, 2.0]:
    n = int(np.ceil(16 / d ** 2))
    print(f"d = {d}: n = {n} per group, exact power {power_two_groups(d, n):.3f}")

# %% [markdown]
# **What you see.** 16 and 4 per group. At 16 the exact power is
# 78%, just short of 80%; at 4 it is only 66%.
#
# **Why.** The rule uses the [normal distribution](../../../docs/terms/normal-distribution.md). With 4 per group
# the t-test has only 6 degrees of freedom, and the t distribution's heavier
# tails cost real power. For small $n$, add one or two, or let
# `sample_size_two_groups` count up exactly (it says 6).

# %% [markdown]
# ## 7. Simulation for a design no formula covers
#
# Real designs are often messier than the formulas: cells nested in donors,
# a [pseudobulk](../../../docs/terms/pseudobulk.md) test, a particular number of cells. Simulation handles them
# with the same function as section 1. One experiment: two groups of donors,
# each donor with its own level (SD 0.45) and cells around it (SD 0.9, so
# $\rho = 0.2$), the treated donors shifted by 0.6; the analysis is the
# pseudobulk t-test of Module 01 (`testing.unit_level_ttest`), which averages
# each donor's cells first.

# %%
def single_cell_experiment(rng, donors, cells, shift, sd_between=0.45, sd_within=0.9):
    """One experiment: `donors` per group with `cells` each; returns the pseudobulk p-value."""
    control, control_unit = simulate.clustered_sample(donors, cells, sd_between, sd_within, rng)
    treated, treated_unit = simulate.clustered_sample(donors, cells, sd_between, sd_within, rng, mean=shift)
    values = np.concatenate([control, treated])
    units = np.concatenate([control_unit, treated_unit + donors])
    groups = np.repeat(["control", "treated"], donors * cells)
    return testing.unit_level_ttest(values, units, groups)

donor_counts = [3, 4, 6, 10]
cell_counts = [10, 50, 500]
grid = np.array([[simulated_power(single_cell_experiment, 400, rng, donors=n, cells=m, shift=0.6)[0]
                  for m in cell_counts] for n in donor_counts])

fig, ax = plt.subplots(figsize=(6, 3.6))
plots.heatmap(ax, grid, row_labels=[f"{n} donors" for n in donor_counts], column_labels=[f"{m} cells" for m in cell_counts],
              cmap="viridis", vmin=0, vmax=1, annotate=True, number_format="{:.0%}",
              colorbar_label="power", title="Simulated power, pseudobulk t-test")
course.show(fig, "single_cell_power")

# %% [markdown]
# **What you see.** Power climbs down the rows, with more donors. Across the
# columns it rises a little from 10 to 50 cells and then stops: 500 cells per
# donor are worth about the same as 50. About 10 donors per group, with 50
# or more cells each, come close to 80% power here. Each square is 400
# simulated experiments analysed exactly as planned, which is the honest way
# to plan any design.

# %% [markdown]
# ### Example 2: Cells or donors?
#
# **Goal.** With 4 donors per group, simulate the power for 10, 50 and
# 500 cells per donor, using `single_cell_experiment` from section 7.

# %%
for m in [10, 50, 500]:
    power, mcse = simulated_power(single_cell_experiment, 400, rng, donors=4, cells=m, shift=0.6)
    print(f"{m} cells per donor: power {power:.2f}")

# %% [markdown]
# **What you see.** Power rises a little from 10 to 50 cells and not
# at all from 50 to 500; with 4 donors it stays near 30%.
#
# **Why.** As eq. (1.5) says, more cells shrink only the
# within-donor term $\sigma_e^2/(nm)$. The between-donor term $\sigma_b^2/n$
# stays, and only more donors reduce it.

# %% [markdown]
# ### Example 3: How many pairs?
#
# **Goal.** A before/after measurement has $r = 0.6$. Use eq. (9.5),
# with the unpaired $n$ from `sample_size_two_groups`, to find the pairs
# needed for $d = 0.8$; then check the power by simulation with
# `paired_experiment`.

# %%
pairs = int(np.ceil(sample_size_two_groups(0.8) * (1 - 0.6)))
power, mcse = simulated_power(paired_experiment, 4000, rng, n_pairs=pairs, d=0.8, correlation=0.6)
print(f"{pairs} pairs: simulated power {power:.2f}")

# %% [markdown]
# **What you see.** 11 pairs, with simulated power of about 75%:
# a little short of 80%.
#
# **Why.** Eq. (9.5) is a normal approximation; with 11 pairs the
# t-test has 10 degrees of freedom, which still costs a little power, and
# one more pair reaches 80%. Even so, pairing with $r = 0.6$ needs fewer
# than half of the 26 mice per group.

# %% [markdown]
# ## What to take away
#
# 1. Power is the share of experiments that detect a real effect. Simulation
#    (9.10) gives it for any design; formulas (9.1)-(9.4) give it for simple ones.
# 2. About $16/d^2$ per group for 80% power: a large effect needs 26, and
#    3 to 6 animals per group detect only very large effects.
# 3. "Observed power" restates the p-value; plan power before the experiment.
# 4. Pairing multiplies the needed $n$ by $(1 - r)$; nesting (cells within
#    donors) multiplies the measurements by the design effect, and cells never
#    replace donors.
# 5. On a budget, use eq. (9.7) for cells per donor; in RNA-seq, depth
#    plateaus and replicates do not.
#
# ## Sources
#
# - Cohen J (1992). A power primer. *Psychological Bulletin* 112(1):155-159. [doi](https://doi.org/10.1037/0033-2909.112.1.155)
# - Hoenig JM, Heisey DM (2001). The abuse of power: the pervasive fallacy of power calculations for data analysis. *The American Statistician* 55(1):19-24. [doi](https://doi.org/10.1198/000313001300339897)
# - Lehr R (1992). Sixteen S-squared over D-squared: a relation for crude sample size estimates. *Statistics in Medicine* 11(8):1099-1102. [doi](https://doi.org/10.1002/sim.4780110811)
# - Liu Y, Zhou J, White KP (2014). RNA-seq differential expression studies: more sequence or more replication? *Bioinformatics* 30(3):301-304. [doi](https://doi.org/10.1093/bioinformatics/btt688)
# - Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
# - Weissgerber TL, Milic NM, Winham SJ, Garovic VD (2015). Beyond bar and line graphs: time for a new data presentation paradigm. *PLoS Biology* 13(4):e1002128. [doi](https://doi.org/10.1371/journal.pbio.1002128)
#
# **Next:** [Module 10 Correlation and dependence](10_correlation_and_dependence.ipynb).
