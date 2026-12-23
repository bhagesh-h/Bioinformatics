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
# # Foundations 5: Confidence intervals and p-values
#
# **Curriculum link:** Part 0, §0.7-§0.8, equations (0.34)-(0.40)
# ([0.7 Confidence intervals](../../../docs/topics/basics-07-confidence-intervals.md),
# [0.8 p-values](../../../docs/topics/basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md))
# **Assumes:** `F1`-`F4`.
# **Reading order:** step 5 of 74, about 120 minutes.
#
# **Next:** [F6 Connecting variables](F6_connecting_variables.ipynb).

# %% [markdown]
# ## Where we are
#
# F4 ended with a number that says how precise an [estimate](../../../docs/terms/estimate.md) is, the standard
# error. A standard error on its own is hard to act on. Papers turn it into
# two things: a **[confidence interval](../../../docs/terms/confidence-interval.md)**, the range of values the data are
# compatible with, and a **[p-value](../../../docs/terms/p-value.md)**, how surprising the data would be if
# nothing were going on. They are reported everywhere and often misread:
# Greenland et al. (2016) list 25 common misinterpretations. Both describe a
# **procedure** repeated many times, not your particular result. This notebook
# builds both from scratch and checks them by simulation.
#
# On the code side, we write a small class for intervals using a shortcut
# called a **dataclass**, and add a permutation test to the library.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | building a 95% CI, and what "95%" [means](../../../docs/terms/mean.md) | a dataclass: a class that mostly holds data |
# | reading the width, not just "excludes 0" | a plot function for many intervals (the basis of a forest plot) |
# | a p-value from shuffling labels (a [permutation test](../../../docs/terms/permutation-test.md)) | shuffling (`rng.permutation`) |
# | kinds of p-value; one- vs [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md); p-hacking | ready-made tests: `stats.ttest_ind`, `stats.mannwhitneyu` |
# | [type I](../../../docs/terms/type-i-error.md) and [type II](../../../docs/terms/type-ii-error.md) errors, [power](../../../docs/terms/power.md), [multiple testing](../../../docs/terms/multiple-testing.md) | reusing library functions from F2-F4 |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

from dataclasses import dataclass   # dataclass: a short way to write a class (Section 1)
import numpy as np                  # numpy: arrays, maths, random numbers
import pandas as pd                 # pandas: tables
import matplotlib.pyplot as plt     # matplotlib: figures
from scipy import stats             # scipy.stats: distributions and tests
import course                       # course helpers: course.show(), course.check()
from biostat import distributions, estimation, plots, probability, simulate   # course library

course.setup("F5_confidence_intervals_and_pvalues")
rng = np.random.default_rng(4)

# %% [markdown]
# ## 1. Building a confidence interval
#
# A standard error says how far an estimate typically lands from the truth.
# A confidence interval turns that into a range. Every interval in this course
# has the same shape (eqs. (0.34)-(0.36)):
#
# $$\text{estimate} \pm c \times \mathrm{SE}, \qquad \bar{y} \pm t_{0.975,\, n - 1} \times \frac{s}{\sqrt{n}}$$
#
# where SE is the [standard error](../../../docs/terms/standard-error.md) (F4),
# $c$ a critical value chosen so that the procedure succeeds 95% of the time,
# $\bar y$ and $s$ the [sample](../../../docs/terms/sample.md) mean and SD, and $t_{0.975, n-1}$ the 97.5%
# [quantile](../../../docs/terms/quantile.md) of the
# [t distribution](../../../docs/terms/t-distribution.md) with $n - 1$
# [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). With a known
# $\sigma$ we would use the normal value 1.96; with $\sigma$ estimated we need
# the slightly larger t value (F3, Section 7).
#
# An interval is three numbers that belong together (the estimate and the
# two ends) plus two questions we keep asking of it: does it contain a given
# value, and how wide is it? That is a job for a class. Because this class
# mostly holds data, we write it as a **dataclass**:
#
# - `@dataclass` is a **decorator**, a line starting with `@` that changes
#   the definition under it. It reads the list of fields (`estimate: float`
#   and so on) and writes `__init__` and `__repr__` for us.
# - `level: float = 0.95` gives the field a default value, like a function
#   argument.
# - The methods are written as usual. One has a special name: `__str__` is
#   what `print` uses, so an interval prints as one readable line.
#
# `t_interval` then builds an `Interval` from data with the formula above,
# using `estimation.describe_sample` from F4 for the mean and SE.

# %%
# Saved in the course library as biostat/estimation.py
from dataclasses import dataclass

@dataclass
class Interval:
    """A confidence interval: an estimate with a lower and an upper end."""
    estimate: float
    low: float
    high: float
    level: float = 0.95

    def contains(self, value):
        """True if `value` lies inside the interval."""
        return self.low <= value <= self.high

    def width(self):
        return self.high - self.low

    def __str__(self):
        """How print() shows it, e.g. 50.88 (95% CI 44.81 to 56.95)."""
        return f"{self.estimate:.2f} ({100 * self.level:g}% CI {self.low:.2f} to {self.high:.2f})"

def t_interval(values, level=0.95):
    """t confidence interval for the mean of `values` (eq. (0.36))."""
    summary = describe_sample(values)
    t_cutoff = stats.t.ppf(1 - (1 - level) / 2, summary["n"] - 1)
    return Interval(float(summary["mean"]),
                    float(summary["mean"] - t_cutoff * summary["se"]),
                    float(summary["mean"] + t_cutoff * summary["se"]),
                    level)

# %% [markdown]
# In the library file `describe_sample` sits just above (it was built in F4).
# In this notebook it lives in the imported module, so, as in F4, one line
# gives it its short name here. Then we build one interval for a sample of 16
# from a [population](../../../docs/terms/population.md) with $\mu = 50$, $\sigma = 10$, and print every
# ingredient.

# %%
describe_sample = estimation.describe_sample

population = distributions.Normal(50, 10)
sample = population.sample(16, rng)
summary = describe_sample(sample)
interval = t_interval(sample)

print(f"ybar = {summary['mean']:.3f},  s = {summary['sd']:.3f},  SE = s/sqrt(n) = {summary['se']:.3f}")
print(f"critical value t(0.975, 15) = {stats.t.ppf(0.975, 15):.3f}   (normal would be 1.960)")
print(interval)
print(f"width {interval.width():.2f};  contains the truth 50? {interval.contains(50)}")

# %% [markdown]
# **What you see.** `print(interval)` shows the estimate and its interval on
# one line, through `__str__`. Because $s$ comes from only 16 values, the t
# cut-off (2.13) is a little larger than 1.96.
#
# Many later figures show several intervals side by side: repeat experiments
# here, studies in a [meta-analysis](../../../docs/terms/meta-analysis.md) (Topic 38), genes or [hazard ratios](../../../docs/terms/hazard-and-hazard-ratio.md) later
# on. One library function draws them all: each interval is a horizontal
# line with a dot at its estimate, intervals that miss a reference value can
# be coloured differently, and a dashed line marks that value. Drawn for
# studies, this is a **forest plot**.

# %%
# Saved in the course library as biostat/plots.py
def interval_plot(ax, intervals, labels=None, reference=None, colors=None, title=""):
    """Horizontal confidence intervals, one per row (a forest plot).

    intervals  a list of objects with .estimate, .low and .high (Interval)
    labels     text for each row (optional)
    reference  draw a dashed line here; intervals missing it are drawn red
    """
    for row, interval in enumerate(intervals):
        if colors is not None:
            colour = colors[row]
        elif reference is not None and not (interval.low <= reference <= interval.high):
            colour = "#b2182b"
        else:
            colour = "#2166ac"
        ax.plot([interval.low, interval.high], [row, row], color=colour, linewidth=2)
        ax.plot(interval.estimate, row, "o", color=colour, markersize=4)
    if reference is not None:
        ax.axvline(reference, color="black", linestyle="--", linewidth=1)
    if labels is not None:
        ax.set_yticks(range(len(intervals)), labels)
    else:
        ax.set_yticks([])
    ax.set_ylim(-0.7, len(intervals) - 0.3)
    ax.invert_yaxis()
    ax.set_title(title)
    return ax

# %%
fig, axes = plt.subplots(2, 1, figsize=(7, 4.4), gridspec_kw={"height_ratios": [1, 1.4]})
axes[0].plot(sample, np.zeros(16) + 0.5, "o", color=plots.PALETTE["blue"], alpha=0.5)
interval_plot(axes[0], [interval], labels=["95% CI"], reference=50,
              title="One sample (dots), one interval, the truth (dashed)")
axes[0].set_ylim(1, -0.7)

z_grid = np.linspace(-4, 4, 300)
axes[1].plot(z_grid, distributions.Normal(0, 1).formula(z_grid), color=plots.PALETTE["grey"],
             label="normal")
axes[1].plot(z_grid, stats.t.pdf(z_grid, 15), color=plots.PALETTE["purple"], label="t, 15 df")
axes[1].axvline(1.96, color=plots.PALETTE["grey"], linestyle=":")
axes[1].axvline(stats.t.ppf(0.975, 15), color=plots.PALETTE["purple"], linestyle=":")
axes[1].set_xlabel("standardised distance")
axes[1].legend(fontsize=8)
course.show(fig, "build_ci")

# %% [markdown]
# **What you see.** Top: the 16 values, the interval built from them, and
# the truth inside it. Bottom: why the interval uses 2.13 rather than 1.96.
# The t [distribution](../../../docs/terms/distribution.md) with 15 degrees of freedom has heavier tails, so its
# 97.5% point (purple dotted line) sits a little further out.

# %% [markdown]
# ## 2. What "95% confident" means
#
# The interval above contains the truth. Was that luck? A confidence level is
# a promise about the **method**: build intervals this way in many
# experiments, and the stated share of them will contain $\mu$. We can test
# the promise because, in a simulation, we know $\mu$.
#
# The loop builds 10,000 intervals at each of four levels and counts how many
# contain 50, using the `contains` method.

# %%
rows = []
for level in [0.80, 0.90, 0.95, 0.99]:
    hits = 0
    for _ in range(10_000):
        if t_interval(population.sample(16, rng), level).contains(50):
            hits += 1
    rows.append({"level": level, "fraction of 10,000 intervals containing mu": hits / 10_000})
course.show_table(pd.DataFrame(rows))

fifty_intervals = [t_interval(population.sample(16, rng)) for _ in range(50)]
fig, ax = plt.subplots(figsize=(7.5, 4.5))
interval_plot(ax, fifty_intervals, reference=50,
              title="95% intervals from 50 experiments: red ones miss mu")
ax.set_xlabel("value")
ax.set_ylabel("50 repeat experiments")
course.show(fig, "coverage")

# %% [markdown]
# **What you see.** Each level keeps its promise, and in the picture about 1
# in 20 intervals (red) misses. The correct reading is about the method: "if
# I repeated this experiment, 95% of the intervals I built would contain
# $\mu$". The common reading, "there is a 95%
# [probability](../../../docs/terms/probability.md) that $\mu$ is in *my*
# interval", is wrong: your interval is now fixed, and $\mu$ either is in it
# or is not. (That second statement is what a Bayesian
# [credible interval](../../../docs/terms/credible-interval.md) gives, Topic 33.)

# %% [markdown]
# ## 3. Read the width, not just whether it excludes zero
#
# Because an interval is a range of compatible values, its width carries
# half the message. Two studies of the same effect: a large precise one
# (estimate 0.1, SE 0.15) and a small noisy one (estimate 2.5, SE 1.55). With a
# known SE the interval uses the normal cut-off: estimate $\pm 1.96 \times$ SE.

# %%
studies = pd.DataFrame({"study": ["large, precise", "small, noisy"],
                        "estimate": [0.1, 2.5], "SE": [0.15, 1.55]})
studies["CI low"] = studies["estimate"] - 1.96 * studies["SE"]
studies["CI high"] = studies["estimate"] + 1.96 * studies["SE"]
studies["p"] = 2 * stats.norm.sf(np.abs(studies["estimate"] / studies["SE"]))
course.show_table(studies)

study_intervals = [Interval(row["estimate"], row["CI low"], row["CI high"])
                   for _, row in studies.iterrows()]
fig, ax = plt.subplots(figsize=(7.5, 2.4))
interval_plot(ax, study_intervals, labels=studies["study"], reference=0,
              colors=[plots.PALETTE["blue"], plots.PALETTE["red"]],
              title="Both cross zero; only the width tells them apart")
ax.set_xlabel("effect")
course.show(fig, "width")

# %% [markdown]
# **What you see.** The precise study rules out anything bigger than about
# 0.4: an informative result ("the effect, if any, is small"). The noisy study
# is compatible with 0, with 2 and with 5: absence of evidence, not evidence
# of absence (Altman and Bland 1995). Writing both as "no significant
# difference" throws away what tells them apart.

# %% [markdown]
# ## 4. What a p-value is
#
# An interval asks "which values fit the data?". A p-value asks one narrower
# question: does the data fit *no effect*? Assume nothing is going on (the
# [null hypothesis](../../../docs/terms/null-and-alternative-hypothesis.md),
# $H_0$) and ask how surprising your data would be (eqs. (0.37)-(0.38)):
#
# $$T = \frac{\text{estimate} - \text{value under } H_0}{\mathrm{SE}(\text{estimate})}, \qquad p = P\big(|T| \ge |t_{\text{obs}}| \ \big|\ H_0 \text{ true}\big)$$
#
# where $T$ is the [test statistic](../../../docs/terms/test-statistic.md) and
# $t_{\text{obs}}$ its value in your data.
#
# A **permutation test** computes this probability directly, with no formula.
# If the group labels mean nothing ($H_0$), then shuffling them gives
# differences that chance alone produces. Repeat the shuffle many times and
# count how often chance does at least as well as the real labels. One detail:
# the real labelling is itself one of the possible shuffles, so we add 1 to
# both the count and the number of shuffles. That keeps the p-value from ever
# being exactly 0, which a finite number of shuffles cannot justify (Phipson
# and Smyth 2010). The function returns all three things we need, as a
# dictionary: the observed difference, the p-value, and every shuffled
# difference (for the picture). `rng.permutation(x)` returns the values of `x`
# in a random order.

# %%
# Saved in the course library as biostat/testing.py
def permutation_test(group_a, group_b, rng, n_permutations=20_000):
    """Two-sided permutation test for a difference in means (b minus a).

    Shuffles the group labels n_permutations times. Returns a dictionary with
    the observed difference, the p-value (the share of shuffles at least as
    extreme, counting the observed labelling as one of them) and the array of
    shuffled differences.
    """
    group_a = np.asarray(group_a, dtype=float)
    group_b = np.asarray(group_b, dtype=float)
    observed = np.mean(group_b) - np.mean(group_a)
    pooled = np.concatenate([group_a, group_b])
    n_a = len(group_a)
    shuffled_differences = np.zeros(n_permutations)
    for i in range(n_permutations):
        shuffled = rng.permutation(pooled)
        shuffled_differences[i] = np.mean(shuffled[n_a:]) - np.mean(shuffled[:n_a])
    as_extreme = np.sum(np.abs(shuffled_differences) >= abs(observed))
    p_value = (as_extreme + 1) / (n_permutations + 1)
    return {"observed": observed, "p_value": p_value, "null": shuffled_differences}

# %%
group_a = distributions.Normal(50, 2).sample(14, rng)
group_b = distributions.Normal(52.4, 2).sample(14, rng)
result = permutation_test(group_a, group_b, rng)

print(f"observed difference = {result['observed']:+.3f}")
print(f"p (permutation) = {result['p_value']:.4f};  "
      f"p (t-test) = {stats.ttest_ind(group_b, group_a).pvalue:.4f}")

fig, ax = plt.subplots()
plots.hist_with_lines(ax, result["null"], bins=80, color=plots.PALETTE["light"],
                      lines={f"observed {result['observed']:+.2f}": result["observed"],
                             "mirror image": -result["observed"]},
                      title="The p-value is the share of shuffles beyond the lines",
                      xlabel="difference in means", ylabel="shuffles")
course.show(fig, "permutation")

# %% [markdown]
# **What you see.** Shuffled labels rarely produce a difference as large as
# the observed one, so $p$ is small, and the
# [t-test](../../../docs/terms/t-test.md) agrees. Read the definition off the
# picture: $p = P(\text{data this extreme} \mid H_0)$. It is **not**
# $P(H_0 \mid \text{data})$ (F2 Section 7; Example 2 below).

# %% [markdown]
# ## 5. Several kinds of p-value for one comparison
#
# The permutation test is one way to get a p-value. There are many, and they
# differ in what they assume. The function below runs five of them on the
# same two groups and lists their assumptions. The bootstrap p-value resamples
# each group with replacement (F4, Example 3) and asks how often the
# resampled difference falls on the other side of zero.
#
# `stats.ttest_ind(a, b)` is Student's t-test, `equal_var=False` makes it
# Welch's, and `stats.mannwhitneyu(a, b)` is the
# [Mann-Whitney](../../../docs/terms/mann-whitney-test.md) rank test (Topic 7).

# %%
def five_pvalues(group_a, group_b, rng):
    """Five p-values for the same two-group comparison, with their assumptions."""
    bootstrap_differences = np.zeros(20_000)
    for i in range(20_000):
        resample_a = rng.choice(group_a, len(group_a))
        resample_b = rng.choice(group_b, len(group_b))
        bootstrap_differences[i] = np.mean(resample_b) - np.mean(resample_a)
    below = (np.sum(bootstrap_differences <= 0) + 1) / (20_000 + 1)
    above = (np.sum(bootstrap_differences >= 0) + 1) / (20_000 + 1)
    bootstrap_p = min(1.0, 2 * min(below, above))
    return pd.DataFrame({
        "method": ["Student t-test", "Welch t-test", "permutation", "Mann-Whitney (ranks)", "bootstrap"],
        "assumes": ["normal, equal variances", "normal", "labels exchangeable",
                    "nothing about shape", "sample represents population"],
        "p": [stats.ttest_ind(group_a, group_b).pvalue,
              stats.ttest_ind(group_a, group_b, equal_var=False).pvalue,
              permutation_test(group_a, group_b, rng)["p_value"],
              stats.mannwhitneyu(group_a, group_b).pvalue,
              bootstrap_p],
    })

kinds = five_pvalues(distributions.Normal(0, 1).sample(14, rng),
                     distributions.Normal(0.9, 1).sample(14, rng), rng)
course.show_table(kinds, digits=4)

fig, ax = plt.subplots(figsize=(7, 3.2))
ax.barh(kinds["method"], kinds["p"], color=plots.PALETTE["blue"])
ax.axvline(0.05, linestyle="--", color=plots.PALETTE["red"], label="0.05")
ax.set_xscale("log")
ax.invert_yaxis()
ax.set_xlabel("p-value (log scale)")
ax.set_title("Different assumptions, similar answers")
ax.legend(fontsize=8)
course.show(fig, "p_kinds")

# %% [markdown]
# **What you see.** On clean data the five agree closely. They part company
# when their assumptions do (skew, [outliers](../../../docs/terms/outlier.md),
# structure in the data). A permutation must shuffle **within** the design's
# structure (within batches, within pairs), or it builds the wrong null
# (case study C2).

# %% [markdown]
# ## 6. One-sided tests and p-hacking
#
# Having several methods to choose from creates a temptation. A one-sided
# p-value is half the two-sided one when the effect goes the predicted way,
# and it is legitimate only if declared in advance. Trying several analyses
# and reporting the smallest p inflates the false-positive rate (Simmons et
# al. 2011). The loop below makes 5,000 experiments with **no** effect and
# analyses each one four ways (two-sided t, each one-sided t, Mann-Whitney);
# `alternative="less"` asks scipy for a one-sided test.

# %%
honest = 0
hacked = 0
for _ in range(5000):
    x = rng.normal(0, 1, 15)
    y = rng.normal(0, 1, 15)
    pvalues = [stats.ttest_ind(x, y).pvalue,
               stats.ttest_ind(x, y, alternative="less").pvalue,
               stats.ttest_ind(x, y, alternative="greater").pvalue,
               stats.mannwhitneyu(x, y).pvalue]
    honest += pvalues[0] < 0.05
    hacked += min(pvalues) < 0.05

rates = pd.DataFrame({"strategy": ["pre-specified test", "smallest of 4 analyses"],
                      "false positive rate": [honest / 5000, hacked / 5000]})
course.show_table(rates)

fig, ax = plt.subplots(figsize=(6, 3))
ax.bar(rates["strategy"], rates["false positive rate"],
       color=[plots.PALETTE["blue"], plots.PALETTE["red"]])
ax.axhline(0.05, color="black", linestyle="--")
ax.set_ylabel("false positive rate")
ax.set_title("Nothing is going on in any experiment")
course.show(fig, "p_hacking")

# %% [markdown]
# **What you see.** The pre-specified test keeps its 5%; picking the best of
# four roughly doubles it. A p-value describes the procedure that produced it,
# and "try things until one works" does not have a 5% error rate. Decide the
# analysis before seeing the [outcome](../../../docs/terms/outcome.md).

# %% [markdown]
# ## 7. Two kinds of error, and many tests at once
#
# A test can go wrong in two directions, and there is a third problem when
# you run many tests (eqs. (0.39)-(0.40)):
#
# $$\alpha = P(\text{reject } H_0 \mid H_0 \text{ true}), \qquad \beta = P(\text{do not reject } H_0 \mid H_0 \text{ false}), \qquad \mathrm{FWER} = 1 - (1 - \alpha)^{G}$$
#
# where $\alpha$ is the [significance level](../../../docs/terms/significance-level.md)
# (the type I error rate), $\beta$ the type II error rate, $1 - \beta$ the
# power, and FWER the
# [family-wise error rate](../../../docs/terms/family-wise-error-rate.md): the
# chance of at least one false positive among $G$ independent null tests.
#
# F3's library function `simulate.two_group_pvalues` already runs thousands of
# t-tests at once, so each row of the table below is two calls: one with no
# effect (the type I rate) and one with an effect of 1 SD (the power), at
# $n = 15$ per group.

# %%
null_pvalues = simulate.two_group_pvalues(0.0, 15, 3000, rng)
effect_pvalues = simulate.two_group_pvalues(1.0, 15, 3000, rng)

rows = []
for alpha in [0.20, 0.10, 0.05, 0.01, 0.001]:
    rows.append({"alpha": alpha,
                 "type I rate": np.mean(null_pvalues < alpha),
                 "power": np.mean(effect_pvalues < alpha)})
errors = pd.DataFrame(rows)
course.show_table(errors)

fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
axes[0].plot(errors["type I rate"], errors["power"], "o-", color=plots.PALETTE["purple"])
for _, row in errors.iterrows():
    axes[0].annotate(f"alpha = {row['alpha']}", (row["type I rate"], row["power"]),
                     fontsize=8, xytext=(5, -10), textcoords="offset points")
axes[0].set_xlabel("false positive rate")
axes[0].set_ylabel("power")
axes[0].set_title("Stricter alpha: fewer false alarms, less power")

n_tests = np.arange(1, 101)
axes[1].plot(n_tests, 1 - 0.95 ** n_tests, color=plots.PALETTE["red"], linewidth=2)
axes[1].set_xlabel("number of null tests G")
axes[1].set_ylabel("P(at least one p < 0.05)")
axes[1].set_title("FWER = 1 - 0.95^G")
course.show(fig, "errors")

# %% [markdown]
# **What you see.** The type I rate equals $\alpha$ by construction, and
# lowering $\alpha$ also lowers power. With 14 null tests the chance of at
# least one false positive already passes 50%; with 20,000 genes it is
# certain. That is why genomics controls the [false discovery rate](../../../docs/terms/false-discovery-rate.md) instead
# (Benjamini and Hochberg 1995; Topic 8). And 0.05 is a convention, not a law.
#
# F6, the last foundation, moves from one [variable](../../../docs/terms/variable.md) to the relationship
# between two.
#

# %% [markdown]
# ### Example 1: Does the interval still work on ugly data?
#
# The t-interval assumes the sample mean is roughly normal. Here is a
# [skewed](../../../docs/terms/skewness.md)
# ([log-normal](../../../docs/terms/log-normal-distribution.md)) population
# whose true mean we know from the class's `mean()` method (eq. (0.26)).

# %%
skewed = distributions.LogNormal(median=1, sigma_log=1.2)
population_mean = skewed.mean()
draws = skewed.sample(100_000, rng)

fig, ax = plt.subplots(figsize=(7, 3))
plots.hist_with_lines(ax, draws[draws < 12], bins=80, color=plots.PALETTE["purple"],
                      lines={f"true mean {population_mean:.2f}": population_mean},
                      title="A skewed population", xlabel="value")
course.show(fig, "skewed_population")

# %% [markdown]
# **Goal.** For $n$ = 5, 15, 50, 200, build 5,000 95% intervals with
# `t_interval` and record how often they contain `population_mean`.

# %%
rows = []
for n in [5, 15, 50, 200]:
    hits = 0
    for _ in range(5000):
        if t_interval(skewed.sample(n, rng)).contains(population_mean):
            hits += 1
    rows.append({"n": n, "coverage": hits / 5000})
course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** Coverage well below 95% at small $n$ (about 80% at
# $n = 5$), approaching 95% as $n$ grows: the
# [CLT](../../../docs/terms/central-limit-theorem.md) at work.
#
# **Why.** With skewed data and small $n$ the sample mean is itself
# skewed, so the symmetric interval misses too often, mostly on one side.
# Remedies: analyse on the log scale, or use a
# [bootstrap](../../../docs/terms/bootstrap.md) interval (Topic 5).

# %% [markdown]
# ### Example 2: The p-value is not the probability you are wrong
#
# Suppose only 10% of the hypotheses a lab tests are true, and its
# experiments have power 50%. This is the F2 screening test in disguise:
# "has the disease" becomes "the effect is real", and "tests positive"
# becomes "p < 0.05".
#
# **Goal.** Use `probability.screening_test` from the library with
# prevalence 0.1, sensitivity 0.5 (the power) and [specificity](../../../docs/terms/sensitivity-and-specificity.md) 0.95 (one minus
# $\alpha$). Among the significant results (`positive`), what fraction are
# null (not `diseased`)?

# %%
experiments = probability.screening_test(20_000, prevalence=0.1, sensitivity=0.5,
                                         specificity=0.95, rng=rng)
significant = experiments[experiments["positive"]]
print(f"significant results: {len(significant)}")
print(f"fraction of significant results that are null: "
      f"{np.mean(~significant['diseased']):.3f}")

# %% [markdown]
# **What you see.** About 47% of "significant" findings are false,
# matching $\alpha(1-\pi)/[\alpha(1-\pi) + (1-\beta)\pi] = 0.045/0.095$ (Topic
# 6, eq. (6.4)).
#
# **Why.** $p < 0.05$ controls $P(\text{significant} \mid H_0)$, not
# $P(H_0 \mid \text{significant})$. With low prior plausibility and modest
# power, nearly half of significant findings are false: the screening-test
# result of F2 again, with the same function doing the work. Ioannidis (2005)
# and Colquhoun (2014) make this argument in full.

# %% [markdown]
# ### Example 3: Optional stopping
#
# A common practice: test after every 5 new samples per group and stop as
# soon as $p < 0.05$ (or at 100 per group).
#
# **Goal.** Simulate 2,000 such studies with **no** real effect and
# report the fraction that end "significant".
#
# **Hints.** `np.append(x, rng.normal(0, 1, 5))` adds 5 values to a group.
# A `while` loop repeats as long as its condition is True; `break` leaves it
# early.

# %%
stopped_significant = 0
for _ in range(2000):
    x = rng.normal(0, 1, 5)
    y = rng.normal(0, 1, 5)
    while len(x) <= 100:
        if stats.ttest_ind(x, y).pvalue < 0.05:
            stopped_significant += 1
            break
        x = np.append(x, rng.normal(0, 1, 5))
        y = np.append(y, rng.normal(0, 1, 5))
print(f"false positive rate with optional stopping: {stopped_significant / 2000:.3f}")

# %% [markdown]
# **What you see.** Far more than 5% (around 20 to 25%).
#
# **Why.** Each look is another chance to cross 0.05 by luck; 20 looks push
# the error rate to 20% or more (Armitage et al. 1969 worked out the numbers),
# and unlimited looks guarantee significance eventually. Fix the sample size
# in advance, or use a design built for interim looks.

# %% [markdown]
# ## What to take away
#
# 1. A 95% CI is a **procedure** that captures the truth 95% of the time.
# 2. Read the **width**: "not significant" can mean "small" or "unknown".
# 3. A p-value is $P(\text{data this extreme} \mid H_0)$, never
#    $P(H_0 \mid \text{data})$.
# 4. Many kinds of p-value exist; each has assumptions.
# 5. Flexibility (p-hacking, optional stopping) destroys the error rate.
# 6. $\alpha$ trades against power; many tests need multiplicity control.
# 7. In Python: a dataclass is a quick class for data that belong together;
#    library functions from earlier notebooks (`two_group_pvalues`,
#    `screening_test`) answer new questions with one call.
#
# ## Sources
#
# - Altman DG, Bland JM (1995). Absence of evidence is not evidence of absence. *BMJ* 311:485. [doi](https://doi.org/10.1136/bmj.311.7003.485)
# - Armitage P, McPherson CK, Rowe BC (1969). Repeated significance tests on accumulating data. *Journal of the Royal Statistical Society A* 132(2):235-244. [doi](https://doi.org/10.2307/2343787)
# - Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57(1):289-300. [doi](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
# - Colquhoun D (2014). An investigation of the false discovery rate and the misinterpretation of p-values. *Royal Society Open Science* 1(3):140216. [doi](https://doi.org/10.1098/rsos.140216)
# - Greenland S, et al. (2016). Statistical tests, P values, confidence intervals, and power: a guide to misinterpretations. *European Journal of Epidemiology* 31:337-350. [doi](https://doi.org/10.1007/s10654-016-0149-3)
# - Ioannidis JPA (2005). Why most published research findings are false. *PLoS Medicine* 2(8):e124. [doi](https://doi.org/10.1371/journal.pmed.0020124)
# - Phipson B, Smyth GK (2010). Permutation P-values should never be zero: calculating exact P-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular Biology* 9:39. [doi](https://doi.org/10.2202/1544-6115.1585)
# - Simmons JP, Nelson LD, Simonsohn U (2011). False-positive psychology: undisclosed flexibility in data collection and analysis allows presenting anything as significant. *Psychological Science* 22(11):1359-1366. [doi](https://doi.org/10.1177/0956797611417632)
#
# **Next:** [F6 Connecting variables](F6_connecting_variables.ipynb).
