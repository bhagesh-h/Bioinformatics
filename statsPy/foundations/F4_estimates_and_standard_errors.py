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
# # Foundations 4: Estimates, standard errors, and the central limit theorem
#
# **Curriculum link:** `stats.md` -> Part 0, §0.6, equations (0.27)-(0.33)
# ([0.6 Estimates, standard errors](../../../stats.md#06-estimates-standard-errors-and-why-averaging-works))
# **Assumes:** `F1`-`F3`.
#
# **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.ipynb).

# %% [markdown]
# ## Where we are
#
# F1 showed that a sample [mean](../../../glossary.md#mean) changes from experiment to experiment. F2 gave
# the rule behind it, $\sigma/\sqrt{n}$. F3 named the shapes data come in.
# Now we can ask the question every result in a paper should answer: **how
# much should you trust this number?** If you ran the whole experiment again,
# how different would the answer be? That spread is the
# **[standard error](../../../glossary.md#standard-error)**. The surprise of
# this notebook is that you can estimate it from the one
# [sample](../../../glossary.md#sample) you have.
#
# On the code side, the last three notebooks quietly built a small library of
# our own functions and classes. This notebook opens it up: what a **module**
# and a **package** are, how `import` finds them, and how to add to them.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [estimator](../../../glossary.md#estimator) vs [estimate](../../../glossary.md#estimate) | modules, packages and the three forms of `import` |
# | the [sampling distribution](../../../glossary.md#sampling-distribution) and the SE | how Python finds files (`sys.path`); reading a docstring with `help` |
# | SD vs SE vs 95% CI, and what an error bar shows | adding a child class to the library's `Distribution` |
# | the [central limit theorem](../../../glossary.md#central-limit-theorem) | many experiments at once with a matrix |
# | [bootstrap](../../../glossary.md#bootstrap) SEs for [statistics](../../../glossary.md#statistic) with no formula | passing a function as an argument |

# %% [markdown]
# ## 0. Setup
#
# The usual lines. This time the imports load four parts of the course
# library at once; Section 1 explains what that line does.

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "stats.md").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                  # numpy: arrays, maths, random numbers
import pandas as pd                 # pandas: tables
import matplotlib.pyplot as plt     # matplotlib: figures
from scipy import stats             # scipy.stats: distributions and tests
import course                       # course helpers: course.show(), course.check()
from course import ___, exercise    # the blank and the problem wrapper
from biostat import distributions, plots, simulate   # course library (Section 1)

course.setup("F4_estimates_and_standard_errors")
rng = np.random.default_rng(3)

# %% [markdown]
# ## 1. The course library: modules and packages
#
# Before the statistics, a look at the tools we have been building.
#
# A **module** is a Python file full of definitions. `biostat/plots.py` is a
# module: it holds `PALETTE`, `hist_with_lines`, `pvalue_histogram` and
# `qq_normal`. A **package** is a folder of modules with a file called
# `__init__.py` in it, which tells Python "this folder is a package".
# `statsPy/biostat/` is our package. numpy, pandas and scipy are packages too,
# just much bigger ones written by other people.
#
# There are three common ways to import, and this course uses all three:
#
# | Form | Example | Then you write |
# |---|---|---|
# | `import package as nickname` | `import numpy as np` | `np.mean(x)` |
# | `from package import module` | `from scipy import stats` | `stats.norm.cdf(1.96)` |
# | `from package import module` | `from biostat import plots` | `plots.hist_with_lines(...)` |
#
# In every form the name in front of the dot tells you where a tool lives.
# That is the point: when two packages have a function with the same name
# (numpy and the statistics module of Python both have a `mean`), the prefix
# says which one you are using.
#
# **How does Python find a package?** It looks through a list of folders
# called `sys.path`. Installed packages such as numpy live in a folder that is
# already on that list. Our package is not installed; it sits in the course
# folder. That is what the first lines of every notebook do: walk up from the
# current folder until they find the course folder (the one with `stats.md`),
# then put `statsPy/` at the front of `sys.path` with `sys.path.insert(0,
# ...)`. After that, `import course` finds `statsPy/course.py` and
# `from biostat import plots` finds `statsPy/biostat/plots.py`.
#
# Let us look inside.

# %%
library_folder = course_root / "statsPy" / "biostat"
for path in sorted(library_folder.glob("*.py")):
    print(path.name)

print()
print("where Python looks first:", sys.path[0])
print()
help(plots.hist_with_lines)

# %% [markdown]
# **What you see.** One file per topic, and `help()` prints the docstring we
# wrote in F2. That is why every function in the course has one.
#
# **Where the library files come from.** Each function is written and
# explained in the notebook where it first matters. A cell whose first line
# says `# Saved in the course library as biostat/<file>.py` holds only
# definitions, and the course tool `tools/build_library.py` copies every such
# cell into that file. You never edit the library by hand: change the notebook
# and rebuild. The top of each library file names the notebook and section
# each function came from.
#
# **Adding to the library.** A class from the library can be extended like
# any other class. The central limit theorem in Section 6 needs two shapes
# that F3 did not cover: the flat [uniform](../../../glossary.md#uniform-distribution)
# and the skewed exponential (waiting times, such as time to the next cell
# division). They become two new children of the library's
# `distributions.Distribution`. The exponential with rate $\lambda$ has mean
# $1/\lambda$, [variance](../../../glossary.md#variance) $1/\lambda^2$ and density $\lambda e^{-\lambda y}$;
# the uniform on $[a, b]$ has mean $(a + b)/2$ and variance $(b - a)^2/12$.

# %% [markdown]
# Inside the library file, `Distribution` is defined a few lines above the new
# classes. In this notebook it lives in the module we imported, as
# `distributions.Distribution`. One line gives it its short name here, so the
# class definitions below read exactly as they will in the library file.

# %%
Distribution = distributions.Distribution     # the parent class, from the library

# %%
# Saved in the course library as biostat/distributions.py
class Uniform(Distribution):
    """Every value between low and high equally likely (eq. (0.23))."""

    def __init__(self, low, high):
        self.low = low
        self.high = high

    def __repr__(self):
        return f"Uniform(low={self.low}, high={self.high})"

    def sample(self, n, rng):
        return rng.uniform(self.low, self.high, n)

    def formula(self, values):
        values = np.asarray(values, dtype=float)
        inside = (values >= self.low) & (values <= self.high)
        return np.where(inside, 1 / (self.high - self.low), 0.0)

    def mean(self):
        return (self.low + self.high) / 2

    def variance(self):
        return (self.high - self.low) ** 2 / 12


class Exponential(Distribution):
    """Waiting times between independent events at `rate` per unit time."""

    def __init__(self, rate):
        self.rate = rate

    def __repr__(self):
        return f"Exponential(rate={self.rate})"

    def sample(self, n, rng):
        return rng.exponential(1 / self.rate, n)

    def formula(self, values):
        values = np.asarray(values, dtype=float)
        return np.where(values >= 0, self.rate * np.exp(-self.rate * values), 0.0)

    def mean(self):
        return 1 / self.rate

    def variance(self):
        return 1 / self.rate ** 2

# %%
waiting = Exponential(rate=0.5)
print(waiting, "mean", waiting.mean(), "SD", waiting.sd())
course.show_table(waiting.compare_with_simulation(rng))

# %% [markdown]
# **What you see.** The new class works at once with the methods it
# inherited: `sd()` and `compare_with_simulation()` were written in F3 for
# every [distribution](../../../glossary.md#distribution), and they work for one invented today.

# %% [markdown]
# ## 2. Estimator vs estimate
#
# Now the statistics. In every notebook so far we computed a sample mean and
# compared it with the truth. Two words keep that comparison precise. An
# **estimator** is a recipe ("take the average of the sample"). An
# **estimate** is the number the recipe produced this time. Properties such
# as "unbiased" or "has standard error $\sigma/\sqrt n$" belong to the
# **recipe**: they describe how it behaves across all the experiments you
# might have run.
#
# Our running example: a measurement with true mean $\mu = 20$ and SD
# $\sigma = 4$, and an experiment that measures 12 mice. With the library,
# the [population](../../../glossary.md#population) is one object.

# %%
population = distributions.Normal(20, 4)
N = 12

one_sample = population.sample(N, rng)
print("estimator: take the average of the sample")
print(f"estimate : {np.mean(one_sample):.3f}   (this sample)")
print(f"truth mu : {population.mean():.3f}   (unknown in real life)")

fig, ax = plt.subplots(figsize=(7, 2))
ax.plot(one_sample, np.zeros(N), "o", color=plots.PALETTE["blue"], alpha=0.6)
ax.axvline(np.mean(one_sample), color=plots.PALETTE["red"], linewidth=2,
           label=f"estimate (sample mean) {np.mean(one_sample):.2f}")
ax.axvline(population.mean(), color="black", linestyle="--",
           label=f"truth mu {population.mean():.2f}")
ax.set_yticks([])
ax.set_xlabel("value")
ax.legend(fontsize=8, loc="upper left")
ax.set_title("The estimator is the rule; the estimate is its result")
course.show(fig, "one_estimate")

# %% [markdown]
# **What you see.** The red line (this sample's estimate) sits near, but not
# on, the dashed truth. A different sample would put it somewhere else. Where
# can it land?

# %% [markdown]
# ## 3. The sampling distribution; its spread is the standard error
#
# Repeat the experiment many times and the estimates form a distribution, the
# **sampling distribution**. Its SD is the standard error. For a mean of $n$
# independent values it follows from the variance rules of F2 (eqs.
# (0.27)-(0.28)):
#
# $$\operatorname{Var}(\bar Y) = \frac{1}{n^2}\big(\sigma^2 + \dots + \sigma^2\big) = \frac{\sigma^2}{n}, \qquad \mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#
# where $\bar Y$ is the sample mean as a random quantity, $\sigma$ the SD of
# one observation and $n$ the sample size.
#
# To repeat an experiment 50,000 times quickly, we draw all the values at
# once into a **matrix**: one row per experiment, one column per mouse. The
# library function below does that for any distribution object; `np.mean(...,
# axis=1)` then gives one mean per row. `.reshape(rows, columns)` turns a long
# array into a matrix of that shape.

# %%
# Saved in the course library as biostat/simulate.py
def many_samples(distribution, n, n_experiments, rng):
    """Draw n values from `distribution`, n_experiments times.

    Returns a matrix with one row per experiment and n columns, so
    np.mean(result, axis=1) gives one estimate per experiment.
    """
    draws = distribution.sample(n * n_experiments, rng)
    return np.asarray(draws).reshape(n_experiments, n)

# %%
experiments = many_samples(population, N, 50_000, rng)
estimates = np.mean(experiments, axis=1)
true_se = population.sd() / np.sqrt(N)

course.show_table(pd.DataFrame({
    "quantity": ["centre of the 50,000 estimates", "SD of the estimates",
                 "sigma / sqrt(n)  (0.28)",
                 "fraction within 1 SE of mu", "fraction within 2 SE of mu"],
    "value": [np.mean(estimates), np.std(estimates), true_se,
              np.mean(np.abs(estimates - 20) < true_se),
              np.mean(np.abs(estimates - 20) < 2 * true_se)],
}), digits=4)

fig, ax = plt.subplots()
plots.hist_with_lines(ax, estimates, bins=80,
                      lines={"truth mu": 20, "mu - 1 SE": 20 - true_se, "mu + 1 SE": 20 + true_se},
                      title="The sampling distribution of the mean",
                      xlabel="sample mean of one experiment (n = 12)", ylabel="experiments")
course.show(fig, "sampling_distribution")

# %% [markdown]
# **What you see.** The estimates centre on 20 (no [bias](../../../glossary.md#bias))
# and their SD equals $4/\sqrt{12} = 1.155$. About 68% land within 1 SE and
# 95% within 2 SE of the truth. **The spread of this [histogram](../../../glossary.md#histogram) is the
# standard error.** Everything else in this notebook is about estimating it
# without repeating the experiment.

# %%
# Watch the sampling distribution build up, one experiment at a time.
course.show_animation("sampling_distribution")

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.27", "0.28")

# %% [markdown]
# ## 4. SD, SE and confidence interval: three different error bars
#
# The SE and the SD are easy to confuse, and papers confuse them all the
# time. The **SD** describes how much individual observations vary. The
# **SE** describes how precisely you know the mean. Their estimates from one
# sample are (eqs. (0.12)-(0.13) and (0.29)):
#
# $$s = \sqrt{\frac{1}{n - 1}\sum_{i=1}^{n}(y_i - \bar y)^2}, \qquad \widehat{\mathrm{SE}}(\bar y) = \frac{s}{\sqrt n}$$
#
# where $y_i$ are the $n$ observations and $\bar y$ their mean (Problem 1
# explains the $n - 1$). A 95% [confidence interval](../../../glossary.md#confidence-interval) (F5) reaches about
# $t_{0.975,\,n-1} \times \widehat{\mathrm{SE}}$ either side of the mean, where
# $t_{0.975,\,n-1}$ is the t cut-off of F3 (2.26 for $n = 10$).
#
# Two functions for the library. `describe_sample` computes all three numbers
# for one group. `mean_with_error_bars` draws groups as raw points plus a mean
# and an error bar, whichever kind you ask for. Showing the raw points next
# to the bar is the modern advice (Weissgerber et al. 2015): a bar alone hides
# how much data there is and what shape it has.

# %%
# Saved in the course library as biostat/estimation.py
def describe_sample(values, level=0.95):
    """n, mean, SD, SE and the half-width of a t confidence interval."""
    values = np.asarray(values, dtype=float)
    n = len(values)
    sd = np.std(values, ddof=1)
    se = sd / np.sqrt(n)
    t_cutoff = stats.t.ppf(1 - (1 - level) / 2, n - 1)
    return {"n": n, "mean": np.mean(values), "sd": sd, "se": se, "ci_half_width": t_cutoff * se}

# %%
# Saved in the course library as biostat/plots.py
def mean_with_error_bars(ax, groups, error="se", colors=None, title=None):
    """Raw points for each group, plus its mean and an error bar.

    groups  a dictionary {group name: array of values}
    error   "sd", "se" or "ci" (95% t interval): what the bar shows
    """
    colors = colors or ["#2166ac", "#b2182b", "#1b7837", "#e08214", "#762a83"]
    key = {"sd": "sd", "se": "se", "ci": "ci_half_width"}[error]
    rng = np.random.default_rng(0)                       # fixed jitter, same picture each time
    for i, (name, values) in enumerate(groups.items()):
        summary = estimation.describe_sample(values)
        colour = colors[i % len(colors)]
        jitter = rng.uniform(-0.12, 0.12, len(values))
        ax.plot(i + jitter, values, "o", color=colour, alpha=0.35)
        ax.errorbar(i + 0.3, summary["mean"], yerr=summary[key], fmt="s", color=colour,
                    capsize=6, markersize=7, linewidth=2)
        ax.text(i + 0.38, summary["mean"], f"+/- {summary[key]:.1f}", va="center", fontsize=8)
    ax.set_xticks(range(len(groups)), list(groups))
    ax.set_xlim(-0.5, len(groups) - 0.2)
    ax.set_title(title or {"sd": "mean +/- SD", "se": "mean +/- SE", "ci": "mean +/- 95% CI"}[error])
    return ax

# %% [markdown]
# `mean_with_error_bars` belongs in `plots`, but it calls `describe_sample`,
# which lives in `estimation`. A library file can use another one, just like a
# notebook can: the library tool adds `from biostat import estimation` to the
# top of `plots.py`, and here we import it before the first call.
#
# One small experiment, 10 control and 10 treated mice, drawn three ways:

# %%
from biostat import estimation

groups = {"control": distributions.Normal(22, 5).sample(10, rng),
          "treated": distributions.Normal(25, 3).sample(10, rng)}
course.show_table(pd.DataFrame({name: estimation.describe_sample(values)
                                for name, values in groups.items()}).T)

fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True)
for ax, kind in zip(axes, ["sd", "se", "ci"]):
    mean_with_error_bars(ax, groups, error=kind)
axes[0].set_ylabel("measurement")
fig.suptitle("The same data, three different error bars", y=1.03)
course.show(fig, "error_bars")

# %% [markdown]
# **What you see.** The same two groups look different depending on the bar.
# SD bars show how much individual mice vary; they are long because mice
# differ a lot. SE bars are $\sqrt{10} \approx 3.2$ times shorter, because
# they describe the precision of the *mean*, which is why they make
# differences look more convincing. The 95% CI bars are about 2.26 SE on each
# side and answer "how precisely do we know each mean?". A caption must say
# which bar is shown, or the figure cannot be read.
#
# The SD and the SE also behave differently as the sample grows. The loop
# below runs 4,000 experiments at each $n$ and records the average SD of the
# data and the spread of the means.

# %%
rows = []
for n in [5, 20, 100, 500]:
    matrix = many_samples(population, n, 4000, rng)
    rows.append({"n": n,
                 "average SD of the data (s)": np.mean(np.std(matrix, axis=1, ddof=1)),
                 "SE of the mean": np.std(np.mean(matrix, axis=1)),
                 "sigma / sqrt(n)": population.sd() / np.sqrt(n)})
sd_versus_se = pd.DataFrame(rows)
course.show_table(sd_versus_se)

fig, ax = plt.subplots(figsize=(6.5, 3.5))
ax.plot(sd_versus_se["n"], sd_versus_se["average SD of the data (s)"], "o-",
        color=plots.PALETTE["orange"], label="SD of the data")
ax.plot(sd_versus_se["n"], sd_versus_se["SE of the mean"], "o-",
        color=plots.PALETTE["blue"], label="SE of the mean")
ax.set_xscale("log")
ax.set_xlabel("n")
ax.set_ylabel("value")
ax.set_title("SD stays at sigma = 4; SE shrinks as 1/sqrt(n)")
ax.legend()
course.show(fig, "sd_vs_se")

# %% [markdown]
# **What you see.** The SD does not move: it estimates $\sigma = 4$, a fact
# about mice that no amount of data changes. The SE shrinks with $\sqrt n$
# because it describes your knowledge of the mean. Use the SD to **describe**
# data and the SE (or a CI) to say how **precisely** you know something.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.12", "0.13", "0.29")

# %% [markdown]
# ## 5. Estimating the SE from one sample
#
# Section 3 found the SE by running 50,000 experiments, which no lab can do.
# The formula $s/\sqrt{n}$ needs only one. Does it work? Six separate
# experiments, each with its own estimate:

# %%
rows = []
for experiment in range(1, 7):
    summary = estimation.describe_sample(population.sample(N, rng))
    rows.append({"experiment": experiment, "mean": summary["mean"], "s": summary["sd"],
                 "estimated SE s/sqrt(n)": summary["se"], "true SE": true_se})
se_table = pd.DataFrame(rows)
course.show_table(se_table)

fig, ax = plt.subplots(figsize=(6, 3.2))
ax.plot(se_table["experiment"], se_table["estimated SE s/sqrt(n)"], "o",
        color=plots.PALETTE["blue"], markersize=9, label="s / sqrt(n) from one experiment")
ax.axhline(true_se, color=plots.PALETTE["red"], linestyle="--", label="true SE")
ax.set_xlabel("experiment")
ax.set_ylabel("SE")
ax.set_ylim(0, true_se * 1.8)
ax.set_title("One sample is enough to estimate the SE")
ax.legend(fontsize=8)
course.show(fig, "se_estimates")

# %% [markdown]
# **What you see.** Each experiment's estimated SE lands close to 1.155
# without repeating anything. The variation *within* one sample tells you how
# much the estimate would vary *between* samples. This works because the
# variances of independent values add (F2). If the values are not
# independent, $s/\sqrt n$ estimates the wrong thing (Problem 2).

# %% [markdown]
# ## 6. The central limit theorem
#
# Every sampling distribution so far has been a bell, even in F2 where the
# data were skewed. That is not luck. Whatever the shape of the data, the mean
# of $n$ independent values becomes normal as $n$ grows (eqs. (0.30)-(0.31)):
#
# $$\bar{Y}_n \longrightarrow \mu, \qquad \frac{\bar{Y} - \mu}{\sigma / \sqrt{n}} \ \xrightarrow{\ d\ }\ \mathcal{N}(0, 1)$$
#
# where the first is the [law of large numbers](../../../glossary.md#law-of-large-numbers)
# (the mean settles on $\mu$) and the second the central limit theorem (CLT;
# $\xrightarrow{d}$ means "its distribution approaches"). The
# **[skewness](../../../glossary.md#skewness)**
# $g = \frac{1}{n}\sum (y_i - \bar y)^3 / \hat\sigma^3$ measures asymmetry (0
# for a symmetric shape), where $\hat\sigma$ divides by $n$.
#
# We test the theorem on four very different sources, all distribution
# objects: flat, skewed, coin flips (a [binomial](../../../glossary.md#binomial-distribution) with one trial), and very
# skewed. For each, `skewness_of_averages` averages $k$ values 30,000 times
# and returns the skewness of those averages.

# %%
# Saved in the course library as biostat/estimation.py
def skewness(values):
    """Average cubed distance from the mean over the SD cubed (0 = symmetric)."""
    values = np.asarray(values, dtype=float)
    distance = values - np.mean(values)
    return np.mean(distance ** 3) / np.mean(distance ** 2) ** 1.5

# %%
def skewness_of_averages(distribution, k, rng, n_experiments=30_000):
    """Skewness of the means of k draws, over n_experiments experiments."""
    averages = np.mean(many_samples(distribution, k, n_experiments, rng), axis=1)
    return skewness(averages)


sources = {"uniform (flat)": Uniform(0, 1),
           "exponential (skewed)": Exponential(1),
           "coin flips (0/1)": distributions.Binomial(1, 0.5),
           "log-normal (very skewed)": distributions.LogNormal(1, 1.5)}
ks = [1, 2, 5, 30, 200]
clt_table = pd.DataFrame({name: [skewness_of_averages(model, k, rng) for k in ks]
                          for name, model in sources.items()},
                         index=[f"n = {k}" for k in ks])
course.show_table(clt_table, digits=2)

# %% [markdown]
# Now the picture for the exponential source: averages of 1, 2 and 30
# values, each rescaled to mean 0 and SD 1 so they share an axis, against the
# [standard normal](../../../glossary.md#standard-normal-and-z-score) curve from the library class.

# %%
z_grid = np.linspace(-4, 4, 200)
fig, ax = plt.subplots()
for k, colour in [(1, "red"), (2, "orange"), (30, "blue")]:
    averages = np.mean(many_samples(Exponential(1), k, 40_000, rng), axis=1)
    standardised = (averages - np.mean(averages)) / np.std(averages)
    ax.hist(standardised, bins=80, range=(-4, 4), density=True, alpha=0.45,
            color=plots.PALETTE[colour], label=f"average of {k}")
ax.plot(z_grid, distributions.Normal(0, 1).formula(z_grid), "k--", linewidth=1.5,
        label="normal curve")
ax.set_xlabel("standardised average")
ax.set_ylabel("density")
ax.set_title("Averages of a skewed (exponential) variable become normal")
ax.legend()
course.show(fig, "clt")

# %% [markdown]
# **What you see.** Every column heads towards 0 as $n$ grows (the very
# skewed column jumps about, because one enormous draw can dominate a whole
# average): flat, skewed and 0/1 data all give bell-shaped averages. That is why methods built
# on the normal work far more often than the data look normal. They need the
# *estimate* to be normal, not the data. But the
# [log-normal](../../../glossary.md#log-normal-distribution) column is still
# skewed at $n = 30$: "$n = 30$ is enough" is folklore.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.30", "0.31")

# %% [markdown]
# ## 7. Precision is expensive
#
# The CLT tells us the shape of the sampling distribution; $\sigma/\sqrt{n}$
# tells us its width. The square root has a price. Halving the SE needs four
# times the data.

# %%
sizes = np.array([10, 40, 160, 640])
course.show_table(pd.DataFrame({"n": sizes, "SE = 4/sqrt(n)": 4 / np.sqrt(sizes)}))

n_grid = np.linspace(5, 700, 200)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(n_grid, 4 / np.sqrt(n_grid), color=plots.PALETTE["blue"])
for n in sizes:
    ax.plot(n, 4 / np.sqrt(n), "o", color=plots.PALETTE["red"])
    ax.annotate(f"n = {n}", (n, 4 / np.sqrt(n)), (n + 15, 4 / np.sqrt(n) + 0.05), fontsize=8)
ax.set_xlabel("sample size n")
ax.set_ylabel("SE of the mean")
ax.set_title("Each halving of the SE costs 4 times the samples")
course.show(fig, "se_cost")

# %% [markdown]
# **What you see.** The curve falls steeply at first and then flattens: going
# from 10 to 40 samples halves the SE, but so does going from 160 to 640.
# **Better design beats more data**: pairing, blocking or a better assay
# shrink $\sigma$ itself instead of fighting the square root (Topic 9).
#
# F5 turns the SE into the two tools every paper uses: the confidence
# interval and the [p-value](../../../glossary.md#p-value).
#
# # Problems

# %% [markdown]
# ## Problem 1: Why divide by $n - 1$?
#
# The sample variance divides by $n - 1$, not $n$. The reason: the distances
# are measured from $\bar y$, which is computed from the same data and so sits
# closer to the data than the true $\mu$ does.
#
# **Your task.** For each $n$, simulate 100,000 samples from
# $\mathcal{N}(20, 4^2)$ (true variance 16) and average the variance computed
# both ways.
#
# **Hints.** `np.var(matrix, axis=1, ddof=0)` divides by $n$; `ddof=1`
# divides by $n - 1$.
#
# **What you should see.** Dividing by $n$ is too small by the factor
# $(n-1)/n$ (8 instead of 16 at $n = 2$); dividing by $n - 1$ is right at every
# $n$.

# %%
with exercise():
    rows = []
    for n in [2, 3, 5, 10, 50]:
        matrix = many_samples(population, n, 100_000, rng)
        rows.append({"n": n,
                     "divide by n": np.mean(np.var(matrix, axis=1, ddof=___)),
                     "divide by n - 1": np.mean(np.var(matrix, axis=1, ddof=___)),
                     "truth": 16.0})
    course.show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for n in [2, 3, 5, 10, 50]:
#     matrix = many_samples(population, n, 100_000, rng)
#     rows.append({"n": n,
#                  "divide by n": np.mean(np.var(matrix, axis=1, ddof=0)),
#                  "divide by n - 1": np.mean(np.var(matrix, axis=1, ddof=1)),
#                  "truth": 16.0})
# course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** Measuring distances from $\bar y$ uses up one piece of
# information (one [degree of freedom](../../../glossary.md#degrees-of-freedom)),
# so the sum of squares is on average $(n - 1)\sigma^2$, not $n\sigma^2$. The
# bias matters most in exactly the small samples biology uses.

# %% [markdown]
# ## Problem 2: Does $s/\sqrt{n}$ survive correlated observations?
#
# Section 5 relied on independence. The library's `simulate.clustered_sample`
# (F2) makes data without it.
#
# **Your task.** 50 measurements come as 5 [units](../../../glossary.md#unit) x 10 sub-samples. Vary the
# [intraclass correlation](../../../glossary.md#intraclass-correlation)
# $\rho$ and compare the true SE of the mean with $s/\sqrt{50}$ and with eq.
# (0.33), $\sqrt{\sigma^2 [1 + (m-1)\rho] / (nm)}$.
#
# **Hints.** With total variance 1, the between-unit SD is $\sqrt\rho$ and
# the within-unit SD is $\sqrt{1 - \rho}$.
#
# **What you should see.** At $\rho = 0$ all three agree; at $\rho = 0.6$ the
# naive value is about 2.5 times too small.

# %%
with exercise():
    rows = []
    for rho in [0.0, 0.1, 0.3, 0.6]:
        means = np.zeros(4000)
        naive = np.zeros(4000)
        for r in range(4000):
            values, _ = simulate.clustered_sample(5, 10, np.sqrt(rho), np.sqrt(___), rng)
            means[r] = np.mean(values)
            naive[r] = np.std(values, ddof=1) / np.sqrt(50)
        rows.append({"rho": rho, "true SE": np.std(means), "s/sqrt(50)": np.mean(naive),
                     "eq. (0.33)": np.sqrt((1 + (10 - 1) * ___) / 50)})
    course.show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for rho in [0.0, 0.1, 0.3, 0.6]:
#     means = np.zeros(4000)
#     naive = np.zeros(4000)
#     for r in range(4000):
#         values, _ = simulate.clustered_sample(5, 10, np.sqrt(rho), np.sqrt(1 - rho), rng)
#         means[r] = np.mean(values)
#         naive[r] = np.std(values, ddof=1) / np.sqrt(50)
#     rows.append({"rho": rho, "true SE": np.std(means), "s/sqrt(50)": np.mean(naive),
#                  "eq. (0.33)": np.sqrt((1 + (10 - 1) * rho) / 50)})
# course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** $s/\sqrt{n}$ assumes 50 independent values; with 5 units
# the data carry far less information. Eq. (0.33) gets it right because it
# includes the [design effect](../../../glossary.md#design-effect)
# $1 + (m - 1)\rho$.

# %% [markdown]
# ## Problem 3: A standard error with no formula: the bootstrap
#
# $s/\sqrt n$ is the SE of a *mean*. The [median](../../../glossary.md#median)
# has no simple formula. The **bootstrap** estimates any SE by resampling
# your own data *with replacement* many times and taking the SD of the
# statistic across the resamples.
#
# The function below takes the statistic as an argument. In Python a
# function is a value like any other, so you can pass `np.mean` or
# `np.median` in (without brackets: you pass the function, not its result).
# It goes into the library because Topic 5 and many later modules use it.

# %%
# Saved in the course library as biostat/estimation.py
def bootstrap_se(values, statistic, rng, n_resamples=4000):
    """Bootstrap standard error of `statistic` (a function such as np.median).

    Draws n_resamples resamples of `values` with replacement, applies the
    statistic to each, and returns the SD of the results. Resample the
    independent units (mice, donors), never sub-samples such as cells.
    """
    values = np.asarray(values)
    results = np.zeros(n_resamples)
    for b in range(n_resamples):
        resample = rng.choice(values, len(values), replace=True)
        results[b] = statistic(resample)
    return np.std(results)

# %% [markdown]
# Here is the one skewed sample we have.

# %%
skewed_population = distributions.LogNormal(median=np.exp(3), sigma_log=0.8)
data = skewed_population.sample(60, rng)

fig, ax = plt.subplots(figsize=(7, 3))
plots.hist_with_lines(ax, data, bins=20, color=plots.PALETTE["purple"],
                      lines={f"median {np.median(data):.1f}": np.median(data)},
                      title="One sample of 60 skewed values", xlabel="value")
course.show(fig, "bootstrap_data")

# %% [markdown]
# **Your task.** Apply `bootstrap_se` to the mean and the median, and compare
# with the true SEs (from repeating the whole experiment, which only a
# simulation can do).
#
# **Hint.** Pass the function itself: `bootstrap_se(data, np.median, rng)`.
#
# **What you should see.** For the mean, the bootstrap SE is close to
# $s/\sqrt{60}$ and to the truth; for the median, the bootstrap is close to the
# truth although no formula exists.

# %%
with exercise():
    repeats = many_samples(skewed_population, 60, 4000, rng)
    truth_mean = np.std(np.mean(repeats, axis=1))
    truth_median = np.std(np.median(repeats, axis=1))
    course.show_table(pd.DataFrame({
        "statistic": ["mean", "median"],
        "formula SE": [np.std(data, ddof=1) / np.sqrt(60), np.nan],
        "bootstrap SE": [bootstrap_se(data, np.mean, rng), bootstrap_se(data, ___, rng)],
        "true SE": [truth_mean, ___],
    }))
## SOLUTION (uncomment to check)
# repeats = many_samples(skewed_population, 60, 4000, rng)
# truth_mean = np.std(np.mean(repeats, axis=1))
# truth_median = np.std(np.median(repeats, axis=1))
# course.show_table(pd.DataFrame({
#     "statistic": ["mean", "median"],
#     "formula SE": [np.std(data, ddof=1) / np.sqrt(60), np.nan],
#     "bootstrap SE": [bootstrap_se(data, np.mean, rng), bootstrap_se(data, np.median, rng)],
#     "true SE": [truth_mean, truth_median],
# }))

# %% [markdown]
# **Explanation.** Resampling the data mimics drawing new samples from the
# population, because the sample is our best picture of the population. It
# works for any statistic, but it inherits every flaw of the sample: resample
# the **independent units** ([donors](../../../glossary.md#donor), not
# cells), or the bootstrap repeats the
# [pseudoreplication](../../../glossary.md#pseudoreplication) error (Topic 5).

# %% [markdown]
# ## What to take away
#
# 1. Properties belong to the **estimator** (the recipe), not the estimate.
# 2. The **standard error** is the spread of an estimate across repeat
#    experiments, and one sample estimates it as $s/\sqrt n$.
# 3. **SD describes data; SE (and CI) describe your knowledge.** Show the raw
#    points, and say which bar you drew.
# 4. The **CLT** makes averages normal, but not instantly.
# 5. Precision costs $n$ squared; better design beats more samples.
# 6. All of it rests on **[independence](../../../glossary.md#independence-of-observations)**.
# 7. In Python: a module is a file of definitions, a package a folder of
#    modules; `import` finds them through `sys.path`, and the prefix before
#    the dot always tells you where a tool lives.
#
# **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.ipynb).
