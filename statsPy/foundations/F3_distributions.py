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
# # Foundations 3: Distributions
#
# **Curriculum link:** `stats.md` -> Part 0, §0.5, equations (0.17)-(0.26)
# ([0.5 Distributions](../../../stats.md#05-distributions))
# **Assumes:** `F1`, `F2`.
#
# **Next:** [F4 Estimates and standard errors](F4_estimates_and_standard_errors.ipynb).

# %% [markdown]
# ## Where we are
#
# In F2 we simulated mouse weights, coin flips and test results, and each time
# we drew a [histogram](../../../glossary.md#histogram) to see which values came up and how often. The
# histograms had recognisable shapes: a bell for weights, a skewed hump for
# expression. Those shapes have formulas. A formula for "which values, and how
# often" is a **[distribution](../../../glossary.md#distribution)**.
#
# Distributions matter because each one belongs to a **mechanism**. Averages
# of many small effects give a bell. Counting rare [events](../../../glossary.md#event) gives a Poisson.
# Counting reads from [samples](../../../glossary.md#sample) that genuinely differ gives a negative binomial.
# Name the mechanism and you usually name the right method.
#
# On the code side, a distribution is several things that belong together:
# its settings (the [mean](../../../glossary.md#mean), the spread), a way to draw random values, its
# formula, its mean and [variance](../../../glossary.md#variance). Python keeps things that belong together in
# a **class**, which is the new piece of Python in this notebook.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | probabilities (pmf) and densities (pdf), eq. (0.17) | what a class is: `class`, `__init__`, `self`, methods |
# | [normal](../../../glossary.md#normal-distribution), [binomial](../../../glossary.md#binomial-distribution), [Poisson](../../../glossary.md#poisson-distribution), [negative binomial](../../../glossary.md#negative-binomial-distribution), [log-normal](../../../glossary.md#log-normal-distribution) | one parent class and several child classes (inheritance) |
# | [uniform](../../../glossary.md#uniform-distribution) [p-values](../../../glossary.md#p-value): the flat-histogram check | scipy.stats: `stats.norm`, `stats.binom`, `stats.t` |
# | the [t distribution](../../../glossary.md#t-distribution) of a [test statistic](../../../glossary.md#test-statistic) | a p-value histogram function for the library |
# | skew, the [log transform](../../../glossary.md#log-transform), and the QQ plot | a QQ plot function for the library |

# %% [markdown]
# ## 0. Setup
#
# The usual lines, plus two new imports. **scipy** is a package of scientific
# tools; `scipy.stats` holds ready-made distributions and tests, and we load
# it under the name `stats`, so its tools read `stats.norm`, `stats.t` and so
# on. The last line loads the plots part of the course library, which F2
# started: `plots.hist_with_lines` is the histogram function from F2 Section 2,
# now loaded instead of written again. F4 explains `from biostat import ...`.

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
from biostat import plots           # course library: plots.hist_with_lines, plots.PALETTE

course.setup("F3_distributions")
rng = np.random.default_rng(2)

# %% [markdown]
# ## 1. What a distribution is
#
# A distribution answers one question: *which values does this
# [variable](../../../glossary.md#variable) take, and how often?* There are
# two kinds, matching the two kinds of number in F1.
#
# - For a **count** (0, 1, 2, ...) the distribution lists a [probability](../../../glossary.md#probability) for
#   each value. This is the **probability mass function** (pmf), $p(y)$.
# - For a **measurement** (any value in a range) the probability of hitting
#   one exact value is zero, so the distribution is a curve, the **probability
#   density function** (pdf), $f(y)$. Probability is the *area* under it.
#
# In formulas (eq. (0.17)):
#
# $$p(y) = P(Y = y) \quad\text{(pmf)}, \qquad P(a \le Y \le b) = \int_a^b f(y)\,dy \quad\text{(pdf)}$$
#
# where $Y$ is the [random variable](../../../glossary.md#random-variable), $y$
# one of its values, $f$ the density, and $\int_a^b f(y)\,dy$ the area under
# $f$ between $a$ and $b$.
#
# Every distribution in this notebook can do the same four things: draw
# random values, evaluate its formula, report its mean and report its
# variance. That shared list is the reason for the class below.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.17")

# %% [markdown]
# ## 2. A class: keeping a formula and its tools together
#
# A **class** is a recipe for making objects. An **object** bundles data
# (here: the [parameters](../../../glossary.md#parameter), such as $\mu$ and $\sigma$) with the functions that
# use that data (draw values, evaluate the formula). Functions that belong to
# a class are called **methods**.
#
# ```python
# class Normal(Distribution):            # Normal is a kind of Distribution
#     def __init__(self, mu, sigma):     # runs when you make an object
#         self.mu = mu                   # store the settings on the object
#         self.sigma = sigma
#     def mean(self):                    # a method: uses the stored settings
#         return self.mu
# ```
#
# - `__init__` (two underscores each side) runs when an object is made:
#   `weights = Normal(24, 2)` calls it with `mu = 24`, `sigma = 2`.
# - `self` is the object itself. `self.mu = mu` stores the value on the
#   object, so every method can read it later as `self.mu`.
# - A method is called with a dot: `weights.mean()`. Python passes the object
#   in as `self` for you.
# - `class Normal(Distribution)` means Normal **inherits** from Distribution:
#   it gets every method the parent class has, and adds or replaces its own.
#
# The parent class, `Distribution`, holds what every distribution shares:
# the SD (square root of the variance), a table comparing the formulas with a
# simulation, and a plot of draws against the formula. The child classes only
# say what is special about them. `__repr__` is a special method Python calls
# when it prints the object.
#
# The first child is the normal distribution. Its formula is eq. (0.18):
#
# $$f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(y - \mu)^2}{2\sigma^2}\right), \qquad E[Y] = \mu, \quad \operatorname{Var}(Y) = \sigma^2$$
#
# where $f(y)$ is the height of the curve at $y$, $\exp(\cdot)$ is
# $e^{(\cdot)}$, and $\pi \approx 3.1416$. We write
# $Y \sim \mathcal{N}(\mu, \sigma^2)$, "Y is normally distributed". The method
# `formula` below is that equation typed out with numpy.

# %%
# Saved in the course library as biostat/distributions.py
class Distribution:
    """What every distribution in the course can do.

    Child classes provide: sample(n, rng), formula(values), mean(), variance(),
    and set `discrete` to True for counts. This parent class adds the rest.
    """
    discrete = False

    def sd(self):
        """The standard deviation: the square root of the variance."""
        return np.sqrt(self.variance())

    def compare_with_simulation(self, rng, n=200_000):
        """A table: the formula's mean and variance next to those of n draws."""
        draws = self.sample(n, rng)
        return pd.DataFrame({"quantity": ["mean", "variance"],
                             "formula": [self.mean(), self.variance()],
                             "simulated": [np.mean(draws), np.var(draws)]})

    def plot(self, ax, rng, n=200_000, values=None, color="#2166ac"):
        """Draw n random values and show them against the formula.

        Counts: bars of the simulated proportions, dots for P(Y = k).
        Measurements: a density histogram, a line for f(y).
        `values` are the points at which to evaluate the formula.
        """
        draws = self.sample(n, rng)
        if values is None:
            values = np.linspace(np.min(draws), np.max(draws), 300)
        if self.discrete:
            proportions = [np.mean(draws == k) for k in values]
            ax.bar(values, proportions, color=color, alpha=0.6, label="simulated")
            ax.plot(values, self.formula(values), "o", color="#b2182b",
                    markersize=4, label="formula")
            ax.set_ylabel("probability")
        else:
            ax.hist(draws, bins=80, density=True, color=color, alpha=0.5, label="simulated")
            ax.plot(values, self.formula(values), color="#b2182b", linewidth=2, label="formula")
            ax.set_ylabel("density")
        ax.set_title(repr(self))
        ax.legend(fontsize=8)
        return ax


class Normal(Distribution):
    """The normal (bell-shaped) distribution with mean mu and SD sigma."""

    def __init__(self, mu, sigma):
        self.mu = mu
        self.sigma = sigma

    def __repr__(self):
        return f"Normal(mu={self.mu}, sigma={self.sigma})"

    def sample(self, n, rng):
        return rng.normal(self.mu, self.sigma, n)

    def formula(self, values):
        """The density f(y), eq. (0.18)."""
        distance = (np.asarray(values) - self.mu) / self.sigma
        return np.exp(-distance ** 2 / 2) / (self.sigma * np.sqrt(2 * np.pi))

    def mean(self):
        return self.mu

    def variance(self):
        return self.sigma ** 2

# %% [markdown]
# Making an object from a class looks like calling a function. Here is IQ,
# the classic normal variable: mean 100, SD 15.

# %%
iq = Normal(100, 15)

print(iq)                                   # uses __repr__
print("mean:", iq.mean(), " variance:", iq.variance(), " SD:", iq.sd())
print("five random values:", np.round(iq.sample(5, rng), 1))
print("height of the curve at 100 and at 130:", np.round(iq.formula([100, 130]), 5))
course.show_table(iq.compare_with_simulation(rng))

# %% [markdown]
# **What you see.** `iq.sd()` works even though `Normal` never defines `sd`:
# it was inherited from `Distribution`. The simulated mean and variance match
# the formulas.
#
# The famous 68-95-99.7 rule says what share of a normal variable lies within
# 1, 2 and 3 SDs of the mean. The exact areas come from the **cumulative
# distribution function** (cdf), $P(Y \le y)$, which scipy provides as
# `stats.norm.cdf`. The area within $k$ SDs is
# $P(Y \le \mu + k\sigma) - P(Y \le \mu - k\sigma)$.

# %%
draws = iq.sample(200_000, rng)
rule = pd.DataFrame({
    "within": ["1 SD", "2 SD", "3 SD"],
    "theory": [stats.norm.cdf(k) - stats.norm.cdf(-k) for k in (1, 2, 3)],
    "simulated": [np.mean(np.abs(draws - 100) < k * 15) for k in (1, 2, 3)],
})
course.show_table(rule, digits=4)

fig, ax = plt.subplots()
iq.plot(ax, rng, values=np.linspace(40, 160, 300))
ax.set_xlabel("y")
course.show(fig, "normal")

# %% [markdown]
# **What you see.** The histogram of draws follows the formula's curve, and
# the 68-95-99.7 rule holds. The normal is everywhere in data analysis, not
# because measurements are bell-shaped (mostly they are not) but because
# **averages** are, whatever the raw data look like. That is the central
# limit theorem, F4's main result.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.18")

# %% [markdown]
# ## 3. Binomial: how many successes out of $n$ tries
#
# The normal describes measurements. The next three distributions describe
# counts, starting with the simplest kind: out of $n$ independent yes/no
# trials, each a "yes" with probability $\pi$, how many say yes? This is the
# F2 coin flip done $n$ times and added up (eq. (0.19)):
#
# $$P(Y = k) = \binom{n}{k}\pi^{k}(1 - \pi)^{n - k}, \qquad E[Y] = n\pi, \quad \operatorname{Var}(Y) = n\pi(1 - \pi)$$
#
# where $k$ is the number of successes, $\pi$ the success probability (here
# not 3.14), and $\binom{n}{k} = \frac{n!}{k!(n-k)!}$ the number of ways to
# choose which $k$ of the trials succeed. Example: responders among 50
# patients.
#
# The class is a second child of `Distribution`. This time we let scipy
# evaluate the formula: `stats.binom.pmf(k, n, p)`.

# %%
# Saved in the course library as biostat/distributions.py
class Binomial(Distribution):
    """Number of successes in n independent trials, each with probability p."""
    discrete = True

    def __init__(self, n, p):
        self.n = n
        self.p = p

    def __repr__(self):
        return f"Binomial(n={self.n}, p={self.p})"

    def sample(self, n_draws, rng):
        return rng.binomial(self.n, self.p, n_draws)

    def formula(self, values):
        """P(Y = k), eq. (0.19)."""
        return stats.binom.pmf(values, self.n, self.p)

    def mean(self):
        return self.n * self.p

    def variance(self):
        return self.n * self.p * (1 - self.p)

# %%
responders = Binomial(50, 0.3)
course.show_table(responders.compare_with_simulation(rng))

fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
responders.plot(axes[0], rng, values=np.arange(0, 31), color=plots.PALETTE["green"])
axes[0].set_xlabel("responders out of 50")

p_grid = np.linspace(0, 1, 101)
axes[1].plot(p_grid, [Binomial(50, p).variance() for p in p_grid],
             color=plots.PALETTE["blue"], linewidth=2)
axes[1].set_xlabel("success probability pi")
axes[1].set_ylabel("variance n pi (1 - pi)")
axes[1].set_title("Proportions near 0 or 1 vary least")
course.show(fig, "binomial")

# %% [markdown]
# **What you see.** Simulation and formula agree. The right panel makes 101
# `Binomial` objects, one per $\pi$, and asks each for its variance. The
# variance peaks at $\pi = 0.5$ and falls to 0 at the extremes: a proportion
# near 0 or 1 varies less than one near a half. That is why proportions get
# their own [model](../../../glossary.md#model) ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio),
# Topic 13) rather than a [t-test](../../../glossary.md#t-test).

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.19")

# %% [markdown]
# ## 4. Poisson: counting events at a constant rate
#
# The binomial needs a fixed number of trials. Many biological counts have no
# such ceiling: reads from a gene, mutations per megabase, cells in a field
# of view. When events happen independently at a constant average rate, the
# count follows a Poisson distribution (eq. (0.20)):
#
# $$P(Y = k) = \frac{e^{-\lambda}\lambda^{k}}{k!}, \qquad E[Y] = \operatorname{Var}(Y) = \lambda$$
#
# where $\lambda$ ("lambda") is the average number of events per window and
# $k! = k(k-1)\cdots 1$.

# %%
# Saved in the course library as biostat/distributions.py
class Poisson(Distribution):
    """Counts of independent events at an average rate lam per window."""
    discrete = True

    def __init__(self, lam):
        self.lam = lam

    def __repr__(self):
        return f"Poisson(lam={self.lam})"

    def sample(self, n, rng):
        return rng.poisson(self.lam, n)

    def formula(self, values):
        """P(Y = k), eq. (0.20)."""
        return stats.poisson.pmf(values, self.lam)

    def mean(self):
        return self.lam

    def variance(self):
        return self.lam

# %% [markdown]
# A loop over three rates builds three `Poisson` objects. For each we compare
# the simulated variance with the mean, and draw the formula.

# %%
rows = []
fig, ax = plt.subplots()
counts = np.arange(0, 70)
for lam, colour in [(2, "blue"), (10, "orange"), (40, "red")]:
    model = Poisson(lam)
    draws = model.sample(200_000, rng)
    rows.append({"distribution": repr(model), "mean": np.mean(draws),
                 "variance": np.var(draws), "variance / mean": np.var(draws) / np.mean(draws)})
    ax.plot(counts, model.formula(counts), "o-", markersize=3,
            color=plots.PALETTE[colour], label=repr(model))
course.show_table(pd.DataFrame(rows))
ax.set_xlabel("count k")
ax.set_ylabel("P(Y = k)")
ax.set_title("Poisson: the spread grows with the mean")
ax.legend()
course.show(fig, "poisson")

# %% [markdown]
# **What you see.** Variance divided by mean is 1 at every $\lambda$. That is
# the Poisson's signature, and its weakness: once you know the mean, the
# spread is fixed. As $\lambda$ grows the shape turns symmetric and bell-like.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.20")

# %% [markdown]
# ## 5. Negative binomial: counts in the real world
#
# The Poisson's fixed spread is exactly what fails with biological counts.
# Mice, patients and cultures genuinely differ, so each sample has its own
# rate, and the counts vary **more** than a Poisson allows. The extra spread
# is [overdispersion](../../../glossary.md#overdispersion). The negative
# binomial (NB) absorbs it with one extra number, the
# [dispersion](../../../glossary.md#dispersion) $\phi$ (eqs. (0.21)-(0.22)):
#
# $$P(Y = k) = \frac{\Gamma(k + r)}{\Gamma(r)\,k!}\left(\frac{r}{r + \mu}\right)^{r}\left(\frac{\mu}{r + \mu}\right)^{k}, \quad r = \frac{1}{\phi}, \qquad \operatorname{Var}(Y) = \mu + \phi\mu^{2}$$
#
# where $\mu$ is the mean, $\phi \ge 0$ the dispersion ($\phi = 0$ gives back
# the Poisson), $r$ the equivalent "size" parameter and $\Gamma$ the gamma
# function ($\Gamma(r) = (r-1)!$ for whole $r$). The variance has two parts:
# $\mu$ is counting noise, $\phi\mu^2$ is real variation between samples.
#
# The `sample` method below builds NB counts the way nature does, in two
# steps. First each sample gets its own rate from a
# [gamma distribution](../../../glossary.md#gamma-distribution) with mean
# $\mu$ and variance $\phi\mu^2$; then a Poisson count is drawn at that rate.
# The class also hides an awkward detail: scipy describes the NB with $r$ and
# $r/(r + \mu)$ instead of $\mu$ and $\phi$, so `formula` converts. That is
# one more thing a class is good for: the rest of the course only ever says
# `NegativeBinomial(mu, phi)`.

# %%
# Saved in the course library as biostat/distributions.py
class NegativeBinomial(Distribution):
    """Overdispersed counts: mean mu, variance mu + phi * mu^2 (eq. (0.22))."""
    discrete = True

    def __init__(self, mu, phi):
        self.mu = mu
        self.phi = phi

    def __repr__(self):
        return f"NegativeBinomial(mu={self.mu}, phi={self.phi})"

    def sample(self, n, rng):
        """Two steps: a gamma-distributed rate per sample, then a Poisson count."""
        if self.phi == 0:
            return rng.poisson(self.mu, n)
        rate = rng.gamma(shape=1 / self.phi, scale=self.mu * self.phi, size=n)
        return rng.poisson(rate)

    def formula(self, values):
        """P(Y = k), eq. (0.21), through scipy's (r, r / (r + mu)) form."""
        if self.phi == 0:
            return stats.poisson.pmf(values, self.mu)
        r = 1 / self.phi
        return stats.nbinom.pmf(values, r, r / (r + self.mu))

    def mean(self):
        return self.mu

    def variance(self):
        return self.mu + self.phi * self.mu ** 2

# %%
rows = []
for phi in [0.0, 0.05, 0.2, 0.5]:
    model = NegativeBinomial(100, phi)
    draws = model.sample(200_000, rng)
    rows.append({"distribution": repr(model), "simulated variance": np.var(draws),
                 "mu + phi mu^2": model.variance()})
course.show_table(pd.DataFrame(rows), digits=1)

read_counts = np.arange(0, 320)
fig, ax = plt.subplots()
ax.plot(read_counts, Poisson(100).formula(read_counts), color=plots.PALETTE["grey"],
        linewidth=2, label="Poisson(lam=100)")
for phi, colour in [(0.05, "orange"), (0.3, "red")]:
    model = NegativeBinomial(100, phi)
    ax.plot(read_counts, model.formula(read_counts), color=plots.PALETTE[colour],
            linewidth=2, label=repr(model))
ax.set_xlabel("read count")
ax.set_ylabel("probability")
ax.set_title("Same mean (100), very different spread")
ax.legend()
course.show(fig, "negative_binomial")

# %% [markdown]
# **What you see.** Every model has mean 100, but with $\phi = 0.2$ the
# variance is $100 + 0.2 \times 100^2 = 2{,}100$, 21 times the Poisson's.
# Analysing such data with a Poisson model understates the variance 21-fold,
# and every p-value inherits the error (Problem 1). This is why RNA-seq tools
# such as DESeq2 and edgeR are built on the NB (Topic 20).

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.21", "0.22")

# %% [markdown]
# ## 6. Uniform: the p-value check
#
# The distributions so far describe things we measure. The next two describe
# numbers we *compute* from data, starting with the p-value. The
# [uniform](../../../glossary.md#uniform-distribution) distribution on an
# interval $[a, b]$ makes every value equally likely (eq. (0.23)):
#
# $$f(y) = \frac{1}{b - a} \quad\text{for } a \le y \le b$$
#
# where $a$ and $b$ are the ends of the interval. Its key use: when there is
# no real effect and the test is valid, **p-values are uniform on [0, 1]**, so
# 5% fall below 0.05, 10% below 0.10, and so on. (F5 explains what a p-value
# is; here we only look at how a pile of them is spread.)
#
# Two functions make this easy to check and will be used throughout the
# course. `two_group_pvalues` runs many small experiments at once: each row of
# a matrix is one experiment with `n_per_group` values per group, and
# `stats.ttest_ind(..., axis=1)` runs one two-sample t-test per row.
# `pvalue_histogram` draws the p-values with the flat line expected when there
# is no effect.

# %%
# Saved in the course library as biostat/simulate.py
def two_group_pvalues(effect, n_per_group, n_tests, rng, sd=1.0):
    """p-values of n_tests two-sample t-tests, each comparing two groups of
    n_per_group Normal values whose means differ by `effect`."""
    group_a = rng.normal(effect, sd, (n_tests, n_per_group))
    group_b = rng.normal(0.0, sd, (n_tests, n_per_group))
    return stats.ttest_ind(group_a, group_b, axis=1).pvalue

# %%
# Saved in the course library as biostat/plots.py
def pvalue_histogram(ax, pvalues, bins=20, color="#2166ac", title=""):
    """Histogram of p-values with the flat line expected if no effect is real.

    Flat: no effects. Flat plus a spike near 0: some real effects. A slope or
    a hump: the test is miscalibrated (see Foundations 3, Problem 3).
    """
    ax.hist(pvalues, bins=bins, range=(0, 1), color=color)
    ax.axhline(len(pvalues) / bins, color="black", linestyle="--", linewidth=1)
    ax.set_xlabel("p-value")
    ax.set_ylabel("tests")
    ax.set_title(title)
    return ax

# %%
null_p = two_group_pvalues(effect=0.0, n_per_group=10, n_tests=20_000, rng=rng)
real_p = two_group_pvalues(effect=0.9, n_per_group=10, n_tests=20_000, rng=rng)

course.show_table(pd.DataFrame({
    "threshold": [0.05, 0.10, 0.50],
    "fraction below (no effect)": [np.mean(null_p < t) for t in (0.05, 0.10, 0.50)],
    "fraction below (real effect)": [np.mean(real_p < t) for t in (0.05, 0.10, 0.50)],
}))

fig, axes = plt.subplots(1, 2, figsize=(11, 3.4), sharey=True)
pvalue_histogram(axes[0], null_p, color=plots.PALETTE["grey"], title="No effect: flat (uniform)")
pvalue_histogram(axes[1], real_p, color=plots.PALETTE["red"], title="Real effect: spike near 0")
course.show(fig, "uniform_pvalues")

# %% [markdown]
# **What you see.** With no effect every bar sits near the dashed line (1,000
# tests per bin), and 5% of p-values are below 0.05, as they should be. With a
# real effect the histogram piles up near 0. Plotting the histogram of all
# your p-values is the cheapest check in genomics: if it is not "flat plus a
# spike", something is wrong (Problem 3, Topic 8).

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.23")

# %% [markdown]
# ## 7. The t distribution: when sigma must be estimated
#
# The t-tests above turned each experiment into a number, the
# [test statistic](../../../glossary.md#test-statistic) $T$, before turning it
# into a p-value. $T$ has its own distribution (eq. (0.24)):
#
# $$T = \frac{\bar{y} - \mu}{s / \sqrt{n}} \ \sim\ t_{n - 1}$$
#
# where $\bar y$ is the sample mean, $s$ the sample SD (F4), $n$ the sample
# size, and $t_{n-1}$ the t distribution with $n - 1$
# [degrees of freedom](../../../glossary.md#degrees-of-freedom). It is the
# normal's heavier-tailed cousin: using the estimate $s$ instead of the true
# $\sigma$ adds doubt, and the doubt shows up as fatter tails.
#
# scipy has it ready: `stats.t.sf(2, df)` is $P(T > 2)$ (the "survival
# function", one minus the cdf), and `stats.t.ppf(0.975, df)` is the value
# below which 97.5% of the distribution lies.

# %%
dfs = [2, 5, 10, 30, 1000]
course.show_table(pd.DataFrame({
    "df": dfs,
    "P(|t| > 2)": [2 * stats.t.sf(2, df) for df in dfs],
    "P(|z| > 2) normal": [2 * stats.norm.sf(2)] * len(dfs),
    "97.5% cut-off": [stats.t.ppf(0.975, df) for df in dfs],
}), digits=4)

t_grid = np.linspace(-5, 5, 400)
fig, ax = plt.subplots()
ax.plot(t_grid, Normal(0, 1).formula(t_grid), color="black", linewidth=2, label="normal")
for df, colour in [(2, "red"), (5, "orange"), (30, "blue")]:
    ax.plot(t_grid, stats.t.pdf(t_grid, df), color=plots.PALETTE[colour],
            linewidth=2, label=f"t, df = {df}")
ax.set_xlabel("t")
ax.set_ylabel("density")
ax.set_title("Few degrees of freedom: fatter tails")
ax.legend()
course.show(fig, "t_distribution")

# %% [markdown]
# **What you see.** With 2 df, $|t| > 2$ happens 18% of the time instead of
# 4.6%, and the 95% cut-off is 4.30 instead of 1.96. Small studies therefore
# get wider intervals automatically. By df = 30 the difference is small, which
# is where the "n = 30" folklore comes from.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.24")

# %% [markdown]
# ## 8. Skew, and why biology uses logs
#
# Back to measured values. F2 Problem 3 showed that skewed data break the
# 68-95 rule. Expression and concentrations are skewed because they vary
# **multiplicatively**: a treatment doubles expression, it does not add 40
# units. The logarithm turns multiplication into addition (eqs.
# (0.25)-(0.26)):
#
# $$y' = \log_2(y + c), \qquad \text{median}(Y) = e^{\mu}, \quad E[Y] = e^{\mu + \sigma^2/2} \ \text{ if } \log Y \sim \mathcal{N}(\mu, \sigma^2)$$
#
# where $c$ is a small pseudocount added before logging counts that can be 0,
# and the second pair says that for a
# [log-normal](../../../glossary.md#log-normal-distribution) variable the mean
# is larger than the [median](../../../glossary.md#median) by the factor
# $e^{\sigma^2/2}$.
#
# The `LogNormal` class reuses `Normal`: a log-normal value is $e^{x}$ for a
# normal value $x$, so `sample` asks a `Normal` object for values and
# exponentiates them. One class using another is common, and it means the
# normal formula is written in one place only.

# %%
# Saved in the course library as biostat/distributions.py
class LogNormal(Distribution):
    """A variable whose natural log is Normal(log(median), sigma_log)."""

    def __init__(self, median, sigma_log):
        self.median = median
        self.sigma_log = sigma_log
        self.log_scale = Normal(np.log(median), sigma_log)

    def __repr__(self):
        return f"LogNormal(median={self.median}, sigma_log={self.sigma_log})"

    def sample(self, n, rng):
        return np.exp(self.log_scale.sample(n, rng))

    def formula(self, values):
        """Density of Y: the normal density of log(y), times 1/y."""
        values = np.asarray(values, dtype=float)
        return self.log_scale.formula(np.log(values)) / values

    def mean(self):
        return self.median * np.exp(self.sigma_log ** 2 / 2)

    def variance(self):
        return (np.exp(self.sigma_log ** 2) - 1) * self.mean() ** 2

# %%
expression_model = LogNormal(median=50, sigma_log=1.1)
expression = expression_model.sample(200_000, rng)
log2_expression = np.log2(expression)

course.show_table(pd.DataFrame({
    "scale": ["raw", "log2"],
    "mean": [np.mean(expression), np.mean(log2_expression)],
    "median": [np.median(expression), np.median(log2_expression)],
    "fraction below the mean": [np.mean(expression < np.mean(expression)),
                                np.mean(log2_expression < np.mean(log2_expression))],
}))
print(f"formula: mean / median = exp(sigma^2 / 2) = {expression_model.mean() / 50:.2f}")

fig, axes = plt.subplots(1, 2, figsize=(11, 3.4))
plots.hist_with_lines(axes[0], expression[expression < 600], bins=80,
                      color=plots.PALETTE["purple"],
                      lines={"mean": np.mean(expression), "median": np.median(expression)},
                      title="Raw expression: skewed", xlabel="expression")
plots.hist_with_lines(axes[1], log2_expression, bins=80, color=plots.PALETTE["green"],
                      lines={"mean": np.mean(log2_expression),
                             "median": np.median(log2_expression)},
                      title="log2(expression): symmetric", xlabel="log2 expression")
course.show(fig, "log_transform")

# %% [markdown]
# **What you see.** On the raw scale the mean is about 1.8 times the median
# ($e^{1.1^2/2}$) and most values lie below it, so "mean +/- SD" would
# mislead. After $\log_2$ the mean and median coincide and the shape is
# symmetric. This is why expression is analysed as
# [log2 fold change](../../../glossary.md#fold-change-and-log-fold-change).

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("0.25", "0.26")

# %% [markdown]
# ## 9. Checking a shape: the QQ plot
#
# We have now met several shapes. Given real data, how do you check which one
# fits? Histograms are rough with small samples. A **QQ plot**
# (quantile-quantile plot) is sharper. Sort your $n$ values; the $i$-th
# smallest should sit near the point below which a fraction
# $(i - 0.5)/n$ of the reference distribution lies. Plot your sorted values
# against those reference points. If the shape fits, the points follow a
# straight line; curves show how it fails.
#
# The function compares data with a normal shape: `stats.norm.ppf(p)` gives
# the point below which a fraction `p` of a [standard normal](../../../glossary.md#standard-normal-and-z-score) lies (the
# **[quantile](../../../glossary.md#quantile)** function, the inverse of the cdf). The reference line goes
# through the mean with slope equal to the SD. QQ plots return in Topic 3 and
# in the [GWAS](../../../glossary.md#gwas) module, where they check a whole genome of p-values.

# %%
# Saved in the course library as biostat/plots.py
def qq_normal(ax, values, color="#2166ac", title="Normal QQ plot"):
    """QQ plot of `values` against a normal distribution.

    x: where the i-th smallest value would sit if the data were normal
    y: the i-th smallest value. Points on the line: the normal shape fits.
    """
    values = np.sort(np.asarray(values))
    n = len(values)
    expected = stats.norm.ppf((np.arange(1, n + 1) - 0.5) / n)
    ax.plot(expected, values, "o", markersize=3, color=color, alpha=0.6)
    ax.plot(expected, np.mean(values) + np.std(values, ddof=1) * expected,
            color="#b2182b", linewidth=1.5)
    ax.set_xlabel("normal quantiles")
    ax.set_ylabel("sorted data")
    ax.set_title(title)
    return ax

# %%
small_normal = Normal(24, 2).sample(60, rng)
small_skewed = LogNormal(50, 1.1).sample(60, rng)

fig, axes = plt.subplots(1, 3, figsize=(12, 3.4))
qq_normal(axes[0], small_normal, title="60 normal weights")
qq_normal(axes[1], small_skewed, color=plots.PALETTE["purple"], title="60 raw expression values")
qq_normal(axes[2], np.log2(small_skewed), color=plots.PALETTE["green"],
          title="the same 60, log2")
course.show(fig, "qq_plots")

# %% [markdown]
# **What you see.** The normal sample lies on its line. The raw expression
# values bend upwards at the right: the largest values are much larger than a
# normal shape allows, the signature of right skew. After $\log_2$ they are
# back on the line. One picture tells you the scale on which to analyse.
#
# # Problems

# %% [markdown]
# ## Problem 1: How wrong is a Poisson test on NB counts?
#
# Section 5 showed that overdispersed counts vary far more than a Poisson
# model allows. What does that do to a test?
#
# **Your task.** Two groups of 6 samples have the *same* true mean (100). Test
# them with a test that assumes Poisson variance, and count how often it says
# "significant" at 0.05, for several dispersions.
#
# **Hints.** `NegativeBinomial(100, phi).sample(6, rng)` draws one group. The
# function `poisson_test` below is written for you: it assumes the SE of a
# difference of means is $\sqrt{\bar a/6 + \bar b/6}$, which is only true
# when variance equals mean.
#
# **What you should see.** About 5% at $\phi = 0$, and far more as $\phi$
# grows, even though the groups are identical.

# %%
def poisson_test(a, b):
    """p-value for a difference in means ASSUMING Poisson variance (variance = mean)."""
    se = np.sqrt(np.mean(a) / len(a) + np.mean(b) / len(b))
    z = abs(np.mean(a) - np.mean(b)) / max(se, 1e-9)
    return 2 * stats.norm.sf(z)


with exercise():
    rows = []
    for phi in [0.0, 0.05, 0.2, 0.5]:
        model = NegativeBinomial(100, ___)
        false_positives = 0
        for _ in range(2000):
            a = model.sample(6, rng)
            b = model.sample(6, rng)
            false_positives += poisson_test(a, b) < ___
        rows.append({"dispersion phi": phi, "false positive rate": false_positives / 2000})
    course.show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for phi in [0.0, 0.05, 0.2, 0.5]:
#     model = NegativeBinomial(100, phi)
#     false_positives = 0
#     for _ in range(2000):
#         a = model.sample(6, rng)
#         b = model.sample(6, rng)
#         false_positives += poisson_test(a, b) < 0.05
#     rows.append({"dispersion phi": phi, "false positive rate": false_positives / 2000})
# course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** The groups are identical in every row, so every
# "significant" result is false. With Poisson data the test is right (about
# 5%). With even modest overdispersion it divides by an SE that is far too
# small, and the false-positive rate climbs past 50%. This is why DESeq2 and
# edgeR spend most of their effort estimating the dispersion.

# %% [markdown]
# ## Problem 2: How fast do averages become normal?
#
# Here is a brutally skewed source: a log-normal with $\sigma = 1.8$ on the log
# scale. Most values are tiny and a few are enormous.

# %%
source = LogNormal(median=1, sigma_log=1.8)
source_draws = source.sample(100_000, rng)

fig, ax = plt.subplots(figsize=(7, 3))
plots.hist_with_lines(ax, source_draws[source_draws < 30], bins=100,
                      color=plots.PALETTE["purple"],
                      title=f"The source: skewness {stats.skew(source_draws):.0f}",
                      xlabel="value")
course.show(fig, "clt_source")

# %% [markdown]
# **Your task.** For each $n$, average $n$ draws 40,000 times and record the
# [skewness](../../../glossary.md#skewness) of the averages and the fraction
# within 2 SD of their mean (a normal gives 0.954).
#
# **Hints.** `source.sample(40_000 * n, rng).reshape(40_000, n)` arranges the
# draws as 40,000 rows of `n`; `np.mean(..., axis=1)` averages each row.
# Skewness is `stats.skew(averages)`.
#
# **What you should see.** Skewness falls towards 0 and the coverage climbs
# towards 0.954, but slowly: $n = 50$ is still visibly off.

# %%
with exercise():
    rows = []
    for n in [1, 2, 5, 15, 50, 200]:
        draws = source.sample(40_000 * n, rng).reshape(40_000, ___)
        averages = np.mean(draws, axis=1)
        z = (averages - np.mean(averages)) / np.std(averages)
        rows.append({"n averaged": n, "skewness": ___,
                     "P(within 2 SD)": np.mean(np.abs(z) < 2)})
    course.show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for n in [1, 2, 5, 15, 50, 200]:
#     draws = source.sample(40_000 * n, rng).reshape(40_000, n)
#     averages = np.mean(draws, axis=1)
#     z = (averages - np.mean(averages)) / np.std(averages)
#     rows.append({"n averaged": n, "skewness": stats.skew(averages),
#                  "P(within 2 SD)": np.mean(np.abs(z) < 2)})
# course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** The [central limit theorem](../../../glossary.md#central-limit-theorem) works: skewness falls steadily.
# But "$n = 30$ is enough" is folklore, not a theorem: the nastier the source,
# the larger $n$ must be (Topic 4, eq. (4.6)). When in doubt, use a method
# that does not rely on the approximation, such as a
# [permutation test](../../../glossary.md#permutation-test) or the
# [bootstrap](../../../glossary.md#bootstrap) (Topics 5 and 7).

# %% [markdown]
# ## Problem 3: Reading p-value histograms
#
# Three analyses each produced 10,000 p-values. A has no real effects. B has
# 20% real effects. C uses a broken test, one that assumes the SD of its
# [statistic](../../../glossary.md#statistic) is 1 when it is really 1.3. Look first, using the library
# function from Section 6.

# %%
p_a = rng.uniform(size=10_000)
z_b = np.concatenate([rng.normal(0, 1, 8000), rng.normal(3, 1, 2000)])
p_b = 2 * stats.norm.sf(np.abs(z_b))
p_c = 2 * stats.norm.sf(np.abs(rng.normal(0, 1.3, 10_000)))

fig, axes = plt.subplots(1, 3, figsize=(12, 3), sharey=True)
for ax, pvalues, name in zip(axes, [p_a, p_b, p_c], ["A", "B", "C"]):
    pvalue_histogram(ax, pvalues, title=f"analysis {name}")
course.show(fig, "three_histograms")

# %% [markdown]
# **Your task.** For each analysis compute the fraction of p-values below
# 0.05 and an [estimate](../../../glossary.md#estimate) of the fraction of
# true nulls, $\hat\pi_0 = \#\{p > 0.5\} / (0.5 \times 10{,}000)$, the height
# of the flat part (Topic 8, eq. (8.9)).
#
# **What you should see.** A: about 5% below 0.05 and $\hat\pi_0 \approx 1$.
# B: about 20% extra discoveries and $\hat\pi_0 \approx 0.8$. C: too many
# small p-values *and* too few near 1: a slope, not "flat plus a spike".

# %%
with exercise():
    rows = []
    for name, pvalues in [("A", p_a), ("B", p_b), ("C", p_c)]:
        rows.append({"analysis": name,
                     "fraction p < 0.05": np.mean(pvalues < ___),
                     "pi0 estimate": np.mean(pvalues > 0.5) / ___})
    course.show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for name, pvalues in [("A", p_a), ("B", p_b), ("C", p_c)]:
#     rows.append({"analysis": name,
#                  "fraction p < 0.05": np.mean(pvalues < 0.05),
#                  "pi0 estimate": np.mean(pvalues > 0.5) / 0.5})
# course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** A is all null: flat. B has real signal: a spike on a flat
# floor whose height gives $\hat\pi_0 \approx 0.8$. C looks like "lots of
# discoveries", but the whole histogram slopes: the test's idea of "no
# effect" is wrong (its SE is too small, as in Problem 1 or in
# [pseudoreplication](../../../glossary.md#pseudoreplication)). The shape, not
# the number of small p-values, tells these apart.

# %% [markdown]
# ## What to take away
#
# 1. A distribution says **which values and how often**; each shape belongs to
#    a mechanism.
# 2. **Normal**: averages. **Binomial**: successes out of $n$. **Poisson**:
#    counts with variance = mean. **Negative binomial**: real counts, variance
#    $\mu + \phi\mu^2$. **Log-normal**: multiplicative, skewed measurements.
# 3. Under a true null, valid **p-values are uniform**: always look at the
#    histogram.
# 4. The **t distribution** widens intervals when $\sigma$ is estimated from
#    few data.
# 5. Skewed, multiplicative quantities belong on the **log scale**; a QQ plot
#    shows which scale fits.
# 6. In Python: a class bundles data and methods; a child class inherits from
#    its parent and adds only what is special. The distribution classes are now
#    in the course library as `biostat.distributions`.
#
# **Next:** [F4 Estimates and standard errors](F4_estimates_and_standard_errors.ipynb)
# uses these distributions to say how precise an estimate is, and shows how
# the course library is put together as a Python package.
