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
#
# ## What a distribution is
#
# A **[distribution](../../../glossary.md#distribution)** answers: *which values
# does this [variable](../../../glossary.md#variable) take, and how often?* The [mean](../../../glossary.md#mean) and SD summarise it; the
# distribution is the whole picture. Each distribution below corresponds to a
# **mechanism**, and naming the mechanism usually names the right method.
#
# For a count, the distribution is a list of probabilities, one per value (a
# **pmf**); for a measurement it is a curve whose *area* between two values is
# the [probability](../../../glossary.md#probability) (a **pdf**) (eq. (0.17)):
#
# $$p(y) = P(Y = y) \quad\text{(pmf)}, \qquad P(a \le Y \le b) = \int_a^b f(y)\,dy \quad\text{(pdf)}$$
#
# where $Y$ is the [random variable](../../../glossary.md#random-variable), $y$ one of its values, $f$ the density, and
# $\int_a^b f(y)\,dy$ the area under $f$ between $a$ and $b$.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [normal](../../../glossary.md#normal-distribution), [binomial](../../../glossary.md#binomial-distribution), [Poisson](../../../glossary.md#poisson-distribution), [negative binomial](../../../glossary.md#negative-binomial-distribution) | random draws: `rng.normal`, `rng.binomial`, `rng.poisson` |
# | [uniform](../../../glossary.md#uniform-distribution) [p-values](../../../glossary.md#p-value): the flat-histogram diagnostic | exact probabilities: `st.norm.pdf`, `st.poisson.pmf` |
# | the [t distribution](../../../glossary.md#t-distribution) of a [test statistic](../../../glossary.md#test-statistic) | tail areas: `st.t.sf` |
# | skew and the [log transform](../../../glossary.md#log-transform) | overlaying a curve on a [histogram](../../../glossary.md#histogram) |
#
# **Where this fits.** F2 gave the rules for single [events](../../../glossary.md#event) and averages. Real
# measurements vary according to a distribution: normal for many continuous
# traits, Poisson and negative binomial for counts. The [central limit theorem](../../../glossary.md#central-limit-theorem)
# here explains why [sample](../../../glossary.md#sample) means behave normally, which F4 uses to build
# [standard errors](../../../glossary.md#standard-error).
#
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show`, and the fill-in
# tools `___`, `exercise` and `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *

OUT = setup("F3_distributions")
rng = np.random.default_rng(2)

# %% [markdown]
# ## 1. The normal distribution: what averages look like
#
# Symmetric, centred on $\mu$, with spread $\sigma$ (eq. (0.18)):
#
# $$f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(y - \mu)^2}{2\sigma^2}\right), \qquad E[Y] = \mu, \quad \operatorname{Var}(Y) = \sigma^2$$
#
# where $f(y)$ is the height of the curve at $y$, $\exp(\cdot)$ is $e^{(\cdot)}$,
# and $\pi \approx 3.1416$. We write $Y \sim \mathcal{N}(\mu, \sigma^2)$, "$Y$ is
# normally distributed".
#
# **What this cell does.** Draws 200,000 values from $\mathcal{N}(100, 15^2)$,
# checks the 68-95-99.7 rule against theory, and draws the histogram with the
# formula's curve on top.
# **Output:** a table and a figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `st.norm.pdf(g, 100, 15)` | `dnorm(g, 100, 15)` | the height of the normal curve at the values `g` |
# | `st.norm.cdf(k) - st.norm.cdf(-k)` | `pnorm(k) - pnorm(-k)` | theoretical area within $k$ SDs |
# | `ax.hist(x, density=True)` | `hist(x, freq = FALSE)` | a histogram scaled to area 1, so a pdf can be drawn on it |

# %%
MU, SIGMA = 100, 15
x = rng.normal(MU, SIGMA, 200_000)
show_table(pd.DataFrame({"within": ["1 sigma", "2 sigma", "3 sigma"],
                         "theory": [st.norm.cdf(k) - st.norm.cdf(-k) for k in (1, 2, 3)],
                         "observed": [np.mean(np.abs(x - MU) < k * SIGMA) for k in (1, 2, 3)]}), digits=4)
g = np.linspace(40, 160, 300)
fig, ax = plt.subplots()
ax.hist(x, bins=80, density=True, color=COLORS["blue"], alpha=0.5, label="200,000 draws")
ax.plot(g, st.norm.pdf(g, MU, SIGMA), color=COLORS["red"], lw=2, label="formula (0.18)")
ax.set_xlabel("y"); ax.set_ylabel("density"); ax.legend()
ax.set_title("Normal(mu = 100, sigma = 15)")
show(fig, "normal")

# %% [markdown]
# **What you see.** The histogram follows the formula's curve, and the 68-95-99.7
# rule holds. The normal is everywhere in [statistics](../../../glossary.md#statistic) not because measurements are
# bell-shaped (mostly they are not) but because **averages** are, whatever the
# raw data look like: the central limit theorem (F4).
#
# ## 2. Binomial: how many successes out of $n$ tries
#
# The number of "yes" results $Y$ in $n$ independent yes/no trials, each with
# probability $\pi$ (eq. (0.19)):
#
# $$P(Y = k) = \binom{n}{k}\pi^{k}(1 - \pi)^{n - k}, \qquad E[Y] = n\pi, \quad \operatorname{Var}(Y) = n\pi(1 - \pi)$$
#
# where $k$ is the number of successes, $\pi$ the success probability (here not
# 3.14), and $\binom{n}{k} = \frac{n!}{k!(n-k)!}$ the number of ways to choose
# which $k$ trials succeed. Example: responders among 50 patients.
#
# **What this cell does.** Draws 200,000 binomial counts with $n = 50$,
# $\pi = 0.3$, compares mean and [variance](../../../glossary.md#variance) with the formulas, and shows how the
# variance $n\pi(1-\pi)$ depends on $\pi$.
# **Output:** a table and a two-panel figure.

# %%
n_trials, p_success = 50, 0.30
b = rng.binomial(n_trials, p_success, 200_000)
show_table(pd.DataFrame({"quantity": ["mean  n*pi", "variance  n*pi*(1-pi)"],
                         "formula": [n_trials * p_success, n_trials * p_success * (1 - p_success)],
                         "simulated": [b.mean(), b.var()]}))
k = np.arange(0, 31)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
ax[0].bar(k, np.bincount(b, minlength=51)[:31] / b.size, color=COLORS["green"], alpha=0.7, label="simulated")
ax[0].plot(k, st.binom.pmf(k, n_trials, p_success), "o", color=COLORS["red"], ms=4, label="formula (0.19)")
ax[0].set_xlabel("responders out of 50"); ax[0].set_ylabel("probability"); ax[0].legend()
ax[0].set_title("Binomial(n = 50, pi = 0.3)")
pp = np.linspace(0, 1, 101)
ax[1].plot(pp, n_trials * pp * (1 - pp), color=COLORS["blue"], lw=2)
ax[1].set_xlabel("success probability pi"); ax[1].set_ylabel("variance n pi (1 - pi)")
ax[1].set_title("Proportions near 0 or 1 vary least")
show(fig, "binomial")

# %% [markdown]
# **What you see.** Simulation and formula agree. The variance peaks at
# $\pi = 0.5$ and falls to 0 at the extremes: a proportion near 0 or 1 is less
# variable than one near a half, which is why proportions get their own [model](../../../glossary.md#model)
# ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio), Topic 13) rather than a [t-test](../../../glossary.md#t-test).
#
# ## 3. Poisson: counting events at a constant rate
#
# Events that happen independently at a constant rate (reads from a gene in
# repeated sequencing of one library, mutations per megabase) (eq. (0.20)):
#
# $$P(Y = k) = \frac{e^{-\lambda}\lambda^{k}}{k!}, \qquad E[Y] = \operatorname{Var}(Y) = \lambda$$
#
# where $\lambda$ ("lambda") is the average number of events per window and
# $k! = k(k-1)\cdots 1$.
#
# **What this cell does.** For $\lambda$ = 2, 10 and 100 it draws 200,000 counts,
# prints mean, variance and their ratio, and plots the three shapes.
# **Output:** a table and a figure.

# %%
rows = []
fig, ax = plt.subplots()
for lam, c in [(2, "blue"), (10, "orange"), (40, "red")]:
    po = rng.poisson(lam, 200_000)
    rows.append({"lambda": lam, "mean": po.mean(), "variance": po.var(), "variance / mean": po.var() / po.mean()})
    kk = np.arange(0, 70)
    ax.plot(kk, st.poisson.pmf(kk, lam), "o-", ms=3, color=COLORS[c], label=f"lambda = {lam}")
show_table(pd.DataFrame(rows))
ax.set_xlabel("count k"); ax.set_ylabel("P(Y = k)"); ax.legend()
ax.set_title("Poisson: the spread grows with the mean")
show(fig, "poisson")

# %% [markdown]
# **What you see.** Variance / mean is 1 at every $\lambda$: that is the
# Poisson's signature and its weakness, because telling you the mean also fixes
# the spread. As $\lambda$ grows the shape becomes symmetric and bell-like.
#
# ## 4. Negative binomial: counts in the real world
#
# Real biological counts are almost always **more** variable than Poisson,
# because mice, patients and cultures genuinely differ: each sample has its own
# rate $\Lambda$. The extra spread is
# [overdispersion](../../../glossary.md#overdispersion), and the negative
# binomial (NB) absorbs it with one extra number, the
# [dispersion](../../../glossary.md#dispersion) $\phi$ (eqs. (0.21)-(0.22)):
#
# $$P(Y = k) = \frac{\Gamma(k + r)}{\Gamma(r)\,k!}\left(\frac{r}{r + \mu}\right)^{r}\left(\frac{\mu}{r + \mu}\right)^{k}, \quad r = \frac{1}{\phi}, \qquad \operatorname{Var}(Y) = \mu + \phi\mu^{2}$$
#
# where $\mu$ is the mean, $\phi \ge 0$ the dispersion ($\phi = 0$ gives back the
# Poisson), $r$ the equivalent "size" [parameter](../../../glossary.md#parameter) and $\Gamma$ the gamma function
# ($\Gamma(r) = (r-1)!$ for whole $r$). The variance has two parts: $\mu$ is
# counting noise, $\phi\mu^2$ is biological variation between samples.
#
# **What this cell does.** Builds NB counts the way nature does: first a random
# rate per sample from a [gamma distribution](../../../glossary.md#gamma-distribution) with mean 100 and variance
# $\phi \cdot 100^2$, then a Poisson count from that rate. It compares the
# simulated variance with $\mu + \phi\mu^2$ and plots the pmfs.
# **Output:** a table and a figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `rng.gamma(1/phi, mu*phi, n)` | `rgamma(n, shape = 1/phi, scale = mu*phi)` | `n` random rates with mean `mu` and variance `phi*mu^2` |
# | `rng.poisson(rate)` | `rpois(n, rate)` | one Poisson count for each rate |
# | `st.nbinom.pmf(k, 1/phi, 1/(1+phi*mu))` | `dnbinom(k, size = 1/phi, mu = mu)` | the NB formula (Python's second argument is $r/(r+\mu)$) |

# %%
MEAN = 100
rows = [{"model": "Poisson", "dispersion phi": 0.0, "simulated variance": rng.poisson(MEAN, 200_000).var(),
         "mu + phi mu^2": MEAN}]
for phi in [0.05, 0.2, 0.5]:
    rate = rng.gamma(1 / phi, MEAN * phi, 200_000)     # step 1: each sample's own rate
    nb = rng.poisson(rate)                             # step 2: counting noise
    rows.append({"model": "negative binomial", "dispersion phi": phi,
                 "simulated variance": nb.var(), "mu + phi mu^2": MEAN + phi * MEAN ** 2})
show_table(pd.DataFrame(rows), digits=1)
grid = np.arange(0, 320)
fig, ax = plt.subplots()
ax.plot(grid, st.poisson.pmf(grid, MEAN), color=COLORS["grey"], lw=2, label="Poisson")
for phi, c in [(0.05, "orange"), (0.3, "red")]:
    ax.plot(grid, st.nbinom.pmf(grid, 1 / phi, 1 / (1 + phi * MEAN)), color=COLORS[c], lw=2,
            label=f"NB, phi = {phi}")
ax.set_xlabel("read count"); ax.set_ylabel("probability"); ax.legend()
ax.set_title("Same mean (100), very different spread")
show(fig, "negative_binomial")

# %% [markdown]
# **What you see.** All models have mean 100, but with $\phi = 0.2$ the variance
# is $100 + 0.2 \times 100^2 = 2{,}100$, 21 times the Poisson's. Analysing such
# data with a Poisson model understates the variance 21-fold, and every p-value
# inherits the error. This is why RNA-seq uses DESeq2 or edgeR (Topic 20).
#
# ## 5. Uniform: the p-value diagnostic
#
# On an interval $[a, b]$ every value is equally likely (eq. (0.23)):
#
# $$f(y) = \frac{1}{b - a} \quad\text{for } a \le y \le b$$
#
# where $a$ and $b$ are the ends of the interval. Its key use: when the null
# hypothesis is true and the test is valid, **p-values are uniform on [0, 1]**,
# so 5% fall below 0.05, 10% below 0.10, and so on.
#
# **What this cell does.** Runs 20,000 two-sample t-tests (10 vs 10) on data with
# no real difference, and another 20,000 with a real difference of 0.9 SD, then
# plots both p-value histograms.
# **Output:** a table and a figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `st.ttest_ind(a, b).pvalue` | `t.test(a, b, var.equal = TRUE)$p.value` | p-value of a two-sample t-test |

# %%
null_p = np.array([st.ttest_ind(rng.normal(0, 1, 10), rng.normal(0, 1, 10)).pvalue for _ in range(20_000)])
real_p = np.array([st.ttest_ind(rng.normal(0.9, 1, 10), rng.normal(0, 1, 10)).pvalue for _ in range(20_000)])
show_table(pd.DataFrame({"threshold": [0.05, 0.10, 0.50],
                         "fraction below (no effect)": [np.mean(null_p < t) for t in (0.05, 0.10, 0.50)],
                         "fraction below (real effect)": [np.mean(real_p < t) for t in (0.05, 0.10, 0.50)]}))
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4), sharey=True)
ax[0].hist(null_p, bins=20, color=COLORS["grey"]); ax[0].axhline(1000, color="black", ls="--")
ax[0].set_title("No effect: flat (uniform)")
ax[1].hist(real_p, bins=20, color=COLORS["red"]); ax[1].axhline(1000, color="black", ls="--")
ax[1].set_title("Real effect: spike near 0")
for a in ax:
    a.set_xlabel("p-value")
ax[0].set_ylabel("tests (of 20,000)")
show(fig, "uniform_pvalues")

# %% [markdown]
# **What you see.** Under no effect every bar sits near the dashed line (1,000
# tests per bin of width 0.05), and 5% of p-values are below 0.05, as they
# should be. With a real effect the histogram piles up near 0. Plotting the
# histogram of all your p-values is the cheapest diagnostic in genomics: if it
# is not flat plus a spike, something is wrong (Topic 8).
#
# ## 6. The t distribution: when sigma must be estimated
#
# The t, [chi-squared](../../../glossary.md#chi-square-distribution) and [F distributions](../../../glossary.md#f-distribution) describe numbers you **compute**, not
# things you measure. The one you meet most (eq. (0.24)):
#
# $$T = \frac{\bar{y} - \mu}{s / \sqrt{n}} \ \sim\ t_{n - 1}$$
#
# where $\bar y$ is the sample mean, $s$ the sample SD (F4), $n$ the sample size,
# and $t_{n-1}$ the t distribution with $n - 1$
# [degrees of freedom](../../../glossary.md#degrees-of-freedom). It is the normal's
# heavier-tailed cousin: using $s$ instead of the true $\sigma$ adds doubt.
#
# **What this cell does.** Computes $P(|T| > 2)$ for several degrees of freedom
# next to the normal value, and plots the densities.
# **Output:** a table and a figure.

# %%
dfs = [2, 5, 10, 30, 1000]
show_table(pd.DataFrame({"df": dfs, "P(|t| > 2)": [2 * st.t.sf(2, d) for d in dfs],
                         "P(|z| > 2) normal": [2 * st.norm.sf(2)] * len(dfs),
                         "97.5% cut-off": [st.t.ppf(0.975, d) for d in dfs]}), digits=4)
g = np.linspace(-5, 5, 400)
fig, ax = plt.subplots()
ax.plot(g, st.norm.pdf(g), color="black", lw=2, label="normal")
for d, c in [(2, "red"), (5, "orange"), (30, "blue")]:
    ax.plot(g, st.t.pdf(g, d), color=COLORS[c], lw=2, label=f"t, df = {d}")
ax.set_xlabel("t"); ax.set_ylabel("density"); ax.legend()
ax.set_title("Few degrees of freedom: fatter tails")
show(fig, "t_distribution")

# %% [markdown]
# **What you see.** With 2 df, $|t| > 2$ happens 18% of the time instead of 4.6%,
# and the 95% cut-off is 4.30 instead of 1.96. Small studies therefore get wider
# intervals automatically. By df = 30 the difference is small (the origin of the
# "n = 30" folklore).
#
# ## 7. Skew, and why biology uses logs
#
# Expression and concentrations vary **multiplicatively** (a treatment doubles
# expression; it does not add 40 units), which makes them right-skewed. The log
# turns multiplication into addition (eqs. (0.25)-(0.26)):
#
# $$y' = \log_2(y + c), \qquad \text{median}(Y) = e^{\mu}, \quad E[Y] = e^{\mu + \sigma^2/2} \ \text{ if } \log Y \sim \mathcal{N}(\mu, \sigma^2)$$
#
# where $c$ is a small pseudocount added before logging counts that can be 0,
# and the second pair says that for a
# [log-normal](../../../glossary.md#log-normal-distribution) variable the mean is
# larger than the [median](../../../glossary.md#median) by the factor $e^{\sigma^2/2}$.
#
# **What this cell does.** Draws 200,000 log-normal "expression" values (median
# 50), compares mean and median before and after $\log_2$, and plots both.
# **Output:** a table and a two-panel figure.

# %%
expr = rng.lognormal(np.log(50), 1.1, 200_000)
le = np.log2(expr)
show_table(pd.DataFrame({"scale": ["raw", "log2"], "mean": [expr.mean(), le.mean()],
                         "median": [np.median(expr), np.median(le)],
                         "fraction below the mean": [np.mean(expr < expr.mean()), np.mean(le < le.mean())]}))
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
ax[0].hist(expr[expr < 600], bins=80, color=COLORS["purple"], alpha=0.7)
ax[0].axvline(expr.mean(), color=COLORS["red"], lw=2, label="mean")
ax[0].axvline(np.median(expr), color=COLORS["orange"], lw=2, ls="--", label="median")
ax[0].set_title("Raw expression: skewed"); ax[0].set_xlabel("expression"); ax[0].legend()
ax[1].hist(le, bins=80, color=COLORS["green"], alpha=0.7)
ax[1].axvline(le.mean(), color=COLORS["red"], lw=2); ax[1].axvline(np.median(le), color=COLORS["orange"], lw=2, ls="--")
ax[1].set_title("log2(expression): symmetric"); ax[1].set_xlabel("log2 expression")
show(fig, "log_transform")

# %% [markdown]
# **What you see.** Raw: the mean is about 1.8 times the median ($e^{1.1^2/2}$)
# and most values lie below it, so "mean +/- SD" would mislead. After $\log_2$ the
# mean and median coincide and the shape is symmetric. This is why expression is
# analysed as [log2 fold change](../../../glossary.md#fold-change-and-log-fold-change).
#
# # Problems
#
# ## Problem 1: How wrong is a Poisson test on NB counts?
#
# Section 4 showed that overdispersed counts have far more variance than a
# Poisson model allows. What does that do to a test?
#
# **Your task.** Two groups of 6 samples with the *same* true mean (100). Test
# them with a test that assumes Poisson variance, and count how often it says
# "significant" at 0.05 for several dispersions.
#
# **Hints.** NB counts for one group are
# `rng.poisson(rng.gamma(1/phi, 100*phi, 6))`.
# The Poisson SE of a difference of means is $\sqrt{\bar a/6 + \bar b/6}$.
#
# **What you should see.** About 5% at $\phi = 0$, and far more as $\phi$ grows,
# even though the groups are identical.

# %%
def poisson_test(a, b):
    """p-value for a difference in means ASSUMING Poisson variance (variance = mean)."""
    se = np.sqrt(a.mean() / len(a) + b.mean() / len(b))
    return 2 * st.norm.sf(abs(a.mean() - b.mean()) / max(se, 1e-9))

with exercise():
    rows = []
    for phi in [0.0, 0.05, 0.2, 0.5]:
        hits = 0
        for _ in range(2000):
            if phi == 0:
                a, b = rng.poisson(100, 6), rng.poisson(100, 6)
            else:
                a = rng.poisson(rng.gamma(1 / phi, 100 * phi, 6))
                b = rng.poisson(rng.gamma(1 / phi, ___, 6))
            hits += poisson_test(a, b) < ___
        rows.append({"dispersion phi": phi, "false positive rate": hits / 2000})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for phi in [0.0, 0.05, 0.2, 0.5]:
#     hits = 0
#     for _ in range(2000):
#         if phi == 0:
#             a, b = rng.poisson(100, 6), rng.poisson(100, 6)
#         else:
#             a = rng.poisson(rng.gamma(1 / phi, 100 * phi, 6))
#             b = rng.poisson(rng.gamma(1 / phi, 100 * phi, 6))
#         hits += poisson_test(a, b) < 0.05
#     rows.append({"dispersion phi": phi, "false positive rate": hits / 2000})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** The groups are identical in every row, so every "significant"
# result is false. With Poisson data the test is right (about 5%); with even
# modest overdispersion it divides by an SE that is far too small, and the false
# positive rate climbs past 50%. This is why DESeq2 and edgeR spend most of their
# effort estimating the dispersion.
#
# ## Problem 2: How fast do averages become normal?
#
# A brutally skewed source (log-normal with $\sigma = 1.8$): most values tiny, a
# few enormous.
#
# **What this cell does.** Draws 100,000 values from a very skewed log-normal
# distribution (the [population](../../../glossary.md#population) the next cells average over) and shows its
# histogram with its skewness. **Output:** a figure.

# %%
src = rng.lognormal(0, 1.8, 100_000)
fig, ax = plt.subplots(figsize=(7, 3))
ax.hist(src[src < 30], bins=100, color=COLORS["purple"])
ax.set_title(f"The source: skewness {st.skew(src):.0f}"); ax.set_xlabel("value")
show(fig, "clt_source")

# %% [markdown]
# **Your task.** For each $n$, average $n$ draws 40,000 times and record the
# [skewness](../../../glossary.md#skewness) of the averages and the fraction
# within 2 SD of their mean (a normal gives 0.954).
#
# **Hints.** 40,000 averages of $n$ values:
# `rng.lognormal(0, 1.8, (40_000, n)).mean(axis=1)`.
# Skewness: `st.skew(m)`.
#
# **What you should see.** Skewness falls toward 0 and the coverage climbs
# toward 0.954, but slowly: $n = 50$ is still visibly off.

# %%
with exercise():
    rows = []
    for n in [1, 2, 5, 15, 50, 200]:
        m = rng.lognormal(0, 1.8, (40_000, ___)).mean(axis=1)
        z = (m - m.mean()) / m.std()
        rows.append({"n averaged": n, "skewness": ___, "P(within 2 SD)": np.mean(np.abs(z) < 2)})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for n in [1, 2, 5, 15, 50, 200]:
#     m = rng.lognormal(0, 1.8, (40_000, n)).mean(axis=1)
#     z = (m - m.mean()) / m.std()
#     rows.append({"n averaged": n, "skewness": st.skew(m), "P(within 2 SD)": np.mean(np.abs(z) < 2)})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** The central limit theorem works: skewness falls steadily. But
# "$n = 30$ is enough" is folklore, not a theorem: the nastier the source, the
# larger $n$ must be (Topic 4, eq. (4.6)). When in doubt use a method that does
# not rely on the approximation, such as a [permutation test](../../../glossary.md#permutation-test) or [bootstrap](../../../glossary.md#bootstrap)
# (Topics 5 and 7).
#
# ## Problem 3: Reading p-value histograms
#
# Three analyses each produced 10,000 p-values. One has no real effects, one has
# 20% real effects, and one uses a broken test. Look first:
#
# **What this cell does.** Generates p-values from three analyses of 10,000
# tests each: A with every [null hypothesis](../../../glossary.md#null-and-alternative-hypothesis) true; B with 20% real effects; C
# with a test that assumes the null SD is 1 when it is really 1.3. Plots their
# histograms against the flat line expected for true nulls (500 per bin).
# **Output:** a three-panel figure.

# %%
pA = rng.uniform(size=10_000)
pB = 2 * st.norm.sf(np.abs(np.r_[rng.normal(0, 1, 8000), rng.normal(3, 1, 2000)]))
pC = 2 * st.norm.sf(np.abs(rng.normal(0, 1.3, 10_000)))      # the null SD is really 1.3, not 1
fig, ax = plt.subplots(1, 3, figsize=(12, 3), sharey=True)
for a, p, name in zip(ax, [pA, pB, pC], "ABC"):
    a.hist(p, bins=20, color=COLORS["blue"]); a.axhline(500, color="black", ls="--")
    a.set_title(f"analysis {name}"); a.set_xlabel("p-value")
show(fig, "three_histograms")

# %% [markdown]
# **Your task.** For each analysis compute the fraction of p-values below 0.05
# and an [estimate](../../../glossary.md#estimate) of the fraction of true nulls,
# $\hat\pi_0 = \#\{p > 0.5\} / (0.5 \times 10{,}000)$ (the height of the flat
# part; Topic 8, eq. (8.9)).
#
# **What you should see.** A: about 5% below 0.05 and $\hat\pi_0 \approx 1$. B:
# about 20% extra discoveries and $\hat\pi_0 \approx 0.8$. C: too many small
# p-values *and* a deficit near 1: a hill, not flat plus a spike.

# %%
with exercise():
    rows = []
    for name, p in [("A", pA), ("B", pB), ("C", pC)]:
        rows.append({"analysis": name, "fraction p < 0.05": np.mean(p < ___),
                     "pi0 estimate": np.mean(p > 0.5) / ___})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for name, p in [("A", pA), ("B", pB), ("C", pC)]:
#     rows.append({"analysis": name, "fraction p < 0.05": np.mean(p < 0.05),
#                  "pi0 estimate": np.mean(p > 0.5) / 0.5})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** A is all null: flat. B has real signal: a spike on a flat
# floor whose height gives $\hat\pi_0 \approx 0.8$. C looks like "lots of
# discoveries" but the whole histogram slopes: the test's null distribution is
# wrong (its SE is too small, as in problem 1 or in [pseudoreplication](../../../glossary.md#pseudoreplication)). The
# shape, not the number of small p-values, tells these apart.
#
# ## What to take away
#
# 1. A distribution is **which values and how often**; each shape has a
#    mechanism.
# 2. **Normal**: averages. **Binomial**: successes out of $n$. **Poisson**:
#    counts with variance = mean. **Negative binomial**: real counts, variance
#    $\mu + \phi\mu^2$.
# 3. Under a true null, valid **p-values are uniform**: check the histogram.
# 4. The **t distribution** widens intervals when $\sigma$ is estimated from few
#    data.
# 5. Multiplicative, skewed quantities belong on the **log scale**.
#
# **Next:** [F4 Estimates and standard errors](F4_estimates_and_standard_errors.ipynb).
