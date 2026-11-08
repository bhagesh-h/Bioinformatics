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
# # Module 04: Probability models and sampling distributions
#
# **Curriculum link:** `stats.md` -> Topic 4, equations (4.1)-(4.12)
# ([Topic 4](../../../stats.md#topic-4-probability-models-and-sampling-distributions))
# **Assumes:** `F2`-`F4`, `03`.
#
# **Next:** [Module 05 Estimation and intervals](05_estimation_and_intervals.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 03 looked at data and saw patterns that need explaining: two
# measurements of the same mouse that move together, cells whose spread
# splits into a donor part and a cell part, counts that vary far more than a
# [Poisson](../../../glossary.md#poisson-distribution) allows. This module gives the probability rules behind each of
# those, and ends with the idea that turns a probability model into an
# estimate with a standard error: the **likelihood**. Module 05 builds on it.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [variance](../../../glossary.md#variance) algebra and why pairing works, eqs. (4.1)-(4.3) | a paired-measurement simulator for the library |
# | the law of total variance, eq. (4.4) | splitting variance into within and between parts |
# | how fast the [CLT](../../../glossary.md#central-limit-theorem) works, eqs. (4.5)-(4.6) | the largest gap between two CDFs |
# | [NB](../../../glossary.md#negative-binomial-distribution) as a gamma-Poisson mixture, eqs. (4.7)-(4.9) | reusing the F3 `NegativeBinomial` class |
# | [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood), score, Fisher information, eqs. (4.10)-(4.11) | maximising a function numerically (`scipy.optimize`) |
# | the +1 in [permutation](../../../glossary.md#permutation-test) [p-values](../../../glossary.md#p-value), eq. (4.12) | reusing `testing.permutation_test` |

# %% [markdown]
# ## 0. Setup
#
# One new import: `scipy.optimize` holds tools that find the maximum or
# minimum of a function.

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
from scipy import optimize          # scipy.optimize: find the maximum of a function
import course                       # course helpers: course.show(), course.check()
from course import ___, exercise    # the blank and the problem wrapper
from biostat import describe, distributions, plots, simulate, testing   # course library

course.setup("04_probability_and_sampling")
rng = np.random.default_rng(4)

# %% [markdown]
# ## 1. Variance algebra: why pairing works
#
# The first pattern: measuring the same mouse twice gives two numbers that
# move together. That is good news, and the variance rule of F2 says why. For
# any two quantities $X$, $Y$ and constants $a$, $b$ (eqs. (4.1)-(4.3)):
#
# $$\operatorname{Var}(aX + bY) = a^2\operatorname{Var}(X) + b^2\operatorname{Var}(Y) + 2ab\operatorname{Cov}(X,Y), \qquad \operatorname{Var}(Y_{\text{post}} - Y_{\text{pre}}) = 2\sigma^2(1 - r)$$
#
# The second formula takes $a = 1$, $b = -1$: each mouse is measured before
# and after, with SD $\sigma$ each time and
# [correlation](../../../glossary.md#correlation) $r$ between its two
# measurements. The [covariance](../../../glossary.md#covariance) term is subtracted, so the more the two
# measurements share, the less the difference varies.
#
# To simulate measurements with a chosen correlation $r$, give each mouse a
# stable level with variance $r\sigma^2$ and each measurement its own noise
# with variance $(1 - r)\sigma^2$. Both measurements then have variance
# $\sigma^2$, and the share they have in common is $r$. Paired data come back
# in Topic 7 (the paired [t-test](../../../glossary.md#t-test)), so the simulator goes into the library.

# %%
# Saved in the course library as biostat/simulate.py
def paired_measurements(n, sigma, correlation, rng, mean_before=0.0, effect=0.0):
    """Two measurements per unit (before, after), each with SD sigma and the
    given correlation between them; `after` is shifted by `effect`.

    Each unit has a stable level (variance r sigma^2) shared by both
    measurements, plus its own noise (variance (1 - r) sigma^2) each time.
    """
    level = rng.normal(0, np.sqrt(correlation) * sigma, n)
    before = mean_before + level + rng.normal(0, np.sqrt(1 - correlation) * sigma, n)
    after = mean_before + effect + level + rng.normal(0, np.sqrt(1 - correlation) * sigma, n)
    return before, after

# %%
rows = []
for r in [0.0, 0.3, 0.6, 0.9]:
    before, after = paired_measurements(100_000, sigma=2.0, correlation=r, rng=rng)
    rows.append({"r": r, "observed corr": np.corrcoef(before, after)[0, 1],
                 "Var(after - before)": np.var(after - before), "2 sigma^2 (1 - r)": 2 * 4 * (1 - r)})
pairing = pd.DataFrame(rows)
course.show_table(pairing)

fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(pairing["r"], pairing["Var(after - before)"], "o", color=plots.PALETTE["red"],
        markersize=9, label="simulated")
r_grid = np.linspace(0, 1, 50)
ax.plot(r_grid, 8 * (1 - r_grid), color=plots.PALETTE["blue"], label="2 sigma^2 (1 - r)")
ax.axhline(8, color=plots.PALETTE["grey"], linestyle="--", label="two independent groups")
ax.set_xlabel("within-mouse correlation r")
ax.set_ylabel("variance of the difference")
ax.set_title("Pairing removes the shared mouse level")
ax.legend()
course.show(fig, "pairing")

# %% [markdown]
# **What you see.** At $r = 0.9$ the difference has one fifth of the variance
# of a comparison between independent groups: pairing cancels the part of the
# variation each mouse carries into both measurements.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("4.1", "4.3")

# %% [markdown]
# ## 2. The law of total variance
#
# The second pattern: cells from several donors have a spread that is partly
# "which donor" and partly "which cell". The law of total variance splits any
# variance into exactly those two parts (eq. (4.4)):
#
# $$\operatorname{Var}(Y) = \underbrace{\mathbb{E}\big[\operatorname{Var}(Y \mid Z)\big]}_{\text{within-group}} + \underbrace{\operatorname{Var}\big(\mathbb{E}[Y \mid Z]\big)}_{\text{between-group}}$$
#
# where $Z$ is the grouping (the donor), $\operatorname{Var}(Y \mid Z)$ the
# variance inside one group and $\mathbb{E}[Y \mid Z]$ the group mean. In
# words: total spread = average spread inside the groups + spread of the group
# means. A small library function computes the two parts from data; mixed
# models (Topic 14) and [batch effects](../../../glossary.md#batch-effect) (Topic 19) use the same split.

# %%
# Saved in the course library as biostat/describe.py
def variance_parts(values, groups):
    """Split the variance of `values` into within-group and between-group
    parts (eq. (4.4)). Uses divide-by-n variances so the parts add up exactly
    when every group has the same size."""
    table = pd.DataFrame({"value": values, "group": groups})
    by_group = table.groupby("group")["value"]
    within = np.mean(by_group.var(ddof=0))
    between = np.var(by_group.mean())
    return {"within": within, "between": between, "sum": within + between,
            "total": np.var(table["value"])}

# %% [markdown]
# Fifty donors with 400 cells each, from the F2 simulator: between-donor SD
# 1.5, within-donor SD 1.

# %%
values, donor = simulate.clustered_sample(50, 400, sd_between=1.5, sd_within=1.0, rng=rng)
parts = variance_parts(values, donor)
course.show_table(pd.DataFrame({"part": list(parts), "value": list(parts.values())}))

donor_summary = pd.DataFrame({"value": values, "donor": donor}).groupby("donor")["value"].agg(["mean", "std"])
donor_summary = donor_summary.sort_values("mean")
fig, ax = plt.subplots()
ax.errorbar(range(50), donor_summary["mean"], yerr=donor_summary["std"], fmt="o",
            color=plots.PALETTE["blue"], markersize=3, alpha=0.7)
ax.set_xlabel("donor (sorted by mean)")
ax.set_ylabel("cell values: mean +/- SD")
ax.set_title("Between-donor spread (dots) + within-donor spread (bars)")
course.show(fig, "total_variance")

# %% [markdown]
# **What you see.** The within part is close to the true $1^2 = 1$ and the
# between part close to the true $1.5^2 = 2.25$ (with only 50 donors it is
# itself an estimate, so it can miss by half a unit or so), and the two parts add up
# exactly to the total. Every variance component in a
# [mixed model](../../../glossary.md#mixed-model) (Topic 14), and the NB
# variance in Section 4, is this identity.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("4.4")

# %% [markdown]
# ## 3. How fast does the CLT work?
#
# F4 showed that averages become normal; Problem 2 of F3 showed it can be
# slow. How slow can be bounded (eqs. (4.5)-(4.6)):
#
# $$\sqrt{n}\,\frac{\bar{Y}_n - \mu}{\sigma} \stackrel{d}{\to} \mathcal{N}(0,1), \qquad \sup_t \Big|\Pr\Big(\tfrac{\sqrt n(\bar Y_n - \mu)}{\sigma} \le t\Big) - \Phi(t)\Big| \le \frac{C\,\mathbb{E}|Y - \mu|^3}{\sigma^3\sqrt{n}}$$
#
# where $\Phi$ is the
# [standard normal](../../../glossary.md#standard-normal-and-z-score) CDF and
# $C < 0.4748$ (the Berry-Esseen bound). The largest gap between the real CDF
# of a standardised mean and $\Phi$ shrinks like $1/\sqrt n$, and it is larger
# for more [skewed](../../../glossary.md#skewness) data ($\mathbb{E}|Y - \mu|^3$ grows with skew).
#
# The function below measures that largest gap from simulated averages,
# using the ECDF from Module 03.

# %%
def largest_gap_to_normal(averages):
    """Largest distance between the ECDF of standardised averages and Phi."""
    standardised = (averages - np.mean(averages)) / np.std(averages)
    sorted_values, fractions = describe.ecdf(standardised)
    return np.max(np.abs(fractions - stats.norm.cdf(sorted_values)))


sizes = [2, 5, 10, 30, 100]
fig, ax = plt.subplots(figsize=(6.5, 3.4))
for name, source, colour in [("exponential (skew 2)", distributions.Exponential(1), "blue"),
                             ("log-normal (skew 6)", distributions.LogNormal(1, 1), "red")]:
    gaps = [largest_gap_to_normal(np.mean(simulate.many_samples(source, n, 20_000, rng), axis=1))
            for n in sizes]
    ax.plot(sizes, gaps, "o-", color=plots.PALETTE[colour], label=name)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("n averaged")
ax.set_ylabel("largest CDF gap to normal")
ax.set_title("Skewed sources need a larger n")
ax.legend()
course.show(fig, "berry_esseen")

# %% [markdown]
# **What you see.** Both gaps shrink roughly like $1/\sqrt n$ (a straight line
# on log-log axes), but the
# [log-normal](../../../glossary.md#log-normal-distribution) line sits well
# above: low-count genes and rare taxa need more data before normal
# approximations hold.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("4.5", "4.6")

# %% [markdown]
# ## 4. The negative binomial as a gamma-Poisson mixture
#
# The third pattern: counts that vary more than a Poisson allows. F3 built the
# `NegativeBinomial` class by drawing a gamma-distributed rate for each sample
# and then a Poisson count. Now we can see why that gives the NB variance
# (eqs. (4.7)-(4.9)):
#
# $$\Pr(Y = y) = \frac{\lambda^y e^{-\lambda}}{y!}, \qquad Y \mid \Lambda \sim \text{Poisson}(\Lambda),\ \Lambda \sim \text{Gamma}(1/\phi,\ \mu\phi) \ \Rightarrow\ \mathbb{E}[Y] = \mu,\ \operatorname{Var}(Y) = \mu + \phi\mu^2$$
#
# where $\lambda$ is a Poisson rate, $\Lambda$ each sample's own random rate
# with mean $\mu$ and variance $\phi\mu^2$, and $\phi$ the
# [dispersion](../../../glossary.md#dispersion). The law of total variance
# (Section 2) with "rate" as the grouping gives the result in one line:
# $\operatorname{Var}(Y) = \mathbb{E}[\operatorname{Var}(Y \mid \Lambda)] + \operatorname{Var}(\mathbb{E}[Y \mid \Lambda]) = \mathbb{E}[\Lambda] + \operatorname{Var}(\Lambda) = \mu + \phi\mu^2$.
#
# The class's own `plot` method draws the simulation against the NB formula;
# we add the Poisson with the same mean.

# %%
nb_model = distributions.NegativeBinomial(mu=20, phi=0.3)
draws = nb_model.sample(200_000, rng)
count_grid = np.arange(0, 80)

fig, ax = plt.subplots()
nb_model.plot(ax, rng, values=count_grid, color=plots.PALETTE["grey"])
ax.plot(count_grid, distributions.Poisson(20).formula(count_grid), color=plots.PALETTE["blue"],
        linewidth=2, linestyle="--", label="Poisson, same mean")
ax.set_xlabel("count")
ax.set_title(f"variance: simulated {np.var(draws):.0f}, formula {nb_model.variance():.0f}, Poisson 20")
ax.legend(fontsize=8)
course.show(fig, "gamma_poisson")

# %% [markdown]
# **What you see.** The simulation matches the NB formula, and it is far
# wider than a Poisson of the same mean, with many more zeros.

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("4.7", "4.9")

# %% [markdown]
# ## 5. Likelihood and Fisher information give the standard error
#
# The three models above describe data. To *learn* from data we turn a model
# around: instead of asking "how likely are these data, for this parameter?",
# we ask "which parameter makes these data most likely?". The
# **log-likelihood** $\ell(\theta)$ is the log of the probability of the data,
# seen as a function of the parameter $\theta$. Its maximum is the **maximum
# likelihood estimate** (MLE) $\hat\theta$, and its curvature at the maximum
# gives the standard error (eqs. (4.10)-(4.11)):
#
# $$U(\theta) = \frac{\partial \ell}{\partial\theta}, \qquad \mathcal{I}(\theta) = -\mathbb{E}\!\left[\frac{\partial^2 \ell}{\partial\theta^2}\right], \qquad \widehat{\operatorname{Var}}(\hat\theta) \approx \mathcal{I}(\hat\theta)^{-1}$$
#
# where $U$ is the slope of $\ell$ (the "score", zero at the maximum) and
# $\mathcal I$ the **Fisher information**, minus the expected second
# derivative: a sharply peaked likelihood carries a lot of information and
# gives a small SE. For $n$ Poisson counts, $\hat\lambda = \bar y$ and
# $\mathcal I(\lambda) = n/\lambda$.
#
# The library function below does this for any one-parameter model.
# `optimize.minimize_scalar(f, bounds=..., method="bounded")` finds the
# minimum of `f` between two bounds; minimising $-\ell$ maximises $\ell$. The
# second derivative is estimated from three nearby points, the
# **finite-difference** formula
# $\ell''(\theta) \approx [\ell(\theta + h) - 2\ell(\theta) + \ell(\theta - h)]/h^2$,
# and the SE is $1/\sqrt{-\ell''(\hat\theta)}$ (the "observed information").
# Module 47 and many models later use this function.

# %%
# Saved in the course library as biostat/models.py
from scipy import optimize


def maximum_likelihood(log_likelihood, bounds, step=1e-4):
    """Maximise a one-parameter log-likelihood between `bounds`.

    Returns the estimate, its standard error from the curvature at the
    maximum (1 / sqrt(observed information)), and the maximum value.
    """
    result = optimize.minimize_scalar(lambda theta: -log_likelihood(theta),
                                      bounds=bounds, method="bounded")
    estimate = result.x
    curvature = (log_likelihood(estimate + step) - 2 * log_likelihood(estimate)
                 + log_likelihood(estimate - step)) / step ** 2
    return {"estimate": estimate, "se": 1 / np.sqrt(-curvature),
            "max_log_likelihood": log_likelihood(estimate)}

# %% [markdown]
# Thirty Poisson counts with true mean 4. The log-likelihood is a sum of
# log-probabilities, `stats.poisson.logpmf`. We compare the numerical answer
# with the formulas, and the SE with the spread of $\hat\lambda$ over 5,000
# repeat experiments.

# %%
counts = distributions.Poisson(4.0).sample(30, rng)


def poisson_log_likelihood(rate):
    return np.sum(stats.poisson.logpmf(counts, rate))


fit = maximum_likelihood(poisson_log_likelihood, bounds=(0.1, 20))
repeat_means = np.mean(simulate.many_samples(distributions.Poisson(4.0), 30, 5000, rng), axis=1)
course.show_table(pd.DataFrame({
    "quantity": ["MLE (numerical)", "sample mean (formula)",
                 "SE from the curvature", "SE from Fisher information sqrt(lambda/n)",
                 "SD over 5000 repeats"],
    "value": [fit["estimate"], np.mean(counts), fit["se"], np.sqrt(fit["estimate"] / 30),
              np.std(repeat_means)],
}), digits=4)

rate_grid = np.linspace(2, 7, 200)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(rate_grid, [poisson_log_likelihood(rate) for rate in rate_grid], color=plots.PALETTE["blue"],
        linewidth=2)
ax.axvline(fit["estimate"], color=plots.PALETTE["red"], linestyle="--", label=f"MLE {fit['estimate']:.2f}")
ax.axvspan(fit["estimate"] - 1.96 * fit["se"], fit["estimate"] + 1.96 * fit["se"],
           color=plots.PALETTE["red"], alpha=0.1, label="MLE +/- 1.96 SE")
ax.set_xlabel("lambda")
ax.set_ylabel("log-likelihood")
ax.set_title("A sharper peak means more information and a smaller SE")
ax.legend()
course.show(fig, "likelihood")

# %% [markdown]
# **What you see.** The numerical maximum equals $\bar y$, and the SE from
# the curvature matches both the formula and the spread over repeat
# experiments. Every [GLM](../../../glossary.md#generalised-linear-model)
# [standard error](../../../glossary.md#standard-error) in this course comes
# from this curvature (Topic 13).

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("4.10", "4.11")

# %% [markdown]
# ## 6. Permutation p-values and the +1
#
# Likelihood gives SEs from a model. The permutation test of F5 gives
# p-values with almost no model, and it had one detail worth checking: the
# +1 (eq. (4.12)):
#
# $$\hat{p} = \frac{1 + \sum_{b=1}^{B}\mathbb{1}\{T(\pi_b(\mathbf{y})) \ge T_{\text{obs}}\}}{B + 1}$$
#
# where $B$ is the number of random permutations $\pi_b$ of the labels, $T$ the
# [test statistic](../../../glossary.md#test-statistic) and $T_{\text{obs}}$
# its observed value. The +1 counts the observed arrangement itself as one of
# the permutations.
#
# Is the +1 only cosmetic? `testing.permutation_test` from F5 returns the
# observed difference and all shuffled differences, so from one call we can
# compute the p-value both ways. We do it for 10,000 null datasets with only
# $B = 100$ shuffles each, where the difference is easiest to see.

# %%
with_plus_one = 0
without_plus_one = 0
for _ in range(10_000):
    result = testing.permutation_test(rng.normal(0, 1, 8), rng.normal(0, 1, 8), rng, n_permutations=100)
    as_extreme = np.sum(np.abs(result["null"]) >= abs(result["observed"]))
    with_plus_one += result["p_value"] <= 0.05
    without_plus_one += as_extreme / 100 <= 0.05

plus_one = pd.DataFrame({"formula": ["(1 + count) / (B + 1)", "count / B"],
                         "P(p <= 0.05) under the null": [with_plus_one / 10_000, without_plus_one / 10_000]})
course.show_table(plus_one)

fig, ax = plt.subplots(figsize=(5.5, 3.2))
ax.bar(plus_one["formula"], plus_one["P(p <= 0.05) under the null"],
       color=[plots.PALETTE["blue"], plots.PALETTE["red"]])
ax.axhline(0.05, linestyle="--", color="black")
ax.set_ylabel("P(p <= 0.05) with no effect")
ax.set_title("The +1 keeps the test valid")
course.show(fig, "plus_one")

# %% [markdown]
# **What you see.** With the +1 the error rate is about 5% (in theory
# exactly 5/101 = 0.0495; the simulation adds a little noise); without it,
# about 6% (6/101). Under the null the observed arrangement is just one of $B + 1$
# equally likely ones, so its rank among them is [uniform](../../../glossary.md#uniform-distribution): the +1 version
# rejects when at most 4 of the 100 shuffles are as extreme (5 of 101
# arrangements), the naive version also when 5 are (6 of 101). The naive
# formula is anti-conservative, and it can return $p = 0$, which no finite
# number of shuffles can justify.
#
# [Module 05](05_estimation_and_intervals.ipynb) builds on Section 5: once a
# model gives an estimate and an SE, how do we report an effect and its
# uncertainty well?
#
# # Problems

# %%
# Watch the equations of this section move (videos in animations/rendered/equations/).
course.show_equations("4.12")

# %% [markdown]
# ## Problem 1: How much does pairing buy?
#
# **Your task.** With $\sigma = 2$ and $n = 10$ mice, compute the SE of the
# treatment effect for two independent groups of 10 ($\sqrt{2\sigma^2/10}$)
# and for 10 paired mice ($\sqrt{2\sigma^2(1-r)/10}$) at $r = 0.7$.
#
# **What you should see.** 0.89 versus 0.49: pairing needs about 30% of the
# mice for the same precision (Topic 9, eq. (9.5)).

# %%
with exercise():
    sigma = 2.0
    n = 10
    r = 0.7
    se_independent = np.sqrt(2 * sigma ** 2 / n)
    se_paired = np.sqrt(2 * sigma ** 2 * (1 - ___) / ___)
    print(f"independent groups: SE {se_independent:.2f};  paired: SE {se_paired:.2f};  "
          f"ratio of variances {(se_paired / se_independent) ** 2:.2f}")
## SOLUTION (uncomment to check)
# sigma = 2.0
# n = 10
# r = 0.7
# se_independent = np.sqrt(2 * sigma ** 2 / n)
# se_paired = np.sqrt(2 * sigma ** 2 * (1 - r) / n)
# print(f"independent groups: SE {se_independent:.2f};  paired: SE {se_paired:.2f};  "
#       f"ratio of variances {(se_paired / se_independent) ** 2:.2f}")

# %% [markdown]
# **Explanation.** The variance ratio is $1 - r = 0.3$. The same logic is why
# blocking by donor or batch is so powerful.

# %% [markdown]
# ## Problem 2: Maximum likelihood for a proportion
#
# Twelve of 50 patients respond. For a [binomial](../../../glossary.md#binomial-distribution) proportion the MLE is
# $\hat\pi = k/n$ and the Fisher information is $\mathcal I(\pi) = n/[\pi(1-\pi)]$.
#
# **Your task.** Write the binomial log-likelihood with
# `stats.binom.logpmf(12, 50, p)`, fit it with `maximum_likelihood` between
# 0.01 and 0.99, and compare its SE with $\sqrt{\hat\pi(1-\hat\pi)/n}$.
#
# **What you should see.** Estimate 0.24 and both SEs about 0.060.

# %%
with exercise():
    def binomial_log_likelihood(p):
        return stats.binom.logpmf(12, 50, ___)

    proportion_fit = maximum_likelihood(binomial_log_likelihood, bounds=(___, 0.99))
    estimate = proportion_fit["estimate"]
    print(f"MLE {estimate:.3f};  SE from curvature {proportion_fit['se']:.4f};  "
          f"formula {np.sqrt(estimate * (1 - estimate) / 50):.4f}")
## SOLUTION (uncomment to check)
# def binomial_log_likelihood(p):
#     return stats.binom.logpmf(12, 50, p)
#
# proportion_fit = maximum_likelihood(binomial_log_likelihood, bounds=(0.01, 0.99))
# estimate = proportion_fit["estimate"]
# print(f"MLE {estimate:.3f};  SE from curvature {proportion_fit['se']:.4f};  "
#       f"formula {np.sqrt(estimate * (1 - estimate) / 50):.4f}")

# %% [markdown]
# **Explanation.** $1/\sqrt{\mathcal I}$ is the SE the logistic-regression
# and Wald machinery uses (Topic 13). The same function fitted a Poisson rate
# and a proportion: only the log-likelihood changed.

# %% [markdown]
# ## What to take away
#
# 1. $\operatorname{Var}(\text{difference}) = 2\sigma^2(1 - r)$: pairing and
#    blocking cancel shared variation.
# 2. Total variance = within + between (eq. (4.4)): the backbone of mixed
#    models and of the NB.
# 3. The CLT's error shrinks like $1/\sqrt n$ and grows with skew.
# 4. NB = Poisson with a gamma-distributed rate: $\mu + \phi\mu^2$.
# 5. The maximum of the log-likelihood is the estimate; its curvature gives
#    the SE.
# 6. Permutation p-values need the +1.
#
# **Next:** [Module 05](05_estimation_and_intervals.ipynb).
