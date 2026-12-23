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
# # Module 05: Estimation, effect sizes, and confidence intervals
#
# **Curriculum link:** Topic 5, equations (5.1)-(5.15)
# ([Topic 5](../../../docs/topics/topic-5-estimation-effect-sizes-and-confidence-intervals.md))
# **Assumes:** `04`, `F4`, `F5`.
# **Reading order:** step 13 of 74, about 105 minutes.
#
# **Next:** [Module 06 Hypothesis tests and p-values](06_hypothesis_tests_and_pvalues.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 04 ended with the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md): a model gives an estimate, and the
# curvature of the likelihood gives its [standard error](../../../docs/terms/standard-error.md). This module is about
# what to report. Which estimate is "best"? How should an effect be put on a
# scale people can compare? How do you get an interval when there is no
# formula, or when the formula's assumptions fail? And how do you show that
# two things are *the same*, which a non-significant test never does?

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | bias-variance trade-off and [MSE](../../../docs/terms/mean-squared-error.md), eq. (5.1) | |
# | CI coverage and the CI/test duality, eqs. (5.3)-(5.4) | a p-value function |
# | [effect sizes](../../../docs/terms/effect-size.md): Cohen's d, Hedges' g, eqs. (5.5)-(5.6) | `scipy.special.gamma` |
# | [odds ratios](../../../docs/terms/logistic-regression-and-odds-ratio.md) and the delta method, eqs. (5.7)-(5.10) | a 2 x 2 table function returning an `Interval` |
# | [bootstrap](../../../docs/terms/bootstrap.md) intervals; resample the unit, eqs. (5.12)-(5.13) | a cluster bootstrap for the library |
# | robust (sandwich) SEs, eq. (5.14); equivalence (TOST), eq. (5.15) | the sandwich formula with matrices, checked against statsmodels |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy.stats: distributions and tests
from scipy import special                # scipy.special: the gamma function
import statsmodels.formula.api as smf    # statsmodels: fit models from formulas
import course                            # course helpers: course.show(), course.check()
from biostat import distributions, estimation, plots, simulate   # course library

course.setup("05_estimation_and_intervals")
rng = np.random.default_rng(5)

# %% [markdown]
# ## 1. Bias, variance and mean squared error
#
# F4 asked whether an estimator is unbiased. That is not the whole story: an
# estimator can be right on average and still be far off in any one
# experiment. The **mean squared error** (MSE) counts both kinds of error
# (eq. (5.1)):
#
# $$\mathrm{MSE}(\hat\theta) = \mathbb{E}\big[(\hat\theta - \theta)^2\big] = \big(\mathbb{E}[\hat\theta] - \theta\big)^2 + \operatorname{Var}(\hat\theta)$$
#
# where $\hat\theta$ is an [estimator](../../../docs/terms/estimator.md) of
# $\theta$; the first term is the squared [bias](../../../docs/terms/bias.md),
# the second the [variance](../../../docs/terms/variance.md). A slightly biased
# estimator with much smaller variance can have a smaller MSE. Every
# [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md) method in
# the course (limma, DESeq2's [fold changes](../../../docs/terms/fold-change-and-log-fold-change.md), [ridge regression](../../../docs/terms/lasso-and-ridge-regression.md)) uses this.
#
# A test case: estimate a true mean of 1 from 5 values with SD 3, using the
# sample mean multiplied by a weight $w$ between 0 and 1. $w = 1$ is the
# ordinary, unbiased mean; smaller $w$ pulls the estimate towards 0.

# %%
def bias_variance_mse(estimates, truth):
    """Squared bias, variance and MSE of an array of repeated estimates."""
    bias_squared = (np.mean(estimates) - truth) ** 2
    variance = np.var(estimates)
    return bias_squared, variance, bias_squared + variance

sample_means = np.mean(simulate.many_samples(distributions.Normal(1.0, 3.0), 5, 50_000, rng), axis=1)
weights = np.linspace(0, 1, 41)
results = np.array([bias_variance_mse(w * sample_means, truth=1.0) for w in weights])
best_weight = weights[np.argmin(results[:, 2])]

fig, ax = plt.subplots()
ax.plot(weights, results[:, 0], color=plots.PALETTE["orange"], label="bias^2")
ax.plot(weights, results[:, 1], color=plots.PALETTE["blue"], label="variance")
ax.plot(weights, results[:, 2], color=plots.PALETTE["red"], linewidth=2.5, label="MSE = bias^2 + variance")
ax.axvline(best_weight, color="black", linestyle=":")
ax.text(best_weight + 0.02, np.max(results[:, 1]) * 0.8, f"best w = {best_weight:.2f}")
ax.set_xlabel("shrinkage weight w (1 = plain sample mean)")
ax.set_ylabel("value")
ax.set_title("Accepting a little bias can remove a lot of variance")
ax.legend()
course.show(fig, "bias_variance")

# %% [markdown]
# **What you see.** The unbiased sample mean ($w = 1$) is not the best:
# shrinking towards 0 by about 40% gives a lower MSE here, because the data
# are so noisy. With more data the best $w$ moves towards 1. (In real data we
# do not know the truth, so shrinkage methods estimate how much to shrink;
# Topic 33.)

# %% [markdown]
# ## 2. The CI/test duality
#
# F5 built intervals and p-values as two separate tools. They are the same
# tool. A [confidence interval](../../../docs/terms/confidence-interval.md) is the set of null values a test would not
# reject (eqs. (5.3)-(5.4)):
#
# $$\bar{Y} \pm t_{1-\alpha/2,\,n-1}\cdot \frac{s}{\sqrt{n}}, \qquad \mathrm{CI}_{1-\alpha} = \{\theta_0 : p(\theta_0) > \alpha\}$$
#
# where $p(\theta_0)$ is the [p-value](../../../docs/terms/p-value.md) of the
# test of $H_0: \theta = \theta_0$ and $\alpha$ the
# [significance level](../../../docs/terms/significance-level.md).
#
# To see it, compute the one-sample [t-test](../../../docs/terms/t-test.md) p-value (`stats.ttest_1samp`) for
# every candidate $\theta_0$ on a grid. The curve of p against $\theta_0$ is
# called the **p-value function**; it crosses 0.05 exactly at the ends of the
# 95% CI, which `estimation.t_interval` from F5 gives directly.

# %%
sample = distributions.Normal(10, 2).sample(12, rng)
null_values = np.linspace(7, 13, 400)
p_function = np.array([stats.ttest_1samp(sample, null).pvalue for null in null_values])
not_rejected = null_values[p_function > 0.05]
interval = estimation.t_interval(sample)

print(f"t-interval:           ({interval.low:.3f}, {interval.high:.3f})")
print(f"values with p > 0.05: ({not_rejected.min():.3f}, {not_rejected.max():.3f})")

fig, ax = plt.subplots(figsize=(7, 3.4))
ax.plot(null_values, p_function, color=plots.PALETTE["blue"], linewidth=2)
ax.axhline(0.05, color=plots.PALETTE["red"], linestyle="--")
ax.axvspan(interval.low, interval.high, color=plots.PALETTE["red"], alpha=0.1)
ax.set_xlabel("null value theta_0")
ax.set_ylabel("p-value")
ax.set_title("The 95% CI is where p > 0.05")
course.show(fig, "p_value_function")

# %% [markdown]
# **What you see.** The two intervals agree (up to the grid). A CI carries
# strictly more information than one p-value: it is the p-value for every
# null at once.

# %% [markdown]
# ## 3. Standardised effect sizes
#
# A difference of 2 units means little until you know the units. To compare
# effects across studies and assays, they are often divided by the SD, giving
# a standardised effect size (eqs. (5.5)-(5.6)):
#
# $$d = \frac{\bar{y}_1 - \bar{y}_2}{s_p}, \quad s_p^2 = \frac{(n_1 - 1)s_1^2 + (n_2 - 1)s_2^2}{n_1 + n_2 - 2}, \qquad g = J(\nu)\,d, \quad J(\nu) = \frac{\Gamma(\nu/2)}{\sqrt{\nu/2}\;\Gamma\big((\nu-1)/2\big)}$$
#
# where $d$ is Cohen's d, $s_p$ the pooled SD, $\nu = n_1 + n_2 - 2$ the
# [degrees of freedom](../../../docs/terms/degrees-of-freedom.md), $\Gamma$ the gamma function (`special.gamma`) and $g$
# Hedges' bias-corrected effect size (Hedges 1981). Both go into the library.

# %%
# Saved in the course library as biostat/estimation.py
from scipy import special

def hedges_j(degrees_of_freedom):
    """Small-sample correction factor J(nu) of eq. (5.6)."""
    nu = degrees_of_freedom
    return special.gamma(nu / 2) / (np.sqrt(nu / 2) * special.gamma((nu - 1) / 2))

def standardised_effect(group_1, group_2):
    """Cohen's d and Hedges' g for group_1 minus group_2 (eqs. (5.5)-(5.6))."""
    group_1 = np.asarray(group_1, dtype=float)
    group_2 = np.asarray(group_2, dtype=float)
    n_1, n_2 = len(group_1), len(group_2)
    nu = n_1 + n_2 - 2
    pooled_sd = np.sqrt(((n_1 - 1) * np.var(group_1, ddof=1) + (n_2 - 1) * np.var(group_2, ddof=1)) / nu)
    d = (np.mean(group_1) - np.mean(group_2)) / pooled_sd
    return {"d": d, "g": hedges_j(nu) * d}

# %% [markdown]
# How biased is $d$ in a small study? 20,000 experiments with a true
# $d = 0.8$ and 4 animals per group:

# %%
effects = pd.DataFrame([standardised_effect(rng.normal(0.8, 1, 4), rng.normal(0, 1, 4))
                        for _ in range(20_000)])
course.show_table(pd.DataFrame({"estimator": ["Cohen's d", "Hedges' g = J d"],
                                "average over 20,000 experiments": [np.mean(effects["d"]), np.mean(effects["g"])],
                                "truth": [0.8, 0.8]}))
print(f"J(6) = {hedges_j(6):.4f}")

fig, ax = plt.subplots()
plots.hist_with_lines(ax, np.clip(effects["d"], -3, 6), bins=80, color=plots.PALETTE["grey"],
                      lines={"truth 0.8": 0.8, f"mean d {np.mean(effects['d']):.2f}": np.mean(effects["d"]),
                             f"mean g {np.mean(effects['g']):.2f}": np.mean(effects["g"])},
                      title="Small samples overstate d; Hedges' J corrects it",
                      xlabel="estimated effect size (n = 4 per group)", ylabel="experiments")
course.show(fig, "hedges")

# %% [markdown]
# **What you see.** With 4 per group $d$ averages about 0.92 (theory:
# $0.8/J(6) = 0.92$), overstating the truth by about 15%; $g$ averages 0.8. Notice also the enormous spread: with
# $n = 4$ any single $d$ is very uncertain. Always report the raw difference
# too.

# %% [markdown]
# ### Example 1: Hedges' J for different sample sizes
#
# **Goal.** Compute $J(\nu)$ with `hedges_j` and with the approximation
# $1 - 3/(4\nu - 1)$ for $n$ = 3, 5, 10, 30 per group ($\nu = 2n - 2$).

# %%
rows = []
for n in [3, 5, 10, 30]:
    nu = 2 * n - 2
    rows.append({"n per group": n, "nu": nu, "J exact": hedges_j(nu),
                 "1 - 3/(4 nu - 1)": 1 - 3 / (4 * nu - 1)})
course.show_table(pd.DataFrame(rows), digits=4)

# %% [markdown]
# **What you see.** $J$ climbs from about 0.80 to 0.99; the
# approximation is accurate throughout.
#
# **Why.** The bias of $d$ matters mostly at the tiny sample sizes
# common in biology.

# %% [markdown]
# ## 4. Ratio measures and the delta method
#
# For yes/no outcomes the natural effect is a ratio: how much more likely is
# the event in the exposed? Ratios are skewed (they cannot go below 0 but can
# be huge), so their intervals are built on the log scale. For a $2 \times 2$
# table with cells $a, b$ (exposed with and without the event) and $c, d$
# (unexposed with and without), eqs. (5.7) and (5.9):
#
# $$\widehat{\mathrm{OR}} = \frac{ad}{bc}, \quad \widehat{\operatorname{Var}}\big(\log \widehat{\mathrm{OR}}\big) = \frac{1}{a}+\frac{1}{b}+\frac{1}{c}+\frac{1}{d}; \qquad \operatorname{Var}\big(g(\hat\theta)\big) \approx \big[g'(\theta)\big]^2 \operatorname{Var}(\hat\theta)$$
#
# where OR is the odds ratio and the second formula is the **delta method**
# met in Module 02: the variance of a transformed estimate is about the slope
# squared times the variance.
#
# The library function returns an `Interval` (F5): the interval is built for
# $\log$ OR as estimate $\pm 1.96$ SE, and its ends are exponentiated. [GWAS](../../../docs/terms/gwas.md)
# (Topic 24) and [enrichment](../../../docs/terms/gene-set-and-enrichment.md) (Topic 29) report odds ratios this way.

# %%
# Saved in the course library as biostat/estimation.py
def odds_ratio(a, b, c, d, level=0.95):
    """Odds ratio of a 2 x 2 table [[a, b], [c, d]] with a log-scale interval.

    a, b: exposed with / without the event; c, d: unexposed with / without.
    Returns (Interval for the OR, SE of log OR) using eq. (5.9).
    """
    log_or = np.log((a * d) / (b * c))
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    z = stats.norm.ppf(1 - (1 - level) / 2)
    interval = Interval(float(np.exp(log_or)), float(np.exp(log_or - z * se)),
                        float(np.exp(log_or + z * se)), level)
    return interval, float(se)

# %% [markdown]
# In the library, `Interval` sits higher up in the same file. Here we give
# it its short name first, then check the delta-method SE on 20,000
# simulated studies (100 exposed with risk 0.3, 100 unexposed with risk
# 0.15).

# %%
Interval = estimation.Interval

events_exposed = rng.binomial(100, 0.3, 20_000)
events_unexposed = rng.binomial(100, 0.15, 20_000)
log_ors = np.log((events_exposed * (100 - events_unexposed)) / ((100 - events_exposed) * events_unexposed))
one_study, one_se = odds_ratio(30, 70, 15, 85)

course.show_table(pd.DataFrame({
    "quantity": ["true OR", "median estimated OR", "SD of log OR (simulated)", "delta-method SE"],
    "value": [(0.3 / 0.7) / (0.15 / 0.85), np.median(np.exp(log_ors)), np.std(log_ors), one_se]}))
print("the typical study, 30/100 vs 15/100:", one_study)

fig, axes = plt.subplots(1, 2, figsize=(11, 3.2))
axes[0].hist(np.exp(log_ors), bins=80, color=plots.PALETTE["purple"])
axes[0].set_title("OR: skewed")
axes[0].set_xlabel("estimated odds ratio")
axes[1].hist(log_ors, bins=80, color=plots.PALETTE["green"])
axes[1].set_title("log OR: symmetric, near normal")
axes[1].set_xlabel("log odds ratio")
course.show(fig, "odds_ratio")

# %% [markdown]
# **What you see.** The formula matches the simulation. The OR itself is
# [skewed](../../../docs/terms/skewness.md); its log is symmetric, which is why
# intervals are computed on the log scale. Note that the interval for the
# typical study is not symmetric around 2.43.

# %% [markdown]
# ## 5. Bootstrap intervals, and resampling the unit
#
# Odds ratios had a formula. Many statistics do not: a median, a ratio of two
# medians, the slope of a robust line. F4 met the bootstrap SE; here it gives
# an interval (Efron and Tibshirani 1986). The **percentile** interval takes
# the [quantiles](../../../docs/terms/quantile.md) of the bootstrap estimates $\hat\theta^*$; the **basic**
# interval reflects them around $\hat\theta$ (eq. (5.12)):
#
# $$\big(\hat\theta^*_{(\alpha/2)},\ \hat\theta^*_{(1-\alpha/2)}\big) \ \text{(percentile)}, \qquad \big(2\hat\theta - \hat\theta^*_{(1-\alpha/2)},\ 2\hat\theta - \hat\theta^*_{(\alpha/2)}\big) \ \text{(basic)}$$
#
# where $\hat\theta^*_{(q)}$ is the $q$ quantile of the bootstrap estimates.
#
# The bootstrap has one rule that matters more than any formula: resample the
# units that were *sampled independently*. With cells inside donors that means
# resampling whole donors, each with all its cells: a **cluster bootstrap**
# (Field and Welsh 2007) (eq. (5.13)). The library function does either: give
# it `units` and it resamples units; leave them out and it resamples single
# values.

# %%
# Saved in the course library as biostat/estimation.py
def bootstrap_interval(values, statistic, rng, units=None, n_resamples=2000, level=0.95,
                       method="percentile"):
    """Bootstrap confidence interval for statistic(values), returned as an Interval.

    units   optional: the unit (donor, mouse) of each value. If given, whole
            units are resampled with replacement (a cluster bootstrap).
    method  "percentile" or "basic" (eq. (5.12))
    """
    values = np.asarray(values, dtype=float)
    estimate = statistic(values)
    if units is None:
        groups = [np.array([v]) for v in values]
    else:
        units = np.asarray(units)
        groups = [values[units == u] for u in pd.unique(units)]
    resampled = np.zeros(n_resamples)
    for b in range(n_resamples):
        chosen = rng.integers(0, len(groups), len(groups))
        resampled[b] = statistic(np.concatenate([groups[i] for i in chosen]))
    lower_q, upper_q = np.quantile(resampled, [(1 - level) / 2, 1 - (1 - level) / 2])
    if method == "basic":
        return Interval(float(estimate), float(2 * estimate - upper_q), float(2 * estimate - lower_q), level)
    return Interval(float(estimate), float(lower_q), float(upper_q), level)

# %% [markdown]
# Five donors with 100 cells each, true mean 0. For 300 datasets we build a
# 95% bootstrap interval for the mean twice, resampling cells and resampling
# donors, and count how often each contains 0.

# %%
covered_cells = 0
covered_donors = 0
for _ in range(300):
    values, donor = simulate.clustered_sample(5, 100, 1.0, 1.0, rng)
    covered_cells += bootstrap_interval(values, np.mean, rng, n_resamples=500).contains(0)
    covered_donors += bootstrap_interval(values, np.mean, rng, units=donor, n_resamples=500).contains(0)

coverage = pd.DataFrame({"resample": ["cells", "donors"],
                         "coverage of 95% CI": [covered_cells / 300, covered_donors / 300]})
course.show_table(coverage)

fig, ax = plt.subplots(figsize=(5.5, 3.2))
ax.bar(["resample cells", "resample donors"], coverage["coverage of 95% CI"],
       color=[plots.PALETTE["red"], plots.PALETTE["blue"]])
ax.axhline(0.95, linestyle="--", color="black")
ax.set_ylim(0, 1.05)
ax.set_ylabel("coverage of the 95% interval")
ax.set_title("Resample the unit that was sampled")
course.show(fig, "boot_unit")

# %% [markdown]
# **What you see.** Resampling cells covers the truth in fewer than a
# quarter of datasets: the bootstrap faithfully reproduces
# [pseudoreplication](../../../docs/terms/pseudoreplication.md). Resampling
# donors comes much closer to 95% (with only 5 donors the percentile interval
# is still a bit narrow). Always resample the
# **[experimental unit](../../../docs/terms/unit-of-replication.md)**.

# %% [markdown]
# ## 6. Robust (sandwich) standard errors
#
# The bootstrap repairs an interval when the data are clustered. A second
# common failure is unequal noise: if the variance of the outcome differs
# across observations, the usual [least-squares](../../../docs/terms/least-squares.md) SE is wrong. The **sandwich**
# estimator replaces the single noise variance by each observation's own
# squared [residual](../../../docs/terms/residual.md) (White 1980; eq. (5.14)):
#
# $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = (\mathbf{X}^\top\mathbf{X})^{-1}\Big(\sum_i \hat e_i^2\, \mathbf{x}_i\mathbf{x}_i^\top\Big)(\mathbf{X}^\top\mathbf{X})^{-1}$$
#
# where $\mathbf X$ is the [design matrix](../../../docs/terms/design-matrix.md), $\mathbf x_i$ its row $i$ and
# $\hat e_i$ the residual of observation $i$. The two outer factors are the
# "bread" and the middle sum the "meat". The common HC3 version divides each
# $\hat e_i^2$ by $(1 - h_{ii})^2$, where $h_{ii}$ is the [leverage](../../../docs/terms/leverage-and-cooks-distance.md) of point
# $i$ (how strongly it pulls the fit); that corrects the residuals of
# high-leverage points, which are too small. Long and Ervin (2000) recommend
# HC3: in their simulations it worked well with samples as small as 25.
#
# The library function writes the formula out with matrices: `X.T` is the
# transpose, `@` matrix multiplication and `np.linalg.inv` the inverse.

# %%
# Saved in the course library as biostat/models.py
def sandwich_standard_errors(design, residuals, kind="HC3"):
    """Robust standard errors of least-squares coefficients (eq. (5.14)).

    design     the n x p design matrix X (include a column of 1s)
    residuals  the n residuals of the least-squares fit
    kind       "HC0" uses e_i^2; "HC3" uses e_i^2 / (1 - h_ii)^2
    """
    X = np.asarray(design, dtype=float)
    e = np.asarray(residuals, dtype=float)
    bread = np.linalg.inv(X.T @ X)
    leverage = np.sum((X @ bread) * X, axis=1)                  # h_ii, the diagonal of X (X'X)^-1 X'
    weights = e ** 2 if kind == "HC0" else e ** 2 / (1 - leverage) ** 2
    meat = (X * weights[:, None]).T @ X
    return np.sqrt(np.diag(bread @ meat @ bread))

# %% [markdown]
# One dataset in which the noise SD grows with $x$, fitted with statsmodels.
# Our hand-written HC3 should match statsmodels' own
# (`.fit(cov_type="HC3")`).

# %%
def heteroscedastic_data(rng, n=40):
    """y = 1 + 0.5 x with noise SD 0.2 + x^2: the noise grows with x."""
    x = rng.uniform(0, 3, n)
    return pd.DataFrame({"x": x, "y": 1 + 0.5 * x + rng.normal(0, 0.2 + x ** 2, n)})

example = heteroscedastic_data(rng)
usual_fit = smf.ols("y ~ x", data=example).fit()
design = np.column_stack([np.ones(len(example)), example["x"]])
print("usual SE of the slope:      ", round(usual_fit.bse["x"], 4))
print("sandwich SE, by hand (HC3): ", round(sandwich_standard_errors(design, usual_fit.resid)[1], 4))
print("sandwich SE, statsmodels:   ", round(smf.ols("y ~ x", data=example).fit(cov_type="HC3").bse["x"], 4))

# %% [markdown]
# Now the real test: 2,000 such datasets, and the coverage of 95% intervals
# for the slope with each SE.

# %%
covered_usual = 0
covered_sandwich = 0
for _ in range(2000):
    data = heteroscedastic_data(rng)
    fit = smf.ols("y ~ x", data=data).fit()
    robust_se = sandwich_standard_errors(np.column_stack([np.ones(40), data["x"]]), fit.resid)[1]
    covered_usual += abs(fit.params["x"] - 0.5) < stats.t.ppf(0.975, 38) * fit.bse["x"]
    covered_sandwich += abs(fit.params["x"] - 0.5) < 1.96 * robust_se

fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
plots.scatter_with_line(axes[0], example["x"], example["y"], usual_fit.params["Intercept"],
                        usual_fit.params["x"], title="Noise grows with x")
axes[1].bar(["usual OLS", "sandwich (HC3)"], [covered_usual / 2000, covered_sandwich / 2000],
            color=[plots.PALETTE["red"], plots.PALETTE["blue"]])
axes[1].axhline(0.95, linestyle="--", color="black")
axes[1].set_ylim(0, 1.05)
axes[1].set_ylabel("coverage")
axes[1].set_title("Coverage of the slope's 95% CI")
course.show(fig, "heteroscedastic")
print(f"coverage: usual {covered_usual / 2000:.3f}, sandwich {covered_sandwich / 2000:.3f}")

# %% [markdown]
# **What you see.** Our matrix formula and statsmodels agree. The points fan
# out to the right; the usual SE assumes constant noise and gives intervals
# that are too short, while the sandwich SE estimates the variance from the
# residuals themselves and brings coverage close to 95%.

# %% [markdown]
# ## 7. Equivalence: the only valid way to claim "no meaningful difference"
#
# Sections 2 to 6 all built intervals. The last use of an interval is the one
# most often skipped: showing that an effect is *small*. A non-significant
# test cannot do it ("absence of evidence", Altman and Bland 1995). The **two
# one-sided tests** (TOST) procedure can (Schuirmann 1987; Lakens 2017).
# Choose a margin $\Delta$ below which a difference does not matter, and test
# two [one-sided](../../../docs/terms/one-sided-and-two-sided-tests.md) nulls (eq. (5.15)):
#
# $$H_{01}: \theta \le -\Delta \quad\text{and}\quad H_{02}: \theta \ge +\Delta$$
#
# Both are rejected at level $\alpha$ exactly when the $100(1-2\alpha)\%$ CI
# (90% for $\alpha = 0.05$) lies inside $(-\Delta, +\Delta)$. The library
# function returns that interval and the verdict.

# %%
# Saved in the course library as biostat/testing.py
def equivalence_test(estimate, se, margin, alpha=0.05):
    """TOST (eq. (5.15)) with a normal approximation: equivalence is shown when
    the 100(1 - 2 alpha)% interval lies inside (-margin, +margin)."""
    z = stats.norm.ppf(1 - alpha)
    from biostat import estimation
    interval = estimation.Interval(float(estimate), float(estimate - z * se),
                                   float(estimate + z * se), 1 - 2 * alpha)
    return interval, bool(-margin < interval.low and interval.high < margin)

# %%
studies = {"equivalent": (0.05, 0.12), "inconclusive": (0.1, 0.35), "different": (0.9, 0.15)}
tost_intervals = []
colours = []
for name, (estimate, se) in studies.items():
    tost_interval, equivalent = equivalence_test(estimate, se, margin=0.5)
    tost_intervals.append(tost_interval)
    colours.append(plots.PALETTE["green"] if equivalent else plots.PALETTE["grey"])
    print(f"{name:<13} 90% CI ({tost_interval.low:+.2f}, {tost_interval.high:+.2f})  equivalent: {equivalent}")

fig, ax = plt.subplots(figsize=(7, 2.8))
ax.axvspan(-0.5, 0.5, color=plots.PALETTE["green"], alpha=0.08)
plots.interval_plot(ax, tost_intervals, labels=list(studies), reference=0, colors=colours,
                    title="Equivalence is shown only when the whole CI sits inside the margin")
ax.set_xlabel("effect (90% CI); shaded = equivalence margin")
course.show(fig, "tost")

# %% [markdown]
# **What you see.** Only the first study demonstrates equivalence. The second
# is "not significant" but proves nothing: $p > 0.05$ is never evidence of no
# effect. The forest plot is the F5 library function again.
#
# [Module 06](06_hypothesis_tests_and_pvalues.ipynb) turns to the other half
# of the duality of Section 2, the hypothesis test, and asks what a p-value
# can and cannot tell you.
#

# %% [markdown]
# ### Example 2: A bootstrap interval for a median ratio
#
# Two groups of 15 skewed measurements. The effect of interest is the ratio
# of their medians, which has no simple SE formula.
#
# **Goal.** Bootstrap the ratio of medians by hand: in each of 2,000
# rounds, resample each group on its own (each keeps its 15 values), compute
# the ratio of the two medians, and finally take the 2.5% and 97.5% quantiles
# of the 2,000 ratios.

# %%
group_1 = distributions.LogNormal(median=20, sigma_log=0.6).sample(15, rng)
group_2 = distributions.LogNormal(median=10, sigma_log=0.6).sample(15, rng)

ratios = np.zeros(2000)
for b in range(2000):
    resample_1 = rng.choice(group_1, len(group_1))
    resample_2 = rng.choice(group_2, len(group_2))
    ratios[b] = np.median(resample_1) / np.median(resample_2)
estimate = np.median(group_1) / np.median(group_2)
low, high = np.quantile(ratios, [0.025, 0.975])
print(f"median ratio {estimate:.2f}, 95% percentile interval ({low:.2f}, {high:.2f})")

# %% [markdown]
# **What you see.** An estimate near 2 (the true ratio) with an
# interval that is not symmetric around it.
#
# **Why.** Each group is resampled on its own, because the groups
# were sampled independently and each must keep its size. The interval is
# asymmetric, like the odds ratio's, because ratios are skewed.

# %% [markdown]
# ## What to take away
#
# 1. MSE = bias$^2$ + variance: shrinkage trades a little bias for less
#    variance.
# 2. A CI is the set of nulls not rejected.
# 3. $d$ is biased upward in small samples; report $g$ and the raw
#    difference.
# 4. Ratios: compute on the log scale; the delta method gives the SE.
# 5. Bootstrap the **unit** that was sampled independently.
# 6. Sandwich SEs for unequal variances; TOST to claim equivalence.
#
# ## Sources
#
# - Altman DG, Bland JM (1995). Absence of evidence is not evidence of absence. *BMJ* 311:485. [doi](https://doi.org/10.1136/bmj.311.7003.485)
# - Efron B, Tibshirani R (1986). Bootstrap methods for standard errors, confidence intervals, and other measures of statistical accuracy. *Statistical Science* 1(1):54-75. [doi](https://doi.org/10.1214/ss/1177013815)
# - Field CA, Welsh AH (2007). Bootstrapping clustered data. *Journal of the Royal Statistical Society B* 69(3):369-390. [doi](https://doi.org/10.1111/j.1467-9868.2007.00593.x)
# - Hedges LV (1981). Distribution theory for Glass's estimator of effect size and related estimators. *Journal of Educational Statistics* 6(2):107-128. [doi](https://doi.org/10.3102/10769986006002107)
# - Lakens D (2017). Equivalence tests: a practical primer for t tests, correlations, and meta-analyses. *Social Psychological and Personality Science* 8(4):355-362. [doi](https://doi.org/10.1177/1948550617697177)
# - Long JS, Ervin LH (2000). Using heteroscedasticity consistent standard errors in the linear regression model. *The American Statistician* 54(3):217-224. [doi](https://doi.org/10.1080/00031305.2000.10474549)
# - Schuirmann DJ (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *Journal of Pharmacokinetics and Biopharmaceutics* 15(6):657-680. [doi](https://doi.org/10.1007/BF01068419)
# - White H (1980). A heteroskedasticity-consistent covariance matrix estimator and a direct test for heteroskedasticity. *Econometrica* 48(4):817-838. [doi](https://doi.org/10.2307/1912934)
#
# **Next:** [Module 06](06_hypothesis_tests_and_pvalues.ipynb).
