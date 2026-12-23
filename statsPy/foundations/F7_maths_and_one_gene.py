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
# # Foundations 7: A little more maths, and one gene from start to finish
#
# **Curriculum link:** Part 0, §0.12, equations (0.44)-(0.47)
# ([§0.12](../../../docs/topics/basics-12-a-little-more-maths-logs-slopes-and-matrices.md))
# **Assumes:** `F1`-`F6`.
# **Reading order:** step 7 of 74, about 30 minutes.
#
# **Next:** [Module 00 setup](../core/00_setup_and_environment.ipynb), then Topic 1.

# %% [markdown]
# ## Where we are
#
# Foundations 1 to 6 built the ideas of [statistics](../../../docs/terms/statistic.md) with as little maths as
# possible. The core modules use three more pieces of maths all the time:
#
# - **logs and exponentials**, because biology multiplies ([fold changes](../../../docs/terms/fold-change-and-log-fold-change.md),
#   growth, doubling; Limpert et al. 2001);
# - **slopes (derivatives)**, because "the best [estimate](../../../docs/terms/estimate.md)" is usually the top
#   of a curve, where the slope is zero;
# - **vectors and matrices**, because a [model](../../../docs/terms/model.md) for many [samples](../../../docs/terms/sample.md) is written as
#   one matrix product.
#
# This notebook explains each with one small example, then puts everything
# together on a single gene, from raw numbers to a test, a confidence
# interval and the same answer from a [linear model](../../../docs/terms/linear-regression.md). It is the bridge from
# the foundations to the core modules.

# %% [markdown]
# ## What you will learn
#
# | Maths and statistics | Python |
# |---|---|
# | logs turn ratios into differences, eq. (0.44) | `np.log2`, `np.exp` |
# | the slope of a curve, and why a maximum has slope zero, eq. (0.45) | a slope from two nearby points |
# | vectors, dot products and matrix-vector products, eq. (0.46) | the `@` operator |
# | one gene: [mean](../../../docs/terms/mean.md), SE, [t-test](../../../docs/terms/t-test.md), interval, and the same as a linear model, eq. (0.47) | |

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
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy.stats: distributions and tests
import course                            # course helpers: course.show(), course.check()
from biostat import estimation, plots    # course library

course.setup("F7_maths_and_one_gene")
rng = np.random.default_rng(7)

# %% [markdown]
# ## 1. Logs turn ratios into differences
#
# A gene that doubles and a gene that halves have changed by the same amount,
# in opposite directions. On the raw scale they do not look like it: one
# goes from 100 to 200 (+100), the other from 100 to 50 (-50). The logarithm
# fixes this, because it turns multiplication into addition (eq. (0.44)):
#
# $$\log(a \times b) = \log a + \log b, \qquad \log_2\frac{a}{b} = \log_2 a - \log_2 b, \qquad 2^{\log_2 x} = x$$
#
# where $\log_2$ is the logarithm to base 2 (how many doublings). A doubling
# is $\log_2 2 = +1$, a halving $\log_2 \tfrac12 = -1$: equal and opposite. The
# natural log $\ln$ (base $e \approx 2.718$, written `np.log`) behaves the
# same way, and $e^x$ (`np.exp`) undoes it.

# %%
before = np.array([100.0, 100.0, 100.0])
after = np.array([200.0, 50.0, 100.0])
print("raw change:   ", after - before)
print("log2 change:  ", np.log2(after) - np.log2(before), " (+1 = doubled, -1 = halved)")
print("back to ratio:", 2 ** (np.log2(after) - np.log2(before)))

# %% [markdown]
# **What you see.** On the log2 scale doubling and halving are +1 and -1,
# and raising 2 to the difference gives the ratio back. That is why fold
# changes in omics are reported on the log2 scale.

# %% [markdown]
# ## 2. The slope of a curve, and the top of a hill
#
# The **slope** of a curve at a point is how fast it rises there: the rise
# over the run between two very close points (eq. (0.45)):
#
# $$f'(x) = \lim_{h \to 0}\frac{f(x + h) - f(x)}{h}$$
#
# where $f'(x)$ is the slope (the **derivative**) at $x$ and $h$ a tiny step.
# At the top of a hill the curve is flat, so $f'(x) = 0$ there. This is how
# "the best estimate" is usually found: write down how likely the data are
# for each value of the unknown (the **log-likelihood**, Module 04) and find
# where its slope is zero.
#
# Example: counts of colonies on 6 plates, assumed [Poisson](../../../docs/terms/poisson-distribution.md) (Foundations 3)
# with unknown mean $\lambda$. The log-likelihood is
# $\ell(\lambda) = \sum_i (y_i \log\lambda - \lambda) + \text{constant}$, and
# its slope is $\sum_i y_i/\lambda - n$. Setting the slope to zero gives
# $\hat\lambda = \bar y$: the sample mean is the best estimate.

# %%
colonies = np.array([12, 9, 15, 11, 8, 13])
grid = np.linspace(6, 18, 300)
loglik = np.array([np.sum(colonies * np.log(lam) - lam) for lam in grid])


def slope(f, x, h=1e-5):
    """Slope of f at x from two very close points (eq. (0.45))."""
    return (f(x + h) - f(x - h)) / (2 * h)


def colony_loglik(lam):
    return np.sum(colonies * np.log(lam) - lam)


for lam in (9.0, colonies.mean(), 14.0):
    print(f"lambda = {lam:5.2f}: slope of the log-likelihood = {slope(colony_loglik, lam):+.3f}")

fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.plot(grid, loglik, color=plots.PALETTE["blue"])
for lam, colour in [(9.0, "orange"), (colonies.mean(), "red"), (14.0, "green")]:
    tangent = colony_loglik(lam) + slope(colony_loglik, lam) * (grid - lam)
    ax.plot(grid, tangent, color=plots.PALETTE[colour], linestyle="--", linewidth=1)
    ax.plot(lam, colony_loglik(lam), "o", color=plots.PALETTE[colour])
ax.set_ylim(loglik.min(), loglik.max() + 2)
ax.set_xlabel("lambda (mean colonies per plate)")
ax.set_ylabel("log-likelihood")
ax.set_title("Dashed lines: slopes. At the top (red) the slope is zero")
course.show(fig, "slope")

# %% [markdown]
# **What you see.** Left of the top the slope is positive (the curve
# rises), right of it negative, and at $\bar y = 11.33$ it is zero: the
# maximum. Every "fit" in the core modules, from [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) to
# [mixed models](../../../docs/terms/mixed-model.md), finds such a flat point, often with a computer search.

# %% [markdown]
# ## 3. Vectors and matrices: many calculations at once
#
# A **vector** is a list of numbers; a **matrix** is a table of them. The
# **dot product** of two vectors multiplies them element by element and adds
# up; a matrix times a vector does one dot product per row (eq. (0.46)):
#
# $$\mathbf a^\top\mathbf b = \sum_j a_j b_j, \qquad (\mathbf X\boldsymbol\beta)_i = \sum_j X_{ij}\beta_j$$
#
# where $\mathbf X$ has one row per sample and one column per [predictor](../../../docs/terms/predictor.md), and
# $\boldsymbol\beta$ holds one number per column. So $\mathbf X\boldsymbol\beta$
# gives a prediction for every sample at once: this is how every model of
# Modules 11 to 14 is written. In Python, `@` is matrix multiplication.

# %%
X = np.array([[1, 0],          # sample 1: intercept 1, treated 0
              [1, 0],          # sample 2
              [1, 1],          # sample 3: treated
              [1, 1]])         # sample 4
beta = np.array([5.0, 2.0])    # baseline 5, treatment adds 2
print("predictions X @ beta:", X @ beta)
print("dot product of row 3 with beta:", X[2] @ beta, "= 1 x 5 + 1 x 2")

# %% [markdown]
# **What you see.** The first column of 1s carries the baseline to every
# sample; the second column switches the treatment effect on for treated
# samples. One matrix product makes all four predictions.

# %% [markdown]
# ## 4. One gene, from start to finish
#
# Now everything together. A gene's expression (log2 scale) in 4 control and
# 4 treated mice. We compute what the foundations taught (means, SDs,
# [standard error](../../../docs/terms/standard-error.md), [confidence interval](../../../docs/terms/confidence-interval.md), t-test), then get the *same* answer
# from a linear model written with the matrix of Section 3, which is how the
# core modules work. The link is (eq. (0.47)):
#
# $$\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon, \qquad \hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$$
#
# where $\mathbf y$ holds the 8 expression values, $\mathbf X$ the
# intercept and treatment columns, and $\boldsymbol\varepsilon$ the noise;
# $\hat{\boldsymbol\beta}$ is the [least-squares](../../../docs/terms/least-squares.md) estimate (Foundations 6,
# Module 11). Its second number is exactly the difference in means.

# %%
control = 8 + rng.normal(0, 0.5, 4)
treated = 9 + rng.normal(0, 0.5, 4)
difference = treated.mean() - control.mean()
pooled_sd = np.sqrt((control.var(ddof=1) + treated.var(ddof=1)) / 2)
se = pooled_sd * np.sqrt(1 / 4 + 1 / 4)
t_value = difference / se
p_value = 2 * stats.t.sf(abs(t_value), 6)
interval = estimation.Interval(difference, difference - stats.t.ppf(0.975, 6) * se, difference + stats.t.ppf(0.975, 6) * se)
print(f"means: control {control.mean():.2f}, treated {treated.mean():.2f};  difference {interval} log2 units")
print(f"t = {t_value:.2f} on 6 df, p = {p_value:.4f};  fold change 2^difference = {2 ** difference:.2f}")
print(f"scipy's t-test: p = {stats.ttest_ind(treated, control).pvalue:.4f}")

y = np.concatenate([control, treated])
X_gene = np.column_stack([np.ones(8), np.repeat([0, 1], 4)])
beta_hat = np.linalg.solve(X_gene.T @ X_gene, X_gene.T @ y)
print(f"linear model: intercept {beta_hat[0]:.3f} (= control mean), treatment {beta_hat[1]:.3f} (= difference)")

fig, ax = plt.subplots(figsize=(5.5, 3.8))
for k, (group, values) in enumerate([("control", control), ("treated", treated)]):
    ax.scatter(np.full(4, k) + rng.uniform(-0.05, 0.05, 4), values, s=40, color=plots.PALETTE["grey"])
    ax.plot([k - 0.15, k + 0.15], [values.mean()] * 2, color=plots.PALETTE["blue"], linewidth=3)
ax.errorbar(1.3, treated.mean(), yerr=[[treated.mean() - (control.mean() + interval.low)],
                                       [control.mean() + interval.high - treated.mean()]],
            fmt="o", color=plots.PALETTE["red"], capsize=4, label="95% CI of the difference, from the control mean")
ax.set_xticks([0, 1], labels=["control", "treated"])
ax.set_ylabel("expression (log2)")
ax.set_title(f"One gene: {2 ** difference:.1f}-fold higher in treated mice")
ax.legend(fontsize=7, loc="upper left")
course.show(fig, "one_gene")

# %% [markdown]
# `np.linalg.solve(A, b)` solves $\mathbf A\mathbf x = \mathbf b$, here the
# least-squares equations. **What you see.** The hand-made t-test agrees with
# scipy, and the linear model's two numbers are exactly the control mean and
# the difference in means. The red bar shows the difference with its 95%
# interval, placed on top of the control mean. Every core module builds on
# this: Module 07 extends the t-test, Module 11 the linear model, Module 20
# does this for 20,000 genes at once. (Law et al. 2020 show how to write
# $\mathbf X$ for many gene expression designs.)

# %% [markdown]
# ## What to take away
#
# 1. Logs turn ratios into differences; omics effects live on the log2
#    scale, and $2^{\text{difference}}$ turns them back into fold changes.
# 2. A slope is rise over run for a tiny step; the best estimate sits where
#    the slope of the log-likelihood is zero.
# 3. A matrix times a vector makes one prediction per row; models are
#    written as $\mathbf X\boldsymbol\beta$.
# 4. A t-test of two groups is a linear model with an intercept and a 0/1
#    column.
#
# ## Sources
#
# - Law CW, et al. (2020). A guide to creating design matrices for gene expression experiments. *F1000Research* 9:1444. [doi](https://doi.org/10.12688/f1000research.27893.1)
# - Limpert E, Stahel WA, Abbt M (2001). Log-normal distributions across the sciences: keys and clues. *BioScience* 51(5):341-352. [doi](https://doi.org/10.1641/0006-3568%282001%29051%5B0341:LNDATS%5D2.0.CO%3B2)
#
# **Next:** [Module 00 setup](../core/00_setup_and_environment.ipynb), then Topic 1.
