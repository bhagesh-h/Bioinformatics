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
# # Module 10: Correlation and dependence
#
# **Curriculum link:** Topic 10, equations (10.1)-(10.12)
# ([Topic 10](../../../docs/topics/topic-10-correlation-and-dependence.md))
# **Assumes:** `F6`, `05`, `09`.
# **Reading order:** step 19 of 74, about 120 minutes.
#
# **Next:** [Module 11 Linear models](11_linear_models.ipynb).

# %% [markdown]
# ## Where we are
#
# Modules 06-09 compared groups: treated against control, one gene at a
# time. Many questions are about two measurements that vary together. Does a
# transcription factor's expression rise with its target's? Does a cheap new
# assay agree with the old one? Which of 30 genes move as a module?
#
# F6 met the [correlation](../../../docs/terms/correlation.md) coefficient as covariance on a
# $-1$ to $1$ scale. This module takes it apart: what it measures and what it
# misses, how sure we can be of it, how to tell a direct link from one passed
# through a third variable, why repeated measurements and method comparisons
# need something else, and what happens with many genes at once. The
# functions go into a new library file, `biostat/association.py`, and two new
# plots into `biostat/plots.py`.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | Pearson's $r$, eqs. (10.1)-(10.2) | $r$ written from its formula, checked against `np.corrcoef` |
# | [rank correlations](../../../docs/terms/rank-correlation.md): Spearman and Kendall's $\tau$, eq. (10.4) | `stats.rankdata`; all pairs with `np.triu_indices` |
# | a [confidence interval](../../../docs/terms/confidence-interval.md) for $r$, eq. (10.3) | `np.arctanh`, `np.tanh` |
# | [partial correlation](../../../docs/terms/precision-matrix-and-partial-correlation.md) and the precision matrix, eqs. (10.5)-(10.6) | `np.linalg.inv` |
# | repeated measures and Simpson's paradox, eq. (10.7) | `groupby(...).transform("mean")` |
# | agreement is not correlation: Bland-Altman and Lin's CCC, eqs. (10.8)-(10.9) | a Bland-Altman plot for the library |
# | many genes at once: a clustered heatmap, shrinkage, eq. (10.10) | `scipy.cluster.hierarchy` |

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
from scipy.cluster import hierarchy                    # scipy: hierarchical clustering (section 7)
import statsmodels.formula.api as smf                  # statsmodels: regression models
import course                                          # course helpers: course.show(), course.check()
from biostat import plots, estimation                  # course library

course.setup("10_correlation_and_dependence")
rng = np.random.default_rng(10)

# %% [markdown]
# ## 1. One number for "moving together"
#
# Forty tissue samples, each with the expression of a transcription factor
# and of a gene it regulates. When the factor is above its average, is the
# target above its average too? The [covariance](../../../docs/terms/covariance.md) (F6) averages the
# product of the two distances from the means; dividing by both standard
# deviations puts it on a $-1$ to $1$ scale (eqs. (10.1)-(10.2)):
#
# $$\rho = \frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}, \qquad r = \frac{\sum_i (x_i-\bar x)(y_i - \bar y)}{\sqrt{\sum_i (x_i - \bar x)^2}\sqrt{\sum_i (y_i-\bar y)^2}}$$
#
# where $\rho$ is the correlation in the population, $r$ its estimate from
# the $n$ pairs $(x_i, y_i)$, and $\bar x$, $\bar y$ the sample means. Each
# product in the numerator is positive when a sample is on the same side of
# both means and negative when it is on opposite sides; $r = 1$ means all
# points lie on a rising straight line.

# %%
# Saved in the course library as biostat/association.py
def pearson(x, y):
    """Pearson's r (eq. (10.2)): the sum of the products of the distances from
    the two means, divided by the square roots of the two sums of squares."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    dx, dy = x - np.mean(x), y - np.mean(y)
    return np.sum(dx * dy) / np.sqrt(np.sum(dx ** 2) * np.sum(dy ** 2))

# %%
factor = rng.normal(8, 1, 40)
target = 2 + 0.7 * factor + rng.normal(0, 0.6, 40)
print(f"r from the formula: {pearson(factor, target):.4f}")
print(f"np.corrcoef:        {np.corrcoef(factor, target)[0, 1]:.4f}")

fig, ax = plt.subplots(figsize=(5.5, 4))
ax.scatter(factor, target, s=18, color=plots.PALETTE["blue"])
ax.axvline(np.mean(factor), color=plots.PALETTE["grey"], linestyle=":")
ax.axhline(np.mean(target), color=plots.PALETTE["grey"], linestyle=":")
ax.set_xlabel("transcription factor (log expression)")
ax.set_ylabel("target gene (log expression)")
ax.set_title(f"Most samples sit in the matching quarters: r = {pearson(factor, target):.2f}")
course.show(fig, "factor_and_target")

# %% [markdown]
# **What you see.** The dotted lines are the two means. Most samples lie
# above both or below both, where the products are positive, so $r$ is
# clearly positive (about 0.8). `np.corrcoef` returns the whole correlation
# matrix; `[0, 1]` takes the entry for the pair.

# %% [markdown]
# ## 2. What $r$ measures, and what it misses
#
# $r$ measures how well a *straight line* fits. A perfect curve that goes up
# and then down can have $r = 0$, and one extreme point can make $r$ large on
# its own. Two rank-based alternatives are steadier. **Spearman's** $r_s$ is
# Pearson's $r$ computed on the ranks of the values. **Kendall's** $\tau$
# looks at every pair of samples: a pair is *concordant* if $x$ and $y$ go
# the same way between them and *discordant* if they go opposite ways
# (eq. (10.4)):
#
# $$\tau = \frac{C - D}{\binom{n}{2}}, \qquad \operatorname{Var}_0(\tau) = \frac{2(2n+5)}{9n(n-1)}$$
#
# where $C$ and $D$ count the concordant and discordant pairs among all
# $\binom{n}{2} = n(n-1)/2$ pairs, and $\operatorname{Var}_0$ is its [variance](../../../docs/terms/variance.md)
# when there is no association. Both depend only on the order of the values,
# so they measure any relationship that keeps going up (or down), straight or
# not, and one wild value can move them only a little.

# %%
# Saved in the course library as biostat/association.py
def spearman(x, y):
    """Spearman's rank correlation: Pearson's r on the ranks."""
    return pearson(stats.rankdata(x), stats.rankdata(y))

def kendall_tau(x, y):
    """Kendall's tau (eq. (10.4)): (concordant - discordant pairs) / all pairs."""
    x, y = np.asarray(x), np.asarray(y)
    first, second = np.triu_indices(len(x), k=1)        # every pair once
    agreement = np.sign(x[first] - x[second]) * np.sign(y[first] - y[second])
    return (np.sum(agreement > 0) - np.sum(agreement < 0)) / len(first)

# %% [markdown]
# `np.triu_indices(n, k=1)` lists every pair $(i, j)$ with $i < j$: the
# entries above the diagonal of an $n \times n$ table. A product of signs is
# $+1$ for a concordant pair and $-1$ for a discordant one. Four datasets show
# what the three numbers see:

# %%
x = rng.uniform(-2, 2, 100)
outlier_x, outlier_y = rng.normal(0, 1, 30), rng.normal(0, 1, 30)
outlier_x[0], outlier_y[0] = 8, 8
datasets = {"straight line": (x, 2 * x + rng.normal(0, 0.8, 100)),
            "rising curve": (x, np.exp(1.5 * x) * np.exp(rng.normal(0, 0.1, 100))),
            "U-shape": (x, x ** 2 + rng.normal(0, 0.3, 100)),
            "one extreme point": (outlier_x, outlier_y)}

fig, axes = plt.subplots(1, 4, figsize=(14, 3.4))
for ax, (name, (u, v)) in zip(axes, datasets.items()):
    ax.scatter(u, v, s=8, color=plots.PALETTE["blue"])
    ax.set_title(f"{name}\nr {pearson(u, v):.2f}, Spearman {spearman(u, v):.2f}, tau {kendall_tau(u, v):.2f}", fontsize=9)
course.show(fig, "what_r_misses")

u, v = datasets["rising curve"]
print(f"Kendall's tau: ours {kendall_tau(u, v):.4f}, scipy {stats.kendalltau(u, v).statistic:.4f}")
print(f"Spearman:      ours {spearman(u, v):.4f}, scipy {stats.spearmanr(u, v).statistic:.4f}")

# %% [markdown]
# **What you see.** On the rising curve Spearman is almost 1 while $r$ is
# lower: the relationship is perfectly ordered but not straight. The U-shape
# gives about 0 on all three, so zero correlation does not mean no
# relationship. The single extreme point creates a large $r$ out of pure
# noise; the rank correlations barely notice it. Kendall's $\tau$ runs on a
# smaller scale than the other two: for a straight-line relationship it is
# about $(2/\pi)\arcsin(r)$, so $r = 0.95$ goes with $\tau \approx 0.8$. Plot
# the data before quoting any correlation (Schober et al. 2018). Our functions
# match scipy's.

# %% [markdown]
# ## 3. How sure are we about $r$?
#
# With 40 samples $r = 0.8$ looks convincing, but $r$ from small samples
# swings a lot, and its [sampling distribution](../../../docs/terms/sampling-distribution.md) is lopsided near $\pm 1$
# because it cannot pass 1. Fisher's transform straightens it out
# (eq. (10.3)):
#
# $$z = \operatorname{artanh}(r) = \tfrac12\ln\frac{1+r}{1-r}, \qquad z \ \dot\sim\ \mathcal{N}\!\left(\operatorname{artanh}(\rho), \frac{1}{n-3}\right)$$
#
# where $\dot\sim$ means "approximately distributed as". On the $z$ scale the
# interval is the usual estimate $\pm 1.96$ SE (F5); `np.tanh` turns its ends
# back into correlations. The library function returns the `Interval` of
# Module 05.

# %%
# Saved in the course library as biostat/association.py
def fisher_interval(r, n, level=0.95):
    """Confidence interval for a correlation r from n pairs (eq. (10.3)):
    symmetric on the Fisher z scale, then transformed back with tanh."""
    cutoff = stats.norm.ppf(1 - (1 - level) / 2)
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3)
    return estimation.Interval(r, np.tanh(z - cutoff * se), np.tanh(z + cutoff * se), level)

# %%
print("factor and target:", fisher_interval(pearson(factor, target), len(factor)))

true_rho = 0.8
covariance = np.array([[1, true_rho], [true_rho, 1]])
intervals = []
for _ in range(40):
    pairs = rng.multivariate_normal([0, 0], covariance, 20)
    intervals.append(fisher_interval(pearson(pairs[:, 0], pairs[:, 1]), 20))

coverage = np.mean([fisher_interval(pearson(*rng.multivariate_normal([0, 0], covariance, 20).T), 20).contains(true_rho)
                    for _ in range(5000)])
fig, ax = plt.subplots(figsize=(6.5, 5))
plots.interval_plot(ax, intervals, reference=true_rho,
                    title=f"40 samples of 20 pairs (rho = 0.8); coverage over 5,000: {coverage:.3f}")
ax.set_xlabel("correlation, with 95% interval")
course.show(fig, "correlation_intervals")

# %% [markdown]
# **What you see.** Each interval stretches further below its $r$ than above
# it, because $r$ cannot exceed 1. About 1 in 20 misses the true 0.8 (red),
# as a 95% interval should: the coverage over 5,000 repeats is close to 0.95.
# With only 20 pairs an observed $r$ around 0.8 is compatible with anything
# from about 0.55 to 0.92. `rng.multivariate_normal` draws pairs with a given
# covariance matrix; `*` hands its two columns to `pearson` as two arguments.

# %% [markdown]
# ### Example 1: Is r = 0.6 with n = 10 convincing?
#
# **Goal.** Use `fisher_interval` for $r = 0.6$ with $n = 10$ and with
# $n = 100$.

# %%
for n in [10, 100]:
    print(f"n = {n}:", fisher_interval(0.6, n))

# %% [markdown]
# **What you see.** About $-0.04$ to $0.89$ for $n = 10$, which
# includes no correlation at all, and about $0.46$ to $0.71$ for $n = 100$.
#
# **Why.** The SE on the $z$ scale is $1/\sqrt{n - 3}$: 0.38 for 10
# pairs, 0.10 for 100. Correlations from small samples are very imprecise,
# so always report the interval.

# %% [markdown]
# ## 4. Direct or indirect? Partial correlation
#
# Two genes can correlate strongly without touching each other, because a
# third one regulates both. The **partial correlation** asks how $X$ and $Y$
# move together once $Z$ is held fixed (eq. (10.5)):
#
# $$r_{XY\cdot Z} = \frac{r_{XY} - r_{XZ}r_{YZ}}{\sqrt{(1-r_{XZ}^2)(1-r_{YZ}^2)}}$$
#
# where $r_{XY}$, $r_{XZ}$, $r_{YZ}$ are the ordinary correlations: the part
# of $r_{XY}$ that $Z$ explains, $r_{XZ}r_{YZ}$, is removed. With many
# variables, all partial correlations come at once from the inverse of the
# correlation matrix, the **precision matrix** $\boldsymbol\Omega$
# (eq. (10.6)):
#
# $$r_{ij \cdot \text{rest}} = \frac{-\Omega_{ij}}{\sqrt{\Omega_{ii}\Omega_{jj}}}$$
#
# A zero there means no direct link between $i$ and $j$ once everything else
# is held fixed. Gene networks (Topic 30) are built on this (de la Fuente et
# al. 2004).

# %%
# Saved in the course library as biostat/association.py
def partial_correlation(x, y, z):
    """Correlation of x and y with z held fixed (eq. (10.5))."""
    r_xy, r_xz, r_yz = pearson(x, y), pearson(x, z), pearson(y, z)
    return (r_xy - r_xz * r_yz) / np.sqrt((1 - r_xz ** 2) * (1 - r_yz ** 2))

def partial_correlation_matrix(data):
    """Every partial correlation at once (eq. (10.6)), from the precision
    matrix, the inverse of the correlation matrix.

    data  a samples x variables array
    """
    precision = np.linalg.inv(np.corrcoef(data, rowvar=False))
    scale = np.sqrt(np.diag(precision))
    partial = -precision / np.outer(scale, scale)
    np.fill_diagonal(partial, 1.0)
    return partial

# %% [markdown]
# A regulator $Z$ drives two genes $X$ and $Y$, which do not affect each
# other. `np.corrcoef(data, rowvar=False)` treats each column as a variable;
# `np.outer(scale, scale)` is the table of all products
# $\sqrt{\Omega_{ii}\Omega_{jj}}$.

# %%
regulator = rng.normal(0, 1, 500)
gene_x = regulator + rng.normal(0, 0.6, 500)
gene_y = regulator + rng.normal(0, 0.6, 500)
data = np.column_stack([gene_x, gene_y, regulator])
names = ["X", "Y", "Z (regulator)"]

print(f"r(X, Y) = {pearson(gene_x, gene_y):.3f};  partial r(X, Y | Z) = {partial_correlation(gene_x, gene_y, regulator):.3f}")
fig, (left, right) = plt.subplots(1, 2, figsize=(10, 3.8))
plots.heatmap(left, np.corrcoef(data, rowvar=False), names, names, vmin=-1, vmax=1, annotate=True,
              colorbar_label="r", title="Correlations: everything is linked")
plots.heatmap(right, partial_correlation_matrix(data), names, names, vmin=-1, vmax=1, annotate=True,
              colorbar_label="partial r", title="Partial correlations: only the direct links")
course.show(fig, "partial_correlation")

# %% [markdown]
# **What you see.** $X$ and $Y$ correlate at about 0.75, entirely through
# $Z$: with $Z$ held fixed their partial correlation is about 0. The
# regulator keeps strong direct links to both. The two formulas, (10.5) for
# one pair and (10.6) for the whole matrix, give the same number.

# %% [markdown]
# ### Example 2: Partial correlation as leftovers
#
# **Goal.** Using `gene_x`, `gene_y` and `regulator` from section 4,
# remove the regulator from each gene with a straight-line fit and correlate
# the [residuals](../../../docs/terms/residual.md). Compare with `partial_correlation`.

# %%
left_x = gene_x - np.polyval(np.polyfit(regulator, gene_x, 1), regulator)
left_y = gene_y - np.polyval(np.polyfit(regulator, gene_y, 1), regulator)
print(f"correlation of the residuals {pearson(left_x, left_y):.4f}; "
      f"partial r {partial_correlation(gene_x, gene_y, regulator):.4f}")

# %% [markdown]
# **What you see.** The same number twice.
#
# **Why.** A partial correlation is the correlation of what is left
# after removing $Z$ from both variables: the same "holding fixed" idea as
# adjusting for a variable in a regression (F6, Module 11).

# %% [markdown]
# ## 5. Repeated measures and Simpson's paradox
#
# Eight people, each measured ten times. Within each person $y$ falls when $x$
# rises, but people with high $x$ on average also have high $y$. Pooling all
# 80 points mixes the two and gives a *positive* correlation: Simpson's
# paradox (Kievit et al. 2013). The repeated-measures correlation (eq. (10.7))
# uses only the variation within each person (Bakdash and Marusich 2017):
#
# $$r_{rm} = \operatorname{sign}(\hat\beta)\sqrt{\frac{SS_{\text{model}}}{SS_{\text{model}} + SS_{\text{error}}}} \quad \text{from } \ y \sim x + \text{factor(subject)}$$
#
# where $\hat\beta$ is the common within-person slope and the sums of squares
# come from that model (Topic 11). The same number comes out in a simpler
# way: subtract each person's own mean from their $x$ and $y$, then correlate
# what is left. That is how the library computes it; the model checks it.

# %%
# Saved in the course library as biostat/association.py
def repeated_measures_correlation(x, y, subject):
    """The within-subject correlation (eq. (10.7)): subtract each subject's
    own mean from x and from y, then correlate what is left."""
    table = pd.DataFrame({"x": x, "y": y, "subject": subject})
    centred = table[["x", "y"]] - table.groupby("subject")[["x", "y"]].transform("mean")
    return pearson(centred["x"], centred["y"])

# %% [markdown]
# `groupby("subject")[...].transform("mean")` gives every row its own
# subject's mean, so the subtraction centres each person on zero.

# %%
people = []
for person in range(8):
    xs = rng.normal(person, 0.5, 10)
    people.append(pd.DataFrame({"subject": person, "x": xs,
                                "y": 2 * person - 0.8 * (xs - person) + rng.normal(0, 0.3, 10)}))
repeated = pd.concat(people, ignore_index=True)

r_rm = repeated_measures_correlation(repeated["x"], repeated["y"], repeated["subject"])
full = smf.ols("y ~ x + C(subject)", repeated).fit()
subjects_only = smf.ols("y ~ C(subject)", repeated).fit()
ss_model = subjects_only.ssr - full.ssr
print(f"r_rm by centring: {r_rm:.4f};  by the model, eq. (10.7): "
      f"{np.sign(full.params['x']) * np.sqrt(ss_model / (ss_model + full.ssr)):.4f}")

fig, ax = plt.subplots()
for person, rows in repeated.groupby("subject"):
    ax.scatter(rows["x"], rows["y"], s=14, color=plots.UNIT_COLOURS[person % len(plots.UNIT_COLOURS)])
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title(f"pooled r = {pearson(repeated['x'], repeated['y']):.2f};  within people r_rm = {r_rm:.2f}")
course.show(fig, "repeated_measures")

# %% [markdown]
# **What you see.** Pooled, the correlation is strongly positive; within
# people it is strongly negative. Which is right depends on the question:
# "do people with high $x$ have high $y$?" is about between-person
# differences, "when my $x$ rises, does my $y$ fall?" is about within-person
# change. Pooling answers neither. `ssr` is the residual sum of squares of a
# fitted model.

# %% [markdown]
# ## 6. Correlation is not agreement
#
# A new assay is compared with the reference on 80 samples. It reads 30%
# higher across the board, yet $r$ is almost 1, because $r$ only asks whether
# the points lie on *some* straight line, not on the line $y = x$. Agreement
# needs its own tools (Lin 1989; Giavarina 2015). The Bland-Altman limits of
# agreement (eq. (10.8)) and Lin's concordance correlation (eq. (10.9)):
#
# $$\mathrm{LoA} = \bar d \pm 1.96\, s_d, \qquad \rho_c = \frac{2\sigma_{XY}}{\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2}$$
#
# where $d_i$ is the difference between the two methods on sample $i$, $\bar
# d$ its mean (the bias) and $s_d$ its SD; $\sigma_{XY}$ is the covariance of
# the two methods, $\sigma_X^2$, $\sigma_Y^2$ their variances and $\mu_X$,
# $\mu_Y$ their means. $\rho_c$ is 1 only when every point lies on $y = x$.

# %%
# Saved in the course library as biostat/association.py
def limits_of_agreement(a, b):
    """Bland-Altman (eq. (10.8)): the mean difference b - a (the bias) and the
    limits bias +/- 1.96 SD of the differences."""
    difference = np.asarray(b, dtype=float) - np.asarray(a, dtype=float)
    bias, sd = np.mean(difference), np.std(difference, ddof=1)
    return {"bias": bias, "lower": bias - 1.96 * sd, "upper": bias + 1.96 * sd}

def concordance_correlation(a, b):
    """Lin's concordance correlation (eq. (10.9)): like r, but any shift or
    change of scale away from the line y = x lowers it."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    covariance = np.mean((a - np.mean(a)) * (b - np.mean(b)))
    return 2 * covariance / (np.var(a) + np.var(b) + (np.mean(a) - np.mean(b)) ** 2)

# %%
# Saved in the course library as biostat/plots.py
def bland_altman(ax, a, b, limits, title="", xlabel="mean of the two methods",
                 ylabel="difference (second - first)"):
    """Bland-Altman plot: the difference of two methods against their mean,
    with the bias and the limits of agreement (from limits_of_agreement)."""
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ax.scatter((a + b) / 2, b - a, s=14, color="#762a83")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(limits["bias"], color="#b2182b", label=f"bias {limits['bias']:.2f}")
    for end in ("lower", "upper"):
        ax.axhline(limits[end], color="#e08214", linestyle="--")
    ax.plot([], [], color="#e08214", linestyle="--",
            label=f"limits {limits['lower']:.2f} to {limits['upper']:.2f}")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(fontsize=8)
    return ax

# %% [markdown]
# `ax.plot([], [], ...)` draws nothing; it only adds the dashed lines to the
# legend once.

# %%
truth = rng.uniform(5, 15, 80)
reference = truth + rng.normal(0, 0.4, 80)
new_assay = 1.3 * truth + rng.normal(0, 0.4, 80)
limits = limits_of_agreement(reference, new_assay)

fig, (left, right) = plt.subplots(1, 2, figsize=(11, 3.9))
left.scatter(reference, new_assay, s=12, color=plots.PALETTE["blue"])
left.plot([4, 20], [4, 20], color="black", linestyle="--", label="y = x (perfect agreement)")
left.set_xlabel("reference assay")
left.set_ylabel("new assay")
left.set_title(f"r = {pearson(reference, new_assay):.3f}, but Lin's CCC = {concordance_correlation(reference, new_assay):.2f}")
left.legend()
plots.bland_altman(right, reference, new_assay, limits, title="The disagreement grows with the level")
course.show(fig, "agreement")

# %% [markdown]
# **What you see.** $r$ is about 0.99 while the new assay reads 30% high:
# Lin's CCC is much lower, and the Bland-Altman plot shows the problem
# directly. The differences average about 3 units and grow with the level
# (a proportional [bias](../../../docs/terms/bias.md)), so the limits of agreement are wide and a single
# bias correction would not fix it.

# %% [markdown]
# ### Example 3: Perfect correlation, poor agreement
#
# **Goal.** A second reader always scores 2 units higher than the first.
# Compute $r$ and Lin's CCC for `first = truth` and `second = truth + 2`,
# using `truth` from section 6.

# %%
first = truth
second = truth + 2
print(f"r = {pearson(first, second):.3f}, CCC = {concordance_correlation(first, second):.3f}")

# %% [markdown]
# **What you see.** $r = 1$ exactly, but a CCC clearly below 1.
#
# **Why.** Shifting every value by the same amount leaves the
# straight line, and so $r$, untouched. The $(\mu_X - \mu_Y)^2$ term in the
# CCC's denominator is what notices the shift.

# %% [markdown]
# ## 7. Many genes at once
#
# With 30 genes there are 435 correlations. A heatmap shows them all, and
# reordering its rows and columns by hierarchical [clustering](../../../docs/terms/clustering.md) (Topic 18)
# makes groups of co-expressed genes appear as blocks. The library function
# below computes the clustering with `scipy.cluster.hierarchy`, draws the
# tree of merges (a dendrogram) on top, and the reordered heatmap under it,
# using the library's `heatmap` from Module 03.

# %%
heatmap = plots.heatmap      # the library heatmap, so the function below can use it by name

# %%
# Saved in the course library as biostat/plots.py
def clustered_heatmap(fig, matrix, labels, title="", vmin=-1, vmax=1, cmap="coolwarm",
                      colorbar_label="correlation"):
    """A similarity matrix (e.g. correlations) with rows and columns reordered
    by average-linkage hierarchical clustering on 1 - matrix, and the
    dendrogram above it. `fig` is a matplotlib figure (or subfigure)."""
    from scipy.cluster import hierarchy
    matrix = np.asarray(matrix, dtype=float)
    distances = (1 - matrix)[np.triu_indices(len(matrix), k=1)]
    tree = hierarchy.linkage(distances, method="average")
    order = hierarchy.leaves_list(tree)
    top, bottom = fig.subplots(2, 1, gridspec_kw={"height_ratios": [1, 4]})
    hierarchy.dendrogram(tree, ax=top, no_labels=True, color_threshold=0, above_threshold_color="#636363")
    top.axis("off")
    top.set_title(title)
    ordered = [labels[i] for i in order]
    heatmap(bottom, matrix[np.ix_(order, order)], ordered, ordered, cmap=cmap, vmin=vmin, vmax=vmax,
            colorbar_label=colorbar_label)
    return order

# %% [markdown]
# `hierarchy.linkage` takes the distances between all pairs, listed once
# (the entries above the diagonal), and merges the closest groups step by
# step; `leaves_list` gives the order of the genes along the tree, and
# `np.ix_(order, order)` reorders rows and columns together.
#
# Thirty genes in 20 samples: three modules of 8 genes, each driven by its
# own hidden factor, and 6 unrelated genes, listed in a shuffled order.

# %%
samples, module_size = 20, 8
columns, gene_names = [], []
for module in "ABC":
    driver = rng.normal(0, 1, samples)
    for g in range(module_size):
        columns.append(driver + rng.normal(0, 0.7, samples))
        gene_names.append(f"{module}{g + 1}")
for g in range(6):
    columns.append(rng.normal(0, 1, samples))
    gene_names.append(f"x{g + 1}")
shuffle = rng.permutation(len(columns))
expression = np.column_stack(columns)[:, shuffle]
gene_names = [gene_names[i] for i in shuffle]
correlations = np.corrcoef(expression, rowvar=False)

fig = plt.figure(figsize=(13, 7.5))
left, right = fig.subfigures(1, 2, wspace=0.12)
plots.heatmap(left.subplots(), correlations, gene_names, gene_names, vmin=-1, vmax=1,
              colorbar_label="correlation", title="In the order measured")
plots_order = clustered_heatmap(right, correlations, gene_names, title="Clustered: three modules appear")
course.show(fig, "coexpression_heatmap")

# %% [markdown]
# **What you see.** In the measured order the matrix looks like noise. After
# clustering, three red blocks of strongly correlated genes stand out (the
# modules A, B and C), and the unrelated genes x1-x6 sit apart. With only 20
# samples, though, even unrelated genes reach correlations of $\pm 0.4$ by
# chance, which is the next problem.
#
# **Too few samples for the genes.** When there are more genes than samples
# the sample correlation matrix is noisy, and it cannot even be inverted (some
# [eigenvalues](../../../docs/terms/eigenvalue-and-singular-value.md) are exactly 0), so the partial correlations of section 4 are out
# of reach. Shrinking it toward a simple target helps (Schafer and Strimmer
# 2005) (eq. (10.10)):
#
# $$\hat{\boldsymbol\Sigma}_{\text{shrunk}} = (1-\lambda)\mathbf{S} + \lambda \mathbf{T}$$
#
# where $\mathbf{S}$ is the sample correlation matrix, $\mathbf{T}$ the
# target (here the identity: no correlation) and $\lambda$ between 0 and 1
# the [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md) intensity. Every
# correlation is pulled toward 0 by the factor $1 - \lambda$.

# %%
# Saved in the course library as biostat/association.py
def shrink_correlation(matrix, lam):
    """Shrink a correlation matrix toward the identity (eq. (10.10)):
    (1 - lam) * matrix + lam * identity."""
    matrix = np.asarray(matrix, dtype=float)
    return (1 - lam) * matrix + lam * np.eye(len(matrix))

# %%
independent = rng.normal(0, 1, (10, 50))                 # 10 samples, 50 unrelated genes
sample_matrix = np.corrcoef(independent, rowvar=False)
shrunk = shrink_correlation(sample_matrix, 0.5)
upper = np.triu_indices(50, k=1)
print(f"smallest eigenvalue: sample {np.linalg.eigvalsh(sample_matrix).min():.1e}, "
      f"shrunk {np.linalg.eigvalsh(shrunk).min():.2f}")
print(f"pairs with |r| > 0.6: {np.sum(np.abs(sample_matrix[upper]) > 0.6)} of {len(upper[0])}")

fig, ax = plt.subplots(figsize=(6.5, 3.4))
bins = np.linspace(-1, 1, 41)
ax.hist(sample_matrix[upper], bins=bins, color=plots.PALETTE["grey"], alpha=0.7, label="sample (truth is 0)")
ax.hist(shrunk[upper], bins=bins, color=plots.PALETTE["blue"], alpha=0.6, label="shrunk, lambda = 0.5")
ax.set_xlabel("correlation between two unrelated genes (n = 10)")
ax.set_ylabel("pairs")
ax.set_title("With 10 samples, large correlations happen by chance")
ax.legend()
course.show(fig, "shrinkage")

# %% [markdown]
# **What you see.** All 1,225 pairs are truly unrelated, yet 85 of them have
# $|r| > 0.6$. The sample matrix has eigenvalues of essentially 0 (it cannot
# be inverted); the shrunk one's smallest eigenvalue is 0.5, so network
# methods can use it. Topic 33 shows how to choose $\lambda$ from the data.
# `np.linalg.eigvalsh` gives the eigenvalues of a symmetric matrix.

# %% [markdown]
# ## 8. Comparing two correlations, and a robust correlation
#
# A clinical paper finds that a lipid marker correlates with plaque
# thickness in women ($r = 0.45$, $n = 150$) but less in men ($r = 0.25$,
# $n = 140$), and writes "the association is stronger in women". Is the
# difference itself real? On the Fisher $z$ scale of Section 1 each
# correlation is nearly normal with variance $1/(n - 3)$, so the two are
# compared with a z test (eq. (10.11)):
#
# $$z = \frac{\operatorname{atanh}(r_1) - \operatorname{atanh}(r_2)}{\sqrt{\dfrac{c}{n_1 - 3} + \dfrac{c}{n_2 - 3}}}$$
#
# where $r_1, r_2$ are the two correlations from independent groups of sizes
# $n_1, n_2$, and $c = 1$ for Pearson's $r$. For Spearman's correlation the
# variance is a little larger; a common correction uses $c = 1.06$ (Fieller,
# Hartley and Pearson), and Bonett and Wright (2000) propose a better one.

# %%
# Saved in the course library as biostat/association.py
def compare_correlations(r1, n1, r2, n2, spearman=False):
    """z test for two correlations from independent groups (eq. (10.11)).
    Returns z and the two-sided p-value."""
    c = 1.06 if spearman else 1.0
    z = (np.arctanh(r1) - np.arctanh(r2)) / np.sqrt(c / (n1 - 3) + c / (n2 - 3))
    return z, 2 * stats.norm.sf(abs(z))

# %%
z, p = compare_correlations(0.45, 150, 0.25, 140, spearman=True)
print(f"women r = 0.45 (n = 150), men r = 0.25 (n = 140): z = {z:.2f}, p = {p:.3f}")

# %% [markdown]
# **What you see.** A difference of 0.20 in Spearman's correlation between
# groups of this size is not clearly beyond chance ($p$ above 0.05). "Stronger
# in women" needs this test, not two separate [p-values](../../../docs/terms/p-value.md).
#
# **A different $r$ is not a different slope.** The correlation depends on
# how spread out $x$ is (range restriction, Module 54). If men's marker
# values vary less, their $r$ is smaller even when the marker changes
# plaque by exactly the same amount in both sexes (2,000 people each, so the
# slopes are well estimated):

# %%
women_x = rng.normal(0, 1.0, 2000)
men_x = rng.normal(0, 0.5, 2000)
women_y = 0.5 * women_x + rng.normal(0, 0.8, 2000)
men_y = 0.5 * men_x + rng.normal(0, 0.8, 2000)
for label, x_values, y_values in [("women", women_x, women_y), ("men", men_x, men_y)]:
    slope = np.polyfit(x_values, y_values, 1)[0]
    print(f"{label:>5}: r = {pearson(x_values, y_values):.2f}, slope = {slope:.2f}, SD of the marker = {x_values.std(ddof=1):.2f}")

# %% [markdown]
# **What you see.** Both sexes have a slope near the true 0.5, but the
# correlation in men is much lower, only because their marker varies less.
# To ask whether the *effect* differs, compare slopes (an [interaction](../../../docs/terms/interaction.md) in a
# [linear model](../../../docs/terms/linear-regression.md), Module 12), not correlations.
#
# **A robust correlation.** Pearson's $r$ can be dragged by a single extreme
# sample. Spearman's correlation uses ranks. The **biweight midcorrelation**
# (bicor), used in the WGCNA package (Langfelder and Horvath 2012) and by the
# GrimAge authors (Lu et al. 2019), keeps the values but down-weights points
# far from the median (eq. (10.12)):
#
# $$u_i = \frac{x_i - \operatorname{med}(x)}{9\,\operatorname{MAD}(x)}, \quad w_i = (1 - u_i^2)^2\,\mathbb 1(|u_i| < 1), \quad \tilde x_i = (x_i - \operatorname{med}(x))\,w_i, \qquad \text{bicor} = \frac{\sum_i \tilde x_i \tilde y_i}{\sqrt{\sum_i \tilde x_i^2 \sum_i \tilde y_i^2}}$$
#
# where MAD is the raw median absolute deviation and $\tilde y_i$ is built
# from $y$ in the same way. Points more than 9 MADs from the median get
# weight 0.

# %%
# Saved in the course library as biostat/association.py
def biweight_midcorrelation(x, y):
    """Biweight midcorrelation (eq. (10.12))."""
    def weighted(values):
        values = np.asarray(values, dtype=float)
        median = np.median(values)
        u = (values - median) / (9 * np.median(np.abs(values - median)))
        w = (1 - u ** 2) ** 2 * (np.abs(u) < 1)
        return (values - median) * w
    a, b = weighted(x), weighted(y)
    return np.sum(a * b) / np.sqrt(np.sum(a ** 2) * np.sum(b ** 2))

# %%
x_clean = rng.normal(0, 1, 40)
y_clean = rng.normal(0, 1, 40)                       # no relation
x_out, y_out = np.append(x_clean, 12.0), np.append(y_clean, 12.0)   # one extreme sample
rows = []
for label, xs, ys in [("40 unrelated samples", x_clean, y_clean), ("plus one extreme sample", x_out, y_out)]:
    rows.append({"data": label, "Pearson": pearson(xs, ys), "Spearman": spearman(xs, ys),
                 "bicor": biweight_midcorrelation(xs, ys)})
course.show_table(pd.DataFrame(rows), digits=3)

# %% [markdown]
# **What you see.** Without the extreme sample all three are near 0. One
# extreme sample makes Pearson's $r$ large; Spearman's changes much less, and
# bicor ignores the point entirely, because it lies far beyond 9 MADs.
#

# %% [markdown]
# ## What to take away
#
# 1. $r$ measures how well a straight line fits; plot first, and use
#    Spearman or Kendall for curved or outlier-prone data.
# 2. Report $r$ with its Fisher-z interval; small samples give wide ones.
#    Compare two correlations with a z test, and remember that $r$ depends
#    on the spread of $x$: compare slopes to compare effects.
# 3. Partial correlation separates direct links from links through a third
#    variable; the precision matrix gives them all at once.
# 4. Do not pool repeated measures (Simpson's paradox), and do not use $r$
#    to judge agreement: use Bland-Altman and Lin's CCC.
# 5. With many genes, cluster the correlation heatmap to see modules, and
#    shrink the matrix when genes outnumber samples.
#
# ## Sources
#
# - Bakdash JZ, Marusich LR (2017). Repeated measures correlation. *Frontiers in Psychology* 8:456. [doi](https://doi.org/10.3389/fpsyg.2017.00456)
# - Bonett DG, Wright TA (2000). Sample size requirements for estimating Pearson, Kendall and Spearman correlations. *Psychometrika* 65(1):23-28. [doi](https://doi.org/10.1007/BF02294183)
# - de la Fuente A, Bing N, Hoeschele I, Mendes P (2004). Discovery of meaningful associations in genomic data using partial correlation coefficients. *Bioinformatics* 20(18):3565-3574. [doi](https://doi.org/10.1093/bioinformatics/bth445)
# - Giavarina D (2015). Understanding Bland Altman analysis. *Biochemia Medica* 25(2):141-151. [doi](https://doi.org/10.11613/BM.2015.015)
# - Kievit RA, Frankenhuis WE, Waldorp LJ, Borsboom D (2013). Simpson's paradox in psychological science: a practical guide. *Frontiers in Psychology* 4:513. [doi](https://doi.org/10.3389/fpsyg.2013.00513)
# - Langfelder P, Horvath S (2012). Fast R functions for robust correlations and hierarchical clustering. *Journal of Statistical Software* 46(11):1-17. [doi](https://doi.org/10.18637/jss.v046.i11)
# - Lin LI (1989). A concordance correlation coefficient to evaluate reproducibility. *Biometrics* 45(1):255-268. [doi](https://doi.org/10.2307/2532051)
# - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
# - Schafer J, Strimmer K (2005). A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. *Statistical Applications in Genetics and Molecular Biology* 4(1):32. [doi](https://doi.org/10.2202/1544-6115.1175)
# - Schober P, Boer C, Schwarte LA (2018). Correlation coefficients: appropriate use and interpretation. *Anesthesia and Analgesia* 126(5):1763-1768. [doi](https://doi.org/10.1213/ANE.0000000000002864)
#
# **Next:** [Module 11 Linear models](11_linear_models.ipynb).
