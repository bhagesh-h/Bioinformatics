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
# # Module 14: Mixed, multilevel, and repeated-measures models
#
# **Curriculum link:** Topic 14, equations (14.1)-(14.8)
# ([Topic 14](../../../docs/topics/topic-14-mixed-multilevel-and-repeated-measures-models.md))
# **Assumes:** `01`, `11`, `13`.
# **Reading order:** step 24 of 72, about 120 minutes.
#
# **Next:** [Module 49 Curves, qPCR and derived quantities](49_dose_response_and_qpcr.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 01 showed that 30 cells from one mouse are not 30
# mice. Cells from the same mouse are alike, so they carry less information
# than their number suggests. Module 11 gave us the [linear model](../../../docs/terms/linear-regression.md), which
# assumes that every row of the data is independent of every other row.
#
# Those two facts do not fit together. If we give a linear model 360 cells
# from 12 donors, it believes it has 360 independent facts. This module
# repairs the model. We add one number per donor, the **donor effect**, and
# let the model work out how large these effects are. The result is a
# **[mixed model](../../../docs/terms/mixed-model.md)**. The same idea serves patients measured at several visits,
# mice in litters and samples in hospitals.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | three analyses of the same clustered data, and which one lies | `groupby("donor").agg(...)` |
# | the mixed model and the [covariance](../../../docs/terms/covariance.md) it implies, eqs. (14.1)-(14.3) | a covariance matrix drawn with `imshow` |
# | how the model is fitted, eq. (14.4) | a function built by hand, then `smf.mixedlm` |
# | how far one small experiment can miss | repeating an experiment 2,000 times |
# | partial pooling ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)), eqs. (14.5)-(14.6) | |
# | random slopes for repeated measures | `re_formula="~time"` |
# | the cluster sandwich, eq. (14.8), and when it fails | |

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
from scipy import stats                  # scipy: the t distribution
import statsmodels.formula.api as smf    # statsmodels: reference mixed model
import course                            # course helpers: course.show(), course.show_table()
from biostat import design, models, plots, simulate, testing   # course library

course.setup("14_mixed_models")
rng = np.random.default_rng(14)

# %% [markdown]
# ## 1. One dataset, three analyses
#
# Twelve donors, six per condition, and 30 cells from each. The treatment
# raises the marker by 0.5. Donors differ from each other with a
# [standard deviation](../../../docs/terms/standard-deviation.md) of 0.6, and cells within a donor with a standard deviation
# of 1. `simulate.clustered_sample` from Foundations 2 makes the donor levels
# and the cells; we then add 0.5 to the treated donors.

# %%
n_donors = 12
cells_per_donor = 30
true_effect = 0.5
sd_donor = 0.6
sd_cell = 1.0

values, donor = simulate.clustered_sample(n_donors, cells_per_donor, sd_donor, sd_cell, rng)
treated = (donor >= 6).astype(float)              # donors 0-5 control, 6-11 treated
cells = pd.DataFrame({"donor": donor, "treated": treated, "marker": values + true_effect * treated})
donor_means = cells.groupby("donor").agg(treated=("treated", "first"), marker=("marker", "mean"))

fig, ax = plt.subplots(figsize=(9, 3.8))
for d in range(n_donors):
    y = cells["marker"][cells["donor"] == d]
    colour = plots.PALETTE["red"] if d >= 6 else plots.PALETTE["blue"]
    ax.scatter(d + rng.uniform(-0.2, 0.2, cells_per_donor), y, s=6, alpha=0.4, color=colour)
    ax.plot([d - 0.35, d + 0.35], [y.mean(), y.mean()], color="black", linewidth=2.5)
ax.set_xticks(range(n_donors))
ax.set_xlabel("donor (blue: control, red: treated)")
ax.set_ylabel("marker")
ax.set_title("360 cells, but 12 donors (black bars: donor means)")
course.show(fig, "clustered_data")

# %% [markdown]
# **What you see.** The black bars move up and down from donor to donor,
# even within one colour. That movement is the donor effect. It hits all 30
# cells of a donor at once, so more cells per donor cannot average it away.
#
# Now two analyses we already know. The first treats all 360 cells as
# independent. The second takes one mean per donor and compares 6 means with
# 6 means. (The third, the mixed model, comes in section 3.)

# %%
naive = testing.naive_ttest(cells["marker"].to_numpy(), cells["treated"].to_numpy())
by_donor = testing.unit_level_ttest(cells["marker"].to_numpy(), donor, cells["treated"].to_numpy())
X_cells = np.column_stack([np.ones(len(cells)), cells["treated"]])
X_means = np.column_stack([np.ones(n_donors), donor_means["treated"]])
linear_cells = models.LinearModel(X_cells, cells["marker"].to_numpy(), ["intercept", "treated"])
linear_means = models.LinearModel(X_means, donor_means["marker"].to_numpy(), ["intercept", "treated"])
course.show_table(pd.DataFrame(
    {"estimate": [linear_cells.coef[1], linear_means.coef[1]],
     "standard error": [linear_cells.se[1], linear_means.se[1]],
     "rows used": [360, 12]},
    index=["every cell is independent", "one mean per donor"]), digits=3)

# %% [markdown]
# **What you see.** Both analyses give the same estimate, because every donor
# has the same number of cells. They disagree about its
# [standard error](../../../docs/terms/standard-error.md): the cell-level one is several times smaller. It is
# smaller because the model was told a falsehood, that it has 360 independent
# rows. The second analysis is honest, and it is the
# [pseudobulk](../../../docs/terms/pseudobulk.md) idea of single-cell work.
#
# Neither estimate has to be close to 0.5. With 12 donors, luck decides a
# lot. Section 4 shows how much.

# %% [markdown]
# ## 2. The model: one extra number per donor
#
# Write the marker of cell $i$ from donor $j$ as
#
# $$y_{ij} = \beta_0 + \beta_1 x_j + b_j + \varepsilon_{ij}, \qquad b_j \sim \mathcal{N}(0, \sigma_b^2), \quad \varepsilon_{ij} \sim \mathcal{N}(0, \sigma_e^2)$$
#
# where $x_j$ is 1 for a treated donor and 0 otherwise, $\beta_0$ is the
# control mean, $\beta_1$ the treatment effect, $b_j$ the effect of donor $j$
# and $\varepsilon_{ij}$ the noise of the single cell. $\sigma_b^2$ is the
# [variance](../../../docs/terms/variance.md) between donors and $\sigma_e^2$ the variance between cells of one
# donor.
#
# The two kinds of terms have names:
#
# - **[Fixed effects](../../../docs/terms/fixed-and-random-effects.md)**, $\beta_0$ and $\beta_1$: the questions we ask. We want
#   their values.
# - **Random effects**, $b_j$: these 12 donors are a sample from many possible
#   donors. We mostly want to know how much donors vary, $\sigma_b^2$.
#
# A model with both is a *mixed* model. For all rows at once it reads
# (eq. (14.1)) $\mathbf y = \mathbf X\boldsymbol\beta + \mathbf Z\mathbf b +
# \boldsymbol\varepsilon$, where $\mathbf X$ is the
# [design matrix](../../../docs/terms/design-matrix.md) of Module 11 and $\mathbf Z$ has one column per donor, with a
# 1 in the rows of that donor.
#
# Two cells from the same donor share $b_j$. That makes them correlated. The
# covariance of all rows is (eq. (14.2))
#
# $$\mathbf V = \sigma_b^2\,\mathbf Z\mathbf Z^\top + \sigma_e^2\,\mathbf I$$
#
# where $\mathbf I$ is the identity matrix. In words: the variance of one cell
# is $\sigma_b^2 + \sigma_e^2$, the covariance of two cells is $\sigma_b^2$ if
# they come from the same donor, and 0 if they do not. The
# [correlation](../../../docs/terms/correlation.md) of two cells from one donor is therefore (eq. (14.3))
#
# $$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}$$
#
# the [intraclass correlation](../../../docs/terms/intraclass-correlation.md) (ICC) of Module 01. Let us draw both
# assumptions, for 4 donors with 5 cells each.

# %%
small_donor = np.repeat(np.arange(4), 5)
Z = (small_donor[:, None] == np.arange(4)[None, :]).astype(float)     # one column per donor
V_mixed = sd_donor ** 2 * Z @ Z.T + sd_cell ** 2 * np.eye(20)
V_linear = (sd_donor ** 2 + sd_cell ** 2) * np.eye(20)

fig, axes = plt.subplots(1, 2, figsize=(9, 4))
for ax, matrix, title in [(axes[0], V_linear, "Linear model: every cell stands alone"),
                          (axes[1], V_mixed, "Mixed model: donors form blocks")]:
    picture = ax.imshow(matrix, cmap="Blues", vmin=0, vmax=1.4)
    ax.set_xticks(np.arange(2, 20, 5), [f"donor {d}" for d in range(4)])
    ax.set_yticks(np.arange(2, 20, 5), [f"donor {d}" for d in range(4)])
    ax.grid(False)
    ax.set_title(title, fontsize=10)
fig.colorbar(picture, ax=axes[1], label="covariance of two cells")
course.show(fig, "covariance_blocks")
print(f"correlation of two cells from one donor: {design.intraclass_correlation(sd_donor, sd_cell):.3f}")

# %% [markdown]
# `small_donor[:, None] == np.arange(4)[None, :]` compares every cell with
# every donor number and gives a table of True and False, which is
# $\mathbf Z$. **What you see.** Each row and each column is one cell. On the
# left only the diagonal is filled: a cell varies with itself and with nothing
# else. On the right each donor is a pale square: its cells vary together.
# The whole difference between the two models is these squares.

# %% [markdown]
# ## 3. Fitting the model by hand
#
# If we knew the two variances, the rest would be easy. We would weight the
# rows by the inverse of $\mathbf V$, which is called
# **generalised [least squares](../../../docs/terms/least-squares.md)** (eq. (14.4)):
#
# $$\hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf V^{-1}\mathbf X)^{-1}\mathbf X^\top\mathbf V^{-1}\mathbf y, \qquad \operatorname{Var}(\hat{\boldsymbol\beta}) = (\mathbf X^\top\mathbf V^{-1}\mathbf X)^{-1}$$
#
# With $\mathbf V = \sigma^2\mathbf I$ this is the least squares of Module 11.
#
# We do not know the variances, so we try values and keep the ones that make
# the data most likely. Only the ratio $\lambda = \sigma_b^2/\sigma_e^2$ needs
# a search; for each $\lambda$ the best $\sigma_e^2$ follows from a formula.
# The score we maximise is the **restricted [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md)** (REML):
#
# $$\ell_R(\lambda) = -\tfrac{1}{2}\Big[(n - p)\log\hat\sigma_e^2(\lambda) + \textstyle\sum_j \log(1 + n_j\lambda) + \log\left|\mathbf X^\top\mathbf W\mathbf X\right|\Big] + \text{constant}$$
#
# where $n$ is the number of rows, $p$ the number of fixed effects, $n_j$ the
# number of cells of donor $j$, $\mathbf W = \sigma_e^2\mathbf V^{-1}$ and
# $\hat\sigma_e^2(\lambda)$ the weighted [residual](../../../docs/terms/residual.md) sum of squares divided by
# $n - p$. "Restricted" means that it pays for the $p$ fixed effects. This is
# the same repair as dividing by $n - 1$ instead of $n$ in a variance.
#
# One shortcut makes this fast. Multiplying by $\mathbf W$ only needs donor
# means: subtract from every value the fraction $n_j\lambda/(1 + n_j\lambda)$
# of its donor mean. No large matrix has to be inverted.

# %%
# Saved in the course library as biostat/models.py
def random_intercept_model(X, y, cluster, df=None):
    """Mixed model with one random intercept per cluster, fitted by REML.

    X        design matrix of the fixed effects, one row per observation
    y        the outcome
    cluster  the cluster (donor, patient, ...) of each row
    df       degrees of freedom for the t distribution of the p-values;
             default: number of clusters minus number of fixed effects, which
             suits effects that are constant within a cluster
    Returns a dictionary: coef, se, t, p (t distribution), p_normal,
    var_between, var_within, icc and cluster_effects (shrunken, eq. (14.6)).
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    names, index = np.unique(cluster, return_inverse=True)
    sizes = np.bincount(index)
    n, p = X.shape

    def weighted(columns, ratio):
        """W times `columns`: take away part of each cluster mean."""
        fraction = sizes * ratio / (1 + sizes * ratio)
        sums = np.zeros((len(sizes), columns.shape[1]))
        np.add.at(sums, index, columns)
        return columns - (fraction / sizes)[index, None] * sums[index]

    def solve(ratio):
        WX = weighted(X, ratio)
        information = X.T @ WX
        coef = np.linalg.solve(information, WX.T @ y)
        residuals = y - X @ coef
        var_within = residuals @ weighted(residuals[:, None], ratio)[:, 0] / (n - p)
        score = -0.5 * ((n - p) * np.log(var_within) + np.sum(np.log(1 + sizes * ratio))
                        + np.linalg.slogdet(information)[1])
        return score, coef, information, residuals, var_within

    # search the ratio on a log scale, then compare with "no cluster effect"
    best = optimize.minimize_scalar(lambda log_ratio: -solve(np.exp(log_ratio))[0], bounds=(-12, 8), method="bounded")
    ratio = np.exp(best.x) if -best.fun > solve(0.0)[0] else 0.0
    _, coef, information, residuals, var_within = solve(ratio)
    se = np.sqrt(var_within * np.diag(np.linalg.inv(information)))
    t = coef / se
    df = len(sizes) - p if df is None else df
    raw = np.bincount(index, weights=residuals) / sizes
    return {"coef": coef, "se": se, "t": t, "df": df,
            "p": 2 * stats.t.sf(np.abs(t), df), "p_normal": 2 * stats.norm.sf(np.abs(t)),
            "var_between": ratio * var_within, "var_within": var_within, "icc": ratio / (1 + ratio),
            "cluster_effects": dict(zip(names.tolist(), sizes * ratio / (1 + sizes * ratio) * raw))}

# %% [markdown]
# Three pieces are new. `np.unique(..., return_inverse=True)` gives the donor
# names and, for every row, the position of its donor in that list.
# `np.add.at(sums, index, columns)` adds each row to the total of its donor.
# `optimize.minimize_scalar` (scipy, loaded for the library in Module 48)
# searches one number between two bounds.
#
# We now fit our 360 cells and check the answer against `statsmodels`.

# %%
ours = models.random_intercept_model(X_cells, cells["marker"], cells["donor"])
reference = smf.mixedlm("marker ~ treated", cells, groups=cells["donor"]).fit(reml=True)
course.check(ours["coef"][1], reference.params["treated"], tol=1e-4, what="the treatment effect")
course.check(ours["se"][1], reference.bse["treated"], tol=1e-3, what="its standard error")
print(f"variance between donors {ours['var_between']:.3f} (true {sd_donor ** 2:.2f}), "
      f"within donors {ours['var_within']:.3f} (true {sd_cell ** 2:.2f}), ICC {ours['icc']:.3f}")

course.show_table(pd.DataFrame(
    {"estimate": [linear_cells.coef[1], linear_means.coef[1], ours["coef"][1]],
     "standard error": [linear_cells.se[1], linear_means.se[1], ours["se"][1]],
     "p-value": [f"{p:.2g}" for p in (naive, by_donor, ours["p"][1])]},
    index=["every cell is independent", "one mean per donor", "mixed model"]), digits=4)

# %% [markdown]
# **What you see.** Our function and `statsmodels` agree. The mixed model used
# all 360 cells, yet it reports the same standard error as the 12 donor means.
# It found the donor differences in the data and allowed for them. For equal
# numbers of cells per donor the two honest analyses always agree like this.
#
# **Which distribution for the [p-value](../../../docs/terms/p-value.md)?** The estimate divided by its
# standard error is a $t$ value. We compare it with a
# [$t$ distribution](../../../docs/terms/t-distribution.md) with 10 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md): 12 donors minus 2 fixed
# effects. `statsmodels` uses the [normal distribution](../../../docs/terms/normal-distribution.md) instead, which assumes
# that the variances are known exactly. With few donors they are not. Luke
# (2017) compared the options by simulation: normal p-values fall below 0.05
# too often in small samples, while the Kenward-Roger and Satterthwaite
# degrees of freedom stay close to 5%. For our balanced design those methods
# also give 10.

# %% [markdown]
# ### Example 1: The design effect, from the fitted model
#
# **Goal.** Module 01 said that [clustering](../../../docs/terms/clustering.md) inflates the variance of a mean by
# the [design effect](../../../docs/terms/design-effect.md) $1 + (m - 1)\rho$, with $m$ cells per donor. Compute it
# from the fitted ICC. Its square root should be the ratio of the honest to
# the naive standard error.

# %%
fitted_effect = design.design_effect(cells_per_donor, ours["icc"])
true_icc = design.intraclass_correlation(sd_donor, sd_cell)
print(f"fitted ICC {ours['icc']:.3f}, design effect {fitted_effect:.1f}, square root {np.sqrt(fitted_effect):.2f}")
print(f"standard errors: honest / naive = {ours['se'][1] / linear_cells.se[1]:.2f}")
print(f"true ICC {true_icc:.3f}, true design effect {design.design_effect(cells_per_donor, true_icc):.1f}")

# %% [markdown]
# **What you see.** The two ratios nearly agree. The fitted ICC is not equal
# to the true one, because 12 donors give only a rough idea of how much
# donors vary.
#
# **Why.** The mixed model is the rule of Module 01, built into a model. It
# also works when donors have different numbers of cells, where the simple
# formula does not.

# %% [markdown]
# ## 4. How far can one experiment miss?
#
# Our estimate came from one draw of 12 donors. The spread of such estimates
# is known from eq. (1.5): the difference of two means of 6 donors has the
# standard deviation
#
# $$\sqrt{\tfrac{2}{6}\left(\sigma_b^2 + \sigma_e^2/m\right)} = \sqrt{\tfrac{2}{6}\left(0.36 + 1/30\right)} = 0.36$$
#
# That is almost as large as the effect of 0.5. To see it, we repeat the whole
# experiment 2,000 times. Then we repeat it with **no** treatment effect and
# count how often each analysis still reports p < 0.05.

# %%
def one_experiment(effect, rng, donors_per_group=6, per_donor=30):
    """Simulate one experiment. Returns the estimate and the p-value of each analysis."""
    y, unit = simulate.clustered_sample(2 * donors_per_group, per_donor, sd_donor, sd_cell, rng)
    x = (unit >= donors_per_group).astype(float)
    y = y + effect * x
    mixed = models.random_intercept_model(np.column_stack([np.ones(len(y)), x]), y, unit)
    return {"estimate": mixed["coef"][1],
            "every cell is independent": testing.naive_ttest(y, x),
            "mixed model, normal p": mixed["p_normal"][1],
            "mixed model, t with 10 df": mixed["p"][1],
            "one mean per donor": testing.unit_level_ttest(y, unit, x)}

with_effect = pd.DataFrame([one_experiment(0.5, rng) for _ in range(2000)])
no_effect = pd.DataFrame([one_experiment(0.0, rng) for _ in range(2000)])
estimates = with_effect["estimate"]
print(f"standard deviation of the 2,000 estimates: {estimates.std():.2f}")
print(f"middle 95% of the estimates: {estimates.quantile(0.025):.2f} to {estimates.quantile(0.975):.2f}")
false_positives = (no_effect.drop(columns="estimate") < 0.05).mean()
course.show_table(false_positives.rename("false positive rate").to_frame(), digits=3)

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
left.hist(estimates, bins=50, color=plots.PALETTE["blue"])
left.axvline(0.5, color="black", linestyle="--", label="true effect, 0.5")
left.axvline(ours["coef"][1], color=plots.PALETTE["red"], linewidth=2, label="our experiment")
left.set_xlabel("estimated effect")
left.set_ylabel("number of experiments")
left.set_title("The same experiment, 2,000 times")
left.legend(fontsize=8)
right.barh(false_positives.index[::-1], false_positives[::-1],
           color=[plots.PALETTE[c] for c in ["green", "green", "orange", "red"]])
right.axvline(0.05, color="black", linestyle="--")
right.set_xlabel("share of p < 0.05 when nothing happens")
right.set_title("Only the donor-aware analyses keep to 5%")
fig.tight_layout()
course.show(fig, "repeated_experiments")

# %% [markdown]
# **What you see.** Left: the estimates centre on 0.5, but single experiments
# run from below 0 to above 1. A small study can report an effect that is far
# too large, or that points the wrong way. Gelman and Carlin (2014) call these
# type M (magnitude) and type S (sign) errors.
#
# Right: treating cells as independent gives a "discovery" in about half of
# the experiments in which nothing happened. The mixed model with normal
# p-values is much better but still above 5%. The mixed model with the $t$
# distribution and the donor means are both close to 5%.
#
# This mistake is common. Aarts et al. (2014) looked at 314 papers in leading
# neuroscience journals and found nested data like ours in 53% of them. They also
# showed that ignoring the nesting can push the false positive rate up to 80%.

# %% [markdown]
# ## 5. Partial pooling: small donors borrow from the rest
#
# So far every donor had 30 cells. In real data one donor has 2 cells and
# another 80. How should we estimate the level of the donor with 2 cells? Its
# own mean is unbiased but very noisy. The mean of all donors is steady but
# ignores that this donor may differ. The mixed model takes a weighted
# compromise (eq. (14.6)):
#
# $$\hat b_j = \underbrace{\frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2/n_j}}_{\text{fraction kept}}\;\big(\bar y_j - \hat\mu_j\big)$$
#
# where $\hat b_j$ is the predicted effect of donor $j$, $n_j$ its number of
# cells, $\bar y_j$ its raw mean and $\hat\mu_j$ the mean that the fixed
# effects predict for it. The fraction is close to 1 when the donor has many
# cells and close to 0 when it has few. Pulling a noisy value toward the
# centre is called **shrinkage**.

# %%
cell_counts = np.array([2, 3, 5, 8, 12, 20, 40, 80, 2, 4, 30, 60])
unequal_donor = np.repeat(np.arange(12), cell_counts)
true_level = rng.normal(0, 0.5, 12)
y_unequal = true_level[unequal_donor] + rng.normal(0, 1.5, len(unequal_donor))
unequal_fit = models.random_intercept_model(np.ones((len(y_unequal), 1)), y_unequal, unequal_donor)
overall = unequal_fit["coef"][0]
raw_level = pd.Series(y_unequal).groupby(unequal_donor).mean().to_numpy() - overall
shrunken = np.array(list(unequal_fit["cluster_effects"].values()))

fig, ax = plt.subplots(figsize=(8, 4))
for d in range(12):
    ax.annotate("", xy=(cell_counts[d], shrunken[d]), xytext=(cell_counts[d], raw_level[d]),
                arrowprops={"arrowstyle": "->", "color": plots.PALETTE["grey"]})
ax.scatter(cell_counts, raw_level, color=plots.PALETTE["red"], zorder=3, label="raw donor mean")
ax.scatter(cell_counts, shrunken, color=plots.PALETTE["blue"], zorder=3, label="after shrinkage")
ax.axhline(0, color="black", linewidth=1)
ax.set_xscale("log")
ax.set_xticks([2, 5, 10, 20, 50, 80], ["2", "5", "10", "20", "50", "80"])
ax.minorticks_off()
ax.set_xlabel("cells from this donor")
ax.set_ylabel("donor level minus overall mean")
ax.set_title("The fewer the cells, the stronger the pull toward the overall mean")
ax.legend(fontsize=8)
course.show(fig, "partial_pooling")

# %% [markdown]
# **What you see.** Each arrow starts at the raw mean (red) and ends at the
# shrunken value (blue). On the left, donors with few cells move far. On the
# right, donors with many cells barely move.
#
# Laird and Ware (1982) introduced this family of models for repeated
# measurements and described the estimates as a mix of empirical Bayes and
# maximum likelihood. Module 33 builds on the same idea, and Applied 20 uses
# it to steady the variances of thousands of genes.
#
# Is shrinkage really better? One dataset cannot tell, so we repeat it and
# measure how far each estimate is from the true donor level.

# %%
def pooling_errors(rng):
    """Squared errors of three estimates of the donor levels, one row per donor."""
    level = rng.normal(0, 0.5, 12)
    y = level[unequal_donor] + rng.normal(0, 1.5, len(unequal_donor))
    fit = models.random_intercept_model(np.ones((len(y), 1)), y, unequal_donor)
    own_mean = np.bincount(unequal_donor, weights=y) / cell_counts
    pooled = fit["coef"][0] + np.array(list(fit["cluster_effects"].values()))
    return np.column_stack([(own_mean - level) ** 2, (fit["coef"][0] - level) ** 2, (pooled - level) ** 2])

errors = np.sqrt(np.mean([pooling_errors(rng) for _ in range(1000)], axis=0))
few = cell_counts <= 5
course.show_table(pd.DataFrame(
    [np.sqrt(np.mean(errors[few] ** 2, axis=0)), np.sqrt(np.mean(errors[~few] ** 2, axis=0))],
    index=["donors with 2-5 cells", "donors with 8-80 cells"],
    columns=["own mean", "overall mean for all", "shrunken"]), digits=2)

# %% [markdown]
# **What you see.** The numbers are typical errors, so smaller is better. For
# donors with few cells, their own mean is the worst choice. For donors with
# many cells, using the overall mean is the worst choice. The shrunken value
# is the best in both rows, and nobody had to tell it which donors to distrust.

# %% [markdown]
# ### Example 2: The fraction kept, by hand
#
# **Goal.** With $\sigma_b^2 = 0.25$ and $\sigma_e^2 = 2.25$ (the values used
# above), compute the fraction kept for donors with 2, 10 and 80 cells.

# %%
for n_j in [2, 10, 80]:
    print(f"{n_j:>2} cells: {0.25 / (0.25 + 2.25 / n_j):.2f} of the raw deviation is kept")

# %% [markdown]
# **What you see.** 0.18, 0.53 and 0.90.
#
# **Why.** A mean of 2 cells has noise variance $2.25/2 = 1.125$, more than
# four times the variance between donors. Most of what makes that donor look
# special is noise, so most of it is removed.

# %% [markdown]
# ## 6. Repeated measures: when the slope differs too
#
# Now 20 patients, each measured at 6 visits. Patients start at different
# levels, as donors did. They also *change* at different speeds. A model with
# only a donor intercept allows for the first difference and not for the
# second. We add a second random effect, one slope per patient:
#
# $$y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i})\,t_{ij} + \varepsilon_{ij}$$
#
# where $y_{ij}$ is the value of patient $i$ at visit $j$, $t_{ij}$ the time,
# $\beta_1$ the average slope, and $b_{0i}$ and $b_{1i}$ how far patient $i$
# is from the average intercept and slope. In `statsmodels` this is
# `re_formula="~time"`.
#
# There is also a simple honest analysis, the counterpart of the donor means:
# fit one line per patient, then analyse the 20 slopes as 20 independent
# numbers. Matthews et al. (1990) recommend such **summary measures** for
# repeated measurements in medical studies.

# %%
n_patients = 20
visits = np.arange(6)

def simulate_visits(average_slope, rng):
    """One row per patient and visit; patients differ in level and in slope."""
    level = rng.normal(5, 1, n_patients)
    slope = rng.normal(average_slope, 0.4, n_patients)
    y = level[:, None] + slope[:, None] * visits[None, :] + rng.normal(0, 0.5, (n_patients, 6))
    return pd.DataFrame({"patient": np.repeat(np.arange(n_patients), 6), "time": np.tile(visits, n_patients),
                         "y": y.ravel()})

long = simulate_visits(0.3, rng)
intercept_only = models.random_intercept_model(
    np.column_stack([np.ones(120), long["time"]]), long["y"], long["patient"], df=99)
with_slopes = smf.mixedlm("y ~ time", long, groups=long["patient"], re_formula="~time").fit(reml=True)

def patient_slopes(data):
    """The least-squares slope of each patient."""
    centred = visits - visits.mean()
    return data["y"].to_numpy().reshape(n_patients, 6) @ centred / np.sum(centred ** 2)

slopes = patient_slopes(long)
course.show_table(pd.DataFrame(
    {"average slope": [intercept_only["coef"][1], with_slopes.params["time"], slopes.mean()],
     "standard error": [intercept_only["se"][1], with_slopes.bse["time"], slopes.std(ddof=1) / np.sqrt(n_patients)]},
    index=["random intercept only", "random intercept and slope", "one slope per patient, then their mean"]), digits=4)

fig, ax = plt.subplots(figsize=(7, 4))
for _, one in long.groupby("patient"):
    ax.plot(one["time"], one["y"], color=plots.PALETTE["light"])
ax.plot(visits, with_slopes.params["Intercept"] + with_slopes.params["time"] * visits, color=plots.PALETTE["red"],
        linewidth=3, label="average line")
ax.set_xlabel("visit")
ax.set_ylabel("y")
ax.set_title("20 patients: different levels and different slopes")
ax.legend(fontsize=8)
course.show(fig, "random_slopes")

# %% [markdown]
# **What you see.** The grey lines fan out: some patients rise, some fall. All
# three analyses give the same average slope. The model with only a random
# intercept reports a standard error about half as large as the other two. It
# assumes that all patients share one slope, so it takes 120 values as strong
# evidence about it. The other two know that there are only 20 slopes.
#
# What does this cost? We set the average slope to 0 and count false
# positives, as in section 4.

# %%
def slope_pvalues(rng):
    """p-values for the average slope when its true value is 0."""
    data = simulate_visits(0.0, rng)
    X = np.column_stack([np.ones(120), data["time"]])
    return [models.random_intercept_model(X, data["y"], data["patient"], df=99)["p"][1],
            stats.ttest_1samp(patient_slopes(data), 0).pvalue]

rates = np.mean(np.array([slope_pvalues(rng) for _ in range(1000)]) < 0.05, axis=0)
print(f"false positive rate: random intercept only {rates[0]:.0%}, one slope per patient {rates[1]:.0%}")

# %% [markdown]
# **What you see.** With only a random intercept, the test reports a trend in
# about 3 of 10 studies in which there is none. The summary measure keeps to 5%.
#
# **Rule.** If an effect can differ between patients and you test that effect,
# give it a random slope. Barr et al. (2013) showed by simulation that mixed
# models generalise best when they contain every random effect that the design
# calls for, and that models with only random intercepts do worse.

# %% [markdown]
# ## 7. The cluster sandwich needs many clusters
#
# There is another way to get honest standard errors. Fit the ordinary model,
# then repair only its standard errors, by looking at how the residuals of
# each cluster add up. Module 11 used this idea for unequal variances. For
# clusters it reads (eq. (14.8), for a linear model with a simple working
# covariance)
#
# $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = (\mathbf X^\top\mathbf X)^{-1}\Big(\sum_{j=1}^{J}\mathbf X_j^\top\mathbf e_j\mathbf e_j^\top\mathbf X_j\Big)(\mathbf X^\top\mathbf X)^{-1}$$
#
# where $J$ is the number of clusters, and $\mathbf X_j$ and $\mathbf e_j$ are
# the rows of the design matrix and the residuals of cluster $j$. The two
# outer terms are the bread and the sum is the meat, hence **sandwich**.
# **Generalised estimating equations** (GEE) use it for counts and yes/no
# outcomes too.
#
# It needs no assumption about how the cells of a donor are correlated. The
# price: it learns the variance from $J$ clusters, so $J$ must be large.

# %%
# Saved in the course library as biostat/models.py
def cluster_sandwich(X, residuals, cluster):
    """Standard errors that allow for correlation within clusters (eq. (14.8)
    with an independence working covariance)."""
    _, index = np.unique(cluster, return_inverse=True)
    bread = np.linalg.inv(X.T @ X)
    cluster_scores = np.zeros((index.max() + 1, X.shape[1]))
    np.add.at(cluster_scores, index, X * residuals[:, None])      # one row per cluster: X_j' e_j
    return np.sqrt(np.diag(bread @ (cluster_scores.T @ cluster_scores) @ bread))

# %%
def few_cluster_pvalues(n_clusters, rng):
    """No true effect; p-values from the sandwich and from the mixed model with a t distribution."""
    y, unit = simulate.clustered_sample(n_clusters, 10, 1.0, 1.0, rng)
    X = np.column_stack([np.ones(len(y)), unit % 2])
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    se = models.cluster_sandwich(X, y - X @ coef, unit)
    return [2 * stats.norm.sf(abs(coef[1] / se[1])), models.random_intercept_model(X, y, unit)["p"][1]]

cluster_numbers = [6, 10, 20, 40, 80]
rates = np.array([np.mean(np.array([few_cluster_pvalues(J, rng) for _ in range(2000)]) < 0.05, axis=0)
                  for J in cluster_numbers])
course.show_table(pd.DataFrame(rates, index=pd.Index(cluster_numbers, name="clusters"),
                               columns=["sandwich", "mixed model, t"]), digits=3)

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.plot(cluster_numbers, rates[:, 0], "o-", color=plots.PALETTE["red"], label="sandwich, normal p-values")
ax.plot(cluster_numbers, rates[:, 1], "s-", color=plots.PALETTE["green"], label="mixed model, t p-values")
ax.axhline(0.05, color="black", linestyle="--", linewidth=1)
ax.set_ylim(0, None)
ax.set_xlabel("number of clusters")
ax.set_ylabel("false positive rate")
ax.set_title("The sandwich needs many clusters")
ax.legend(fontsize=8)
course.show(fig, "sandwich_clusters")

# %% [markdown]
# **What you see.** With 6 clusters the sandwich raises a false alarm three to
# four times as often as promised. The rate falls as clusters are added and is close to 5%
# only with 80. The mixed model with a $t$ distribution is close to 5%
# everywhere. Mancl and DeRouen (2001) saw the same with 10 to 40 subjects: the
# robust test rejected up to 2 to 3 times too often. They proposed a
# correction for it.
#
# An experiment with 6 mice is therefore no place for an uncorrected sandwich.
# A survey with 200 families is.

# %% [markdown]
# ## 8. Which analysis should I use?
#
# | Situation | Use |
# |---|---|
# | Each donor has one condition, similar numbers of cells | one mean per donor and a [t-test](../../../docs/terms/t-test.md) |
# | Very different numbers of cells, or [covariates](../../../docs/terms/covariate.md) that vary within a donor | mixed model with $t$ p-values |
# | Repeated visits, question about change over time | one slope per patient, or a mixed model with random slopes |
# | Many clusters (80 or more), correlation of unknown shape | GEE with the sandwich |
#
# If two honest analyses are possible, start with the simpler one. The mixed
# model earns its place when the data are unbalanced or the question is about
# the variation itself.

# %% [markdown]
# ## What to take away
#
# 1. Rows from one donor share that donor's effect, so they are correlated. A
#    model that ignores this reports standard errors that are too small.
# 2. A mixed model adds one random effect per donor and estimates how much
#    donors vary. For equal numbers of cells it agrees with the donor means.
# 3. With few donors take p-values from a $t$ distribution, not the normal.
# 4. A correct analysis of 12 donors is still a rough answer.
# 5. Shrinkage pulls noisy donor means toward the centre, and the pull is
#    strongest where there is least data.
# 6. If you test an effect that differs between patients, give it a random
#    slope, or analyse one slope per patient.
# 7. The cluster sandwich needs many clusters.
#
# ## Sources
#
# - Aarts E, et al. (2014). A solution to dependency: using multilevel analysis to accommodate nested data. *Nature Neuroscience* 17:491-496. [doi](https://doi.org/10.1038/nn.3648)
# - Barr DJ, Levy R, Scheepers C, Tily HJ (2013). Random effects structure for confirmatory hypothesis testing: keep it maximal. *Journal of Memory and Language* 68(3):255-278. [doi](https://doi.org/10.1016/j.jml.2012.11.001)
# - Gelman A, Carlin J (2014). Beyond power calculations: assessing Type S (sign) and Type M (magnitude) errors. *Perspectives on Psychological Science* 9(6):641-651. [doi](https://doi.org/10.1177/1745691614551642)
# - Laird NM, Ware JH (1982). Random-effects models for longitudinal data. *Biometrics* 38(4):963-974. [PubMed](https://pubmed.ncbi.nlm.nih.gov/7168798/)
# - Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
# - Mancl LA, DeRouen TA (2001). A covariance estimator for GEE with improved small-sample properties. *Biometrics* 57(1):126-134. [doi](https://doi.org/10.1111/j.0006-341x.2001.00126.x)
# - Matthews JN, Altman DG, Campbell MJ, Royston P (1990). Analysis of serial measurements in medical research. *BMJ* 300(6719):230-235. [doi](https://doi.org/10.1136/bmj.300.6719.230)
#
# **Next:** [Module 49 Curves, qPCR and derived quantities](49_dose_response_and_qpcr.ipynb).
