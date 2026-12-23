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
# # Foundations 6: Connecting variables
#
# **Curriculum link:** Part 0, §0.9, equations (0.41)-(0.43)
# ([0.9 How statistics connects variables](../../../docs/topics/basics-09-how-statistics-connects-variables.md))
# **Assumes:** `F1`-`F5`.
# **Reading order:** step 6 of 74, about 105 minutes.
#
# **Next:** [Foundations 7: A little more maths, and one gene](F7_maths_and_one_gene.ipynb).

# %% [markdown]
# ## Where we are
#
# F1 to F5 looked at one variable at a time: a weight, a count, a difference
# between two groups. Most questions in biology are about how one
# [variable](../../../docs/terms/variable.md) depends on another. Does the drug
# lower the marker? Does expression rise with age? Nearly every method in the
# rest of the course is one equation (eq. (0.43)):
#
# $$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \cdots + \beta_p X_p + \varepsilon$$
#
# where $Y$ is the [outcome](../../../docs/terms/outcome.md), $X_1, \dots, X_p$
# the [predictors](../../../docs/terms/predictor.md), $\beta_0$ the baseline
# (the expected $Y$ when every $X$ is 0), $\beta_j$ the change in expected $Y$
# per unit of $X_j$ with the other predictors held fixed, and $\varepsilon$
# what the predictors do not explain. This notebook shows what "held fixed"
# does, and which variables should and should not be put in.
#
# On the code side, we meet our first large modelling package, statsmodels.
# Fitting a [model](../../../docs/terms/model.md) there returns an **object**, exactly like the [distribution](../../../docs/terms/distribution.md)
# objects of F3, and we first build the simplest fit ourselves so that the
# package holds no mystery.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [linear regression](../../../docs/terms/linear-regression.md): slope, intercept, [residuals](../../../docs/terms/residual.md) | least squares by hand, then `smf.ols("y ~ x", data).fit()` |
# | a [t-test](../../../docs/terms/t-test.md) is a linear model | a model formula such as `"y ~ group"` |
# | adjusting for a variable | a fitted model is an object: `.params`, `.bse`, `.pvalues` |
# | [confounders](../../../docs/terms/confounder.md), [mediators](../../../docs/terms/mediator.md), [colliders](../../../docs/terms/collider.md), drawn as causal diagrams | a scatter-with-line function and a diagram function for the library |
# | why [randomisation](../../../docs/terms/randomisation.md) beats any analysis | |

# %% [markdown]
# ## 0. Setup
#
# One new import. **statsmodels** fits statistical models;
# `statsmodels.formula.api`, loaded as `smf`, fits them from formulas such as
# `"weight ~ age"`.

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
import statsmodels.formula.api as smf    # statsmodels: fit models from formulas
import course                            # course helpers: course.show(), course.check()
from biostat import plots                # course library

course.setup("F6_connecting_variables")
rng = np.random.default_rng(5)

# %% [markdown]
# ## 1. Fitting a line
#
# Start with one predictor: mouse weight against age,
# $y_i = \beta_0 + \beta_1 x_i + \varepsilon_i$. Which line fits best?
# **[Least squares](../../../docs/terms/least-squares.md)** picks the
# $\hat\beta_0, \hat\beta_1$ that make the sum of squared residuals
# $\sum_i (y_i - \hat y_i)^2$ as small as possible, where
# $\hat y_i = \hat\beta_0 + \hat\beta_1 x_i$ is the fitted value and
# $y_i - \hat y_i$ the **residual** of point $i$: how far it sits above or
# below the line. For one predictor the answer has a closed form:
#
# $$\hat\beta_1 = \frac{\sum_i (x_i - \bar x)(y_i - \bar y)}{\sum_i (x_i - \bar x)^2}, \qquad \hat\beta_0 = \bar y - \hat\beta_1 \bar x$$
#
# where $\bar x$ and $\bar y$ are the means. The slope is how $x$ and $y$
# move together (their [covariance](../../../docs/terms/covariance.md)) divided
# by how much $x$ moves on its own (its variance); the line always passes
# through the point $(\bar x, \bar y)$.
#
# Two library functions. `least_squares_line` is the formula above, typed
# out. `scatter_with_line` draws points, a fitted line and, if asked, the
# residuals as short vertical lines; it will draw every [scatter plot](../../../docs/terms/scatter-plot.md) with a
# line in the course.

# %%
# Saved in the course library as biostat/models.py
def least_squares_line(x, y):
    """Intercept and slope of the least-squares line y = b0 + b1 * x."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    slope = np.sum((x - np.mean(x)) * (y - np.mean(y))) / np.sum((x - np.mean(x)) ** 2)
    intercept = np.mean(y) - slope * np.mean(x)
    return {"intercept": float(intercept), "slope": float(slope)}

# %%
# Saved in the course library as biostat/plots.py
def scatter_with_line(ax, x, y, intercept, slope, residuals=False, color="#2166ac",
                      line_label=None, title="", xlabel="x", ylabel="y"):
    """Points, the line intercept + slope * x, and (optionally) the residuals."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if residuals:
        fitted = intercept + slope * x
        ax.vlines(x, fitted, y, color="#e08214", linewidth=1, label="residuals")
    ax.scatter(x, y, color=color, s=18, zorder=3)
    x_grid = np.linspace(np.min(x), np.max(x), 50)
    label = line_label or f"{intercept:.2f} + {slope:.2f} x"
    ax.plot(x_grid, intercept + slope * x_grid, color="#b2182b", linewidth=2, label=label)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend(fontsize=8)
    return ax

# %% [markdown]
# Sixty mice aged 4 to 20 weeks, with true intercept 14 g and true slope
# 0.6 g per week. We fit the line by hand, then with statsmodels.
#
# | Python | Meaning |
# |---|---|
# | `smf.ols("weight ~ age", data=mice)` | describe the model: weight explained by age, using the columns of `mice`; "ols" is ordinary least squares |
# | `.fit()` | fit it; returns a **results object** |
# | `fit.params`, `fit.bse`, `fit.pvalues` | the [estimates](../../../docs/terms/estimate.md), their [standard errors](../../../docs/terms/standard-error.md), their p-values |
# | `fit.fittedvalues` | the $\hat y_i$ |

# %%
age = rng.uniform(4, 20, 60)
mice = pd.DataFrame({"age": age, "weight": 14 + 0.6 * age + rng.normal(0, 1.4, 60)})

by_hand = least_squares_line(mice["age"], mice["weight"])
fit = smf.ols("weight ~ age", data=mice).fit()

print("by hand:    ", {name: round(value, 4) for name, value in by_hand.items()})
print("statsmodels:", fit.params.round(4).to_dict())
print("the fit is an object of class", type(fit).__name__)
course.show_table(pd.DataFrame({"estimate": fit.params, "SE": fit.bse, "p": fit.pvalues}))

fig, ax = plt.subplots()
plots.scatter_with_line(ax, mice["age"], mice["weight"], by_hand["intercept"], by_hand["slope"],
                        residuals=True, xlabel="age (weeks)", ylabel="weight (g)",
                        title="Least squares: the line with the smallest sum of squared residuals")
course.show(fig, "regression")

# %% [markdown]
# **What you see.** The hand formula and statsmodels give the same line,
# close to the truth (14 and 0.6). statsmodels adds a standard error and a
# [p-value](../../../docs/terms/p-value.md) for each [coefficient](../../../docs/terms/coefficient.md), using the
# ideas of F4 and F5. The slope reads "each extra week adds about 0.6 g on
# average". The orange lines are the residuals that least squares keeps
# small.
#
# Like the F3 distributions, the fit is an object: its class bundles the
# numbers (`params`, `bse`) with methods (`summary()`, `predict()`), and
# every model in the course works this way.

# %% [markdown]
# ## 2. A t-test is a linear model
#
# A straight line on a numeric predictor is one use of the model. The same
# model compares groups. Code the group as $x = 0$ (control) or $x = 1$
# (treated). Then $\beta_0$ is the control [mean](../../../docs/terms/mean.md)
# and $\beta_1$ the difference between the groups, so testing $\beta_1 = 0$
# *is* the two-sample t-test of F5. We check that claim directly.

# %%
groups = pd.DataFrame({"treated": np.repeat([0, 1], 10)})
groups["y"] = 10 + 2 * groups["treated"] + rng.normal(0, 2, 20)

treated_values = groups["y"][groups["treated"] == 1]
control_values = groups["y"][groups["treated"] == 0]
t_test = stats.ttest_ind(treated_values, control_values)
group_fit = smf.ols("y ~ treated", data=groups).fit()

course.show_table(pd.DataFrame({
    "method": ["t-test", "linear model"],
    "difference": [np.mean(treated_values) - np.mean(control_values), group_fit.params["treated"]],
    "t": [t_test.statistic, group_fit.tvalues["treated"]],
    "p": [t_test.pvalue, group_fit.pvalues["treated"]],
}), digits=4)

fig, ax = plt.subplots(figsize=(5.5, 3.6))
jittered = groups["treated"] + rng.uniform(-0.05, 0.05, 20)
plots.scatter_with_line(ax, jittered, groups["y"], group_fit.params["Intercept"],
                        group_fit.params["treated"],
                        line_label=f"intercept {group_fit.params['Intercept']:.2f} (control mean), "
                                   f"slope {group_fit.params['treated']:.2f}",
                        title="The t-test is a regression on a 0/1 variable", xlabel="", ylabel="y")
ax.set_xticks([0, 1], ["control (0)", "treated (1)"])
course.show(fig, "ttest_lm_f6")

# %% [markdown]
# **What you see.** The difference, t and p are identical. The line joins
# the two group means: its intercept is the control mean and its slope is the
# difference. [ANOVA](../../../docs/terms/anova.md),
# [covariate](../../../docs/terms/covariate.md) adjustment and limma are all
# this same model with more columns (Topic 11).

# %% [markdown]
# ## 3. What "adjusting for" does: confounding
#
# Once the model has two predictors, each coefficient means "the effect of
# this one, holding the other fixed". That is what "adjusting for" a variable
# means, and it matters most when a third variable drives both the exposure
# and the outcome.
#
# Such a variable is a **confounder**. If you leave it out, its effect leaks
# into the coefficient of the exposure $X$ (eq. (0.41)):
#
# $$\hat\beta_{X,\ \text{unadjusted}} \approx \beta_X + \beta_C\,\gamma$$
#
# where $\beta_X$ is the true effect of $X$, $\beta_C$ the effect of the
# confounder $C$ on $Y$, and $\gamma$ the slope of $C$ on $X$ (how much $C$
# changes per unit of $X$). The extra term is pure
# [bias](../../../docs/terms/bias.md).
#
# The example: sicker patients get more drug and also have higher marker
# values, and the drug itself does **nothing**. We fit the model without and
# with severity. In a formula, `+` adds a predictor: `"marker ~ dose +
# severity"`.

# %%
severity = rng.normal(0, 1, 300)
dose = severity + rng.normal(0, 0.7, 300)                # sicker patients get more drug
marker = 2 * severity + 0 * dose + rng.normal(0, 1, 300)  # the drug does nothing
patients = pd.DataFrame({"severity": severity, "dose": dose, "marker": marker})

unadjusted = smf.ols("marker ~ dose", data=patients).fit()
adjusted = smf.ols("marker ~ dose + severity", data=patients).fit()
course.show_table(pd.DataFrame({
    "model": ["marker ~ dose", "marker ~ dose + severity"],
    "dose coefficient": [unadjusted.params["dose"], adjusted.params["dose"]],
    "p": [unadjusted.pvalues["dose"], adjusted.pvalues["dose"]],
}), digits=4)

fig, ax = plt.subplots()
points = ax.scatter(dose, marker, c=severity, cmap="coolwarm", s=12)
plt.colorbar(points, ax=ax, label="severity")
dose_grid = np.linspace(np.min(dose), np.max(dose), 20)
ax.plot(dose_grid, unadjusted.params["Intercept"] + unadjusted.params["dose"] * dose_grid,
        color="black", linewidth=2,
        label=f"ignoring severity: slope {unadjusted.params['dose']:.2f}")
ax.set_xlabel("drug dose")
ax.set_ylabel("marker")
ax.set_title("A drug that does nothing looks effective")
ax.legend(loc="upper left")
course.show(fig, "confounding")

# %% [markdown]
# **What you see.** Ignoring severity, the drug "raises" the marker by about
# 1.4 per unit of dose, with a tiny p-value. Adjusting for severity, the
# coefficient drops to about 0. The colours show why: the high-dose patients
# are the red, sick ones. "Adjusting" compares patients *at the same
# severity*.

# %% [markdown]
# ## 4. The four roles, and why "adjust for everything" is wrong
#
# Section 3 makes adjusting look like a safe habit. It is not. A third
# variable $Z$ can play four roles, and the right decision depends on which.
# The roles are easiest to see as **causal diagrams**: each variable is a
# circle and each arrow says "this causes that".
#
# | Role of the third variable | Path | Adjust? |
# |---|---|---|
# | confounder $Z$ | $X \leftarrow Z \rightarrow Y$ | **yes**: removes bias |
# | mediator $Z$ | $X \rightarrow Z \rightarrow Y$ | **no** (for the total effect): removes real signal |
# | collider $Z$ | $X \rightarrow Z \leftarrow Y$ | **never**: creates bias |
# | precision variable $Z$ | $Z \rightarrow Y$ only | yes: no bias, smaller SE |
#
# For a mediator, the total effect splits into a direct part and a part that
# goes through the mediator (eq. (0.42)):
#
# $$\text{total effect} = \beta_X + \alpha_M\,\beta_M$$
#
# where $\beta_X$ is the direct effect, $\alpha_M$ the effect of $X$ on the
# mediator and $\beta_M$ the effect of the mediator on $Y$.
#
# First, a library function that draws such a diagram. It takes a
# dictionary of node positions and a list of arrows; Topics 1, 32 and 45 use
# it again.

# %%
# Saved in the course library as biostat/plots.py
def causal_diagram(ax, positions, arrows, highlight=None, title=""):
    """Draw a causal diagram (a DAG): circles for variables, arrows for causes.

    positions  {"X": (x, y), ...}: where each variable sits
    arrows     [("X", "Y"), ...]: X causes Y
    highlight  a variable to fill in orange (the one being discussed)
    """
    for start, end in arrows:
        (x0, y0), (x1, y1) = positions[start], positions[end]
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops={"arrowstyle": "-|>", "color": "#333333", "linewidth": 1.5,
                                "shrinkA": 16, "shrinkB": 16})
    for name, (x, y) in positions.items():
        face = "#fdb863" if name == highlight else "white"
        ax.scatter(x, y, s=900, color=face, edgecolor="#333333", zorder=3)
        ax.text(x, y, name, ha="center", va="center", fontsize=11, zorder=4)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(-0.6, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title)
    return ax

# %% [markdown]
# Next, a simulator for the four roles. In each, $X$ has a total effect of 1
# on $Y$ (0 in the collider case), and we fit $Y \sim X$ and $Y \sim X + Z$.
# An `if` / `elif` / `else` chain picks the lines to run for each role.

# %%
ROLE_ARROWS = {"confounder": [("Z", "X"), ("Z", "Y"), ("X", "Y")],
               "mediator": [("X", "Z"), ("Z", "Y"), ("X", "Y")],
               "collider": [("X", "Z"), ("Y", "Z")],
               "precision": [("Z", "Y"), ("X", "Y")]}
ROLE_POSITIONS = {"X": (0, 0), "Y": (2, 0), "Z": (1, 1)}

def simulate_third_variable(role, rng, n=2000):
    """Data with a third variable Z in the given role, plus the true total effect."""
    x = rng.normal(0, 1, n)
    if role == "confounder":
        z = rng.normal(0, 1, n)
        x = x + z
        y = 1 * x + 2 * z + rng.normal(0, 1, n)
        truth = 1
    elif role == "mediator":
        z = x + rng.normal(0, 1, n)
        y = 0.5 * x + 0.5 * z + rng.normal(0, 1, n)
        truth = 1
    elif role == "collider":
        y = rng.normal(0, 1, n)
        z = x + y + rng.normal(0, 0.5, n)
        truth = 0
    else:                                   # precision variable
        z = rng.normal(0, 1, n)
        y = 1 * x + 3 * z + rng.normal(0, 1, n)
        truth = 1
    return pd.DataFrame({"x": x, "y": y, "z": z}), truth

rows = []
for role in ROLE_ARROWS:
    data, truth = simulate_third_variable(role, rng)
    without_z = smf.ols("y ~ x", data=data).fit()
    with_z = smf.ols("y ~ x + z", data=data).fit()
    rows.append({"third variable is a": role, "truth (total effect)": truth,
                 "y ~ x": without_z.params["x"], "y ~ x + z": with_z.params["x"],
                 "SE (y ~ x)": without_z.bse["x"], "SE (y ~ x + z)": with_z.bse["x"]})
roles = pd.DataFrame(rows)
course.show_table(roles)

# %%
fig = plt.figure(figsize=(12, 5.2))
for i, role in enumerate(ROLE_ARROWS):
    ax = fig.add_subplot(2, 4, i + 1)
    causal_diagram(ax, ROLE_POSITIONS, ROLE_ARROWS[role], highlight="Z", title=role)
bars = fig.add_subplot(2, 1, 2)
positions = np.arange(4)
bars.bar(positions - 0.2, roles["y ~ x"], 0.4, color=plots.PALETTE["light"], label="y ~ x")
bars.bar(positions + 0.2, roles["y ~ x + z"], 0.4, color=plots.PALETTE["blue"], label="y ~ x + z")
bars.scatter(positions, roles["truth (total effect)"], color=plots.PALETTE["red"], marker="_",
             s=900, linewidth=3, zorder=3, label="truth")
bars.set_xticks(positions, roles["third variable is a"])
bars.set_ylabel("estimated effect of x")
bars.set_title("Adjusting helps for a confounder, hurts for a mediator or collider")
bars.legend(fontsize=8)
course.show(fig, "four_roles")

# %% [markdown]
# `fig.add_subplot(rows, columns, index)` adds one panel at a time, which
# lets the diagrams sit in a row of four above one wide bar chart.
#
# **What you see.** Confounder: only the adjusted model is right. Mediator:
# the adjusted model shows only the direct part (0.5) and hides half the
# effect (overadjustment bias, Schisterman et al. 2009). Collider: $x$ has no
# effect at all, but adjusting creates a strongly negative one. Precision
# variable: both are right, and the adjusted SE is much smaller. Which
# variables to adjust for is decided by the **causal diagram**, not by the
# data (Greenland et al. 1999; Topic 32).

# %% [markdown]
# ## 5. Why randomisation beats any analysis
#
# Section 4 assumed we had measured $Z$. What if the confounder is something
# nobody measured? Then no amount of adjusting helps. The only fix is to
# break the arrow from the confounder into the treatment. If the experimenter
# assigns treatment at random (a coin flip), nothing, measured or not, can
# cause both treatment and outcome.
#
# The function below runs one study either way. Treatment has a true effect
# of 1. An unmeasured "frailty" raises the outcome and, in the observational
# version, also makes treatment more likely.

# %%
def one_study(randomised, rng, n=100):
    """Estimated treatment effect (difference in means) in one study."""
    frailty = rng.normal(0, 1, n)                                   # never measured
    if randomised:
        treated = rng.integers(0, 2, n).astype(float)               # coin-flip assignment
    else:
        treated = (frailty + rng.normal(0, 1, n) > 0).astype(float)  # frail patients treated more
    outcome = 1 * treated + 2 * frailty + rng.normal(0, 1, n)
    return np.mean(outcome[treated == 1]) - np.mean(outcome[treated == 0])

observational = [one_study(False, rng) for _ in range(2000)]
randomised = [one_study(True, rng) for _ in range(2000)]

fig, ax = plt.subplots()
ax.hist(observational, bins=50, color=plots.PALETTE["red"], alpha=0.6,
        label=f"observational: mean {np.mean(observational):.2f}")
ax.hist(randomised, bins=50, color=plots.PALETTE["blue"], alpha=0.6,
        label=f"randomised: mean {np.mean(randomised):.2f}")
ax.axvline(1, color="black", linewidth=2, label="truth = 1")
ax.set_xlabel("estimated treatment effect")
ax.set_ylabel("studies")
ax.set_title("An unmeasured confounder biases every observational study")
ax.legend()
course.show(fig, "randomisation")

# %% [markdown]
# **What you see.** The randomised studies centre on the truth; the
# observational ones centre far away, and more data would only make them more
# precisely wrong (F1, Example 1). No analysis can adjust for a confounder
# nobody measured; randomisation removes it by design.
#

# %% [markdown]
# ### Example 1: Correlation, slope and $R^2$ are different numbers
#
# Two datasets share a slope of 1 but differ in noise.

# %%
x = rng.normal(0, 1, 200)
low_noise = pd.DataFrame({"x": x, "y": x + rng.normal(0, 0.3, 200)})
high_noise = pd.DataFrame({"x": x, "y": x + rng.normal(0, 2.0, 200)})

fig, axes = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
for ax, data, name in zip(axes, [low_noise, high_noise], ["low noise", "high noise"]):
    line = least_squares_line(data["x"], data["y"])
    plots.scatter_with_line(ax, data["x"], data["y"], line["intercept"], line["slope"], title=name)
course.show(fig, "noise_levels")

# %% [markdown]
# **Goal.** For each dataset report the fitted slope, the [correlation](../../../docs/terms/correlation.md)
# $r$ and $R^2$ (the fraction of the [variance](../../../docs/terms/variance.md)
# of $y$ that the line explains).
#
# **Hints.** `np.corrcoef(x, y)[0, 1]` is the correlation; a fitted model has
# `.rsquared`.

# %%
rows = []
for name, data in [("low noise", low_noise), ("high noise", high_noise)]:
    fitted = smf.ols("y ~ x", data=data).fit()
    rows.append({"data": name, "slope": fitted.params["x"],
                 "r": np.corrcoef(data["x"], data["y"])[0, 1], "R^2": fitted.rsquared})
course.show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** Both slopes about 1; $r$ about 0.96 versus 0.45;
# and $R^2 = r^2$.
#
# **Why.** The slope measures *how much* $y$ changes per unit of
# $x$; $r$ and $R^2$ measure *how tightly* the points follow the line. A strong
# effect can have a low $r$ (noisy data), and a tiny effect a high $r$.

# %% [markdown]
# ### Example 2: Simpson's paradox
#
# Three batches. Within each batch $y$ *falls* with $x$, but the batches with
# high $x$ also have high $y$.

# %%
parts = []
for batch, (centre_x, centre_y) in enumerate([(0, 0), (3, 4), (6, 8)]):
    batch_x = rng.normal(centre_x, 0.8, 40)
    batch_y = centre_y - 0.8 * (batch_x - centre_x) + rng.normal(0, 0.5, 40)
    parts.append(pd.DataFrame({"x": batch_x, "y": batch_y, "batch": f"b{batch}"}))
simpson = pd.concat(parts, ignore_index=True)

fig, ax = plt.subplots()
for (batch, data), colour in zip(simpson.groupby("batch"), ["blue", "orange", "green"]):
    ax.scatter(data["x"], data["y"], s=12, color=plots.PALETTE[colour], label=batch)
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Three batches")
ax.legend()
course.show(fig, "simpson")

# %% [markdown]
# `pd.concat(list_of_tables)` stacks tables on top of each other.
#
# **Goal.** Fit $y \sim x$ and $y \sim x + \text{batch}$ and compare the
# $x$ coefficients. A text column such as `batch` can go straight into a
# formula; statsmodels turns it into one 0/1 column per batch (Topic 11).

# %%
ignoring_batch = smf.ols("y ~ x", data=simpson).fit()
within_batch = smf.ols("y ~ x + batch", data=simpson).fit()
print(f"ignoring batch: slope {ignoring_batch.params['x']:+.2f};  "
      f"within batch: slope {within_batch.params['x']:+.2f}")

# %% [markdown]
# **What you see.** About +1.2 without batch and about -0.8 with it.
#
# **Why.** The sign flips. Which answer is right depends on the question and
# on whether batch is a confounder: if batch drives both $x$ and $y$, the
# within-batch slope is the one to report (Topic 19). Kievit et al. (2013)
# give a practical guide to spotting this.

# %% [markdown]
# ### Example 3: Build a collider
#
# Two independent traits: $x$ (exposure) and $y$ (outcome). [Samples](../../../docs/terms/sample.md) are kept
# only if $x + y$ is large, for example by a quality filter that depends on
# both.
#
# **Goal.** Simulate 5,000 samples, keep those with $x + y > 1$, and
# compare the correlation of $x$ and $y$ before and after selection.

# %%
xs = rng.normal(0, 1, 5000)
ys = rng.normal(0, 1, 5000)
keep = (xs + ys) > 1
print(f"all samples: r = {np.corrcoef(xs, ys)[0, 1]:+.2f}")
print(f"kept samples: r = {np.corrcoef(xs[keep], ys[keep])[0, 1]:+.2f}  ({np.sum(keep)} kept)")

# %% [markdown]
# **What you see.** About 0 in all samples and clearly negative in the
# kept ones.
#
# **Why.** Among the kept samples, a low $x$ must be made up for by a high $y$
# to pass the filter, so a negative association appears from nothing.
# Selecting on (or adjusting for) a common effect creates bias (Cole et al.
# 2010; Topic 32). It can happen without anyone noticing: the people tested
# for COVID-19 in UK Biobank were a highly selected group, which can create
# false associations between the things that led to a test (Griffith et al.
# 2020).

# %% [markdown]
# ## What to take away
#
# 1. Nearly every method is $Y = \beta_0 + \sum \beta_j X_j + \varepsilon$; a
#    t-test is the one-predictor case.
# 2. A coefficient is an effect **holding the other predictors fixed**.
# 3. Adjust for **confounders**, not for **mediators** (total effect) and
#    never for **colliders**; precision variables shrink the SE. Draw the
#    causal diagram first.
# 4. Slope, $r$ and $R^2$ answer different questions.
# 5. **Randomisation** removes confounding by design.
# 6. In Python: a package such as statsmodels hands back result objects with
#    attributes and methods, the same idea as our own classes.
#
# ## Sources
#
# - Cole SR, et al. (2010). Illustrating bias due to conditioning on a collider. *International Journal of Epidemiology* 39(2):417-420. [doi](https://doi.org/10.1093/ije/dyp334)
# - Greenland S, Pearl J, Robins JM (1999). Causal diagrams for epidemiologic research. *Epidemiology* 10(1):37-48. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9888278/)
# - Griffith GJ, et al. (2020). Collider bias undermines our understanding of COVID-19 disease risk and severity. *Nature Communications* 11:5749. [doi](https://doi.org/10.1038/s41467-020-19478-2)
# - Kievit RA, Frankenhuis WE, Waldorp LJ, Borsboom D (2013). Simpson's paradox in psychological science: a practical guide. *Frontiers in Psychology* 4:513. [doi](https://doi.org/10.3389/fpsyg.2013.00513)
# - Schisterman EF, Cole SR, Platt RW (2009). Overadjustment bias and unnecessary adjustment in epidemiologic studies. *Epidemiology* 20(4):488-495. [doi](https://doi.org/10.1097/EDE.0b013e3181a819a1)
#
# You have finished the foundations: variables, [probability](../../../docs/terms/probability.md), distributions,
# standard errors, intervals and p-values, and models. In code you have met
# names and types, functions, classes, and packages, and you have a library
# of your own. Continue with
# [Module 00](../core/00_setup_and_environment.ipynb) and then Topic 1.
