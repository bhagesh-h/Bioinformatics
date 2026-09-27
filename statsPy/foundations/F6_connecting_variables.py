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
# **Curriculum link:** `stats.md` -> Part 0, §0.9, equations (0.41)-(0.43)
# ([0.9 How statistics connects variables](../../../stats.md#09-how-statistics-connects-variables))
# **Assumes:** `F1`-`F5`.
#
# **Next:** [Module 00 setup](../core/00_setup_and_environment.ipynb), then Topic 1.
#
# ## The last foundation
#
# Most questions in biology are about how one [variable](../../../glossary.md#variable) depends on another: does
# the drug lower the marker, does expression rise with age? Nearly every method
# in this course is one equation (eq. (0.43)):
#
# $$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \cdots + \beta_p X_p + \varepsilon$$
#
# where $Y$ is the [outcome](../../../glossary.md#outcome), $X_1, \dots, X_p$ the
# [predictors](../../../glossary.md#predictor), $\beta_0$ the baseline (expected
# $Y$ when every $X$ is 0), $\beta_j$ the change in expected $Y$ per unit of
# $X_j$ with the others held fixed, and $\varepsilon$ what the predictors do not
# explain. This module shows what "held fixed" does, and which variables should
# and should not be put in.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [linear regression](../../../glossary.md#linear-regression): slope, intercept, [residuals](../../../glossary.md#residual) | fitting a [model](../../../glossary.md#model) (`smf.ols("y ~ x", data)`) |
# | a [t-test](../../../glossary.md#t-test) is a linear model | a formula like `y ~ group` |
# | adjusting for a variable | reading [coefficients](../../../glossary.md#coefficient) (`fit.params`) |
# | [confounders](../../../glossary.md#confounder), [mediators](../../../glossary.md#mediator), [colliders](../../../glossary.md#collider) | a [scatter plot](../../../glossary.md#scatter-plot) with a fitted line |
# | why [randomisation](../../../glossary.md#randomisation) beats any analysis | |
#
# **Where this fits.** F1-F5 dealt with one variable at a time. Biology is
# about relationships: does expression change with dose, does a gene predict
# survival? This module introduces [correlation](../../../glossary.md#correlation), regression and the roles a
# third variable can play (confounder, mediator, collider), which the core
# track, starting at Module 00, develops in full.
#
# ## 0. Setup
#
# **New code.** `statsmodels.formula.api` (as `smf`) fits models from formulas like `"y ~ x"`.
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
import statsmodels.formula.api as smf

OUT = setup("F6_connecting_variables")
rng = np.random.default_rng(5)

# %% [markdown]
# ## 1. Fitting a line
#
# With one predictor, $y_i = \beta_0 + \beta_1 x_i + \varepsilon_i$. **Least
# squares** chooses $\hat\beta_0, \hat\beta_1$ to make the sum of squared
# residuals $\sum_i (y_i - \hat y_i)^2$ as small as possible, where
# $\hat y_i = \hat\beta_0 + \hat\beta_1 x_i$ is the fitted value and
# $y_i - \hat y_i$ the **residual** of point $i$.
#
# **What this cell does.** Simulates 60 mice whose weight rises 0.6 g per week of
# age (true $\beta_0 = 14$, $\beta_1 = 0.6$), fits the line and prints the
# [estimates](../../../glossary.md#estimate) with their [standard errors](../../../glossary.md#standard-error), then draws the data, the line and the
# residuals. **Output:** a table and a figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `smf.ols("weight ~ age", data=d).fit()` | `lm(weight ~ age, data = d)` | fit weight = b0 + b1 * age by [least squares](../../../glossary.md#least-squares) |
# | `fit.params`, `fit.bse` | `coef(summary(fit))` | estimates and their standard errors |
# | `fit.fittedvalues` | `fitted(fit)` | the $\hat y_i$ |

# %%
d = pd.DataFrame({"age": rng.uniform(4, 20, 60)})
d["weight"] = 14 + 0.6 * d["age"] + rng.normal(0, 1.4, 60)
fit = smf.ols("weight ~ age", data=d).fit()
show_table(pd.DataFrame({"estimate": fit.params, "SE": fit.bse, "p": fit.pvalues}))
fig, ax = plt.subplots()
ax.vlines(d["age"], fit.fittedvalues, d["weight"], color=COLORS["orange"], lw=1, label="residuals")
ax.scatter(d["age"], d["weight"], color=COLORS["blue"], s=18, zorder=3, label="mice")
g = np.linspace(4, 20, 50)
ax.plot(g, fit.params["Intercept"] + fit.params["age"] * g, color=COLORS["red"], lw=2,
        label=f"fitted: {fit.params['Intercept']:.1f} + {fit.params['age']:.2f} x age")
ax.set_xlabel("age (weeks)"); ax.set_ylabel("weight (g)"); ax.legend()
ax.set_title("Least squares: the line with the smallest sum of squared residuals")
show(fig, "regression")

# %% [markdown]
# **What you see.** The estimates are close to the truth (14 and 0.6) and each
# comes with an SE and a [p-value](../../../glossary.md#p-value). The slope reads "each extra week adds about 0.6
# g on average". The orange lines are the residuals least squares makes small.
#
# ## 2. A t-test is a linear model
#
# Code the group as $x = 0$ (control) or $x = 1$ (treated). Then $\beta_0$ is the
# control [mean](../../../glossary.md#mean) and $\beta_1$ the difference between groups, so testing
# $\beta_1 = 0$ *is* the two-sample t-test.
#
# **What this cell does.** Two groups of 10; runs a t-test and a regression on a
# 0/1 variable. **Output:** both results side by side.

# %%
g2 = pd.DataFrame({"treated": np.repeat([0, 1], 10)})
g2["y"] = 10 + 2 * g2["treated"] + rng.normal(0, 2, 20)
tt = st.ttest_ind(g2.y[g2.treated == 1], g2.y[g2.treated == 0])
lm_fit = smf.ols("y ~ treated", data=g2).fit()
show_table(pd.DataFrame({"method": ["t-test", "linear model"],
                         "difference": [g2.y[g2.treated == 1].mean() - g2.y[g2.treated == 0].mean(), lm_fit.params["treated"]],
                         "t": [tt.statistic, lm_fit.tvalues["treated"]],
                         "p": [tt.pvalue, lm_fit.pvalues["treated"]]}), digits=4)

# %% [markdown]
# **What you see.** Identical difference, t and p. [ANOVA](../../../glossary.md#anova), [covariate](../../../glossary.md#covariate) adjustment
# and limma are all this same model with more columns (Topic 11).
#
# %% [markdown]
# **What this cell does.** Plots the 20 values against treatment (0 or 1) with
# the fitted regression line through the two group means. **Output:** a
# figure.

# %%
fig, ax = plt.subplots(figsize=(5.5, 3.6))
ax.scatter(g2.treated + rng.uniform(-0.05, 0.05, 20), g2.y, color=COLORS["blue"], s=20)
b0_, b1_ = lm_fit.params["Intercept"], lm_fit.params["treated"]
ax.plot([0, 1], [b0_, b0_ + b1_], color=COLORS["red"], lw=2, label=f"intercept {b0_:.2f} (control mean), slope {b1_:.2f}")
ax.set_xticks([0, 1], ["control (0)", "treated (1)"]); ax.set_ylabel("y"); ax.legend(fontsize=8); ax.set_title("The t-test is a regression on a 0/1 variable")
show(fig, "ttest_lm_f6")

# %% [markdown]
# **What you see.** The intercept is the control mean and the slope is the
# difference between the groups, so testing the slope is the same as the
# t-test.
#
# ## 3. What "adjusting for" does: confounding
#
# A **confounder** $C$ causes both the exposure $X$ and the outcome $Y$. If you
# leave it out, its effect leaks into the coefficient of $X$ (eq. (0.41)):
#
# $$\hat\beta_{X,\ \text{unadjusted}} \approx \beta_X + \beta_C\,\gamma$$
#
# where $\beta_X$ is the true effect of $X$, $\beta_C$ the effect of $C$ on $Y$,
# and $\gamma$ the slope of $C$ on $X$ (how much $C$ changes per unit of $X$).
# The extra term is pure [bias](../../../glossary.md#bias).
#
# **What this cell does.** Simulates 300 patients: sicker patients (severity)
# get more drug and have higher marker values; the drug itself does **nothing**.
# It fits the model without and with severity, and draws the data coloured by
# severity. **Output:** a table and a figure.

# %%
n = 300
sev = rng.normal(0, 1, n)
dose = sev + rng.normal(0, 0.7, n)            # sicker patients get more drug
marker = 2 * sev + 0 * dose + rng.normal(0, 1, n)   # the drug does nothing
cd = pd.DataFrame({"sev": sev, "dose": dose, "marker": marker})
unadj = smf.ols("marker ~ dose", cd).fit(); adj = smf.ols("marker ~ dose + sev", cd).fit()
show_table(pd.DataFrame({"model": ["marker ~ dose", "marker ~ dose + severity"],
                         "dose coefficient": [unadj.params["dose"], adj.params["dose"]],
                         "p": [unadj.pvalues["dose"], adj.pvalues["dose"]]}), digits=4)
fig, ax = plt.subplots()
sc = ax.scatter(dose, marker, c=sev, cmap="coolwarm", s=12)
gg = np.linspace(dose.min(), dose.max(), 20)
ax.plot(gg, unadj.params["Intercept"] + unadj.params["dose"] * gg, color="black", lw=2,
        label=f"ignoring severity: slope {unadj.params['dose']:.2f}")
plt.colorbar(sc, ax=ax, label="severity")
ax.set_xlabel("drug dose"); ax.set_ylabel("marker"); ax.legend(loc="upper left")
ax.set_title("A drug that does nothing looks effective")
show(fig, "confounding")

# %% [markdown]
# **What you see.** Ignoring severity the drug "raises" the marker by about 1.4
# per unit dose, with a tiny p-value. Adjusting for severity the coefficient drops
# to about 0: the colours show why, since high-dose patients are the red, sick
# ones. "Adjusting" compares patients *at the same severity*.
#
# ## 4. The four roles, and why "adjust for everything" is wrong
#
# | Role of the third variable | Path | Adjust? |
# |---|---|---|
# | confounder $C$ | $X \leftarrow C \rightarrow Y$ | **yes**: removes bias |
# | mediator $M$ | $X \rightarrow M \rightarrow Y$ | **no** (for the total effect): removes real signal |
# | collider $S$ | $X \rightarrow S \leftarrow Y$ | **never**: creates bias |
# | precision variable $P$ | $P \rightarrow Y$ only | yes: no bias, smaller SE |
#
# For a mediator, the total effect splits into a direct part and a part through
# the mediator (eq. (0.42)):
#
# $$\text{total effect} = \beta_X + \alpha_M\,\beta_M$$
#
# where $\beta_X$ is the direct effect, $\alpha_M$ the effect of $X$ on $M$ and
# $\beta_M$ the effect of $M$ on $Y$.
#
# **What this cell does.** Simulates each structure with a true total effect of
# $X$ on $Y$ of 1 (0 for the collider case) and fits $Y \sim X$ and
# $Y \sim X + Z$. **Output:** a table and a bar chart of the estimates.

# %%
def estimates(structure, n=2000):
    x = rng.normal(0, 1, n)
    if structure == "confounder":
        z = rng.normal(0, 1, n); x = x + z; y = 1 * x + 2 * z + rng.normal(0, 1, n); truth = 1
    elif structure == "mediator":
        z = x + rng.normal(0, 1, n); y = 0.5 * x + 0.5 * z + rng.normal(0, 1, n); truth = 1
    elif structure == "collider":
        y = rng.normal(0, 1, n); z = x + y + rng.normal(0, 0.5, n); truth = 0
    else:  # precision variable
        z = rng.normal(0, 1, n); y = 1 * x + 3 * z + rng.normal(0, 1, n); truth = 1
    df = pd.DataFrame({"x": x, "y": y, "z": z})
    return truth, smf.ols("y ~ x", df).fit(), smf.ols("y ~ x + z", df).fit()

rows = []
for s_ in ["confounder", "mediator", "collider", "precision"]:
    truth, m0, m1 = estimates(s_)
    rows.append({"third variable is a": s_, "truth (total effect)": truth,
                 "y ~ x": m0.params["x"], "y ~ x + z": m1.params["x"],
                 "SE (y ~ x)": m0.bse["x"], "SE (y ~ x + z)": m1.bse["x"]})
roles = pd.DataFrame(rows)
show_table(roles)
fig, ax = plt.subplots(figsize=(8, 3.6))
xx = np.arange(4)
ax.bar(xx - 0.2, roles["y ~ x"], 0.4, color=COLORS["grey"], label="y ~ x")
ax.bar(xx + 0.2, roles["y ~ x + z"], 0.4, color=COLORS["blue"], label="y ~ x + z")
ax.scatter(xx, roles["truth (total effect)"], color=COLORS["red"], marker="_", s=900, lw=3, zorder=3, label="truth")
ax.set_xticks(xx, roles["third variable is a"]); ax.set_ylabel("estimated effect of x"); ax.legend()
ax.set_title("Adjusting helps for a confounder, hurts for a mediator or collider")
show(fig, "four_roles")

# %% [markdown]
# **What you see.** Confounder: only the adjusted model is right. Mediator: the
# adjusted model shows only the direct part (0.5), hiding half the effect.
# Collider: $x$ has no effect, but adjusting creates a strongly negative one.
# Precision variable: both are right, and the adjusted SE is much smaller. Which
# variables to adjust for is decided by the **causal structure**, not by the
# data (Topic 32).
#
# ## 5. Why randomisation beats any analysis
#
# If the experimenter assigns treatment at random, no variable, measured or not,
# can cause both treatment and outcome, so there is nothing to adjust for.
#
# **What this cell does.** 2,000 simulated observational studies (treatment
# depends on an *unmeasured* frailty) and 2,000 randomised ones, all with a true
# effect of 1. **Output:** a [histogram](../../../glossary.md#histogram) of the estimates.

# %%
obs_est, rand_est = [], []
for _ in range(2000):
    frail = rng.normal(0, 1, 100)
    t_obs = (frail + rng.normal(0, 1, 100) > 0).astype(float)      # frail patients get treated more
    t_rand = rng.integers(0, 2, 100).astype(float)                   # coin-flip assignment
    for t_, store in [(t_obs, obs_est), (t_rand, rand_est)]:
        y = 1 * t_ + 2 * frail + rng.normal(0, 1, 100)
        store.append(y[t_ == 1].mean() - y[t_ == 0].mean())
fig, ax = plt.subplots()
ax.hist(obs_est, bins=50, color=COLORS["red"], alpha=0.6, label=f"observational: mean {np.mean(obs_est):.2f}")
ax.hist(rand_est, bins=50, color=COLORS["blue"], alpha=0.6, label=f"randomised: mean {np.mean(rand_est):.2f}")
ax.axvline(1, color="black", lw=2, label="truth = 1")
ax.set_xlabel("estimated treatment effect"); ax.set_ylabel("studies"); ax.legend()
ax.set_title("An unmeasured confounder biases every observational study")
show(fig, "randomisation")

# %% [markdown]
# **What you see.** The randomised studies centre on the truth; the
# observational ones centre far away, and more data would only make them more
# precisely wrong. No analysis can adjust for a confounder nobody measured;
# randomisation removes it by design.
#
# # Problems
#
# ## Problem 1: Correlation, slope and $R^2$ are different numbers
#
# Two datasets share a slope of 1 but differ in noise:
#
# **What this cell does.** Builds two datasets with the same $x$ values and
# the same slope ($y = x + \text{noise}$) but noise SD 0.3 and 2.0, and plots
# them side by side. **Output:** a two-panel figure.

# %%
x1 = rng.normal(0, 1, 200)
low = pd.DataFrame({"x": x1, "y": x1 + rng.normal(0, 0.3, 200)})
high = pd.DataFrame({"x": x1, "y": x1 + rng.normal(0, 2.0, 200)})
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
for a, dd, t in zip(ax, [low, high], ["low noise", "high noise"]):
    a.scatter(dd.x, dd.y, s=8, color=COLORS["blue"]); a.set_title(t); a.set_xlabel("x")
ax[0].set_ylabel("y")
show(fig, "noise_levels")

# %% [markdown]
# **Your task.** For each dataset report the fitted slope, the correlation $r$
# and $R^2$ (the fraction of the [variance](../../../glossary.md#variance) of $y$ explained).
#
# **Hints.** `np.corrcoef(x, y)[0, 1]`; `fit.rsquared`.
#
# **What you should see.** Both slopes about 1; $r$ about 0.96 vs 0.45; $R^2 = r^2$.

# %%
with exercise():
    rows = []
    for name, dd in [("low noise", low), ("high noise", high)]:
        f = smf.ols("y ~ x", dd).fit()
        rows.append({"data": name, "slope": f.params["x"], "r": np.corrcoef(dd.x, ___)[0, 1], "R^2": ___})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for name, dd in [("low noise", low), ("high noise", high)]:
#     f = smf.ols("y ~ x", dd).fit()
#     rows.append({"data": name, "slope": f.params["x"], "r": np.corrcoef(dd.x, dd.y)[0, 1], "R^2": f.rsquared})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** The slope measures *how much* $y$ changes per unit $x$; $r$
# and $R^2$ measure *how tightly* the points follow the line. A strong effect can
# have a low $r$ (noisy data), and a tiny effect a high $r$.
#
# ## Problem 2: Simpson's paradox
#
# Three batches; within each batch $y$ *falls* with $x$, but the batches with
# high $x$ also have high $y$.
#
# **What this cell does.** Simulates three batches whose centres rise together
# while, inside each batch, $y$ falls with $x$ (slope $-0.8$), and plots them
# coloured by batch. **Output:** a figure.

# %%
parts = []
for b, (cx, cy) in enumerate([(0, 0), (3, 4), (6, 8)]):
    xb = rng.normal(cx, 0.8, 40)
    parts.append(pd.DataFrame({"x": xb, "y": cy - 0.8 * (xb - cx) + rng.normal(0, 0.5, 40), "batch": f"b{b}"}))
simp = pd.concat(parts, ignore_index=True)
fig, ax = plt.subplots()
for (b, dd), c in zip(simp.groupby("batch"), ["blue", "orange", "green"]):
    ax.scatter(dd.x, dd.y, s=12, color=COLORS[c], label=b)
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.legend(); ax.set_title("Three batches")
show(fig, "simpson")

# %% [markdown]
# **Your task.** Fit $y \sim x$ and $y \sim x + \text{batch}$ and compare the
# $x$ coefficients.
#
# **What you should see.** About +1.2 without batch and about -0.8 with it.

# %%
with exercise():
    f0 = smf.ols("y ~ x", simp).fit()
    f1 = smf.ols(___, simp).fit()
    print(f"ignoring batch: slope {f0.params['x']:+.2f};  within batch: slope {f1.params['x']:+.2f}")
## SOLUTION (uncomment to check)
# f0 = smf.ols("y ~ x", simp).fit()
# f1 = smf.ols("y ~ x + batch", simp).fit()
# print(f"ignoring batch: slope {f0.params['x']:+.2f};  within batch: slope {f1.params['x']:+.2f}")

# %% [markdown]
# **Explanation.** The sign flips. Which answer is right depends on the question
# and on whether batch is a confounder: if batch drives both $x$ and $y$, the
# within-batch slope is the one to report (Topic 19).
#
# ## Problem 3: Build a collider
#
# Two independent traits: $x$ (exposure) and $y$ (outcome). [Samples](../../../glossary.md#sample) are kept
# only if $x + y$ is large (for example, a quality filter that depends on both).
#
# **Your task.** Simulate 5,000 samples, keep those with $x + y > 1$, and compare
# the correlation of $x$ and $y$ before and after selection.
#
# **What you should see.** About 0 in all samples and clearly negative in the
# kept ones.

# %%
with exercise():
    xs = rng.normal(0, 1, 5000); ys = rng.normal(0, 1, 5000)
    keep = (xs + ys) > ___
    print(f"all samples: r = {np.corrcoef(xs, ys)[0, 1]:+.2f}")
    print(f"kept samples: r = {np.corrcoef(xs[keep], ___)[0, 1]:+.2f}  ({keep.sum()} kept)")
## SOLUTION (uncomment to check)
# xs = rng.normal(0, 1, 5000); ys = rng.normal(0, 1, 5000)
# keep = (xs + ys) > 1
# print(f"all samples: r = {np.corrcoef(xs, ys)[0, 1]:+.2f}")
# print(f"kept samples: r = {np.corrcoef(xs[keep], ys[keep])[0, 1]:+.2f}  ({keep.sum()} kept)")

# %% [markdown]
# **Explanation.** Among kept samples, a low $x$ must be compensated by a high
# $y$ to pass the filter, so a negative association appears from nothing.
# Selecting on (or adjusting for) a common effect creates bias (Topic 32).
#
# ## What to take away
#
# 1. Nearly every method is $Y = \beta_0 + \sum \beta_j X_j + \varepsilon$; a
#    t-test is the one-predictor case.
# 2. A coefficient is an effect **holding the other predictors fixed**.
# 3. Adjust for **confounders**, not for **mediators** (total effect) and never
#    for **colliders**; precision variables shrink the SE.
# 4. Slope, $r$ and $R^2$ answer different questions.
# 5. **Randomisation** removes confounding by design.
#
# You have finished the foundations. Continue with
# [Module 00](../core/00_setup_and_environment.ipynb) and then Topic 1.
