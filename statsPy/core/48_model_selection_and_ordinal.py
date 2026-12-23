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
# # Module 48: Choosing a model, and ordered outcomes
#
# **Curriculum link:** Topic 48, equations (48.1)-(48.5)
# ([Topic 48](../../../docs/topics/topic-48-choosing-a-model-and-ordered-outcomes.md))
# **Assumes:** `11`, `13`.
# **Reading order:** step 23 of 74, about 90 minutes.
#
# **Next:** [Module 14 Mixed, multilevel, and repeated-measures models](14_mixed_models.ipynb).

# %% [markdown]
# ## Where we are
#
# Modules 11 and 13 fitted one model and tested its terms. Real analyses
# meet two more questions. First, **which model?** Should age enter as a
# straight line or a curve, should batch be in the model, how many terms are
# enough? A model with more terms always fits the data in hand better, so
# "best fit" cannot be the rule. We need a score that also charges for
# complexity: the [likelihood-ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) when the question is planned, and
# [AIC](../../../docs/terms/aic-and-bic.md), BIC or [cross-validation](../../../docs/terms/cross-validation.md) when it is not.
#
# Second, some outcomes are **ordered categories**: plaque grade none, thin,
# moderate, thick; tumour stage I to IV; a symptom score. Module 47 showed
# that cutting a measurement into bins loses information. When the outcome
# *is* a set of ordered categories, the [proportional-odds model](../../../docs/terms/proportional-odds-model.md) of
# section 4 uses both the categories and their order.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | why the training fit always improves, and the test fit does not | |
# | AIC and BIC from the log-likelihood, eqs. (48.1)-(48.2) | |
# | Akaike weights, eq. (48.3), and cross-validation | `np.array_split` for folds |
# | which tool for which question | |
# | the proportional-odds model for ordered outcomes, eq. (48.4) | `scipy.optimize.minimize`; a numerical second derivative |
# | checking the proportional-odds assumption, eq. (48.5) | |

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
from scipy import optimize, special, stats   # scipy: optimisation, the logistic function, distributions
from statsmodels.miscmodels.ordinal_model import OrderedModel   # statsmodels: reference ordinal model
import course                            # course helpers: course.show(), course.check()
from biostat import estimation, models, plots   # course library

course.setup("48_model_selection_and_ordinal")
rng = np.random.default_rng(48)

# %% [markdown]
# ## 1. More terms always fit better, on the data you have
#
# Sixty samples, an expression level that depends on age through a gentle
# curve (a cubic), plus noise. We fit polynomials of degree 1 to 8: degree
# $d$ uses the columns $1, x, x^2, \dots, x^d$ in the [design matrix](../../../docs/terms/design-matrix.md) of
# Module 11. For each fit we record the [residual](../../../docs/terms/residual.md) sum of squares on the 60
# training samples, and the [mean squared error](../../../docs/terms/mean-squared-error.md) on 1,000 new samples drawn
# the same way.

# %%
def polynomial_design(x, degree):
    """Design matrix with columns 1, x, x^2, ..., x^degree."""
    return np.vander(x, degree + 1, increasing=True)

def true_curve(x):
    return 1 + 0.8 * x - 0.5 * x ** 2 + 0.3 * x ** 3

x_train = rng.uniform(-2, 2, 60)
y_train = true_curve(x_train) + rng.normal(0, 1, 60)
x_test = rng.uniform(-2, 2, 1000)
y_test = true_curve(x_test) + rng.normal(0, 1, 1000)

degrees = np.arange(1, 9)
fits = {d: models.LinearModel(polynomial_design(x_train, d), y_train, [f"x^{k}" for k in range(d + 1)])
        for d in degrees}
training_error = [fits[d].rss / 60 for d in degrees]
test_error = [np.mean((y_test - polynomial_design(x_test, d) @ fits[d].coef) ** 2) for d in degrees]

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
grid = np.linspace(-2, 2, 200)
left.scatter(x_train, y_train, s=12, color=plots.PALETTE["grey"])
for d, colour in [(1, "blue"), (3, "green"), (8, "red")]:
    left.plot(grid, polynomial_design(grid, d) @ fits[d].coef, color=plots.PALETTE[colour], label=f"degree {d}")
left.set_xlabel("age (standardised)")
left.set_ylabel("expression")
left.set_title("Degree 8 chases the noise at the edges")
left.legend(fontsize=8)
right.plot(degrees, training_error, "o-", color=plots.PALETTE["blue"], label="training data (60 samples)")
right.plot(degrees, test_error, "s-", color=plots.PALETTE["red"], label="new data (1,000 samples)")
right.axhline(1, color="black", linestyle=":", label="noise variance (the best possible)")
right.set_xlabel("polynomial degree")
right.set_ylabel("mean squared error")
right.set_title("Training error always falls; error on new data does not")
right.legend(fontsize=8)
course.show(fig, "overfitting")

# %% [markdown]
# `np.vander(x, d + 1, increasing=True)` builds the columns $1, x, \dots,
# x^d$ in one call. **What you see.** The training error falls with every
# added term, all the way to degree 8. The error on new data falls until the
# true degree (3), then creeps up: the extra terms fit noise that will not
# come back. No model gets below the noise [variance](../../../docs/terms/variance.md) of 1. So we need a score
# that can be computed from the training data alone but behaves like the
# error on new data.

# %% [markdown]
# ## 2. AIC and BIC: the fit, plus a charge for each parameter
#
# Both scores (Akaike 1974; Schwarz 1978) start from the maximised
# log-likelihood $\hat\ell$ (Module 04) and add a penalty for the number of
# parameters $k$ (eqs. (48.1)-(48.2)):
#
# $$\text{AIC} = -2\hat\ell + 2k, \qquad \text{AIC}_c = \text{AIC} + \frac{2k(k+1)}{n - k - 1}, \qquad \text{BIC} = -2\hat\ell + k \log n$$
#
# where $n$ is the number of observations. Lower is better. AIC$_c$ is AIC
# with a correction for small samples (Hurvich and Tsai 1989); it matters when
# $n/k$ is below about 40, and it turns into AIC as $n$ grows. For a linear
# model with normal errors the maximised log-likelihood is
# $\hat\ell = -\tfrac{n}{2}\left[\log\!\left(2\pi\,\mathrm{RSS}/n\right) + 1\right]$,
# and $k$ counts the coefficients plus one for the noise variance. AIC aims at
# the best predictions; in large samples it chooses like cross-validation
# (Stone 1977). BIC's charge grows with $\log n$ (it is larger than AIC's 2
# once $n \ge 8$), so it picks smaller models; it aims at the true model, if
# one of the candidates is true (Vrieze 2012).
#
# To compare several models, turn AIC differences into **Akaike weights**
# (Burnham and Anderson 2004) (eq. (48.3)):
#
# $$w_m = \frac{\exp(-\Delta_m / 2)}{\sum_{m'} \exp(-\Delta_{m'} / 2)}, \qquad \Delta_m = \text{AIC}_m - \min_{m'} \text{AIC}_{m'}$$
#
# which add up to 1 and can be read as the relative support for each model
# within the set compared.

# %%
# Saved in the course library as biostat/models.py
def gaussian_loglik(rss, n):
    """Maximised log-likelihood of a linear model with normal errors."""
    return -n / 2 * (np.log(2 * np.pi * rss / n) + 1)

def information_criteria(loglik, n_parameters, n):
    """AIC, small-sample AICc and BIC (eqs. (48.1)-(48.2)); lower is better."""
    k = n_parameters
    aic = -2 * loglik + 2 * k
    return {"AIC": aic, "AICc": aic + 2 * k * (k + 1) / (n - k - 1), "BIC": -2 * loglik + k * np.log(n)}

def akaike_weights(aic):
    """Relative support for each model in a set (eq. (48.3))."""
    delta = np.asarray(aic) - np.min(aic)
    weights = np.exp(-delta / 2)
    return weights / weights.sum()

def cross_validated_error(X, y, n_folds, rng):
    """Mean squared prediction error of a least-squares fit, estimated by
    n_folds-fold cross-validation (Module 31)."""
    folds = np.array_split(rng.permutation(len(y)), n_folds)
    errors = []
    for held_out in folds:
        train = np.setdiff1d(np.arange(len(y)), held_out)
        coef = np.linalg.lstsq(X[train], y[train], rcond=None)[0]
        errors.append(np.mean((y[held_out] - X[held_out] @ coef) ** 2))
    return np.mean(errors)

# %% [markdown]
# `rng.permutation(60)` shuffles the sample numbers and `np.array_split`
# cuts them into 10 nearly equal folds. `np.linalg.lstsq` solves least
# squares directly. Now every score for every degree:

# %%
rows = []
for d in degrees:
    loglik = gaussian_loglik(fits[d].rss, 60)
    scores = information_criteria(loglik, d + 2, 60)        # d + 1 coefficients, plus the noise variance
    rows.append({"degree": d, "log-likelihood": loglik, **scores,
                 "10-fold CV error": cross_validated_error(polynomial_design(x_train, d), y_train, 10, rng)})
selection = pd.DataFrame(rows)
selection["Akaike weight (AICc)"] = akaike_weights(selection["AICc"])
course.show_table(selection, digits=3)

fig, ax = plt.subplots(figsize=(7, 3.8))
for column, colour in [("AIC", "light"), ("AICc", "blue"), ("BIC", "orange")]:
    ax.plot(degrees, selection[column] - selection[column].min(), "o-", color=plots.PALETTE[colour], label=column)
ax.set_xlabel("polynomial degree")
ax.set_ylabel("score minus its minimum")
ax.set_title("AICc and BIC pick the true degree, 3; plain AIC wavers")
ax.legend(fontsize=8)
course.show(fig, "aic_bic")

# %% [markdown]
# **What you see.** The log-likelihood climbs with every term, as the
# training error fell. AICc, BIC and the cross-validated error all have
# their minimum at degree 3. Plain AIC does not: degree 8 happened to fit
# this sample's noise well enough that AIC scores it slightly better than
# the cubic. With 60 samples and 10 parameters, AIC's charge of 2 per
# parameter is too small, which is exactly what AIC$_c$ corrects. BIC
# punishes the large models more steeply still. The Akaike weights (from
# AIC$_c$) give degree 3 the largest share, more than half. Note that these scores
# only mean something as differences between models fitted to the *same*
# data; a single AIC has no scale.

# %% [markdown]
# ### Example 1: AIC by hand for two models
#
# **Goal.** Compute the AIC of the straight line (degree 1) and of the cubic
# (degree 3) from their residual sums of squares, and their Akaike weights
# when only these two are compared.

# %%
aic_line = -2 * gaussian_loglik(fits[1].rss, 60) + 2 * 3
aic_cubic = -2 * gaussian_loglik(fits[3].rss, 60) + 2 * 5
print(f"AIC: line {aic_line:.1f}, cubic {aic_cubic:.1f};  weights {np.round(akaike_weights([aic_line, aic_cubic]), 4)}")

# %% [markdown]
# **What you see.** The cubic's AIC is far lower, and it takes nearly all
# the weight. The line has 3 parameters (intercept, slope, noise variance),
# the cubic 5.
#
# **Why.** An AIC difference of more than about 10 means the worse model has
# essentially no support ($e^{-10/2} \approx 0.007$ relative to the best).

# %% [markdown]
# ## 3. Which tool for which question
#
# | Question | Tool |
# |---|---|
# | Is this one pre-planned term needed? The small model is nested in the big one. | Likelihood-ratio or F test (Modules 11, 13) |
# | Which of several models will predict best? | AIC, or cross-validation if you can afford it |
# | Which small model is the true one (if one is)? | BIC |
# | How well does the chosen model do on new data? | Cross-validation or a held-out set (Module 31), never the same data used to choose |
#
# Two warnings. A [p-value](../../../docs/terms/p-value.md) from a model chosen by AIC or by stepwise selection
# is too small, because the same data chose the model and then tested it
# (selective inference, Topic 8; Heinze et al. 2018). And the AIC formula
# assumes the model was fitted by [maximum likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) to the same observations:
# you cannot compare the AIC of a model for $y$ with one for $\log y$.

# %% [markdown]
# ## 4. Ordered outcomes: the proportional-odds model
#
# Two hundred patients, a lipid marker, and a plaque grade: 0 none, 1 thin, 2
# moderate, 3 thick. Picture a hidden continuous "plaque burden" that grows
# with the marker; the grade records which of four ranges it fell in. The
# **proportional-odds model** (McCullagh 1980) describes the chance of being
# at or below each grade (eq. (48.4)):
#
# $$\log\frac{P(Y \le j \mid x)}{P(Y > j \mid x)} = \theta_j - x\beta, \qquad j = 0, 1, \dots, K - 2$$
#
# where $Y$ is the grade, $K$ the number of grades, $\theta_0 < \theta_1 <
# \dots$ the **thresholds** (the cut points of the hidden scale, on the
# log-odds scale) and $\beta$ the effect of $x$. One $\beta$ serves every
# cut point: that is the "proportional odds" assumption. $e^\beta$ is the
# [odds ratio](../../../docs/terms/logistic-regression-and-odds-ratio.md) of being in a *higher* grade rather than a lower one, for
# each unit of $x$, whichever cut point you use.
#
# The probability of grade $j$ is the difference of two neighbouring
# cumulative probabilities. We maximise the log-likelihood with
# `scipy.optimize.minimize`. To keep the thresholds in order, the optimiser
# works with the first threshold and the logs of the gaps between them. The
# [standard errors](../../../docs/terms/standard-error.md) come from the curvature of the log-likelihood at its
# maximum (the Fisher information of Module 04), which we compute by small
# finite differences.

# %%
# Saved in the course library as biostat/models.py
from scipy import optimize, special

def numerical_hessian(function, point, step=1e-4):
    """Matrix of second derivatives of `function` at `point`, by central differences."""
    point = np.asarray(point, dtype=float)
    k = len(point)
    hessian = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            shift_i = np.eye(k)[i] * step
            shift_j = np.eye(k)[j] * step
            hessian[i, j] = (function(point + shift_i + shift_j) - function(point + shift_i - shift_j)
                             - function(point - shift_i + shift_j) + function(point - shift_i - shift_j)) / (4 * step ** 2)
    return hessian

def proportional_odds(X, y, n_levels):
    """Proportional-odds (ordinal logistic) model, eq. (48.4), by maximum likelihood.

    X         n x p predictors, without an intercept column
    y         the outcome coded 0, 1, ..., n_levels - 1
    Returns a dictionary: thresholds, beta, se (of beta), loglik and
    probabilities(X_new), the probability of each level for new rows.
    """
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    n_cuts = n_levels - 1

    def level_probabilities(thresholds, beta, X_rows):
        cumulative = special.expit(thresholds[None, :] - (X_rows @ beta)[:, None])     # P(Y <= j)
        cumulative = np.column_stack([np.zeros(len(X_rows)), cumulative, np.ones(len(X_rows))])
        return np.diff(cumulative, axis=1)

    def negative_loglik(thresholds, beta):
        probabilities = level_probabilities(thresholds, beta, X)[np.arange(len(y)), y]
        return -np.sum(np.log(np.clip(probabilities, 1e-300, None)))

    def unpack(free):                      # first threshold, then log gaps, then beta
        thresholds = np.cumsum(np.concatenate([free[:1], np.exp(free[1:n_cuts])]))
        return thresholds, free[n_cuts:]

    shares = np.cumsum(np.bincount(y, minlength=n_levels))[:-1] / len(y)
    start_thresholds = special.logit(shares)
    start = np.concatenate([start_thresholds[:1], np.log(np.diff(start_thresholds)), np.zeros(X.shape[1])])
    result = optimize.minimize(lambda free: negative_loglik(*unpack(free)), start, method="BFGS")
    thresholds, beta = unpack(result.x)
    natural = np.concatenate([thresholds, beta])
    hessian = numerical_hessian(lambda v: negative_loglik(v[:n_cuts], v[n_cuts:]), natural)
    se = np.sqrt(np.diag(np.linalg.inv(hessian)))
    return {"thresholds": thresholds, "beta": beta, "se": se[n_cuts:], "loglik": -result.fun,
            "probabilities": lambda X_new: level_probabilities(thresholds, beta, np.asarray(X_new, dtype=float))}

# %% [markdown]
# A few new pieces. `special.expit` is the logistic function
# $1/(1 + e^{-z})$ and `special.logit` its inverse. `np.diff(..., axis=1)`
# takes differences along each row, turning cumulative probabilities into
# the probability of each level. `optimize.minimize(f, start)` searches for
# the parameters that make `f` smallest. The numerical Hessian tilts each
# pair of parameters by a tiny step and measures how the function bends.

# %%
grades = ["none", "thin", "moderate", "thick"]
marker = rng.normal(0, 1, 200)
burden = 1.2 * marker + rng.logistic(0, 1, 200)          # the hidden scale
grade = np.digitize(burden, [-1.0, 0.5, 2.0])            # four ordered grades: 0, 1, 2, 3
ordinal = proportional_odds(marker[:, None], grade, 4)
reference = OrderedModel(grade, marker[:, None], distr="logit").fit(method="bfgs", disp=False)
print("grade counts:", dict(zip(grades, np.bincount(grade).tolist())))
print(f"beta = {ordinal['beta'][0]:.3f} (SE {ordinal['se'][0]:.3f});  statsmodels {reference.params[0]:.3f} "
      f"(SE {reference.bse[0]:.3f})")
print("thresholds:", np.round(ordinal["thresholds"], 3), " (true -1.0, 0.5, 2.0)")
odds_ratio = estimation.Interval(np.exp(ordinal["beta"][0]), np.exp(ordinal["beta"][0] - 1.96 * ordinal["se"][0]),
                                 np.exp(ordinal["beta"][0] + 1.96 * ordinal["se"][0]))
print(f"odds ratio of a higher grade, per unit of marker: {odds_ratio}")

grid = np.linspace(-3, 3, 200)
shares = ordinal["probabilities"](grid[:, None])
fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
left.stackplot(grid, shares.T, labels=grades, colors=[plots.PALETTE[c] for c in ["light", "blue", "orange", "red"]])
left.set_xlabel("lipid marker")
left.set_ylabel("probability of each grade")
left.set_title("Fitted grade probabilities shift as the marker rises")
left.legend(fontsize=8, loc="center left")
for level in range(4):
    right.scatter(marker[grade == level], np.full(np.sum(grade == level), level) + rng.uniform(-0.15, 0.15, np.sum(grade == level)),
                  s=8, color=plots.PALETTE["grey"])
right.set_yticks(range(4), labels=grades)
right.set_xlabel("lipid marker")
right.set_title("The data: 200 patients by grade")
course.show(fig, "ordinal")

# %% [markdown]
# `left.stackplot` stacks the four probability curves so they fill the
# panel from 0 to 1. **What you see.** Our fit matches statsmodels'
# `OrderedModel`, and the thresholds sit near the cut points used to make
# the grades. One number summarises the marker: each unit multiplies the
# odds of being in a higher grade by about $e^{\beta}$. The left panel shows
# what that means: as the marker rises, "none" gives way to "thin", then
# "moderate", then "thick".

# %% [markdown]
# ### Example 2: What the odds ratio means for one patient
#
# **Goal.** Use the fitted ordinal model to compare a patient with marker 0
# and one with marker 1: the probability of each grade, and the odds of
# being above "thin".

# %%
two_patients = ordinal["probabilities"]([[0.0], [1.0]])
print(pd.DataFrame(two_patients, columns=grades, index=["marker 0", "marker 1"]).round(3))
odds_above_thin = two_patients[:, 2:].sum(axis=1) / two_patients[:, :2].sum(axis=1)
print(f"odds of a grade above thin: {odds_above_thin[0]:.3f} and {odds_above_thin[1]:.3f}; "
      f"ratio {odds_above_thin[1] / odds_above_thin[0]:.3f} = exp(beta) = {np.exp(ordinal['beta'][0]):.3f}")

# %% [markdown]
# **What you see.** The ratio of the two odds equals $e^\beta$ exactly.
#
# **Why.** Under the model, $\log$ odds of $Y > j$ is $x\beta - \theta_j$, so
# one unit of $x$ adds $\beta$ to it at every cut point: that is the
# "proportional odds".

# %% [markdown]
# ## 5. Checking the proportional-odds assumption
#
# The model assumes the same $\beta$ at every cut point. To check, fit an
# ordinary logistic regression (Module 13) for each cut on its own: "grade
# above none", "above thin", "above moderate" (Brant 1990 turns this
# comparison into a test) (eq. (48.5)):
#
# $$\log\frac{P(Y > j \mid x)}{P(Y \le j \mid x)} = \alpha_j + x\beta_j, \qquad j = 0, 1, \dots, K - 2$$
#
# where $\alpha_j$ and $\beta_j$ are that cut's own intercept and slope. If
# the slopes $\beta_j$ agree within their uncertainty, one common $\beta$ is
# fine. If they differ a lot, the marker acts differently at different
# grades, and a model with separate slopes (or a [multinomial](../../../docs/terms/multinomial-distribution.md) model) is
# needed.

# %%
X_marker = np.column_stack([np.ones(200), marker])
cut_slopes = []
for j, label in enumerate(["above none", "above thin", "above moderate"]):
    cut_fit = models.GeneralizedLinearModel(X_marker, (grade > j).astype(float), ["intercept", "marker"], family="binomial")
    cut_slopes.append(estimation.Interval(cut_fit.coef[1], cut_fit.coef[1] - 1.96 * cut_fit.se[1],
                                          cut_fit.coef[1] + 1.96 * cut_fit.se[1]))
    print(f"{label:>15}: slope {cut_slopes[-1]}")

fig, ax = plt.subplots(figsize=(7, 2.8))
plots.interval_plot(ax, cut_slopes, labels=["above none", "above thin", "above moderate"],
                    colors=[plots.PALETTE["blue"]] * 3, title="One slope per cut point, with 95% intervals")
ax.axvline(ordinal["beta"][0], color=plots.PALETTE["red"], linestyle="--", label="common slope of the ordinal model")
ax.set_xlabel("slope of the marker (log-odds)")
ax.legend(fontsize=8)
course.show(fig, "proportional_odds_check")

# %% [markdown]
# **What you see.** The three slopes scatter around the common slope
# (dashed line), and their intervals overlap. The data were made with one
# common slope, so this scatter is what sampling noise alone looks like
# with 200 patients. With real data, the warning sign is a steady trend in
# the slopes that is large compared with these intervals.

# %% [markdown]
# ## What to take away
#
# 1. More terms always fit the data in hand better; judge a model on new
#    data or with a score that charges for complexity.
# 2. AIC $= -2\hat\ell + 2k$ aims at prediction (use AIC$_c$ in small
#    samples); BIC $= -2\hat\ell + k\log n$ picks smaller models; compare
#    them only across models for the same data.
# 3. Use a likelihood-ratio test for a planned question, cross-validation to
#    check predictions, and never test a model on the data that chose it.
# 4. For ordered categories use the proportional-odds model: one odds ratio
#    for "a higher category", and thresholds for the cut points.
# 5. Check the assumption by fitting one logistic regression per cut point.
#
# ## Sources
#
# - Akaike H (1974). A new look at the statistical model identification. *IEEE Transactions on Automatic Control* 19(6):716-723. [doi](https://doi.org/10.1109/TAC.1974.1100705)
# - Brant R (1990). Assessing proportionality in the proportional odds model for ordinal logistic regression. *Biometrics* 46(4):1171-1178. [doi](https://doi.org/10.2307/2532457)
# - Burnham KP, Anderson DR (2004). Multimodel inference: understanding AIC and BIC in model selection. *Sociological Methods and Research* 33(2):261-304. [doi](https://doi.org/10.1177/0049124104268644)
# - Heinze G, Wallisch C, Dunkler D (2018). Variable selection - a review and recommendations for the practicing statistician. *Biometrical Journal* 60(3):431-449. [doi](https://doi.org/10.1002/bimj.201700067)
# - Hurvich CM, Tsai CL (1989). Regression and time series model selection in small samples. *Biometrika* 76(2):297-307. [doi](https://doi.org/10.1093/biomet/76.2.297)
# - McCullagh P (1980). Regression models for ordinal data. *Journal of the Royal Statistical Society B* 42(2):109-127. [doi](https://doi.org/10.1111/j.2517-6161.1980.tb01109.x)
# - Schwarz G (1978). Estimating the dimension of a model. *Annals of Statistics* 6(2):461-464. [doi](https://doi.org/10.1214/aos/1176344136)
# - Stone M (1977). An asymptotic equivalence of choice of model by cross-validation and Akaike's criterion. *Journal of the Royal Statistical Society B* 39(1):44-47. [doi](https://doi.org/10.1111/j.2517-6161.1977.tb01603.x)
# - Vrieze SI (2012). Model selection and psychological theory: a discussion of the differences between the Akaike information criterion (AIC) and the Bayesian information criterion (BIC). *Psychological Methods* 17(2):228-243. [doi](https://doi.org/10.1037/a0027127)
#
# **Next:** [Module 14 Mixed, multilevel, and repeated-measures models](14_mixed_models.ipynb).
