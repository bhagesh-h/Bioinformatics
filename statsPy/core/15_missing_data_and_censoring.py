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
# # Module 15: Missing data, censoring, and detection limits
#
# **Curriculum link:** Topic 15, equations (15.1)-(15.9)
# ([Topic 15](../../../docs/topics/topic-15-missing-data-censoring-and-measurement-limits.md))
# **Assumes:** `11`, `13`.
# **Reading order:** step 27 of 72, about 135 minutes.
#
# **Next:** [Module 16 Matrix algebra](16_matrix_algebra.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 11 fitted a line, Module 13 modelled counts and
# yes/no outcomes, and Module 14 allowed for donors. All three took a complete
# table for granted: every row had every value.
#
# Real tables have holes. A patient missed a visit. A protein was too faint to
# detect. A tube broke. Most software drops the rows with holes without a
# word. Sometimes that is harmless and sometimes it gives a wrong answer with
# a small standard error. Which of the two happens depends on one question:
# **why is the value missing?** This module starts with that question and then
# builds the repair that fits each answer.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | three reasons for missing values: MCAR, MAR, MNAR, eqs. (15.1)-(15.3) | a true/false array marks the gaps |
# | why filling each gap once is not enough | |
# | multiple imputation and Rubin's rules, eqs. (15.4)-(15.7) | two functions built by hand |
# | why the outcome belongs in the imputation | |
# | detection limits are [censoring](../../../docs/terms/censoring.md), eq. (15.8) | maximising a [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) with `scipy.optimize` |
# | inverse-probability weighting, eq. (15.9) | weighted means |
# | what to do when the reason is the value itself | a sensitivity analysis |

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
from scipy import special, stats         # scipy: the logistic function, distributions
import course                            # course helpers: course.show(), course.show_table()
from biostat import estimation, models, plots   # course library

course.setup("15_missing_data_and_censoring")
rng = np.random.default_rng(15)

# %% [markdown]
# ## 1. Why is the value missing?
#
# Take 5,000 patients. We know everybody's age. A blood marker $y$ rises with
# age, and 40% of its values are missing. There are three kinds of reason:
#
# - **Missing completely at random (MCAR).** The tube broke. The gaps have
#   nothing to do with the patient (eq. (15.1)).
# - **Missing at random (MAR).** Older patients skip the blood test more often.
#   The gaps depend on something we *did* record, the age (eq. (15.2)).
# - **Missing not at random (MNAR).** The machine cannot see low values. The
#   gaps depend on the value that is missing (eq. (15.3)).
#
# With $M_i = 1$ when the marker of patient $i$ is missing and $M_i = 0$ when
# it is present, the three cases read
#
# $$\text{MCAR: } P(M_i = 1) \text{ is constant}, \qquad \text{MAR: } P(M_i = 1) \text{ depends on } \text{age}_i, \qquad \text{MNAR: } P(M_i = 1) \text{ depends on } y_i$$
#
# The name "missing at random" is unlucky. It does not mean "by chance". It
# means that once we take the recorded values into account, chance is all that
# is left.
#
# Because we simulate, we can remove values in all three ways from the same
# patients and compare with the full data. The analysis is the usual one: use
# only the patients who have a value (**complete cases**).

# %%
n_patients = 5000
age = rng.normal(50, 10, n_patients)
marker = 10 + 0.1 * age + rng.normal(0, 1, n_patients)

missing = {"MCAR: tubes broke": rng.random(n_patients) < 0.4,
           "MAR: older patients skip": rng.random(n_patients) < special.expit((age - 52.5) / 3),
           "MNAR: low values not seen": marker < np.quantile(marker, 0.4)}

def slope_on(x, y):
    """Slope of the least-squares line of y on x."""
    return np.polyfit(x, y, 1)[0]

rows = {"full data": [marker.mean(), slope_on(age, marker)]}
for reason, gone in missing.items():
    rows[reason] = [marker[~gone].mean(), slope_on(age[~gone], marker[~gone])]
course.show_table(pd.DataFrame(rows, index=["mean of the marker", "slope on age"]).T, digits=3)

fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True)
for ax, (reason, gone) in zip(axes, missing.items()):
    ax.scatter(age[gone], marker[gone], s=3, alpha=0.4, color=plots.PALETTE["light"], label="missing")
    ax.scatter(age[~gone], marker[~gone], s=3, alpha=0.4, color=plots.PALETTE["blue"], label="observed")
    ax.axhline(marker.mean(), color="black", linewidth=1)
    ax.axhline(marker[~gone].mean(), color=plots.PALETTE["red"], linewidth=2, linestyle="--")
    ax.set_title(reason, fontsize=10)
    ax.set_xlabel("age")
axes[0].set_ylabel("blood marker")
axes[0].legend(markerscale=4, fontsize=8)
course.show(fig, "three_reasons")

# %% [markdown]
# `rng.random(n) < p` is True with probability `p`, which is how we decide
# which values go missing; `~gone` means "not gone". `special.expit` turns the
# age into a probability between 0 and 1. **What you see.** The black line is
# the mean of all patients, the red dashed line the mean of the observed ones.
#
# - MCAR: the lines agree. We lost data, not accuracy.
# - MAR: the observed mean is too low, because the missing patients are older.
#   But the *slope* is right. Within each age the observed patients are a fair
#   sample.
# - MNAR: the mean and the slope are both wrong.
#
# Can the data tell us which case we have? No. MAR and MNAR differ only in the
# values we cannot see. Sterne et al. (2009) put it plainly: it is not possible
# to tell MAR from MNAR using the observed data. You have to argue for it, from
# how the values were collected.

# %% [markdown]
# ## 2. Filling each gap once
#
# From here to section 4 the reason is MAR: older patients skip the test. We
# want the mean of the marker for all patients. An obvious idea is to fill each
# gap with a good guess. Here are three ways to guess:
#
# 1. the mean of the observed values;
# 2. the value on the regression line for that patient's age;
# 3. the value on the line plus random noise of the right size.

# %%
gone = missing["MAR: older patients skip"]
slope, intercept = np.polyfit(age[~gone], marker[~gone], 1)
residual_sd = np.std(marker[~gone] - (intercept + slope * age[~gone]), ddof=2)

fillings = {"mean of the observed": np.full(gone.sum(), marker[~gone].mean()),
            "regression line": intercept + slope * age[gone],
            "line plus noise": intercept + slope * age[gone] + rng.normal(0, residual_sd, gone.sum())}
rows = {"full data": [marker.mean(), marker.std(ddof=1), slope_on(age, marker), np.corrcoef(age, marker)[0, 1]]}
fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharey=True)
for ax, (name, values) in zip(axes, fillings.items()):
    filled = marker.copy()
    filled[gone] = values
    rows[name] = [filled.mean(), filled.std(ddof=1), slope_on(age, filled), np.corrcoef(age, filled)[0, 1]]
    ax.scatter(age[~gone], marker[~gone], s=3, alpha=0.3, color=plots.PALETTE["blue"], label="observed")
    ax.scatter(age[gone], values, s=3, alpha=0.4, color=plots.PALETTE["orange"], label="filled in")
    ax.set_title(name, fontsize=10)
    ax.set_xlabel("age")
axes[0].set_ylabel("blood marker")
axes[0].legend(markerscale=4, fontsize=8)
course.show(fig, "single_filling")
course.show_table(pd.DataFrame(rows, index=["mean", "SD", "slope on age", "correlation with age"]).T, digits=3)

# %% [markdown]
# **What you see.**
#
# - Filling with the mean puts a flat stripe through the picture. The mean is
#   still wrong, the spread is too small and the slope is damaged. It is the
#   worst choice, and also a common one.
# - The regression line repairs the mean and the slope. But the filled values
#   have no scatter, so the [correlation](../../../docs/terms/correlation.md) with age looks stronger than it is.
# - Line plus noise looks like the real data, and all four numbers are right.
#
# So is the third way the answer? Not yet. A computer that receives the filled
# table does not know that 40% of it is guesswork. It will report a standard
# error for 5,000 measured patients. Sterne et al. (2009) list this as the
# usual fault of filling in once: standard errors that are too small, because
# nobody accounts for our uncertainty about the missing values.

# %% [markdown]
# ## 3. Multiple imputation: fill in several times
#
# The repair is simple to say. Fill the gaps $M$ times, each time with new
# random draws. Analyse each of the $M$ tables in the usual way. If the answers
# differ a lot, the missing values matter a lot. Then combine.
#
# **Step 1, the draws.** We draw from the regression line plus noise, as
# above. But the line itself is an estimate, so we also draw a new line each
# time, from the range of lines that fit the observed data. Skipping this would
# again understate the uncertainty. With $\hat{\boldsymbol\beta}$, $\mathbf X$
# and $\hat\sigma^2$ from the observed rows (Module 11), one draw is
#
# $$\sigma_*^2 = \frac{(n_{\text{obs}} - p)\,\hat\sigma^2}{\chi^2_{n_{\text{obs}} - p}}, \qquad \boldsymbol\beta_* \sim \mathcal N\!\big(\hat{\boldsymbol\beta},\ \sigma_*^2(\mathbf X^\top\mathbf X)^{-1}\big), \qquad y_i^* = \mathbf x_i^\top\boldsymbol\beta_* + \mathcal N(0, \sigma_*^2)$$
#
# where $n_{\text{obs}}$ is the number of observed rows, $p$ the number of
# coefficients and $\chi^2_{n_{\text{obs}} - p}$ a random draw from the
# [chi-square distribution](../../../docs/terms/chi-square-distribution.md) with that many [degrees of freedom](../../../docs/terms/degrees-of-freedom.md).
#
# **Step 2, Rubin's rules** (eqs. (15.4)-(15.7)). Table $m$ gives an estimate
# $\hat Q_m$ and its squared standard error $U_m$. Combine them:
#
# $$\bar Q = \frac1M\sum_m \hat Q_m, \qquad \bar U = \frac1M\sum_m U_m, \qquad B = \frac{1}{M-1}\sum_m(\hat Q_m - \bar Q)^2, \qquad T = \bar U + \Big(1 + \frac1M\Big)B$$
#
# where $\bar Q$ is the final estimate, $\bar U$ the usual uncertainty, $B$ the
# spread between the tables (the price of the gaps) and $T$ the total
# [variance](../../../docs/terms/variance.md), so the [standard error](../../../docs/terms/standard-error.md) is $\sqrt T$. The interval uses a
# [$t$ distribution](../../../docs/terms/t-distribution.md) with
# $\nu = (M-1)\big(1 + \bar U/((1 + 1/M)B)\big)^2$ degrees of freedom. The share
# $(1 + 1/M)B/T$ is the **fraction of missing information**.

# %%
# Saved in the course library as biostat/estimation.py
def impute_by_regression(X, y, missing, rng):
    """One random completion of y (eq. (15.4) needs several).

    X        design matrix, complete, with an intercept column
    y        the values; entries where `missing` is True are ignored
    missing  True where y has to be filled in
    A new regression line and a new noise SD are drawn each time, so repeated
    calls show the full uncertainty about the missing values.
    """
    X_observed = X[~missing]
    y_observed = y[~missing]
    n, p = X_observed.shape
    inverse = np.linalg.inv(X_observed.T @ X_observed)
    coef = inverse @ X_observed.T @ y_observed
    rss = np.sum((y_observed - X_observed @ coef) ** 2)
    sigma = np.sqrt(rss / rng.chisquare(n - p))
    drawn_coef = rng.multivariate_normal(coef, sigma ** 2 * inverse)
    completed = y.copy()
    completed[missing] = X[missing] @ drawn_coef + rng.normal(0, sigma, np.sum(missing))
    return completed

def pool_imputations(estimates, squared_ses, level=0.95):
    """Rubin's rules (eqs. (15.4)-(15.7)) for the results of M imputed tables.

    Returns the pooled Interval and a dictionary with the parts: within
    (U bar), between (B), total (T), df (nu) and missing_information.
    """
    estimates = np.asarray(estimates, dtype=float)
    M = len(estimates)
    within = np.mean(squared_ses)
    between = np.var(estimates, ddof=1)
    extra = (1 + 1 / M) * between
    total = within + extra
    df = (M - 1) * (1 + within / extra) ** 2
    half = stats.t.ppf(1 - (1 - level) / 2, df) * np.sqrt(total)
    centre = np.mean(estimates)
    return (Interval(float(centre), float(centre - half), float(centre + half), level),
            {"within": within, "between": between, "total": total, "df": df, "missing_information": extra / total})

# %% [markdown]
# We fill the 5,000 patients 20 times and pool the 20 means.

# %%
X_age = np.column_stack([np.ones(n_patients), age])
completed_means = []
completed_variances = []
for _ in range(20):
    completed = estimation.impute_by_regression(X_age, marker, gone, rng)
    completed_means.append(completed.mean())
    completed_variances.append(completed.var(ddof=1) / n_patients)
pooled, parts = estimation.pool_imputations(completed_means, completed_variances)

line_filled = marker.copy()
line_filled[gone] = fillings["regression line"]
course.show_table(pd.DataFrame(
    {"mean of the marker": [marker.mean(), marker[~gone].mean(), line_filled.mean(), pooled.estimate],
     "standard error": [stats.sem(marker), stats.sem(marker[~gone]), stats.sem(line_filled), np.sqrt(parts["total"])]},
    index=["full data", "complete cases", "filled once (line)", "20 imputations, pooled"]), digits=4)
print(f"fraction of missing information: {parts['missing_information']:.2f}")

fig, ax = plt.subplots(figsize=(8, 2.8))
ax.scatter(completed_means, rng.uniform(-0.12, 0.12, 20), color=plots.PALETTE["blue"], label="20 completed tables")
ax.plot([pooled.low, pooled.high], [-0.3, -0.3], color=plots.PALETTE["blue"], linewidth=3, label="pooled 95% interval")
ax.axvline(marker[~gone].mean(), color=plots.PALETTE["red"], linestyle="--", label="complete cases")
ax.axvline(marker.mean(), color="black", label="full data")
ax.set_ylim(-0.5, 0.6)
ax.set_yticks([])
ax.set_xlabel("mean of the marker")
ax.set_title("The spread of the dots is the price of the gaps")
ax.legend(fontsize=7, loc="upper center", ncol=4)
course.show(fig, "imputations")

# %% [markdown]
# **What you see.** The complete cases are far off. The 20 completed tables all
# land near the full-data mean, and they differ a little from each other. That
# difference enters the pooled standard error, which is now *larger* than the
# one from the full data. It should be: we know less than if we had measured
# everybody. The table filled once claims a standard error *smaller* than the
# full data, which cannot be right.
#
# One dataset shows the standard errors. To see which intervals keep their
# promise we repeat the study 1,000 times with 200 patients, and count how
# often a 95% interval contains the true mean of 15.

# %%
def interval_covers(rng, n=200):
    """One small study with MAR gaps. True for each method whose 95% interval contains 15."""
    a = rng.normal(50, 10, n)
    y = 10 + 0.1 * a + rng.normal(0, 1, n)
    m = rng.random(n) < special.expit((a - 52.5) / 3)
    X = np.column_stack([np.ones(n), a])
    mean_filled = np.where(m, y[~m].mean(), y)
    b1, b0 = np.polyfit(a[~m], y[~m], 1)
    line_filled = np.where(m, b0 + b1 * a, y)
    completed = [estimation.impute_by_regression(X, y, m, rng) for _ in range(20)]
    pooled, _ = estimation.pool_imputations([c.mean() for c in completed], [c.var(ddof=1) / n for c in completed])
    intervals = [estimation.t_interval(y), estimation.t_interval(y[~m]), estimation.t_interval(mean_filled),
                 estimation.t_interval(line_filled), pooled]
    return [interval.contains(15) for interval in intervals]

methods = ["full data", "complete cases", "filled with the mean", "filled with the line", "multiple imputation"]
coverage = pd.Series(np.mean([interval_covers(rng) for _ in range(1000)], axis=0), index=methods)
course.show_table(coverage.rename("share of intervals that contain the truth").to_frame(), digits=3)

fig, ax = plt.subplots(figsize=(7.5, 3))
ax.barh(methods[::-1], coverage[::-1], color=[plots.PALETTE[c] for c in ["green", "orange", "red", "red", "grey"]])
ax.axvline(0.95, color="black", linestyle="--")
ax.set_xlabel("share of 95% intervals that contain the true mean")
ax.set_title("Only multiple imputation keeps the promise")
course.show(fig, "coverage")

# %% [markdown]
# **What you see.** Complete cases and filling with the mean almost never
# contain the truth, although they claim 95%. Filling with the line is centred
# correctly but its intervals are too short, so it misses too often. Multiple
# imputation is close to 95%.
#
# How many imputations? Sterne et al. (2009) note that five were once thought
# enough and that at least 20 may be better, because with few imputations the
# answer changes from one run to the next. White et al. (2011) give practical
# guidance on the choice.

# %% [markdown]
# ### Example 1: Rubin's rules by hand
#
# **Goal.** Three imputed tables give the estimates 2.0, 2.4 and 2.2, each with
# a standard error of 0.3. Pool them.

# %%
Q = np.array([2.0, 2.4, 2.2])
within = 0.3 ** 2
between = np.var(Q, ddof=1)
total = within + (1 + 1 / 3) * between
print(f"estimate {Q.mean():.2f};  within {within:.3f}, between {between:.3f}, total {total:.3f};  SE {np.sqrt(total):.3f}")
check_interval, _ = estimation.pool_imputations(Q, [0.09, 0.09, 0.09])
print("with the library function:", check_interval)

# %% [markdown]
# **What you see.** The pooled estimate is the average, 2.2. Its standard error
# is 0.38 instead of 0.30.
#
# **Why.** The three tables disagree with a variance of 0.04. Rubin's rules add
# that disagreement, times $1 + 1/3$, to the usual variance of 0.09.

# %% [markdown]
# ## 4. Do not leave the outcome out
#
# So far the *outcome* had gaps. Often a *predictor* has them. Then there is a
# trap, and a well-known study fell into it.
#
# QRISK is a score for heart disease risk, built on a large database of British
# family doctors. In the first published version, cholesterol seemed to have
# nothing to do with heart disease, which surprised everybody. Sterne et al.
# (2009) tell what had happened. Most cholesterol values were missing (70% for
# HDL cholesterol). They had been imputed, but the imputation did not use the
# outcome, heart disease. A second fault, extreme cholesterol ratios, came from
# dividing imputed values. After the repair the link was there.
#
# Why must the outcome be used? A patient who became ill probably had higher
# cholesterol. If we ignore the illness, we give sick and healthy patients the
# same guesses. For the 70% with guessed values there is then no link at all,
# and the average link shrinks.
#
# We copy the situation: a risk score that rises by 0.5 for each unit of
# cholesterol, and 70% of the cholesterol values missing completely at random.

# %%
n_people = 2000
cholesterol = rng.normal(0, 1, n_people)                       # standardised
risk = 0.5 * cholesterol + rng.normal(0, 1, n_people)
no_cholesterol = rng.random(n_people) < 0.7

def pooled_slope(imputation_columns, n_imputations=20):
    """Impute cholesterol from the given columns, then pool the slope of risk on cholesterol."""
    slopes, variances = [], []
    for _ in range(n_imputations):
        completed = estimation.impute_by_regression(imputation_columns, cholesterol, no_cholesterol, rng)
        fit = models.LinearModel(np.column_stack([np.ones(n_people), completed]), risk, ["intercept", "cholesterol"])
        slopes.append(fit.coef[1])
        variances.append(fit.se[1] ** 2)
    return estimation.pool_imputations(slopes, variances)[0]

have = ~no_cholesterol
complete_fit = models.LinearModel(np.column_stack([np.ones(have.sum()), cholesterol[have]]), risk[have],
                                  ["intercept", "cholesterol"])
results = {"complete cases": complete_fit.intervals()[1],
           "imputed without the outcome": pooled_slope(np.ones((n_people, 1))),
           "imputed with the outcome": pooled_slope(np.column_stack([np.ones(n_people), risk]))}
for name, interval in results.items():
    print(f"{name:>28}: slope {interval}")

fig, ax = plt.subplots(figsize=(8, 2.6))
plots.interval_plot(ax, list(results.values()), labels=list(results), reference=0.5,
                    title="Leaving the outcome out hides most of the link")
ax.set_xlabel("slope of risk on cholesterol (true value 0.5)")
course.show(fig, "outcome_left_out")

# %% [markdown]
# **What you see.** Imputing without the outcome gives a slope of about 0.15,
# and an interval that is far from the truth. That is the expected damage:
# only the 30% with real values carry the link, and $0.3 \times 0.5 = 0.15$.
# Imputing with the outcome recovers 0.5.
#
# Is it cheating to use the outcome? No. The imputed value should look like the
# value that was lost, and the lost value was related to the outcome. The rule
# from Sterne et al. (2009): put in every variable of your analysis, the outcome
# included, and every variable that predicts the gaps.
#
# The complete cases are also fine here, because these gaps are MCAR. They
# only waste data.

# %% [markdown]
# ## 5. Below the detection limit: not missing, but censored
#
# An instrument has a lowest amount it can see, the **limit of detection** $L$.
# A result "below $L$" is not a gap. It tells us that the value lies between
# zero and $L$. Such a value is called **[censored](../../../docs/terms/censoring.md)**.
#
# To use that fact, write down how probable the data are for a given mean $\mu$
# and [standard deviation](../../../docs/terms/standard-deviation.md) $\sigma$. A detected value contributes the height
# of the normal curve at that value. An undetected one contributes the area
# under the curve below $L$, which is the probability of being undetected
# (eq. (15.8)):
#
# $$\text{likelihood}(\mu,\sigma) = \prod_{\text{detected}}\frac{1}{\sigma}\,\phi\!\left(\frac{y_i-\mu}{\sigma}\right)\ \times \prod_{\text{undetected}}\Phi\!\left(\frac{L-\mu}{\sigma}\right)$$
#
# where $\phi$ is the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) curve and $\Phi$ the area to its left. We
# look for the $\mu$ and $\sigma$ that make this product largest.

# %%
# Saved in the course library as biostat/estimation.py
from scipy import optimize

def censored_normal(values, detected, limit):
    """Mean and SD of a normal distribution when values below `limit` are
    only known to be below it (eq. (15.8)), by maximum likelihood."""
    seen = np.asarray(values)[detected]
    n_unseen = np.sum(~detected)

    def negative_loglik(parameters):
        mu, log_sigma = parameters                       # the log keeps sigma positive
        sigma = np.exp(log_sigma)
        return -(np.sum(stats.norm.logpdf(seen, mu, sigma)) + n_unseen * stats.norm.logcdf(limit, mu, sigma))

    result = optimize.minimize(negative_loglik, [np.mean(seen), np.log(np.std(seen))], method="BFGS")
    return {"mean": result.x[0], "sd": np.exp(result.x[1])}

# %% [markdown]
# We try it on 400 concentrations. On the natural-log scale they are normal with
# mean 5 and standard deviation 2, and the limit hides the lowest 35%. Two
# shortcuts are common in practice: drop the undetected values, or replace each
# by half the limit, $L/2$. On the log scale half the limit is $\log L - \log 2$.

# %%
log_concentration = rng.normal(5, 2, 400)
log_limit = np.quantile(log_concentration, 0.35)
detected = log_concentration > log_limit
half_limit = np.where(detected, log_concentration, log_limit - np.log(2))
fitted = estimation.censored_normal(log_concentration, detected, log_limit)
course.show_table(pd.DataFrame(
    {"mean": [log_concentration[detected].mean(), half_limit.mean(), fitted["mean"], 5.0],
     "SD": [log_concentration[detected].std(ddof=1), half_limit.std(ddof=1), fitted["sd"], 2.0]},
    index=["drop undetected", "replace by L/2", "censored likelihood", "truth"]), digits=2)

fig, ax = plt.subplots(figsize=(8, 3.8))
grid = np.linspace(-2, 12, 300)
curve = stats.norm.pdf(grid, fitted["mean"], fitted["sd"])
ax.hist(log_concentration[detected], bins=25, weights=np.full(detected.sum(), 1 / (400 * np.ptp(log_concentration[detected]) / 25)),
        color=plots.PALETTE["blue"], alpha=0.6, label="detected values")
ax.plot(grid, curve, color=plots.PALETTE["red"], linewidth=2, label="fitted curve")
below = grid < log_limit
ax.fill_between(grid[below], curve[below], color=plots.PALETTE["red"], alpha=0.2, label="35% known only to be here")
ax.axvline(log_limit, color="black", linestyle="--", label="limit of detection")
ax.set_xlabel("log concentration")
ax.set_ylabel("density")
ax.set_title("The fit uses how many values fell below the limit")
ax.legend(fontsize=8)
course.show(fig, "censored_likelihood")

# %% [markdown]
# **What you see.** Dropping the undetected values gives a mean that is too high
# and a spread that is too small. Replacing by $L/2$ helps the mean but the
# spread is still too small. The censored likelihood comes closest to 5 and 2.
# It never invents a value; it only uses the count of values in the red area.
#
# Is $L/2$ always wrong? No, and that makes it treacherous. We repeat the study
# 200 times for three true spreads, always with 35% undetected.

# %%
def sd_ratios(true_sd, rng):
    """Estimated SD divided by the true SD: with L/2, and with the censored likelihood."""
    y = rng.normal(5, true_sd, 400)
    limit = np.quantile(y, 0.35)
    seen = y > limit
    replaced = np.where(seen, y, limit - np.log(2))
    return [replaced.std(ddof=1) / true_sd, estimation.censored_normal(y, seen, limit)["sd"] / true_sd]

true_sds = [0.5, 1, 2]
ratios = pd.DataFrame([np.mean([sd_ratios(s, rng) for _ in range(200)], axis=0) for s in true_sds],
                      index=[f"true SD {s}" for s in true_sds], columns=["replace by L/2", "censored likelihood"])
course.show_table(ratios, digits=2)

fig, ax = plt.subplots(figsize=(6.5, 3.4))
for column, colour in [("replace by L/2", "red"), ("censored likelihood", "blue")]:
    ax.plot(range(3), ratios[column], "o-", color=plots.PALETTE[colour], label=column)
ax.axhline(1, color="black", linestyle="--", linewidth=1)
ax.set_xticks(range(3), ratios.index)
ax.set_ylabel("estimated SD / true SD")
ax.set_title("Half the limit is right only by luck")
ax.legend(fontsize=8)
course.show(fig, "half_limit")

# %% [markdown]
# **What you see.** The censored likelihood is right every time (ratio 1). Half
# the limit makes the spread about 24% too large when the true value is 0.5,
# about right at 1, and about 18% too small at 2. You do not know the true
# spread, so you cannot know which case you are in. Lubin et al. (2004) came to
# the same advice by simulation: substitution can be [biased](../../../docs/terms/bias.md) unless only 5-10% of
# the values are below the limit.

# %% [markdown]
# ### Example 2: One undetected value, by hand
#
# **Goal.** The limit is 3. Under a normal curve with mean 5 and standard
# deviation 2, how probable is an undetected value? And with mean 4?

# %%
for mean in [5, 4]:
    print(f"mean {mean}: P(value < 3) = {stats.norm.cdf((3 - mean) / 2):.3f}")

# %% [markdown]
# **What you see.** 0.159 with mean 5, and 0.309 with mean 4.
#
# **Why.** Each undetected value makes the lower mean about twice as believable
# as the higher one. That is how the censored values pull the estimate down
# without anybody inventing a number for them.

# %% [markdown]
# ## 6. Weighting: let the observed speak for the missing
#
# Back to the older patients who skip the blood test. There is a repair that
# fills in nothing. If a patient of age 60 had only a 1 in 4 chance of being
# measured, then each measured patient of that age stands for four: themselves
# and three who are missing. So give them the weight 4, one divided by the
# chance of being observed (eq. (15.9)):
#
# $$\hat\theta_{\text{IPW}} = \frac{\sum_{i\ \text{observed}} y_i/\hat\pi_i}{\sum_{i\ \text{observed}} 1/\hat\pi_i}$$
#
# where $\hat\pi_i$ is the estimated chance that patient $i$ is observed. We
# estimate it with the [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) of Module 13, observed or not
# against age. This is **inverse-probability weighting**.

# %%
observed = ~gone
chance_model = models.GeneralizedLinearModel(np.column_stack([np.ones(n_patients), (age - 50) / 10]), observed.astype(float),
                                             ["intercept", "age"], family="binomial")
chance = special.expit(chance_model.coef[0] + chance_model.coef[1] * (age - 50) / 10)
weights = 1 / chance[observed]
weighted_mean = np.sum(weights * marker[observed]) / np.sum(weights)
print(f"complete cases {marker[observed].mean():.2f};  weighted {weighted_mean:.2f};  full data {marker.mean():.2f}")
print(f"largest weight {weights.max():.0f}; the 1% largest weights hold {np.sort(weights)[-len(weights) // 100:].sum() / weights.sum():.0%} of the total")

fig, ax = plt.subplots(figsize=(8, 4))
ax.scatter(age[gone], marker[gone], s=6, facecolors="none", edgecolors=plots.PALETTE["light"], label="missing")
ax.scatter(age[observed], marker[observed], s=np.minimum(4 * weights, 250), alpha=0.4, color=plots.PALETTE["blue"],
           label="observed (size: weight)")
ax.set_xlabel("age")
ax.set_ylabel("blood marker")
ax.set_title("The few older patients we did measure stand in for the rest")
ax.legend(fontsize=8)
course.show(fig, "weighting")

# %% [markdown]
# **What you see.** The dots grow with age. The weighted mean is close to the
# full data. The price is visible too: a handful of older patients carry much
# of the weight, so the answer depends on them. Seaman and White (2013) review
# how to check the weights and how to limit the largest ones.
#
# Weighting and imputation solve the same MAR problem from two sides. Imputation
# needs a model for the *marker*. Weighting needs a model for the *gaps*. Case
# study C4 uses the same weights to compare treatments.

# %% [markdown]
# ## 7. When the reason is the value itself
#
# Everything so far, except the detection limit, assumed MAR. What if patients
# drop out *because they feel worse*? Then the values we lost are lower than
# age and treatment predict, and no method can see it in the data.
#
# What we can do is ask **how wrong MAR would have to be to change our
# conclusion**. This is a **sensitivity analysis**, and Sterne et al.
# (2009) recommend it.
#
# Take a trial with 150 patients per arm. The treatment raises the score by 0.5,
# with a standard deviation of 1. In the treated arm 30% drop out, in the
# control arm 10%. First we impute under MAR, within each arm. Then we make the
# imputed values of the treated arm worse, by a shift $\delta$ (delta), and
# raise $\delta$ step by step.

# %%
n_arm = 150
treated = np.repeat([0.0, 1.0], n_arm)
score = 0.5 * treated + rng.normal(0, 1, 2 * n_arm)
dropped = rng.random(2 * n_arm) < np.where(treated == 1, 0.30, 0.10)
X_trial = np.column_stack([np.ones(2 * n_arm), treated])

shifts = np.arange(0, 2.01, 0.25)
completed_scores = [estimation.impute_by_regression(X_trial, score, dropped, rng) for _ in range(50)]
effects = []
for shift in shifts:
    estimates, variances = [], []
    for completed in completed_scores:
        worse = completed - shift * (dropped & (treated == 1))
        fit = models.LinearModel(X_trial, worse, ["intercept", "treated"])
        estimates.append(fit.coef[1])
        variances.append(fit.se[1] ** 2)
    effects.append(estimation.pool_imputations(estimates, variances)[0])
crossing = [shift for shift, e in zip(shifts, effects) if e.low <= 0]
print(f"assuming MAR: effect {effects[0]}")
print(f"the interval first includes 0 at a shift of {crossing[0]:.2f}" if crossing else "the interval never includes 0")

fig, ax = plt.subplots(figsize=(7.5, 3.8))
for shift, e in zip(shifts, effects):
    colour = plots.PALETTE["blue"] if e.low > 0 else plots.PALETTE["red"]
    ax.plot([shift, shift], [e.low, e.high], color=colour, linewidth=2)
    ax.scatter(shift, e.estimate, color=colour, zorder=3)
ax.axhline(0, color="black", linestyle="--", linewidth=1)
ax.set_xlabel("how much worse the treated drop-outs did than MAR assumes (delta, in SDs)")
ax.set_ylabel("treatment effect, 95% interval")
ax.set_title("How wrong can the assumption be before the conclusion changes?")
course.show(fig, "sensitivity")

# %% [markdown]
# **What you see.** At $\delta = 0$ the treatment works. As the drop-outs are
# made worse, the effect shrinks, and at some point (red) the interval includes
# 0. This is the **tipping point**.
#
# The figure does not say which $\delta$ is true. It turns a hidden assumption
# into a question that a doctor can answer: could treated patients who dropped
# out really have done that much worse than those who stayed? If that is not
# believable, the conclusion stands. If it is, say so in the paper.

# %% [markdown]
# ## 8. Which repair for which gap?
#
# | Why is it missing? | Use |
# |---|---|
# | Bad luck (MCAR) | complete cases are fair, imputation wastes less data |
# | Something you recorded (MAR), gaps in the outcome only | a regression that includes that variable, on complete cases |
# | Something you recorded (MAR), gaps in several variables | multiple imputation with the outcome in the model, or weighting |
# | Below a detection limit | the censored likelihood |
# | The value itself (MNAR) | multiple imputation plus a sensitivity analysis |
#
# Whatever you use, report how many values were missing, in which groups, and
# why you believe your assumption. In a survey of 59 medical papers that used
# multiple imputation, Sterne et al. (2009) found that 56 did not discuss whether
# MAR was plausible.

# %% [markdown]
# ## What to take away
#
# 1. Ask *why* the value is missing before you choose a method. The data cannot
#    tell MAR from MNAR.
# 2. Dropping incomplete rows is fair under MCAR. Under MAR it is fair for a
#    regression that includes the cause of the gaps, not for a simple mean.
# 3. Never fill gaps with the mean. Filling once, even well, gives standard
#    errors that are too small.
# 4. Multiple imputation fills several times and adds the disagreement to the
#    variance.
# 5. The imputation must use the outcome.
# 6. A value below the detection limit is censored. Use the censored likelihood,
#    not half the limit.
# 7. When MNAR is possible, show how large the departure must be to change your
#    conclusion.
#
# ## Sources
#
# - Lubin JH, et al. (2004). Epidemiologic evaluation of measurement data in the presence of detection limits. *Environmental Health Perspectives* 112(17):1691-1696. [doi](https://doi.org/10.1289/ehp.7199)
# - Seaman SR, White IR (2013). Review of inverse probability weighting for dealing with missing data. *Statistical Methods in Medical Research* 22(3):278-295. [doi](https://doi.org/10.1177/0962280210395740)
# - Sterne JAC, et al. (2009). Multiple imputation for missing data in epidemiological and clinical research: potential and pitfalls. *BMJ* 338:b2393. [doi](https://doi.org/10.1136/bmj.b2393)
# - White IR, Royston P, Wood AM (2011). Multiple imputation using chained equations: issues and guidance for practice. *Statistics in Medicine* 30(4):377-399. [doi](https://doi.org/10.1002/sim.4067)
#
# **Next:** [Module 16 Matrix algebra](16_matrix_algebra.ipynb).
