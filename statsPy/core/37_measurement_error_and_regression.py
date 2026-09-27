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
# # Module 37: Measurement error, attenuation, and regression to the mean
#
# **Curriculum link:** `stats.md` -> Topic 37, equations (37.1)-(37.6)
# ([Topic 37](../../../stats.md#topic-37-measurement-error-attenuation-and-regression-to-the-mean))
# **Assumes:** `10`, `11`.
#
# **Next:** [Module 38 Meta-analysis](38_meta_analysis.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the classical error model and the [reliability ratio](../../../glossary.md#reliability-ratio-and-attenuation), eq. (37.1)-(37.3) | adding noise to a simulated variable |
# | error in X biases the slope; error in Y does not | fitting slopes with `np.polyfit` |
# | correcting with replicate measurements, eq. (37.4) | [covariance](../../../glossary.md#covariance) of two replicates |
# | error in one predictor biases the others | multiple regression |
# | [regression to the mean](../../../glossary.md#regression-to-the-mean), eq. (37.5)-(37.6) | selecting extreme samples |
# | change scores versus adjusting for baseline | comparing [estimators](../../../glossary.md#estimator) by simulation |
#
# The story: every assay measures with error. Where the error sits (in the
# predictor or in the outcome) and how samples were selected decide whether it
# merely adds noise or creates false conclusions.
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

OUT = setup("37_measurement_error_and_regression")
rng = np.random.default_rng(37)
slope = lambda x, y: np.polyfit(x, y, 1)[0]

# %% [markdown]
# ## 1. Error in X shrinks the slope; error in Y does not
#
# The classical model (eq. (37.1)): we observe $W = X + U$ with
# $\mathbb E[U] = 0$ and $U$ independent of $X$, where $X$ is the true value and
# $U$ the measurement error. Regressing $Y$ on $W$ gives (eq. (37.2)-(37.3))
#
# $$\mathbb E[\hat\beta_W] = \lambda\beta_X,\qquad \lambda = \frac{\sigma_X^2}{\sigma_X^2+\sigma_U^2}$$
#
# where $\beta_X$ is the slope on the true $X$, $\sigma_X^2$ and $\sigma_U^2$
# the [variances](../../../glossary.md#variance) of $X$ and $U$, and $\lambda$ the **reliability ratio** (the
# share of the observed variance that is real).
#
# **What this cell does.** Simulates 500 samples with true slope 1, then fits
# the slope three ways: true $X$ and $Y$; noisy $W$ ($\sigma_U = 1$, so
# $\lambda = 0.5$); and true $X$ with extra noise in $Y$. **Output:** a
# three-panel figure.

# %%
n = 500
X = rng.normal(0, 1, n); Y = 1.0 * X + rng.normal(0, 0.5, n)
Wx = X + rng.normal(0, 1, n)                       # error in the predictor, lambda = 0.5
Yn = Y + rng.normal(0, 1, n)                       # error in the outcome
fig, axs = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
for ax, (xx, yy, t, col) in zip(axs, [(X, Y, "true X, true Y", "blue"), (Wx, Y, "noisy X (W)", "red"), (X, Yn, "noisy Y", "orange")]):
    b = slope(xx, yy); ax.scatter(xx, yy, s=5, color=COLORS[col], alpha=0.5)
    xs = np.array([-4, 4]); ax.plot(xs, b * xs + np.mean(yy) - b * np.mean(xx), color="black")
    ax.plot(xs, xs, "--", color=COLORS["grey"]); ax.set_xlim(-4, 4); ax.set_title(f"{t}: slope {b:.2f}"); ax.set_xlabel("predictor")
axs[0].set_ylabel("outcome")
show(fig, "attenuation")

# %% [markdown]
# **What you see.** With true values the slope is about 1 (dashed line). Noise
# in the predictor flattens the cloud horizontally and halves the slope, as
# $\lambda = 0.5$ predicts. Noise in the outcome only spreads points vertically:
# the slope stays near 1, it is just less precise. Spend assay effort on the
# predictor.
#
# ## 2. Attenuation is bias, not just noise
#
# **What this cell does.** Repeats the experiment 1,000 times with $n = 100$
# and collects the slope on $X$, on $W$, and the corrected slope
# $\hat\beta_W/\hat\lambda$ of section 3 (defined here so the three can be
# compared on one figure). $\hat\lambda$ comes from two replicate measurements
# $W_1, W_2$ of each sample: $\hat\lambda = \widehat{\mathrm{Cov}}(W_1, W_2)/\widehat{\mathrm{Var}}(W_1)$,
# because the covariance of two replicates contains only the true variance
# $\sigma_X^2$. **Output:** a figure.

# %%
def one_study(n_=100):
    x = rng.normal(0, 1, n_); y = x + rng.normal(0, 0.5, n_)
    w1, w2 = x + rng.normal(0, 1, n_), x + rng.normal(0, 1, n_)
    lam_hat = np.cov(w1, w2)[0, 1] / np.var(w1, ddof=1)
    return slope(x, y), slope(w1, y), slope(w1, y) / lam_hat
sims = np.array([one_study() for _ in range(1000)])
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for j, (lab, col) in enumerate([("slope on true X", "blue"), ("slope on noisy W", "red"), ("corrected W slope / lambda-hat", "green")]):
    ax.hist(sims[:, j], bins=np.linspace(0, 2, 61), alpha=0.6, color=COLORS[col], label=f"{lab}: mean {sims[:, j].mean():.2f}")
ax.axvline(1, color="black", ls="--"); ax.set_xlabel("estimated slope (truth = 1)"); ax.set_ylabel("studies"); ax.legend(fontsize=8)
ax.set_title("Error in X biases; correction removes bias, adds variance")
show(fig, "attenuation_sampling")

# %% [markdown]
# **What you see.** The noisy-$W$ slopes cluster tightly around 0.5: a precise
# but wrong answer, so [confidence intervals](../../../glossary.md#confidence-interval) for $\beta$ almost never contain 1.
# The corrected slopes centre on 1 but spread more: the price of removing [bias](../../../glossary.md#bias).
#
# ## 3. Correcting for attenuation
#
# With a reliability estimate, eq. (37.4) corrects the slope and its variance:
#
# $$\hat\beta_X = \hat\beta_W/\hat\lambda,\qquad \widehat{\operatorname{Var}}(\hat\beta_X) = \widehat{\operatorname{Var}}(\hat\beta_W)/\hat\lambda^2$$
#
# where $\hat\lambda$ is estimated from replicates (as above) or from a
# validation study. Averaging $k$ replicates raises reliability to
# $\sigma_X^2/(\sigma_X^2 + \sigma_U^2/k)$.
#
# **What this cell does.** Plots the reliability of the mean of $k$ replicates
# for three error levels. **Output:** a figure.

# %%
k = np.arange(1, 11)
fig, ax = plt.subplots(figsize=(6, 3.6))
for su2, col in [(0.25, "blue"), (1.0, "orange"), (4.0, "red")]:
    ax.plot(k, 1 / (1 + su2 / k), "o-", color=COLORS[col], label=f"sigma_U^2 / sigma_X^2 = {su2}")
ax.set_ylim(0, 1.02); ax.set_xlabel("replicates averaged, k"); ax.set_ylabel("reliability lambda")
ax.set_title("Replicates buy reliability"); ax.legend(fontsize=8, loc="lower right")
show(fig, "reliability_replicates")

# %% [markdown]
# **What you see.** A noisy assay (red) needs many replicates to reach a
# reliability of 0.8; a precise one (blue) is already there with one.
#
# ## 4. With several predictors, error is not just shrinkage
#
# **What this cell does.** The outcome depends only on $X_1$ (slope 1), not on
# $X_2$; the two are correlated ($r = 0.7$). $X_1$ is measured with error.
# Compares the fitted coefficients using true and noisy $X_1$. **Output:** a
# figure.

# %%
n4 = 5000
X1 = rng.normal(size=n4); X2 = 0.7 * X1 + np.sqrt(1 - 0.49) * rng.normal(size=n4)
Y4 = 1.0 * X1 + rng.normal(0, 0.5, n4)
W1 = X1 + rng.normal(0, 1, n4)
fit = lambda a: np.linalg.lstsq(np.column_stack([np.ones(n4), a, X2]), Y4, rcond=None)[0][1:]
coefs = pd.DataFrame([fit(X1), fit(W1)], columns=["coef of X1", "coef of X2"], index=["true X1", "noisy X1"])
fig, ax = plt.subplots(figsize=(6, 3.4))
xpos = np.arange(2)
ax.bar(xpos - 0.2, coefs.iloc[0], 0.4, color=COLORS["blue"], label="using true X1")
ax.bar(xpos + 0.2, coefs.iloc[1], 0.4, color=COLORS["red"], label="using noisy X1")
ax.axhline(0, color="black", lw=0.8); ax.set_xticks(xpos, ["X1 (truth 1)", "X2 (truth 0)"]); ax.set_ylabel("coefficient")
ax.set_title("Error in X1 leaks its effect into X2"); ax.legend(fontsize=8)
show(fig, "multivariable_error")
show_table(coefs)

# %% [markdown]
# **What you see.** With noisy $X_1$ its coefficient shrinks and $X_2$, which
# has no effect, picks up a clearly non-zero coefficient because it carries
# information about the true $X_1$. This is [residual](../../../glossary.md#residual) [confounding](../../../glossary.md#confounder): adjusting for
# a noisily measured confounder only partly removes it.
#
# ## 5. Regression to the mean
#
# Two measurements $Y_1, Y_2$ with mean $\mu$, equal SD and [correlation](../../../glossary.md#correlation) $\rho$
# satisfy (eq. (37.5)-(37.6))
#
# $$\mathbb E[Y_2\mid Y_1=y_1] = \mu + \rho(y_1-\mu),\qquad \mathbb E[Y_2 - Y_1 \mid Y_1 = y_1] = (\rho-1)(y_1-\mu)$$
#
# so samples selected for an extreme first value move towards $\mu$ the second
# time, with no treatment at all.
#
# **What this cell does.** 2,000 people with a biomarker measured twice
# ($\mu = 100$, SD 15, $\rho = 0.5$), no intervention. Selects the top 10% at
# the first visit and plots both visits. **Output:** a two-panel figure.

# %%
mu, sd, rho = 100, 15, 0.5
Y1 = rng.normal(0, 1, 2000); Y2 = rho * Y1 + np.sqrt(1 - rho ** 2) * rng.normal(0, 1, 2000)
Y1, Y2 = mu + sd * Y1, mu + sd * Y2
top = Y1 > np.quantile(Y1, 0.9)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
ax1.scatter(Y1[~top], Y2[~top], s=4, color=COLORS["grey"], alpha=0.4); ax1.scatter(Y1[top], Y2[top], s=6, color=COLORS["red"], label="selected: top 10% at visit 1")
ax1.plot([40, 160], [40, 160], "k--", lw=0.8, label="no change")
ax1.plot([40, 160], [mu + rho * (40 - mu), mu + rho * (160 - mu)], color=COLORS["blue"], label="E[Y2 | Y1] (37.5)")
ax1.set_xlabel("visit 1"); ax1.set_ylabel("visit 2"); ax1.legend(fontsize=8); ax1.set_title("No treatment was given")
ax2.plot([1, 2], [Y1[top].mean(), Y2[top].mean()], "o-", color=COLORS["red"], lw=2)
ax2.axhline(mu, ls="--", color=COLORS["grey"]); ax2.set_xticks([1, 2], ["visit 1", "visit 2"]); ax2.set_xlim(0.7, 2.3)
ax2.set_ylabel("mean of selected group")
ax2.set_title(f"Selected group 'improves' by {Y2[top].mean() - Y1[top].mean():.1f}\n(37.6) predicts {(rho - 1) * (Y1[top].mean() - mu):.1f}")
show(fig, "regression_to_mean")

# %% [markdown]
# **What you see.** The selected group's mean falls by about half its distance
# from 100, exactly as (37.6) predicts with $\rho = 0.5$. A single-arm
# "before and after" study in a selected group measures this, not a treatment.
#
# ## 6. Change scores versus adjusting for baseline
#
# In a [randomised](../../../glossary.md#randomisation) trial with a baseline measurement there are three estimators
# of the treatment effect: the difference in follow-up values; the difference in
# change scores ($Y_2 - Y_1$); and ANCOVA, the treatment coefficient in
# $Y_2 \sim \text{treatment} + Y_1$. All are unbiased under randomisation; they
# differ in precision.
#
# **What this cell does.** 1,000 trials of 60 patients ($\rho = 0.5$, true
# effect $-5$); compares the spread of the three estimators. **Output:** a box
# plot.

# %%
def trial(n_=60, effect=-5.0):
    trt = np.repeat([0, 1], n_ // 2)
    z1 = rng.normal(size=n_); z2 = rho * z1 + np.sqrt(1 - rho ** 2) * rng.normal(size=n_)
    y1, y2 = mu + sd * z1, mu + sd * z2 + effect * trt
    follow = y2[trt == 1].mean() - y2[trt == 0].mean()
    change = (y2 - y1)[trt == 1].mean() - (y2 - y1)[trt == 0].mean()
    ancova = np.linalg.lstsq(np.column_stack([np.ones(n_), trt, y1]), y2, rcond=None)[0][1]
    return follow, change, ancova
est = np.array([trial() for _ in range(1000)])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.boxplot(est, orientation="horizontal", widths=0.5)
ax.set_yticks([1, 2, 3], [f"follow-up only (SD {est[:, 0].std():.2f})", f"change score (SD {est[:, 1].std():.2f})", f"ANCOVA (SD {est[:, 2].std():.2f})"])
ax.axvline(-5, color=COLORS["red"], ls="--"); ax.set_xlabel("estimated treatment effect (truth -5)")
ax.set_title("All unbiased; ANCOVA is the most precise")
show(fig, "ancova_vs_change")

# %% [markdown]
# **What you see.** All three centre on $-5$. With $\rho = 0.5$ the change
# score is no better than follow-up alone (subtracting a noisy baseline adds as
# much noise as it removes); ANCOVA uses the baseline optimally and is the most
# precise. In observational comparisons of groups that differ at baseline the
# estimators answer different questions and can disagree (Lord's paradox).
#
# # Problems
#
# ## Problem 1: Correct an attenuated slope
#
# **Your task.** A predictor has true variance 1 and error variance 0.5. The
# observed slope is 0.6. Compute $\lambda$ (eq. (37.2)) and the corrected slope
# (eq. (37.4)).
#
# **What you should see.** $\lambda = 0.667$; corrected slope 0.9.

# %%
with exercise():
    var_x, var_u, b_obs = 1.0, 0.5, 0.6
    lam = var_x / (var_x + ___)
    print(f"lambda = {lam:.3f};  corrected slope = {b_obs / lam:.2f}")
## SOLUTION (uncomment to check)
# var_x, var_u, b_obs = 1.0, 0.5, 0.6
# lam = var_x / (var_x + var_u)
# print(f"lambda = {lam:.3f};  corrected slope = {b_obs / lam:.2f}")

# %% [markdown]
# **Explanation.** A third of the observed variance is noise, so the slope was
# [shrunk](../../../glossary.md#shrinkage-and-empirical-bayes) by a third.
#
# ## Problem 2: Predict regression to the mean
#
# **Your task.** A biomarker has population mean 100 and test-retest
# correlation 0.6. A patient scores 130 at screening. Predict the expected
# second value and change (eq. (37.5)-(37.6)).
#
# **What you should see.** Expected 118, a change of $-12$.

# %%
with exercise():
    mu2, rho2, y1 = 100, 0.6, 130
    expected = mu2 + rho2 * (y1 - ___)
    print(f"expected second value {expected:.0f};  change {expected - y1:.0f}")
## SOLUTION (uncomment to check)
# mu2, rho2, y1 = 100, 0.6, 130
# expected = mu2 + rho2 * (y1 - mu2)
# print(f"expected second value {expected:.0f};  change {expected - y1:.0f}")

# %% [markdown]
# **Explanation.** A 12-point "improvement" is expected with no treatment; any
# claimed effect must be measured against a control group selected the same way.
#
# ## Problem 3: Where should the assay budget go?
#
# **Your task.** Error variance equals true variance ($\sigma_U^2 = \sigma_X^2 = 1$).
# Compute the reliability of the mean of $k = 1, 2, 4$ replicates of the
# predictor.
#
# **What you should see.** 0.50, 0.67, 0.80.

# %%
with exercise():
    for k_ in (1, 2, 4):
        print(f"k = {k_}: reliability {1 / (1 + 1 / ___):.2f}")
## SOLUTION (uncomment to check)
# for k_ in (1, 2, 4):
#     print(f"k = {k_}: reliability {1 / (1 + 1 / k_):.2f}")

# %% [markdown]
# **Explanation.** Replicating the predictor removes bias from the slope;
# replicating the outcome would only have improved precision.
#
# ## What to take away
#
# 1. Error in a predictor biases its slope towards zero by $\lambda$; error in
#    the outcome only costs precision.
# 2. Estimate reliability from replicates and correct, accepting more variance.
# 3. With several predictors, error in one biases the others (residual
#    confounding).
# 4. Selecting on an extreme value guarantees regression to the mean; use a
#    control group.
# 5. In randomised trials adjust for baseline (ANCOVA) rather than analysing
#    change scores.
#
# **Next:** [Module 38](38_meta_analysis.ipynb).
