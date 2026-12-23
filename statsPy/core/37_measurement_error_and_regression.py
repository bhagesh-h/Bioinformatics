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
# **Curriculum link:** Topic 37, equations (37.1)-(37.6)
# ([Topic 37](../../../docs/topics/topic-37-measurement-error-attenuation-and-regression-to-the-mean.md))
# **Assumes:** `10`, `11`.
# **Reading order:** step 43 of 74, about 60 minutes.
#
# **Next:** [Module 38 Meta-analysis and evidence synthesis](38_meta_analysis.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 11 fitted a line: how much does the outcome change when the predictor grows by one? The model had an error term
# for the *outcome*. It took the predictor as known exactly.
#
# In the laboratory this is never true. A blood pressure, a gene count, a methylation value: measure again and you get another number. **What does
# this do to our results?** Many people answer: "It adds noise, so we only lose precision." We will see that this is wrong in three ways. Noise in a predictor makes effects
# too small. It can give an effect to a variable that has none. And it can make untreated patients seem to
# recover.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | noise in the predictor and noise in the outcome, eqs. (37.1)-(37.3) | repeated studies in a loop |
# | reliability, and how to correct a slope, eq. (37.4) | the [covariance](../../../docs/terms/covariance.md) of two measurements |
# | noise in one predictor changes the others | regression with two predictors |
# | [regression to the mean](../../../docs/terms/regression-to-the-mean.md), eqs. (37.5)-(37.6) | selecting extreme values |
# | how to use a baseline value in a trial | comparing three analyses |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots                # course library

course.setup("37_measurement_error_and_regression")
rng = np.random.default_rng(37)

# %% [markdown]
# ## 1. The same noise, two different effects
#
# The true predictor is $X$. We measure (eq. (37.1))
#
# $$W = X + U$$
#
# where $U$ is the measurement error. It is zero on average and has nothing to do with $X$. We simulate 500 samples in which the outcome $Y$ grows by
# exactly 1 when $X$ grows by 1. Then we add the same noise once to the predictor and once to the outcome.

# %%
X = rng.normal(size=500)
Y = X + rng.normal(0, 0.5, 500)
panels = {"no noise added": (X, Y), "noise in the predictor": (X + rng.normal(size=500), Y), "noise in the outcome": (X, Y + rng.normal(size=500))}

fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharex=True, sharey=True)
for ax, (name, (x, y)), colour in zip(axes, panels.items(), ["blue", "red", "orange"]):
    fit = stats.linregress(x, y)
    ax.scatter(x, y, s=6, color=plots.PALETTE[colour], alpha=0.5)
    ax.axline((0, 0), slope=1, color="black", ls="--", label="truth: slope 1")
    ax.axline((0, fit.intercept), slope=fit.slope, color="black", lw=2.5, label=f"fitted: slope {fit.slope:.2f}")
    ax.set_title(name)
    ax.set_xlabel("measured predictor")
    ax.legend(loc="upper left", fontsize=9)
axes[0].set_ylabel("measured outcome")
course.show(fig, "two_kinds_of_noise")

# %% [markdown]
# **What you see.** Noise in the outcome moves the points up and down. The line stays where it is. Noise in the predictor moves the points left and right. The
# cloud becomes wider, and the line becomes flatter. The slope is only about half of the truth.
#
# How much flatter? The **reliability** $\lambda$ (lambda) is the share of the measured [variance](../../../docs/terms/variance.md) that is real (eqs. (37.2)-(37.3)):
#
# $$\lambda = \frac{\sigma_X^2}{\sigma_X^2 + \sigma_U^2}, \qquad \text{expected slope} = \lambda \cdot \text{true slope}$$
#
# where $\sigma_X^2$ is the variance of the true values and $\sigma_U^2$ the variance of the error. Here both are 1, so $\lambda = 0.5$. This flattening is called
# **[attenuation](../../../docs/terms/reliability-ratio-and-attenuation.md)**.
#
# It matters in real studies. Clarke et al. (1999) used repeated blood pressure and cholesterol measurements from two large cohorts.
# With one baseline value, the link between these factors and disease was underestimated by about a third in the first decade, and by about a half in the second.

# %% [markdown]
# ## 2. Measure twice, then correct
#
# To know $\lambda$ we need a second measurement of the same samples. The real part is the same in both, the error is new. So the *covariance* of the two
# measurements contains only the real variance:
#
# $$\hat\lambda = \frac{\widehat{\mathrm{Cov}}(W_1, W_2)}{\widehat{\mathrm{Var}}(W_1)}, \qquad \hat\beta_{\text{corrected}} = \frac{\hat\beta_W}{\hat\lambda}$$
#
# where $W_1$ and $W_2$ are the two measurements and $\hat\beta_W$ is the slope that we got with the noisy predictor (eq. (37.4)).

# %%
# Saved in the course library as biostat/estimation.py
def reliability(first, second):
    """Share of the variance that is real, from two measurements of the same samples."""
    return np.cov(first, second)[0, 1] / np.mean([np.var(first, ddof=1), np.var(second, ddof=1)])


# %% [markdown]
# Is a bigger study a cure? We repeat the study 1,000 times, with 100 and with 1,000 samples.

# %%
from biostat import estimation

def one_study(n):
    x = rng.normal(size=n)
    y = x + rng.normal(0, 0.5, n)
    first, second = x + rng.normal(size=n), x + rng.normal(size=n)
    slope = stats.linregress(first, y).slope
    return slope, slope / estimation.reliability(first, second)

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharex=True)
rows = {}
for ax, n in zip(axes, [100, 1000]):
    slopes = np.array([one_study(n) for _ in range(1000)])
    for column, (name, colour) in enumerate([("noisy predictor", "red"), ("corrected", "green")]):
        ax.hist(slopes[:, column], np.linspace(0.2, 1.8, 81), color=plots.PALETTE[colour], alpha=0.6, label=name)
        rows[f"{n} samples, {name}"] = {"average slope": slopes[:, column].mean(), "standard deviation": slopes[:, column].std(ddof=1)}
    ax.axvline(1, color="black", ls="--", label="truth")
    ax.set_xlabel("slope")
    ax.set_ylabel("studies")
    ax.set_title(f"{n} samples")
    ax.legend()
course.show(fig, "correction")
course.show_table(pd.DataFrame(rows).T, digits=2)

# %% [markdown]
# **What you see.** With more samples the uncorrected slope does not move towards 1. It becomes *more certain of the wrong value*. The corrected
# slope is right on average. It varies more, because $\hat\lambda$ is also an estimate.

# %% [markdown]
# ### Example 1: Correct a published slope
#
# **Goal.** A study reports a slope of 0.6. A pilot study says: variance of the true values 1, variance of the error 0.5. What is
# the slope without measurement error?

# %%
reliability = 1 / (1 + 0.5)
print(f"reliability {reliability:.2f}, corrected slope {0.6 / reliability:.2f}")

# %% [markdown]
# **What you see.** 0.9.
#
# **Why.** One third of the measured variance is noise, so one third of the slope was lost.

# %% [markdown]
# ### Example 2: How many replicates?
#
# **Goal.** The mean of $k$ measurements has only $1/k$ of the error variance. How reliable is it for a good, a medium and a
# poor assay?

# %%
replicates = np.array([1, 2, 4, 8])
course.show_table(pd.DataFrame({f"error variance {error}": 1 / (1 + error / replicates) for error in (0.25, 1, 4)}, index=[f"mean of {k}" for k in replicates]), digits=2)

# %% [markdown]
# **What you see.** The good assay is fine with one measurement. The medium one needs four to reach 0.8. The poor one does not get there
# with eight.
#
# **Why.** If the assay is your *predictor*, replicates remove [bias](../../../docs/terms/bias.md). If it is your *outcome*, they only make the result more precise, and more patients do
# that too. So spend replicates on the predictor.

# %% [markdown]
# ## 3. Noise in one predictor, a false effect in another
#
# "Measurement error only makes effects smaller." This is one of the five myths that van Smeden et al. (2020) describe. With two predictors
# it can be wrong.
#
# Smoking ($X_1$) damages the lung. A gene ($X_2$) is higher in smokers but does nothing to the lung. We want to know if the gene matters, so we adjust for
# smoking. Once we know the true smoking dose, and once we have only a questionnaire.

# %%
n = 5000
smoking = rng.normal(size=n)
gene = 0.7 * smoking + np.sqrt(1 - 0.7**2) * rng.normal(size=n)
damage = 1.0 * smoking + rng.normal(0, 0.5, n)                             # the gene is not in this line
questionnaire = smoking + rng.normal(size=n)

def coefficients(smoking_measured):
    design = np.column_stack([np.ones(n), smoking_measured, gene])
    return np.linalg.lstsq(design, damage, rcond=None)[0][1:]

effects = pd.DataFrame([coefficients(smoking), coefficients(questionnaire), [1, 0]], index=["true smoking dose", "questionnaire", "truth"], columns=["smoking", "gene"])
course.show_table(effects, digits=2)

# %% [markdown]
# **What you see.** With the questionnaire the gene gets a clear effect. It has none.
#
# **Why.** The questionnaire tells only a part of the smoking. The gene knows some of the rest, so the regression uses it. This is
# **[residual](../../../docs/terms/residual.md) [confounding](../../../docs/terms/confounder.md)**: adjusting for a badly measured confounder adjusts only partly (Module 32). More samples do not help.

# %% [markdown]
# ## 4. Recovery without treatment
#
# We measure a biomarker in 2,000 people and invite the highest 10%. They come back a month later. Nobody was treated.
#
# If two measurements have the same mean $\mu$ and [standard deviation](../../../docs/terms/standard-deviation.md) and the [correlation](../../../docs/terms/correlation.md) $\rho$ (rho), then (eqs. (37.5)-(37.6))
#
# $$\text{expected second value} = \mu + \rho\,(y_1 - \mu), \qquad \text{expected change} = (\rho - 1)(y_1 - \mu)$$
#
# where $y_1$ is the first value. This is **regression to the mean**.

# %%
def two_visits(n, correlation, mean=100, sd=15):
    first = rng.normal(size=n)
    second = correlation * first + np.sqrt(1 - correlation**2) * rng.normal(size=n)
    return mean + sd * first, mean + sd * second

first, second = two_visits(2000, 0.5)
invited = first > np.quantile(first, 0.9)
expected = (0.5 - 1) * (first[invited].mean() - 100)
print(f"invited group: first visit {first[invited].mean():.1f}, second visit {second[invited].mean():.1f}, change {second[invited].mean() - first[invited].mean():+.1f} (eq. (37.6): {expected:+.1f})")
print(f"everybody:     first visit {first.mean():.1f}, second visit {second.mean():.1f}")

fig, axes = plt.subplots(1, 2, figsize=(12, 4.4))
axes[0].scatter(first[~invited], second[~invited], s=5, color="lightgrey")
axes[0].scatter(first[invited], second[invited], s=8, color=plots.PALETTE["red"], label="invited: highest 10%")
axes[0].axline((100, 100), slope=1, color="black", ls="--", label="no change")
axes[0].axline((100, 100), slope=0.5, color=plots.PALETTE["blue"], lw=2, label="expected second value")
axes[0].set_xlabel("first visit")
axes[0].set_ylabel("second visit")
axes[0].legend(fontsize=9)
some = np.flatnonzero(invited)[:40]
axes[1].plot([1, 2], np.array([first[some], second[some]]), color="lightgrey", lw=0.8)
axes[1].plot([1, 2], [first[invited].mean(), second[invited].mean()], "o-", color=plots.PALETTE["red"], lw=3, label="mean of the invited")
axes[1].axhline(100, color="black", ls="--", label="mean of everybody")
axes[1].set_xticks([1, 2], ["first visit", "second visit"])
axes[1].set_xlim(0.7, 2.3)
axes[1].legend(fontsize=9)
course.show(fig, "regression_to_the_mean")

# %% [markdown]
# **What you see.** The invited people improve by about 12 points. The group as a whole does not change.
#
# **Why.** A very high first value is partly a high person and partly a high moment. The person comes back, the moment does not.
#
# Barnett et al. (2005) call this a ubiquitous phenomenon that should always be considered when a change is seen. It is stronger when the measurement is noisy. Only a **control group, chosen in the same way**, shows what the
# treatment adds.

# %% [markdown]
# ### Example 3: Expect the drop
#
# **Goal.** The population mean is 100 and two measurements have a correlation of 0.6. A patient has 130. What do we expect next
# time, without treatment?

# %%
expected = 100 + 0.6 * (130 - 100)
print(f"expected {expected:.0f}, change {expected - 130:+.0f}")

# %% [markdown]
# **What you see.** 118, so 12 points less.
#
# **Why.** A drug that "lowers the value by 12 points" in such patients has done nothing.

# %% [markdown]
# ## 5. How to use the first value in a trial
#
# In a [randomised](../../../docs/terms/randomisation.md) trial we measure before and after. There are three ways to compare the groups:
#
# - **after only:** compare the second values;
# - **change:** compare the differences, second minus first;
# - **adjusted** (ANCOVA): regression of the second value on group and first value.
#
# The true effect is -5. We repeat a trial with 60 patients 2,000 times, for a noisy, a medium and a stable biomarker.

# %%
def trial(correlation, n=60):
    drug = np.repeat([0, 1], n // 2)
    before, after = two_visits(n, correlation)
    after = after - 5 * drug
    design = np.column_stack([np.ones(n), drug, before])
    return (after[drug == 1].mean() - after[drug == 0].mean(),
            (after - before)[drug == 1].mean() - (after - before)[drug == 0].mean(),
            np.linalg.lstsq(design, after, rcond=None)[0][1])

ways = ["after only", "change", "adjusted"]
estimates = {correlation: np.array([trial(correlation) for _ in range(2000)]) for correlation in (0.2, 0.5, 0.8)}
course.show_table(pd.DataFrame({f"correlation {c}": values.mean(axis=0) for c, values in estimates.items()}, index=[f"{way}: average estimate" for way in ways]), digits=1)
course.show_table(pd.DataFrame({f"correlation {c}": values.std(axis=0, ddof=1) for c, values in estimates.items()}, index=[f"{way}: standard error" for way in ways]), digits=2)

fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
for ax, (correlation, values) in zip(axes, estimates.items()):
    ax.boxplot(values, widths=0.6, showfliers=False, medianprops={"color": plots.PALETTE["red"], "linewidth": 2})
    ax.axhline(-5, color="black", ls="--")
    ax.set_xticks([1, 2, 3], ways)
    ax.set_title(f"correlation {correlation}")
axes[0].set_ylabel("estimated effect (truth: -5)")
course.show(fig, "baseline")

# %% [markdown]
# **What you see.** All three are right on average. They differ in precision. When the biomarker is noisy, the change is the worst: it adds the noise of
# the first value. When it is stable, "after only" is the worst: it throws information away. The adjusted analysis is the best or equal to the best each
# time.
#
# Vickers (2001) found the same in simulations, and percentage change was the weakest of all. This is for *randomised* trials. If the groups already differ at
# the start and nobody randomised them, "change" and "adjusted" can contradict each other, and neither is safe (Van Breukelen 2006).

# %% [markdown]
# ## 6. What to do when
#
# | Situation | Do this |
# |---|---|
# | the predictor is an assay | measure some samples twice and report the reliability |
# | a small effect of a noisy predictor | do not call the effect small; correct it or say that it is attenuated |
# | the confounder is badly measured | expect residual confounding; measure it better |
# | you can afford replicates | give them to the predictor |
# | patients were chosen for extreme values | control group chosen in the same way |
# | randomised trial with a baseline | adjust for the baseline |
# | percentage change | avoid it as an outcome |

# %% [markdown]
# ## What to take away
#
# 1. Noise in the outcome costs precision. Noise in a predictor makes its slope too small.
# 2. A larger study does not repair this. It makes the wrong answer more certain.
# 3. Two measurements of the same samples give the reliability and the correction.
# 4. Noise in one predictor can create an effect in another.
# 5. Extreme values move towards the mean on their own.
# 6. In a randomised trial, adjust for the first value.
#
# ## Sources
#
# - Barnett AG, van der Pols JC, Dobson AJ (2005). Regression to the mean: what it is and how to deal with it. *International Journal of Epidemiology* 34(1):215-220. [doi](https://doi.org/10.1093/ije/dyh299)
# - Clarke R, et al. (1999). Underestimation of risk associations due to regression dilution in long-term follow-up of prospective studies. *American Journal of Epidemiology* 150(4):341-353. [doi](https://doi.org/10.1093/oxfordjournals.aje.a010013)
# - Van Breukelen GJ (2006). ANCOVA versus change from baseline: more power in randomized studies, more bias in nonrandomized studies. *Journal of Clinical Epidemiology* 59(9):920-925. [doi](https://doi.org/10.1016/j.jclinepi.2006.02.007)
# - van Smeden M, Lash TL, Groenwold RHH (2020). Reflection on modern methods: five myths about measurement error in epidemiological research. *International Journal of Epidemiology* 49(1):338-347. [doi](https://doi.org/10.1093/ije/dyz251)
# - Vickers AJ (2001). The use of percentage change from baseline as an outcome in a controlled trial is statistically inefficient: a simulation study. *BMC Medical Research Methodology* 1:6. [doi](https://doi.org/10.1186/1471-2288-1-6)
#
# **Next:** [Module 38 Meta-analysis and evidence synthesis](38_meta_analysis.ipynb).
