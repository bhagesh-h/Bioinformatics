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
# # Module 54: Aging clocks and mortality scores
#
# **Curriculum link:** Topic 54, equations (54.1)-(54.8)
# ([Topic 54](../../../docs/topics/topic-54-aging-clocks-and-mortality-scores.md))
# **Assumes:** `10`, `28a`, `28b`, `31`, `37`, `53`.
# **Reading order:** step 56 of 74, about 75 minutes.
#
# **Next:** [Module 59 Where clock signal comes from](59_clock_signal_and_change.ipynb).

# %% [markdown]
# ## Where we are
#
# An **aging clock** predicts age from methylation. The first clocks (Hannum
# et al. 2013; Horvath 2013) were trained on chronological age; later ones
# (PhenoAge, Levine et al. 2018; GrimAge, Lu et al. 2019) were trained on a
# *mortality* score, so that "older than your years" means "at higher risk of
# dying". Building one uses the penalised regression of Module 31 and the
# survival models of Modules 28a and 28b. This module builds a clock from
# start to finish and checks it the way a reader of a clock paper should,
# because each step has a trap:
#
# - the penalty is chosen by [cross-validation](../../../docs/terms/cross-validation.md), often with the **one-SE rule**;
# - predictions **shrink toward the training mean**, so "[age acceleration](../../../docs/terms/age-acceleration.md)"
#   must be defined with care;
# - accuracy (the [correlation](../../../docs/terms/correlation.md) $r$) depends on how wide the age range is;
# - a mortality clock needs a **parametric survival model** (Gompertz) to turn
#   risk into "years";
# - survival models on related people need **cluster-robust** [standard errors](../../../docs/terms/standard-error.md).

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | an elastic-net clock and the one-SE rule for the penalty, eq. (54.1) | `sklearn.linear_model.ElasticNet` along a penalty path |
# | Horvath's log-linear age transform for young ages, eq. (54.2) | |
# | age acceleration as [residual](../../../docs/terms/residual.md), difference or ratio; why predictions shrink, eq. (54.3) | |
# | validation: $r$, median absolute error, [calibration](../../../docs/terms/calibration.md) slope; range restriction, eq. (54.4) | |
# | the Gompertz [hazard](../../../docs/terms/hazard-and-hazard-ratio.md), 10-year risk, and "phenotypic age", eqs. (54.5)-(54.6) | [maximum likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) with `scipy.optimize` |
# | rescaling a score into years, eq. (54.7) | |
# | penalised Cox, time-dependent [AUC](../../../docs/terms/auc.md), cluster-robust SEs, eq. (54.8) | `lifelines.CoxPHFitter` |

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
from scipy import optimize, stats        # scipy: maximum likelihood and distributions
from sklearn.linear_model import ElasticNet   # scikit-learn: elastic net fits
from lifelines import CoxPHFitter        # lifelines: Cox models
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots        # course library

course.setup("54_aging_clocks")
rng = np.random.default_rng(54)

# %% [markdown]
# ## 1. Building a clock: elastic net and the one-SE rule
#
# 800 adults aged 20 to 90, 300 [CpGs](../../../docs/terms/cpg.md). Forty CpGs drift with age (some up, some
# down); the rest are noise. We hold out a test set of 300 people before doing
# anything else, so that every choice is made on the training set alone
# (Module 31). In real data with relatives, the split must be by family, as Lu
# et al. (2019) did for GrimAge, so that no family is on both sides.
#
# The [elastic net](../../../docs/terms/lasso-and-ridge-regression.md) (Module 31) minimises the squared error plus a penalty
# that mixes the lasso and ridge penalties, with strength $\lambda$. We fit
# it along a grid of $\lambda$ values and estimate the prediction error of
# each by 10-fold cross-validation. The value with the smallest
# cross-validated error, $\lambda_{\min}$, tends to keep too many CpGs. The
# **one-SE rule** picks the largest (simplest) $\lambda$ whose error is
# within one standard error of that minimum (eq. (54.1)):
#
# $$\lambda_{1\text{SE}} = \max\big\{\lambda : \overline{\text{CV}}(\lambda) \le \overline{\text{CV}}(\lambda_{\min}) + \text{SE}(\lambda_{\min})\big\}$$
#
# where $\overline{\text{CV}}(\lambda)$ is the mean error over the folds and
# $\text{SE}(\lambda_{\min})$ the standard error of that mean (the SD of the
# fold errors divided by $\sqrt{K}$, with $K$ folds). Levine et al. (2018)
# chose the penalty for the blood markers of PhenoAge in much this way, to
# keep the list short.

# %%
n_people, n_cpgs = 800, 300
age = rng.uniform(20, 90, n_people)
slopes = np.zeros(n_cpgs)
slopes[:40] = rng.choice([-1, 1], 40) * rng.uniform(0.01, 0.03, 40)
methylation = 0.5 + np.outer(age - 55, slopes) + rng.normal(0, 0.6, (n_people, n_cpgs))
test = np.zeros(n_people, dtype=bool)
test[rng.choice(n_people, 300, replace=False)] = True

# %%
# Saved in the course library as biostat/clocks.py
from sklearn.linear_model import ElasticNet


def elastic_net_cv(X, y, lambdas, alpha, n_folds, rng):
    """Cross-validated elastic net (sklearn's ElasticNet: penalty strength
    `lambdas`, lasso share `alpha`). Returns the mean CV error and its SE for
    each lambda, and lambda_min and lambda_1se (eq. (54.1))."""
    folds = np.array_split(rng.permutation(len(y)), n_folds)
    errors = np.zeros((n_folds, len(lambdas)))
    for k, held_out in enumerate(folds):
        train = np.setdiff1d(np.arange(len(y)), held_out)
        for j, lam in enumerate(lambdas):
            fit = ElasticNet(alpha=lam, l1_ratio=alpha, max_iter=5000).fit(X[train], y[train])
            errors[k, j] = np.mean((y[held_out] - fit.predict(X[held_out])) ** 2)
    mean, se = errors.mean(axis=0), errors.std(axis=0, ddof=1) / np.sqrt(n_folds)
    best = np.argmin(mean)
    one_se = np.max(np.asarray(lambdas)[mean <= mean[best] + se[best]])
    return {"mean": mean, "se": se, "lambda_min": lambdas[best], "lambda_1se": one_se}

# %% [markdown]
# scikit-learn calls the penalty strength `alpha` and the lasso share
# `l1_ratio`; the function hides that naming clash. Its objective is
# $\frac{1}{2n}\lVert\mathbf y - \mathbf X\boldsymbol\beta\rVert^2 + \lambda\big[\alpha\lVert\boldsymbol\beta\rVert_1 + \tfrac{1-\alpha}{2}\lVert\boldsymbol\beta\rVert_2^2\big]$,
# the same as R's glmnet (Friedman et al. 2010).

# %%
lambdas = np.logspace(0, -2.5, 25)
cv = elastic_net_cv(methylation[~test], age[~test], lambdas, 0.5, 10, rng)
clocks = {name: ElasticNet(alpha=cv[name], l1_ratio=0.5, max_iter=5000).fit(methylation[~test], age[~test])
          for name in ("lambda_min", "lambda_1se")}
for name, clock in clocks.items():
    kept = np.flatnonzero(clock.coef_)
    print(f"{name}: lambda = {cv[name]:.4f}, {len(kept)} CpGs kept, {np.sum(kept < 40)} of them truly age-related")

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.errorbar(np.log10(lambdas), cv["mean"], yerr=cv["se"], fmt="o-", color=plots.PALETTE["blue"], markersize=3)
for name, colour in [("lambda_min", "red"), ("lambda_1se", "orange")]:
    ax.axvline(np.log10(cv[name]), color=plots.PALETTE[colour], linestyle="--", label=name)
ax.set_xlabel("log10 lambda (stronger penalty to the right)")
ax.set_ylabel("10-fold CV mean squared error (years^2)")
ax.set_title("The one-SE rule takes a simpler clock at little cost")
ax.legend(fontsize=8)
course.show(fig, "one_se_rule")

# %% [markdown]
# **What you see.** The error curve is flat near its minimum. The one-SE
# choice sits to the right, with a stronger penalty and fewer CpGs, and keeps
# almost only true age CpGs; its error is within the noise of the minimum.
#
# The short list has a price. A stronger penalty pulls predictions further
# toward the mean. In a [simulation study](../../../docs/terms/monte-carlo-simulation.md) of clinical prediction models with
# few predictors, the one-SE rule often gave badly calibrated predictions, and
# the plain minimum did better (Dunias et al. 2024). Use the rule when a short
# list matters, and always check the calibration slope (section 2).
#
# **Young ages.** Methylation changes fast in childhood and slowly in adults.
# Horvath's clock (2013) therefore predicts a transformed age that is
# logarithmic below 20 and linear above (eq. (54.2)):
#
# $$F(\text{age}) = \begin{cases} \log(\text{age} + 1) - \log(21) & \text{age} \le 20 \\ (\text{age} - 20)/21 & \text{age} > 20 \end{cases}$$
#
# and converts predictions back with the inverse of $F$. Our cohort is all
# adults, where $F$ is a straight line, so we predict age directly.

# %%
def horvath_transform(age):
    """Horvath's age transform F (eq. (54.2))."""
    age = np.asarray(age, dtype=float)
    return np.where(age <= 20, np.log(age + 1) - np.log(21), (age - 20) / 21)


print("F(age) at ages 0, 5, 20, 40, 80:", np.round(horvath_transform([0, 5, 20, 40, 80]), 3))

# %% [markdown]
# **What you see.** Ages 0 to 20 are spread over about three units of $F$,
# and each later year adds only 1/21: the transform stretches childhood,
# where methylation moves fast.

# %% [markdown]
# ## 2. Validating the clock, and defining age acceleration
#
# On the held-out 300 people we report three numbers: the correlation $r$
# between predicted and actual age, the median absolute error in years, and
# the **calibration slope**, the slope of predicted on actual age. A
# penalised model pulls its predictions toward the training mean, so the
# slope is below 1: the young are predicted too old and the old too young.
#
# That matters for **age acceleration**. Three definitions appear in papers
# (eq. (54.3)):
#
# $$\text{difference} = \widehat{\text{age}} - \text{age}, \qquad \text{ratio (AMAR)} = \frac{\widehat{\text{age}}}{\text{age}}, \qquad \text{residual} = \widehat{\text{age}} - (a + b\cdot\text{age})$$
#
# where $\widehat{\text{age}}$ is the clock's prediction and
# $a + b\cdot\text{age}$ the fitted line of predicted on actual age in the
# study. Because of the [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), the difference is negatively correlated
# with age by construction, and the ratio (the "apparent methylomic aging
# rate" of Hannum et al. 2013) is both correlated with age and unstable at
# young ages. The residual is uncorrelated with age by construction. It is the
# usual marker of a person's biological age (Bell et al. 2019), and the age
# acceleration of GrimAge is defined this way (Lu et al. 2019).

# %%
predicted = clocks["lambda_1se"].predict(methylation[test])
actual = age[test]
slope, intercept = np.polyfit(actual, predicted, 1)
acceleration = {"difference": predicted - actual, "ratio (AMAR)": predicted / actual,
                "residual": predicted - (intercept + slope * actual)}
print(f"test set: r = {np.corrcoef(predicted, actual)[0, 1]:.3f}, median absolute error "
      f"{np.median(np.abs(predicted - actual)):.2f} years, calibration slope {slope:.3f}")
course.show_table(pd.DataFrame({"definition": list(acceleration),
                                "correlation with age": [np.corrcoef(v, actual)[0, 1] for v in acceleration.values()]}), digits=3)

fig, axes = plt.subplots(1, 3, figsize=(12, 3.4))
for ax, (name, values) in zip(axes, acceleration.items()):
    ax.scatter(actual, values, s=6, color=plots.PALETTE["blue"], alpha=0.6)
    ax.set_xlabel("chronological age")
    ax.set_title(f"{name}: r with age = {np.corrcoef(values, actual)[0, 1]:.2f}")
axes[0].set_ylabel("age acceleration")
course.show(fig, "acceleration")

# %% [markdown]
# **What you see.** The clock is accurate (high $r$, an error of a few
# years) but its calibration slope is below 1. As a result the
# difference drifts down with age: young people look "accelerated" and old
# people "decelerated", for no biological reason. The ratio drifts as well.
# The residual has no trend with age, so a study that relates acceleration
# to disease will not just be rediscovering age.

# %% [markdown]
# ## 3. Accuracy depends on the age range
#
# A clock's correlation with age looks better in a cohort aged 20 to 90 than
# in one aged 60 to 70, even with the same error per person. Restricting the
# range of $x$ shrinks the correlation (eq. (54.4)):
#
# $$r_{\text{restricted}} = \frac{r\,u}{\sqrt{1 - r^2 + r^2 u^2}}, \qquad u = \frac{\text{SD}_{\text{restricted}}(\text{age})}{\text{SD}_{\text{full}}(\text{age})}$$
#
# where $r$ is the correlation in the full range. Horvath (2013) saw this in
# real data: across his data sets, those with a wider spread of ages had a
# higher $r$. Compare clocks by their error in years, not by $r$ from cohorts
# of different spread.

# %%
narrow = (actual >= 60) & (actual <= 70)
r_full = np.corrcoef(predicted, actual)[0, 1]
u = actual[narrow].std() / actual.std()
print(f"r in ages 20-90: {r_full:.3f};  in ages 60-70: {np.corrcoef(predicted[narrow], actual[narrow])[0, 1]:.3f} "
      f"(formula: {r_full * u / np.sqrt(1 - r_full ** 2 + r_full ** 2 * u ** 2):.3f});  "
      f"median absolute error in 60-70: {np.median(np.abs(predicted - actual)[narrow]):.2f} years")

# %% [markdown]
# **What you see.** The same clock has a much lower $r$ in the narrow age
# band, of the size the formula predicts (the band holds only about 40
# people, so its $r$ is itself noisy), while its error in years barely
# changes.

# %% [markdown]
# ## 4. A mortality clock: Gompertz hazards and "phenotypic age"
#
# Over much of adult life, death rates rise exponentially with age; at very
# old ages other patterns appear (Kirkwood 2015). The **Gompertz** model with
# [covariates](../../../docs/terms/covariate.md) says (eq. (54.5)):
#
# $$h(t \mid \mathbf x) = \exp(\mathbf x^\top\boldsymbol\beta)\,\exp(\gamma t), \qquad P(\text{death within } t \text{ years}) = 1 - \exp\!\Big[-e^{\mathbf x^\top\boldsymbol\beta}\,\frac{e^{\gamma t} - 1}{\gamma}\Big]$$
#
# where $h$ is the hazard $t$ years after baseline, $\mathbf x$ includes an
# intercept, age at baseline and the biomarkers, and $\gamma$ is how fast the
# hazard grows during follow-up. It is a proportional-hazards model like Cox
# (Module 28a) but with the baseline hazard written out, which is what lets us
# compute a risk for any person. (The other common parametric choice is the
# **Weibull** model,
# $h(t \mid \mathbf x) = e^{\mathbf x^\top\boldsymbol\beta}\,k\,t^{k-1}$,
# whose hazard grows as a [power](../../../docs/terms/power.md) of time rather than exponentially.) PhenoAge
# then asks: at what age would an average person have this risk? With
# $\eta = \mathbf x^\top\hat{\boldsymbol\beta}$ and $\hat\beta_{\text{age}}$
# the age coefficient, the **phenotypic age** is (eq. (54.6)):
#
# $$\text{PhenoAge} = \text{age} + \frac{\eta - \bar\eta(\text{age})}{\hat\beta_{\text{age}}}$$
#
# where $\bar\eta(\text{age})$ is the linear predictor of a person of that age
# with average biomarkers. A person whose biomarkers add risk equal to 5
# years of age has a PhenoAge 5 years above their age.
#
# We simulate 5,000 adults followed for up to 10 years with a Gompertz
# hazard that depends on age, CRP (an inflammation marker) and albumin, fit
# the model by maximum likelihood (Module 04), and compute phenotypic ages.

# %%
# Saved in the course library as biostat/clocks.py
from scipy import optimize


def gompertz_negative_loglik(parameters, X, time, event):
    """Negative log-likelihood of a Gompertz proportional-hazards model (eq. (54.5)).
    parameters = (beta..., log gamma); log h = X beta + gamma t."""
    beta, gamma = parameters[:-1], np.exp(parameters[-1])
    eta = X @ beta
    cumulative = np.exp(eta) * (np.exp(gamma * time) - 1) / gamma
    return -np.sum(event * (eta + gamma * time) - cumulative)


def fit_gompertz(X, time, event):
    """Maximum-likelihood Gompertz fit; returns beta, gamma and their SEs (from the inverse Hessian)."""
    start = np.zeros(X.shape[1] + 1)
    start[0] = np.log(event.sum() / time.sum())
    result = optimize.minimize(gompertz_negative_loglik, start, args=(X, time, event), method="BFGS",
                               options={"gtol": 1e-8})
    hessian = models.numerical_hessian(lambda v: gompertz_negative_loglik(v, X, time, event), result.x)
    se = np.sqrt(np.diag(np.linalg.inv(hessian)))
    return {"beta": result.x[:-1], "gamma": np.exp(result.x[-1]), "se": se[:-1]}


def gompertz_risk(eta, gamma, years):
    """Probability of death within `years` (eq. (54.5))."""
    return 1 - np.exp(-np.exp(eta) * (np.exp(gamma * years) - 1) / gamma)

# %% [markdown]
# The standard errors come from the inverse of the numerical Hessian of
# Module 48 (the curvature of the log-likelihood). We work with
# $\log\gamma$ inside the optimiser so that $\gamma$ stays positive.

# %%
n = 5000
baseline_age = rng.uniform(40, 80, n)
crp = rng.lognormal(0.5, 0.8, n)
albumin = rng.normal(4.3, 0.35, n)
X_mort = np.column_stack([np.ones(n), baseline_age - 60, np.log(crp), albumin - 4.3])
true_beta = np.array([-5.0, 0.09, 0.25, -0.6])
true_gamma = 0.05
# Draw times by inverting the Gompertz survival function at a uniform random number.
u_draw = rng.random(n)
death_time = np.log(1 - true_gamma * np.log(u_draw) / np.exp(X_mort @ true_beta)) / true_gamma
time = np.minimum(death_time, 10.0)
event = (death_time <= 10.0).astype(float)
gompertz = fit_gompertz(X_mort, time, event)
course.show_table(pd.DataFrame({"estimate": gompertz["beta"], "SE": gompertz["se"], "truth": true_beta},
                               index=["intercept", "age - 60", "log CRP", "albumin - 4.3"]), digits=3)
print(f"gamma = {gompertz['gamma']:.4f} (truth {true_gamma});  deaths within 10 years: {event.mean():.1%}")

eta = X_mort @ gompertz["beta"]
average_eta = gompertz["beta"][0] + gompertz["beta"][1] * (baseline_age - 60) + \
    gompertz["beta"][2] * np.mean(np.log(crp)) + gompertz["beta"][3] * np.mean(albumin - 4.3)
pheno_age = baseline_age + (eta - average_eta) / gompertz["beta"][1]
risk = gompertz_risk(eta, gompertz["gamma"], 10)

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
left.scatter(baseline_age, pheno_age, s=3, c=np.log(crp), cmap="coolwarm", alpha=0.6)
left.plot([40, 80], [40, 80], color="black", linestyle="--")
left.set_xlabel("chronological age")
left.set_ylabel("phenotypic age")
left.set_title("Phenotypic age: colour = log CRP (red is high)")
right.scatter(pheno_age, risk, s=3, color=plots.PALETTE["blue"], alpha=0.5)
right.set_xlabel("phenotypic age")
right.set_ylabel("10-year risk of death")
right.set_title("One phenotypic age, one risk")
course.show(fig, "phenotypic_age")

# %% [markdown]
# **What you see.** The Gompertz estimates are close to the true values,
# within about two standard errors (with 60,000 people they match to two
# decimals; here sampling noise remains). People
# with high CRP sit above the diagonal: their biomarkers carry the risk of
# someone several years older. Everyone with the same phenotypic age has
# the same 10-year risk, which is what makes the "years" scale meaningful.
#
# **Turning a score into years.** GrimAge works differently (Lu et al. 2019):
# it builds a mortality score $s$ and then rescales it to have the mean and SD
# of age in the training data (eq. (54.7)):
#
# $$\text{score in years} = \bar a + \frac{s_a}{s_s}\,(s - \bar s)$$
#
# where $\bar a$ and $s_a$ are the mean and SD of age and $\bar s$, $s_s$
# those of the score. It is a change of units only; it adds no information,
# and an acceleration should again be taken as the residual on age.

# %% [markdown]
# ## 5. Penalised Cox, time-dependent AUC, and related people
#
# The first step of PhenoAge selected nine of 42 blood markers, plus age, with
# a **penalised Cox model**: the Cox partial log-likelihood minus a lasso
# penalty $\lambda\sum|\beta_k|$. We do the same with 20 candidate markers, of
# which only CRP and albumin matter.
#
# A survival model's accuracy at a fixed horizon $t$ is measured by the
# **time-dependent AUC** (cumulative cases, dynamic controls; Heagerty et al.
# 2000) (eq. (54.8)):
#
# $$\text{AUC}(t) = P\big(\eta_i > \eta_j \mid T_i \le t,\ T_j > t\big)$$
#
# where $\eta$ is the risk score, $i$ a person who died by time $t$ and $j$
# one still alive at $t$. It is the AUC of Module 31 for the outcome "died
# by $t$". (With [censoring](../../../docs/terms/censoring.md) before $t$, weights for the chance of being
# censored are needed; here everyone is followed to 10 years.) Harrell's
# C-index (Module 28b) averages a similar comparison over all times.
#
# Finally, GrimAge's cohort contained families. Relatives share genes and
# homes, so their outcomes are correlated, and the ordinary Cox standard
# errors are too small. **Cluster-robust** (sandwich) standard errors (Module
# 05; Lin 1994 for the Cox model) treat each family as the unit. They matter
# most for a predictor that is shared within families, as CRP partly is here.

# %%
candidates = pd.DataFrame(rng.normal(0, 1, (n, 18)), columns=[f"marker_{k}" for k in range(1, 19)])
candidates.insert(0, "log_crp", np.log(crp))
candidates.insert(1, "albumin", albumin - 4.3)
data = candidates.assign(age=baseline_age - 60, time=time, event=event)
penalised = CoxPHFitter(penalizer=0.01, l1_ratio=1.0).fit(data, "time", "event")
kept = penalised.params_[np.abs(penalised.params_) > 0.02].index.tolist()
print("markers kept by the lasso Cox model (|coefficient| > 0.02):", kept)


def time_dependent_auc(score, time, event, horizon):
    """AUC(t) with cumulative cases and dynamic controls (eq. (54.8)), no censoring weights."""
    cases = score[(time <= horizon) & (event == 1)]
    controls = score[time > horizon]
    return np.mean(cases[:, None] > controls[None, :]) + 0.5 * np.mean(cases[:, None] == controls[None, :])


for label, score in [("age alone", baseline_age), ("Gompertz linear predictor", eta)]:
    print(f"time-dependent AUC at 5 and 9 years, {label}: "
          f"{time_dependent_auc(score, time, event, 5):.3f}, {time_dependent_auc(score, time, event, 9):.3f}")

# Families of 4: CRP partly shared within a family, plus a hidden family-level risk.
family = np.repeat(np.arange(n // 4), 4)
family_crp = rng.normal(0.5, 0.7, n // 4)[family] + rng.normal(0, 0.4, n)
frailty = rng.normal(0, 0.8, n // 4)[family]
X_family = np.column_stack([np.ones(n), baseline_age - 60, family_crp, albumin - 4.3])
family_death = np.log(1 - true_gamma * np.log(rng.random(n)) / np.exp(X_family @ true_beta + frailty)) / true_gamma
family_data = pd.DataFrame({"log_crp": family_crp, "age": baseline_age - 60, "family": family,
                            "time": np.minimum(family_death, 10.0), "event": (family_death <= 10.0).astype(float)})
naive = CoxPHFitter().fit(family_data.drop(columns="family"), "time", "event")
robust = CoxPHFitter().fit(family_data, "time", "event", cluster_col="family")
print(f"log CRP: hazard ratio {np.exp(naive.params_['log_crp']):.2f};  naive SE {naive.standard_errors_['log_crp']:.4f}, "
      f"cluster-robust SE {robust.standard_errors_['log_crp']:.4f}")

# %% [markdown]
# `CoxPHFitter(penalizer=..., l1_ratio=1.0)` adds a lasso penalty;
# `cluster_col="family"` asks for standard errors that treat each family as
# one unit. **What you see.** The lasso keeps age, CRP and albumin and
# shrinks most noise markers to near zero (a lasso tuned for prediction can
# let a few small noise effects through; Module 31's [bootstrap](../../../docs/terms/bootstrap.md) selection
# frequencies show which choices are stable). The score with the biomarkers
# has a slightly higher time-dependent AUC than age alone: age carries most
# of the risk, which is typical, so report how much a marker adds over age,
# not its AUC alone. In families, the cluster-robust
# SE is larger than the naive one: the naive model counted correlated
# relatives as independent evidence.

# %% [markdown]
# ## What to take away
#
# 1. Build a clock on a training set only (split by family when there are
#    relatives); choose the penalty by cross-validation. The one-SE rule gives
#    a shorter list of CpGs, but can make calibration worse.
# 2. Clock predictions shrink toward the mean (calibration slope below 1);
#    define age acceleration as the residual on age, not the difference or
#    the ratio.
# 3. Report errors in years; $r$ depends on the age range of the cohort.
# 4. Mortality clocks use a [Gompertz model](../../../docs/terms/gompertz-model.md) to turn risk into years of
#    "phenotypic age"; rescaling a score to years changes only its units.
# 5. Use penalised Cox for selection, time-dependent AUC for accuracy at a
#    horizon, and cluster-robust SEs for related people.
#
# ## Sources
#
# - Bell CG, et al. (2019). DNA methylation aging clocks: challenges and recommendations. *Genome Biology* 20:249. [doi](https://doi.org/10.1186/s13059-019-1824-y)
# - Dunias ZS, et al. (2024). A comparison of hyperparameter tuning procedures for clinical prediction models: a simulation study. *Statistics in Medicine* 43(6):1119-1134. [doi](https://doi.org/10.1002/sim.9932)
# - Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software* 33(1):1-22. [doi](https://doi.org/10.18637/jss.v033.i01)
# - Hannum G, et al. (2013). Genome-wide methylation profiles reveal quantitative views of human aging rates. *Molecular Cell* 49(2):359-367. [doi](https://doi.org/10.1016/j.molcel.2012.10.016)
# - Heagerty PJ, Lumley T, Pepe MS (2000). Time-dependent ROC curves for censored survival data and a diagnostic marker. *Biometrics* 56(2):337-344. [doi](https://doi.org/10.1111/j.0006-341X.2000.00337.x)
# - Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)
# - Kirkwood TBL (2015). Deciphering death: a commentary on Gompertz (1825). *Philosophical Transactions of the Royal Society B* 370(1666):20140379. [doi](https://doi.org/10.1098/rstb.2014.0379)
# - Levine ME, et al. (2018). An epigenetic biomarker of aging for lifespan and healthspan. *Aging* 10(4):573-591. [doi](https://doi.org/10.18632/aging.101414)
# - Lin DY (1994). Cox regression analysis of multivariate failure time data: the marginal approach. *Statistics in Medicine* 13(21):2233-2247. [doi](https://doi.org/10.1002/sim.4780132105)
# - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
#
# **Next:** [Module 59 Where clock signal comes from](59_clock_signal_and_change.ipynb).
