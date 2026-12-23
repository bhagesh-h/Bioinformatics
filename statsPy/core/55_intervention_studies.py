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
# # Module 55: Statistics for intervention studies
#
# **Curriculum link:** Topic 55, equations (55.1)-(55.5)
# ([Topic 55](../../../docs/topics/topic-55-statistics-for-intervention-studies.md))
# **Assumes:** `07`, `08`, `11`, `37`, `38`.
# **Reading order:** step 45 of 74, about 60 minutes.
#
# **Next:** [Module 39 Conformal prediction and distribution-free uncertainty](39_conformal_prediction.ipynb).

# %% [markdown]
# ## Where we are
#
# "Does this diet, drug or exercise programme slow biological aging?" Many
# recent studies measure a biomarker (often an aging clock) before and after
# an intervention. A large review of 51 such studies with 16 clocks and 94
# other methylation biomarkers (Sehgal et al. 2026) shows the statistical
# choices that decide whether a reported effect means anything. Module 37
# showed [regression to the mean](../../../docs/terms/regression-to-the-mean.md); this module puts it to work with the other
# choices:
#
# - with no control group, a fall after treatment may be no effect at all;
# - with a control group, analyse the follow-up adjusted for baseline;
# - put many biomarkers on one scale before comparing them;
# - with many correlated biomarkers, count how many independent tests you
#   really ran;
# - combine studies with weights, not as equal votes;
# - a statistically clear change is not necessarily a meaningful one.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | why single-arm pre/post designs mislead | |
# | change score versus ANCOVA, eq. (55.1) | Module 11's `LinearModel` |
# | standardising by an external reference SD, eq. (55.2) | |
# | the [effective number of tests](../../../docs/terms/effective-number-of-tests.md) for correlated outcomes, eq. (55.3) | [eigenvalues](../../../docs/terms/eigenvalue-and-singular-value.md) of a [correlation](../../../docs/terms/correlation.md) matrix |
# | equal-weight [t-test](../../../docs/terms/t-test.md) of study effects versus random-effects [meta-analysis](../../../docs/terms/meta-analysis.md), eq. (55.4) | |
# | the [minimal clinically important difference](../../../docs/terms/minimal-clinically-important-difference.md), eq. (55.5) | |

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
from scipy import stats                  # scipy.stats: distributions and t-tests
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots        # course library

course.setup("55_intervention_studies")
rng = np.random.default_rng(55)

# %% [markdown]
# ## 1. No control group: a fall that is not an effect
#
# A clinic enrols people whose "[age acceleration](../../../docs/terms/age-acceleration.md)" (in years) is high at a
# screening visit, gives them a supplement that does **nothing**, and
# measures them again. Each person has a stable true value plus visit-to-visit
# noise (the reliability of Module 37). People selected for a high reading
# were, on average, on a lucky-high day; their next reading falls back toward
# their true value.

# %%
n_screened = 2000
true_level = rng.normal(0, 3, n_screened)
screening = true_level + rng.normal(0, 2, n_screened)
follow_up = true_level + rng.normal(0, 2, n_screened)           # no treatment effect at all
enrolled = screening > 3
change = follow_up[enrolled] - screening[enrolled]
test = stats.ttest_1samp(change, 0)
print(f"{enrolled.sum()} enrolled; mean change {change.mean():.2f} years, paired t-test p = {test.pvalue:.2g}")

fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.scatter(screening, follow_up, s=4, color=plots.PALETTE["light"], label="everyone screened")
ax.scatter(screening[enrolled], follow_up[enrolled], s=6, color=plots.PALETTE["red"], label="enrolled (screening > 3)")
ax.plot([-10, 12], [-10, 12], color="black", linestyle="--", label="no change")
ax.set_xlabel("screening value (years of acceleration)")
ax.set_ylabel("follow-up value")
ax.set_title("Selected for high values, they fall back with no treatment")
ax.legend(fontsize=8)
course.show(fig, "regression_to_mean")

# %% [markdown]
# **What you see.** The enrolled group "improves" by about 1.4 years, with a
# tiny [p-value](../../../docs/terms/p-value.md), after an inert supplement. This is regression to the mean,
# plus any trend over time, and a single-arm study cannot separate it from a
# real effect (Barnett et al. 2005). A [randomised](../../../docs/terms/randomisation.md) control group, enrolled the
# same way, would show the same fall.

# %% [markdown]
# ## 2. With a control group: change score or ANCOVA?
#
# Now 100 enrolled people are randomised, half to treatment, which lowers
# the follow-up value by 1 year. Two analyses are common. The **change
# score** analysis compares (follow-up minus baseline) between arms with a
# t-test. **ANCOVA** regresses the follow-up value on baseline and arm
# (eq. (55.1)):
#
# $$y_{\text{post}} = \alpha + \beta\, y_{\text{pre}} + \tau\, \text{treated} + \varepsilon$$
#
# where $\tau$ is the treatment effect and $\beta$ is estimated from the data.
# The change score is the special case $\beta = 1$. When baseline and
# follow-up are not perfectly correlated, $\hat\beta < 1$ fits better, so
# ANCOVA has a smaller [standard error](../../../docs/terms/standard-error.md) and more [power](../../../docs/terms/power.md), and it remains unbiased
# under randomisation (Van Breukelen 2006). We compare the two over 2,000
# simulated trials.

# %%
def one_trial(n, effect, rng):
    """One randomised pre/post trial; returns the change-score and ANCOVA estimates and SEs."""
    level = rng.normal(0, 3, n)
    pre = level + rng.normal(0, 2, n)
    treated = (np.arange(n) % 2).astype(float)
    post = level + rng.normal(0, 2, n) - effect * treated
    change = post - pre
    change_se = np.sqrt(change[treated == 1].var(ddof=1) / (n / 2) + change[treated == 0].var(ddof=1) / (n / 2))
    change_estimate = change[treated == 1].mean() - change[treated == 0].mean()
    ancova = models.LinearModel(np.column_stack([np.ones(n), pre, treated]), post, ["intercept", "pre", "treated"])
    return change_estimate, change_se, ancova.coef[2], ancova.se[2]


results = np.array([one_trial(100, 1.0, rng) for _ in range(2000)])
summary = pd.DataFrame({
    "analysis": ["change score", "ANCOVA"],
    "mean estimate": [results[:, 0].mean(), results[:, 2].mean()],
    "SD of estimates": [results[:, 0].std(), results[:, 2].std()],
    "power (p < 0.05)": [np.mean(np.abs(results[:, 0] / results[:, 1]) > 1.98),
                         np.mean(np.abs(results[:, 2] / results[:, 3]) > 1.98)]})
course.show_table(summary, digits=3)

# %% [markdown]
# **What you see.** Both analyses are unbiased (mean estimate near -1).
# ANCOVA's estimates vary less, so it detects the effect more often with the
# same patients. Use ANCOVA for randomised pre/post trials; never compare
# "significant change in the treated arm" with "no significant change in the
# control arm" (Module 12: the difference must be tested directly; Bland and
# Altman 2015).

# %% [markdown]
# ## 3. One scale for many biomarkers
#
# Clocks are measured in different units (years, rates, [z-scores](../../../docs/terms/standard-normal-and-z-score.md)). To compare
# effects across clocks, divide each change by that clock's SD in a large
# **reference** cohort, after removing its dependence on age
# (eq. (55.2)):
#
# $$d_k = \frac{\Delta_k}{\text{SD}_{\text{ref}}(\text{residual}_k)}$$
#
# where $\Delta_k$ is the estimated effect on clock $k$ and the denominator
# the SD of that clock's age-residual in the reference cohort (Sehgal et al.
# used the Health and Retirement Study). An effect of $d = 0.2$ then means
# 0.2 reference SDs for every clock. Using each study's own SD instead would
# make the scale depend on how varied that study's sample was.

# %%
effects = pd.DataFrame({"clock": ["clock A (years)", "clock B (rate)", "clock C (z-score)"],
                        "effect": [-1.2, -0.015, -0.30], "reference SD": [4.8, 0.06, 1.0]})
effects["standardised effect d"] = effects["effect"] / effects["reference SD"]
course.show_table(effects, digits=3)

# %% [markdown]
# **What you see.** Raw effects of -1.2, -0.015 and -0.30 look unrelated;
# on the reference scale they are similar, about a quarter of an SD.

# %% [markdown]
# ## 4. Many correlated outcomes: the effective number of tests
#
# A study that tests 20 clocks makes 20 tests, but the clocks are correlated:
# they share much of their signal. [Bonferroni](../../../docs/terms/bonferroni-correction.md) at $\alpha/20$ is then too
# strict, and nominal $\alpha$ is too lenient. The **effective number of
# tests** $M_e$ counts how many independent tests the 20 are worth, from the
# eigenvalues $\lambda_k$ of their correlation matrix (Li and Ji 2005)
# (eq. (55.3)):
#
# $$M_e = \sum_{k=1}^{M} \Big[\mathbb 1(\lambda_k \ge 1) + \big(\lambda_k - \lfloor\lambda_k\rfloor\big)\Big]$$
#
# where $M$ is the number of tests and $\lfloor\cdot\rfloor$ rounds down. An
# eigenvalue of 3.4 counts as 1.4 tests; one of 0.3 as 0.3. A simpler rule
# counts the principal components needed to explain 90% of the [variance](../../../docs/terms/variance.md).
# Then test each clock at $\alpha / M_e$.

# %%
def effective_number_of_tests(correlation):
    """Li and Ji's effective number of tests (eq. (55.3)) and the number of PCs for 90% variance."""
    eigenvalues = np.clip(np.linalg.eigvalsh(correlation), 0, None)
    li_ji = np.sum((eigenvalues >= 1) + (eigenvalues - np.floor(eigenvalues)))
    explained = np.cumsum(np.sort(eigenvalues)[::-1]) / eigenvalues.sum()
    return li_ji, int(np.searchsorted(explained, 0.9) + 1)


# 20 clocks built from 4 underlying aging processes plus clock-specific noise.
loadings = np.zeros((20, 4))
for k in range(20):
    loadings[k, k % 4] = 0.85
    loadings[k, (k + 1) % 4] = 0.3
noise_sd = np.sqrt(1 - np.sum(loadings ** 2, axis=1))
clock_correlation = loadings @ loadings.T + np.diag(noise_sd ** 2)
m_e, pcs_90 = effective_number_of_tests(clock_correlation)
print(f"20 clocks: effective number of tests (Li-Ji) = {m_e:.1f};  PCs for 90% of variance = {pcs_90}")
print(f"per-clock threshold: Bonferroni 0.05/20 = {0.05 / 20:.4f};  0.05/M_e = {0.05 / m_e:.4f};  nominal 0.05")

# %% [markdown]
# `np.linalg.eigvalsh` gives the eigenvalues of a symmetric matrix (Topic
# 16); `np.searchsorted` finds how many components reach 90%. **What you
# see.** The 20 clocks behave like about 9 independent tests, so the right
# threshold is far below 0.05 but about twice Bonferroni's 0.0025.
# Calling nominal $p < 0.05$ "effectively similar" to this correction is
# true only when $M_e$ is close to 1; with $M_e = 5$ the threshold is 0.01.

# %% [markdown]
# ## 5. Combining studies: weights, not votes
#
# The review asked whether interventions, across 51 studies, lowered clocks on
# average. One quick answer is a one-sample t-test of the study effects
# against 0, treating every study as one equal observation. That ignores that
# a study of 400 people is far more precise than one of 12. The
# **random-effects meta-analysis** of Module 38 weights each study by its
# precision, allowing for real differences between studies (DerSimonian and
# Laird 1986) (eq. (55.4)):
#
# $$\hat\mu = \frac{\sum_s w_s \hat\theta_s}{\sum_s w_s}, \qquad w_s = \frac{1}{\text{SE}_s^2 + \hat\tau^2}, \qquad \hat\tau^2 = \max\!\Big(0, \frac{Q - (S - 1)}{\sum_s v_s^{-1} - \sum_s v_s^{-2} / \sum_s v_s^{-1}}\Big)$$
#
# where $\hat\theta_s$ is study $s$'s effect, $v_s = \text{SE}_s^2$, $S$ the
# number of studies, $Q$ Cochran's statistic and $\hat\tau^2$ the
# between-study variance (DerSimonian-Laird). Small studies with extreme
# results then count for less.

# %%
def random_effects(estimates, ses):
    """DerSimonian-Laird random-effects meta-analysis (eq. (55.4))."""
    v = np.asarray(ses) ** 2
    w = 1 / v
    fixed = np.sum(w * estimates) / np.sum(w)
    q = np.sum(w * (estimates - fixed) ** 2)
    tau2 = max(0.0, (q - (len(estimates) - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))
    w_star = 1 / (v + tau2)
    mu = np.sum(w_star * estimates) / np.sum(w_star)
    return mu, 1 / np.sqrt(np.sum(w_star)), tau2


# 30 studies; many small ones with noisy, sometimes large effects, and a few large precise ones.
sizes = np.concatenate([rng.integers(10, 30, 24), rng.integers(200, 500, 6)])
study_se = 1.0 / np.sqrt(sizes / 4)
true_study = rng.normal(-0.05, 0.05, 30)
small = sizes < 50
estimates = true_study + rng.normal(0, study_se) - 0.25 * small      # small studies also report larger falls
equal_weight = stats.ttest_1samp(estimates, 0)
mu, mu_se, tau2 = random_effects(estimates, study_se)
print(f"equal-weight t-test: mean effect {estimates.mean():.3f}, p = {equal_weight.pvalue:.3f}")
print(f"random effects: {mu:.3f} (95% CI {mu - 1.96 * mu_se:.3f} to {mu + 1.96 * mu_se:.3f}), tau^2 = {tau2:.3f}")

fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.scatter(estimates, 1 / study_se, s=20, c=np.where(small, plots.PALETTE["orange"], plots.PALETTE["blue"]))
ax.axvline(0, color="black", linewidth=0.8)
ax.axvline(mu, color=plots.PALETTE["blue"], linestyle="--", label="random-effects mean")
ax.axvline(estimates.mean(), color=plots.PALETTE["orange"], linestyle=":", label="equal-weight mean")
ax.set_xlabel("study effect (reference SDs)")
ax.set_ylabel("precision (1 / SE)")
ax.set_title("Funnel plot: small studies (orange) scatter and lean left")
ax.legend(fontsize=8)
course.show(fig, "funnel")

# %% [markdown]
# **What you see.** The small studies scatter widely and lean toward
# benefit (as small studies often do when only striking results get
# published). The equal-weight mean follows them. The random-effects
# estimate is pulled toward the large, precise studies and is closer to
# zero. The funnel plot (Module 38) makes the asymmetry visible.

# %% [markdown]
# ## 6. Clear is not the same as meaningful
#
# A large trial can find a change of 0.1 years in a clock with a tiny p-value.
# Whether that matters needs a **minimal clinically important difference**
# (MCID): the smallest change that would matter to a patient or predict a real
# outcome (Jaeschke et al. 1989). With an MCID, read the [confidence interval](../../../docs/terms/confidence-interval.md)
# against it (eq. (55.5)):
#
# $$\text{meaningful benefit shown if } \text{upper limit of the CI} < -\text{MCID}; \qquad \text{no meaningful effect shown if the CI lies inside } (-\text{MCID}, \text{MCID})$$
#
# where the CI is for the treatment effect (negative is benefit). The second
# case is the equivalence test of Module 06. No accepted MCID exists yet for
# aging clocks (Sehgal et al. 2026 name this as a key barrier), so
# "significant" clock changes cannot yet be read as health benefit.

# %%
mcid = 1.0
for label, estimate, se in [("large trial, tiny effect", -0.10, 0.03), ("small trial, large effect", -1.5, 0.9),
                            ("medium trial, clear benefit", -1.8, 0.35)]:
    low, high = estimate - 1.96 * se, estimate + 1.96 * se
    verdict = ("meaningful benefit" if high < -mcid else "no meaningful effect" if (low > -mcid and high < mcid)
               else "unclear")
    print(f"{label:>28}: effect {estimate:+.2f} (95% CI {low:+.2f} to {high:+.2f}), p = {2 * stats.norm.sf(abs(estimate / se)):.2g}: {verdict}")

# %% [markdown]
# **What you see.** The large trial is "significant" but its whole interval
# sits inside $\pm 1$ year: the effect is real and too small to matter. The
# small trial's estimate is large but its interval is too wide to say
# anything. Only the third shows a benefit beyond the MCID.

# %% [markdown]
# ## What to take away
#
# 1. A single-arm pre/post fall can be pure regression to the mean; use a
#    randomised control.
# 2. In randomised pre/post trials, prefer ANCOVA (follow-up adjusted for
#    baseline) to the change score.
# 3. Standardise effects by a reference cohort's SD to compare biomarkers.
# 4. For many correlated outcomes, test at $\alpha / M_e$; nominal 0.05 is
#    too lenient unless $M_e \approx 1$.
# 5. Combine studies with a random-effects meta-analysis, not an equal-weight
#    t-test; look at the funnel plot.
# 6. Judge effects against a minimal clinically important difference, not
#    only against zero.
#
# ## Sources
#
# - Barnett AG, van der Pols JC, Dobson AJ (2005). Regression to the mean: what it is and how to deal with it. *International Journal of Epidemiology* 34(1):215-220. [doi](https://doi.org/10.1093/ije/dyh299)
# - Bland JM, Altman DG (2015). Best (but oft forgotten) practices: testing for treatment effects in randomized trials by separate analyses of changes from baseline in each group is a misleading approach. *American Journal of Clinical Nutrition* 102(5):991-994. [doi](https://doi.org/10.3945/ajcn.115.119768)
# - DerSimonian R, Laird N (1986). Meta-analysis in clinical trials. *Controlled Clinical Trials* 7(3):177-188. [doi](https://doi.org/10.1016/0197-2456%2886%2990046-2)
# - Jaeschke R, Singer J, Guyatt GH (1989). Measurement of health status. Ascertaining the minimal clinically important difference. *Controlled Clinical Trials* 10(4):407-415. [doi](https://doi.org/10.1016/0197-2456%2889%2990005-6)
# - Li J, Ji L (2005). Adjusting multiple testing in multilocus analyses using the eigenvalues of a correlation matrix. *Heredity* 95(3):221-227. [doi](https://doi.org/10.1038/sj.hdy.6800717)
# - Sehgal R, et al. (2026). Responsiveness of epigenetic aging biomarkers to longevity interventions in humans. *Nature Medicine* 32(9):3477-3490. [doi](https://doi.org/10.1038/s41591-026-04562-9)
# - Van Breukelen GJP (2006). ANCOVA versus change from baseline had more power in randomized studies and more bias in nonrandomized studies. *Journal of Clinical Epidemiology* 59(9):920-925. [doi](https://doi.org/10.1016/j.jclinepi.2006.02.007)
#
# **Next:** [Module 39 Conformal prediction and distribution-free uncertainty](39_conformal_prediction.ipynb).
