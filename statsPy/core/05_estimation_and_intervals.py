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
# # Module 05: Estimation, effect sizes, and confidence intervals
#
# **Curriculum link:** `stats.md` -> Topic 5, equations (5.1)-(5.15)
# ([Topic 5](../../../stats.md#topic-5-estimation-effect-sizes-and-confidence-intervals))
# **Assumes:** `04`, `F4`, `F5`.
#
# **Next:** [Module 06 Hypothesis tests and p-values](06_hypothesis_tests_and_pvalues.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | bias-variance trade-off and [MSE](../../../glossary.md#mean-squared-error), eq. (5.1) | |
# | CI coverage and the CI/test duality, eqs. (5.3)-(5.4) | |
# | [effect sizes](../../../glossary.md#effect-size): Cohen's d, Hedges' g, eqs. (5.5)-(5.6) | `scipy.special.gamma` |
# | [odds ratios](../../../glossary.md#logistic-regression-and-odds-ratio), risk ratios and the delta method, eqs. (5.7)-(5.10) | 2x2 tables |
# | [bootstrap](../../../glossary.md#bootstrap) intervals; resample the unit, eqs. (5.12)-(5.13) | |
# | robust (sandwich) SEs, eq. (5.14); equivalence (TOST), eq. (5.15) | `fit(cov_type="HC3")` |
#
# **Where this fits.** Module 04 described how data are generated; here we go
# the other way, estimating unknown parameters from a sample, with standard
# errors, [confidence intervals](../../../glossary.md#confidence-interval) and the bootstrap. Module 06 adds hypothesis
# tests.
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
import statsmodels.formula.api as smf
from scipy.special import gamma as gamma_fn

OUT = setup("05_estimation_and_intervals")
rng = np.random.default_rng(5)

# %% [markdown]
# ## 1. Bias, variance and mean squared error
#
# (eq. (5.1)):
#
# $$\mathrm{MSE}(\hat\theta) = \mathbb{E}\big[(\hat\theta - \theta)^2\big] = \big(\mathbb{E}[\hat\theta] - \theta\big)^2 + \operatorname{Var}(\hat\theta)$$
#
# where $\hat\theta$ is an [estimator](../../../glossary.md#estimator) of $\theta$; the first term is the squared
# [bias](../../../glossary.md#bias), the second the [variance](../../../glossary.md#variance). A slightly biased
# estimator with much smaller variance can have a smaller MSE: this is what
# every [shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes) method
# does.
#
# **What this cell does.** Estimates a true mean of 1 from 5 values with SD 3,
# using the sample mean and "shrunk" versions $w \bar y$ for $w$ between 0 and 1.
# It plots bias$^2$, variance and MSE against $w$. **Output:** a figure.

# %%
theta, sd_, n = 1.0, 3.0, 5
ybars = rng.normal(theta, sd_, (50_000, n)).mean(axis=1)
ws = np.linspace(0, 1, 41)
bias2 = [(w * ybars.mean() - theta) ** 2 for w in ws]; var = [np.var(w * ybars) for w in ws]
fig, ax = plt.subplots()
ax.plot(ws, bias2, color=COLORS["orange"], label="bias^2"); ax.plot(ws, var, color=COLORS["blue"], label="variance")
ax.plot(ws, np.add(bias2, var), color=COLORS["red"], lw=2.5, label="MSE = bias^2 + variance")
best = ws[np.argmin(np.add(bias2, var))]
ax.axvline(best, color="black", ls=":"); ax.text(best + 0.02, max(var) * 0.8, f"best w = {best:.2f}")
ax.set_xlabel("shrinkage weight w (1 = plain sample mean)"); ax.set_ylabel("value"); ax.legend()
ax.set_title("Accepting a little bias can remove a lot of variance")
show(fig, "bias_variance")

# %% [markdown]
# **What you see.** The unbiased sample mean ($w = 1$) is not the best: shrinking
# toward 0 by about 40% gives a lower MSE here, because the data are so noisy.
# With more data the best $w$ moves toward 1.
#
# ## 2. The CI/test duality
#
# A confidence interval is the set of null values a test would not reject
# (eqs. (5.3)-(5.4)):
#
# $$\bar{Y} \pm t_{1-\alpha/2,\,n-1}\cdot \frac{s}{\sqrt{n}}, \qquad \mathrm{CI}_{1-\alpha} = \{\theta_0 : p(\theta_0) > \alpha\}$$
#
# where $p(\theta_0)$ is the [p-value](../../../glossary.md#p-value) of the test of $H_0: \theta = \theta_0$ and
# $\alpha$ the [significance level](../../../glossary.md#significance-level).
#
# **What this cell does.** For one sample of 12 it computes the one-sample
# [t-test](../../../glossary.md#t-test) p-value for every candidate $\theta_0$ on a grid, and marks where it
# crosses 0.05: those points are the 95% CI. **Output:** the CI both ways and a
# figure (the "p-value function").

# %%
y = rng.normal(10, 2, 12)
grid = np.linspace(7, 13, 400)
pvals = [st.ttest_1samp(y, t0).pvalue for t0 in grid]
se = y.std(ddof=1) / np.sqrt(12); c = st.t.ppf(0.975, 11)
inside = grid[np.array(pvals) > 0.05]
print(f"t-interval:              ({y.mean() - c * se:.3f}, {y.mean() + c * se:.3f})")
print(f"values with p > 0.05:    ({inside.min():.3f}, {inside.max():.3f})")
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.plot(grid, pvals, color=COLORS["blue"], lw=2)
ax.axhline(0.05, color=COLORS["red"], ls="--"); ax.axvspan(inside.min(), inside.max(), color=COLORS["red"], alpha=0.1)
ax.set_xlabel("null value theta_0"); ax.set_ylabel("p-value"); ax.set_title("The 95% CI is where p > 0.05")
show(fig, "p_value_function")

# %% [markdown]
# **What you see.** The two intervals agree (up to the grid). A CI carries
# strictly more information than one p-value: it is the p-value for every null
# at once.
#
# ## 3. Standardised effect sizes
#
# (eqs. (5.5)-(5.6)):
#
# $$d = \frac{\bar{y}_1 - \bar{y}_2}{s_p}, \quad s_p^2 = \frac{(n_1 - 1)s_1^2 + (n_2 - 1)s_2^2}{n_1 + n_2 - 2}, \qquad g = J(\nu)\,d, \quad J(\nu) = \frac{\Gamma(\nu/2)}{\sqrt{\nu/2}\;\Gamma\big((\nu-1)/2\big)}$$
#
# where $s_p$ is the pooled SD, $\nu = n_1 + n_2 - 2$, $\Gamma$ the gamma
# function and $g$ Hedges' bias-corrected effect size.
#
# **What this cell does.** Simulates 20,000 experiments with a true $d = 0.8$
# and $n = 4$ per group, and compares the average $d$ and $g$. **Output:** a
# table and [histograms](../../../glossary.md#histogram).

# %%
n1 = n2 = 4; nu = n1 + n2 - 2
J = gamma_fn(nu / 2) / (np.sqrt(nu / 2) * gamma_fn((nu - 1) / 2))
a = rng.normal(0.8, 1, (20_000, n1)); b = rng.normal(0, 1, (20_000, n2))
sp = np.sqrt(((n1 - 1) * a.var(1, ddof=1) + (n2 - 1) * b.var(1, ddof=1)) / nu)
d = (a.mean(1) - b.mean(1)) / sp
show_table(pd.DataFrame({"estimator": ["Cohen's d", "Hedges' g = J d"], "average over 20,000 experiments": [d.mean(), (J * d).mean()],
                         "truth": [0.8, 0.8]}))
print(f"J(6) = {J:.4f}")
fig, ax = plt.subplots()
ax.hist(np.clip(d, -3, 6), bins=80, color=COLORS["grey"], alpha=0.6, label="d")
ax.axvline(0.8, color="black", lw=2, label="truth 0.8"); ax.axvline(d.mean(), color=COLORS["red"], ls="--", label=f"mean d {d.mean():.2f}")
ax.axvline((J * d).mean(), color=COLORS["blue"], ls="--", label=f"mean g {(J * d).mean():.2f}")
ax.set_xlabel("estimated effect size (n = 4 per group)"); ax.legend()
ax.set_title("Small samples overstate d; Hedges' J corrects it")
show(fig, "hedges")

# %% [markdown]
# **What you see.** With 4 per group $d$ averages about 0.95, overstating the
# truth by about 15%; $g$ averages 0.8. Also note the enormous spread: with $n =
# 4$, any single $d$ is very uncertain. Always report the raw difference too.
#
# ## 4. Ratio measures and the delta method
#
# For a $2 \times 2$ table with cells $a, b$ (exposed with/without the event) and
# $c, d$ (unexposed with/without), eqs. (5.7) and (5.9):
#
# $$\widehat{\mathrm{OR}} = \frac{ad}{bc}, \quad \widehat{\operatorname{Var}}\big(\log \widehat{\mathrm{OR}}\big) = \frac{1}{a}+\frac{1}{b}+\frac{1}{c}+\frac{1}{d}; \qquad \operatorname{Var}\big(g(\hat\theta)\big) \approx \big[g'(\theta)\big]^2 \operatorname{Var}(\hat\theta)$$
#
# where OR is the odds ratio and the second formula is the **delta method**: the
# variance of a transformed estimate is the slope squared times the variance.
# Intervals are built on the log scale, then exponentiated.
#
# **What this cell does.** Simulates 20,000 studies (100 exposed with risk 0.3,
# 100 unexposed with risk 0.15), and compares the SD of $\log \widehat{\mathrm{OR}}$
# with the formula. **Output:** a table and a histogram on both scales.

# %%
ev1 = rng.binomial(100, 0.3, 20_000); ev0 = rng.binomial(100, 0.15, 20_000)
a_, b_, c_, d_ = ev1, 100 - ev1, ev0, 100 - ev0
logor = np.log((a_ * d_) / (b_ * c_))
formula = np.sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85)
show_table(pd.DataFrame({"quantity": ["true OR", "median estimated OR", "SD of log OR (simulated)", "delta-method SE"],
                         "value": [(0.3 / 0.7) / (0.15 / 0.85), np.median(np.exp(logor)), logor.std(), formula]}))
fig, ax = plt.subplots(1, 2, figsize=(11, 3.2))
ax[0].hist(np.exp(logor), bins=80, color=COLORS["purple"]); ax[0].set_title("OR: skewed"); ax[0].set_xlabel("estimated odds ratio")
ax[1].hist(logor, bins=80, color=COLORS["green"]); ax[1].set_title("log OR: symmetric, near normal"); ax[1].set_xlabel("log odds ratio")
show(fig, "odds_ratio")

# %% [markdown]
# **What you see.** The formula matches the simulation. The OR itself is [skewed](../../../glossary.md#skewness);
# its log is symmetric, which is why intervals are computed on the log scale.
#
# ## 5. Bootstrap intervals, and resampling the unit
#
# The percentile interval takes [quantiles](../../../glossary.md#quantile) of the bootstrap estimates
# $\hat\theta^*$; the basic interval reflects them around $\hat\theta$
# (eq. (5.12)):
#
# $$\big(\hat\theta^*_{(\alpha/2)},\ \hat\theta^*_{(1-\alpha/2)}\big) \ \text{(percentile)}, \qquad \big(2\hat\theta - \hat\theta^*_{(1-\alpha/2)},\ 2\hat\theta - \hat\theta^*_{(\alpha/2)}\big) \ \text{(basic)}$$
#
# where $\hat\theta^*_{(q)}$ is the $q$ quantile of the bootstrap estimates.
#
# **What this cell does.** Five donors with 100 cells each; it builds a 95%
# bootstrap CI for the overall mean by resampling cells and by resampling
# donors, repeats that for 300 datasets, and records how often each interval
# contains the true mean. **Output:** a table.

# %%
def boot_ci(values, B=500):
    m = np.array([rng.choice(values, len(values)).mean() for _ in range(B)])
    return np.percentile(m, [2.5, 97.5])
cover_cell = cover_donor = 0
for _ in range(300):
    cells = rng.normal(0, 1, 5)[:, None] + rng.normal(0, 1, (5, 100))
    lo, hi = boot_ci(cells.ravel()); cover_cell += lo <= 0 <= hi
    boots = [cells[rng.integers(0, 5, 5)].mean() for _ in range(500)]
    lo, hi = np.percentile(boots, [2.5, 97.5]); cover_donor += lo <= 0 <= hi
show_table(pd.DataFrame({"resample": ["cells", "donors"], "coverage of 95% CI": [cover_cell / 300, cover_donor / 300]}))

# %% [markdown]
# **What you see.** Resampling cells covers the truth in only about a quarter of
# datasets: the bootstrap reproduces [pseudoreplication](../../../glossary.md#pseudoreplication). Resampling donors comes
# much closer to 95% (with only 5 donors the percentile interval is still a bit
# narrow). Always resample the **[experimental unit](../../../glossary.md#unit-of-replication)**.
#
# %% [markdown]
# **What this cell does.** Draws the coverage of the two bootstrap intervals
# (resampling cells versus resampling donors) against the 95% target.
# **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(5.5, 3.2))
ax.bar(["resample cells", "resample donors"], [cover_cell / 300, cover_donor / 300], color=[COLORS["red"], COLORS["blue"]])
ax.axhline(0.95, ls="--", color="black"); ax.set_ylim(0, 1.05); ax.set_ylabel("coverage of the 95% interval")
ax.set_title("Resample the unit that was sampled")
show(fig, "boot_unit")

# %% [markdown]
# **What you see.** Resampling cells treats 500 correlated cells as
# independent and gives intervals that miss the truth most of the time;
# resampling the 5 donors gives much better coverage (with only 5 donors,
# still a little under 95%).
#
# ## 6. Robust (sandwich) standard errors
#
# If the noise variance differs across observations, the usual OLS SE is wrong.
# The sandwich estimator (eq. (5.14)) uses each observation's own squared
# [residual](../../../glossary.md#residual):
#
# $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = (\mathbf{X}^\top\mathbf{X})^{-1}\Big(\sum_i \hat e_i^2\, \mathbf{x}_i\mathbf{x}_i^\top\Big)(\mathbf{X}^\top\mathbf{X})^{-1}$$
#
# where $\mathbf X$ is the [design matrix](../../../glossary.md#design-matrix), $\mathbf x_i$ its row $i$ and $\hat e_i$
# the residual of observation $i$.
#
# **What this cell does.** 2,000 datasets where the noise SD grows with $x$;
# compares the coverage of 95% intervals for the slope using the usual SE and the
# sandwich SE. **Output:** a table.

# %%
cov_ols = cov_hc = 0
for _ in range(2000):
    x = rng.uniform(0, 3, 40); y = 1 + 0.5 * x + rng.normal(0, 0.2 + x ** 2, 40)
    dfh = pd.DataFrame({"x": x, "y": y})
    f1 = smf.ols("y ~ x", dfh).fit(); f2 = smf.ols("y ~ x", dfh).fit(cov_type="HC3")
    cov_ols += abs(f1.params["x"] - 0.5) < st.t.ppf(0.975, 38) * f1.bse["x"]
    cov_hc += abs(f2.params["x"] - 0.5) < 1.96 * f2.bse["x"]
show_table(pd.DataFrame({"SE": ["usual OLS", "sandwich (HC3)"], "coverage of 95% CI": [cov_ols / 2000, cov_hc / 2000]}))

# %% [markdown]
# **What you see.** The usual SE under-covers (the high-$x$ points are noisier
# and carry more [leverage](../../../glossary.md#leverage-and-cooks-distance)); the sandwich SE is close to 95%.
#
# %% [markdown]
# **What this cell does.** Simulates one data set from the same model (noise
# SD grows with $x$) and draws it with its fitted line, next to the coverage
# of the two kinds of confidence interval. **Output:** a two-panel figure.

# %%
xh = rng.uniform(0, 3, 40); yh = 1 + 0.5 * xh + rng.normal(0, 0.2 + xh ** 2, 40)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.scatter(xh, yh, color=COLORS["blue"], s=15); xs = np.array([0, 3]); b = np.polyfit(xh, yh, 1); ax1.plot(xs, np.polyval(b, xs), color=COLORS["red"])
ax1.set_xlabel("x"); ax1.set_ylabel("y"); ax1.set_title("Noise grows with x")
ax2.bar(["usual OLS", "sandwich (HC3)"], [cov_ols / 2000, cov_hc / 2000], color=[COLORS["red"], COLORS["blue"]])
ax2.axhline(0.95, ls="--", color="black"); ax2.set_ylim(0, 1.05); ax2.set_ylabel("coverage"); ax2.set_title("Coverage of the slope's 95% CI")
show(fig, "heteroscedastic")

# %% [markdown]
# **What you see.** The points fan out to the right. The usual [standard error](../../../glossary.md#standard-error)
# assumes constant noise and gives intervals that are too short; the sandwich
# standard error estimates the variance from the residuals themselves and
# brings coverage close to 95%.
#
# ## 7. Equivalence: the only valid way to claim "no meaningful difference"
#
# Test two [one-sided](../../../glossary.md#one-sided-and-two-sided-tests) nulls against a margin $\Delta$ (eq. (5.15)):
#
# $$H_{01}: \theta \le -\Delta \quad\text{and}\quad H_{02}: \theta \ge +\Delta$$
#
# Reject both at level $\alpha$ exactly when the $100(1-2\alpha)\%$ CI lies within
# $(-\Delta, +\Delta)$.
#
# **What this cell does.** Draws the 90% CIs of three studies against a margin of
# $\pm 0.5$. **Output:** a figure.

# %%
studies = [("equivalent", 0.05, 0.12), ("inconclusive", 0.1, 0.35), ("different", 0.9, 0.15)]
fig, ax = plt.subplots(figsize=(7, 2.8))
for i, (name, est, se_) in enumerate(studies):
    lo, hi = est - 1.645 * se_, est + 1.645 * se_
    ok = -0.5 < lo and hi < 0.5
    ax.plot([lo, hi], [i, i], lw=6, color=COLORS["green"] if ok else COLORS["grey"]); ax.plot(est, i, "ko")
ax.axvspan(-0.5, 0.5, color=COLORS["green"], alpha=0.08); ax.axvline(0, color="black", lw=0.8)
ax.set_yticks(range(3), [s[0] for s in studies]); ax.set_xlabel("effect (90% CI); shaded = equivalence margin")
ax.set_title("Equivalence is shown only when the whole CI sits inside the margin")
show(fig, "tost")

# %% [markdown]
# **What you see.** Only the first study demonstrates equivalence. The second is
# "not significant" but proves nothing; $p > 0.05$ is never evidence of no
# effect.
#
# # Problems
#
# ## Problem 1: Hedges' J for different sample sizes
#
# **Your task.** Compute $J(\nu)$ exactly and with the approximation
# $1 - 3/(4\nu - 1)$ for $n$ = 3, 5, 10, 30 per group ($\nu = 2n - 2$).
#
# **What you should see.** $J$ climbs from about 0.80 to 0.99; the approximation
# is accurate throughout.

# %%
with exercise():
    rows = []
    for n in [3, 5, 10, 30]:
        nu = 2 * n - ___
        exact = gamma_fn(nu / 2) / (np.sqrt(nu / 2) * gamma_fn((nu - 1) / 2))
        rows.append({"n per group": n, "nu": nu, "J exact": exact, "1 - 3/(4 nu - 1)": 1 - 3 / (4 * nu - ___)})
    show_table(pd.DataFrame(rows), digits=4)
## SOLUTION (uncomment to check)
# rows = []
# for n in [3, 5, 10, 30]:
#     nu = 2 * n - 2
#     exact = gamma_fn(nu / 2) / (np.sqrt(nu / 2) * gamma_fn((nu - 1) / 2))
#     rows.append({"n per group": n, "nu": nu, "J exact": exact, "1 - 3/(4 nu - 1)": 1 - 3 / (4 * nu - 1)})
# show_table(pd.DataFrame(rows), digits=4)

# %% [markdown]
# **Explanation.** The bias of $d$ matters mostly at the tiny sample sizes common
# in biology.
#
# ## Problem 2: A delta-method SE for a log fold change
#
# If the mean count in a group is estimated with SE 0.8 at mean 10, the delta
# method gives the SE of $\log_2 \hat\mu$ as $\frac{1}{\mu \ln 2} \times 0.8$
# (the derivative of $\log_2 \mu$ is $1/(\mu \ln 2)$).
#
# **Your task.** Compute it, and check by simulating $\hat\mu \sim \mathcal N(10, 0.8^2)$.
#
# **What you should see.** Both about 0.115.

# %%
with exercise():
    mu, se_mu = 10.0, 0.8
    delta_se = se_mu / (mu * np.log(___))
    sim_se = np.std(np.log2(rng.normal(mu, ___, 200_000)))
    print(f"delta method {delta_se:.4f};  simulation {sim_se:.4f}")
## SOLUTION (uncomment to check)
# mu, se_mu = 10.0, 0.8
# delta_se = se_mu / (mu * np.log(2))
# sim_se = np.std(np.log2(rng.normal(mu, se_mu, 200_000)))
# print(f"delta method {delta_se:.4f};  simulation {sim_se:.4f}")

# %% [markdown]
# **Explanation.** The delta method works when the SE is small relative to the
# mean; for low counts it breaks down (Module 02, section 3).
#
# ## What to take away
#
# 1. MSE = bias$^2$ + variance: shrinkage trades a little bias for less variance.
# 2. A CI is the set of nulls not rejected.
# 3. $d$ is biased upward in small samples; report $g$ and the raw difference.
# 4. Ratios: compute on the log scale; delta method for SEs.
# 5. Bootstrap the **unit**.
# 6. Sandwich SEs for unequal variances; TOST to claim equivalence.
#
# **Next:** [Module 06](06_hypothesis_tests_and_pvalues.ipynb).
