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
# **Reading order:** step 27 of 72, about 45 minutes.
#
# **Next:** [Module 16 Matrix algebra](16_matrix_algebra.ipynb).
#

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | MCAR, MAR, MNAR and what complete-case analysis does under each, eqs. (15.1)-(15.3) | missing values (`np.nan`, `dropna`) |
# | multiple imputation and Rubin's rules, eqs. (15.4)-(15.7) | a loop over imputed datasets |
# | detection limits: [censoring](../../../docs/terms/censoring.md), not missingness, eq. (15.8) | maximising a [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) |
# | inverse-probability weighting, eq. (15.9) | weighted means |
#
# **Where this fits.** The models so far assume complete data. Real data have
# missing values and censored ones (below a detection limit, or still alive at
# the end of follow-up). This module shows when that biases results and how to
# handle it, preparing for survival analysis (28a) and proteomics (25).
#

# %% [markdown]
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show` and the checker
# `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.formula.api as smf
from scipy.optimize import minimize

OUT = setup("15_missing_data_and_censoring")
rng = np.random.default_rng(15)

# %% [markdown]
# ## 1. The three mechanisms
#
# With data $\mathbf Y = (\mathbf Y_{\text{obs}}, \mathbf Y_{\text{mis}})$ and
# missingness indicators $\mathbf M$ (eqs. (15.1)-(15.3)):
#
# $$\textbf{MCAR: } \Pr(\mathbf{M}\mid\mathbf{Y}) = \Pr(\mathbf{M}), \qquad \textbf{MAR: } \Pr(\mathbf{M}\mid\mathbf{Y}) = \Pr(\mathbf{M}\mid\mathbf{Y}_{\text{obs}}), \qquad \textbf{MNAR: } \Pr(\mathbf{M}\mid\mathbf{Y}) \text{ depends on } \mathbf{Y}_{\text{mis}}$$
#
# where $\mathbf Y_{\text{obs}}$ are observed and $\mathbf Y_{\text{mis}}$ missing
# values. In words: missing by coin flip; missing because of something we see;
# missing because of the missing value itself.
#
# **What this cell does.** 5,000 patients with age and a biomarker $y$ that rises
# with age. It deletes 40% of $y$ by each mechanism and estimates the mean of $y$
# and its slope on age from the complete cases. **Output:** a table and a figure.

# %%
N = 5000
age = rng.normal(50, 10, N); y = 10 + 0.1 * age + rng.normal(0, 1, N)
miss = {"MCAR": rng.random(N) < 0.4,
        "MAR (older skip)": rng.random(N) < 1 / (1 + np.exp(-(age - 52.5) / 3)),
        "MNAR (low y undetected)": y < np.quantile(y, 0.4)}
rows = [{"mechanism": "full data", "mean y": y.mean(), "slope on age": np.polyfit(age, y, 1)[0]}]
for name, m in miss.items():
    rows.append({"mechanism": name, "mean y": y[~m].mean(), "slope on age": np.polyfit(age[~m], y[~m], 1)[0]})
show_table(pd.DataFrame(rows))
fig, ax = plt.subplots(1, 3, figsize=(13, 3.4), sharey=True)
for a, (name, m) in zip(ax, miss.items()):
    a.scatter(age[m], y[m], s=3, color=COLORS["grey"], alpha=0.3, label="missing")
    a.scatter(age[~m], y[~m], s=3, color=COLORS["blue"], alpha=0.4, label="observed")
    a.set_title(name); a.set_xlabel("age")
ax[0].set_ylabel("biomarker"); ax[0].legend(markerscale=4)
show(fig, "mechanisms")

# %% [markdown]
# **What you see.** MCAR: nothing [biased](../../../docs/terms/bias.md). MAR: the mean of $y$ is biased (older
# people are missing) but the slope on age is fine, because the analysis
# conditions on age. MNAR: both are biased, and the observed data alone cannot
# tell you by how much.
#

# %% [markdown]
# ## 2. Multiple imputation and Rubin's rules
#
# Create $M$ completed datasets, analyse each, combine (eqs. (15.4)-(15.7)):
#
# $$\bar{Q} = \frac{1}{M}\sum_{m} \hat{Q}_m, \quad \bar{U} = \frac{1}{M}\sum_m U_m, \quad B = \frac{1}{M-1}\sum_m (\hat{Q}_m - \bar{Q})^2, \quad T = \bar{U} + \Big(1 + \frac{1}{M}\Big)B$$
#
# where $\hat Q_m$ is the estimate and $U_m$ its squared SE in dataset $m$, $B$
# the between-imputation [variance](../../../docs/terms/variance.md) and $T$ the total variance (SE $= \sqrt T$).
#
# **What this cell does.** Under the MAR scenario, imputes $y$ from a regression
# on age with *parameter and [residual](../../../docs/terms/residual.md)* uncertainty (proper imputation), $M = 20$
# times, estimates the mean of $y$ each time, and pools. Compares with
# complete-case and with single imputation. **Output:** a table.

# %%
m_ = miss["MAR (older skip)"]
def impute_once():
    boot = rng.integers(0, (~m_).sum(), (~m_).sum())                      # bootstrap the observed rows
    xa, ya = age[~m_][boot], y[~m_][boot]
    b1, b0 = np.polyfit(xa, ya, 1); s = np.std(ya - (b0 + b1 * xa), ddof=2)
    yy = y.copy(); yy[m_] = b0 + b1 * age[m_] + rng.normal(0, s, m_.sum())
    return yy
Q, U = [], []
for _ in range(20):
    yy = impute_once(); Q.append(yy.mean()); U.append(yy.var(ddof=1) / N)
Qbar, Ubar, B = np.mean(Q), np.mean(U), np.var(Q, ddof=1); T = Ubar + (1 + 1 / 20) * B
b1, b0 = np.polyfit(age[~m_], y[~m_], 1); single = y.copy(); single[m_] = b0 + b1 * age[m_]
show_table(pd.DataFrame({"method": ["truth (full data)", "complete cases", "single imputation", "multiple imputation (M = 20)"],
                         "mean of y": [y.mean(), y[~m_].mean(), single.mean(), Qbar],
                         "SE": [y.std(ddof=1) / np.sqrt(N), y[~m_].std(ddof=1) / np.sqrt((~m_).sum()), single.std(ddof=1) / np.sqrt(N), np.sqrt(T)]}), digits=4)
print(f"fraction of missing information: {(1 + 1 / 20) * B / T:.2f}")

# %% [markdown]
# **What you see.** Complete cases are biased under MAR. Single imputation fixes
# the bias but its SE is too small (it treats guesses as data). Multiple
# imputation fixes the bias *and* widens the SE honestly through $B$.
#

# %% [markdown]
# **What this cell does.** Plots the mean of $y$ from each of the 20
# imputations (dots), their average, the complete-case mean and the truth.
# **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(7, 3))
ax.scatter(Q, np.zeros(20) + rng.uniform(-0.1, 0.1, 20), color=COLORS["blue"], label="20 imputed data sets")
ax.axvline(np.mean(Q), color=COLORS["blue"], lw=2, label="multiple imputation")
ax.axvline(y[~m_].mean(), color=COLORS["red"], ls="--", label="complete cases")
ax.axvline(y.mean(), color="black", label="truth (full data)")
ax.set_yticks([]); ax.set_ylim(-0.5, 0.5); ax.set_xlabel("estimated mean of y"); ax.legend(fontsize=7, loc="upper left")
ax.set_title("The spread of the imputations is the extra uncertainty (B)")
show(fig, "imputations")

# %% [markdown]
# **What you see.** The complete-case mean is biased because older people
# skipped the measurement. The imputations centre near the truth, and their
# spread is the between-imputation variance $B$ that Rubin's rules add to the
# [standard error](../../../docs/terms/standard-error.md).
#

# %% [markdown]
# ### Example 1: Rubin's total variance
#
# **Goal.** From `Ubar` and `B` of section 2, recompute $T$ and the pooled
# [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) $\nu = (M-1)\big(1 + \bar U/((1 + 1/M)B)\big)^2$ (eq. (15.7)).

# %%
M = 20
T2 = Ubar + (1 + 1 / M) * B
nu = (M - 1) * (1 + Ubar / ((1 + 1 / M) * B)) ** 2
print(f"T = {T2:.3e} (SE {np.sqrt(T2):.4f});  nu = {nu:.0f}")

# %% [markdown]
# **What you see.** The same total variance and SE as section 2, and the pooled degrees of freedom $\nu$ (large when the imputations agree).
#
# **Why.** A large $\nu$ means the imputations agree (little missing
# information); a small $\nu$ means the missing values matter.
#

# %% [markdown]
# ## 3. Detection limits are censoring, not missingness
#
# A value below the limit of detection $L$ is *known to be below $L$*. The
# correct likelihood uses that (eq. (15.8)):
#
# $$L(\mu,\sigma) = \prod_{i:\,y_i > L}\frac{1}{\sigma}\phi\!\left(\frac{y_i-\mu}{\sigma}\right) \prod_{i:\,y_i \le L}\Phi\!\left(\frac{L-\mu}{\sigma}\right)$$
#
# where $\phi$ and $\Phi$ are the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) density and CDF: a detected
# value contributes its density, an undetected one the probability of being
# below $L$.
#
# **What this cell does.** Log concentrations from $\mathcal N(5, 2^2)$ with 35%
# below $L$; estimates $\mu$ and $\sigma$ by (a) dropping undetected values,
# (b) substituting $L/2$ on the original scale ($L - \log 2$ on the log scale),
# (c) the censored likelihood. **Output:** a table and a figure.

# %%
yc = rng.normal(5, 2, 400); L = np.quantile(yc, 0.35); det = yc > L
def negll(par):
    mu, logsd = par; s = np.exp(logsd)
    return -(st.norm.logpdf(yc[det], mu, s).sum() + (~det).sum() * st.norm.logcdf(L, mu, s))
fit = minimize(negll, [4, 0]); mu_c, sd_c = fit.x[0], np.exp(fit.x[1])
sub = np.where(det, yc, L - np.log(2))
show_table(pd.DataFrame({"method": ["drop undetected", "substitute L/2", "censored likelihood (15.8)", "truth"],
                         "mu": [yc[det].mean(), sub.mean(), mu_c, 5.0], "sigma": [yc[det].std(ddof=1), sub.std(ddof=1), sd_c, 2.0]}), digits=3)
fig, ax = plt.subplots()
ax.hist(yc[det], bins=30, color=COLORS["blue"], alpha=0.7, density=True, label="detected values")
g = np.linspace(-2, 12, 200); ax.plot(g, st.norm.pdf(g, mu_c, sd_c), color=COLORS["red"], lw=2, label="censored-likelihood fit")
ax.axvline(L, color="black", ls="--", label="limit of detection"); ax.legend(); ax.set_xlabel("log concentration")
ax.set_title("The fit uses how many values fell below L, not what they were")
show(fig, "censored_likelihood")

# %% [markdown]
# **What you see.** Dropping the undetected values gives a mean that is too
# high and an SD that is too small. Substituting $L/2$ gives a mean that is a
# little too high and an SD that is clearly too small. The censored likelihood
# comes closest to the true 5 and 2.
#
# Substitution is not always this bad, and that is the trap: whether it works
# depends on the true spread, which you do not know in advance.
#
# **What this cell does.** Repeats the study 100 times for a true SD of 0.5, 1
# and 2, always with 35% of values below $L$. Divides the estimated SD by the
# true one. **Output:** a figure and a table.

# %%
def sd_ratios(true_sd):
    """Estimated SD / true SD for L/2 substitution and for the censored likelihood."""
    v = rng.normal(5, true_sd, 400); lim = np.quantile(v, 0.35); seen = v > lim
    half = np.where(seen, v, lim - np.log(2))
    nll = lambda par: -(st.norm.logpdf(v[seen], par[0], np.exp(par[1])).sum() + (~seen).sum() * st.norm.logcdf(lim, par[0], np.exp(par[1])))
    return half.std(ddof=1) / true_sd, np.exp(minimize(nll, [4, 0]).x[1]) / true_sd
sd_grid = [0.5, 1, 2]
lod = pd.DataFrame([np.mean([sd_ratios(s) for _ in range(100)], axis=0) for s in sd_grid],
                   columns=["substitute L/2", "censored likelihood"], index=[f"true SD {s}" for s in sd_grid])
fig, ax = plt.subplots(figsize=(6, 3.4))
for name, col in [("substitute L/2", "red"), ("censored likelihood", "blue")]:
    ax.plot(range(3), lod[name], "o-", color=COLORS[col], label=name)
ax.axhline(1, ls="--", color="black"); ax.set_xticks(range(3), lod.index); ax.set_ylabel("estimated SD / true SD"); ax.legend(fontsize=8)
ax.set_title("Substitution is right only by luck")
show(fig, "substitution_error")
show_table(lod)

# %% [markdown]
# **What you see.** The censored likelihood is right for every spread (ratio
# 1). Substituting $L/2$ gives an SD about 24% too large when the true SD is
# 0.5, about right when it is 1, and about 18% too small when it is 2. At SD 1
# the errors happen to cancel. Lubin et al. (2004) reached the same advice by
# simulation: half the detection limit can be biased unless only 5-10% of the
# values are below it.
#

# %% [markdown]
# ### Example 2: How much does substitution distort the SD?
#
# **Goal.** Recompute the substitution estimate with $L$ itself instead of
# $L/2$, and compare the SD with the truth (2).

# %%
sub_L = np.where(det, yc, L)
print(f"SD with L/2: {sub.std(ddof=1):.3f};  SD with L: {sub_L.std(ddof=1):.3f};  truth 2")

# %% [markdown]
# **What you see.** Substituting $L$ shrinks the SD even more (all
# undetected values collapse onto one point).
#
# **Why.** Here one substituted value stands in for values that are really
# spread out. Use the censored likelihood (or a model built
# for it, Topic 25).
#

# %% [markdown]
# ## 4. Inverse-probability weighting
#
# Weight each observed unit by the inverse of its chance of being observed
# (eq. (15.9)):
#
# $$\hat\theta_{\mathrm{IPW}} = \frac{\sum_i \mathbb{1}\{M_i=0\}\,h(Y_i)/\hat\pi_i}{\sum_i \mathbb{1}\{M_i=0\}/\hat\pi_i}$$
#
# where $\hat\pi_i$ is the estimated probability that unit $i$ is observed given
# its [covariates](../../../docs/terms/covariate.md) and $h(Y) = Y$ for a mean.
#
# **What this cell does.** Under the MAR scenario, fits a logistic model for
# "observed" on age and computes the weighted mean of $y$.

# %%
obs = (~m_).astype(int)
pi_hat = smf.logit("obs ~ age", pd.DataFrame({"obs": obs, "age": age})).fit(disp=0).predict()
w = obs / pi_hat
print(f"complete-case mean {y[~m_].mean():.3f};  IPW mean {np.sum(w * y) / np.sum(w):.3f};  truth {y.mean():.3f}")

# %% [markdown]
# **What you see.** Weighting the under-represented (older) observed patients up
# removes most of the bias. Very small $\hat\pi_i$ make a few weights very
# large; Seaman and White (2013) review how to check and limit them.
#

# %% [markdown]
# **What this cell does.** Plots $y$ against age, with observed people drawn
# in proportion to their weight $1/\hat\pi$ and missing people as open
# circles. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.scatter(age[~m_], y[~m_], s=6 * w[~m_], color=COLORS["blue"], alpha=0.5, label="observed (size = weight)")
ax.scatter(age[m_], y[m_], s=8, facecolors="none", edgecolors=COLORS["grey"], label="missing (unknown in practice)")
ax.set_xlabel("age"); ax.set_ylabel("y"); ax.legend(fontsize=8); ax.set_title("Observed older people stand in for the missing ones")
show(fig, "ipw")

# %% [markdown]
# **What you see.** Missingness rises with age, so the observed older people
# get large weights (big dots) and represent the older people who are missing;
# the weighted mean then recovers the population mean.
#

# %% [markdown]
# ## What to take away
#
# 1. Name the mechanism: MCAR, MAR or MNAR; MAR vs MNAR cannot be tested.
# 2. Complete-case analysis is biased unless MCAR (or MAR on conditioned
#    covariates).
# 3. Multiple imputation with Rubin's rules gives honest SEs; single imputation
#    does not.
# 4. Values below a detection limit are censored: use the censored likelihood.
# 5. IPW re-weights observed units by their chance of being observed.
#
# ## Sources
#
# - Lubin JH, et al. (2004). Epidemiologic evaluation of measurement data in the presence of detection limits. *Environmental Health Perspectives* 112(17):1691-1696. [doi](https://doi.org/10.1289/ehp.7199)
# - Seaman SR, White IR (2013). Review of inverse probability weighting for dealing with missing data. *Statistical Methods in Medical Research* 22(3):278-295. [doi](https://doi.org/10.1177/0962280210395740)
#
# **Next:** [Module 16](16_matrix_algebra.ipynb).
