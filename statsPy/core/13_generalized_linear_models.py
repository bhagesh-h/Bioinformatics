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
# # Module 13: Generalised linear models
#
# **Curriculum link:** `stats.md` -> Topic 13, equations (13.1)-(13.12)
# ([Topic 13](../../../stats.md#topic-13-generalised-linear-models))
# **Assumes:** `11`, `04`.
#
# **Next:** [Module 14 Mixed models](14_mixed_models.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | family, [link function](../../../glossary.md#link-function), [variance](../../../glossary.md#variance) function, eqs. (13.1)-(13.2) | `sm.GLM(y, X, family=...)` |
# | fitting by iteratively reweighted [least squares](../../../glossary.md#least-squares), eqs. (13.3)-(13.5) | a loop that converges |
# | [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio) and odds ratios, eq. (13.6) | `np.exp(fit.params)` |
# | [offsets](../../../glossary.md#offset) for rates, eq. (13.8) | `offset=np.log(t)` |
# | [overdispersion](../../../glossary.md#overdispersion) and the [negative binomial](../../../glossary.md#negative-binomial-distribution), eq. (13.9) | `sm.families.NegativeBinomial` |
# | Wald, LRT and score tests; [deviance](../../../glossary.md#deviance), eqs. (13.11)-(13.12) | |
#
# **Where this fits.** [Linear models](../../../glossary.md#linear-regression) (11-12) assume normal errors; counts and
# yes/no outcomes do not. [Generalised linear models](../../../glossary.md#generalised-linear-model) add a link function and a
# suitable distribution ([Poisson](../../../glossary.md#poisson-distribution), negative binomial, [binomial](../../../glossary.md#binomial-distribution)): the engine of
# RNA-seq analysis. Module 14 adds correlated observations.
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
import statsmodels.api as sm
import statsmodels.formula.api as smf

OUT = setup("13_generalized_linear_models")
rng = np.random.default_rng(13)

# %% [markdown]
# ## 1. The three parts of a GLM
#
# A GLM has a random part (an exponential-family distribution), a linear
# predictor $\eta_i = \mathbf x_i^\top\boldsymbol\beta$, and a link
# $g(\mu_i) = \eta_i$ (eqs. (13.1)-(13.2)):
#
# $$f(y;\theta,\varphi) = \exp\!\left\{\frac{y\theta - b(\theta)}{a(\varphi)} + c(y,\varphi)\right\}, \qquad \mathbb{E}[Y] = b'(\theta) = \mu, \quad \operatorname{Var}(Y) = V(\mu)\,a(\varphi)$$
#
# where $\theta$ is the natural parameter, $\varphi$ the [dispersion](../../../glossary.md#dispersion), $b$ the
# cumulant function and $V(\mu)$ the variance function: $V = 1$ (normal),
# $V = \mu$ (Poisson), $V = \mu(1-\mu)$ (binomial), $V = \mu + \phi\mu^2$ (NB).
#
# **What this cell does.** Plots the four variance functions. **Output:** a figure.

# %%
mu = np.linspace(0.01, 10, 300)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
ax[0].plot(mu, np.full_like(mu, 2), color=COLORS["grey"], label="normal: V = const")
ax[0].plot(mu, mu, color=COLORS["blue"], label="Poisson: V = mu")
ax[0].plot(mu, mu + 0.2 * mu ** 2, color=COLORS["red"], label="NB: mu + 0.2 mu^2")
ax[0].set_xlabel("mean"); ax[0].set_ylabel("variance"); ax[0].legend(); ax[0].set_title("Counts")
pp = np.linspace(0, 1, 200); ax[1].plot(pp, pp * (1 - pp), color=COLORS["green"])
ax[1].set_xlabel("probability mu"); ax[1].set_title("Binomial: V = mu (1 - mu)")
show(fig, "variance_functions")

# %% [markdown]
# **What you see.** The family is a statement about how noise depends on the
# mean; choosing it is choosing this curve (Module 03's mean-variance plot).
#
# ## 2. Fitting by iteratively reweighted least squares
#
# Each step linearises the problem and solves a weighted least squares
# (eqs. (13.3)-(13.5)):
#
# $$z_i = \eta_i + (y_i - \mu_i)\,g'(\mu_i), \quad w_i = \frac{1}{g'(\mu_i)^2 V(\mu_i)}, \qquad \boldsymbol\beta^{(t+1)} = (\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{W}\mathbf{z}, \qquad \widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = a(\varphi)(\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}$$
#
# where $z_i$ is the working response, $w_i$ the working weight and $\mathbf W$
# the diagonal matrix of weights. For Poisson with log link $g'(\mu) = 1/\mu$ and
# $w_i = \mu_i$.
#
# **What this cell does.** Implements IRLS for a Poisson regression and compares
# with the library. **Output:** the iterations and a comparison table.

# %%
n = 200
x = rng.uniform(0, 2, n); y = rng.poisson(np.exp(0.5 + 0.8 * x))
X = np.column_stack([np.ones(n), x]); beta = np.zeros(2)
for it in range(8):
    eta = X @ beta; mu_i = np.exp(eta)
    z = eta + (y - mu_i) / mu_i; W = mu_i
    beta = np.linalg.solve(X.T @ (W[:, None] * X), X.T @ (W * z))
    print(f"iteration {it + 1}: beta = {np.round(beta, 6)}")
se = np.sqrt(np.diag(np.linalg.inv(X.T @ (np.exp(X @ beta)[:, None] * X))))
lib = sm.GLM(y, X, family=sm.families.Poisson()).fit()
show_table(pd.DataFrame({"IRLS beta": beta, "IRLS SE": se, "library beta": lib.params, "library SE": lib.bse}, index=["intercept", "x"]), digits=5)

# %% [markdown]
# **What you see.** IRLS converges in a few steps to the library's answer, and
# $(\mathbf X^\top \mathbf W \mathbf X)^{-1}$ gives the same SEs. A GLM is a
# weighted linear model.
#
# %% [markdown]
# **What this cell does.** Re-runs the IRLS iterations, keeping every step,
# and plots how the two coefficients converge. **Output:** a figure.

# %%
path = [np.zeros(2)]
for it in range(8):
    b_ = path[-1]; eta = X @ b_; mu_i = np.exp(eta)
    path.append(np.linalg.solve(X.T @ (mu_i[:, None] * X), X.T @ (mu_i * (eta + (y - mu_i) / mu_i))))
path = np.array(path)
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(path[:, 0], "o-", color=COLORS["blue"], label="intercept"); ax.plot(path[:, 1], "s-", color=COLORS["red"], label="slope")
ax.axhline(0.5, ls=":", color=COLORS["blue"]); ax.axhline(0.8, ls=":", color=COLORS["red"])
ax.set_xlabel("iteration"); ax.set_ylabel("coefficient"); ax.legend(fontsize=8); ax.set_title("IRLS converges in a few steps (dotted: truth)")
show(fig, "irls_path")

# %% [markdown]
# **What you see.** Starting from zero, each weighted least-squares step moves
# the coefficients most of the way; after four or five iterations they stop
# changing (they settle near, not exactly on, the true values because of
# sampling noise).
#
# ## 3. Logistic regression and odds ratios
#
# (eq. (13.6)):
#
# $$\log\frac{\pi_i}{1-\pi_i} = \mathbf{x}_i^\top\boldsymbol\beta \iff \pi_i = \frac{1}{1 + e^{-\mathbf{x}_i^\top\boldsymbol\beta}}$$
#
# where $\pi_i$ is the probability of response and $e^{\beta_j}$ the odds ratio
# per unit of $x_j$.
#
# **What this cell does.** Simulates response to a marker (500 patients), fits
# logistic regression, reports the odds ratio with its CI, and plots the fitted
# curve. **Output:** a table and a figure.

# %%
lg = pd.DataFrame({"marker": rng.normal(0, 1, 500)})
lg["resp"] = rng.binomial(1, 1 / (1 + np.exp(-(-0.5 + 1.2 * lg.marker))))
fl = smf.logit("resp ~ marker", lg).fit(disp=0)
ci = np.exp(fl.conf_int().loc["marker"])
print(f"odds ratio per unit marker: {np.exp(fl.params['marker']):.2f} (95% CI {ci[0]:.2f} to {ci[1]:.2f})")
g = np.linspace(-3, 3, 200)
fig, ax = plt.subplots()
ax.scatter(lg.marker, lg.resp + rng.uniform(-0.03, 0.03, 500), s=6, color=COLORS["grey"], alpha=0.5)
ax.plot(g, fl.predict(pd.DataFrame({"marker": g})), color=COLORS["blue"], lw=2)
ax.set_xlabel("marker"); ax.set_ylabel("P(response)"); ax.set_title("Logistic fit: probabilities stay in [0, 1]")
show(fig, "logistic")

# %% [markdown]
# **What you see.** An OR of about 3.3 per unit: each unit multiplies the *odds*
# (not the probability) by 3.3. Odds ratios are not risk ratios unless the
# outcome is rare.
#
# ## 4. Offsets: counts versus rates
#
# (eq. (13.8)):
#
# $$\log\mathbb{E}[Y_i] = \log t_i + \mathbf{x}_i^\top\boldsymbol\beta$$
#
# where $t_i$ is the exposure ([library size](../../../glossary.md#library-size), person-time) with its coefficient
# fixed at 1, so the model is for the rate $\mathbb E[Y_i]/t_i$.
#
# **What this cell does.** Two groups with the **same rate** but group B sequenced
# twice as deeply. Fits Poisson regression without and with the offset.

# %%
off = pd.DataFrame({"group": np.repeat(["A", "B"], 50)})
off["depth"] = np.where(off.group == "A", 1.0, 2.0) * rng.uniform(0.8, 1.2, 100)
off["y"] = rng.poisson(20 * off.depth)
no_off = smf.glm("y ~ group", off, family=sm.families.Poisson()).fit()
with_off = smf.glm("y ~ group", off, family=sm.families.Poisson(), offset=np.log(off.depth)).fit()
show_table(pd.DataFrame({"model": ["no offset", "offset log(depth)"],
                         "rate ratio B/A": [np.exp(no_off.params["group[T.B]"]), np.exp(with_off.params["group[T.B]"])],
                         "p": [no_off.pvalues["group[T.B]"], with_off.pvalues["group[T.B]"]]}), digits=4)

# %% [markdown]
# **What you see.** Without the offset, B looks twice as high with a tiny
# [p-value](../../../glossary.md#p-value), purely from sequencing depth; with it, the ratio is about 1.
#
# %% [markdown]
# **What this cell does.** Plots each sample's count against its sequencing
# depth, coloured by group, with the line of a common rate of 20 per unit
# depth. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6, 3.8))
for grp_, col in [("A", "blue"), ("B", "red")]:
    m_ = off.group == grp_; ax.scatter(off.depth[m_], off.y[m_], color=COLORS[col], s=15, label=f"group {grp_}")
ds = np.array([0.7, 2.5]); ax.plot(ds, 20 * ds, color="black", ls="--", label="same rate for both groups")
ax.set_xlabel("sequencing depth"); ax.set_ylabel("count"); ax.legend(fontsize=8); ax.set_title("B has more reads, not a higher rate")
show(fig, "offset")

# %% [markdown]
# **What you see.** Both groups lie on the same line: counts per unit depth
# are equal. Without the offset the model sees B's higher counts as a real
# difference; with $\log(\text{depth})$ as an offset it compares rates.
#
# ## 5. Overdispersion
#
# Estimate the dispersion from the Pearson statistic (eq. (13.9)):
#
# $$\hat\varphi = \frac{1}{n-p}\sum_{i=1}^{n}\frac{(y_i-\hat\mu_i)^2}{V(\hat\mu_i)}$$
#
# where $\hat\mu_i$ is the fitted mean; $\hat\varphi \approx 1$ for Poisson data.
#
# **What this cell does.** Fits Poisson and NB models to overdispersed counts with
# **no** group effect, repeated 500 times, and records the false positive rate.

# %%
fp_pois = fp_nb = 0; phis = []
for _ in range(500):
    dd = pd.DataFrame({"g": np.repeat([0, 1], 10)}); dd["y"] = rng.poisson(rng.gamma(2, 50, 20))   # phi = 0.5
    fp_ = smf.glm("y ~ g", dd, family=sm.families.Poisson()).fit()
    phis.append(fp_.pearson_chi2 / fp_.df_resid)
    fn_ = smf.glm("y ~ g", dd, family=sm.families.NegativeBinomial(alpha=0.5)).fit()
    fp_pois += fp_.pvalues["g"] < 0.05; fp_nb += fn_.pvalues["g"] < 0.05
show_table(pd.DataFrame({"model": ["Poisson", "negative binomial"], "false positive rate": [fp_pois / 500, fp_nb / 500]}))
print(f"median Pearson dispersion under Poisson: {np.median(phis):.1f} (should be about 1)")

# %% [markdown]
# **What you see.** $\hat\varphi$ is about 50: the Poisson model understates the
# variance fiftyfold and "finds" differences in most null datasets. The NB model
# holds its error rate near 5% (a little above with only 10 per group, because
# the dispersion is estimated).
#
# %% [markdown]
# **What this cell does.** Draws the [histogram](../../../glossary.md#histogram) of the Pearson dispersion
# statistic from the 500 Poisson fits; a correct Poisson model gives values
# near 1. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.hist(phis, bins=40, color=COLORS["orange"]); ax.axvline(1, color="black", ls="--", label="expected under Poisson")
ax.set_xlabel("Pearson chi-square / residual df"); ax.set_ylabel("simulations"); ax.legend(fontsize=8)
ax.set_title("Counts vary far more than Poisson allows")
show(fig, "overdispersion")

# %% [markdown]
# **What you see.** The statistic is typically in the tens, not 1: the Poisson
# model underestimates the variance by that factor, so its [standard errors](../../../glossary.md#standard-error) are
# too small and its false positive rate is far above 5%.
#
# ## 6. Three tests and the deviance
#
# (eqs. (13.11)-(13.12)):
#
# $$\text{Wald: } \frac{\hat\beta^2}{\widehat{\operatorname{Var}}(\hat\beta)}, \qquad \text{LRT: } 2(\ell_1 - \ell_0), \qquad D = 2\big(\ell_{\text{saturated}} - \ell_{\text{model}}\big)$$
#
# where $\ell_1$, $\ell_0$ are the maximised log-likelihoods with and without the
# term, all approximately $\chi^2_1$, and $D$ the deviance.
#
# **What this cell does.** Compares the Wald and LR tests for the marker in the
# logistic model, and shows deviance [residuals](../../../glossary.md#residual) against fitted values.

# %%
f0 = smf.logit("resp ~ 1", lg).fit(disp=0)
lrt = 2 * (fl.llf - f0.llf); wald = (fl.params["marker"] / fl.bse["marker"]) ** 2
print(f"Wald chi2 = {wald:.2f}, LRT chi2 = {lrt:.2f} (both on 1 df)")
glm_l = smf.glm("resp ~ marker", lg, family=sm.families.Binomial()).fit()
fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.scatter(glm_l.fittedvalues, glm_l.resid_deviance, s=8, color=COLORS["purple"], alpha=0.5)
ax.axhline(0, color="black"); ax.set_xlabel("fitted probability"); ax.set_ylabel("deviance residual")
ax.set_title("Deviance residuals: two bands for 0/1 data")
show(fig, "deviance_residuals")

# %% [markdown]
# **What you see.** Wald and LRT agree here; with small samples or near
# separation they diverge and the LRT is preferred. For binary outcomes even
# deviance residuals form two bands; [randomised](../../../glossary.md#randomisation) [quantile](../../../glossary.md#quantile) residuals (Module 34)
# fix that.
#
# # Problems
#
# ## Problem 1: Odds ratio versus risk ratio
#
# **Your task.** At a baseline risk of 40%, compute the risk after multiplying the
# odds by 2, and the resulting risk ratio.
#
# **Hint.** odds = p / (1 - p); p = odds / (1 + odds).
#
# **What you should see.** New risk 0.571, risk ratio 1.43: an OR of 2 is not a
# doubling of risk.

# %%
with exercise():
    p0 = 0.4; odds0 = p0 / (1 - p0)
    odds1 = odds0 * ___
    p1 = odds1 / (1 + ___)
    print(f"new risk {p1:.3f};  risk ratio {p1 / p0:.2f}")
## SOLUTION (uncomment to check)
# p0 = 0.4; odds0 = p0 / (1 - p0)
# odds1 = odds0 * 2
# p1 = odds1 / (1 + odds1)
# print(f"new risk {p1:.3f};  risk ratio {p1 / p0:.2f}")

# %% [markdown]
# **Explanation.** Odds and probabilities agree only for rare outcomes.
#
# ## Problem 2: Pearson dispersion by hand
#
# **Your task.** For the Poisson fit `lib` of section 2, compute $\hat\varphi$ by
# eq. (13.9).
#
# **What you should see.** About 1: those data really are Poisson.

# %%
with exercise():
    mu_hat = lib.fittedvalues if hasattr(lib, "fittedvalues") else lib.mu
    phi_hat = np.sum((y - mu_hat) ** 2 / ___) / (n - ___)
    print(f"phi_hat = {phi_hat:.3f}")
## SOLUTION (uncomment to check)
# mu_hat = lib.fittedvalues if hasattr(lib, "fittedvalues") else lib.mu
# phi_hat = np.sum((y - mu_hat) ** 2 / mu_hat) / (n - 2)
# print(f"phi_hat = {phi_hat:.3f}")

# %% [markdown]
# **Explanation.** For Poisson $V(\mu) = \mu$; $\hat\varphi \gg 1$ would call for
# an NB or quasi-Poisson model.
#
# ## What to take away
#
# 1. A GLM = family (variance function) + linear predictor + link.
# 2. It is fitted as an iteratively reweighted linear model.
# 3. $e^\beta$ in logistic regression is an odds ratio, not a risk ratio.
# 4. Use an offset for exposure; never divide counts yourself.
# 5. Check overdispersion; use NB for biological counts.
# 6. Prefer the LRT; plot deviance or [quantile residuals](../../../glossary.md#randomised-quantile-residual).
#
# **Next:** [Module 14](14_mixed_models.ipynb).
