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
# **Curriculum link:** Topic 13, equations (13.1)-(13.12)
# ([Topic 13](../../../docs/topics/topic-13-generalised-linear-models.md))
# **Assumes:** `F3`, `04`, `11`, `12`.
# **Reading order:** step 22 of 74, about 105 minutes.
#
# **Next:** [Module 48 Choosing a model, and ordered outcomes](48_model_selection_and_ordinal.ipynb).

# %% [markdown]
# ## Where we are
#
# Modules 11 and 12 fitted [linear models](../../../docs/terms/linear-regression.md), and those assume that every
# observation has normal noise of the same size. Two of the most common
# kinds of data in biology break that. **Counts** (sequencing reads,
# colonies, cells of a type) cannot be negative, and their noise grows with
# their mean (F3, Module 04). **Yes/no outcomes** (responded, died,
# mutated) live between 0 and 1. A straight line fitted to either can
# predict impossible values and gets the [standard errors](../../../docs/terms/standard-error.md) wrong.
#
# [Generalised linear models](../../../docs/terms/generalised-linear-model.md) keep the linear predictor of
# Module 11 and change two things: a **family** that says how the noise
# depends on the mean, and a **link** that maps the straight line onto the
# allowed range. They are fitted by a short loop of the weighted least
# squares we already have. The negative binomial GLM built here is the
# engine of RNA-seq analysis (Module 20).

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | family, [link function](../../../docs/terms/link-function.md) and [variance](../../../docs/terms/variance.md) function, eqs. (13.1)-(13.2) | functions stored in a dictionary; `lambda` |
# | fitting by iteratively reweighted [least squares](../../../docs/terms/least-squares.md), eqs. (13.3)-(13.5) | a class that runs the loop and keeps every step |
# | [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md), odds ratios and separation, eqs. (13.6)-(13.7) | |
# | [offsets](../../../docs/terms/offset.md) for rates, eq. (13.8) | |
# | [overdispersion](../../../docs/terms/overdispersion.md), the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) and extra zeros, eqs. (13.9)-(13.10) | a rate-ratio forest plot |
# | Wald and [likelihood-ratio tests](../../../docs/terms/wald-and-likelihood-ratio-tests.md); the [deviance](../../../docs/terms/deviance.md), eqs. (13.11)-(13.12) | |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                                     # numpy: arrays, matrices, random numbers
import pandas as pd                                    # pandas: tables
import matplotlib.pyplot as plt                        # matplotlib: figures
from scipy import stats                                # scipy.stats: distributions and tests
import statsmodels.api as sm                           # statsmodels: reference GLM fits
import course                                          # course helpers: course.show(), course.check()
from biostat import plots, estimation, simulate        # course library

course.setup("13_generalized_linear_models")
rng = np.random.default_rng(13)

# %% [markdown]
# ## 1. Three parts: family, linear predictor, link
#
# A GLM has three parts. The **linear predictor** is Module 11's
# $\eta_i = \mathbf x_i^\top\boldsymbol\beta$. The **link** $g$ ties it to
# the mean: $g(\mu_i) = \eta_i$, for counts usually the log (so
# $\mu_i = e^{\eta_i}$ is always positive), for yes/no the logit. The
# **family** is a distribution from the exponential family (eqs.
# (13.1)-(13.2)):
#
# $$f(y;\theta,\varphi) = \exp\!\left\{\frac{y\theta - b(\theta)}{a(\varphi)} + c(y,\varphi)\right\}, \qquad \mathbb{E}[Y] = b'(\theta) = \mu, \quad \operatorname{Var}(Y) = b''(\theta)\,a(\varphi) = V(\mu)\,a(\varphi)$$
#
# where $\theta$ is the natural parameter, $\varphi$ the
# [dispersion](../../../docs/terms/dispersion.md), $b$ a function fixed by the
# family, and $V(\mu)$ the **variance function**: how the variance depends
# on the mean. The normal, [Poisson](../../../docs/terms/poisson-distribution.md), [binomial](../../../docs/terms/binomial-distribution.md) and negative binomial
# distributions all have this form; what matters in practice is $V$:
# constant for the normal, $\mu$ for the Poisson, $\mu + \phi\mu^2$ for the
# negative binomial, $\mu(1 - \mu)$ for the binomial. Choosing a family is
# choosing this curve, and the mean-variance plot of Module 03 shows which
# one the data follow.

# %%
genes = simulate.negative_binomial_counts(np.repeat(np.logspace(0, 3, 400)[:, None], 12, axis=1), 0.2, rng)
mu = np.linspace(0.01, 10, 300)
fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
left.plot(mu, np.full_like(mu, 2.0), color=plots.PALETTE["grey"], label="normal: constant")
left.plot(mu, mu, color=plots.PALETTE["blue"], label="Poisson: mu")
left.plot(mu, mu + 0.2 * mu ** 2, color=plots.PALETTE["red"], label="negative binomial: mu + 0.2 mu^2")
left.set_xlabel("mean")
left.set_ylabel("variance")
left.set_title("Each count family is a mean-variance curve")
left.legend(fontsize=8)
plots.mean_variance_plot(right, genes.mean(axis=1), genes.var(axis=1, ddof=1), dispersion=0.2,
                         title="400 genes x 12 samples: counts follow the NB curve")
course.show(fig, "variance_functions")

# %% [markdown]
# **What you see.** Left, the three variance functions for counts (the
# binomial's $\mu(1-\mu)$ lives on 0 to 1 and peaks at $\mu = 0.5$). Right, the
# mean-variance plot of simulated RNA-seq counts (with the library's
# `negative_binomial_counts` from F3): at low counts the variance follows
# the Poisson line, at high counts it bends up along the negative binomial
# curve. A normal model, with its flat line, fits neither.

# %% [markdown]
# ## 2. Fitting a GLM: a loop of weighted least squares
#
# There is no one-line formula for a GLM's coefficients, but Module 11's
# least squares gets there in a few steps. Each step makes a straight-line
# approximation around the current fit: a **working response** $z_i$ and a
# **working weight** $w_i$, and solves a weighted least squares (eqs.
# (13.3)-(13.5)):
#
# $$z_i = \eta_i + (y_i - \mu_i)\,g'(\mu_i), \qquad w_i = \frac{1}{g'(\mu_i)^2 V(\mu_i)}, \qquad \boldsymbol\beta^{(t+1)} = (\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{W}\mathbf{z}$$
#
# where $\eta_i = \mathbf x_i^\top\boldsymbol\beta$ and
# $\mu_i = g^{-1}(\eta_i)$ come from the current coefficients, $g'$ is the
# slope of the link, $\mathbf W$ the diagonal matrix of the weights,
# $\mathbf z$ the vector of working responses and $t$ the step. Values with a
# large variance get small weights. This is **iteratively reweighted least
# squares** (IRLS; Nelder and Wedderburn 1972). At convergence the standard
# errors come from the same matrix as in Module 11 (eq. (13.5)):
#
# $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = a(\varphi)(\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}$$
#
# with $a(\varphi) = 1$ for the Poisson, binomial and (with its $\phi$
# inside $V$) negative binomial.
#
# The link of each family comes as three small functions: the link $g$,
# its inverse $g^{-1}$ and its slope $g'$, plus a first guess at the means
# to start the loop from. We store them in a dictionary, so
# `FAMILIES["poisson"]["inverse"]` *is* the function `np.exp`, to be called
# like any other. A `lambda` is a one-line function without a name:
# `lambda mu: 1 / mu` takes `mu` and returns $1/\mu$. The class then runs
# the loop, keeps every step in `history`, and reports what Module 11's
# `LinearModel` reports, plus the log-likelihood and the deviance
# (section 6).

# %%
# Saved in the course library as biostat/models.py
from scipy import special

FAMILIES = {
    "poisson": {"link": np.log,
                "inverse": np.exp,
                "derivative": lambda mu: 1 / mu,                     # slope of log(mu)
                "start": lambda y: y + 0.1},                         # first guess at the means
    "binomial": {"link": special.logit,                              # log(mu / (1 - mu))
                 "inverse": lambda eta: np.clip(special.expit(eta), 1e-10, 1 - 1e-10),
                 "derivative": lambda mu: 1 / (mu * (1 - mu)),       # slope of the logit
                 "start": lambda y: (y + 0.5) / 2},
}

class GeneralizedLinearModel:
    """A GLM fitted by iteratively reweighted least squares (eqs. (13.3)-(13.5)).

    family      "poisson" (log link; variance mu + dispersion * mu^2, so a
                dispersion phi > 0 gives the negative binomial) or "binomial"
                (logit link, y = 0 or 1)
    dispersion  phi of the negative binomial, known (0 for the Poisson)
    offset      log exposure added to the linear predictor (eq. (13.8))
    After fitting: coef, se, fitted (the means), history (the coefficients
    after every step), pearson_dispersion, loglik, deviance.
    """

    def __init__(self, X, y, names, family="poisson", dispersion=0.0, offset=None, max_steps=25):
        self.X, self.y = np.asarray(X, dtype=float), np.asarray(y, dtype=float)
        self.names, self.family, self.dispersion = list(names), family, dispersion
        self.n, self.p = self.X.shape
        self.offset = np.zeros(self.n) if offset is None else np.asarray(offset, dtype=float)
        parts = FAMILIES[family]
        mu = parts["start"](self.y)                    # start from the data, as R's glm() does
        eta = parts["link"](mu)
        coef = np.full(self.p, np.nan)
        self.history = []
        for _ in range(max_steps):
            slope = parts["derivative"](mu)
            z = eta - self.offset + (self.y - mu) * slope                      # eq. (13.3)
            w = 1 / (slope ** 2 * self.variance(mu))
            new = np.linalg.solve(self.X.T @ (w[:, None] * self.X), self.X.T @ (w * z))   # eq. (13.4)
            self.history.append(new)
            converged = np.max(np.abs(new - coef)) < 1e-10
            coef = new
            eta = self.offset + self.X @ coef
            mu = parts["inverse"](eta)
            if converged:
                break
        self.coef = coef
        self.fitted = mu
        weights = 1 / (parts["derivative"](mu) ** 2 * self.variance(mu))
        self.covariance = np.linalg.inv(self.X.T @ (weights[:, None] * self.X))   # eq. (13.5)
        self.se = np.sqrt(np.diag(self.covariance))
        self.pearson_dispersion = np.sum((self.y - mu) ** 2 / self.variance(mu)) / (self.n - self.p)   # eq. (13.9)
        self.loglik = self.log_likelihood(mu)
        self.deviance = 2 * (self.log_likelihood(np.clip(self.y, 1e-12, None)) - self.loglik)       # eq. (13.12)

    def variance(self, mu):
        """The variance function V(mu) of the family (eq. (13.2))."""
        if self.family == "binomial":
            return mu * (1 - mu)
        return mu + self.dispersion * mu ** 2

    def log_likelihood(self, mu):
        """Log-likelihood of the data when the means are mu."""
        if self.family == "binomial":
            return np.sum(special.xlogy(self.y, mu) + special.xlogy(1 - self.y, 1 - mu))
        if self.dispersion == 0:
            return np.sum(special.xlogy(self.y, mu) - mu - special.gammaln(self.y + 1))
        size = 1 / self.dispersion
        return np.sum(stats.nbinom.logpmf(self.y, size, size / (size + mu)))

    def table(self):
        """Estimates, SEs, Wald z values and p-values (eq. (13.11))."""
        z = self.coef / self.se
        return pd.DataFrame({"estimate": self.coef, "SE": self.se, "z": z, "p": 2 * stats.norm.sf(np.abs(z))},
                            index=self.names)

    def ratio_intervals(self, level=0.95):
        """exp(coefficient) with its interval, as Interval objects: rate ratios
        for the log link, odds ratios for the logit link."""
        cutoff = stats.norm.ppf(1 - (1 - level) / 2)
        return [estimation.Interval(np.exp(b), np.exp(b - cutoff * s), np.exp(b + cutoff * s), level)
                for b, s in zip(self.coef, self.se)]

# %% [markdown]
# The loop starts from a guess at the means taken from the data
# ($y + 0.1$ for counts, halfway between $y$ and 0.5 for yes/no), because
# starting from all-zero coefficients can send the first step far off. A
# few scipy helpers keep the arithmetic safe: `special.expit` is the
# inverse logit $1/(1 + e^{-\eta})$ without overflow, and `np.clip` keeps
# the probabilities a hair away from 0 and 1 so the weights stay finite;
# `special.xlogy(y, mu)` is $y \log \mu$ but gives 0 when $y = 0$, and
# `special.gammaln(y + 1)` is $\log y!$. The deviance compares the model with a "saturated" one that
# fits every observation exactly ($\mu_i = y_i$); section 6 explains it.
# A Poisson regression of counts on a dose:

# %%
n = 200
dose = rng.uniform(0, 2, n)
counts = rng.poisson(np.exp(0.5 + 0.8 * dose))
X = np.column_stack([np.ones(n), dose])
poisson_fit = GeneralizedLinearModel(X, counts, ["intercept", "dose"])
reference = sm.GLM(counts, X, family=sm.families.Poisson()).fit()
comparison = poisson_fit.table()
comparison["statsmodels estimate"] = reference.params
comparison["statsmodels SE"] = reference.bse
course.show_table(comparison, digits=5)

path = np.array(poisson_fit.history)
steps = np.arange(1, len(path) + 1)
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(steps, path[:, 0], "o-", color=plots.PALETTE["blue"], label="intercept")
ax.plot(steps, path[:, 1], "s-", color=plots.PALETTE["red"], label="dose")
ax.axhline(0.5, linestyle=":", color=plots.PALETTE["blue"])
ax.axhline(0.8, linestyle=":", color=plots.PALETTE["red"])
ax.set_xlabel("IRLS step")
ax.set_ylabel("coefficient")
ax.set_title("Each weighted least-squares step moves most of the way (dotted: truth)")
ax.legend(fontsize=8)
course.show(fig, "irls_path")

# %% [markdown]
# **What you see.** Our loop reproduces `statsmodels` to five decimals, and
# its standard errors come from $(\mathbf X^\top\mathbf W\mathbf X)^{-1}$
# exactly as in Module 11. From the data-based start, the first step
# already lands close, and after three steps the coefficients stop changing
# (the last steps only confirm it). They settle near, not on, the true
# values because of sampling noise. On the
# log scale a dose coefficient of 0.8 means that one more unit of dose
# multiplies the expected count by $e^{0.8} \approx 2.2$.

# %% [markdown]
# ### Example 1: Pearson dispersion by hand
#
# **Goal.** For `poisson_fit` of section 2, compute $\hat\varphi$ by
# eq. (13.9) and compare with the class's `pearson_dispersion`.

# %%
mu_hat = poisson_fit.fitted
phi_hat = np.sum((counts - mu_hat) ** 2 / mu_hat) / (n - 2)
print(f"by hand {phi_hat:.3f};  the class {poisson_fit.pearson_dispersion:.3f}")

# %% [markdown]
# **What you see.** 0.865 twice, close to 1: those counts really are
# Poisson.
#
# **Why.** For the Poisson $V(\mu) = \mu$, and the model has 2
# coefficients. A value far above 1 would call for the negative binomial.

# %% [markdown]
# ## 3. Yes/no outcomes: logistic regression
#
# For a yes/no outcome the mean is a probability $\pi_i$, and the logit
# link maps it onto the whole line (eq. (13.6)):
#
# $$\log\frac{\pi_i}{1-\pi_i} = \mathbf{x}_i^\top\boldsymbol\beta \iff \pi_i = \frac{1}{1 + e^{-\mathbf{x}_i^\top\boldsymbol\beta}}$$
#
# where $\pi_i/(1 - \pi_i)$ are the **odds**. A straight line on the
# log-odds scale becomes an S-curve on the probability scale, which never
# leaves 0 to 1. Each coefficient is a change in log-odds, so
# $e^{\beta_j}$ is an **odds ratio**: how many times the odds are
# multiplied for one more unit of $x_j$. Five hundred patients, a marker,
# and whether each responded to treatment:

# %%
marker = rng.normal(0, 1, 500)
responded = rng.binomial(1, 1 / (1 + np.exp(-(-0.5 + 1.2 * marker))))
X_logit = np.column_stack([np.ones(500), marker])
logistic = GeneralizedLinearModel(X_logit, responded, ["intercept", "marker"], family="binomial")
odds_ratio = logistic.ratio_intervals()[1]
print(f"odds ratio per unit of marker: {odds_ratio}")

grid = np.linspace(-3, 3, 200)
fig, ax = plt.subplots()
ax.scatter(marker, responded + rng.uniform(-0.03, 0.03, 500), s=6, color=plots.PALETTE["grey"], alpha=0.5)
ax.plot(grid, FAMILIES["binomial"]["inverse"](logistic.coef[0] + logistic.coef[1] * grid),
        color=plots.PALETTE["blue"], linewidth=2)
ax.set_xlabel("marker")
ax.set_ylabel("probability of responding")
ax.set_title("Logistic fit: probabilities stay between 0 and 1")
course.show(fig, "logistic")

# %% [markdown]
# **What you see.** Each grey dot is a patient (responders at 1,
# non-responders at 0, jittered); the S-curve is the fitted probability. The
# odds ratio is about 3.3 per unit of marker: each unit multiplies the *odds*
# of responding by 3.3, not the probability. Odds ratios and risk ratios agree
# only when the outcome is rare (Example 2; Zhang and Yu 1998). Odds ratios
# have a second surprise: adding a [covariate](../../../docs/terms/covariate.md) changes them even when that
# covariate is unrelated to the marker (they are "non-collapsible"), so a
# shift in an odds ratio is not by itself a sign of [confounding](../../../docs/terms/confounder.md) (Greenland et
# al. 1999; Norton and Dowd 2018).
#
# **When a predictor separates the outcomes perfectly**, for instance every
# patient with a marker above 0 responded and none below, the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md)
# keeps rising as the coefficient grows: there is no finite estimate. Our
# loop shows it, as the coefficient climbs at every step:

# %%
separated = (marker > 0).astype(float)
runaway = GeneralizedLinearModel(X_logit, separated, ["intercept", "marker"], family="binomial", max_steps=12)
print("marker coefficient after each step:", np.round(np.array(runaway.history)[:, 1], 1))
print(f"its standard error: {runaway.se[1]:.3g}")

# %% [markdown]
# **What you see.** The coefficient grows by about half with every step and
# never settles; its "standard error" (about 140) is meaningless. Firth's penalised likelihood
# (eq. (13.7)) fixes this by adding a term that pulls the estimate back to
# a finite value:
#
# $$\ell^{*}(\boldsymbol\beta) = \ell(\boldsymbol\beta) + \tfrac12\log\big|\mathcal{I}(\boldsymbol\beta)\big|$$
#
# where $\ell$ is the log-likelihood and $\mathcal I$ the Fisher information
# (Topic 4). Separation is common with small samples and strong markers; Firth
# regression (R package `logistf`) is the usual remedy (Firth 1993; Heinze and
# Schemper 2002).

# %% [markdown]
# ### Example 2: Odds ratio versus risk ratio
#
# **Goal.** At a baseline risk of 40%, compute the risk after
# multiplying the odds by 2, and the resulting risk ratio.

# %%
p0 = 0.4
odds0 = p0 / (1 - p0)
odds1 = odds0 * 2
p1 = odds1 / (1 + odds1)
print(f"new risk {p1:.3f};  risk ratio {p1 / p0:.2f}")

# %% [markdown]
# **What you see.** A new risk of 0.571 and a risk ratio of 1.43: an
# odds ratio of 2 is not a doubling of risk.
#
# **Why.** Odds and probabilities agree only for rare outcomes: at
# a baseline risk of 1%, doubling the odds gives a risk of 1.98%, almost a
# doubling. At 40% it is far from one.

# %% [markdown]
# ## 4. Counts per exposure: offsets
#
# A count depends on how hard you looked: reads on sequencing depth, events
# on follow-up time. To compare **rates**, add the log of the exposure
# $t_i$ to the linear predictor with its coefficient fixed at 1 (eq. (13.8)):
#
# $$\log\mathbb{E}[Y_i] = \log t_i + \mathbf{x}_i^\top\boldsymbol\beta$$
#
# so that $\log(\mathbb{E}[Y_i]/t_i) = \mathbf x_i^\top\boldsymbol\beta$: the
# coefficients act on the rate. Two groups with the *same* rate, but group B
# sequenced about twice as deeply:

# %%
group_b = np.repeat([0.0, 1.0], 50)
depth = np.where(group_b == 1, 2.0, 1.0) * rng.uniform(0.8, 1.2, 100)
reads = rng.poisson(20 * depth)
X_groups = np.column_stack([np.ones(100), group_b])
without_offset = GeneralizedLinearModel(X_groups, reads, ["intercept", "B vs A"])
with_offset = GeneralizedLinearModel(X_groups, reads, ["intercept", "B vs A"], offset=np.log(depth))
for label, fit in [("no offset", without_offset), ("offset log(depth)", with_offset)]:
    print(f"{label:>18}: rate ratio B/A {fit.ratio_intervals()[1]}, p = {fit.table()['p'].iloc[1]:.2g}")

fig, ax = plt.subplots(figsize=(6, 3.8))
for value, label, colour in [(0, "A", "blue"), (1, "B", "red")]:
    rows = group_b == value
    ax.scatter(depth[rows], reads[rows], s=15, color=plots.PALETTE[colour], label=f"group {label}")
span = np.array([0.7, 2.5])
ax.plot(span, 20 * span, color="black", linestyle="--", label="the same rate for both groups")
ax.set_xlabel("sequencing depth")
ax.set_ylabel("count")
ax.set_title("B has more reads, not a higher rate")
ax.legend(fontsize=8)
course.show(fig, "offset")

# %% [markdown]
# **What you see.** Without the offset B looks twice as high, with a tiny
# [p-value](../../../docs/terms/p-value.md), purely from sequencing depth. With the offset the rate ratio is
# about 1. Both groups lie on the same line of counts against depth. Never
# divide counts by depth yourself before a count model: the offset keeps
# the counting noise right.

# %% [markdown]
# ## 5. Overdispersion and the negative binomial
#
# Real biological counts vary more than the Poisson allows, because
# samples differ (F3). The Pearson statistic measures by how much
# (eq. (13.9)):
#
# $$\hat\varphi = \frac{1}{n-p}\sum_{i=1}^{n}\frac{(y_i-\hat\mu_i)^2}{V(\hat\mu_i)}$$
#
# where $\hat\mu_i$ is the fitted mean and $V$ the family's variance
# function: about 1 if the family is right. Five hundred small experiments
# with **no** group effect, two groups of 10 samples, counts with
# negative-binomial noise ($\phi = 0.5$): how often does each model find a
# "significant" difference?

# %%
false_positives = {"Poisson": 0, "quasi-Poisson": 0, "negative binomial": 0}
dispersions = []
X_null = np.column_stack([np.ones(20), np.repeat([0.0, 1.0], 10)])
for _ in range(500):
    y_null = simulate.negative_binomial_counts(np.full(20, 100.0), 0.5, rng)
    poisson_null = GeneralizedLinearModel(X_null, y_null, ["intercept", "group"])
    nb_null = GeneralizedLinearModel(X_null, y_null, ["intercept", "group"], dispersion=0.5)
    dispersions.append(poisson_null.pearson_dispersion)
    false_positives["Poisson"] += poisson_null.table()["p"].iloc[1] < 0.05
    z_quasi = poisson_null.coef[1] / (poisson_null.se[1] * np.sqrt(poisson_null.pearson_dispersion))
    false_positives["quasi-Poisson"] += 2 * stats.norm.sf(abs(z_quasi)) < 0.05
    false_positives["negative binomial"] += nb_null.table()["p"].iloc[1] < 0.05
course.show_table(pd.DataFrame({"model": list(false_positives), "false positive rate": np.array(list(false_positives.values())) / 500}))

fig, ax = plt.subplots(figsize=(6, 3.4))
ax.hist(dispersions, bins=40, color=plots.PALETTE["orange"])
ax.axvline(1, color="black", linestyle="--", label="expected if the Poisson were right")
ax.set_xlabel("Pearson dispersion of the Poisson fit")
ax.set_ylabel("simulated experiments")
ax.set_title("Counts vary far more than the Poisson allows")
ax.legend(fontsize=8)
course.show(fig, "overdispersion")

# %% [markdown]
# **What you see.** The Pearson dispersion of the Poisson fit is about 50, not
# 1: with a mean of 100, $\phi = 0.5$ adds $0.5 \times 100^2 = 5{,}000$ to a
# Poisson variance of 100. The Poisson model therefore understates every
# variance about fiftyfold, its standard errors about $\sqrt{50} \approx 7$
# times, and calls most null experiments significant. Two repairs work.
# **Quasi-Poisson** keeps the Poisson fit and multiplies every standard error
# by $\sqrt{\hat\varphi}$. The **negative binomial**, with the right $\phi$,
# is a real likelihood whose variance grows like the data's. Both hold the
# false positive rate near 5%. In practice $\phi$ is estimated from the data,
# gene by gene with [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md) (Love et al. 2014; Module 20).
#
# Some count data also have *more zeros* than even the negative binomial
# expects, because a separate process switches some samples off. A
# [zero-inflated](../../../docs/terms/zero-inflation.md) model mixes a spike of extra zeros (share $\pi$) with the
# count distribution (eq. (13.10)):
#
# $$\Pr(Y=0) = \pi + (1-\pi)f(0;\mu), \qquad \Pr(Y=y) = (1-\pi)f(y;\mu),\ y>0$$
#
# where $f$ is the Poisson or negative binomial. For [UMI](../../../docs/terms/umi.md) single-cell data the
# negative binomial alone usually explains the zeros (Townes et al. 2019;
# Topic 42), so check before reaching for it.

# %% [markdown]
# ## 6. Testing a term, and the deviance
#
# Is the marker of section 3 related to the response at all? Three
# standard tests answer the same question, $H_0: \boldsymbol\beta_S = \mathbf 0$,
# by looking at the log-likelihood curve in three places (eq. (13.11)):
#
# $$\text{Wald: } \hat{\boldsymbol\beta}_S^\top\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}_S)^{-1}\hat{\boldsymbol\beta}_S, \quad \text{LRT: } 2\big(\ell_1 - \ell_0\big), \quad \text{Score: } U(\boldsymbol\beta_0)^\top\mathcal{I}^{-1}U(\boldsymbol\beta_0)$$
#
# where $S$ is the set of coefficients tested, $\ell_1$ and $\ell_0$ the
# maximised log-likelihoods with and without them, $U$ the score (the slope
# of the log-likelihood) and $\mathcal I$ the information (Module 04), both
# at the null fit $\boldsymbol\beta_0$. **Wald** asks how far the estimate
# is from 0 in standard errors, the **likelihood-ratio test** (LRT) how much
# higher the log-likelihood climbs, and the **score** test how steep the
# log-likelihood is at the null. All three are about $\chi^2$ with $|S|$
# [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) when the null is true. For logistic regression the
# score is $\mathbf X^\top(\mathbf y - \boldsymbol\mu_0)$ and the information
# $\mathbf X^\top\mathbf W_0\mathbf X$, with the weights $\mu_0(1 - \mu_0)$ of
# the null fit. The
# **deviance** measures how far a model falls short of a perfect fit
# (eq. (13.12)):
#
# $$D = 2\big(\ell_{\text{saturated}} - \ell_{\text{model}}\big)$$
#
# where the saturated model has one parameter per observation and fits
# every $y_i$ exactly. It plays the role of the [residual](../../../docs/terms/residual.md) sum of squares, and
# the drop in deviance between nested models is the LRT.

# %%
intercept_only = GeneralizedLinearModel(np.ones((500, 1)), responded, ["intercept"], family="binomial")
wald = (logistic.coef[1] / logistic.se[1]) ** 2
lrt = 2 * (logistic.loglik - intercept_only.loglik)
mu0 = intercept_only.fitted
score = X_logit.T @ (responded - mu0)
information = X_logit.T @ ((mu0 * (1 - mu0))[:, None] * X_logit)
score_test = score @ np.linalg.solve(information, score)
print(f"Wald {wald:.2f}, LRT {lrt:.2f}, score {score_test:.2f} (chi-square, 1 df each)")
print(f"deviance: intercept only {intercept_only.deviance:.1f}, with marker {logistic.deviance:.1f}; "
      f"drop = {intercept_only.deviance - logistic.deviance:.2f} = the LRT")

fig, ax = plt.subplots(figsize=(6, 3))
plots.interval_plot(ax, [poisson_fit.ratio_intervals()[1], without_offset.ratio_intervals()[1], with_offset.ratio_intervals()[1],
                         logistic.ratio_intervals()[1]],
                    labels=["dose (rate ratio)", "B vs A, no offset (rate ratio)", "B vs A, offset (rate ratio)",
                            "marker (odds ratio)"], reference=1,
                    title="Ratios with 95% intervals, on a log scale")
ax.set_xscale("log")
ax.minorticks_off()
ax.set_xticks([0.5, 1, 2, 4], labels=["0.5", "1", "2", "4"])
ax.set_xlabel("ratio (1 = no effect)")
course.show(fig, "ratio_forest")

# %% [markdown]
# **What you see.** All three reject the null overwhelmingly, but their sizes
# differ: Wald 82, score 100, LRT 112. For a strong effect like this one (odds
# ratio 3.3) the Wald test understates the evidence, because the standard
# error grows with the effect; near separation it can lose [power](../../../docs/terms/power.md) entirely (the
# Hauck-Donner effect; Hauck and Donner 1977). For small effects the three
# nearly coincide; when they disagree, trust the LRT. The drop in deviance
# from adding the marker is exactly the LRT statistic. The forest plot gathers
# the module's ratios: on a log scale an effect and its inverse (2 and 0.5)
# sit the same distance from 1, which is why ratios are always plotted that
# way. The offset model's interval sits on 1, the others well away from it.

# %% [markdown]
# ### Example 3: Does the offset matter for a real difference?
#
# **Goal.** Make group B's true rate 1.5 times A's (`20 * 1.5` per unit
# depth), keep B's deeper sequencing, and fit the model with the offset.

# %%
rate = np.where(group_b == 1, 20 * 1.5, 20)
reads_real = rng.poisson(rate * depth)
fit_real = GeneralizedLinearModel(X_groups, reads_real, ["intercept", "B vs A"], offset=np.log(depth))
print("rate ratio B/A:", fit_real.ratio_intervals()[1])

# %% [markdown]
# **What you see.** A rate ratio near the true 1.5 (sampling noise
# moves it a little), with an interval that excludes 1.
#
# **Why.** With the offset the model compares counts per unit of
# depth, so it recovers the true 1.5. Without it, it would report about 3
# (1.5 for the rate times 2 for the depth).

# %% [markdown]
# ## What to take away
#
# 1. A GLM = a family (a variance function) + a linear predictor + a link.
# 2. It is fitted by repeated weighted least squares (IRLS).
# 3. In logistic regression $e^\beta$ is an odds ratio, not a risk ratio;
#    perfect separation needs Firth's penalty.
# 4. Use an offset for exposure (depth, time); never divide counts yourself.
# 5. Check overdispersion; biological counts need the negative binomial.
# 6. Prefer the likelihood-ratio test; the deviance is the GLM's residual
#    sum of squares.
#
# ## Sources
#
# - Firth D (1993). Bias reduction of maximum likelihood estimates. *Biometrika* 80(1):27-38. [doi](https://doi.org/10.1093/biomet/80.1.27)
# - Greenland S, Pearl J, Robins JM (1999). Confounding and collapsibility in causal inference. *Statistical Science* 14(1):29-46. [doi](https://doi.org/10.1214/ss/1009211805)
# - Hauck WW, Donner A (1977). Wald's test as applied to hypotheses in logit analysis. *Journal of the American Statistical Association* 72(360a):851-853. [doi](https://doi.org/10.1080/01621459.1977.10479969)
# - Heinze G, Schemper M (2002). A solution to the problem of separation in logistic regression. *Statistics in Medicine* 21(16):2409-2419. [doi](https://doi.org/10.1002/sim.1047)
# - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
# - Nelder JA, Wedderburn RWM (1972). Generalized linear models. *Journal of the Royal Statistical Society A* 135(3):370-384. [doi](https://doi.org/10.2307/2344614)
# - Norton EC, Dowd BE (2018). Log odds and the interpretation of logit models. *Health Services Research* 53(2):859-878. [doi](https://doi.org/10.1111/1475-6773.12712)
# - Townes FW, Hicks SC, Aryee MJ, Irizarry RA (2019). Feature selection and dimension reduction for single-cell RNA-Seq based on a multinomial model. *Genome Biology* 20:295. [doi](https://doi.org/10.1186/s13059-019-1861-6)
# - Zhang J, Yu KF (1998). What's the relative risk? A method of correcting the odds ratio in cohort studies of common outcomes. *JAMA* 280(19):1690-1691. [doi](https://doi.org/10.1001/jama.280.19.1690)
#
# **Next:** [Module 48 Choosing a model, and ordered outcomes](48_model_selection_and_ordinal.ipynb).
