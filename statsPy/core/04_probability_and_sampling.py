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
# # Module 04: Probability models and sampling distributions
#
# **Curriculum link:** `stats.md` -> Topic 4, equations (4.1)-(4.12)
# ([Topic 4](../../../stats.md#topic-4-probability-models-and-sampling-distributions))
# **Assumes:** `F2`-`F4`, `03`.
#
# **Next:** [Module 05 Estimation and intervals](05_estimation_and_intervals.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [variance](../../../glossary.md#variance) algebra and why pairing works, eqs. (4.1)-(4.3) | correlated random numbers |
# | the law of total variance, eq. (4.4) | group means and variances |
# | how fast the [CLT](../../../glossary.md#central-limit-theorem) works, eqs. (4.5)-(4.6) | |
# | [NB](../../../glossary.md#negative-binomial-distribution) as a gamma-Poisson mixture, eqs. (4.7)-(4.9) | `rng.gamma`, `rng.poisson` |
# | [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood), score, Fisher information, eqs. (4.10)-(4.11) | maximising a function numerically |
# | the +1 in [permutation](../../../glossary.md#permutation-test) [p-values](../../../glossary.md#p-value), eq. (4.12) | |
#
# **Where this fits.** Exploratory plots (Module 03) showed [skewed](../../../glossary.md#skewness) values and
# counts whose variance grows with the mean. This module gives the probability
# models behind them ([binomial](../../../glossary.md#binomial-distribution), [Poisson](../../../glossary.md#poisson-distribution), negative binomial, normal) and the
# idea of sampling, the bridge to estimation in Module 05.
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
from scipy.optimize import minimize_scalar

OUT = setup("04_probability_and_sampling")
rng = np.random.default_rng(4)

# %% [markdown]
# ## 1. Variance algebra: why pairing works
#
# (eqs. (4.1)-(4.3)):
#
# $$\operatorname{Var}(aX + bY) = a^2\operatorname{Var}(X) + b^2\operatorname{Var}(Y) + 2ab\operatorname{Cov}(X,Y), \qquad \operatorname{Var}(Y_{\text{post}} - Y_{\text{pre}}) = 2\sigma^2(1 - r)$$
#
# where $a, b$ are constants, and in the second formula each mouse is measured
# before and after with SD $\sigma$ each time and [correlation](../../../glossary.md#correlation) $r$ between its two
# measurements. Taking $a = 1$, $b = -1$ gives the variance of a difference.
#
# **What this cell does.** Simulates 100,000 mice measured twice with $\sigma = 2$
# and a within-mouse correlation $r$ (by giving each mouse a stable level plus
# noise), and compares the variance of the difference with $2\sigma^2(1-r)$ for
# several $r$. **Output:** a table and a figure.

# %%
rows = []
for r in [0.0, 0.3, 0.6, 0.9]:
    level = rng.normal(0, np.sqrt(r) * 2, 100_000)                  # shared mouse level
    pre = level + rng.normal(0, np.sqrt(1 - r) * 2, 100_000)
    post = level + rng.normal(0, np.sqrt(1 - r) * 2, 100_000)
    rows.append({"r": r, "observed corr": np.corrcoef(pre, post)[0, 1],
                 "Var(post - pre)": np.var(post - pre), "2 sigma^2 (1 - r)": 2 * 4 * (1 - r)})
pairing = pd.DataFrame(rows)
show_table(pairing)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(pairing["r"], pairing["Var(post - pre)"], "o", color=COLORS["red"], ms=9, label="simulated")
rr = np.linspace(0, 1, 50); ax.plot(rr, 8 * (1 - rr), color=COLORS["blue"], label="2 sigma^2 (1 - r)")
ax.axhline(8, color=COLORS["grey"], ls="--", label="two independent groups")
ax.set_xlabel("within-mouse correlation r"); ax.set_ylabel("variance of the difference"); ax.legend()
ax.set_title("Pairing removes the shared mouse level")
show(fig, "pairing")

# %% [markdown]
# **What you see.** At $r = 0.9$ the difference has one fifth the variance of a
# comparison between independent groups: pairing cancels the part of the
# variation each mouse carries into both measurements.
#
# ## 2. The law of total variance
#
# (eq. (4.4)):
#
# $$\operatorname{Var}(Y) = \underbrace{\mathbb{E}\big[\operatorname{Var}(Y \mid Z)\big]}_{\text{within-group}} + \underbrace{\operatorname{Var}\big(\mathbb{E}[Y \mid Z]\big)}_{\text{between-group}}$$
#
# where $Z$ is a grouping (donor), $\operatorname{Var}(Y \mid Z)$ the variance
# inside one group and $\mathbb{E}[Y \mid Z]$ the group mean.
#
# **What this cell does.** 50 donors x 400 cells with between-donor SD 1.5 and
# within SD 1; it computes both parts and their sum. **Output:** a table and a
# figure of the donor means and spreads.

# %%
don = rng.normal(0, 1.5, 50)
cells = don[:, None] + rng.normal(0, 1, (50, 400))
within, between = cells.var(axis=1).mean(), cells.mean(axis=1).var()
show_table(pd.DataFrame({"part": ["within-donor E[Var(Y|Z)]", "between-donor Var(E[Y|Z])", "sum", "total Var(Y)"],
                         "value": [within, between, within + between, cells.var()]}))
fig, ax = plt.subplots()
o = np.argsort(cells.mean(1))
ax.errorbar(range(50), cells.mean(1)[o], yerr=cells.std(1)[o], fmt="o", color=COLORS["blue"], ms=3, alpha=0.7)
ax.set_xlabel("donor (sorted by mean)"); ax.set_ylabel("cell values: mean +/- SD")
ax.set_title("Between-donor spread (dots) + within-donor spread (bars)")
show(fig, "total_variance")

# %% [markdown]
# **What you see.** Within about 1, between about 2.25, sum about 3.25 = total.
# Every variance component in a [mixed model](../../../glossary.md#mixed-model) (Topic 14) and the NB variance below
# is this identity.
#
# ## 3. How fast does the CLT work?
#
# (eqs. (4.5)-(4.6)):
#
# $$\sqrt{n}\,\frac{\bar{Y}_n - \mu}{\sigma} \stackrel{d}{\to} \mathcal{N}(0,1), \qquad \sup_t \Big|\Pr\Big(\tfrac{\sqrt n(\bar Y_n - \mu)}{\sigma} \le t\Big) - \Phi(t)\Big| \le \frac{C\,\mathbb{E}|Y - \mu|^3}{\sigma^3\sqrt{n}}$$
#
# where $\Phi$ is the [standard normal](../../../glossary.md#standard-normal-and-z-score) CDF and $C < 0.4748$ (Berry-Esseen): the
# error shrinks like $1/\sqrt n$ and grows with skew.
#
# **What this cell does.** For a mildly and a strongly skewed source it measures
# the largest gap between the CDF of standardised means and $\Phi$ for several
# $n$, and plots it. **Output:** a figure.

# %%
g = np.linspace(-4, 4, 400)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
for name, draw, c in [("exponential (skew 2)", lambda n: rng.exponential(1, (20_000, n)), "blue"),
                      ("log-normal (skew 6)", lambda n: rng.lognormal(0, 1, (20_000, n)), "red")]:
    gaps = []
    for n in [2, 5, 10, 30, 100]:
        m = draw(n).mean(axis=1); z = np.sort((m - m.mean()) / m.std())
        gaps.append(np.max(np.abs(np.arange(1, z.size + 1) / z.size - st.norm.cdf(z))))
    ax.plot([2, 5, 10, 30, 100], gaps, "o-", color=COLORS[c], label=name)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("n averaged"); ax.set_ylabel("largest CDF gap to normal")
ax.set_title("Skewed sources need a larger n"); ax.legend()
show(fig, "berry_esseen")

# %% [markdown]
# **What you see.** Both gaps shrink roughly like $1/\sqrt n$ (a straight line
# on log-log axes), but the [log-normal](../../../glossary.md#log-normal-distribution) line sits well above: low-count genes and
# rare taxa need more data before normal approximations hold.
#
# ## 4. The negative binomial as a gamma-Poisson mixture
#
# (eqs. (4.7)-(4.9)):
#
# $$\Pr(Y = y) = \frac{\lambda^y e^{-\lambda}}{y!}, \qquad Y \mid \Lambda \sim \text{Poisson}(\Lambda),\ \Lambda \sim \text{Gamma}(1/\phi,\ \mu\phi) \ \Rightarrow\ \mathbb{E}[Y] = \mu,\ \operatorname{Var}(Y) = \mu + \phi\mu^2$$
#
# where $\lambda$ is a Poisson rate, $\Lambda$ each sample's own random rate with
# mean $\mu$ and variance $\phi\mu^2$, and $\phi$ the [dispersion](../../../glossary.md#dispersion). The law of total
# variance gives the result in one line:
# $\operatorname{Var}(Y) = \mathbb{E}[\Lambda] + \operatorname{Var}(\Lambda) = \mu + \phi\mu^2$.
#
# **What this cell does.** Simulates the mixture and compares its [histogram](../../../glossary.md#histogram) with
# the NB formula and with a Poisson of the same mean. **Output:** a figure.

# %%
mu_, phi_ = 20, 0.3
lam = rng.gamma(1 / phi_, mu_ * phi_, 200_000)
y = rng.poisson(lam)
k = np.arange(0, 80)
fig, ax = plt.subplots()
ax.bar(k, np.bincount(y, minlength=200)[:80] / y.size, color=COLORS["grey"], alpha=0.6, label="gamma-Poisson simulation")
ax.plot(k, st.nbinom.pmf(k, 1 / phi_, 1 / (1 + phi_ * mu_)), color=COLORS["red"], lw=2, label="NB formula (4.8)")
ax.plot(k, st.poisson.pmf(k, mu_), color=COLORS["blue"], lw=2, ls="--", label="Poisson, same mean")
ax.set_xlabel("count"); ax.set_ylabel("probability"); ax.legend()
ax.set_title(f"variance: simulated {y.var():.0f}, formula {mu_ + phi_ * mu_ ** 2:.0f}, Poisson {mu_}")
show(fig, "gamma_poisson")

# %% [markdown]
# **What you see.** The simulation matches the NB formula exactly, and is far
# wider than a Poisson of the same mean, with many more zeros.
#
# ## 5. Likelihood and Fisher information give the standard error
#
# (eqs. (4.10)-(4.11)):
#
# $$U(\theta) = \frac{\partial \ell}{\partial\theta}, \qquad \mathcal{I}(\theta) = -\mathbb{E}\!\left[\frac{\partial^2 \ell}{\partial\theta^2}\right], \qquad \widehat{\operatorname{Var}}(\hat\theta) \approx \mathcal{I}(\hat\theta)^{-1}$$
#
# where $\ell(\theta)$ is the log-likelihood (log of the probability of the data
# as a function of the parameter $\theta$), $U$ its slope (zero at the maximum,
# the MLE $\hat\theta$), and $\mathcal I$ its curvature. For a Poisson mean,
# $\hat\lambda = \bar y$ and $\mathcal I(\lambda) = n/\lambda$.
#
# **What this cell does.** For 30 Poisson counts it evaluates $\ell(\lambda)$ on a
# grid, finds the maximum numerically, and compares $1/\sqrt{\mathcal I}$ with
# the SD of $\hat\lambda$ over 5,000 repeat experiments. **Output:** a table and
# a plot of the log-likelihood.
#
# **New code.** `minimize_scalar(f, bounds=(a, b), method="bounded")` finds the minimum of `f`; minimising $-\ell$ maximises $\ell$.

# %%
yp = rng.poisson(4.0, 30)
loglik = lambda lam: np.sum(st.poisson.logpmf(yp, lam))
mle = minimize_scalar(lambda l: -loglik(l), bounds=(0.1, 20), method="bounded").x
se_info = np.sqrt(mle / len(yp))
se_sim = np.std([rng.poisson(4.0, 30).mean() for _ in range(5000)])
show_table(pd.DataFrame({"quantity": ["MLE (numerical)", "sample mean", "SE from Fisher information", "SD over 5000 repeats"],
                         "value": [mle, yp.mean(), se_info, se_sim]}), digits=4)
grid = np.linspace(2, 7, 200)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(grid, [loglik(l) for l in grid], color=COLORS["blue"], lw=2)
ax.axvline(mle, color=COLORS["red"], ls="--", label=f"MLE {mle:.2f}")
ax.axvspan(mle - 1.96 * se_info, mle + 1.96 * se_info, color=COLORS["red"], alpha=0.1, label="MLE +/- 1.96 SE")
ax.set_xlabel("lambda"); ax.set_ylabel("log-likelihood"); ax.legend()
ax.set_title("A sharper peak means more information and a smaller SE")
show(fig, "likelihood")

# %% [markdown]
# **What you see.** The numerical maximum equals $\bar y$, and the
# information-based SE matches the spread over repeat experiments. Every [GLM](../../../glossary.md#generalised-linear-model)
# [standard error](../../../glossary.md#standard-error) in this course comes from this curvature (Topic 13).
#
# ## 6. Permutation p-values and the +1
#
# (eq. (4.12)):
#
# $$\hat{p} = \frac{1 + \sum_{b=1}^{B}\mathbb{1}\{T(\pi_b(\mathbf{y})) \ge T_{\text{obs}}\}}{B + 1}$$
#
# where $B$ is the number of random permutations $\pi_b$ of the labels, $T$ the
# [test statistic](../../../glossary.md#test-statistic) and $T_{\text{obs}}$ its observed value. The +1 counts the
# observed arrangement itself as one of the permutations; without it $\hat p$
# can be 0, which is impossible for a valid p-value.
#
# **What this cell does.** Under the null, computes permutation p-values with
# and without the +1 ($B = 99$) for 2,000 datasets, and checks $P(p \le 0.05)$.

# %%
with_1 = without = 0
for _ in range(2000):
    a_, b_ = rng.normal(0, 1, 8), rng.normal(0, 1, 8)
    pool = np.r_[a_, b_]; obs = abs(b_.mean() - a_.mean())
    cnt = sum(abs((q := rng.permutation(pool))[8:].mean() - q[:8].mean()) >= obs for _ in range(99))
    with_1 += (1 + cnt) / 100 <= 0.05; without += cnt / 99 <= 0.05
show_table(pd.DataFrame({"formula": ["(1 + count) / (B + 1)", "count / B"],
                         "P(p <= 0.05) under the null": [with_1 / 2000, without / 2000]}))

# %% [markdown]
# **What you see.** With the +1 the error rate is at or below 5%; without it,
# slightly above: the naive formula is anti-conservative.
#
# %% [markdown]
# **What this cell does.** Draws the false positive rate of each formula under
# the null, with the 5% target. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(5.5, 3.2))
ax.bar(["(1 + count) / (B + 1)", "count / B"], [with_1 / 2000, without / 2000], color=[COLORS["blue"], COLORS["red"]])
ax.axhline(0.05, ls="--", color="black"); ax.set_ylabel("P(p <= 0.05) with no effect"); ax.set_title("The +1 keeps the test valid")
show(fig, "plus_one")

# %% [markdown]
# **What you see.** Without the +1 the permutation p-value can be exactly 0
# and rejects more often than 5% when nothing is going on; with it the rate
# stays at or below 0.05.
#
# # Problems
#
# ## Problem 1: How much does pairing buy?
#
# **Your task.** With $\sigma = 2$ and $n = 10$ mice, compute the SE of the
# treatment effect for two independent groups of 10 ($\sqrt{2\sigma^2/10}$) and
# for 10 paired mice ($\sqrt{2\sigma^2(1-r)/10}$) at $r = 0.7$.
#
# **What you should see.** 0.89 vs 0.49: pairing needs about 30% of the mice for
# the same precision (Topic 9, eq. (9.5)).

# %%
with exercise():
    sigma, n, r = 2.0, 10, 0.7
    se_indep = np.sqrt(2 * sigma ** 2 / n)
    se_paired = np.sqrt(2 * sigma ** 2 * (1 - ___) / ___)
    print(f"independent groups: SE {se_indep:.2f};  paired: SE {se_paired:.2f};  ratio of variances {(se_paired / se_indep) ** 2:.2f}")
## SOLUTION (uncomment to check)
# sigma, n, r = 2.0, 10, 0.7
# se_indep = np.sqrt(2 * sigma ** 2 / n)
# se_paired = np.sqrt(2 * sigma ** 2 * (1 - r) / n)
# print(f"independent groups: SE {se_indep:.2f};  paired: SE {se_paired:.2f};  ratio of variances {(se_paired / se_indep) ** 2:.2f}")

# %% [markdown]
# **Explanation.** The variance ratio is $1 - r = 0.3$. The same logic is why
# blocking by donor or batch is so powerful.
#
# ## Problem 2: Fisher information for a proportion
#
# For a binomial proportion $\hat\pi = k/n$, $\mathcal I(\pi) = n / [\pi(1-\pi)]$.
#
# **Your task.** For $n = 50$ and $\pi = 0.2$, compute the information SE and
# compare with the SD of $\hat\pi$ over 20,000 simulated experiments.
#
# **What you should see.** Both about 0.057.

# %%
with exercise():
    n, p = 50, 0.2
    se_info = np.sqrt(p * (1 - p) / ___)
    se_sim = np.std(rng.binomial(n, p, 20_000) / ___)
    print(f"information SE {se_info:.4f};  simulated SD {se_sim:.4f}")
## SOLUTION (uncomment to check)
# n, p = 50, 0.2
# se_info = np.sqrt(p * (1 - p) / n)
# se_sim = np.std(rng.binomial(n, p, 20_000) / n)
# print(f"information SE {se_info:.4f};  simulated SD {se_sim:.4f}")

# %% [markdown]
# **Explanation.** $1/\sqrt{\mathcal I}$ is the SE the logistic-regression and
# Wald machinery uses (Topic 13).
#
# ## What to take away
#
# 1. $\operatorname{Var}(\text{difference}) = 2\sigma^2(1 - r)$: pairing and
#    blocking cancel shared variation.
# 2. Total variance = within + between (eq. (4.4)): the backbone of mixed
#    models and the NB.
# 3. The CLT's error shrinks like $1/\sqrt n$ and grows with skew.
# 4. NB = Poisson with a gamma-distributed rate: $\mu + \phi\mu^2$.
# 5. The curvature of the log-likelihood gives the SE.
# 6. Permutation p-values need the +1.
#
# **Next:** [Module 05](05_estimation_and_intervals.ipynb).
