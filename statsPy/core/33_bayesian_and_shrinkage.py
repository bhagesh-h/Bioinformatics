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
# # Module 33: Bayesian reasoning and hierarchical shrinkage
#
# **Curriculum link:** `stats.md` -> Topic 33, equations (33.1)-(33.7a)
# ([Topic 33](../../../stats.md#topic-33-bayesian-reasoning-and-hierarchical-shrinkage))
# **Assumes:** `05`, `14`.
#
# **Next:** [Module 34 Diagnostics and reproducibility](34_diagnostics_and_reproducibility.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [Bayes' theorem](../../../glossary.md#bayes-theorem) for parameters: prior x [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood), eq. (33.1) | evaluating densities on a grid |
# | conjugate updates: [beta-binomial](../../../glossary.md#beta-binomial-distribution) and normal-normal, eq. (33.2)-(33.3) | `scipy.stats.beta` |
# | [shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes): James-Stein, eq. (33.5); a moderated [t-test](../../../glossary.md#t-test), eq. (20.6) | vectorised gene-wise statistics |
# | [posterior](../../../glossary.md#prior-and-posterior) predictive checks, eq. (33.6) | simulating replicated data |
# | [MCMC](../../../glossary.md#markov-chain-monte-carlo-mcmc) and $\hat R$, eq. (33.7a) | writing a Metropolis sampler |
# | [Bayes factors](../../../glossary.md#bayes-factor) and their prior sensitivity, eq. (33.7) | |
#
# The story: a Bayesian analysis turns a prior belief and the data into a
# posterior belief. With thousands of genes, the "prior" can be estimated from
# the genes themselves, and pulling noisy estimates towards it (shrinkage) is
# provably better.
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

OUT = setup("33_bayesian_and_shrinkage")
rng = np.random.default_rng(33)

# %% [markdown]
# ## 1. Prior x likelihood = posterior
#
# Bayes' theorem for a parameter $\theta$ and data $y$ (eq. (33.1)):
#
# $$p(\theta\mid y) = \frac{p(y\mid\theta)\,p(\theta)}{p(y)} \ \propto\ L(\theta;y)\,p(\theta)$$
#
# where $p(\theta)$ is the **prior** (belief before the data), $L(\theta; y)$
# the likelihood, $p(\theta\mid y)$ the **posterior** and $p(y)$ a constant.
# For a proportion with a beta prior and [binomial](../../../glossary.md#binomial-distribution) data (eq. (33.2)):
#
# $$\theta\sim\mathrm{Beta}(a,b),\ y\sim\mathrm{Bin}(n,\theta) \Rightarrow \theta\mid y \sim \mathrm{Beta}(a+y,\ b+n-y)$$
#
# where $n$ is the number of trials and $y$ the successes: the prior counts as
# $a + b$ pseudo-observations.
#
# **What this cell does.** A [CpG](../../../glossary.md#cpg) has $y = 14$ methylated reads out of $n = 20$.
# Compares a flat prior Beta(1, 1) with an informative Beta(20, 20) (40
# pseudo-reads centred on 0.5): draws prior, likelihood and posterior, and
# prints the 95% **[credible interval](../../../glossary.md#credible-interval)** (the central 95% of the posterior).
# **Output:** a figure and two intervals.

# %%
y, n = 14, 20
theta = np.linspace(0.001, 0.999, 500)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
for ax, (a, b) in zip(axs, [(1, 1), (20, 20)]):
    lik = st.binom.pmf(y, n, theta); lik = lik / np.trapezoid(lik, theta)     # scaled to area 1 for display
    ax.plot(theta, st.beta.pdf(theta, a, b), color=COLORS["grey"], ls="--", label=f"prior Beta({a}, {b})")
    ax.plot(theta, lik, color=COLORS["orange"], label="likelihood (scaled)")
    ax.plot(theta, st.beta.pdf(theta, a + y, b + n - y), color=COLORS["blue"], lw=2, label=f"posterior Beta({a + y}, {b + n - y})")
    lo, hi = st.beta.ppf([0.025, 0.975], a + y, b + n - y)
    ax.axvspan(lo, hi, color=COLORS["blue"], alpha=0.1)
    ax.set_title(f"95% credible interval {lo:.2f} to {hi:.2f}"); ax.set_xlabel("methylation proportion theta")
    ax.legend(fontsize=8, loc="upper left")
axs[0].set_ylabel("density")
show(fig, "prior_posterior")

# %% [markdown]
# **What you see.** With a flat prior the posterior follows the likelihood
# (peak near 14/20 = 0.7). The informative prior pulls it towards 0.5 and
# narrows it: 40 pseudo-reads outweigh 20 real ones. The credible interval is a
# direct probability statement: "given the data and prior, $\theta$ is in this
# range with probability 0.95".
#
# ## 2. Normal-normal: the shrinkage weight
#
# With $y\mid\theta\sim\mathcal N(\theta,\sigma^2)$ and prior
# $\theta\sim\mathcal N(\mu_0,\tau^2)$ (eq. (33.3)):
#
# $$\theta\mid y \sim \mathcal{N}\big(\lambda y + (1-\lambda)\mu_0,\ \lambda\sigma^2\big),\qquad \lambda = \frac{\tau^2}{\tau^2+\sigma^2}$$
#
# where $\sigma^2$ is the noise [variance](../../../glossary.md#variance), $\mu_0$ and $\tau^2$ the prior mean and
# variance, and $\lambda$ the weight on the data.
#
# **What this cell does.** For an observation $y = 2$ and prior
# $\mathcal N(0, 1)$, plots the posterior mean for noise variances from tiny to
# huge. **Output:** a figure.

# %%
sig2 = np.logspace(-2, 2, 100); lam = 1 / (1 + sig2)            # tau^2 = 1
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.plot(sig2, lam * 2, color=COLORS["blue"], lw=2, label="posterior mean = lambda y + (1 - lambda) mu0")
ax.axhline(2, ls="--", color=COLORS["orange"], label="observation y = 2"); ax.axhline(0, ls="--", color=COLORS["grey"], label="prior mean mu0 = 0")
ax.set_xscale("log"); ax.set_xlabel("noise variance sigma^2 (prior variance tau^2 = 1)"); ax.set_ylabel("estimate of theta")
ax.set_title("Noisy data are pulled towards the prior"); ax.legend(fontsize=8)
show(fig, "shrinkage_weight")

# %% [markdown]
# **What you see.** Precise data ($\sigma^2 \ll \tau^2$) keep their value; noisy
# data are pulled almost all the way to the prior mean.
#
# ## 3. James-Stein: shrinkage beats the raw estimates
#
# For $G \ge 3$ means observed once each with noise $\sigma^2$, the James-Stein
# [estimator](../../../glossary.md#estimator) (eq. (33.5))
#
# $$\hat\theta^{\mathrm{JS}} = \left(1 - \frac{(G-2)\sigma^2}{\|\mathbf y\|^2}\right)\mathbf y$$
#
# where $\mathbf y$ is the vector of observations and
# $\|\mathbf y\|^2 = \sum_g y_g^2$, has lower total squared error than
# $\mathbf y$ itself, whatever the true means are.
#
# **What this cell does.** Simulates $G = 50$ true effects and one noisy
# observation of each ($\sigma = 1$); shows raw and shrunken estimates against
# the truth, then repeats 500 times to compare total squared errors.
# **Output:** a two-panel figure.

# %%
G = 50
def js(y, s2=1.0):
    return (1 - (len(y) - 2) * s2 / np.sum(y ** 2)) * y
th = rng.normal(0, 1, G); yobs = th + rng.normal(0, 1, G)
sse = np.array([[np.sum((yy - t) ** 2), np.sum((js(yy) - t) ** 2)]
                for t in [rng.normal(0, 1, G) for _ in range(500)] for yy in [t + rng.normal(0, 1, G)]])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
order = np.argsort(th)
ax1.scatter(th[order], yobs[order], color=COLORS["red"], s=18, label="raw y")
ax1.scatter(th[order], js(yobs)[order], color=COLORS["blue"], s=18, label="James-Stein")
ax1.vlines(th[order], yobs[order], js(yobs)[order], color=COLORS["grey"], lw=0.6)
ax1.plot([-3, 3], [-3, 3], "k--", lw=0.8); ax1.set_xlabel("true theta"); ax1.set_ylabel("estimate")
ax1.set_title("Extreme raw values are pulled in"); ax1.legend(fontsize=8)
ax2.hist(sse[:, 0], 30, alpha=0.6, color=COLORS["red"], label=f"raw, mean {sse[:, 0].mean():.1f}")
ax2.hist(sse[:, 1], 30, alpha=0.6, color=COLORS["blue"], label=f"James-Stein, mean {sse[:, 1].mean():.1f}")
ax2.set_xlabel("total squared error over 50 means"); ax2.set_ylabel("simulations"); ax2.legend(fontsize=8)
ax2.set_title("Shrinkage wins on average")
show(fig, "james_stein")

# %% [markdown]
# **What you see.** Left: the raw estimates scatter far from the diagonal at the
# extremes; shrinking pulls them back. Right: the total error drops from about
# 50 to about 25. Individual genes can get worse, but the ensemble improves.
#
# ## 4. Empirical Bayes in practice: moderated variances
#
# With 3 replicates per group each gene's variance $s_g^2$ has only $d_g = 4$
# [degrees of freedom](../../../glossary.md#degrees-of-freedom) and is very noisy; genes with tiny $s_g^2$ by chance get
# huge $t$. The moderated variance (eq. (20.6)) shrinks it towards a common
# value:
#
# $$\tilde s_g^2 = \frac{d_0 s_0^2 + d_g s_g^2}{d_0 + d_g}$$
#
# where $s_0^2$ is the prior (typical) variance and $d_0$ the prior's weight in
# degrees of freedom; $\tilde t_g$ then uses $\tilde s_g$ and has $d_0 + d_g$
# degrees of freedom. limma estimates $(d_0, s_0^2)$ from all genes; to keep the
# code short we fix $d_0 = 4$ and take $s_0^2$ as the median $s_g^2$.
#
# **What this cell does.** Simulates 2,000 genes (10% truly changed) with
# gene-specific true variances; computes ordinary and moderated $t$; plots raw
# against moderated variances, and how many truly changed genes are among the
# top $k$ ranked by each statistic. **Output:** a two-panel figure.

# %%
Gn, r_ = 2000, 3
sd_true = np.sqrt(4 * 0.25 / rng.chisquare(4, Gn))            # scaled inverse chi-square variances
de = np.arange(Gn) < 200
g1 = rng.normal(0, sd_true[:, None], (Gn, r_)); g2 = rng.normal(np.where(de, 1.5, 0)[:, None], sd_true[:, None], (Gn, r_))
diff = g2.mean(1) - g1.mean(1)
s2 = (g1.var(1, ddof=1) + g2.var(1, ddof=1)) / 2               # pooled variance, d_g = 4
d0, s02 = 4, np.median(s2)
s2_mod = (d0 * s02 + 4 * s2) / (d0 + 4)                        # (20.6)
t_ord = diff / np.sqrt(s2 * 2 / r_); t_mod = diff / np.sqrt(s2_mod * 2 / r_)
ks_ = np.arange(10, 401, 10)
hits = lambda t: [de[np.argsort(-np.abs(t))[:k]].sum() for k in ks_]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
ax1.scatter(s2, s2_mod, s=5, color=np.where(de, COLORS["red"], COLORS["grey"]))
ax1.plot([1e-3, 10], [1e-3, 10], "k--", lw=0.8); ax1.set_xscale("log"); ax1.set_yscale("log")
ax1.set_xlabel("raw variance s_g^2"); ax1.set_ylabel("moderated variance"); ax1.set_title("Small variances are pulled up")
ax2.plot(ks_, hits(t_ord), color=COLORS["orange"], label="ordinary t"); ax2.plot(ks_, hits(t_mod), color=COLORS["blue"], label="moderated t")
ax2.plot(ks_, np.minimum(ks_, 200), ":", color=COLORS["grey"], label="perfect ranking")
ax2.set_xlabel("top k genes"); ax2.set_ylabel("truly changed genes in top k"); ax2.set_title("Moderation ranks better"); ax2.legend(fontsize=8)
show(fig, "moderated_t")

# %% [markdown]
# **What you see.** Left: points above the diagonal at the far left are genes
# whose variance was underestimated by chance; moderation lifts them. Right:
# more truly changed genes (red) appear among the top-ranked genes with the
# moderated $t$, the reason limma and DESeq2 shrink.
#
# ## 5. Posterior predictive check
#
# Simulate replicated data $\mathbf y^{\text{rep}}$ from the fitted model and
# compare a statistic $T$ with its observed value (eq. (33.6)):
#
# $$p_{\text{post}} = \Pr\big(T(\mathbf y^{\text{rep}}) \ge T(\mathbf y) \mid \mathbf y\big)$$
#
# Values near 0 or 1 mean the model cannot reproduce that feature of the data.
#
# **What this cell does.** Generates 100 counts where 40% are structural zeros
# (a gene off in some cells) and the rest [Poisson](../../../glossary.md#poisson-distribution)(3); fits a Poisson model with
# a Gamma(1, 0.1) prior on the rate $\mu$ (posterior Gamma$(1 + \sum y,\ 0.1 + n)$,
# shape and rate); simulates 2,000 replicated data sets and compares the
# fraction of zeros. **Output:** a figure and $p_{\text{post}}$.

# %%
yc = np.where(rng.uniform(size=100) < 0.4, 0, rng.poisson(3, 100))
mu_post = rng.gamma(1 + yc.sum(), 1 / (0.1 + len(yc)), 2000)   # numpy uses scale = 1 / rate
T_rep = np.array([np.mean(rng.poisson(m, len(yc)) == 0) for m in mu_post])
T_obs = np.mean(yc == 0)
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.hist(T_rep, 25, color=COLORS["blue"], alpha=0.7, label="replicated data (Poisson model)")
ax.axvline(T_obs, color=COLORS["red"], lw=2, label=f"observed {T_obs:.2f}")
ax.set_xlabel("fraction of zeros, T(y)"); ax.set_ylabel("replicates"); ax.legend(fontsize=8)
ax.set_title(f"Posterior predictive p = {np.mean(T_rep >= T_obs):.3f}: the model fails")
show(fig, "ppc_zeros")

# %% [markdown]
# **What you see.** The Poisson model never produces as many zeros as observed
# ($p_{\text{post}} \approx 0$): it needs a [zero-inflation](../../../glossary.md#zero-inflation) or mixture component
# (Topic 42). The check tells you *which* feature of the data the model misses.
#
# ## 6. MCMC: sampling a posterior, and checking it converged
#
# When there is no formula for the posterior we draw samples from it. The
# **Metropolis** algorithm proposes a random step and accepts it with
# probability $\min\{1,\ p(\theta'\mid y)/p(\theta\mid y)\}$. Run several chains
# from different starts; compare within- and between-chain spread (eq. (33.7a)):
#
# $$W = \frac1m\sum_{c=1}^m s_c^2,\quad B = \frac{n}{m-1}\sum_{c=1}^m(\bar\theta_c-\bar\theta)^2,\quad \hat R = \sqrt{\frac{\frac{n-1}{n}W + \frac1n B}{W}}$$
#
# where $m$ is the number of chains, $n$ the draws per chain, $s_c^2$ and
# $\bar\theta_c$ the variance and mean of chain $c$, and $\bar\theta$ the overall
# mean. $\hat R$ near 1 (below 1.01) means the chains agree.
#
# **What this cell does.** Samples the section 1 posterior Beta(15, 7) (on the
# logit scale, where proposals cannot leave (0, 1)) with 4 chains from spread-out
# starts, once with a tiny step (0.02) and once with a sensible step (0.8); plots
# the traces with $\hat R$. **Output:** a two-panel figure.

# %%
def log_post(phi):                       # log density of logit(theta) when theta ~ Beta(15, 7)
    th_ = 1 / (1 + np.exp(-phi)); return 15 * np.log(th_) + 7 * np.log(1 - th_)
def metropolis(step, start, iters=1000):
    phi, lp, out = start, log_post(start), np.empty(iters)
    for t in range(iters):
        prop = phi + rng.normal(0, step); lq = log_post(prop)
        if np.log(rng.uniform()) < lq - lp:      # accept with probability min(1, ratio)
            phi, lp = prop, lq
        out[t] = phi
    return 1 / (1 + np.exp(-out))
def rhat(ch):                            # ch: chains x draws, eq. (33.7a)
    m, n_ = ch.shape
    W = ch.var(1, ddof=1).mean(); B = n_ * ch.mean(1).var(ddof=1)
    return np.sqrt(((n_ - 1) / n_ * W + B / n_) / W)
starts = [-4, -1, 2, 5]
runs = {step: np.array([metropolis(step, s) for s in starts]) for step in (0.02, 0.8)}
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for ax, (step, ch) in zip(axs, runs.items()):
    for c, col in zip(ch, ["blue", "red", "green", "orange"]):
        ax.plot(c, color=COLORS[col], lw=0.7)
    ax.axhline(15 / 22, ls="--", color="black"); ax.set_xlabel("iteration")
    ax.set_title(f"step {step}: R-hat = {rhat(ch):.2f}")
axs[0].set_ylabel("theta")
show(fig, "mcmc_traces")

# %% [markdown]
# **What you see.** With the tiny step the chains crawl from their starting
# points and never meet; $\hat R$ is far above 1. With a sensible step they mix
# around the true posterior mean 15/22 = 0.68 within a few iterations and
# $\hat R \approx 1$. Always report $\hat R$, effective sample size and trace
# plots.
#
# ## 7. Bayes factors depend on the prior
#
# The Bayes factor (eq. (33.7)) is $\mathrm{BF}_{10} = p(y\mid H_1)/p(y\mid H_0)$,
# where each $p(y\mid H)$ averages the likelihood over that hypothesis's prior.
# For a mean with $H_0: \mu = 0$ and $H_1: \mu\sim\mathcal N(0,\tau^2)$, the
# sample mean $\bar y$ is $\mathcal N(0, \sigma^2/n)$ under $H_0$ and
# $\mathcal N(0, \sigma^2/n + \tau^2)$ under $H_1$.
#
# **What this cell does.** Takes $n = 50$, $\sigma = 1$ and $\bar y$ giving
# $z = 2.5$ ([two-sided](../../../glossary.md#one-sided-and-two-sided-tests) $p = 0.012$) and plots $\mathrm{BF}_{10}$ against the
# prior scale $\tau$. **Output:** a figure.

# %%
n7, sig = 50, 1.0; ybar = 2.5 * sig / np.sqrt(n7)
taus = np.logspace(-2, 3, 200)
bf = st.norm.pdf(ybar, 0, np.sqrt(sig ** 2 / n7 + taus ** 2)) / st.norm.pdf(ybar, 0, sig / np.sqrt(n7))
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.plot(taus, bf, color=COLORS["purple"], lw=2); ax.axhline(1, ls="--", color=COLORS["grey"])
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("prior scale tau under H1"); ax.set_ylabel("BF10")
ax.set_title("Same data (p = 0.012): the verdict depends on tau")
ax.text(0.02, 0.9, "above 1: favours H1", transform=ax.transAxes, fontsize=8); ax.text(0.6, 0.1, "below 1: favours H0", transform=ax.transAxes, fontsize=8)
show(fig, "lindley")

# %% [markdown]
# **What you see.** A prior scale near the observed effect gives the largest
# Bayes factor for $H_1$, only about 5.5 even though $p = 0.012$; a very diffuse prior gives a Bayes factor well below 1,
# favouring $H_0$, for the same data (Lindley's paradox). Report the
# sensitivity of any Bayes factor to the prior scale.
#
# # Problems
#
# ## Problem 1: A conjugate update
#
# **Your task.** Prior Beta(2, 2); 7 methylated reads out of 10. Write the
# posterior parameters from eq. (33.2) and its mean $a'/(a'+b')$.
#
# **What you should see.** Beta(9, 5), mean 0.643.

# %%
with exercise():
    a0, b0, y1, n1 = 2, 2, 7, 10
    a_post, b_post = a0 + y1, b0 + ___ - y1
    check(a_post / (a_post + b_post), 9 / 14, what="posterior mean")
## SOLUTION (uncomment to check)
# a0, b0, y1, n1 = 2, 2, 7, 10
# a_post, b_post = a0 + y1, b0 + n1 - y1
# check(a_post / (a_post + b_post), 9 / 14, what="posterior mean")

# %% [markdown]
# **Explanation.** The posterior mean 0.643 lies between the prior mean 0.5
# and the data 0.7, closer to the data because 10 reads outweigh 4 pseudo-reads.
#
# ## Problem 2: The shrinkage weight
#
# **Your task.** A gene's [log fold change](../../../glossary.md#fold-change-and-log-fold-change) is $y = 2$ with noise variance
# $\sigma^2 = 0.25$; the prior across genes is $\mathcal N(0, 1)$. Compute
# $\lambda$ and the posterior mean (eq. (33.3)).
#
# **What you should see.** $\lambda = 0.8$, posterior mean 1.6.

# %%
with exercise():
    y2, s2_2, mu0, tau2 = 2.0, 0.25, 0.0, 1.0
    lam2 = tau2 / (tau2 + ___)
    check(lam2 * y2 + (1 - lam2) * mu0, 1.6, what="posterior mean")
## SOLUTION (uncomment to check)
# y2, s2_2, mu0, tau2 = 2.0, 0.25, 0.0, 1.0
# lam2 = tau2 / (tau2 + s2_2)
# check(lam2 * y2 + (1 - lam2) * mu0, 1.6, what="posterior mean")

# %% [markdown]
# **Explanation.** The estimate keeps 80% of its distance from the prior mean;
# with $\sigma^2 = 4$ it would keep only 20%.
#
# ## Problem 3: R-hat by hand
#
# **Your task.** For the well-mixed chains of section 6, compute $W$, $B$ and
# $\hat R$ from eq. (33.7a) and compare with `rhat`.
#
# **What you should see.** A value close to 1, identical to the function.

# %%
with exercise():
    ch = runs[0.8]; m, nd_ = ch.shape
    W = ch.var(axis=1, ddof=1).mean()
    B = nd_ / (m - 1) * np.sum((ch.mean(axis=1) - ch.mean()) ** 2)
    R = np.sqrt(((nd_ - 1) / nd_ * W + B / ___) / W)
    check(R, rhat(ch), what="R-hat")
## SOLUTION (uncomment to check)
# ch = runs[0.8]; m, nd_ = ch.shape
# W = ch.var(axis=1, ddof=1).mean()
# B = nd_ / (m - 1) * np.sum((ch.mean(axis=1) - ch.mean()) ** 2)
# R = np.sqrt(((nd_ - 1) / nd_ * W + B / nd_) / W)
# check(R, rhat(ch), what="R-hat")

# %% [markdown]
# **Explanation.** When the chains agree, $B/n$ is small compared with $W$ and
# $\hat R \to 1$. Modern software reports a rank-normalised split-$\hat R$,
# which also catches chains that drift within themselves.
#
# ## What to take away
#
# 1. Posterior $\propto$ likelihood x prior; conjugate cases show the prior as
#    pseudo-data.
# 2. Shrinkage towards a common value lowers total error (James-Stein), which is
#    why moderated statistics work so well with few replicates.
# 3. Check a Bayesian model by simulating from it (posterior predictive checks).
# 4. Report $\hat R$, effective sample size and trace plots for MCMC.
# 5. Bayes factors depend on the prior scale; report their sensitivity.
#
# **Next:** [Module 34](34_diagnostics_and_reproducibility.ipynb).
