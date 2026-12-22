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
# **Curriculum link:** Topic 33, equations (33.1)-(33.7a)
# ([Topic 33](../../../docs/topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md))
# **Assumes:** `05`, `14`.
# **Reading order:** step 38 of 72, about 105 minutes.
#
# **Next:** [Module 34 Diagnostics and reproducibility](34_diagnostics_and_reproducibility.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 14 a clinic with three patients did not keep its own extreme average. The [mixed model](../../../docs/terms/mixed-model.md) moved
# it towards the average of all clinics. Module 05 showed why this can pay: a little [bias](../../../docs/terms/bias.md) may remove a lot
# of [variance](../../../docs/terms/variance.md).
#
# Genes are in the same situation. We have three samples per group, so each gene alone tells us little. But we
# have 20,000 genes. **How can one gene learn from all the others?** The language for this is Bayesian: what did we believe
# before, what do the data say, and what do we believe now? The first two sections explain that
# language with one [CpG](../../../docs/terms/cpg.md). Then the genes come in.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | prior, [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) and [posterior](../../../docs/terms/prior-and-posterior.md), eqs. (33.1)-(33.2) | multiplying columns of a table, `scipy.stats.beta` |
# | [credible interval](../../../docs/terms/credible-interval.md) and [confidence interval](../../../docs/terms/confidence-interval.md) | simulating a million CpGs |
# | [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md) of a noisy value, eq. (33.3) | |
# | learning the prior from all genes, eqs. (33.4)-(33.5) | working on whole arrays |
# | shrinking variances: the moderated [t-test](../../../docs/terms/t-test.md), eq. (20.6) | |
# | does the model make data like mine? eq. (33.6) | simulating from a fitted model |
# | sampling from a posterior, and the check R-hat, eq. (33.7a) | writing a Metropolis sampler |
# | why [Bayes factors](../../../docs/terms/bayes-factor.md) depend on the prior, eq. (33.7) | |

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
from scipy import stats                  # scipy: distributions
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots                # course library

course.setup("33_bayesian_and_shrinkage")
rng = np.random.default_rng(33)

# %% [markdown]
# ## 1. Before, data, after
#
# At one CpG, 17 of 20 reads are methylated. What is the true methylation level $\theta$ (theta)?
# Suppose we know this region: most CpGs here are about half methylated.
#
# We write down some possible levels. For each we need two numbers. The **prior**: how believable is this level before we see the
# reads? The **likelihood**: how probable are 17 of 20 reads if this level is true? We multiply them and
# divide by the sum. The result is the **posterior**: how believable is each level now?

# %%
levels = np.arange(0.1, 1.0, 0.1)
prior = np.array([1, 2, 4, 8, 10, 8, 4, 2, 1]) / 40                        # our belief: around one half
likelihood = stats.binom.pmf(17, 20, levels)
product = prior * likelihood
course.show_table(pd.DataFrame({"level": levels, "prior": prior, "likelihood": likelihood, "prior x likelihood": product, "posterior": product / product.sum()}), digits=3)

# %% [markdown]
# **What you see.** The likelihood alone is largest at 0.8 and 0.9. The prior says that such levels are rare here. The
# posterior is a compromise, with its peak at 0.8 and a good share at 0.7.
#
# This is **[Bayes' theorem](../../../docs/terms/bayes-theorem.md)** for a parameter (eq. (33.1)):
#
# $$p(\theta \mid y) = \frac{p(y \mid \theta)\,p(\theta)}{p(y)}$$
#
# where $p(\theta)$ is the prior, $p(y \mid \theta)$ the likelihood of the data $y$, $p(\theta \mid y)$ the posterior, and
# $p(y)$ the sum that we divided by.
#
# A level can be any number between 0 and 1, not only nine. For proportions there is a handy family of priors, the **beta
# distribution**. With it the multiplication becomes an addition (eq. (33.2)):
#
# $$\theta \sim \mathrm{Beta}(a, b) \quad\Rightarrow\quad \theta \mid y \sim \mathrm{Beta}(a + y,\; b + n - y)$$
#
# where $n$ is the number of reads and $y$ the number of methylated ones. The prior works like $a + b$ reads that we have seen
# before, $a$ of them methylated.

# %%
y, n = 17, 20
grid = np.linspace(0.001, 0.999, 500)

fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
for ax, (a, b), name in zip(axes, [(1, 1), (20, 20)], ["we know nothing: Beta(1, 1)", "around one half: Beta(20, 20)"]):
    likelihood = stats.binom.pmf(y, n, grid)
    posterior = stats.beta(a + y, b + n - y)
    low, high = posterior.ppf([0.025, 0.975])
    ax.plot(grid, stats.beta.pdf(grid, a, b), color="grey", ls="--", label="prior")
    ax.plot(grid, likelihood / np.trapezoid(likelihood, grid), color=plots.PALETTE["orange"], label="likelihood (scaled)")
    ax.plot(grid, posterior.pdf(grid), color=plots.PALETTE["blue"], lw=2.5, label="posterior")
    ax.axvspan(low, high, color=plots.PALETTE["blue"], alpha=0.12, lw=0)
    ax.set_title(f"{name}\n95% of the posterior: {low:.2f} to {high:.2f}")
    ax.set_xlabel("methylation level")
    ax.legend(loc="upper left", fontsize=9)
axes[0].set_ylabel("density")
course.show(fig, "prior_posterior")

# %% [markdown]
# **What you see.** Left: without prior knowledge the posterior copies the likelihood. Right: the prior counts like 40 reads, twice
# as many as we measured. It pulls the answer from 0.85 down to about 0.6.

# %% [markdown]
# ### Example 1: More reads
#
# **Goal.** Another CpG in the same region has 170 methylated reads of 200. Find the posterior mean of
# both CpGs. The mean of Beta$(a, b)$ is $a/(a + b)$.

# %%
for methylated, reads in [(17, 20), (170, 200)]:
    a, b = 20 + methylated, 20 + reads - methylated
    print(f"{methylated} of {reads}: posterior Beta({a}, {b}), mean {a / (a + b):.3f}, observed {methylated / reads:.3f}")

# %% [markdown]
# **What you see.** With 200 reads the posterior mean is 0.79, close to the observed 0.85.
#
# **Why.** The prior is still worth 40 reads. Against 200 real reads it has little to say. With enough data, people with
# different priors come to the same answer.

# %% [markdown]
# ## 2. What does "95%" mean?
#
# The shaded range above is a **credible interval**: given the prior and the data, the true level lies inside with probability 95%. Many
# people read a *confidence* interval in this way. But a confidence interval promises something else: if we repeat the
# study many times, 95% of the intervals contain the truth. For the one interval in your hand it promises nothing
# (Morey et al. 2016).
#
# To see the difference, we simulate a million CpGs in our region. The true levels follow the prior Beta(20, 20), and each CpG has 20 reads.
# Then we pick those where exactly 17 reads are methylated.

# %%
true_level = rng.beta(20, 20, 1_000_000)
methylated = rng.binomial(20, true_level)

def confidence_interval(y, n):                                             # the "exact" interval of Clopper and Pearson
    return stats.beta.ppf(0.025, y, n - y + 1), stats.beta.ppf(0.975, y + 1, n - y)

low, high = confidence_interval(methylated, 20)
low, high = np.where(methylated == 0, 0, low), np.where(methylated == 20, 1, high)
inside = (true_level > low) & (true_level < high)
ours = methylated == 17
credible = stats.beta.ppf([0.025, 0.975], 20 + 17, 20 + 3)
confidence = confidence_interval(17, 20)
print(f"confidence intervals that contain the truth, all CpGs:        {inside.mean():.1%}")
print(f"confidence intervals that contain the truth, 17 of 20 reads:  {inside[ours].mean():.1%}   ({confidence[0]:.2f} to {confidence[1]:.2f})")
print(f"credible intervals that contain the truth, 17 of 20 reads:    {np.mean((true_level[ours] > credible[0]) & (true_level[ours] < credible[1])):.1%}   ({credible[0]:.2f} to {credible[1]:.2f})")

fig, ax = plt.subplots(figsize=(7.5, 4))
ax.hist(true_level[ours], 50, density=True, color="lightgrey", label="true levels of the CpGs with 17 of 20")
ax.plot(grid, stats.beta.pdf(grid, 37, 23), color=plots.PALETTE["blue"], lw=2.5, label="posterior Beta(37, 23)")
ax.plot(confidence, [0.5, 0.5], color=plots.PALETTE["red"], lw=5, label="95% confidence interval")
ax.plot(credible, [1.0, 1.0], color=plots.PALETTE["blue"], lw=5, label="95% credible interval")
ax.set_xlim(0.2, 1)
ax.set_ylim(0, 9.5)
ax.set_xlabel("true methylation level")
ax.set_ylabel("density")
ax.legend(loc="upper right", fontsize=9)
course.show(fig, "two_intervals")

# %% [markdown]
# **What you see.** Over all CpGs the confidence interval keeps its promise. But among the CpGs that show 17 of 20, only about half of the intervals contain the
# truth. The grey bars are the true levels, and the posterior curve fits them.
#
# **Why.** 17 of 20 is an unusual result here. Most of the CpGs that show it have a level near 0.6 and had a lucky draw. The
# confidence interval does not know the region. The credible interval does.
#
# There is a price. This works because our prior was *right*. With a wrong prior the 95% are wrong too. So where can we
# get a good prior? In genomics there is a very good source, as section 4 shows.

# %% [markdown]
# ## 3. How far should we move a noisy value?
#
# From now on we look at [log fold changes](../../../docs/terms/fold-change-and-log-fold-change.md). For gene $g$ we measured $y_g$ with [standard error](../../../docs/terms/standard-error.md) $\sigma_g$. The true value is
# $\theta_g$. Suppose the true values of all genes follow a [normal distribution](../../../docs/terms/normal-distribution.md) with mean $\mu_0$ and [standard deviation](../../../docs/terms/standard-deviation.md) $\tau$ (tau). That is the
# prior. Then the posterior is also normal (eq. (33.3)):
#
# $$\theta_g \mid y_g \sim \mathcal N\big(\lambda_g\, y_g + (1 - \lambda_g)\,\mu_0,\;\; \lambda_g\,\sigma_g^2\big), \qquad \lambda_g = \frac{\tau^2}{\tau^2 + \sigma_g^2}$$
#
# where $\lambda_g$ (lambda) is the share of the measured value that we keep. This pulling is called **shrinkage**. It is the
# formula by which Module 14 pulled the clinics, eq. (14.6).

# %%
# Saved in the course library as biostat/bayes.py
import numpy as np


def shrink(y, standard_error, prior_mean, prior_sd):
    """Posterior mean and standard deviation of true values with a normal prior, eq. (33.3)."""
    keep = prior_sd**2 / (prior_sd**2 + np.asarray(standard_error) ** 2)
    return keep * np.asarray(y) + (1 - keep) * prior_mean, np.sqrt(keep) * standard_error


# %% [markdown]
# ### Example 2: Same fold change, different noise
#
# **Goal.** Gene A and gene B both show a log2 fold change of 2. The standard error is 0.5 for A and 2 for B. True
# values are usually within 1 of zero: $\mu_0 = 0$, $\tau = 1$.

# %%
from biostat import bayes

for gene, standard_error in [("A", 0.5), ("B", 2.0)]:
    mean, sd = bayes.shrink(2.0, standard_error, prior_mean=0, prior_sd=1)
    print(f"gene {gene}: keep {1 / (1 + standard_error**2):.0%}, posterior mean {mean:.2f}, standard deviation {sd:.2f}")

# %% [markdown]
# **What you see.** A keeps 80% of its value, B only 20%.
#
# **Why.** B is so noisy that a 2 is easily produced by a gene that hardly changes. For A this
# is unlikely.

# %% [markdown]
# ## 4. All genes together tell us the prior
#
# Where do $\mu_0$ and $\tau$ come from? From the genes. This is called **empirical Bayes**. The model has two levels (eq. (33.4)):
# the true values $\theta_g$ vary between genes, and each measurement varies around its true value. So the spread
# of the measurements has two parts:
#
# $$\operatorname{Var}(y) \approx \tau^2 + \text{average of } \sigma_g^2$$
#
# We know the left side and the standard errors. The rest is $\tau^2$.

# %%
# Saved in the course library as biostat/bayes.py
def prior_from_genes(y, standard_error):
    """Mean and standard deviation of the true values, estimated from all genes."""
    y, standard_error = np.asarray(y), np.asarray(standard_error)
    return y.mean(), np.sqrt(max(y.var(ddof=1) - np.mean(standard_error**2), 0))


# %%
from biostat import bayes

n_genes = 5000
truth = rng.normal(0, 0.8, n_genes)
standard_error = rng.uniform(0.2, 1.5, n_genes)
measured = truth + rng.normal(0, standard_error)

prior_mean, prior_sd = bayes.prior_from_genes(measured, standard_error)
shrunk, shrunk_sd = bayes.shrink(measured, standard_error, prior_mean, prior_sd)
largest = np.argsort(-np.abs(measured))[:50]
print(f"prior learned from the genes: mean {prior_mean:.2f}, sd {prior_sd:.2f} (truth: 0 and 0.8)\n")
course.show_table(pd.DataFrame({"average squared error, all genes": [np.mean((values - truth) ** 2) for values in (measured, shrunk)],
                                "average size, 50 largest measured": [np.mean(np.abs(values[largest])) for values in (measured, shrunk)],
                                "true size of these 50": np.mean(np.abs(truth[largest]))}, index=["measured", "shrunk"]), digits=2)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharex=True, sharey=True)
for ax, values, name in zip(axes, [measured, shrunk], ["measured", "shrunk"]):
    points = ax.scatter(truth, values, c=standard_error, s=5, cmap="viridis_r")
    ax.axline((0, 0), slope=1, color="black", ls="--")
    ax.set_xlabel("true log2 fold change")
    ax.set_title(name)
axes[0].set_ylabel("estimate")
fig.colorbar(points, ax=axes[1], label="standard error")
course.show(fig, "genes_shrunk")

# %% [markdown]
# **What you see.** The prior is found almost exactly. Shrinking cuts the error to less than half. The 50 largest measured values are about three
# times as large as the truth. After shrinking, their size is about right. In the figure the noisy genes (dark) move
# most. The few genes with a really large change are now estimated too small. We come back to them below.
#
# Is this only true because our genes follow a normal distribution? No. For three or more values, each measured once with the same noise
# $\sigma$, the **James-Stein** [estimator](../../../docs/terms/estimator.md) (eq. (33.5))
#
# $$\hat{\boldsymbol\theta} = \left(1 - \frac{(G - 2)\,\sigma^2}{\sum_g y_g^2}\right)\mathbf y$$
#
# has a smaller expected total error than the measured values $\mathbf y$, *whatever* the $G$ true values are. The gain is greatest when the
# true values are near the point to which we shrink (Srinath and Venkataramanan 2018). We try three sets of 50 true values.

# %%
def james_stein(y):                                                        # noise standard deviation 1
    return (1 - (len(y) - 2) / np.sum(y**2)) * y

rows = {}
for name, values in {"all near 0": rng.normal(0, 0.5, 50), "spread out": rng.normal(0, 3, 50), "all near 10": rng.normal(10, 0.5, 50)}.items():
    draws = values + rng.normal(size=(20_000, 50))
    rows[name] = {"error of the measured values": np.mean(np.sum((draws - values) ** 2, axis=1)),
                  "error of James-Stein": np.mean([np.sum((james_stein(draw) - values) ** 2) for draw in draws])}
course.show_table(pd.DataFrame(rows).T, digits=1)

# %% [markdown]
# **What you see.** James-Stein is better each time. Near 0 the gain is large. Near 10 it is
# tiny: we shrink towards 0, and that is the wrong place.
#
# "Better in total" does not mean better for every gene. A gene that is *really* unusual is pulled in like all the others. A gene with a true
# change of 5 and a standard error of 1 would keep only about 40% here. With RNA-seq counts, priors with heavier tails
# pull such genes less. That is the idea of apeglm (Zhu et al. 2019), which DESeq2 can use.

# %% [markdown]
# ### Example 3: Which direction?
#
# **Goal.** Often we only need to know whether a gene goes up or down. The posterior gives the chance that the sign is wrong. Stephens (2017) calls it the **local false sign rate**.
# For a normal posterior it is the part of the curve on the other side of zero. Is it honest? We sort the 5,000 genes by this number and count the wrong
# signs.

# %%
chance_wrong = stats.norm.cdf(-np.abs(shrunk) / shrunk_sd)
wrong = np.sign(shrunk) != np.sign(truth)
groups = pd.cut(chance_wrong, [0, 0.01, 0.05, 0.10, 0.25, 0.50])
course.show_table(pd.DataFrame({"claimed": chance_wrong, "wrong": wrong}).groupby(groups, observed=True).agg(
    genes=("wrong", "size"), claimed_chance=("claimed", "mean"), really_wrong=("wrong", "mean")), digits=3)

# %% [markdown]
# **What you see.** In each row the claimed and the real share of wrong signs are about the same.
#
# **Why.** The prior was learned from these very genes, so the model describes them well. A [p-value](../../../docs/terms/p-value.md) cannot be read
# like this. It is not the chance that a gene is wrong.

# %% [markdown]
# ## 5. Shrinking the variances: the moderated t-test
#
# The t-test divides by the standard deviation of the gene. With three samples per group that number is itself very noisy. Some
# genes have a tiny standard deviation by luck, and their t-value explodes. limma shrinks the *variance* of each gene towards a common
# value (Smyth 2004, eq. (20.6)):
#
# $$\tilde s_g^2 = \frac{d_0\, s_0^2 + d_g\, s_g^2}{d_0 + d_g}$$
#
# where $s_g^2$ is the variance of gene $g$ with $d_g$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) (here 4), $s_0^2$ the common value, and $d_0$ says how many degrees of freedom the
# common value is worth. limma estimates $s_0^2$ and $d_0$ from all genes. We simulate the data, so we know them: $s_0^2 = 0.25$ and
# $d_0 = 4$.
#
# 100 of 2,000 genes are changed by 1. We make a list of the top 100 genes in three ways and count how many
# belong there. We repeat the experiment 50 times.

# %%
def one_experiment():
    changed = np.arange(2000) < 100
    sd = np.sqrt(4 * 0.25 / rng.chisquare(4, 2000))                        # each gene has its own true sd
    control = rng.normal(0, sd[:, None], (2000, 3))
    treated = rng.normal(1.0 * changed[:, None], sd[:, None], (2000, 3))
    difference = treated.mean(axis=1) - control.mean(axis=1)
    variance = (control.var(axis=1, ddof=1) + treated.var(axis=1, ddof=1)) / 2
    moderated = (4 * 0.25 + 4 * variance) / (4 + 4)
    scores = {"difference only": difference, "ordinary t": difference / np.sqrt(variance * 2 / 3), "moderated t": difference / np.sqrt(moderated * 2 / 3)}
    return {name: changed[np.argsort(-np.abs(score))[:100]].sum() for name, score in scores.items()}, variance, moderated

experiments = [one_experiment() for _ in range(50)]
found = pd.DataFrame([counts for counts, _, _ in experiments])
course.show_table(found.mean().to_frame("changed genes in the top 100 (average)"), digits=1)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
_, variance, moderated = experiments[0]
axes[0].scatter(variance, moderated, s=5, color=plots.PALETTE["blue"])
axes[0].axline((0.01, 0.01), (1, 1), color="black", ls="--")
axes[0].axhline(0.25, color=plots.PALETTE["red"], label="common value 0.25")
axes[0].set_xscale("log")
axes[0].set_yscale("log")
axes[0].set_xlabel("variance of the gene")
axes[0].set_ylabel("moderated variance")
axes[0].legend()
axes[1].boxplot(found.to_numpy(), widths=0.6, medianprops={"color": plots.PALETTE["red"], "linewidth": 2})
axes[1].set_xticks([1, 2, 3], found.columns)
axes[1].set_ylabel("changed genes in the top 100")
course.show(fig, "moderated")

# %% [markdown]
# **What you see.** Left: very small variances are pulled up, large ones down. Right: the moderated t
# finds the most changed genes. The difference alone ignores the noise. The ordinary t believes each noise estimate
# too much. DESeq2 uses the same idea for the [dispersion](../../../docs/terms/dispersion.md) of RNA-seq counts and for the
# fold changes (Love et al. 2014).

# %% [markdown]
# ## 6. Would my model make data like mine?
#
# A posterior is only as good as its model. A simple check: let the fitted model produce new data sets, and
# compare them with the real one. Choose a feature $T$ that matters to you, and compute (eq. (33.6))
#
# $$p_{\text{post}} = \Pr\big(T(\mathbf y^{\text{new}}) \ge T(\mathbf y) \mid \mathbf y\big)$$
#
# where $\mathbf y$ are the real data and $\mathbf y^{\text{new}}$ data from the fitted model. A value near 0 or 1 says that the model does not
# know this feature. This is a **posterior predictive check** (see Gabry et al. 2019 for many good plots of this kind).
#
# Our example is the count of one gene in 100 cells. In 40% of the cells the gene is switched off. We fit a [Poisson](../../../docs/terms/poisson-distribution.md) model, which knows
# nothing of this. The feature is the share of zeros.

# %%
counts = np.where(rng.random(100) < 0.4, 0, rng.poisson(3, 100))
rates = rng.gamma(1 + counts.sum(), 1 / (0.1 + 100), 4000)                 # posterior of the Poisson rate, prior Gamma(1, 0.1)
zeros_in_new_data = np.array([np.mean(rng.poisson(rate, 100) == 0) for rate in rates])
zeros = np.mean(counts == 0)

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.hist(zeros_in_new_data, np.arange(-0.005, 0.6, 0.01), color=plots.PALETTE["blue"], label="4,000 new data sets from the model")
ax.axvline(zeros, ymax=0.72, color=plots.PALETTE["red"], lw=2.5, label="the real data")
ax.set_xlabel("share of zeros")
ax.set_ylabel("data sets")
ax.set_ylim(0, 1.35 * ax.get_ylim()[1])
ax.set_title(f"posterior predictive p = {np.mean(zeros_in_new_data >= zeros):.3f}")
ax.legend()
course.show(fig, "predictive_check")

# %% [markdown]
# **What you see.** The model never makes as many zeros as we observed. It does not only say "bad fit". It shows
# *what* is missing: a group of cells in which the gene is off (Module 42).

# %% [markdown]
# ## 7. When there is no formula: sampling
#
# For most models nobody can write down the posterior. But we can *walk* through it. The **Metropolis** algorithm works
# like this:
#
# 1. Stand at some value. Propose a random step.
# 2. If the new place is more believable, go there. If it is less believable, go there only sometimes:
#    with probability (new posterior)/(old posterior).
# 3. Write down where you are. Repeat.
#
# The written values are draws from the posterior. We only need the ratio, so the difficult sum $p(y)$ is never needed. The method is called
# **[MCMC](../../../docs/terms/markov-chain-monte-carlo-mcmc.md)**, Markov chain [Monte Carlo](../../../docs/terms/monte-carlo-simulation.md).
#
# How do we know that the walk has seen the whole posterior? We start several walks (chains) at different places and see if
# they agree. **R-hat** compares the spread between chains with the spread inside them (eq. (33.7a)):
#
# $$W = \frac 1m \sum_c s_c^2, \qquad B = \frac{n}{m-1}\sum_c(\bar\theta_c - \bar\theta)^2, \qquad \hat R = \sqrt{\frac{\frac{n-1}{n}W + \frac 1n B}{W}}$$
#
# where $m$ is the number of chains, $n$ the number of draws in each, $\bar\theta_c$ and $s_c^2$ the mean and variance of chain
# $c$, and $\bar\theta$ the mean of all draws. If the chains agree, $\hat R$ is close to 1.

# %%
# Saved in the course library as biostat/bayes.py
def metropolis(log_posterior, start, step, draws, rng):
    """A random walk through a posterior. log_posterior: its logarithm, up to a constant."""
    here, height, visited = start, log_posterior(start), np.empty(draws)
    for i in range(draws):
        proposal = here + rng.normal(0, step)
        new_height = log_posterior(proposal)
        if np.log(rng.random()) < new_height - height:                    # always go up, sometimes go down
            here, height = proposal, new_height
        visited[i] = here
    return visited


def r_hat(chains):
    """Do the chains agree? One row per chain. Close to 1: yes."""
    n = chains.shape[1]
    within = chains.var(axis=1, ddof=1).mean()
    between = n * chains.mean(axis=1).var(ddof=1)
    return np.sqrt(((n - 1) / n * within + between / n) / within)


# %% [markdown]
# We test it on the CpG of section 1, where we know the answer: Beta(37, 23). The walk uses the log-odds $\phi$ (phi) of the level, so that it
# cannot leave the range from 0 to 1.

# %%
from biostat import bayes

def log_posterior(phi):                                                    # Beta(37, 23), written for the log-odds
    return 37 * phi - 60 * np.log1p(np.exp(phi))

fig, axes = plt.subplots(1, 3, figsize=(14, 3.8))
for ax, step in zip(axes, [0.02, 0.5]):
    chains = 1 / (1 + np.exp(-np.array([bayes.metropolis(log_posterior, start, step, 2000, rng) for start in (-3, -1, 2, 4)])))
    for chain in chains:
        ax.plot(chain, lw=0.7)
    ax.axhline(37 / 60, color="black", ls="--")
    ax.set_ylim(0, 1)
    ax.set_xlabel("draw")
    ax.set_title(f"step {step}: R-hat = {bayes.r_hat(chains):.2f}")
axes[0].set_ylabel("methylation level")
draws = chains[:, 200:].ravel()                                            # leave out the way from the start
axes[2].hist(draws, 40, density=True, color="lightgrey", label="draws, step 0.5")
axes[2].plot(grid, stats.beta.pdf(grid, 37, 23), color=plots.PALETTE["blue"], lw=2, label="exact posterior")
axes[2].set_xlim(0.35, 0.9)
axes[2].set_ylim(0, 9.5)
axes[2].set_xlabel("methylation level")
axes[2].legend(loc="upper right", fontsize=9)
course.show(fig, "chains")
print(f"mean of the draws {draws.mean():.3f}, exact {37 / 60:.3f}; 95% interval {np.quantile(draws, 0.025):.2f} to {np.quantile(draws, 0.975):.2f}, exact {credible[0]:.2f} to {credible[1]:.2f}")

# %% [markdown]
# **What you see.** Left: tiny steps. The chains crawl, need more than 1,000 draws to meet, and R-hat is far from
# 1. Middle: good steps. All chains soon walk in the same band. Right: the draws follow the exact posterior.

# %% [markdown]
# ### Example 4: R-hat can be fooled
#
# **Goal.** Three chains explore the posterior well. The fourth is stuck in the middle and hardly moves. Does R-hat
# notice?

# %%
chains = rng.normal(0, [[1], [1], [1], [0.05]], size=(4, 2000))
print(f"standard deviation of each chain: {chains.std(axis=1).round(2)}")
print(f"R-hat = {bayes.r_hat(chains):.3f}")

# %% [markdown]
# **What you see.** R-hat is 1.00, although one chain is useless.
#
# **Why.** Eq. (33.7a) compares only the *means* of the chains, and these agree. Vehtari et al. (2021) describe this
# flaw and give a better version that uses ranks. They advise to use the draws only if it is below 1.01, to run at least
# four chains, and to ask for an effective sample size above 400. The effective sample size says how many independent draws the
# walk is worth. Use this version, and look at the chains too.

# %% [markdown]
# ## 8. Bayes factors depend on the prior
#
# A **Bayes factor** compares two hypotheses (eq. (33.7)):
#
# $$\mathrm{BF}_{10} = \frac{p(y \mid H_1)}{p(y \mid H_0)}$$
#
# A value of 5 means that the data are five times more probable under $H_1$ than under $H_0$. The catch is in $p(y \mid H_1)$. "There is an effect" does not say how
# large. So we must average over a prior for its size, say a normal distribution with mean 0 and standard deviation $\tau$.
#
# We take one result: 50 patients, noise standard deviation 1, and a mean that is 2.5 standard errors from zero. The [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md) p-value is 0.012. We
# compute the Bayes factor for many choices of $\tau$.

# %%
standard_error_mean = 1 / np.sqrt(50)
observed_mean = 2.5 * standard_error_mean
tau = np.logspace(-2, 3, 200)

def bayes_factor(tau):
    return stats.norm.pdf(observed_mean, 0, np.sqrt(standard_error_mean**2 + tau**2)) / stats.norm.pdf(observed_mean, 0, standard_error_mean)

fig, ax = plt.subplots(figsize=(7, 4))
ax.plot(tau, bayes_factor(tau), color=plots.PALETTE["purple"], lw=2.5)
ax.axhline(1, color="black", ls="--")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("prior standard deviation of the effect under H1 (tau)")
ax.set_ylabel("Bayes factor for H1")
ax.text(0.012, 0.6, "below the line: for H0")
course.show(fig, "bayes_factor")
print(f"largest Bayes factor {bayes_factor(tau).max():.1f} at tau = {tau[np.argmax(bayes_factor(tau))]:.2f}; at tau = 100 it is {bayes_factor(100):.3f}")

# %% [markdown]
# **What you see.** The same data speak for an effect or against it. The prior decides. A very wide prior says "the effect may be 100", and the data do
# not look like that at all. So $H_0$ wins. This is the **Jeffreys-Lindley paradox**. Cousins (2017) reviews the long debate about it.
#
# A posterior *interval* for the effect hardly changes when $\tau$ grows from 10 to 1,000. The Bayes factor changes by a factor of about 100. If you report one, show it for
# several priors.

# %% [markdown]
# ## 9. What to do when
#
# | Situation | Do this |
# |---|---|
# | thousands of genes, few samples | empirical Bayes: limma, DESeq2 |
# | you need a ranking by [effect size](../../../docs/terms/effect-size.md) | shrunken fold changes, not the measured ones |
# | you care about up or down | the local false sign rate |
# | one parameter with real prior knowledge | write the prior down and show the result with another prior too |
# | "there is a 95% chance that ..." | only with a credible interval, and name the prior |
# | any fitted Bayesian model | simulate from it and compare with your data |
# | MCMC | several chains, the rank-based R-hat, and a look at the chains |
# | a Bayes factor | show it for several priors |

# %% [markdown]
# ## What to take away
#
# 1. Posterior = prior x likelihood, divided by the sum. The prior works like data seen before.
# 2. A credible interval says where the truth is, given the prior. A confidence interval makes a promise about many
#    studies.
# 3. Noisy values should move more than precise ones.
# 4. With thousands of genes the prior can be learned from the data. The total error falls, but a truly unusual gene is
#    pulled in too.
# 5. The largest measured effects are too large. Shrinkage corrects this.
# 6. Check the model by letting it make data, and check the chains before you read the result.
#
# ## Sources
#
# - Cousins RD (2017). The Jeffreys-Lindley paradox and discovery criteria in high energy physics. *Synthese* 194:395-432. [doi](https://doi.org/10.1007/s11229-014-0525-z)
# - Gabry J, Simpson D, Vehtari A, Betancourt M, Gelman A (2019). Visualization in Bayesian workflow. *Journal of the Royal Statistical Society A* 182(2):389-402. [doi](https://doi.org/10.1111/rssa.12378)
# - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
# - Morey RD, Hoekstra R, Rouder JN, Lee MD, Wagenmakers EJ (2016). The fallacy of placing confidence in confidence intervals. *Psychonomic Bulletin & Review* 23(1):103-123. [doi](https://doi.org/10.3758/s13423-015-0947-8)
# - Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:Article3. [doi](https://doi.org/10.2202/1544-6115.1027)
# - Srinath KP, Venkataramanan R (2018). Cluster-seeking James-Stein estimators. *IEEE Transactions on Information Theory* 64(2):853-874. [doi](https://doi.org/10.1109/TIT.2017.2783543)
# - Stephens M (2017). False discovery rates: a new deal. *Biostatistics* 18(2):275-294. [doi](https://doi.org/10.1093/biostatistics/kxw041)
# - Vehtari A, Gelman A, Simpson D, Carpenter B, Buerkner PC (2021). Rank-normalization, folding, and localization: an improved R-hat for assessing convergence of MCMC. *Bayesian Analysis* 16(2):667-718. [doi](https://doi.org/10.1214/20-BA1221)
# - Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084-2092. [doi](https://doi.org/10.1093/bioinformatics/bty895)
#
# **Next:** [Module 34 Diagnostics and reproducibility](34_diagnostics_and_reproducibility.ipynb).
