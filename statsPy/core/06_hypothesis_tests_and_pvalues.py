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
# # Module 06: Hypothesis tests and p-values
#
# **Curriculum link:** Topic 6, equations (6.1)-(6.8)
# ([Topic 6](../../../docs/topics/topic-6-hypothesis-tests-and-p-values.md))
# **Assumes:** `05`, `F5`.
# **Reading order:** step 14 of 74, about 60 minutes.
#
# **Next:** [Module 07 t-tests, rank tests and permutation](07_ttests_ranks_permutation.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 05 showed that a [confidence interval](../../../docs/terms/confidence-interval.md) and a test are two views of
# the same thing, and spent its time on the interval. This module looks at the
# test. A [p-value](../../../docs/terms/p-value.md) answers one narrow question,
# under a whole set of assumptions, and almost every misuse comes from
# forgetting one of them. We check five things in turn: what a p-value looks
# like when the assumptions hold and when they fail; how often a
# "significant" result is real; how much significant estimates exaggerate;
# what one-sided means; and how to pool weak evidence from several studies.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | p-values are [uniform](../../../docs/terms/uniform-distribution.md) under the null, eqs. (6.1)-(6.2); reading p-value [histograms](../../../docs/terms/histogram.md) | four broken and working analyses from library simulators |
# | false-positive risk (PPV), eqs. (6.3)-(6.4) | reusing the F2 screening-test formula |
# | Type S and Type M errors (the winner's curse), eq. (6.5) | a library function for both |
# | one- vs [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md), eq. (6.5a) | `alternative="greater"` |
# | combining p-values: Fisher and Stouffer, eqs. (6.6)-(6.7); p as surprise (S-values) | `stats.chi2.sf`, `stats.norm.ppf` |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                  # numpy: arrays, maths, random numbers
import pandas as pd                 # pandas: tables
import matplotlib.pyplot as plt     # matplotlib: figures
from scipy import stats             # scipy.stats: distributions and tests
import course                       # course helpers: course.show(), course.check()
from biostat import plots, probability, simulate, testing   # course library

course.setup("06_hypothesis_tests_and_pvalues")
rng = np.random.default_rng(6)

# %% [markdown]
# ## 1. p-values are uniform under the null, if every assumption holds
#
# A p-value is a probability computed under a model, and it changes from
# sample to sample like any other statistic (Murdoch et al. 2008) (eqs.
# (6.1)-(6.2)):
#
# $$p = \Pr\big(T \ge t_{\text{obs}} \mid H_0 \text{ and all model assumptions}\big), \qquad p \mid H_0 \sim \mathrm{Uniform}(0,1)$$
#
# where $T$ is the [test statistic](../../../docs/terms/test-statistic.md) and
# $t_{\text{obs}}$ its observed value. The condition includes the **whole
# model**: [independence](../../../docs/terms/independence-of-observations.md),
# the distribution, the right unit. If any of it fails, null p-values are no
# longer flat, and the histogram shows it (F3 Section 6).
#
# We make four sets of 5,000 p-values with library simulators we already have:
#
# - A: valid [t-tests](../../../docs/terms/t-test.md), no effects (`simulate.two_group_pvalues`, F3);
# - B: the same with real effects in 20% of tests;
# - C: paired data (F4's `simulate.paired_measurements`) analysed as two
#   independent groups;
# - D: 3 donors x 20 cells per group analysed cell by cell
#   (`simulate.clustered_sample` and `testing.naive_ttest`, Module 01).

# %%
p_valid = simulate.two_group_pvalues(0.0, 10, 5000, rng)
p_with_effects = np.concatenate([simulate.two_group_pvalues(0.0, 10, 4000, rng),
                                 simulate.two_group_pvalues(1.2, 10, 1000, rng)])

p_pairing_ignored = np.zeros(5000)
for i in range(5000):
    before, after = simulate.paired_measurements(10, sigma=2.0, correlation=0.94, rng=rng)
    p_pairing_ignored[i] = stats.ttest_ind(before, after).pvalue

p_clustering_ignored = np.zeros(5000)
for i in range(5000):
    values, donor = simulate.clustered_sample(6, 20, 1.0, 1.0, rng)
    group = np.where(donor < 3, "A", "B")
    p_clustering_ignored[i] = testing.naive_ttest(values, group)

fig, axes = plt.subplots(1, 4, figsize=(14, 3), sharey=True)
for ax, pvalues, title in zip(axes,
                              [p_valid, p_with_effects, p_pairing_ignored, p_clustering_ignored],
                              ["A: valid, all null", "B: 20% real effects",
                               "C: pairing ignored", "D: clustering ignored"]):
    plots.pvalue_histogram(ax, pvalues, title=title)
course.show(fig, "four_histograms")

# %% [markdown]
# **What you see.** A: flat. B: flat plus a spike near 0 (signal). C: too few
# small p-values; ignoring the pairing overstates the [variance](../../../docs/terms/variance.md), so the test is
# conservative and loses [power](../../../docs/terms/power.md). D: too many small p-values everywhere; the
# test is anti-conservative ([pseudoreplication](../../../docs/terms/pseudoreplication.md)). The shape of the histogram
# diagnoses the analysis (Breheny et al. 2018).

# %% [markdown]
# ### Example 1: Diagnose a histogram
#
# Histogram D came from ignoring [clustering](../../../docs/terms/clustering.md). **Goal.** Compute the
# fraction of `p_clustering_ignored` below 0.05 and the fraction above 0.5 (a
# valid null would give 0.05 and 0.5).

# %%
print(f"P(p < 0.05) = {np.mean(p_clustering_ignored < 0.05):.3f};  "
      f"P(p > 0.5) = {np.mean(p_clustering_ignored > 0.5):.3f}")

# %% [markdown]
# **What you see.** Far more than 5% below 0.05 and less than 50%
# above 0.5.
#
# **Why.** The whole histogram is tilted towards 0: a broken null,
# not a discovery. The fix is to test donors, not cells (Module 01).

# %% [markdown]
# ## 2. False-positive risk
#
# Even a perfectly valid test answers only one question. $\alpha$ controls
# $P(\text{significant} \mid H_0)$, not the chance that a significant result
# is real. That second chance depends on how many of the hypotheses you test
# are true, $\pi$, and on the power (eqs. (6.3)-(6.4)):
#
# $$\alpha = \Pr(\text{reject} \mid H_0), \quad \beta = \Pr(\text{fail to reject} \mid H_1), \qquad \mathrm{PPV} = \Pr(H_1 \mid \text{reject}) = \frac{(1-\beta)\pi}{(1-\beta)\pi + \alpha(1-\pi)}$$
#
# where PPV, the positive predictive value, is the fraction of significant
# results that are true. This is the F2 screening test again: "has the
# disease" is "the hypothesis is true" (prevalence $\pi$), "tests positive" is
# "p < 0.05", the sensitivity is the power $1 - \beta$ and the [specificity](../../../docs/terms/sensitivity-and-specificity.md) is
# $1 - \alpha$. So the library function from F2 draws the curves.

# %%
power_grid = np.linspace(0.05, 1, 100)
fig, ax = plt.subplots(figsize=(7, 3.6))
for prior, colour in [(0.01, "red"), (0.1, "orange"), (0.5, "blue")]:
    ppv = probability.positive_predictive_value(prevalence=prior, sensitivity=power_grid,
                                                specificity=1 - 0.05)
    ax.plot(power_grid, ppv, color=plots.PALETTE[colour], linewidth=2, label=f"prior pi = {prior}")
ax.axvline(0.5, color=plots.PALETTE["grey"], linestyle=":")
ax.set_xlabel("power 1 - beta")
ax.set_ylabel("PPV: significant results that are real")
ax.set_title("At pi = 0.1 and power 0.5, half the 'discoveries' are false (alpha = 0.05)")
ax.legend()
course.show(fig, "ppv")

# %% [markdown]
# **What you see.** With plausible [priors](../../../docs/terms/prior-and-posterior.md) and low power, significance is weak
# evidence (Ioannidis 2005; Colquhoun 2014). Power (Module 09) and
# multiplicity (Module 08) are not bureaucracy.

# %% [markdown]
# ## 3. Type S and Type M errors: the winner's curse
#
# Low power does a second kind of damage. Among the results that do reach
# significance, the estimates are [biased](../../../docs/terms/bias.md). Two error rates describe it (Gelman
# and Carlin 2014) (eq. (6.5)):
#
# $$\text{Type S} = \Pr\big(\operatorname{sign}(\hat\theta) \ne \operatorname{sign}(\theta) \mid |\hat\theta| > c\big), \qquad \text{Type M} = \frac{\mathbb{E}\big[|\hat\theta| \;\big|\; |\hat\theta| > c\big]}{|\theta|}$$
#
# where $\hat\theta$ is the estimate, $\theta$ the truth and
# $c = 1.96\,\mathrm{SE}$ the significance threshold. Type S is the chance a
# significant estimate has the wrong sign; Type M is how many times too large
# significant estimates are on average.
#
# The library function simulates many estimates around a true effect (in SE
# units) and keeps the significant ones.

# %%
# Saved in the course library as biostat/testing.py
def sign_and_magnitude_errors(true_effect, rng, se=1.0, alpha=0.05, n_simulations=50_000):
    """Power, Type S and Type M errors (eq. (6.5)) for a normal estimate with
    the given true effect and SE, tested two-sided at level alpha."""
    estimates = rng.normal(true_effect, se, n_simulations)
    significant = np.abs(estimates) > stats.norm.ppf(1 - alpha / 2) * se
    return {"true effect": true_effect,
            "power": np.mean(significant),
            "Type S": np.mean(np.sign(estimates[significant]) != np.sign(true_effect)),
            "Type M": np.mean(np.abs(estimates[significant])) / abs(true_effect)}

# %%
errors = pd.DataFrame([sign_and_magnitude_errors(theta, rng) for theta in [0.25, 0.5, 1.0, 2.0, 3.0]])
course.show_table(errors)

fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(errors["power"], errors["Type M"], "o-", color=plots.PALETTE["red"])
ax.axhline(1, color="black", linestyle="--")
ax.set_xlabel("power")
ax.set_ylabel("exaggeration (Type M)")
ax.set_title("Low power: significant estimates are inflated")
course.show(fig, "type_m")

# %% [markdown]
# **What you see.** With a true effect of 0.25 SE the power is about 6%, and
# the significant estimates are about 9 times too large, with a quarter of
# them pointing the wrong way. This is one reason why fields with small
# studies have exaggerated effects and results that do not replicate (Button
# et al. 2013).

# %% [markdown]
# ## 4. One-sided vs two-sided
#
# The p-values so far were two-sided: "extreme" meant far from 0 in either
# direction. A one-sided test counts only one direction (eq. (6.5a)):
#
# $$p_{\text{one-sided}} = \Pr_{H_0}(T \ge t_{\text{obs}}), \qquad p_{\text{two-sided}} = 2\min\{\Pr_{H_0}(T \ge t_{\text{obs}}),\ \Pr_{H_0}(T \le t_{\text{obs}})\}$$
#
# We test one dataset both ways, in the predicted direction and in the
# opposite one. `alternative="greater"` asks scipy for the one-sided test.

# %%
x = rng.normal(0.8, 1, 12)
y = rng.normal(0, 1, 12)
course.show_table(pd.DataFrame({
    "comparison": ["x - y (predicted direction)", "y - x (opposite direction)"],
    "two-sided p": [stats.ttest_ind(x, y).pvalue, stats.ttest_ind(y, x).pvalue],
    "one-sided p (greater)": [stats.ttest_ind(x, y, alternative="greater").pvalue,
                              stats.ttest_ind(y, x, alternative="greater").pvalue],
}), digits=4)

# %% [markdown]
# In the picture, each p-value is a tail area of the null [t distribution](../../../docs/terms/t-distribution.md) (22
# [degrees of freedom](../../../docs/terms/degrees-of-freedom.md)). `stats.t.sf(t, df)` is the area to the right of $t$.

# %%
t_observed = stats.ttest_ind(x, y).statistic
t_grid = np.linspace(-5, 5, 400)
density = stats.t.pdf(t_grid, 22)

fig, axes = plt.subplots(1, 2, figsize=(10, 3.2), sharey=True)
for ax, two_sided in zip(axes, [False, True]):
    p = 2 * stats.t.sf(abs(t_observed), 22) if two_sided else stats.t.sf(t_observed, 22)
    ax.plot(t_grid, density, color="black")
    ax.fill_between(t_grid, density, where=t_grid >= abs(t_observed), color=plots.PALETTE["red"])
    if two_sided:
        ax.fill_between(t_grid, density, where=t_grid <= -abs(t_observed), color=plots.PALETTE["red"])
    ax.axvline(t_observed, color=plots.PALETTE["blue"], linestyle="--")
    ax.set_title(f"{'two' if two_sided else 'one'}-sided: p = {p:.4f}")
    ax.set_xlabel("t")
axes[0].set_ylabel("density under H0")
course.show(fig, "one_two_sided")

# %% [markdown]
# **What you see.** In the predicted direction the one-sided p is half the
# two-sided one (one red tail instead of two); in the opposite direction it is
# close to 1, so a one-sided test cannot detect the unexpected. Choose the
# side before seeing the data.

# %% [markdown]
# ## 5. Combining independent p-values, and p as surprise
#
# The last question: several small studies each give weak evidence. Is there
# something there overall? Two classic recipes combine independent one-sided
# p-values (eqs. (6.6)-(6.7)):
#
# $$X^2 = -2\sum_{k=1}^{K}\log p_k \sim \chi^2_{2K}, \qquad Z = \frac{\sum_k w_k \Phi^{-1}(1 - p_k)}{\sqrt{\sum_k w_k^2}}, \quad w_k \propto \sqrt{n_k}$$
#
# where $p_k$ is the one-sided p-value of study $k$, $K$ the number of
# studies, $\chi^2_{2K}$ the [chi-squared distribution](../../../docs/terms/chi-square-distribution.md) with $2K$ degrees of
# freedom, $\Phi^{-1}$ the normal [quantile](../../../docs/terms/quantile.md) function and $n_k$ the study size.
# Fisher's method adds up $-\log p$; Stouffer's turns each p back into a
# [z-score](../../../docs/terms/standard-normal-and-z-score.md) and adds those, weighted by study size. When all studies test the
# same hypothesis, the weighted Stouffer method has more power than Fisher's
# (Whitlock 2005). Both go into the library; Topic 30 combines omics layers
# with them.

# %%
# Saved in the course library as biostat/testing.py
def fisher_combination(pvalues):
    """Fisher's method (eq. (6.6)): returns (X^2, combined p)."""
    pvalues = np.asarray(pvalues, dtype=float)
    statistic = -2 * np.sum(np.log(pvalues))
    return statistic, stats.chi2.sf(statistic, 2 * len(pvalues))

def stouffer_combination(pvalues, weights=None):
    """Stouffer's weighted z method (eq. (6.7)): returns (Z, combined p)."""
    pvalues = np.asarray(pvalues, dtype=float)
    weights = np.ones(len(pvalues)) if weights is None else np.asarray(weights, dtype=float)
    z = np.sum(weights * stats.norm.ppf(1 - pvalues)) / np.sqrt(np.sum(weights ** 2))
    return z, stats.norm.sf(z)

# %% [markdown]
# Five studies with modest one-sided p-values. To compare p-values of very
# different sizes we plot $-\log_{10} p$, the scale of the Manhattan plots of
# Topic 24: 1.3 is p = 0.05, 2 is p = 0.01, 3 is p = 0.001. A related
# reading is the **S-value** (Greenland 2019), $s = -\log_2 p$ (eq. (6.8)): the number of
# heads in a row from a fair coin that would be as surprising as the result.
# $p = 0.05$ is about 4.3 coin flips, which helps keep a single p-value in
# proportion.

# %%
study_p = np.array([0.08, 0.12, 0.04, 0.20, 0.09])
study_n = np.array([20, 30, 25, 15, 40])
fisher_x2, p_fisher = fisher_combination(study_p)
stouffer_z, p_stouffer = stouffer_combination(study_p, weights=np.sqrt(study_n))
print(f"Fisher:   X2 = {fisher_x2:.2f} on {2 * len(study_p)} df, p = {p_fisher:.4f}")
print(f"Stouffer: Z = {stouffer_z:.2f}, p = {p_stouffer:.4f}")
print("S-values (bits of surprise):", np.round(-np.log2(np.r_[study_p, p_fisher, p_stouffer]), 1))

labels = [f"study {i + 1}" for i in range(5)] + ["Fisher", "Stouffer"]
all_p = np.r_[study_p, p_fisher, p_stouffer]
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.bar(labels, -np.log10(all_p),
       color=[plots.PALETTE["light"]] * 5 + [plots.PALETTE["blue"], plots.PALETTE["purple"]])
ax.axhline(-np.log10(0.05), linestyle="--", color=plots.PALETTE["red"], label="p = 0.05")
ax.set_ylabel("-log10 p")
ax.set_title("Weak evidence from five studies adds up")
ax.legend(fontsize=8)
course.show(fig, "combine_p")

# %% [markdown]
# **What you see.** Only one study is below 0.05 on its own, but together
# they are clearly significant. Combined p-values test "no study has an
# effect"; they give no [effect size](../../../docs/terms/effect-size.md), and a
# [meta-analysis](../../../docs/terms/meta-analysis.md) (Module 38) is usually
# the better tool.
#
# [Module 07](07_ttests_ranks_permutation.ipynb) applies all of this to the
# commonest comparison in biology, two groups, and compares the tests you can
# choose from.
#

# %% [markdown]
# ### Example 2: The false-positive risk by simulation
#
# **Goal.** Simulate 50,000 hypotheses, 10% true with effect 1 SE (power
# about 17% at $\alpha = 0.05$ two-sided). Among the significant ones, what
# fraction are null? Compare with eq. (6.4) through
# `probability.positive_predictive_value`.

# %%
is_true = rng.random(50_000) < 0.1
estimates = rng.normal(np.where(is_true, 1.0, 0.0), 1)
significant = np.abs(estimates) > 1.96
power = np.mean(significant[is_true])
formula = 1 - probability.positive_predictive_value(0.1, power, 0.95)
print(f"power {power:.3f};  null share among significant: "
      f"simulated {np.mean(~is_true[significant]):.3f}, eq. (6.4) {formula:.3f}")

# %% [markdown]
# **What you see.** About 0.73 null: most discoveries are false.
#
# **Why.** The simulation and eq. (6.4) agree: with low power and a
# low prior, $p < 0.05$ mostly flags noise.

# %% [markdown]
# ## What to take away
#
# 1. Valid null p-values are uniform; the histogram diagnoses the analysis.
# 2. $\alpha$ is not the false-positive risk; that depends on the prior and
#    the power.
# 3. Significant estimates from underpowered studies are exaggerated (Type
#    M) and sometimes of the wrong sign (Type S).
# 4. Sidedness is a design decision.
# 5. Combined p-values test a global null only; read single p-values on a
#    log scale, as bits of surprise.
#
# ## Sources
#
# - Breheny P, Stromberg A, Lambert J (2018). p-value histograms: inference and diagnostics. *High-Throughput* 7(3):23. [doi](https://doi.org/10.3390/ht7030023)
# - Button KS, et al. (2013). Power failure: why small sample size undermines the reliability of neuroscience. *Nature Reviews Neuroscience* 14(5):365-376. [doi](https://doi.org/10.1038/nrn3475)
# - Colquhoun D (2014). An investigation of the false discovery rate and the misinterpretation of p-values. *Royal Society Open Science* 1(3):140216. [doi](https://doi.org/10.1098/rsos.140216)
# - Gelman A, Carlin J (2014). Beyond power calculations: assessing Type S (sign) and Type M (magnitude) errors. *Perspectives on Psychological Science* 9(6):641-651. [doi](https://doi.org/10.1177/1745691614551642)
# - Greenland S (2019). Valid P-values behave exactly as they should: some misleading criticisms of P-values and their resolution with S-values. *The American Statistician* 73(sup1):106-114. [doi](https://doi.org/10.1080/00031305.2018.1529625)
# - Ioannidis JPA (2005). Why most published research findings are false. *PLoS Medicine* 2(8):e124. [doi](https://doi.org/10.1371/journal.pmed.0020124)
# - Murdoch DJ, Tsai YL, Adcock J (2008). P-values are random variables. *The American Statistician* 62(3):242-245. [doi](https://doi.org/10.1198/000313008X332421)
# - Whitlock MC (2005). Combining probability from independent tests: the weighted Z-method is superior to Fisher's approach. *Journal of Evolutionary Biology* 18(5):1368-1373. [doi](https://doi.org/10.1111/j.1420-9101.2005.00917.x)
#
# **Next:** [Module 07](07_ttests_ranks_permutation.ipynb).
