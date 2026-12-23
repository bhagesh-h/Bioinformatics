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
# # Module 36: Multiple testing beyond Benjamini-Hochberg
#
# **Curriculum link:** Topic 36, equations (36.1)-(36.6)
# ([Topic 36](../../../docs/topics/topic-36-multiple-testing-beyond-benjamini-hochberg.md))
# **Assumes:** `08`.
# **Reading order:** step 42 of 74, about 75 minutes.
#
# **Next:** [Module 37 Measurement error](37_measurement_error_and_regression.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 08 we tested thousands of genes at once. The [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md) method (BH) kept the **false
# discovery rate** ([FDR](../../../docs/terms/false-discovery-rate.md)) at 5%: on average, at most 5% of the genes on our list are false. The share of false genes on *one* list is the
# [false discovery proportion](../../../docs/terms/false-discovery-proportion.md) (FDP). We cannot see it. The FDR is its average over many studies.
#
# BH looks only at the [p-values](../../../docs/terms/p-value.md). It treats all genes alike. But often we know more. A gene with 5 reads has little chance to
# show anything, a gene with 5,000 reads has a good one. **Can we use what we know, and still keep the promise of 5%?** Two more questions
# follow. What does the promise mean when genes are correlated? And what if we select genes in a regression, where there are no simple
# p-values?

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | genes differ in their chance to be found | p-value [histograms](../../../docs/terms/histogram.md) in groups |
# | weights for p-values, eqs. (36.1)-(36.2) | learning on one half, using on the other |
# | the trap: weights that look at the p-values | counting errors in a simulation |
# | the FDR is an average | correlated tests |
# | [e-values](../../../docs/terms/e-value-multiple-testing.md) and e-BH, eqs. (36.3)-(36.4) | |
# | [knockoffs](../../../docs/terms/knockoff-filter.md): fake features as controls, eqs. (36.5)-(36.6) | |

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
from scipy import stats                  # scipy: distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots, testing                # course library

course.setup("36_modern_multiple_testing")
rng = np.random.default_rng(36)

# %% [markdown]
# ## 1. Some genes have a better chance than others
#
# We simulate 10,000 genes. 10% are really changed. The more a gene is expressed, the clearer its signal. The mean expression is known
# before we test. A quantity like this is called a **[covariate](../../../docs/terms/covariate.md)** of the test.

# %%
def screen(m=10_000):
    """Expression, truth and p-value of m genes. The signal grows with the expression."""
    expression = rng.uniform(0, 4, m)                                      # log10 of the mean count
    changed = rng.random(m) < 0.1
    z = rng.normal(np.where(changed, 0.5 + 0.9 * expression, 0), 1)
    return expression, changed, 2 * stats.norm.sf(np.abs(z))

expression, changed, pvalues = screen()
fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
for ax, low, name in zip(axes, [0, 4 / 3, 8 / 3], ["low", "middle", "high"]):
    group = (expression >= low) & (expression < low + 4 / 3)
    ax.hist(pvalues[group], 20, color=plots.PALETTE["blue"])
    ax.set_xlabel("p-value")
    ax.set_title(f"{name} expression")
axes[0].set_ylabel("genes")
course.show(fig, "groups")

# %% [markdown]
# **What you see.** All three groups have the same flat floor. These are the unchanged genes. The peak near zero grows with
# the expression. In the low group there is almost nothing to find, but all these tests make the correction harder.

# %% [markdown]
# ## 2. Give each gene a weight
#
# Think of 5% as a budget. BH gives every gene the same share. With **weights** we give more to promising genes and
# less to the others. The budget must stay the same, so the average weight is 1 (eq. (36.1)):
#
# $$\frac 1m \sum_{i=1}^m w_i = 1$$
#
# where $m$ is the number of genes and $w_i$ the weight of gene $i$. Then we use BH on $p_i / w_i$. A weight of 2 halves the
# p-value. A weight of 0 drops the gene. So the *filtering* of Module 08 is a special case.

# %% [markdown]
# ### Example 1: Four genes
#
# **Goal.** We find the genes 1, 2, 3 and 4 times as promising. The p-values are 0.01, 0.02, 0.03 and 0.04. Find the weights and the weighted
# p-values.

# %%
promise = np.array([1, 2, 3, 4])
weights = promise / promise.mean()
print("weights:           ", weights)
print("weighted p-values: ", np.array([0.01, 0.02, 0.03, 0.04]) / weights)

# %% [markdown]
# **What you see.** The weights are 0.4, 0.8, 1.2 and 1.6. All weighted p-values are 0.025.
#
# **Why.** Dividing by the mean keeps the average at 1. The first gene pays for the last one.
#
# Where do good weights come from? From the data, but with care: *a gene must not have a say in its own weight*. So
# we split the genes at random into two halves. The weights for one half are learned from the other half (eq. (36.2)). This is the idea of
# **independent hypothesis weighting**, [IHW](../../../docs/terms/weighted-bh-and-independent-filtering.md) (Ignatiadis et al. 2016). IHW searches for the weights that give the most discoveries. We use a
# simpler rule. Cut the genes into five groups by expression. If nothing were changed, 5% of the p-values in a group would be below 0.05. Whatever
# is above these 5% shows how promising the group is.

# %%
# Saved in the course library as biostat/testing.py
def covariate_weights(pvalues, covariate, rng, n_groups=5):
    """Weights for BH from a covariate. The weights of one half of the tests are learned from the other half."""
    pvalues, covariate = np.asarray(pvalues), np.asarray(covariate)
    group = np.searchsorted(np.quantile(covariate, np.arange(1, n_groups) / n_groups), covariate)
    half = rng.integers(0, 2, len(pvalues))
    weights = np.empty(len(pvalues))
    for this in (0, 1):
        learn, use = half != this, half == this
        surplus = np.array([max(0, np.mean(pvalues[learn & (group == g)] < 0.05) - 0.05) for g in range(n_groups)])
        promise = surplus[group[use]] + 0.1 * surplus.mean() + 1e-6       # a little for everybody
        weights[use] = promise / promise.mean()
    return weights


# %% [markdown]
# We compare four ways in 50 simulated screens: plain BH, dropping the 40% or the 60% of the genes with the lowest expression,
# and weights.

# %%
from biostat import testing

def result(found, changed):
    return found.sum(), (found & changed).sum(), (found & ~changed).sum() / max(1, found.sum())

results = {"BH": [], "drop 40%, BH": [], "drop 60%, BH": [], "weighted BH": []}
for study in range(50):
    expression, changed, pvalues = screen()
    results["BH"].append(result(testing.bh_adjust(pvalues) <= 0.05, changed))
    for drop in (0.4, 0.6):
        kept = expression > np.quantile(expression, drop)
        found = np.zeros(len(pvalues), bool)
        found[kept] = testing.bh_adjust(pvalues[kept]) <= 0.05
        results[f"drop {drop:.0%}, BH"].append(result(found, changed))
    weights = testing.covariate_weights(pvalues, expression, rng)
    results["weighted BH"].append(result(testing.bh_adjust(pvalues / weights) <= 0.05, changed))
table = pd.DataFrame({name: np.mean(values, axis=0) for name, values in results.items()}, index=["genes found", "really changed", "share of false genes"]).T
course.show_table(table, digits=3)

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8))
axes[0].scatter(expression, weights, s=3, color=plots.PALETTE["blue"])
axes[0].axhline(1, color="black", ls="--")
axes[0].set_xlabel("log10 mean expression")
axes[0].set_ylabel("weight")
axes[0].set_title("weights learned in the last screen")
axes[1].boxplot([np.array(values)[:, 1] for values in results.values()], widths=0.6, medianprops={"color": plots.PALETTE["red"], "linewidth": 2})
axes[1].set_xticks([1, 2, 3, 4], results)
axes[1].set_ylabel("really changed genes found")
course.show(fig, "weights")

# %% [markdown]
# **What you see.** The weights are small for low expression and large for high expression. Each group has two values, because each half learned its own.
# Weighting finds more genes than BH, for the same share of false genes (about 5%).
#
# Filtering is as good *if the cut is right*. Dropping 40% helps. Dropping 60% throws away too many genes that we could have found, and it is worse
# than no filter. With real data you do not know the right cut. The weights find it from the data.
#
# How much you gain depends on the data. Korthauer et al. (2019) compared eight methods in simulations and six case studies. Those that
# use a covariate had modestly more [power](../../../docs/terms/power.md), and they did no harm when the covariate was useless.

# %% [markdown]
# ## 3. The trap: weights that look at the p-values
#
# It is tempting to give more weight to the genes that "look interesting". We try this on 1,000 genes of which **none** is changed. Genes with a p-value
# below 0.1 get the weight 5. The others get less, so that the mean is 1. How often do we find something?

# %%
def finds_something(peek):
    pvalues = rng.random(1000)
    weights = np.ones(1000)
    if peek:
        small = pvalues < 0.1
        weights[small] = 5
        weights[~small] = (1000 - 5 * small.sum()) / (~small).sum()        # the mean stays 1
    return np.any(testing.bh_adjust(pvalues / weights) <= 0.05)

for name, peek in [("plain BH", False), ("weights from the p-values", True)]:
    print(f"{name}: a false discovery in {np.mean([finds_something(peek) for _ in range(4000)]):.1%} of the studies")

# %% [markdown]
# **What you see.** Plain BH keeps the 5%. With the clever weights false discoveries are four to five times as
# frequent, although the average weight is 1.
#
# **Why.** The small p-values got a reward for being small. A covariate must be *independent of the p-value when nothing is changed*. The mean
# expression over all samples is fine. The [fold change](../../../docs/terms/fold-change-and-log-fold-change.md) is not: it is a part of the test itself. Bourgon et al. (2010)
# showed that some filters that people used have this problem.

# %% [markdown]
# ## 4. The 5% is an average over studies
#
# Genes work together, so their tests are correlated. We make 1,000 tests, 100 with a real effect. In the second case all test
# statistics share a common part, for example a hidden batch. We look at the share of false genes in each of 1,000 studies.

# %%
def share_of_false(correlation):
    changed = np.arange(1000) < 100
    z = 3 * changed + np.sqrt(correlation) * rng.normal() + np.sqrt(1 - correlation) * rng.normal(size=1000)
    return result(testing.bh_adjust(2 * stats.norm.sf(np.abs(z))) <= 0.05, changed)[2]

shares = {correlation: np.array([share_of_false(correlation) for _ in range(1000)]) for correlation in (0, 0.8)}
course.show_table(pd.DataFrame({f"correlation {c}": {"average (the FDR)": s.mean(), "studies with no false gene": np.mean(s == 0), "studies with more than 20% false genes": np.mean(s > 0.2)} for c, s in shares.items()}).T, digits=3)

fig, ax = plt.subplots(figsize=(7.5, 3.8))
for (correlation, share), colour in zip(shares.items(), ["blue", "red"]):
    ax.hist(share, np.linspace(0, 1, 41), color=plots.PALETTE[colour], alpha=0.6, label=f"correlation {correlation}")
ax.axvline(0.05, color="black", ls="--")
ax.set_yscale("log")
ax.set_xlabel("share of false genes on the list of one study")
ax.set_ylabel("studies (log scale)")
ax.legend()
course.show(fig, "correlated")

# %% [markdown]
# **What you see.** The average is below 5% in both cases. But with correlated tests it is all or
# nothing. Most lists are clean, and some are mostly false. You have only one study, and you cannot see which kind it is.
#
# **What helps.** Take the common part out *before* testing: put the batch or the surrogate variables of Module 19 into the model.
# Leek and Storey (2008) show that this can make the tests independent again.

# %% [markdown]
# ## 5. E-values: evidence as a bet
#
# BH is proven for independent tests and for some kinds of positive [correlation](../../../docs/terms/correlation.md). What if we know nothing about the dependence?
#
# Think of a bet against the [null hypothesis](../../../docs/terms/null-and-alternative-hypothesis.md). You pay 1. If the null hypothesis is true, the game is fair or
# worse, so on average you get back at most 1. The amount you get back is an **e-value** (eq. (36.3)):
#
# $$\mathbb E_{H_0}[e] \le 1$$
#
# If you get back 50, either you were very lucky or the null hypothesis is wrong. Getting 20 or more has a chance of at most 1/20 = 5% under the null
# hypothesis. A [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio is an e-value: how much more probable is the data under the alternative than under the null?
#
# **e-BH** (Wang and Ramdas 2022) sorts the e-values from large to small and takes the first $k^*$ (eq. (36.4)):
#
# $$k^* = \max\Big\{k : e_{(k)} \ge \frac{m}{k\,\alpha}\Big\}$$
#
# where $e_{(k)}$ is the $k$-th largest e-value, $m$ the number of tests and $\alpha$ the FDR that we accept. It keeps
# the FDR under *any* dependence.

# %%
# Saved in the course library as biostat/testing.py
def e_bh(evalues, alpha=0.05):
    """The e-BH method: True for each discovery. The FDR holds under any dependence."""
    evalues = np.asarray(evalues, float)
    ordered = np.sort(evalues)[::-1]
    enough = np.flatnonzero(ordered >= len(evalues) / (np.arange(1, len(evalues) + 1) * alpha))
    return evalues >= ordered[enough[-1]] if len(enough) else np.zeros(len(evalues), bool)


# %%
from biostat import testing

z = rng.normal(size=1_000_000)                                             # a million tests, nothing is changed
bets = np.exp(3 * z - 4.5)                                                 # likelihood ratio: mean 3 against mean 0
print(f"nothing changed: average e-value {bets.mean():.2f}, e-values of 20 or more: {np.mean(bets >= 20):.2%}")

rows = {}
for correlation in (0, 0.8):
    counts = {"BH": [], "e-BH": []}
    for study in range(500):
        changed = np.arange(1000) < 100
        z = 3 * changed + np.sqrt(correlation) * rng.normal() + np.sqrt(1 - correlation) * rng.normal(size=1000)
        counts["BH"].append(result(testing.bh_adjust(stats.norm.sf(z)) <= 0.05, changed))
        counts["e-BH"].append(result(testing.e_bh(np.exp(3 * z - 4.5)), changed))
    for name, values in counts.items():
        rows[f"{name}, correlation {correlation}"] = {"really changed genes found": np.mean(values, axis=0)[1], "average share of false genes": np.mean(values, axis=0)[2]}
course.show_table(pd.DataFrame(rows).T, digits=3)

# %% [markdown]
# **What you see.** When nothing is changed the average e-value is about 1. (It is not exact, because a few rare, huge values carry much
# of the average.) e-BH finds fewer genes than BH and makes fewer errors. This is the price of a promise that needs no
# assumption about the dependence.

# %% [markdown]
# ### Example 2: From a p-value to an e-value
#
# **Goal.** You have only a p-value of 0.001. A valid conversion is $e = 1/(2\sqrt p)$. Is the e-value above 20?

# %%
print(f"e = {1 / (2 * np.sqrt(0.001)):.1f}")

# %% [markdown]
# **What you see.** 15.8, which is below 20.
#
# **Why.** The conversion must be valid for every p-value, and this costs a lot. An e-value that is built as a likelihood ratio loses
# less. Use e-values when the dependence is unknown or when you want to combine results by averaging. For ordinary gene lists BH is
# stronger.

# %% [markdown]
# ## 6. Knockoffs: a fake twin for every feature
#
# Now a different task. 200 genes, one outcome, and we want to *select* the genes that matter in a regression. How many of the selected ones
# are false?
#
# The idea is like a placebo. For each gene we make a **knockoff**: a fake gene that is correlated with the other genes in the same way, but has nothing to do with
# the outcome. Then gene and fake compete. We compute how important each looks and take the difference (eq. (36.5)):
#
# $$W_j = Z_j - \tilde Z_j$$
#
# where $Z_j$ is the importance of gene $j$ and $\tilde Z_j$ that of its fake. If the gene does not matter, it wins or loses against
# its fake with equal chance. So the number of clear *losses* tells us how many of the clear *wins* are luck. The threshold is (eq. (36.6))
#
# $$\tau = \min\Big\{t > 0 : \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}} \le \alpha\Big\}$$
#
# where $\#$ means "the number of". We select all genes with $W_j \ge \tau$ (Barber and Candes 2015).

# %%
# Saved in the course library as biostat/testing.py
def knockoff_threshold(W, alpha=0.1):
    """The knockoff+ threshold, eq. (36.6). Infinite if nothing can be selected."""
    W = np.asarray(W)
    for t in np.sort(np.abs(W[W != 0])):
        if (1 + np.sum(W <= -t)) / max(1, np.sum(W >= t)) <= alpha:
            return t
    return np.inf


# %% [markdown]
# Our 200 genes are independent, so a fake is simply a fresh random gene. For correlated genes the fakes need a model of the correlations (Candes et al.
# 2018). 20 genes matter. We accept 10% false genes.

# %%
from biostat import testing

matters = np.arange(200) < 20

def regression_data():
    genes = rng.normal(size=(600, 200))                                    # 600 samples, 200 genes
    return genes, genes @ (0.3 * matters) + rng.normal(size=600)

def compete(genes, outcome):
    fakes = rng.normal(size=genes.shape)
    return np.abs(genes.T @ outcome) / 600 - np.abs(fakes.T @ outcome) / 600

genes, outcome = regression_data()
W = compete(genes, outcome)
tau = testing.knockoff_threshold(W)
order = np.argsort(-W)
fig, ax = plt.subplots(figsize=(9, 4))
ax.bar(range(200), W[order], width=1, color=np.where(matters[order], plots.PALETTE["red"], "lightgrey"))
for height in (tau, -tau):
    ax.axhline(height, color=plots.PALETTE["blue"], ls="--")
ax.set_xlabel("genes, sorted (red: the gene matters)")
ax.set_ylabel("W: gene minus fake")
ax.set_title(f"above the upper line: {np.sum(W >= tau)} genes; below the lower line: {np.sum(W <= -tau)}")
course.show(fig, "knockoffs")

many = []
for study in range(200):
    W = compete(*regression_data())
    many.append(result(W >= testing.knockoff_threshold(W), matters))
print(f"200 studies: on average {np.mean(many, axis=0)[1]:.1f} of the 20 genes found, share of false genes {np.mean(many, axis=0)[2]:.3f} (accepted: 0.1)")
again = [np.sum(W >= testing.knockoff_threshold(W)) for W in (compete(genes, outcome) for _ in range(6))]
print("the same data with six different sets of fakes, genes selected:", *again)

# %% [markdown]
# **What you see.** Most genes that matter win clearly against their fakes. The others are spread evenly around zero. Over many studies the share of false genes stays
# below the accepted 10%.
#
# The last line shows a weakness: other fakes give another list. Ren and Barber (2024) repeat the procedure and combine the runs with e-values. In data
# on Crohn's disease, knockoffs made twice as many discoveries as the original analysis (Candes et al. 2018).

# %% [markdown]
# ### Example 3: The smallest possible list
#
# **Goal.** At some threshold 12 genes win and 1 loses. Can we stop here with $\alpha = 0.1$? And what is the shortest list
# that can ever pass?

# %%
print(f"(1 + 1) / 12 = {2 / 12:.3f}")
print(f"with no loss at all: 1 / wins <= 0.1 needs {int(np.ceil(1 / 0.1))} wins")

# %% [markdown]
# **What you see.** 0.167 is too much. And no list with fewer than 10 genes can pass.
#
# **Why.** The "1 +" protects against luck. If only three genes matter, knockoffs with $\alpha = 0.1$ will
# usually select nothing.

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | an ordinary gene list | BH |
# | many tests and a good covariate, such as mean expression | IHW, or filter by the covariate |
# | you are not sure that the covariate is allowed | shuffle the labels (Module 34): is the p-value still flat in every group? |
# | strongly correlated tests | first model the common cause (Module 19) |
# | unknown dependence, and you need a guarantee | e-BH |
# | selecting features in a regression, 10 or more expected | knockoffs, repeated |

# %% [markdown]
# ## What to take away
#
# 1. Knowing which tests have a chance gives you more discoveries for the same error rate.
# 2. Weights must average 1, and no test may influence its own weight.
# 3. A covariate that looks at the group difference breaks the promise.
# 4. The FDR is an average over studies. With correlated genes one list can be much worse.
# 5. e-BH holds under any dependence but finds less.
# 6. Knockoffs count how often fakes win, and so estimate the false discoveries.
#
# ## Sources
#
# - Barber RF, Candes EJ (2015). Controlling the false discovery rate via knockoffs. *Annals of Statistics* 43(5):2055-2085. [doi](https://doi.org/10.1214/15-AOS1337)
# - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
# - Candes E, Fan Y, Janson L, Lv J (2018). Panning for gold: model-X knockoffs for high dimensional controlled variable selection. *Journal of the Royal Statistical Society B* 80(3):551-577. [doi](https://doi.org/10.1111/rssb.12265)
# - Ignatiadis N, Klaus B, Zaugg JB, Huber W (2016). Data-driven hypothesis weighting increases detection power in genome-scale multiple testing. *Nature Methods* 13(7):577-580. [doi](https://doi.org/10.1038/nmeth.3885)
# - Korthauer K, et al. (2019). A practical guide to methods controlling false discoveries in computational biology. *Genome Biology* 20:118. [doi](https://doi.org/10.1186/s13059-019-1716-1)
# - Leek JT, Storey JD (2008). A general framework for multiple testing dependence. *PNAS* 105(48):18718-18723. [doi](https://doi.org/10.1073/pnas.0808709105)
# - Ren Z, Barber RF (2024). Derandomised knockoffs: leveraging e-values for false discovery rate control. *Journal of the Royal Statistical Society B* 86(1):122-154. [doi](https://doi.org/10.1093/jrsssb/qkad085)
# - Wang R, Ramdas A (2022). False discovery rate control with e-values. *Journal of the Royal Statistical Society B* 84(3):822-852. [doi](https://doi.org/10.1111/rssb.12489)
#
# **Next:** [Module 37 Measurement error](37_measurement_error_and_regression.ipynb).
