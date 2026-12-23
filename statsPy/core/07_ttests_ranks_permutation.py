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
# # Module 07: t-tests, rank tests, and permutation tests
#
# **Curriculum link:** Topic 7, equations (7.1)-(7.10)
# ([Topic 7](../../../docs/topics/topic-7-t-tests-rank-tests-and-permutation-tests.md))
# **Assumes:** `06`.
# **Reading order:** step 15 of 74, about 90 minutes.
#
# **Next:** [Module 08 Multiple testing and selective inference](08_multiple_testing.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 06 set out what any test can and cannot tell you. This module opens
# the toolbox for the most common question in biology: do two groups differ?
# There are several tools, and they test slightly different things. We write
# each one from its formula, check it against scipy, and see when each keeps
# its promised 5% error rate. Then we stretch the toolbox to more than two
# groups and to yes/no outcomes. Omics runs thousands of these tests at once,
# which is the problem of Module 08.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | paired, pooled and Welch [t-tests](../../../docs/terms/t-test.md) from their formulas, eqs. (7.1)-(7.4) | a test function that returns a dictionary |
# | why Welch is the safe default; a t-test is a [linear model](../../../docs/terms/linear-regression.md), eq. (7.5) | `stats.ttest_ind(..., equal_var=False)` |
# | what [Mann-Whitney](../../../docs/terms/mann-whitney-test.md) tests: $P(Y_1 > Y_2)$, eqs. (7.6)-(7.7) | ranks (`stats.rankdata`) |
# | exact sign-flip [permutation](../../../docs/terms/permutation-test.md) for pairs, eq. (7.7a) | every sign pattern with `itertools.product` |
# | more than two groups: Kruskal-Wallis, eq. (7.8) | |
# | yes/no outcomes: [chi-squared](../../../docs/terms/chi-square-distribution.md) and Fisher's exact test, eqs. (7.9)-(7.10) | the [hypergeometric distribution](../../../docs/terms/hypergeometric-distribution.md) |

# %% [markdown]
# ## 0. Setup
#
# One new standard-library import: `itertools` makes combinations and
# patterns, which Section 4 needs.

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import itertools                         # itertools: all combinations and patterns
import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy.stats: distributions and tests
import statsmodels.formula.api as smf    # statsmodels: fit models from formulas
import course                            # course helpers: course.show(), course.check()
from biostat import distributions, plots, simulate   # course library

course.setup("07_ttests_ranks_permutation")
rng = np.random.default_rng(7)

# %% [markdown]
# ## 1. The three t-tests from their formulas
#
# All three t-tests divide a difference by its [standard error](../../../docs/terms/standard-error.md); they differ in
# how the SE is computed. Paired (7.1), pooled (7.2) and Welch (7.3)-(7.4):
#
# $$t = \frac{\bar{d}}{s_d/\sqrt{n}}, \qquad t = \frac{\bar{y}_1 - \bar{y}_2}{s_p\sqrt{1/n_1 + 1/n_2}}, \qquad t_W = \frac{\bar{y}_1 - \bar{y}_2}{\sqrt{s_1^2/n_1 + s_2^2/n_2}}, \quad \nu = \frac{\left(s_1^2/n_1 + s_2^2/n_2\right)^{2}}{\frac{(s_1^2/n_1)^2}{n_1-1} + \frac{(s_2^2/n_2)^2}{n_2-1}}$$
#
# where $\bar d$, $s_d$ are the mean and SD of $n$ paired differences, $s_p$
# the pooled SD (Module 05), $s_1^2, s_2^2$ the group
# [variances](../../../docs/terms/variance.md) and $\nu$ Welch's degrees of
# freedom, which need not be a whole number. The paired test uses the
# differences within each pair, so the shared level of each pair cancels
# (Module 04, Section 1).
#
# Welch's test, written out, goes into the library.

# %%
# Saved in the course library as biostat/testing.py
def welch_ttest(group_1, group_2):
    """Welch's two-sample t-test (eqs. (7.3)-(7.4)): t, degrees of freedom, two-sided p."""
    group_1 = np.asarray(group_1, dtype=float)
    group_2 = np.asarray(group_2, dtype=float)
    v_1 = np.var(group_1, ddof=1) / len(group_1)
    v_2 = np.var(group_2, ddof=1) / len(group_2)
    t = (np.mean(group_1) - np.mean(group_2)) / np.sqrt(v_1 + v_2)
    df = (v_1 + v_2) ** 2 / (v_1 ** 2 / (len(group_1) - 1) + v_2 ** 2 / (len(group_2) - 1))
    return {"t": t, "df": df, "p": 2 * stats.t.sf(abs(t), df)}

# %% [markdown]
# Two checks. Our Welch test against scipy's, on groups of 8 and 20 with
# different SDs. And the paired test on before/after data from Module 04's
# simulator, against a one-sample test of the differences
# (`stats.ttest_rel` is scipy's paired test).

# %%
group_a = distributions.Normal(1, 1).sample(8, rng)
group_b = distributions.Normal(0, 2).sample(20, rng)
ours = welch_ttest(group_a, group_b)
before, after = simulate.paired_measurements(10, sigma=2.0, correlation=0.9, rng=rng,
                                             mean_before=10, effect=0.8)
differences = after - before

course.show_table(pd.DataFrame({
    "test": ["Welch by hand", "Welch in scipy", "paired (ttest_rel)", "one-sample t on differences"],
    "t": [ours["t"], stats.ttest_ind(group_a, group_b, equal_var=False).statistic,
          stats.ttest_rel(after, before).statistic, stats.ttest_1samp(differences, 0).statistic],
    "p": [ours["p"], stats.ttest_ind(group_a, group_b, equal_var=False).pvalue,
          stats.ttest_rel(after, before).pvalue, stats.ttest_1samp(differences, 0).pvalue],
}), digits=5)
print(f"Welch df = {ours['df']:.2f} (not a whole number)")

# %% [markdown]
# **What you see.** The hand-written test matches scipy exactly, and the
# paired test *is* the one-sample test on the differences.
#
# ### Why Welch should be the default
#
# The pooled test assumes the two groups have the same SD. When they do not,
# and the group sizes differ, it breaks. With $n_1 = 5$, $n_2 = 20$ and no
# true difference, we vary the SD of the small group and record how often
# each test says $p < 0.05$. `axis=1` makes scipy run one test per row of a
# matrix, so 4,000 experiments take one call.

# %%
sd_ratios = [1, 1.5, 2, 3, 4]
false_positive = {"pooled t": [], "Welch": [], "Mann-Whitney": []}
for ratio in sd_ratios:
    small = rng.normal(0, ratio, (4000, 5))
    large = rng.normal(0, 1, (4000, 20))
    false_positive["pooled t"].append(np.mean(stats.ttest_ind(small, large, axis=1).pvalue < 0.05))
    false_positive["Welch"].append(np.mean(stats.ttest_ind(small, large, axis=1, equal_var=False).pvalue < 0.05))
    false_positive["Mann-Whitney"].append(np.mean(stats.mannwhitneyu(small, large, axis=1).pvalue < 0.05))

fig, ax = plt.subplots(figsize=(7, 3.5))
for (name, rates), colour in zip(false_positive.items(), ["red", "blue", "orange"]):
    ax.plot(sd_ratios, rates, "o-", color=plots.PALETTE[colour], label=name)
ax.axhline(0.05, color="black", linestyle="--")
ax.set_xlabel("SD of the small group / SD of the large group")
ax.set_ylabel("false positive rate")
ax.set_title("Unequal spread and unequal n: only Welch holds 5%")
ax.legend()
course.show(fig, "welch_calibration")

# %% [markdown]
# **What you see.** When the small group is the noisier one, the pooled t-test
# and Mann-Whitney reject far more than 5%; Welch stays at 5%. Welch costs
# almost nothing when the variances are equal, so use it by default (Ruxton
# 2006; Delacre et al. 2017).

# %% [markdown]
# ## 2. A t-test is a linear model
#
# F6 showed that a regression on a 0/1 group code reproduces the pooled
# t-test (eq. (7.5)):
#
# $$y_i = \beta_0 + \beta_1 x_i + \varepsilon_i, \qquad \hat\beta_1 = \bar{y}_2 - \bar{y}_1$$
#
# where $x_i$ is 1 for group 2 and 0 for group 1. It is worth one more check,
# because everything from Topic 11 onwards
# ([ANOVA](../../../docs/terms/anova.md), [covariates](../../../docs/terms/covariate.md),
# limma) extends this one model.

# %%
two_groups = pd.DataFrame({"x": np.repeat([0, 1], 12)})
two_groups["y"] = 5 + 1.0 * two_groups["x"] + rng.normal(0, 1.5, 24)
fit = smf.ols("y ~ x", data=two_groups).fit()
pooled = stats.ttest_ind(two_groups["y"][two_groups["x"] == 1], two_groups["y"][two_groups["x"] == 0])
course.show_table(pd.DataFrame({"method": ["regression slope", "pooled t-test"],
                                "t": [fit.tvalues["x"], pooled.statistic],
                                "p": [fit.pvalues["x"], pooled.pvalue]}), digits=6)

# %% [markdown]
# **What you see.** Identical to machine precision.

# %% [markdown]
# ## 3. What Mann-Whitney actually tests
#
# The t-tests compare means. The rank test most people reach for when data
# look [skewed](../../../docs/terms/skewness.md), Mann-Whitney (also called the Wilcoxon rank-sum test), is often
# described as comparing medians. It does not (Divine et al. 2018; Fay and
# Proschan 2010 list what it does compare). Rank all $N = n_1 + n_2$ values
# together, and let $R_1$ be the sum of group 1's ranks (eqs. (7.6)-(7.7)):
#
# $$U_1 = R_1 - \frac{n_1(n_1+1)}{2}, \qquad \frac{U_1}{n_1 n_2} = \widehat{\Pr}(Y_1 > Y_2) + \tfrac{1}{2}\widehat{\Pr}(Y_1 = Y_2) = \widehat{\mathrm{AUC}}$$
#
# where $U_1$ counts the pairs (one value from each group) in which the
# group-1 value is larger. So it tests $P(Y_1 > Y_2) = 0.5$, which is a median
# test only if the two shapes are identical. The quantity
# $P(Y_1 > Y_2)$ is the area under the ROC curve of Topic 31, so the library
# function computes it straight from the definition, comparing every pair.

# %%
# Saved in the course library as biostat/testing.py
def probability_of_superiority(group_1, group_2):
    """P(Y1 > Y2) + 0.5 P(Y1 = Y2) over all pairs: Mann-Whitney's U / (n1 n2),
    also the AUC (eq. (7.7))."""
    group_1 = np.asarray(group_1, dtype=float)
    group_2 = np.asarray(group_2, dtype=float)
    greater = group_1[:, None] > group_2[None, :]
    ties = group_1[:, None] == group_2[None, :]
    return np.mean(greater) + 0.5 * np.mean(ties)

# %% [markdown]
# Two groups with the **same median** (0) but different shapes: one
# symmetric, one skewed right with a long tail ($n = 200$ each). The skewed
# group is an exponential shifted so its median is exactly 0.

# %%
symmetric = distributions.Normal(0, 1).sample(200, rng)
skewed = distributions.Exponential(1).sample(200, rng) - np.log(2)      # median exactly 0
mann_whitney = stats.mannwhitneyu(symmetric, skewed)

course.show_table(pd.DataFrame({
    "quantity": ["median group 1", "median group 2", "P(Y1 > Y2), by pairs",
                 "U / (n1 n2), from scipy", "Mann-Whitney p"],
    "value": [np.median(symmetric), np.median(skewed), probability_of_superiority(symmetric, skewed),
              mann_whitney.statistic / (200 * 200), mann_whitney.pvalue],
}), digits=4)

fig, ax = plt.subplots()
plots.raincloud(ax, {"group 1 (normal)": symmetric, "group 2 (skewed)": skewed},
                title="Same medians, different shapes")
ax.axhline(0, color="black", linewidth=1)
course.show(fig, "mann_whitney")

# %% [markdown]
# **What you see.** The medians agree (the black line), yet $P(Y_1 > Y_2)$ is
# not 0.5 and the [p-value](../../../docs/terms/p-value.md) may be small: Mann-Whitney detected a difference in
# *distribution*, not in medians. Report it as a probability of superiority
# (an [AUC](../../../docs/terms/auc.md)), not as "the medians differ". The
# raincloud from Module 03 shows why.

# %% [markdown]
# ## 4. Exact permutation for paired data
#
# F5's permutation test shuffled group labels. With paired data the labels
# cannot be shuffled freely, because each pair belongs together. Under $H_0$
# each paired difference is equally likely to be positive or negative, so
# flipping signs gives the null distribution (eq. (7.7a)):
#
# $$p = \frac{\#\big\{\mathbf{s} \in \{-1,+1\}^n : \big|\sum_i s_i d_i\big| \ge \big|\sum_i d_i\big|\big\}}{2^n}$$
#
# where $d_i$ are the $n$ differences and $\mathbf s$ a choice of sign for
# each. With few pairs we can list *every* sign pattern, so the test is
# exact. `itertools.product([-1, 1], repeat=n)` lists all $2^n$ patterns, and
# `signs @ d` multiplies each pattern by the differences and adds them up.

# %%
# Saved in the course library as biostat/testing.py
import itertools

def sign_flip_test(differences):
    """Exact two-sided sign-flip permutation test for paired differences
    (eq. (7.7a)). Enumerates all 2^n sign patterns, so keep n below about 20.
    Returns the p-value and the null distribution of the signed sums."""
    differences = np.asarray(differences, dtype=float)
    signs = np.array(list(itertools.product([-1, 1], repeat=len(differences))))
    null_sums = signs @ differences
    p_value = np.mean(np.abs(null_sums) >= abs(np.sum(differences)) - 1e-12)
    return p_value, null_sums

# %%
eight_differences = differences[:8]
p_exact, null_sums = sign_flip_test(eight_differences)
print(f"exact sign-flip p = {p_exact:.4f};  paired t-test p = "
      f"{stats.ttest_1samp(eight_differences, 0).pvalue:.4f}")

fig, ax = plt.subplots(figsize=(7, 3.2))
plots.hist_with_lines(ax, null_sums, bins=40, color=plots.PALETTE["grey"],
                      lines={"observed sum": np.sum(eight_differences),
                             "mirror image": -np.sum(eight_differences)},
                      title="All 256 sign patterns: the exact null distribution",
                      xlabel="sum of signed differences", ylabel="sign patterns")
course.show(fig, "sign_flip")

# %% [markdown]
# **What you see.** Both p-values point the same way, but the exact one is
# coarser: with 8 pairs it can never fall below $2/256 \approx 0.008$, because
# there are only 256 sign patterns. The t-test assumes the differences are
# normal; the sign-flip test assumes only that each sign is equally likely
# under $H_0$. (The observed pattern is one of the $2^n$, so the +1 of Module
# 04 is built in.) Permutation is exact only when the permuted units are
# exchangeable under $H_0$ (Winkler et al. 2014): never shuffle cells across
# donors.

# %% [markdown]
# ## 5. More than two groups: Kruskal-Wallis
#
# Experiments often have three or more groups: several doses, several cell
# lines. ANOVA (Topic 12) extends the t-test; **Kruskal-Wallis** (Kruskal and
# Wallis 1952) extends the rank test. Rank all $N$ values together; if the
# groups do not differ, each group's average rank should be near the overall
# average $(N+1)/2$ (eq. (7.8)):
#
# $$H = \frac{12}{N(N+1)}\sum_{j=1}^{k}\frac{R_j^2}{n_j} - 3(N+1) \ \sim\ \chi^2_{k-1} \text{ under } H_0$$
#
# where $k$ is the number of groups, $n_j$ the size and $R_j$ the rank sum of
# group $j$, and $\chi^2_{k-1}$ the chi-squared distribution with $k - 1$
# degrees of freedom (the approximation holds for groups of about 5 or more;
# scipy also corrects for ties). Like Mann-Whitney, it detects groups that
# tend to give larger values, not differences in medians as such.

# %%
# Saved in the course library as biostat/testing.py
def kruskal_wallis(groups):
    """Kruskal-Wallis H and its chi-squared p-value (eq. (7.8), no tie correction).

    groups  a list of arrays, one per group
    """
    sizes = np.array([len(g) for g in groups])
    ranks = stats.rankdata(np.concatenate(groups))
    n_total = len(ranks)
    rank_sums = np.array([np.sum(r) for r in np.split(ranks, np.cumsum(sizes)[:-1])])
    h = 12 / (n_total * (n_total + 1)) * np.sum(rank_sums ** 2 / sizes) - 3 * (n_total + 1)
    return h, stats.chi2.sf(h, len(groups) - 1)

# %% [markdown]
# `stats.rankdata` gives each value its rank (ties share the average rank);
# `np.split` cuts the ranks back into the groups.
#
# Three doses of a drug on a skewed marker, 12 animals each, with the effect
# rising with dose:

# %%
doses = {"low": 10 * distributions.LogNormal(1.0, 0.5).sample(12, rng),
         "medium": 10 * distributions.LogNormal(1.4, 0.5).sample(12, rng),
         "high": 10 * distributions.LogNormal(2.0, 0.5).sample(12, rng)}
h, p_kw = kruskal_wallis(list(doses.values()))
scipy_result = stats.kruskal(*doses.values())
print(f"Kruskal-Wallis by hand: H = {h:.3f}, p = {p_kw:.5f}")
print(f"scipy.stats.kruskal:    H = {scipy_result.statistic:.3f}, p = {scipy_result.pvalue:.5f}")

fig, ax = plt.subplots(figsize=(6.5, 3.6))
plots.raincloud(ax, doses, title=f"Three doses: Kruskal-Wallis p = {p_kw:.1e}", ylabel="marker")
course.show(fig, "kruskal_wallis")

# %% [markdown]
# `stats.kruskal(*doses.values())` passes each group as its own argument (the
# `*` unpacks the list). **What you see.** Our formula and scipy agree (without
# ties the tie correction changes nothing). A significant H says that at least
# one group tends to differ; which ones need follow-up comparisons, with the
# multiplicity care of Module 08 and the [contrasts](../../../docs/terms/contrast.md) of Topic 12.

# %% [markdown]
# ## 6. Yes/no outcomes: chi-squared and Fisher's exact test
#
# So far the outcome was a measurement. Often it is yes or no: responded or
# not, mutated or not, a gene in a pathway or not. Two groups then give a
# $2 \times 2$ table of counts, with cells $a, b$ in the first row and $c, d$
# in the second, and $n = a + b + c + d$. Two tests are standard.
#
# The **chi-squared test** compares each observed count $O$ with the count
# $E$ expected if the rows and columns were unrelated (eq. (7.9)):
#
# $$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \quad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_1 \text{ under } H_0$$
#
# It is an approximation. The usual advice is that every $E$ should be 5 or
# more, but the 5 was chosen arbitrarily. Campbell (2007) compared seven tests
# and recommends a small change, $X^2 (n - 1)/n$ (the "N-1" test), when every
# $E$ is at least 1, and Fisher's test below that.
#
# **Fisher's exact test** needs no approximation. Fix the row and column
# totals; then the top-left count follows the
# [hypergeometric distribution](../../../docs/terms/hypergeometric-distribution.md),
# the distribution of the number of marked balls when you draw without
# replacement (eq. (7.10)):
#
# $$P(a) = \frac{\binom{a+b}{a}\binom{c+d}{c}}{\binom{n}{a+c}}, \qquad p = \sum_{\text{tables with } P \le P(a_{\text{obs}})} P(a)$$
#
# where $\binom{n}{k}$ counts the ways to choose $k$ of $n$. The [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md) p
# adds the probabilities of every table at least as unlikely as the one
# observed. The same distribution drives gene-set [enrichment](../../../docs/terms/gene-set-and-enrichment.md) (Topic 29),
# which is why both tests go into the library. `stats.hypergeom.pmf(k, M, n,
# N)` is the hypergeometric probability: $k$ marked balls in a draw of $N$
# from $M$ balls, $n$ of them marked.

# %%
# Saved in the course library as biostat/testing.py
def chi_square_2x2(table):
    """Chi-squared test of a 2 x 2 table (eq. (7.9), no continuity correction).
    Returns X^2, the p-value and the table of expected counts."""
    table = np.asarray(table, dtype=float)
    expected = np.outer(table.sum(axis=1), table.sum(axis=0)) / table.sum()
    statistic = np.sum((table - expected) ** 2 / expected)
    return statistic, stats.chi2.sf(statistic, 1), expected

def fisher_exact_2x2(table):
    """Fisher's exact test of a 2 x 2 table [[a, b], [c, d]] (eq. (7.10)).

    Fixes the row and column totals; the top-left count is hypergeometric.
    The two-sided p-value adds every possible table no more likely than the
    observed one. Returns (p-value, the possible top-left counts, their
    probabilities).
    """
    (a, b), (c, d) = np.asarray(table, dtype=int)
    row_1, column_1, n = a + b, a + c, a + b + c + d
    possible = np.arange(max(0, column_1 - (n - row_1)), min(row_1, column_1) + 1)
    probabilities = stats.hypergeom.pmf(possible, n, row_1, column_1)
    observed = stats.hypergeom.pmf(a, n, row_1, column_1)
    p_value = np.sum(probabilities[probabilities <= observed * (1 + 1e-7)])
    return min(1.0, p_value), possible, probabilities

# %% [markdown]
# A small study: 7 of 10 treated mice respond, 2 of 10 controls. Our two
# tests, scipy's (`stats.fisher_exact`, `stats.chi2_contingency`), and a
# picture of the hypergeometric distribution behind Fisher's test.

# %%
response_table = np.array([[7, 3],      # treated: responded, did not
                           [2, 8]])     # control: responded, did not
x2, p_chi, expected = chi_square_2x2(response_table)
p_fisher, possible, probabilities = fisher_exact_2x2(response_table)

course.show_table(pd.DataFrame({
    "test": ["chi-squared by hand", "chi-squared, scipy (no correction)", "Fisher by hand", "Fisher, scipy"],
    "p": [p_chi, stats.chi2_contingency(response_table, correction=False)[1],
          p_fisher, stats.fisher_exact(response_table).pvalue]}), digits=4)
print("expected counts if response did not depend on treatment:\n", expected)

fig, ax = plt.subplots(figsize=(6.5, 3.4))
observed_probability = probabilities[possible == 7][0]
bar_colours = [plots.PALETTE["red"] if p <= observed_probability * (1 + 1e-7) else plots.PALETTE["light"]
               for p in probabilities]
ax.bar(possible, probabilities, color=bar_colours)
ax.set_xlabel("responders among the 10 treated (row and column totals fixed)")
ax.set_ylabel("hypergeometric probability")
ax.set_title(f"Fisher's exact p = sum of the red bars = {p_fisher:.3f}")
course.show(fig, "fisher_exact")

# %% [markdown]
# **What you see.** Our functions match scipy. Two expected counts are 4.5,
# just below the usual 5, and the chi-squared p-value is smaller than Fisher's
# exact one. Fisher's test never exceeds its 5% error rate, but it can miss
# real effects in small tables; Campbell's N-1 test sits between the two. The
# bar chart is the whole of Fisher's test: every possible number of treated
# responders given the totals, and the red bars are the tables at least as
# unlikely as the observed 7.
#
# [Module 08](08_multiple_testing.ipynb) asks what happens when you run one of
# these tests on 20,000 genes at once.
#

# %% [markdown]
# ### Example 1: Welch degrees of freedom
#
# **Goal.** Using `welch_ttest`, compute $\nu$ for (a) two groups of 10
# with equal SD and (b) $n_1 = 5$ with SD 4 and $n_2 = 30$ with SD 1.

# %%
df_a = welch_ttest(rng.normal(0, 1, 10), rng.normal(0, 1, 10))["df"]
df_b = welch_ttest(rng.normal(0, 4, 5), rng.normal(0, 1, 30))["df"]
print(f"(a) nu = {df_a:.1f};  (b) nu = {df_b:.1f}")

# %% [markdown]
# **What you see.** About 18 in (a); close to 4 in (b): Welch uses the
# small, noisy group's
# [degrees of freedom](../../../docs/terms/degrees-of-freedom.md).
#
# **Why.** When one group dominates the SE, its degrees of freedom
# dominate $\nu$, and the critical value widens accordingly.

# %% [markdown]
# ### Example 2: When does chi-squared go wrong?
#
# **Goal.** For the table [[3, 0], [1, 6]] (tiny counts), compute the
# chi-squared and Fisher p-values with the library functions and print the
# smallest expected count.

# %%
tiny = np.array([[3, 0], [1, 6]])
statistic, p_chi_tiny, expected_tiny = chi_square_2x2(tiny)
p_fisher_tiny = fisher_exact_2x2(tiny)[0]
print(f"smallest expected count {expected_tiny.min():.2f};  chi-squared p {p_chi_tiny:.4f};  "
      f"Fisher p {p_fisher_tiny:.4f}")

# %% [markdown]
# **What you see.** The smallest expected count is 1.2, and the chi-squared p
# is much smaller than Fisher's.
#
# **Why.** With expected counts this small the chi-squared distribution is
# only a rough approximation; Fisher's test uses the exact hypergeometric
# probabilities and stays valid at any size. Campbell's N-1 version gives
# 0.016 here, between the two. With so few people the choice of test changes
# the p-value a lot, so choose the test before you see the data.

# %% [markdown]
# ## What to take away
#
# 1. Paired t = one-sample t on differences; Welch is the safe two-sample
#    default.
# 2. A t-test is a linear model with a 0/1 predictor.
# 3. Mann-Whitney and Kruskal-Wallis test whether some groups tend to give
#    larger values ($P(Y_1 > Y_2)$), not medians.
# 4. Permutation tests are exact under exchangeability; shuffle within the
#    design.
# 5. For yes/no outcomes, Fisher's exact test is valid at any count and the
#    choice when expected counts are tiny; it rests on the hypergeometric
#    distribution, which enrichment analysis reuses.
#
# ## Sources
#
# - Campbell I (2007). Chi-squared and Fisher-Irwin tests of two-by-two tables with small sample recommendations. *Statistics in Medicine* 26(19):3661-3675. [doi](https://doi.org/10.1002/sim.2832)
# - Delacre M, Lakens D, Leys C (2017). Why psychologists should by default use Welch's t-test instead of Student's t-test. *International Review of Social Psychology* 30(1):92-101. [doi](https://doi.org/10.5334/irsp.82)
# - Divine GW, Norton HJ, Baron AE, Juarez-Colunga E (2018). The Wilcoxon-Mann-Whitney procedure fails as a test of medians. *The American Statistician* 72(3):278-286. [doi](https://doi.org/10.1080/00031305.2017.1305291)
# - Fay MP, Proschan MA (2010). Wilcoxon-Mann-Whitney or t-test? On assumptions for hypothesis tests and multiple interpretations of decision rules. *Statistics Surveys* 4:1-39. [doi](https://doi.org/10.1214/09-SS051)
# - Kruskal WH, Wallis WA (1952). Use of ranks in one-criterion variance analysis. *Journal of the American Statistical Association* 47(260):583-621. [doi](https://doi.org/10.1080/01621459.1952.10483441)
# - Ruxton GD (2006). The unequal variance t-test is an underused alternative to Student's t-test and the Mann-Whitney U test. *Behavioral Ecology* 17(4):688-690. [doi](https://doi.org/10.1093/beheco/ark016)
# - Winkler AM, et al. (2014). Permutation inference for the general linear model. *NeuroImage* 92:381-397. [doi](https://doi.org/10.1016/j.neuroimage.2014.01.060)
#
# **Next:** [Module 08](08_multiple_testing.ipynb).
