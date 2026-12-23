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
# # Module 47: Paired, ordered and many-group tests
#
# **Curriculum link:** Topic 47, equations (47.1)-(47.7)
# ([Topic 47](../../../docs/topics/topic-47-paired-ordered-and-many-group-tests.md))
# **Assumes:** `07`, `08`.
# **Reading order:** step 17 of 74, about 105 minutes.
#
# **Next:** [Module 09 Power, sample size, and design](09_power_and_sample_size.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 07 built the [t-tests](../../../docs/terms/t-test.md), the rank test for two groups, Kruskal-Wallis
# for several groups, and the [chi-squared](../../../docs/terms/chi-square-distribution.md) and Fisher tests for a $2 \times 2$
# table. Bench work keeps asking for a few more, and they come up in nearly
# every clinical or omics paper:
#
# - the same patients measured **before and after**, with a [skewed](../../../docs/terms/skewness.md) marker;
# - only the **direction** of a change (did 40 of 50 replicated [CpGs](../../../docs/terms/cpg.md) move the
#   same way?);
# - **yes/no** results measured twice on the same people;
# - **several conditions** applied to the same donors;
# - **which** groups differ, after Kruskal-Wallis says "some do";
# - tables bigger than $2 \times 2$, and tables whose columns have an
#   **order** ([genotypes](../../../docs/terms/genotype.md) AA, Aa, aa).
#
# Each has a short formula, and each one is a small change to a test we
# already have. The module ends with a warning that appears in many papers:
# cutting a measurement into bins throws information away.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [Wilcoxon signed-rank test](../../../docs/terms/wilcoxon-signed-rank-test.md) with its exact null distribution, eq. (47.1) | counting with an array, step by step |
# | the [sign test](../../../docs/terms/sign-test.md), and checking that replications agree in direction, eq. (47.2) | |
# | [McNemar's test](../../../docs/terms/mcnemars-test.md) for paired yes/no results, eq. (47.3) | |
# | [Friedman's test](../../../docs/terms/friedman-test.md) for several conditions on the same subjects, eq. (47.4) | ranking within each row: `np.apply_along_axis` |
# | Dunn's follow-up comparisons after Kruskal-Wallis, eq. (47.5) | `itertools.combinations` |
# | chi-squared for any table, eq. (47.6), and the [trend test](../../../docs/terms/trend-test.md) for ordered columns, eq. (47.7) | |
# | why cutting a measurement into bins costs [power](../../../docs/terms/power.md) | a small simulation |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import itertools                         # itertools: all pairs of groups
import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy.stats: distributions and reference tests
from statsmodels.stats.contingency_tables import mcnemar   # statsmodels: reference McNemar test
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots, simulate, testing   # course library

course.setup("47_paired_and_categorical_tests")
rng = np.random.default_rng(47)

# %% [markdown]
# ## 1. Before and after, with ranks: the signed-rank test
#
# Twelve patients have an inflammation marker measured before and after a
# treatment. The marker is skewed (a few very high values), so we would
# rather not trust a paired t-test. Module 07 tested pairs by flipping the
# signs of the differences. The **Wilcoxon signed-rank test** does the same
# with ranks: rank the sizes $|d_i|$ of the differences, then add up the
# ranks of the differences that went up (eq. (47.1)):
#
# $$W^{+} = \sum_{i:\, d_i > 0} \operatorname{rank}(|d_i|), \qquad \mathbb{E}[W^{+}] = \frac{n(n+1)}{4}, \qquad \operatorname{Var}(W^{+}) = \frac{n(n+1)(2n+1)}{24}$$
#
# where $d_i$ is the after-minus-before difference of patient $i$ (zeros are
# dropped), $n$ the number of non-zero differences, and the mean and [variance](../../../docs/terms/variance.md)
# hold when there is no change. If nothing happens, each rank is equally
# likely to belong to a rise or a fall, so $W^+$ is the sum of a random
# subset of $1, 2, \dots, n$. We can count those subsets exactly: start with
# the empty sum, and add the ranks one at a time; each rank either joins
# the subset or does not.

# %%
# Saved in the course library as biostat/testing.py
def signed_rank_null(n):
    """Exact null distribution of W+ for n non-zero differences without ties.
    Returns the probabilities of W+ = 0, 1, ..., n(n+1)/2."""
    ways = np.array([1.0])                      # one way to make a sum of 0 from no ranks
    for rank in range(1, n + 1):
        longer = np.zeros(len(ways) + rank)
        longer[:len(ways)] += ways              # this rank left out
        longer[rank:] += ways                   # this rank added to every earlier sum
        ways = longer
    return ways / 2 ** n

def signed_rank_test(before, after):
    """Wilcoxon signed-rank test of paired values (eq. (47.1)).
    Returns W+, the exact two-sided p (no ties) and the normal-approximation p."""
    differences = np.asarray(after, dtype=float) - np.asarray(before, dtype=float)
    differences = differences[differences != 0]
    n = len(differences)
    ranks = stats.rankdata(np.abs(differences))
    w_plus = np.sum(ranks[differences > 0])
    null = signed_rank_null(n)
    lower_tail = np.sum(null[:int(w_plus) + 1])
    upper_tail = np.sum(null[int(np.ceil(w_plus)):])
    p_exact = min(1.0, 2 * min(lower_tail, upper_tail))
    z = (w_plus - n * (n + 1) / 4) / np.sqrt(n * (n + 1) * (2 * n + 1) / 24)
    return {"W+": w_plus, "n": n, "p_exact": p_exact, "p_normal": 2 * stats.norm.sf(abs(z))}

# %% [markdown]
# `ways[k]` holds how many subsets of the ranks seen so far add up to $k$.
# Adding rank $r$ keeps every old subset (`longer[:len(ways)]`) and makes a
# new one, $r$ higher, from each (`longer[rank:]`). After all $n$ ranks
# there are $2^n$ subsets, all equally likely under no change. Now the
# twelve patients:

# %%
log_before, log_after = simulate.paired_measurements(12, 0.6, 0.6, rng, mean_before=2.0, effect=-0.45)
before, after = np.exp(log_before), np.exp(log_after)     # skewed values: exp of normal ones
result = signed_rank_test(before, after)
reference = stats.wilcoxon(after, before, method="exact")
print(f"W+ = {result['W+']:.0f} of a possible {12 * 13 // 2};  exact p = {result['p_exact']:.4f} "
      f"(scipy {reference.pvalue:.4f});  normal approximation p = {result['p_normal']:.4f}")
print(f"paired t-test on the raw values: p = {stats.ttest_rel(after, before).pvalue:.4f}")

null = signed_rank_null(12)
fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
for i in range(12):
    left.plot([0, 1], [before[i], after[i]], "o-", color=plots.PALETTE["grey"], alpha=0.7)
left.set_xticks([0, 1], labels=["before", "after"])
left.set_ylabel("marker")
left.set_title("Twelve patients: most go down, a few very high values")
extreme = np.arange(len(null)) <= result["W+"]
right.bar(np.arange(len(null)), null, color=np.where(extreme, plots.PALETTE["red"], plots.PALETTE["light"]))
right.set_xlabel("W+ (sum of the ranks that went up)")
right.set_ylabel("probability if nothing changes")
right.set_title(f"Exact null distribution; red: W+ <= {result['W+']:.0f}")
right.annotate(f"observed W+ = {result['W+']:.0f}\nexact p = {result['p_exact']:.4f}",
               xy=(result["W+"], 0.001), xytext=(-2, 0.024), color=plots.PALETTE["red"],
               arrowprops={"arrowstyle": "->", "color": plots.PALETTE["red"]})
course.show(fig, "signed_rank")

# %% [markdown]
# **What you see.** Our exact [p-value](../../../docs/terms/p-value.md) equals scipy's. The right panel is the
# whole test: the 4,096 equally likely sign patterns pile up into this
# distribution of $W^+$, and the red bars are those at least as extreme in
# the lower tail (the p-value doubles their total). Ranks ignore how far the
# few high values sit, so one extreme patient cannot dominate.

# %% [markdown]
# ## 2. Only the direction: the sign test
#
# Sometimes all you have, or all you trust, is the direction of each
# change. Under no effect, ups and downs are equally likely, so the number
# of ups follows a [binomial](../../../docs/terms/binomial-distribution.md) distribution with probability one half
# (eq. (47.2)):
#
# $$S = \#\{i : d_i > 0\} \sim \text{Binomial}\!\left(n, \tfrac12\right), \qquad p = \min\!\Big(1,\ 2\Pr\big(\text{Binomial}(n, \tfrac12) \le \min(S, n - S)\big)\Big)$$
#
# where $S$ counts the rises among $n$ non-zero changes. Its biggest use in
# omics is **replication by direction**: an epigenome-wide study finds 50
# CpG sites, a second cohort measures them, and 40 move in the same
# direction as in the discovery cohort. If the findings were noise, each
# site would agree by chance with probability one half.

# %%
# Saved in the course library as biostat/testing.py
def sign_test(successes, n):
    """Two-sided exact sign test: `successes` of `n` under Binomial(n, 1/2) (eq. (47.2))."""
    smaller = min(successes, n - successes)
    return min(1.0, 2 * stats.binom.cdf(smaller, n, 0.5))

# %%
ups = int(np.sum(after > before))
print(f"patients: {ups} of 12 went up;  sign test p = {sign_test(ups, 12):.4f} "
      f"(signed-rank p was {result['p_exact']:.4f})")
print(f"replication: 40 of 50 CpGs agree in direction;  sign test p = {sign_test(40, 50):.2g} "
      f"(scipy {stats.binomtest(40, 50, 0.5).pvalue:.2g})")

# %% [markdown]
# **What you see.** For the twelve patients the sign test is weaker than the
# signed-rank test, because it throws away the sizes. For the replication
# question it is exactly the right tool: 40 of 50 agreeing directions would
# happen by chance with a probability of about 2 in 100,000.

# %% [markdown]
# ### Example 1: How many agreements are convincing?
#
# **Goal.** A replication cohort checks 30 findings. Use `sign_test` to
# find the smallest number of same-direction results that gives p < 0.05.

# %%
for agreements in range(15, 31):
    if sign_test(agreements, 30) < 0.05:
        print(f"{agreements} of 30 agree: p = {sign_test(agreements, 30):.4f}")
        break

# %% [markdown]
# **What you see.** 21 of 30 (p about 0.04); 20 of 30 is not enough.
#
# **Why.** Agreement in 60% of findings sounds good but could easily
# be chance with 30 findings; it takes 70% here.

# %% [markdown]
# ## 3. Yes/no results on the same people: McNemar's test
#
# Sixty patients have a diagnostic test before and after treatment. The
# results form a $2 \times 2$ table of *pairs*: rows are the result before,
# columns the result after. The patients on the diagonal (positive twice,
# negative twice) say nothing about change. Only the discordant ones do: $b$
# turned negative, $c$ turned positive. Under no effect a discordant patient
# is equally likely to be either kind (eq. (47.3)):
#
# $$X^2_{\text{McNemar}} = \frac{(b - c)^2}{b + c} \ \sim\ \chi^2_1, \qquad \text{exact: } b \sim \text{Binomial}\!\left(b + c, \tfrac12\right)$$
#
# where $b$ and $c$ are the two off-diagonal counts. The exact version is a
# sign test on the discordant patients. It is cautious: Fagerland et al.
# (2013) compared the versions and prefer the "mid-p" form of the exact test,
# or the simple formula above.

# %%
# Saved in the course library as biostat/testing.py
def mcnemar_test(table):
    """McNemar test for a paired 2 x 2 table [[a, b], [c, d]] (eq. (47.3)).
    Returns the chi-squared statistic, its p-value and the exact p-value."""
    (a, b), (c, d) = np.asarray(table)
    statistic = (b - c) ** 2 / (b + c)
    return {"X2": statistic, "p": stats.chi2.sf(statistic, 1), "p_exact": sign_test(b, b + c)}

# %%
paired_table = np.array([[20, 14],     # positive before: positive after, negative after
                         [4, 22]])     # negative before: positive after, negative after
ours = mcnemar_test(paired_table)
print(f"McNemar: X2 = {ours['X2']:.2f}, p = {ours['p']:.4f}, exact p = {ours['p_exact']:.4f} "
      f"(statsmodels exact {mcnemar(paired_table, exact=True).pvalue:.4f})")

# The wrong analysis: treat 'before' and 'after' as two separate groups of 60.
unpaired_table = np.array([[34, 26],   # before: positive, negative
                           [24, 36]])  # after: positive, negative
x2, p_unpaired, expected = testing.chi_square_2x2(unpaired_table)
print(f"ignoring the pairing (chi-squared on 34/60 vs 24/60): p = {p_unpaired:.4f}")

# %% [markdown]
# **What you see.** McNemar finds the drop from 34 to 24 positives
# (p about 0.03 exact); the unpaired chi-squared test does not (p about
# 0.07), because it mixes the 42 patients who did not change into the
# noise. Pairing is information: use it.

# %% [markdown]
# ### Example 2: McNemar by hand
#
# **Goal.** A new assay and the standard assay are run on the same 100
# samples. 12 samples are positive only on the new assay, 3 only on the
# standard one. Compute McNemar's $X^2$ and its p-value from eq. (47.3).

# %%
b, c = 12, 3
x2_by_hand = (b - c) ** 2 / (b + c)
print(f"X2 = {x2_by_hand:.2f}, p = {stats.chi2.sf(x2_by_hand, 1):.4f}")

# %% [markdown]
# **What you see.** $X^2 = 5.4$ and p of about 0.02: the new assay
# calls more positives.
#
# **Why.** The 85 samples where both assays agree do not enter the
# test at all. Only the 15 disagreements carry information about which assay
# calls more positives.

# %% [markdown]
# ## 4. Several conditions on the same donors: Friedman's test
#
# Eight donors each give cells that are split into four conditions:
# control, drug A, drug B, and both drugs. Donors differ a lot from each
# other, more than the drugs do. Kruskal-Wallis would treat the 32 values as
# 32 independent samples and drown the drug effect in donor differences.
# **Friedman's test** ranks the four conditions *within each donor*, so
# donor differences vanish (eq. (47.4)):
#
# $$Q = \frac{12}{n\,k\,(k+1)}\sum_{j=1}^{k} R_j^2 - 3n(k+1) \ \sim\ \chi^2_{k-1}$$
#
# where $n$ is the number of donors (blocks), $k$ the number of conditions,
# and $R_j$ the sum over donors of condition $j$'s within-donor rank. It is
# the rank version of the repeated-measures [ANOVA](../../../docs/terms/anova.md) of Topic 14.

# %%
# Saved in the course library as biostat/testing.py
def friedman_test(table):
    """Friedman test (eq. (47.4)). `table` has one row per block (donor) and one
    column per condition. Returns Q and its chi-squared p-value (no tie correction)."""
    table = np.asarray(table, dtype=float)
    n, k = table.shape
    ranks = np.apply_along_axis(stats.rankdata, 1, table)   # rank within each row
    rank_sums = ranks.sum(axis=0)
    q = 12 / (n * k * (k + 1)) * np.sum(rank_sums ** 2) - 3 * n * (k + 1)
    return q, stats.chi2.sf(q, k - 1)

# %% [markdown]
# `np.apply_along_axis(stats.rankdata, 1, table)` runs `stats.rankdata` on
# each row (axis 1) and stacks the answers back into a table.

# %%
conditions = ["control", "drug A", "drug B", "both"]
donor_level = rng.normal(10, 3, size=(8, 1))                     # big differences between donors
response = donor_level + np.array([0.0, 0.6, 0.9, 1.6]) + rng.normal(0, 0.6, size=(8, 4))
q, p_friedman = friedman_test(response)
print(f"Friedman by hand: Q = {q:.2f}, p = {p_friedman:.4f}  "
      f"(scipy {stats.friedmanchisquare(*response.T).pvalue:.4f})")
print(f"Kruskal-Wallis, ignoring the donors: p = {testing.kruskal_wallis(list(response.T))[1]:.3f}")

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
for row in response:
    left.plot(range(4), row, "o-", color=plots.PALETTE["grey"], alpha=0.7)
left.set_xticks(range(4), labels=conditions)
left.set_ylabel("response")
left.set_title("Raw values: donors differ more than drugs")
within = np.apply_along_axis(stats.rankdata, 1, response)
for row in within:
    right.plot(range(4), row + rng.uniform(-0.08, 0.08, 4), "o-", color=plots.PALETTE["blue"], alpha=0.5)
right.set_xticks(range(4), labels=conditions)
right.set_ylabel("rank within the donor")
right.set_yticks([1, 2, 3, 4])
right.set_title("Ranks within each donor: the drug order appears")
course.show(fig, "friedman")

# %% [markdown]
# **What you see.** Left, the donor lines are far apart and the drug effect
# is hard to see. Right, after ranking within each donor, most donors rank
# the conditions in the same order. Friedman's test is clear; Kruskal-Wallis,
# which ignores who is who, is not.

# %% [markdown]
# ### Example 3: Friedman without the donor effect
#
# **Goal.** Remove the donor differences from `response` by subtracting
# each donor's mean (`response.mean(axis=1, keepdims=True)`), then run
# Kruskal-Wallis on the four columns again.

# %%
centred = response - response.mean(axis=1, keepdims=True)
print(f"Kruskal-Wallis on donor-centred values: p = {testing.kruskal_wallis(list(centred.T))[1]:.4f}")

# %% [markdown]
# **What you see.** A much smaller p-value than the Kruskal-Wallis
# test on the raw values, close to Friedman's: the donor differences were
# hiding the effect.
#
# **Why.** Centring each donor removes the between-donor spread, which
# is what Friedman's within-donor ranking does. Kruskal-Wallis still treats
# the 32 centred values as independent, which they are not quite, so prefer
# Friedman (or a [mixed model](../../../docs/terms/mixed-model.md), Module 14).

# %% [markdown]
# ## 5. Which groups differ? Dunn's test after Kruskal-Wallis
#
# Kruskal-Wallis says "at least one group differs". The usual next question,
# which ones, is answered by **[Dunn's test](../../../docs/terms/dunns-test.md)** (Dunn 1964; Dinno 2015). It
# compares the mean ranks of two groups, using the ranks from the joint
# ranking of all groups (eq. (47.5)):
#
# $$z_{ij} = \frac{\bar R_i - \bar R_j}{\sqrt{\dfrac{N(N+1)}{12}\left(\dfrac{1}{n_i} + \dfrac{1}{n_j}\right)}}$$
#
# where $\bar R_i$ is the mean rank of group $i$, $n_i$ its size and $N$ the
# total number of values; $z_{ij}$ is compared with the [standard normal](../../../docs/terms/standard-normal-and-z-score.md),
# and the $p$-values of all pairs are adjusted for [multiple testing](../../../docs/terms/multiple-testing.md) (Holm,
# Module 08). A lipid marker in four groups of patients by plaque thickness:

# %%
holm_adjust = testing.holm_adjust      # Holm's adjustment from Module 08, under its short name

# %%
# Saved in the course library as biostat/testing.py
def dunn_test(groups):
    """Dunn's pairwise comparisons after Kruskal-Wallis (eq. (47.5)), no tie correction.
    `groups` is a dictionary name -> values. Returns a table with Holm-adjusted p."""
    names = list(groups)
    sizes = np.array([len(groups[name]) for name in names])
    ranks = stats.rankdata(np.concatenate([groups[name] for name in names]))
    n_total = len(ranks)
    mean_ranks = [np.mean(r) for r in np.split(ranks, np.cumsum(sizes)[:-1])]
    rows = []
    for i, j in itertools.combinations(range(len(names)), 2):
        se = np.sqrt(n_total * (n_total + 1) / 12 * (1 / sizes[i] + 1 / sizes[j]))
        z = (mean_ranks[i] - mean_ranks[j]) / se
        rows.append({"pair": f"{names[i]} vs {names[j]}", "z": z, "p": 2 * stats.norm.sf(abs(z))})
    table = pd.DataFrame(rows)
    table["p_holm"] = holm_adjust(table["p"])
    return table

# %% [markdown]
# `itertools.combinations(range(4), 2)` lists every pair of the four groups
# once: (0, 1), (0, 2), ..., (2, 3).

# %%
plaque = {name: rng.lognormal(np.log(1.0) + shift, 0.45, 15)
          for name, shift in [("none", 0.0), ("thin", 0.1), ("moderate", 0.35), ("thick", 0.6)]}
h, p_kw = testing.kruskal_wallis(list(plaque.values()))
print(f"Kruskal-Wallis: H = {h:.2f}, p = {p_kw:.4f}")
course.show_table(dunn_test(plaque), digits=4)

fig, ax = plt.subplots(figsize=(7, 3.8))
plots.raincloud(ax, plaque, rng=rng, title="A lipid marker by plaque thickness", ylabel="lipid marker")
course.show(fig, "dunn")

# %% [markdown]
# **What you see.** The overall test is clear, and Dunn's comparisons point
# at the thick-plaque group against none and thin. With four ordered groups,
# though, six pairwise tests are a roundabout way to ask "does the marker
# rise with plaque thickness?". Section 8 asks that question directly.
# When the data allow, a [linear model](../../../docs/terms/linear-regression.md) with [contrasts](../../../docs/terms/contrast.md) (Module 12) answers it
# with an estimate and an interval, not just p-values.

# %% [markdown]
# ## 6. Tables bigger than 2 x 2
#
# A genetic association study counts genotypes AA, Aa and aa in 100 cases
# and 100 controls: a table with $r = 2$ rows and $c = 3$ columns. The
# chi-squared test of Module 07 works for any table (eq. (47.6)):
#
# $$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \qquad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_{(r-1)(c-1)}$$
#
# where $O$ and $E$ are the observed and expected counts of a cell and $n$
# the total count. The [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) are $(r - 1)(c - 1)$: once the
# totals are fixed, that many cells are free to vary.

# %%
# Saved in the course library as biostat/testing.py
def chi_square_table(table):
    """Chi-squared test of independence for an r x c table (eq. (47.6)).
    Returns X^2, the degrees of freedom, the p-value and the expected counts."""
    table = np.asarray(table, dtype=float)
    expected = np.outer(table.sum(axis=1), table.sum(axis=0)) / table.sum()
    statistic = np.sum((table - expected) ** 2 / expected)
    df = (table.shape[0] - 1) * (table.shape[1] - 1)
    return {"X2": statistic, "df": df, "p": stats.chi2.sf(statistic, df), "expected": expected}

# %%
genotypes = np.array([[50, 40, 10],    # controls: AA, Aa, aa
                      [35, 45, 20]])   # cases:    AA, Aa, aa
general = chi_square_table(genotypes)
print(f"chi-squared, any pattern: X2 = {general['X2']:.2f} on {general['df']} df, p = {general['p']:.4f} "
      f"(scipy {stats.chi2_contingency(genotypes)[1]:.4f})")

# %% [markdown]
# ## 7. Ordered columns: the trend test
#
# The general test asks whether the three genotype columns differ in *any*
# way. But the columns have an order: 0, 1 or 2 copies of the risk [allele](../../../docs/terms/allele.md). If
# risk grows with the number of copies, a test that looks only for a steady
# trend has more power, because it spends its single degree of freedom on that
# one pattern. This is the **Cochran-Armitage trend test**, the standard
# "allelic trend" test of genetic association (Armitage 1955; Sasieni 1997)
# (eq. (47.7)):
#
# $$Z = \frac{\sum_j t_j\,(r_j - n_j \bar p)}{\sqrt{\bar p(1 - \bar p)\left[\sum_j n_j t_j^2 - \big(\sum_j n_j t_j\big)^2 / N\right]}} \ \sim\ N(0, 1)$$
#
# where column $j$ has score $t_j$ (here 0, 1, 2 copies), $n_j$ people and
# $r_j$ cases, $N$ is the total number of people and $\bar p$ the overall
# share of cases. It is the score test of Module 13 for a logistic
# regression of case status on the score $t$.

# %%
# Saved in the course library as biostat/testing.py
def trend_test(cases, totals, scores):
    """Cochran-Armitage test for a trend in proportions across ordered columns
    (eq. (47.7)). Returns Z and its two-sided p-value."""
    cases, totals, scores = (np.asarray(v, dtype=float) for v in (cases, totals, scores))
    p_bar = cases.sum() / totals.sum()
    numerator = np.sum(scores * (cases - totals * p_bar))
    variance = p_bar * (1 - p_bar) * (np.sum(totals * scores ** 2) - np.sum(totals * scores) ** 2 / totals.sum())
    z = numerator / np.sqrt(variance)
    return z, 2 * stats.norm.sf(abs(z))

# %%
z, p_trend = trend_test(genotypes[1], genotypes.sum(axis=0), [0, 1, 2])
# The same question as a logistic regression: one row per person, case (1) or control (0).
copies = np.repeat(np.tile([0, 1, 2], 2), genotypes.ravel())
is_case = np.repeat([0] * 3 + [1] * 3, genotypes.ravel())
X = np.column_stack([np.ones(len(copies)), copies])
logistic = models.GeneralizedLinearModel(X, is_case, ["intercept", "copies"], family="binomial")
null_fit = models.GeneralizedLinearModel(X[:, :1], is_case, ["intercept"], family="binomial")
print(f"trend test: Z = {z:.2f}, p = {p_trend:.4f}  (1 df, versus {general['p']:.4f} for the 2-df test)")
print(f"logistic regression: odds ratio per copy {logistic.ratio_intervals()[1]}, "
      f"LRT p = {stats.chi2.sf(2 * (logistic.loglik - null_fit.loglik), 1):.4f}")

fig, ax = plt.subplots(figsize=(6, 3.6))
shares = genotypes[1] / genotypes.sum(axis=0)
ax.bar(["AA (0)", "Aa (1)", "aa (2)"], shares, color=plots.PALETTE["blue"])
ax.axhline(genotypes[1].sum() / genotypes.sum(), color="black", linestyle="--", label="overall share of cases")
ax.set_ylabel("share of people who are cases")
ax.set_xlabel("genotype (copies of the risk allele)")
ax.set_title("The share of cases rises with each copy")
ax.legend(fontsize=8)
course.show(fig, "trend")

# %% [markdown]
# **What you see.** The share of cases climbs with each copy. The trend test
# gives a smaller p-value than the general 2-df test, because it looks only
# for this pattern, and it agrees closely with the [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md),
# which also gives the size of the effect: the odds of being a case grow by
# about 1.7 times per copy.

# %% [markdown]
# ## 8. Do not cut a measurement into bins
#
# Papers often turn a measurement into categories (plaque thickness "none",
# "thin", "moderate", "thick") and then compare another variable across the
# categories with Kruskal-Wallis. This costs power (Royston et al. 2006),
# because it throws away two things: the exact values inside each bin, and the
# order of the bins (Kruskal-Wallis would give the same answer if the bins
# were shuffled). A simulation: 80 people, a lipid marker that truly rises a
# little with plaque thickness. We compare the power of (a) Kruskal-Wallis
# across quartile bins of thickness, and (b) [Spearman's](../../../docs/terms/rank-correlation.md) rank correlation on
# the original values (Module 10).

# %%
def binning_power(n_people, slope, n_simulations, rng):
    """Share of simulated studies with p < 0.05: Kruskal-Wallis on 4 bins
    of the outcome versus Spearman correlation on the raw values."""
    hits = {"Kruskal-Wallis on 4 bins": 0, "Spearman on raw values": 0}
    for _ in range(n_simulations):
        thickness = rng.gamma(2.0, 0.5, n_people)
        lipid = slope * thickness + rng.normal(0, 1, n_people)
        bins = np.digitize(thickness, np.quantile(thickness, [0.25, 0.5, 0.75]))
        hits["Kruskal-Wallis on 4 bins"] += testing.kruskal_wallis([lipid[bins == b] for b in range(4)])[1] < 0.05
        hits["Spearman on raw values"] += stats.spearmanr(thickness, lipid)[1] < 0.05
    return {name: count / n_simulations for name, count in hits.items()}

power = binning_power(80, 0.4, 1000, rng)
course.show_table(pd.DataFrame({"analysis": list(power), "power": list(power.values())}))

fig, ax = plt.subplots(figsize=(6, 3.2))
ax.barh(list(power), list(power.values()), color=[plots.PALETTE["light"], plots.PALETTE["blue"]])
ax.set_xlim(0, 1)
ax.set_xlabel("power (share of 1,000 studies with p < 0.05)")
ax.set_title("Same data, same truth: binning loses power")
course.show(fig, "binning")

# %% [markdown]
# `np.digitize(x, cutpoints)` gives each value the number of its bin.
# **What you see.** On exactly the same simulated studies, the analysis of
# the raw values finds the real trend more often than Kruskal-Wallis on
# bins. If the categories have an order, use a method that knows it: a rank
# [correlation](../../../docs/terms/correlation.md), a trend test, a regression on the measurement, or an
# ordinal regression (Module 48).

# %% [markdown]
# ## What to take away
#
# 1. Paired data need paired tests: signed-rank for skewed measurements,
#    McNemar for yes/no, Friedman for several conditions per subject.
# 2. The sign test uses only directions; it is the right test for "do the
#    replications agree in direction?".
# 3. After Kruskal-Wallis, Dunn's test with Holm's adjustment says which
#    pairs differ; a model with contrasts says by how much.
# 4. Chi-squared works for any table with $(r-1)(c-1)$ degrees of freedom;
#    if the columns have an order, the trend test has more power.
# 5. Do not cut a measurement into bins; keep the values and their order.
#
# ## Sources
#
# - Armitage P (1955). Tests for linear trends in proportions and frequencies. *Biometrics* 11(3):375-386. [doi](https://doi.org/10.2307/3001775)
# - Dinno A (2015). Nonparametric pairwise multiple comparisons in independent groups using Dunn's test. *The Stata Journal* 15(1):292-300. [doi](https://doi.org/10.1177/1536867X1501500117)
# - Dunn OJ (1964). Multiple comparisons using rank sums. *Technometrics* 6(3):241-252. [doi](https://doi.org/10.1080/00401706.1964.10490181)
# - Fagerland MW, Lydersen S, Laake P (2013). The McNemar test for binary matched-pairs data: mid-p and asymptotic are better than exact conditional. *BMC Medical Research Methodology* 13:91. [doi](https://doi.org/10.1186/1471-2288-13-91)
# - Royston P, Altman DG, Sauerbrei W (2006). Dichotomizing continuous predictors in multiple regression: a bad idea. *Statistics in Medicine* 25(1):127-141. [doi](https://doi.org/10.1002/sim.2331)
# - Sasieni PD (1997). From genotypes to genes: doubling the sample size. *Biometrics* 53(4):1253-1261. [doi](https://doi.org/10.2307/2533494)
#
# **Next:** [Module 09 Power, sample size, and design](09_power_and_sample_size.ipynb).
