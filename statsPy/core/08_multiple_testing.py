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
# # Module 08: Multiple testing and selective inference
#
# **Curriculum link:** `stats.md` -> Topic 8, equations (8.1)-(8.11a)
# ([Topic 8](../../../stats.md#topic-8-multiple-testing-and-selective-inference))
# **Assumes:** `06`, `07`.
#
# **Next:** [Module 09 Power and sample size](09_power_and_sample_size.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [FWER](../../../glossary.md#family-wise-error-rate) and [FDR](../../../glossary.md#false-discovery-rate), eqs. (8.1)-(8.2) | |
# | [Bonferroni](../../../glossary.md#bonferroni-correction), Holm, [Benjamini-Hochberg](../../../glossary.md#benjamini-hochberg), BY, eqs. (8.3)-(8.8) | `multipletests(p, method=...)` |
# | Storey's $\hat\pi_0$ and [q-values](../../../glossary.md#q-value), eqs. (8.9)-(8.10) | sorting and cumulative minima |
# | local fdr, eq. (8.11) | |
# | [independent filtering](../../../glossary.md#weighted-bh-and-independent-filtering), eq. (8.11a) | |
#
# **Where this fits.** Running Module 07's test on 20,000 genes produces
# hundreds of false positives by chance alone. This module controls them with
# the family-wise error rate and the false discovery rate. Module 09 asks the
# earlier question: how many samples are needed to find anything?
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
from statsmodels.stats.multitest import multipletests

OUT = setup("08_multiple_testing")
rng = np.random.default_rng(8)

# %% [markdown]
# ## 1. A screen with known truth
#
# **What this cell does.** Simulates 10,000 genes, 10% truly changed, each tested
# with a [t-test](../../../glossary.md#t-test) (4 vs 4 samples). Because we know which genes are real, we can
# count true and false discoveries. **Output:** a [p-value](../../../glossary.md#p-value) [histogram](../../../glossary.md#histogram).

# %%
G, n = 10_000, 4
real = rng.random(G) < 0.10
effect = np.where(real, rng.choice([-1, 1], G) * rng.uniform(1.5, 3.0, G), 0.0)
A = rng.normal(0, 1, (G, n)); B = rng.normal(effect[:, None], 1, (G, n))
p = st.ttest_ind(A, B, axis=1).pvalue
fig, ax = plt.subplots()
ax.hist(p[~real], bins=40, color=COLORS["grey"], alpha=0.8, label="null genes (flat)")
ax.hist(p[real], bins=40, color=COLORS["red"], alpha=0.7, label="real effects (spike)")
ax.set_xlabel("p-value"); ax.set_ylabel("genes"); ax.legend()
ax.set_title(f"{G:,} genes, {real.sum()} truly changed; {np.sum(p < 0.05)} have p < 0.05")
show(fig, "screen")

# %% [markdown]
# **What you see.** About 450 null genes have $p < 0.05$ by chance (5% of 9,000),
# so "p < 0.05" alone would give a list that is roughly half false.
#
# ## 2. Error rates and the procedures
#
# With $V$ false rejections and $R$ total rejections (eqs. (8.1)-(8.2)):
#
# $$\mathrm{FWER} = \Pr(V \ge 1), \qquad \mathrm{FDR} = \mathbb{E}\!\left[\frac{V}{\max(R,1)}\right]$$
#
# Bonferroni rejects $p_g \le \alpha/G$ (eq. (8.3)); Holm steps down, comparing
# the $j$-th smallest p-value with $\alpha/(G-j+1)$ (eq. (8.4)); BH finds the
# largest $j$ with $p_{(j)} \le j\alpha/G$ and rejects the $j$ smallest
# (eqs. (8.5)-(8.7)):
#
# $$k = \max\Big\{ j : p_{(j)} \le \frac{j}{G}\alpha \Big\}, \qquad \tilde{p}_{(j)} = \min_{m \ge j}\min\Big( \frac{G}{m} p_{(m)},\ 1 \Big)$$
#
# where $p_{(j)}$ is the $j$-th smallest p-value and $\tilde p$ the BH-adjusted
# p-value. BY divides the BH line by $H_G = \sum_{m=1}^G 1/m$ (eq. (8.8)) to
# allow any dependence.
#
# **What this cell does.** Implements BH from eq. (8.7), checks it against the
# library, applies all four procedures at 5%, and counts true and false
# discoveries. **Output:** a table and a BH plot.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `np.argsort(p)` | `order(p)` | positions that sort the p-values |
# | `np.minimum.accumulate(x[::-1])[::-1]` | `rev(cummin(rev(x)))` | running minimum from the end |

# %%
def bh_adjust(p):
    o = np.argsort(p); m = len(p)
    adj = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
    out = np.empty(m); out[o] = np.minimum(adj, 1); return out
print("matches statsmodels:", np.allclose(bh_adjust(p), multipletests(p, method="fdr_bh")[1]))
rows = []
for name, method in [("none (p < 0.05)", None), ("Bonferroni", "bonferroni"), ("Holm", "holm"), ("BH", "fdr_bh"), ("BY", "fdr_by")]:
    rej = p < 0.05 if method is None else multipletests(p, 0.05, method=method)[0]
    V = np.sum(rej & ~real); R = rej.sum()
    rows.append({"procedure": name, "rejections R": R, "false V": V, "false share V/R": V / max(R, 1),
                 "power": np.sum(rej & real) / real.sum()})
show_table(pd.DataFrame(rows))
ps = np.sort(p)[:1500]; j = np.arange(1, 1501)
fig, ax = plt.subplots()
ax.plot(j, ps, ".", ms=3, color=COLORS["blue"], label="sorted p-values")
ax.plot(j, j / G * 0.05, color=COLORS["red"], label="BH line j * 0.05 / G")
k = np.max(np.where(ps <= j / G * 0.05)[0]) + 1
ax.axvline(k, color="black", ls=":", label=f"k = {k} rejected")
ax.set_xlabel("rank j"); ax.set_ylabel("p-value"); ax.set_ylim(0, 0.02); ax.legend()
ax.set_title("BH rejects everything up to the last p-value under the line")
show(fig, "bh")

# %% [markdown]
# **What you see.** No correction: many false positives. Bonferroni and Holm:
# almost no false positives but low [power](../../../glossary.md#power) (they control the chance of *any*
# error). BH: the false share stays below 5% while keeping far more power. BY is
# safer and weaker. For discovery screens, control the FDR.
#
# ## 3. Storey's $\hat\pi_0$ and q-values
#
# BH controls the FDR at $\pi_0\alpha$, where $\pi_0$ is the fraction of nulls
# (eq. (8.6)); if $\pi_0 < 1$, estimate it from the flat part of the histogram
# (eqs. (8.9)-(8.10)):
#
# $$\hat\pi_0(\lambda) = \frac{\#\{p_g > \lambda\}}{G(1-\lambda)}, \qquad \hat{q}(p_{(j)}) = \min_{t \ge p_{(j)}} \frac{\hat\pi_0 \, G \, t}{\#\{p_m \le t\}}$$
#
# where $\lambda \approx 0.5$ and $\hat q$ is the q-value.
#
# **What this cell does.** Estimates $\pi_0$ and computes q-values as
# $\hat\pi_0 \times$ BH-adjusted p-values. **Output:** counts at 5%.

# %%
pi0 = np.mean(p > 0.5) / 0.5
q = np.minimum(pi0 * bh_adjust(p), 1)
print(f"estimated pi0 = {pi0:.3f} (truth {1 - real.mean():.3f})")
print(f"BH rejections: {np.sum(bh_adjust(p) <= 0.05)};  q-value rejections: {np.sum(q <= 0.05)};  false share {np.mean(~real[q <= 0.05]):.3f}")

# %% [markdown]
# **What you see.** $\hat\pi_0 \approx 0.9$; q-values reject a few more genes
# while the false share stays near 5%. The gain is largest when many genes are
# truly changed.
#
# %% [markdown]
# **What this cell does.** Draws the p-value histogram with the flat level
# expected from the true nulls, $\hat\pi_0 G/20$ per bin, estimated from the
# p-values above 0.5. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.hist(p, bins=20, range=(0, 1), color=COLORS["blue"])
ax.axhline(pi0 * len(p) / 20, color=COLORS["red"], lw=2, label=f"pi0-hat x G / 20 (pi0-hat = {pi0:.2f})")
ax.axvspan(0.5, 1, color=COLORS["grey"], alpha=0.15, label="region used to estimate pi0")
ax.set_xlabel("p-value"); ax.set_ylabel("genes"); ax.legend(fontsize=8); ax.set_title("The flat floor is the true nulls")
show(fig, "pi0")

# %% [markdown]
# **What you see.** True nulls spread evenly from 0 to 1; real effects pile up
# near 0. The height of the floor (red) estimates how many genes are null, and
# q-values use it to be less conservative than BH.
#
# ## 4. Local fdr: the gene at the threshold
#
# (eq. (8.11)):
#
# $$\mathrm{fdr}(z) = \frac{\pi_0 f_0(z)}{f(z)}, \qquad f = \pi_0 f_0 + (1 - \pi_0) f_1$$
#
# where $z$ is the [test statistic](../../../glossary.md#test-statistic), $f_0$ its null density, $f_1$ its density
# for real effects and $f$ the mixture. FDR is an *average* over the list; the
# local fdr is the probability that one particular gene is null.
#
# **What this cell does.** For the genes on the BH list, bins them by p-value and
# computes the observed fraction null in each bin. **Output:** a figure.

# %%
on_list = bh_adjust(p) <= 0.05
edges = np.quantile(p[on_list], np.linspace(0, 1, 9))
mids, frac = [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = on_list & (p >= lo) & (p <= hi); mids.append(np.median(p[m])); frac.append(np.mean(~real[m]))
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(mids, frac, "o-", color=COLORS["red"]); ax.axhline(np.mean(~real[on_list]), color="black", ls="--", label="average (the FDR)")
ax.set_xscale("log"); ax.set_xlabel("p-value of genes on the BH list"); ax.set_ylabel("fraction null (local fdr)"); ax.legend()
ax.set_title("Genes near the threshold are far more likely false")
show(fig, "local_fdr")

# %% [markdown]
# **What you see.** The list's average false share is below 5%, but the genes
# just inside the cut-off are null far more often. Rank by [effect size](../../../glossary.md#effect-size) and
# confidence, not by position on the list.
#
# ## 5. Independent filtering
#
# Removing low-information genes before BH raises power, provided the filter is
# independent of the p-value under the null (eq. (8.11a)):
#
# $$\Pr\big(p_g \le t \mid A_g > a,\ H_{0g}\big) = t \quad \text{for every } t$$
#
# where $A_g$ is the filter statistic (for example mean expression) and $a$ the
# cut-off.
#
# **What this cell does.** Gives genes a mean expression that raises power but is
# unrelated to the null p-values, filters out the lowest 40%, and compares BH
# before and after. It also shows the wrong way: filtering on the observed fold
# change. **Output:** a table.

# %%
expr = rng.lognormal(2, 1, G)
p2 = np.where(real, np.minimum(p * np.exp(-expr / 20), 1), p)          # real genes: more power at high expression
keep = expr > np.quantile(expr, 0.4)
fc = np.abs(B.mean(1) - A.mean(1)); keep_bad = fc > np.quantile(fc, 0.4)
rows = []
for name, mask in [("no filter", np.ones(G, bool)), ("filter on expression", keep), ("filter on fold change (wrong)", keep_bad)]:
    rej = np.zeros(G, bool); rej[mask] = bh_adjust(p2[mask]) <= 0.05
    rows.append({"strategy": name, "discoveries": rej.sum(), "false share": np.mean(~real[rej]) if rej.any() else 0,
                 "null p < 0.05 among kept": np.mean(p2[mask & ~real] < 0.05)})
show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** Filtering on expression keeps null p-values [uniform](../../../glossary.md#uniform-distribution) (5% below
# 0.05) and adds discoveries. Filtering on the observed [fold change](../../../glossary.md#fold-change-and-log-fold-change) keeps the null
# genes with small p-values (far more than 5% below 0.05), breaking the FDR
# guarantee.
#
# %% [markdown]
# **What this cell does.** Draws, for each strategy, the number of discoveries
# and the share of them that are false. **Output:** a two-panel figure.

# %%
ftab = pd.DataFrame(rows)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.4))
cols_ = [COLORS["grey"], COLORS["blue"], COLORS["red"]]
ax1.barh(ftab.strategy, ftab.discoveries, color=cols_); ax1.invert_yaxis(); ax1.set_xlabel("discoveries")
ax2.barh(ftab.strategy, ftab["false share"], color=cols_); ax2.invert_yaxis(); ax2.axvline(0.05, ls="--", color="black")
ax2.set_xlabel("share of discoveries that are false"); ax2.set_yticks([])
show(fig, "filtering")

# %% [markdown]
# **What you see.** Filtering on expression (decided without looking at the
# groups) adds discoveries and keeps the false share near 5%. Filtering on the
# fold change uses the outcome, keeps many null genes with small p-values, and
# breaks the error control.
#
# # Problems
#
# ## Problem 1: Bonferroni by hand
#
# **Your task.** Count the genes with $p \le 0.05/G$, and check against the
# library's Bonferroni rejections.
#
# **What you should see.** The same count by hand and from the library function.

# %%
with exercise():
    n_bonf = np.sum(p <= 0.05 / ___)
    print(f"by hand: {n_bonf};  library: {multipletests(p, 0.05, method='bonferroni')[0].sum()}")
## SOLUTION (uncomment to check)
# n_bonf = np.sum(p <= 0.05 / G)
# print(f"by hand: {n_bonf};  library: {multipletests(p, 0.05, method='bonferroni')[0].sum()}")

# %% [markdown]
# **Explanation.** With 10,000 tests the threshold is $5 \times 10^{-6}$, which
# four samples per group can rarely reach.
#
# ## Problem 2: How big is the family?
#
# A study tests 20,000 genes in 8 cell types for 3 [contrasts](../../../glossary.md#contrast).
#
# **Your task.** Compute the number of hypotheses and the Bonferroni threshold,
# and the BY penalty $H_G$ for that many tests.
#
# **What you should see.** 480,000 tests, a threshold of about $10^{-7}$ and
# $H_G \approx 13.6$.

# %%
with exercise():
    G_family = 20_000 * 8 * ___
    H = np.sum(1 / np.arange(1, G_family + 1))
    print(f"hypotheses {G_family:,};  Bonferroni threshold {0.05 / G_family:.2e};  H_G = {H:.2f} (ln G + 0.5772 = {np.log(G_family) + 0.5772:.2f})")
## SOLUTION (uncomment to check)
# G_family = 20_000 * 8 * 3
# H = np.sum(1 / np.arange(1, G_family + 1))
# print(f"hypotheses {G_family:,};  Bonferroni threshold {0.05 / G_family:.2e};  H_G = {H:.2f} (ln G + 0.5772 = {np.log(G_family) + 0.5772:.2f})")

# %% [markdown]
# **Explanation.** Defining the family is a scientific choice: adjusting within
# each cell type answers a different question from adjusting globally. State
# which you did.
#
# ## What to take away
#
# 1. Without correction, a list of "p < 0.05" genes can be mostly false.
# 2. FWER methods (Bonferroni, Holm) guard against any error; FDR methods (BH)
#    control the false share and keep power.
# 3. $\hat\pi_0$ and q-values recover power when many genes change.
# 4. Genes near the threshold are much more likely false than the FDR suggests.
# 5. Filter only on statistics independent of the null p-values.
#
# **Next:** [Module 09](09_power_and_sample_size.ipynb).
