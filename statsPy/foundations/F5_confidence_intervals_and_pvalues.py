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
# # Foundations 5: Confidence intervals and p-values
#
# **Curriculum link:** `stats.md` -> Part 0, §0.7-§0.8, equations (0.34)-(0.40)
# ([0.7 Confidence intervals](../../../stats.md#07-confidence-intervals),
# [0.8 p-values](../../../stats.md#08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen))
# **Assumes:** `F1`-`F4`.
#
# **Next:** [F6 Connecting variables](F6_connecting_variables.ipynb).
#
# ## Why this module matters most
#
# [Confidence intervals](../../../glossary.md#confidence-interval) and
# [p-values](../../../glossary.md#p-value) are what every paper reports and what is
# most often misread. Both describe a **procedure** repeated many times, not your
# particular result. This module builds both from scratch and checks them by
# simulation.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | building a 95% CI, and what "95%" [means](../../../glossary.md#mean) | t [quantiles](../../../glossary.md#quantile) (`st.t.ppf`) |
# | reading the width, not just "excludes 0" | a function that returns two numbers |
# | a p-value from shuffling labels (a [permutation test](../../../glossary.md#permutation-test)) | shuffling (`rng.permutation`) |
# | kinds of p-value; one- vs [two-sided](../../../glossary.md#one-sided-and-two-sided-tests); p-hacking | built-in tests (`st.ttest_ind`, `st.mannwhitneyu`) |
# | [type I](../../../glossary.md#type-i-error)/[type II](../../../glossary.md#type-ii-error) errors, [power](../../../glossary.md#power), [multiple testing](../../../glossary.md#multiple-testing) | |
#
# **Where this fits.** F4 measured how much an [estimate](../../../glossary.md#estimate) varies. Here that
# uncertainty becomes the two tools every paper reports: a confidence interval
# (the range of plausible values) and a p-value (how surprising the data would
# be if nothing were going on). F6 moves from one [variable](../../../glossary.md#variable) to the relationship
# between two.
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

OUT = setup("F5_confidence_intervals_and_pvalues")
rng = np.random.default_rng(4)
TRUE_MU, TRUE_SIGMA = 50.0, 10.0

# %% [markdown]
# ## 1. Building a confidence interval
#
# Every interval in this course has one shape (eqs. (0.34)-(0.36)):
#
# $$\text{estimate} \pm c \times \mathrm{SE}, \qquad \bar{y} \pm t_{0.975,\, n - 1} \times \frac{s}{\sqrt{n}}$$
#
# where SE is the [standard error](../../../glossary.md#standard-error) (F4), $c$ a critical value chosen so the
# procedure succeeds 95% of the time, $\bar y$ and $s$ the [sample](../../../glossary.md#sample) mean and SD,
# and $t_{0.975, n-1}$ the 97.5% quantile of the [t distribution](../../../glossary.md#t-distribution) with $n - 1$
# [degrees of freedom](../../../glossary.md#degrees-of-freedom) (1.96 would be the normal value; with $\sigma$ estimated we
# need the slightly larger t value).
#
# **What this cell does.** Draws 16 values from $\mathcal{N}(50, 10^2)$ and builds
# the interval step by step. **Output:** each ingredient and the interval.

# %%
n = 16
s_ = rng.normal(TRUE_MU, TRUE_SIGMA, n)
ybar, s = s_.mean(), s_.std(ddof=1)
se = s / np.sqrt(n)
crit = st.t.ppf(0.975, n - 1)
lo, hi = ybar - crit * se, ybar + crit * se
print(f"ybar = {ybar:.3f},  s = {s:.3f},  SE = s/sqrt(n) = {se:.3f}")
print(f"critical value t(0.975, {n - 1}) = {crit:.3f}   (normal would be 1.960)")
print(f"95% CI = {ybar:.2f} +/- {crit:.3f} x {se:.3f} = ({lo:.2f}, {hi:.2f});  truth {TRUE_MU}")

# %% [markdown]
# **What this cell does.** Draws the 16 values, their mean, the 95% interval
# built from them, and the truth; below, the $t$ [distribution](../../../glossary.md#distribution) with 15 degrees
# of freedom against the normal, with the two critical values. **Output:** a
# two-panel figure.

# %%
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7, 4.4))
ax1.plot(s_, np.zeros(n), "o", color=COLORS["blue"], alpha=0.6)
ax1.errorbar(ybar, 0.5, xerr=[[ybar - lo], [hi - ybar]], fmt="s", color=COLORS["red"], capsize=5, label="mean and 95% CI")
ax1.axvline(TRUE_MU, color="black", ls="--", label="truth"); ax1.set_ylim(-0.5, 1); ax1.set_yticks([]); ax1.legend(fontsize=8, loc="upper left")
ax1.set_title("One sample, one interval")
zz = np.linspace(-4, 4, 300); ax2.plot(zz, st.norm.pdf(zz), color=COLORS["grey"], label="normal"); ax2.plot(zz, st.t.pdf(zz, n - 1), color=COLORS["purple"], label="t, 15 df")
ax2.axvline(1.96, color=COLORS["grey"], ls=":"); ax2.axvline(crit, color=COLORS["purple"], ls=":"); ax2.legend(fontsize=8); ax2.set_xlabel("standardised distance")
show(fig, "build_ci")

# %% [markdown]
# **What you see.** The interval is the sample mean plus or minus a critical
# value times the SE. Because $s$ is estimated from only 16 values, the $t$
# distribution has heavier tails than the normal, so its critical value (2.13)
# is a little larger than 1.96.
#

# %% [markdown]
# ## 2. What "95% confident" means
#
# **What this cell does.** Defines a function `ci()` that returns an interval,
# builds 10,000 intervals at four confidence levels and counts how often each
# contains the truth, then draws 50 of them.
# **Output:** a coverage table and a figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `def ci(x, level=0.95): ... return lo, hi` | `ci <- function(x, level = 0.95) { ...; c(lo, hi) }` | a function with a default argument that returns two numbers |

# %%
def ci(x, level=0.95):
    """t-interval for the mean of x."""
    se_ = x.std(ddof=1) / np.sqrt(len(x))
    c = st.t.ppf(0.5 + level / 2, len(x) - 1)
    return x.mean() - c * se_, x.mean() + c * se_

rows = []
for level in [0.80, 0.90, 0.95, 0.99]:
    hits = sum(l <= TRUE_MU <= h for l, h in (ci(rng.normal(TRUE_MU, TRUE_SIGMA, 16), level) for _ in range(10_000)))
    rows.append({"level": level, "fraction of 10,000 intervals containing mu": hits / 10_000})
show_table(pd.DataFrame(rows))
fig, ax = plt.subplots(figsize=(7.5, 4.5))
for i in range(50):
    l, h = ci(rng.normal(TRUE_MU, TRUE_SIGMA, 16))
    ok = l <= TRUE_MU <= h
    ax.plot([l, h], [i, i], color=COLORS["blue"] if ok else COLORS["red"], lw=1.2 if ok else 2.5)
ax.axvline(TRUE_MU, color="black", ls="--")
ax.set_yticks([]); ax.set_xlabel("value"); ax.set_ylabel("50 repeat experiments")
ax.set_title("95% intervals from 50 experiments: red ones miss mu")
show(fig, "coverage")

# %% [markdown]
# **What you see.** Each level delivers its promise. In the picture about 1 in
# 20 intervals (red) misses. The correct reading is about the **method**: "if I
# repeated this experiment, 95% of the intervals I built would contain $\mu$".
# The common reading, "95% [probability](../../../glossary.md#probability) that $\mu$ is in *my* interval", is wrong:
# your interval is now fixed, and $\mu$ either is in it or is not. (That
# statement is a Bayesian [credible interval](../../../glossary.md#credible-interval), Topic 33.)
#
# ## 3. Read the width, not just whether it excludes zero
#
# **What this cell does.** Two studies, both "not significant": a large precise
# one (estimate 0.1, SE 0.15) and a small noisy one (estimate 2.5, SE 1.55). It
# computes their intervals and p-values and draws them.

# %%
studies = pd.DataFrame({"study": ["large, precise", "small, noisy"], "estimate": [0.1, 2.5], "SE": [0.15, 1.55]})
studies["CI low"] = studies["estimate"] - 1.96 * studies["SE"]
studies["CI high"] = studies["estimate"] + 1.96 * studies["SE"]
studies["p"] = 2 * st.norm.sf(np.abs(studies["estimate"] / studies["SE"]))
show_table(studies)
fig, ax = plt.subplots(figsize=(7.5, 2.6))
for i, r in studies.iterrows():
    ax.plot([r["CI low"], r["CI high"]], [i, i], color=[COLORS["blue"], COLORS["red"]][i], lw=5)
    ax.plot(r["estimate"], i, "ko")
ax.axvline(0, color="black", ls="--")
ax.set_yticks([0, 1], studies["study"]); ax.set_ylim(-0.6, 1.6); ax.set_xlabel("effect")
ax.set_title("Both cross zero; only the width tells them apart")
show(fig, "width")

# %% [markdown]
# **What you see.** The precise study rules out anything bigger than about 0.4:
# an informative result ("the effect, if any, is small"). The noisy study is
# compatible with 0, with 2 and with 5: absence of evidence, not evidence of
# absence. Writing both as "no significant difference" throws away what
# distinguishes them.
#
# ## 4. What a p-value is
#
# Assume nothing is going on ($H_0$, the
# [null hypothesis](../../../glossary.md#null-and-alternative-hypothesis)); ask how
# surprising your data would be (eqs. (0.37)-(0.38)):
#
# $$T = \frac{\text{estimate} - \text{value under } H_0}{\mathrm{SE}(\text{estimate})}, \qquad p = P\big(|T| \ge |t_{\text{obs}}| \ \big|\ H_0 \text{ true}\big)$$
#
# where $T$ is the [test statistic](../../../glossary.md#test-statistic) and
# $t_{\text{obs}}$ its value in your data. A **permutation test** computes this
# probability directly: if the group labels are meaningless under $H_0$,
# shuffling them shows the differences chance alone produces.
#
# **What this cell does.** Two groups of 14 with a real shift of 2.4. It shuffles
# the pooled values 20,000 times, recomputes the difference each time, and counts
# how often chance matches the observed difference; then compares with a [t-test](../../../glossary.md#t-test).
# **Output:** two p-values and a [histogram](../../../glossary.md#histogram).
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `np.concatenate([a, b])` | `c(a, b)` | join two vectors |
# | `rng.permutation(x)` | `sample(x)` | the same values in a random order |

# %%
NPG, SHIFT = 14, 2.4
ga = rng.normal(50, 2, NPG); gb = rng.normal(50 + SHIFT, 2, NPG)
obs = gb.mean() - ga.mean()
pooled = np.concatenate([ga, gb])
null_diffs = np.empty(20_000)
for i in range(20_000):
    perm = rng.permutation(pooled)
    null_diffs[i] = perm[NPG:].mean() - perm[:NPG].mean()
p_perm = np.mean(np.abs(null_diffs) >= abs(obs))
print(f"observed difference = {obs:+.3f}")
print(f"p (permutation) = {p_perm:.4f};  p (t-test) = {st.ttest_ind(gb, ga).pvalue:.4f}")
fig, ax = plt.subplots()
ax.hist(null_diffs, bins=80, color=COLORS["grey"], alpha=0.7, label="differences from shuffled labels")
ax.axvline(obs, color=COLORS["red"], lw=2, label=f"observed {obs:+.2f}")
ax.axvline(-obs, color=COLORS["red"], lw=1, ls="--")
ax.set_xlabel("difference in means"); ax.set_ylabel("shuffles"); ax.legend()
ax.set_title("The p-value is the share of shuffles beyond the red lines")
show(fig, "permutation")

# %% [markdown]
# **What you see.** Shuffled labels almost never produce a difference as large
# as the observed one, so $p$ is tiny, and the t-test agrees. Read the
# definition off the picture: $p = P(\text{data this extreme} \mid H_0)$. It is
# **not** $P(H_0 \mid \text{data})$ (F2, section 5; problem 2 below).
#
# ## 5. Several kinds of p-value for one comparison
#
# **What this cell does.** Tests one comparison (14 vs 14, true shift 0.9) five
# ways and lists what each assumes. **Output:** a table.

# %%
a = rng.normal(0.0, 1.0, 14); b = rng.normal(0.9, 1.0, 14)
pool = np.concatenate([a, b]); ob = b.mean() - a.mean()
nd = np.array([(lambda q: q[14:].mean() - q[:14].mean())(rng.permutation(pool)) for _ in range(20_000)])
boot = np.array([rng.choice(b, 14).mean() - rng.choice(a, 14).mean() for _ in range(20_000)])
show_table(pd.DataFrame({
    "method": ["Student t-test", "Welch t-test", "permutation", "Mann-Whitney (ranks)", "bootstrap"],
    "assumes": ["normal, equal variances", "normal", "labels exchangeable", "nothing about shape",
                "sample represents population"],
    "p": [st.ttest_ind(a, b).pvalue, st.ttest_ind(a, b, equal_var=False).pvalue, np.mean(np.abs(nd) >= abs(ob)),
          st.mannwhitneyu(a, b).pvalue, 2 * min(np.mean(boot <= 0), np.mean(boot >= 0))]}), digits=4)

# %% [markdown]
# **What you see.** On clean data they agree closely. They diverge when their
# assumptions diverge (skew, [outliers](../../../glossary.md#outlier), structure). A permutation must shuffle
# **within** the design's structure (within batches, within pairs), or it builds
# the wrong null (exercise E2).
#
# %% [markdown]
# **What this cell does.** Plots the five p-values for the same comparison on
# a log scale, with the 0.05 line. **Output:** a figure.

# %%
p_list = [st.ttest_ind(a, b).pvalue, st.ttest_ind(a, b, equal_var=False).pvalue, np.mean(np.abs(nd) >= abs(ob)),
          st.mannwhitneyu(a, b).pvalue, 2 * min(np.mean(boot <= 0), np.mean(boot >= 0))]
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.barh(["Student t", "Welch t", "permutation", "Mann-Whitney", "bootstrap"], p_list, color=COLORS["blue"])
ax.axvline(0.05, ls="--", color=COLORS["red"], label="0.05"); ax.set_xscale("log"); ax.invert_yaxis(); ax.set_xlabel("p-value (log scale)")
ax.legend(fontsize=8); ax.set_title("Different assumptions, similar answers")
show(fig, "p_kinds")

# %% [markdown]
# **What you see.** All five methods agree roughly here because the data are
# well behaved; they differ in what they assume, which matters when data are
# skewed, small or unequal in spread.
#
# ## 6. One-sided tests and p-hacking
#
# A one-sided p-value is half the two-sided one when the effect goes the
# predicted way; it is legitimate only if declared in advance. Trying several
# analyses and reporting the smallest p inflates the false positive rate.
#
# **What this cell does.** 5,000 experiments with **no** real difference, each
# analysed four ways (two-sided t, each one-sided t, [Mann-Whitney](../../../glossary.md#mann-whitney-test)). Compares
# "decide in advance" with "report the smallest of four". **Output:** a table and
# a bar chart.

# %%
honest = hacked = 0
for _ in range(5000):
    x = rng.normal(0, 1, 15); y = rng.normal(0, 1, 15)
    ps = [st.ttest_ind(x, y).pvalue, st.ttest_ind(x, y, alternative="less").pvalue,
          st.ttest_ind(x, y, alternative="greater").pvalue, st.mannwhitneyu(x, y).pvalue]
    honest += ps[0] < 0.05; hacked += min(ps) < 0.05
rates = pd.DataFrame({"strategy": ["pre-specified test", "smallest of 4 analyses"],
                      "false positive rate": [honest / 5000, hacked / 5000]})
show_table(rates)
fig, ax = plt.subplots(figsize=(6, 3))
ax.bar(rates["strategy"], rates["false positive rate"], color=[COLORS["blue"], COLORS["red"]])
ax.axhline(0.05, color="black", ls="--"); ax.set_ylabel("false positive rate")
ax.set_title("Nothing is going on in any experiment")
show(fig, "p_hacking")

# %% [markdown]
# **What you see.** The pre-specified test keeps 5%; picking the best of four
# roughly doubles it. A p-value describes the procedure that produced it, and
# "try things until one works" does not have a 5% error rate. Decide the
# analysis before seeing the [outcome](../../../glossary.md#outcome).
#
# ## 7. Two kinds of error, and many tests at once
#
# (eqs. (0.39)-(0.40)):
#
# $$\alpha = P(\text{reject } H_0 \mid H_0 \text{ true}), \qquad \beta = P(\text{do not reject } H_0 \mid H_0 \text{ false}), \qquad \mathrm{FWER} = 1 - (1 - \alpha)^{G}$$
#
# where $\alpha$ is the [significance level](../../../glossary.md#significance-level)
# (type I error rate), $\beta$ the type II error rate, $1 - \beta$ the power, and
# FWER the [family-wise error rate](../../../glossary.md#family-wise-error-rate):
# the chance of at least one false positive among $G$ independent null tests.
#
# **What this cell does.** For several $\alpha$ it measures the false positive rate
# (no effect) and power (true effect of 1 SD, $n = 15$ per group), and plots
# the FWER against $G$. **Output:** a table and a two-panel figure.

# %%
rows = []
for alpha in [0.20, 0.10, 0.05, 0.01, 0.001]:
    fp = np.mean([st.ttest_ind(rng.normal(0, 1, 15), rng.normal(0, 1, 15)).pvalue < alpha for _ in range(3000)])
    tp = np.mean([st.ttest_ind(rng.normal(0, 1, 15), rng.normal(1, 1, 15)).pvalue < alpha for _ in range(3000)])
    rows.append({"alpha": alpha, "type I rate": fp, "power": tp})
errs = pd.DataFrame(rows)
show_table(errs)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
ax[0].plot(errs["type I rate"], errs["power"], "o-", color=COLORS["purple"])
for _, r in errs.iterrows():
    ax[0].annotate(f"alpha = {r['alpha']}", (r["type I rate"], r["power"]), fontsize=8, xytext=(5, -10), textcoords="offset points")
ax[0].set_xlabel("false positive rate"); ax[0].set_ylabel("power"); ax[0].set_title("Stricter alpha: fewer false alarms, less power")
G = np.arange(1, 101)
ax[1].plot(G, 1 - 0.95 ** G, color=COLORS["red"], lw=2)
ax[1].set_xlabel("number of null tests G"); ax[1].set_ylabel("P(at least one p < 0.05)")
ax[1].set_title("FWER = 1 - 0.95^G")
show(fig, "errors")

# %% [markdown]
# **What you see.** The type I rate equals $\alpha$ by construction; lowering
# $\alpha$ also lowers power. With 14 null tests the chance of at least one
# false positive already passes 50%; with 20,000 genes it is certain, which is
# why genomics controls the [false discovery rate](../../../glossary.md#false-discovery-rate) instead (Topic 8). 0.05 is a
# convention, not a law.
#
# # Problems
#
# ## Problem 1: Does the interval still work on ugly data?
#
# The t-interval assumes the mean is roughly normal. Here is a [skewed](../../../glossary.md#skewness)
# ([log-normal](../../../glossary.md#log-normal-distribution)) [population](../../../glossary.md#population) whose true mean we know:
#
# **What this cell does.** Computes the true mean of a log-normal population
# from its formula (eq. (0.26)), draws 100,000 values to show the population's
# shape, and marks the true mean. **Output:** a figure.

# %%
pop_mean = np.exp(0 + 1.2 ** 2 / 2)          # mean of a log-normal, eq. (0.26)
draws = rng.lognormal(0, 1.2, 100_000)
fig, ax = plt.subplots(figsize=(7, 3))
ax.hist(draws[draws < 12], bins=80, color=COLORS["purple"])
ax.axvline(pop_mean, color=COLORS["red"], lw=2, label=f"true mean {pop_mean:.2f}")
ax.legend(); ax.set_title("A skewed population"); ax.set_xlabel("value")
show(fig, "skewed_population")

# %% [markdown]
# **Your task.** For $n$ = 5, 15, 50, 200, build 5,000 95% intervals with `ci()`
# and record how often they contain `pop_mean`.
#
# **What you should see.** Coverage well below 95% at small $n$ (about 80% at
# $n = 5$), approaching 95% as $n$ grows: the [CLT](../../../glossary.md#central-limit-theorem) at work.

# %%
with exercise():
    rows = []
    for n in [5, 15, 50, 200]:
        hits = 0
        for _ in range(5000):
            l, h = ci(rng.lognormal(0, 1.2, ___))
            hits += l <= ___ <= h
        rows.append({"n": n, "coverage": hits / 5000})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for n in [5, 15, 50, 200]:
#     hits = 0
#     for _ in range(5000):
#         l, h = ci(rng.lognormal(0, 1.2, n))
#         hits += l <= pop_mean <= h
#     rows.append({"n": n, "coverage": hits / 5000})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** With skewed data and small $n$ the mean is itself skewed, so
# the symmetric interval misses too often, mostly on one side. Remedies: analyse
# on the log scale, or use a [bootstrap](../../../glossary.md#bootstrap) interval (Topic 5).
#
# ## Problem 2: The p-value is not the probability you are wrong
#
# Suppose only 10% of the hypotheses a lab tests are true, with power 50%.
#
# **Your task.** Simulate 20,000 experiments: each is true with probability 0.1;
# a true effect gives $p < 0.05$ half the time, a null one 5% of the time. Among
# the significant results, what fraction are null?
#
# **Hint.** A null experiment is significant with probability 0.05; a true one
# with probability 0.5 (the power).
#
# **What you should see.** About 47% of "significant" findings are false,
# matching $\alpha(1-\pi)/[\alpha(1-\pi) + (1-\beta)\pi] = 0.045/0.095$ (Topic 6,
# eq. (6.4)).

# %%
with exercise():
    true_effect = rng.random(20_000) < ___
    significant = np.where(true_effect, rng.random(20_000) < 0.5, rng.random(20_000) < ___)
    print(f"significant results: {significant.sum()}")
    print(f"fraction of significant results that are null: {np.mean(~true_effect[significant]):.3f}")
## SOLUTION (uncomment to check)
# true_effect = rng.random(20_000) < 0.1
# significant = np.where(true_effect, rng.random(20_000) < 0.5, rng.random(20_000) < 0.05)
# print(f"significant results: {significant.sum()}")
# print(f"fraction of significant results that are null: {np.mean(~true_effect[significant]):.3f}")

# %% [markdown]
# **Explanation.** $p < 0.05$ controls $P(\text{significant} \mid H_0)$, not
# $P(H_0 \mid \text{significant})$. With low prior plausibility and modest
# power, nearly half of significant findings are false: the screening-test
# result of F2 again.
#
# ## Problem 3: Optional stopping
#
# A common practice: test after every 5 new samples per group and stop as soon
# as $p < 0.05$ (or at 100 per group).
#
# **Your task.** Simulate 2,000 such studies with **no** real effect and report
# the fraction that end "significant".
#
# **Hints.** Add 5 values to each group per step with
# `np.append(x, rng.normal(0, 1, 5))`; test with
# `st.ttest_ind(x, y).pvalue`.
#
# **What you should see.** Far more than 5% (around 20 to 25%).

# %%
with exercise():
    stopped_sig = 0
    for _ in range(2000):
        x, y = rng.normal(0, 1, 5), rng.normal(0, 1, 5)
        while len(x) <= 100:
            if st.ttest_ind(x, y).pvalue < ___:
                stopped_sig += 1
                break
            x = np.append(x, rng.normal(0, 1, ___)); y = np.append(y, rng.normal(0, 1, 5))
    print(f"false positive rate with optional stopping: {stopped_sig / 2000:.3f}")
## SOLUTION (uncomment to check)
# stopped_sig = 0
# for _ in range(2000):
#     x, y = rng.normal(0, 1, 5), rng.normal(0, 1, 5)
#     while len(x) <= 100:
#         if st.ttest_ind(x, y).pvalue < 0.05:
#             stopped_sig += 1
#             break
#         x = np.append(x, rng.normal(0, 1, 5)); y = np.append(y, rng.normal(0, 1, 5))
# print(f"false positive rate with optional stopping: {stopped_sig / 2000:.3f}")

# %% [markdown]
# **Explanation.** Each look is another chance to cross 0.05 by luck; 20 looks
# push the error rate to about 20%, and unlimited looks guarantee significance
# eventually. Fix the sample size in advance, or use a design built for
# interim looks.
#
# ## What to take away
#
# 1. A 95% CI is a **procedure** that captures the truth 95% of the time.
# 2. Read the **width**: "not significant" can mean "small" or "unknown".
# 3. A p-value is $P(\text{data this extreme} \mid H_0)$, never
#    $P(H_0 \mid \text{data})$.
# 4. Many kinds of p-value exist; each has assumptions.
# 5. Flexibility (p-hacking, optional stopping) destroys the error rate.
# 6. $\alpha$ trades against power; many tests need multiplicity control.
#
# **Next:** [F6 Connecting variables](F6_connecting_variables.ipynb).
