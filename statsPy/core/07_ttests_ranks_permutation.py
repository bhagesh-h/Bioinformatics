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
# **Curriculum link:** `stats.md` -> Topic 7, equations (7.1)-(7.7a)
# ([Topic 7](../../../stats.md#topic-7-t-tests-rank-tests-and-permutation-tests))
# **Assumes:** `06`.
#
# **Next:** [Module 08 Multiple testing](08_multiple_testing.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | paired, pooled and Welch [t-tests](../../../glossary.md#t-test) from their formulas, eqs. (7.1)-(7.4) | writing a test function |
# | why Welch is the safe default | `st.ttest_ind(..., equal_var=False)` |
# | a t-test is a [linear model](../../../glossary.md#linear-regression), eq. (7.5) | `smf.ols` |
# | what [Mann-Whitney](../../../glossary.md#mann-whitney-test) tests: $P(Y_1 > Y_2)$, eqs. (7.6)-(7.7) | ranks (`st.rankdata`) |
# | exact sign-flip [permutation](../../../glossary.md#permutation-test) for pairs, eq. (7.7a) | enumerating all sign patterns |
#
# **Where this fits.** Module 06 built the general logic of tests; here it is
# applied to two-group comparisons with t-tests, rank tests and permutation
# tests, with their assumptions. Omics runs thousands of such tests at once,
# which is the problem of Module 08.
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
import sys, pathlib, itertools
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "stats.md").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.formula.api as smf

OUT = setup("07_ttests_ranks_permutation")
rng = np.random.default_rng(7)

# %% [markdown]
# ## 1. The three t-tests from their formulas
#
# Paired (7.1), pooled (7.2) and Welch (7.3)-(7.4):
#
# $$t = \frac{\bar{d}}{s_d/\sqrt{n}}, \qquad t = \frac{\bar{y}_1 - \bar{y}_2}{s_p\sqrt{1/n_1 + 1/n_2}}, \qquad t_W = \frac{\bar{y}_1 - \bar{y}_2}{\sqrt{s_1^2/n_1 + s_2^2/n_2}}, \quad \nu = \frac{\left(s_1^2/n_1 + s_2^2/n_2\right)^{2}}{\frac{(s_1^2/n_1)^2}{n_1-1} + \frac{(s_2^2/n_2)^2}{n_2-1}}$$
#
# where $\bar d$, $s_d$ are the mean and SD of $n$ paired differences, $s_p$ the
# pooled SD, $s_1^2, s_2^2$ the group [variances](../../../glossary.md#variance) and $\nu$ Welch's degrees of
# freedom (non-integer).
#
# **What this cell does.** Writes Welch's test from the formula and checks it
# against the built-in function; also shows that a paired t-test is a one-sample
# test on differences. **Output:** a table.

# %%
def welch(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    t = (a.mean() - b.mean()) / np.sqrt(va + vb)
    nu = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    return t, nu, 2 * st.t.sf(abs(t), nu)
a = rng.normal(1, 1, 8); b = rng.normal(0, 2, 20)
t_, nu_, p_ = welch(a, b)
pre = rng.normal(10, 2, 10); post = pre + rng.normal(0.8, 0.7, 10)
show_table(pd.DataFrame({"test": ["Welch by hand", "Welch built in", "paired", "one-sample on differences"],
                         "t": [t_, st.ttest_ind(a, b, equal_var=False).statistic, st.ttest_rel(post, pre).statistic,
                               st.ttest_1samp(post - pre, 0).statistic],
                         "p": [p_, st.ttest_ind(a, b, equal_var=False).pvalue, st.ttest_rel(post, pre).pvalue,
                               st.ttest_1samp(post - pre, 0).pvalue]}), digits=5)
print(f"Welch df = {nu_:.2f} (not an integer)")

# %% [markdown]
# **What you see.** The hand-written test matches the library exactly, and the
# paired test *is* the one-sample test on differences.
#
# ### Why Welch should be the default
#
# **What this cell does.** With $n_1 = 5$, $n_2 = 20$ and no true difference,
# varies the SD of the small group and records the false positive rates of the
# pooled t, Welch and Mann-Whitney tests. **Output:** a figure.

# %%
ratios = [1, 1.5, 2, 3, 4]; res = {"pooled t": [], "Welch": [], "Mann-Whitney": []}
for r in ratios:
    A = rng.normal(0, r, (4000, 5)); B = rng.normal(0, 1, (4000, 20))
    res["pooled t"].append((st.ttest_ind(A, B, axis=1).pvalue < .05).mean())
    res["Welch"].append((st.ttest_ind(A, B, axis=1, equal_var=False).pvalue < .05).mean())
    res["Mann-Whitney"].append((st.mannwhitneyu(A, B, axis=1).pvalue < .05).mean())
fig, ax = plt.subplots(figsize=(7, 3.5))
for (k, v), c in zip(res.items(), ["red", "blue", "orange"]):
    ax.plot(ratios, v, "o-", color=COLORS[c], label=k)
ax.axhline(0.05, color="black", ls="--"); ax.set_xlabel("SD of the small group / SD of the large group")
ax.set_ylabel("false positive rate"); ax.legend(); ax.set_title("Unequal spread and unequal n: only Welch holds 5%")
show(fig, "welch_calibration")

# %% [markdown]
# **What you see.** When the small group is the noisier one, the pooled t-test
# and Mann-Whitney reject far more than 5%; Welch stays at 5%. Welch costs almost
# nothing when variances are equal, so use it by default.
#
# ## 2. A t-test is a linear model
#
# Coding $x_i = 1$ for group 2 and 0 for group 1 (eq. (7.5)):
#
# $$y_i = \beta_0 + \beta_1 x_i + \varepsilon_i, \qquad \hat\beta_1 = \bar{y}_2 - \bar{y}_1$$
#
# **What this cell does.** Fits the regression and the pooled t-test on the same
# data. **Output:** estimate, t and p from both.

# %%
g = pd.DataFrame({"x": np.repeat([0, 1], 12)}); g["y"] = 5 + 1.0 * g["x"] + rng.normal(0, 1.5, 24)
f = smf.ols("y ~ x", g).fit(); tt = st.ttest_ind(g.y[g.x == 1], g.y[g.x == 0])
show_table(pd.DataFrame({"method": ["regression slope", "pooled t-test"],
                         "estimate": [f.params["x"], g.y[g.x == 1].mean() - g.y[g.x == 0].mean()],
                         "t": [f.tvalues["x"], tt.statistic], "p": [f.pvalues["x"], tt.pvalue]}), digits=6)

# %% [markdown]
# **What you see.** Identical to machine precision. Everything that follows
# ([ANOVA](../../../glossary.md#anova), [covariates](../../../glossary.md#covariate), limma) extends this model.
#
# %% [markdown]
# **What this cell does.** Plots the 24 values against the group code (0 or
# 1), the two group means, and the regression line through them. **Output:** a
# figure.

# %%
fig, ax = plt.subplots(figsize=(5.5, 3.6))
ax.scatter(g.x + rng.uniform(-0.05, 0.05, 24), g.y, color=COLORS["blue"], s=18)
ax.plot([0, 1], [f.params["Intercept"], f.params["Intercept"] + f.params["x"]], color=COLORS["red"], lw=2, label=f"slope = {f.params['x']:.2f} = difference in means")
ax.set_xticks([0, 1], ["group 0", "group 1"]); ax.set_ylabel("y"); ax.legend(fontsize=8); ax.set_title("A two-group comparison is a straight line")
show(fig, "ttest_as_lm")

# %% [markdown]
# **What you see.** With $x$ coded 0 and 1 the regression line joins the two
# group means, so its slope is the difference in means and its t-test is the
# pooled t-test.
#
# ## 3. What Mann-Whitney actually tests
#
# Rank all $N = n_1 + n_2$ values; $R_1$ is the rank sum of group 1
# (eqs. (7.6)-(7.7)):
#
# $$U_1 = R_1 - \frac{n_1(n_1+1)}{2}, \qquad \frac{U_1}{n_1 n_2} = \widehat{\Pr}(Y_1 > Y_2) + \tfrac{1}{2}\widehat{\Pr}(Y_1 = Y_2) = \widehat{\mathrm{AUC}}$$
#
# where $U_1$ counts the pairs in which the group-1 value is larger. It tests
# $P(Y_1 > Y_2) = 0.5$, which is a median test only if the two shapes are
# identical.
#
# **What this cell does.** Two groups with the **same median** (0) but different
# shapes (one symmetric, one [skewed](../../../glossary.md#skewness) right with a long tail), $n = 200$ each.
# Computes the medians, $\widehat{\Pr}(Y_1 > Y_2)$ and the Mann-Whitney [p-value](../../../glossary.md#p-value),
# and plots both distributions. **Output:** a table and a figure.

# %%
y1 = rng.normal(0, 1, 200)
y2 = rng.exponential(1, 200) - np.log(2)                 # median exactly 0, right-skewed
U = st.mannwhitneyu(y1, y2)
show_table(pd.DataFrame({"quantity": ["median group 1", "median group 2", "P(Y1 > Y2) = U / (n1 n2)", "Mann-Whitney p"],
                         "value": [np.median(y1), np.median(y2), U.statistic / (200 * 200), U.pvalue]}), digits=4)
fig, ax = plt.subplots()
bins = np.linspace(-3.5, 4, 60)
ax.hist(y1, bins=bins, alpha=0.6, color=COLORS["blue"], label="group 1 (normal)")
ax.hist(y2, bins=bins, alpha=0.6, color=COLORS["red"], label="group 2 (skewed)")
ax.axvline(0, color="black", lw=2, label="both medians = 0"); ax.legend()
ax.set_title("Same medians, different shapes"); ax.set_xlabel("value")
show(fig, "mann_whitney")

# %% [markdown]
# **What you see.** The medians agree, yet $P(Y_1 > Y_2)$ is not 0.5 and the
# p-value may be small: Mann-Whitney detected a difference in *distribution*,
# not in medians. Report it as a probabilistic index (an [AUC](../../../glossary.md#auc)), not as "the
# medians differ".
#
# ## 4. Exact permutation for paired data
#
# Under $H_0$ each paired difference is equally likely to be positive or
# negative, so flipping signs gives the null distribution (eq. (7.7a)):
#
# $$p = \frac{\#\big\{\mathbf{s} \in \{-1,+1\}^n : \big|\sum_i s_i d_i\big| \ge \big|\sum_i d_i\big|\big\}}{2^n}$$
#
# where $d_i$ are the $n$ differences and $\mathbf s$ a choice of sign for each.
#
# **What this cell does.** For 8 paired differences, enumerates all $2^8 = 256$
# sign patterns, plots the null distribution of $\sum s_i d_i$ and compares the
# exact p-value with the paired t-test.
#
# **New code.** `itertools.product([-1, 1], repeat=8)` lists all 256 sign patterns.

# %%
d = post[:8] - pre[:8]
signs = np.array(list(itertools.product([-1, 1], repeat=8)))
null = signs @ d
p_exact = np.mean(np.abs(null) >= abs(d.sum()))
print(f"exact sign-flip p = {p_exact:.4f};  paired t-test p = {st.ttest_1samp(d, 0).pvalue:.4f}")
fig, ax = plt.subplots(figsize=(7, 3.2))
ax.hist(null, bins=40, color=COLORS["grey"]); ax.axvline(d.sum(), color=COLORS["red"], lw=2, label="observed sum")
ax.axvline(-d.sum(), color=COLORS["red"], ls="--"); ax.legend(); ax.set_xlabel("sum of signed differences")
ax.set_title("All 256 sign patterns: the exact null distribution")
show(fig, "sign_flip")

# %% [markdown]
# **What you see.** The exact p-value is close to the t-test's. With 8 pairs the
# smallest possible [two-sided](../../../glossary.md#one-sided-and-two-sided-tests) p is $2/256$: exact tests have a granular set of
# possible p-values. Permutation is exact only when the permuted units are
# exchangeable under $H_0$ (never shuffle cells across donors).
#
# # Problems
#
# ## Problem 1: Welch degrees of freedom
#
# **Your task.** Using `welch()`, compute $\nu$ for (a) two groups of 10 with
# equal SD and (b) $n_1 = 5$ with SD 4 and $n_2 = 30$ with SD 1.
#
# **What you should see.** About 18 in (a); close to 4 in (b): Welch uses the
# small, noisy group's [degrees of freedom](../../../glossary.md#degrees-of-freedom).

# %%
with exercise():
    nu_a = welch(rng.normal(0, 1, 10), rng.normal(0, 1, 10))[1]
    nu_b = welch(rng.normal(0, ___, 5), rng.normal(0, 1, ___))[1]
    print(f"(a) nu = {nu_a:.1f};  (b) nu = {nu_b:.1f}")
## SOLUTION (uncomment to check)
# nu_a = welch(rng.normal(0, 1, 10), rng.normal(0, 1, 10))[1]
# nu_b = welch(rng.normal(0, 4, 5), rng.normal(0, 1, 30))[1]
# print(f"(a) nu = {nu_a:.1f};  (b) nu = {nu_b:.1f}")

# %% [markdown]
# **Explanation.** When one group dominates the SE, its degrees of freedom
# dominate $\nu$, and the critical value widens accordingly.
#
# ## Problem 2: Mann-Whitney as an AUC
#
# **Your task.** Compute $\widehat{\Pr}(Y_1 > Y_2)$ directly by comparing every
# pair (for `y1`, `y2` of section 3) and check it equals $U/(n_1 n_2)$.
#
# **Hint.** All pairwise comparisons: `y1[:, None] > y2[None, :]`.
#
# **What you should see.** Two identical numbers: the pairwise proportion equals $U/(n_1 n_2)$.

# %%
with exercise():
    auc = np.mean(y1[:, None] > ___[None, :])
    print(f"pairwise P(Y1 > Y2) = {auc:.4f};  U / (n1 n2) = {st.mannwhitneyu(y1, y2).statistic / 40000:.4f}")
## SOLUTION (uncomment to check)
# auc = np.mean(y1[:, None] > y2[None, :])
# print(f"pairwise P(Y1 > Y2) = {auc:.4f};  U / (n1 n2) = {st.mannwhitneyu(y1, y2).statistic / 40000:.4f}")

# %% [markdown]
# **Explanation.** They are identical: the Mann-Whitney statistic is the ROC AUC
# of Topic 31.
#
# ## What to take away
#
# 1. Paired t = one-sample t on differences; Welch is the safe two-sample default.
# 2. A t-test is a linear model with a 0/1 predictor.
# 3. Mann-Whitney tests $P(Y_1 > Y_2)$, not medians.
# 4. Permutation tests are exact under exchangeability.
#
# **Next:** [Module 08](08_multiple_testing.ipynb).
