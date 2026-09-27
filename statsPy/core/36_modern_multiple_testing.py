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
# **Curriculum link:** `stats.md` -> Topic 36, equations (36.1)-(36.6)
# ([Topic 36](../../../stats.md#topic-36-multiple-testing-beyond-benjamini-hochberg))
# **Assumes:** `08`.
#
# **Next:** [Module 37 Measurement error](37_measurement_error_and_regression.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [weighted BH](../../../glossary.md#weighted-bh-and-independent-filtering), eq. (36.1); covariate-based weights with cross-fitting, eq. (36.2) | binning a [covariate](../../../glossary.md#covariate); per-bin estimates |
# | why weights must not peek at the [p-values](../../../glossary.md#p-value) | repeated simulation of an error rate |
# | what BH promises under dependence: the [FDP](../../../glossary.md#false-discovery-proportion) lottery | a shared factor to create [correlation](../../../glossary.md#correlation) |
# | [e-values](../../../glossary.md#e-value-multiple-testing) and e-BH, eq. (36.3)-(36.4) | likelihood-ratio e-values |
# | [knockoffs](../../../glossary.md#knockoff-filter), eq. (36.5)-(36.6) | building fake copies of features |
#
# The story: [BH](../../../glossary.md#benjamini-hochberg) treats every gene alike and says nothing about how
# variable the realised false discovery proportion is. When some genes are more
# likely to be real, or tests are correlated, or features are selected in a
# regression, there are better tools.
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

OUT = setup("36_modern_multiple_testing")
rng = np.random.default_rng(36)

def bh(p, alpha=0.05):
    """Benjamini-Hochberg: True for rejected hypotheses (p may be weighted, even > 1)."""
    m = len(p); o = np.argsort(p)
    ok = np.flatnonzero(p[o] <= alpha * np.arange(1, m + 1) / m)
    rej = np.zeros(m, bool)
    if len(ok): rej[o[:ok.max() + 1]] = True
    return rej

# %% [markdown]
# ## 1. A screen in which power depends on a covariate
#
# In RNA-seq, highly expressed genes have more reads, so a real change is easier
# to detect. Mean expression is known **before** testing and is unrelated to
# the p-value when the null is true: an ideal covariate.
#
# **What this cell does.** Simulates 10,000 genes with log10 mean expression
# between 0 and 4; 10% are truly changed, with a signal that grows with
# expression; computes [two-sided](../../../glossary.md#one-sided-and-two-sided-tests) z-test p-values and draws their [histograms](../../../glossary.md#histogram) in
# three expression bands. **Output:** a figure.

# %%
m = 10000
logmean = rng.uniform(0, 4, m); true = rng.uniform(size=m) < 0.1
z = rng.normal(np.where(true, 0.5 + 0.9 * logmean, 0), 1)
p = 2 * st.norm.sf(np.abs(z))
band = np.digitize(logmean, [4 / 3, 8 / 3])
fig, axs = plt.subplots(1, 3, figsize=(11, 3.3), sharey=True)
for b, ax in enumerate(axs):
    ax.hist(p[band == b], bins=20, color=COLORS["blue"])
    ax.set_title(["low", "middle", "high"][b] + " mean expression"); ax.set_xlabel("p-value")
axs[0].set_ylabel("genes")
show(fig, "p_by_covariate")

# %% [markdown]
# **What you see.** All three bands have the same flat floor (the true nulls),
# but the spike near 0 grows with expression: the low band carries almost no
# detectable signal and only adds to the multiple-testing burden.
#
# ## 2. Filtering and weighting
#
# **Weighted BH.** Give hypothesis $i$ a weight $w_i \ge 0$ with (eq. (36.1))
#
# $$\frac1m\sum_{i=1}^m w_i = 1$$
#
# where $m$ is the number of hypotheses, and apply BH to $p_i/w_i$. A weight of
# 2 halves a p-value; the average must be 1 so the error budget balances. [FDR](../../../glossary.md#false-discovery-rate)
# control holds for any weights chosen **independently of the p-values**.
#
# **Independent filtering** is the special case of weights 0 (dropped) or a
# constant. **IHW** learns smooth weights by cross-weighting (eq. (36.2)):
# hypotheses are split into folds and the weights for fold $k$ are learned only
# from the other folds. IHW chooses weights that maximise rejections; to keep
# the code short we use a simpler rule with the same cross-fitting: weight each
# expression bin by its estimated fraction of real effects,
# $\hat\pi_1 = 1 - \hat\pi_0$ (Storey, eq. (8.9)), learned on the other fold.
#
# **What this cell does.** Compares plain BH, filtering out the lowest 40% of
# expression, and cross-fitted weights (10 bins, 2 folds). Because this is a
# simulation we know the truth and can compute each method's FDP.
# **Output:** a two-panel figure and a table.

# %%
bins = np.digitize(logmean, np.quantile(logmean, np.linspace(0.1, 0.9, 9)))   # 10 bins
fold = rng.integers(0, 2, m)
w = np.empty(m)
for k in (0, 1):
    other = fold != k
    pi1 = np.array([max(0.0, 1 - np.mean(p[other & (bins == b)] > 0.5) / 0.5) for b in range(10)])
    wk = pi1[bins[fold == k]] + 0.01
    w[fold == k] = wk / wk.mean()                        # mean weight 1 within the fold (36.1)
keep = logmean > np.quantile(logmean, 0.4)
res = {"BH": bh(p), "filter lowest 40%, then BH": np.zeros(m, bool), "weighted BH (cross-fitted)": bh(p / w)}
res["filter lowest 40%, then BH"][keep] = bh(p[keep])
tab = pd.DataFrame({"discoveries": [r.sum() for r in res.values()],
                    "true discoveries": [(r & true).sum() for r in res.values()],
                    "FDP": [(r & ~true).sum() / max(1, r.sum()) for r in res.values()]}, index=list(res))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.scatter(logmean, w, s=2, c=np.where(fold == 0, COLORS["blue"], COLORS["orange"]))
ax1.set_xlabel("log10 mean expression"); ax1.set_ylabel("weight w_i"); ax1.set_title("Learned weights (colour = fold)")
ax2.barh(tab.index, tab["true discoveries"], color=COLORS["green"], label="true")
ax2.barh(tab.index, tab.discoveries - tab["true discoveries"], left=tab["true discoveries"], color=COLORS["red"], label="false")
ax2.invert_yaxis(); ax2.set_xlabel("discoveries at FDR 0.05"); ax2.legend(fontsize=8, loc="lower right"); ax2.set_title("More power, same error rate")
show(fig, "weighting")
show_table(tab)

# %% [markdown]
# **What you see.** The weights rise with expression, as the p-value histograms
# suggested. Filtering and weighting both find more real genes than plain BH,
# and their FDP stays near or below 0.05. Weighting keeps the low-expression
# genes in play with a small weight instead of discarding them.
#
# ## 3. The trap: weights that peek at the p-values
#
# **What this cell does.** On data with **no** real effects (1,000 genes, all
# null), a "clever" rule gives weight 5 to genes with $p < 0.1$ and rescales the
# rest so the mean is 1. Repeats 1,000 times and counts how often at least one
# gene is declared significant; with all nulls true this equals the FDR.
# **Output:** a figure.

# %%
def any_rejection(peek):
    p0 = rng.uniform(size=1000)
    if not peek:
        return bh(p0).any()
    w0 = np.where(p0 < 0.1, 5.0, 1.0); small = p0 < 0.1
    w0[~small] = (1000 - 5.0 * small.sum()) / (~small).sum()     # rescale so the mean weight is 1
    return bh(p0 / w0).any()
fdr = {"BH": np.mean([any_rejection(False) for _ in range(1000)]),
       "weights from the same p-values": np.mean([any_rejection(True) for _ in range(1000)])}
fig, ax = plt.subplots(figsize=(6, 3))
ax.barh(list(fdr), list(fdr.values()), color=[COLORS["blue"], COLORS["red"]])
ax.axvline(0.05, ls="--", color="black"); ax.invert_yaxis(); ax.set_xlabel("FDR when every null is true (target 0.05)")
ax.set_title("Peeking at the p-values breaks the guarantee")
show(fig, "peeking")
print(fdr)

# %% [markdown]
# **What you see.** BH holds 0.05; the peeking rule roughly quadruples the
# error rate. Covariates must be fixed before testing and independent of the
# p-values under the null (mean expression, not [fold change](../../../glossary.md#fold-change-and-log-fold-change) or [variance](../../../glossary.md#variance)
# computed with the group labels).
#
# ## 4. Under dependence, the FDP is a lottery
#
# BH controls the *expected* FDP (the FDR) under [independence](../../../glossary.md#independence-of-observations) and positive
# dependence. With strongly correlated tests the FDR can still be near its
# target on average while the FDP of any single experiment varies wildly.
#
# **What this cell does.** 500 experiments of 1,000 tests (10% real, shift 3),
# once independent and once with a shared factor giving correlation 0.8 between
# [test statistics](../../../glossary.md#test-statistic). Plots the FDP distribution. **Output:** a figure.

# %%
def fdp_run(rho):
    tr = np.arange(1000) < 100
    zz = 3 * tr + np.sqrt(rho) * rng.normal() + np.sqrt(1 - rho) * rng.normal(size=1000)
    r = bh(2 * st.norm.sf(np.abs(zz)))
    return (r & ~tr).sum() / max(1, r.sum())
fdps = {rho: np.array([fdp_run(rho) for _ in range(500)]) for rho in (0.0, 0.8)}
fig, ax = plt.subplots(figsize=(6.5, 3.6))
bins_ = np.linspace(0, 1, 41)
for rho, col in [(0.0, "blue"), (0.8, "red")]:
    ax.hist(fdps[rho], bins_, alpha=0.6, color=COLORS[col], label=f"correlation {rho}: mean FDP {fdps[rho].mean():.3f}")
ax.axvline(0.05, ls="--", color="black"); ax.set_yscale("log"); ax.set_xlabel("false discovery proportion in one experiment")
ax.set_ylabel("experiments (log scale)"); ax.legend(fontsize=8); ax.set_title("Same FDR target, very different FDP spread")
show(fig, "fdp_dependence")

# %% [markdown]
# **What you see.** With independent tests the FDP is always close to 0.05 or
# below. With correlated tests most experiments have an FDP near 0 but some
# have a large one; the average still looks fine. An FDR guarantee is about the
# average over experiments, not about yours.
#
# ## 5. E-values and e-BH
#
# An **e-value** is a non-negative statistic whose mean under the null is at
# most 1 (eq. (36.3)): $\mathbb E_{H_0}[e] \le 1$. By Markov's inequality
# $\Pr_{H_0}(e \ge 1/\alpha) \le \alpha$, so $e \ge 20$ is evidence at level
# 0.05. A [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) ratio is an e-value: for $z\sim\mathcal N(0,1)$ under $H_0$
# and $\mathcal N(\mu, 1)$ under the alternative, $e = \exp(\mu z - \mu^2/2)$.
# **e-BH** sorts $e_{(1)} \ge \dots \ge e_{(m)}$ and rejects the $k^*$ largest
# (eq. (36.4)):
#
# $$k^* = \max\Big\{k : \frac{m}{k\,\alpha} \le e_{(k)}\Big\}$$
#
# where $\alpha$ is the target FDR. It controls FDR under **any** dependence.
#
# **What this cell does.** Checks numerically that the likelihood-ratio e-value
# has null mean 1; then, for one experiment from section 4 (independent, 1,000
# tests), computes e-values with $\mu = 3$ and compares e-BH with BH on the
# one-sided p-values. **Output:** a figure of the e-BH rule.

# %%
grid = np.linspace(-12, 12, 20001)
print(f"null mean of exp(3z - 4.5): {np.trapezoid(np.exp(3 * grid - 4.5) * st.norm.pdf(grid), grid):.4f}")
tr5 = np.arange(1000) < 100; z5 = 3 * tr5 + rng.normal(size=1000)
e5 = np.exp(3 * z5 - 4.5)                                  # likelihood-ratio e-values
def ebh(e, alpha=0.05):
    m_ = len(e); es = np.sort(e)[::-1]; k = np.arange(1, m_ + 1)
    ok = np.flatnonzero(es >= m_ / (k * alpha))
    return 0 if len(ok) == 0 else ok.max() + 1
k_e = ebh(e5); k_p = bh(st.norm.sf(z5)).sum()
fig, ax = plt.subplots(figsize=(6.5, 3.8))
kk = np.arange(1, 1001)
ax.plot(kk, np.sort(e5)[::-1], color=COLORS["blue"], label="sorted e-values e_(k)")
ax.plot(kk, 1000 / (kk * 0.05), color=COLORS["red"], ls="--", label="threshold m / (k alpha)")
ax.axvline(k_e, color=COLORS["grey"], ls=":"); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("rank k"); ax.set_ylabel("e-value")
ax.set_title(f"e-BH rejects {k_e}; BH on p-values rejects {k_p}"); ax.legend(fontsize=8)
show(fig, "ebh")

# %% [markdown]
# **What you see.** The null mean is 1.0000. e-BH rejects where the sorted
# e-values stay above the threshold curve; it finds fewer genes than BH here:
# the price of a guarantee that holds under any dependence.
#
# ## 6. Knockoffs: FDR control for feature selection
#
# For regression-style selection, create a **knockoff** copy $\tilde X_j$ of
# each feature that mimics its correlations but is unrelated to the outcome.
# Compare each feature with its copy (eq. (36.5)): $W_j = Z_j - \tilde Z_j$,
# where $Z_j$ and $\tilde Z_j$ are importance statistics of feature $j$ and its
# knockoff. Null $W_j$ are symmetric around 0. The knockoff+ threshold
# (eq. (36.6)) is
#
# $$\tau = \min\Big\{ t > 0 : \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}} \le \alpha \Big\}$$
#
# where $\#\{\cdot\}$ counts features, $t$ is a candidate threshold and $\alpha$
# the target FDR; select $\{j: W_j \ge \tau\}$. The negative side estimates how
# many selections on the positive side are false.
#
# **What this cell does.** Uses 200 independent [standard normal](../../../glossary.md#standard-normal-and-z-score) features (so a
# valid knockoff is simply a fresh independent copy; correlated features need
# a model-based construction), $n = 300$ samples, 20 true effects of 0.3. The
# importance is $Z_j = |\mathbf x_j^\top\mathbf y|/n$. **Output:** a figure of
# the $W_j$ with $\pm\tau$ at $\alpha = 0.1$.

# %%
n6, p6 = 300, 200
X6 = rng.normal(size=(n6, p6)); Xk = rng.normal(size=(n6, p6))   # knockoffs
beta6 = np.where(np.arange(p6) < 20, 0.3, 0.0); y6 = X6 @ beta6 + rng.normal(size=n6)
W = np.abs(X6.T @ y6) / n6 - np.abs(Xk.T @ y6) / n6               # (36.5)
def knockoff_tau(W, alpha=0.1):
    for t in np.sort(np.abs(W[W != 0])):
        if (1 + np.sum(W <= -t)) / max(1, np.sum(W >= t)) <= alpha:   # (36.6)
            return t
    return np.inf
tau = knockoff_tau(W); sel = W >= tau; real = beta6 != 0
fig, ax = plt.subplots(figsize=(7, 3.8))
o = np.argsort(-W)
ax.bar(np.arange(p6), W[o], color=np.where(real[o], COLORS["red"], COLORS["grey"]), width=1.0)
ax.axhline(tau, color=COLORS["blue"], ls="--"); ax.axhline(-tau, color=COLORS["blue"], ls="--")
ax.set_xlabel("feature (sorted by W)"); ax.set_ylabel("W_j = Z_j - Z~_j")
ax.set_title(f"Selected {sel.sum()} (red = real): false {(sel & ~real).sum()}, tau = {tau:.3f}")
show(fig, "knockoffs")

# %% [markdown]
# **What you see.** Real features (red) have large positive $W$; nulls
# scatter symmetrically around 0. Everything above $+\tau$ is selected; the
# count below $-\tau$ bounds the false selections. Knockoffs are random, so a
# rerun gives a slightly different set; derandomised knockoffs combine many
# runs through e-values.
#
# # Problems
#
# ## Problem 1: Normalise weights
#
# **Your task.** Four hypotheses have raw weights 1, 2, 3, 4. Rescale them to
# satisfy eq. (36.1) and compute the weighted p-values for
# $p = (0.01, 0.02, 0.03, 0.04)$.
#
# **What you should see.** Weights 0.4, 0.8, 1.2, 1.6; weighted p-values all
# 0.025.

# %%
with exercise():
    raw = np.array([1, 2, 3, 4.0]); p1 = np.array([0.01, 0.02, 0.03, 0.04])
    w1 = raw / ___                 # divide by the mean weight
    print("weights:", w1, " weighted p:", p1 / w1)
## SOLUTION (uncomment to check)
# raw = np.array([1, 2, 3, 4.0]); p1 = np.array([0.01, 0.02, 0.03, 0.04])
# w1 = raw / raw.mean()
# print("weights:", w1, " weighted p:", p1 / w1)

# %% [markdown]
# **Explanation.** Dividing by the mean makes the average weight 1, so the
# weights redistribute the error budget without enlarging it.
#
# ## Problem 2: The cost of converting a p-value to an e-value
#
# **Your task.** A valid p-to-e calibrator is $e = \tfrac12 p^{-1/2}$. Convert
# $p = 0.001$ and decide whether $e \ge 1/\alpha$ at $\alpha = 0.05$.
#
# **What you should see.** $e = 15.8$, below 20: not significant as an e-value.

# %%
with exercise():
    p2 = 0.001
    e2 = 0.5 * p2 ** (-___)
    print(f"e = {e2:.1f};  significant at 0.05: {e2 >= 1 / 0.05}")
## SOLUTION (uncomment to check)
# p2 = 0.001
# e2 = 0.5 * p2 ** (-0.5)
# print(f"e = {e2:.1f};  significant at 0.05: {e2 >= 1 / 0.05}")

# %% [markdown]
# **Explanation.** Calibrated e-values are much more conservative than
# p-values; e-values built directly as likelihood ratios (section 5) lose less.
#
# ## Problem 3: The knockoff+ ratio
#
# **Your task.** At a threshold $t$, 12 features have $W_j \ge t$ and 1 has
# $W_j \le -t$. Compute the knockoff+ estimate of the FDP (eq. (36.6)); is it
# $\le 0.1$? What is the smallest number of selections that could ever pass
# at $\alpha = 0.1$?
#
# **What you should see.** 0.167, not accepted; at least 10 selections.

# %%
with exercise():
    n_pos, n_neg, alpha = 12, 1, 0.1
    ratio = (1 + ___) / n_pos
    print(f"ratio = {ratio:.3f}, accepted: {ratio <= alpha};  minimum selections = {int(np.ceil(1 / alpha))}")
## SOLUTION (uncomment to check)
# n_pos, n_neg, alpha = 12, 1, 0.1
# ratio = (1 + n_neg) / n_pos
# print(f"ratio = {ratio:.3f}, accepted: {ratio <= alpha};  minimum selections = {int(np.ceil(1 / alpha))}")

# %% [markdown]
# **Explanation.** The "+1" makes knockoff+ valid but means it can never select
# fewer than $1/\alpha$ features: with few real signals it may select nothing.
#
# ## What to take away
#
# 1. Use a covariate that predicts [power](../../../glossary.md#power) but is independent of the null
#    p-values (mean expression) to filter or weight; weight with cross-fitting.
# 2. Never derive weights from the p-values being weighted.
# 3. FDR is an average; under dependence your FDP can be far from it.
# 4. e-BH controls FDR under any dependence, at a cost in power.
# 5. Knockoffs control FDR for feature selection with correlated features.
#
# **Next:** [Module 37](37_measurement_error_and_regression.ipynb).
