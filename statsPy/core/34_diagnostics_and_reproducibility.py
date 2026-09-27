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
# # Module 34: Diagnostics, sensitivity analysis, and reproducibility
#
# **Curriculum link:** `stats.md` -> Topics 34-35, equations (34.1)-(34.3)
# ([Topic 34](../../../stats.md#topic-34-model-diagnostics-and-sensitivity-analysis),
# [Topic 35](../../../stats.md#topic-35-reproducible-statistical-workflows))
# **Assumes:** `11`, `13`.
#
# **Next:** [Module 36 Multiple testing beyond BH](36_modern_multiple_testing.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [randomised](../../../glossary.md#randomisation) [quantile](../../../glossary.md#quantile) [residuals](../../../glossary.md#residual) for counts, eq. (34.1) | cdf and quantile functions; Q-Q plots |
# | influence: dfbeta and leave-one-out, eq. (34.2) | refitting in a loop |
# | multiverse / specification curve, eq. (34.3) | looping over every combination of choices |
# | negative controls with permuted labels | shuffling labels |
# | checking interval coverage by simulation | [Monte Carlo](../../../glossary.md#monte-carlo-simulation) error |
# | tests for statistical code, and seeds | assertions; `np.random.default_rng` |
#
# The story: a fitted model always returns numbers. This module is about
# checking whether those numbers deserve belief: does the model fit, does one
# sample drive the result, would a different defensible analysis agree, and does
# the code find nothing when there is nothing?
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
import itertools
import statsmodels.api as sm

OUT = setup("34_diagnostics_and_reproducibility")
rng = np.random.default_rng(34)

# %% [markdown]
# ## 1. Residuals that work for counts
#
# Raw residuals of counts fall on bands and are hard to judge. The randomised
# [quantile residual](../../../glossary.md#randomised-quantile-residual) (eq. (34.1)) maps each count onto the normal scale:
#
# $$r_i = \Phi^{-1}(u_i),\qquad u_i \sim \mathrm{Uniform}\big(F(y_i - 1;\hat\theta),\ F(y_i;\hat\theta)\big)$$
#
# where $y_i$ is the observed count, $F(\cdot;\hat\theta)$ the fitted model's
# cumulative distribution function, $u_i$ a [uniform](../../../glossary.md#uniform-distribution) draw across the probability
# step at $y_i$, and $\Phi^{-1}$ the [standard normal](../../../glossary.md#standard-normal-and-z-score) quantile function. If the
# model is right, the $r_i$ are exactly $\mathcal N(0, 1)$.
#
# **What this cell does.** Simulates 300 counts with $\log\mu = 0.5 + 0.8x$,
# once [Poisson](../../../glossary.md#poisson-distribution) and once [negative binomial](../../../glossary.md#negative-binomial-distribution) ([overdispersed](../../../glossary.md#overdispersion), size 2); fits a
# Poisson [GLM](../../../glossary.md#generalised-linear-model) to both; plots raw residuals and Q-Q plots of the randomised
# quantile residuals. **Output:** a three-panel figure.

# %%
nq = 300; xq = rng.uniform(-1, 1.5, nq); mu = np.exp(0.5 + 0.8 * xq)
y_pois = rng.poisson(mu)
y_nb = rng.negative_binomial(2, 2 / (2 + mu))                  # mean mu, size 2
def rqr_poisson(y, mu_hat):
    u = rng.uniform(st.poisson.cdf(y - 1, mu_hat), st.poisson.cdf(y, mu_hat))   # (34.1)
    return st.norm.ppf(u)
Xq = sm.add_constant(xq)
fits = {name: sm.GLM(yy, Xq, family=sm.families.Poisson()).fit() for name, yy in [("Poisson data", y_pois), ("NB data", y_nb)]}
fig, axs = plt.subplots(1, 3, figsize=(11, 3.6))
f0 = fits["Poisson data"]
axs[0].scatter(f0.fittedvalues, y_pois - f0.fittedvalues, s=6, color=COLORS["grey"])
axs[0].set_xlabel("fitted mean"); axs[0].set_ylabel("raw residual y - mu"); axs[0].set_title("Raw residuals: bands")
for ax, (name, yy), col in zip(axs[1:], [("Poisson data", y_pois), ("NB data", y_nb)], ["blue", "red"]):
    r = np.sort(rqr_poisson(yy, fits[name].fittedvalues))
    ax.scatter(st.norm.ppf((np.arange(nq) + 0.5) / nq), r, s=6, color=COLORS[col])
    ax.plot([-3, 3], [-3, 3], "k--", lw=0.8); ax.set_xlabel("normal quantile"); ax.set_ylabel("quantile residual")
    ax.set_title(f"Poisson fit to {name}")
show(fig, "quantile_residuals")

# %% [markdown]
# **What you see.** Left: raw residuals form stripes (one per count value) and
# say little. Middle: with the right model the quantile residuals lie on the
# diagonal. Right: fitted to overdispersed data, the Poisson model's residuals
# fan out at both ends: the tails are much heavier than the model allows, so its
# [standard errors](../../../glossary.md#standard-error) and [p-values](../../../glossary.md#p-value) are too small.
#
# ## 2. Influence: does one sample drive the result?
#
# For coefficient $k$ and observation $i$ (eq. (34.2)):
#
# $$\mathrm{dfbeta}_{ik} = \hat\beta_k - \hat\beta_k^{(-i)}$$
#
# where $\hat\beta_k$ is fitted on all data and $\hat\beta_k^{(-i)}$ without
# observation $i$. For an omics pipeline the same idea is leave-one-sample-out
# (or leave-one-batch-out): rerun everything without each sample.
#
# **What this cell does.** 20 samples where expression barely depends on age,
# plus one extreme sample; fits the slope with and without each sample and plots
# dfbeta. **Output:** a two-panel figure.

# %%
xa = np.r_[rng.uniform(20, 60, 20), 85.0]; ya = np.r_[5 + 0.0 * xa[:20] + rng.normal(0, 1, 20), 11.0]
slope = lambda x, y: np.polyfit(x, y, 1)[0]
b_all = slope(xa, ya)
dfb = np.array([b_all - slope(np.delete(xa, i), np.delete(ya, i)) for i in range(len(xa))])   # (34.2)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
ax1.scatter(xa[:20], ya[:20], color=COLORS["blue"]); ax1.scatter(xa[20], ya[20], color=COLORS["red"], s=60, label="sample 21")
xs = np.array([15, 90])
ax1.plot(xs, np.polyval(np.polyfit(xa, ya, 1), xs), color=COLORS["red"], label=f"all samples: slope {b_all:.3f}")
ax1.plot(xs, np.polyval(np.polyfit(xa[:20], ya[:20], 1), xs), color=COLORS["blue"], ls="--", label=f"without 21: slope {slope(xa[:20], ya[:20]):.3f}")
ax1.set_xlabel("age"); ax1.set_ylabel("expression"); ax1.legend(fontsize=8); ax1.set_title("One sample makes a trend")
ax2.bar(np.arange(1, 22), dfb, color=[COLORS["grey"]] * 20 + [COLORS["red"]])
ax2.set_xlabel("sample left out"); ax2.set_ylabel("dfbeta for the slope"); ax2.set_title("dfbeta (34.2) flags it")
show(fig, "dfbeta")

# %% [markdown]
# **What you see.** The "age effect" exists only because of sample 21; its
# dfbeta dwarfs the others. Report the result with and without it, and find out
# why that sample is different; do not silently delete it.
#
# ## 3. Multiverse: would a different defensible analysis agree?
#
# List every defensible choice, fit all combinations (eq. (34.3)):
#
# $$\big\{\hat\theta_s, \mathrm{CI}_s\big\}_{s=1}^{S},\qquad S = \prod_c(\text{options in choice } c)$$
#
# where $s$ indexes the specifications, $\hat\theta_s$ and $\mathrm{CI}_s$ are
# the estimate and interval from specification $s$, and $c$ runs over the
# choices. Plot them sorted: a **specification curve**.
#
# **What this cell does.** A treatment effect on a [skewed](../../../glossary.md#skewness) biomarker (80
# patients), with three choices: transform (raw, log), [outlier](../../../glossary.md#outlier) rule (none, drop
# $|z| > 3$, drop $|z| > 2$) and age adjustment (no, yes), so $S = 2\times3\times2 = 12$.
# Each effect is divided by the residual SD so that raw and log scales are
# comparable. **Output:** a specification curve with the choices marked below.

# %%
n3 = 80; trt = np.repeat([0, 1], 40); age3 = rng.normal(55, 10, n3)
bio = np.exp(1 + 0.4 * trt + 0.02 * (age3 - 55) + rng.normal(0, 0.6, n3))
rows = []
for tf, cut, adj in itertools.product(["raw", "log"], [None, 3, 2], [False, True]):
    yv = np.log(bio) if tf == "log" else bio
    keep = np.ones(n3, bool) if cut is None else np.abs((yv - yv.mean()) / yv.std()) <= cut
    X = np.column_stack([np.ones(n3), trt] + ([age3] if adj else []))[keep]
    f = sm.OLS(yv[keep], X).fit(); sd = np.sqrt(f.scale)
    lo, hi = f.conf_int()[1]
    rows.append([tf, "none" if cut is None else f"|z|>{cut}", "yes" if adj else "no", f.params[1] / sd, lo / sd, hi / sd])
spec = pd.DataFrame(rows, columns=["transform", "outliers", "age", "effect", "lo", "hi"]).sort_values("effect").reset_index(drop=True)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 5.5), sharex=True, gridspec_kw={"height_ratios": [2, 1.3]})
ax1.errorbar(spec.index, spec.effect, yerr=[spec.effect - spec.lo, spec.hi - spec.effect], fmt="o", color=COLORS["blue"], capsize=2)
ax1.axhline(0, color="black", lw=0.8); ax1.set_ylabel("effect / residual SD\n(95% CI)"); ax1.set_title(f"Specification curve: S = {len(spec)} analyses")
labels = [("transform", "log"), ("outliers", "none"), ("outliers", "|z|>3"), ("outliers", "|z|>2"), ("age", "yes")]
for j, (col, val) in enumerate(labels):
    on = spec[col] == val
    ax2.scatter(spec.index[on], [j] * on.sum(), color="black", s=20); ax2.scatter(spec.index[~on], [j] * (~on).sum(), color=COLORS["grey"], s=6)
ax2.set_yticks(range(len(labels)), [f"{c}: {v}" for c, v in labels]); ax2.invert_yaxis(); ax2.set_xlabel("specification (sorted by effect)")
show(fig, "specification_curve")
print(f"{(spec.lo > 0).mean():.0%} of specifications have a CI above 0")

# %% [markdown]
# **What you see.** Each column is one complete analysis; the dots below say
# which choices it used. If the sign and significance hold across the curve, the
# finding is robust; if they depend on one choice (for example the log
# transform), that choice is the finding and must be justified in advance.
#
# ## 4. Negative control: does the pipeline find nothing in noise?
#
# Shuffle the sample labels and rerun the whole pipeline. Any "discoveries" now
# are false by construction; a correct pipeline makes about $\alpha$ of them in
# error-rate terms, and its p-values are uniform.
#
# **What this cell does.** 2,000 genes, 6 vs 6 samples, 100 genes truly
# changed; runs gene-wise [t-tests](../../../glossary.md#t-test) + [BH](../../../glossary.md#benjamini-hochberg) with the real labels and with shuffled
# labels. **Output:** p-value [histograms](../../../glossary.md#histogram) and discovery counts.

# %%
Gq = 2000; lab = np.repeat([0, 1], 6)
E = rng.normal(0, 1, (Gq, 12)); E[:100, lab == 1] += 2
def pipeline(labels):
    p = st.ttest_ind(E[:, labels == 1], E[:, labels == 0], axis=1).pvalue
    ranked = np.sort(p) * Gq / np.arange(1, Gq + 1)                   # BH adjusted, before the monotone step
    adj = np.minimum.accumulate(ranked[::-1])[::-1]
    return p, int((adj <= 0.05).sum())
p_real, d_real = pipeline(lab)
perm = rng.permutation(lab); p_perm, d_perm = pipeline(perm)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.5), sharey=True)
for ax, pv, t, col in [(axs[0], p_real, f"real labels: {d_real} discoveries", "blue"), (axs[1], p_perm, f"shuffled labels: {d_perm} discoveries", "grey")]:
    ax.hist(pv, bins=20, color=COLORS[col]); ax.set_xlabel("p-value"); ax.set_title(t)
axs[0].set_ylabel("genes")
show(fig, "negative_control")

# %% [markdown]
# **What you see.** Real labels: a spike of small p-values over a flat
# background. Shuffled labels: a flat histogram and (almost always) zero
# discoveries. A pipeline that "finds" things after shuffling has a leak or a
# bug. (A shuffle can by chance keep some true group structure, so run several.)
#
# ## 5. Do your 95% intervals cover 95%?
#
# Coverage is checked by simulation: generate data with a known mean many times,
# build the interval, count how often it contains the truth. The Monte Carlo
# standard error of an estimated coverage $\hat c$ from $B$ simulations is
# $\sqrt{\hat c(1-\hat c)/B}$.
#
# **What this cell does.** For $n = 5, 10, 30$ compares three intervals for a
# mean: the $z$ interval ($\bar x \pm 1.96\,s/\sqrt n$) and the $t$ interval on
# normal data, and the $t$ interval on skewed ([log-normal](../../../glossary.md#log-normal-distribution)) data; 4,000
# simulations each. **Output:** a figure with coverage and Monte Carlo error
# bars.

# %%
B = 4000
def coverage(n_, gen, true_mean, crit):
    x = gen((B, n_)); m = x.mean(1); se = x.std(1, ddof=1) / np.sqrt(n_)
    return np.mean(np.abs(m - true_mean) <= crit(n_) * se)
cases = {"z interval, normal data": (lambda s: rng.normal(0, 1, s), 0.0, lambda n_: 1.96),
         "t interval, normal data": (lambda s: rng.normal(0, 1, s), 0.0, lambda n_: st.t.ppf(0.975, n_ - 1)),
         "t interval, log-normal data": (lambda s: rng.lognormal(0, 1, s), np.exp(0.5), lambda n_: st.t.ppf(0.975, n_ - 1))}
ns = [5, 10, 30]
cov = pd.DataFrame({k: [coverage(n_, *v) for n_ in ns] for k, v in cases.items()}, index=[f"n = {n_}" for n_ in ns])
fig, ax = plt.subplots(figsize=(7, 3.8))
for j, (k, col) in enumerate(zip(cov.columns, ["orange", "blue", "red"])):
    c = cov[k].values
    ax.errorbar(np.arange(3) + (j - 1) * 0.2, c, yerr=1.96 * np.sqrt(c * (1 - c) / B), fmt="o", color=COLORS[col], capsize=3, label=k)
ax.axhline(0.95, ls="--", color="black"); ax.set_xticks(range(3), cov.index); ax.set_ylabel("coverage")
ax.set_title("Nominal 95% is not always 95%"); ax.legend(fontsize=8, loc="lower right")
show(fig, "coverage")
show_table(cov)

# %% [markdown]
# **What you see.** The $z$ interval undercovers at small $n$ (it ignores the
# uncertainty in $s$); the $t$ interval is right for normal data; with skewed
# data even the $t$ interval undercovers until $n$ is large. The error bars
# show the simulation's own uncertainty.
#
# ## 6. Tests for statistical code, and seeds
#
# Analysis code deserves tests like any other software. Useful properties:
# agreement with a trusted implementation; invariance (shifting both groups
# does not change $t$); symmetry (swapping groups flips the sign); a known
# answer on constructed data; and reproducibility with a fixed seed.
#
# **What this cell does.** Writes a two-sample $t$ statistic by hand and checks
# five properties on random inputs. **Output:** five PASS lines.

# %%
def my_t(a, b):
    sp2 = ((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2)
    return (a.mean() - b.mean()) / np.sqrt(sp2 * (1 / len(a) + 1 / len(b)))
a, b = rng.normal(1, 1, 8), rng.normal(0, 2, 11)
tests = {"matches scipy": np.isclose(my_t(a, b), st.ttest_ind(a, b).statistic),
         "shift invariant": np.isclose(my_t(a + 100, b + 100), my_t(a, b)),
         "swap flips sign": np.isclose(my_t(b, a), -my_t(a, b)),
         "known answer": np.isclose(my_t(np.array([1.0, 2, 3]), np.array([1.0, 2, 3])), 0),
         "same seed, same data": np.array_equal(np.random.default_rng(1).normal(size=5), np.random.default_rng(1).normal(size=5))}
for name, ok in tests.items():
    print(f"{'PASS' if ok else 'FAIL'}  {name}")

# %% [markdown]
# **What you see.** All five pass. In a real project these live in a test file
# that runs automatically (this repository's `tools/run_python_tests.sh` and
# `tools/run_r_tests.sh`), and the seed, package versions and container image
# are recorded with the results (Topic 35).
#
# # Problems
#
# ## Problem 1: How big is the multiverse?
#
# **Your task.** Two normalisations, three filters, two [covariate](../../../glossary.md#covariate) sets, two
# transforms and two tests. Compute $S$ (eq. (34.3)).
#
# **What you should see.** $S = 48$.

# %%
with exercise():
    options = [2, 3, 2, 2, ___]
    check(int(np.prod(options)), 48, what="S")
## SOLUTION (uncomment to check)
# options = [2, 3, 2, 2, 2]
# check(int(np.prod(options)), 48, what="S")

# %% [markdown]
# **Explanation.** Choices multiply. Even a modest list gives dozens of
# analyses; picking the one that "works" after the fact is p-hacking.
#
# ## Problem 2: dfbeta for one sample
#
# **Your task.** Recompute the dfbeta of sample 21 in section 2 by refitting the
# slope without it.
#
# **What you should see.** The same value as the red bar.

# %%
with exercise():
    b_without = slope(xa[:20], ya[:20])
    my_dfb = b_all - ___
    check(my_dfb, dfb[20], what="dfbeta of sample 21")
## SOLUTION (uncomment to check)
# b_without = slope(xa[:20], ya[:20])
# my_dfb = b_all - b_without
# check(my_dfb, dfb[20], what="dfbeta of sample 21")

# %% [markdown]
# **Explanation.** A dfbeta comparable to the slope itself means that one sample
# creates the result.
#
# ## Problem 3: Is 93% coverage a real problem?
#
# **Your task.** A simulation with $B = 2000$ runs gives coverage 0.93 for a
# nominal 95% interval. Compute the Monte Carlo SE at 0.95 and how many SEs
# below 0.95 the result is.
#
# **What you should see.** SE 0.0049; about 4.1 SEs below, so the undercoverage
# is real.

# %%
with exercise():
    B3, c_hat = 2000, 0.93
    mcse = np.sqrt(0.95 * (1 - 0.95) / ___)
    print(f"MC SE = {mcse:.4f};  (0.95 - 0.93) / SE = {(0.95 - c_hat) / mcse:.1f}")
## SOLUTION (uncomment to check)
# B3, c_hat = 2000, 0.93
# mcse = np.sqrt(0.95 * (1 - 0.95) / B3)
# print(f"MC SE = {mcse:.4f};  (0.95 - 0.93) / SE = {(0.95 - c_hat) / mcse:.1f}")

# %% [markdown]
# **Explanation.** Always report the Monte Carlo error of a simulation result;
# without it you cannot tell a real defect from simulation noise (Topic 40).
#
# ## What to take away
#
# 1. Use randomised quantile residuals to check count models.
# 2. Check influence (dfbeta, leave-one-sample-out) and report it.
# 3. Show a specification curve over defensible analysis choices.
# 4. Run negative controls with shuffled labels.
# 5. Verify coverage and error rates by simulation, with Monte Carlo error.
# 6. Test your statistical code and fix your seeds and environment.
#
# **Next:** [Module 36](36_modern_multiple_testing.ipynb).
