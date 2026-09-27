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
# # Module 40: Designing a simulation study
#
# **Curriculum link:** `stats.md` -> Topic 40, equations (40.1)-(40.4a)
# ([Topic 40](../../../stats.md#topic-40-designing-a-simulation-study))
# **Assumes:** `05`, `07`, `09`.
#
# **Next:** the applied modules, starting with [Module 20 Bulk RNA-seq](../bioinformatics/20_bulk_rnaseq_differential_expression.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | ADEMP: aims, data, [estimand](../../../glossary.md#estimand), methods, performance | writing a simulation as a function |
# | [bias](../../../glossary.md#bias), empirical SE, [MSE](../../../glossary.md#mean-squared-error), coverage, rejection rate, eq. (40.1)-(40.2) | vectorised [t-tests](../../../glossary.md#t-test) over thousands of data sets |
# | [Monte Carlo](../../../glossary.md#monte-carlo-simulation) [standard error](../../../glossary.md#standard-error) and how many repetitions, eq. (40.3)-(40.4) | running means |
# | common random numbers, eq. (40.4a) | paired versus independent comparisons |
# | scenarios where a method should fail | looping over a grid of settings |
#
# The story: every module in this course checks a method by simulation. A
# simulation study is itself an experiment, with a design, an estimand and
# sampling error, and it can be done well or badly.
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

OUT = setup("40_simulation_and_benchmarking")
rng = np.random.default_rng(40)

# %% [markdown]
# ## 1. ADEMP, written before any code
#
# | | This module's study |
# |---|---|
# | **A**ims | Does Student's t-test or Welch's t-test give valid inference for a difference in means when group sizes and [variances](../../../glossary.md#variance) differ? |
# | **D**ata | Two normal groups; sizes $n_1, n_2$; SDs $\sigma_1, \sigma_2$; true difference $\delta$ |
# | **E**stimand | $\delta = \mu_1 - \mu_2$ |
# | **M**ethods | Student's t (pooled variance) and Welch's t (separate variances), both with 95% CIs |
# | **P**erformance | bias, empirical SE, coverage of the 95% CI, rejection rate at $\alpha = 0.05$ ([type I error](../../../glossary.md#type-i-error) when $\delta = 0$) |
#
# **What this cell does.** Writes the data-generating mechanism and both
# methods as vectorised functions: each row of `x` and `y` is one simulated data
# set. Welch's [degrees of freedom](../../../glossary.md#degrees-of-freedom) come from the Welch-Satterthwaite formula.
# **Inputs:** number of data sets, $n_1, n_2, \sigma_1, \sigma_2, \delta$.
# **Output:** functions only.

# %%
def generate(n_sim, n1, n2, sd1, sd2, delta, rng=rng):
    return rng.normal(delta, sd1, (n_sim, n1)), rng.normal(0, sd2, (n_sim, n2))

def two_tests(x, y):
    """Estimate, and p-value and 95% CI from Student and Welch, for every row."""
    n1, n2 = x.shape[1], y.shape[1]
    d = x.mean(1) - y.mean(1); v1, v2 = x.var(1, ddof=1), y.var(1, ddof=1)
    sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
    se_w = np.sqrt(v1 / n1 + v2 / n2)
    df_w = se_w ** 4 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))   # Welch-Satterthwaite
    out = {}
    for name, se, df in [("Student", np.sqrt(sp2 * (1 / n1 + 1 / n2)), n1 + n2 - 2), ("Welch", se_w, df_w)]:
        tc = st.t.ppf(0.975, df)
        out[name] = {"p": 2 * st.t.sf(np.abs(d / se), df), "lo": d - tc * se, "hi": d + tc * se}
    return d, out

# %% [markdown]
# ## 2. Performance measures, each with its Monte Carlo error
#
# For estimates $\hat\theta_1,\dots,\hat\theta_{n_{\text{sim}}}$ of a true
# $\theta$ (eq. (40.1)-(40.2)):
#
# $$\widehat{\text{Bias}} = \bar{\hat\theta}-\theta,\quad \widehat{\text{EmpSE}} = \sqrt{\tfrac{1}{n_{\text{sim}}-1}\sum_j(\hat\theta_j-\bar{\hat\theta})^2},\quad \widehat{\text{MSE}} = \tfrac{1}{n_{\text{sim}}}\sum_j(\hat\theta_j-\theta)^2$$
#
# where $n_{\text{sim}}$ is the number of simulated data sets and
# $\bar{\hat\theta}$ the average estimate. A coverage or rejection rate
# $\hat p$ has Monte Carlo SE (eq. (40.3))
# $\text{MCSE}(\hat p) = \sqrt{\hat p(1-\hat p)/n_{\text{sim}}}$, and the bias
# has $\text{MCSE} = \widehat{\text{EmpSE}}/\sqrt{n_{\text{sim}}}$.
#
# **What this cell does.** 4,000 data sets with $\delta = 0$, a small group with
# large SD ($n_1 = 10$, $\sigma_1 = 2$) and a large group with small SD
# ($n_2 = 30$, $\sigma_2 = 1$). Computes every performance measure with its
# MCSE. **Output:** a table and a figure.

# %%
n_sim = 4000
x, y = generate(n_sim, 10, 30, 2.0, 1.0, 0.0)
d, res = two_tests(x, y)
mcse = lambda p_, n_: np.sqrt(p_ * (1 - p_) / n_)
rows = []
for name, r in res.items():
    rej = np.mean(r["p"] < 0.05); cov = np.mean((r["lo"] <= 0) & (r["hi"] >= 0))
    rows.append([name, d.mean(), d.std(ddof=1) / np.sqrt(n_sim), d.std(ddof=1), rej, mcse(rej, n_sim), cov, mcse(cov, n_sim)])
perf = pd.DataFrame(rows, columns=["method", "bias", "MCSE bias", "EmpSE", "type I error", "MCSE", "coverage", "MCSE cov"]).set_index("method")
show_table(perf, digits=4)
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.errorbar(perf["type I error"], [1, 0], xerr=1.96 * perf["MCSE"], fmt="o", color=COLORS["red"], capsize=4)
ax.axvline(0.05, ls="--", color="black"); ax.set_yticks([1, 0], perf.index); ax.set_ylim(-0.6, 1.6)
ax.set_xlabel("type I error rate (95% Monte Carlo interval)"); ax.set_title("Student's t is anti-conservative here")
show(fig, "type1_mcse")

# %% [markdown]
# **What you see.** Both methods are unbiased for $\delta$ (bias within a
# couple of MCSEs of 0). Student's t rejects far more than 5% of the time and
# its CI covers much less than 95%, because the pooled variance is dominated by
# the large, low-variance group. Welch is within Monte Carlo error of 0.05.
#
# ## 3. How many repetitions?
#
# Rearranging (40.3) gives the repetitions needed for a target MCSE
# (eq. (40.4)): $n_{\text{sim}} = \hat p(1-\hat p)/\text{MCSE}^2$.
#
# **What this cell does.** Plots the running estimate of Welch's type I error
# as data sets accumulate, with a $\pm 2$ MCSE band. **Output:** a figure.

# %%
rej_w = (res["Welch"]["p"] < 0.05).astype(float)
k = np.arange(1, n_sim + 1); run = np.cumsum(rej_w) / k
band = 2 * np.sqrt(0.05 * 0.95 / k)
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.fill_between(k, 0.05 - band, 0.05 + band, color=COLORS["grey"], alpha=0.25, label="0.05 +/- 2 MCSE")
ax.plot(k, run, color=COLORS["blue"], label="running rejection rate (Welch)")
ax.axvline(100, ls=":", color=COLORS["red"]); ax.text(110, 0.12, "100 runs", color=COLORS["red"], fontsize=8)
ax.set_xscale("log"); ax.set_ylim(0, 0.15); ax.set_xlabel("number of simulated data sets"); ax.set_ylabel("type I error estimate")
ax.legend(fontsize=8); ax.set_title("Early estimates are noise")
show(fig, "running_estimate")

# %% [markdown]
# **What you see.** After 100 data sets the estimate can sit anywhere between
# about 0.01 and 0.09; it settles only after a few thousand. To tell 5% from 4%
# you need an MCSE of about 0.005, i.e. $0.05 \times 0.95 / 0.005^2 = 1900$ runs.
#
# ## 4. Compare methods on the same data sets
#
# For the difference between methods $A$ and $B$ (eq. (40.4a)):
#
# $$\operatorname{Var}(\hat\theta_A - \hat\theta_B) = \operatorname{Var}(\hat\theta_A) + \operatorname{Var}(\hat\theta_B) - 2\operatorname{Cov}(\hat\theta_A, \hat\theta_B)$$
#
# where $\hat\theta_A, \hat\theta_B$ are the two methods' performance
# estimates. On shared data sets the [covariance](../../../glossary.md#covariance) is large and positive, so the
# difference is estimated far more precisely: **common random numbers**.
#
# **What this cell does.** Runs 300 small simulation studies (200 data sets
# each, groups of 20 and 20 with SDs 2 and 1) that estimate the difference in
# type I error between Student and Welch, once on shared data sets and once on
# independent ones. **Output:** a figure.

# %%
def diff_rate(paired):
    x1, y1 = generate(200, 20, 20, 2.0, 1.0, 0.0)
    x2, y2 = (x1, y1) if paired else generate(200, 20, 20, 2.0, 1.0, 0.0)
    return np.mean(two_tests(x1, y1)[1]["Student"]["p"] < 0.05) - np.mean(two_tests(x2, y2)[1]["Welch"]["p"] < 0.05)
dp = np.array([diff_rate(True) for _ in range(300)]); di = np.array([diff_rate(False) for _ in range(300)])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
b = np.linspace(-0.08, 0.08, 33)
ax.hist(di, b, alpha=0.6, color=COLORS["orange"], label=f"independent data sets: SD {di.std():.3f}")
ax.hist(dp, b, alpha=0.6, color=COLORS["blue"], label=f"same data sets: SD {dp.std():.3f}")
ax.set_xlabel("estimated difference in type I error (Student - Welch)"); ax.set_ylabel("simulation studies"); ax.legend(fontsize=8)
ax.set_title("Pairing makes the comparison far more precise")
show(fig, "common_random_numbers")

# %% [markdown]
# **What you see.** Both designs centre on the same small difference, but
# the paired estimates are many times more precise: with equal group sizes the
# two tests compute the same $t$ statistic and differ only in degrees of
# freedom, so on shared data sets they reject almost together and the shared
# noise cancels. On independent data sets each rate brings its own Monte Carlo
# noise.
#
# ## 5. A benchmark that everything passes is not a benchmark
#
# **What this cell does.** Runs both tests over four scenarios, from the easy
# one (equal sizes, equal SDs) to ones designed to break an assumption, with
# 2,000 data sets each. **Output:** a figure of type I error with Monte Carlo
# intervals.

# %%
scen = {"equal n, equal SD": (20, 20, 1, 1), "equal n, SD 2 vs 1": (20, 20, 2, 1),
        "small group has large SD": (10, 30, 2, 1), "small group has small SD": (10, 30, 1, 2)}
grid = pd.DataFrame({name: {m: np.mean(r["p"] < 0.05) for m, r in two_tests(*generate(2000, *s, 0.0))[1].items()}
                     for name, s in scen.items()}).T
fig, ax = plt.subplots(figsize=(7.5, 3.8))
yy = np.arange(len(grid))
for j, (m, col) in enumerate([("Student", "red"), ("Welch", "blue")]):
    ax.errorbar(grid[m], yy + (j - 0.5) * 0.25, xerr=1.96 * mcse(grid[m], 2000), fmt="o", color=COLORS[col], capsize=3, label=m)
ax.axvline(0.05, ls="--", color="black"); ax.set_yticks(yy, grid.index); ax.invert_yaxis()
ax.set_xlabel("type I error (target 0.05)"); ax.legend(fontsize=8); ax.set_title("Only the hard scenarios separate the methods")
show(fig, "scenarios")
show_table(grid)

# %% [markdown]
# **What you see.** With equal group sizes both tests hold 0.05, even with
# unequal SDs, so a benchmark built only from balanced designs would call them
# equivalent. With unequal sizes Student's t is too liberal when the small
# group is noisier and too conservative in the reverse case; Welch is fine
# throughout. Always include the null, and scenarios where a method should fail.
#
# # Problems
#
# ## Problem 1: Repetitions for a target precision
#
# **Your task.** How many repetitions give an MCSE of 0.005 for a type I error
# near 0.05 (eq. (40.4))?
#
# **What you should see.** 1900.

# %%
with exercise():
    p1, target = 0.05, 0.005
    n_needed = p1 * (1 - p1) / ___ ** 2
    print(f"n_sim = {n_needed:.0f}")
## SOLUTION (uncomment to check)
# p1, target = 0.05, 0.005
# n_needed = p1 * (1 - p1) / target ** 2
# print(f"n_sim = {n_needed:.0f}")

# %% [markdown]
# **Explanation.** Halving the MCSE needs four times the repetitions.
#
# ## Problem 2: Is "4% from 100 runs" evidence of anything?
#
# **Your task.** A paper reports a false positive rate of 0.04 from 100
# simulated data sets. Compute its MCSE and a 95% Monte Carlo interval.
#
# **What you should see.** MCSE 0.0196; interval from about 0.002 to 0.078,
# which includes 0.05.

# %%
with exercise():
    p2, n2 = 0.04, 100
    se2 = np.sqrt(p2 * (1 - p2) / ___)
    print(f"MCSE = {se2:.4f};  95% interval {p2 - 1.96 * se2:.3f} to {p2 + 1.96 * se2:.3f}")
## SOLUTION (uncomment to check)
# p2, n2 = 0.04, 100
# se2 = np.sqrt(p2 * (1 - p2) / n2)
# print(f"MCSE = {se2:.4f};  95% interval {p2 - 1.96 * se2:.3f} to {p2 + 1.96 * se2:.3f}")

# %% [markdown]
# **Explanation.** 100 runs cannot distinguish 4% from 5% (or from 7%); the
# reported number is mostly noise.
#
# ## Problem 3: The Monte Carlo error of a bias
#
# **Your task.** Across 1,000 simulated data sets an [estimator](../../../glossary.md#estimator) has mean bias
# 0.03 and empirical SE 0.5. Is the bias distinguishable from 0?
#
# **What you should see.** MCSE 0.0158; bias / MCSE = 1.9, so not clearly.

# %%
with exercise():
    bias3, empse3, n3 = 0.03, 0.5, 1000
    mc3 = empse3 / np.sqrt(___)
    print(f"MCSE(bias) = {mc3:.4f};  bias / MCSE = {bias3 / mc3:.1f}")
## SOLUTION (uncomment to check)
# bias3, empse3, n3 = 0.03, 0.5, 1000
# mc3 = empse3 / np.sqrt(n3)
# print(f"MCSE(bias) = {mc3:.4f};  bias / MCSE = {bias3 / mc3:.1f}")

# %% [markdown]
# **Explanation.** A bias smaller than about two MCSEs cannot be separated
# from simulation noise; run more data sets before claiming it.
#
# ## What to take away
#
# 1. Write ADEMP before coding.
# 2. Report the MCSE with every simulated performance number.
# 3. Choose $n_{\text{sim}}$ from the precision you need (about 2,000 for a 5%
#    error rate).
# 4. Compare methods on the same simulated data sets.
# 5. Include the null and scenarios where a method should fail.
#
# **Next:** [Module 20](../bioinformatics/20_bulk_rnaseq_differential_expression.ipynb) (the applied modules).
