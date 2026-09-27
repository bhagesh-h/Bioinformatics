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
# # Foundations 4: Estimates, standard errors, and the central limit theorem
#
# **Curriculum link:** `stats.md` -> Part 0, §0.6, equations (0.12), (0.27)-(0.33)
# ([0.6 Estimates, standard errors, and why averaging works](../../../stats.md#06-estimates-standard-errors-and-why-averaging-works))
# **Assumes:** `F1`, `F2`, `F3`.
#
# **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.ipynb).
#
# ## The question this module answers
#
# You computed an average. **How much should you trust it?** Imagine running the
# whole experiment again: how different would the answer be? That spread is the
# **[standard error](../../../glossary.md#standard-error)**, and it can be
# estimated from the single [sample](../../../glossary.md#sample) you have.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [estimator](../../../glossary.md#estimator) vs [estimate](../../../glossary.md#estimate) | a function you write yourself (`def f(x):`) |
# | the [sampling distribution](../../../glossary.md#sampling-distribution) and the SE | many experiments at once with a matrix |
# | SD vs SE vs 95% CI, and what an error bar shows | error bars (`ax.errorbar`) |
# | the [central limit theorem](../../../glossary.md#central-limit-theorem) | skewness |
# | [bootstrap](../../../glossary.md#bootstrap) SEs for [statistics](../../../glossary.md#statistic) with no formula | resampling (`rng.choice(x, n, replace=True)`) |
#
# **Where this fits.** With [distributions](../../../glossary.md#distribution) in hand (F3) we can ask how much an
# estimate, such as a sample [mean](../../../glossary.md#mean), would change from one sample to the next:
# its sampling distribution, summarised by the standard error. F5 turns
# standard errors into [confidence intervals](../../../glossary.md#confidence-interval) and [p-values](../../../glossary.md#p-value).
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

OUT = setup("F4_estimates_and_standard_errors")
rng = np.random.default_rng(3)
TRUE_MU, TRUE_SIGMA, N = 20.0, 4.0, 12

# %% [markdown]
# ## 1. Estimator vs estimate
#
# An **estimator** is a recipe ("take the average of the sample"); an
# **estimate** is the number it produced this time. Properties such as "unbiased"
# or "has standard error $\sigma/\sqrt n$" belong to the **recipe**, i.e. to its
# behaviour across all the experiments you might have run.
#
# **What this cell does.** Draws one sample of 12 from a [population](../../../glossary.md#population) with
# $\mu = 20$, $\sigma = 4$ and prints the estimate next to the truth.

# %%
sample = rng.normal(TRUE_MU, TRUE_SIGMA, N)
print("estimator: take the average of the sample")
print(f"estimate : {sample.mean():.3f}   (this sample)")
print(f"truth mu : {TRUE_MU:.3f}   (unknown in real life)")

# %% [markdown]
# **What this cell does.** Draws the one sample as dots with its mean (the
# estimate) and the true $\mu$. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(7, 2))
ax.plot(sample, np.zeros(len(sample)), "o", color=COLORS["blue"], alpha=0.6)
ax.axvline(sample.mean(), color=COLORS["red"], lw=2, label=f"estimate (sample mean) {sample.mean():.2f}")
ax.axvline(TRUE_MU, color="black", ls="--", label=f"truth mu {TRUE_MU:.2f}")
ax.set_yticks([]); ax.set_xlabel("value"); ax.legend(fontsize=8, loc="upper left"); ax.set_title("The estimator is the rule; the estimate is its result")
show(fig, "one_estimate")

# %% [markdown]
# **What you see.** The red line (this sample's estimate) sits near, but not
# on, the dashed truth. A different sample would put it somewhere else;
# section 2 shows where it can land.
#

# %% [markdown]
# ## 2. The sampling distribution; its spread is the standard error
#
# Repeat the experiment many times and the estimates form a distribution, the
# **sampling distribution**. Its SD is the standard error. For a mean of $n$
# independent values it follows from the [variance](../../../glossary.md#variance) rules of F2 (eqs.
# (0.27)-(0.28)):
#
# $$\operatorname{Var}(\bar Y) = \frac{1}{n^2}\big(\sigma^2 + \dots + \sigma^2\big) = \frac{\sigma^2}{n}, \qquad \mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#
# where $\bar Y$ is the sample mean as a random quantity, $\sigma$ the SD of one
# observation and $n$ the sample size.
#
# **What this cell does.** Runs the 12-mouse experiment 50,000 times at once:
# a matrix with 50,000 rows (experiments) and 12 columns (mice); the mean of each
# row is one experiment's estimate. It compares their spread with
# $\sigma/\sqrt{n}$ and plots the [histogram](../../../glossary.md#histogram).
# **Output:** a table and a figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `rng.normal(mu, s, (50000, 12))` | `matrix(rnorm(50000 * 12, mu, s), ncol = 12)` | a matrix: 50,000 rows x 12 columns |
# | `m.mean(axis=1)` | `rowMeans(m)` | the mean of each row |

# %%
estimates = rng.normal(TRUE_MU, TRUE_SIGMA, (50_000, N)).mean(axis=1)
true_se = TRUE_SIGMA / np.sqrt(N)
show_table(pd.DataFrame({"quantity": ["centre of the 50,000 estimates", "SD of the estimates",
                                      "sigma / sqrt(n)  (0.28)",
                                      "fraction within 1 SE of mu", "fraction within 2 SE of mu"],
                         "value": [estimates.mean(), estimates.std(), true_se,
                                   np.mean(np.abs(estimates - TRUE_MU) < true_se),
                                   np.mean(np.abs(estimates - TRUE_MU) < 2 * true_se)]}), digits=4)
fig, ax = plt.subplots()
ax.hist(estimates, bins=80, color=COLORS["blue"], alpha=0.7)
ax.axvline(TRUE_MU, color=COLORS["red"], lw=2, label="truth mu")
for s_ in (-1, 1):
    ax.axvline(TRUE_MU + s_ * true_se, color="black", ls="--", lw=1)
ax.text(TRUE_MU + true_se + 0.1, ax.get_ylim()[1] * 0.8, "mu +/- 1 SE", fontsize=9)
ax.set_xlabel("sample mean of one experiment (n = 12)"); ax.set_ylabel("experiments")
ax.set_title("The sampling distribution of the mean"); ax.legend(loc="upper left")
show(fig, "sampling_distribution")

# %% [markdown]
# **What you see.** The estimates centre on 20 (no [bias](../../../glossary.md#bias)) and their SD equals
# $4/\sqrt{12} = 1.155$. About 68% land within 1 SE and 95% within 2 SE of the
# truth. **The spread of this histogram is the standard error**; everything else
# is machinery for estimating it without repeating the experiment.
#
# ## 3. SD, SE and confidence interval: three different error bars
#
# The **SD** describes how much individual observations vary; the **SE**
# describes how precisely you know the mean. The sample SD (eqs. (0.12)-(0.13))
# and the estimated SE (eq. (0.29)) are
#
# $$s = \sqrt{\frac{1}{n - 1}\sum_{i=1}^{n}(y_i - \bar y)^2}, \qquad \widehat{\mathrm{SE}}(\bar y) = \frac{s}{\sqrt n}$$
#
# where $y_i$ are the $n$ observations and $\bar y$ their mean (F4 problem 1
# explains the $n - 1$). A 95% confidence interval (F5) is about
# $\bar y \pm 2.26\,\widehat{\mathrm{SE}}$ for $n = 10$.
#
# **What this cell does.** Simulates one small experiment (10 control and 10
# treated mice) and draws the same data four ways: the raw points, then bars with
# SD, SE and 95% CI error bars.
# **Output:** a four-panel figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `ax.bar(x, heights, yerr=e, capsize=5)` | `barplot(...)` then `arrows(x, lo, x, hi, angle = 90, code = 3)` | bars with error bars from `height - e` to `height + e` |
# | `st.t.ppf(0.975, n - 1)` | `qt(0.975, n - 1)` | the t cut-off for a 95% interval (2.26 for n = 10) |

# %%
ctrl = rng.normal(22, 5, 10); trt = rng.normal(25, 3, 10)
groups = {"control": ctrl, "treated": trt}
means = [g.mean() for g in groups.values()]
sds = [g.std(ddof=1) for g in groups.values()]
ses = [s_ / np.sqrt(10) for s_ in sds]
cis = [st.t.ppf(0.975, 9) * se_ for se_ in ses]
fig, ax = plt.subplots(1, 4, figsize=(13, 3.4), sharey=True)
for i, (name, g) in enumerate(groups.items()):
    ax[0].plot(np.full(10, i) + rng.uniform(-0.1, 0.1, 10), g, "o", color=[COLORS["blue"], COLORS["red"]][i])
ax[0].set_xticks([0, 1], list(groups)); ax[0].set_title("raw data"); ax[0].set_ylabel("measurement")
for a, err, title in zip(ax[1:], [sds, ses, cis], ["mean +/- SD", "mean +/- SE", "mean +/- 95% CI"]):
    a.bar([0, 1], means, yerr=err, capsize=6, color=[COLORS["blue"], COLORS["red"]], alpha=0.35)
    for x_, m_, e_ in zip([0, 1], means, err):
        a.text(x_, m_ + e_ + 0.5, f"+/-{e_:.1f}", ha="center", fontsize=9)
    a.set_xticks([0, 1], list(groups)); a.set_title(title)
fig.suptitle("The same data, three different error bars", y=1.03)
show(fig, "error_bars")

# %% [markdown]
# **What you see.** The same two groups look very different depending on the
# bar. SD bars (panel 2) show how much individual mice vary: they overlap
# heavily, because mice differ a lot. SE bars (panel 3) are $\sqrt{10} \approx 3.2$
# times shorter because they describe the precision of the *mean*, which is why
# they make differences look more convincing. The 95% CI bars (panel 4) are
# about 2.3 SE wide on each side and are the ones that answer "how precisely do
# we know each mean?". A caption must say which bar is shown, or the figure
# cannot be read.
#
# **What this cell does.** Shows how SD and SE behave as $n$ grows: for each $n$
# it simulates 4,000 experiments and averages their SD and computes the spread of
# their means. **Output:** a table and a figure.

# %%
ns = [5, 20, 100, 500]
rows = []
for n in ns:
    m = rng.normal(TRUE_MU, TRUE_SIGMA, (4000, n))
    rows.append({"n": n, "average SD of the data (s)": m.std(axis=1, ddof=1).mean(),
                 "SE of the mean": m.mean(axis=1).std(), "sigma / sqrt(n)": TRUE_SIGMA / np.sqrt(n)})
sdse = pd.DataFrame(rows)
show_table(sdse)
fig, ax = plt.subplots(figsize=(6.5, 3.5))
ax.plot(ns, sdse["average SD of the data (s)"], "o-", color=COLORS["orange"], label="SD of the data")
ax.plot(ns, sdse["SE of the mean"], "o-", color=COLORS["blue"], label="SE of the mean")
ax.set_xscale("log"); ax.set_xlabel("n"); ax.set_ylabel("value"); ax.legend()
ax.set_title("SD stays at sigma = 4; SE shrinks as 1/sqrt(n)")
show(fig, "sd_vs_se")

# %% [markdown]
# **What you see.** The SD column does not move: it estimates $\sigma = 4$, a
# fact about mice that no amount of data changes. The SE column shrinks with
# $\sqrt n$ because it describes your knowledge of the mean. Use the SD to
# **describe** data and the SE (or a CI) to say how **precisely** you know
# something.
#
# ## 4. Estimating the SE from one sample
#
# **What this cell does.** Six separate experiments of 12 mice; for each it
# computes the mean, $s$, and $s/\sqrt{12}$, next to the true SE.

# %%
rows = []
for trial in range(1, 7):
    s_ = rng.normal(TRUE_MU, TRUE_SIGMA, N)
    rows.append({"experiment": trial, "mean": s_.mean(), "s": s_.std(ddof=1),
                 "estimated SE s/sqrt(n)": s_.std(ddof=1) / np.sqrt(N), "true SE": true_se})
show_table(pd.DataFrame(rows))

# %% [markdown]
# **What you see.** Each experiment's estimated SE is close to 1.155 without
# repeating anything: the variability *within* one sample tells you how much the
# estimate would vary *between* samples. This works because variances of
# independent values add (F2). If the values are not independent, $s/\sqrt n$
# estimates the wrong thing (problem 2).
#
# %% [markdown]
# **What this cell does.** Plots the SE estimated from each of the six
# experiments against the true SE. **Output:** a figure.

# %%
se_tab = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(6, 3.2))
ax.plot(se_tab.experiment, se_tab["estimated SE s/sqrt(n)"], "o", color=COLORS["blue"], ms=9, label="s / sqrt(n) from one experiment")
ax.axhline(true_se, color=COLORS["red"], ls="--", label="true SE"); ax.set_xlabel("experiment"); ax.set_ylabel("SE")
ax.set_ylim(0, true_se * 1.8); ax.legend(fontsize=8); ax.set_title("One sample is enough to estimate the SE")
show(fig, "se_estimates")

# %% [markdown]
# **What you see.** Each experiment's $s/\sqrt n$ lands close to the true SE
# (dashed): you do not need to repeat an experiment to know roughly how
# precise its mean is.
#
# ## 5. The central limit theorem
#
# Whatever the shape of the data, the mean of $n$ independent values becomes
# normal as $n$ grows (eqs. (0.30)-(0.31)):
#
# $$\bar{Y}_n \longrightarrow \mu, \qquad \frac{\bar{Y} - \mu}{\sigma / \sqrt{n}} \ \xrightarrow{\ d\ }\ \mathcal{N}(0, 1)$$
#
# where the first is the [law of large numbers](../../../glossary.md#law-of-large-numbers)
# (the mean settles on $\mu$) and the second the CLT ($\xrightarrow{d}$ means "its
# distribution approaches"). The **[skewness](../../../glossary.md#skewness)**
# $g = \frac{1}{n}\sum (y_i - \bar y)^3 / s^3$ measures asymmetry (0 =
# symmetric).
#
# **What this cell does.** For four very different sources it averages $k$
# values 30,000 times and reports the skewness of the averages; then it plots
# standardised averages of a skewed (exponential) source against the normal
# curve. **Output:** a table and a figure.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `st.skew(x)` | `mean((x - mean(x))^3) / sd(x)^3` | skewness |
# | `def draw(k): ...` | `draw <- function(k) {...}` | define your own function |

# %%
sources = {"uniform (flat)": lambda k: rng.uniform(0, 1, (30_000, k)),
           "exponential (skewed)": lambda k: rng.exponential(1, (30_000, k)),
           "coin flips (0/1)": lambda k: rng.integers(0, 2, (30_000, k)).astype(float),
           "log-normal (very skewed)": lambda k: rng.lognormal(0, 1.5, (30_000, k))}
ks = [1, 2, 5, 30, 200]
show_table(pd.DataFrame({name: [st.skew(draw(k).mean(axis=1)) for k in ks] for name, draw in sources.items()},
                        index=[f"n = {k}" for k in ks]), digits=2)
fig, ax = plt.subplots()
g = np.linspace(-4, 4, 200)
for k, c in [(1, "red"), (2, "orange"), (30, "blue")]:
    v = rng.exponential(1, (40_000, k)).mean(axis=1)
    ax.hist((v - v.mean()) / v.std(), bins=80, range=(-4, 4), density=True, alpha=0.45,
            color=COLORS[c], label=f"average of {k}")
ax.plot(g, st.norm.pdf(g), "k--", lw=1.5, label="normal curve")
ax.set_xlabel("standardised average"); ax.set_ylabel("density"); ax.legend()
ax.set_title("Averages of a skewed (exponential) variable become normal")
show(fig, "clt")

# %% [markdown]
# **What you see.** Every column marches toward 0: flat, skewed and 0/1 data all
# give bell-shaped averages. That is why methods built on the normal work far
# more often than the data look normal: they need the *estimate* to be normal,
# not the data. But the [log-normal](../../../glossary.md#log-normal-distribution) column is still skewed at $n = 30$: "$n = 30$
# is enough" is folklore.
#
# ## 6. Precision is expensive
#
# Because $\mathrm{SE} = \sigma/\sqrt n$, halving the SE needs four times the
# data. **What this cell does.** Tabulates the SE for $n$ = 10, 40, 160, 640.

# %%
show_table(pd.DataFrame({"n": [10, 40, 160, 640], "SE = 4/sqrt(n)": [TRUE_SIGMA / np.sqrt(n) for n in [10, 40, 160, 640]]}))

# %% [markdown]
# **What you see.** Each row costs 4 times the previous one and halves the SE.
# **Better design beats more data**: pairing, blocking or a better assay reduce
# $\sigma$ itself instead of fighting the square root (Topic 9).
#
# %% [markdown]
# **What this cell does.** Plots the standard error $\sigma/\sqrt n$ against
# $n$, marking the four sample sizes in the table. **Output:** a figure.

# %%
nn = np.linspace(5, 700, 200)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(nn, TRUE_SIGMA / np.sqrt(nn), color=COLORS["blue"])
for n_ in [10, 40, 160, 640]:
    ax.plot(n_, TRUE_SIGMA / np.sqrt(n_), "o", color=COLORS["red"]); ax.annotate(f"n = {n_}", (n_, TRUE_SIGMA / np.sqrt(n_)), (n_ + 15, TRUE_SIGMA / np.sqrt(n_) + 0.05), fontsize=8)
ax.set_xlabel("sample size n"); ax.set_ylabel("SE of the mean"); ax.set_title("Each halving of the SE costs 4 times the samples")
show(fig, "se_cost")

# %% [markdown]
# **What you see.** The curve falls steeply at first and then flattens: going
# from 10 to 40 samples halves the SE, but so does going from 160 to 640.
#
# # Problems
#
# ## Problem 1: Why divide by $n - 1$?
#
# The sample variance divides by $n - 1$. The reason: the deviations are
# measured from $\bar y$, which is fitted to the same data and so sits closer to
# the data than the true $\mu$ does.
#
# **Your task.** For each $n$, simulate 100,000 samples from
# $\mathcal{N}(20, 4^2)$ (true variance 16) and average the variance computed
# both ways.
#
# **Hints.** `m.var(axis=1, ddof=0)`
# divides by $n$; `ddof=1` divides by $n - 1$.
#
# **What you should see.** Dividing by $n$ is too small by the factor $(n-1)/n$
# (8 instead of 16 at $n = 2$); dividing by $n - 1$ is right at every $n$.
#
# **What this cell does.** For [intraclass correlations](../../../glossary.md#intraclass-correlation) $\rho$ = 0, 0.1, 0.3
# and 0.6, simulates 4,000 studies of 5 [units](../../../glossary.md#unit) x 10 measurements and compares
# the true SE of the mean, the naive $s/\sqrt{50}$ and eq. (0.33). **Fill
# in:** the within-unit variance $1-\rho$ and the $\rho$ in the design effect.
# **Output:** a table.

# %%
with exercise():
    rows = []
    for n in [2, 3, 5, 10, 50]:
        m = rng.normal(TRUE_MU, TRUE_SIGMA, (100_000, n))
        rows.append({"n": n, "divide by n": m.var(axis=1, ddof=___).mean(),
                     "divide by n - 1": m.var(axis=1, ddof=___).mean(), "truth": 16.0})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for n in [2, 3, 5, 10, 50]:
#     m = rng.normal(TRUE_MU, TRUE_SIGMA, (100_000, n))
#     rows.append({"n": n, "divide by n": m.var(axis=1, ddof=0).mean(),
#                  "divide by n - 1": m.var(axis=1, ddof=1).mean(), "truth": 16.0})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** Measuring distances from $\bar y$ uses up one piece of
# information (one [degree of freedom](../../../glossary.md#degrees-of-freedom)),
# so the sum of squares is on average $(n - 1)\sigma^2$, not $n\sigma^2$. The
# bias matters most in exactly the small samples biology uses.
#
# ## Problem 2: Does $s/\sqrt{n}$ survive correlated observations?
#
# **Your task.** 50 measurements come as 5 units x 10 sub-samples. Vary the intraclass correlation
# $\rho$ and compare the true SE of the mean with $s/\sqrt{50}$ and with the
# formula (0.33), $\sqrt{\sigma^2 [1 + (m-1)\rho] / (nm)}$.
#
# **Hints.** With total variance 1, the unit effect has SD $\sqrt\rho$ and the
# within-unit noise SD $\sqrt{1 - \rho}$.
#
# **What you should see.** At $\rho = 0$ all agree; at $\rho = 0.6$ the naive
# value is about 2.5 times too small.
#
# **What this cell does.** For intraclass correlations $\rho$ = 0, 0.1, 0.3
# and 0.6, simulates 4,000 studies of 5 units x 10 measurements and compares
# the true SE of the mean, the naive $s/\sqrt{50}$ and eq. (0.33). **Fill
# in:** the within-unit variance $1-\rho$ and the $\rho$ in the design effect.
# **Output:** a table.

# %%
with exercise():
    rows = []
    for rho in [0.0, 0.1, 0.3, 0.6]:
        means, naive = [], []
        for _ in range(4000):
            unit = rng.normal(0, np.sqrt(rho), 5)
            y = np.repeat(unit, 10) + rng.normal(0, np.sqrt(___), 50)
            means.append(y.mean()); naive.append(y.std(ddof=1) / np.sqrt(50))
        rows.append({"rho": rho, "true SE": np.std(means), "s/sqrt(50)": np.mean(naive),
                     "eq. (0.33)": np.sqrt((1 + (10 - 1) * ___) / 50)})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for rho in [0.0, 0.1, 0.3, 0.6]:
#     means, naive = [], []
#     for _ in range(4000):
#         unit = rng.normal(0, np.sqrt(rho), 5)
#         y = np.repeat(unit, 10) + rng.normal(0, np.sqrt(1 - rho), 50)
#         means.append(y.mean()); naive.append(y.std(ddof=1) / np.sqrt(50))
#     rows.append({"rho": rho, "true SE": np.std(means), "s/sqrt(50)": np.mean(naive),
#                  "eq. (0.33)": np.sqrt((1 + (10 - 1) * rho) / 50)})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** $s/\sqrt{n}$ assumes 50 independent values; with 5 units the
# data carry far less information. Eq. (0.33) gets it right because it includes
# the [design effect](../../../glossary.md#design-effect) $1 + (m - 1)\rho$.
#
# ## Problem 3: A standard error with no formula: the bootstrap
#
# $s/\sqrt n$ is the SE of a *mean*. The [median](../../../glossary.md#median) has no simple formula. The
# **bootstrap** estimates any SE by resampling your own data *with replacement*
# many times and taking the SD of the statistic across resamples. Here is the one
# skewed sample we have:
#
# **What this cell does.** Draws one sample of 60 values from a skewed (log-
# normal) distribution, the only data the bootstrap below is allowed to see,
# and marks its median. **Output:** a figure.

# %%
data = rng.lognormal(3, 0.8, 60)
fig, ax = plt.subplots(figsize=(7, 3))
ax.hist(data, bins=20, color=COLORS["purple"])
ax.axvline(np.median(data), color=COLORS["orange"], lw=2, label=f"median {np.median(data):.1f}")
ax.set_xlabel("value"); ax.legend(); ax.set_title("One sample of 60 skewed values")
show(fig, "bootstrap_data")

# %% [markdown]
# **Your task.** Write a function that returns the bootstrap SE of any statistic,
# apply it to the mean and the median, and compare with the true SEs (from
# repeating the whole experiment, which only a simulation can do).
#
# **Hints.** One resample: `rng.choice(x, len(x), replace=True)`.
#
# **What you should see.** For the mean, the bootstrap SE is close to
# $s/\sqrt{60}$ and to the truth; for the median, the bootstrap is close to the
# truth although no formula exists.

# %%
def bootstrap_se(x, statistic, B=4000):
    """SD of `statistic` over B resamples of x drawn with replacement."""
    return np.std([statistic(rng.choice(x, len(x), replace=True)) for _ in range(B)])

with exercise():
    truth_mean = np.std([np.mean(rng.lognormal(3, 0.8, 60)) for _ in range(4000)])
    truth_median = np.std([np.median(rng.lognormal(3, 0.8, 60)) for _ in range(4000)])
    show_table(pd.DataFrame({"statistic": ["mean", "median"],
                             "formula SE": [data.std(ddof=1) / np.sqrt(60), np.nan],
                             "bootstrap SE": [bootstrap_se(data, np.mean), bootstrap_se(data, ___)],
                             "true SE": [truth_mean, ___]}))
## SOLUTION (uncomment to check)
# truth_mean = np.std([np.mean(rng.lognormal(3, 0.8, 60)) for _ in range(4000)])
# truth_median = np.std([np.median(rng.lognormal(3, 0.8, 60)) for _ in range(4000)])
# show_table(pd.DataFrame({"statistic": ["mean", "median"],
#                          "formula SE": [data.std(ddof=1) / np.sqrt(60), np.nan],
#                          "bootstrap SE": [bootstrap_se(data, np.mean), bootstrap_se(data, np.median)],
#                          "true SE": [truth_mean, truth_median]}))

# %% [markdown]
# **Explanation.** Resampling the data mimics drawing new samples from the
# population, because the sample is our best picture of the population. It works
# for any statistic, but it inherits every flaw of the sample: resample the
# **independent units** ([donors](../../../glossary.md#donor), not cells), or the bootstrap repeats the
# [pseudoreplication](../../../glossary.md#pseudoreplication) error (Topic 5).
#
# ## What to take away
#
# 1. Properties belong to the **estimator** (the recipe), not the estimate.
# 2. The **standard error** is the spread of an estimate across repeat
#    experiments, estimable from one sample as $s/\sqrt n$.
# 3. **SD describes data; SE (and CI) describe your knowledge.** An error bar is
#    uninterpretable unless the caption says which.
# 4. The **CLT** makes averages normal, but not instantly.
# 5. Precision costs $n$ squared; better design beats more samples.
# 6. All of it rests on **[independence](../../../glossary.md#independence-of-observations)**.
#
# **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.ipynb).
