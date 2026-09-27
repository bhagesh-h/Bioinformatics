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
# # Module 39: Conformal prediction and distribution-free uncertainty
#
# **Curriculum link:** `stats.md` -> Topic 39, equations (39.1)-(39.5a)
# ([Topic 39](../../../stats.md#topic-39-conformal-prediction-and-distribution-free-uncertainty))
# **Assumes:** `31`.
#
# **Next:** [Module 40 Designing a simulation study](40_simulation_and_benchmarking.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | split [conformal prediction](../../../glossary.md#conformal-prediction) intervals, eq. (39.1)-(39.3) | [residual](../../../glossary.md#residual) scores and an order statistic |
# | why the $\lceil (n+1)(1-\alpha)\rceil$ correction matters | simulation of coverage |
# | marginal versus conditional coverage | coverage within bins |
# | conformalised [quantile](../../../glossary.md#quantile) regression, eq. (39.4) | nearest-neighbour quantiles |
# | prediction sets for classification, eq. (39.5) | class probabilities and sets |
# | exchangeability, eq. (39.5a), and what breaks it | [covariate](../../../glossary.md#covariate) shift |
#
# The story: any model, even a wrong one, can be wrapped to give prediction
# intervals with a guaranteed coverage, using only a held-out calibration set.
# The guarantee is real but narrow: it is on average over cases, and only if
# new cases resemble the calibration cases.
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

OUT = setup("39_conformal_prediction")
rng = np.random.default_rng(39)

# %% [markdown]
# ## 1. Split conformal on a deliberately wrong model
#
# Split the data: fit any model $\hat f$ on a training set; on a separate
# **calibration** set of size $n$ compute scores (eq. (39.1))
# $s_i = |y_i - \hat f(x_i)|$; take (eq. (39.2))
#
# $$\hat q = \text{the } \big\lceil (n+1)(1-\alpha)\big\rceil\text{-th smallest of } \{s_i\}$$
#
# and predict $\hat f(x_{\text{new}}) \pm \hat q$. Then (eq. (39.3))
# $\Pr\big(y_{\text{new}} \in \hat C(x_{\text{new}})\big) \ge 1-\alpha$,
# where $1-\alpha$ is the target coverage (0.9 here) and $\lceil\cdot\rceil$
# rounds up. The only assumption is **exchangeability** (eq. (39.5a)): the
# calibration cases and the new case are like draws from the same
# distribution, so the new score is equally likely to take any rank.
#
# **What this cell does.** Generates a curved relationship whose noise grows
# with $x$, fits a straight line (a wrong model on purpose), calibrates on 500
# cases and checks coverage on 2,000 new ones. **Output:** a figure.

# %%
def gen(n, lo=0.0, hi=3.0):
    x = rng.uniform(lo, hi, n)
    return x, 2 * np.sin(2 * x) + x + rng.normal(0, 0.2 + 0.4 * x)
def conformal_q(scores, alpha):
    """The ceil((n+1)(1-alpha))-th smallest score (39.2); infinite if that exceeds n."""
    n_ = len(scores); k = int(np.ceil((n_ + 1) * (1 - alpha)))
    return np.inf if k > n_ else np.sort(scores)[k - 1]
xtr, ytr = gen(500); xcal, ycal = gen(500); xte, yte = gen(2000)
b = np.polyfit(xtr, ytr, 1); f = lambda x: np.polyval(b, x)      # the (wrong) model
q = conformal_q(np.abs(ycal - f(xcal)), 0.1)                       # (39.1)-(39.2)
covered = np.abs(yte - f(xte)) <= q
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.scatter(xte, yte, s=4, c=np.where(covered, COLORS["grey"], COLORS["red"]), alpha=0.6)
xs = np.linspace(0, 3, 100)
ax.plot(xs, f(xs), color=COLORS["blue"], label="linear fit (wrong model)")
ax.fill_between(xs, f(xs) - q, f(xs) + q, color=COLORS["blue"], alpha=0.15, label=f"conformal 90% band (q = {q:.2f})")
ax.set_xlabel("x"); ax.set_ylabel("y"); ax.legend(fontsize=8, loc="upper left")
ax.set_title(f"Test coverage {covered.mean():.3f} (red = outside)")
show(fig, "split_conformal")

# %% [markdown]
# **What you see.** The line misses the curve badly, yet about 90% of new
# points fall inside the band: conformal prediction does not need the model to
# be right. But look where the red points are: nearly all at large $x$, where
# the noise is big. Hold that thought for section 3.
#
# ## 2. The finite-sample correction is not cosmetic
#
# **What this cell does.** For calibration sizes 10, 20, 50 and 100, repeats
# the calibration 1,000 times and measures the average coverage of the band
# built from (a) the $\lceil(n+1)(1-\alpha)\rceil$-th score and (b) the plain
# 90% sample quantile of the scores. **Output:** a figure.

# %%
def avg_coverage(n_cal, rule, reps=1000):
    cov = []
    for _ in range(reps):
        xc, yc = gen(n_cal); xt, yt = gen(200); s = np.abs(yc - f(xc))
        qq = conformal_q(s, 0.1) if rule == "conformal" else np.quantile(s, 0.9)
        cov.append(np.mean(np.abs(yt - f(xt)) <= qq))
    return np.mean(cov)
ns = [10, 20, 50, 100]
res2 = {rule: [avg_coverage(n_, rule) for n_ in ns] for rule in ("conformal", "plain")}
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.plot(ns, res2["conformal"], "o-", color=COLORS["blue"], label="ceil((n+1)(1-alpha))-th score (39.2)")
ax.plot(ns, res2["plain"], "s-", color=COLORS["red"], label="plain 90% quantile")
ax.axhline(0.9, ls="--", color="black"); ax.set_xscale("log"); ax.set_xticks(ns, [str(n_) for n_ in ns])
ax.set_xlabel("calibration set size n"); ax.set_ylabel("average test coverage"); ax.legend(fontsize=8)
ax.set_title("The plain quantile undercovers at small n")
show(fig, "finite_sample")

# %% [markdown]
# **What you see.** The conformal rule stays at or above 0.9 at every $n$ (a
# little above at small $n$, by design). The plain quantile falls short, most
# at $n = 10$. The "+1" accounts for the new case being one more exchangeable
# draw.
#
# ## 3. The guarantee is marginal, not conditional
#
# Eq. (39.3) holds **on average over all new cases**. It says nothing about
# coverage for cases with a particular $x$ (conditional coverage).
#
# **What this cell does.** Splits the test set into 6 bins of $x$ and computes
# the coverage of the section 1 band in each. **Output:** a figure.

# %%
edges = np.linspace(0, 3, 7); mids = (edges[:-1] + edges[1:]) / 2
bin_te = np.clip(np.digitize(xte, edges) - 1, 0, 5)
by_bin = [covered[bin_te == j].mean() for j in range(6)]
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.bar(mids, by_bin, width=0.4, color=COLORS["blue"]); ax.axhline(0.9, ls="--", color="black")
ax.set_xlabel("x (bin centre)"); ax.set_ylabel("coverage in bin"); ax.set_ylim(0, 1.05)
ax.set_title(f"Overall {covered.mean():.2f}, but from {min(by_bin):.2f} to {max(by_bin):.2f} by x")
show(fig, "conditional_coverage")

# %% [markdown]
# **What you see.** Near $x = 0$ (little noise) the band covers almost every
# case; at large $x$ it covers far fewer than 90%. For a patient in the noisy
# region the "90% interval" is not a 90% interval.
#
# ## 4. Conformalised quantile regression (CQR)
#
# Fit models for the lower and upper quantiles, $\hat q_{\alpha/2}(x)$ and
# $\hat q_{1-\alpha/2}(x)$, and calibrate them with the score (eq. (39.4))
#
# $$s_i = \max\big(\hat q_{\alpha/2}(x_i) - y_i,\ y_i - \hat q_{1-\alpha/2}(x_i)\big)$$
#
# (positive when $y_i$ falls outside the fitted band); the interval is
# $[\hat q_{\alpha/2}(x) - \hat Q,\ \hat q_{1-\alpha/2}(x) + \hat Q]$ with $\hat Q$
# from (39.2). The width now follows the data.
#
# **What this cell does.** Uses a simple quantile model: the 5% and 95%
# quantiles of $y$ among the 50 training points nearest in $x$. Calibrates it,
# draws the band and compares coverage by bin with section 3. **Output:** a
# two-panel figure.

# %%
def knn_quantile(x0, tau, k=50):
    idx = np.argsort(np.abs(xtr[None, :] - np.asarray(x0)[:, None]), axis=1)[:, :k]
    return np.quantile(ytr[idx], tau, axis=1)
lo_c, hi_c = knn_quantile(xcal, 0.05), knn_quantile(xcal, 0.95)
Qc = conformal_q(np.maximum(lo_c - ycal, ycal - hi_c), 0.1)        # (39.4)
lo_t, hi_t = knn_quantile(xte, 0.05) - Qc, knn_quantile(xte, 0.95) + Qc
cov_cqr = (yte >= lo_t) & (yte <= hi_t)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 3.8))
o = np.argsort(xte)
ax1.scatter(xte, yte, s=4, c=np.where(cov_cqr, COLORS["grey"], COLORS["red"]), alpha=0.6)
ax1.fill_between(xte[o], lo_t[o], hi_t[o], color=COLORS["green"], alpha=0.2, label="CQR 90% band")
ax1.set_xlabel("x"); ax1.set_ylabel("y"); ax1.legend(fontsize=8, loc="upper left"); ax1.set_title(f"CQR: coverage {cov_cqr.mean():.3f}")
by_cqr = [cov_cqr[bin_te == j].mean() for j in range(6)]
ax2.bar(mids - 0.1, by_bin, 0.2, color=COLORS["blue"], label="split conformal")
ax2.bar(mids + 0.1, by_cqr, 0.2, color=COLORS["green"], label="CQR")
ax2.axhline(0.9, ls="--", color="black"); ax2.set_ylim(0, 1.15); ax2.set_xlabel("x (bin centre)"); ax2.set_ylabel("coverage in bin")
ax2.legend(fontsize=8, ncol=2, loc="upper right"); ax2.set_title("Adaptive width evens out coverage")
show(fig, "cqr")

# %% [markdown]
# **What you see.** The CQR band is narrow where the data are tight and wide
# where they are noisy, and coverage is close to 0.9 in every bin, while still
# carrying the same overall guarantee.
#
# ## 5. Classification: prediction sets
#
# With predicted class probabilities $\hat\pi_y(x)$, use the score
# $1 - \hat\pi_{y_i}(x_i)$ of the **true** class on the calibration set, get
# $\hat q$ from (39.2), and report the set (eq. (39.5))
#
# $$\hat C(x) = \{y : 1 - \hat\pi_y(x) \le \hat q\}$$
#
# of all labels that are not too surprising. Ambiguous cells get several
# labels; a very unusual cell can get none.
#
# **What this cell does.** Three overlapping cell types in a 2-D marker space;
# a simple [Gaussian](../../../glossary.md#normal-distribution) classifier (class means from training data, SD 0.8);
# calibrates at 90% and summarises set sizes on 1,000 test cells. **Output:** a
# two-panel figure.

# %%
centres = np.array([[0, 0], [1.5, 0], [0.75, 1.3]]); names = np.array(["T cell", "NK cell", "B cell"])
def cells(n_):
    lab = rng.integers(0, 3, n_); return centres[lab] + rng.normal(0, 0.8, (n_, 2)), lab
Xtr_c, ltr = cells(300); Xcal_c, lcal = cells(300); Xte_c, lte = cells(1000)
mu_hat = np.array([Xtr_c[ltr == c].mean(0) for c in range(3)])
def probs(X):
    d2 = ((X[:, None, :] - mu_hat[None, :, :]) ** 2).sum(2)
    e = np.exp(-d2 / (2 * 0.8 ** 2)); return e / e.sum(1, keepdims=True)
qc = conformal_q(1 - probs(Xcal_c)[np.arange(300), lcal], 0.1)
sets = (1 - probs(Xte_c)) <= qc                                   # (39.5): one row per cell, one column per class
size = sets.sum(1)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
cmap = {0: COLORS["red"], 1: COLORS["green"], 2: COLORS["orange"], 3: COLORS["purple"]}
for s_ in range(4):
    m_ = size == s_
    if m_.any(): ax1.scatter(Xte_c[m_, 0], Xte_c[m_, 1], s=8, color=cmap[s_], label=f"set size {s_}")
for c, nm in enumerate(names):
    ax1.annotate(nm, centres[c], fontsize=9, fontweight="bold", ha="center")
ax1.set_xlabel("marker 1"); ax1.set_ylabel("marker 2"); ax1.legend(fontsize=8, loc="lower right"); ax1.set_title("Ambiguous cells get larger sets")
ax2.bar(range(4), [np.mean(size == s_) for s_ in range(4)], color=[cmap[s_] for s_ in range(4)])
ax2.set_xlabel("prediction set size"); ax2.set_ylabel("fraction of test cells")
ax2.set_title(f"Coverage {sets[np.arange(1000), lte].mean():.3f} (target 0.9)")
show(fig, "prediction_sets")

# %% [markdown]
# **What you see.** Cells near one centre get a single label; cells between
# types get two or three. Coverage of the true type is about 0.9. A set of size
# 3 is an honest "cannot tell", which a single predicted label would hide.
#
# ## 6. When exchangeability breaks
#
# If new cases differ systematically from the calibration cases (a new site,
# a different patient group, **covariate shift**), eq. (39.3) no longer holds.
#
# **What this cell does.** Tests both methods on new cases drawn only from
# $2.4 \le x \le 3$ (the noisy region), as if the deployment population were
# older or sicker than the calibration one. **Output:** a figure.

# %%
xs_s, ys_s = gen(2000, 2.4, 3.0)
shift = {"split conformal": [covered.mean(), np.mean(np.abs(ys_s - f(xs_s)) <= q)],
         "CQR": [cov_cqr.mean(), np.mean((ys_s >= knn_quantile(xs_s, 0.05) - Qc) & (ys_s <= knn_quantile(xs_s, 0.95) + Qc))]}
fig, ax = plt.subplots(figsize=(6, 3.6))
xp = np.arange(2)
for j, (k_, v) in enumerate(shift.items()):
    ax.bar(xp + (j - 0.5) * 0.35, v, 0.35, color=COLORS[["blue", "green"][j]], label=k_)
ax.axhline(0.9, ls="--", color="black"); ax.set_xticks(xp, ["same population", "shifted to x >= 2.4"])
ax.set_ylim(0, 1.1); ax.set_ylabel("coverage"); ax.legend(fontsize=8, loc="lower left"); ax.set_title("Covariate shift breaks the marginal guarantee")
show(fig, "shift")

# %% [markdown]
# **What you see.** The constant-width band loses a large part of its coverage
# in the shifted population. CQR degrades less because its width already
# depends on $x$, but nothing guarantees that. Calibrate on data like the data
# you will predict for (same sites, platforms, patient groups); with grouped
# data (cells within patients), calibrate at the patient level.
#
# # Problems
#
# ## Problem 1: Which score is the threshold?
#
# **Your task.** Compute the rank $\lceil (n+1)(1-\alpha)\rceil$ for
# $n = 19$ and $n = 8$ at $\alpha = 0.1$. What happens when the rank exceeds $n$?
#
# **What you should see.** Rank 18 for $n = 19$; rank 9 for $n = 8$, which
# exceeds $n$, so the interval must be infinite.

# %%
with exercise():
    for n_ in (19, 8):
        rank = int(np.ceil((n_ + 1) * (1 - ___)))
        print(f"n = {n_}: rank {rank}{'  -> exceeds n: infinite interval' if rank > n_ else ''}")
## SOLUTION (uncomment to check)
# for n_ in (19, 8):
#     rank = int(np.ceil((n_ + 1) * (1 - 0.1)))
#     print(f"n = {n_}: rank {rank}{'  -> exceeds n: infinite interval' if rank > n_ else ''}")

# %% [markdown]
# **Explanation.** With fewer than $1/\alpha - 1 = 9$ calibration cases a 90%
# guarantee is impossible: no finite interval can promise it.
#
# ## Problem 2: A conformal interval by hand
#
# **Your task.** Nine calibration residuals are 0.2, 1.1, 0.4, 0.9, 0.3, 1.6,
# 0.7, 0.5, 0.8. For $\alpha = 0.2$ find $\hat q$ and the interval for a new
# prediction $\hat f(x) = 5$.
#
# **What you should see.** Rank 8, $\hat q = 1.1$, interval 3.9 to 6.1.

# %%
with exercise():
    s2 = np.array([0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5, 0.8])
    q2 = conformal_q(s2, ___)
    print(f"q = {q2};  interval {5 - q2:.1f} to {5 + q2:.1f}")
## SOLUTION (uncomment to check)
# s2 = np.array([0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5, 0.8])
# q2 = conformal_q(s2, 0.2)
# print(f"q = {q2};  interval {5 - q2:.1f} to {5 + q2:.1f}")

# %% [markdown]
# **Explanation.** $\lceil 10 \times 0.8\rceil = 8$; the sorted residuals are
# 0.2, 0.3, 0.4, 0.5, 0.7, 0.8, 0.9, 1.1, 1.6, so the 8th is 1.1.
#
# ## Problem 3: Which labels enter the set?
#
# **Your task.** A cell has predicted probabilities 0.6 (T), 0.3 (NK), 0.1 (B),
# and $\hat q = 0.75$. Apply eq. (39.5).
#
# **What you should see.** The set {T, NK}.

# %%
with exercise():
    pr = {"T": 0.6, "NK": 0.3, "B": 0.1}; q3 = 0.75
    print("set:", [lab for lab, p_ in pr.items() if 1 - p_ <= ___])
## SOLUTION (uncomment to check)
# pr = {"T": 0.6, "NK": 0.3, "B": 0.1}; q3 = 0.75
# print("set:", [lab for lab, p_ in pr.items() if 1 - p_ <= q3])

# %% [markdown]
# **Explanation.** A label enters when its probability is at least
# $1 - \hat q = 0.25$; B (0.1) is too surprising.
#
# ## What to take away
#
# 1. Split conformal wraps any model and guarantees marginal coverage from a
#    calibration set, with the $\lceil (n+1)(1-\alpha)\rceil$ rank.
# 2. The guarantee is on average over cases, not for each kind of case; use
#    CQR (or group-wise calibration) when noise varies.
# 3. For classification, report prediction sets; large sets flag ambiguity.
# 4. Everything rests on exchangeability; calibrate on data like the target
#    population.
#
# **Next:** [Module 40](40_simulation_and_benchmarking.ipynb).
