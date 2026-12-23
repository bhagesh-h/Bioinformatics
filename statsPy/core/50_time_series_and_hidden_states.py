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
# # Module 50: Time, rhythms and hidden states
#
# **Curriculum link:** Topic 50, equations (50.1)-(50.5)
# ([Topic 50](../../../docs/topics/topic-50-time-rhythms-and-hidden-states.md))
# **Assumes:** `04`, `11`, `14`.
# **Reading order:** step 26 of 74, about 60 minutes.
#
# **Next:** [Module 15 Missing data and censoring](15_missing_data_and_censoring.ipynb).

# %% [markdown]
# ## Where we are
#
# Module 14 handled repeated measurements by giving each subject its own
# level. When measurements are taken **in order**, along time or along a
# chromosome, neighbours are also alike: today's value predicts tomorrow's,
# and a probe's copy number predicts the next probe's. This module covers
# three tools for ordered data:
#
# - **[autocorrelation](../../../docs/terms/autocorrelation.md)**, and why it makes ordinary [standard errors](../../../docs/terms/standard-error.md) too small;
# - **cosinor regression**, a [linear model](../../../docs/terms/linear-regression.md) that finds daily rhythms;
# - **Markov chains** and **[hidden Markov models](../../../docs/terms/hidden-markov-model.md)**, which find stretches of
#   a genome with gained or lost copies.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | autocorrelation and the effective sample size, eqs. (50.1)-(50.2) | |
# | cosinor regression: amplitude and peak time from a linear model, eq. (50.3) | `np.arctan2` |
# | Markov chains and their long-run distribution, eq. (50.4) | `np.linalg.eig` |
# | hidden Markov models and Viterbi decoding for copy number, eq. (50.5) | working in log probabilities |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy.stats: distributions
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots        # course library

course.setup("50_time_series_and_hidden_states")
rng = np.random.default_rng(50)

# %% [markdown]
# ## 1. Neighbours are alike: autocorrelation
#
# A biosensor records a marker every hour. Each reading is the last one,
# pulled back a little toward the mean, plus new noise: an **AR(1)**
# process, $y_t = \rho\, y_{t-1} + \varepsilon_t$. The **autocorrelation**
# at lag $k$ is the [correlation](../../../docs/terms/correlation.md) between readings $k$ steps apart
# (eq. (50.1)):
#
# $$r_k = \frac{\sum_{t=1}^{n-k} (y_t - \bar y)(y_{t+k} - \bar y)}{\sum_{t=1}^{n} (y_t - \bar y)^2}$$
#
# where $n$ is the length of the series. For an AR(1) series $r_k \approx
# \rho^k$. Correlated readings repeat information, so $n$ readings are worth
# fewer independent ones. For the mean of an AR(1) series the **effective
# sample size** is (eq. (50.2)):
#
# $$n_{\text{eff}} = n\,\frac{1 - \rho}{1 + \rho}$$
#
# With $\rho = 0.7$, 100 hourly readings carry the information of about 18
# independent ones. A t-interval that uses $n = 100$ is far too narrow. (In
# short real series $\rho$ itself is estimated too low, so correct it for [bias](../../../docs/terms/bias.md)
# first; Bence 1995.)

# %%
# Saved in the course library as biostat/timeseries.py
def ar1_series(n, rho, rng, sd=1.0):
    """An AR(1) series y_t = rho y_(t-1) + noise, started from its long-run distribution."""
    y = np.empty(n)
    y[0] = rng.normal(0, sd / np.sqrt(1 - rho ** 2))
    for t in range(1, n):
        y[t] = rho * y[t - 1] + rng.normal(0, sd)
    return y

def autocorrelation(y, max_lag):
    """Sample autocorrelations r_1 ... r_max_lag (eq. (50.1))."""
    centred = np.asarray(y, dtype=float) - np.mean(y)
    total = np.sum(centred ** 2)
    return np.array([np.sum(centred[:-k] * centred[k:]) / total for k in range(1, max_lag + 1)])

# %%
series = ar1_series(100, 0.7, rng)
r = autocorrelation(series, 15)
covered = {"naive t-interval (n = 100)": 0, "using n_eff": 0}
for _ in range(2000):
    y = ar1_series(100, 0.7, rng)
    for label, n_used in [("naive t-interval (n = 100)", 100), ("using n_eff", 100 * 0.3 / 1.7)]:
        half = stats.t.ppf(0.975, n_used - 1) * np.std(y, ddof=1) / np.sqrt(n_used)
        covered[label] += abs(np.mean(y)) <= half
course.show_table(pd.DataFrame({"interval": list(covered), "coverage of the true mean 0": np.array(list(covered.values())) / 2000}))

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.6))
left.plot(series, color=plots.PALETTE["blue"])
left.set_xlabel("hour")
left.set_ylabel("marker")
left.set_title("An AR(1) series (rho = 0.7) wanders in runs")
right.bar(np.arange(1, 16), r, color=plots.PALETTE["blue"], label="sample autocorrelation")
right.plot(np.arange(1, 16), 0.7 ** np.arange(1, 16), "o--", color=plots.PALETTE["red"], label="rho^k")
right.axhline(0, color="black", linewidth=0.8)
right.set_xlabel("lag k (hours)")
right.set_ylabel("autocorrelation")
right.set_title("Autocorrelation falls off like 0.7^k")
right.legend(fontsize=8)
course.show(fig, "autocorrelation")

# %% [markdown]
# **What you see.** The series wanders in long runs rather than jumping
# about. Its autocorrelation falls off like $0.7^k$. The naive 95% interval
# for the mean covers the truth far less than 95% of the time; using
# $n_{\text{eff}}$ brings it back near 95%. The same applies to any repeated
# measurement in time or space (Topic 27 treats space).

# %% [markdown]
# ### Example 1: How many independent readings?
#
# **Goal.** A marker is read every 10 minutes for 8 hours (48 readings) and
# the lag-1 autocorrelation is 0.9. What is the effective sample size for the
# mean?

# %%
n, rho = 48, 0.9
print(f"n_eff = {n * (1 - rho) / (1 + rho):.1f}")

# %% [markdown]
# **What you see.** About 2.5 effective readings out of 48.
#
# **Why.** At $\rho = 0.9$ consecutive readings are nearly copies; sampling
# more often adds little. Spreading readings further apart, or measuring
# more subjects, adds information.

# %% [markdown]
# ## 2. Daily rhythms: cosinor regression
#
# Clock genes rise and fall over 24 hours. A **cosinor** model fits a cosine
# wave, and the trick is that it is an ordinary linear model (Cornelissen
# 2014) (eq. (50.3)):
#
# $$y_t = M + \beta_1 \cos\!\left(\frac{2\pi t}{24}\right) + \beta_2 \sin\!\left(\frac{2\pi t}{24}\right) + \varepsilon_t, \qquad A = \sqrt{\beta_1^2 + \beta_2^2}, \qquad \phi = \tfrac{24}{2\pi}\operatorname{atan2}(\beta_2, \beta_1)$$
#
# where $t$ is the time in hours, $M$ the mean level (the MESOR), $A$ the
# **amplitude** (half the peak-to-trough difference) and $\phi$ the
# **acrophase**, the hour of the peak. The cosine and sine columns are just
# two more columns of the [design matrix](../../../docs/terms/design-matrix.md), so Module 11's `LinearModel` fits
# it, and an F test against the flat model (Module 11) asks "is there a
# rhythm at all?".

# %%
# Saved in the course library as biostat/timeseries.py
def cosinor(hours, y, period=24.0):
    """Cosinor fit (eq. (50.3)) with Module 11's LinearModel. Returns the
    mesor, amplitude, peak hour, the F-test p-value against a flat line, and the fit."""
    angle = 2 * np.pi * np.asarray(hours) / period
    X = np.column_stack([np.ones(len(y)), np.cos(angle), np.sin(angle)])
    fit = models.LinearModel(X, y, ["mesor", "cos", "sin"])
    flat = models.LinearModel(X[:, :1], y, ["mesor"])
    b1, b2 = fit.coef[1], fit.coef[2]
    return {"mesor": fit.coef[0], "amplitude": np.hypot(b1, b2),
            "peak hour": (period / (2 * np.pi) * np.arctan2(b2, b1)) % period,
            "p": models.nested_f_test(flat, fit)[1], "fit": fit}

# %% [markdown]
# `np.hypot(a, b)` is $\sqrt{a^2 + b^2}$; `np.arctan2(b, a)` is the angle of
# the point $(a, b)$, with the right quadrant; `% period` wraps the peak
# hour into 0 to 24. Twelve time points over two days, two mice each:

# %%
hours = np.repeat(np.arange(0, 48, 4), 2).astype(float)        # every 4 h for 2 days, 2 mice per time
clock_gene = 6 + 1.5 * np.cos(2 * np.pi * (hours - 8) / 24) + rng.normal(0, 0.6, len(hours))
flat_gene = 6 + rng.normal(0, 0.6, len(hours))
rhythm = cosinor(hours, clock_gene)
no_rhythm = cosinor(hours, flat_gene)
for label, result in [("clock gene", rhythm), ("flat gene", no_rhythm)]:
    print(f"{label:>10}: amplitude {result['amplitude']:.2f}, peak at {result['peak hour']:.1f} h, p = {result['p']:.2g}")

grid = np.linspace(0, 48, 300)
fig, ax = plt.subplots(figsize=(7, 3.6))
ax.scatter(hours, clock_gene, s=14, color=plots.PALETTE["grey"])
angle = 2 * np.pi * grid / 24
ax.plot(grid, rhythm["fit"].coef @ np.vstack([np.ones_like(grid), np.cos(angle), np.sin(angle)]), color=plots.PALETTE["blue"])
for day in (0, 24):
    ax.axvline(rhythm["peak hour"] + day, color=plots.PALETTE["orange"], linestyle="--")
ax.set_xlabel("hours since lights on")
ax.set_ylabel("expression (log2)")
ax.set_title("Cosinor fit: dashed lines mark the fitted peak")
course.show(fig, "cosinor")

# %% [markdown]
# **What you see.** For the clock gene the fit recovers an amplitude near 1.5
# and a peak near hour 8, with a tiny [p-value](../../../docs/terms/p-value.md); for the flat gene the amplitude
# is small and the test finds no rhythm. The sampling times must separate the
# two columns: sampling only at, say, hours 0 and 12 would leave the peak time
# undetermined. For genome-wide studies the guidelines ask for more than we
# used here: a sample every 2 hours over two full cycles (Hughes et al. 2017).

# %% [markdown]
# ## 3. Markov chains
#
# A **Markov chain** moves between states, and the chance of the next state
# depends only on the current one. The chances sit in a **transition
# matrix** $\mathbf P$, where $P_{ij}$ is the probability of moving from
# state $i$ to state $j$; each row adds up to 1. After many steps the chain
# settles into a **long-run (stationary) distribution** $\boldsymbol\pi$ that
# one more step does not change (eq. (50.4)):
#
# $$\boldsymbol\pi^\top \mathbf P = \boldsymbol\pi^\top, \qquad \sum_i \pi_i = 1$$
#
# where $\pi_i$ is the long-run share of time in state $i$. So
# $\boldsymbol\pi$ is the eigenvector of $\mathbf P^\top$ with [eigenvalue](../../../docs/terms/eigenvalue-and-singular-value.md) 1
# (Topic 16). Example: copy-number states along a tumour genome, where long
# stretches stay in one state.

# %%
states = ["loss", "normal", "gain"]
P = np.array([[0.98, 0.02, 0.00],
              [0.005, 0.99, 0.005],
              [0.00, 0.02, 0.98]])
values, vectors = np.linalg.eig(P.T)
stationary = np.real(vectors[:, np.argmin(np.abs(values - 1))])
stationary = stationary / stationary.sum()
print("long-run share of each state:", dict(zip(states, np.round(stationary, 3).tolist())))
print("average stretch length in each state:", dict(zip(states, np.round(1 / (1 - np.diag(P))).tolist())))

# %% [markdown]
# `np.linalg.eig` returns eigenvalues and eigenvectors; we take the vector
# whose eigenvalue is 1 and scale it to add up to 1. **What you see.** The
# chain spends about two thirds of the genome in "normal". A state that is
# kept with probability $p$ lasts on average $1/(1 - p)$ steps: 50 probes
# for a gain or loss, 100 for normal.

# %% [markdown]
# ## 4. Hidden states: an HMM for copy number
#
# We never see the copy-number state directly. Each probe gives a noisy log2
# ratio whose mean depends on the hidden state: about -1 for a loss, 0 for
# normal, 0.58 for a gain (one extra copy, $\log_2 3/2$). This is a **hidden
# Markov model** (Rabiner 1989): a Markov chain of hidden states, and a
# distribution of each observation given its state. The **Viterbi algorithm**
# finds the single most likely path of states. It walks along the probes,
# keeping for each state the best log probability of any path that ends there
# (eq. (50.5)):
#
# $$V_t(j) = \log f(y_t \mid j) + \max_i \big[V_{t-1}(i) + \log P_{ij}\big]$$
#
# where $f(y_t \mid j)$ is the probability density of observation $t$ in
# state $j$ and $V_t(j)$ the best log probability of a path ending in state
# $j$ at probe $t$. Remembering which $i$ gave each maximum lets us trace the
# best path back from the end. We add logs rather than multiply
# probabilities, because a product of thousands of small numbers would
# round to zero.

# %%
# Saved in the course library as biostat/timeseries.py
def simulate_markov_chain(transition, start, n, rng):
    """A path of n states from a Markov chain with the given transition matrix."""
    path = [start]
    for _ in range(n - 1):
        path.append(rng.choice(len(transition), p=transition[path[-1]]))
    return np.array(path)

def viterbi(y, transition, means, sd, start_probabilities):
    """Most likely hidden state path of a Gaussian HMM (eq. (50.5))."""
    log_emission = stats.norm.logpdf(np.asarray(y)[:, None], np.asarray(means)[None, :], sd)   # probes x states
    log_transition = np.log(np.clip(transition, 1e-300, None))
    n, k = log_emission.shape
    best = np.log(start_probabilities) + log_emission[0]
    came_from = np.zeros((n, k), dtype=int)
    for t in range(1, n):
        candidates = best[:, None] + log_transition          # from state i (rows) to state j (columns)
        came_from[t] = np.argmax(candidates, axis=0)
        best = candidates[came_from[t], np.arange(k)] + log_emission[t]
    path = np.empty(n, dtype=int)
    path[-1] = np.argmax(best)
    for t in range(n - 1, 0, -1):
        path[t - 1] = came_from[t, path[t]]
    return path

# %%
true_states = simulate_markov_chain(P, 1, 1500, rng)
means = np.array([-1.0, 0.0, 0.58])
log_ratio = means[true_states] + rng.normal(0, 0.35, 1500)
decoded = viterbi(log_ratio, P, means, 0.35, stationary)
naive = np.argmin(np.abs(log_ratio[:, None] - means[None, :]), axis=1)     # nearest mean, probe by probe
print(f"probes assigned the right state: Viterbi {np.mean(decoded == true_states):.1%}, "
      f"each probe on its own {np.mean(naive == true_states):.1%}")

fig, ax = plt.subplots(figsize=(11, 3.6))
ax.scatter(np.arange(1500), log_ratio, s=2, color=plots.PALETTE["light"], label="probes (log2 ratio)")
ax.plot(means[true_states], color="black", linewidth=1, label="true state")
ax.plot(means[decoded], color=plots.PALETTE["red"], linewidth=1.5, linestyle="--", label="Viterbi path")
ax.set_xlabel("probe position along the chromosome")
ax.set_ylabel("log2 copy ratio")
ax.set_title("A hidden Markov model recovers the segments")
ax.legend(fontsize=8, ncol=3)
course.show(fig, "hmm_segments")

# %% [markdown]
# `best[:, None] + log_transition` adds the best score of each previous state
# to the log probability of each move, giving a table of all moves;
# `np.argmax(..., axis=0)` picks the best previous state for each current one.
# **What you see.** Each probe alone is noisy: calling it by its nearest mean
# gets many wrong. The HMM uses the fact that states come in long stretches,
# and its path follows the true segments closely. This is the idea behind
# copy-number callers such as QuantiSNP (Colella et al. 2007) and PennCNV
# (Wang et al. 2007). Here the transition matrix, means and noise were known;
# real tools estimate them from the data (with the [EM algorithm](../../../docs/terms/mixture-model-and-em.md) of Module 51).

# %% [markdown]
# ## What to take away
#
# 1. Ordered data are autocorrelated; standard errors that assume
#    [independence](../../../docs/terms/independence-of-observations.md) are too small. Use $n_{\text{eff}}$ or a model for the
#    correlation (Topic 14).
# 2. A cosinor is a linear model with a cosine and a sine column; it gives
#    amplitude, peak time and a test for rhythm.
# 3. A Markov chain is described by its transition matrix; its long-run
#    distribution is the eigenvector with eigenvalue 1.
# 4. A hidden Markov model segments noisy ordered data, such as copy number,
#    by borrowing strength from neighbours; Viterbi finds the best path.
#
# ## Sources
#
# - Bence JR (1995). Analysis of short time series: correcting for autocorrelation. *Ecology* 76(2):628-639. [doi](https://doi.org/10.2307/1941218)
# - Colella S, et al. (2007). QuantiSNP: an objective Bayes hidden-Markov model to detect and accurately map copy number variation using SNP genotyping data. *Nucleic Acids Research* 35(6):2013-2025. [doi](https://doi.org/10.1093/nar/gkm076)
# - Cornelissen G (2014). Cosinor-based rhythmometry. *Theoretical Biology and Medical Modelling* 11:16. [doi](https://doi.org/10.1186/1742-4682-11-16)
# - Hughes ME, et al. (2017). Guidelines for genome-scale analysis of biological rhythms. *Journal of Biological Rhythms* 32(5):380-393. [doi](https://doi.org/10.1177/0748730417728663)
# - Rabiner LR (1989). A tutorial on hidden Markov models and selected applications in speech recognition. *Proceedings of the IEEE* 77(2):257-286. [doi](https://doi.org/10.1109/5.18626)
# - Wang K, et al. (2007). PennCNV: an integrated hidden Markov model designed for high-resolution copy number variation detection in whole-genome SNP genotyping data. *Genome Research* 17(11):1665-1674. [doi](https://doi.org/10.1101/gr.6861907)
#
# **Next:** [Module 15 Missing data and censoring](15_missing_data_and_censoring.ipynb).
