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
# # Module 03: Exploratory data analysis and QC
#
# **Curriculum link:** `stats.md` -> Topic 3, equations (3.1)-(3.7)
# ([Topic 3](../../../stats.md#topic-3-exploratory-data-analysis))
# **Assumes:** `02`, `F3`.
#
# **Next:** [Module 04 Probability models and sampling](04_probability_and_sampling.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the empirical CDF and how far it can be from the truth, eqs. (3.1)-(3.2) | step plots |
# | robust spread: the MAD and the single-cell QC rule, eqs. (3.3)-(3.5) | `np.median`, `np.abs` |
# | the mean-variance plot as the assay's fingerprint, eq. (3.6) | per-row means and [variances](../../../glossary.md#variance) |
# | why "test for normality first" fails, eq. (3.7) | `st.shapiro` |
# | the standard QC plots: [library size](../../../glossary.md#library-size), [correlation](../../../glossary.md#correlation) heatmap, [PCA](../../../glossary.md#principal-component-analysis) by batch | heatmaps, PCA |
#
# **Where this fits.** With the data organised (Module 02), the first step is
# always to look: distributions, [outliers](../../../glossary.md#outlier), the mean-variance relationship and
# quality control. What we see here motivates the probability models of Module
# 04.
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

OUT = setup("03_exploratory_data_analysis")
rng = np.random.default_rng(13)

# %% [markdown]
# ## 1. The empirical CDF, and how much a small sample can tell you
#
# The **empirical CDF** is the fraction of observations at or below each value;
# the DKW inequality bounds how far it can be from the true CDF (eqs.
# (3.1)-(3.2)):
#
# $$\hat{F}_n(t) = \frac{1}{n}\sum_{i=1}^{n}\mathbb{1}\{y_i \le t\}, \qquad \Pr\Big(\sup_t |\hat{F}_n(t) - F(t)| > \epsilon\Big) \le 2e^{-2n\epsilon^2}$$
#
# where $\mathbb{1}\{y_i \le t\}$ is 1 if observation $i$ is at most $t$ and 0
# otherwise, $F$ the true CDF, $\sup_t$ the largest gap over all $t$, and
# $\epsilon$ a tolerance. Setting the right side to 0.05 gives a 95% band of
# half-width $\epsilon = \sqrt{\ln(2/0.05)/(2n)}$.
#
# **What this cell does.** Draws $n = 6$ and $n = 200$ values from a normal
# distribution and plots each ECDF with its 95% DKW band and the true CDF.
# **Output:** a figure and the two band half-widths.
#
# **New code.** `np.sort(y)` and `np.arange(1, n+1)/n` give the ECDF steps; `ax.step(x, y, where="post")` draws them.

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
g = np.linspace(-3.5, 3.5, 200)
for a, n in zip(ax, [6, 200]):
    y = np.sort(rng.normal(0, 1, n)); F = np.arange(1, n + 1) / n
    eps = np.sqrt(np.log(2 / 0.05) / (2 * n))
    a.step(y, F, where="post", color=COLORS["blue"], label="ECDF (3.1)")
    a.fill_between(y, np.clip(F - eps, 0, 1), np.clip(F + eps, 0, 1), step="post", color=COLORS["blue"], alpha=0.2,
                   label=f"95% DKW band (+/- {eps:.2f})")
    a.plot(g, st.norm.cdf(g), color=COLORS["red"], label="true CDF")
    a.set_title(f"n = {n}"); a.set_xlabel("y"); a.legend(fontsize=8, loc="lower right")
    print(f"n = {n}: band half-width {eps:.3f}")
ax[0].set_ylabel("fraction <= y")
show(fig, "ecdf_dkw")

# %% [markdown]
# **What you see.** With 6 values the band is $\pm 0.52$: almost any
# distribution is compatible, so "the data look non-normal" means little in small
# samples. With 200 values the band is $\pm 0.10$.
#
# ## 2. Robust spread and the single-cell QC rule
#
# The **median absolute deviation** and the outlier rule used in single-cell QC
# (eqs. (3.3)-(3.5)):
#
# $$\mathrm{MAD} = \operatorname{median}_i |y_i - \operatorname{median}(y)|, \qquad \hat\sigma_{\mathrm{MAD}} = 1.4826 \times \mathrm{MAD}, \qquad \text{flag } i \text{ if } |y_i - \operatorname{median}(y)| > k\,\hat\sigma_{\mathrm{MAD}}$$
#
# where 1.4826 makes $\hat\sigma_{\mathrm{MAD}}$ equal to the SD for normal data
# (because the MAD of a [standard normal](../../../glossary.md#standard-normal-and-z-score) is 0.6745 = 1/1.4826), and $k$ is 3 or 5.
# The MAD tolerates up to 50% bad values; the SD tolerates none.
#
# **What this cell does.** Simulates log total counts of 2,000 cells, 5% of
# which are damaged (low counts), and applies the SD rule and the MAD rule with
# $k = 3$. **Output:** a table and a [histogram](../../../glossary.md#histogram) with both thresholds.

# %%
good = rng.normal(9, 0.4, 1900); bad = rng.normal(6.5, 0.6, 100)
logc = np.r_[good, bad]; is_bad = np.r_[np.zeros(1900, bool), np.ones(100, bool)]
med = np.median(logc); sd_mad = 1.4826 * np.median(np.abs(logc - med))
flag_sd = np.abs(logc - logc.mean()) > 3 * logc.std(ddof=1)
flag_mad = np.abs(logc - med) > 3 * sd_mad
show_table(pd.DataFrame({"rule": ["mean +/- 3 SD", "median +/- 3 MAD"],
                         "damaged cells caught (of 100)": [flag_sd[is_bad].sum(), flag_mad[is_bad].sum()],
                         "good cells wrongly flagged": [flag_sd[~is_bad].sum(), flag_mad[~is_bad].sum()]}))
fig, ax = plt.subplots()
ax.hist(logc, bins=80, color=COLORS["grey"])
ax.axvline(logc.mean() - 3 * logc.std(ddof=1), color=COLORS["red"], ls="--", label="mean - 3 SD")
ax.axvline(med - 3 * sd_mad, color=COLORS["blue"], lw=2, label="median - 3 MAD")
ax.set_xlabel("log total counts per cell"); ax.set_ylabel("cells"); ax.legend()
ax.set_title("The damaged cells inflate the SD and hide themselves")
show(fig, "mad_qc")

# %% [markdown]
# **What you see.** The damaged cells pull the mean down and inflate the SD, so
# the SD threshold sits too low and misses many of them. The MAD threshold stays
# anchored to the good cells and catches almost all.
#
# ## 3. The mean-variance plot is the assay's fingerprint
#
# For each feature $g$ plot its sample variance $s_g^2$ against its mean
# $\bar y_g$ (eq. (3.6)):
#
# $$s_g^2 \approx \bar{y}_g \Rightarrow \text{Poisson}; \qquad s_g^2 \approx \bar{y}_g + \phi \bar{y}_g^2 \Rightarrow \text{negative binomial}; \qquad s_g^2 \approx \text{const} \Rightarrow \text{normal}$$
#
# where $\phi$ is the [NB](../../../glossary.md#negative-binomial-distribution) [dispersion](../../../glossary.md#dispersion) (F3).
#
# **What this cell does.** Simulates 2,000 genes x 6 samples of NB counts and
# 2,000 log-intensity features, computes each feature's mean and variance, and
# plots both on log-log axes. **Output:** a two-panel figure.

# %%
mu = np.exp(rng.uniform(np.log(0.5), np.log(3000), 2000)); phi = 0.15
counts = rng.poisson(rng.gamma(1 / phi, mu[:, None] * phi, (2000, 6)))
intens = rng.normal(rng.uniform(8, 16, 2000)[:, None], 0.3, (2000, 6))
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
m_, v_ = counts.mean(1), counts.var(1, ddof=1); ok = (m_ > 0) & (v_ > 0)
ax[0].scatter(m_[ok], v_[ok], s=3, color=COLORS["grey"], alpha=0.5)
gg = np.logspace(-0.5, 3.5, 50)
ax[0].plot(gg, gg, color=COLORS["blue"], label="Poisson"); ax[0].plot(gg, gg + phi * gg ** 2, color=COLORS["red"], label="NB")
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].legend(); ax[0].set_title("RNA-seq counts: NB")
ax[0].set_xlabel("feature mean"); ax[0].set_ylabel("feature variance")
ax[1].scatter(intens.mean(1), intens.var(1, ddof=1), s=3, color=COLORS["green"], alpha=0.5)
ax[1].set_yscale("log"); ax[1].set_title("log intensities: constant variance"); ax[1].set_xlabel("feature mean")
show(fig, "mean_variance")

# %% [markdown]
# **What you see.** Counts follow the NB curve (variance grows like mean
# squared); log intensities scatter around a constant variance. This plot tells
# you which [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) to use; `edgeR` and `DESeq2` fit exactly this curve.
#
# ## 4. Why "test for normality first, then choose the test" fails
#
# Sample [skewness](../../../glossary.md#skewness) and excess kurtosis (eq. (3.7)):
#
# $$g_1 = \frac{m_3}{m_2^{3/2}}, \qquad g_2 = \frac{m_4}{m_2^{2}} - 3, \qquad m_k = \frac{1}{n}\sum_i (y_i - \bar y)^k$$
#
# where $m_k$ is the $k$-th central moment; under normality
# $\operatorname{Var}(g_1) \approx 6/n$.
#
# **What this cell does.** Runs the Shapiro-Wilk normality test 2,000 times on
# skewed ([log-normal](../../../glossary.md#log-normal-distribution)) samples of several sizes and reports how often it detects
# non-normality. **Output:** a table and a line plot.

# %%
rows = []
for n in [5, 10, 20, 50, 200]:
    rej = np.mean([st.shapiro(rng.lognormal(0, 0.5, n)).pvalue < 0.05 for _ in range(2000)])
    rows.append({"n": n, "SE of skewness sqrt(6/n)": np.sqrt(6 / n), "Shapiro rejects (skewed data)": rej})
sw = pd.DataFrame(rows)
show_table(sw)
fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.plot(sw["n"], sw["Shapiro rejects (skewed data)"], "o-", color=COLORS["purple"])
ax.set_xscale("log"); ax.set_xlabel("sample size n"); ax.set_ylabel("power to detect skew")
ax.set_title("The normality test is blind exactly when n is small")
show(fig, "normality_pretest")

# %% [markdown]
# **What you see.** With 5 or 10 values the test rarely notices clear skew (when
# the [t-test](../../../glossary.md#t-test) would be most affected), and with 200 it flags skew so mild the
# t-test does not care. Choose the method from knowledge of the measurement
# (section 3), not from a pretest.
#
# ## 5. The standard QC battery
#
# **What this cell does.** Simulates a 12-sample RNA-seq experiment in two batches
# with one failed library, then draws three standard QC plots: library size per
# sample, the sample-sample correlation heatmap, and PCA coloured by batch.

# %%
n_s, G = 12, 1000
batch = np.repeat([0, 1], 6)
base = np.exp(rng.normal(3, 1.5, G))
lib = rng.uniform(0.8, 1.2, n_s) * 1e6 / base.sum(); lib[4] *= 0.1          # sample 4: a failed library
batch_eff = rng.normal(0, 0.5, G)
Mu = base[:, None] * lib[None, :] * np.exp(np.outer(batch_eff, batch))
X = rng.poisson(rng.gamma(1 / 0.1, Mu * 0.1))
logcpm = np.log2(X / X.sum(0) * 1e6 + 1)
R = np.corrcoef(logcpm.T)
Z = logcpm - logcpm.mean(1, keepdims=True)
U, S, Vt = np.linalg.svd(Z, full_matrices=False)
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
ax[0].bar(range(n_s), X.sum(0) / 1e6, color=[COLORS[["blue", "orange"][b]] for b in batch])
ax[0].set_xlabel("sample"); ax[0].set_ylabel("million reads"); ax[0].set_title("library size (sample 4 failed)")
im = ax[1].imshow(R, cmap="viridis"); ax[1].set_title("sample-sample correlation"); ax[1].grid(False)
plt.colorbar(im, ax=ax[1])
ax[2].scatter(Vt[0], Vt[1], c=[COLORS[["blue", "orange"][b]] for b in batch], s=40)
ax[2].set_xlabel("PC1"); ax[2].set_ylabel("PC2"); ax[2].set_title("PCA: blue = batch 1, orange = batch 2")
show(fig, "qc_battery")

# %% [markdown]
# **What you see.** The failed library stands out in the bar chart and as a
# darker row in the heatmap; PCA separates the two batches, telling you batch is
# the largest source of variation (Topic 19). Run these plots before any test.
#
# # Problems
#
# ## Problem 1: Build the MAD rule yourself
#
# **Your task.** Using `logc` from section 2, compute the MAD by its definition
# (eq. (3.3)), rescale it (eq. (3.4)) and count cells flagged with $k = 5$.
#
# **What you should see.** $\hat\sigma_{\mathrm{MAD}} \approx 0.4$ (the SD of the
# good cells) and roughly 90 cells flagged.

# %%
with exercise():
    mad_ = np.median(np.abs(logc - ___))
    sigma_hat = ___ * mad_
    n_flag = np.sum(np.abs(logc - med) > 5 * sigma_hat)
    print(f"MAD = {mad_:.3f}, sigma_hat = {sigma_hat:.3f}, flagged with k = 5: {n_flag}")
## SOLUTION (uncomment to check)
# mad_ = np.median(np.abs(logc - np.median(logc)))
# sigma_hat = 1.4826 * mad_
# n_flag = np.sum(np.abs(logc - med) > 5 * sigma_hat)
# print(f"MAD = {mad_:.3f}, sigma_hat = {sigma_hat:.3f}, flagged with k = 5: {n_flag}")

# %% [markdown]
# **Explanation.** The median and MAD ignore the damaged tail, so the threshold
# reflects the good cells. $k = 5$ is more lenient than 3; report which you used.
#
# ## Problem 2: Read the dispersion off the mean-variance plot
#
# **Your task.** From the simulated `counts` of section 3, estimate $\phi$ for
# genes with mean above 100 by the moment formula $\hat\phi = (s^2 - \bar y)/\bar y^2$,
# and take the median.
#
# **What you should see.** About 0.15, the value used to simulate.

# %%
with exercise():
    m_, v_ = counts.mean(1), counts.var(1, ddof=1)
    high = m_ > ___
    phi_hat = np.median((v_[high] - m_[high]) / m_[high] ** ___)
    print(f"median moment estimate of phi: {phi_hat:.3f} (truth 0.15)")
## SOLUTION (uncomment to check)
# m_, v_ = counts.mean(1), counts.var(1, ddof=1)
# high = m_ > 100
# phi_hat = np.median((v_[high] - m_[high]) / m_[high] ** 2)
# print(f"median moment estimate of phi: {phi_hat:.3f} (truth 0.15)")

# %% [markdown]
# **Explanation.** With 6 samples each gene's estimate is noisy (the median is
# slightly below the truth because the distribution of $s^2$ is skewed), which
# is why DESeq2 and edgeR borrow strength across genes (Topic 20).
#
# ## What to take away
#
# 1. With small $n$ the ECDF band is wide: shape tells you little.
# 2. Use median/MAD for QC thresholds; the SD is dragged by the outliers.
# 3. The mean-variance plot identifies the likelihood.
# 4. Do not pretest normality; choose methods from the measurement process.
# 5. Always plot library sizes, correlations and PCA by every [covariate](../../../glossary.md#covariate).
#
# **Next:** [Module 04](04_probability_and_sampling.ipynb).
