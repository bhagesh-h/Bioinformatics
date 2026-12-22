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
# # Applied 25: Proteomics: missing values, batch structure, and inference
#
# **Curriculum link:** Topic 25, equations (25.1)-(25.4)
# ([Topic 25](../../../docs/topics/topic-25-proteomics-and-metabolomics.md))
# **Core modules used:** 02 (log scale), 15 (missingness and [censoring](../../../docs/terms/censoring.md)), 19 (batch), 33 (moderation)
#
# **Reading order:** step 59 of 72, about 75 minutes.
# **Next:** [Applied 26 Microbiome](26_microbiome_compositional.ipynb).
#

# %% [markdown]
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | a TMT experiment: 3 plexes, each with 3 control and 3 treated channels |
# | **Assay** | peptide intensities, summarised to proteins |
# | **Key threats** | 20-50% missing values of mixed mechanism, plex effects, run-order drift |
# | **Here** | 400 proteins x 4 peptides x 18 samples; 40 proteins change 2-fold; known truth |
#
# **The central decision.** Why is a value missing? If the peptide was too
# faint to detect, the missing value is *low* (missing not at random, MNAR);
# if it dropped out for technical reasons unrelated to abundance, it is MAR.
# The two need different treatment.
#

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [log transform](../../../docs/terms/log-transform.md) and median [normalisation](../../../docs/terms/normalisation.md), eq. (25.1)-(25.2) | NaN / NA-aware medians |
# | diagnosing the missingness mechanism (Topic 15) | missing rate versus abundance |
# | peptide-to-protein summarisation by median polish, eq. (25.3) | a hand-written median polish |
# | imputation choices and their consequences | down-shifted random draws |
# | moderated tests with the plex as a block, eq. (25.4) | [least squares](../../../docs/terms/least-squares.md) per protein |
# | treating the detection limit as censoring, eq. (15.8) | a censored-normal [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) |
#
# **Where this fits.** Proteomics adds missing values whose mechanism depends
# on abundance (the censoring of Module 15) and batch structure by plex
# (Module 19) on top of the linear-model testing of Applied 20.
#

# %% [markdown]
# ## 0. Setup
#
# **What this cell does.** Finds the repository folder, loads the shared
# helpers in `statsPy/course.py` (numpy as `np`, pandas as `pd`, matplotlib as
# `plt`, scipy.stats as `st`, the plotting helper `show` and the checker
# `check`), creates this module's results folder
# for saved figures, and fixes the random seed so every number below is
# reproducible. **Output:** nothing printed.

# %%
import sys, pathlib, warnings
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
from scipy.optimize import minimize
warnings.filterwarnings("ignore", category=RuntimeWarning)       # all-NaN medians are expected here

import warnings
warnings.filterwarnings("ignore", message="Mean of empty slice")          # a protein can be missing in every sample
warnings.filterwarnings("ignore", message="All-NaN slice encountered")
warnings.filterwarnings("ignore", message="Degrees of freedom <= 0 for slice")

OUT = setup("25_proteomics_missing_values")
rng = np.random.default_rng(25)

# %% [markdown]
# ## 1. Simulating a peptide-level TMT experiment
#
# On the log2 scale (eq. (25.1), $y = \log_2(\text{intensity})$), each peptide
# value is: protein abundance + peptide ionisation [offset](../../../docs/terms/offset.md) (peptides of one
# protein differ by orders of magnitude) + plex effect + condition effect +
# sample loading + run-order drift + noise. A value goes missing with high
# probability when it is below about $2^{19.5}$ (the detection limit: MNAR),
# and with probability 0.05 at random (MAR).
#
# **What this cell does.** Simulates the data and draws the observed peptide
# intensities per sample. **Output:** a figure.

# %%
nP, nPep = 400, 4
plex = np.repeat([0, 1, 2], 6); cond = np.tile([0, 1], 9); run = np.arange(18)   # conditions alternate in run order
mu = rng.normal(22, 2, nP); de = np.arange(nP) < 40; lfc = np.where(de, rng.choice([-1.0, 1.0], nP), 0.0)
pep = rng.normal(0, 1.5, (nP, nPep)); plexeff = rng.normal(0, 0.3, (nP, 3))
load = rng.normal(0, 0.3, 18) - 0.05 * run                              # loading + run-order drift
Ytrue = (mu[:, None, None] + pep[:, :, None] + (plexeff[:, plex] + np.outer(lfc, cond))[:, None, :]
         + load[None, None, :] + rng.normal(0, 0.25, (nP, nPep, 18)))
p_mnar = 1 / (1 + np.exp(-(19.5 - Ytrue) / 0.5))
miss = (rng.uniform(size=Ytrue.shape) < p_mnar) | (rng.uniform(size=Ytrue.shape) < 0.05)
Yobs = np.where(miss, np.nan, Ytrue)
print(f"missing peptide values: {miss.mean():.0%}")
fig, ax = plt.subplots(figsize=(8, 3.6))
data = [Yobs[:, :, j].ravel()[~np.isnan(Yobs[:, :, j].ravel())] for j in range(18)]
bp = ax.boxplot(data, widths=0.6, patch_artist=True, showfliers=False)
for patch, pl in zip(bp["boxes"], plex):
    patch.set_facecolor(COLORS[["blue", "orange", "green"][pl]])
ax.set_xlabel("sample (run order; colour = plex)"); ax.set_ylabel("log2 intensity"); ax.set_title("Observed peptides: loading differences and downward drift")
show(fig, "raw_intensities")

# %% [markdown]
# **What you see.** Sample medians wander (loading) and drift down with run
# order. About one value in four is missing.
#

# %% [markdown]
# ## 2. Diagnose the missingness mechanism
#
# **What this cell does.** Plots each protein's missing rate against its mean
# observed intensity, and the distribution of all simulated values against the
# observed ones. **Output:** a two-panel figure.

# %%
miss_rate = miss.mean((1, 2)); mean_obs = np.nanmean(Yobs, axis=(1, 2))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.scatter(mean_obs, miss_rate, s=8, color=COLORS["blue"]); ax1.set_xlabel("mean observed log2 intensity"); ax1.set_ylabel("fraction missing")
ax1.set_title("Faint proteins are missing most")
b = np.linspace(12, 30, 60)
ax2.hist(Ytrue.ravel(), b, color=COLORS["grey"], alpha=0.6, label="all values (simulation truth)")
ax2.hist(Yobs.ravel()[~np.isnan(Yobs.ravel())], b, color=COLORS["blue"], alpha=0.6, label="observed")
ax2.set_xlabel("log2 intensity"); ax2.set_ylabel("peptide values"); ax2.legend(fontsize=8); ax2.set_title("The missing values are the low ones (MNAR)")
show(fig, "missingness")

# %% [markdown]
# **What you see.** The missing rate falls steeply with abundance, and the
# observed distribution lacks the left tail of the full one: the signature of
# left-censoring. Mean-imputation would pretend those values were average.
#

# %% [markdown]
# ## 3. Median normalisation
#
# Eq. (25.2):
#
# $$y^*_{gj} = y_{gj} - \operatorname{median}_g(y_{gj}) + \operatorname{median}_j\operatorname{median}_g(y_{gj})$$
#
# where $y_{gj}$ is the log intensity of feature $g$ in sample $j$; each sample
# is shifted so its median matches the median of all sample medians. A drift
# that shifts every feature equally is removed too; feature-specific drift
# needs a curve fitted to pooled QC injections.
#
# **What this cell does.** Normalises the peptide values and plots sample
# medians against run order, before and after. **Output:** a figure.

# %%
med = np.nanmedian(Yobs.reshape(-1, 18), axis=0)
Yn = Yobs - med + np.median(med)                                       # (25.2)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.plot(run, med, "o-", color=COLORS["red"], label="before")
ax.plot(run, np.nanmedian(Yn.reshape(-1, 18), axis=0), "s-", color=COLORS["blue"], label="after (25.2)")
ax.set_xlabel("run order"); ax.set_ylabel("sample median log2 intensity"); ax.legend(fontsize=8); ax.set_title("Loading and drift removed")
show(fig, "normalisation")

# %% [markdown]
# **What you see.** Before, the medians fall with run order and jump between
# samples; after, they are flat.
#

# %% [markdown]
# ### Example 1: Median normalisation by hand
#
# **Goal.** Three samples have medians 22.0, 22.6 and 21.7. Using
# eq. (25.2), how much is each shifted?

# %%
meds = np.array([22.0, 22.6, 21.7])
print("shifts:", np.round(np.median(meds) - meds, 2))

# %% [markdown]
# **What you see.** 0.0, $-0.6$, $+0.3$.
#
# **Why.** Each sample moves to the common median; the scale is kept.
#

# %% [markdown]
# ## 4. From peptides to proteins: median polish, not sums
#
# Eq. (25.3) models peptide $p$ of protein $i$ in sample $j$ as
# $y_{pij} = \mu_i + \text{peptide}_p + \text{sample}_j + \varepsilon$; median
# polish fits it robustly by alternately removing row (peptide) and column
# (sample) medians, and the protein value in sample $j$ is
# $\mu_i + \text{sample}_j$. Summing intensities instead lets a missing bright
# peptide look like a drop in the protein.
#
# **What this cell does.** Summarises every protein both ways and plots the
# estimated [log2 fold change](../../../docs/terms/fold-change-and-log-fold-change.md) (treated minus control) against the truth.
# **Output:** a two-panel figure.

# %%
def median_polish(T, iters=10):
    Z = T.copy(); r = np.zeros(T.shape[0]); c = np.zeros(T.shape[1]); t = 0.0
    for _ in range(iters):
        rd = np.nanmedian(Z, 1); Z -= rd[:, None]; r += rd
        d = np.nanmedian(c); c -= d; t += d
        cd = np.nanmedian(Z, 0); Z -= cd[None, :]; c += cd
        d = np.nanmedian(r); r -= d; t += d
    return t + c                                                        # protein value per sample
Pmp = np.array([median_polish(Yn[i]) for i in range(nP)])             # 400 x 18
Psum = np.log2(np.nansum(2 ** Yn, axis=1)); Psum[np.all(np.isnan(Yn), axis=1)] = np.nan
est_lfc = lambda P: np.nanmean(P[:, cond == 1], 1) - np.nanmean(P[:, cond == 0], 1)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for ax, P, t in [(axs[0], Pmp, "median polish (25.3)"), (axs[1], Psum, "sum of intensities")]:
    e = est_lfc(P); ax.scatter(lfc + rng.uniform(-0.08, 0.08, nP), e, s=6, color=COLORS["blue"])
    ax.plot([-1.3, 1.3], [-1.3, 1.3], "k--", lw=0.8); ax.set_xlabel("true log2 fold change (jittered)")
    ax.set_title(f"{t}: mean abs error {np.nanmean(np.abs(e - lfc)):.3f}")
axs[0].set_ylabel("estimated log2 fold change")
show(fig, "summarisation")

# %% [markdown]
# **What you see.** Median polish recovers the fold changes tightly around
# $-1$, 0 and $+1$. Summing is noisier, with [outliers](../../../docs/terms/outlier.md) where a dominant
# peptide went missing in some samples.
#

# %% [markdown]
# ## 5. Imputation, then a moderated test with the plex as a block
#
# The test model (eq. (25.4)) is
# $y_{gj} = \beta_{0g} + \beta_{1g}\,\text{condition}_j + \gamma_{g,\text{plex}(j)} + \varepsilon_{gj}$,
# with $\beta_{1g}$ the condition effect and $\gamma_{g,\text{plex}(j)}$ the
# plex shift; [variances](../../../docs/terms/variance.md) are moderated as in eq. (20.6).
#
# Five ways to handle protein-level missing values:
# - **observed only**: test the available values (proteins with fewer than 2
#   values per condition are dropped);
# - **down-shift for all**: draw every missing value from a normal centred 1.8
#   SD below the sample's mean, with 0.3 of its SD (the Perseus default: assumes
#   MNAR everywhere);
# - **protein mean for all**: assumes MAR everywhere;
# - **mixed, protein mean**: down-shift for proteins missing mostly in one
#   condition (MNAR); other gaps get the protein's mean over all samples (MAR);
# - **mixed, condition mean**: the same, but other gaps get the protein's mean
#   in **their own condition**.
#
# The last two follow the usual advice to match the method to the reason the
# value is missing (Lazar et al. 2016). They differ in one detail.
#
# **What this cell does.** Runs all five and counts true and false
# discoveries. **Output:** a figure and a table.

# %%
Xd = np.column_stack([np.ones(18), cond, plex == 1, plex == 2]).astype(float)
def moderated_test(P):
    ok = np.array([(np.sum(~np.isnan(P[i, cond == 0])) >= 2) and (np.sum(~np.isnan(P[i, cond == 1])) >= 2) for i in range(nP)])
    b, s2, df = np.full(nP, np.nan), np.full(nP, np.nan), np.full(nP, np.nan); v11 = np.full(nP, np.nan)
    for i in np.flatnonzero(ok):
        o_ = ~np.isnan(P[i]); X_ = Xd[o_]; X_ = X_[:, np.abs(X_).sum(0) > 0]; y_ = P[i, o_]   # drop a plex with no values
        coef = np.linalg.lstsq(X_, y_, rcond=None)[0]; df[i] = len(y_) - X_.shape[1]
        if df[i] < 1 or np.linalg.matrix_rank(X_) < X_.shape[1]: ok[i] = False; continue
        b[i] = coef[1]; s2[i] = np.sum((y_ - X_ @ coef) ** 2) / df[i]; v11[i] = np.linalg.inv(X_.T @ X_)[1, 1]
    d0, s02 = 4, np.nanmedian(s2)
    t_ = b / np.sqrt((d0 * s02 + df * s2) / (d0 + df) * v11)             # (20.6)
    p_ = 2 * st.t.sf(np.abs(t_), df + d0); p_[~ok] = np.nan
    q = np.full(nP, np.nan); v = ~np.isnan(p_); pv = p_[v]; o = np.argsort(pv)
    r_ = pv[o] * len(pv) / np.arange(1, len(pv) + 1); a_ = np.empty_like(pv); a_[o] = np.minimum(1, np.minimum.accumulate(r_[::-1])[::-1]); q[v] = a_
    return q
def impute(P, how):
    Q = P.copy(); na = np.isnan(Q)
    col_m, col_s = np.nanmean(P, 0), np.nanstd(P, 0)
    down = rng.normal(col_m - 1.8 * col_s, 0.3 * col_s, P.shape)
    if how == "down-shift for all": Q[na] = down[na]
    if how == "protein mean for all": Q = np.where(na, np.nanmean(P, 1, keepdims=True), Q)
    if how.startswith("mixed"):
        f0, f1 = np.isnan(P[:, cond == 0]).mean(1), np.isnan(P[:, cond == 1]).mean(1)
        mnar = np.abs(f0 - f1) >= 0.5                                     # missing mostly in one condition
        Q = np.where(na & mnar[:, None], down, Q)
        for k in (0, 1):
            use = cond == k if how == "mixed, condition mean" else np.ones(18, bool)
            fill = np.nanmean(P[:, use], 1, keepdims=True)
            Q[:, cond == k] = np.where(np.isnan(Q[:, cond == k]), fill, Q[:, cond == k])
    return Q
methods = ["observed only", "down-shift for all", "protein mean for all", "mixed, protein mean", "mixed, condition mean"]
res = {}
for mth in methods:
    q = moderated_test(Pmp if mth == "observed only" else impute(Pmp, mth)); sig = q < 0.05
    res[mth] = {"true": int(np.sum(sig & de)), "false": int(np.sum(sig & ~de)), "FDP": np.sum(sig & ~de) / max(1, np.sum(sig))}
res = pd.DataFrame(res).T
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.barh(res.index, res["true"], color=COLORS["green"], label="true discoveries")
ax.barh(res.index, res["false"], left=res["true"], color=COLORS["red"], label="false discoveries")
ax.invert_yaxis(); ax.set_xlabel("proteins at FDR 0.05 (40 truly changed)"); ax.legend(fontsize=8, loc="lower right")
ax.set_title("Imputation choices change the result")
show(fig, "imputation")
show_table(res)

# %% [markdown]
# **What you see.** The methods disagree on how many proteins change and how
# many of those calls are false. One dataset cannot say which method is best:
# these counts move a lot from run to run. So we repeat.
#
# **What this cell does.** Simulates 20 new experiments, directly at the
# protein level and with 10% of values missing at random so that gaps are
# common. Runs the five methods on each and averages. **Output:** a figure and
# a table.

# %%
def one_experiment():
    """One simulated experiment: (true, false, FDP) for each method."""
    change = np.where(de, rng.choice([-1.0, 1.0], nP), 0.0)
    P = (rng.normal(22, 2, nP)[:, None] + rng.normal(0, 0.3, (nP, 3))[:, plex] + np.outer(change, cond) + rng.normal(0, 0.25, (nP, 18)))
    gone = (rng.uniform(size=P.shape) < 1 / (1 + np.exp((P - 19.5) / 0.5))) | (rng.uniform(size=P.shape) < 0.10)
    P[gone] = np.nan
    out = []
    for mth in methods:
        found = moderated_test(P if mth == "observed only" else impute(P, mth)) < 0.05
        out.append([np.sum(found & de), np.sum(found & ~de), np.sum(found & ~de) / max(1, np.sum(found))])
    return out
avg = pd.DataFrame(np.mean([one_experiment() for _ in range(20)], axis=0), index=methods, columns=["true", "false", "FDP"])
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.barh(avg.index, avg["FDP"], color=[COLORS["blue"]] * 4 + [COLORS["red"]]); ax.axvline(0.05, color="black", ls="--")
ax.invert_yaxis(); ax.set_xlabel("average false discovery proportion (promised at most 0.05)")
ax.set_title("Filling gaps with the condition's own mean creates false discoveries")
show(fig, "imputation_repeats")
show_table(avg)

# %% [markdown]
# **What you see.** Four of the five methods keep the false discovery
# proportion below the promised 0.05. Down-shifting everything does so at a
# high price: it misses most of the changed proteins, because it also puts very
# low values into gaps that were only bad luck. Filling gaps with the mean of
# their own condition goes badly wrong: about 3 in 10 of its discoveries are
# false.
#
# **Why.** The condition mean uses the group label, the very thing we test.
# Every filled value repeats its group's average, so the groups keep their
# chance difference while the scatter around it shrinks. The test sees many
# tidy values and becomes over-confident. This result is from our own
# simulation. Published comparisons support the wider point: no imputation
# method is best everywhere (Webb-Robertson et al. 2015), and a method should
# be judged on its variance estimates and its [false discovery rate](../../../docs/terms/false-discovery-rate.md), not only on
# how close the filled values are (Hediyeh-zadeh et al. 2023). Testing without
# filling at all is also possible; MSqRob models the missing values with counts
# instead (Goeminne et al. 2020).
#
# Report the number of imputed values behind every significant protein.
#

# %% [markdown]
# ### Example 2: The down-shift assumption
#
# **Goal.** A sample's observed values have mean 23 and SD 2. What
# distribution does the Perseus-style imputation draw from?

# %%
m2, s2_ = 23.0, 2.0
print(f"impute from N({m2 - 1.8 * s2_:.1f}, {0.3 * s2_:.1f}^2)")

# %% [markdown]
# **What you see.** Mean 19.4, SD 0.6.
#
# **Why.** 1.8 and 0.3 are conventions, not estimates: how far below
# the limit the missing values sit cannot be learned from the observed data.
# Check whether conclusions change when you vary them (Module 34).
#

# %% [markdown]
# ### Example 3: A protein seen in 3 of 18 samples
#
# **Goal.** A protein is quantified in 3 of 9 control samples and 0 of 9
# treated. Does it pass the rule "quantified in at least 70% of samples of at
# least one condition"?

# %%
seen = {"control": 3, "treated": 0}; per_cond = 9
best = max(seen.values()) / per_cond
print(f"best condition: {best:.0%};  passes: {best >= 0.7}")

# %% [markdown]
# **What you see.** Best condition 33%: it fails.
#
# **Why.** A "significant" protein resting on three measurements is a
# QC finding, not a biological one. Fix the evidence rule before testing and
# report how many proteins it removed.
#

# %% [markdown]
# ## 6. Treat the detection limit as censoring
#
# Instead of inventing values, a censored model (eq. (15.8)) uses what is
# known: a value below the limit $L$ is somewhere below $L$. The likelihood is
# $\prod_{\text{obs}} \frac{1}{\sigma}\phi\big(\frac{y_i-\mu}{\sigma}\big)\prod_{\text{cens}}\Phi\big(\frac{L-\mu}{\sigma}\big)$,
# where $\phi$ and $\Phi$ are the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) density and cdf.
#
# **What this cell does.** 300 times, draws 10 values from
# $\mathcal N(20, 1)$, censors those below 19.5, and estimates the mean by the
# mean of observed values and by maximising the censored likelihood.
# **Output:** a figure.

# %%
def cens_nll(par, yo, n_cens, L):
    m_, s_ = par[0], np.exp(par[1])
    return -(np.sum(st.norm.logpdf(yo, m_, s_)) + n_cens * st.norm.logcdf((L - m_) / s_))
naive, mle = [], []
for _ in range(300):
    yv = rng.normal(20, 1, 10); obs = yv[yv >= 19.5]
    if len(obs) < 2: continue
    naive.append(obs.mean())
    mle.append(minimize(cens_nll, [obs.mean(), 0.0], args=(obs, np.sum(yv < 19.5), 19.5), method="Nelder-Mead").x[0])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
b = np.linspace(18.5, 21.5, 41)
ax.hist(naive, b, alpha=0.6, color=COLORS["red"], label=f"mean of observed: {np.mean(naive):.2f}")
ax.hist(mle, b, alpha=0.6, color=COLORS["blue"], label=f"censored MLE: {np.mean(mle):.2f}")
ax.axvline(20, color="black", ls="--"); ax.set_xlabel("estimated mean (truth 20)"); ax.set_ylabel("simulations"); ax.legend(fontsize=8)
ax.set_title("Ignoring censoring biases the mean upward")
show(fig, "censoring")

# %% [markdown]
# **What you see.** Dropping the censored values pushes the mean up; the
# censored likelihood centres on the truth (with more spread, because less is
# known).
#

# %% [markdown]
# ## What to take away
#
# 1. Log-transform, normalise, then summarise with a robust method, checking
#    each step.
# 2. Diagnose missingness against abundance; faint means MNAR.
# 3. Imputation is a model; match it to the mechanism, never use the group
#    label to fill a gap, and report how much was imputed.
# 4. Put the plex (batch) in the design; balance conditions within plexes.
# 5. Where possible, model the detection limit as censoring.
#
# ## Sources
#
# - Goeminne LJE, et al. (2020). MSqRob takes the missing hurdle: uniting intensity- and count-based proteomics. *Analytical Chemistry* 92(9):6278-6287. [doi](https://doi.org/10.1021/acs.analchem.9b04375)
# - Hediyeh-zadeh S, Webb AI, Davis MJ (2023). MsImpute: estimation of missing peptide intensity data in label-free quantitative mass spectrometry. *Molecular & Cellular Proteomics* 22(8):100558. [doi](https://doi.org/10.1016/j.mcpro.2023.100558)
# - Lazar C, et al. (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *Journal of Proteome Research* 15(4):1116-1125. [doi](https://doi.org/10.1021/acs.jproteome.5b00981)
# - Webb-Robertson BJM, et al. (2015). Review, evaluation, and discussion of the challenges of missing value imputation for mass spectrometry-based label-free global proteomics. *Journal of Proteome Research* 14(5):1993-2001. [doi](https://doi.org/10.1021/pr501138h)
#
# **Next:** [Applied 26](26_microbiome_compositional.ipynb).
