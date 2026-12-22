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
# # Applied 23: DNA methylation and epigenomics
#
# **Curriculum link:** Topic 23, equations (23.1)-(23.3b)
# ([Topic 23](../../../docs/topics/topic-23-dna-methylation-and-epigenomics.md))
# **Core modules used:** 02 (M-values), 11 ([linear models](../../../docs/terms/linear-regression.md)), 13 ([GLMs](../../../docs/terms/generalised-linear-model.md)), 32 ([confounder](../../../docs/terms/confounder.md) or [mediator](../../../docs/terms/mediator.md)), 33 (beta-binomial)
#
# **Reading order:** step 51 of 72, about 60 minutes.
# **Next:** [Module 58 Peaks: CUT&RUN, CUT&Tag and ChIP-seq](58_peaks_and_binding.ipynb).
#

# %% [markdown]
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | Illumina EPIC whole-blood case/control cohort; a bisulfite-sequencing counterpart |
# | **Key confounder** | **Blood cell composition**, usually the largest signal |
# | **Here** | Simulated: 60 people, 2,000 CpGs, 2 blood cell types, and a known truth |
#
# **The three decisions.** Which scale to model on (beta or M), what to do about
# cell composition, and whether to test single [CpGs](../../../docs/terms/cpg.md) or regions.
#

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [beta and M-values](../../../docs/terms/beta-value-and-m-value.md), eq. (23.1) | logit base 2 and its inverse |
# | probe-wise linear models, with and without adjustment | vectorised [least squares](../../../docs/terms/least-squares.md) over many CpGs |
# | reference-based [deconvolution](../../../docs/terms/deconvolution.md), eq. (23.3) | constrained least squares |
# | [beta-binomial](../../../docs/terms/beta-binomial-distribution.md) models for bisulfite counts, eq. (23.2) | maximising a [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) with `scipy.optimize.minimize` |
# | regions versus positions | running means and label [permutation](../../../docs/terms/permutation-test.md) |
#
# **Where this fits.** Methylation brings bounded proportions (beta values)
# and a dominant confounder, cell composition, whose causal role must be
# decided (Module 32). It also uses deconvolution (Applied 42) and region-
# level testing.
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
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
from scipy.optimize import minimize
from scipy.special import betaln, gammaln

OUT = setup("23_methylation_epigenomics")
rng = np.random.default_rng(23)
to_beta = lambda M: 2 ** M / (2 ** M + 1)            # inverse of (23.1)
to_M = lambda b: np.log2(b / (1 - b))                # (23.1)

# %% [markdown]
# ## 1. Beta values and M-values
#
# From methylated and unmethylated intensities (eq. (23.1)):
#
# $$\beta = \frac{M_{\text{int}}}{M_{\text{int}} + U_{\text{int}} + \alpha},\qquad M = \log_2\frac{\beta}{1-\beta}$$
#
# where $M_{\text{int}}$ and $U_{\text{int}}$ are the methylated and
# unmethylated intensities, $\alpha$ (about 100) stabilises dim probes, $\beta$
# is the fraction methylated and $M$ the M-value. $\beta$ is bounded by 0 and
# 1, so its spread shrinks near the bounds.
#
# **What this cell does.** Simulates 3,000 CpGs x 20 samples with the same
# noise on the M scale, then plots each CpG's SD against its mean on both
# scales. **Output:** a two-panel figure.

# %%
Mmu = rng.normal(0, 2.5, 3000); Mx = Mmu[:, None] + rng.normal(0, 0.4, (3000, 20)); Bx = to_beta(Mx)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.scatter(Bx.mean(1), Bx.std(1), s=3, color=COLORS["orange"]); ax1.set_xlabel("mean beta"); ax1.set_ylabel("SD across samples")
ax1.set_title("Beta scale: spread depends on the mean")
ax2.scatter(Mx.mean(1), Mx.std(1), s=3, color=COLORS["blue"]); ax2.set_xlabel("mean M-value"); ax2.set_ylabel("SD across samples")
ax2.set_ylim(0, 0.8); ax2.set_title("M scale: roughly constant spread")
show(fig, "beta_vs_m")

# %% [markdown]
# **What you see.** On the beta scale an arch: CpGs near 0 or 1 barely vary,
# mid-range CpGs vary a lot, which breaks the equal-variance assumption of a
# linear model. On the M scale the spread is flat. **Model on M, report on
# beta.**
#

# %% [markdown]
# ### Example 1: Report an M-value effect as a beta difference
#
# **Goal.** A CpG gains 1 unit on the M scale. Convert to beta at a
# baseline beta of 0.5 and of 0.9.

# %%
for b0 in (0.5, 0.9):
    b1 = to_beta(to_M(b0) + 1)
    print(f"baseline {b0}: new beta {b1:.3f} (change {b1 - b0:+.3f})")

# %% [markdown]
# **What you see.** From 0.5 to 0.667 (+0.167); from 0.9 to 0.947
# (+0.047).
#
# **Why.** The same M-scale effect is a bigger beta change near 0.5
# than near the bounds: report beta values at the actual baseline.
#

# %% [markdown]
# ## 2. A whole-blood cohort where cell composition confounds
#
# **What this cell does.** Simulates 60 people (30 cases) whose blood is a mix
# of neutrophils (fraction $w$) and lymphocytes; cases have about 10 points more
# neutrophils. 300 CpGs differ strongly between the two cell types; 60 other
# CpGs are directly changed by disease (+0.8 on the M scale); the rest do
# nothing. Each sample's beta is the mixture of the two cell-type profiles.
# **Output:** a figure of $w$ by group.

# %%
n, P = 60, 2000
case = np.repeat([0, 1], 30)
w = np.clip(rng.normal(0.55 + 0.10 * case, 0.08), 0.2, 0.9)          # neutrophil fraction
Mb = rng.normal(0, 2, P); dcell = np.where(np.arange(P) < 300, 1.5, 0.0)
B_neu, B_lym = to_beta(Mb + dcell), to_beta(Mb - dcell)             # cell-type reference profiles
mix = w[:, None] * B_neu + (1 - w[:, None]) * B_lym                 # 60 x 2000 betas
direct = np.zeros(P); direct[300:360] = 0.8
M = to_M(mix) + np.outer(case, direct) + rng.normal(0, 0.4, (n, P))
cls = np.where(np.arange(P) < 300, "cell-type CpG", np.where(direct > 0, "disease CpG", "null CpG"))
fig, ax = plt.subplots(figsize=(5, 3.4))
ax.boxplot([w[case == 0], w[case == 1]], widths=0.5); ax.set_xticks([1, 2], ["control", "case"])
ax.set_ylabel("neutrophil fraction w"); ax.set_title("Cases have more neutrophils")
show(fig, "composition")

# %% [markdown]
# **What you see.** Composition differs between groups, so every CpG that
# differs between neutrophils and lymphocytes will also differ between cases
# and controls, whether or not the disease touches it directly.
#

# %% [markdown]
# ## 3. Reference-based deconvolution
#
# With a reference matrix $\mathbf R$ of sorted-cell methylation (one column per
# cell type), eq. (23.3) estimates each sample's proportions:
#
# $$\hat{\mathbf w}_j = \arg\min_{\mathbf w\ge0,\ \sum_c w_c = 1}\big\|\mathbf y_j - \mathbf R\mathbf w\big\|_2^2$$
#
# where $\mathbf y_j$ is sample $j$'s beta profile over the reference CpGs. With
# two cell types, $\mathbf w = (w, 1-w)$ and the solution has a closed form:
# $\hat w = \langle \mathbf y - \mathbf r_2,\ \mathbf r_1 - \mathbf r_2\rangle / \|\mathbf r_1 - \mathbf r_2\|^2$,
# clipped to $[0, 1]$ (a projection; more cell types need quadratic
# programming).
#
# **What this cell does.** Estimates $w$ from the 300 cell-type CpGs using the
# known reference profiles and compares with the truth. **Output:** a figure.

# %%
ref = np.arange(300); d_ref = B_neu[ref] - B_lym[ref]
Bobs = to_beta(M)
w_hat = np.clip(((Bobs[:, ref] - B_lym[ref]) @ d_ref) / (d_ref @ d_ref), 0, 1)   # (23.3), two cell types
fig, ax = plt.subplots(figsize=(5, 4))
ax.scatter(w, w_hat, c=np.where(case == 1, COLORS["red"], COLORS["blue"]), s=20)
ax.plot([0.2, 0.9], [0.2, 0.9], "k--", lw=0.8); ax.set_xlabel("true neutrophil fraction"); ax.set_ylabel("estimated (23.3)")
ax.set_title(f"Deconvolution: r = {np.corrcoef(w, w_hat)[0, 1]:.3f}")
show(fig, "deconvolution")

# %% [markdown]
# **What you see.** The estimates track the truth closely (red cases sit to
# the right). With real data the reference comes from sorted cells (for
# example the FlowSorted packages).
#

# %% [markdown]
# ## 4. Probe-wise tests, with and without the composition
#
# **What this cell does.** For every CpG fits $M \sim \text{case}$ and
# $M \sim \text{case} + \hat w$ by least squares (all CpGs at once), applies [BH](../../../docs/terms/benjamini-hochberg.md),
# and counts discoveries by CpG class. **Output:** a figure.

# %%
def case_pvals(Xd):
    B_, res_, *_ = np.linalg.lstsq(Xd, M, rcond=None); df_ = n - Xd.shape[1]
    s2 = (M - Xd @ B_).var(0, ddof=0) * n / df_
    t_ = B_[1] / np.sqrt(s2 * np.linalg.inv(Xd.T @ Xd)[1, 1])
    return 2 * st.t.sf(np.abs(t_), df_)
def bh_adj(p):
    o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1); a = np.empty_like(p)
    a[o] = np.minimum(1, np.minimum.accumulate(r[::-1])[::-1]); return a
fits = {"M ~ case": case_pvals(np.column_stack([np.ones(n), case])),
        "M ~ case + w_hat": case_pvals(np.column_stack([np.ones(n), case, w_hat]))}
counts = pd.DataFrame({k: pd.Series(bh_adj(p) < 0.05).groupby(cls).sum() for k, p in fits.items()}).T
fig, ax = plt.subplots(figsize=(6.5, 3.4))
left = np.zeros(2)
for c_, col in zip(counts.columns, ["orange", "green", "grey"]):
    ax.barh(counts.index, counts[c_], left=left, color=COLORS[col], label=c_); left += counts[c_].values
ax.invert_yaxis(); ax.set_xlabel("CpGs with BH-adjusted p < 0.05"); ax.legend(fontsize=8, loc="lower right")
ax.set_title("Unadjusted, the cell-type CpGs swamp the list")
show(fig, "adjustment")
show_table(counts)

# %% [markdown]
# **What you see.** Without adjustment most discoveries are cell-type CpGs
# (orange): real differences between groups, but caused by composition. With
# $\hat w$ in the model, the list is essentially the 60 disease CpGs. Whether
# to adjust is a causal question (Module 32): if composition is a
# **confounder**, adjust; if the disease acts **through** composition (a
# mediator), adjusting removes part of the effect you want; and composition may
# be the outcome of interest itself.
#

# %% [markdown]
# ### Example 2: Probe-number bias in gene-set tests
#
# **Goal.** If each probe is "significant" at random with probability
# 0.05, compute the chance that a gene with $k = 1, 10, 40$ probes has at least
# one hit: $1 - 0.95^k$.

# %%
for k3 in (1, 10, 40):
    print(f"k = {k3}: P(at least one hit) = {1 - 0.95 ** k3:.2f}")

# %% [markdown]
# **What you see.** 0.05, 0.40, 0.87.
#
# **Why.** Probe-rich genes are "hit" far more often by chance, so
# pathways full of them look enriched in every study; `missMethyl::gometh`
# corrects for this.
#

# %% [markdown]
# ## 5. Bisulfite sequencing needs a beta-binomial
#
# Sequencing gives $y_{ij}$ methylated reads out of $N_{ij}$ at CpG $i$ in
# sample $j$. Eq. (23.2):
#
# $$y_{ij}\mid\pi_{ij}\sim\mathrm{Bin}(N_{ij},\pi_{ij}),\quad \pi_{ij}\sim\mathrm{Beta}(a_{ij},b_{ij}),\quad \operatorname{logit}\mathbb E[\pi_{ij}] = \mathbf x_j^\top\boldsymbol\beta_i$$
#
# where $\pi_{ij}$ is the sample's true methylation fraction, varying between
# people. Its [variance](../../../docs/terms/variance.md) $N\pi(1-\pi)[1+(N-1)\rho]$, with $\rho = 1/(a+b+1)$,
# exceeds the [binomial](../../../docs/terms/binomial-distribution.md)'s: a plain binomial model treats a 200x CpG as 100 times
# more certain than a 2x one and ignores biological variability.
#
# **What this cell does.** 300 CpGs with **no** group difference, 10 vs 10
# samples, coverage from 2 to 200 reads, between-person variability
# $\rho = 0.05$. Tests each CpG with a [likelihood ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) (Module 13) under
# a binomial model (closed form) and a beta-binomial model (maximised
# numerically). **Output:** a figure of the false positive rates.

# %%
grp = np.repeat([0, 1], 10); theta = 1 / 0.05 - 1                   # a + b, so rho = 1 / (a + b + 1) = 0.05
def bb_nll(par, y, N, X_):
    mu_ = 1 / (1 + np.exp(-(X_ @ par[:-1]))); th = np.exp(par[-1])
    a_, b_ = mu_ * th, (1 - mu_) * th
    return -np.sum(gammaln(N + 1) - gammaln(y + 1) - gammaln(N - y + 1) + betaln(y + a_, N - y + b_) - betaln(a_, b_))
def binom_ll(y, N, groups):
    ll = 0.0
    for g_ in np.unique(groups):
        p_ = y[groups == g_].sum() / N[groups == g_].sum(); p_ = np.clip(p_, 1e-9, 1 - 1e-9)
        ll += np.sum(y[groups == g_] * np.log(p_) + (N - y)[groups == g_] * np.log(1 - p_))
    return ll
p_bin, p_bb = [], []
X1, X0 = np.column_stack([np.ones(20), grp]), np.ones((20, 1))
for _ in range(300):
    N = np.round(np.exp(rng.uniform(np.log(2), np.log(200), 20))).astype(int)
    mu0 = rng.uniform(0.2, 0.8); pi = rng.beta(mu0 * theta, (1 - mu0) * theta, 20); y = rng.binomial(N, pi)
    p_bin.append(st.chi2.sf(2 * (binom_ll(y, N, grp) - binom_ll(y, N, np.zeros(20))), 1))
    f1 = minimize(bb_nll, [0, 0, 2], args=(y, N, X1), method="Nelder-Mead", options={"maxiter": 2000})
    f0 = minimize(bb_nll, [0, 2], args=(y, N, X0), method="Nelder-Mead", options={"maxiter": 2000})
    p_bb.append(st.chi2.sf(max(0.0, 2 * (f0.fun - f1.fun)), 1))
fpr = {"binomial LRT": np.mean(np.array(p_bin) < 0.05), "beta-binomial LRT (23.2)": np.mean(np.array(p_bb) < 0.05)}
fig, ax = plt.subplots(figsize=(6, 3.2))
ax.barh(list(fpr), list(fpr.values()), color=[COLORS["red"], COLORS["blue"]]); ax.axvline(0.05, ls="--", color="black")
ax.invert_yaxis(); ax.set_xlabel("false positive rate (300 null CpGs)"); ax.set_title("Ignoring between-person variability inflates errors")
show(fig, "betabinomial")

# %% [markdown]
# **What you see.** The binomial model calls a large share of null CpGs
# significant: it treats reads as the replicates and ignores that people
# differ. The beta-binomial holds close to 5%. (DSS, methylKit with
# [overdispersion](../../../docs/terms/overdispersion.md), and edgeR's methylation workflow all build this in.)
#

# %% [markdown]
# ### Example 3: How much overdispersion?
#
# **Goal.** With $\rho = 0.05$, compute the beta-binomial variance
# inflation $1 + (N-1)\rho$ at coverage 2 and 200.

# %%
rho2 = 0.05
for N2 in (2, 200):
    print(f"N = {N2}: variance inflation {1 + (N2 - 1) * rho2:.2f}")

# %% [markdown]
# **What you see.** 1.05 and 10.95.
#
# **Why.** High-coverage CpGs are the most overdispersed relative to
# the binomial: deep sequencing cannot remove person-to-person variability.
#

# %% [markdown]
# ## 6. Regions beat single positions
#
# Neighbouring CpGs are correlated and often change together. Combining
# adjacent statistics gains [power](../../../docs/terms/power.md), but the [correlation](../../../docs/terms/correlation.md) makes naive combination
# anti-conservative, so significance is assessed by permuting sample labels.
#
# **What this cell does.** 200 CpGs along a region with correlated noise
# (AR(1), correlation 0.7 between neighbours), 20 vs 20 samples, and a
# differentially methylated region at CpGs 90-110 (+0.4 on the M scale).
# Computes per-CpG t statistics, a running mean over 7 CpGs, and a permutation
# threshold for the maximum running mean. **Output:** a two-panel figure.

# %%
nC, pos = 200, np.arange(200); g6 = np.repeat([0, 1], 20)
E6 = np.zeros((40, nC)); E6[:, 0] = rng.normal(size=40)
for k in range(1, nC):
    E6[:, k] = 0.7 * E6[:, k - 1] + np.sqrt(1 - 0.49) * rng.normal(size=40)
M6 = 0.5 * E6 + np.outer(g6, np.where((pos >= 90) & (pos <= 110), 0.4, 0.0))
def tstats(labels):
    return st.ttest_ind(M6[labels == 1], M6[labels == 0], axis=0).statistic
smooth = lambda t_: np.convolve(t_, np.ones(7) / 7, mode="same")
t_obs = tstats(g6); p_cpg = 2 * st.t.sf(np.abs(t_obs), 38)
null_max = [np.max(np.abs(smooth(tstats(rng.permutation(g6))))) for _ in range(500)]
thr = np.quantile(null_max, 0.95)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 5), sharex=True)
ax1.scatter(pos, -np.log10(p_cpg), s=8, color=COLORS["grey"]); ax1.axhline(-np.log10(0.05 / nC), ls="--", color=COLORS["red"], label="Bonferroni, single CpGs")
ax1.axvspan(90, 110, color=COLORS["orange"], alpha=0.15, label="true region"); ax1.set_ylabel("-log10 p per CpG"); ax1.legend(fontsize=8)
ax2.plot(pos, smooth(t_obs), color=COLORS["blue"]); ax2.axhline(thr, ls="--", color=COLORS["red"], label="permutation 95% threshold")
ax2.axhline(-thr, ls="--", color=COLORS["red"]); ax2.axvspan(90, 110, color=COLORS["orange"], alpha=0.15)
ax2.set_xlabel("CpG position"); ax2.set_ylabel("running mean of t (7 CpGs)"); ax2.legend(fontsize=8)
show(fig, "regions")

# %% [markdown]
# **What you see.** Top: few single CpGs pass a [Bonferroni](../../../docs/terms/bonferroni-correction.md) line. Bottom: the
# smoothed statistic rises clearly above the permutation threshold across the
# true region. The permutation keeps the neighbour correlation intact, so the
# threshold is honest.
#

# %% [markdown]
# ## What to take away
#
# 1. Model on M-values, report on beta.
# 2. Cell composition dominates blood methylation: estimate it (23.3) and decide
#    its causal role before adjusting.
# 3. Bisulfite counts need a beta-binomial model, not a binomial.
# 4. Region-level statistics with permutation thresholds beat single CpGs.
# 5. Correct gene-set tests for probes per gene.
#
# **Next:** [Module 58 Peaks: CUT&RUN, CUT&Tag and ChIP-seq](58_peaks_and_binding.ipynb).
