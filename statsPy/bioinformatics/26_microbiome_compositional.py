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
# # Applied 26: Microbiome and compositional data
#
# **Curriculum link:** `stats.md` -> Topic 26, equations (26.1)-(26.6)
# ([Topic 26](../../../stats.md#topic-26-microbiome-and-compositional-data))
# **Core modules used:** 02 (closure), 10 (spurious [correlation](../../../glossary.md#correlation)), 18 (distances), 07 ([permutation tests](../../../glossary.md#permutation-test))
#
# **Next:** [Applied 27 Spatial omics](27_spatial_omics.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | a 16S case/control stool study, about 100 taxa |
# | **Assay** | amplicon read counts: only **relative** abundance is observed |
# | **Key threats** | closure, zeros, varying depth, dispersion versus location |
# | **Here** | simulated from **known absolute abundances**, then turned into reads |
#
# **Why this module is different.** We simulate the absolute truth first, so
# we can see exactly what sequencing (which only measures shares) hides.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | sequencing as a [multinomial](../../../glossary.md#multinomial-distribution) draw of shares, eq. (26.1) | `rng.multinomial` |
# | [compositional](../../../glossary.md#compositional-data) closure and spurious correlation, eq. (2.7) | row-normalising a matrix |
# | [clr](../../../glossary.md#centred-log-ratio) and alr log-ratios, eq. (26.2)-(26.3); zeros | geometric means, pseudocounts |
# | bias-corrected differential abundance, eq. (26.4) | per-sample median centring |
# | alpha diversity and rarefaction, eq. (26.5) | subsampling reads |
# | [PERMANOVA](../../../glossary.md#permanova) and the dispersion trap, eq. (26.6) | distance matrices and permutations |
#
# **Where this fits.** Microbiome counts only tell us shares of a whole. The
# closure problem met briefly in Applied 21-22 becomes the central issue here,
# handled with log-ratios and distance-based tests.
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

OUT = setup("26_microbiome_compositional")
rng = np.random.default_rng(26)

# %% [markdown]
# ## 1. Absolute truth, relative observation
#
# Sequencing draws $N_j$ reads from the **shares** of the absolute abundances
# $\mathbf A_j$ (eq. (26.1)):
#
# $$\mathbf Y_j \sim \mathrm{Multinomial}\big(N_j,\ \mathbf A_j/\textstyle\sum_d A_{dj}\big)$$
#
# where $\mathbf Y_j$ are the read counts of the $D$ taxa in sample $j$ and
# $N_j$ its sequencing depth. Only ratios of $\mathbf A_j$ survive.
#
# **What this cell does.** 40 samples (20 control, 20 case), 100 taxa. In
# cases the dominant taxon blooms 20-fold and taxa 2-11 rise 3-fold; the other
# 89 taxa do not change in absolute terms. Rare taxa are absent from some
# samples (structural zeros). Depth varies from 5,000 to 50,000 reads. A qPCR
# total-load measurement is also simulated. **Output:** a figure of relative
# abundances.

# %%
nS, D = 40, 100; grp = np.repeat([0, 1], 20)
mu_d = rng.normal(4, 1.5, D); mu_d[0] = 9                                  # taxon 1 is dominant
eff = np.zeros(D); eff[0] = np.log(20); eff[1:11] = np.log(3); changed = eff != 0
A = np.exp(mu_d + rng.normal(0, 0.8, (nS, D)) + np.outer(grp, eff))
A *= rng.uniform(size=(nS, D)) > np.where(mu_d < 3, 0.4, 0.0)            # structural zeros for rare taxa
depth = rng.integers(5000, 50001, nS)
Y = np.array([rng.multinomial(depth[j], A[j] / A[j].sum()) for j in range(nS)])
load = A.sum(1) * np.exp(rng.normal(0, 0.1, nS))                          # qPCR total load (with error)
prop = Y / Y.sum(1, keepdims=True)
top = np.argsort(-prop.mean(0))[:8]
fig, ax = plt.subplots(figsize=(9, 3.6))
bottom = np.zeros(nS); cmap = plt.get_cmap("tab10")
for k, d in enumerate(top):
    ax.bar(range(nS), prop[:, d], bottom=bottom, color=cmap(k), label=f"taxon {d + 1}"); bottom += prop[:, d]
ax.bar(range(nS), 1 - bottom, bottom=bottom, color="lightgrey", label="other")
ax.axvline(19.5, color="black"); ax.set_xlabel("sample (left 20 controls, right 20 cases)"); ax.set_ylabel("relative abundance")
ax.legend(fontsize=7, ncol=9, loc="lower center", bbox_to_anchor=(0.5, 1.0)); ax.set_xlim(-0.6, nS - 0.4)
show(fig, "composition")

# %% [markdown]
# **What you see.** In cases one taxon takes most of the reads, so every other
# taxon's share shrinks, including the 89 that did not change at all.
#
# ## 2. What closure does to an unchanged taxon
#
# **What this cell does.** Compares one unchanged taxon between groups on the
# absolute scale (truth) and as a relative abundance. **Output:** a two-panel
# figure.

# %%
d0 = int(np.argsort(-mu_d)[15])                                           # a common, unchanged taxon
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.4))
ax1.boxplot([np.log10(A[grp == 0, d0] + 1), np.log10(A[grp == 1, d0] + 1)], widths=0.5); ax1.set_xticks([1, 2], ["control", "case"])
ax1.set_ylabel("log10 absolute abundance"); ax1.set_title(f"Taxon {d0 + 1}: absolute (unchanged)")
ax2.boxplot([np.log10(prop[grp == 0, d0] + 1e-5), np.log10(prop[grp == 1, d0] + 1e-5)], widths=0.5); ax2.set_xticks([1, 2], ["control", "case"])
ax2.set_ylabel("log10 relative abundance"); ax2.set_title("Relative: appears to fall")
show(fig, "closure")

# %% [markdown]
# **What you see.** The absolute abundance is the same in both groups; the
# relative abundance drops several-fold in cases. A test on proportions would
# call it "depleted". Relative data cannot say whether taxon 1 bloomed or
# everything else shrank.
#
# ## 3. Log-ratios, zeros, and spurious correlation
#
# The centred log-ratio (eq. (26.2)) and additive log-ratio (eq. (26.3)):
#
# $$\operatorname{clr}(\mathbf x) = \Big(\log\frac{x_1}{g(\mathbf x)},\dots,\log\frac{x_D}{g(\mathbf x)}\Big),\qquad \operatorname{alr}(\mathbf x) = \Big(\log\frac{x_1}{x_D},\dots,\log\frac{x_{D-1}}{x_D}\Big)$$
#
# where $\mathbf x$ are one sample's abundances of $D$ taxa and
# $g(\mathbf x) = (x_1\cdots x_D)^{1/D}$ their geometric mean. Ratios do not
# change under closure, so log-ratios are the natural scale. $\log 0$ is
# undefined, so zeros need a pseudocount (here 0.5): report it and check that
# results survive another choice.
#
# **What this cell does.** Computes pairwise correlations among 40 common
# unchanged taxa across samples, on the absolute scale (truth), on relative
# abundances, and on clr values. **Output:** a figure.

# %%
def clr(M_, pc=0.5):
    L = np.log(M_ + pc); return L - L.mean(1, keepdims=True)           # (26.2)
common = np.setdiff1d(np.argsort(-mu_d)[:50], np.flatnonzero(changed))[:40]
def pair_corr(M_):
    C = np.corrcoef(M_[:, common].T); return C[np.triu_indices(len(common), 1)]
cors = {"absolute (truth)": pair_corr(np.log(A + 1)), "relative abundance": pair_corr(prop), "clr": pair_corr(clr(Y))}
fig, ax = plt.subplots(figsize=(6.5, 3.6))
b = np.linspace(-1, 1, 41)
for (k, v), col in zip(cors.items(), ["grey", "red", "blue"]):
    ax.hist(v, b, alpha=0.55, color=COLORS[col], label=f"{k}: mean r = {v.mean():.2f}")
ax.set_xlabel("correlation between two unchanged taxa"); ax.set_ylabel("pairs"); ax.legend(fontsize=8)
ax.set_title("Closure manufactures correlation")
show(fig, "spurious_correlation")

# %% [markdown]
# **What you see.** Truly independent taxa (grey) have correlations centred on
# 0. As relative abundances they are strongly positively correlated: they all
# shrink together when taxon 1 blooms. The clr removes most of this. Never build
# a correlation network on relative abundances; use log-ratio based methods
# (proportionality, SparCC, SPIEC-EASI).
#
# ## 4. Differential abundance against the known truth
#
# ANCOM-BC's idea (eq. (26.4)):
# $\mathbb E[\log Y_{dj}] = \log A_{dj} + \log d_j$, where $d_j$ is sample $j$'s
# unknown sampling fraction, shared by all its taxa. If most taxa do not change,
# $\log d_j$ can be estimated as the sample's median (over taxa) deviation of
# $\log Y_{dj}$ from each taxon's average, and removed. A spike-in or qPCR
# total load instead measures the scaling directly.
#
# **What this cell does.** Tests every taxon (Welch [t-test](../../../glossary.md#t-test), [BH](../../../glossary.md#benjamini-hochberg) at 0.05) on four
# scales: relative abundance; clr; bias-corrected log counts; and absolute
# abundance estimated from the qPCR load. The truth is 11 changed taxa.
# **Output:** a figure.

# %%
def test(M_):
    p_ = st.ttest_ind(M_[grp == 1], M_[grp == 0], axis=0, equal_var=False).pvalue; p_ = np.where(np.isnan(p_), 1, p_)
    o = np.argsort(p_); r_ = p_[o] * D / np.arange(1, D + 1); q = np.empty(D); q[o] = np.minimum(1, np.minimum.accumulate(r_[::-1])[::-1])
    return q < 0.05
Lc = np.log(Y + 0.5)
logd = np.median(Lc - Lc.mean(0), axis=1)                                 # (26.4): sample-specific bias
scales = {"relative abundance": prop, "clr": clr(Y), "bias-corrected log counts": Lc - logd[:, None],
          "absolute (qPCR anchor)": np.log(prop * load[:, None] + 1e-3)}
res = pd.DataFrame({k: {"true": int((test(v) & changed).sum()), "false": int((test(v) & ~changed).sum())} for k, v in scales.items()}).T
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.barh(res.index, res["true"], color=COLORS["green"], label="true (11 taxa changed)")
ax.barh(res.index, res["false"], left=res["true"], color=COLORS["red"], label="false")
ax.invert_yaxis(); ax.set_xlabel("taxa called differentially abundant"); ax.legend(fontsize=8, loc="lower right")
ax.set_title("The scale decides the answer")
show(fig, "differential_abundance")
show_table(res)

# %% [markdown]
# **What you see.** Tests on relative abundance call dozens of unchanged taxa
# "depleted". clr and [bias](../../../glossary.md#bias) correction remove most of that, because only a few
# taxa changed; the absolute anchor answers the absolute question directly.
# State whether your claim is about relative or absolute abundance.
#
# ## 5. Alpha diversity depends on depth
#
# Within-sample diversity (eq. (26.5)):
#
# $$H = -\sum_d p_d\ln p_d,\qquad D_{\text{Simpson}} = 1 - \sum_d p_d^2,\qquad \text{Chao1} = S_{\text{obs}} + \frac{f_1^2}{2f_2}$$
#
# where $p_d$ is taxon $d$'s share, $S_{\text{obs}}$ the number of taxa
# observed, and $f_1, f_2$ the numbers of taxa seen exactly once and twice.
#
# **What this cell does.** Subsamples the reads of one sample to increasing
# depths (rarefaction) and computes observed richness, Chao1 and Shannon.
# **Output:** a two-panel figure.

# %%
def alpha(counts):
    c = counts[counts > 0]; p_ = c / c.sum(); f1, f2 = np.sum(c == 1), np.sum(c == 2)
    return len(c), len(c) + (f1 ** 2 / (2 * f2) if f2 > 0 else f1 * (f1 - 1) / 2), -np.sum(p_ * np.log(p_))
j0 = int(np.argmax(depth)); depths = [100, 200, 500, 1000, 2000, 5000, 10000, int(depth[j0])]
curves = np.array([np.mean([alpha(rng.multivariate_hypergeometric(Y[j0], k)) for _ in range(20)], axis=0) for k in depths])
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.plot(depths, curves[:, 0], "o-", color=COLORS["blue"], label="observed richness"); ax1.plot(depths, curves[:, 1], "s-", color=COLORS["orange"], label="Chao1")
ax1.set_xscale("log"); ax1.set_xlabel("reads (subsampled)"); ax1.set_ylabel("number of taxa"); ax1.legend(fontsize=8); ax1.set_title("Richness keeps rising with depth")
ax2.plot(depths, curves[:, 2], "o-", color=COLORS["green"]); ax2.set_xscale("log"); ax2.set_xlabel("reads (subsampled)"); ax2.set_ylabel("Shannon H")
ax2.set_title("Shannon stabilises early")
show(fig, "rarefaction")

# %% [markdown]
# **What you see.** Observed richness climbs with depth, so samples sequenced
# more deeply look more diverse; Chao1 corrects part of this; Shannon
# stabilises after a few thousand reads. Compare richness only at a common
# depth (rarefying is defensible here, not for differential abundance).
#
# ## 6. PERMANOVA and the dispersion trap
#
# PERMANOVA (eq. (26.6)) tests group differences on a distance matrix:
#
# $$F = \frac{\mathrm{SS}_{\text{between}}/(a-1)}{\mathrm{SS}_{\text{within}}/(N-a)}$$
#
# with $\mathrm{SS}_{\text{total}} = \frac1N\sum_{i<j}d_{ij}^2$,
# $\mathrm{SS}_{\text{within}} = \sum_g\frac1{n_g}\sum_{i<j\in g}d_{ij}^2$ and
# $\mathrm{SS}_{\text{between}} = \mathrm{SS}_{\text{total}} - \mathrm{SS}_{\text{within}}$,
# where $a$ is the number of groups, $N$ the number of samples, $n_g$ the size
# of group $g$ and $d_{ij}$ the distance between samples $i$ and $j$; the [p-value](../../../glossary.md#p-value)
# comes from permuting labels. It reacts to different **spread** as well as
# different **centres**, so pair it with a dispersion test (PERMDISP: compare
# distances to each group's centroid).
#
# **What this cell does.** Builds two groups with the **same** centre but
# twice the spread (in clr space, Aitchison distance = Euclidean distance of
# clr vectors, eq. (18.5)); runs PERMANOVA and PERMDISP with 999 permutations.
# **Output:** a two-panel figure.

# %%
g6 = np.repeat([0, 1], 20)
Z6 = rng.normal(0, 1, (40, 30)) * np.where(g6 == 1, 2.0, 1.0)[:, None]     # same centre, different spread
Dm = np.sqrt(((Z6[:, None, :] - Z6[None, :, :]) ** 2).sum(2))
def permanova_F(Dm, g):
    N_ = len(g); iu = np.triu_indices(N_, 1); sst = (Dm[iu] ** 2).sum() / N_
    ssw = sum((Dm[np.ix_(g == k, g == k)][np.triu_indices((g == k).sum(), 1)] ** 2).sum() / (g == k).sum() for k in (0, 1))
    return (sst - ssw) / (ssw / (N_ - 2))
def disp_F(Z_, g):
    dc = np.array([np.linalg.norm(Z_[i] - Z_[g == g[i]].mean(0)) for i in range(len(g))])
    return st.f_oneway(dc[g == 0], dc[g == 1]).statistic, dc
F_obs = permanova_F(Dm, g6); Fd_obs, dcen = disp_F(Z6, g6)
perm = [rng.permutation(g6) for _ in range(999)]
p_perm = (1 + sum(permanova_F(Dm, q) >= F_obs for q in perm)) / 1000
p_disp = (1 + sum(disp_F(Z6, q)[0] >= Fd_obs for q in perm)) / 1000
pc = np.linalg.svd(Z6 - Z6.mean(0), full_matrices=False); xy = pc[0][:, :2] * pc[1][:2]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
ax1.scatter(xy[:, 0], xy[:, 1], c=np.where(g6 == 1, COLORS["red"], COLORS["blue"]), s=25)
ax1.set_xlabel("PC1"); ax1.set_ylabel("PC2"); ax1.set_title(f"PERMANOVA p = {p_perm:.3f}")
ax2.boxplot([dcen[g6 == 0], dcen[g6 == 1]], widths=0.5); ax2.set_xticks([1, 2], ["group A", "group B"])
ax2.set_ylabel("distance to group centroid"); ax2.set_title(f"PERMDISP p = {p_disp:.3f}: a spread difference")
show(fig, "permanova_dispersion")

# %% [markdown]
# **What you see.** The groups share a centre (left), yet PERMANOVA can come
# out significant because group B is more spread out, which PERMDISP confirms
# (right). A significant PERMANOVA alone does not mean "the communities
# differ in composition"; report both tests.
#
# # Problems
#
# ## Problem 1: clr by hand
#
# **Your task.** A sample has abundances 10, 20, 40. Compute the geometric
# mean and the clr (eq. (26.2)).
#
# **What you should see.** $g = 20$; clr $= (-0.693, 0, 0.693)$.

# %%
with exercise():
    x1 = np.array([10.0, 20.0, 40.0])
    g1 = np.exp(np.mean(np.log(x1)))
    print(f"g = {g1:.1f};  clr = {np.round(np.log(x1 / ___), 3)}")
## SOLUTION (uncomment to check)
# x1 = np.array([10.0, 20.0, 40.0])
# g1 = np.exp(np.mean(np.log(x1)))
# print(f"g = {g1:.1f};  clr = {np.round(np.log(x1 / g1), 3)}")

# %% [markdown]
# **Explanation.** Multiplying every abundance by the same factor (a different
# depth) leaves the clr unchanged: that is why it suits relative data.
#
# ## Problem 2: Shannon and Simpson
#
# **Your task.** Compute Shannon $H$ and Simpson's index for shares
# $(0.5, 0.25, 0.25)$ (eq. (26.5)).
#
# **What you should see.** $H = 1.040$; Simpson $= 0.625$.

# %%
with exercise():
    p2 = np.array([0.5, 0.25, 0.25])
    print(f"H = {-np.sum(p2 * np.log(p2)):.3f};  Simpson = {1 - np.sum(p2 ** ___):.3f}")
## SOLUTION (uncomment to check)
# p2 = np.array([0.5, 0.25, 0.25])
# print(f"H = {-np.sum(p2 * np.log(p2)):.3f};  Simpson = {1 - np.sum(p2 ** 2):.3f}")

# %% [markdown]
# **Explanation.** Simpson is the chance that two random reads come from
# different taxa; Shannon weights rare taxa more.
#
# ## Problem 3: Chao1
#
# **Your task.** A sample shows 30 taxa, 8 of them seen once and 4 seen twice.
# Compute Chao1.
#
# **What you should see.** 38.

# %%
with exercise():
    S_obs, f1, f2 = 30, 8, 4
    print(f"Chao1 = {S_obs + f1 ** 2 / (2 * ___):.0f}")
## SOLUTION (uncomment to check)
# S_obs, f1, f2 = 30, 8, 4
# print(f"Chao1 = {S_obs + f1 ** 2 / (2 * f2):.0f}")

# %% [markdown]
# **Explanation.** Many singletons relative to doubletons signal many taxa not
# yet seen; Chao1 estimates that unseen part.
#
# ## What to take away
#
# 1. Sequencing measures shares; state whether a claim is relative or absolute.
# 2. Use log-ratios (clr, alr, ilr) before distances, correlations or [PCA](../../../glossary.md#principal-component-analysis), and
#    report how zeros were handled.
# 3. Use bias-corrected differential abundance, or an absolute anchor.
# 4. Rarefy only for diversity comparisons.
# 5. Pair every PERMANOVA with a dispersion test.
#
# **Next:** [Applied 27](27_spatial_omics.ipynb).
