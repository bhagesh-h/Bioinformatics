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
# # Applied 21: Single-cell RNA-seq: replicated inference
#
# **Curriculum link:** `stats.md` -> Topic 21, equations (21.1)-(21.4)
# ([Topic 21](../../../stats.md#topic-21-single-cell-rna-seq-replicated-inference))
# **Core modules used:** 01 (pseudoreplication), 14 ([mixed models](../../../glossary.md#mixed-model)), 18 (double dipping), 20 (bulk RNA-seq)
#
# **Next:** [Applied 22 Cytometry](22_cytometry_differential_abundance.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | Kang et al. 2018 (GSE96583): 8 lupus donors, PBMCs, with and without interferon-beta |
# | **Design** | Paired: each donor gives a control and a stimulated sample |
# | **Unit of inference** | the **[donor](../../../glossary.md#donor)** (8), not the cell (thousands) |
# | **Here** | Simulated with the same hierarchy: donor, sample, cell type, cell |
#
# **The biological question.** Which genes change with stimulation within
# CD14 monocytes, and does the monocyte population itself expand?
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [pseudoreplication](../../../glossary.md#pseudoreplication) among cells, eq. (1.8) | simulating nested data: donor, sample, cell |
# | [pseudobulk](../../../glossary.md#pseudobulk) aggregation, eq. (21.1) | summing counts by group |
# | mixed model alternative, eq. (21.2) | `statsmodels` `mixedlm` |
# | DE vs DS vs DA, eq. (21.3); [compositional](../../../glossary.md#compositional-data) abundance, eq. (21.4) | [Poisson](../../../glossary.md#poisson-distribution) [GLM](../../../glossary.md#generalised-linear-model) with an [offset](../../../glossary.md#offset) |
# | minimum cells per pseudobulk | subsampling |
#
# **Where this fits.** Single-cell data repeat the counts of Applied 20 but
# add a hierarchy: many cells within each donor. This is the pseudoreplication
# of Module 01 and the mixed models of Module 14 in their commonest modern
# form.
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
import statsmodels.api as sm
import statsmodels.formula.api as smf
import warnings
from statsmodels.tools.sm_exceptions import ConvergenceWarning
warnings.simplefilter("ignore", ConvergenceWarning)   # boundary fits (sample variance near 0) are expected here

OUT = setup("21_single_cell_pseudobulk")
rng = np.random.default_rng(21)

# %% [markdown]
# ## 1. Simulating donors, samples, cell types and cells
#
# Each cell's count for gene $g$ is Poisson around
# $s_k \exp(\text{baseline}_{gc} + u_{g,\text{donor}} + v_{g,\text{sample}} + \beta_{gc}\cdot\text{stim})$
# times a gamma cell-to-cell factor (which makes it [negative binomial](../../../glossary.md#negative-binomial-distribution)), where
# $s_k$ is the cell's [size factor](../../../glossary.md#size-factor), $c$ its cell type, $u$ a donor effect (SD
# 0.3), $v$ a sample effect (SD 0.2, a donor-by-condition deviation) and
# $\beta_{gc}$ the stimulation effect: a doubling for 30 genes in CD14 monocytes
# only. Stimulation also doubles the number of monocytes.
#
# **What this cell does.** Builds 16 samples (8 donors x 2 conditions), about
# 7,000 cells and 300 genes. **Output:** a figure of cells per sample and type.

# %%
nd, G = 8, 300; types = ["CD14 mono", "T cell", "B cell"]
samp_donor = np.repeat(np.arange(nd), 2); samp_cond = np.tile([0, 1], nd)   # sample i: donor, condition
base = rng.normal(-1, 1.2, (3, G))                  # log mean count per cell, per type and gene
u = rng.normal(0, 0.3, (nd, 3, G)); v = rng.normal(0, 0.2, (16, 3, G))
beta = np.zeros((3, G)); beta[0, :30] = np.log(2)   # 30 genes double, in monocytes only
de = np.arange(G) < 30
N_i = np.round(400 * np.exp(rng.normal(0, 0.3, nd)))[samp_donor]
props = np.array([0.3, 0.5, 0.2])
Kl, sl, il, cl = [], [], [], []
for i in range(16):
    for c in range(3):
        m = rng.poisson(N_i[i] * props[c] * (2.0 if (c == 0 and samp_cond[i]) else 1.0))
        s = np.exp(rng.normal(0, 0.3, m))
        lam = s[:, None] * np.exp(base[c] + u[samp_donor[i], c] + v[i, c] + beta[c] * samp_cond[i]) * rng.gamma(5, 1 / 5, (m, G))
        Kl.append(rng.poisson(lam)); sl.append(s); il.append(np.full(m, i)); cl.append(np.full(m, c))
Kc, sc, samp, ctype = np.vstack(Kl), np.concatenate(sl), np.concatenate(il), np.concatenate(cl)
ncell = np.array([[np.sum((samp == i) & (ctype == c)) for c in range(3)] for i in range(16)])
fig, ax = plt.subplots(figsize=(8, 3.6))
bottom = np.zeros(16)
for c, col in zip(range(3), ["orange", "blue", "green"]):
    ax.bar(range(16), ncell[:, c], bottom=bottom, color=COLORS[col], label=types[c]); bottom += ncell[:, c]
ax.set_xticks(range(16), [f"D{d + 1}{'S' if t else 'C'}" for d, t in zip(samp_donor, samp_cond)], fontsize=8)
ax.set_ylabel("cells"); ax.legend(fontsize=8, ncol=3); ax.set_title(f"{len(sc)} cells, but only {nd} donors (C control, S stimulated)")
show(fig, "cells_per_sample")

# %% [markdown]
# **What you see.** Thousands of cells, and monocytes (orange) roughly double
# in stimulated samples. But there are only 8 donors: the replication that
# matters for a claim about stimulation.
#
# ## 2. The naive per-cell test
#
# Cells from the same sample share $u$ and $v$, so they are not independent.
# Treating $N$ cells as independent inflates the [test statistic](../../../glossary.md#test-statistic) by about
# $\sqrt{1+(m-1)\rho}$ (eq. (1.8)), where $m$ is cells per sample and $\rho$ the
# [intraclass correlation](../../../glossary.md#intraclass-correlation).
#
# **What this cell does.** For CD14 monocytes, log-normalises each cell
# ($\log(1 + K/s)$) and runs a Welch [t-test](../../../glossary.md#t-test) per gene across all cells,
# stimulated versus control, as if the cells were independent.
# **Output:** the false positive rate among the 270 unchanged genes.

# %%
mono = ctype == 0
Y = np.log1p(Kc[mono] / sc[mono, None])
cond_cell = samp_cond[samp[mono]]
p_naive = st.ttest_ind(Y[cond_cell == 1], Y[cond_cell == 0], axis=0, equal_var=False).pvalue
print(f"{mono.sum()} monocytes; false positive rate among unchanged genes: {np.mean(p_naive[~de] < 0.05):.2f}")

# %% [markdown]
# **What you see.** Far more than 5% of genes with no stimulation effect are
# "significant": sample-to-sample variation is mistaken for a stimulation
# effect because each sample contributes hundreds of correlated cells.
#
# %% [markdown]
# **What this cell does.** Plots one unchanged gene in every monocyte, grouped
# by sample (control samples blue, stimulated red), with each sample's mean as
# a black bar. **Output:** a figure.

# %%
g_null = 40                                                   # a gene with no stimulation effect
fig, ax = plt.subplots(figsize=(8, 3.6))
for i in range(16):
    v = Y[samp[mono] == i, g_null]
    ax.scatter(np.full(len(v), i) + rng.uniform(-0.3, 0.3, len(v)), v, s=2, alpha=0.3,
               color=COLORS["red"] if samp_cond[i] else COLORS["blue"])
    ax.hlines(v.mean(), i - 0.35, i + 0.35, color="black", lw=2)
ax.set_xlabel("sample (blue control, red stimulated)"); ax.set_ylabel("log-normalised expression")
ax.set_title("Cells of one sample share that sample's level")
show(fig, "cells_within_samples")

# %% [markdown]
# **What you see.** The sample means (bars) differ from sample to sample even
# within one condition. A per-cell test treats hundreds of cells per sample as
# independent evidence, so these sample-level shifts look like a stimulation
# effect.
#
# ## 3. Pseudobulk: sum the counts per sample and cell type
#
# Eq. (21.1): $K^{\text{pb}}_{gci} = \sum_{k \in \text{cells}(c,i)} K_{gk}$,
# the sum over all cells $k$ of type $c$ in sample $i$. The pseudobulk matrix
# has one column per sample, and the bulk methods of Applied 20 apply with $n$ =
# number of samples. Here, for brevity, we take log-CPM of the pseudobulk and a
# paired t-test on the 8 within-donor differences (in practice use
# DESeq2/edgeR/limma with donor in the design).
#
# **What this cell does.** Builds the monocyte pseudobulk (16 x 300), tests,
# and compares the [p-value](../../../glossary.md#p-value) [histograms](../../../glossary.md#histogram) of unchanged genes. **Output:** a figure.

# %%
PB = np.array([Kc[mono & (samp == i)].sum(0) for i in range(16)])        # (21.1): 16 samples x G genes
logcpm = np.log2((PB + 0.5) / (PB.sum(1, keepdims=True) + 1) * 1e6)
dlt = logcpm[samp_cond == 1] - logcpm[samp_cond == 0]                     # one difference per donor
p_pb = st.ttest_1samp(dlt, 0, axis=0).pvalue
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
for ax, pv, t, col in [(axs[0], p_naive, "per cell (N cells)", "red"), (axs[1], p_pb, "pseudobulk (8 donors)", "blue")]:
    ax.hist(pv[~de], bins=20, range=(0, 1), color=COLORS[col])
    ax.set_title(f"{t}: {np.mean(pv[~de] < 0.05):.0%} of null genes p < 0.05"); ax.set_xlabel("p-value (unchanged genes)")
axs[0].set_ylabel("genes")
show(fig, "naive_vs_pseudobulk")

# %% [markdown]
# **What you see.** Per-cell p-values of unchanged genes pile up near 0;
# pseudobulk p-values are flat, as null p-values must be. Summing (not
# averaging normalised values) keeps the count nature and lets samples with
# more cells carry more information.
#
# ## 4. Three analyses, side by side
#
# The mixed-model alternative (eq. (21.2)) keeps the cells and models the
# hierarchy: $\log\mathbb E[K_{gk}] = \log s_k + \mathbf x_{i(k)}^\top\boldsymbol\beta_g + u_{i(k)}$
# with a [random intercept](../../../glossary.md#fixed-and-random-effects) $u_i \sim \mathcal N(0, \sigma_u^2)$ per sample $i(k)$
# (the sample cell $k$ came from). For speed we fit its [Gaussian](../../../glossary.md#normal-distribution) version on the
# log-normalised values: fixed effects for stimulation and donor, random
# intercept for sample.
#
# **What this cell does.** Fits the mixed model for 20 changed and 30
# unchanged genes and compares the false positive rate and [power](../../../glossary.md#power) of the three
# approaches. **Output:** a figure.

# %%
genes_sub = np.r_[0:20, 30:60]
cd = pd.DataFrame({"cond": cond_cell, "donor": samp_donor[samp[mono]], "sample": samp[mono]})
p_mm = []
for g in genes_sub:
    cd["y"] = Y[:, g]
    fit = smf.mixedlm("y ~ cond + C(donor)", cd, groups=cd["sample"]).fit(reml=True)
    p_mm.append(fit.pvalues["cond"])
p_mm = np.array(p_mm); de_sub = de[genes_sub]
rates = pd.DataFrame({"false positive rate": [np.mean(p_naive[genes_sub][~de_sub] < 0.05), np.mean(p_mm[~de_sub] < 0.05), np.mean(p_pb[genes_sub][~de_sub] < 0.05)],
                      "power": [np.mean(p_naive[genes_sub][de_sub] < 0.05), np.mean(p_mm[de_sub] < 0.05), np.mean(p_pb[genes_sub][de_sub] < 0.05)]},
                     index=["per cell", "mixed model (21.2)", "pseudobulk (21.1)"])
fig, ax = plt.subplots(figsize=(7, 3.6))
xp = np.arange(3)
ax.bar(xp - 0.2, rates["false positive rate"], 0.4, color=COLORS["red"], label="false positive rate (30 null genes)")
ax.bar(xp + 0.2, rates["power"], 0.4, color=COLORS["green"], label="power (20 changed genes)")
ax.axhline(0.05, ls="--", color="black"); ax.set_xticks(xp, rates.index); ax.set_ylim(0, 1.15); ax.legend(fontsize=8, loc="upper right", ncol=2)
ax.set_title("Account for the sample, and the error rate is controlled")
show(fig, "three_methods")
show_table(rates)

# %% [markdown]
# **What you see.** The per-cell test has high "power" only because it also
# calls many null genes. The mixed model and pseudobulk both keep the false
# positive rate near 5% and find most of the real changes. Pseudobulk is far
# cheaper and easier to audit; the mixed model helps when cell numbers are very
# unbalanced or cell-level [covariates](../../../glossary.md#covariate) matter.
#
# ## 5. Differential abundance is compositional
#
# Eq. (21.3) separates three questions: marker genes between clusters (DE),
# changes within a cell type across conditions (DS, sections 2-4), and changes
# in how common a cell type is (DA). Cell-type proportions sum to 1, so if
# monocytes expand, the others must shrink as proportions. Model the counts
# with the total as an offset (eq. (21.4)):
#
# $$Y_{ci} \sim \mathrm{NB}(\mu_{ci},\phi_c),\qquad \log\mu_{ci} = \log(\text{total cells}_i) + \mathbf x_i^\top\boldsymbol\beta_c$$
#
# where $Y_{ci}$ is the number of cells of type $c$ in sample $i$ and
# $\boldsymbol\beta_c$ the [log fold changes](../../../glossary.md#fold-change-and-log-fold-change) in **proportion**. We fit a
# quasi-Poisson GLM ([variance](../../../glossary.md#variance) proportional to the mean) with donor in the
# design, with and without the offset.
#
# **What this cell does.** Plots the average composition per condition and the
# estimated log2 fold changes, as proportions (with offset) and as absolute
# counts (without). **Output:** a two-panel figure.

# %%
tot = ncell.sum(1)
Xda = np.column_stack([np.ones(16), samp_cond] + [(samp_donor == d).astype(float) for d in range(1, nd)])
est = {}
for lab, off in [("proportion (offset, 21.4)", np.log(tot)), ("absolute count (no offset)", None)]:
    est[lab] = []
    for c in range(3):
        f = sm.GLM(ncell[:, c], Xda, family=sm.families.Poisson(), offset=off).fit(scale="X2")   # quasi-Poisson
        est[lab].append((f.params[1] / np.log(2), 1.96 * f.bse[1] / np.log(2)))
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 3.8))
prop = ncell / tot[:, None]
mp = np.array([prop[samp_cond == k].mean(0) for k in (0, 1)])
left = np.zeros(2)
for c, col in zip(range(3), ["orange", "blue", "green"]):
    ax1.barh([1, 0], mp[:, c], left=left, color=COLORS[col], label=types[c]); left += mp[:, c]
ax1.set_yticks([1, 0], ["control", "stimulated"]); ax1.set_xlabel("average proportion of cells"); ax1.legend(fontsize=8, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0))
for j, (lab, col) in enumerate(zip(est, ["purple", "grey"])):
    e = np.array(est[lab])
    ax2.errorbar(np.arange(3) + (j - 0.5) * 0.25, e[:, 0], yerr=e[:, 1], fmt="o", color=COLORS[col], capsize=3, label=lab)
ax2.axhline(0, color="black", lw=0.8); ax2.set_xticks(range(3), types); ax2.set_ylabel("log2 fold change, stimulated vs control")
ax2.legend(fontsize=8); ax2.set_title("Only monocytes changed in number")
show(fig, "abundance")

# %% [markdown]
# **What you see.** As proportions (purple), monocytes go up and T and B cells
# go down. As absolute counts (grey), only monocytes changed; T and B cells did
# not. Proportions cannot tell "monocytes expanded" from "everything else
# shrank": state which quantity you mean, and never report every population
# with a significant proportion change as independently affected.
#
# ## 6. How many cells does a pseudobulk need?
#
# **What this cell does.** Takes the monocytes of one control sample,
# subsamples $m$ cells 300 times for several $m$, and records the pseudobulk
# log-CPM of a moderately expressed gene. **Output:** a figure of its SD
# against $m$.

# %%
i0 = 0; cells0 = np.flatnonzero(mono & (samp == i0)); g_mid = 30 + int(np.argmin(np.abs(base[0, 30:] - 0.5)))
ms = [3, 5, 10, 20, 50, 100]
sds = []
for m_ in ms:
    vals = []
    for _ in range(300):
        pick = rng.choice(cells0, size=min(m_, len(cells0)), replace=False); pbk = Kc[pick].sum(0)
        vals.append(np.log2((pbk[g_mid] + 0.5) / (pbk.sum() + 1) * 1e6))
    sds.append(np.std(vals))
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.plot(ms, sds, "o-", color=COLORS["blue"]); ax.axvline(10, ls="--", color=COLORS["red"], label="common rule: at least 10 cells")
ax.set_xscale("log"); ax.set_xticks(ms, [str(m_) for m_ in ms]); ax.set_xlabel("cells in the pseudobulk")
ax.set_ylabel("SD of log2 CPM"); ax.legend(fontsize=8); ax.set_title("Few-cell pseudobulks are very noisy")
show(fig, "min_cells")

# %% [markdown]
# **What you see.** The noise falls steeply up to about 10-20 cells and slowly
# after that. Drop (sample x cell type) combinations with too few cells,
# using a rule fixed before looking at the results.
#
# # Problems
#
# ## Problem 1: How much does pseudoreplication inflate t?
#
# **Your task.** With $m = 2000$ cells per donor and intraclass correlation
# $\rho = 0.02$, compute the inflation factor $\sqrt{1+(m-1)\rho}$ and what a
# true $t = 0.5$ becomes.
#
# **What you should see.** 6.40; $t$ reported as 3.2.

# %%
with exercise():
    m1, rho1 = 2000, 0.02
    infl = np.sqrt(1 + (m1 - 1) * ___)
    print(f"inflation {infl:.2f};  t = 0.5 becomes {0.5 * infl:.1f}")
## SOLUTION (uncomment to check)
# m1, rho1 = 2000, 0.02
# infl = np.sqrt(1 + (m1 - 1) * rho1)
# print(f"inflation {infl:.2f};  t = 0.5 becomes {0.5 * infl:.1f}")

# %% [markdown]
# **Explanation.** A tiny [correlation](../../../glossary.md#correlation) among thousands of cells is enough to
# turn noise into "significance".
#
# ## Problem 2: Build a pseudobulk by hand
#
# **Your task.** Five cells with counts for two genes belong to samples
# A, A, B, B, B. Sum the counts per sample (eq. (21.1)).
#
# **What you should see.** A: (3, 7); B: (6, 3).

# %%
cells_k = np.array([[1, 4], [2, 3], [0, 1], [5, 2], [1, 0]]); lab_k = np.array(["A", "A", "B", "B", "B"])
with exercise():
    for s_ in ("A", "B"):
        print(s_, cells_k[lab_k == ___].sum(axis=0))
## SOLUTION (uncomment to check)
# for s_ in ("A", "B"):
#     print(s_, cells_k[lab_k == s_].sum(axis=0))

# %% [markdown]
# **Explanation.** Each sample now has one count per gene, and the analysis
# has as many observations as samples. `np.add.at` or `pandas.groupby(...).sum()` does this for whole matrices.
#
# ## Problem 3: Proportions move even when counts do not
#
# **Your task.** A sample has 500 T cells, 200 B cells and 300 monocytes. After
# stimulation monocytes double to 600 and nothing else changes. Compute the T
# cell proportion before and after.
#
# **What you should see.** 0.500 before, 0.385 after.

# %%
with exercise():
    before = np.array([500, 200, 300]); after = np.array([500, 200, ___])
    print(f"T cell proportion: before {before[0] / before.sum():.3f}, after {after[0] / after.sum():.3f}")
## SOLUTION (uncomment to check)
# before = np.array([500, 200, 300]); after = np.array([500, 200, 600])
# print(f"T cell proportion: before {before[0] / before.sum():.3f}, after {after[0] / after.sum():.3f}")

# %% [markdown]
# **Explanation.** The T cell proportion dropped by almost a quarter although
# not a single T cell was lost: closure (eq. (2.7)).
#
# ## What to take away
#
# 1. Donors are replicates; cells are measurements.
# 2. Pseudobulk by summing counts per (sample x cell type); require a minimum
#    number of cells; analyse with bulk tools.
# 3. A mixed model is a valid, slower alternative.
# 4. Separate DS from DA, and treat abundance compositionally.
# 5. Marker-gene p-values between clusters found on the same data are not
#    evidence of anything (Module 18).
#
# **Next:** [Applied 22](22_cytometry_differential_abundance.ipynb).
