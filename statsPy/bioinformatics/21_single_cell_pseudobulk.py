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
# **Curriculum link:** Topic 21, equations (21.1)-(21.4)
# ([Topic 21](../../../docs/topics/topic-21-single-cell-rna-seq-replicated-inference.md))
# **Core modules used:** 01 (pseudoreplication), 14 ([mixed models](../../../docs/terms/mixed-model.md)), 18 (double dipping), 20 (bulk RNA-seq)
#
# **Reading order:** step 49 of 72, about 75 minutes.
# **Next:** [Applied 22 Cytometry](22_cytometry_differential_abundance.ipynb).
#

# %% [markdown]
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | Kang et al. 2018 (GSE96583): 8 lupus donors, PBMCs, with and without interferon-beta |
# | **Design** | Paired: each donor gives a control and a stimulated sample |
# | **Unit of inference** | the **[donor](../../../docs/terms/donor.md)** (8), not the cell (thousands) |
# | **Here** | Simulated with the same hierarchy: donor, sample, cell type, cell |
#
# **The biological question.** Which genes change with stimulation within
# CD14 monocytes, and does the monocyte population itself expand?
#

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [pseudoreplication](../../../docs/terms/pseudoreplication.md) among cells, eq. (1.8) | simulating nested data: donor, sample, cell |
# | [pseudobulk](../../../docs/terms/pseudobulk.md) aggregation, eq. (21.1) | summing counts by group |
# | mixed model alternative, eq. (21.2) | `statsmodels` `mixedlm` |
# | DE vs DS vs DA, eq. (21.3); [compositional](../../../docs/terms/compositional-data.md) abundance, eq. (21.4) | [Poisson](../../../docs/terms/poisson-distribution.md) [GLM](../../../docs/terms/generalised-linear-model.md) with an [offset](../../../docs/terms/offset.md) |
# | minimum cells per pseudobulk | subsampling |
#
# **Where this fits.** Single-cell data repeat the counts of Applied 20 but
# add a hierarchy: many cells within each donor. This is the pseudoreplication
# of Module 01 and the mixed models of Module 14 in their commonest modern
# form.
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
import statsmodels.api as sm
import statsmodels.formula.api as smf
import warnings
from statsmodels.tools.sm_exceptions import ModelWarning
warnings.simplefilter("ignore", ModelWarning)   # boundary fits (sample variance near 0) are expected here

OUT = setup("21_single_cell_pseudobulk")
rng = np.random.default_rng(21)

# %% [markdown]
# ## 1. Simulating donors, samples, cell types and cells
#
# Each cell's count for gene $g$ is Poisson around
# $s_k \exp(\text{baseline}_{gc} + u_{g,\text{donor}} + v_{g,\text{sample}} + \beta_{gc}\cdot\text{stim})$
# times a gamma cell-to-cell factor (which makes it [negative binomial](../../../docs/terms/negative-binomial-distribution.md)), where
# $s_k$ is the cell's [size factor](../../../docs/terms/size-factor.md), $c$ its cell type, $u$ a donor effect (SD
# 0.3), $v$ a sample effect (SD 0.2, a donor-by-condition deviation) and
# $\beta_{gc}$ the stimulation effect: a doubling for 30 genes in CD14 monocytes
# only (3 genes in every 100). Stimulation also doubles the number of monocytes.
#
# **What this cell does.** Builds 16 samples (8 donors x 2 conditions), about
# 7,000 cells and 1,000 genes. **Output:** a figure of cells per sample and type.

# %%
nd, G = 8, 1000; types = ["CD14 mono", "T cell", "B cell"]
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

# %% [markdown]
# ### Example 1: How much does pseudoreplication inflate t?
#
# **Goal.** With $m = 2000$ cells per donor and intraclass correlation
# $\rho = 0.02$, compute the inflation factor $\sqrt{1+(m-1)\rho}$ and what a
# true $t = 0.5$ becomes.

# %%
m1, rho1 = 2000, 0.02
infl = np.sqrt(1 + (m1 - 1) * rho1)
print(f"inflation {infl:.2f};  t = 0.5 becomes {0.5 * infl:.1f}")

# %% [markdown]
# **What you see.** 6.40; $t$ reported as 3.2.
#
# **Why.** A tiny [correlation](../../../docs/terms/correlation.md) among thousands of cells is enough to
# turn noise into "significance".
#

# %% [markdown]
# ## 2. The naive per-cell test
#
# Cells from the same sample share $u$ and $v$, so they are not independent.
# Treating $N$ cells as independent inflates the [test statistic](../../../docs/terms/test-statistic.md) by about
# $\sqrt{1+(m-1)\rho}$ (eq. (1.8)), where $m$ is cells per sample and $\rho$ the
# [intraclass correlation](../../../docs/terms/intraclass-correlation.md).
#
# **What this cell does.** For CD14 monocytes, log-normalises each cell
# ($\log(1 + K/s)$) and runs a Welch [t-test](../../../docs/terms/t-test.md) per gene across all cells,
# stimulated versus control, as if the cells were independent.
# **Output:** the false positive rate among the 970 unchanged genes.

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

# %% [markdown]
# ## 3. Pseudobulk: sum the counts per sample and cell type
#
# Eq. (21.1): $K^{\text{pb}}_{gci} = \sum_{k \in \text{cells}(c,i)} K_{gk}$,
# the sum over all cells $k$ of type $c$ in sample $i$. The pseudobulk matrix
# has one column per sample, and the bulk methods of Applied 20 apply with $n$ =
# number of samples.
#
# Samples have different numbers of cells, so each needs a size factor. We use
# the median-of-ratios factor of Applied 20 (Anders and Huber 2010), not the
# total count; the next part shows why. Then, for brevity, we run a paired
# t-test on the 8 within-donor log2 differences. In practice use DESeq2, edgeR
# or limma with donor in the design.
#
# **What this cell does.** Builds the monocyte pseudobulk (16 x 1,000), tests,
# and compares the [p-value](../../../docs/terms/p-value.md) [histograms](../../../docs/terms/histogram.md) of unchanged genes. **Output:** a figure.

# %%
PB = np.array([Kc[mono & (samp == i)].sum(0) for i in range(16)])        # (21.1): 16 samples x G genes
def median_of_ratios(counts):
    """Size factor per sample (row): median ratio to the gene's geometric mean."""
    logs = np.log(counts[:, (counts > 0).all(axis=0)])
    return np.exp(np.median(logs - logs.mean(axis=0), axis=1))
def total_count(counts):
    """Size factor per sample from the total count, scaled to geometric mean 1."""
    logs = np.log(counts.sum(axis=1))
    return np.exp(logs - logs.mean())
def paired_test(counts, size):
    """Paired t-test per gene on the within-donor log2 differences."""
    y = np.log2(counts / size[:, None] + 0.5)
    diff = y[samp_cond == 1] - y[samp_cond == 0]                          # one difference per donor
    return st.ttest_1samp(diff, 0, axis=0).pvalue
p_pb = paired_test(PB, median_of_ratios(PB))
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4), sharey=True)
for ax, pv, t, col in [(axs[0], p_naive, "per cell (N cells)", "red"), (axs[1], p_pb, "pseudobulk (8 donors)", "blue")]:
    ax.hist(pv[~de], bins=20, range=(0, 1), color=COLORS[col])
    ax.set_title(f"{t}: {np.mean(pv[~de] < 0.05):.0%} of null genes p < 0.05"); ax.set_xlabel("p-value (unchanged genes)")
axs[0].set_ylabel("genes")
show(fig, "naive_vs_pseudobulk")

# %% [markdown]
# **What you see.** Per-cell p-values of unchanged genes pile up near 0: about
# 3 in 10 are below 0.05. The pseudobulk p-values are roughly flat, and about
# 1 in 20 is below 0.05, as it should be. Real data behave the same way:
# methods that ignore the variation between biological replicates can report
# hundreds of changed genes when nothing changed (Squair et al. 2021). Summing
# the counts keeps them counts, so the count models of Applied 20 still apply.
#

# %% [markdown]
# ### Example 2: Build a pseudobulk by hand
#
# **Goal.** Five cells with counts for two genes belong to samples
# A, A, B, B, B. Sum the counts per sample (eq. (21.1)).

# %%
cells_k = np.array([[1, 4], [2, 3], [0, 1], [5, 2], [1, 0]]); lab_k = np.array(["A", "A", "B", "B", "B"])
for s_ in ("A", "B"):
    print(s_, cells_k[lab_k == s_].sum(axis=0))

# %% [markdown]
# **What you see.** A: (3, 7); B: (6, 3).
#
# **Why.** Each sample now has one count per gene, and the analysis
# has as many observations as samples. `np.add.at` or `pandas.groupby(...).sum()` does this for whole matrices.
#

# %% [markdown]
# ### Why not divide by the total count?
#
# Take four genes with 100 true molecules each. After treatment gene A rises
# to 500 and genes B, C, D stay at 100. Both samples are sequenced to 400
# reads. Untreated: 100 reads per gene. Treated: A gets
# $400 \times 500/800 = 250$ reads, and B, C, D get 50 each.
#
# - **Total count.** Both totals are 400, so nothing is corrected. B, C and D
#   look halved, although they did not change.
# - **Median of ratios.** The treated/untreated ratios are 2.5, 0.5, 0.5, 0.5.
#   Their median is 0.5, so the treated counts are divided by 0.5: B, C, D go
#   back to 100 and A becomes 500. All four are right.
#
# Robinson and Oshlack (2010) described this problem: genes that rise use up
# reads, and fewer are left for the others.
#
# **What this cell does.** Simulates pseudobulk counts for 8 donors and 1,000
# genes, 40 times each, when 0%, 3%, 10% or 20% of the genes double. Counts
# the unchanged genes with p < 0.05 under each size factor. **Output:** a
# figure and a table.

# %%
shares = [0, 0.03, 0.10, 0.20]
def false_positive_rates(share, repeats=40, genes=1000):
    n_changed = int(share * genes); found = []
    for _ in range(repeats):
        effect = np.zeros(genes); effect[:n_changed] = np.log(2)
        log_mu = (rng.normal(4, 1.2, genes) + rng.normal(0, 0.3, (nd, genes))[samp_donor]
                  + rng.normal(0, 0.2, (16, genes)) + np.outer(samp_cond, effect))
        counts = rng.poisson(rng.uniform(0.6, 1.5, 16)[:, None] * np.exp(log_mu))
        found.append([np.mean(paired_test(counts, size(counts))[n_changed:] < 0.05)
                      for size in (total_count, median_of_ratios)])
    return np.mean(found, axis=0)
by_share = pd.DataFrame([false_positive_rates(s) for s in shares], columns=["total count", "median of ratios"],
                        index=[f"{s:.0%} of genes change" for s in shares])
fig, ax = plt.subplots(figsize=(6.5, 3.6))
for name, col in [("total count", "red"), ("median of ratios", "blue")]:
    ax.plot(shares, by_share[name], "o-", color=COLORS[col], label=name)
ax.axhline(0.05, ls="--", color="black", label="promised 5%"); ax.set_xticks(shares, [f"{s:.0%}" for s in shares])
ax.set_xlabel("share of genes that double"); ax.set_ylabel("false positive rate"); ax.legend(fontsize=8)
ax.set_title("The more genes rise, the more the total count misleads")
show(fig, "composition_bias")
show_table(by_share)

# %% [markdown]
# **What you see.** With few changed genes both size factors give about 5%.
# When 1 gene in 10 doubles, the total count gives about 10% false positives
# and the median of ratios about 7%. When 1 gene in 5 doubles, the rates are
# about 24% and 15%. The median of ratios is better, not perfect: it assumes
# that most genes do not change, and errors in [normalisation](../../../docs/terms/normalisation.md) turn into false
# positives when that fails (Evans et al. 2018).
#

# %% [markdown]
# ## 4. Three analyses, side by side
#
# The mixed-model alternative (eq. (21.2)) keeps the cells and models the
# hierarchy: $\log\mathbb E[K_{gk}] = \log s_k + \mathbf x_{i(k)}^\top\boldsymbol\beta_g + u_{i(k)}$
# with a [random intercept](../../../docs/terms/fixed-and-random-effects.md) $u_i \sim \mathcal N(0, \sigma_u^2)$ per sample $i(k)$
# (the sample cell $k$ came from). For speed we fit its [Gaussian](../../../docs/terms/normal-distribution.md) version on the
# log-normalised values: fixed effects for stimulation and donor, random
# intercept for sample.
#
# The model gives an estimate and its SE. Their ratio $t$ needs a reference
# distribution. `lme4` leaves the choice to you and `statsmodels` uses the
# normal, but the SE rests on only 8 donors. The paired comparison has
# $8 - 1 = 7$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md), so we compute the p-value both ways: from the
# normal and from a $t$ distribution with 7 degrees of freedom.
#
# **What this cell does.** Fits the mixed model for the 30 changed genes and
# 200 unchanged genes, and compares the false positive rate and [power](../../../docs/terms/power.md) of the
# approaches on those genes. **Output:** a figure and a table.

# %%
genes_sub = np.r_[0:30, 100:300]                                         # 30 changed, 200 unchanged
cd = pd.DataFrame({"cond": cond_cell, "donor": samp_donor[samp[mono]], "sample": samp[mono]})
t_mm = []
for g in genes_sub:
    cd["y"] = Y[:, g]
    fit = smf.mixedlm("y ~ cond + C(donor)", cd, groups=cd["sample"]).fit(reml=True)
    t_mm.append(abs(fit.tvalues["cond"]))
pvals = {"per cell": p_naive[genes_sub],
         "mixed model, normal": 2 * st.norm.sf(t_mm),
         "mixed model, t with 7 df": 2 * st.t.sf(t_mm, nd - 1),
         "pseudobulk (21.1)": p_pb[genes_sub]}
de_sub = de[genes_sub]
rates = pd.DataFrame({"false positive rate": [np.mean(p[~de_sub] < 0.05) for p in pvals.values()],
                      "power": [np.mean(p[de_sub] < 0.05) for p in pvals.values()]}, index=list(pvals))
fig, ax = plt.subplots(figsize=(8, 3.8))
xp = np.arange(len(rates))
ax.bar(xp - 0.2, rates["false positive rate"], 0.4, color=COLORS["red"], label="false positive rate (200 unchanged genes)")
ax.bar(xp + 0.2, rates["power"], 0.4, color=COLORS["green"], label="power (30 changed genes)")
ax.axhline(0.05, ls="--", color="black"); ax.set_xticks(xp, rates.index, fontsize=8); ax.set_ylim(0, 1.2); ax.legend(fontsize=8, loc="upper right", ncol=2)
ax.set_title("Treat the sample as the unit, and the false positives drop")
show(fig, "three_methods")
show_table(rates)

# %% [markdown]
# **What you see.** The per-cell test finds almost every changed gene, but it
# also calls about 3 in 10 unchanged genes. The other methods find most of the
# changed genes with far fewer false calls. (With 200 unchanged genes, each
# false positive rate is itself uncertain by about 1.5 percentage points.)
#
# The mixed model with normal p-values gives more false positives than the
# same model with $t$ p-values. This is a known problem of small samples:
# Luke (2017) found that normal p-values reject too often and that the
# Kenward-Roger (Kenward and Roger 1997) or Satterthwaite degrees of freedom
# bring the rate close to 5%. In R the `lmerTest` package computes them.
#
# Which method is best is still argued. Zimmerman et al. (2021) found
# pseudobulk too cautious next to mixed models. Murphy and Skene (2022) reran
# that comparison, counting missed genes as well as false ones, and found
# pseudobulk best. Both agree that treating cells as replicates is wrong.
#

# %% [markdown]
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
# $\boldsymbol\beta_c$ the [log fold changes](../../../docs/terms/fold-change-and-log-fold-change.md) in **proportion**. We fit a
# quasi-Poisson GLM ([variance](../../../docs/terms/variance.md) proportional to the mean) with donor in the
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

# %% [markdown]
# ### Example 3: Proportions move even when counts do not
#
# **Goal.** A sample has 500 T cells, 200 B cells and 300 monocytes. After
# stimulation monocytes double to 600 and nothing else changes. Compute the T
# cell proportion before and after.

# %%
before = np.array([500, 200, 300]); after = np.array([500, 200, 600])
print(f"T cell proportion: before {before[0] / before.sum():.3f}, after {after[0] / after.sum():.3f}")

# %% [markdown]
# **What you see.** 0.500 before, 0.385 after.
#
# **Why.** The T cell proportion dropped by almost a quarter although
# not a single T cell was lost: closure (eq. (2.7)).
#

# %% [markdown]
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

# %% [markdown]
# ## What to take away
#
# 1. Donors are replicates; cells are measurements.
# 2. Pseudobulk by summing counts per (sample x cell type); require a minimum
#    number of cells; analyse with bulk tools.
# 3. Use the median of ratios, not the total count, when many genes change.
# 4. A mixed model is a slower alternative. With few donors take its p-values
#    from a $t$ distribution, not the normal.
# 5. Separate DS from DA, and treat abundance compositionally.
# 6. Marker-gene p-values between clusters found on the same data are not
#    evidence of anything (Module 18).
#
# ## Sources
#
# - Anders S, Huber W (2010). Differential expression analysis for sequence count data. *Genome Biology* 11:R106. [doi](https://doi.org/10.1186/gb-2010-11-10-r106)
# - Evans C, Hardin J, Stoebel DM (2018). Selecting between-sample RNA-Seq normalization methods from the perspective of their assumptions. *Briefings in Bioinformatics* 19(5):776-792. [doi](https://doi.org/10.1093/bib/bbx008)
# - Kenward MG, Roger JH (1997). Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics* 53(3):983-997. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9333350/)
# - Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
# - Murphy AE, Skene NG (2022). A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. *Nature Communications* 13:7851. [doi](https://doi.org/10.1038/s41467-022-35519-4)
# - Robinson MD, Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11:R25. [doi](https://doi.org/10.1186/gb-2010-11-3-r25)
# - Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
# - Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications* 12:738. [doi](https://doi.org/10.1038/s41467-021-21038-1)
#
# **Next:** [Applied 22](22_cytometry_differential_abundance.ipynb).
