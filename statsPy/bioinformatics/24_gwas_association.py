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
# # Applied 24: Genotypes, GWAS, and statistical genetics
#
# **Curriculum link:** `stats.md` -> Topic 24, equations (24.1)-(24.9)
# ([Topic 24](../../../stats.md#topic-24-genotypes-gwas-and-statistical-genetics))
# **Core modules used:** 08 (multiplicity), 11 (regression), 17 ([PCA](../../../glossary.md#principal-component-analysis)), 31 ([leakage](../../../glossary.md#data-leakage)), 32 (instruments)
#
# **Next:** [Applied 25 Proteomics](25_proteomics_missing_values.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | a two-ancestry [GWAS](../../../glossary.md#gwas) of a quantitative trait (1000 Genomes-like LD) |
# | **Assay** | [SNP](../../../glossary.md#snp) dosages $g \in \{0, 1, 2\}$ |
# | **Key threats** | [population structure](../../../glossary.md#population-structure), [linkage disequilibrium](../../../glossary.md#linkage-disequilibrium), extreme multiplicity |
# | **Here** | 2,000 people from 2 populations, 3,000 SNPs in LD blocks, known causal variants |
#
# **The central problem.** [Allele](../../../glossary.md#allele) frequencies differ between ancestries, and
# so, for non-genetic reasons, can the trait. Every SNP whose frequency differs
# between populations then "associates" with the trait.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the additive model, eq. (24.1) | scanning thousands of SNPs with matrix algebra |
# | Hardy-Weinberg QC, eq. (24.2) | [chi-square](../../../glossary.md#chi-square-distribution) from [genotype](../../../glossary.md#genotype) counts |
# | genomic inflation $\lambda_{GC}$, eq. (24.4); the $5\times10^{-8}$ threshold, eq. (24.5) | Manhattan and Q-Q plots |
# | ancestry PCs as [covariates](../../../glossary.md#covariate) (and the LMM, eq. (24.3)) | [SVD](../../../glossary.md#eigenvalue-and-singular-value) of the genotype matrix; residualising |
# | LD and clumping, eq. (24.6) | [correlation](../../../glossary.md#correlation) between SNPs |
# | [polygenic scores](../../../glossary.md#polygenic-score) and leakage, eq. (24.8); Mendelian [randomisation](../../../glossary.md#randomisation), eq. (24.9) | train/test splits |
#
# **Where this fits.** Genetics tests hundreds of thousands of variants (the
# multiplicity of Module 08 at its extreme), and population structure
# confounds everything unless PCA (Module 17) is used to adjust. Applied 43
# continues with [fine-mapping](../../../glossary.md#fine-mapping-and-credible-set) and [heritability](../../../glossary.md#heritability).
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

OUT = setup("24_gwas_association")
rng = np.random.default_rng(24)

# %% [markdown]
# ## 1. Genotypes with ancestry structure and LD
#
# **What this cell does.** Two populations of 1,000 people. Each SNP has an
# ancestral allele frequency, shifted a little in each population. SNPs come in
# 300 blocks of 10; within a block, neighbouring alleles are correlated (LD),
# made by thresholding a correlated [Gaussian](../../../glossary.md#normal-distribution). Each person gets two haplotypes;
# the genotype is the allele count. Then plots the LD ($r^2$) among the first
# 30 SNPs. **Output:** a heatmap.

# %%
n_pop, m, blk = 1000, 3000, 10
pop = np.repeat([0, 1], n_pop); n = 2 * n_pop
p_anc = rng.uniform(0.1, 0.9, m)
p_pop = np.clip(p_anc + rng.normal(0, 0.08, (2, m)), 0.02, 0.98)
def haplotypes():
    z = rng.normal(size=(n, m // blk, blk))
    for k in range(1, blk):
        z[:, :, k] = 0.9 * z[:, :, k - 1] + np.sqrt(1 - 0.81) * z[:, :, k]   # AR(1) within block
    return (st.norm.cdf(z.reshape(n, m)) < p_pop[pop]).astype(int)
Gt = haplotypes() + haplotypes()                                     # n x m allele counts
r2 = np.corrcoef(Gt[:, :30].T) ** 2
fig, ax = plt.subplots(figsize=(5, 4.2))
im = ax.imshow(r2, cmap="Reds", vmin=0, vmax=1); fig.colorbar(im, ax=ax, label="r^2")
ax.set_xlabel("SNP"); ax.set_ylabel("SNP"); ax.set_title("LD comes in blocks (first 30 SNPs)")
show(fig, "ld_blocks")

# %% [markdown]
# **What you see.** Red squares along the diagonal: SNPs in the same block are
# correlated, SNPs in different blocks are not. This is why GWAS hits come in
# groups.
#
# **What this cell does.** Builds a quantitative trait: 3 causal SNPs with
# per-allele effect 0.25 SD, 60 more with small effects, **and** a
# non-genetic difference of 0.5 SD between the populations (diet, environment,
# recruitment). **Output:** none.

# %%
causal_big = np.array([505, 1505, 2505]); causal_small = rng.choice(np.setdiff1d(np.arange(m), causal_big), 60, replace=False)
beta_true = np.zeros(m); beta_true[causal_big] = 0.25; beta_true[causal_small] = rng.normal(0, 0.08, 60)
Gc = Gt - Gt.mean(0)
y = Gc @ beta_true + 0.5 * pop + rng.normal(0, 1, n)

# %% [markdown]
# ## 2. Quality control: Hardy-Weinberg equilibrium
#
# With allele frequency $p$, a randomly mating population has genotype
# proportions $p^2, 2p(1-p), (1-p)^2$. Eq. (24.2):
#
# $$X^2_{\mathrm{HWE}} = \sum_k\frac{(O_k-E_k)^2}{E_k}\sim\chi^2_1$$
#
# where $k$ runs over the three genotypes and $O_k, E_k$ are observed and
# expected counts. Genotyping errors (for example heterozygotes called as
# homozygotes) cause strong deviations.
#
# **What this cell does.** Adds a calling error to 15 SNPs (30% of
# heterozygotes miscalled), then computes the HWE [p-value](../../../glossary.md#p-value) per SNP within
# population 0 and in the pooled sample, and draws Q-Q plots. **Output:** a
# two-panel figure.

# %%
bad = rng.choice(m, 15, replace=False)
for j in bad:
    het = np.flatnonzero(Gt[:, j] == 1); flip = rng.choice(het, int(0.3 * len(het)), replace=False); Gt[flip, j] = 0
def hwe_p(Gm):
    O = np.stack([(Gm == k).sum(0) for k in (0, 1, 2)]).astype(float); nn = O.sum(0)
    p_ = (O[1] + 2 * O[2]) / (2 * nn); E = np.stack([(1 - p_) ** 2, 2 * p_ * (1 - p_), p_ ** 2]) * nn
    return st.chi2.sf(np.nansum((O - E) ** 2 / E, axis=0), 1)
p_hwe0, p_hwe_all = hwe_p(Gt[pop == 0]), hwe_p(Gt)
def qq(ax, p, title, highlight=None):
    o = np.argsort(p); exp_ = -np.log10((np.arange(1, len(p) + 1) - 0.5) / len(p)); obs = -np.log10(p[o])
    col = np.where(np.isin(o, highlight), COLORS["red"], COLORS["grey"]) if highlight is not None else COLORS["blue"]
    ax.scatter(exp_, obs, s=5, c=col); mx = exp_.max(); ax.plot([0, mx], [0, mx], "k--", lw=0.8)
    ax.set_xlabel("expected -log10 p"); ax.set_ylabel("observed -log10 p"); ax.set_title(title)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8))
qq(ax1, p_hwe0, "HWE within population 0 (red = bad calls)", bad)
qq(ax2, p_hwe_all, "HWE in the pooled sample (red = bad calls)", bad)
show(fig, "hwe")
keep = (p_hwe0 > 1e-6) & (np.minimum(Gt.mean(0) / 2, 1 - Gt.mean(0) / 2) > 0.01)
print(f"SNPs removed by QC: {(~keep).sum()} (of which bad calls: {np.isin(np.flatnonzero(~keep), bad).sum()} of 15)")

# %% [markdown]
# **What you see.** Within one population the bad calls stand far above the
# diagonal while everything else follows it: HWE flags genotyping errors. In
# the pooled sample many good SNPs also deviate, because mixing two populations
# with different frequencies creates a deficit of heterozygotes (the Wahlund
# effect). Test HWE within ancestry groups (and in controls only for case/control
# studies).
#
# ## 3. The naive scan and genomic inflation
#
# For each SNP fit the additive model (eq. (24.1)),
# $\mathbb E[y_i\mid g_i] = \beta_0 + \beta_g g_i + \mathbf z_i^\top\boldsymbol\gamma$,
# where $g_i$ is person $i$'s allele count, $\beta_g$ the per-allele effect and
# $\mathbf z_i$ covariates (none yet). The genomic inflation factor (eq. (24.4))
# compares the median [test statistic](../../../glossary.md#test-statistic) with its null value:
# $\lambda_{GC} = \operatorname{median}(\chi^2_{\text{obs}})/0.4549$, where
# 0.4549 is the median of $\chi^2_1$. The genome-wide threshold (eq. (24.5)) is
# $5\times10^{-8} \approx 0.05/10^6$.
#
# **What this cell does.** Scans all QC-passing SNPs at once (correlation form
# of simple regression), then draws a Manhattan plot and a Q-Q plot.
# **Output:** a two-panel figure.

# %%
Gq = Gt[:, keep]; idx = np.flatnonzero(keep)
def scan(Gm, yv, n_cov=0):
    Gc_ = Gm - Gm.mean(0); yc = yv - yv.mean()
    r = (Gc_.T @ yc) / np.sqrt((Gc_ ** 2).sum(0) * (yc ** 2).sum())
    df = len(yv) - 2 - n_cov; t_ = r * np.sqrt(df / (1 - r ** 2))
    return 2 * st.t.sf(np.abs(t_), df), t_ ** 2, (Gc_.T @ yc) / (Gc_ ** 2).sum(0)
p_naive, chi_naive, _ = scan(Gq, y)
lam = lambda chi: np.median(chi) / 0.4549
def manhattan(ax, p, title):
    blockcol = np.where((idx // 500) % 2 == 0, COLORS["blue"], COLORS["grey"])
    ax.scatter(idx, -np.log10(p), s=4, c=blockcol); ax.axhline(-np.log10(5e-8), ls="--", color=COLORS["red"])
    ax.scatter(causal_big, np.full(3, 0.3), marker="^", color=COLORS["orange"], s=40, label="big causal SNPs")
    ax.set_xlabel("SNP position"); ax.set_ylabel("-log10 p"); ax.set_title(title); ax.legend(fontsize=7, loc="upper right")
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw={"width_ratios": [2, 1]})
manhattan(ax1, p_naive, f"No ancestry adjustment: {np.sum(p_naive < 5e-8)} SNPs pass 5e-8")
qq(ax2, p_naive, f"Q-Q plot, lambda_GC = {lam(chi_naive):.2f}")
show(fig, "naive_scan")

# %% [markdown]
# **What you see.** Hits everywhere, and the Q-Q plot lifts off the diagonal
# from the start ($\lambda_{GC}$ far above 1): the signature of [confounding](../../../glossary.md#confounder) by
# ancestry, not of biology.
#
# ## 4. Adjusting for ancestry with principal components
#
# The top principal components of the standardised genotype matrix (Module 17)
# capture ancestry. Adding them as covariates in (24.1) removes the
# confounding. (A linear [mixed model](../../../glossary.md#mixed-model) with a genetic relationship matrix,
# eq. (24.3), handles structure and relatedness together; with many PCs the two
# agree.) By the Frisch-Waugh theorem, adjusting for covariates equals
# regressing both $y$ and each SNP on the covariates and scanning the
# [residuals](../../../glossary.md#residual).
#
# **What this cell does.** Computes the top 10 PCs, plots PC1 against PC2,
# rescans with the PCs as covariates. **Output:** a three-panel figure.

# %%
Gs = (Gq - Gq.mean(0)) / Gq.std(0)
U, dsv, _ = np.linalg.svd(Gs, full_matrices=False); PCs = U[:, :10] * dsv[:10]
Z = np.column_stack([np.ones(n), PCs])
resid = lambda A: A - Z @ np.linalg.lstsq(Z, A, rcond=None)[0]
p_adj, chi_adj, beta_adj = scan(resid(Gq.astype(float)), resid(y), n_cov=10)
fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw={"width_ratios": [1, 2, 1]})
axs[0].scatter(PCs[:, 0], PCs[:, 1], s=4, c=np.where(pop == 1, COLORS["red"], COLORS["blue"]))
axs[0].set_xlabel("PC1"); axs[0].set_ylabel("PC2"); axs[0].set_title("PC1 separates the populations")
manhattan(axs[1], p_adj, f"With 10 PCs: {np.sum(p_adj < 5e-8)} SNPs pass 5e-8")
qq(axs[2], p_adj, f"lambda_GC = {lam(chi_adj):.2f}")
show(fig, "pc_adjusted_scan")

# %% [markdown]
# **What you see.** PC1 separates the two populations perfectly. After
# adjustment the Manhattan plot is quiet except at the causal loci (orange
# triangles), and $\lambda_{GC}$ is close to 1. The remaining hits come in
# towers because of LD.
#
# ## 5. LD: hits come in blocks
#
# For alleles $A$ and $B$ at two SNPs (eq. (24.6)):
#
# $$D = p_{AB} - p_Ap_B,\qquad r^2 = \frac{D^2}{p_A(1-p_A)p_B(1-p_B)}$$
#
# where $p_A, p_B$ are allele frequencies and $p_{AB}$ the frequency of
# chromosomes carrying both; $r^2$ is the squared correlation of the allele
# indicators (approximated here by the correlation of genotype dosages).
# **Clumping** keeps the most significant SNP and drops SNPs in LD with it
# ($r^2 > 0.1$), repeatedly, to count roughly independent signals.
#
# **What this cell does.** Zooms on the middle causal locus, colours SNPs by
# $r^2$ with the lead SNP, and clumps all genome-wide hits. **Output:** a
# figure and a count.

# %%
lead_pos = idx[np.argmin(np.where((idx > 1450) & (idx < 1560), p_adj, 1))]
win = np.flatnonzero((idx >= lead_pos - 40) & (idx <= lead_pos + 40))
lead_col = np.flatnonzero(idx == lead_pos)[0]
r2_lead = np.array([np.corrcoef(Gq[:, lead_col], Gq[:, j])[0, 1] ** 2 for j in win])
fig, ax = plt.subplots(figsize=(7, 3.8))
sc_ = ax.scatter(idx[win], -np.log10(p_adj[win]), c=r2_lead, cmap="plasma", vmin=0, vmax=1, s=30)
fig.colorbar(sc_, ax=ax, label="r^2 with lead SNP"); ax.axvline(1505, ls=":", color="black", label="causal SNP")
ax.axhline(-np.log10(5e-8), ls="--", color=COLORS["red"]); ax.set_xlabel("SNP position"); ax.set_ylabel("-log10 p"); ax.legend(fontsize=8)
ax.set_title("One causal variant, a tower of correlated hits")
show(fig, "ld_locus")
def clump(p, thr=5e-8, r2max=0.1):
    cand = list(np.argsort(p)[: np.sum(p < thr)]); leads = []
    while cand:
        j = cand.pop(0); leads.append(j)
        cand = [k for k in cand if np.corrcoef(Gq[:, j], Gq[:, k])[0, 1] ** 2 <= r2max]
    return leads
leads = clump(p_adj)
print(f"{np.sum(p_adj < 5e-8)} genome-wide significant SNPs clump into {len(leads)} loci at positions {sorted(idx[leads].tolist())}")

# %% [markdown]
# **What you see.** The SNPs around the causal one are significant in
# proportion to their LD with it; the lead SNP need not be the causal one.
# Clumping reduces the tower to a single locus. Fine-mapping (Applied 43) then
# asks which SNP in the block is causal.
#
# ## 6. Polygenic scores and the leakage trap
#
# A polygenic score (eq. (24.8)) is $\mathrm{PGS}_i = \sum_j \hat\beta_j g_{ij}$,
# where $\hat\beta_j$ are GWAS effect estimates and $g_{ij}$ person $i$'s
# dosages. Its predictive $R^2$ must be measured in people who were **not** in
# the GWAS (Module 31).
#
# **What this cell does.** Splits the people in half; runs the PC-adjusted
# GWAS in the discovery half; builds a score from SNPs with $p < 10^{-4}$;
# measures $R^2$ in the discovery half itself, in the target half, and (a
# common leak) in the target half when the GWAS used everyone. **Output:** a
# figure.

# %%
half = rng.permutation(n) < n // 2
Gr, yr = resid(Gq.astype(float)), resid(y)
def pgs_r2(train, test):
    p_, _, b_ = scan(Gr[train], yr[train], n_cov=10); sel = p_ < 1e-4
    score = Gr[test][:, sel] @ b_[sel]
    return np.corrcoef(score, yr[test])[0, 1] ** 2
r2s = {"discovery half\n(same people)": pgs_r2(half, half), "target half,\nGWAS on everyone": pgs_r2(np.ones(n, bool), ~half),
       "target half\n(independent)": pgs_r2(half, ~half)}
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.bar(list(r2s), list(r2s.values()), color=[COLORS["red"], COLORS["orange"], COLORS["blue"]])
ax.set_ylabel("R^2 of the polygenic score"); ax.set_title("Only the independent evaluation is honest")
show(fig, "pgs_leakage")

# %% [markdown]
# **What you see.** Evaluated on the people used to pick SNPs and estimate
# weights, the score looks far better than it is; letting the target people
# into the GWAS inflates it too. Only the independent half gives the honest
# $R^2$. Scores trained in one ancestry also lose much of their $R^2$ in
# another (portability).
#
# # Problems
#
# ## Problem 1: Genomic inflation
#
# **Your task.** A GWAS reports a median $\chi^2$ of 0.52. Compute
# $\lambda_{GC}$ (eq. (24.4)).
#
# **What you should see.** 1.143: clear inflation (structure, or strong
# polygenicity; LD score regression tells them apart).

# %%
with exercise():
    median_chi2 = 0.52
    print(f"lambda_GC = {median_chi2 / ___:.3f}")
## SOLUTION (uncomment to check)
# median_chi2 = 0.52
# print(f"lambda_GC = {median_chi2 / 0.4549:.3f}")

# %% [markdown]
# **Explanation.** 0.4549 is the median of $\chi^2_1$ (check:
# `st.chi2.ppf(0.5, 1)`).
#
# ## Problem 2: LD from haplotype frequencies
#
# **Your task.** $p_A = 0.6$, $p_B = 0.3$, and 25% of chromosomes carry both.
# Compute $D$ and $r^2$ (eq. (24.6)).
#
# **What you should see.** $D = 0.07$, $r^2 = 0.097$.

# %%
with exercise():
    pA, pB, pAB = 0.6, 0.3, 0.25
    D = pAB - pA * ___
    print(f"D = {D:.3f};  r^2 = {D ** 2 / (pA * (1 - pA) * pB * (1 - pB)):.3f}")
## SOLUTION (uncomment to check)
# pA, pB, pAB = 0.6, 0.3, 0.25
# D = pAB - pA * pB
# print(f"D = {D:.3f};  r^2 = {D ** 2 / (pA * (1 - pA) * pB * (1 - pB)):.3f}")

# %% [markdown]
# **Explanation.** The pair co-occurs more than chance ($D > 0$) but $r^2$ is
# small: one SNP is a poor proxy for the other.
#
# ## Problem 3: A Mendelian randomisation estimate
#
# **Your task.** Three independent SNPs have effects on the exposure
# $\hat\beta_X = (0.10, 0.20, 0.15)$ and on the outcome
# $\hat\beta_Y = (0.05, 0.09, 0.08)$, all with $\sigma_Y = 0.02$. Compute the
# IVW estimate (eq. (24.9)).
#
# **What you should see.** 0.483.

# %%
with exercise():
    bX = np.array([0.10, 0.20, 0.15]); bY = np.array([0.05, 0.09, 0.08]); sY = np.full(3, 0.02)
    ivw = np.sum(bX * bY / sY ** 2) / np.sum(___ ** 2 / sY ** 2)
    print(f"IVW estimate = {ivw:.3f}")
## SOLUTION (uncomment to check)
# bX = np.array([0.10, 0.20, 0.15]); bY = np.array([0.05, 0.09, 0.08]); sY = np.full(3, 0.02)
# ivw = np.sum(bX * bY / sY ** 2) / np.sum(bX ** 2 / sY ** 2)
# print(f"IVW estimate = {ivw:.3f}")

# %% [markdown]
# **Explanation.** IVW is a weighted regression of $\hat\beta_Y$ on
# $\hat\beta_X$ through the origin. It is valid only if the SNPs affect the
# outcome solely through the exposure (exclusion restriction), which cannot be
# tested; MR-Egger and weighted-median estimates are sensitivity analyses.
#
# ## What to take away
#
# 1. QC first: [MAF](../../../glossary.md#minor-allele-frequency), call rate, HWE within ancestry groups.
# 2. Ancestry confounds GWAS; adjust with PCs or an LMM and check
#    $\lambda_{GC}$ and the Q-Q plot.
# 3. Use $5\times10^{-8}$; hits come in LD blocks: clump, then fine-map.
# 4. Evaluate polygenic scores only in independent people, and report ancestry.
# 5. [Mendelian randomisation](../../../glossary.md#instrumental-variable-and-mendelian-randomisation) rests on an untestable exclusion restriction.
#
# **Next:** [Applied 25](25_proteomics_missing_values.ipynb).
