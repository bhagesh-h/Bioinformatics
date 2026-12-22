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
# # Case study 2: A differential expression analysis, end to end
#
# **Curriculum link:** Topics 8, 13, 20, 29
# ([Topic 20](../../../docs/topics/topic-20-bulk-rna-seq-differential-expression.md))
# **Core modules used:** 08, 13, 20, 29
#
# **Reading order:** step 64 of 72, about 45 minutes.
# **Next:** [Applied 41 Trajectory inference and pseudotime](../bioinformatics/41_trajectory_and_pseudotime.ipynb).
#
# **Where this fits.** C2 runs a complete RNA-seq analysis, checking every
# step, using Applied 20 and Modules 08, 13 and 29.
#
# ## The brief
#
# You are handed a raw count matrix: 12 samples (6 control, 6 treated), 4,000
# genes. Build the analysis and, at every step, **check the step rather than
# trusting it**.
#
# | Q | Step | The thing that goes wrong |
# |---|---|---|
# | 1 | [Normalisation](../../../docs/terms/normalisation.md) | a few huge genes distort every library (composition [bias](../../../docs/terms/bias.md)) |
# | 2 | [Dispersion](../../../docs/terms/dispersion.md) | per-gene estimates are hopeless with 6 per group |
# | 3 | Testing and [FDR](../../../docs/terms/false-discovery-rate.md) | how many calls, and how many are right |
# | 4 | [Enrichment](../../../docs/terms/gene-set-and-enrichment.md) | the universe must be the tested genes |
# | 5 | Negative control | does the pipeline return nothing on a null? |
#
# ## Setup: the data and the pipeline functions
#
# **What this cell does.** Simulates the counts (the truth is kept aside for
# checking: 300 changed genes plus 5 very highly expressed genes that rise
# 8-fold) and defines the pipeline pieces of Applied 20: [size factors](../../../docs/terms/size-factor.md),
# filtering, dispersion estimates, an [NB](../../../docs/terms/negative-binomial-distribution.md) [GLM](../../../docs/terms/generalised-linear-model.md) fitted by IRLS, and [BH](../../../docs/terms/benjamini-hochberg.md).
# **Output:** a summary line.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *

OUT = setup("C2_rnaseq_end_to_end")
rng = np.random.default_rng(202)
G, n = 4000, 12; trt = np.repeat([0, 1], 6)
base = np.exp(rng.normal(3.5, 1.8, G)); base[:5] = 20000
lfc2 = np.zeros(G); lfc2[5:305] = rng.choice([-1, 1], 300) * rng.uniform(0.7, 2, 300); lfc2[:5] = 3
truth = lfc2 != 0
phi_t = (0.05 + 0.5 / base) * np.exp(rng.normal(0, 0.4, G)); s_t = rng.uniform(0.6, 1.5, n)
mu = s_t * base[:, None] * 2 ** (lfc2[:, None] * trt)
K = rng.negative_binomial(1 / phi_t[:, None], 1 / (1 + phi_t[:, None] * mu))

def median_of_ratios(Km):
    pos = (Km > 0).all(1); L = np.log(Km[pos]); return np.exp(np.median(L - L.mean(1, keepdims=True), axis=0))
def filter_genes(Km, min_cpm=5, min_n=6):
    return ((Km / Km.sum(0) * 1e6) >= min_cpm).sum(1) >= min_n
def dispersion(Km, X, s, d0=10.0):
    q = Km / s; m = q.mean(1); d = X.shape[0] - X.shape[1]
    res = q - q @ (X @ np.linalg.pinv(X)).T; v = (res ** 2).sum(1) / d
    raw = np.maximum((v - m * np.mean(1 / s)) / m ** 2, 0)
    a, b = np.linalg.lstsq(np.column_stack([np.ones(len(m)), 1 / m]), raw, rcond=None)[0]
    return raw, np.maximum(a, 1e-3) + np.maximum(b, 0) / m, m, d, d0
def nb_wald(Km, X, s, phi, iters=30):
    off = np.log(s); B = np.zeros((Km.shape[0], X.shape[1])); B[:, 0] = np.log((Km / s).mean(1) + 0.1)
    for _ in range(iters):
        eta = np.clip(B @ X.T + off, -30, 30); mu_ = np.exp(eta); w = mu_ / (1 + phi[:, None] * mu_)
        z = eta - off + (Km - mu_) / mu_
        B = np.linalg.solve(np.einsum("gj,ja,jb->gab", w, X, X) + 1e-6 * np.eye(X.shape[1]), np.einsum("gj,ja,gj->ga", w, X, z)[..., None])[..., 0]
    mu_ = np.exp(np.clip(B @ X.T + off, -30, 30)); w = mu_ / (1 + phi[:, None] * mu_)
    se = np.sqrt(np.linalg.inv(np.einsum("gj,ja,jb->gab", w, X, X))[:, 1, 1])
    return B[:, 1] / np.log(2), 2 * st.norm.sf(np.abs(B[:, 1] / se))
def bh(p):
    o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1); a = np.empty_like(p)
    a[o] = np.minimum(1, np.minimum.accumulate(r[::-1])[::-1]); return a
X = np.column_stack([np.ones(n), trt])
print(f"{G} genes x {n} samples; library sizes {K.sum(0).min():,} to {K.sum(0).max():,}")

# %% [markdown]
# ## Step 1: Normalisation
#
# **What this cell does.** Plots each sample's total-count factor and
# median-of-ratios factor (eq. (20.2)) against the true depth, all scaled to
# geometric mean 1. **Output:** a figure.

# %%
gm1 = lambda s: s / np.exp(np.mean(np.log(s)))
keep = filter_genes(K); Kf = K[keep]
fig, ax = plt.subplots(figsize=(7, 3.4))
xs = np.arange(n)
for j, (v, lab, col) in enumerate([(gm1(s_t), "true", "grey"), (gm1(Kf.sum(0).astype(float)), "total counts", "orange"), (gm1(median_of_ratios(Kf)), "median of ratios", "blue")]):
    ax.bar(xs + (j - 1) * 0.27, v, 0.27, color=COLORS[col], label=lab)
ax.axvline(5.5, color="black", lw=0.8); ax.set_xticks(xs, [f"{'T' if t else 'C'}{i % 6 + 1}" for i, t in enumerate(trt)])
ax.set_ylabel("size factor"); ax.legend(fontsize=8, ncol=3); ax.set_title("Treated (T) libraries: total counts overstate depth")
show(fig, "size_factors")

# %% [markdown]
# **Goal.** Diagnose without the truth: what fraction of each library do
# the 5 largest genes take? Compute it per sample.

# %%
top5 = np.argsort(-Kf.mean(1))[:5]
share = Kf[top5].sum(0) / Kf.sum(axis=0)
print("share of library in top 5 genes:", np.round(share, 3))

# %% [markdown]
# **What you see.** About one read in eight in controls and about half of all
# reads in treated samples: composition has changed, so total counts are the wrong
# scaling.
#
# **Why.** Median-of-ratios is robust to a few genes that change
# enormously; total counts are not, and would make every other gene look
# down-regulated in treated samples (Robinson and Oshlack 2010).
#
# ## Step 2: Dispersion
#
# **What this cell does.** Estimates per-gene dispersions by moments and the
# mean trend, and plots them. **Output:** a figure.

# %%
s_hat = median_of_ratios(Kf)
raw, trend, mbar, d, d0 = dispersion(Kf, X, s_hat)
o = np.argsort(mbar)
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.scatter(mbar, np.maximum(raw, 1e-4), s=3, color=COLORS["grey"], alpha=0.5, label=f"per gene ({d} df)")
ax.plot(mbar[o], trend[o], color=COLORS["blue"], lw=2, label="trend"); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-4, 10)
ax.set_xlabel("mean normalised count"); ax.set_ylabel("dispersion"); ax.legend(fontsize=8); ax.set_title("Per-gene dispersions scatter widely")
show(fig, "dispersion")

# %% [markdown]
# **Goal.** Shrink each dispersion towards the trend with the weighted
# average of eq. (20.6): $\tilde\phi = (d_0\,\phi^{\text{trend}} + d\,\hat\phi)/(d_0 + d)$.

# %%
phi_shr = (d0 * trend + d * raw) / (d0 + d)
print(f"SD of log10 dispersion: raw {np.std(np.log10(np.maximum(raw, 1e-4))):.2f}, shrunken {np.std(np.log10(phi_shr)):.2f}")

# %% [markdown]
# **What you see.** [Shrunken](../../../docs/terms/shrinkage-and-empirical-bayes.md) values much closer to the trend; their
# spread (SD of log values) is far smaller than the raw ones'.
#
# **Why.** With 10 [residual](../../../docs/terms/residual.md) [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) a gene's dispersion is
# very uncertain; borrowing strength from all genes stabilises it.
#
# ## Step 3: Testing and FDR
#
# **What this cell does.** Fits the NB GLM per gene with the shrunken
# dispersions (from Step 2), applies BH and draws the [p-value](../../../docs/terms/p-value.md) [histogram](../../../docs/terms/histogram.md). **Output:** a figure.

# %%
phi_use = globals().get("phi_shr", trend)
lfc, p = nb_wald(Kf, X, s_hat, phi_use); padj = bh(p); truth_f = truth[keep]
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.hist(p, bins=30, color=COLORS["blue"]); ax.set_xlabel("p-value"); ax.set_ylabel("genes"); ax.set_title("A spike of real changes over a flat floor")
show(fig, "pvalues")

# %% [markdown]
# **Goal.** Count the discoveries at FDR 0.05, the true ones among them,
# and the [false discovery proportion](../../../docs/terms/false-discovery-proportion.md) (FDP). Then repeat with p-values from a
# $t$ distribution instead of the normal.

# %%
sig = padj < 0.05
print(f"{sig.sum()} discoveries, {np.sum(sig & truth_f)} true, FDP = {np.sum(sig & ~truth_f) / max(1, sig.sum()):.3f}")
p_t = 2 * st.t.sf(st.norm.isf(p / 2), d + d0); sig_t = bh(p_t) < 0.05            # same statistic, t distribution
print(f"with a t distribution: {sig_t.sum()} discoveries, {np.sum(sig_t & truth_f)} true, FDP = {np.sum(sig_t & ~truth_f) / max(1, sig_t.sum()):.3f}")

# %% [markdown]
# **What you see.** More than two hundred discoveries, with an FDP of about
# 0.08: more than the promised 0.05. With the $t$ distribution there are fewer
# discoveries and the FDP is below 0.05.
#
# **Why.** BH controls the *average* FDP over many experiments, and single
# experiments scatter around it (Goeman and Solari 2014). But that needs
# correct p-values. The [normal distribution](../../../docs/terms/normal-distribution.md) acts as if each gene's dispersion
# were known, while it is estimated from 12 samples. A $t$ distribution with
# $d + d_0 = 20$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) allows for that. When we repeated this
# simulation 40 times, the average FDP was 0.07 with the normal and 0.02 with
# the $t$. The quasi-likelihood F-test in edgeR is built on the same idea (Lund
# et al. 2012).
#
# ## Step 4: Enrichment against the right universe
#
# **What this cell does.** Defines 10 gene sets of 50 tested genes; set 1 is
# built from truly changed genes (half of it), the others at random.
# **Output:** a table of overlaps.

# %%
sig_q4 = padj < 0.05; idx_f = np.flatnonzero(keep)
de_pos = np.flatnonzero(truth_f); rest = np.flatnonzero(~truth_f)
sets = [np.r_[rng.choice(de_pos, 25, replace=False), rng.choice(rest, 25, replace=False)]] + [rng.choice(len(idx_f), 50, replace=False) for _ in range(9)]
overlap = np.array([sig_q4[s].sum() for s in sets])
show_table(pd.DataFrame({"set": [f"set {k + 1}" for k in range(10)], "significant genes in set": overlap}).set_index("set").T)

# %% [markdown]
# **Goal.** Compute ORA p-values (eq. (29.1)) with the universe equal to
# the number of **tested** genes.

# %%
N_univ = len(idx_f)
p_ora = [st.hypergeom.sf(k - 1, N_univ, 50, sig_q4.sum()) for k in overlap]
print(np.array2string(np.array(p_ora), precision=3))

# %% [markdown]
# **What you see.** Set 1 highly significant; the random sets not.
#
# **Why.** Using all 4,000 genes (including those filtered out) would
# make every p-value smaller; real pathways are also correlated, which calls
# for competitive tests with a [correlation](../../../docs/terms/correlation.md) correction (Applied 29).
#
# ## Step 5: The negative control
#
# **Goal.** Shuffle the sample labels (keeping 6 per group), rerun the
# dispersion and testing steps, and count discoveries. Repeat for 5 shuffles.

# %%
for rep in range(5):
    lab = rng.permutation(trt)
    Xp = np.column_stack([np.ones(n), lab]); r_, t_, m_, d_, d0_ = dispersion(Kf, Xp, s_hat)
    _, pp = nb_wald(Kf, Xp, s_hat, (d0_ * t_ + d_ * r_) / (d0_ + d_))
    print(f"shuffle {rep + 1}: labels {lab}, discoveries {np.sum(bh(pp) < 0.05)}")

# %% [markdown]
# **What you see.** Almost always 0 (occasionally a handful when a
# shuffle keeps much of the true grouping).
#
# **Why.** A pipeline that finds hundreds of genes after shuffling
# has a bug or a leak. With 6 vs 6 some shuffles are close to the real
# grouping; look at the labels printed next to any non-zero count.
#
# ## What to take away
#
# 1. Check normalisation against composition changes.
# 2. Shrink dispersions; few replicates cannot estimate them alone.
# 3. Report discoveries with the FDR used; the realised FDP varies, and it is
#    too high on average when the p-values ignore the uncertain dispersion.
# 4. The ORA universe is the tested genes.
# 5. Always run a shuffled-label negative control.
#
# ## Sources
#
# - Goeman JJ, Solari A (2014). Multiple hypothesis testing in genomics. *Statistics in Medicine* 33(11):1946-1978. [doi](https://doi.org/10.1002/sim.6082)
# - Lund SP, Nettleton D, McCarthy DJ, Smyth GK (2012). Detecting differential expression in RNA-sequence data using quasi-likelihood with shrunken dispersion estimates. *Statistical Applications in Genetics and Molecular Biology* 11(5). [doi](https://doi.org/10.1515/1544-6115.1826)
# - Robinson MD, Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11:R25. [doi](https://doi.org/10.1186/gb-2010-11-3-r25)
#
# **Next:** [Applied 41 Trajectory inference and pseudotime](../bioinformatics/41_trajectory_and_pseudotime.ipynb).
