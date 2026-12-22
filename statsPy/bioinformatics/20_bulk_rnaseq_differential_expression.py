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
# # Applied 20: Bulk RNA-seq differential expression
#
# **Curriculum link:** Topic 20, equations (20.1)-(20.7a)
# ([Topic 20](../../../docs/topics/topic-20-bulk-rna-seq-differential-expression.md))
# **Core modules used:** 04 ([negative binomial](../../../docs/terms/negative-binomial-distribution.md)), 08 ([FDR](../../../docs/terms/false-discovery-rate.md)), 13 ([GLM](../../../docs/terms/generalised-linear-model.md)), 19 (batch), 33 ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md))
#
# **Reading order:** step 48 of 72, about 75 minutes.
# **Next:** [Applied 21 Single-cell pseudobulk](21_single_cell_pseudobulk.ipynb).
#

# %% [markdown]
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | `airway` (Himes et al. 2014, GSE52778): 4 donors x (untreated, dexamethasone) |
# | **Design** | Paired: each donor gives one untreated and one treated sample |
# | **Assay** | Poly(A) RNA-seq, gene-level [read counts](../../../docs/terms/gene-expression-and-read-counts.md) |
# | **Here** | Simulated with the same structure, so we know which genes truly change |
#
# **The biological question.** Which genes respond to dexamethasone in airway
# smooth muscle cells, given that the four donors differ from each other?
#

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the NB GLM with a [size-factor](../../../docs/terms/size-factor.md) [offset](../../../docs/terms/offset.md), eq. (20.1) | simulating counts with `rng.negative_binomial` |
# | filtering on expression before testing | [counts per million](../../../docs/terms/tpm-and-cpm.md) |
# | median-of-ratios [normalisation](../../../docs/terms/normalisation.md) and composition [bias](../../../docs/terms/bias.md), eq. (20.2) | geometric means, row-wise medians |
# | [dispersion](../../../docs/terms/dispersion.md) estimation and shrinkage, eq. (20.3), (20.6) | method of moments per gene |
# | fitting the GLM by IRLS and testing, eq. (20.1) | a hand-written IRLS loop, checked against `statsmodels` |
# | [log fold change](../../../docs/terms/fold-change-and-log-fold-change.md) shrinkage, eq. (20.7); threshold tests, eq. (20.7a) | normal-normal shrinkage (Module 33) |
# | why the paired design matters | [PCA](../../../docs/terms/principal-component-analysis.md); comparing two designs |
#
# **Where this fits.** The core track built GLMs (13), shrinkage (33) and
# [multiple testing](../../../docs/terms/multiple-testing.md) (08, 36) separately; bulk RNA-seq is where they meet. Later
# applied modules reuse this pipeline in some form.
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

OUT = setup("20_bulk_rnaseq_differential_expression")
rng = np.random.default_rng(20)

# %% [markdown]
# ## 1. Simulating an airway-like experiment
#
# The model (eq. (20.1)):
#
# $$K_{gj} \sim \mathrm{NB}(\mu_{gj}, \phi_g),\qquad \log\mu_{gj} = \log s_j + \mathbf x_j^\top\boldsymbol\beta_g$$
#
# where $K_{gj}$ is the count of gene $g$ in sample $j$, $\mu_{gj}$ its mean,
# $\phi_g$ the gene's dispersion, so that
# $\operatorname{Var}(K_{gj}) = \mu_{gj} + \phi_g\mu_{gj}^2$ (eq. (4.9)),
# $s_j$ the sample's size factor (sequencing depth), $\mathbf x_j$ the
# sample's row of the [design matrix](../../../docs/terms/design-matrix.md) (intercept, treatment, donor indicators) and
# $\boldsymbol\beta_g$ the gene's coefficients.
#
# **What this cell does.** Simulates 4,000 genes x 8 samples (4 donors x 2
# conditions): gene baselines from a [log-normal](../../../docs/terms/log-normal-distribution.md), donor effects, 400 genes
# changed by dexamethasone ($|\log_2\mathrm{FC}|$ between 0.5 and 2), plus 5
# very highly expressed genes that go up 8-fold (they will cause composition
# bias), dispersions around a trend $0.05 + 0.5/\mu$, and unequal depths.
# **Output:** a figure of [library sizes](../../../docs/terms/library-size.md) and count distributions.

# %%
G, donors = 4000, 4
trt = np.tile([0, 1], donors); donor = np.repeat(np.arange(donors), 2)
X = np.column_stack([np.ones(8), trt] + [(donor == d).astype(float) for d in range(1, donors)])   # 8 x 5 design
base = np.exp(rng.normal(3.5, 1.8, G)); base[:5] = 20000                  # genes 0-4: very high
lfc2 = np.zeros(G); de = np.zeros(G, bool)
de[5:405] = True; lfc2[5:405] = rng.choice([-1, 1], 400) * rng.uniform(0.5, 2, 400)
lfc2[:5] = 3; de[:5] = True                                                # 8-fold up
donor_eff = rng.normal(0, 0.4, (G, donors))
phi_true = (0.05 + 0.5 / base) * np.exp(rng.normal(0, 0.4, G))
s_true = np.array([0.6, 1.4, 0.9, 1.1, 1.3, 0.7, 1.0, 1.2])
mu = s_true * base[:, None] * np.exp(donor_eff[:, donor] + np.log(2) * lfc2[:, None] * trt)
K = rng.negative_binomial(1 / phi_true[:, None], 1 / (1 + phi_true[:, None] * mu))   # NB(mean mu, dispersion phi)
lib = K.sum(0)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.bar(range(8), lib / 1e6, color=[COLORS["blue"] if t == 0 else COLORS["red"] for t in trt])
ax1.set_xticks(range(8), [f"D{d + 1}{'T' if t else 'U'}" for d, t in zip(donor, trt)]); ax1.set_ylabel("library size (millions)")
ax1.set_title("Library sizes (blue untreated, red treated)")
for j in range(8):
    v = np.log10(K[:, j] + 1); h, e = np.histogram(v, bins=48, range=(0, 6))
    ax2.plot((e[1:] + e[:-1]) / 2, h, color=COLORS["blue"] if trt[j] == 0 else COLORS["red"], lw=0.8)
ax2.set_xlabel("log10(count + 1)"); ax2.set_ylabel("genes"); ax2.set_title("Counts per gene, one line per sample")
show(fig, "libraries")

# %% [markdown]
# **What you see.** Depths differ between samples (and treated libraries are
# inflated by the 5 very high genes). Most genes have modest counts and many
# are near zero: the reason RNA-seq needs count models, not [t-tests](../../../docs/terms/t-test.md) on raw
# values.
#

# %% [markdown]
# ### Example 1: More reads or more donors?
#
# **Goal.** For NB counts the squared [coefficient of variation](../../../docs/terms/coefficient-of-variation.md) is
# $\operatorname{Var}/\mu^2 = 1/\mu + \phi$. With $\phi = 0.1$, compute the CV
# at $\mu = 10$, 100 and 10,000 reads.

# %%
phi2 = 0.1
for m2 in (10, 100, 10000):
    print(f"mu = {m2:>5}: CV = {np.sqrt(1 / m2 + phi2):.3f}")

# %% [markdown]
# **What you see.** 0.447, 0.332, 0.316: beyond about 100 reads the
# biological term $\phi$ dominates.
#
# **Why.** Deeper sequencing only shrinks $1/\mu$; the biological
# variability between donors ($\phi$) is reduced only by more donors.
#

# %% [markdown]
# ## 2. Filtering low counts, before testing
#
# Genes with almost no reads cannot be significant but still count towards the
# multiple-testing burden. Filtering on an outcome-independent criterion is
# valid (Module 08, 36). Rule used here (like edgeR's `filterByExpr`): keep
# genes with at least 5 counts per million (CPM) in at least 4 samples (the
# size of the smallest group).
#
# **What this cell does.** Computes CPM $= K_{gj}/N_j \times 10^6$ ($N_j$ the
# library size), applies the rule and plots the average log-CPM of kept and
# removed genes. **Output:** a figure.

# %%
cpm = K / lib * 1e6
keep = (cpm >= 5).sum(1) >= 4
avg = np.log2(cpm.mean(1) + 0.5)
fig, ax = plt.subplots(figsize=(6.5, 3.4))
b = np.linspace(avg.min(), avg.max(), 60)
ax.hist(avg[~keep], b, color=COLORS["grey"], label=f"removed ({(~keep).sum()})")
ax.hist(avg[keep], b, color=COLORS["blue"], label=f"kept ({keep.sum()})")
ax.set_xlabel("average log2 CPM"); ax.set_ylabel("genes"); ax.legend(fontsize=8); ax.set_title("Filtering removes genes that carry no information")
show(fig, "filtering")
Kf, de_f, lfc_f, base_f = K[keep], de[keep], lfc2[keep], base[keep]
print(f"kept {keep.sum()} genes, {de_f.sum()} of them truly changed (of {de.sum()})")
print(f"median count per sample: changed genes removed {np.median(K[de & ~keep]):.0f}, changed genes kept {np.median(K[de & keep]):.0f}")

# %% [markdown]
# **What you see.** The removed genes are those with average expression
# around a few CPM or less. The filter has a price: almost one in five truly
# changed genes is removed too. Those genes have only a handful of reads per
# sample, too few to show a change. In return there are fewer tests to correct
# for. Bourgon et al. (2010) showed that this trade can find more genes in
# total, and that it is valid only if the filter does not use the group labels.
#

# %% [markdown]
# ## 3. Normalisation: median-of-ratios size factors
#
# DESeq2's size factor for sample $j$ (eq. (20.2)):
#
# $$s_j = \operatorname{median}_{g}\left(\frac{K_{gj}}{\big(\prod_{v=1}^{n}K_{gv}\big)^{1/n}}\right)$$
#
# where the denominator is gene $g$'s geometric mean over the $n$ samples
# (indexed by $v$), and the median runs over genes with no zero count. Dividing
# by total counts instead would let a few huge genes decide the scaling.
#
# **What this cell does.** Computes median-of-ratios and total-count factors
# and compares both with the true $s_j$ (all scaled to geometric mean 1).
# **Output:** a figure.

# %%
def size_factors(Kmat):
    pos = (Kmat > 0).all(1)
    logK = np.log(Kmat[pos]); geo = logK.mean(1, keepdims=True)          # log geometric mean per gene
    return np.exp(np.median(logK - geo, axis=0))
gm1 = lambda s: s / np.exp(np.mean(np.log(s)))
s_mor, s_tot = gm1(size_factors(Kf)), gm1(Kf.sum(0).astype(float))
fig, ax = plt.subplots(figsize=(7, 3.6))
xs = np.arange(8)
for j, (v, lab, col) in enumerate([(gm1(s_true), "true", "grey"), (s_mor, "median of ratios (20.2)", "blue"), (s_tot, "total counts", "orange")]):
    ax.bar(xs + (j - 1) * 0.27, v, 0.27, color=COLORS[col], label=lab)
ax.set_xticks(xs, [f"D{d + 1}{'T' if t else 'U'}" for d, t in zip(donor, trt)]); ax.set_ylabel("size factor (geometric mean 1)")
ax.legend(fontsize=8, ncol=3, loc="upper left"); ax.set_ylim(0, 2.0); ax.set_title("Total counts are distorted by the 5 huge genes in treated samples")
show(fig, "size_factors")

# %% [markdown]
# **What you see.** Median-of-ratios recovers the true depths. Total counts
# overstate every treated sample (odd bars): the 5 up-regulated giants take
# reads from everything else, so without correction every other gene would look
# down-regulated in treated samples. That is **composition bias**.
#

# %% [markdown]
# ### Example 2: Size factors by hand
#
# **Goal.** Three genes in two samples have counts (10, 20), (100, 200)
# and (30, 90). Compute each gene's geometric mean, the ratios, and the median
# ratio per sample (eq. (20.2)).

# %%
K1 = np.array([[10, 20], [100, 200], [30, 90]], float)
geo = np.exp(np.log(K1).mean(axis=1))              # geometric mean per gene
ratios = K1 / geo[:, None]
print("size factors:", np.round(np.median(ratios, axis=0), 3))

# %% [markdown]
# **What you see.** Size factors 0.707 and 1.414.
#
# **Why.** Two of three genes say sample 2 is sequenced twice as
# deeply; the third gene (3-fold) is outvoted by the median, which is exactly
# what makes (20.2) robust to genes that really change.
#

# %% [markdown]
# ## 4. Dispersion: estimate per gene, then shrink
#
# With 8 samples and 5 coefficients, each gene has only $d = 3$ [residual](../../../docs/terms/residual.md) degrees
# of freedom, so a per-gene dispersion is very noisy. DESeq2 fits a
# mean-dispersion trend and shrinks each gene towards it (eq. (20.3)). Here we
# use a simpler version of the same idea: a method-of-moments estimate per gene,
# $\hat\phi_g = (v_g - m_g\,\overline{1/s})/m_g^2$ from the residual [variance](../../../docs/terms/variance.md)
# $v_g$ and mean $m_g$ of the normalised counts $K_{gj}/s_j$, a trend
# $\phi(\mu) = a + b/\mu$, and the weighted average of eq. (20.6),
# $\tilde\phi_g = (d_0\,\phi^{\text{trend}}_g + d\,\hat\phi_g)/(d_0 + d)$ with
# prior weight $d_0 = 10$.
#
# **What this cell does.** Computes the three dispersion estimates and plots
# them against mean expression. **Output:** a figure.

# %%
def dispersions(Kmat, Xd, s, d0=10.0):
    q = Kmat / s; m = q.mean(1); d = Xd.shape[0] - Xd.shape[1]
    H = Xd @ np.linalg.pinv(Xd); res = q - q @ H.T                      # residuals of q on the design
    v = (res ** 2).sum(1) / d
    raw = np.maximum((v - m * np.mean(1 / s)) / m ** 2, 0)             # method of moments
    a, b = np.linalg.lstsq(np.column_stack([np.ones(len(m)), 1 / m]), raw, rcond=None)[0]
    trend = np.maximum(a, 1e-3) + np.maximum(b, 0) / m
    return raw, trend, (d0 * trend + d * raw) / (d0 + d), m
s_hat = size_factors(Kf)
phi_raw, phi_trend, phi_shr, mbar = dispersions(Kf, X, s_hat)
o = np.argsort(mbar)
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.scatter(mbar, np.maximum(phi_raw, 1e-4), s=3, color=COLORS["grey"], alpha=0.5, label="per gene (3 df)")
ax.scatter(mbar, phi_shr, s=3, color=COLORS["red"], alpha=0.5, label="shrunken")
ax.plot(mbar[o], phi_trend[o], color=COLORS["blue"], lw=2, label="fitted trend a + b / mean")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-4, 10); ax.set_xlabel("mean normalised count"); ax.set_ylabel("dispersion phi")
ax.legend(fontsize=8, loc="lower left"); ax.set_title("Few replicates: shrink dispersions towards the trend")
show(fig, "dispersion")

# %% [markdown]
# **What you see.** Per-gene estimates (grey) scatter over orders of magnitude,
# and many are exactly 0 (drawn at the floor). The shrunken values (red) hug the
# trend (blue), which rises at low counts (extra technical noise) and flattens
# at the biological dispersion of about 0.05 at high counts.
#

# %% [markdown]
# ## 5. Fitting the NB GLM and testing
#
# For each gene, eq. (20.1) is fitted by **iteratively reweighted [least squares](../../../docs/terms/least-squares.md)
# (IRLS)** with the dispersion fixed at $\tilde\phi_g$: repeat
# $\boldsymbol\beta \leftarrow (\mathbf X^\top\mathbf W\mathbf X)^{-1}\mathbf X^\top\mathbf W\mathbf z$,
# (plus a tiny ridge, $10^{-6}$, for numerical stability) with weights $w_j = \mu_j/(1+\phi\mu_j)$ and working response
# $z_j = \eta_j - \log s_j + (K_j - \mu_j)/\mu_j$, where $\eta_j = \log\mu_j$.
# The [standard errors](../../../docs/terms/standard-error.md) are the square roots of the diagonal of
# $(\mathbf X^\top\mathbf W\mathbf X)^{-1}$; the Wald statistic for treatment
# is $\hat\beta_{g,\text{trt}}/\mathrm{SE}$.
#
# **What this cell does.** Implements IRLS, checks it on one gene against the
# standard GLM routine, fits all genes, applies [BH](../../../docs/terms/benjamini-hochberg.md), and scores the result
# against the truth. **Output:** a check line and a table.

# %%
def irls_nb(Kmat, Xd, s, phi, iters=30):
    off = np.log(s); Gn = Kmat.shape[0]
    B = np.zeros((Gn, Xd.shape[1])); B[:, 0] = np.log((Kmat / s).mean(1) + 0.1)
    for _ in range(iters):
        eta = np.clip(B @ Xd.T + off, -30, 30); mu_ = np.exp(eta)
        w = mu_ / (1 + phi[:, None] * mu_); z = eta - off + (Kmat - mu_) / mu_
        XtWX = np.einsum("gj,ja,jb->gab", w, Xd, Xd) + 1e-6 * np.eye(Xd.shape[1]); XtWz = np.einsum("gj,ja,gj->ga", w, Xd, z)
        B = np.linalg.solve(XtWX, XtWz[..., None])[..., 0]
    mu_ = np.exp(np.clip(B @ Xd.T + off, -30, 30)); w = mu_ / (1 + phi[:, None] * mu_)
    se = np.sqrt(np.diagonal(np.linalg.inv(np.einsum("gj,ja,jb->gab", w, Xd, Xd)), axis1=1, axis2=2))
    return B, se
def bh_adjust(p):
    o = np.argsort(p); r = p[o] * len(p) / np.arange(1, len(p) + 1)
    out = np.empty_like(p); out[o] = np.minimum(1, np.minimum.accumulate(r[::-1])[::-1]); return out
def de_test(Kmat, Xd, s, phi):
    B, se = irls_nb(Kmat, Xd, s, phi)
    z_ = B[:, 1] / se[:, 1]; p_ = 2 * st.norm.sf(np.abs(z_))
    return pd.DataFrame({"lfc": B[:, 1] / np.log(2), "se": se[:, 1] / np.log(2), "p": p_, "padj": bh_adjust(p_)})
res = de_test(Kf, X, s_hat, phi_shr)
g0 = 10                                                                   # check one gene
ref = sm.GLM(Kf[g0], X, family=sm.families.NegativeBinomial(alpha=phi_shr[g0]), offset=np.log(s_hat)).fit()
print(f"gene {g0}: IRLS log2FC {res.lfc[g0]:.4f}, statsmodels {ref.params[1] / np.log(2):.4f}")
def score(r, truth):
    sig = r.padj.values < 0.05
    return {"discoveries": int(sig.sum()), "true": int((sig & truth).sum()), "FDP": (sig & ~truth).sum() / max(1, sig.sum())}
show_table(pd.DataFrame({"paired NB GLM, median-of-ratios": score(res, de_f)}).T)

# %% [markdown]
# **What this cell does.** Draws the MA plot (log2 fold change against mean
# expression, significant genes in red, true changes circled) and the [p-value](../../../docs/terms/p-value.md)
# [histogram](../../../docs/terms/histogram.md). **Output:** a two-panel figure.

# %%
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))
sig = res.padj.values < 0.05
ax1.scatter(mbar[~sig], res.lfc[~sig], s=3, color=COLORS["grey"], alpha=0.5, label="not significant")
ax1.scatter(mbar[sig], res.lfc[sig], s=5, color=COLORS["red"], label="padj < 0.05")
ax1.scatter(mbar[de_f], lfc_f[de_f], s=12, facecolors="none", edgecolors=COLORS["blue"], lw=0.5, label="true log2FC")
ax1.set_xscale("log"); ax1.axhline(0, color="black", lw=0.6); ax1.set_ylim(-5, 5)
ax1.set_xlabel("mean normalised count"); ax1.set_ylabel("log2 fold change"); ax1.legend(fontsize=7, loc="lower right"); ax1.set_title("MA plot")
ax2.hist(res.p, bins=30, color=COLORS["blue"]); ax2.set_xlabel("p-value"); ax2.set_ylabel("genes")
ax2.set_title("Spike at 0 (real changes) over a flat floor (nulls)")
show(fig, "ma_plot")

# %% [markdown]
# **What you see.** Significant genes (red) sit where the true changes
# (circles) are; at low counts only large changes reach significance. The
# p-value histogram has the healthy shape: a flat floor of nulls and a spike
# near 0. The [FDP](../../../docs/terms/false-discovery-proportion.md) in the table is close to or below 0.05.
#

# %% [markdown]
# ### Example 3: Testing against a threshold
#
# **Goal.** A gene has $\hat\beta = 0.9$ (log2 fold change) with SE 0.2.
# Compare the p-value for $H_0: \beta = 0$ with the threshold test of
# eq. (20.7a) for $\tau = \log_2 1.5 = 0.585$, using DESeq2's rule
# $p = \min\{1,\ 2\Pr(Z > (|\hat\beta| - \tau)/\mathrm{SE})\}$.

# %%
b3, se3, tau = 0.9, 0.2, np.log2(1.5)
p_zero = 2 * st.norm.sf(abs(b3) / se3)
p_thr = min(1, 2 * st.norm.sf((abs(b3) - tau) / se3))
print(f"p (beta = 0) = {p_zero:.1e};  p (|beta| <= tau) = {p_thr:.3f}")

# %% [markdown]
# **What you see.** $p = 6.8\times10^{-6}$ against 0, but $p = 0.115$
# against the threshold.
#
# **Why.** The gene is clearly changed, but not clearly changed by more
# than 1.5-fold. Filtering a $\beta = 0$ list by $|\hat\beta| > \tau$ would
# have reported it without any error control for that claim.
#

# %% [markdown]
# ## 6. Shrink the fold change for ranking, not for testing
#
# At low counts the estimated log fold change is extremely noisy. Eq. (20.7)
# takes the [posterior](../../../docs/terms/prior-and-posterior.md) mode under a prior $\pi(\beta)$:
# $\hat\beta^{\text{shrunk}}_g = \arg\max_\beta[\ell_g(\beta) + \log\pi(\beta)]$,
# where $\ell_g$ is the gene's log-likelihood. With a normal prior
# $\mathcal N(0, \tau^2)$ and a normal approximation to the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) this is
# the normal-normal result of Module 33 (eq. (33.3)):
# $\hat\beta^{\text{shrunk}} = \hat\beta\,\tau^2/(\tau^2 + \mathrm{SE}^2)$. We
# estimate $\tau^2$ from all genes by the method of moments,
# $\hat\tau^2 = \max\{0, \overline{\hat\beta^2} - \overline{\mathrm{SE}^2}\}$.
#
# **What this cell does.** Shrinks the log2 fold changes, redraws the MA plot,
# and compares how many of the top 100 genes are truly changed when ranked by
# raw versus shrunken fold change. **Output:** a two-panel figure.

# %%
tau2 = max(0.0, np.mean(res.lfc ** 2) - np.mean(res.se ** 2))
res["lfc_shrunk"] = res.lfc * tau2 / (tau2 + res.se ** 2)
top = lambda col: np.argsort(-np.abs(res[col].values))[:100]
prec = {"raw log2FC": de_f[top("lfc")].mean(), "shrunken log2FC": de_f[top("lfc_shrunk")].mean()}
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={"width_ratios": [2, 1]})
ax1.scatter(mbar, res.lfc.clip(-6, 6), s=3, color=COLORS["grey"], alpha=0.5, label="raw")
ax1.scatter(mbar, res.lfc_shrunk, s=3, color=COLORS["blue"], alpha=0.6, label="shrunken (20.7)")
ax1.set_xscale("log"); ax1.set_xlabel("mean normalised count"); ax1.set_ylabel("log2 fold change"); ax1.legend(fontsize=8)
ax1.set_title("Noisy low-count fold changes are pulled in")
ax2.bar(list(prec), list(prec.values()), color=[COLORS["grey"], COLORS["blue"]]); ax2.set_ylim(0, 1.05)
ax2.set_ylabel("fraction truly changed in top 100"); ax2.set_title("Ranking")
show(fig, "lfc_shrinkage")

# %% [markdown]
# **What you see.** Raw fold changes fan out at low counts; shrinkage pulls
# the uncertain ones towards 0 and leaves the precise ones alone. Ranking by
# shrunken fold change puts more real changes at the top. Use shrunken values
# for ranking and plots; keep the unshrunken [Wald test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) for p-values.
#

# %% [markdown]
# ## 7. Why the paired design matters
#
# **What this cell does.** Plots the first two principal components of
# log-normalised counts (Module 17), then refits the whole pipeline ignoring the
# donors (design: intercept + treatment) and with total-count size factors, and
# compares with the correct analysis. **Output:** a two-panel figure and a
# table.

# %%
L = np.log2(Kf / s_hat + 1); Lc = L - L.mean(1, keepdims=True)
U, dsv, Vt = np.linalg.svd(Lc, full_matrices=False); pcs = Vt[:2].T * dsv[:2]
X_unp = X[:, :2]
_, _, phi_unp, _ = dispersions(Kf, X_unp, s_hat)
_, _, phi_tot, _ = dispersions(Kf, X, gm1(Kf.sum(0).astype(float)))
cmp = pd.DataFrame({"paired, median-of-ratios": score(res, de_f),
                    "unpaired (donor ignored)": score(de_test(Kf, X_unp, s_hat, phi_unp), de_f),
                    "paired, total-count factors": score(de_test(Kf, X, gm1(Kf.sum(0).astype(float)), phi_tot), de_f)}).T
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))
for d_, mk in zip(range(4), "osD^"):
    for t_, col in [(0, "blue"), (1, "red")]:
        m_ = (donor == d_) & (trt == t_); ax1.scatter(pcs[m_, 0], pcs[m_, 1], marker=mk, color=COLORS[col], s=60)
ax1.set_xlabel(f"PC1 ({dsv[0] ** 2 / np.sum(dsv ** 2):.0%})"); ax1.set_ylabel(f"PC2 ({dsv[1] ** 2 / np.sum(dsv ** 2):.0%})")
ax1.set_title("Colour = treatment, shape = donor")
ax2.barh(cmp.index, cmp["true"], color=COLORS["green"], label="true discoveries")
ax2.barh(cmp.index, cmp.discoveries - cmp["true"], left=cmp["true"], color=COLORS["red"], label="false discoveries")
ax2.invert_yaxis(); ax2.set_xlabel("genes at FDR 0.05"); ax2.legend(fontsize=8, loc="lower right"); ax2.set_title("Design and normalisation choices")
show(fig, "design_comparison")
show_table(cmp)

# %% [markdown]
# **What you see.** Samples from the same donor sit together in the PCA: donor
# is a large source of variation. Ignoring it pushes that variation into the
# residuals and costs many discoveries. Total-count normalisation produces a
# wave of false "down-regulated" genes (composition bias), so its FDP is far
# above 0.05.
#
# **Real data.** With network access, `airway` counts can be loaded
# (Bioconductor `airway` in R, or the GEO series GSE52778); every function
# above takes a genes x samples count matrix and a design matrix.
#

# %% [markdown]
# ## What to take away
#
# 1. Model raw counts with an NB GLM and put depth in the offset (20.1).
# 2. Filter low counts before testing; normalise with median-of-ratios (20.2),
#    not total counts.
# 3. Shrink dispersions towards a mean trend: few replicates cannot estimate them alone.
# 4. Put the donor (pairing) in the design.
# 5. Shrink fold changes for ranking; test against a threshold when the claim
#    is about size.
#
# ## Sources
#
# - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
#
# **Next:** [Applied 21](21_single_cell_pseudobulk.ipynb).
