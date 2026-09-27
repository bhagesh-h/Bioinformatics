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
# # Module 17: Principal component analysis
#
# **Curriculum link:** `stats.md` -> Topic 17, equations (17.1)-(17.6)
# ([Topic 17](../../../stats.md#topic-17-principal-component-analysis))
# **Assumes:** `16`.
#
# **Next:** [Module 18 Distances and clustering](18_distances_and_clustering.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [PCA](../../../glossary.md#principal-component-analysis) as maximal-variance directions; eigen vs [SVD](../../../glossary.md#eigenvalue-and-singular-value), eqs. (17.1)-(17.3) | `np.linalg.svd` |
# | centring and scaling, eq. (17.4) | |
# | how many PCs: parallel analysis and Marchenko-Pastur, eq. (17.5) | shuffling columns |
# | which [covariate](../../../glossary.md#covariate) explains each PC, eq. (17.6) | |
# | separation in a PCA plot is not evidence | |
#
# **Where this fits.** Using the SVD of Module 16, principal component
# analysis summarises thousands of genes in a few directions of largest
# variation: the first plot of any omics study, and the tool that reveals
# [batch effects](../../../glossary.md#batch-effect) (19).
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

OUT = setup("17_pca")
rng = np.random.default_rng(17)

# %% [markdown]
# ## 1. PCA from scratch
#
# The first principal component is the unit direction along which the centred
# data vary most (eqs. (17.1)-(17.3)):
#
# $$\mathbf{v}_1 = \arg\max_{\|\mathbf{v}\|=1} \mathbf{v}^\top\mathbf{S}\mathbf{v}, \qquad \mathbf{Z} = \tilde{\mathbf{X}}\mathbf{V} = \mathbf{U}\mathbf{D}, \quad \lambda_j = \frac{d_j^2}{n-1}, \qquad \mathrm{PVE}_j = \frac{\lambda_j}{\sum_m \lambda_m}$$
#
# where $\mathbf S$ is the [covariance](../../../glossary.md#covariance) matrix, $\tilde{\mathbf X} = \mathbf{U}\mathbf{D}\mathbf{V}^\top$
# the SVD of the centred $n \times p$ data, $\mathbf Z$ the **scores** (sample
# coordinates), $\mathbf V$ the **loadings** (gene weights), $\lambda_j$ the
# [variance](../../../glossary.md#variance) along PC $j$ and PVE the proportion of variance explained.
#
# **What this cell does.** Simulates 40 samples x 300 genes with two groups (30
# genes differ) and a batch effect (20 genes), computes PCA by eigen-decomposition
# and by SVD, checks they agree, and plots PC1 vs PC2. **Output:** a table and a
# figure.

# %%
n, p = 40, 300
group = np.repeat([0, 1], 20); batch = np.tile([0, 1], 20)
X = rng.normal(0, 1, (n, p)); X[:, :30] += 1.5 * group[:, None]; X[:, 30:50] += 1.0 * batch[:, None]
Xc = X - X.mean(0)
evals = np.linalg.eigvalsh(np.cov(Xc.T))[::-1]
U, d, Vt = np.linalg.svd(Xc, full_matrices=False); lam = d ** 2 / (n - 1)
Zs = U * d
show_table(pd.DataFrame({"PC": [1, 2, 3], "eigenvalue of S": evals[:3], "d^2 / (n - 1)": lam[:3],
                         "PVE": lam[:3] / lam.sum()}), digits=4)
fig, ax = plt.subplots()
for g, c in [(0, "blue"), (1, "red")]:
    for b_, mk in [(0, "o"), (1, "^")]:
        m = (group == g) & (batch == b_)
        ax.scatter(Zs[m, 0], Zs[m, 1], color=COLORS[c], marker=mk, label=f"group {g}, batch {b_}")
ax.set_xlabel(f"PC1 ({lam[0] / lam.sum():.0%})"); ax.set_ylabel(f"PC2 ({lam[1] / lam.sum():.0%})"); ax.legend(fontsize=8)
ax.set_title("PC1 separates the groups, PC2 the batches")
show(fig, "pca_scores")

# %% [markdown]
# **What you see.** The eigenvalues of $\mathbf S$ equal $d_j^2/(n-1)$. PC1
# captures the group difference and PC2 the batch; the PVE values are small
# because most of the 300 genes are noise.
#
# ## 2. Centring is mandatory; scaling is a decision
#
# (eq. (17.4)): [correlation](../../../glossary.md#correlation) PCA = covariance PCA on standardised features. With
# scaling every gene gets variance 1, so low-variance noisy genes gain as much
# weight as informative ones.
#
# **What this cell does.** Adds 5 genes with a huge variance (a technical
# artefact), and compares PC1 loadings with and without scaling.

# %%
X2 = X.copy(); X2[:, 50:55] *= 20
def pc1_top(M, scale):
    M = M - M.mean(0)
    if scale:
        M = M / M.std(0, ddof=1)
    v = np.linalg.svd(M, full_matrices=False)[2][0]
    return np.argsort(-np.abs(v))[:5]
print("top PC1 genes, covariance PCA:", pc1_top(X2, False), " <- the 5 artefact genes (50-54)")
print("top PC1 genes, correlation PCA:", pc1_top(X2, True), " <- group genes (0-29)")

# %% [markdown]
# **What you see.** Unscaled PCA is dominated by the five high-variance genes;
# scaling lets the group signal lead. For log-expression, scaling is usually not
# done (variance is informative); for mixed units it must be.
#
# %% [markdown]
# **What this cell does.** Draws the absolute PC1 loadings of every gene under
# covariance PCA and correlation PCA, with the five artificially inflated
# genes in red. **Output:** a two-panel figure.

# %%
def loadings(M, scale):
    M = M - M.mean(0)
    if scale:
        M = M / M.std(0, ddof=1)
    return np.abs(np.linalg.svd(M, full_matrices=False)[2][0])
fig, axs = plt.subplots(2, 1, figsize=(8, 4.4), sharex=True)
for ax, sc_, t in [(axs[0], False, "covariance PCA: PC1 = the 5 inflated genes"), (axs[1], True, "correlation PCA: PC1 = the group genes")]:
    ld = loadings(X2, sc_); ax.bar(range(len(ld)), ld, color=[COLORS["red"] if 50 <= j < 55 else COLORS["blue"] for j in range(len(ld))], width=1.0)
    ax.set_ylabel("|loading|"); ax.set_title(t, fontsize=10)
axs[1].set_xlabel("gene")
show(fig, "scaling")

# %% [markdown]
# **What you see.** Without scaling, five genes measured on a 20-fold larger
# scale take over PC1 although they carry no biology; scaling each gene to SD
# 1 lets the 30 group genes define PC1. Whether to scale is a decision about
# what counts as signal.
#
# ## 3. How many components?
#
# For pure noise with $p/n \to \gamma$, eigenvalues of the correlation matrix do
# not exceed (eq. (17.5))
#
# $$\lambda_{+} = \big(1+\sqrt{\gamma}\big)^2$$
#
# where $\gamma = p/n$. **Parallel analysis** instead shuffles each gene
# independently (destroying correlations) and keeps PCs that beat the shuffled
# data.
#
# **What this cell does.** Computes correlation-PCA eigenvalues for the real data
# and the 95th percentile over 50 shuffles, and the Marchenko-Pastur edge.
# **Output:** a scree plot.

# %%
Z = (X - X.mean(0)) / X.std(0, ddof=1)
ev = np.linalg.svd(Z, compute_uv=False) ** 2 / (n - 1)
perm = np.percentile([np.linalg.svd((Zp := np.column_stack([rng.permutation(Z[:, j]) for j in range(p)])) - Zp.mean(0), compute_uv=False) ** 2 / (n - 1)
                      for _ in range(50)], 95, axis=0)
mp = (1 + np.sqrt(p / n)) ** 2
fig, ax = plt.subplots()
k = np.arange(1, 16)
ax.plot(k, ev[:15], "o-", color=COLORS["blue"], label="real data")
ax.plot(k, perm[:15], "s--", color=COLORS["grey"], label="95th percentile of shuffled data")
ax.axhline(mp, color=COLORS["red"], ls=":", label=f"Marchenko-Pastur edge {mp:.1f}")
ax.set_xlabel("PC"); ax.set_ylabel("eigenvalue (correlation PCA)"); ax.legend()
ax.set_title(f"Components above the shuffled line: {np.sum(ev[:15] > perm[:15])}")
show(fig, "parallel_analysis")

# %% [markdown]
# **What you see.** Two components clear the shuffled curve (group and batch);
# the rest are noise. (With $p > n$ the MP edge from a fixed-$\gamma$ theory is a
# rough guide; parallel analysis is more reliable in practice.)
#
# ## 4. Which covariate explains each PC?
#
# (eq. (17.6)):
#
# $$R^2_{j,w} = \operatorname{cor}^2(\mathbf{z}_j, w)$$
#
# where $\mathbf z_j$ is the vector of PC $j$ scores and $w$ a sample covariate
# (for a categorical $w$, the $R^2$ of a one-way [ANOVA](../../../glossary.md#anova) of $\mathbf z_j$ on $w$).
#
# **What this cell does.** Tabulates $R^2$ between the first 4 PCs and group,
# batch and a random covariate, as a heatmap. **Output:** a figure.

# %%
covs = {"group": group, "batch": batch, "random": rng.normal(0, 1, n)}
R2 = np.array([[np.corrcoef(Zs[:, j], w)[0, 1] ** 2 for j in range(4)] for w in covs.values()])
fig, ax = plt.subplots(figsize=(5.5, 3))
im = ax.imshow(R2, cmap="Reds", vmin=0, vmax=1)
for i in range(3):
    for j in range(4):
        ax.text(j, i, f"{R2[i, j]:.2f}", ha="center", va="center")
ax.set_xticks(range(4), [f"PC{j + 1}" for j in range(4)]); ax.set_yticks(range(3), list(covs)); ax.grid(False)
ax.set_title("R^2 between PCs and covariates"); plt.colorbar(im, ax=ax)
show(fig, "pc_covariates")

# %% [markdown]
# **What you see.** PC1 is group, PC2 is batch, the random covariate explains
# nothing. Always report this table for every recorded covariate.
#
# ## 5. Separation in PCA is not evidence
#
# **What this cell does.** Pure noise (40 samples x 300 genes, no groups): selects
# the 20 genes most different between two arbitrary halves, then runs PCA on
# those genes only.

# %%
Xn = rng.normal(0, 1, (40, 300)); lab = np.repeat([0, 1], 20)
tvals = st.ttest_ind(Xn[lab == 0], Xn[lab == 1]).statistic
sel = Xn[:, np.argsort(-np.abs(tvals))[:20]]
Us, ds, _ = np.linalg.svd(sel - sel.mean(0), full_matrices=False)
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.scatter((Us * ds)[:, 0], (Us * ds)[:, 1], c=[COLORS["blue"] if l == 0 else COLORS["red"] for l in lab])
ax.set_xlabel("PC1"); ax.set_ylabel("PC2"); ax.set_title("Pure noise, genes selected on the labels: perfect 'separation'")
show(fig, "double_dipping")

# %% [markdown]
# **What you see.** Clean separation from pure noise, because the genes were
# chosen to separate the labels. Never select features using the labels and then
# show "separation" as evidence (double dipping, Topic 18).
#
# # Problems
#
# ## Problem 1: PVE from singular values
#
# **Your task.** Compute the PVE of PC1 and PC2 from `d` (section 1) and check
# against `lam`.
#
# **What you should see.** PVE values identical to those computed from `lam`.

# %%
with exercise():
    pve = d ** 2 / np.sum(___ ** 2)
    print(f"PVE PC1 {pve[0]:.3f}, PC2 {pve[1]:.3f};  from lam: {lam[0] / lam.sum():.3f}, {lam[1] / lam.sum():.3f}")
## SOLUTION (uncomment to check)
# pve = d ** 2 / np.sum(d ** 2)
# print(f"PVE PC1 {pve[0]:.3f}, PC2 {pve[1]:.3f};  from lam: {lam[0] / lam.sum():.3f}, {lam[1] / lam.sum():.3f}")

# %% [markdown]
# **Explanation.** PVE uses squared singular values; the $n - 1$ cancels.
#
# ## Problem 2: Loadings tell you what a PC means
#
# **Your task.** List the 10 genes with the largest absolute PC1 loadings. Which
# simulated block do they belong to?
#
# **What you should see.** Genes 0-29 (Python) / 1-30 (R): the group block.

# %%
with exercise():
    top = np.argsort(-np.abs(Vt[___]))[:10]
    print("top PC1 genes:", np.sort(top))
## SOLUTION (uncomment to check)
# top = np.argsort(-np.abs(Vt[0]))[:10]
# print("top PC1 genes:", np.sort(top))

# %% [markdown]
# **Explanation.** Scores show sample structure; loadings say which features
# drive it.
#
# ## What to take away
#
# 1. PCA = SVD of the centred data; eigenvalues = $d_j^2/(n-1)$.
# 2. Centre always; scale deliberately.
# 3. Choose components by parallel analysis, not by eye.
# 4. Tabulate PC x covariate $R^2$ for every covariate.
# 5. Separation after selecting features on labels is circular.
#
# **Next:** [Module 18](18_distances_and_clustering.ipynb).
