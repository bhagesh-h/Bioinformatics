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
# # Module 16: Matrix algebra for statistics
#
# **Curriculum link:** `stats.md` -> Topic 16, equations (16.1)-(16.11)
# ([Topic 16](../../../stats.md#topic-16-matrix-algebra-for-high-dimensional-biology))
# **Assumes:** `11`.
#
# **Next:** [Module 17 PCA](17_pca.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | inner products, projection = regression = [correlation](../../../glossary.md#correlation), eqs. (16.1)-(16.2) | `a @ b` |
# | the centring matrix; [covariance](../../../glossary.md#covariance) vs Gram matrix, eqs. (16.3)-(16.4) | `np.eye`, `np.ones` |
# | rank and identifiability, eq. (16.5) | `np.linalg.matrix_rank` |
# | [SVD](../../../glossary.md#eigenvalue-and-singular-value) and the best low-rank approximation, eqs. (16.6)-(16.8) | `np.linalg.svd` |
# | pseudoinverse and condition number, eqs. (16.9)-(16.10) | `np.linalg.pinv` |
# | quadratic forms and $\chi^2$, eq. (16.11) | |
#
# **Where this fits.** With many features per sample, the natural language is
# matrices: [design matrices](../../../glossary.md#design-matrix) (Module 11), covariance matrices, projections and
# the singular value decomposition. This module builds that toolkit for [PCA](../../../glossary.md#principal-component-analysis)
# (17) and [clustering](../../../glossary.md#clustering) (18).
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

OUT = setup("16_matrix_algebra")
rng = np.random.default_rng(16)

# %% [markdown]
# ## 1. Projection, regression and correlation are one operation
#
# (eqs. (16.1)-(16.2)):
#
# $$\mathbf{a}^\top\mathbf{b} = \sum_k a_k b_k = \|\mathbf{a}\|\|\mathbf{b}\|\cos\theta, \qquad \mathrm{proj}_{\mathbf{x}}(\mathbf{y}) = \frac{\mathbf{x}^\top\mathbf{y}}{\mathbf{x}^\top\mathbf{x}}\,\mathbf{x}$$
#
# where $\theta$ is the angle between the vectors. For centred vectors,
# $\cos\theta$ is the correlation $r$, and the fraction in the projection is the
# regression slope.
#
# **What this cell does.** Centres two variables, computes the cosine of the angle
# and the projection coefficient, and compares them with the correlation and the
# [least-squares](../../../glossary.md#least-squares) slope. **Output:** a table.

# %%
x = rng.normal(0, 1, 50); y = 0.6 * x + rng.normal(0, 0.8, 50)
xc, yc = x - x.mean(), y - y.mean()
cos = xc @ yc / (np.linalg.norm(xc) * np.linalg.norm(yc))
show_table(pd.DataFrame({"quantity": ["cos(angle) of centred vectors", "correlation r", "projection coefficient x'y / x'x", "least-squares slope"],
                         "value": [cos, np.corrcoef(x, y)[0, 1], xc @ yc / (xc @ xc), np.polyfit(x, y, 1)[0]]}), digits=6)

# %% [markdown]
# **What you see.** Pairs of identical numbers: correlation is a cosine, and
# regression is a projection.
#
# %% [markdown]
# **What this cell does.** Plots the centred $y$ against the centred $x$ with
# the projection line through the origin, whose slope is $\mathbf
# x^\top\mathbf y/\mathbf x^\top\mathbf x$. **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(5.5, 4))
ax.scatter(xc, yc, color=COLORS["blue"], s=15)
bproj = xc @ yc / (xc @ xc); xs = np.array([xc.min(), xc.max()]); ax.plot(xs, bproj * xs, color=COLORS["red"], lw=2)
ax.axhline(0, color="black", lw=0.5); ax.axvline(0, color="black", lw=0.5)
ax.set_xlabel("x - mean(x)"); ax.set_ylabel("y - mean(y)"); ax.set_title(f"projection slope {bproj:.3f}; r = cos(angle) = {cos:.3f}")
show(fig, "projection")

# %% [markdown]
# **What you see.** After centring, the regression line passes through the
# origin and its slope is the projection coefficient; the correlation is the
# cosine of the angle between the two centred vectors. One operation, three
# names.
#
# ## 2. The centring matrix; covariance and Gram matrices
#
# (eqs. (16.3)-(16.4)):
#
# $$\mathbf{C} = \mathbf{I}_n - \tfrac{1}{n}\mathbf{1}_n\mathbf{1}_n^\top, \qquad \mathbf{S} = \tfrac{1}{n-1}\tilde{\mathbf{X}}^\top\tilde{\mathbf{X}} \ (p \times p), \qquad \mathbf{K} = \tilde{\mathbf{X}}\tilde{\mathbf{X}}^\top \ (n \times n)$$
#
# where $\mathbf I_n$ is the identity, $\mathbf 1_n$ a column of $n$ ones,
# $\tilde{\mathbf X} = \mathbf{C}\mathbf{X}$ the column-centred data, $\mathbf S$
# the covariance matrix and $\mathbf K$ the Gram matrix. They share their
# non-zero eigenvalues (up to the factor $n-1$), so with $p \gg n$ (genes x
# samples) compute with the small one.
#
# **What this cell does.** For 8 samples x 1,000 genes, compares the non-zero
# eigenvalues of $(n-1)\mathbf S$ and $\mathbf K$ and the time it takes.

# %%
import time
n, p = 8, 1000
Xg = rng.normal(0, 1, (n, p)); C = np.eye(n) - np.ones((n, n)) / n; Xt = C @ Xg
t0 = time.time(); ev_S = np.linalg.eigvalsh(Xt.T @ Xt)[::-1][:n - 1]; t_S = time.time() - t0
t0 = time.time(); ev_K = np.linalg.eigvalsh(Xt @ Xt.T)[::-1][:n - 1]; t_K = time.time() - t0
print("eigenvalues equal:", np.allclose(ev_S, ev_K), f";  1000 x 1000 took {t_S:.3f} s, 8 x 8 took {t_K:.5f} s")

# %% [markdown]
# **What you see.** Same eigenvalues, very different cost. This is why PCA on
# genes x samples is fast.
#
# %% [markdown]
# **What this cell does.** Draws the $8\times8$ centring matrix $\mathbf C =
# \mathbf I - \frac1n\mathbf 1\mathbf 1^\top$ as a heatmap with its entries.
# **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(4.8, 4.2))
ax.imshow(C, cmap="RdBu_r", vmin=-1, vmax=1)
for i in range(n):
    for j in range(n):
        ax.text(j, i, f"{C[i, j]:.2f}", ha="center", va="center", fontsize=7)
ax.set_xticks([]); ax.set_yticks([]); ax.set_title("C: 1 - 1/8 on the diagonal, -1/8 elsewhere"); ax.grid(False)
show(fig, "centring_matrix")

# %% [markdown]
# **What you see.** Multiplying by $\mathbf C$ subtracts the average from
# every entry. With 8 samples and 1,000 genes, the $8\times8$ Gram matrix
# $\mathbf{\tilde X\tilde X}^\top$ carries the same non-zero eigenvalues as
# the $1000\times1000$ covariance matrix, which is why PCA of wide omics data
# is cheap.
#
# ## 3. Rank and identifiability
#
# (eq. (16.5)): $\operatorname{rank}(\mathbf X) \le \min(n, p)$, and if
# $\operatorname{rank}(\mathbf X) < p$ then $\mathbf X^\top \mathbf X$ is singular
# and some coefficients are not identifiable.
#
# **What this cell does.** Builds a design where batch equals condition and one
# where it does not, and reports ranks and the smallest eigenvalue of
# $\mathbf X^\top\mathbf X$.

# %%
cond = np.repeat([0, 1], 4)
for name, batch in [("confounded", cond), ("crossed", np.tile([0, 1], 4))]:
    Xd = np.column_stack([np.ones(8), cond, batch])
    print(f"{name:<11} rank {np.linalg.matrix_rank(Xd)} of 3;  smallest eigenvalue of X'X {np.linalg.eigvalsh(Xd.T @ Xd).min():.2e}")

# %% [markdown]
# **What you see.** The confounded design has rank 2 and a zero eigenvalue: no
# method can separate batch from condition (Module 19).
#
# %% [markdown]
# **What this cell does.** Draws the two $8\times3$ design matrices as grids.
# **Output:** a two-panel figure.

# %%
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
for ax, (name, batch_) in zip(axs, [("confounded", cond), ("crossed", np.tile([0, 1], 4))]):
    Xd = np.column_stack([np.ones(8), cond, batch_])
    ax.imshow(Xd, cmap="Blues", vmin=0, vmax=1.3, aspect="auto")
    for i in range(8):
        for j in range(3):
            ax.text(j, i, int(Xd[i, j]), ha="center", va="center", color="white" if Xd[i, j] else "black")
    ax.set_xticks(range(3), ["intercept", "condition", "batch"]); ax.set_yticks([]); ax.grid(False)
    ax.set_title(f"{name}: rank {np.linalg.matrix_rank(Xd)}")
show(fig, "rank_designs")

# %% [markdown]
# **What you see.** When batch copies condition, two columns are identical and
# $\mathbf X^\top\mathbf X$ has a zero eigenvalue: it cannot be inverted and
# the two effects are not identifiable.
#
# ## 4. SVD and the best low-rank approximation
#
# (eqs. (16.6)-(16.8)):
#
# $$\mathbf{X} = \mathbf{U}\mathbf{D}\mathbf{V}^\top, \qquad \mathbf{X}_k = \sum_{j=1}^{k} d_j \mathbf{u}_j\mathbf{v}_j^\top, \qquad \|\mathbf{X}-\mathbf{X}_k\|_F^2 = \sum_{j>k} d_j^2$$
#
# where $\mathbf U$, $\mathbf V$ hold orthonormal sample and feature patterns,
# $d_j$ the singular values, $\mathbf X_k$ the best rank-$k$ approximation and
# $\|\cdot\|_F$ the root sum of squared entries.
#
# **What this cell does.** Builds a 60 x 40 matrix from 3 patterns plus noise,
# computes the SVD, checks the Eckart-Young identity for $k = 3$, and shows the
# original, the rank-3 reconstruction and the [residual](../../../glossary.md#residual). **Output:** numbers and a
# figure.

# %%
U0 = rng.normal(size=(60, 3)); V0 = rng.normal(size=(40, 3))
Xs = U0 @ np.diag([8, 5, 3]) @ V0.T / 3 + rng.normal(0, 0.5, (60, 40))
U, dvals, Vt = np.linalg.svd(Xs, full_matrices=False)
X3 = U[:, :3] @ np.diag(dvals[:3]) @ Vt[:3]
print(f"||X - X3||_F^2 = {np.sum((Xs - X3) ** 2):.3f};  sum of d_j^2 for j > 3 = {np.sum(dvals[3:] ** 2):.3f}")
fig, ax = plt.subplots(1, 4, figsize=(14, 3.2), gridspec_kw={"width_ratios": [1, 1, 1, 1.2]})
for a, M, t in [(ax[0], Xs, "X"), (ax[1], X3, "rank-3 approximation"), (ax[2], Xs - X3, "residual")]:
    a.imshow(M, aspect="auto", cmap="RdBu_r", vmin=-4, vmax=4); a.set_title(t); a.grid(False)
ax[3].bar(range(1, 16), dvals[:15], color=[COLORS["red"]] * 3 + [COLORS["grey"]] * 12)
ax[3].set_title("singular values"); ax[3].set_xlabel("j")
show(fig, "svd")

# %% [markdown]
# **What you see.** The identity holds exactly. Three singular values stand out;
# the rank-3 reconstruction keeps the structure and the residual is noise. This
# is the logic of PCA denoising and "keep the top $k$ PCs".
#
# ## 5. Pseudoinverse and conditioning
#
# (eqs. (16.9)-(16.10)):
#
# $$\mathbf{X}^{+} = \mathbf{V}\mathbf{D}^{-1}\mathbf{U}^\top, \qquad \kappa(\mathbf{X}) = \frac{d_1}{d_r}$$
#
# where $\mathbf X^+$ is the pseudoinverse (inverting only non-zero singular
# values) and $\kappa$ the condition number; $\kappa(\mathbf X^\top\mathbf X) =
# \kappa(\mathbf X)^2$.
#
# **What this cell does.** For two nearly collinear predictors, reports $\kappa$
# of $\mathbf X$ and of $\mathbf X^\top \mathbf X$, and shows how much the
# coefficients move when $y$ changes by a tiny amount.

# %%
x1 = rng.normal(0, 1, 100); x2 = x1 + rng.normal(0, 1e-3, 100)
Xc = np.column_stack([np.ones(100), x1, x2]); yv = 1 + x1 + rng.normal(0, 0.1, 100)
dx = np.linalg.svd(Xc, compute_uv=False)
b1 = np.linalg.pinv(Xc) @ yv; b2 = np.linalg.pinv(Xc) @ (yv + rng.normal(0, 0.01, 100))
print(f"kappa(X) = {dx[0] / dx[-1]:.0f};  kappa(X'X) = {(dx[0] / dx[-1]) ** 2:.2e}")
print(f"coefficients: {np.round(b1, 2)}  ->  after a 1% nudge to y: {np.round(b2, 2)}")

# %% [markdown]
# **What you see.** $\kappa$ in the thousands; the two collinear coefficients
# swing wildly after a tiny change in $y$ while their sum stays stable. Only the
# sum is identifiable.
#
# %% [markdown]
# **What this cell does.** Plots the two nearly identical predictors against
# each other, and the fitted coefficients before and after a 1% nudge to $y$.
# **Output:** a two-panel figure.

# %%
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.scatter(x1, x2, s=8, color=COLORS["blue"]); ax1.set_xlabel("x1"); ax1.set_ylabel("x2"); ax1.set_title("x2 is almost a copy of x1")
xp = np.arange(3)
ax2.bar(xp - 0.2, b1, 0.4, color=COLORS["blue"], label="original y"); ax2.bar(xp + 0.2, b2, 0.4, color=COLORS["red"], label="y nudged by 1%")
ax2.set_xticks(xp, ["intercept", "x1", "x2"]); ax2.axhline(0, color="black", lw=0.6); ax2.legend(fontsize=8); ax2.set_title("Coefficients jump; their sum does not")
show(fig, "conditioning")

# %% [markdown]
# **What you see.** With nearly collinear columns the individual coefficients
# of $x_1$ and $x_2$ swing wildly after a tiny change in $y$, while their sum
# (about 1) stays put: the data only determine the combination.
#
# ## 6. Quadratic forms: why ANOVA sums of squares are $\chi^2$
#
# (eq. (16.11)): for $\mathbf y \sim \mathcal N(\boldsymbol\mu, \sigma^2\mathbf I)$
# and a symmetric idempotent $\mathbf A$ of rank $r$,
#
# $$\frac{\mathbf{y}^\top\mathbf{A}\mathbf{y}}{\sigma^2} \sim \chi^2_{r}$$
#
# when $\mathbf A\boldsymbol\mu = \mathbf 0$ (the null). The residual projection
# $\mathbf I - \mathbf H$ has rank $n - p$, giving RSS $/\sigma^2 \sim \chi^2_{n-p}$.
#
# **What this cell does.** Simulates RSS/$\sigma^2$ for a regression with $n = 20$,
# $p = 3$ 20,000 times and overlays the $\chi^2_{17}$ density.

# %%
Xq = np.column_stack([np.ones(20), rng.normal(size=(20, 2))]); H = Xq @ np.linalg.inv(Xq.T @ Xq) @ Xq.T; A = np.eye(20) - H
rss = np.array([(e := rng.normal(0, 2, 20)) @ A @ e / 4 for _ in range(20_000)])
g = np.linspace(0, 45, 200)
fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.hist(rss, bins=70, density=True, color=COLORS["blue"], alpha=0.6, label="simulated RSS / sigma^2")
ax.plot(g, st.chi2.pdf(g, 17), color=COLORS["red"], lw=2, label="chi-square, 17 df")
ax.legend(); ax.set_title(f"rank of I - H = {np.linalg.matrix_rank(A)}")
show(fig, "quadratic_form")

# %% [markdown]
# **What you see.** The [histogram](../../../glossary.md#histogram) follows $\chi^2_{17}$: [degrees of freedom](../../../glossary.md#degrees-of-freedom) are
# ranks of projection matrices.
#
# # Problems
#
# ## Problem 1: The centring matrix
#
# **Your task.** Check that $\mathbf C\mathbf x$ subtracts the mean, and that
# $\mathbf C$ is idempotent ($\mathbf{CC} = \mathbf C$) with rank $n - 1$.
#
# **What you should see.** `True`, `True`, and a rank of $n - 1$.

# %%
with exercise():
    v = rng.normal(5, 1, n)
    print("C x equals x - mean:", np.allclose(C @ v, v - v.mean()))
    print("idempotent:", np.allclose(C @ C, ___), ";  rank:", np.linalg.matrix_rank(___))
## SOLUTION (uncomment to check)
# v = rng.normal(5, 1, n)
# print("C x equals x - mean:", np.allclose(C @ v, v - v.mean()))
# print("idempotent:", np.allclose(C @ C, C), ";  rank:", np.linalg.matrix_rank(C))

# %% [markdown]
# **Explanation.** Centring is a projection that removes one dimension (the
# mean), which is why the sample [variance](../../../glossary.md#variance) has $n - 1$ degrees of freedom.
#
# ## Problem 2: How much variance does rank 3 keep?
#
# **Your task.** From the singular values of section 4, compute the fraction of
# $\|\mathbf X\|_F^2$ kept by the first 3 components.
#
# **What you should see.** A single fraction between 0 and 1: the share of the total sum of squares held by the first three components (close to 1 when the matrix is nearly rank 3).

# %%
with exercise():
    kept = np.sum(dvals[:3] ** 2) / np.sum(___ ** 2)
    print(f"fraction kept by rank 3: {kept:.3f}")
## SOLUTION (uncomment to check)
# kept = np.sum(dvals[:3] ** 2) / np.sum(dvals ** 2)
# print(f"fraction kept by rank 3: {kept:.3f}")

# %% [markdown]
# **Explanation.** This is PCA's "percent variance explained" (Module 17).
#
# ## What to take away
#
# 1. Correlation is a cosine; regression is a projection.
# 2. Use the smaller of $\mathbf S$ and $\mathbf K$.
# 3. Rank deficiency = an unanswerable design.
# 4. SVD gives the best low-rank approximation (Eckart-Young).
# 5. Large condition numbers mean unstable coefficients.
# 6. Degrees of freedom are ranks of projections.
#
# **Next:** [Module 17](17_pca.ipynb).
