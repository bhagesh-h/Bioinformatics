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
# # Module 10: Correlation and dependence
#
# **Curriculum link:** `stats.md` -> Topic 10, equations (10.1)-(10.10)
# ([Topic 10](../../../stats.md#topic-10-correlation-and-dependence))
# **Assumes:** `F6`, `05`, `08`.
#
# **Next:** [Module 11 Linear models](11_linear_models.ipynb).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | Pearson [correlation](../../../glossary.md#correlation) measures straight lines only, eqs. (10.1)-(10.2) | `np.corrcoef` |
# | Fisher's z interval for $r$, eq. (10.3); [rank correlation](../../../glossary.md#rank-correlation), eq. (10.4) | `np.arctanh` |
# | [partial correlation](../../../glossary.md#precision-matrix-and-partial-correlation) and the precision matrix, eqs. (10.5)-(10.6) | `np.linalg.inv` |
# | repeated measures and Simpson's paradox, eq. (10.7) | |
# | correlation is not agreement: Bland-Altman and Lin's CCC, eqs. (10.8)-(10.9) | |
# | shrinking a correlation matrix, eq. (10.10) | |
#
# **Where this fits.** So far we compared groups; here we measure association
# between continuous variables: [covariance](../../../glossary.md#covariance), correlation, rank and partial
# correlation, and why correlation is not causation. Module 11 describes the
# association with an equation: regression.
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
import statsmodels.formula.api as smf

OUT = setup("10_correlation_and_dependence")
rng = np.random.default_rng(10)

# %% [markdown]
# ## 1. What Pearson detects
#
# (eqs. (10.1)-(10.2)):
#
# $$\rho = \frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}, \qquad r = \frac{\sum_i (x_i-\bar x)(y_i - \bar y)}{\sqrt{\sum_i (x_i - \bar x)^2}\sqrt{\sum_i (y_i-\bar y)^2}}$$
#
# where $\rho$ is the population correlation, $r$ its estimate, and the numerator
# is large when $x$ and $y$ are above their means together.
#
# **What this cell does.** Builds four relationships (linear, noisy linear,
# U-shaped, and a single [outlier](../../../glossary.md#outlier)) and computes Pearson and Spearman correlations.
# **Output:** a four-panel figure.

# %%
x = rng.uniform(-2, 2, 200)
sets = {"linear": 2 * x + rng.normal(0, 0.5, 200), "noisy linear": x + rng.normal(0, 2, 200),
        "U-shaped": x ** 2 + rng.normal(0, 0.3, 200)}
x_o = rng.normal(0, 1, 30); y_o = rng.normal(0, 1, 30); x_o[0], y_o[0] = 8, 8
fig, ax = plt.subplots(1, 4, figsize=(14, 3.2))
for a, (name, y) in zip(ax, sets.items()):
    a.scatter(x, y, s=6, color=COLORS["blue"])
    a.set_title(f"{name}\nPearson {np.corrcoef(x, y)[0, 1]:.2f}, Spearman {st.spearmanr(x, y)[0]:.2f}")
ax[3].scatter(x_o, y_o, s=10, color=COLORS["red"])
ax[3].set_title(f"one outlier\nPearson {np.corrcoef(x_o, y_o)[0, 1]:.2f}, Spearman {st.spearmanr(x_o, y_o)[0]:.2f}")
show(fig, "pearson_limits")

# %% [markdown]
# **What you see.** A perfect U-shape gives $r \approx 0$: zero correlation does
# not mean [independence](../../../glossary.md#independence-of-observations). A single outlier creates a large Pearson $r$ from noise;
# Spearman (Pearson on ranks) resists it. Always plot.
#
# ## 2. A confidence interval for $r$
#
# The [sampling distribution](../../../glossary.md#sampling-distribution) of $r$ is [skewed](../../../glossary.md#skewness) near $\pm 1$; Fisher's transform
# fixes that (eq. (10.3)):
#
# $$z = \operatorname{artanh}(r) = \tfrac{1}{2}\ln\frac{1+r}{1-r}, \qquad z \ \dot\sim\ \mathcal{N}\!\left(\operatorname{artanh}(\rho), \frac{1}{n-3}\right)$$
#
# Build the interval on the $z$ scale and transform back with tanh.
#
# **What this cell does.** Computes a 95% CI for $r$ from 20 points with true
# $\rho = 0.8$, and checks the coverage over 5,000 repeats. **Output:** the CI and
# coverage.

# %%
def fisher_ci(r, n):
    z, se = np.arctanh(r), 1 / np.sqrt(n - 3)
    return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
cov = np.array([[1, 0.8], [0.8, 1]])
xy = rng.multivariate_normal([0, 0], cov, 20); r = np.corrcoef(xy.T)[0, 1]
print(f"r = {r:.3f}, 95% CI {fisher_ci(r, 20)}")
hits = 0
for _ in range(5000):
    xy = rng.multivariate_normal([0, 0], cov, 20); lo, hi = fisher_ci(np.corrcoef(xy.T)[0, 1], 20); hits += lo <= 0.8 <= hi
print(f"coverage over 5000 repeats: {hits / 5000:.3f}")

# %% [markdown]
# **What you see.** The interval is asymmetric (it cannot pass 1) and covers the
# truth 95% of the time. With $n = 20$ an observed $r = 0.8$ is compatible with
# anything from about 0.55 to 0.92.
#
# %% [markdown]
# **What this cell does.** Draws 40 new samples of 20 pairs (true $r = 0.8$)
# and their Fisher-$z$ 95% intervals; intervals that miss the truth are red.
# **Output:** a figure.

# %%
fig, ax = plt.subplots(figsize=(7, 3.4))
for k in range(40):
    xy_ = rng.multivariate_normal([0, 0], cov, 20); r_ = np.corrcoef(xy_.T)[0, 1]; lo_, hi_ = fisher_ci(r_, 20)
    col = COLORS["blue"] if lo_ <= 0.8 <= hi_ else COLORS["red"]
    ax.plot([k, k], [lo_, hi_], color=col); ax.plot(k, r_, "o", color=col, ms=3)
ax.axhline(0.8, ls="--", color="black"); ax.set_xlabel("repeat"); ax.set_ylabel("r and 95% CI"); ax.set_title("Asymmetric intervals, about 95% coverage")
show(fig, "r_intervals")

# %% [markdown]
# **What you see.** The intervals are longer below $r$ than above it, because
# $r$ cannot exceed 1; about 1 in 20 misses 0.8. The Fisher $z$ transform is
# what makes them come out right.
#
# ## 3. Partial correlation: direct or indirect?
#
# (eqs. (10.5)-(10.6)):
#
# $$r_{XY\cdot Z} = \frac{r_{XY} - r_{XZ}r_{YZ}}{\sqrt{(1-r_{XZ}^2)(1-r_{YZ}^2)}}, \qquad r_{ij \cdot \text{rest}} = \frac{-\Omega_{ij}}{\sqrt{\Omega_{ii}\Omega_{jj}}}$$
#
# where $r_{XY\cdot Z}$ is the correlation of $X$ and $Y$ after removing $Z$, and
# $\boldsymbol\Omega$ the inverse of the correlation matrix (the precision matrix);
# a zero in $\boldsymbol\Omega$ means "no direct link".
#
# **What this cell does.** A regulator $Z$ drives genes $X$ and $Y$, which do not
# affect each other. Computes the marginal and partial correlations both ways and
# shows the correlation and precision matrices. **Output:** a table and a figure.

# %%
Z = rng.normal(0, 1, 500); X = Z + rng.normal(0, 0.6, 500); Y = Z + rng.normal(0, 0.6, 500)
R = np.corrcoef([X, Y, Z]); Om = np.linalg.inv(R)
r_xy_z = (R[0, 1] - R[0, 2] * R[1, 2]) / np.sqrt((1 - R[0, 2] ** 2) * (1 - R[1, 2] ** 2))
show_table(pd.DataFrame({"quantity": ["marginal r(X, Y)", "partial r(X, Y | Z), eq. (10.5)", "from precision matrix, eq. (10.6)"],
                         "value": [R[0, 1], r_xy_z, -Om[0, 1] / np.sqrt(Om[0, 0] * Om[1, 1])]}))
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
for a, M, t in [(ax[0], R, "correlation matrix"), (ax[1], -Om / np.sqrt(np.outer(np.diag(Om), np.diag(Om))), "partial correlations")]:
    np.fill_diagonal(M := M.copy(), 1); a.imshow(M, vmin=-1, vmax=1, cmap="coolwarm"); a.grid(False)
    for i in range(3):
        for j in range(3):
            a.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center")
    a.set_xticks(range(3), list("XYZ")); a.set_yticks(range(3), list("XYZ")); a.set_title(t)
show(fig, "partial_correlation")

# %% [markdown]
# **What you see.** $X$ and $Y$ correlate strongly (about 0.73) only because of
# $Z$; given $Z$ their partial correlation is about 0. This is the basis of
# [Gaussian](../../../glossary.md#normal-distribution) graphical models for networks (Topic 30).
#
# ## 4. Repeated measures: Simpson's paradox
#
# Pooling several measurements per subject mixes between-subject and
# within-subject associations. The repeated-measures correlation uses only
# within-subject variation (eq. (10.7)):
#
# $$r_{rm} = \operatorname{sign}(\hat\beta)\sqrt{\frac{SS_{\text{model}}}{SS_{\text{model}} + SS_{\text{error}}}} \quad \text{from } y \sim x + \text{factor(subject)}$$
#
# where $\hat\beta$ is the common within-subject slope and the sums of squares
# come from that model.
#
# **What this cell does.** 8 subjects, 10 measurements each; within each subject
# $y$ falls with $x$, but subjects with high $x$ have high $y$. Computes the
# pooled $r$ and $r_{rm}$. **Output:** a figure.

# %%
parts = []
for s in range(8):
    xs = rng.normal(s, 0.5, 10); parts.append(pd.DataFrame({"subject": s, "x": xs, "y": 2 * s - 0.8 * (xs - s) + rng.normal(0, 0.3, 10)}))
rm = pd.concat(parts)
f = smf.ols("y ~ x + C(subject)", rm).fit(); f0 = smf.ols("y ~ C(subject)", rm).fit()
ss_model = f0.ssr - f.ssr
r_rm = np.sign(f.params["x"]) * np.sqrt(ss_model / (ss_model + f.ssr))
fig, ax = plt.subplots()
ax.scatter(rm.x, rm.y, c=rm.subject, cmap="tab10", s=15)
ax.set_title(f"pooled r = {np.corrcoef(rm.x, rm.y)[0, 1]:.2f};  repeated-measures r = {r_rm:.2f}")
ax.set_xlabel("x"); ax.set_ylabel("y")
show(fig, "repeated_measures")

# %% [markdown]
# **What you see.** Pooled: strongly positive. Within subjects: strongly
# negative. Which is right depends on the question (between people, or within a
# person over time); pooling answers neither.
#
# ## 5. Correlation is not agreement
#
# (eqs. (10.8)-(10.9)):
#
# $$\mathrm{LoA} = \bar d \pm 1.96\, s_d, \qquad \rho_c = \frac{2\sigma_{XY}}{\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2}$$
#
# where $d_i = y_{1i} - y_{2i}$ are differences between two assays, LoA the limits
# of agreement and $\rho_c$ Lin's concordance correlation, which penalises
# systematic [offsets](../../../glossary.md#offset).
#
# **What this cell does.** Assay 2 reads 30% higher than assay 1 plus noise.
# Computes $r$, $\rho_c$ and the Bland-Altman plot. **Output:** a figure.

# %%
truth = rng.uniform(5, 15, 80); a1 = truth + rng.normal(0, 0.4, 80); a2 = 1.3 * truth + rng.normal(0, 0.4, 80)
d = a2 - a1; ccc = 2 * np.cov(a1, a2)[0, 1] / (a1.var(ddof=1) + a2.var(ddof=1) + (a1.mean() - a2.mean()) ** 2)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
ax[0].scatter(a1, a2, s=12, color=COLORS["blue"]); ax[0].plot([4, 20], [4, 20], color="black", ls="--", label="identity")
ax[0].set_xlabel("assay 1"); ax[0].set_ylabel("assay 2"); ax[0].legend(); ax[0].set_title(f"r = {np.corrcoef(a1, a2)[0, 1]:.3f}, Lin's CCC = {ccc:.2f}")
ax[1].scatter((a1 + a2) / 2, d, s=12, color=COLORS["purple"])
for v, ls in [(d.mean(), "-"), (d.mean() + 1.96 * d.std(ddof=1), "--"), (d.mean() - 1.96 * d.std(ddof=1), "--")]:
    ax[1].axhline(v, color=COLORS["grey"], ls=ls)
ax[1].axhline(0, color="black"); ax[1].set_xlabel("mean of the two assays"); ax[1].set_ylabel("assay 2 - assay 1")
ax[1].set_title("Bland-Altman: the difference grows with the level")
show(fig, "agreement")

# %% [markdown]
# **What you see.** $r \approx 0.99$ yet the assays disagree by 30%: Lin's CCC
# is much lower, and the Bland-Altman plot shows a proportional [bias](../../../glossary.md#bias).
#
# ## 6. Shrinking a correlation matrix
#
# With more features than samples the sample correlation matrix is noisy and
# singular. Shrink it toward a simple target (eq. (10.10)):
#
# $$\hat{\boldsymbol\Sigma}_{\text{shrunk}} = (1-\lambda)\mathbf{S} + \lambda \mathbf{T}$$
#
# where $\mathbf S$ is the sample matrix, $\mathbf T$ a target (here the identity)
# and $\lambda \in [0,1]$ the [shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes) intensity.
#
# **What this cell does.** 50 truly independent genes, 10 samples: plots the
# distribution of sample correlations and the smallest [eigenvalue](../../../glossary.md#eigenvalue-and-singular-value) before and
# after shrinkage with $\lambda = 0.5$.

# %%
Xg = rng.normal(0, 1, (10, 50)); S = np.corrcoef(Xg.T); off = S[np.triu_indices(50, 1)]
Ssh = 0.5 * S + 0.5 * np.eye(50)
print(f"smallest eigenvalue: sample {np.linalg.eigvalsh(S).min():.2e}, shrunk {np.linalg.eigvalsh(Ssh).min():.2f}")
fig, ax = plt.subplots(figsize=(6.5, 3.3))
ax.hist(off, bins=40, color=COLORS["grey"], alpha=0.7, label="sample (truth is 0)")
ax.hist(0.5 * off, bins=40, color=COLORS["blue"], alpha=0.6, label="shrunk, lambda = 0.5")
ax.set_xlabel("correlation between two independent genes (n = 10)"); ax.legend()
ax.set_title("With 10 samples, |r| > 0.6 happens by chance")
show(fig, "shrinkage")

# %% [markdown]
# **What you see.** Among 1,225 truly independent pairs many have $|r| > 0.6$
# with 10 samples. The sample matrix is singular (eigenvalue 0); the shrunk one is
# invertible, which network methods need.
#
# # Problems
#
# ## Problem 1: Is r = 0.6 with n = 10 convincing?
#
# **Your task.** Compute the Fisher-z 95% CI for $r = 0.6$ with $n = 10$ and with
# $n = 100$.
#
# **What you should see.** About (-0.04, 0.89) for $n = 10$: compatible with no
# correlation at all.

# %%
with exercise():
    for n in [10, 100]:
        print(f"n = {n}: 95% CI {np.round(fisher_ci(0.6, ___), 2)}")
## SOLUTION (uncomment to check)
# for n in [10, 100]:
#     print(f"n = {n}: 95% CI {np.round(fisher_ci(0.6, n), 2)}")

# %% [markdown]
# **Explanation.** Correlations from small samples are very imprecise; report the
# interval.
#
# ## Problem 2: Remove the confounder
#
# **Your task.** Using `X`, `Y`, `Z` from section 3, regress `X` on `Z` and `Y`
# on `Z`, correlate the [residuals](../../../glossary.md#residual), and check it equals the partial correlation.
#
# **Hint.** Residuals of a straight-line fit: `X - np.polyval(np.polyfit(Z, X, 1), Z)`.
#
# **What you should see.** Two identical numbers: the correlation of the residuals equals the partial correlation.

# %%
with exercise():
    rx = X - np.polyval(np.polyfit(Z, X, 1), Z)
    ry = Y - np.polyval(np.polyfit(Z, ___, 1), Z)
    print(f"correlation of residuals {np.corrcoef(rx, ry)[0, 1]:.4f};  partial r {r_xy_z:.4f}")
## SOLUTION (uncomment to check)
# rx = X - np.polyval(np.polyfit(Z, X, 1), Z)
# ry = Y - np.polyval(np.polyfit(Z, Y, 1), Z)
# print(f"correlation of residuals {np.corrcoef(rx, ry)[0, 1]:.4f};  partial r {r_xy_z:.4f}")

# %% [markdown]
# **Explanation.** A partial correlation is the correlation of what is left after
# removing $Z$ from both: the same "holding fixed" idea as regression (F6).
#
# ## What to take away
#
# 1. $r$ measures straight-line association only; plot, and use Spearman against
#    outliers.
# 2. Use Fisher's z for intervals; small-$n$ correlations are imprecise.
# 3. Partial correlation separates direct from indirect links.
# 4. Do not pool repeated measures; do not use $r$ for agreement.
# 5. Shrink correlation matrices when features outnumber samples.
#
# **Next:** [Module 11](11_linear_models.ipynb).
