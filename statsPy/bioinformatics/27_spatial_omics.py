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
# # Applied 27: Spatial transcriptomics and spatial omics
#
# **Curriculum link:** `stats.md` -> Topic 27, equations (27.1)-(27.5a)
# ([Topic 27](../../../stats.md#topic-27-spatial-transcriptomics-and-spatial-omics))
# **Core modules used:** 01 (replication), 07 ([permutation](../../../glossary.md#permutation-test)), 13 (offsets), 14 ([mixed models](../../../glossary.md#mixed-model))
#
# **Next:** [Applied 28b Survival biomarkers](28b_survival_biomarkers.ipynb).
#
# ## Dataset card
#
# | | |
# |---|---|
# | **Real analogue** | 10x Visium: thousands of spots per section, one section per patient |
# | **Assay** | spot x gene [UMI](../../../glossary.md#umi) counts plus (x, y) coordinates |
# | **Key threats** | spatial autocorrelation, varying spot depth, **spots are not patients** |
# | **Here** | 6 patients (3 per condition), a 30 x 30 spot grid each, a tumour domain |
#
# **The central trap.** A section has 900 spots but is one observation of one
# patient. Condition effects must be tested across patients.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | [Moran's I](../../../glossary.md#morans-i) and Geary's C, eq. (27.1)-(27.2) | a spatial weight matrix from coordinates |
# | permutation tests for spatial pattern | shuffling values over fixed locations |
# | spot-level versus patient-level testing ([pseudoreplication](../../../glossary.md#pseudoreplication)) | aggregating by section |
# | the total-UMI [offset](../../../glossary.md#offset), eq. (27.4) | [Poisson](../../../glossary.md#poisson-distribution) [GLM](../../../glossary.md#generalised-linear-model) |
# | neighbourhood choice | distance thresholds |
#
# **Where this fits.** Spatial data add coordinates: nearby spots are
# correlated (the dependence of Module 10, now in space), and the donor-level
# replication rule of Applied 21 applies to whole tissue sections.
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

OUT = setup("27_spatial_omics")
rng = np.random.default_rng(27)

# %% [markdown]
# ## 1. Simulating tissue sections
#
# **What this cell does.** For each patient: a 30 x 30 grid of spots; a round
# tumour domain placed slightly differently in each section; a total UMI per
# spot that varies randomly and with a thickness gradient across the section.
# Three genes: a **domain gene** (4-fold higher in tumour), a **random gene**
# (no pattern), and a **patient gene** that varies between patients but not
# with condition. **Output:** maps for one section.

# %%
side = 30; xy = np.array([(i, j) for i in range(side) for j in range(side)], float); nsp = len(xy)
def section(patient_eff=0.0):
    ctr = 15 + rng.normal(0, 2, 2); tumour = np.linalg.norm(xy - ctr, axis=1) < 9
    total = np.exp(np.log(2000) + 0.4 * rng.normal(size=nsp) + 0.6 * xy[:, 0] / side)
    lam = lambda base, eff: total * base * np.exp(eff) * rng.gamma(10, 1 / 10, nsp)
    genes = {"domain gene": rng.poisson(lam(1e-3, np.log(4) * tumour)), "random gene": rng.poisson(lam(1e-3, 0.0)),
             "patient gene": rng.poisson(lam(1e-3, patient_eff))}
    return tumour, total, genes
tum0, tot0, g0 = section()
def smap(ax, v, title):
    im = ax.imshow(v.reshape(side, side), cmap="viridis"); ax.set_title(title, fontsize=9); ax.set_xticks([]); ax.set_yticks([])
fig, axs = plt.subplots(1, 4, figsize=(12, 3.2))
smap(axs[0], tum0.astype(float), "tumour domain (truth)"); smap(axs[1], tot0, "total UMI per spot")
smap(axs[2], g0["domain gene"] / tot0, "domain gene / total"); smap(axs[3], g0["random gene"] / tot0, "random gene / total")
show(fig, "section_maps")

# %% [markdown]
# **What you see.** The domain gene (divided by total UMI) outlines the
# tumour; the random gene is speckled. Total UMI has its own gradient, which is
# why raw counts must be scaled (section 5).
#
# ## 2. Spatial autocorrelation: Moran's I and Geary's C
#
# With spatial weights $w_{ij}$ (here 1 for spots within distance 1.5, i.e.
# the 8 surrounding spots, else 0) and $W = \sum_{i\ne j}w_{ij}$ (eq. (27.1)):
#
# $$I = \frac{n}{W}\cdot\frac{\sum_i\sum_j w_{ij}(x_i-\bar x)(x_j-\bar x)}{\sum_i(x_i-\bar x)^2},\qquad \mathbb E_0[I] = -\frac{1}{n-1}$$
#
# where $x_i$ is the value at spot $i$ and $n$ the number of spots; $I$ is a
# spatially weighted [correlation](../../../glossary.md#correlation). Geary's C (eq. (27.2)),
# $C = \frac{(n-1)\sum_i\sum_j w_{ij}(x_i-x_j)^2}{2W\sum_i(x_i-\bar x)^2}$, is 1
# under no pattern and below 1 when neighbours are similar.
#
# **What this cell does.** Builds the weight matrix and computes both
# statistics for the two genes. **Output:** a table.

# %%
dist = np.sqrt(((xy[:, None, :] - xy[None, :, :]) ** 2).sum(2))
def weights(r):
    return ((dist <= r) & (dist > 0)).astype(float)
Wm = weights(1.5)
def moran(x, W):
    d = x - x.mean(); return len(x) / W.sum() * (d @ W @ d) / (d @ d)          # (27.1)
def geary(x, W):
    d = x - x.mean(); diff2 = (x[:, None] - x[None, :]) ** 2
    return (len(x) - 1) * np.sum(W * diff2) / (2 * W.sum() * (d @ d))           # (27.2)
expr = {k: np.log1p(v / tot0 * 1e4) for k, v in g0.items() if k != "patient gene"}
show_table(pd.DataFrame({k: {"Moran's I": moran(v, Wm), "Geary's C": geary(v, Wm)} for k, v in expr.items()}).T)
print(f"expected I under no pattern: {-1 / (nsp - 1):.5f}")

# %% [markdown]
# **What you see.** The domain gene has a clearly positive $I$ and $C$ below 1;
# the random gene sits near the null values ($I \approx -0.001$, $C \approx 1$).
#
# %% [markdown]
# **What this cell does.** Draws a Moran [scatter plot](../../../glossary.md#scatter-plot) for each gene: each
# spot's standardised value against the average of its neighbours. The slope
# of this cloud is essentially Moran's I. **Output:** a two-panel figure.

# %%
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for ax, (k, v) in zip(axs, expr.items()):
    z = (v - v.mean()) / v.std(); lag = Wm @ z / Wm.sum(1)
    ax.scatter(z, lag, s=4, color=COLORS["blue"], alpha=0.5)
    b = np.polyfit(z, lag, 1)[0]; xs = np.array([z.min(), z.max()]); ax.plot(xs, b * xs, color=COLORS["red"])
    ax.set_title(f"{k}: slope {b:.2f}"); ax.set_xlabel("spot value (standardised)")
axs[0].set_ylabel("mean of neighbours")
show(fig, "moran_scatter")

# %% [markdown]
# **What you see.** For the domain gene, high spots sit next to high spots (a
# clear upward slope); for the random gene the neighbours' average does not
# depend on the spot's own value (slope near 0).
#
# ## 3. Is the pattern real? A permutation test
#
# The normal approximation for $I$ is poor on irregular tissue, so shuffle the
# values over the fixed spot locations: this keeps the geometry and the value
# distribution and destroys only the spatial arrangement.
#
# **What this cell does.** 999 permutations per gene; plots the null
# distributions with the observed values. **Output:** a figure.

# %%
fig, axs = plt.subplots(1, 2, figsize=(10, 3.4))
for ax, (k, v) in zip(axs, expr.items()):
    null = np.array([moran(rng.permutation(v), Wm) for _ in range(999)]); obs = moran(v, Wm)
    p_ = (1 + np.sum(null >= obs)) / 1000
    ax.hist(null, 30, color=COLORS["grey"]); ax.axvline(obs, color=COLORS["red"], lw=2)
    ax.set_title(f"{k}: I = {obs:.3f}, permutation p = {p_:.3f}"); ax.set_xlabel("Moran's I")
axs[0].set_ylabel("permutations")
show(fig, "moran_permutation")

# %% [markdown]
# **What you see.** The domain gene's $I$ lies far beyond every permuted value;
# the random gene's sits inside the null distribution.
#
# ## 4. The trap: testing a condition across spots
#
# **What this cell does.** 200 simulated studies of 3 control and 3 treated
# patients with **no** condition effect, but with patient-to-patient variation
# (SD 0.4 on the log scale) in the "patient gene". Each study is tested two
# ways: a [t-test](../../../glossary.md#t-test) on all 5,400 spots (spots as replicates) and a t-test on the
# 6 section means (patients as replicates). **Output:** a figure of the false
# positive rates.

# %%
def one_study():
    vals, means, cond_ = [], [], []
    for pt_ in range(6):
        _, tot, g = section(patient_eff=rng.normal(0, 0.4)); v = np.log1p(g["patient gene"] / tot * 1e4)
        vals.append(v); means.append(v.mean()); cond_.append(pt_ >= 3)
    cond_ = np.array(cond_)
    spot_p = st.ttest_ind(np.concatenate([vals[k] for k in range(6) if cond_[k]]), np.concatenate([vals[k] for k in range(6) if not cond_[k]])).pvalue
    pat_p = st.ttest_ind(np.array(means)[cond_], np.array(means)[~cond_]).pvalue
    return spot_p, pat_p
pp = np.array([one_study() for _ in range(200)])
fpr = {"spots as replicates\n(5,400 spots)": np.mean(pp[:, 0] < 0.05), "patients as replicates\n(6 section means)": np.mean(pp[:, 1] < 0.05)}
fig, ax = plt.subplots(figsize=(6.5, 3.4))
ax.bar(list(fpr), list(fpr.values()), color=[COLORS["red"], COLORS["blue"]]); ax.axhline(0.05, ls="--", color="black")
ax.set_ylabel("false positive rate (no condition effect)"); ax.set_ylim(0, 1); ax.set_title("A section is one observation of one patient")
show(fig, "spot_vs_patient")

# %% [markdown]
# **What you see.** Treating spots as replicates declares a condition effect
# in most studies, because patient differences are mistaken for condition
# differences. With patients as the unit the rate is about 5%. Aggregate to the
# section ([pseudobulk](../../../glossary.md#pseudobulk), Applied 21) or use a mixed model with patient as a random
# effect.
#
# ## 5. Counts stay counts: the total-UMI offset
#
# Eq. (27.4): $\log\mathbb E[Y_{gs}] = \log(\text{total}_s) + f_g(\text{location}_s)$,
# where $Y_{gs}$ is gene $g$'s count in spot $s$ and $f_g$ its spatial pattern
# (here: a tumour/stroma indicator). Without the offset, spots with more total
# UMI look like higher expression.
#
# **What this cell does.** Fits a Poisson GLM of the domain gene (and the
# random gene) on the tumour indicator and on the $x$ coordinate, with and
# without the offset. The true tumour effect is $\log 4 = 1.39$; the random gene
# has no $x$ trend. **Output:** a table.

# %%
Xg = sm.add_constant(np.column_stack([tum0, xy[:, 0] / side]).astype(float))
rows = {}
for k in ["domain gene", "random gene"]:
    for lab, off in [("no offset", None), ("offset log(total)", np.log(tot0))]:
        f = sm.GLM(g0[k], Xg, family=sm.families.Poisson(), offset=off).fit(scale="X2")
        rows[f"{k}, {lab}"] = {"tumour effect": f.params[1], "x trend": f.params[2]}
show_table(pd.DataFrame(rows).T)

# %% [markdown]
# **What you see.** Without the offset both genes show a spurious $x$ trend
# (about 0.6, the thickness gradient in total UMI). With the offset the trend
# disappears and the tumour effect is close to 1.39.
#
# %% [markdown]
# **What this cell does.** Plots the random gene's raw count against each
# spot's total UMI, and its count divided by the total against the total.
# **Output:** a two-panel figure.

# %%
yr = g0["random gene"]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 3.6))
ax1.scatter(tot0, yr, s=4, color=COLORS["grey"]); ax1.set_xlabel("total UMI per spot"); ax1.set_ylabel("raw count"); ax1.set_title("Raw counts follow depth")
ax2.scatter(tot0, yr / tot0 * 1e3, s=4, color=COLORS["blue"]); ax2.set_xlabel("total UMI per spot"); ax2.set_ylabel("count per 1,000 UMI")
ax2.set_title("Scaled by depth: flat")
show(fig, "counts_vs_total")

# %% [markdown]
# **What you see.** A gene with no biology still rises with depth in raw
# counts, so anything correlated with depth (here the x gradient) looks like
# an effect. With the total as an offset the model compares like with like.
#
# ## 6. The neighbourhood graph is a choice
#
# **What this cell does.** Recomputes Moran's I of the domain gene for
# neighbourhood radii from 1 (4 neighbours) to 5 spots. **Output:** a figure.

# %%
radii = [1.0, 1.5, 2.0, 3.0, 4.0, 5.0]
Is = [moran(expr["domain gene"], weights(r)) for r in radii]
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(radii, Is, "o-", color=COLORS["blue"]); ax.set_xlabel("neighbourhood radius (spot spacings)"); ax.set_ylabel("Moran's I")
ax.set_title("The same gene, different graphs, different I")
show(fig, "neighbourhood")

# %% [markdown]
# **What you see.** $I$ changes with the graph: small radii pick up
# spot-to-spot noise, large radii average across the domain boundary. Choose
# the graph before looking at results and report its sensitivity.
#
# # Problems
#
# ## Problem 1: The null value of Moran's I
#
# **Your task.** Compute $\mathbb E_0[I] = -1/(n-1)$ for $n = 900$ and
# $n = 10$.
#
# **What you should see.** $-0.00111$ and $-0.111$: not 0, which matters for
# small $n$.

# %%
with exercise():
    for n1 in (900, 10):
        print(f"n = {n1}: E0[I] = {-1 / (n1 - ___):.5f}")
## SOLUTION (uncomment to check)
# for n1 in (900, 10):
#     print(f"n = {n1}: E0[I] = {-1 / (n1 - 1):.5f}")

# %% [markdown]
# **Explanation.** Compare observed $I$ with this value (or with the
# permutation distribution), not with 0.
#
# ## Problem 2: Moran's I by hand
#
# **Your task.** Four spots in a line have values 1, 2, 3, 4; neighbours are
# adjacent spots ($w = 1$ both ways). Compute $I$ with eq. (27.1) and check
# with `moran`.
#
# **What you should see.** $I = 0.333$.

# %%
with exercise():
    x2 = np.array([1.0, 2, 3, 4]); W2 = np.zeros((4, 4))
    for i in range(3):
        W2[i, i + 1] = W2[i + 1, i] = 1
    d2 = x2 - x2.mean()
    I2 = len(x2) / W2.sum() * (d2 @ W2 @ d2) / (d2 @ ___)
    check(I2, moran(x2, W2), what="Moran's I")
## SOLUTION (uncomment to check)
# x2 = np.array([1.0, 2, 3, 4]); W2 = np.zeros((4, 4))
# for i in range(3):
#     W2[i, i + 1] = W2[i + 1, i] = 1
# d2 = x2 - x2.mean()
# I2 = len(x2) / W2.sum() * (d2 @ W2 @ d2) / (d2 @ d2)
# check(I2, moran(x2, W2), what="Moran's I")

# %% [markdown]
# **Explanation.** $n/W = 4/6$, cross-products 2.5, squared deviations 5: a
# smooth gradient gives positive autocorrelation.
#
# ## Problem 3: What is n?
#
# **Your task.** A study has 3 control and 3 treated patients, one section
# each with 900 spots. How many [degrees of freedom](../../../glossary.md#degrees-of-freedom) does the patient-level
# two-sample t-test have, compared with a spot-level test?
#
# **What you should see.** 4 versus 5,398.

# %%
with exercise():
    patients, spots = 6, 900
    print(f"patient level: df = {patients - ___};  spot level: df = {patients * spots - 2}")
## SOLUTION (uncomment to check)
# patients, spots = 6, 900
# print(f"patient level: df = {patients - 2};  spot level: df = {patients * spots - 2}")

# %% [markdown]
# **Explanation.** The spot-level test claims a thousand times more
# information than the study has about the condition.
#
# ## What to take away
#
# 1. Measure spatial pattern with Moran's I or Geary's C against the correct
#    null, assessed by permutation.
# 2. Condition effects are tested across patients, not spots.
# 3. Keep counts as counts with a total-UMI offset.
# 4. The neighbourhood graph and [deconvolution](../../../glossary.md#deconvolution) are choices with uncertainty:
#    report sensitivity.
#
# **Next:** [Applied 28b](28b_survival_biomarkers.ipynb).
