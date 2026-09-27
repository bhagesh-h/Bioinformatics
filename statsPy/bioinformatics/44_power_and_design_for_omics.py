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
# # Applied 44: Power and design for omics experiments
#
# **Curriculum link:** `stats.md` -> Topic 44, equations (44.1)-(44.3)
# ([Topic 44](../../../stats.md#topic-44-power-and-design-for-omics-experiments))
# **Core modules used:** 01 ([design effect](../../../glossary.md#design-effect)), 09 (power), 21 (pseudobulk), 40 (simulation)
#
# **Next:** [Applied 45 Longitudinal causal inference](45_longitudinal_causal.ipynb).
#
# **The question.** Given a fixed budget, how many donors, how many cells per
# donor, and how deep? The answer depends on the [estimand](../../../glossary.md#estimand).
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the [variance](../../../glossary.md#variance) of a [pseudobulk](../../../glossary.md#pseudobulk) mean, eq. (44.1) | evaluating a formula on a grid |
# | simulated [power](../../../glossary.md#power) over donors x cells | vectorised simulation; heatmaps |
# | cost and the budget line, eq. (44.2) | optimising along a constraint |
# | observing a rare cell type, eq. (44.3) | [binomial](../../../glossary.md#binomial-distribution) probabilities |
#
# **Where this fits.** Having analysed many assays, we return to design
# (Modules 01 and 09): how to spend a fixed budget on donors, cells and depth
# for the question you actually care about.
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

OUT = setup("44_power_and_design_for_omics")
rng = np.random.default_rng(44)

# %% [markdown]
# ## 1. Where the floor is
#
# With $n$ donors, $m$ cells per donor, donor-to-donor variance $\sigma_d^2$
# and per-cell noise $\sigma_c^2$ (eq. (44.1)):
#
# $$\operatorname{Var}(\bar Y) = \frac{\sigma_d^2}{n} + \frac{\sigma_c^2}{nm}$$
#
# Cells shrink only the second term; the floor $\sigma_d^2/n$ moves only with
# donors. How many cells it takes to reach the floor depends on $\sigma_c^2$,
# which is large for lowly expressed genes (a cell's count is a tiny, noisy
# sample). On the log scale, $\sigma_c^2 \approx 1/\lambda + \phi$ for a gene
# with $\lambda$ counts per cell and [dispersion](../../../glossary.md#dispersion) $\phi$.
#
# **What this cell does.** Plots eq. (44.1) against cells per donor for a
# highly expressed gene ($\lambda = 5$) and a lowly expressed one
# ($\lambda = 0.1$), with $\sigma_d^2 = 0.06$, $\phi = 0.3$ and 4, 8 or 16
# donors. **Output:** a two-panel figure.

# %%
sd2, phi = 0.06, 0.3
sc2 = lambda lam: 1 / lam + phi
var_mean = lambda n_, m_, lam: sd2 / n_ + sc2(lam) / (n_ * m_)          # (44.1)
m_grid = np.logspace(0, 4, 60)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for ax, lam, t in [(axs[0], 5.0, "highly expressed gene (5 counts/cell)"), (axs[1], 0.1, "lowly expressed gene (0.1 counts/cell)")]:
    for n_, col in [(4, "red"), (8, "orange"), (16, "blue")]:
        ax.plot(m_grid, var_mean(n_, m_grid, lam), color=COLORS[col], label=f"{n_} donors")
        ax.axhline(sd2 / n_, color=COLORS[col], ls=":", lw=0.8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("cells per donor m"); ax.set_title(t, fontsize=10)
axs[0].set_ylabel("Var of the group mean (44.1)"); axs[0].legend(fontsize=8)
show(fig, "variance_floor")

# %% [markdown]
# **What you see.** For the highly expressed gene, curves hit their floor
# (dotted) after a few dozen cells: beyond that only donors help. For the
# lowly expressed gene the floor is reached only after hundreds or thousands
# of cells, so cells still buy precision.
#
# ## 2. Simulated power over donors x cells
#
# **What this cell does.** Simulates two conditions with $n$ donors each and
# a true [log fold change](../../../glossary.md#fold-change-and-log-fold-change) of 0.3; each donor's pseudobulk mean has variance
# $\sigma_d^2 + \sigma_c^2/m$; tests with a two-sample [t-test](../../../glossary.md#t-test); repeats 2,000
# times per design. **Output:** power heatmaps for the two genes.

# %%
ns, ms = [3, 4, 6, 8, 12, 16], [10, 30, 100, 300, 1000, 3000]
def power(n_, m_, lam, delta=0.3, B=2000):
    sd_ = np.sqrt(sd2 + sc2(lam) / m_)
    a, b = rng.normal(0, sd_, (B, n_)), rng.normal(delta, sd_, (B, n_))
    return np.mean(st.ttest_ind(a, b, axis=1).pvalue < 0.05)
pw = {lam: np.array([[power(n_, m_, lam) for m_ in ms] for n_ in ns]) for lam in (5.0, 0.1)}
fig, axs = plt.subplots(1, 2, figsize=(11, 3.8))
for ax, lam in zip(axs, pw):
    im = ax.imshow(pw[lam], cmap="Blues", vmin=0, vmax=1, origin="lower")
    for i in range(len(ns)):
        for j in range(len(ms)):
            ax.text(j, i, f"{pw[lam][i, j]:.2f}", ha="center", va="center", fontsize=8, color="white" if pw[lam][i, j] > 0.6 else "black")
    ax.set_xticks(range(len(ms)), ms); ax.set_yticks(range(len(ns)), ns); ax.set_xlabel("cells per donor"); ax.set_ylabel("donors per group")
    ax.set_title(f"{'high' if lam > 1 else 'low'} expression ({lam} counts/cell)")
show(fig, "power_grid")

# %% [markdown]
# **What you see.** For the highly expressed gene, power rises going up
# (donors) and barely changes going right (cells). For the lowly expressed
# gene, going right also helps a lot. "Donors, not cells" is a good default
# but not a rule.
#
# ## 3. Cost: moving along the budget line
#
# Eq. (44.2): $\text{cost} = n(c_d + m\,c_c)$, where $c_d$ is the cost per
# donor (recruitment, sample prep, library) and $c_c$ the cost per cell
# (including its reads). For a fixed budget each choice of donors fixes the
# affordable cells per donor.
#
# **What this cell does.** With a budget of 60,000, $c_d = 1{,}500$ and
# $c_c = 1$ (both groups together), computes the cells per donor affordable
# for each total number of donors and the power for both genes. **Output:** a
# figure.

# %%
budget, cd, cc = 60000, 1500, 1.0
n_tot = np.arange(6, 40, 2); m_aff = (budget / n_tot - cd) / cc              # (44.2) solved for m
ok = m_aff >= 10
curves = {lam: [power(k // 2, m_, lam) for k, m_ in zip(n_tot[ok], m_aff[ok])] for lam in (5.0, 0.1)}
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for lam, col in [(5.0, "blue"), (0.1, "red")]:
    ax.plot(n_tot[ok], curves[lam], "o-", color=COLORS[col], label=f"{lam} counts/cell")
ax2 = ax.twiny(); ax2.yaxis.set_visible(False); ax2.set_xlim(ax.get_xlim()); ax2.set_xticks(n_tot[ok][::3], [f"{m_:.0f}" for m_ in m_aff[ok][::3]]); ax2.set_xlabel("cells per donor affordable")
ax.set_xlabel("total donors (both groups)"); ax.set_ylabel("power"); ax.legend(fontsize=8, loc="lower center")
show(fig, "budget")

# %% [markdown]
# **What you see.** The best split differs between the two genes: the highly
# expressed gene wants as many donors as the budget allows, while the lowly
# expressed one peaks earlier because each donor then needs more cells. Choose
# the primary estimand before the budget meeting.
#
# ## 4. Will a rare cell type be seen at all?
#
# For a cell type at frequency $q$, the chance it appears among $m$ cells
# (eq. (44.3)) is $1 - (1-q)^m$; for analysis you usually need at least, say,
# 10 cells, a binomial tail probability.
#
# **What this cell does.** Plots the probability of capturing at least 1 and
# at least 10 cells of a type at frequencies 0.1%, 0.5% and 1%. **Output:** a
# figure.

# %%
mm = np.logspace(1, 4.5, 80)
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for q, col in [(0.001, "red"), (0.005, "orange"), (0.01, "blue")]:
    ax.plot(mm, 1 - (1 - q) ** mm, color=COLORS[col], label=f"q = {q}: at least 1 cell (44.3)")
    ax.plot(mm, st.binom.sf(9, np.round(mm).astype(int), q), color=COLORS[col], ls="--", label=f"q = {q}: at least 10 cells")
ax.set_xscale("log"); ax.set_xlabel("cells sequenced per sample"); ax.set_ylabel("probability"); ax.legend(fontsize=7)
ax.set_title("Finding rare cell types needs cells, not donors")
show(fig, "rare_cell_type")

# %% [markdown]
# **What you see.** A 0.1% population needs about 3,000 cells for a 95%
# chance of one cell and far more for ten. Rare-type discovery is governed by
# cells per sample, the opposite of the DE question.
#
# # Problems
#
# ## Problem 1: Evaluate eq. (44.1)
#
# **Your task.** $\sigma_d^2 = 0.1$, $\sigma_c^2 = 10$, $n = 8$, $m = 100$.
# Compute both terms and the total.
#
# **What you should see.** 0.0125 + 0.0125 = 0.025.

# %%
with exercise():
    s_d2, s_c2, n1, m1 = 0.1, 10.0, 8, 100
    t1, t2 = s_d2 / n1, s_c2 / (n1 * ___)
    print(f"{t1:.4f} + {t2:.4f} = {t1 + t2:.4f}")
## SOLUTION (uncomment to check)
# s_d2, s_c2, n1, m1 = 0.1, 10.0, 8, 100
# t1, t2 = s_d2 / n1, s_c2 / (n1 * m1)
# print(f"{t1:.4f} + {t2:.4f} = {t1 + t2:.4f}")

# %% [markdown]
# **Explanation.** At $m = 100$ the cell term still equals the donor term;
# more cells would still help this (noisy) gene.
#
# ## Problem 2: The cost of a design
#
# **Your task.** 10 donors at 1,000 each, 2,000 cells per donor at 0.5 per
# cell. Compute the cost (eq. (44.2)).
#
# **What you should see.** 20,000.

# %%
with exercise():
    n2, c_d, m2, c_c = 10, 1000, 2000, 0.5
    print(f"cost = {n2 * (c_d + m2 * ___):,.0f}")
## SOLUTION (uncomment to check)
# n2, c_d, m2, c_c = 10, 1000, 2000, 0.5
# print(f"cost = {n2 * (c_d + m2 * c_c):,.0f}")

# %% [markdown]
# **Explanation.** Half the budget goes to donors and half to cells; moving
# money between them changes power differently for different questions.
#
# ## Problem 3: A rare population
#
# **Your task.** A cell type makes up 0.2% of cells. What is the chance of
# seeing at least one in 1,000 cells (eq. (44.3))?
#
# **What you should see.** 0.865.

# %%
with exercise():
    q3, m3 = 0.002, 1000
    print(f"P(observed) = {1 - (1 - q3) ** ___:.3f}")
## SOLUTION (uncomment to check)
# q3, m3 = 0.002, 1000
# print(f"P(observed) = {1 - (1 - q3) ** m3:.3f}")

# %% [markdown]
# **Explanation.** Even at 1,000 cells there is a 13% chance of missing the
# population entirely, and seeing enough cells to analyse needs many more.
#
# ## What to take away
#
# 1. Name the estimand first: DE, rare-type discovery and low-expression
#    genes want different designs.
# 2. Eq. (44.1): donors set the floor; cells matter until the floor is reached,
#    which takes longer for lowly expressed genes.
# 3. Optimise along the budget line, by simulation of the planned analysis.
# 4. Check (44.3) before counting on a rare population.
#
# **Next:** [Applied 45](45_longitudinal_causal.ipynb).
