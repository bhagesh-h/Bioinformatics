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
# # Module 01: Statistical thinking: units, estimands, and pseudoreplication
#
# **Curriculum link:** `stats.md` -> Topic 1, equations (1.1)-(1.9)
# ([Topic 1](../../../stats.md#topic-1-statistical-thinking-for-biological-experiments))
# **Assumes:** `00`, `F1`-`F6`.
#
# **Next:** [Module 02 Data structures and scales](02_data_structures_and_scales.ipynb).
#
# ## Why this module exists
#
# Every other module assumes you know what $n$ is. This one shows by simulation
# that getting it wrong turns a 5% false-positive rate into 60% or more. If you
# take one module seriously, make it this one.
#
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the two-level model $Y_{ij} = \mu + b_i + e_{ij}$ and eq. (1.5) | writing a simulation function |
# | the floor $\sigma_b^2/n$ that more cells cannot beat, eq. (1.6) | summarising by group (`groupby`) |
# | [ICC](../../../glossary.md#intraclass-correlation), [design effect](../../../glossary.md#design-effect), effective $n$, eqs. (1.7)-(1.9) | |
# | naive per-cell tests vs [pseudobulk](../../../glossary.md#pseudobulk) | |
# | the [estimand](../../../glossary.md#estimand) and why [randomisation](../../../glossary.md#randomisation) identifies it, eqs. (1.1)-(1.3) | |
# | designs that cannot answer the question (confounded batch) | matrix rank |
#
# **Where this fits.** Before any analysis, the design decides what can be
# learned: the [unit of replication](../../../glossary.md#unit-of-replication), the estimand, randomisation and
# [pseudoreplication](../../../glossary.md#pseudoreplication). Modules 02-19 are about analysis; this module explains
# why some designs cannot be rescued by any analysis.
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

OUT = setup("01_study_design_and_estimands")
rng = np.random.default_rng(101)

# %% [markdown]
# ## 1. The two-level model behind almost every experiment
#
# Donor (mouse, patient) $i$ has its own true level, and each measurement $j$ of
# it (a cell, a read, a technical replicate) adds noise (eq. (1.4)):
#
# $$Y_{ij} = \mu + b_i + e_{ij}, \qquad b_i \sim (0, \sigma_b^2), \quad e_{ij} \sim (0, \sigma_e^2)$$
#
# where $\mu$ is the population mean, $b_i$ donor $i$'s deviation (biological
# variation, SD $\sigma_b$), and $e_{ij}$ the measurement noise (technical
# variation, SD $\sigma_e$); "$\sim (0, \sigma^2)$" means "random with mean 0 and
# [variance](../../../glossary.md#variance) $\sigma^2$".
#
# **What this cell does.** Defines a function that simulates $n$ donors x $m$
# measurements, runs it for 5 donors x 200 cells, and summarises each donor.
# **Output:** a per-donor table and a figure of all 1,000 cells.
#
# **New code.**
#
# | Python | R | Meaning |
# |---|---|---|
# | `donor[:, None] + noise` | `rep(donor, each = m) + noise` | add each donor's level to all its cells |
# | `df.groupby("donor")["value"].agg(["count", "mean", "std"])` | `aggregate(value ~ donor, df, function(v) c(n = length(v), mean = mean(v), sd = sd(v)))` | summarise each donor |

# %%
def simulate_hierarchy(n_donors, m, sigma_b, sigma_e, mu=0.0):
    """Eq. (1.4): n donors x m measurements, in long form (one row per measurement)."""
    b = rng.normal(0, sigma_b, n_donors)                       # b_i
    values = mu + b[:, None] + rng.normal(0, sigma_e, (n_donors, m))
    return pd.DataFrame({"donor": np.repeat(np.arange(n_donors), m), "value": values.ravel()})

demo = simulate_hierarchy(5, 200, sigma_b=1.0, sigma_e=1.0)
show_table(demo.groupby("donor")["value"].agg(["count", "mean", "std"]))
fig, ax = plt.subplots()
for d_, dd in demo.groupby("donor"):
    ax.scatter(np.full(len(dd), d_) + rng.uniform(-0.25, 0.25, len(dd)), dd["value"], s=4, alpha=0.4)
    ax.plot([d_ - 0.35, d_ + 0.35], [dd["value"].mean()] * 2, color="black", lw=2)
ax.set_xlabel("donor"); ax.set_ylabel("cell measurement")
ax.set_title("1,000 cells, but only 5 donors (black = donor mean)")
show(fig, "hierarchy")

# %% [markdown]
# **What you see.** The donor means differ far more than 200 cells' noise would
# allow: that spread is $\sigma_b$, and no number of cells removes it.
#
# ## 2. The pseudoreplication equation and its floor
#
# The variance of the overall mean of $nm$ values is (eqs. (1.5)-(1.6))
#
# $$\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}, \qquad
# \lim_{m\to\infty}\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n}$$
#
# where $\bar Y_{\cdot\cdot}$ is the mean over all donors and measurements, $n$
# the number of donors and $m$ measurements per donor. More measurements shrink
# only the second term. The naive formula, which treats all $nm$ values as
# independent, is $(\sigma_b^2 + \sigma_e^2)/(nm)$.
#
# **What this cell does.** Repeats whole experiments 4,000 times for several
# $(n, m)$, takes the variance of their grand means, and compares it with eq.
# (1.5) and the naive formula. **Output:** a table and a figure.

# %%
def var_grand_mean(n, m, sb=1.0, se=1.0, n_sim=4000):
    b = rng.normal(0, sb, (n_sim, n)); e = rng.normal(0, se, (n_sim, n, m))
    return (b[:, :, None] + e).mean(axis=(1, 2)).var(ddof=1)

rows = []
for n, m in [(3, 1), (3, 10), (3, 100), (3, 1000), (30, 1), (30, 100)]:
    theory, naive = 1 / n + 1 / (n * m), 2 / (n * m)
    rows.append({"donors n": n, "cells m": m, "eq. (1.5)": theory, "simulated": var_grand_mean(n, m),
                 "naive": naive, "naive too small by": theory / naive})
show_table(pd.DataFrame(rows), digits=4)
mm = np.logspace(0, 4, 100)
fig, ax = plt.subplots()
for n, c in [(3, "red"), (6, "orange"), (12, "blue")]:
    ax.plot(mm, 1 / n + 1 / (n * mm), color=COLORS[c], lw=2, label=f"n = {n} donors, eq. (1.5)")
    ax.plot(mm, 2 / (n * mm), color=COLORS[c], ls=":", lw=1.5)
    ax.axhline(1 / n, color=COLORS[c], lw=0.8, ls="--")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("cells per donor m"); ax.set_ylabel("variance of the grand mean")
ax.set_title("Solid: truth, floors at sigma_b^2/n (dashed); dotted: naive formula")
ax.legend(fontsize=8)
show(fig, "variance_floor")

# %% [markdown]
# **What you see.** The simulation tracks eq. (1.5), not the naive formula. With
# 3 donors the true variance falls to $1/3$ and stops, however many cells; the
# naive line keeps falling toward 0, which is the lie. Only more donors lower the
# floor.
#
# ## 3. ICC, design effect, effective sample size
#
# (eqs. (1.7)-(1.9)):
#
# $$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}, \qquad \mathrm{DE} = 1 + (m - 1)\rho, \qquad n_{\text{eff}} = \frac{nm}{1 + (m-1)\rho}$$
#
# where $\rho$ is the intraclass correlation (share of variance between donors),
# DE the factor by which clustering inflates the variance over the naive formula
# ($\sqrt{\mathrm{DE}}$ for the SE), and $n_{\text{eff}}$ the number of
# independent values the $nm$ measurements are worth.
#
# **What this cell does.** Tabulates DE and $n_{\text{eff}}$ for 3 donors at
# several $\rho$ and $m$. **Output:** a table.

# %%
rows = []
for rho in [0.01, 0.05, 0.2]:
    for m in [100, 500, 2000]:
        de = 1 + (m - 1) * rho
        rows.append({"rho": rho, "cells m": m, "design effect": de, "SE too small by": np.sqrt(de),
                     "n_eff (n = 3)": 3 * m / de, "rows n*m": 3 * m})
show_table(pd.DataFrame(rows), digits=2)

# %% [markdown]
# **What you see.** With 500 cells per donor and a modest $\rho = 0.05$ the naive
# SE is 5 times too small, and 1,500 rows are worth about 58 independent values.
# With $\rho = 0.2$ they are worth 15: essentially the 3 donors.
#
# %% [markdown]
# **What this cell does.** Plots the effective sample size $n_{\text{eff}} =
# nm/\mathrm{DE}$ (3 donors) against the number of cells per donor $m$ for
# three intraclass correlations, next to the raw number of rows $nm$.
# **Output:** a figure.

# %%
m_grid = np.logspace(0, 3.5, 60)
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.plot(m_grid, 3 * m_grid, ls=":", color=COLORS["grey"], label="rows n x m (what the naive test counts)")
for rho, col in [(0.01, "green"), (0.05, "orange"), (0.2, "red")]:
    ax.plot(m_grid, 3 * m_grid / (1 + (m_grid - 1) * rho), color=COLORS[col], lw=2, label=f"n_eff, rho = {rho}")
    ax.axhline(3 / rho, color=COLORS[col], lw=0.6, ls="--")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("cells per donor m"); ax.set_ylabel("sample size")
ax.legend(fontsize=7); ax.set_title("With 3 donors, n_eff can never exceed 3 / rho")
show(fig, "effective_n")

# %% [markdown]
# **What you see.** The dotted line is what a per-cell analysis believes it
# has. The coloured curves flatten at $n/\rho$ (dashed): past a few dozen
# cells per donor, more cells add almost nothing.
#
# ## 4. The consequence: false positives from per-cell tests
#
# **What this cell does.** Simulates studies with **no real effect** (4 donors
# per group, both groups from the same distribution) and tests each two ways:
# (a) all cells as if independent, (b) one mean per donor
# ([pseudobulk](../../../glossary.md#pseudobulk)). It counts how often each says
# $p < 0.05$. **Output:** a table and a bar chart.

# %%
def false_positive_rates(sb, se, m, n_per_group=4, n_sim=1500):
    naive = donor = 0
    for _ in range(n_sim):
        cells = rng.normal(0, sb, 2 * n_per_group)[:, None] + rng.normal(0, se, (2 * n_per_group, m))
        naive += st.ttest_ind(cells[:n_per_group].ravel(), cells[n_per_group:].ravel(), equal_var=False).pvalue < 0.05
        means = cells.mean(axis=1)
        donor += st.ttest_ind(means[:n_per_group], means[n_per_group:], equal_var=False).pvalue < 0.05
    return naive / n_sim, donor / n_sim

rows = []
for sb, se, m in [(0.5, 1.0, 200), (1.0, 1.0, 200), (1.0, 1.0, 1000)]:
    fp_naive, fp_donor = false_positive_rates(sb, se, m)
    rows.append({"setting": f"sigma_b={sb}, m={m}", "rho": sb ** 2 / (sb ** 2 + se ** 2),
                 "per-cell test": fp_naive, "donor-level test": fp_donor})
fpr = pd.DataFrame(rows)
show_table(fpr)
fig, ax = plt.subplots(figsize=(7, 3.4))
xx = np.arange(len(fpr))
ax.bar(xx - 0.2, fpr["per-cell test"], 0.4, color=COLORS["red"], label="per-cell test")
ax.bar(xx + 0.2, fpr["donor-level test"], 0.4, color=COLORS["green"], label="donor-level test")
ax.axhline(0.05, color="black", ls="--"); ax.set_xticks(xx, fpr["setting"])
ax.set_ylabel("false positive rate"); ax.legend(); ax.set_title("No real effect in any study")
show(fig, "false_positives")

# %% [markdown]
# **What you see.** The donor-level test keeps its 5%. The per-cell test rejects
# in most null studies: it is not "slightly liberal", it is broken. This is the
# mechanism behind the false discoveries of naive single-cell differential
# expression (Topic 21).
#
# ## 5. Estimands and randomisation
#
# We only see one [potential outcome](../../../stats.md#topic-1-statistical-thinking-for-biological-experiments)
# per unit; the causal estimand is the average treatment effect, identified by a
# simple difference only under randomisation (eqs. (1.1)-(1.3)):
#
# $$Y_i = A_i Y_i(1) + (1 - A_i) Y_i(0), \qquad \tau = \mathbb{E}[Y(1) - Y(0)] = \mathbb{E}[Y \mid A=1] - \mathbb{E}[Y \mid A=0] \ \text{(if randomised)}$$
#
# where $A_i$ is 1 if unit $i$ is treated, $Y_i(1)$ and $Y_i(0)$ its outcomes
# with and without treatment, and $\tau$ ("tau") the average treatment effect.
#
# **What this cell does.** Builds 20,000 patients whose *both* potential outcomes
# we know (true effect 2), with a severity that raises the outcome. It estimates
# the effect from (a) a randomised design, (b) an observational one where sicker
# patients get treated more, and (c) the observational one adjusted for
# severity. **Output:** a table and a bar chart.

# %%
N = 20_000
severity = rng.normal(0, 1, N)
y0 = 10 + 3 * severity + rng.normal(0, 1, N); y1 = y0 + 2.0             # true effect 2
a_rand = rng.binomial(1, 0.5, N)
a_obs = rng.binomial(1, 1 / (1 + np.exp(-1.5 * severity)))              # sicker -> treated
y_rand = np.where(a_rand == 1, y1, y0); y_obs = np.where(a_obs == 1, y1, y0)   # eq. (1.1)
X = np.column_stack([np.ones(N), a_obs, severity])
adj = np.linalg.lstsq(X, y_obs, rcond=None)[0][1]
est = pd.DataFrame({"design": ["randomised", "observational, crude", "observational, adjusted"],
                    "estimate": [y_rand[a_rand == 1].mean() - y_rand[a_rand == 0].mean(),
                                 y_obs[a_obs == 1].mean() - y_obs[a_obs == 0].mean(), adj]})
show_table(est)
fig, ax = plt.subplots(figsize=(7, 3))
ax.barh(est["design"], est["estimate"], color=[COLORS["blue"], COLORS["red"], COLORS["green"]])
ax.axvline(2.0, color="black", lw=2); ax.set_xlabel("estimated treatment effect (truth = 2)")
ax.set_title("Randomisation identifies the estimand")
show(fig, "estimands")

# %% [markdown]
# **What you see.** The randomised difference recovers 2; the observational
# difference is badly [biased](../../../glossary.md#bias), because the treated group is sicker; adjusting for
# the (here, measured) [confounder](../../../glossary.md#confounder) recovers it. Unmeasured confounders cannot be
# adjusted for (F6, Topic 32).
#
# ## 6. Designs that cannot answer the question
#
# If every control sample is in batch 1 and every treated sample in batch 2, the
# design matrix has two identical columns and the condition effect is not
# [identifiable](../../../glossary.md#design-matrix): no analysis can separate it
# from batch. The **rank** of a matrix is the number of columns that are not
# combinations of others.
#
# **What this cell does.** Builds the design matrix
# [intercept, condition, batch] for a confounded and a balanced layout and checks
# its rank. **Output:** the two layouts and their ranks.

# %%
for name, cond, batch in [("confounded", [0, 0, 0, 1, 1, 1], [0, 0, 0, 1, 1, 1]),
                          ("balanced", [0, 0, 0, 1, 1, 1], [0, 1, 0, 1, 0, 1])]:
    Xd = np.column_stack([np.ones(6), cond, batch])
    print(f"{name:<11} condition {cond}  batch {batch}  rank {np.linalg.matrix_rank(Xd)} of 3")

# %% [markdown]
# **What you see.** The confounded design has rank 2 of 3: the batch column
# equals the condition column. Check this *before* collecting data (Topic 19).
#
# %% [markdown]
# **What this cell does.** Draws the two design matrices (columns: intercept,
# condition, batch) as coloured grids. **Output:** a two-panel figure.

# %%
fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
for ax, (name, batch_) in zip(axs, [("confounded", [0, 0, 0, 1, 1, 1]), ("balanced", [0, 1, 0, 1, 0, 1])]):
    Xd = np.column_stack([np.ones(6), [0, 0, 0, 1, 1, 1], batch_])
    ax.imshow(Xd, cmap="Blues", vmin=0, vmax=1.3, aspect="auto")
    for i in range(6):
        for j in range(3):
            ax.text(j, i, int(Xd[i, j]), ha="center", va="center", color="white" if Xd[i, j] else "black")
    ax.set_xticks(range(3), ["intercept", "condition", "batch"]); ax.set_yticks(range(6), [f"sample {i + 1}" for i in range(6)])
    ax.set_title(f"{name}: rank {np.linalg.matrix_rank(Xd)} of 3"); ax.grid(False)
show(fig, "design_matrices")

# %% [markdown]
# **What you see.** In the confounded design the condition and batch columns
# are identical, so the matrix has only two independent columns and no method
# can separate the two effects. Crossing them restores full rank.
#
# # Problems
#
# ## Problem 1: How many cells, how many donors?
#
# The figure in section 2 showed the variance floor. Suppose you can afford 1,200
# cells in total.
#
# **Your task.** For designs 3 x 400, 6 x 200, 12 x 100 and 24 x 50 (donors x
# cells), compute eq. (1.5) with $\sigma_b = \sigma_e = 1$ and the SE.
#
# **Hint.** $\operatorname{Var} = \sigma_b^2/n + \sigma_e^2/(nm)$.
#
# **What you should see.** The same 1,200 cells give an SE of 0.58 with 3 donors
# and 0.21 with 24.

# %%
with exercise():
    rows = []
    for n, m in [(3, 400), (6, 200), (12, 100), (24, 50)]:
        v = 1 / ___ + 1 / (n * ___)
        rows.append({"donors": n, "cells per donor": m, "Var of mean": v, "SE": np.sqrt(v)})
    show_table(pd.DataFrame(rows))
## SOLUTION (uncomment to check)
# rows = []
# for n, m in [(3, 400), (6, 200), (12, 100), (24, 50)]:
#     v = 1 / n + 1 / (n * m)
#     rows.append({"donors": n, "cells per donor": m, "Var of mean": v, "SE": np.sqrt(v)})
# show_table(pd.DataFrame(rows))

# %% [markdown]
# **Explanation.** The between-donor term dominates, so spreading the same cells
# across more donors is almost always better (Topic 9, eq. (9.7), and Topic 44).
#
# ## Problem 2: Aggregate before testing
#
# Here is one null dataset of 4 vs 4 donors with 300 cells each, as a picture:
#
# **What this cell does.** Simulates 8 donors (4 per group) with 300 cells
# each. Every donor gets its own random [offset](../../../glossary.md#offset), shared by all its cells, plus
# cell-to-cell noise; there is no group difference at all. Plots every cell by
# donor. **Output:** a figure.

# %%
cells = rng.normal(0, 1, 8)[:, None] + rng.normal(0, 1, (8, 300))
group = np.repeat([0, 1], 4)
fig, ax = plt.subplots(figsize=(7, 3))
for i in range(8):
    ax.scatter(np.full(300, i) + rng.uniform(-0.3, 0.3, 300), cells[i], s=2,
               color=[COLORS["blue"], COLORS["red"]][group[i]], alpha=0.3)
ax.set_xlabel("donor (blue = group A, red = group B)"); ax.set_ylabel("cell value")
ax.set_title("No true group difference")
show(fig, "problem2_cells")

# %% [markdown]
# **Your task.** Compute the per-cell [t-test](../../../glossary.md#t-test) [p-value](../../../glossary.md#p-value) and the donor-level (mean
# per donor) p-value.
#
# **Hints.** Cells of group A: `cells[group == 0].ravel()`;
# donor means: `cells.mean(axis=1)`.
#
# **What you should see.** The per-cell p-value is usually tiny; the donor-level
# one is usually unremarkable.

# %%
with exercise():
    p_cell = st.ttest_ind(cells[group == 0].ravel(), cells[group == 1].ravel()).pvalue
    donor_means = ___
    p_donor = st.ttest_ind(donor_means[group == 0], donor_means[___]).pvalue
    print(f"per-cell p = {p_cell:.2e};  donor-level p = {p_donor:.3f}")
## SOLUTION (uncomment to check)
# p_cell = st.ttest_ind(cells[group == 0].ravel(), cells[group == 1].ravel()).pvalue
# donor_means = cells.mean(axis=1)
# p_donor = st.ttest_ind(donor_means[group == 0], donor_means[group == 1]).pvalue
# print(f"per-cell p = {p_cell:.2e};  donor-level p = {p_donor:.3f}")

# %% [markdown]
# **Explanation.** The donors differ by chance; the per-cell test mistakes that
# for a group effect because it thinks it has 2,400 independent values. The donor
# test knows it has 8.
#
# ## What to take away
#
# 1. $n$ is the number of **independent units**; measurements within a unit are
#    sub-samples.
# 2. $\operatorname{Var}(\bar Y) = \sigma_b^2/n + \sigma_e^2/(nm)$: more
#    measurements cannot beat the donor floor.
# 3. The design effect $1 + (m - 1)\rho$ says how badly naive SEs lie.
# 4. Test at the level of the unit (pseudobulk), or model it (Topic 14).
# 5. Randomisation identifies the causal estimand; confounded designs cannot be
#    rescued by analysis.
#
# **Next:** [Module 02](02_data_structures_and_scales.ipynb).
