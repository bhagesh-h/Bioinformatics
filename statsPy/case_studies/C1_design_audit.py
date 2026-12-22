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
# # Case study 1: Audit a confounded, pseudoreplicated experiment
#
# **Curriculum link:** Topics 1, 7, 9, 14, 19
# ([Topic 1](../../../docs/topics/topic-1-statistical-thinking-for-biological-experiments.md))
# **Core modules used:** 01, 07, 09, 14, 19
#
# **Reading order:** step 33 of 72, about 30 minutes.
# **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.ipynb).
#
# **Where this fits.** The four case studies apply the whole course to realistic
# briefs. C1 audits a design, using Modules 01, 07, 09, 14 and 19.
#
# ## The brief
#
# A collaborator sends this result and asks you to "just check the stats":
#
# > *"We measured marker X by imaging in primary hepatocytes. Control n = 60
# > cells, treated n = 60 cells, [t-test](../../../docs/terms/t-test.md) p < 0.0001. Highly significant."*
#
# On asking, you learn:
#
# - the 60 control cells came from **3 control mice**, 20 cells each;
# - the 60 treated cells came from **3 treated mice**, 20 cells each;
# - all control mice were imaged on **Monday**, all treated mice on **Tuesday**.
#
# The audit has four steps. Each shows a figure or a table, then one short
# calculation, then what the result means.
#
# ## Setup and the data
#
# **What this cell does.** Loads the helpers and simulates the experiment:
# mouse-to-mouse SD 0.6, cell-to-cell SD 1.0, a Tuesday imaging shift of 0.8
# and a true treatment effect of 0.3 (unknown to the collaborator). Plots every
# cell by mouse. **Output:** a figure.

# %%
import sys, pathlib
ROOT = next(p for p in (pathlib.Path.cwd(), *pathlib.Path.cwd().parents)
            if (p / "LICENSE").exists())
sys.path.insert(0, str(ROOT / "statsPy")); from course import *
import statsmodels.formula.api as smf

OUT = setup("C1_design_audit")
rng = np.random.default_rng(101)
mice, cells = 6, 20
arm = np.repeat([0, 0, 0, 1, 1, 1], cells); mouse = np.repeat(np.arange(mice), cells)
day = arm.copy()                                                           # treated == Tuesday: fully confounded
mouse_eff = rng.normal(0, 0.6, mice)
y = 10 + 0.3 * arm + 0.8 * day + mouse_eff[mouse] + rng.normal(0, 1.0, mice * cells)
df = pd.DataFrame({"y": y, "arm": arm, "mouse": mouse, "day": day})
fig, ax = plt.subplots(figsize=(7, 3.6))
for m_ in range(mice):
    v = y[mouse == m_]; col = COLORS["red"] if m_ >= 3 else COLORS["blue"]
    ax.scatter(np.full(cells, m_) + rng.uniform(-0.15, 0.15, cells), v, s=10, color=col, alpha=0.6)
    ax.hlines(v.mean(), m_ - 0.3, m_ + 0.3, color="black", lw=2)
ax.set_xticks(range(mice), [f"mouse {m_ + 1}\n{'treated, Tue' if m_ >= 3 else 'control, Mon'}" for m_ in range(mice)], fontsize=8)
ax.set_ylabel("marker X"); ax.set_title("120 cells, but 6 mice (bars = mouse means)")
show(fig, "cells_by_mouse")

# %% [markdown]
# **What you see.** Cells from one mouse cluster around that mouse's mean,
# and mouse means differ even within an arm. The treated mice are higher, but
# they were also imaged on a different day.
#
# ## Step 1: How much of that p-value is real?
#
# The cells within a mouse are correlated. With [intraclass correlation](../../../docs/terms/intraclass-correlation.md) $\rho$
# (eq. (1.7)) and $m$ cells per mouse, the [design effect](../../../docs/terms/design-effect.md) is
# $\mathrm{DE} = 1 + (m-1)\rho$ (eq. (1.8)) and the effective sample size is
# $N/\mathrm{DE}$.
#
# **What this cell does.** Runs the collaborator's cell-level t-test, then
# estimates $\rho$ from a random-intercept model fitted within arms.
# **Output:** a table (the naive test and the [variance](../../../docs/terms/variance.md) components).

# %%
t_naive = st.ttest_ind(y[arm == 1], y[arm == 0])
fit0 = smf.mixedlm("y ~ C(arm)", df, groups=df["mouse"]).fit(reml=True)
var_mouse, var_cell = float(fit0.cov_re.iloc[0, 0]), fit0.scale
show_table(pd.DataFrame({"naive t": [t_naive.statistic], "naive p": [f"{t_naive.pvalue:.1e}"], "mouse variance": [var_mouse], "cell variance": [var_cell]}))

# %% [markdown]
# **Goal.** Compute $\rho = \sigma^2_{\text{mouse}}/(\sigma^2_{\text{mouse}} + \sigma^2_{\text{cell}})$,
# the design effect and the effective number of [independent observations](../../../docs/terms/independence-of-observations.md).

# %%
rho = var_mouse / (var_mouse + var_cell)
deff = 1 + (cells - 1) * rho
print(f"rho = {rho:.2f};  design effect = {deff:.1f};  effective N = {120 / deff:.0f}")

# %% [markdown]
# **What you see.** The estimated $\rho$ is between 0.1 and 0.2, the design
# effect about 3-5, and the effective $N$ a few dozen, far from 120. These are
# rough numbers, because the mouse variance comes from only six mice. The
# simulation used $\rho = 0.6^2/(0.6^2 + 1) = 0.26$, which gives a design effect
# of 6.0 and an effective $N$ of 20. Nesting of this kind is common: Aarts et al.
# (2014) found it in 53% of 314 neuroscience papers.
#
# **Why.** The t statistic is inflated by about $\sqrt{\mathrm{DE}}$.
# The naive [p-value](../../../docs/terms/p-value.md) treats 20 measurements of one mouse as 20 independent facts
# about the treatment.
#
# ## Step 2: Analyse it at the level of the mouse
#
# **What this cell does.** Plots the six mouse means, the [experimental units](../../../docs/terms/unit-of-replication.md).
# **Output:** a figure.

# %%
mm = df.groupby("mouse").agg(y=("y", "mean"), arm=("arm", "first"))
fig, ax = plt.subplots(figsize=(4.5, 3.6))
ax.scatter(mm.arm + rng.uniform(-0.05, 0.05, 6), mm.y, s=60, color=[COLORS["red"] if a else COLORS["blue"] for a in mm.arm])
ax.set_xticks([0, 1], ["control (Mon)", "treated (Tue)"]); ax.set_xlim(-0.5, 1.5); ax.set_ylabel("mouse mean of marker X")
ax.set_title("n = 3 per arm")
show(fig, "mouse_means")

# %% [markdown]
# **Goal.** Run a two-sample t-test on the mouse means (3 vs 3).

# %%
t_mouse = st.ttest_ind(mm.y[mm.arm == 1], mm.y[mm.arm == 0])
print(f"difference {mm.y[mm.arm == 1].mean() - mm.y[mm.arm == 0].mean():.2f};  t = {t_mouse.statistic:.2f};  p = {t_mouse.pvalue:.4f}")

# %% [markdown]
# **What you see.** The same difference in means as the naive test,
# but a p-value many orders of magnitude larger, on 4 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md).
#
# **Why.** With a balanced design and a [random intercept](../../../docs/terms/fixed-and-random-effects.md), the mixed
# model gives the same estimate; with only 6 clusters its [Wald test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) is
# anti-conservative (Luke 2017), while the t-test on means correctly uses 4 degrees of
# freedom (Module 14).
#
# ## Step 3: Can the treatment effect be separated from the imaging day?
#
# **What this cell does.** Builds the mouse-level [design matrix](../../../docs/terms/design-matrix.md) with
# intercept, treatment and day. **Output:** the matrix.

# %%
Xd = np.column_stack([np.ones(6), mm.arm.values, mm.arm.values])          # day equals arm for every mouse
show_table(pd.DataFrame(Xd, columns=["intercept", "treated", "Tuesday"]), digits=0)

# %% [markdown]
# **Goal.** Compute the rank of this matrix (eq. (19.3)). How many of the
# three effects can be estimated?

# %%
print(f"rank {np.linalg.matrix_rank(Xd)} of {Xd.shape[1]} columns")

# %% [markdown]
# **What you see.** Rank 2 of 3: treatment and day are aliased. The
# difference between arms is (treatment effect + day effect), and nothing in
# these data can split it.
#
# **Why.** Here the true treatment effect is 0.3 and the day shift
# 0.8, so the day matters more than the drug. [Confounding](../../../docs/terms/confounder.md) by design has
# no analytical remedy (Module 19); the experiment has to be repeated with
# both arms imaged on each day.
#
# ## Step 4: What would a proper experiment need?
#
# A mouse mean has variance $\sigma^2_m + \sigma^2_c/m$ (the spread between mice
# plus the cell noise averaged over $m$ cells). For a two-sample comparison of mouse means, the number of mice per
# arm for [power](../../../docs/terms/power.md) $1-\beta$ at level $\alpha$ is about
# $n = 2(z_{1-\alpha/2} + z_{1-\beta})^2\sigma^2/\delta^2$ (eq. (9.2)), with
# $\sigma^2$ that variance and $\delta$ the effect to detect.
#
# **What this cell does.** Plots the required mice per arm against cells per
# mouse for $\delta = 0.5$, using the variance components estimated in step 1.
# **Output:** a figure.

# %%
m_grid = np.array([1, 2, 5, 10, 20, 50, 100, 500])
need = 2 * (st.norm.ppf(0.975) + st.norm.ppf(0.8)) ** 2 * (var_mouse + var_cell / m_grid) / 0.5 ** 2
fig, ax = plt.subplots(figsize=(6, 3.6))
ax.plot(m_grid, need, "o-", color=COLORS["blue"]); ax.axhline(2 * 7.849 * var_mouse / 0.25, ls=":", color=COLORS["grey"], label="floor: infinite cells")
ax.set_xscale("log"); ax.set_xlabel("cells imaged per mouse"); ax.set_ylabel("mice per arm for 80% power"); ax.legend(fontsize=8)
ax.set_title("Imaging more cells cannot replace mice")
show(fig, "mice_needed")

# %% [markdown]
# **Goal.** Compute the mice per arm needed with 20 cells per mouse.

# %%
sigma2 = var_mouse + var_cell / 20
n_mice = 2 * (st.norm.ppf(0.975) + st.norm.ppf(0.8)) ** 2 * sigma2 / 0.5 ** 2
print(f"mice per arm: {np.ceil(n_mice):.0f}")

# %% [markdown]
# **What you see.** Somewhere between about 10 and 25 mice per arm, far more
# than 3. The answer is rough for the same reason as before: the mouse variance
# comes from six mice. With the true variance, $0.6^2 + 1/20 = 0.41$, the formula
# gives 26. A pilot this small gives only a rough guide to the sample size.
#
# **Why.** Beyond 20 cells per mouse almost nothing is gained: the
# floor is set by mouse-to-mouse variation.
#
# ## The audit, in four sentences
#
# 1. The unit of [randomisation](../../../docs/terms/randomisation.md) is the mouse, so $n = 3$ per arm, not 60.
# 2. At the mouse level the evidence is far weaker than the reported
#    $p < 0.0001$.
# 3. Treatment is completely confounded with imaging day; no analysis can
#    separate them.
# 4. A valid repeat needs both arms on every imaging day and many more mice,
#    not more cells.
#
# ## Sources
#
# - Aarts E, et al. (2014). A solution to dependency: using multilevel analysis to accommodate nested data. *Nature Neuroscience* 17:491-496. [doi](https://doi.org/10.1038/nn.3648)
# - Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
#
# **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.ipynb).
