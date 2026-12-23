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
# **Core modules used:** 01 (design), 09 (sample size), 14 ([mixed models](../../../docs/terms/mixed-model.md)), 19 (batches).
#
# **Reading order:** step 33 of 72, about 45 minutes.
# **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 01 showed that cells from one mouse are not independent. Module 19 showed that nobody can separate the treatment from the day if both always go together. Each module looked at one problem. Real experiments often have several at once. In this case study we **audit** one: we look for what is wrong, how much it matters, and what to do next.
#
# **The message.** A colleague writes:
#
# > *"I measured marker X in liver cells, 60 control cells and 60 treated cells. The [t-test](../../../docs/terms/t-test.md) gives p < 0.0001. Can you just check the statistics?"*
#
# You ask back, and learn three things:
#
# - The 60 control cells come from **3 mice**, 20 cells each. The 60 treated cells come from 3 other mice.
# - All control mice were measured on **Monday**, all treated mice on **Tuesday**.
# - The drug was given to the mice, not to the cells.
#
# **This is common.** Lazic et al. (2018) looked at published animal studies. In nearly half of them (46%) the number of samples was too large, because dependent measurements were counted as independent. The second problem happens too: Gilad and Mizrahi-Man (2015) looked again at a well-known comparison of human and mouse tissues. The samples of the two species had been sequenced in different batches. After a correction for the batches, the main result changed.

# %% [markdown]
# ## What you will learn
#
# | Question of the audit | Tool |
# |---|---|
# | How many independent samples are there? | SuperPlot, [design effect](../../../docs/terms/design-effect.md) (Module 01) |
# | How wrong is the [p-value](../../../docs/terms/p-value.md)? | repeat the experiment without a drug effect |
# | Can the drug be separated from the day? | rank of the [design matrix](../../../docs/terms/design-matrix.md) (Module 19) |
# | What does a good experiment need? | sample size (Module 09) |
# | How do I tell my colleague? | a short, friendly report |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import design, models, plots                # course library

course.setup("C1_design_audit")
rng = np.random.default_rng(1)

# %% [markdown]
# ## 1. Look at the data, mouse by mouse
#
# We make data like those of the colleague. We know the truth, the colleague does not:
#
# - mice differ from each other (SD 0.6), and cells of one mouse differ (SD 1),
# - on Tuesday, all values are higher by 1.5, because the machine was set differently,
# - the drug does **nothing**.

# %%
def experiment(rng, mice=3, cells=20, drug=0.0, tuesday=1.5):
    """Marker X for two groups of mice. All control mice on Monday, all treated mice on Tuesday."""
    mouse = np.repeat(np.arange(2 * mice), cells)
    treated = (mouse >= mice).astype(int)
    values = 10 + (drug + tuesday) * treated + rng.normal(0, 0.6, 2 * mice)[mouse] + rng.normal(0, 1, len(mouse))
    return pd.DataFrame({"value": values, "mouse": mouse, "treated": treated})

data = experiment(rng)
fig, ax = plt.subplots(figsize=(6.4, 3.8))
plots.superplot(ax, data.value, data.mouse, np.where(data.treated == 1, "treated (Tuesday)", "control (Monday)"), rng=rng, point_size=8, title="120 cells, but 6 mice", ylabel="marker X")
course.show(fig, "cells_and_mice")

# %% [markdown]
# **What you see.** Small dots are cells, large dots are the means of the mice. The treated mice are higher. But look at the number of large dots: there are three on each side.

# %% [markdown]
# ## 2. How many samples are there?
#
# The drug was given to mice. So the mouse is the **[experimental unit](../../../docs/terms/unit-of-replication.md)**, and $n = 3$ per group (Module 01). The simplest correct test uses one number for each mouse: its mean. A mixed model (Module 14) uses all cells, but knows which mouse each cell comes from.

# %%
def p_cells(d):
    return stats.ttest_ind(d.value[d.treated == 1], d.value[d.treated == 0]).pvalue

def p_mice(d):
    means = d.groupby(["treated", "mouse"]).value.mean()
    return stats.ttest_ind(means[1], means[0]).pvalue

mixed = models.random_intercept_model(np.column_stack([np.ones(len(data)), data.treated]), data.value, data.mouse)
print(f"t-test with 60 against 60 cells   p = {p_cells(data):.1g}")
print(f"t-test with 3 against 3 mice      p = {p_mice(data):.2g}")
print(f"mixed model                       p = {mixed['p'][1]:.2g}")

# %% [markdown]
# **What you see.** The same data and the same difference. With cells the p-value is extremely small. With mice it is larger by many powers of ten. The mixed model agrees with the test on the means, as it should when all mice have the same number of cells.
#
# How many independent cells are 120 cells worth? The share of the [variance](../../../docs/terms/variance.md) that lies between mice is the [intraclass correlation](../../../docs/terms/intraclass-correlation.md) $\rho$. With $m$ cells per mouse and $N$ cells in total (eqs. (1.8) and (1.9)):
#
# $$
# \text{design effect} = 1 + (m - 1)\,\rho, \qquad N_{\text{effective}} = \frac{N}{\text{design effect}}
# $$

# %%
rho = design.intraclass_correlation(0.6, 1)
print(f"rho = {rho:.2f}, design effect = {design.design_effect(20, rho):.1f}, 120 cells are worth {design.effective_sample_size(6, 20, rho):.0f} independent cells")

# %% [markdown]
# **What you see.** The 120 cells carry as much information as 20 independent cells.

# %% [markdown]
# ## 3. How often does this go wrong?
#
# One p-value does not show how bad the mistake is. So we repeat the whole experiment 2,000 times. The drug does nothing, and for now there is also **no** difference between the days. A good test should give p < 0.05 in 5% of the experiments.

# %%
def false_alarms(tuesday, repeats=2000, **settings):
    p = np.array([(p_cells(d), p_mice(d)) for d in (experiment(rng, tuesday=tuesday, **settings) for _ in range(repeats))])
    return np.mean(p < 0.05, axis=0)

same_day = false_alarms(tuesday=0)
print(f"false alarms without a day effect: cells {same_day[0]:.0%}, mice {same_day[1]:.0%}")

# %% [markdown]
# **What you see.** The test with cells raises a false alarm in more than 40% of the experiments. The test with mice keeps its 5%.
#
# So we tell the colleague to use mice. Are we done? No. Now we switch the day effect on.

# %%
two_days = false_alarms(tuesday=1.5)
fig, ax = plt.subplots(figsize=(7, 3.6))
for shift, rates, colour, label in [(-0.18, two_days, "red", "groups measured on different days"), (0.18, same_day, "blue", "all measured on one day")]:
    ax.barh(np.arange(2) - shift, rates, 0.34, color=plots.PALETTE[colour], label=label)
    for k in range(2):
        ax.text(rates[k] + 0.01, k - shift, f"{rates[k]:.0%}", va="center")
ax.axvline(0.05, color="black", ls="--")
ax.set_yticks([0, 1], ["60 against 60 cells", "3 against 3 mice"])
ax.set(xlim=(0, 1.12), xlabel="share of experiments with p < 0.05, although the drug does nothing")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
course.show(fig, "false_alarms")

# %% [markdown]
# **What you see.** With the groups on different days, also the test with mice is wrong most of the time. It finds a real difference, but it is the difference between Monday and Tuesday. The correct $n$ repairs the first problem. It does nothing against the second.

# %% [markdown]
# ## 4. Can we subtract the day?
#
# The colleague asks: "Can you not just correct for the day?" We write down the design matrix with one row for each mouse, and count how many columns carry their own information (the **rank**, Module 19).

# %%
drug_column = np.array([0, 0, 0, 1, 1, 1])
now, rank_now = design.design_rank(drug_column, batch=np.array([0, 0, 0, 1, 1, 1]))
better, rank_better = design.design_rank(np.array([0, 0, 1, 1, 0, 0, 1, 1]), batch=np.array([0, 0, 0, 0, 1, 1, 1, 1]))
print("columns: intercept, drug, Tuesday")
print(f"the experiment as it was done: rank {rank_now} of 3\n{now.astype(int)}")
print(f"both groups on both days: rank {rank_better} of 3\n{better.astype(int)}")

# %% [markdown]
# **What you see.** In the first matrix the columns for the drug and for Tuesday are the same. The rank is 2, but we want to know 3 numbers. No program can solve this. It can only return *drug + day* together. In the second design, both groups are measured on both days. The columns differ, the rank is 3, and the day can be subtracted.
#
# ### Example 1: The same mice, measured on both days
#
# **Goal.** Show that the better plan works. Each day now has half of each group, and we compare the groups within the days.

# %%
def balanced_p(rng, mice, cells=20, drug=0.0, tuesday=1.5):
    """Both groups on both days (mice per group must be even). The test uses mouse means and subtracts the day."""
    treated = np.repeat([0, 1], mice)
    day = np.tile([0, 1], mice)
    means = drug * treated + tuesday * day + rng.normal(0, np.sqrt(0.6 ** 2 + 1 / cells), 2 * mice)      # the mean of the cells of each mouse
    X = np.column_stack([np.ones(2 * mice), treated, day])
    beta, rss, _, _ = np.linalg.lstsq(X, means, rcond=None)
    error = np.sqrt(rss[0] / (2 * mice - 3) * np.linalg.inv(X.T @ X)[1, 1])
    return 2 * stats.t.sf(abs(beta[1] / error), 2 * mice - 3)

print(f"false alarms with 4 against 4 mice, both groups on both days: {np.mean([balanced_p(rng, 4) < 0.05 for _ in range(4000)]):.1%}")

# %% [markdown]
# **What you see.** About 5%, although Tuesday is still different. The day effect is there, but it no longer looks like a drug effect.

# %% [markdown]
# ## 5. How many mice does the next experiment need?
#
# Say a change of 0.5 would be interesting. The mean of one mouse has two sources of noise: the mouse itself and its $m$ cells:
#
# $$
# \sigma^2_{\text{mean}} = \sigma^2_{\text{mouse}} + \frac{\sigma^2_{\text{cell}}}{m}
# $$
#
# More cells make only the second part smaller. We compute the number of mice per group for 80% [power](../../../docs/terms/power.md) (Module 09).

# %%
cells = np.array([1, 2, 5, 10, 20, 50, 200, 1000])
mice = np.array([design.sample_size_two_groups(0.5 / np.sqrt(0.6 ** 2 + 1 / m)) for m in cells])
fig, ax = plt.subplots(figsize=(6.6, 3.8))
ax.plot(cells, mice, "o-", color=plots.PALETTE["blue"])
for m, n in zip(cells, mice):
    ax.annotate(str(n), (m, n), xytext=(0, 7), textcoords="offset points", ha="center")
ax.set(xscale="log", ylim=(0, 100), xlabel="cells per mouse", ylabel="mice per group", title="More cells cannot replace mice")
course.show(fig, "mice_needed")
print(f"power with 28 mice per group, both groups on both days: {np.mean([balanced_p(rng, 28, drug=0.5) < 0.05 for _ in range(2000)]):.0%}")

# %% [markdown]
# **What you see.** From 1 to 20 cells per mouse, the number of mice falls quickly. After that the curve is flat: 1,000 cells save only a few mice. With 20 cells the experiment needs about 27 mice per group, not 3. (We take 28, so that both days get the same number.) The simulation confirms the power of about 80%.
#
# The two SDs are known here, because we made the data. In real life take them from a larger earlier experiment. An SD from 6 mice is very uncertain, and so is a sample size that is based on it.

# %% [markdown]
# ## 6. Write the report
#
# An audit should help. Say what is fine, what is not, and what to do next:
#
# > *Thank you for the data. The measurements themselves look good, and 20 cells per mouse is a sensible number.*
# >
# > *1. The drug was given to mice, so n is 3 per group and not 60. With one mean per mouse, the evidence is much weaker than p < 0.0001.*
# >
# > *2. All control mice were measured on Monday and all treated mice on Tuesday. The difference can come from the drug or from the day. No analysis can separate them. So I cannot say from these data whether the drug works.*
# >
# > *3. For the next experiment: measure both groups on every day, in random order. To find a change of 0.5 you need about 28 mice per group. If this is too much, let us talk about a smaller question.*
#
# ## 7. What to do when
#
# | You find | Can it be repaired in the analysis? | Do |
# |---|---|---|
# | many cells, few animals | yes | test the means of the animals, or use a mixed model |
# | groups on different days, *some* overlap | partly | put the day into the model (Module 19) |
# | groups on different days, *no* overlap | **no** | repeat with both groups on each day |
# | too few animals | no | plan the next experiment, report the interval |

# %% [markdown]
# ## What to take away
#
# 1. Ask first: what was the treatment given to? That is what you count.
# 2. Ask second: what else was different between the groups? Day, person, machine, batch.
# 3. A wrong $n$ can be repaired after the experiment. A treatment that always goes together with the day cannot.
# 4. More cells do not replace mice.
# 5. The cheapest moment for an audit is **before** the experiment.
#
# ## Sources
#
# - Gilad Y, Mizrahi-Man O (2015). A reanalysis of mouse ENCODE comparative gene expression data. *F1000Research* 4:121. [doi](https://doi.org/10.12688/f1000research.6536.1)
# - Lazic SE, Clarke-Williams CJ, Munafo MR (2018). What exactly is 'N' in cell culture and animal experiments? *PLoS Biology* 16(4):e2005282. [doi](https://doi.org/10.1371/journal.pbio.2005282)
#
# **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.ipynb).
