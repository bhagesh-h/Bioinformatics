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
# # Applied 44: Planning an omics experiment
#
# **Curriculum link:** Topic 44, equations (44.1)-(44.3)
# ([Topic 44](../../../docs/topics/topic-44-power-and-design-for-omics-experiments.md))
# **Core modules used:** 01 (what is a replicate), 09 ([power](../../../docs/terms/power.md)), 20 (RNA-seq), 21 (single cells).
#
# **Reading order:** step 71 of 74, about 60 minutes.
# **Next:** [Applied 45 Longitudinal causal inference](45_longitudinal_causal.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 09 we learned how to find the number of samples. In Modules 20 and 21 we saw that donors matter more than reads or cells. That is a good first rule. Now we have a fixed amount of money, and we must decide everything at once: how many donors, how many cells per donor, how many reads per cell.
#
# **Why it matters.** Button et al. (2013) found that studies in neuroscience have a very low power on average. Such a study often finds nothing. And if it finds something, the effect is usually overestimated and hard to repeat (the winner's curse of Module 43).
#
# We will see that there is no best design. There is only a best design *for a question*.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the floor that cells cannot pass, eq. (44.1) | curves on a log scale |
# | donors, cells and reads for a fixed budget, eq. (44.2) | search over all designs |
# | will we see a rare cell type? eq. (44.3) | [binomial](../../../docs/terms/binomial-distribution.md) probabilities |
# | how many of the changed genes will we find? | simulation of whole experiments |
# | the trap of small pilot studies | an upper limit for the noise |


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
from biostat import design, plots, rnaseq                # course library

course.setup("44_power_and_design_for_omics")
rng = np.random.default_rng(44)

# %% [markdown]
# ## 1. The floor
#
# We compare a gene between two groups of people. For each person (donor) we take the average over their cells (Module 21). With $n$ donors and $m$ cells per donor, the [variance](../../../docs/terms/variance.md) of the average of a group is (eq. (44.1)):
#
# $$\operatorname{Var}(\bar Y) = \frac{\sigma_d^2}{n} + \frac{\sigma_c^2}{n\,m}$$
#
# where $\sigma_d^2$ is the variance between donors and $\sigma_c^2$ the variance between cells of one donor. More cells make only the second part small. The first part is the **floor**: $\sigma_d^2/n$. Only more donors make it lower.
#
# How fast do we reach the floor? That depends on the gene. On the log scale, $\sigma_c^2 \approx 1/\lambda + \phi$, where $\lambda$ is the average count per cell and $\phi$ the [dispersion](../../../docs/terms/dispersion.md) (Module 13). A gene with few counts is very noisy in one cell.

# %%
var_donor, dispersion = 0.06, 0.3
def var_cell(count):
    return 1 / count + dispersion

cells = np.geomspace(1, 10_000, 100)
fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
for ax, count, title in [(axes[0], 5, "a high gene: 5 counts per cell"), (axes[1], 0.05, "a low gene: 0.05 counts per cell")]:
    for donors, colour in [(4, "red"), (8, "orange"), (16, "blue")]:
        ax.plot(cells, design.variance_of_grand_mean(donors, cells, np.sqrt(var_donor), np.sqrt(var_cell(count))), color=plots.PALETTE[colour], label=f"{donors} donors")
        ax.axhline(var_donor / donors, color=plots.PALETTE[colour], ls=":")
    ax.set(xscale="log", yscale="log", xlabel="cells per donor", title=title)
axes[0].set_ylabel("variance of the average")
axes[0].legend()
course.show(fig, "the_floor")
for count in (5, 0.05):
    print(f"{count} counts per cell: the part of the cells is only 10% of the floor from {var_cell(count) / var_donor * 10:.0f} cells on")

# %% [markdown]
# **What you see.** The dotted lines are the floors. The high gene is there after about 80 cells per donor. The low gene needs more than 3000. So "more cells do not help" is true for one gene and wrong for another.
#
# ### Example 1: The two parts by hand
#
# **Goal.** $\sigma_d^2 = 0.1$, $\sigma_c^2 = 10$, 8 donors, 100 cells each. How large are the two parts?

# %%
print(f"donors {0.1 / 8:.4f}, cells {10 / (8 * 100):.4f}")

# %% [markdown]
# **What you see.** Both are 0.0125. With 1000 cells the second part would be ten times smaller, but the sum could never be below 0.0125.

# %% [markdown]
# ## 2. The whole budget at once
#
# One experiment costs about (eq. (44.2))
#
# $$\text{cost} = n\,\big(c_d + m\,(c_c + r\,c_r)\big)$$
#
# where $n$ is the number of donors, $c_d$ the cost for one donor, $m$ the number of cells per donor, $c_c$ the cost to prepare one cell, $r$ the reads per cell, and $c_r$ the cost of one read. (With a fixed number of reads, $c_c + r\,c_r$ is just "the cost per cell" of Module 09.)
#
# More reads per cell show more of its molecules, but not without end: after a while we read the same molecules again. We use a simple curve: with $r$ reads we see the part $1 - e^{-r/10000}$ of the molecules.
#
# The prices below are invented: 1000 for a donor, 0.40 for a cell, 5 for a million reads. Use your own. We try all designs that cost 60,000 and compute the power for three questions.

# %%
budget, cost_donor, cost_cell, cost_read = 60_000, 1000, 0.4, 5e-6
change = 0.3                                                                            # on the log scale: about 35% more
donors = np.array([3, 5, 8, 12, 16, 20, 25])                                            # in each of the two groups
reads = np.array([500, 1000, 2000, 5000, 10_000, 20_000, 50_000, 100_000])

def power_of(n, r, count, share=1.0):
    """Power and cells per donor. `count`: molecules of the gene in one cell; `share`: part of the cells that have the right type."""
    m = (budget / (2 * n) - cost_donor) / (cost_cell + r * cost_read)
    useful = m * share
    if useful < 10:
        return np.nan, m                                                                # fewer than 10 cells per donor: no analysis
    noise = var_donor + var_cell(count * (1 - np.exp(-r / 10_000))) / useful
    return design.power_two_groups(change / np.sqrt(noise), n), m

questions = {"a high gene": (5, 1), "a low gene": (0.05, 1), "a high gene in a rare cell type (1%)": (5, 0.01)}
fig, axes = plt.subplots(1, 3, figsize=(16, 4.4), sharey=True)
for ax, (name, setting) in zip(axes, questions.items()):
    table = np.array([[power_of(n, r, *setting)[0] for r in reads] for n in donors])
    ax.imshow(table, cmap="Blues", vmin=0, vmax=1, origin="lower", aspect="auto")
    for i, j in np.ndindex(table.shape):
        if np.isfinite(table[i, j]):
            ax.text(j, i, f"{table[i, j]:.2f}", ha="center", va="center", fontsize=9, color="white" if table[i, j] > 0.6 else "black")
    i, j = np.unravel_index(np.nanargmax(table), table.shape)
    ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor=plots.PALETTE["red"], lw=3))
    ax.set_xticks(range(len(reads)), [f"{r:,}" for r in reads], rotation=45)
    ax.set_yticks(range(len(donors)), donors)
    ax.grid(False)
    ax.set(xlabel="reads per cell", title=name)
    print(f"{name}: best with {donors[i]} donors per group, {power_of(donors[i], reads[j], *setting)[1]:.0f} cells per donor, {reads[j]:,} reads per cell: power {table[i, j]:.2f}")
axes[0].set_ylabel("donors per group")
course.show(fig, "all_designs")

# %% [markdown]
# **What you see.** The red box is the best design for each question. Empty fields have fewer than 10 useful cells per donor.
#
# - **High gene:** the power grows from bottom to top (donors) and is the same from left to right. Even 500 reads per cell are enough. Buy donors.
# - **Low gene:** the best place is in the middle. With 25 donors, too little money is left for cells. With 500 reads we miss the gene in most cells. With 100,000 reads we pay for the same molecules again and again.
# - **Rare cell type:** the same, and the power is lower in general. With 25 donors no design has enough of the rare cells.
#
# Around the best design the power hardly changes. So you do not need the exact optimum. You need to avoid the corners.
#
# Published work agrees on the direction. Schmid et al. (2021) compared many designs with their tool scPower: in general, few reads for many cells give more power than many reads for few cells. Zhang et al. (2020) derive that about one read per cell and gene is best for many purposes. Mandric et al. (2020) found the same for genetic studies: with the same budget, more people with few reads per cell have more power.

# %% [markdown]
# ## 3. Will we see the rare cells at all?
#
# A cell type makes up the part $q$ of the tissue. We take $m$ cells. The chance to see at least one is (eq. (44.3))
#
# $$\Pr(\text{at least one}) = 1 - (1-q)^m$$
#
# because each cell is of another type with probability $1-q$. But one cell is not enough for an analysis. For at least 10 cells we use the binomial distribution. Davis et al. (2019) offer a calculator (SCOPIT) for several cell types at once.

# %%
cells = np.unique(np.geomspace(10, 30_000, 200).astype(int))
fig, ax = plt.subplots(figsize=(10, 4))
for q, colour in [(0.001, "red"), (0.005, "orange"), (0.02, "blue")]:
    ax.plot(cells, 1 - (1 - q) ** cells, color=plots.PALETTE[colour], ls=":")
    ten = stats.binom.sf(9, cells, q)
    ax.plot(cells, ten, color=plots.PALETTE[colour], label=f"{q:.1%} of the cells: {cells[np.argmax(ten >= 0.95)]:,} cells needed")
ax.set(xscale="log", xlabel="cells per donor", ylabel="chance", title="at least 1 cell (dotted), at least 10 cells (line)")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "rare_cells")

# %% [markdown]
# **What you see.** To see one cell is much easier than to see ten. For a type with 0.1% we need more than 15,000 cells from *each* donor.
#
# ### Example 2: One rare type
#
# **Goal.** A type makes up 0.2% of the cells. We take 1000 cells. What is the chance to see at least one, and at least ten?

# %%
print(f"at least one {1 - (1 - 0.002) ** 1000:.1%}, at least ten {stats.binom.sf(9, 1000, 0.002):.3%}")

# %% [markdown]
# **What you see.** 86.5% for one, but almost 0 for ten. We expect only $1000 \times 0.002 = 2$ cells. If the rare type is your question, sort the cells first to enrich it, or take many more.

# %% [markdown]
# ## 4. How many genes will we find?
#
# Until now we looked at one gene. An omics study tests thousands, and corrects for that (Module 08). So "power" becomes: which part of the changed genes do we find? We simulate whole bulk RNA-seq experiments and use the analysis of Module 20.

# %%
def experiment(n, genes=1500):
    """One study with n donors per group: part of the changed genes found, for large and small changes, and part of false hits."""
    log2_change = np.where(np.arange(genes) < 450, rng.choice([-1, 1], genes) * rng.uniform(0.3, 2, genes), 0)
    mean = rng.lognormal(5, 1, genes)[:, None] * 2 ** (log2_change[:, None] * np.repeat([0, 1], n))
    spread = 0.15
    counts = rng.poisson(mean * rng.gamma(1 / spread, spread, mean.shape))
    result = rnaseq.differential_expression(counts, np.column_stack([np.ones(2 * n), np.repeat([0.0, 1.0], n)]))
    hit = result.p_adjusted.to_numpy() < 0.05
    size = np.abs(log2_change)
    return hit[size > 1].mean(), hit[(size > 0) & (size <= 1)].mean(), np.mean(size[hit] == 0)

numbers = [3, 6, 12, 24]
found = pd.DataFrame([np.mean([experiment(n) for _ in range(5)], axis=0) for n in numbers], index=numbers, columns=["more than 2-fold", "smaller", "false hits"])
print(found.round(2).to_string())

fig, ax = plt.subplots(figsize=(7, 3.6))
for name, colour in [("more than 2-fold", "blue"), ("smaller", "orange"), ("false hits", "red")]:
    ax.plot(numbers, found[name], "o-", color=plots.PALETTE[colour], label=name)
ax.set(xticks=numbers, ylim=(0, 1), xlabel="donors per group", ylabel="part of the genes")
ax.legend()
course.show(fig, "genes_found")

# %% [markdown]
# **What you see.** With three donors per group we find about 60% of the large changes, but only about 10% of the smaller ones. With 12 we find nearly all large changes and more than half of the smaller ones. The false hits stay at about 5% everywhere, as promised by the correction. A small study is not wrong; it is blind.
#
# The real experiment of Schurch et al. (2016) with 48 replicates showed the same picture: with three replicates most tools found only 20% to 40% of the changed genes, but more than 85% of the genes with a change of more than fourfold. So a short list from a small study does not mean that few genes change. And two small studies of the same thing can give different lists, although nobody made a mistake.

# %% [markdown]
# ## 5. The trap of the small pilot study
#
# Every plan needs the noise $\sigma_d$. Often it comes from a **pilot**: a few donors measured first. But a [standard deviation](../../../docs/terms/standard-deviation.md) from four donors is itself very uncertain. If it is too small by chance, the plan is too small.
#
# The true situation: a difference of 1 with $\sigma_d = 1$. For 80% power we need 17 donors per group. We let 1000 teams run a pilot, plan the study for 80% power, and look at the power that they really get.

# %%
def plans(pilot, limit=None, teams=1000):
    """Real power of studies that were planned with a pilot. `limit`: use an upper limit for the noise, not the estimate."""
    free = pilot - 1
    sd = np.sqrt(rng.chisquare(free, teams) / free)
    if limit is not None:
        sd = sd * np.sqrt(free / stats.chi2.ppf(1 - limit, free))
    planned = np.array([design.sample_size_two_groups(1 / s) for s in sd])
    return design.power_two_groups(1, planned), planned

ways = {"4 donors": (4, None), "10 donors": (10, None), "30 donors": (30, None), "10 donors,\nupper limit": (10, 0.8)}
real = {name: plans(*way) for name, way in ways.items()}
fig, ax = plt.subplots(figsize=(8, 4))
boxes = ax.boxplot([power for power, _ in real.values()], whis=(5, 95), showfliers=False, patch_artist=True, medianprops={"color": "black"}, tick_labels=list(real))
for box, colour in zip(boxes["boxes"], ("red", "orange", "blue", "green")):
    box.set_facecolor(plots.PALETTE[colour])
ax.axhline(0.8, color="black", ls="--")
ax.set(ylabel="real power", xlabel="pilot study", title="every team planned for 80%")
course.show(fig, "pilot_trap")
for name, (power, planned) in real.items():
    print(f"{' '.join(name.split())}: power below 60% in {np.mean(power < 0.6):.0%} of the teams, at least 80% in {np.mean(power >= 0.8):.0%}; typical plan {np.median(planned):.0f} donors per group")

# %% [markdown]
# **What you see.** All teams believed that they have 80%. After a pilot with 4 donors, about 4 of 10 teams really have less than 60%. With 30 donors the plans are much closer to the truth. But still only about half of the teams reach 80%, because half of all estimates are too small.
#
# The green box uses a safer rule (Browne 1995): do not plan with the estimated noise, but with an upper confidence limit for it. With an 80% limit, about 80% of the teams reach the power they wanted. The price is a larger study: typically 26 donors per group and not 17.
#
# Better ways: take the noise from large public data of the same tissue, or plan with an upper limit. Also do not take the *effect* from the pilot (Module 43). Ask instead: which effect would be large enough to matter?
#
# ### Example 3: Samples get lost
#
# **Goal.** We need 17 donors per group. About 15% of the samples fail the quality control. How many do we recruit?

# %%
print(int(np.ceil(17 / (1 - 0.15))))

# %% [markdown]
# **What you see.** 20 per group. Divide by the part that survives; to add 15% (19.6) is not always enough.
#
# **The plan in the laboratory.** The best numbers do not help if all patients are measured on Monday and all controls on Tuesday (Modules 01 and 19). Put both groups in every batch, in random order, and write down who was measured when.

# %% [markdown]
# ## 6. What to do when
#
# | The question | What to buy |
# |---|---|
# | a difference between groups, genes with many counts | donors |
# | a difference in genes with few counts | donors, and enough cells |
# | a difference inside a rare cell type | enough cells, or enrich the type first |
# | is there a rare type at all? | cells |
# | a list of genes from bulk RNA-seq | at least 6 donors per group, 12 or more for small changes (Schurch et al. 2016) |
# | the noise is not known | public data, or a pilot with an upper limit |
# | no formula fits | simulate your whole analysis, as in section 4 and Module 40 |

# %% [markdown]
# ## What to take away
#
# 1. Say the question first. It decides the design.
# 2. Cells help until the floor. The floor needs donors.
# 3. Few reads for many cells are usually better than many reads for few cells.
# 4. A small study finds only a part of the changed genes, mostly the large ones.
# 5. A small pilot gives a bad estimate of the noise. Plan for that.
#
# ## Sources
#
# - Browne RH (1995). On the use of a pilot sample for sample size determination. *Statistics in Medicine* 14(17):1933-1940. [doi](https://doi.org/10.1002/sim.4780141709)
# - Button KS, et al. (2013). Power failure: why small sample size undermines the reliability of neuroscience. *Nature Reviews Neuroscience* 14(5):365-376. [doi](https://doi.org/10.1038/nrn3475)
# - Davis A, Gao R, Navin NE (2019). SCOPIT: sample size calculations for single-cell sequencing experiments. *BMC Bioinformatics* 20:566. [doi](https://doi.org/10.1186/s12859-019-3167-9)
# - Mandric I, et al. (2020). Optimized design of single-cell RNA sequencing experiments for cell-type-specific eQTL analysis. *Nature Communications* 11:5504. [doi](https://doi.org/10.1038/s41467-020-19365-w)
# - Schmid KT, et al. (2021). scPower accelerates and optimizes the design of multi-sample single cell transcriptomic studies. *Nature Communications* 12:6625. [doi](https://doi.org/10.1038/s41467-021-26779-7)
# - Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
# - Zhang MJ, Ntranos V, Tse D (2020). Determining sequencing depth in a single-cell RNA-seq experiment. *Nature Communications* 11:774. [doi](https://doi.org/10.1038/s41467-020-14482-y)
#
# **Next:** [Applied 45 Longitudinal causal inference](45_longitudinal_causal.ipynb).
