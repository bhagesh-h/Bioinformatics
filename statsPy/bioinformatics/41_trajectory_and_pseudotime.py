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
# # Applied 41: Pseudotime: putting cells in order
#
# **Curriculum link:** Topic 41, equations (41.1)-(41.3)
# ([Topic 41](../../../docs/topics/topic-41-trajectory-inference-and-pseudotime.md))
# **Core modules used:** 11 (curves), 13 (counts), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 18 (double dipping), 21 (single cells).
#
# **Reading order:** step 67 of 74, about 75 minutes.
# **Next:** [Applied 42 Deconvolution and integration](42_deconvolution_and_integration.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 21 each cell belonged to a type. But some cells are on the way from one state to another: a stem cell becomes a muscle cell. We cannot film this, because measuring the RNA destroys the cell. We only get a *photo* of many cells, each at another point of the way.
#
# Trapnell et al. (2014) had an idea: sort the cells by similarity. If the change is smooth, the sorted cells tell the story. The place in the order is called **[pseudotime](../../../docs/terms/pseudotime.md)**. In cells that became muscle they saw genes switch on and off in waves.
#
# There is a limit that no method can pass. Weinreb et al. (2018) showed that different processes can give exactly the same photo. So pseudotime is a good idea about the order, not a clock. And one old enemy waits for us again: **double dipping** (Module 18).

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | pseudotime: the nearest point on a curve, eq. (41.1) | PCA and a fitted curve |
# | which genes change along the way? eq. (41.2) | a [Poisson](../../../docs/terms/poisson-distribution.md) model, a [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio test |
# | why these [p-values](../../../docs/terms/p-value.md) are wrong, and how to repair them | splitting the counts |
# | is there a way at all? | the same method on islands and on noise |
# | RNA velocity, eq. (41.3) | two simple equations |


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
from biostat import decompose, plots                # course library

course.setup("41_trajectory_and_pseudotime")
rng = np.random.default_rng(41)

# %% [markdown]
# ## 1. Cells on the way
#
# We simulate 600 cells and 200 genes. Each cell has a true time between 0 (start) and 1 (end). Many cells wait in a middle stage: 60% of them are between 0.35 and 0.65. 40 genes change with time: they rise, fall, have a peak or a dip. Most of the change happens around the middle. 160 genes do not change. The counts are Poisson.
#
# Then we do what everybody does: divide by the total, take the log, and compute a PCA.

# %%
cells, number = 600, 200

def make_cells(changing=40):
    time = np.where(rng.uniform(size=cells) < 0.6, rng.uniform(0.35, 0.65, cells), rng.uniform(0, 1, cells))
    line, hill = 1.25 * np.tanh((time - 0.5) / 0.2), 0.8 * np.exp(-((time - 0.5) / 0.2) ** 2)
    shapes = [line, -line, hill, -hill]
    log_mean = rng.normal(1, 0.5, number) + np.column_stack([shapes[g % 4] if g < changing else np.zeros(cells) for g in range(number)])
    depth = np.exp(rng.normal(0, 0.3, cells))
    return time, rng.poisson(depth[:, None] * np.exp(log_mean))

def two_components(counts):
    return decompose.pca(np.log1p(1000 * counts / counts.sum(axis=1, keepdims=True)), scale=True)["scores"][:, :2]

time, counts = make_cells()
place = two_components(counts)

# %% [markdown]
# ## 2. Pseudotime: the nearest point on a curve
#
# Lay a smooth curve through the cloud of cells. The pseudotime of a cell is the place on the curve that is closest to it (eq. (41.1)):
#
# $$t_i = \arg\min_t \lVert z_i - g(t) \rVert^2$$
#
# where $z_i$ is the position of cell $i$ in the PCA plot and $g(t)$ is the point of the curve at place $t$. We find the curve step by step: start with the order along PC1, fit a curve, move each cell to its nearest point, and repeat. Slingshot (Street et al. 2018) does this too, with better curves and with branches.

# %%
def pseudotime(place, rounds=5):
    """Order of the cells between 0 and 1, and the curve."""
    t = stats.rankdata(place[:, 0]) / len(place)
    for _ in range(rounds):
        grid = np.linspace(t.min(), t.max(), 200)
        curve = np.column_stack([np.polyval(np.polyfit(t, place[:, k], 3), grid) for k in range(2)])
        walked = np.r_[0, np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]    # distance walked on the curve
        nearest = np.argmin(np.sum((place[:, None, :] - curve[None, :, :]) ** 2, axis=2), axis=1)
        t = walked[nearest] / walked[-1]
    return t, curve

order, curve = pseudotime(place)
if np.corrcoef(order, time)[0, 1] < 0:                                                  # which end is the start? the data do not say
    order = 1 - order
print(f"rank correlation with the true time: {stats.spearmanr(order, time)[0]:.2f}")

fig, axes = plt.subplots(1, 3, figsize=(15, 4))
for ax, colour, title in [(axes[0], time, "colour: true time"), (axes[1], order, "colour: pseudotime")]:
    dots = ax.scatter(place[:, 0], place[:, 1], c=colour, cmap="viridis", s=10)
    ax.set(xlabel="PC1", ylabel="PC2", title=title)
    fig.colorbar(dots, ax=ax)
axes[1].plot(curve[:, 0], curve[:, 1], color="black", lw=2.5)
axes[2].scatter(time, order, s=10, color=plots.PALETTE["blue"])
axes[2].plot([0, 1], [0, 1], color="black", ls="--")
axes[2].set(xlabel="true time", ylabel="pseudotime")
course.show(fig, "order_of_the_cells")

# %% [markdown]
# **What you see.** The cells lie on a bent path, and the curve follows it. The order is good. But look at the right plot: the points make an S and do not follow the dashed line. In the middle, pseudotime runs faster than real time; at both ends it is nearly standing still.
#
# **Why.** Pseudotime measures how far the *expression* moved, not how many hours went by. Equal steps in pseudotime are not equal times. And we had to say which end is the start. The data do not know it; you need for example a gene that is known to be active early.

# %% [markdown]
# ### Example 1: Many cells do not mean many hours
#
# **Goal.** In a photo, 60% of the cells are in stage B and 40% in stage A. All cells pass A first and then B, and new cells start all the time at the same rate. If the whole way takes 10 days, how long is stage B? And what if half of the cells die at the end of stage A?

# %%
print(f"nobody dies: stage B takes {0.6 * 10:.0f} days")
rate_a, rate_b = 1, 0.5                                                                 # cells entering each stage per day
print(f"half die:    B / A = {(0.6 / rate_b) / (0.4 / rate_a):.0f}, so stage B takes {10 * 3 / 4:.1f} days")

# %% [markdown]
# **What you see.** 6 days, or 7.5 days.
#
# **Why.** The number of cells in a stage is the number that enter per day times the days they stay. If fewer cells enter B, they must stay longer to make up 60%. The photo is the same in both cases. This is a small version of the limit of Weinreb et al.: without knowing about death and division, the photo does not tell the time.

# %% [markdown]
# ## 3. Which genes change along the way?
#
# For each gene we fit a smooth curve over pseudotime with a Poisson model (eq. (41.2)):
#
# $$\log\mathbb{E}[Y_{gi}] = \log s_i + \beta_{g0} + \beta_{g1}t_i + \beta_{g2}t_i^2 + \beta_{g3}t_i^3$$
#
# where $Y_{gi}$ is the count of gene $g$ in cell $i$, $s_i$ the [size factor](../../../docs/terms/size-factor.md) of the cell and $t_i$ its pseudotime. If the gene does not change, $\beta_{g1} = \beta_{g2} = \beta_{g3} = 0$. We compare both models with the [likelihood ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) (Module 13): 3 extra numbers, so a $\chi^2$ distribution with 3 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). The well-known tool tradeSeq (Van den Berge et al. 2020) uses more flexible curves and the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) distribution.

# %%
def curve_test(counts, t, steps=8):
    """p-value of each gene: does its Poisson mean follow a cubic curve in t? (eq. (41.2))"""
    size = counts.sum(axis=1) / counts.sum(axis=1).mean()
    x = np.column_stack([np.ones(len(t)), *[stats.zscore(t ** k) for k in (1, 2, 3)]])
    flat = np.outer(size, counts.sum(axis=0) / size.sum())
    beta = np.zeros((4, counts.shape[1]))
    beta[0] = np.log(flat[0] / size[0])
    for _ in range(steps):                                                              # Newton steps for all genes at once
        mean = size[:, None] * np.exp(np.clip(x @ beta, -20, 20))
        curvature = np.einsum("ci,cg,cj->gij", x, mean, x) + 1e-8 * np.eye(4)
        beta += np.linalg.solve(curvature, (x.T @ (counts - mean)).T[:, :, None])[:, :, 0].T
    mean = size[:, None] * np.exp(np.clip(x @ beta, -20, 20))
    gain = 2 * np.sum(counts * np.log(mean / flat) - (mean - flat), axis=0)
    return stats.chi2.sf(gain, 3)

p = curve_test(counts, order)
print(f"p < 0.05: {np.sum(p[:40] < 0.05)} of 40 changing genes, {np.sum(p[40:] < 0.05)} of 160 steady genes")

# %% [markdown]
# **What you see.** All changing genes are found. But too many steady genes are called as well: we expect 5% of 160, so 8, and we get about twice as many.
#
# What went wrong? We can see it best with cells that go nowhere.

# %% [markdown]
# ## 4. Double dipping, and how to stop it
#
# Now *no* gene changes. All 600 cells are the same kind; the differences are only Poisson noise. The method still gives an order. It builds the order from the noise of the genes, and then asks the same genes if they follow the order. Of course they do.
#
# We try three repairs:
#
# 1. **Split the cells.** Build the curve with half of the cells. Put the other cells on this curve and test only them.
# 2. **Split the genes.** Build the order with one half, test the other half.
# 3. **Split the counts** (Neufeld et al. 2023). Each molecule goes at random to table A or table B. For Poisson counts the two tables are independent. Build the order with A, test with B.

# %%
def scale_like(table, reference):
    return (table - reference.mean(axis=0)) / reference.std(axis=0)

def four_ways():
    _, y = make_cells(changing=0)
    same = curve_test(y, pseudotime(two_components(y))[0])

    logs = np.log1p(1000 * y / y.sum(axis=1, keepdims=True))
    first, second = np.arange(cells) < cells / 2, np.arange(cells) >= cells / 2
    loading = np.linalg.svd(scale_like(logs[first], logs[first]), full_matrices=False)[2][:2].T
    start, line = pseudotime(scale_like(logs[first], logs[first]) @ loading)
    walked = np.r_[0, np.cumsum(np.linalg.norm(np.diff(line, axis=0), axis=1))]
    nearest = np.argmin(np.sum(((scale_like(logs[second], logs[first]) @ loading)[:, None, :] - line[None, :, :]) ** 2, axis=2), axis=1)
    other_cells = curve_test(y[second], walked[nearest] / walked[-1])

    other_genes = curve_test(y[:, 100:], pseudotime(two_components(y[:, :100]))[0])

    table_a = rng.binomial(y, 0.5)
    other_counts = curve_test(y - table_a, pseudotime(two_components(table_a))[0])
    return same, other_cells, other_genes, other_counts

runs = [four_ways() for _ in range(10)]
names = ["no split", "split the cells", "split the genes", "split the counts"]
pooled = {name: np.concatenate([run[k] for run in runs]) for k, name in enumerate(names)}

fig, axes = plt.subplots(1, 4, figsize=(15, 3.4), sharey=True)
for ax, (name, values), colour in zip(axes, pooled.items(), ["red", "red", "blue", "blue"]):
    ax.hist(values, np.linspace(0, 1, 21), density=True, color=plots.PALETTE[colour])
    ax.axhline(1, color="black", ls="--")
    ax.set(title=f"{name}: {np.mean(values < 0.05):.0%} below 0.05", xlabel="p-value")
axes[0].set_ylabel("density")
course.show(fig, "double_dipping")
print({name: round(float(np.mean(values < 0.05)), 2) for name, values in pooled.items()})

# %% [markdown]
# **What you see.** Nothing changes here, so all four pictures should be flat, with 5% below 0.05. Without a split it is nearly 40%. Splitting the cells helps only a little: 15%. Splitting the genes or the counts gives the right 5%.
#
# **Why does splitting the cells not help?** Module 31 taught us to use new patients. But here the new cells must also get a pseudotime, and it is computed from their *own* genes. So each cell's noise is again on both sides. Neufeld et al. (2023) point out exactly this. Splitting the counts works for real changes too, and we can test all genes. The price: each table has only half of the counts. And it needs the
# Poisson assumption; Module 18 has the same idea for clusters.

# %% [markdown]
# ### Example 2: Splitting a count
#
# **Goal.** A gene has a mean of 6 molecules per cell. Split 100,000 counts by coin flips. What are the means of both tables, and their [correlation](../../../docs/terms/correlation.md)?

# %%
whole = rng.poisson(6, 100_000)
part_a = rng.binomial(whole, 0.5)
part_b = whole - part_a
print(f"means {part_a.mean():.2f} and {part_b.mean():.2f}, correlation {abs(np.corrcoef(part_a, part_b)[0, 1]):.2f}")

# %% [markdown]
# **What you see.** Both means are 3, and the correlation is 0.
#
# **Why.** This is a special property of the Poisson distribution. You might expect a negative correlation, since B gets what A does not get. But cells with a large total give more to both, and for the Poisson the two effects cancel exactly.

# %% [markdown]
# ## 5. Is there a way at all?
#
# The method never says "there is no path here". We give it three clouds: our path, three separate cell types, and pure noise.

# %%
_, noise = make_cells(changing=0)
island = rng.integers(0, 3, cells)
level = np.exp(rng.normal(1, 0.5, number) + np.where(rng.uniform(size=(3, number)) < 0.3, rng.normal(0, 1, (3, number)), 0))
islands = rng.poisson(level[island])

fig, axes = plt.subplots(1, 3, figsize=(15, 4))
for ax, (title, table) in zip(axes, {"a path": counts, "three separate cell types": islands, "noise": noise}.items()):
    z = two_components(table)
    t, line = pseudotime(z)
    ax.scatter(z[:, 0], z[:, 1], c=t, cmap="viridis", s=10)
    ax.plot(line[:, 0], line[:, 1], color="black", lw=2.5)
    logs = np.log1p(1000 * table / table.sum(axis=1, keepdims=True))
    observed, chance, _ = decompose.parallel_analysis(logs, rng, n_shuffles=20)
    ax.set(title=title, xlabel="PC1", ylabel="PC2")
    print(f"{title}: first component {observed[0] / chance[0]:.1f} times as large as in shuffled data")
course.show(fig, "three_clouds")

# %% [markdown]
# **What you see.** All three get a curve and a nice colour gradient. Only the first is a path. In the middle the curve jumps over empty space: there are no cells on the way, so nothing shows that one type becomes another. On the right there is no structure at all, and parallel analysis (Module 17) says so: the first component is no larger than in shuffled data.
#
# So before you order cells: check that there is structure, that there are cells *between* the groups, and that known early and late genes agree with the order. Saelens et al. (2019) compared 45 methods on 339 datasets. The best choice depended mostly on the size of the data and the shape of the path. If a path branches, tell the method.

# %% [markdown]
# ## 6. RNA velocity: where is a cell going?
#
# New RNA still contains pieces that are cut out later (*unspliced* RNA). La Manno et al. (2018) used this to see the direction. If a gene has much unspliced RNA compared with the finished RNA, it was just switched on. The model (eq. (41.3)):
#
# $$\frac{du}{dt} = \alpha - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s$$
#
# where $u$ and $s$ are the amounts of unspliced and spliced RNA, $\alpha$ is the speed of making RNA, $\beta$ of splicing and $\gamma$ of breaking it down. The **velocity** of the gene is $ds/dt$.

# %% [markdown]
# ### Example 3: When nothing moves
#
# **Goal.** A gene has $\alpha = 2$, $\beta = 1$ and $\gamma = 0.5$. At which $u$ and $s$ does nothing change?

# %%
alpha, beta, gamma = 2, 1, 0.5
print(f"u = {alpha / beta:.0f}, s = {alpha / gamma:.0f}, so u / s = {(alpha / beta) / (alpha / gamma)}")

# %% [markdown]
# **What you see.** $u = 2$ and $s = 4$. The ratio 0.5 is $\gamma/\beta$.
#
# **Why.** Set both derivatives to zero: $\alpha = \beta u$ and $\beta u = \gamma s$. So cells at rest lie on a line with the slope $\gamma/\beta$. Above the line the gene is going up, below it is going down. The method needs this line. What if two cell types break down the RNA at different speeds?

# %%
hours = np.arange(0, 20, 0.01)
u, s = np.zeros_like(hours), np.zeros_like(hours)
for i in range(1, len(hours)):                                                          # switched on at 0, switched off at 10
    u[i] = u[i - 1] + 0.01 * ((alpha if hours[i] < 10 else 0) - beta * u[i - 1])
    s[i] = s[i - 1] + 0.01 * (beta * u[i - 1] - gamma * s[i - 1])
seen = rng.choice(len(hours), 300)
rest = rng.integers(0, 2, 300)                                                          # two cell types at rest
level = rng.uniform(0.5, 2.5, 300)
rest_u, rest_s = level / beta, level / np.where(rest == 0, 0.35, 1.2)
wobble = lambda values: values * np.exp(rng.normal(0, 0.06, len(values)))

fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
for on, name, colour in [(True, "switched on", "red"), (False, "switched off", "blue")]:
    use = (hours[seen] < 10) == on
    axes[0].scatter(wobble(s[seen][use]), wobble(u[seen][use]), s=12, color=plots.PALETTE[colour], label=name)
axes[0].plot([0, 4.3], [0, 4.3 * gamma / beta], color="black", ls="--", label="nothing changes")
axes[0].set(title="one gene that is really changing", xlabel="spliced RNA", ylabel="unspliced RNA")
slope = np.sum(rest_u * rest_s) / np.sum(rest_s ** 2)
for kind, colour in [(0, "orange"), (1, "purple")]:
    axes[1].scatter(wobble(rest_s[rest == kind]), wobble(rest_u[rest == kind]), s=12, color=plots.PALETTE[colour], label=f"cell type {kind + 1}, at rest")
axes[1].plot([0, 7], [0, 7 * slope], color="black", ls="--", label="one line for all cells")
axes[1].set(title="two cell types, nothing is changing", xlabel="spliced RNA", ylabel="unspliced RNA", ylim=(0, 3))
for ax in axes:
    ax.legend(fontsize=9)
course.show(fig, "velocity")
velocity = rest_u * beta - slope * rest_s
print(f"called 'going up': {np.mean(velocity[rest == 1] > 0):.0%} of cell type 2, {np.mean(velocity[rest == 0] > 0):.0%} of cell type 1")

# %% [markdown]
# **What you see.** Left: the idea works. Cells that switch the gene on are above the line, cells that switch it off are below. Right: nothing changes in any cell. But one line does not fit both cell types. So the method says that every cell of type 2 is going up, and that every cell of type 1 is going down. The arrows look clear and are all wrong.
#
# Bergen et al. (2020) made a more flexible model for cells that never reach the rest state, and Bergen et al. (2021) collect cases where velocity fails. Gorin et al. (2022) tested the usual steps and argue for more careful methods. Use the arrows as an idea, and check them with real time points.

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | "are these cells on a path?" | check for structure (parallel analysis) and for cells between the groups |
# | the direction of the path | a known early gene, or samples from real time points |
# | which genes change? | split the counts; never test with the order those genes made |
# | speed, "takes longer" | not from pseudotime; you need real time |
# | patients against controls | compare patients, not cells (Module 21) |
# | velocity arrows | an idea to test, not a result |

# %% [markdown]
# ## What to take away
#
# 1. Pseudotime is an order, not a clock, and the data do not know the start.
# 2. The method always gives a path, also for islands and noise.
# 3. Genes that made the order will follow the order. This is double dipping.
# 4. Splitting cells does not help here. Splitting counts does.
# 5. RNA velocity needs strong assumptions. If they fail, the arrows look just as nice.
#
# ## Sources
#
# - Bergen V, Lange M, Peidli S, Wolf FA, Theis FJ (2020). Generalizing RNA velocity to transient cell states through dynamical modeling. *Nature Biotechnology* 38(12):1408-1414. [doi](https://doi.org/10.1038/s41587-020-0591-3)
# - Bergen V, Soldatov RA, Kharchenko PV, Theis FJ (2021). RNA velocity - current challenges and future perspectives. *Molecular Systems Biology* 17(8):e10282. [doi](https://doi.org/10.15252/msb.202110282)
# - Gorin G, Fang M, Chari T, Pachter L (2022). RNA velocity unraveled. *PLoS Computational Biology* 18(9):e1010492. [doi](https://doi.org/10.1371/journal.pcbi.1010492)
# - La Manno G, et al. (2018). RNA velocity of single cells. *Nature* 560(7719):494-498. [doi](https://doi.org/10.1038/s41586-018-0414-6)
# - Neufeld A, Gao LL, Popp J, Battle A, Witten D (2023). Inference after latent variable estimation for single-cell RNA sequencing data. *Biostatistics* 25(1):270-287. [doi](https://doi.org/10.1093/biostatistics/kxac047)
# - Saelens W, Cannoodt R, Todorov H, Saeys Y (2019). A comparison of single-cell trajectory inference methods. *Nature Biotechnology* 37(5):547-554. [doi](https://doi.org/10.1038/s41587-019-0071-9)
# - Street K, et al. (2018). Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. *BMC Genomics* 19:477. [doi](https://doi.org/10.1186/s12864-018-4772-0)
# - Trapnell C, et al. (2014). The dynamics and regulators of cell fate decisions are revealed by pseudotemporal ordering of single cells. *Nature Biotechnology* 32(4):381-386. [doi](https://doi.org/10.1038/nbt.2859)
# - Van den Berge K, et al. (2020). Trajectory-based differential expression analysis for single-cell sequencing data. *Nature Communications* 11:1201. [doi](https://doi.org/10.1038/s41467-020-14766-3)
# - Weinreb C, Wolock S, Tusi BK, Socolovsky M, Klein AM (2018). Fundamental limits on dynamic inference from single-cell snapshots. *PNAS* 115(10):E2467-E2476. [doi](https://doi.org/10.1073/pnas.1714723115)
#
# **Next:** [Applied 42 Deconvolution and integration](42_deconvolution_and_integration.ipynb).
