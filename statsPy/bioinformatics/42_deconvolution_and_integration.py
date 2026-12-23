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
# # Applied 42: Mixtures, batches and zeros
#
# **Curriculum link:** Topic 42, equations (42.1)-(42.6)
# ([Topic 42](../../../docs/topics/topic-42-deconvolution-integration-and-zero-inflation.md))
# **Core modules used:** 11 (similar predictors), 13 (count models), 19 (batches), 21 (single cells), 26 (shares).
#
# **Reading order:** step 66 of 72, about 75 minutes.
# **Next:** [Applied 43 Statistical genetics](43_advanced_statistical_genetics.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Module 27 a spot was a mixture of cells. In Module 19 we removed batches. In Module 13 we met counts with many zeros. In this module these three come back together, because every larger single-cell project meets them:
#
# 1. Which cells are in my tissue sample? (**[deconvolution](../../../docs/terms/deconvolution.md)**)
# 2. Can I put cells from two labs on one map? (**integration**)
# 3. Most of my numbers are zero. Is something missing? (**zeros**)
#
# There are many programs for this. A comparison for the second question alone tested 68 combinations of methods (Luecken et al. 2022). Each program gives an answer, mostly without a warning. So for each we ask: when is the answer wrong, and how would we notice?

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | mixture by [least squares](../../../docs/terms/least-squares.md), eqs. (42.1)-(42.2) | a simple update rule |
# | three ways to get wrong mixtures | similar types, log values, a missing type |
# | [mutual nearest neighbours](../../../docs/terms/batch-integration.md), eq. (42.3) | distances between two batches |
# | two scores for a map | mixing and biology |
# | are there too many zeros? eqs. (42.4)-(42.5) | compare with the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) |
# | "talking" cells, eq. (42.6) | shuffling labels |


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
from biostat import plots                # course library

course.setup("42_deconvolution_and_integration")
rng = np.random.default_rng(42)

# %% [markdown]
# ## 1. Which cells are in the sample?
#
# A blood sample contains T cells, NK cells, B cells and monocytes. We measured the RNA of all of them together. From single-cell data we know the typical profile of each type. Then (eq. (42.1)):
#
# $$y = S w + \varepsilon, \qquad w_k \ge 0, \quad \sum_k w_k = 1$$
#
# where $y$ is the expression of all genes in the sample, $S$ is the table of profiles (genes x cell types), $w_k$ is the part of cell type $k$, and $\varepsilon$ is noise. We look for the $w$ with the smallest squared error (eq. (42.2)).
#
# This is a regression (Module 11), but with two rules: no negative parts, and they add up to 1.

# %%
types = ["T cells", "NK cells", "B cells", "monocytes"]
genes = 200
profile = np.exp(rng.normal(2, 1, (genes, 1)) + rng.normal(0, 0.4, (genes, 4)))
for k, start in [(0, 0), (2, 40), (3, 80)]:
    profile[start:start + 40, k] *= 15                                                  # 40 marker genes for each type
profile[:, 1] = profile[:, 0] * np.exp(rng.normal(0, 0.25, genes))                      # NK cells are similar to T cells

def unmix(y, profile, rounds=3000):
    """Parts of each cell type (samples x types) by least squares, never negative, scaled to a sum of 1."""
    w = np.full((len(y), profile.shape[1]), y.mean() / profile.mean() / profile.shape[1])
    for _ in range(rounds):
        w = w * (y @ profile) / (w @ profile.T @ profile)                               # grows if more is needed, shrinks if less
    return w / w.sum(axis=1, keepdims=True)

truth = rng.dirichlet([3, 2, 2, 3], 60)
tissue = truth @ profile.T * np.exp(rng.normal(0, 0.15, (60, genes)))
estimate = unmix(tissue, profile)

fig, axes = plt.subplots(1, 4, figsize=(14, 3.6), sharex=True, sharey=True)
for k, ax in enumerate(axes):
    ax.scatter(truth[:, k], estimate[:, k], s=20, color=plots.PALETTE[["blue", "orange", "green", "red"][k]])
    ax.plot([0, 0.8], [0, 0.8], color="black", ls="--")
    ax.set(title=f"{types[k]}: average error {np.mean(np.abs(truth[:, k] - estimate[:, k])):.3f}", xlabel="true part")
axes[0].set_ylabel("estimated part")
course.show(fig, "four_cell_types")

# %% [markdown]
# **What you see.** B cells and monocytes are close to the line. T and NK cells scatter much more.
#
# **Why.** Their profiles are similar. A bit more T and a bit less NK gives nearly the same $y$. It is the problem of similar predictors from Module 11. Special methods such as MuSiC (Wang et al. 2019) give more weight to genes that behave the same in all people, and do better with related cell types.

# %% [markdown]
# ### Example 1: A mixture by hand
#
# **Goal.** Three genes have the profiles $(10, 0, 5)$ in cell type A and $(0, 10, 5)$ in type B. The sample shows $(3, 7, 5)$. What is the mixture?

# %%
print(unmix(np.array([[3, 7, 5]]), np.array([[10, 0], [0, 10], [5, 5]])).round(2))

# %% [markdown]
# **What you see.** 30% A and 70% B.
#
# **Why.** Gene 1 comes only from A, so $10w = 3$. Gene 2 comes only from B. Gene 3 is the same in both and tells us nothing. Good marker genes are high in one type and low in the others.
#
# Now we make two common mistakes on purpose: we use log values, or we forget a cell type. We also try one honest solution: report T and NK cells as one group.

# %%
def join(w):
    """T and NK cells as one group."""
    return np.column_stack([w[:, 0] + w[:, 1], w[:, 2:]])

def without_b(w):
    return w[:, [0, 1, 3]] / w[:, [0, 1, 3]].sum(axis=1, keepdims=True)

attempts = {"all correct": (estimate, truth),
            "log values": (unmix(np.log1p(tissue), np.log1p(profile)), truth),
            "B cells missing in the profiles": (unmix(tissue, profile[:, [0, 1, 3]]), without_b(truth))}
average_error = lambda w, true: np.mean(np.abs(w - true))
print(pd.DataFrame({name: [average_error(w, true), average_error(join(w), join(true))] for name, (w, true) in attempts.items()},
                   index=["T and NK separate", "T and NK joined"]).T.round(3).to_string())

fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharex=True, sharey=True)
for ax, (name, (w, true)) in zip(axes, attempts.items()):
    ax.scatter(true[:, -1], w[:, -1], s=20, color=plots.PALETTE["red"])
    ax.plot([0, 1], [0, 1], color="black", ls="--")
    ax.set(title=name, xlabel="true part of monocytes")
axes[0].set_ylabel("estimated part of monocytes")
course.show(fig, "three_attempts")

# %% [markdown]
# **What you see.** Look at the right column first. With everything correct the error is small. With log values it is two to three times as large: in the figure, small parts come out too big and large parts too small. Without B cells it is larger too.
#
# The left column hides this. There the confusion of T and NK cells is the main error, and the log values even look a bit better. One average number can hide a mistake, so look at each cell type.
#
# **Why.** Parts add up in counts, not in logs: the log of a sum is not the sum of the logs. And if a type is missing in the profiles, its RNA must be explained by the others, so their parts are wrong, even relative to each other. In a large comparison, Avila Cobos et al. (2020) found the same: use the linear scale, and a missing cell type makes the results much worse, with every method.
#
# Reporting T and NK cells together is honest and far more exact: the errors of the two cancel.
#
# One more rule: the parts are shares (Module 26). If one goes up, another *must* go down.

# %% [markdown]
# ## 2. One map for two batches
#
# Two labs measured the same kind of tissue. All cells of lab 2 are shifted (Module 19). We want one map. A simple idea is to move the average of lab 2 onto the average of lab 1. But lab 2 has no cells of type C, so the averages differ for a good reason.
#
# **Mutual nearest neighbours** (Haghverdi et al. 2018) are smarter. Take a pair of cells, one from each lab. If each is among the nearest neighbours of the other, they are probably the same kind of cell. The difference between the two shows the shift (eq. (42.3)):
#
# $$\delta_i = \frac{1}{|\mathcal{M}_i|}\sum_{j \in \mathcal{M}_i}(x_j - x_i)$$
#
# where $x_i$ is a cell of lab 2, $\mathcal{M}_i$ are its mutual neighbours in lab 1, and $\delta_i$ is the correction. It is then smoothed over nearby cells.

# %%
centre = np.array([[0, 0], [4, 0], [1.5, 2.4]])

def lab(counts, shift=(0, 0), activated=0):
    """Cells of the types A, B, C in two dimensions; `activated` moves type B, as a real biological change."""
    kind = np.repeat([0, 1, 2], counts)
    move = np.where(kind[:, None] == 1, [[0, activated]], 0)
    return centre[kind] + move + rng.normal(0, 0.45, (len(kind), 2)) + np.array(shift), kind

def mutual_neighbours(new, old, k=20):
    """Moves the cells `new` towards `old` (eq. (42.3)), smoothed over nearby cells, in 10 small rounds."""
    for _ in range(10):
        d = np.linalg.norm(new[:, None, :] - old[None, :, :], axis=2)
        close_new = d <= np.sort(d, axis=1)[:, [k - 1]]                                 # old cells near each new cell
        close_old = d <= np.sort(d, axis=0)[[k - 1], :]                                 # new cells near each old cell
        i, j = np.nonzero(close_new & close_old)
        weight = np.exp(-np.sum((new[:, None, :] - new[None, i, :]) ** 2, axis=2) / 2)
        new = new + weight @ (old[j] - new[i]) / weight.sum(axis=1, keepdims=True)
    return new

def two_scores(new, new_kind, old, old_kind, k=20):
    """Mixing: part of lab 1 among the k nearest cells of each new cell. Biology: do the k nearest cells of lab 1 have the same type?"""
    d = np.linalg.norm(new[:, None, :] - np.vstack([old, new])[None, :, :], axis=2)
    near = np.argsort(d, axis=1)[:, 1:k + 1]                                            # the first one is the cell itself
    near_old = np.argsort(d[:, :len(old)], axis=1)[:, :k]
    return np.mean(near < len(old)), np.mean(old_kind[near_old] == new_kind[:, None])

old, old_kind = lab([150, 150, 300])
new, new_kind = lab([240, 60, 0], shift=(1.2, -1.4))
versions = {"no correction": new, "same average": new - new.mean(axis=0) + old.mean(axis=0),
            "mutual neighbours": mutual_neighbours(new, old), "the true shift removed": new - np.array([1.2, -1.4])}

fig, axes = plt.subplots(1, 4, figsize=(16, 4), sharex=True, sharey=True)
colours = np.array([plots.PALETTE[c] for c in ("blue", "orange", "green")])
scores = {}
for ax, (name, cells) in zip(axes, versions.items()):
    ax.scatter(*old.T, s=10, c=colours[old_kind], alpha=0.35)
    ax.scatter(*cells.T, s=14, c=colours[new_kind], marker="^", edgecolor="black", lw=0.3)
    ax.set_title(name)
    scores[name] = two_scores(cells, new_kind, old, old_kind)
axes[0].set_ylabel("circles: lab 1, triangles: lab 2")
course.show(fig, "two_labs")
print(pd.DataFrame(scores, index=["mixing", "biology"]).T.round(2).to_string())

# %% [markdown]
# **What you see.** Blue is type A, orange B, green C.
#
# - **Same average:** the blue cells of lab 2 land between blue and green. Half of their neighbours in lab 1 now have the wrong type. The method "corrected" the missing type C.
# - **Mutual neighbours:** green cells find no partner, so most blue and orange cells go to the right place. It is not perfect: a trail of blue cells stays between the groups. On a real map such a trail could be taken for cells on their way from A to B (Module 41).
#
# The table has **two** scores. *Mixing*: how many of the 20 nearest cells come from lab 1? Compare it with the last row, the best possible value. *Biology*: do the 20 nearest cells of lab 1 have the same type? Always give both. One alone is easy to cheat: if you throw all cells on one point, the labs are perfectly mixed. Luecken et al. (2022) compared 68 combinations of methods with 14 such scores.

# %% [markdown]
# ### Example 2: When the method removes the discovery
#
# **Goal.** Lab 1 measured healthy people, lab 2 patients. In the patients, type B is really activated: these cells move up by 1.2. There is also a batch shift. What is left of the activation after the correction?

# %%
def activation_left(activated):
    old, old_kind = lab([150, 150, 300])
    new, new_kind = lab([240, 60, 0], shift=(1.2, -1.4), activated=activated)
    fixed = mutual_neighbours(new, old)
    difference = lambda cells: cells[new_kind == 1].mean(axis=0) - old[old_kind == 1].mean(axis=0)
    return difference(new - np.array([1.2, -1.4]))[1], difference(fixed)[1]

left = np.mean([activation_left(1.2) for _ in range(20)], axis=0)
print(f"true activation {left[0]:.2f}, after the correction {left[1]:.2f}")

# %% [markdown]
# **What you see.** The activation is gone.
#
# **Why.** The method cannot know which part of the difference is the lab and which part is the disease. If all patients come from lab 2, nobody can (Module 19). Only a design with patients and healthy people in *both* labs helps.
#
# Correction can also create errors where there was nothing to correct. Antonsson and Melsted (2025) tested eight methods. Most of them changed the data in measurable ways, MNN among the strongest; only Harmony (Korsunsky et al. 2019) did well in all tests. Tran et al. (2020) also recommend Harmony first. A practical rule: use the corrected values for the map and the clusters. For testing
# genes, go back to the raw counts and put the batch in the model (Module 21).

# %% [markdown]
# ## 3. Too many zeros?
#
# In single-cell data most counts are 0. For years people said "the zeros are missing values" and added a special part for them, the **[zero-inflated](../../../docs/terms/zero-inflation.md)** model (eq. (42.4)): with probability $\pi$ the count is 0, whatever the gene does.
#
# But a small average gives many zeros by itself. The negative binomial (Module 13) predicts (eq. (42.5)):
#
# $$\Pr(Y = 0) = \left(\frac{1/\phi}{1/\phi + \mu}\right)^{1/\phi}$$
#
# where $\mu$ is the average of the gene and $\phi$ the [dispersion](../../../docs/terms/dispersion.md).

# %% [markdown]
# ### Example 3: Zeros that nobody lost
#
# **Goal.** A gene has on average 0.1 molecules per cell and a dispersion of 0.5. How many cells show a zero?

# %%
mu, phi = 0.1, 0.5
print(f"{(1 / phi / (1 / phi + mu)) ** (1 / phi):.1%} zeros")

# %% [markdown]
# **What you see.** 90.7% zeros, and nothing is missing.
#
# Now 1000 cells and 400 genes. 360 genes are plain negative binomial. 40 genes are used by only one of two cell types, and are off in the other. We compare the zeros that we see with the zeros that the formula predicts.

# %%
cells, number = 1000, 400
average = np.exp(rng.uniform(np.log(0.05), np.log(15), number))
marker = np.arange(number) >= 360
kind = rng.integers(0, 2, cells)
mean = average * np.where(marker & (kind[:, None] == 0), 0.02, 1)
counts = rng.poisson(mean * rng.gamma(1 / phi, phi, (cells, number)))

def predicted_zeros(counts, phi):
    return (1 / phi / (1 / phi + counts.mean(axis=0))) ** (1 / phi)

def seen_zeros(counts):
    return np.mean(counts == 0, axis=0)

ordinary = counts[:, ~marker]
dispersion = np.median((ordinary.var(axis=0) - ordinary.mean(axis=0)) / ordinary.mean(axis=0) ** 2)      # one value for all genes
fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=True)
line = np.geomspace(0.03, 20, 100)
for ax, table, title in [(axes[0], counts, "all cells together"), (axes[1], counts[kind == 1], "only cell type 2")]:
    ax.scatter(table[:, ~marker].mean(axis=0), seen_zeros(table)[~marker], s=10, color=plots.PALETTE["grey"], label="ordinary genes")
    ax.scatter(table[:, marker].mean(axis=0), seen_zeros(table)[marker], s=16, color=plots.PALETTE["red"], label="genes of cell type 2")
    ax.plot(line, (1 / dispersion / (1 / dispersion + line)) ** (1 / dispersion), color="black", label="negative binomial")
    ax.plot(line, np.exp(-line), color=plots.PALETTE["blue"], ls="--", label="Poisson")
    ax.set(xscale="log", xlabel="average count of the gene", title=title)
axes[0].set_ylabel("part of zeros")
axes[0].legend()
course.show(fig, "zeros")
extra = [np.mean((seen_zeros(table) - predicted_zeros(table, dispersion))[marker]) for table in (counts, counts[kind == 1])]
print(f"zeros in total: {np.mean(counts == 0):.0%}; extra zeros of the marker genes: {extra[0]:.2f} in all cells, {extra[1]:.2f} within cell type 2")

# %% [markdown]
# **What you see.** The ordinary genes follow the black line: many zeros, all as predicted. On the left the red genes have more zeros than predicted. They look "zero-inflated". On the right, inside one cell type, the extra zeros are gone. They were biology: half of the cells do not use these genes.
#
# So look for cell types before you blame the machine. Sarkar and Stephens (2021) advise to start with a [Poisson](../../../docs/terms/poisson-distribution.md) model for the measurement, because it is simple and fits the data in general, and call words like "dropout" confusing. Jiang et al. (2022) discuss where real and technical zeros come from. Methods that read each molecule several times and do not count molecules (no [UMI](../../../docs/terms/umi.md)) can behave differently, so do this check with your own data.
#
# **Do not fill the zeros without need.** Some programs replace a zero by the average of similar cells. We do this with 100 genes that have nothing to do with each other.

# %%
def fill(counts, k=20):
    """Each cell becomes the average of its k nearest cells."""
    logs = np.log1p(counts)
    d = np.linalg.norm(logs[:, None, :] - logs[None, :, :], axis=2)
    return logs[np.argsort(d, axis=1)[:, :k]].mean(axis=1)

independent = rng.poisson(rng.gamma(2, 0.5, (400, 100)))
pair = np.triu_indices(100, 1)
before, after = (np.corrcoef(table.T)[pair] for table in (np.log1p(independent), fill(independent)))
print(f"pairs of genes with |r| > 0.2: before {np.mean(np.abs(before) > 0.2):.1%}, after filling {np.mean(np.abs(after) > 0.2):.1%}")

# %% [markdown]
# **What you see.** Before, no pair of genes looks connected. After, about 7% of the pairs do, and all of them are false.
#
# **Why.** Neighbours share their neighbours. So the filled values of similar cells are nearly copies of each other, and copies are not new data.
#
# Hou et al. (2020) tested 18 such methods. Most came closer to bulk data, but most did not improve the later steps, such as clusters and trajectories. They advise caution.

# %% [markdown]
# ## 4. Do two cell types talk to each other?
#
# Cell type $a$ makes a signal (the **ligand** $L$), cell type $b$ has the antenna (the **receptor** $R$). Many programs give such a pair a score (eq. (42.6)):
#
# $$C = \bar x_L^{(a)} \cdot \bar x_R^{(b)}$$
#
# where $\bar x_L^{(a)}$ is the average of the ligand in type $a$ and $\bar x_R^{(b)}$ the average of the receptor in type $b$. Is the score high? Compared with what? CellPhoneDB (Efremova et al. 2020) shuffles the labels of the cells.

# %%
kind = rng.integers(0, 3, 600)
special = rng.poisson(np.where(kind == 0, 5, 1)), rng.poisson(np.where(kind == 1, 5, 1))
everywhere = rng.poisson(6, 600), rng.poisson(6, 600)
score = lambda ligand, receptor, kind: ligand[kind == 0].mean() * receptor[kind == 1].mean()

fig, axes = plt.subplots(1, 2, figsize=(11, 3.6), sharey=True)
for ax, (ligand, receptor), title in [(axes[0], special, "a special pair"), (axes[1], everywhere, "two genes that are high everywhere")]:
    real = score(ligand, receptor, kind)
    chance = np.array([score(ligand, receptor, rng.permutation(kind)) for _ in range(999)])
    ax.hist(chance, 30, color=plots.PALETTE["grey"], label="shuffled labels")
    ax.axvline(real, color=plots.PALETTE["red"], lw=2.5, label="real labels")
    ax.set(title=title, xlabel="score")
    print(f"{title}: score {real:.1f}, p = {(1 + np.sum(chance >= real)) / 1000:.3f}")
axes[0].legend()
course.show(fig, "talking_cells")

# %% [markdown]
# **What you see.** The genes on the right have the higher score, but only because they are high everywhere. The shuffling shows that they are nothing special. On the left the score is far outside of the grey values.
#
# **What this does not show.** The test says: these two genes belong to these two cell types. It does not say that the cells are close to each other, that the protein is made, or that anything happens. And the 600 cells are not 600 patients (Module 21). Dimitrov et al. (2022) combined 16 lists of pairs with 7 methods: both choices changed the results strongly. Take the output as a list of ideas.

# %% [markdown]
# ## 5. What to do when
#
# | Situation | Do this |
# |---|---|
# | parts of cell types in tissue | linear scale, profiles from the same tissue, all types included; join types that look alike |
# | cells from several labs | correct for the map; report mixing *and* biology |
# | the batch is the same as the disease | no method helps; change the design |
# | testing genes after integration | raw counts, batch in the model |
# | many zeros | compare with the negative binomial, inside each cell type |
# | filling zeros | avoid before testing or networks |
# | ligand-receptor scores | shuffle labels; then check places (Module 27) and do an experiment |

# %% [markdown]
# ## What to take away
#
# 1. Deconvolution is a regression. Similar types cannot be separated well.
# 2. A missing cell type or log values make it wrong, without any warning.
# 3. A correction can remove the biology together with the batch.
# 4. Many zeros are normal for small averages.
# 5. A score needs a comparison: high compared with what?
#
# ## Sources
#
# - Antonsson SE, Melsted P (2025). Batch correction methods used in single-cell RNA sequencing analyses are often poorly calibrated. *Genome Research* 35(8):1832-1841. [doi](https://doi.org/10.1101/gr.279886.124)
# - Avila Cobos F, et al. (2020). Benchmarking of cell type deconvolution pipelines for transcriptomics data. *Nature Communications* 11:5650. [doi](https://doi.org/10.1038/s41467-020-19015-1)
# - Dimitrov D, et al. (2022). Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. *Nature Communications* 13:3224. [doi](https://doi.org/10.1038/s41467-022-30755-0)
# - Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R (2020). CellPhoneDB: inferring cell-cell communication from combined expression of multi-subunit ligand-receptor complexes. *Nature Protocols* 15(4):1484-1506. [doi](https://doi.org/10.1038/s41596-020-0292-x)
# - Haghverdi L, Lun ATL, Morgan MD, Marioni JC (2018). Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. *Nature Biotechnology* 36(5):421-427. [doi](https://doi.org/10.1038/nbt.4091)
# - Hou W, Ji Z, Ji H, Hicks SC (2020). A systematic evaluation of single-cell RNA-sequencing imputation methods. *Genome Biology* 21:218. [doi](https://doi.org/10.1186/s13059-020-02132-x)
# - Jiang R, Sun T, Song D, Li JJ (2022). Statistics or biology: the zero-inflation controversy about scRNA-seq data. *Genome Biology* 23:31. [doi](https://doi.org/10.1186/s13059-022-02601-5)
# - Korsunsky I, et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* 16(12):1289-1296. [doi](https://doi.org/10.1038/s41592-019-0619-0)
# - Luecken MD, et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods* 19(1):41-50. [doi](https://doi.org/10.1038/s41592-021-01336-8)
# - Sarkar A, Stephens M (2021). Separating measurement and expression models clarifies confusion in single-cell RNA sequencing analysis. *Nature Genetics* 53(6):770-777. [doi](https://doi.org/10.1038/s41588-021-00873-4)
# - Tran HTN, et al. (2020). A benchmark of batch-effect correction methods for single-cell RNA sequencing data. *Genome Biology* 21:12. [doi](https://doi.org/10.1186/s13059-019-1850-9)
# - Wang X, Park J, Susztak K, Zhang NR, Li M (2019). Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. *Nature Communications* 10:380. [doi](https://doi.org/10.1038/s41467-018-08023-x)
#
# **Next:** [Applied 43 Statistical genetics](43_advanced_statistical_genetics.ipynb).
