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
# # Applied 26: Microbiome: data that only knows shares
#
# **Curriculum link:** Topic 26, equations (26.1)-(26.6)
# ([Topic 26](../../../docs/topics/topic-26-microbiome-and-compositional-data.md))
# **Core modules used:** 02 (closing a composition), 07 ([permutation tests](../../../docs/terms/permutation-test.md)), 10 ([correlation](../../../docs/terms/correlation.md)), 18 (distances).
#
# **Reading order:** step 60 of 74, about 75 minutes.
# **Next:** [Applied 60 From reads to species - OTUs, ASVs and what can go wrong](60_reads_to_species.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In Modules 21 and 22 one cell type became more common, and the shares of all others went down although no cell was lost. There it was a side remark. In microbiome studies it is the main problem.
#
# We take a stool sample, sequence the bacterial DNA, and count the reads of each species. The machine gives us, say, 20,000 reads, no matter if the sample contained few or many bacteria. So the data only knows **shares**. Vandeputte et al. (2017) counted the bacterial cells as well: the number of
# microbes differs up to tenfold between healthy people. The usual data does not show this at all.
#
# We compare 20 patients and 20 controls. Because it is a simulation, we know the true numbers of bacteria, and can see what the shares hide.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | reads as a random draw from shares, eq. (26.1) | `rng.multinomial` |
# | ratios survive, shares do not: [clr](../../../docs/terms/centred-log-ratio.md), eq. (26.2) | `clr` |
# | which species differ? eq. (26.4) | the same test on four scales |
# | how diverse is a sample? eq. (26.5) | richness, Chao1, Shannon, rarefaction |
# | do whole communities differ? eq. (26.6) | [PERMANOVA](../../../docs/terms/permanova.md) and a test of the spread |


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
from biostat import decompose, plots, testing                # course library

course.setup("26_microbiome_compositional")
rng = np.random.default_rng(26)

# %% [markdown]
# ## 1. What sequencing sees
#
# Let $A_{dj}$ be the true amount of species $d$ in sample $j$. Sequencing draws $N_j$ reads at random, and each species gets reads according to its share (eq. (26.1)):
#
# $$(Y_{1j}, \dots, Y_{Dj}) \sim \mathrm{Multinomial}\!\left(N_j,\ \frac{A_{1j}}{\sum_d A_{dj}}, \dots, \frac{A_{Dj}}{\sum_d A_{dj}}\right)$$
#
# where $Y_{dj}$ are the reads of species $d$ and $D$ is the number of species. The total amount $\sum_d A_{dj}$ cancels. It is lost.
#
# In our patients the most common species blooms 20-fold, and 10 other species become 3 times as common. The other 89 species do not change at all.

# %%
samples, species = 40, 100
patient = np.repeat([0, 1], 20)
level = rng.normal(4, 1.5, species)
level[0] = 9                                                                            # the most common species
rise = np.concatenate([[np.log(20)], np.full(10, np.log(3)), np.zeros(89)])
changed = rise > 0

def one_study():
    amount = np.exp(level + rng.normal(0, 0.8, (samples, species)) + np.outer(patient, rise))
    amount = amount * (rng.uniform(size=amount.shape) > np.where(level < 3, 0.4, 0))    # rare species live only in some people
    depth = rng.integers(5000, 50001, samples)                                          # reads per sample; amounts are in thousand cells
    return amount, np.array([rng.multinomial(n, a / a.sum()) for n, a in zip(depth, amount)])

amount, counts = one_study()
share = counts / counts.sum(axis=1, keepdims=True)
steady = 11 + np.argmax(level[11:])                                                     # a common species that does not change

fig, axes = plt.subplots(1, 3, figsize=(15, 3.8))
parts = {"species 1 (blooms)": amount[:, 0], "10 species that rise": amount[:, 1:11].sum(axis=1), "89 species without change": amount[:, 11:].sum(axis=1)}
for ax, total, name in [(axes[0], 1, "true amount (million cells)"), (axes[1], amount.sum(axis=1), "share")]:
    bottom = np.zeros(2)
    for (label, values), colour in zip(parts.items(), ["red", "orange", "blue"]):
        height = [np.mean((values / total)[patient == g]) / (1000 if name.startswith("true") else 1) for g in (0, 1)]
        ax.bar(["controls", "patients"], height, bottom=bottom, color=plots.PALETTE[colour], label=label)
        bottom = bottom + height
    ax.set_ylabel(name)
axes[0].set_ylim(0, 1.45 * amount.sum(axis=1)[patient == 1].mean() / 1000)
axes[0].legend(fontsize=9, loc="upper left")
for x, values, colour in [(0, amount[:, steady] / 1000, "blue"), (2.5, 100 * share[:, steady], "blue")]:
    for g in (0, 1):
        axes[2].scatter(x + g + rng.uniform(-0.15, 0.15, 20), values[patient == g] / np.median(values[patient == 0]), s=16, color=plots.PALETTE[["blue", "red"][g]])
axes[2].set_yscale("log")
axes[2].set_xticks([0, 1, 2.5, 3.5], ["controls", "patients", "controls", "patients"], fontsize=9)
axes[2].set_xlabel("true amount                         share of the reads")
axes[2].set_ylabel("one steady species\n(median of the controls = 1)")
course.show(fig, "amount_and_share")

# %% [markdown]
# **What you see.** Left: the blue part is the same in both groups. Middle: as a share, the blue part shrinks strongly, because species 1 takes most of the reads. Right: one of the 89 steady species. Its amount is the same, its share falls.
#
# From shares alone you cannot decide between "species 1 bloomed" and "everything else died". Both give the same data. So first ask: is my question about shares or about amounts? For amounts you need one more measurement, such as counting the cells.

# %% [markdown]
# ## 2. Ratios survive
#
# One thing is not damaged. If species A has twice as many cells as species B, then it gets twice as many reads, whatever the others do. So we work with **ratios**. The centred log-ratio (**clr**, eq. (26.2)) compares each species with the average of all:
#
# $$\operatorname{clr}(x)_d = \log\frac{x_d}{g(x)}, \qquad g(x) = (x_1 x_2 \cdots x_D)^{1/D}$$
#
# where $g(x)$ is the geometric mean of the sample. Another way takes one species as the reference (alr, eq. (26.3)): $\log(x_d/x_D)$.

# %% [markdown]
# ### Example 1: clr by hand
#
# **Goal.** A sample has the counts 10, 20, 40. A second sample from the same person was sequenced 5 times deeper: 50, 100, 200. Compute the clr of both.

# %%
for x in (np.array([10, 20, 40]), np.array([50, 100, 200])):
    print(f"geometric mean {np.exp(np.mean(np.log(x))):.0f}, clr {np.round(np.log(x) - np.mean(np.log(x)), 2)}")

# %% [markdown]
# **What you see.** The same clr values, $-0.69$, 0 and 0.69, for both.
#
# **Why.** The depth multiplies all counts, and it cancels in the ratio.
#
# There is one problem: $\log 0$ does not exist, and these tables are full of zeros.

# %% [markdown]
# ### Example 2: What does a zero mean?
#
# **Goal.** A species has a true share of 1 in 10,000. How likely is it that we see no read at all, with 5,000 reads and with 50,000 reads?

# %%
for depth in (5000, 50000):
    print(f"{depth} reads: chance of a zero {(1 - 1e-4) ** depth:.1%}")

# %% [markdown]
# **What you see.** 61% and 0.7%.
#
# **Why it matters.** Many zeros only say "not enough reads". Silverman et al. (2020) compared models for zeros and found that simple count models are enough in most cases. For the clr we add a small number, here 0.5, to every count. Say which number you used, and try another one.

# %%
# Saved in the course library as biostat/community.py
import numpy as np
from scipy import stats

def clr(counts, pseudocount=0.5):
    """Centred log-ratio of each row (eq. (26.2)); counts: samples x species."""
    logs = np.log(np.asarray(counts, dtype=float) + pseudocount)
    return logs - logs.mean(axis=1, keepdims=True)


# %% [markdown]
# ## 3. Shares create friends
#
# Which bacteria live together? People compute correlations between all pairs of species. We look at the 40 most common species *without* a change. In truth they are independent of each other.

# %%
common = 11 + np.argsort(-level[11:])[:40]
pairs = np.triu_indices(40, 1)
tables = {"true amounts": np.log(amount + 1), "shares": share, "clr": clr(counts)}
correlations = {name: np.corrcoef(table[:, common].T)[pairs] for name, table in tables.items()}
print(pd.Series({name: r.mean() for name, r in correlations.items()}).round(2).to_string())

fig, ax = plt.subplots(figsize=(8.5, 3.6))
for (name, r), colour in zip(correlations.items(), ["grey", "red", "blue"]):
    ax.hist(r, np.linspace(-1, 1, 51), histtype="step", lw=2.5, color=plots.PALETTE[colour], label=name)
ax.axvline(0, color="black", ls="--")
ax.set_xlabel("correlation between two species")
ax.set_ylabel("pairs of species")
ax.legend()
course.show(fig, "false_friends")

# %% [markdown]
# **What you see.** With shares nearly all pairs look like friends. They only shrink together when species 1 blooms. With the clr most of this is gone.
#
# Friedman and Alm (2012) estimated for real data from the human body that the usual correlation gives 3 false pairs for each true one. Their method SparCC, and SPIEC-EASI (Kurtz et al. 2015), work with ratios instead.

# %% [markdown]
# ## 4. Which species differ?
#
# We test each species with a [t-test](../../../docs/terms/t-test.md), on four scales:
#
# 1. **shares**
# 2. **clr**
# 3. **corrected counts:** the idea of ANCOM-BC (Lin and Peddada 2020). In each sample all species are too low or too high by the same factor $d_j$, the sampling fraction (eq. (26.4)): $\ \mathbb{E}[\log Y_{dj}] = \log A_{dj} + \log d_j$. If most species do not change, the median over the species shows this factor, and we can remove it.
# 4. **amounts:** shares times a measured total number of cells (here with 10% error).
#
# Again one study is not enough to judge a method, so we take the average of 20.

# %%
rare = level < 3

def adjusted_p(table):
    p = stats.ttest_ind(table[patient == 1], table[patient == 0], equal_var=False).pvalue
    return testing.bh_adjust(np.where(np.isnan(p), 1, p))

def four_scales():
    amount, counts = one_study()
    share, logs = counts / counts.sum(axis=1, keepdims=True), np.log(counts + 0.5)
    factor = np.median(logs - logs.mean(axis=0), axis=1, keepdims=True)
    cells = amount.sum(axis=1, keepdims=True) * np.exp(rng.normal(0, 0.1, (samples, 1)))
    tables = {"shares": share, "clr": clr(counts), "corrected counts": logs - factor, "amounts": np.log(share * cells + 1)}
    hits = {name: adjusted_p(table) < 0.05 for name, table in tables.items()}
    return {name: [np.sum(h & changed), np.sum(h & ~changed & rare), np.sum(h & ~changed & ~rare)] for name, h in hits.items()}

studies = [four_scales() for _ in range(20)]
scales = pd.DataFrame({name: np.mean([s[name] for s in studies], axis=0) for name in studies[0]}, index=["truly changed (of 11)", "false, rare species", "false, common species"]).T
course.show_table(scales, digits=1)

fig, ax = plt.subplots(figsize=(8.5, 3))
ax.barh(scales.index, scales.iloc[:, 0], color=plots.PALETTE["green"], label="truly changed")
ax.barh(scales.index, scales.iloc[:, 1:].sum(axis=1), left=scales.iloc[:, 0], color=plots.PALETTE["red"], label="false")
ax.invert_yaxis()
ax.set_xlabel("species called different (average of 20 studies)")
ax.legend(loc="lower right")
course.show(fig, "four_scales")

# %% [markdown]
# **What you see.** On shares, about 75 of the 89 steady species are called different. All of them "fall", only because species 1 rises. The two ratio scales remove most of these errors, but not all. With the measured amounts there is about one false species, and most true ones are found.
#
# **Why do the ratio scales still fail?** In the patients the other species get far fewer reads. The correction lifts them up again. But a zero is a zero: it was replaced by 0.5, and it is lifted as well. So rare species look too high, and with them in the average, common species look a little too low. This is why many people remove very rare
# species first. Decide the limit before you look at the groups.
#
# **Real life is harder.** Nearing et al. (2022) ran 14 methods on 38 real datasets. The methods found drastically different sets of species. The authors recommend to use several methods and to trust what they agree on. For studies with more than two groups or repeated samples there is ANCOM-BC2 (Lin and Peddada 2024).

# %% [markdown]
# ## 5. How diverse is a sample?
#
# There are several numbers for the diversity inside one sample (eq. (26.5)):
#
# - **richness:** the number of species that were seen, $S$
# - **Chao1:** $S + \dfrac{f_1^2}{2 f_2}$, where $f_1$ species were seen exactly once and $f_2$ exactly twice. It adds a guess for the unseen species.
# - **Shannon:** $H = -\sum_d p_d \ln p_d$, where $p_d$ is the share of species $d$. High if many species have similar shares.
# - **Simpson:** $1 - \sum_d p_d^2$, the chance that two random reads come from different species.

# %% [markdown]
# ### Example 3: Diversity by hand
#
# **Goal.** Sample one has three species with the shares 0.5, 0.25 and 0.25. Compute Shannon and Simpson. In sample two we saw 30 species, 8 of them once and 4 twice. Compute Chao1.

# %%
p = np.array([0.5, 0.25, 0.25])
print(f"Shannon {-np.sum(p * np.log(p)):.2f}, Simpson {1 - np.sum(p ** 2):.3f}")
print(f"Chao1 {30 + 8 ** 2 / (2 * 4):.0f}")

# %% [markdown]
# **What you see.** 1.04, 0.625, and 38: we saw 30 species, and Chao1 expects about 8 more.

# %%
# Saved in the course library as biostat/community.py
def diversity(counts):
    """Richness, Chao1, Shannon and Simpson of one sample (eq. (26.5))."""
    counts = np.asarray(counts)
    counts = counts[counts > 0]
    p = counts / counts.sum()
    once, twice = np.sum(counts == 1), np.sum(counts == 2)
    unseen = once ** 2 / (2 * twice) if twice > 0 else once * (once - 1) / 2
    return {"richness": len(counts), "chao1": len(counts) + unseen, "shannon": -np.sum(p * np.log(p)), "simpson": 1 - np.sum(p ** 2)}

def rarefy(counts, depth, rng):
    """Draw `depth` reads of one sample at random, without putting them back."""
    return rng.multivariate_hypergeometric(np.asarray(counts), depth)


# %% [markdown]
# All these numbers come from reads. What happens if one sample simply has more reads? We take one rich community with 300 species and draw fewer or more reads from it.

# %%
long_tail = np.exp(rng.normal(0, 2, 300))                                               # few common and many rare species
full = rng.multinomial(100_000, long_tail / long_tail.sum())
depths = [100, 300, 1000, 3000, 10_000, 30_000, 100_000]
curve = pd.DataFrame([pd.DataFrame([diversity(rarefy(full, n, rng)) for _ in range(10)]).mean() for n in depths], index=depths)

fig, axes = plt.subplots(1, 2, figsize=(12, 3.6))
axes[0].plot(depths, curve.richness, "o-", color=plots.PALETTE["blue"], label="richness")
axes[0].plot(depths, curve.chao1, "o-", color=plots.PALETTE["orange"], label="Chao1")
axes[0].axhline(300, color="black", ls="--", label="truth: 300 species")
axes[0].set_ylabel("species")
axes[0].legend()
axes[1].plot(depths, curve.shannon, "o-", color=plots.PALETTE["green"])
axes[1].set_ylim(0, 1.15 * curve.shannon.max())
axes[1].set_ylabel("Shannon")
for ax in axes:
    ax.set_xscale("log")
    ax.set_xlabel("reads")
course.show(fig, "reads_and_diversity")

# %% [markdown]
# **What you see.** The richness grows with every step. So a sample with more reads looks richer, with the same bacteria in it. Chao1 is closer to the truth, but with few reads it is still too low. Shannon becomes stable early, because it depends mostly on the common species.
#
# What does this do to a study? In the next cell both groups have the *same* kind of community, but the patients were sequenced 10 times deeper. We compare the groups directly, and after **rarefaction**: draw the same number of reads from each sample.

# %%
def depth_study():
    rows = []
    for g in patient:
        community = long_tail * np.exp(rng.normal(0, 0.5, 300))
        reads = rng.multinomial([3000, 30_000][g], community / community.sum())
        raw, even = diversity(reads), diversity(rarefy(reads, 3000, rng))
        rows.append({"richness": raw["richness"], "Chao1": raw["chao1"], "Shannon": raw["shannon"], "richness after rarefaction": even["richness"], "Shannon after rarefaction": even["shannon"]})
    table = pd.DataFrame(rows)
    return stats.ttest_ind(table[patient == 1], table[patient == 0]).pvalue < 0.05

alarms = pd.Series(np.mean([depth_study() for _ in range(100)], axis=0), index=["richness", "Chao1", "Shannon", "richness after rarefaction", "Shannon after rarefaction"])
print("false alarms:")
print(alarms.round(2).to_string())

# %% [markdown]
# **What you see.** Richness and Chao1 give a false alarm in every study. Shannon is hardly affected at this depth. After rarefaction all false alarms are near 5%.
#
# **Is it allowed to throw reads away?** There was a long dispute. McMurdie and Holmes (2014) called rarefying "inadmissible", mainly for finding *species that differ*, where it costs [power](../../../docs/terms/power.md). Schloss (2024) compared methods for *diversity* and found that rarefaction was the only one that controls for uneven depth, also when
# the depth differs between the groups. Willis (2019) prefers models that estimate the unseen species and their uncertainty. A practical rule: rarefy for diversity, not for testing single species.

# %% [markdown]
# ## 6. Do whole communities differ?
#
# Now the distance between two samples. With ratios the natural one is the **Aitchison distance**: the ordinary distance between the clr values (eq. (18.5)). A [PCA](../../../docs/terms/principal-component-analysis.md) of the clr values then shows a map of the samples.
#
# **PERMANOVA** tests if groups differ, using only distances $d_{ij}$ (eq. (26.6)). It compares the distances inside the groups with all distances:
#
# $$F = \frac{(\mathrm{SS}_{\text{total}} - \mathrm{SS}_{\text{within}})/(a-1)}{\mathrm{SS}_{\text{within}}/(N-a)}, \qquad \mathrm{SS}_{\text{total}} = \frac{1}{N}\sum_{i<j} d_{ij}^2, \qquad \mathrm{SS}_{\text{within}} = \sum_{g}\frac{1}{n_g}\sum_{i<j \text{ in } g} d_{ij}^2$$
#
# where $N$ is the number of samples, $a$ the number of groups and $n_g$ the size of group $g$. The [p-value](../../../docs/terms/p-value.md) comes from shuffling the group labels.

# %%
# Saved in the course library as biostat/community.py
def permanova(squared_distances, group, rng, shuffles=999):
    """PERMANOVA for groups 0, 1, ... from a matrix of squared distances (eq. (26.6)). Returns F, R squared and p."""
    group = np.asarray(group)
    n, a = len(group), group.max() + 1
    labels = np.vstack([group] + [rng.permutation(group) for _ in range(shuffles)])      # the first row is the real one
    within = sum(np.sum(((labels == g) @ squared_distances) * (labels == g), axis=1) / (2 * np.sum(group == g)) for g in range(a))
    total = squared_distances.sum() / (2 * n)
    f = ((total - within) / (a - 1)) / (within / (n - a))
    return {"f": f[0], "r2": 1 - within[0] / total, "p": np.mean(f >= f[0] * (1 - 1e-12))}

def spread_test(points, group):
    """Do the groups scatter differently? One-way ANOVA of the distances to the own centre."""
    points, group = np.asarray(points, dtype=float), np.asarray(group)
    distance = np.concatenate([np.linalg.norm(points[group == g] - points[group == g].mean(axis=0), axis=1) for g in range(group.max() + 1)])
    return stats.f_oneway(*[distance[np.sort(group) == g] for g in range(group.max() + 1)]).pvalue


# %%
def squared_distances(points):
    return np.sum((points[:, None, :] - points[None, :, :]) ** 2, axis=2)

ratios = clr(counts)
result = permanova(squared_distances(ratios), patient, rng)
print(f"PERMANOVA: F = {result['f']:.1f}, R squared = {result['r2']:.2f}, p = {result['p']:.3f}")
scores = decompose.pca(ratios)["scores"]

fig, ax = plt.subplots(figsize=(6.5, 4.2))
for g, (name, colour) in enumerate([("controls", "blue"), ("patients", "red")]):
    ax.scatter(scores[patient == g, 0], scores[patient == g, 1], s=30, color=plots.PALETTE[colour], label=name)
ax.set_xlabel("PC1 of the clr values")
ax.set_ylabel("PC2")
ax.legend()
course.show(fig, "map_of_samples")

# %% [markdown]
# **What you see.** The groups differ, and the test sees it. $R^2$ says which part of all variation belongs to the groups. Always report it. A small p-value with $R^2 = 0.02$ means: real, but tiny.

# %% [markdown]
# ### Example 4: Different centre, or only different spread?
#
# **Goal.** Two groups have the *same* centre, but one scatters twice as much. Patients can be like this: each one is ill in an own way. What does PERMANOVA say? We try equal and unequal group sizes, 300 studies each.

# %%
def spread_study(n_wide, n_narrow):
    group = np.repeat([0, 1], [n_wide, n_narrow])
    points = rng.normal(0, 1, (len(group), 30)) * np.where(group == 0, 2, 1)[:, None]
    return [permanova(squared_distances(points), group, rng, shuffles=199)["p"] < 0.05, spread_test(points, group) < 0.05]

designs = {"20 wide, 20 narrow": (20, 20), "10 wide, 30 narrow": (10, 30), "30 wide, 10 narrow": (30, 10)}
spread = pd.DataFrame({name: np.mean([spread_study(*sizes) for _ in range(300)], axis=0) for name, sizes in designs.items()}, index=["PERMANOVA p < 0.05", "spread test p < 0.05"]).T
course.show_table(spread, digits=2)

# %% [markdown]
# **What you see.** The centre is the same, so PERMANOVA should give 5%. With equal groups it is close to that. If the *small* group is the wide one, 7 of 10 studies give a false alarm. If the *large* group is the wide one, there is no alarm at all, so the test would also miss real differences. The spread test sees the problem in every study.
#
# Alekseyenko (2016) describes the same: false alarms and lost power when the spread and the group sizes differ. He proposes a version of the test for this case. So plan equal groups, and always add a test of the spread. The usual one compares the distances to the centre of the own group (Anderson 2006).

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | a question about amounts | count the cells or measure the total DNA; shares are not enough |
# | correlations between species | a method for ratios (SparCC, SPIEC-EASI), never shares |
# | which species differ? | a method for compositions; compare at least two of them |
# | diversity | same number of reads for all samples (rarefaction); report the depth |
# | whole communities | Aitchison distance, PERMANOVA with $R^2$, and a test of the spread |
# | many zeros | say how you treated them; repeat with another choice |
# | comparing studies from different labs | careful: each protocol prefers some species (McLaren et al. 2019) |

# %% [markdown]
# ## What to take away
#
# 1. Sequencing gives shares. The total is lost.
# 2. If one species blooms, all other shares fall.
# 3. Ratios survive. Use log-ratios before correlations, distances and tests.
# 4. More reads look like more species.
# 5. PERMANOVA can react to a different spread, above all with unequal groups.
#
# ## Sources
#
# - Alekseyenko AV (2016). Multivariate Welch t-test on distances. *Bioinformatics* 32(23):3552-3558. [doi](https://doi.org/10.1093/bioinformatics/btw524)
# - Anderson MJ (2006). Distance-based tests for homogeneity of multivariate dispersions. *Biometrics* 62(1):245-253. [doi](https://doi.org/10.1111/j.1541-0420.2005.00440.x)
# - Friedman J, Alm EJ (2012). Inferring correlation networks from genomic survey data. *PLoS Computational Biology* 8(9):e1002687. [doi](https://doi.org/10.1371/journal.pcbi.1002687)
# - Kurtz ZD, et al. (2015). Sparse and compositionally robust inference of microbial ecological networks. *PLoS Computational Biology* 11(5):e1004226. [doi](https://doi.org/10.1371/journal.pcbi.1004226)
# - Lin H, Peddada SD (2020). Analysis of compositions of microbiomes with bias correction. *Nature Communications* 11:3514. [doi](https://doi.org/10.1038/s41467-020-17041-7)
# - Lin H, Peddada SD (2024). Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures. *Nature Methods* 21(1):83-91. [doi](https://doi.org/10.1038/s41592-023-02092-7)
# - McLaren MR, Willis AD, Callahan BJ (2019). Consistent and correctable bias in metagenomic sequencing experiments. *eLife* 8:e46923. [doi](https://doi.org/10.7554/eLife.46923)
# - McMurdie PJ, Holmes S (2014). Waste not, want not: why rarefying microbiome data is inadmissible. *PLoS Computational Biology* 10(4):e1003531. [doi](https://doi.org/10.1371/journal.pcbi.1003531)
# - Nearing JT, et al. (2022). Microbiome differential abundance methods produce different results across 38 datasets. *Nature Communications* 13:342. [doi](https://doi.org/10.1038/s41467-022-28034-z)
# - Schloss PD (2024). Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses. *mSphere* 9(2):e00354-23. [doi](https://doi.org/10.1128/msphere.00354-23)
# - Silverman JD, Roche K, Mukherjee S, David LA (2020). Naught all zeros in sequence count data are the same. *Computational and Structural Biotechnology Journal* 18:2789-2798. [doi](https://doi.org/10.1016/j.csbj.2020.09.014)
# - Vandeputte D, et al. (2017). Quantitative microbiome profiling links gut community variation to microbial load. *Nature* 551:507-511. [doi](https://doi.org/10.1038/nature24460)
# - Willis AD (2019). Rarefaction, alpha diversity, and statistics. *Frontiers in Microbiology* 10:2407. [doi](https://doi.org/10.3389/fmicb.2019.02407)
#
# **Next:** [Applied 60 From reads to species - OTUs, ASVs and what can go wrong](60_reads_to_species.ipynb).
