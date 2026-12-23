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
# # Applied 29: Gene sets: from a list of genes to a story
#
# **Curriculum link:** Topic 29, equations (29.1)-(29.7)
# ([Topic 29](../../../docs/topics/topic-29-functional-enrichment-and-pathway-statistics.md))
# **Core modules used:** 07 ([permutation tests](../../../docs/terms/permutation-test.md)), 08 (many tests), 01 ([design effect](../../../docs/terms/design-effect.md)), 11 (2 x 2 tables).
#
# **Reading order:** step 62 of 72, about 75 minutes.
# **Next:** [Applied 30 Networks and multivariate integration](30_networks_and_multiomics.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 20 ended with a list of genes that differ. A list of 300 names is hard to read. So we ask: do these genes have something in common? People have collected **[gene sets](../../../docs/terms/gene-set-and-enrichment.md)**: genes of one pathway, or genes with one function (the Gene Ontology, Ashburner et al. 2000).
#
# There is a second reason. Mootha et al. (2003) compared the muscles of people with and without diabetes. The differences of single genes were subtle. But the genes for burning sugar and fat with oxygen (oxidative phosphorylation) were *all together* a little lower. Only the set showed it.
#
# It is easy to do this wrong. Wijesooriya et al. (2022) read 186 papers with such an analysis. In 95% of those that used the simplest method (section 1), the comparison list was wrong or not described. 43% of the analyses did not correct for many tests.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | is the overlap larger than by chance? eq. (29.1) | `stats.hypergeom` |
# | many small changes, eq. (29.3) | the average t value of a set |
# | genes that move together, eq. (29.5) | the [variance inflation factor](../../../docs/terms/variance-inflation-factor.md) |
# | two different questions, eqs. (29.2)-(29.3) | shuffling samples or genes |
# | GSEA, eqs. (29.4), (29.6), (29.7) | a running sum |
# | long genes and overlapping sets | two traps |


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
from biostat import plots, testing                # course library

course.setup("29_gene_set_enrichment")
rng = np.random.default_rng(29)

# %% [markdown]
# ## 1. Is the overlap larger than by chance?
#
# We simulate 2000 genes in 10 treated and 10 untreated samples. There are 20 gene sets with 50 genes each:
#
# - **Set 1:** all 50 genes rise, but only a little (0.5 SD).
# - **Set 2:** 15 genes rise strongly (2.2 SD), the other 35 do nothing.
# - **Sets 3 to 8:** nothing changes, but the genes of a set move together from sample to sample ([correlation](../../../docs/terms/correlation.md) 0.3), as genes of a pathway do.
# - **Sets 9 to 20:** nothing changes, and the genes are independent.
#
# The other 1000 genes belong to no set. None of them changes.

# %%
number, size = 2000, 50
treated = np.repeat([0, 1], 10)
member = np.array([np.arange(number) // size == k for k in range(20)])                  # sets x genes
kinds = np.array(["set 1: many small", "set 2: few strong"] + ["moves together"] * 6 + ["independent"] * 12)

def experiment(change=True, together=0.3):
    data = rng.normal(size=(20, number))
    for k in range(2, 8):
        data[:, member[k]] = np.sqrt(together) * rng.normal(size=(20, 1)) + np.sqrt(1 - together) * data[:, member[k]]
    if change:
        data[10:, :50] += 0.5
        data[10:, 50:65] += 2.2
    return data

def t_values(data, group):
    a, b = data[group == 1], data[group == 0]
    return (a.mean(axis=0) - b.mean(axis=0)) / np.sqrt((a.var(axis=0, ddof=1) + b.var(axis=0, ddof=1)) / 10)

data = experiment()
t = t_values(data, treated)
p = 2 * stats.t.sf(np.abs(t), 18)
on_list = testing.bh_adjust(p) < 0.05
print(f"{on_list.sum()} genes on the list: {on_list[:50].sum()} from set 1, {on_list[50:100].sum()} from set 2, {on_list[100:].sum()} others")

# %% [markdown]
# The simplest method is the **over-representation** test. It asks: if I draw my list at random, how often do I get at least this overlap? (eq. (29.1))
#
# $$p = \Pr(X \ge k) = \sum_{x \ge k} \frac{\binom{K}{x}\binom{N-K}{n-x}}{\binom{N}{n}}$$
#
# where $N$ is the number of genes in the **universe**, $K$ the size of the set, $n$ the length of the list and $k$ the overlap. This is Fisher's exact test (Module 11).

# %%
# Saved in the course library as biostat/genesets.py
import numpy as np
from scipy import stats

def overlap_test(on_list, in_set, universe=None):
    """Chance of at least this overlap between a list and a set (eq. (29.1)); both are True/False per gene."""
    universe = len(on_list) if universe is None else universe
    return stats.hypergeom.sf(np.sum(on_list & in_set) - 1, universe, np.sum(in_set), np.sum(on_list))


# %% [markdown]
# ### Example 1: The overlap by hand
#
# **Goal.** 100 genes were tested. The list has 20 genes, the set has 10, and 5 genes are in both. What overlap do we expect by chance, and how surprising is 5?

# %%
first, second = np.arange(100) < 20, (np.arange(100) >= 15) & (np.arange(100) < 25)
print(f"expected {20 * 10 / 100:.0f}, found {np.sum(first & second)}, p = {overlap_test(first, second):.3f}")
print(f"the same with a universe of 1000 genes: expected {20 * 10 / 1000:.1f}, p = {overlap_test(first, second, 1000):.0e}")

# %% [markdown]
# **What you see.** We expect 2 genes, so 5 is a little surprising: $p = 0.025$. With a universe of 1000 genes the same overlap looks like a sensation.
#
# **Why.** The universe is the list of genes that *could* have come on the list. Genes that were never measured, or are not active in this tissue, could not. If we count them, every overlap looks large. This was the most common error in the survey of Wijesooriya et al.

# %%
def called(change, universe, studies=200, cut=0.05):
    """How often each set gets p < 0.05 when the list is all genes with p < 0.05."""
    result = np.zeros(20)
    for _ in range(studies):
        chosen = np.abs(t_values(experiment(change), treated)) > stats.t.ppf(0.975, 18)
        result += np.array([overlap_test(chosen, m, universe) < cut for m in member])
    return result / studies

rates = pd.DataFrame({f"universe {u}": called(True, u) for u in (2000, 20000)}).groupby(kinds).mean()
course.show_table(rates, digits=2)

# %% [markdown]
# **What you see.** The table shows how often each kind of set is called, in 200 studies. With the right universe the sets without a change are rarely called: 1% if the genes are independent, about 8% if they move together. With a universe of 20,000 genes more than half of them are called, although nothing happens in them.

# %% [markdown]
# ## 2. Do not cut: use all genes
#
# A list has a hard border: a gene with $q = 0.049$ counts fully, one with 0.051 not at all. Many small changes, as in set 1, get lost. Better: take the $t$ value of *every* gene, and compare the average in the set with the average outside:
#
# $$z = \frac{\bar t_S - \bar t_{\text{rest}}}{s\sqrt{1/m + 1/(N-m)}}$$
#
# where $\bar t_S$ is the average $t$ in the set, $\bar t_{\text{rest}}$ the average outside, $s$ the SD of all $t$ values, $m$ the size of the set and $N$ the number of genes.
#
# But there is a catch: this formula assumes that the genes are independent of each other. We will check how often it is wrong when nothing changes.
#
# If the genes of a set move together, their average is much less certain. The [variance](../../../docs/terms/variance.md) is larger by the **variance inflation factor** (eq. (29.5)), our design effect from Module 01:
#
# $$\mathrm{VIF} = 1 + (m-1)\bar\rho$$
#
# where $\bar\rho$ is the average correlation between two genes of the set. CAMERA (Wu and Smyth 2012) estimates it from the data and puts it in the formula: $1/m$ becomes $\mathrm{VIF}/m$.

# %% [markdown]
# ### Example 2: A tiny correlation
#
# **Goal.** A set has 100 genes with an average correlation of only 0.05. How much too large is the simple $z$?

# %%
vif = 1 + (100 - 1) * 0.05
print(f"VIF {vif:.2f}, so z is {np.sqrt(vif):.1f} times too large")

# %% [markdown]
# **What you see.** The variance is 6 times larger, and $z$ is 2.4 times too large.
#
# **Why.** The small correlation is multiplied by the 99 other genes.

# %%
# Saved in the course library as biostat/genesets.py
def set_test(data, group, in_set, correct=True):
    """Is the average t value in the set different from the rest? data: samples x genes, group: 0/1.

    With correct=True the correlation between the genes is taken into account (eq. (29.5)). Returns the difference, the VIF and p."""
    data, group, in_set = np.asarray(data, dtype=float), np.asarray(group), np.asarray(in_set)
    n1, n0, m = np.sum(group == 1), np.sum(group == 0), np.sum(in_set)
    centre = np.where(group[:, None] == 1, data[group == 1].mean(axis=0), data[group == 0].mean(axis=0))
    sd = np.sqrt(np.sum((data - centre) ** 2, axis=0) / (n1 + n0 - 2))
    t = (data[group == 1].mean(axis=0) - data[group == 0].mean(axis=0)) / (sd * np.sqrt(1 / n1 + 1 / n0))
    residual = ((data - centre) / sd)[:, in_set]
    vif = np.sum(residual.sum(axis=1) ** 2) / ((n1 + n0 - 2) * m) if correct else 1.0
    difference = t[in_set].mean() - t[~in_set].mean()
    z = difference / (t.std(ddof=1) * np.sqrt(vif / m + 1 / np.sum(~in_set)))
    return {"difference": difference, "vif": vif, "p": 2 * stats.t.sf(abs(z), n1 + n0 - 2)}


# %%
def set_rates(change, studies=100):
    counts = np.zeros((20, 3))
    for _ in range(studies):
        d = experiment(change)
        chosen = testing.bh_adjust(2 * stats.t.sf(np.abs(t_values(d, treated)), 18)) < 0.05
        counts += [[overlap_test(chosen, m) < 0.05, *[set_test(d, treated, m, correct)["p"] < 0.05 for correct in (False, True)]] for m in member]
    return pd.DataFrame(counts / studies, columns=["list of genes", "simple z", "corrected z"]).groupby(kinds).mean()

nothing, something = set_rates(False), set_rates(True)
fig, ax = plt.subplots(figsize=(8, 3.8))
names = ["independent", "moves together", "set 1: many small", "set 2: few strong"]
values = pd.concat([nothing.loc[names[:2]], something.loc[names[2:]]])
for shift, column, colour in [(-0.27, "list of genes", "grey"), (0, "simple z", "red"), (0.27, "corrected z", "blue")]:
    ax.bar(np.arange(4) + shift, values[column], 0.25, color=plots.PALETTE[colour], label=column)
ax.axhline(0.05, color="black", ls="--")
ax.set_xticks(range(4), ["independent\n(no change)", "moves together\n(no change)", "set 1: many\nsmall changes", "set 2: few\nstrong changes"])
ax.set_ylabel("studies with p < 0.05")
ax.legend(loc="upper left")
course.show(fig, "genes_move_together")
print(values.round(2).to_string())

# %% [markdown]
# **What you see.** The strict list (adjusted p below 0.05) never finds set 1. The average $t$ value always does. But look at the genes that move together: nothing changes in them, and still the simple $z$ calls them in about 6 of 10 studies. With the correction this falls to about 5%, and the two real sets are still found every time.
#
# Goeman and Buhlmann (2007) warned about this early: tests that treat genes as independent units can be "wildly" wrong. The overlap test from section 1 has the same problem in a weaker form (1% against 8%).

# %% [markdown]
# ## 3. Two different questions
#
# There are two [null hypotheses](../../../docs/terms/null-and-alternative-hypothesis.md), and people mix them up:
#
# - **Self-contained** (eq. (29.2)): *no gene in this set changes*. Test: shuffle the **samples**.
# - **Competitive** (eq. (29.3)): *the genes in this set do not change more than other genes*. Test: compare with the **other genes**.
#
# Imagine a strong drug that changes nearly every second gene a little, up or down, in the whole cell. We test the 12 independent sets with both questions. Our measure is the average of $t^2$, because it counts changes in both directions.

# %%
def two_questions():
    effect = rng.normal(0, 1, number) * (rng.uniform(size=number) < 0.4)                # 40% of all genes change, in all sets alike
    d = rng.normal(size=(20, number)) + np.outer(treated, effect)
    score = t_values(d, treated) ** 2
    real = score.reshape(-1, size).mean(axis=1)[8:20]
    samples = np.array([(t_values(d, rng.permutation(treated)) ** 2).reshape(-1, size).mean(axis=1)[8:20] for _ in range(99)])
    genes = np.array([rng.permutation(score).reshape(-1, size).mean(axis=1)[8:20] for _ in range(99)])
    return [np.mean((1 + np.sum(null >= real, axis=0)) / 100 <= 0.05) for null in (samples, genes)]

answers = np.mean([two_questions() for _ in range(30)], axis=0)
print(f"sets called: shuffling samples {answers[0]:.2f}, shuffling genes {answers[1]:.2f}")

# %% [markdown]
# **What you see.** Shuffling the samples calls every set. Shuffling the genes calls about 5%. Both are right! Every set contains genes that change, but no set is special.
#
# So before you read "pathway X is significant", ask: compared with what? For a story about one pathway you usually want the second question. But shuffling genes also destroys their correlation (section 2), so use a corrected test such as CAMERA. ROAST (Wu et al. 2010) answers the first question also with very few samples.

# %% [markdown]
# ## 4. GSEA: walking down the list
#
# Gene Set Enrichment Analysis (Subramanian et al. 2005) is the best known method. Sort all genes by $t$ and walk from the top to the bottom. At each gene of the set go up, at each other gene go down. If the set sits at the top, the sum climbs high at the start. The highest point is the **enrichment score** (eq. (29.4)):
#
# $$\mathrm{ES} = \max_i \text{ (by size) of } \sum_{g_j \in S,\, j \le i} \frac{|r_j|}{N_R} - \sum_{g_j \notin S,\, j \le i}\frac{1}{N - N_S}, \qquad N_R = \sum_{g_j \in S}|r_j|$$
#
# where $r_j$ is the $t$ value of the gene $g_j$ at place $j$, $S$ the set, $N_S$ its size and $N$ the number of genes. The genes of the set before the highest point are the **leading edge**. They carry the signal.

# %%
# Saved in the course library as biostat/genesets.py
def running_sums(score, member):
    """The GSEA running sum (eq. (29.4), w = 1) of each set; member: sets x genes, True/False."""
    order = np.argsort(-score)
    inside = np.asarray(member)[:, order]
    up = inside * np.abs(score[order])
    return np.cumsum(up / up.sum(axis=1, keepdims=True) - ~inside / np.sum(~inside, axis=1, keepdims=True), axis=1)

def enrichment_scores(score, member):
    """The largest distance from zero of each running sum, with its sign."""
    sums = running_sums(score, member)
    return sums[np.arange(len(sums)), np.argmax(np.abs(sums), axis=1)]


# %%
sums = running_sums(t, member)
order = np.argsort(-t)
fig, axes = plt.subplots(1, 3, figsize=(14, 3.8), sharey=True)
for ax, k, colour in zip(axes, (0, 1, 12), ("red", "orange", "grey")):
    ax.plot(sums[k], lw=2, color=plots.PALETTE[colour])
    ax.vlines(np.flatnonzero(member[k][order]), -0.62, -0.5, color="black", lw=0.6)
    ax.axhline(0, color="black", lw=0.8)
    ax.set(title=["set 1: many small changes", "set 2: few strong changes", "set 13: no change"][[0, 1, 12].index(k)], xlabel="place in the sorted list")
axes[0].set_ylabel("running sum")
course.show(fig, "running_sums")

edge = order[: np.argmax(sums[1]) + 1]
edge = edge[member[1][edge]]
print(f"set 2: the leading edge has {len(edge)} genes; {np.sum(edge < 65)} of the 15 changed genes are in it")

# %% [markdown]
# **What you see.** The black lines show where the genes of the set are. In set 1 all are moved a bit to the left, and the curve makes a wide hill. In set 2 some genes sit at the very top, and the curve starts steeply. In set 13 the lines are spread evenly.
#
# How high must the hill be? Shuffle the **samples** many times and compute all scores again. Then:
#
# - The **normalised score** [NES](../../../docs/terms/normalised-enrichment-score.md) (eq. (29.6)) divides the ES by the average of the set's shuffled scores with the same sign. So sets of different size and correlation can be compared.
# - The **[FDR](../../../docs/terms/false-discovery-rate.md)** (eq. (29.7)) compares, for a value $\nu$, the part of the shuffled NES above $\nu$ with the part of the real NES above $\nu$.

# %%
real = enrichment_scores(t, member)
shuffled = np.array([enrichment_scores(t_values(data, rng.permutation(treated)), member) for _ in range(500)])
up = np.array([column[column > 0].mean() for column in shuffled.T])
down = np.array([-column[column < 0].mean() for column in shuffled.T])
nes, nes_shuffled = (np.where(x > 0, x / up, x / down) for x in (real, shuffled))

def gsea_fdr(value):
    side = np.sign(value)
    chance, seen = side * nes_shuffled[side * nes_shuffled > 0], side * nes[side * nes > 0]
    return min(1, np.mean(chance >= abs(value)) / np.mean(seen >= abs(value)))

table = pd.DataFrame({"kind": kinds, "ES": real, "typical shuffled ES": np.where(real > 0, up, -down), "NES": nes, "FDR": [gsea_fdr(v) for v in nes]}, index=[f"set {k + 1}" for k in range(20)])
course.show_table(table.loc[table.NES.abs().sort_values(ascending=False).index].head(6), digits=2)
print("typical shuffled ES:", pd.Series(up).groupby(kinds).mean().round(2).to_dict())

# %% [markdown]
# **What you see.** Set 2 and set 1 have the highest NES and an FDR of 0. Behind them come sets without any change. Some of these have a high ES or even a low FDR by chance, so one analysis is not a proof.
#
# The last line shows why we need the NES. For independent genes a typical shuffled ES is 0.26. For genes that move together it is above 0.4: they go up or down the list as a group. So the same hill means less for them.
#
# The authors of GSEA suggest to look at all sets with an FDR below 25%. This is a rule for *finding ideas*: one in four of them may be false. Do not sell it as proof.

# %% [markdown]
# ## 5. Two traps: long genes and relatives
#
# **Long genes.** In RNA-seq a long gene gets more reads, so its change is easier to see. A set with many long genes then looks "enriched" in almost every study. We give each gene a length, and let 10% of all genes change, at random.

# %%
length = np.exp(rng.normal(0, 0.8, number))                                             # relative to a typical gene
longest = np.argsort(np.argsort(-length)) < 50
fifth = np.digitize(length, np.quantile(length, [0.2, 0.4, 0.6, 0.8]))

def length_study():
    effect = 1.0 * (rng.uniform(size=number) < 0.1)
    d = rng.normal(size=(20, number)) / np.sqrt(length) + np.outer(treated, effect)     # more reads, less noise
    chosen = np.abs(t_values(d, treated)) > stats.t.ppf(0.975, 18)
    return [overlap_test(chosen, longest) < 0.05, *[np.mean(chosen[(fifth == f) & (effect > 0)]) for f in range(5)]]

many = np.mean([length_study() for _ in range(200)], axis=0)
print("changed genes that are found, from the shortest to the longest fifth:", many[1:].round(2))
print(f"the set of the 50 longest genes is called in {many[0]:.0%} of the studies")

# %% [markdown]
# **What you see.** Of the changed genes we find 1 of 4 in the shortest fifth and more than 9 of 10 in the longest. The set of the longest genes has no more changes than any other set, but it is called in nearly 1 of 5 studies. GOseq (Young et al. 2010) corrects the overlap test for this. In their data of prostate cancer the results changed strongly.
#
# **Relatives.** Gene sets overlap, often heavily. Then one signal gives many "significant" sets.

# %% [markdown]
# ### Example 3: One finding, seven names
#
# **Goal.** We build six relatives of set 2. Each contains some of its genes and other genes that do not change. Test all, then test them again without the leading edge of set 2.

# %%
relatives = {"set 2": member[1].copy()}
for shared in (15, 12, 10, 8, 6, 5):
    relative = np.zeros(number, dtype=bool)
    relative[50:50 + shared] = True                                                     # genes that really change
    relative[rng.choice(np.arange(1000, 2000), 50 - shared, replace=False)] = True
    relatives[f"relative with {shared} shared genes"] = relative

without = np.ones(number, dtype=bool)
without[edge] = False
rows = {name: {"Jaccard index": np.sum(s & member[1]) / np.sum(s | member[1]), "p": overlap_test(on_list, s), "p without the leading edge": overlap_test((on_list & without)[without], (s & without)[without])} for name, s in relatives.items()}
course.show_table(pd.DataFrame(rows).T, digits=4)

# %% [markdown]
# **What you see.** All seven sets have small [p-values](../../../docs/terms/p-value.md). Without the leading edge of set 2 nothing is left. So this was one finding with seven names.
#
# **Why.** All of them share the same few genes. The Jaccard index says how similar two sets are: shared genes divided by all genes in both. It can be small, here 0.05, and the sets still tell the same story.
#
# Useful helpers: the 50 "hallmark" sets (Liberzon et al. 2015), made to have few repetitions; REVIGO (Supek et al. 2011), which reduces long lists of terms; and maps of overlapping sets (Reimand et al. 2019). Always report the leading genes, not only the names.

# %% [markdown]
# ## 6. What to do when
#
# | Situation | Do this |
# |---|---|
# | you have a value for each gene | use all of them (CAMERA, GSEA), do not cut |
# | you only have a list | overlap test; the universe is all genes that were tested |
# | few samples (3 against 3) | CAMERA or ROAST; there are too few ways to shuffle |
# | "compared with what?" | decide between self-contained and competitive before you start |
# | RNA-seq and a list | correct for the length of the genes (GOseq) |
# | many significant sets | adjust the p-values, look for shared leading genes |
# | a table with gene names | do not open it in Excel with default settings: about one in five papers with such tables has gene names turned into dates or numbers (Ziemann et al. 2016) |
#
# Which program is best? Geistlinger et al. (2021) compared 10 methods on 75 datasets, and Nguyen et al. (2019) 13 methods. No method is perfect, and most are [biased](../../../docs/terms/bias.md) when nothing changes. So report the method, the version of the sets, and the universe.

# %% [markdown]
# ## What to take away
#
# 1. The universe is what you tested, not the whole genome.
# 2. Many small changes together can be a clear signal.
# 3. Genes of a set move together. A test that forgets this finds things in noise.
# 4. Self-contained and competitive tests answer different questions.
# 5. Ten sets with the same leading genes are one finding.
#
# ## Sources
#
# - Ashburner M, et al. (2000). Gene ontology: tool for the unification of biology. *Nature Genetics* 25(1):25-29. [doi](https://doi.org/10.1038/75556)
# - Geistlinger L, et al. (2021). Toward a gold standard for benchmarking gene set enrichment analysis. *Briefings in Bioinformatics* 22(1):545-556. [doi](https://doi.org/10.1093/bib/bbz158)
# - Goeman JJ, Buhlmann P (2007). Analyzing gene expression data in terms of gene sets: methodological issues. *Bioinformatics* 23(8):980-987. [doi](https://doi.org/10.1093/bioinformatics/btm051)
# - Liberzon A, et al. (2015). The Molecular Signatures Database hallmark gene set collection. *Cell Systems* 1(6):417-425. [doi](https://doi.org/10.1016/j.cels.2015.12.004)
# - Mootha VK, et al. (2003). PGC-1alpha-responsive genes involved in oxidative phosphorylation are coordinately downregulated in human diabetes. *Nature Genetics* 34(3):267-273. [doi](https://doi.org/10.1038/ng1180)
# - Nguyen TM, Shafi A, Nguyen T, Draghici S (2019). Identifying significantly impacted pathways: a comprehensive review and assessment. *Genome Biology* 20:203. [doi](https://doi.org/10.1186/s13059-019-1790-4)
# - Reimand J, et al. (2019). Pathway enrichment analysis and visualization of omics data using g:Profiler, GSEA, Cytoscape and EnrichmentMap. *Nature Protocols* 14(2):482-517. [doi](https://doi.org/10.1038/s41596-018-0103-9)
# - Subramanian A, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS* 102(43):15545-15550. [doi](https://doi.org/10.1073/pnas.0506580102)
# - Supek F, Bosnjak M, Skunca N, Smuc T (2011). REVIGO summarizes and visualizes long lists of gene ontology terms. *PLoS ONE* 6(7):e21800. [doi](https://doi.org/10.1371/journal.pone.0021800)
# - Wijesooriya K, et al. (2022). Urgent need for consistent standards in functional enrichment analysis. *PLoS Computational Biology* 18(3):e1009935. [doi](https://doi.org/10.1371/journal.pcbi.1009935)
# - Wu D, et al. (2010). ROAST: rotation gene set tests for complex microarray experiments. *Bioinformatics* 26(17):2176-2182. [doi](https://doi.org/10.1093/bioinformatics/btq401)
# - Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* 40(17):e133. [doi](https://doi.org/10.1093/nar/gks461)
# - Young MD, Wakefield MJ, Smyth GK, Oshlack A (2010). Gene ontology analysis for RNA-seq: accounting for selection bias. *Genome Biology* 11:R14. [doi](https://doi.org/10.1186/gb-2010-11-2-r14)
# - Ziemann M, Eren Y, El-Osta A (2016). Gene name errors are widespread in the scientific literature. *Genome Biology* 17:177. [doi](https://doi.org/10.1186/s13059-016-1044-7)
#
# **Next:** [Applied 30 Networks and multivariate integration](30_networks_and_multiomics.ipynb).
