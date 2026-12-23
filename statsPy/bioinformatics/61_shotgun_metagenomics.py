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
# # Applied 61: Shotgun metagenomics - names, genomes and functions
#
# **Curriculum link:** Topic 61
# ([Topic 61](../../../docs/topics/topic-61-shotgun-metagenomics.md))
# **Core modules used:** 04 (counts), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 18 (clusters), 60 (reads to species).
#
# **Reading order:** step 62 of 74, about 60 minutes.
# **Next:** [Applied 27 Spatial omics: when neighbours are alike](27_spatial_omics.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 60 read one single gene, the [16S gene](../../../docs/terms/16s-rrna-gene.md), and used it as a name tag. That is cheap, but it tells us only *who* is there, and often not down to the species. **Shotgun sequencing** reads random pieces of *all* DNA in the sample. Now we can also ask what the bacteria are able to do, and even put together whole genomes. All DNA together is called the **metagenome**.
#
# New [power](../../../docs/terms/power.md) brings new mistakes. A famous study reported that each type of cancer has its own bacteria. Gihawi et al. (2023) analysed the same data again. Most of these bacteria were not in the samples at all. Millions of **human** reads had been counted as bacteria. We will rebuild this mistake below, and see how to notice it.

# %% [markdown]
# ## What you will learn
#
# | Question | Idea |
# |---|---|
# | From which species is this read? | short words ([k-mers](../../../docs/terms/k-mer.md)) and a database |
# | Which finds are false? | look where the reads lie in the genome |
# | Do shares of reads tell shares of cells? | no: genome sizes, eq. (61.1) |
# | How deep must we sequence? | coverage, eq. (61.2) |
# | How do we get a genome out of a mixture? | assembly and binning, eqs. (61.3) and (61.4) |
# | What can the bacteria do? | gene counts, and a trap with [correlations](../../../docs/terms/correlation.md) |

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
from scipy.cluster import hierarchy      # hierarchical clustering
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots                # course library

course.setup("61_shotgun_metagenomics")
rng = np.random.default_rng(61)

# %% [markdown]
# ## 1. Give each read a name
#
# A read has 100 bases or more. To compare millions of reads with thousands of genomes letter by letter is slow. The program Kraken 2 (Wood et al. 2019) uses a trick: cut everything into short words of $k$ bases, called **k-mers**. First make a list of all words in all known genomes. Then look up the words of each read.
#
# We make small genomes to see how it works:
#
# - **A1** and **A2** are two strains of one species. They differ at 0.5% of the bases.
# - **B** and **C** are other species.
# - **X** is a relative of C (10% different bases). X is **not in the database**.

# %%
K, READ = 21, 100

def random_genome(size):
    return rng.integers(0, 4, size)

def relative(genome, share):
    """A copy with this share of changed bases."""
    copy, where = genome.copy(), rng.random(len(genome)) < share
    copy[where] = (copy[where] + rng.integers(1, 4, where.sum())) % 4
    return copy

genomes = {"A1": random_genome(20000), "B": random_genome(20000), "C": random_genome(20000)}
genomes["A2"] = relative(genomes["A1"], 0.005)
genomes["X"] = relative(genomes["C"], 0.10)

def words(sequence):
    """All words of K bases, each written as one number."""
    return np.lib.stride_tricks.sliding_window_view(sequence, K) @ (4 ** np.arange(K))

database = {name: np.unique(words(genomes[name])) for name in ("A1", "A2", "B", "C")}

def draw_reads(genome, n):
    """n random reads, and where they start."""
    start = rng.integers(0, len(genome) - READ + 1, n)
    return genome[start[:, None] + np.arange(READ)], start

def name_reads(reads, database):
    """The genome that shares the most words with the read. Equal numbers: 'tie'. No word: 'no name'."""
    all_words = np.array([words(r) for r in reads])
    hits = np.array([np.isin(all_words, known).sum(axis=1) for known in database.values()])
    best = hits.max(axis=0)
    names = np.array(list(database))[hits.argmax(axis=0)]
    names = np.where((hits == best).sum(axis=0) > 1, "tie", names)
    return np.where(best == 0, "no name", names)

rows = {name: pd.Series(name_reads(draw_reads(genomes[name], 500)[0], database)).value_counts(normalize=True) for name in ("A1", "A2", "B", "C", "X")}
answers = pd.DataFrame(rows).T.reindex(columns=["A1", "A2", "B", "C", "tie", "no name"]).fillna(0)
print("reads of ... (row) get the name ... (column):\n" + answers.map("{:.0%}".format).to_string())

# %% [markdown]
# **What you see.**
#
# - **B** and **C**: all reads get the right name.
# - **A1** and **A2**: most reads are a tie. The two strains are the same in these pieces, so nobody can decide. Real programs then give the name of the group above: "species A".
# - **X**: it is not in the database. About 3 of 10 reads get no name, and that is right. But 7 of 10 get the name **C**, its relative.
#
# So a database never tells you "I do not know this species" clearly. This matters, because many species are unknown: Pasolli et al. (2019) put together more than 150,000 genomes from human samples. 77% of the species they found had no genome in the public databases before.

# %% [markdown]
# ## 2. Bacteria that are not there
#
# Now we rebuild the cancer story. We need two ingredients, both described by Gihawi et al. (2023):
#
# 1. A sample from a human tissue contains nearly only **human** DNA. People remove the human reads first, but this never works completely.
# 2. Some bacterial genomes in the database contain a small piece of human DNA **by mistake**.
#
# In our database, genome B gets a wrong piece of 400 human bases. The sample contains human DNA, some of species C, and **no B at all**.

# %%
human = random_genome(200000)
wrong_b = genomes["B"].copy()
wrong_b[7000:7400] = human[50000:50400]                                 # the mistake in the database
dirty = dict(database, B=np.unique(words(wrong_b)))

human_reads, _ = draw_reads(human, 100000)
c_reads, _ = draw_reads(genomes["C"], 200)
sample = np.vstack([human_reads, c_reads])
found = name_reads(sample, dirty)
print(pd.Series(found).value_counts().to_string())

# %% [markdown]
# **What you see.** Nearly all human reads get no name, as they should. But B is found, with about as many reads as the real species C. If tumours give more human DNA than healthy tissue, then B is "more common in cancer", with a tiny [p-value](../../../docs/terms/p-value.md).
#
# How could we notice? Look **where** the reads lie. Reads of a real species come from everywhere in its genome.

# %%
def positions(reads, genome):
    """Where in the genome does each read start? (first word that is found there)"""
    where = {w: i for i, w in enumerate(words(genome).tolist())}
    return np.array([next((where[w] - i for i, w in enumerate(words(r).tolist()) if w in where), -1) for r in reads])

fig, axes = plt.subplots(1, 2, figsize=(12, 3.4))
for ax, name, genome, colour in [(axes[0], "C", genomes["C"], "blue"), (axes[1], "B", wrong_b, "red")]:
    place = positions(sample[found == name], genome)
    ax.hist(place, 80, range=(0, 20000), color=plots.PALETTE[colour])
    covered = np.unique(np.concatenate([np.arange(max(p, 0), min(p + READ, 20000)) for p in place]))
    ax.set(title=f"{name}: {len(place)} reads cover {len(covered) / 20000:.0%} of the genome", xlabel="place in the genome", ylabel="reads")
course.show(fig, "where_the_reads_lie")

# %% [markdown]
# **What you see.** The reads of C are spread over the genome, and cover more than half of it. The reads of B are piled up in one place, the piece of human DNA, and cover only 3%. **Many reads, but little of the genome: a false find.** The program KrakenUniq (Breitwieser et al. 2018) uses this: it counts how many *different* words of a genome were seen.

# %% [markdown]
# ## 3. Large genomes get more reads
#
# Shotgun reads come from everywhere. So a species with a genome that is twice as long gets twice as many reads for each cell. With $c_k$ cells and the genome length $G_k$:
#
# $$
# \text{share of the reads}_k = \frac{c_k\,G_k}{\sum_j c_j\,G_j} \tag{61.1}
# $$
#
# ### Example 1: From reads to cells
#
# **Goal.** Two species have 2 and 6 million bases. We count 1,000 reads of the first and 3,000 of the second. Which one has more cells?

# %%
reads_seen, length = np.array([1000, 3000]), np.array([2.0, 6.0])
print("share of the reads:", reads_seen / reads_seen.sum(), "  share of the cells:", (reads_seen / length) / (reads_seen / length).sum())

# %% [markdown]
# **What you see.** Both have the same number of cells. Divide by the length first.
#
# Some programs report shares of the reads, others shares of the cells. Sun et al. (2021) show that comparing the two leads to wrong conclusions. Find out what your program reports, and write it down. MetaPhlAn (Blanco-Miguez et al. 2023) uses genes that exist only in one species, and reports shares of cells.

# %% [markdown]
# ## 4. How deep must we sequence?
#
# The **coverage** $C$ says how many reads lie on average over each base. With $N$ reads of length $R$ from one species, and a genome of length $G$:
#
# $$
# C = \frac{N\,R}{G}, \qquad \text{share of the genome that is seen} \approx 1 - e^{-C} \tag{61.2}
# $$
#
# The reads fall at random places, so the number of reads over one base follows a [Poisson](../../../docs/terms/poisson-distribution.md) distribution (Module 04). $e^{-C}$ is the chance of zero reads. (Lander and Waterman (1988) worked out this kind of mathematics for mapping genomes.) We check it, and then use it for a species with 4 million bases in samples of different depth.

# %%
for coverage in (0.5, 1, 3):
    _, start = draw_reads(genomes["C"], int(coverage * 20000 / READ))
    seen = np.zeros(20000, bool)
    for s in start:
        seen[s:s + READ] = True
    print(f"coverage {coverage}: seen {seen.mean():.0%}, formula {1 - np.exp(-coverage):.0%}")

total = np.geomspace(1e5, 1e9, 200)
fig, ax = plt.subplots(figsize=(8, 3.8))
for share, colour in [(0.1, "blue"), (0.01, "green"), (0.001, "orange"), (0.0001, "red")]:
    ax.plot(total, 1 - np.exp(-total * share * 150 / 4e6), color=plots.PALETTE[colour], lw=2, label=f"{share:.2%} of the reads")
ax.axhline(0.95, color="black", ls=":")
ax.set(xscale="log", xlabel="reads of 150 bases in the sample", ylabel="share of the genome seen")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "depth")
print(f"reads needed to see 95% of a genome: {np.log(20) * 4e6 / 150 / 0.01:,.0f} if the species has 1% of the reads, {np.log(20) * 4e6 / 150 / 0.001:,.0f} if it has 0.1%")

# %% [markdown]
# **What you see.** Each step to a ten times rarer species needs ten times more reads. A species with 1% of the reads needs about 8 million reads, one with 0.1% about 80 million.
#
# It depends on the question. To **count** the common species, few reads are enough: Hillmann et al. (2018) got good species and function profiles from human stool with only 0.5 million reads. To put together the **genomes** of rare species, you need very many. And remember the human reads: if 95% of the DNA is human, only 5% of your reads count.

# %% [markdown]
# ## 5. A genome out of a mixture
#
# Can we find the genome of a species that nobody knows? Yes, in two steps.
#
# **Assembly.** Reads that overlap are joined to longer pieces, called **contigs**. We get thousands of contigs from all species, mixed up. Assembly stops where the coverage has gaps, and where two strains are nearly the same.
#
# **Binning.** Which contigs belong together? Two hints: contigs of one genome have the same **coverage** in each sample, because they come from the same cells. And they have a similar **composition**, for example the share of the bases G and C. CONCOCT (Alneberg et al. 2014) and MetaBAT 2 (Kang et al. 2019) use such hints. A bin is called a **[MAG](../../../docs/terms/metagenome-assembled-genome.md)** (metagenome-assembled genome).
#
# We make contigs of five species in eight samples. Species 5 is rare, so 45% of its contigs are missing. Species 3 and 4 are relatives that always live together.

# %%
SPECIES, CONTIGS, SAMPLES = 5, 60, 8
log_amount = rng.normal(3, 1.0, (SPECIES, SAMPLES))
log_amount[3] = log_amount[2] + rng.normal(0, 0.05, SAMPLES)             # species 4 follows species 3
gc = np.array([0.35, 0.60, 0.48, 0.485, 0.42])

origin = np.repeat(np.arange(SPECIES), CONTIGS)
log_coverage = log_amount[origin] + rng.normal(0, 0.15, (len(origin), SAMPLES))
gc_contig = gc[origin] + rng.normal(0, 0.012, len(origin))
marker_contig = np.array([rng.integers(0, CONTIGS, 100) + s * CONTIGS for s in range(SPECIES)])      # 100 genes that each genome has once: on which contig?

present = ~((origin == 4) & (rng.random(len(origin)) < 0.45))
features = np.column_stack([log_coverage, gc_contig * 20])[present]      # 0.05 difference in GC counts like 1 on the log scale
bins = hierarchy.fcluster(hierarchy.linkage(features, "average"), 1.5, "distance")

fig, axes = plt.subplots(1, 2, figsize=(12, 4))
colours = [plots.PALETTE[c] for c in ("blue", "orange", "green", "red", "purple")]
for ax, value, title in [(axes[0], origin[present], "the truth: species"), (axes[1], bins - 1, "what we get: bins")]:
    ax.scatter(np.exp(log_coverage[present, 0]), gc_contig[present], s=14, color=[colours[v % 5] for v in value])
    ax.set(xscale="log", xlabel="coverage in sample 1", ylabel="share of G and C", title=title)
course.show(fig, "bins")
print("contigs in each bin:", np.bincount(bins)[1:])

# %% [markdown]
# **What you see.** Left: each species is a cloud. Right: the [clustering](../../../docs/terms/clustering.md) finds four bins, not five. Species 3 and 4 sit in one bin, because they look alike in every sample.
#
# With real data the left picture does not exist. How do we know if a bin is good? There are genes that nearly every bacterium has **exactly once**. The program CheckM (Parks et al. 2015) looks for such **marker genes**. In a simple form, with $M$ marker genes and $n_m$ copies of marker $m$ in the bin:
#
# $$
# \text{completeness} = \frac{1}{M}\sum_m I(n_m \ge 1) \tag{61.3}
# $$
#
# $$
# \text{contamination} = \frac{1}{M}\sum_m \max(n_m - 1,\ 0) \tag{61.4}
# $$
#
# A missing marker means a missing piece. A marker that appears twice means that a second genome is in the bin.

# %%
contig_number = np.flatnonzero(present)
rows = []
for b in np.unique(bins):
    here = contig_number[bins == b]
    copies = np.isin(marker_contig, here).sum(axis=0)                    # copies of each of the 100 markers in this bin
    complete, contaminated = np.mean(copies >= 1), np.mean(np.maximum(copies - 1, 0))
    quality = "high" if complete > 0.9 and contaminated < 0.05 else "medium" if complete >= 0.5 and contaminated < 0.10 else "low"
    rows.append((b, ", ".join(str(s + 1) for s in np.unique(origin[here])), f"{complete:.0%}", f"{contaminated:.0%}", quality))
print(pd.DataFrame(rows, columns=["bin", "true species", "completeness", "contamination", "quality"]).to_string(index=False))

# %% [markdown]
# **What you see.** Two bins are complete and clean. The rare species 5 is only about half there, but clean. The bin with species 3 and 4 has every marker twice: contamination of 100%. We could see all this **without** the column "true species".
#
# The names follow the standard of Bowers et al. (2017): *high quality* means more than 90% complete and less than 5% contaminated (they also ask for certain RNA genes). *Medium* means at least 50% complete and less than 10% contaminated. Relatives in one sample stay hard: in a large comparison of programs, related strains were still a problem for assembly and binning (Meyer et al. 2022).

# %% [markdown]
# ## 6. What can the bacteria do?
#
# Reads can also be matched to **genes** with a known function, for example "makes butyrate". Long genes get more reads, so divide by the length of the gene, as in RNA-seq. Two words of care:
#
# - DNA shows what the bacteria *could* do. Whether they do it needs RNA, proteins or metabolites.
# - The functions are shares again. All of Module 26 applies.
#
# Some programs **guess** the functions from 16S data: they know the species, and look up the genes of its relatives. To show that this works, people compared guess and measurement, and found high correlations. Sun et al. (2020) noticed a problem. We rebuild it: 40 samples, 500 functions. Our "guess" knows only the *average* sample, and **nothing** about the single person.

# %%
common = rng.normal(0, 1.5, 500)                                         # some functions are frequent in everybody, others rare
measured = common + rng.normal(0, 0.4, (40, 500))                        # each person differs a little (log scale)
guess = common + rng.normal(0, 0.4, (40, 500))                           # says nothing about the person

own = np.array([stats.spearmanr(guess[i], measured[i])[0] for i in range(40)])
other = np.array([stats.spearmanr(guess[i], measured[(i + 1) % 40])[0] for i in range(40)])
per_function = np.array([stats.spearmanr(guess[:, f], measured[:, f])[0] for f in range(500)])

fig, ax = plt.subplots(figsize=(8, 3.2))
for row, (values, colour) in enumerate([(own, "blue"), (other, "orange"), (per_function, "red")]):
    ax.scatter(values, row + rng.uniform(-0.2, 0.2, len(values)), s=8, color=plots.PALETTE[colour])
ax.axvline(0, color="black", ls="--")
ax.set_yticks(range(3), ["guess and the same person", "guess and ANOTHER person", "one function, over all persons"])
ax.invert_yaxis()
ax.set(xlim=(-0.6, 1), xlabel="rank correlation")
course.show(fig, "guessed_functions")
print(f"average correlation: same person {own.mean():.2f}, another person {other.mean():.2f}, one function over all persons {per_function.mean():.2f}")

# %% [markdown]
# **What you see.** The guess has a correlation above 0.9 with the right person, and **the same** with a wrong person. It is high because some functions are frequent in everybody. The third row asks the useful question: for one function, does the guess know which person has more of it? No.
#
# Sun et al. found this with real data: the correlations stayed high even after the values had been shuffled between the samples. In their better test, the guesses were reasonable for human samples and much worse for others. The general lesson: **check a correlation against a shuffled version** (Module 34).

# %% [markdown]
# ## 7. Which method for which question?
#
# | Question | 16S (Module 60) | Shotgun |
# |---|---|---|
# | Which genera are there, in many samples? | good and cheap | good |
# | Which species, which strains? | limited | better, if known in the database |
# | What can they do? | only a guess | yes, measured |
# | New genomes | no | yes, with many reads |
# | Samples with much human DNA (tissue, blood) | possible | most reads are lost; high risk of false finds |
#
# And in both cases:
#
# | Situation | Do this |
# |---|---|
# | a surprising species | look where its reads lie; look into the negative controls |
# | human samples | remove human reads carefully, with more than one reference; say how many remain |
# | shares | say if they are shares of reads or of cells |
# | genomes from bins | report completeness and contamination |
# | statistics on the table | everything from Module 26 |
#
# Quince et al. (2017) describe the whole way from the sample to the analysis.

# %% [markdown]
# ## What to take away
#
# 1. Shotgun sequencing reads all DNA. It shows species, genes and genomes.
# 2. A program can only find what is in its database. An unknown species gets the name of a relative.
# 3. Many reads in one place of a genome are a false find.
# 4. Long genomes get more reads. Shares of reads are not shares of cells.
# 5. Rare species need many reads. Completeness and contamination tell you how good a genome is.
# 6. A high correlation can come from what all samples have in common.
#
# ## Sources
#
# - Alneberg J, et al. (2014). Binning metagenomic contigs by coverage and composition. *Nature Methods* 11(11):1144-1146. [doi](https://doi.org/10.1038/nmeth.3103)
# - Blanco-Miguez A, et al. (2023). Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nature Biotechnology* 41(11):1633-1644. [doi](https://doi.org/10.1038/s41587-023-01688-w)
# - Bowers RM, et al. (2017). Minimum information about a single amplified genome (MISAG) and a metagenome-assembled genome (MIMAG) of bacteria and archaea. *Nature Biotechnology* 35(8):725-731. [doi](https://doi.org/10.1038/nbt.3893)
# - Breitwieser FP, Baker DN, Salzberg SL (2018). KrakenUniq: confident and fast metagenomics classification using unique k-mer counts. *Genome Biology* 19:198. [doi](https://doi.org/10.1186/s13059-018-1568-0)
# - Gihawi A, et al. (2023). Major data analysis errors invalidate cancer microbiome findings. *mBio* 14(5):e01607-23. [doi](https://doi.org/10.1128/mbio.01607-23)
# - Hillmann B, et al. (2018). Evaluating the information content of shallow shotgun metagenomics. *mSystems* 3(6):e00069-18. [doi](https://doi.org/10.1128/mSystems.00069-18)
# - Kang DD, et al. (2019). MetaBAT 2: an adaptive binning algorithm for robust and efficient genome reconstruction from metagenome assemblies. *PeerJ* 7:e7359. [doi](https://doi.org/10.7717/peerj.7359)
# - Lander ES, Waterman MS (1988). Genomic mapping by fingerprinting random clones: a mathematical analysis. *Genomics* 2(3):231-239. [PubMed](https://pubmed.ncbi.nlm.nih.gov/3294162/)
# - Meyer F, et al. (2022). Critical assessment of metagenome interpretation: the second round of challenges. *Nature Methods* 19(4):429-440. [doi](https://doi.org/10.1038/s41592-022-01431-4)
# - Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW (2015). CheckM: assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. *Genome Research* 25(7):1043-1055. [doi](https://doi.org/10.1101/gr.186072.114)
# - Pasolli E, et al. (2019). Extensive unexplored human microbiome diversity revealed by over 150,000 genomes from metagenomes spanning age, geography, and lifestyle. *Cell* 176(3):649-662. [doi](https://doi.org/10.1016/j.cell.2019.01.001)
# - Quince C, Walker AW, Simpson JT, Loman NJ, Segata N (2017). Shotgun metagenomics, from sampling to analysis. *Nature Biotechnology* 35(9):833-844. [doi](https://doi.org/10.1038/nbt.3935)
# - Sun S, Jones RB, Fodor AA (2020). Inference-based accuracy of metagenome prediction tools varies across sample types and functional categories. *Microbiome* 8:46. [doi](https://doi.org/10.1186/s40168-020-00815-y)
# - Sun Z, et al. (2021). Challenges in benchmarking metagenomic profilers. *Nature Methods* 18(6):618-626. [doi](https://doi.org/10.1038/s41592-021-01141-3)
# - Wood DE, Lu J, Langmead B (2019). Improved metagenomic analysis with Kraken 2. *Genome Biology* 20:257. [doi](https://doi.org/10.1186/s13059-019-1891-0)
#
# **Next:** [Applied 27 Spatial omics: when neighbours are alike](27_spatial_omics.ipynb).
