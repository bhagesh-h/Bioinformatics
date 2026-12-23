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
# # Case study 2: Real RNA-seq, from the count file to the results
#
# **Curriculum link:** Topics 8, 17, 19, 20
# ([Topic 20](../../../docs/topics/topic-20-bulk-rna-seq-differential-expression.md))
# **Core modules used:** 08 (many tests), 13 (separation), 14 (pairs), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 20 (RNA-seq).
#
# **Reading order:** step 64 of 72, about 60 minutes.
# **Next:** [Applied 41 Trajectory inference and pseudotime](../bioinformatics/41_trajectory_and_pseudotime.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** Module 20 built an RNA-seq analysis step by step, with data that we made ourselves. We always knew the truth. Now we have a **real experiment**, and nobody tells us the truth.
#
# **The experiment.** Dexamethasone is a cortisone-like drug. Such drugs are used against asthma. Himes et al. (2014) took muscle cells from the airways of four donors. Half of the cells of each donor got the drug for 18 hours, the other half did not. Then they counted the RNA. So we have 8 samples: 4 donors, each with and without the drug.
#
# Without the truth, how do we know that our analysis is right? We will use four checks:
#
# 1. Do the samples look like what the sample sheet says?
# 2. Do we find the genes that were found before?
# 3. Do we find *nothing* if we destroy the signal on purpose?
# 4. Does the standard program give the same answer?

# %% [markdown]
# ## What you will learn
#
# | Step | Python |
# |---|---|
# | read a count file and a sample sheet | `pd.read_csv`, checking that both fit together |
# | find wrong labels | genes of the Y chromosome, PCA |
# | use the pairs | donors in the design |
# | test your own analysis | swapping labels inside the pairs |
# | compare with the standard | `pydeseq2` |
# | write it down | a results table and a text for the methods section |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib
import warnings
import itertools                         # itertools: all combinations of swaps

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions
from pydeseq2.dds import DeseqDataSet    # pydeseq2: the standard program for RNA-seq
from pydeseq2.ds import DeseqStats
import course                            # course helpers: course.show(), course.show_table()
from biostat import plots, rnaseq        # course library

course.setup("C2_rnaseq_end_to_end")

# %% [markdown]
# ## 1. Read the files and look at them
#
# There are two files. The **count file** has one row for each gene and one column for each sample. The **sample sheet** says what each sample is. (The data come from the Bioconductor package `airway`. We removed genes without a single count, to keep the file small.)

# %%
folder = course_root / "data" / "real"
table = pd.read_csv(folder / "airway_counts.csv.gz", index_col="gene")
samples = pd.read_csv(folder / "airway_samples.csv")
symbol = table.pop("symbol")                                                            # the short name of each gene
print(table.head(3).to_string())
print(samples.to_string(index=False))
print("same samples in the same order:", list(table.columns) == list(samples["sample"]))

# %% [markdown]
# **What you see.** Whole numbers, and two files that fit together. Always check the order. If the columns and the sheet are in a different order, everything still runs, and every result is wrong.
#
# Now some simple numbers for each sample.

# %%
counts = table.to_numpy()
drug = (samples.drug == "yes").to_numpy()
look = samples.assign(million_reads=counts.sum(axis=0) / 1e6, genes_seen=(counts > 0).sum(axis=0),
                      share_of_top_10=np.sort(counts, axis=0)[-10:].sum(axis=0) / counts.sum(axis=0))
print(look.round(2).to_string(index=False))

# %% [markdown]
# **What you see.** 15 to 31 million reads per sample, a similar number of genes, and in no sample do a few genes take most of the reads. The samples have different sizes, so we will need [size factors](../../../docs/terms/size-factor.md). Nothing looks broken.

# %% [markdown]
# ## 2. Is each sample what the sheet says?
#
# Labels are often wrong. Toker et al. (2016) compared the sex in the sample sheet with the genes that show it, in many public human datasets. In 46% of the datasets at least one sample did not fit.
#
# We can do the same test. *XIST* is active in cells with two X chromosomes, so usually in cells of women. *RPS4Y1*, *DDX3Y* and *KDM5D* lie on the Y chromosome, so only cells of men have them. The paper of Himes et al. says that all four donors are **men**.

# %%
sex_genes = pd.DataFrame({name: counts[(symbol == name).to_numpy()].sum(axis=0) for name in ("XIST", "RPS4Y1", "DDX3Y", "KDM5D")})
print(pd.concat([samples, sex_genes], axis=1).to_string(index=False))

# %% [markdown]
# **What you see.** Three donors fit: thousands of reads from the Y chromosome, and no *XIST*. **Donor N061011 does not fit.** Both samples have thousands of *XIST* reads and nearly nothing from the Y chromosome. This is the pattern of a woman.
#
# **Why?** We cannot know from the data. Perhaps the text of the paper is wrong for this donor, perhaps the cells are not the cells that people thought. In your own work, you would now ask the laboratory.
#
# **Can we go on?** Yes, for our question. Both samples of N061011 show the same pattern, so they can still be a pair, and we compare each donor only with the same donor. But we should not write "four men".

# %% [markdown]
# ## 3. Remove genes without information, and make the samples comparable
#
# A gene with 3 reads in total cannot show anything. We keep genes with at least 10 reads in at least 4 samples, because each group has 4 samples. This rule does not look at who got the drug, so it is fair. Then we compute the size factors (Module 20): the typical ratio between a sample and the average sample.

# %%
kept = (counts >= 10).sum(axis=1) >= 4
names, counts = symbol[kept], counts[kept]
size = rnaseq.size_factors(counts)
print(f"{kept.sum():,} of {len(kept):,} genes stay")
print(samples.assign(size_factor=size.round(2)).to_string(index=False))

# %% [markdown]
# **What you see.** About half of the genes stay. The largest sample has a size factor of 1.4, the smallest 0.67. So a gene with the same activity has about twice as many reads in the largest sample.
#
# Now a map of the samples (PCA, Module 17), with the 500 genes that vary most.

# %%
logs = np.log2(counts / size + 1)
top = np.argsort(-logs.var(axis=1))[:500]
centred = (logs[top] - logs[top].mean(axis=1, keepdims=True)).T
left, strength, _ = np.linalg.svd(centred, full_matrices=False)
scores, part = left * strength, strength ** 2 / np.sum(strength ** 2)

fig, ax = plt.subplots(figsize=(7, 4.4))
for donor in samples.donor.unique():
    rows = np.flatnonzero(samples.donor == donor)
    ax.plot(scores[rows, 0], scores[rows, 1], color=plots.PALETTE["light"], zorder=0)
    ax.annotate(donor + "  ", scores[rows[0], :2], ha="right", va="center", fontsize=9)     # the first sample of each pair is the one without the drug
for value, colour, label in [(False, "blue", "without the drug"), (True, "red", "with the drug")]:
    ax.scatter(*scores[drug == value, :2].T, s=80, color=plots.PALETTE[colour], label=label)
ax.set(xlim=(-42, 36), xlabel=f"component 1 ({part[0]:.0%})", ylabel=f"component 2 ({part[1]:.0%})")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "map_of_samples")

# %% [markdown]
# **What you see.** Each line joins the two samples of one donor. All four lines go to the right and a little up, and they are nearly parallel. So the drug does something similar in every donor. The donors themselves lie at different heights: they differ from each other about as much as the drug changes them (30% and 33% of the variation).
#
# If a pair had been swapped, its line would go in the other direction. None does.

# %% [markdown]
# ## 4. Test every gene, and use the pairs
#
# The model has the drug *and* the donor (Module 14). So the two samples of the same donor are compared with each other. To see what this is worth, we also run it without the donors.

# %%
donors = pd.get_dummies(samples.donor, drop_first=True).to_numpy(float)
def design(treated):
    return np.column_stack([np.ones(8), treated, donors])

result = rnaseq.differential_expression(counts, design(drug)).set_index(names.index)
no_pairs = rnaseq.differential_expression(counts, design(drug)[:, :2])
result.insert(0, "symbol", names)

fig, axes = plt.subplots(1, 2, figsize=(12, 3.6), sharey=True)
for ax, r, title in [(axes[0], result, "with the donors"), (axes[1], no_pairs, "without the donors")]:
    ax.hist(r.p, 40, color=plots.PALETTE["blue"])
    ax.set(title=f"{title}: {np.sum(r.p_adjusted < 0.05):,} genes", xlabel="p-value")
axes[0].set_ylabel("genes")
course.show(fig, "p_values")
found = result.p_adjusted < 0.05
print(f"{found.sum():,} genes found at a false discovery rate of 5%; {np.sum(found & (result.log2_change.abs() > 1)):,} of them change more than 2-fold")

# %% [markdown]
# **What you see.** Left: many small [p-values](../../../docs/terms/p-value.md) and a flat floor. That is how it should look if many genes react and the rest do not (Module 08). Right: with the same data but without the donors, fewer than half as many genes are found. The donors differ from each other, and without them in the model this difference counts as noise.

# %% [markdown]
# ## 5. Check 1: the genes that were found before
#
# Himes et al. name seven genes that react to the drug: four that were well known (*DUSP1, KLF15, PER1, TSC22D3*) and three that were new (*C7, CCDC69, CRISPLD2*).

# %%
known = ["DUSP1", "KLF15", "PER1", "TSC22D3", "C7", "CCDC69", "CRISPLD2"]
check = result[result.symbol.isin(known)].assign(rank=result.p.rank().astype(int))
print(check[["symbol", "mean", "log2_change", "p_adjusted", "rank"]].sort_values("rank").to_string(index=False, float_format=lambda v: f"{v:.3g}"))

fig, ax = plt.subplots(figsize=(9, 4.6))
ax.scatter(result["mean"], result.log2_change, s=4, color=plots.PALETTE["light"], label="other genes")
ax.scatter(result["mean"][found], result.log2_change[found], s=4, color=plots.PALETTE["blue"], label="found")
ax.scatter(check["mean"], check.log2_change, s=45, color=plots.PALETTE["red"], label="named in the paper")
for place, row in zip(np.geomspace(150, 60000, 7), check.sort_values("mean").itertuples()):
    ax.annotate(row.symbol, (row.mean, row.log2_change), xytext=(place, 9), ha="center", fontsize=7, arrowprops=dict(arrowstyle="-", color=plots.PALETTE["grey"], lw=0.6))
ax.axhline(0, color="black", lw=0.8)
ax.set(xscale="log", xlabel="average count", ylabel="log2 change with the drug")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "all_genes")

# %% [markdown]
# **What you see.** All seven are found, all go up, and all are among the clearest results. This is a strong check.
#
# But the number of genes is different. The paper reports 316 genes at the same limit; we have more than ten times as many. It is the same experiment, but not the same analysis: the paper used the programs TopHat, Cufflinks and Cuffdiff, and we start from other counts and use another model. So "how many genes react?" has no single answer. The order of the genes and the size of the changes are much more stable than the number.
#
# Now look at the grey point at the very top. It has the largest change of all genes, and it is grey: *not found*. That is strange, so we look at it.
#
# ### Example 1: Look at the raw numbers of a gene
#
# **Goal.** Before you believe a gene, plot it. We take *CRISPLD2*, and the gene with the largest change that is *not* significant.

# %%
unsure = result[~found].log2_change.abs().idxmax()
fig, axes = plt.subplots(1, 2, figsize=(11, 3.6))
for ax, gene in zip(axes, [check.index[check.symbol == "CRISPLD2"][0], unsure]):
    values = (counts / size)[result.index.get_loc(gene)]
    for donor, colour in zip(samples.donor.unique(), ("blue", "orange", "green", "purple")):
        ax.plot([0, 1], values[samples.donor == donor], "o-", color=plots.PALETTE[colour], label=donor)
    ax.set_xticks([0, 1], ["without the drug", "with the drug"])
    ax.set(xlim=(-0.3, 1.3), ylim=(0, None), ylabel="count / size factor")
    ax.set_title(f"{result.symbol[gene]}: {result.log2_change[gene]:+.1f} on the log2 scale, adjusted p = {result.p_adjusted[gene]:.2g}", fontsize=9)
axes[1].legend(loc="center left", bbox_to_anchor=(1, 0.5))
course.show(fig, "two_genes")

# %% [markdown]
# **What you see.** Left: *CRISPLD2* goes up in every donor. Right: *ALOX15B* has **no read at all** without the drug, and about 90 to 230 with the drug, in every donor. This is as clear as it can be. And our method says p = 0.6. Our method is wrong here.
#
# **Why?** From zero to something is an infinite change. The estimate runs away (18 on the log2 scale is a factor of 300,000), and its [standard error](../../../docs/terms/standard-error.md) runs away too. The test divides one by the other, and gets a small number. This is **separation**, which we met in [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) (Module 13). Heinze and Schemper (2002) describe it there, and prefer [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio tests.
#
# ### Example 2: Repair the test for this gene
#
# **Goal.** Do not ask "how large is the change, compared with its error?". Ask "how much worse does the model fit *without* the drug?" ([likelihood ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md), Module 13):
#
# $$
# G = 2\,(\ell_{\text{with drug}} - \ell_{\text{without drug}})
# $$
#
# where $\ell$ is the log-likelihood of the fitted model. If the drug does nothing, $G$ follows a [chi-square distribution](../../../docs/terms/chi-square-distribution.md) with 1 degree of freedom.

# %%
row = [result.index.get_loc(unsure)]
spread = rnaseq.shrink_dispersions(counts, design(drug), size)["final"].to_numpy()[row]
def log_likelihood(columns):
    beta, _ = rnaseq.fit_genes(counts[row], columns, size, spread)
    expected = size * np.exp(np.clip(beta @ columns.T, -30, 30))
    return stats.nbinom.logpmf(counts[row], 1 / spread, 1 / (1 + spread * expected)).sum()

G = 2 * (log_likelihood(design(drug)) - log_likelihood(np.delete(design(drug), 1, axis=1)))
print(f"G = {G:.0f}, p = {stats.chi2.sf(G, 1):.1g}")
print("genes with only zeros in one group:", int(np.sum((counts[:, drug] == 0).all(axis=1) | (counts[:, ~drug] == 0).all(axis=1))))

# %% [markdown]
# **What you see.** Now the gene is one of the clearest. It is the only gene here with zeros in a whole group, so the rest of the table is fine. But we found the mistake only because we looked at the raw numbers of a strange result.

# %% [markdown]
# ## 6. Check 2: destroy the signal
#
# If the analysis is honest, it must find nothing when there is nothing. We cannot switch off the drug, but we can swap the labels inside a pair: for one donor we call the treated sample "untreated" and the other way round. With four donors there are eight different ways (the other eight are mirror images). One is the truth.

# %%
rows = []
for swap in itertools.product([False, True], repeat=3):
    swapped = samples.donor.map(dict(zip(samples.donor.unique(), (False,) + swap))).to_numpy()
    r = rnaseq.differential_expression(counts, design(np.where(swapped, ~drug, drug)))
    rows.append((sum(swap), np.sum(r.p_adjusted < 0.05)))
control = pd.DataFrame(rows, columns=["pairs swapped", "genes found"])
control["pairs swapped"] = np.minimum(control["pairs swapped"], 4 - control["pairs swapped"])   # 3 swapped = 1 swapped in the mirror
print(control.sort_values("pairs swapped").to_string(index=False))

# %% [markdown]
# **What you see.** With the true labels thousands of genes. With one wrong pair only a few dozen at most. With two wrong pairs, the drug is balanced between the groups, and we find nothing at all. This is what we want.
#
# It also shows how much *one* swapped pair costs: nearly everything. That is why we looked at the pairs first.

# %% [markdown]
# ## 7. Check 3: the standard program
#
# We built our method to understand it. For a paper use a program that many people have tested, such as DESeq2 (Love et al. 2014). In Python there is PyDESeq2 (Muzellec et al. 2023). The design is written as a formula: donor and drug.

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    data = DeseqDataSet(counts=pd.DataFrame(counts.T, index=samples["sample"], columns=result.index), metadata=samples.set_index("sample"), design="~donor + drug", quiet=True)
    data.deseq2()
    test = DeseqStats(data, contrast=["drug", "yes", "no"], quiet=True)
    test.summary()
standard = test.results_df.loc[result.index]

both = found & (standard.padj < 0.05)
fig, ax = plt.subplots(figsize=(5.4, 5))
ax.scatter(standard.log2FoldChange, result.log2_change, s=4, color=plots.PALETTE["blue"])
ax.plot([-8, 10], [-8, 10], color="black", ls="--")
ax.set(xlabel="log2 change, DESeq2", ylabel="log2 change, our method")
course.show(fig, "our_method_and_deseq2")
print(f"found by us {found.sum():,}, by DESeq2 {np.sum(standard.padj < 0.05):,}, by both {both.sum():,}; correlation of the changes {np.corrcoef(standard.log2FoldChange, result.log2_change)[0, 1]:.3f}")
print(f"{result.symbol[unsure]}: log2 change {standard.log2FoldChange[unsure]:.1f}, adjusted p {standard.padj[unsure]:.1g} with DESeq2")

# %% [markdown]
# **What you see.** The changes are nearly the same. The lists agree for most genes. The rest are genes near the limit, where a small difference decides between "found" and "not found". A gene with an adjusted p-value of 0.06 is not very different from one with 0.04.
#
# The point far above the line is *ALOX15B*. The standard program finds it without any repair. That is one more reason to use it for real work.

# %% [markdown]
# ## 8. The result, and how to write it
#
# A results table has one row for each *tested* gene, not only for the found ones. Others need the full list, for example for [gene sets](../../../docs/terms/gene-set-and-enrichment.md) (Module 29).

# %%
final = result.sort_values("p")[["symbol", "mean", "log2_change", "error", "p", "p_adjusted"]]
final["low"], final["high"] = final.log2_change - 1.96 * final.error, final.log2_change + 1.96 * final.error
final.to_csv(course_root / "results" / "python" / "C2_rnaseq_end_to_end" / "airway_results.csv")
print(final.head(10)[["symbol", "mean", "log2_change", "low", "high", "p_adjusted"]].to_string(index=False, float_format=lambda v: f"{v:.3g}"))

# %% [markdown]
# **What you see.** The ten clearest genes, each with a [confidence interval](../../../docs/terms/confidence-interval.md) for its change. A text for the methods and results section could be:
#
# > *RNA was measured in airway muscle cells of 4 donors, each with and without dexamethasone (8 samples). We tested the 16,139 genes with at least 10 reads in at least 4 samples. Counts were analysed with a [negative binomial](../../../docs/terms/negative-binomial-distribution.md) model with donor and treatment as factors, and p-values were adjusted with the method of Benjamini and Hochberg. At a [false discovery rate](../../../docs/terms/false-discovery-rate.md) of 5% we found 3,620 genes. *ALOX15B*, with no reads in untreated cells, was tested with a likelihood ratio test. The seven genes named by Himes et al. (2014) were all among them. The reads of donor N061011 show no Y chromosome, although the donors were described as men. With the treatment labels swapped in two of four pairs, no gene was found. The full table and the code are available at ...*
#
# Every number that a reader needs is there: how many *donors*, which genes were removed, which model, which correction, and which checks.

# %% [markdown]
# ## What to take away
#
# 1. Check that the count file and the sample sheet fit together, and that each sample is what it should be. Even published data can have a surprise.
# 2. Put the pairs into the model. Here this more than doubled the number of genes.
# 3. Without the truth, use checks: known genes, swapped labels, a second program.
# 4. The number of genes depends on the method. The changes themselves are more stable.
# 5. Plot the raw numbers before you believe a gene, and also before you *reject* a strange one.
#
# **What we cannot know.** There are only four donors. The result tells us about cells in a dish after 18 hours, not about patients.
#
# ## Sources
#
# - Heinze G, Schemper M (2002). A solution to the problem of separation in logistic regression. *Statistics in Medicine* 21(16):2409-2419. [doi](https://doi.org/10.1002/sim.1047)
# - Himes BE, et al. (2014). RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS One* 9(6):e99625. [doi](https://doi.org/10.1371/journal.pone.0099625)
# - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
# - Muzellec B, Telenczuk M, Cabeli V, Andreux M (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39(9):btad547. [doi](https://doi.org/10.1093/bioinformatics/btad547)
# - Toker L, Feng M, Pavlidis P (2016). Whose sample is it anyway? Widespread misannotation of samples in transcriptomics studies. *F1000Research* 5:2103. [doi](https://doi.org/10.12688/f1000research.9471.2)
#
# **Next:** [Applied 41 Trajectory inference and pseudotime](../bioinformatics/41_trajectory_and_pseudotime.ipynb).
