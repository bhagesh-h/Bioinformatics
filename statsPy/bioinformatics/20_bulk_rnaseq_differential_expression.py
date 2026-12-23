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
# # Applied 20: Bulk RNA-seq differential expression
#
# **Curriculum link:** Topic 20, equations (20.1)-(20.7a)
# ([Topic 20](../../../docs/topics/topic-20-bulk-rna-seq-differential-expression.md))
# **Core modules used:** 04 ([negative binomial](../../../docs/terms/negative-binomial-distribution.md)), 08 ([FDR](../../../docs/terms/false-discovery-rate.md)), 13 (count models), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 33 ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)).
#
# **Reading order:** step 48 of 72, about 90 minutes.
# **Next:** [Applied 21 Single-cell pseudobulk](21_single_cell_pseudobulk.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** You know all the parts. Module 13 fitted counts with a negative binomial model. Module 33 made noisy estimates better by letting many genes help each other. Module 08 corrected thousands of
# [p-values](../../../docs/terms/p-value.md). Now we put the parts together for the first time.
#
# Himes et al. (2014) took airway muscle cells from four people. From each person, one dish was treated with dexamethasone, an asthma drug, and one dish was not. **Which genes does the drug change?** Eight samples, thousands
# of genes. We copy this design in a simulation, so we know the right answer and can check every step.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | the count model with [size factors](../../../docs/terms/size-factor.md), eq. (20.1) | simulating a whole experiment |
# | make samples comparable, eq. (20.2) | medians of ratios |
# | remove genes without information | logical filters |
# | noise per gene, and how genes help each other, eqs. (20.3) and (20.6) | the method of moments |
# | test every gene | fitting thousands of models at once |
# | what each mistake costs | repeating an experiment |
# | how large is the change? eqs. (20.7)-(20.7a) | shrinkage and threshold tests |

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
from biostat import plots, simulate, testing              # course library

course.setup("20_bulk_rnaseq_differential_expression")
rng = np.random.default_rng(20)

# %% [markdown]
# ## 1. The experiment and its model
#
# The data is a table: one row per gene, one column per sample, and in each cell the number of reads. The model for the count $K_{gj}$ of gene $g$ in sample $j$ is (eq. (20.1))
#
# $$K_{gj} \sim \mathrm{NB}(\mu_{gj}, \phi_g), \qquad \log \mu_{gj} = \log s_j + \beta_{g,0} + \beta_{g,\text{drug}}\,\text{drug}_j + \beta_{g,\text{donor}(j)}$$
#
# - NB is the negative binomial distribution with mean $\mu_{gj}$ and [variance](../../../docs/terms/variance.md) $\mu_{gj} + \phi_g\,\mu_{gj}^2$.
# - $s_j$ is the **size factor**: how deeply sample $j$ was sequenced.
# - $\phi_g$ (phi) is the **[dispersion](../../../docs/terms/dispersion.md)**: how much the gene varies between equal samples.
# - $\beta_{g,\text{drug}}$ is what we want: the [log fold change](../../../docs/terms/fold-change-and-log-fold-change.md) caused by the drug.
#
# We simulate 4,000 genes. The drug changes 400 of them. In addition, five very highly expressed genes go up 8-fold. They will cause trouble later.

# %%
def experiment(donors=4, depth=1.0):
    """Counts (genes x samples) for untreated and treated samples of each donor, and the true log2 fold changes."""
    drug, donor = np.tile([0, 1], donors), np.repeat(np.arange(donors), 2)
    base = np.exp(rng.normal(3.5, 1.8, 4000))
    base[:5] = 20000
    change = np.zeros(4000)
    change[:5] = 3
    change[5:405] = rng.choice([-1, 1], 400) * rng.uniform(0.5, 2, 400)
    size = depth * np.exp(rng.uniform(np.log(0.6), np.log(1.5), 2 * donors))
    dispersion = (0.05 + 0.5 / base) * np.exp(rng.normal(0, 0.4, 4000))
    means = size * base[:, None] * np.exp(rng.normal(0, 0.4, (4000, donors)))[:, donor] * 2**(change[:, None] * drug)
    return simulate.negative_binomial_counts(means, dispersion[:, None], rng), change, drug, donor, size

counts, change, drug, donor, true_size = experiment()
samples = [f"donor {d + 1}, {'drug' if t else 'none'}" for d, t in zip(donor, drug)]
course.show_table(pd.DataFrame(counts[[0, 10, 100, 1000, 2000]], columns=samples, index=[f"gene {g}" for g in (0, 10, 100, 1000, 2000)]))

# %% [markdown]
# ### Example 1: More reads or more donors?
#
# **Goal.** For a gene with the mean count $\mu$, the relative noise is $\sqrt{1/\mu + \phi}$. The first part comes from counting, the second from biology. Compute it for $\phi = 0.1$ and 10, 100 and 10,000 reads.

# %%
for mean in [10, 100, 10000]:
    print(f"{mean:>5} reads: relative noise {np.sqrt(1 / mean + 0.1):.2f}")

# %% [markdown]
# **What you see.** 0.45, 0.33 and 0.32.
#
# **Why.** After about 100 reads the counting noise is gone. What remains is biology, and only more donors help against it.

# %% [markdown]
# ## 2. Make the samples comparable
#
# A sample with twice as many reads has twice as high counts, for every gene. We must divide by the size factor. The simple idea is to use the total number of reads. But look at gene 0 in the table: it alone takes a large share of all
# reads in the treated samples. The total then grows because of a few genes, and not because of the sequencing depth.
#
# DESeq2 (Love et al. 2014) uses the **median of ratios** (eq. (20.2)):
#
# $$s_j = \underset{g}{\mathrm{median}}\ \frac{K_{gj}}{\text{geometric mean of gene } g \text{ over all samples}}$$
#
# In words: each gene votes how deep the sample is, compared with an average sample. The median ignores the few genes with extreme votes. Genes with a zero count do not vote.

# %%
# Saved in the course library as biostat/rnaseq.py
import numpy as np
import pandas as pd
from scipy import stats

def size_factors(counts):
    """Median-of-ratios size factor of each sample (eq. (20.2)); counts: genes x samples."""
    counts = np.asarray(counts, dtype=float)
    logs = np.log(counts[(counts > 0).all(axis=1)])
    return np.exp(np.median(logs - logs.mean(axis=1, keepdims=True), axis=0))


# %%
from biostat import rnaseq

relative = lambda size: size / np.exp(np.mean(np.log(size)))               # geometric mean 1
size, total = rnaseq.size_factors(counts), relative(counts.sum(axis=0))

fig, ax = plt.subplots(figsize=(10, 3.8))
for i, (values, name, colour) in enumerate([(relative(true_size), "truth", "grey"), (relative(size), "median of ratios", "blue"), (total, "total reads", "orange")]):
    ax.bar(np.arange(8) + 0.27 * (i - 1), values, 0.27, color=plots.PALETTE[colour], label=name)
ax.set_xticks(range(8), [name.replace(", ", ",\n") for name in samples], fontsize=9)
ax.set_ylim(0, 2.3)
ax.set_ylabel("size factor")
ax.legend(ncol=3)
course.show(fig, "size_factors")

# %% [markdown]
# **What you see.** The median of ratios is right. The total number of reads is too high for every treated sample and too low for every untreated one. If we divided by it, thousands of unchanged genes would seem to go down with the drug. Robinson and Oshlack (2010) showed
# this problem, now called **composition [bias](../../../docs/terms/bias.md)**, and solved it in a similar way for edgeR.
#
# Both methods assume that most genes do not change. If this is wrong, the size factors are wrong too, and so are the results (Evans et al. 2018).

# %% [markdown]
# ### Example 2: Size factors by hand
#
# **Goal.** Three genes have the counts (10, 20), (100, 200) and (30, 90) in two samples. How much deeper is sample 2?

# %%
table = np.array([[10, 20], [100, 200], [30, 90]])
ratios = table / np.exp(np.log(table).mean(axis=1, keepdims=True))
print("votes of the genes:\n", ratios.round(2))
print("size factors:", np.median(ratios, axis=0).round(2))

# %% [markdown]
# **What you see.** 0.71 and 1.41, so sample 2 is twice as deep.
#
# **Why.** Two genes say "twice", one says "three times". The median follows the majority. The third gene is probably a real change.

# %% [markdown]
# ## 3. Remove genes without information
#
# Many genes have almost no reads. They can never be significant, but each one makes the correction for [multiple testing](../../../docs/terms/multiple-testing.md) harder. We keep genes with at least 10 reads in at least 4 of the 8 samples. The rule does not look at the
# drug. This is important: a filter that uses the group labels breaks the error control (Bourgon et al. 2010; Module 36).

# %%
keep = (counts >= 10).sum(axis=1) >= 4
print(f"kept {keep.sum()} of 4000 genes, with {np.sum(change[keep] != 0)} of the {np.sum(change != 0)} changed genes")
all_counts, all_change = counts, change                                    # we need them once more in section 7
counts, change = counts[keep], change[keep]

# %% [markdown]
# ## 4. How noisy is each gene?
#
# The model has five coefficients: a baseline, the drug, and three donor differences. Eight samples minus five coefficients leave only three independent pieces of information about the noise of a gene. An estimate of $\phi_g$ from this is very rough. By luck, some noisy
# genes look perfectly quiet. These genes would then get tiny p-values.
#
# The cure is the one from Module 33. There are thousands of genes, and genes with similar expression have similar dispersion. So we
#
# 1. estimate $\hat\phi_g$ for each gene alone,
# 2. fit a smooth **trend** $a + b/\text{mean}$ through all genes,
# 3. pull each gene towards the trend. With $d = 3$ pieces of information from the gene and a weight of $d_0 = 10$ for the trend (the idea of eqs. (20.3) and (20.6)):
#
# $$\tilde\phi_g = \frac{d_0\,\phi_{\text{trend}} + d\,\hat\phi_g}{d_0 + d}$$
#
# DESeq2 and edgeR do the same in a better way: they learn the weight $d_0$ from the data.

# %%
# Saved in the course library as biostat/rnaseq.py
def shrink_dispersions(counts, design, size, prior_weight=10):
    """Dispersion per gene: alone (method of moments), trend over the mean, and the weighted average of both."""
    scaled = counts / size
    mean = scaled.mean(axis=1)
    free = design.shape[0] - design.shape[1]
    residuals = scaled - scaled @ (design @ np.linalg.pinv(design)).T
    alone = np.maximum(((residuals**2).sum(axis=1) / free - mean * np.mean(1 / size)) / mean**2, 0)
    b, a = np.polyfit(1 / mean, alone, 1)
    trend = max(a, 0.001) + max(b, 0) / mean
    return pd.DataFrame({"mean": mean, "alone": alone, "trend": trend, "final": (prior_weight * trend + free * alone) / (prior_weight + free)})


# %%
design = np.column_stack([np.ones(8), drug] + [donor == d for d in (1, 2, 3)]).astype(float)
print("one row per sample: baseline, drug, donor 2, donor 3, donor 4")
print(design.astype(int))
noise = rnaseq.shrink_dispersions(counts, design, size)
print(f"genes with an estimate of exactly 0: {np.mean(noise.alone == 0):.0%}")

fig, ax = plt.subplots(figsize=(8, 4.4))
ax.scatter(noise["mean"], noise.alone.clip(lower=0.001), s=5, color="grey", alpha=0.5, label="each gene alone (0 drawn at 0.001)")
ax.scatter(noise["mean"], noise.final, s=5, color=plots.PALETTE["red"], alpha=0.5, label="pulled towards the trend")
order = np.argsort(noise["mean"].to_numpy())
ax.plot(noise["mean"].to_numpy()[order], noise.trend.to_numpy()[order], color=plots.PALETTE["blue"], lw=2, label="trend")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("mean count")
ax.set_ylabel("dispersion")
ax.legend(fontsize=9)
course.show(fig, "dispersion")

# %% [markdown]
# **What you see.** The grey points spread over a huge range, and many genes get an estimate of exactly 0: "this gene does not vary at all". That is luck, not biology. The red points are close to the trend.

# %% [markdown]
# ## 5. Test every gene
#
# Now we fit the model of eq. (20.1) to each gene, with its size factors and its dispersion. The fit repeats a weighted regression until the values do not change any more (Module 13). Then we divide the drug coefficient by its [standard error](../../../docs/terms/standard-error.md) ([Wald test](../../../docs/terms/wald-and-likelihood-ratio-tests.md)) and correct the
# p-values with [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md).

# %%
# Saved in the course library as biostat/rnaseq.py
def fit_genes(counts, design, size, dispersion, steps=12):
    """Negative binomial regression for every gene (eq. (20.1)): coefficients and standard errors, natural log scale."""
    phi = np.asarray(dispersion, dtype=float)[:, None]
    beta = np.zeros((len(counts), design.shape[1]))
    beta[:, 0] = np.log((counts / size).mean(axis=1) + 0.1)
    for _ in range(steps):
        eta = np.clip(beta @ design.T, -30, 30)
        mu = size * np.exp(eta)
        weights = mu / (1 + phi * mu)
        information = np.einsum("gj,ja,jb->gab", weights, design, design) + 1e-6 * np.eye(design.shape[1])
        target = np.einsum("gj,ja,gj->ga", weights, design, eta + (counts - mu) / mu)
        beta = np.linalg.solve(information, target[..., None])[..., 0]
    return beta, np.sqrt(np.diagonal(np.linalg.inv(information), axis1=1, axis2=2))

def differential_expression(counts, design, column=1, size=None, dispersion=None):
    """The whole analysis: log2 fold change, standard error, p-value and BH-adjusted p-value of one design column."""
    from biostat import testing
    size = size_factors(counts) if size is None else size
    dispersion = shrink_dispersions(counts, design, size)["final"] if dispersion is None else dispersion
    beta, errors = fit_genes(counts, design, size, dispersion)
    p = 2 * stats.norm.sf(np.abs(beta[:, column] / errors[:, column]))
    return pd.DataFrame({"mean": (counts / size).mean(axis=1), "log2_change": beta[:, column] / np.log(2), "error": errors[:, column] / np.log(2), "p": p, "p_adjusted": testing.bh_adjust(p)})


# %%
result = rnaseq.differential_expression(counts, design)
found = result.p_adjusted < 0.05
print(f"genes found: {found.sum()}, really changed: {np.sum(found & (change != 0))}, false: {np.sum(found & (change == 0))}")

fig, axes = plt.subplots(1, 2, figsize=(13, 4.4))
axes[0].scatter(result["mean"][~found], result.log2_change[~found], s=5, color="lightgrey", label="not significant")
axes[0].scatter(result["mean"][found], result.log2_change[found], s=8, color=plots.PALETTE["red"], label="significant")
axes[0].axhline(0, color="black", lw=0.8)
axes[0].set_xscale("log")
axes[0].set_xlabel("mean count")
axes[0].set_ylabel("log2 fold change")
axes[0].legend()
plots.pvalue_histogram(axes[1], result.p, bins=30, title="p-values of all genes")
course.show(fig, "ma_plot")

# %% [markdown]
# **What you see.** The left figure is the **MA plot**: change against expression. The cloud lies around 0 at every expression level, which is what good size factors should give. Genes with few reads need a larger change to be significant.
# The p-values on the right are flat, with a peak near 0. The flat part are the genes that do not change (Module 08).

# %% [markdown]
# ## 6. What does each mistake cost?
#
# One experiment can be lucky. So we repeat the whole experiment 20 times and analyse each one in four ways: right, without shrinking the dispersions, with total reads as size factors, and without the donors in the model.

# %%
def analyse(counts, change, drug, donor):
    counts, change = counts[(counts >= 10).sum(axis=1) >= 4], change[(counts >= 10).sum(axis=1) >= 4]
    paired = np.column_stack([np.ones(len(drug)), drug] + [donor == d for d in range(1, donor.max() + 1)]).astype(float)
    size = rnaseq.size_factors(counts)
    results = {"right": rnaseq.differential_expression(counts, paired),
               "each gene alone": rnaseq.differential_expression(counts, paired, dispersion=rnaseq.shrink_dispersions(counts, paired, size)["alone"]),
               "total reads": rnaseq.differential_expression(counts, paired, size=relative(counts.sum(axis=0))),
               "donors ignored": rnaseq.differential_expression(counts, paired[:, :2])}
    rows = {}
    for name, table in results.items():
        found = table.p_adjusted.to_numpy() < 0.05
        rows[name] = {"really changed genes found": np.sum(found & (change != 0)), "false genes": np.sum(found & (change == 0)), "share of false genes": np.sum(found & (change == 0)) / max(found.sum(), 1)}
    return pd.DataFrame(rows).T

average = sum(analyse(*experiment()[:4]) for _ in range(20)) / 20
course.show_table(average, digits=2)

fig, axes = plt.subplots(1, 2, figsize=(13, 4.2))
scaled = np.log2(counts / size + 1)
u, d, scores = np.linalg.svd(scaled - scaled.mean(axis=1, keepdims=True), full_matrices=False)
for person, marker in enumerate("osD^"):
    for treated, colour in [(0, "blue"), (1, "red")]:
        chosen = (donor == person) & (drug == treated)
        axes[0].scatter(scores[0, chosen], scores[1, chosen], marker=marker, s=80, color=plots.PALETTE[colour], label=f"donor {person + 1}" if not treated else None)
axes[0].set_xlabel("PC1")
axes[0].set_ylabel("PC2")
axes[0].set_title("Samples (blue: none, red: drug)")
axes[0].legend(fontsize=9)
axes[1].barh(average.index, average.iloc[:, 0], color=plots.PALETTE["green"], label="really changed")
axes[1].barh(average.index, average.iloc[:, 1], left=average.iloc[:, 0], color=plots.PALETTE["red"], label="false")
axes[1].invert_yaxis()
axes[1].set_xlabel("genes found (average of 20 experiments)")
axes[1].legend()
course.show(fig, "mistakes")

# %% [markdown]
# **What you see.** The right analysis finds about 200 changed genes, and about 4% of its list is false, as promised. Each mistake has its own price:
#
# - **Each gene alone** (no shrinkage of the dispersions): a third of the list is false. These are the genes that looked quiet by luck.
# - **Total reads:** more than 90% of the list is false. This is composition bias.
# - **Donors ignored:** no false genes, but more than half of the real ones are lost. The left figure shows why. The two samples of one donor lie next to each other, so donors differ much more than drug and no drug. Without the donors in the
#   model, this difference counts as noise.

# %% [markdown]
# ## 7. How large is the change?
#
# "Significant" does not mean "large". There are two separate tools for the size of a change.
#
# **Shrinkage, for ranking.** Genes with few reads can show a large change by luck. If you sort by the raw change, they come to the top. To see this, we bring back most of the genes that we removed in section 3. Then we pull uncertain changes towards 0 (eq. (20.7); here in the simple form of Module 33):
#
# $$\hat\beta_{\text{shrunk}} = \hat\beta \cdot \frac{\tau^2}{\tau^2 + \mathrm{SE}^2}$$
#
# where SE is the standard error of $\hat\beta$ and $\tau^2$ the variance of the true changes, estimated from all genes. The simple form also shrinks real large changes. The method apeglm uses a prior with heavy tails, which removes the noise and leaves large changes
# as they are (Zhu et al. 2019).

# %%
some_reads = (all_counts > 0).sum(axis=1) >= 6                              # a much weaker filter
weak, weak_change = rnaseq.differential_expression(all_counts[some_reads], design), all_change[some_reads]
spread = max(0, np.mean(weak.log2_change**2) - np.mean(weak.error**2))
weak["shrunk"] = weak.log2_change * spread / (spread + weak.error**2)

fig, axes = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
for ax, column, name in [(axes[0], "log2_change", "raw"), (axes[1], "shrunk", "shrunken")]:
    top = np.argsort(-weak[column].abs().to_numpy())[:100]
    ax.scatter(weak["mean"], weak[column], s=5, color="lightgrey")
    ax.scatter(weak["mean"].iloc[top], weak[column].iloc[top], s=12, color=plots.PALETTE["red"], label="100 largest changes")
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("mean count")
    ax.set_title(f"{name}: {np.mean(weak_change[top] != 0):.0%} of the top 100 really changed")
    ax.legend()
axes[0].set_ylabel("log2 fold change")
course.show(fig, "shrinkage")
print(f"standard deviation of the true changes, estimated: {np.sqrt(spread):.2f}")

# %% [markdown]
# **What you see.** On the left, about one in ten of the 100 largest changes is not real. These false ones have few reads. On the right, the uncertain changes on the left side of the cloud are pulled in, and all of the top 100 are real.
#
# The five genes on the far right show the weak point of the simple form. Their true change is 8-fold (3 on the log2 scale), they are measured well, and still they are pulled to about 2. So use shrunken values for ranking and figures, not for p-values, and
# in real work take a method such as apeglm.
#
# **A test against a threshold, for claims.** You want to say "these genes change by more than 1.5-fold". Taking the significant genes and then keeping those with a large estimate does not test this claim. Instead, put the threshold into the [null hypothesis](../../../docs/terms/null-and-alternative-hypothesis.md) (eq. (20.7a)):
#
# $$H_0: |\beta_g| \le \tau \qquad \text{with } \tau = \log_2 1.5 = 0.585$$
#
# McCarthy and Smyth (2009) introduced this idea for expression data. In DESeq2 it is the option `lfcThreshold`, in limma the function `treat`.

# %% [markdown]
# ### Example 3: Changed, or changed a lot?
#
# **Goal.** A gene has a log2 fold change of 0.9 with a standard error of 0.2. Test it against 0 and against a 1.5-fold change.

# %%
threshold = np.log2(1.5)
print(f"against 0:        p = {2 * stats.norm.sf(0.9 / 0.2):.1e}")
print(f"against 1.5-fold: p = {2 * stats.norm.sf((0.9 - threshold) / 0.2):.3f}")

# %% [markdown]
# **What you see.** 0.0000068 and 0.115.
#
# **Why.** The gene certainly changes. The estimate is 1.9-fold, but the data is also compatible with less than 1.5-fold.

# %% [markdown]
# ## 8. More donors or more reads?
#
# Example 1 said that donors matter more. We check it with whole experiments: four donors, four donors with twice as many reads, and eight donors. The last two cost the same number of reads.

# %%
designs = {"4 donors": (4, 1), "4 donors, double reads": (4, 2), "8 donors": (8, 1)}
power = {}
for name, (n_donors, depth) in designs.items():
    share = []
    for _ in range(10):
        c, truth, t, person, _ = experiment(n_donors, depth)
        kept = (c >= 10).sum(axis=1) >= n_donors
        x = np.column_stack([np.ones(len(t)), t] + [person == k for k in range(1, n_donors)]).astype(float)
        hits = rnaseq.differential_expression(c[kept], x).p_adjusted.to_numpy() < 0.05
        share.append(np.sum(hits & (truth[kept] != 0)) / np.sum(truth != 0))
    power[name] = np.mean(share)
    print(f"{name}: {power[name]:.0%} of the changed genes found")

fig, ax = plt.subplots(figsize=(7, 2.6))
ax.barh(list(power), list(power.values()), color=[plots.PALETTE[c] for c in ("grey", "orange", "blue")])
ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xlabel("share of the changed genes found")
course.show(fig, "donors_or_reads")

# %% [markdown]
# **What you see.** Twice as many reads help a little. Twice as many donors help more, for the same number of reads.
#
# Real data says the same. In a study of a human cell line, more than 10 million reads per sample gave little extra [power](../../../docs/terms/power.md), but each extra replicate helped (Liu et al. 2014). Schurch et al. (2016) sequenced 48 replicates per condition. With three replicates, most tools found only 20% to 40% of the genes that
# the full data showed. They recommend at least six replicates, and at least twelve if small changes matter.

# %% [markdown]
# ## 9. What to do when
#
# | Situation | Do this |
# |---|---|
# | the software asks for counts | give raw counts, never [TPM](../../../docs/terms/tpm-and-cpm.md) or FPKM: the model needs the real number of reads |
# | your own study | DESeq2, edgeR or limma-voom; the functions here are for learning |
# | samples from the same donor, or batches | put donor or batch into the design |
# | most genes change | the size factors are not safe; use [spike-ins](../../../docs/terms/spike-in-normalisation.md) or other controls (Evans et al. 2018) |
# | a list for follow-up | rank by shrunken change |
# | a claim about size | test against a threshold |
# | dozens of patients per group | also try a rank test: Li et al. (2022) found false discovery rates above 20% for DESeq2 and edgeR in some large human datasets |
# | extra money | more donors before more reads |
#
# In R, the whole analysis of this module with DESeq2 is: `dds <- DESeqDataSetFromMatrix(counts, samples, ~ donor + drug)`, `dds <- DESeq(dds)`, `results(dds)`.

# %% [markdown]
# ## What to take away
#
# 1. Give raw counts to a count model. Depth goes into the size factor.
# 2. The median of ratios is not fooled by a few huge genes. Total reads are.
# 3. With few samples, a gene cannot tell its own noise. Let all genes help.
# 4. Put donors into the design.
# 5. Rank by shrunken changes. Test a claim about size against a threshold.
# 6. Replicates are worth more than reads.
#
# ## Sources
#
# - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
# - Evans C, Hardin J, Stoebel DM (2018). Selecting between-sample RNA-Seq normalization methods from the perspective of their assumptions. *Briefings in Bioinformatics* 19(5):776-792. [doi](https://doi.org/10.1093/bib/bbx008)
# - Himes BE, et al. (2014). RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS One* 9(6):e99625. [doi](https://doi.org/10.1371/journal.pone.0099625)
# - Li Y, Ge X, Peng F, Li W, Li JJ (2022). Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 23:79. [doi](https://doi.org/10.1186/s13059-022-02648-4)
# - Liu Y, Zhou J, White KP (2014). RNA-seq differential expression studies: more sequence or more replication? *Bioinformatics* 30(3):301-304. [doi](https://doi.org/10.1093/bioinformatics/btt688)
# - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
# - McCarthy DJ, Smyth GK (2009). Testing significance relative to a fold-change threshold is a TREAT. *Bioinformatics* 25(6):765-771. [doi](https://doi.org/10.1093/bioinformatics/btp053)
# - Robinson MD, Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11:R25. [doi](https://doi.org/10.1186/gb-2010-11-3-r25)
# - Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
# - Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084-2092. [doi](https://doi.org/10.1093/bioinformatics/bty895)
#
# **Next:** [Applied 21 Single-cell pseudobulk](21_single_cell_pseudobulk.ipynb).
