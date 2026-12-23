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
# # Applied 25: Proteomics: from peptides to proteins, with gaps
#
# **Curriculum link:** Topic 25, equations (25.1)-(25.4)
# ([Topic 25](../../../docs/topics/topic-25-proteomics-and-metabolomics.md))
# **Core modules used:** 02 (log scale), 15 (missing values), 19 ([batch effects](../../../docs/terms/batch-effect.md)), 33 (shrinking [variances](../../../docs/terms/variance.md)).
#
# **Reading order:** step 59 of 74, about 75 minutes.
# **Next:** [Applied 26 Microbiome](26_microbiome_compositional.ipynb).

# %% [markdown]
# ## Where we are
#
# **Looking back.** In RNA-seq (Module 20) each gene has a count in each sample, and a zero is a real answer. In Module 15 we met values that are missing *because* they are low. In proteomics this happens in every experiment.
#
# A mass spectrometer does not see proteins. The proteins are cut into pieces, the **peptides**, and the instrument measures how strong the signal of each peptide is. So there are three steps before any test: make the samples comparable, go from peptides to proteins, and decide what to do with the gaps. The last
# step can create results from nothing.
#
# Our example is a TMT experiment. In TMT, samples get chemical labels and are measured together in one run, a **plex**. We have 3 plexes with 6 samples each: 3 controls and 3 treated.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | log intensities and their gaps, eq. (25.1) | arrays with NaN |
# | median [normalisation](../../../docs/terms/normalisation.md), eq. (25.2) | `np.nanmedian` |
# | from peptides to proteins, eq. (25.3) | median polish |
# | a test with the plex in the design, eq. (25.4) | [least squares](../../../docs/terms/least-squares.md) per protein |
# | what filling gaps does to the results | repeated simulation |
# | using "below the limit" without inventing a number, eq. (15.8) | `estimation.censored_normal` |


# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib
import warnings

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import stats                  # scipy: distributions and tests
import course                            # course helpers: course.show(), course.show_table()
from biostat import estimation, plots, testing              # course library

course.setup("25_proteomics_missing_values")
rng = np.random.default_rng(25)

# %% [markdown]
# ## 1. The data
#
# We simulate 400 proteins with 4 peptides each, in 18 samples. The first 40 proteins change 2-fold. On the log scale (eq. (25.1), $y = \log_2(\text{intensity})$), a value is a sum of these parts:
#
# - the amount of the protein, and its change after treatment
# - the peptide: some pieces fly much better than others, so their signal is 10 or 100 times stronger
# - the plex, and the amount of material that was loaded for this sample
# - the time: the instrument gets weaker from sample to sample
# - noise
#
# Two things make gaps. Weak signals are often not seen. And 5% of all values are lost by chance.

# %%
proteins, samples = 400, 18
plex, treated = np.repeat([0, 1, 2], 6), np.tile([0, 1], 9)
changed = np.arange(proteins) < 40
change = np.where(changed, rng.choice([-1.0, 1.0], proteins), 0)                      # log2 fold change

loading = rng.normal(0, 0.2, samples) - 0.08 * np.arange(samples)                      # amount of material, and an instrument that gets weaker
protein_level = rng.normal(22, 2, proteins)[:, None] + rng.normal(0, 0.3, (proteins, 3))[:, plex] + np.outer(change, treated)
truth = protein_level[:, None, :] + rng.normal(0, 1.5, (proteins, 4))[:, :, None] + loading + rng.normal(0, 0.25, (proteins, 4, samples))
not_seen = rng.uniform(size=truth.shape) < 1 / (1 + np.exp((truth - 19.5) / 0.5))       # weak signals
lost = rng.uniform(size=truth.shape) < 0.05                                             # bad luck
peptides = np.where(not_seen | lost, np.nan, truth)                                     # proteins x peptides x samples
print(f"{np.mean(np.isnan(peptides)):.0%} of the values are missing")

fig, axes = plt.subplots(1, 2, figsize=(13, 3.8))
axes[0].scatter(truth.mean(axis=2), np.isnan(peptides).mean(axis=2), s=6, color=plots.PALETTE["blue"], alpha=0.5)
axes[0].set_xlabel("true mean log2 intensity of a peptide")
axes[0].set_ylabel("share of missing values")
bins = np.linspace(12, 32, 60)
axes[1].hist(truth.ravel(), bins, color=plots.PALETTE["light"], label="all values")
axes[1].hist(peptides[~np.isnan(peptides)], bins, color=plots.PALETTE["blue"], alpha=0.7, label="values we see")
axes[1].set_xlabel("log2 intensity")
axes[1].set_ylabel("peptide values")
axes[1].legend()
course.show(fig, "gaps")

# %% [markdown]
# **What you see.** Left: weak peptides are missing almost always, strong ones only by bad luck. Right: the values that we do not see are the low ones.
#
# So "missing" has two meanings here (Module 15): *too weak*, which is information, and *bad luck*, which is not. With real data you cannot draw the grey values. But you can plot the share of gaps against the mean of the values you see, and you will find the same falling line.

# %% [markdown]
# ## 2. Make the samples comparable
#
# More material in one tube gives stronger signals for all proteins. If most proteins do not change, then all samples should have the same median. So we shift each sample (eq. (25.2)):
#
# $$y^*_{gj} = y_{gj} - m_j + \operatorname{median}(m_1, \dots, m_n), \qquad m_j = \operatorname{median}_g(y_{gj})$$
#
# where $y_{gj}$ is the log intensity of peptide $g$ in sample $j$, and $m_j$ is the median of sample $j$.

# %% [markdown]
# ### Example 1: Three medians
#
# **Goal.** Three samples have the medians 22.0, 22.6 and 21.7. How much is each one shifted?

# %%
medians = np.array([22.0, 22.6, 21.7])
print(np.round(np.median(medians) - medians, 1))

# %%
sample_median = np.nanmedian(peptides, axis=(0, 1))
normalised = peptides - sample_median + np.median(sample_median)

fig, ax = plt.subplots(figsize=(8, 3.6))
ax.plot(range(1, 19), sample_median, "o-", color=plots.PALETTE["red"], label="before")
ax.plot(range(1, 19), np.nanmedian(normalised, axis=(0, 1)), "o-", color=plots.PALETTE["blue"], label="after")
ax.set_xticks(range(1, 19))
ax.set_xlabel("sample, in the order of measurement")
ax.set_ylabel("median log2 intensity")
ax.legend()
course.show(fig, "normalisation")

# %% [markdown]
# **What you see.** The shifts of the example are 0, $-0.6$ and $+0.3$. In our data the medians go up and down and fall with time. After the shift they are equal.
#
# Vaelikangas et al. (2018) compared popular methods on data with known answers. A method called Vsn reduced the variation between repeated measurements most, and it did well in the tests too. In metabolomics each substance can drift in its own way. There, a mixed reference sample is measured again and again, and a
# curve through these measurements corrects each substance (Dunn et al. 2011).

# %% [markdown]
# ## 3. From peptides to proteins
#
# A protein has several peptides. The easy way is to add up their intensities. This goes wrong when a strong peptide is missing in some samples.

# %% [markdown]
# ### Example 2: One gap in a strong peptide
#
# **Goal.** A protein does not change at all. Peptide 1 has the intensity 1,000 and peptide 2 has 100, in both samples. But in sample B, peptide 1 was not seen. Compare the sum with a comparison peptide by peptide.

# %%
a, b = np.array([1000, 100]), np.array([np.nan, 100])
print(f"sums: {np.nansum(a):.0f} and {np.nansum(b):.0f}, log2 change {np.log2(np.nansum(b) / np.nansum(a)):.1f}")
print(f"peptide 2 alone: log2 change {np.log2(b[1] / a[1]):.1f}")

# %% [markdown]
# **What you see.** The sum says that the protein went down 11-fold. Peptide 2 says that nothing happened.
#
# **Why.** Peptides are only comparable with themselves. So we use a model in which each peptide has its own level (eq. (25.3)):
#
# $$y_{pj} = \mu + \text{peptide}_p + \text{sample}_j + \varepsilon_{pj}$$
#
# The protein value in sample $j$ is $\mu + \text{sample}_j$. **Median polish** fits this model without being fooled by single wild values: subtract the median of each row, then the median of each column, and repeat.

# %%
def median_polish(table, steps=10):
    rest, row, column = table.copy(), np.zeros(len(table)), np.zeros(table.shape[1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)                                 # a row or column with only gaps stays a gap
        for _ in range(steps):
            step = np.nanmedian(rest, axis=1)
            rest, row = rest - step[:, None], row + step
            step = np.nanmedian(rest, axis=0)
            rest, column = rest - step, column + step
    return np.nanmedian(row) + column if np.isfinite(row).any() else column             # one value per sample

polished = np.array([median_polish(table) for table in normalised])
summed = np.log2(np.nansum(2 ** normalised, axis=1), where=np.isfinite(normalised).any(axis=1), out=np.full((proteins, samples), np.nan))

def mean_change(values):
    table = pd.DataFrame(values.T)
    return (table[treated == 1].mean() - table[treated == 0].mean()).to_numpy()

fig, axes = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
for ax, values, name in [(axes[0], polished, "median polish"), (axes[1], summed, "sum of intensities")]:
    estimate = mean_change(values)
    print(f"{name}: typical error {np.nanmean(np.abs(estimate - change)):.2f}")
    ax.scatter(change + rng.uniform(-0.12, 0.12, proteins), estimate, s=8, color=plots.PALETTE["blue"])
    ax.plot([-1.3, 1.3], [-1.3, 1.3], color="black", ls="--")
    ax.set_xlabel("true log2 change")
    ax.set_title(name)
axes[0].set_ylabel("estimated log2 change")
course.show(fig, "peptides_to_proteins")

# %% [markdown]
# **What you see.** With median polish the points lie closer to the line. The sums have more wild values.
#
# Sticker et al. (2020) compared ways to do this step on data with known changes. They discuss why simple summaries fail, and propose a robust regression with one level per peptide, the same idea as here.

# %% [markdown]
# ## 4. The test, with the plex in the design
#
# Now each protein has one value per sample, with some gaps. The model (eq. (25.4)):
#
# $$y_{gj} = \beta_{0g} + \beta_{1g}\,\text{treated}_j + \gamma_{g,\text{plex}(j)} + \varepsilon_{gj}$$
#
# $\beta_{1g}$ is the change of protein $g$, and $\gamma$ the shift of each plex. The variances are [shrunk](../../../docs/terms/shrinkage-and-empirical-bayes.md) as in Modules 22 and 33. Each protein uses the values that it has. We leave out proteins with fewer than two values in one of the groups.
#
# One experiment says little about a method. So we simulate 20 experiments, now directly with protein values: the same two kinds of gaps, with 10% bad luck, and larger shifts between the plexes.

# %%
with_plex = np.column_stack([np.ones(samples), treated, plex == 1, plex == 2]).astype(float)

def adjusted_p(values, design=with_plex):
    fits = np.full((len(values), 4), np.nan)                                            # change, variance, degrees of freedom, (X'X)^-1 of the change
    for i, y in enumerate(values):
        seen = ~np.isnan(y)
        x = design[seen][:, design[seen].any(axis=0)]                                   # a plex without any value drops out
        if min(np.sum(seen & (treated == 0)), np.sum(seen & (treated == 1))) >= 2 and len(x) > x.shape[1] and np.linalg.matrix_rank(x) == x.shape[1]:
            inverse = np.linalg.inv(x.T @ x)
            beta = inverse @ x.T @ y[seen]
            df = len(x) - x.shape[1]
            fits[i] = beta[1], np.sum((y[seen] - x @ beta) ** 2) / df, df, inverse[1, 1]
    beta, variance, df, factor = fits.T
    shrunken = (4 * np.nanmedian(variance) + df * variance) / (4 + df)                   # eq. (20.6) with d0 = 4
    p = 2 * stats.t.sf(np.abs(beta / np.sqrt(shrunken * factor)), df + 4)
    tested = ~np.isnan(p)
    p[tested] = testing.bh_adjust(p[tested])
    return p

def one_experiment():
    values = rng.normal(22, 2, proteins)[:, None] + rng.normal(0, 0.6, (proteins, 3))[:, plex] + np.outer(change, treated) + rng.normal(0, 0.25, (proteins, samples))
    gap = (rng.uniform(size=values.shape) < 1 / (1 + np.exp((values - 19.5) / 0.5))) | (rng.uniform(size=values.shape) < 0.10)
    return np.where(gap, np.nan, values)

def judge(p):
    hits = p < 0.05
    return [np.sum(hits & changed), np.sum(hits & ~changed) / max(1, np.sum(hits))]

experiments = [one_experiment() for _ in range(20)]
names = ["changed proteins found (of 40)", "false share of the hits"]
plex_table = pd.DataFrame({name: np.mean([judge(adjusted_p(e, x)) for e in experiments], axis=0) for name, x in [("plex in the design", with_plex), ("plex forgotten", with_plex[:, :2])]}, index=names).T
course.show_table(plex_table, digits=2)

# %% [markdown]
# **What you see.** Without the plex in the model we find fewer proteins, because the shifts between plexes count as noise. Every plex has controls and treated samples, so the comparison inside a plex is clean. This is blocking (Module 38).
#
# Huang et al. (2020) built `MSstatsTMT` for this type of experiment, with several plexes and [mixed models](../../../docs/terms/mixed-model.md).

# %% [markdown]
# ## 5. Filling gaps
#
# Many programs want a table without gaps, so people fill them. We compare five ways:
#
# - **no filling:** use only the values we have (as above).
# - **low values:** draw each missing value from a [normal distribution](../../../docs/terms/normal-distribution.md) far below the others: 1.8 [standard deviations](../../../docs/terms/standard-deviation.md) below the mean of the sample, with 0.3 of its standard deviation. These two numbers are the defaults in the program Perseus (Tyanova et al. 2016). This says "missing means weak" for *all* gaps.
# - **protein mean:** use the mean of the protein over all samples. This says "missing means bad luck" for all gaps.
# - **mixed:** low values if the protein is missing mostly in one group, else the protein mean.
# - **group mean:** like mixed, but with the mean of *the same group* instead of all samples.
#
# The idea of the mixed ways comes from Lazar et al. (2016): the best method depends on *why* the values are missing.

# %%
def fill(values, how):
    table = pd.DataFrame(values)
    gap = np.isnan(values)
    low = rng.normal(table.mean() - 1.8 * table.std(), 0.3 * table.std(), values.shape)
    protein_mean = np.repeat(table.mean(axis=1).to_numpy()[:, None], samples, axis=1)
    if how == "low values":
        return np.where(gap, low, values)
    if how == "protein mean":
        return np.where(gap, protein_mean, values)
    one_sided = np.abs(gap[:, treated == 0].mean(axis=1) - gap[:, treated == 1].mean(axis=1)) >= 0.5
    group_mean = np.column_stack([table.loc[:, treated == t].mean(axis=1) for t in (0, 1)])[:, treated]
    rest = group_mean if how == "group mean" else protein_mean
    return np.where(gap, np.where(one_sided[:, None], low, rest), values)

ways = ["no filling", "low values", "protein mean", "mixed", "group mean"]
filled = pd.DataFrame({how: np.mean([judge(adjusted_p(e if how == "no filling" else fill(e, how))) for e in experiments], axis=0) for how in ways}, index=names).T
course.show_table(filled, digits=2)

fig, axes = plt.subplots(1, 2, figsize=(13, 3.4), sharey=True)
colours = [plots.PALETTE["red" if how == "group mean" else "blue"] for how in ways]
for ax, name in zip(axes, names):
    ax.barh(ways, filled[name], color=colours)
    ax.set_xlabel(name)
axes[0].invert_yaxis()
axes[1].axvline(0.05, color="black", ls="--", label="promised: at most 5%")
axes[1].legend(loc="upper right")
course.show(fig, "filling")

# %% [markdown]
# **What you see.** Without filling we find the most proteins with an honest share of false hits. **Low values** lose about three of four changed proteins, because they put very low numbers into gaps that were only bad luck. **Protein mean** and **mixed** are honest too, but find fewer. The **group mean**
# finds a few more proteins, and about one in three of its hits is false.
#
# **Why is the group mean so bad?** It uses the group label, which is the thing we want to test. Each filled value repeats the mean of its group. So a chance difference between the groups stays, but the scatter around it shrinks. The test sees many tidy values and becomes too sure.
#
# This is our own simulation. Published comparisons agree on the wider point. Webb-Robertson et al. (2015) found no method that is best everywhere, and in some cases the best result came without any filling. Hediyeh-zadeh et al. (2023) judge methods also by their variances and their false discoveries, not only by how close the filled values are.
# O'Brien et al. (2018) warn that filling hides which comparisons are not possible at all.
#
# **If you fill, report how many filled values stand behind each result.**

# %% [markdown]
# ## 6. Use the limit, do not invent a number
#
# There is a better way to say "too weak". We do not know the value, but we know that it is below the limit $L$. The [censored](../../../docs/terms/censoring.md) [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) of Module 15 uses exactly this (eq. (15.8)):
#
# $$\ell(\mu, \sigma) = \sum_{\text{seen}} \log \frac{1}{\sigma}\,\phi\!\left(\frac{y_i - \mu}{\sigma}\right) + n_{\text{below}} \log \Phi\!\left(\frac{L - \mu}{\sigma}\right)$$
#
# where $\phi$ and $\Phi$ are the density and the distribution function of the [standard normal](../../../docs/terms/standard-normal-and-z-score.md), and $n_{\text{below}}$ is the number of values below the limit. We draw 10 values with the true mean 20 and the limit 19.5, and repeat this 300 times.

# %%
estimates = []
while len(estimates) < 300:
    y = rng.normal(20, 1, 10)
    seen = y >= 19.5
    if seen.sum() >= 3:
        half = np.where(seen, y, 19.5 - 1)                                              # one unit is a factor of 2: "half of the limit"
        estimates.append([y[seen].mean(), half.mean(), estimation.censored_normal(y, seen, 19.5)["mean"]])
estimates = pd.DataFrame(estimates, columns=["drop the gaps", "half of the limit", "censored model"])
print(estimates.mean().round(2).to_string())

fig, ax = plt.subplots(figsize=(8, 3.4))
for i, (name, colour) in enumerate(zip(estimates.columns, ["red", "orange", "blue"])):
    ax.scatter(estimates[name], i + rng.uniform(-0.25, 0.25, 300), s=6, color=plots.PALETTE[colour], alpha=0.5)
    ax.plot([estimates[name].mean()] * 2, [i - 0.35, i + 0.35], color="black", lw=3)
ax.axvline(20, color="black", ls="--")
ax.set_yticks(range(3), estimates.columns)
ax.invert_yaxis()
ax.set_xlabel("estimated mean (dashed: truth)")
course.show(fig, "censored_model")

# %% [markdown]
# **What you see.** Without the gaps the mean is too high, because only strong values are left. Half of the limit comes close here, but only by luck: with another limit or spread the error is different. The censored model needs no such guess, and it is also close to the truth.
#
# For whole experiments, Goeminne et al. (2020) combine two questions in one model: was the peptide seen at all, and if yes, how strong was it?

# %% [markdown]
# ### Example 3: Is there enough evidence?
#
# **Goal.** A protein was seen in 3 of 9 controls and in none of 9 treated samples. Your rule, fixed before the analysis: a protein must be seen in at least 70% of the samples of one group. Does it pass?

# %%
print(f"best group: {max(3 / 9, 0 / 9):.0%}, passes: {max(3 / 9, 0 / 9) >= 0.7}")

# %% [markdown]
# **What you see.** 33%, so it does not pass.
#
# **Why it matters.** With low values filled in, such a protein can become "highly significant" on the basis of three measurements. Fix the rule first, and report how many proteins it removes.

# %% [markdown]
# ## 7. What to do when
#
# | Situation | Do this |
# |---|---|
# | raw intensities | log2, then look at medians in the order of measurement |
# | several peptides per protein | a model with one level per peptide; never a plain sum |
# | several plexes or runs | both groups in each of them, and the plex in the design |
# | many gaps | plot gaps against intensity; decide what "missing" means |
# | gaps by bad luck | test without filling |
# | gaps because of weak signals | censored model, or a model for "seen or not" |
# | a program forces you to fill | never use the group label; try two ways and compare the results |
# | drift over a long run | reference samples again and again |
# | ready-made programs | MSstats (Choi et al. 2014), MSstatsTMT, MSqRob |

# %% [markdown]
# ## What to take away
#
# 1. The instrument measures peptides. Proteins are an estimate.
# 2. Missing often means weak, and this is information.
# 3. Compare peptides only with themselves.
# 4. Put the plex into the design.
# 5. Never fill gaps with the mean of the same group.
# 6. A censored model uses "below the limit" without inventing a number.
#
# ## Sources
#
# - Choi M, et al. (2014). MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments. *Bioinformatics* 30(17):2524-2526. [doi](https://doi.org/10.1093/bioinformatics/btu305)
# - Dunn WB, et al. (2011). Procedures for large-scale metabolic profiling of serum and plasma using gas chromatography and liquid chromatography coupled to mass spectrometry. *Nature Protocols* 6(7):1060-1083. [doi](https://doi.org/10.1038/nprot.2011.335)
# - Goeminne LJE, et al. (2020). MSqRob takes the missing hurdle: uniting intensity- and count-based proteomics. *Analytical Chemistry* 92(9):6278-6287. [doi](https://doi.org/10.1021/acs.analchem.9b04375)
# - Hediyeh-zadeh S, Webb AI, Davis MJ (2023). MsImpute: estimation of missing peptide intensity data in label-free quantitative mass spectrometry. *Molecular & Cellular Proteomics* 22(8):100558. [doi](https://doi.org/10.1016/j.mcpro.2023.100558)
# - Huang T, et al. (2020). MSstatsTMT: statistical detection of differentially abundant proteins in experiments with isobaric labeling and multiple mixtures. *Molecular & Cellular Proteomics* 19(10):1706-1723. [doi](https://doi.org/10.1074/mcp.RA120.002105)
# - Lazar C, et al. (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *Journal of Proteome Research* 15(4):1116-1125. [doi](https://doi.org/10.1021/acs.jproteome.5b00981)
# - O'Brien JJ, et al. (2018). The effects of nonignorable missing data on label-free mass spectrometry proteomics experiments. *Annals of Applied Statistics* 12(4):2075-2095. [doi](https://doi.org/10.1214/18-AOAS1144)
# - Sticker A, Goeminne L, Martens L, Clement L (2020). Robust summarization and inference in proteome-wide label-free quantification. *Molecular & Cellular Proteomics* 19(7):1209-1219. [doi](https://doi.org/10.1074/mcp.RA119.001624)
# - Tyanova S, et al. (2016). The Perseus computational platform for comprehensive analysis of (prote)omics data. *Nature Methods* 13(9):731-740. [doi](https://doi.org/10.1038/nmeth.3901)
# - Vaelikangas T, Suomi T, Elo LL (2018). A systematic evaluation of normalization methods in quantitative label-free proteomics. *Briefings in Bioinformatics* 19(1):1-11. [doi](https://doi.org/10.1093/bib/bbw095)
# - Webb-Robertson BJM, et al. (2015). Review, evaluation, and discussion of the challenges of missing value imputation for mass spectrometry-based label-free global proteomics. *Journal of Proteome Research* 14(5):1993-2001. [doi](https://doi.org/10.1021/pr501138h)
#
# **Next:** [Applied 26 Microbiome](26_microbiome_compositional.ipynb).
