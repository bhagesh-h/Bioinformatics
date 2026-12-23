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
# # Module 57: Reading the output of real tools
#
# **Curriculum link:** Topic 57, equations (57.1)-(57.4)
# ([Topic 57](../../../docs/topics/topic-57-reading-the-output-of-real-tools.md))
# **Assumes:** `13`, `20`, `24`, `33`.
# **Reading order:** step 58 of 74, about 45 minutes.
#
# **Next:** [Applied 25 Proteomics](25_proteomics_missing_values.ipynb).

# %% [markdown]
# ## Where we are
#
# This course builds each method by hand, so that you know what it does. In
# your own work you will run a package: DESeq2 (Love et al. 2014) or its
# Python version pydeseq2 (Muzellec et al. 2023) for RNA-seq counts, limma for
# log-expression (Ritchie et al. 2015), PLINK for [genotypes](../../../docs/terms/genotype.md). Their output
# tables use their own column names, and reading them is a skill of its own.
# This module runs our hand-built [estimator](../../../docs/terms/estimator.md) and the real tool on the **same
# data**, and goes through the output column by column, so that every number
# in a results table has a meaning you have seen before.

# %% [markdown]
# ## What you will learn
#
# | Statistics | Python |
# |---|---|
# | DESeq2's columns: `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, eqs. (57.1)-(57.2) | `pydeseq2` |
# | why the tool's [p-values](../../../docs/terms/p-value.md) and ours differ: [dispersion](../../../docs/terms/dispersion.md) [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), [Cook's distance](../../../docs/terms/leverage-and-cooks-distance.md), [independent filtering](../../../docs/terms/weighted-bh-and-independent-filtering.md) | |
# | limma's columns: `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `B`; the moderated t, eq. (57.3) | |
# | PLINK's association columns, eq. (57.4) | Module 13's `GeneralizedLinearModel` |

# %% [markdown]
# ## 0. Setup

# %%
import sys
import pathlib

course_root = pathlib.Path.cwd()
while not (course_root / "LICENSE").exists() and course_root != course_root.parent:
    course_root = course_root.parent
sys.path.insert(0, str(course_root / "statsPy"))

import numpy as np                       # numpy: arrays, maths, random numbers
import pandas as pd                      # pandas: tables
import matplotlib.pyplot as plt          # matplotlib: figures
from scipy import optimize, special, stats   # scipy: root finding, digamma/trigamma, distributions
from pydeseq2.dds import DeseqDataSet    # pydeseq2: DESeq2 in Python
from pydeseq2.ds import DeseqStats
import course                            # course helpers: course.show(), course.check()
from biostat import models, plots, simulate, testing   # course library

course.setup("57_reading_tool_output")
rng = np.random.default_rng(57)

# %% [markdown]
# ## 1. The data
#
# 1,000 genes, 6 control and 6 treated samples, [negative-binomial](../../../docs/terms/negative-binomial-distribution.md) counts
# (Module 13) with dispersion falling as expression rises, different
# sequencing depths, and 100 genes changed by treatment ([log2 fold change](../../../docs/terms/fold-change-and-log-fold-change.md)
# $\pm 1$).

# %%
n_genes = 1000
base_mean = np.exp(rng.uniform(np.log(5), np.log(5000), n_genes))
dispersion = 0.05 + 2 / base_mean                               # noisier at low counts
log2_fc = np.zeros(n_genes)
de = rng.choice(n_genes, 100, replace=False)
log2_fc[de] = rng.choice([-1, 1], 100)
treated = np.repeat([0, 1], 6)
depth = rng.uniform(0.6, 1.6, 12)
means = base_mean[:, None] * depth[None, :] * 2.0 ** (log2_fc[:, None] * treated[None, :])
counts = simulate.negative_binomial_counts(means, dispersion, rng)
genes = [f"gene_{k}" for k in range(n_genes)]
samples = [f"{'T' if t else 'C'}{i % 6 + 1}" for i, t in enumerate(treated)]
print(f"counts: {counts.shape[0]} genes x {counts.shape[1]} samples; library sizes {counts.sum(axis=0).min():,} to {counts.sum(axis=0).max():,}")

# %% [markdown]
# ## 2. DESeq2's table, column by column
#
# DESeq2 fits a negative-binomial [GLM](../../../docs/terms/generalised-linear-model.md) per gene (Module 13) with the sample's
# [size factor](../../../docs/terms/size-factor.md) as an [offset](../../../docs/terms/offset.md) (Module 20):
#
# $$K_{gj} \sim \text{NB}(\mu_{gj}, \alpha_g), \qquad \log \mu_{gj} = \log s_j + \beta_{g0} + \beta_{g1}\,\text{treated}_j \tag{57.1}$$
#
# where $K_{gj}$ is the count of gene $g$ in sample $j$, $s_j$ the size factor
# (median of ratios), and $\alpha_g$ the gene's dispersion, shrunk toward a
# trend over all genes (Module 33; Love et al. 2014). Its results table
# reports (eq. (57.2)):
#
# | column | meaning |
# |---|---|
# | `baseMean` | mean of the counts divided by size factors, over all samples |
# | `log2FoldChange` | $\hat\beta_{g1} / \log 2$: the treatment effect on the log2 scale |
# | `lfcSE` | its [standard error](../../../docs/terms/standard-error.md), from the GLM's information (eq. (13.5)), divided by $\log 2$ |
# | `stat` | the Wald statistic, `log2FoldChange / lfcSE` |
# | `pvalue` | $2\,P(Z > |\text{stat}|)$ |
# | `padj` | [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md) adjusted p (Module 08), after independent filtering; `NA` for filtered or [outlier](../../../docs/terms/outlier.md) genes |
#
# We run pydeseq2, then rebuild the same columns by hand: median-of-ratios
# size factors, and our `GeneralizedLinearModel` with the dispersion that
# pydeseq2 estimated (so that only the GLM is being compared).

# %%
count_table = pd.DataFrame(counts.T, index=samples, columns=genes)
metadata = pd.DataFrame({"condition": np.where(treated == 1, "treated", "control")}, index=samples)
dds = DeseqDataSet(counts=count_table, metadata=metadata, design="~condition", quiet=True)
dds.deseq2()
results = DeseqStats(dds, contrast=["condition", "treated", "control"], quiet=True)
results.summary()
table = results.results_df
course.show_table(table.head(5), digits=4)

# %%
# Our own version of the same columns.
log_means = np.log(np.where(counts > 0, counts, np.nan)).mean(axis=1)
keep = np.all(counts > 0, axis=1)
size_factors = np.exp(np.median(np.log(counts[keep]) - log_means[keep, None], axis=0))     # median of ratios
X = np.column_stack([np.ones(12), treated])
fitted_dispersion = dds.var["dispersions"].values
ours = []
for g in range(n_genes):
    fit = models.GeneralizedLinearModel(X, counts[g], ["intercept", "treated"], dispersion=fitted_dispersion[g],
                                        offset=np.log(size_factors))
    ours.append({"baseMean": np.mean(counts[g] / size_factors), "log2FoldChange": fit.coef[1] / np.log(2),
                 "lfcSE": fit.se[1] / np.log(2), "stat": fit.coef[1] / fit.se[1]})
ours = pd.DataFrame(ours, index=genes)
ours["pvalue"] = 2 * stats.norm.sf(np.abs(ours["stat"]))
print("size factors: ours vs pydeseq2, largest difference", np.max(np.abs(size_factors - dds.obs["size_factors"].values)).round(6))
for column in ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue"]:
    both = table[column].notna()
    print(f"{column:>15}: correlation with pydeseq2 {np.corrcoef(ours[column][both], table[column][both])[0, 1]:.5f}, "
          f"largest absolute difference {np.max(np.abs(ours[column][both] - table[column][both])):.3g}")
print(f"genes with padj = NA (filtered or outliers): {table['padj'].isna().sum()};  "
      f"padj < 0.05: {np.sum(table['padj'] < 0.05)} ({np.sum((table['padj'] < 0.05) & np.isin(np.arange(n_genes), de))} truly changed)")

fig, (left, right) = plt.subplots(1, 2, figsize=(12, 3.8))
left.scatter(table["log2FoldChange"], ours["log2FoldChange"], s=4, color=plots.PALETTE["blue"])
left.plot([-3, 3], [-3, 3], color="black", linestyle="--")
left.set_xlabel("pydeseq2 log2FoldChange")
left.set_ylabel("our GLM, same dispersion")
left.set_title("The same model gives the same estimates")
plots.volcano(right, table["log2FoldChange"].fillna(0).values, table["pvalue"].fillna(1).values,
              (table["padj"] < 0.05).values, labels=table.index.values, n_labels=5,
              title="Volcano plot of the pydeseq2 results", xlabel="log2FoldChange")
course.show(fig, "deseq2_columns")

# %% [markdown]
# `dds.var["dispersions"]` holds the final (shrunk) dispersion of each gene and
# `dds.obs["size_factors"]` the size factors. **What you see.** Our size
# factors match. With the same dispersions, our GLM reproduces
# `log2FoldChange`, `lfcSE`, `stat` and `pvalue` almost exactly (tiny
# differences come from the stopping rules of the two fitting loops), so every
# column is something you have built. Where results differ from a naive
# analysis, it is because of three extra steps DESeq2 takes: **dispersion
# shrinkage** toward the trend (which you would need to add to our moment
# estimates), **Cook's distance** checks that set `pvalue` to NA for genes
# dominated by one outlying sample, and **independent filtering**, which sets
# `padj` to NA for genes with too low a mean count to ever reach significance,
# so that BH is applied to fewer tests. Filtering on the mean is allowed
# because the mean does not depend on which samples were treated (Bourgon et
# al. 2010).

# %% [markdown]
# ## 3. limma's table and the moderated t
#
# limma works on log-scale values (for counts, log-CPM with voom weights, Law
# et al. 2014) and fits one [linear model](../../../docs/terms/linear-regression.md) per gene (Module 11). Its key step is
# the **moderated t**: each gene's [residual](../../../docs/terms/residual.md) [variance](../../../docs/terms/variance.md) $s_g^2$ is shrunk toward
# a common prior value $s_0^2$ (Module 33; Smyth 2004) (eq. (57.3)):
#
# $$\tilde s_g^2 = \frac{d_0 s_0^2 + d_g s_g^2}{d_0 + d_g}, \qquad \tilde t_g = \frac{\hat\beta_g}{\tilde s_g\sqrt{c_g}}$$
#
# where $d_g$ is the gene's residual [degrees of freedom](../../../docs/terms/degrees-of-freedom.md), $d_0$ the prior
# degrees of freedom estimated from all genes, and $c_g$ the unscaled
# variance of the coefficient ($[(\mathbf X^\top\mathbf X)^{-1}]_{11}$). The
# moderated t has $d_0 + d_g$ degrees of freedom. limma's `topTable` reports:
#
# | column | meaning |
# |---|---|
# | `logFC` | $\hat\beta_g$, the difference in mean log2 expression |
# | `AveExpr` | the gene's average log2 expression |
# | `t` | the moderated t, $\tilde t_g$ |
# | `P.Value` | from a [t distribution](../../../docs/terms/t-distribution.md) with $d_0 + d_g$ df |
# | `adj.P.Val` | BH adjusted |
# | `B` | log-odds that the gene is differentially expressed (an empirical Bayes quantity) |
#
# limma itself is an R package; the R version of this module runs it. Here
# we compute `logFC`, `AveExpr`, `t` and `P.Value` with limma's own
# method-of-moments estimate of $d_0$ and $s_0^2$ (Smyth 2004), which uses
# the digamma and trigamma functions (`special.digamma`, `special.polygamma(1, x)`)
# and a root finder (`optimize.brentq`).

# %%
log_cpm = np.log2((counts + 0.5) / (counts.sum(axis=0) + 1) * 1e6)
fit = np.linalg.lstsq(X, log_cpm.T, rcond=None)[0]
residuals = log_cpm.T - X @ fit
d_g = 12 - 2
s2 = np.sum(residuals ** 2, axis=0) / d_g
c_g = np.linalg.inv(X.T @ X)[1, 1]
# Smyth's moment method: e = log s^2 - digamma(d/2) + log(d/2) has variance
# trigamma(d/2) + trigamma(d0/2); solve for d0, then s0^2.
e = np.log(s2) - special.digamma(d_g / 2) + np.log(d_g / 2)
excess = np.var(e, ddof=1) - special.polygamma(1, d_g / 2)
d0 = optimize.brentq(lambda d: special.polygamma(1, d / 2) - excess, 1e-3, 1e4) if excess > 0 else np.inf
s0_2 = np.exp(np.mean(e) + special.digamma(d0 / 2) - np.log(d0 / 2))
s_tilde2 = (d0 * s0_2 + d_g * s2) / (d0 + d_g)
moderated_t = fit[1] / np.sqrt(s_tilde2 * c_g)
limma_like = pd.DataFrame({"logFC": fit[1], "AveExpr": log_cpm.mean(axis=1), "t": moderated_t,
                           "P.Value": 2 * stats.t.sf(np.abs(moderated_t), d0 + d_g)}, index=genes)
limma_like["adj.P.Val"] = testing.bh_adjust(limma_like["P.Value"])
ordinary_t = fit[1] / np.sqrt(s2 * c_g)
print(f"prior degrees of freedom d0 = {d0:.1f}, prior variance s0^2 = {s0_2:.3f}")
print(f"genes at adj.P.Val < 0.05: moderated t {np.sum(limma_like['adj.P.Val'] < 0.05)}, "
      f"ordinary t {np.sum(testing.bh_adjust(2 * stats.t.sf(np.abs(ordinary_t), d_g)) < 0.05)}")
top = limma_like.sort_values("P.Value").head(5)
course.show_table(top.assign(**{"P.Value": top["P.Value"].map("{:.2g}".format)}), digits=4)

# %% [markdown]
# **What you see.** With 10 residual degrees of freedom per gene, each
# gene's variance is noisy; borrowing $d_0$ degrees of freedom from all genes
# steadies it and finds more of the changed genes. Without voom's
# precision weights our numbers are close to, but not the same as, limma's;
# the R version shows the real columns side by side.

# %% [markdown]
# ## 4. PLINK's association columns
#
# PLINK (Purcell et al. 2007) tests each variant with a regression of the
# trait on the [allele](../../../docs/terms/allele.md) count (0, 1 or 2 copies of A1), with [covariates](../../../docs/terms/covariate.md):
# logistic for case/control (`--logistic`), linear for a quantitative trait
# (`--linear`). For a case/control trait each row reports (eq. (57.4)):
#
# | column | meaning |
# |---|---|
# | `CHR`, `SNP`, `BP` | chromosome, variant name, position |
# | `A1` | the allele being counted (the effect allele) |
# | `TEST` | `ADD`: the additive allele-count term (other rows are covariates) |
# | `NMISS` | number of people with a genotype |
# | `OR` | $e^{\hat\beta}$, the [odds ratio](../../../docs/terms/logistic-regression-and-odds-ratio.md) per copy of A1 (`BETA` for `--linear`) |
# | `STAT` | the Wald z (or t), $\hat\beta / \text{SE}$ |
# | `P` | its p-value |
#
# where $\hat\beta$ is the logistic regression coefficient of the allele
# count. We build those columns for five variants with Module 13's GLM.

# %%
n_people = 3000
case = rng.binomial(1, 0.4, n_people).astype(float)
rows = []
for k, (frequency, log_or) in enumerate([(0.3, 0.0), (0.2, 0.25), (0.45, 0.0), (0.1, 0.4), (0.35, -0.15)]):
    # Genotypes drawn so that cases carry more (or fewer) copies when log_or != 0.
    p_case = frequency * np.exp(log_or) / (1 - frequency + frequency * np.exp(log_or))
    genotype = np.where(case == 1, rng.binomial(2, p_case, n_people), rng.binomial(2, frequency, n_people)).astype(float)
    glm = models.GeneralizedLinearModel(np.column_stack([np.ones(n_people), genotype]), case, ["intercept", "A1"],
                                        family="binomial")
    rows.append({"CHR": 1, "SNP": f"rs{1000 + k}", "BP": 1_000_000 + 50_000 * k, "A1": "A", "TEST": "ADD",
                 "NMISS": n_people, "OR": np.exp(glm.coef[1]), "STAT": glm.coef[1] / glm.se[1],
                 "P": 2 * stats.norm.sf(abs(glm.coef[1] / glm.se[1]))})
plink = pd.DataFrame(rows)
course.show_table(plink.assign(P=plink["P"].map("{:.2g}".format)), digits=4)

# %% [markdown]
# **What you see.** A PLINK-style table: one row per variant, with the odds
# ratio per copy of the effect allele, its Wald statistic and p-value. Two
# reading tips: check which allele is A1 before comparing ORs across studies
# (a flipped allele turns OR into 1/OR), and in a [GWAS](../../../docs/terms/gwas.md) compare `P` with the
# genome-wide threshold $5 \times 10^{-8}$ (Module 24; Pe'er et al. 2008), not
# with 0.05.

# %% [markdown]
# ## What to take away
#
# 1. DESeq2's columns are a negative-binomial GLM per gene: `log2FoldChange`
#    is the coefficient on the log2 scale, `stat` its Wald z, `padj` BH after
#    filtering.
# 2. NA values in `pvalue` or `padj` are deliberate (outliers, low counts),
#    not errors.
# 3. limma's `t` is a moderated t that borrows variance information across
#    genes; `B` is a log-odds of differential expression.
# 4. PLINK's `OR`/`BETA` is per copy of A1; check A1 before comparing studies.
#
# ## Sources
#
# - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
# - Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 15:R29. [doi](https://doi.org/10.1186/gb-2014-15-2-r29)
# - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
# - Muzellec B, et al. (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39(9):btad547. [doi](https://doi.org/10.1093/bioinformatics/btad547)
# - Pe'er I, Yelensky R, Altshuler D, Daly MJ (2008). Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genetic Epidemiology* 32(4):381-385. [doi](https://doi.org/10.1002/gepi.20303)
# - Purcell S, et al. (2007). PLINK: a tool set for whole-genome association and population-based linkage analyses. *American Journal of Human Genetics* 81(3):559-575. [doi](https://doi.org/10.1086/519795)
# - Ritchie ME, et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 43(7):e47. [doi](https://doi.org/10.1093/nar/gkv007)
# - Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:3. [doi](https://doi.org/10.2202/1544-6115.1027)
#
# **Next:** [Applied 25 Proteomics](25_proteomics_missing_values.ipynb).
