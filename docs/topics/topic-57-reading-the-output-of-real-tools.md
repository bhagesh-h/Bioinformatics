# Topic 57: Reading the output of real tools

**Notebook:** `57` [Python](../../statsPy/notebooks/bioinformatics/57_reading_tool_output.ipynb) | [R](../../statsR/notebooks/bioinformatics/57_reading_tool_output.Rmd), step 58 of 74 in the [reading order](../guide/reading-order.md).

## The question

What does each column of a DESeq2, limma or PLINK results table mean, and
how does it connect to the [estimators](../terms/estimator.md) built by hand in this course?

## Key equations

**DESeq2's model** for the count $K_{gj}$ of gene $g$ in sample $j$:

$$K_{gj} \sim \text{NB}(\mu_{gj}, \alpha_g), \qquad \log \mu_{gj} = \log s_j + \mathbf x_j^\top\boldsymbol\beta_g. \tag{57.1}$$

where $s_j$ is the median-of-ratios [size factor](../terms/size-factor.md) (eq. (20.2)), $\alpha_g$ the
[dispersion](../terms/dispersion.md) [shrunk](../terms/shrinkage-and-empirical-bayes.md) toward a fitted trend, and $\boldsymbol\beta_g$ fitted by
IRLS (eqs. (13.3)-(13.5)).

**DESeq2's results columns** for a coefficient $\beta_{g1}$:

$$\texttt{log2FoldChange} = \frac{\hat\beta_{g1}}{\log 2}, \quad \texttt{lfcSE} = \frac{\text{SE}(\hat\beta_{g1})}{\log 2}, \quad \texttt{stat} = \frac{\hat\beta_{g1}}{\text{SE}(\hat\beta_{g1})}, \quad \texttt{pvalue} = 2\,\Phi(-|\texttt{stat}|). \tag{57.2}$$

where $\Phi$ is the [standard normal](../terms/standard-normal-and-z-score.md) CDF; `baseMean` is the mean of
$K_{gj}/s_j$, and `padj` is the [Benjamini-Hochberg](../terms/benjamini-hochberg.md) adjustment (eq. (8.7))
after [independent filtering](../terms/weighted-bh-and-independent-filtering.md) on `baseMean`. `NA` [p-values](../terms/p-value.md) mark Cook's-distance
[outliers](../terms/outlier.md); `NA` `padj` marks filtered genes.

**limma's moderated t** for coefficient $\beta_g$ with unscaled [variance](../terms/variance.md)
$c_g$:

$$\tilde s_g^2 = \frac{d_0 s_0^2 + d_g s_g^2}{d_0 + d_g}, \qquad \tilde t_g = \frac{\hat\beta_g}{\tilde s_g\sqrt{c_g}} \sim t_{d_0 + d_g}. \tag{57.3}$$

where $s_g^2$ is the [residual](../terms/residual.md) variance on $d_g$ [degrees of freedom](../terms/degrees-of-freedom.md) and
$d_0$, $s_0^2$ the prior degrees of freedom and variance estimated by
moments of $\log s_g^2$ (Smyth 2004). `logFC` is $\hat\beta_g$, `AveExpr`
the mean log2 expression, `B` the log [posterior](../terms/prior-and-posterior.md) odds of differential
expression.

**PLINK's additive test** for variant [allele](../terms/allele.md) count $G_i \in \{0, 1, 2\}$:

$$\operatorname{logit} P(Y_i = 1) = \beta_0 + \beta_1 G_i + \boldsymbol\gamma^\top\mathbf c_i, \qquad \texttt{OR} = e^{\hat\beta_1}, \quad \texttt{STAT} = \hat\beta_1/\text{SE}(\hat\beta_1). \tag{57.4}$$

where $G_i$ counts copies of allele A1 and $\mathbf c_i$ are [covariates](../terms/covariate.md);
`--linear` reports `BETA` $= \hat\beta_1$ for a quantitative trait.

## Decision rules

1. Map every column of a results table to its model quantity before
   interpreting it.
2. Treat `NA` values as deliberate filters, and report how many there are.
3. Check the reference level (DESeq2) and the effect allele (PLINK) before
   reading signs or comparing studies.
4. Compare [GWAS](../terms/gwas.md) p-values with $5 \times 10^{-8}$, omics p-values after
   multiple-testing adjustment.

## Why this topic matters

**The decision it supports:** Map DESeq2, limma and PLINK columns to the models.

**What goes wrong without it:** Misread columns, signs and NAs.

## Sources

- Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
- Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 15:R29. [doi](https://doi.org/10.1186/gb-2014-15-2-r29)
- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
- Muzellec B, et al. (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39(9):btad547. [doi](https://doi.org/10.1093/bioinformatics/btad547)
- Pe'er I, Yelensky R, Altshuler D, Daly MJ (2008). Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genetic Epidemiology* 32(4):381-385. [doi](https://doi.org/10.1002/gepi.20303)
- Purcell S, et al. (2007). PLINK: a tool set for whole-genome association and population-based linkage analyses. *American Journal of Human Genetics* 81(3):559-575. [doi](https://doi.org/10.1086/519795)
- Ritchie ME, et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 43(7):e47. [doi](https://doi.org/10.1093/nar/gkv007)
- Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:3. [doi](https://doi.org/10.2202/1544-6115.1027)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 59: Where clock signal comes from, and clocks measured over time](topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md) | Next: [Topic 25: Proteomics and metabolomics](topic-25-proteomics-and-metabolomics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
