# Topic 20: Bulk RNA-seq differential expression

**Notebook:** `20` [Python](../../statsPy/notebooks/bioinformatics/20_bulk_rnaseq_differential_expression.ipynb) | [R](../../statsR/notebooks/bioinformatics/20_bulk_rnaseq_differential_expression.Rmd), step 48 of 72 in the [reading order](../guide/reading-order.md).

## The question

Which genes change between conditions, given counts whose [variance](../terms/variance.md) grows
quadratically with the mean and only a handful of replicates?[^rna1][^rna2][^rna3]

## Model

$$K_{gj} \sim \mathrm{NB}\big(\mu_{gj},\ \phi_g\big), \qquad
\log \mu_{gj} = \log s_j + \mathbf{x}_j^\top\boldsymbol\beta_g, \tag{20.1}$$

with $\operatorname{Var}(K_{gj}) = \mu_{gj} + \phi_g\mu_{gj}^2$ from (4.9). Note
the structure: this is exactly the [GLM](../terms/generalised-linear-model.md) of (13.8) with a size-factor [offset](../terms/offset.md),
applied $G$ times, plus information sharing across $g$ to estimate $\phi_g$.

## Key equations

**Why raw counts and not [TPM](../terms/tpm-and-cpm.md).** TPM/FPKM are ratios that have already divided out
[library size](../terms/library-size.md); feeding them to (20.1) discards the count information that
determines the variance. A gene at 5 counts and a gene at 5000 counts can have
the same TPM but vastly different precision. [Normalisation](../terms/normalisation.md) belongs in the
**offset** $\log s_j$, not in the response.

**Median-of-ratios [size factors](../terms/size-factor.md) (DESeq2).**

$$s_j = \operatorname{median}_{g \,:\, K_{gv} > 0 \,\forall v}
\left( \frac{K_{gj}}{\big(\prod_{v=1}^{n} K_{gv}\big)^{1/n}} \right). \tag{20.2}$$

where $K_{gj}$ is the count of gene $g$ in sample $j$, $n$ the number of
samples, $v$ runs over samples, the denominator is gene $g$'s geometric mean
across samples, and the median is taken over genes with no zero count; $s_j$ is
sample $j$'s size factor.

The reference is the geometric mean across samples, so (20.2) is robust: a few
very highly expressed genes cannot dominate, which plain total-count scaling
allows. **TMM (edgeR)** achieves the same goal by trimming M-values
$M_{gj} = \log_2(K_{gj}/N_j) - \log_2(K_{gr}/N_r)$ and A-values, then taking a
precision-weighted mean of the middle. Both correct *composition* [bias](../terms/bias.md): if one
gene takes 40% of the library in treated samples, every other gene appears
down-regulated unless corrected.[^robinson] Both also assume that most genes do not
change. When that fails, the size factors are wrong and unchanged genes look
changed.[^evans]

**[Dispersion](../terms/dispersion.md) estimation with [empirical Bayes](../terms/shrinkage-and-empirical-bayes.md).** With $n = 3$ per group, the
gene-wise $\hat\phi_g$ is hopeless on its own. The fix is to fit a mean-dispersion
trend across all genes and shrink toward it:

$$\log\hat\phi_g \ \big|\ \phi^{\text{trend}}(\bar\mu_g) \ \sim\
\mathcal{N}\big(\log\phi^{\text{trend}}(\bar\mu_g),\ \sigma_d^2\big), \tag{20.3}$$

where $\phi^{\text{trend}}(\bar\mu_g)$ is the trend at the mean count $\bar\mu_g$ of the gene and
$\sigma_d$ the spread of the true log dispersions around the trend.[^rna1]

![Dispersion shrinkage and MA plot](../figures/topics/t20_dispersion_ma.png)

*Left: with 3 replicates per gene, dispersion estimates scatter wildly; shrinking toward the fitted trend (blue) stabilises them. Right: low-count genes produce huge raw fold changes; shrinkage pulls them in.*

and take the [posterior](../terms/prior-and-posterior.md) mode as $\hat\phi_g^{\mathrm{MAP}}$. Genes with extreme
gene-wise dispersion are shrunk least (they are flagged as [outliers](../terms/outlier.md)), genes with
little information are shrunk most. This is (5.1) in action: accepting bias to
crush variance.

**Quasi-likelihood F-test (edgeR).** Rather than assuming $\hat\phi_g$ is known,
a QL model adds a gene-specific quasi-dispersion $\sigma_g^2$ on top of the [NB](../terms/negative-binomial-distribution.md)
trended dispersion, shrinks it with empirical Bayes, and tests with an
$F$-distribution that carries the uncertainty of that estimate:

$$F_g = \frac{\text{deviance-based statistic}}{\tilde\sigma_g^2}
\ \sim\ F_{d_1,\; d_2 + d_0}. \tag{20.4}$$

The extra $d_0$ df from the prior is why QL tests control the error rate better
than [likelihood-ratio tests](../terms/wald-and-likelihood-ratio-tests.md) at small $n$ - this is the currently recommended
edgeR workflow.[^rna3]

**voom: turning counts into weighted Gaussians.** Compute
$y_{gj} = \log_2\!\big((K_{gj}+0.5)/(N_j+1)\times 10^6\big)$ (the log-CPM of
gene $g$ in sample $j$, with $K_{gj}$ its count and $N_j$ the library size),
fit a LOWESS curve $\mathrm{lo}(\cdot)$ of the *square root* of each gene's
[residual](../terms/residual.md) [standard deviation](../terms/standard-deviation.md) against its mean log-count, and derive a **per
observation** precision weight

$$w_{gj} = \frac{1}{\big[\mathrm{lo}(\hat\mu_{gj})\big]^{4}}, \tag{20.5}$$

where $\hat\mu_{gj}$ is the fitted log-count of gene $g$ in sample $j$ and
$\mathrm{lo}(\hat\mu_{gj})$ the curve's predicted $\sqrt{\mathrm{SD}}$ at that
level, so $\mathrm{lo}^4$ is a predicted variance and $w_{gj}$ its inverse: low
counts, which are noisier on the log scale, get small weights. Then run
weighted `limma` [linear models](../terms/linear-regression.md). voom's advantage is access to the whole
linear-model toolkit - arbitrary designs, `duplicateCorrelation` for repeated
measures, [contrasts](../terms/contrast.md) - while still respecting the mean-variance trend.

**Moderated t (limma's empirical Bayes), the workhorse of small-$n$ omics.**
Shrink each gene's residual variance toward a pooled prior:

$$\tilde{s}_g^2 = \frac{d_0 s_0^2 + d_g s_g^2}{d_0 + d_g},
\qquad
\tilde{t}_g = \frac{\hat\beta_g}{\tilde{s}_g\sqrt{\mathbf{c}^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{c}}}
\ \sim\ t_{d_g + d_0}. \tag{20.6}$$

where $s_g^2$ is gene $g$'s residual variance with $d_g$ residual degrees of
freedom, $s_0^2$ and $d_0$ the prior variance and the prior's weight in degrees
of freedom, $\tilde s_g^2$ the moderated (shrunken) variance, $\hat\beta_g$ the
estimated contrast, $\mathbf{c}$ the contrast vector that picks it out of the
coefficients (for example $(0, 1)^\top$ for "treated minus control"), and
$\tilde t_g$ the moderated t statistic. $(d_0, s_0^2)$ are estimated from the
distribution of all $G$ sample variances.
Equation (20.6) buys you $d_0$ extra [degrees of freedom](../terms/degrees-of-freedom.md) - often the equivalent of
several extra samples - and removes the pathology where a gene with an
accidentally tiny $s_g$ tops the list.

**[Log fold-change](../terms/fold-change-and-log-fold-change.md) shrinkage.** The MLE of $\beta_g$ is wildly noisy for
low-count genes. `apeglm`[^zhu] and `ashr` place a heavy-tailed prior on $\beta_g$ and
report the posterior:

$$\hat\beta_g^{\text{shrunk}} = \arg\max_{\beta}\ \big[\ell_g(\beta) + \log \pi(\beta)\big]. \tag{20.7}$$

**Use shrunken LFCs for ranking, visualisation and thresholds; use the
unshrunken [test statistic](../terms/test-statistic.md) for the hypothesis test.** Mixing them up (ranking by
raw LFC) puts noise at the top of your gene list.

**[Independent filtering](../terms/weighted-bh-and-independent-filtering.md).** Remove genes with low counts *before* multiplicity
adjustment using an outcome-independent criterion - e.g. edgeR's
`filterByExpr`, which requires a minimum CPM in at least the size of the
smallest group. Because mean expression is independent of the [p-value](../terms/p-value.md) under the
null but strongly predicts [power](../terms/power.md), this raises discoveries without breaking [FDR](../terms/false-discovery-rate.md)
control (Topic 8).

**Testing against a threshold.** To find genes whose change exceeds a
biologically meaningful $\tau$, test

$$H_0: |\beta_g| \le \tau \quad \text{versus} \quad H_1: |\beta_g| > \tau \tag{20.7a}$$

where $\beta_g$ is the log2 fold change of gene $g$ and $\tau$ (tau) the
smallest change worth reporting ($\tau = \log_2 1.5 = 0.585$ for a 1.5-fold
change).[^treat] Use DESeq2's `lfcThreshold` or limma's `treat` rather than filtering a
$\beta_g = 0$ result list by $|\hat\beta_g| > \tau$. The latter has no error
control for the threshold claim.

**More replicates or more reads?** For a gene with mean count $\mu$ the squared relative noise
is $1/\mu + \phi$. More reads lower only the first part. In a human cell line, more than 10
million reads per sample gave little extra power, while each replicate helped.[^liu] With three
replicates per condition, most tools found only 20% to 40% of the genes that 42 replicates
showed; the authors recommend at least six, and at least twelve for small changes.[^schurch]

**Large human cohorts.** With dozens of patients per group, the count models can break: in
some datasets the real false discovery rate of DESeq2 and edgeR was above 20% at a target of
5%. The authors recommend the [Wilcoxon rank-sum test](../terms/mann-whitney-test.md) there.[^li]

## Diagnostics

Dispersion-vs-mean plot (should show shrinkage toward a smooth trend), MA plot
(symmetric around zero; asymmetry means a normalisation problem), p-value
[histogram](../terms/histogram.md) (6.2), sample-distance heatmap and [PCA](../terms/principal-component-analysis.md) coloured by every [covariate](../terms/covariate.md),
and [Cook's distance](../terms/leverage-and-cooks-distance.md) for count outliers.

## Decision rules

1. Raw integer counts into the count model; never rounded TPMs.
2. Put every known nuisance factor in the design (19.4) rather than correcting
   the count matrix.
3. Filter low counts by a rule that does not use the group labels, before
   FDR.[^bourgon]
4. Report shrunken LFC + adjusted p-value + base mean, and verify your contrast
   encodes the comparison you meant.

## Why this topic matters

Learn count-based inference through gene filtering, library normalization, [design matrices](../terms/design-matrix.md), dispersion estimation, contrasts, effect-size shrinkage, multiplicity, and diagnostics. Current Bioconductor workflows present DESeq2, edgeR, and limma-voom as principal alternatives; DESeq2 expects raw integer counts and supports designs such as batch plus condition.[^19][^20][^21]

### What it covers

- Read and fragment counts, transcript quantification, and gene-level summarization.
- Raw counts versus TPM/FPKM and why normalized abundance is not a substitute for count-model input.
- Library-size and composition normalization.
- Low-expression filtering independent of the tested outcome.
- Negative-binomial mean-variance modelling.
- Dispersion estimation and empirical Bayes shrinkage.
- Quasi-likelihood inference.
- voom mean-variance weights and linear modelling.
- Design matrices for batch, pairing, [interactions](../terms/interaction.md), and continuous covariates.
- Coefficient tests, contrasts, and omnibus tests.
- Log2 fold-change estimation and shrinkage.
- MA plots, dispersion plots, sample distances, and residual diagnostics.
- Transcript-level uncertainty and differential transcript usage.

The current edgeR guidance recommends filtering lowly expressed features, normalizing effective library sizes, and using quasi-likelihood fitting and testing. DESeq2's current vignette recommends importing transcript quantifications through `tximport` for gene-level analysis and allows explicit adjustment for batch in the design.[^21][^22]

### Data to practise on

- Gene-level raw count matrices with sample metadata.
- Transcript-level estimates with inferential replicates.
- Paired treatment/control RNA-seq.
- Factorial or time-course RNA-seq.

### What you should be able to decide

- Choose between negative-binomial and voom-based frameworks based on design, data, and inferential needs.
- Include known nuisance factors without correcting the count matrix into an uninterpretable form.
- Interpret shrunken fold changes separately from hypothesis-test statistics.
- Validate that the contrast corresponds to the intended biological comparison.

## Real data to try

**`airway`**, GEO [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778),
Himes *et al.* 2014[^himes]

Four primary human airway smooth muscle cell lines, each with an untreated and
a dexamethasone-treated sample. This is exactly the structure module 20
simulates: **n = 4 per arm, paired by cell line**, which is why the module
insists that dispersion cannot be estimated per gene without shrinkage.

```r
library(airway); data(airway)
se <- airway
se$dex <- relevel(se$dex, "untrt")   # set the reference level EXPLICITLY (Module 20)
counts <- assay(se); design <- colData(se)
```

Because samples are paired by cell line, the correct design includes the cell
line: `~ cell + dex`.

**Case study C2 analyses these data**, from the count file to the results table. The files are in
`data/real/`, so nothing has to be downloaded. With our own method, 3,620 genes are found with the cell
line in the design and 1,421 without it. Two surprises wait in the data:

* The paper says that all four donors are men. One of them (N061011) has thousands of *XIST* reads and
  almost no reads from the Y chromosome. Wrong labels are common in public data.[^toker]
* The gene *ALOX15B* has no read in any untreated sample. A test that divides the estimate by its
  [standard error](../terms/standard-error.md) misses it, although the change is clear. This is separation;[^separation] a [likelihood](../terms/likelihood-and-maximum-likelihood.md)
  ratio test finds the gene.

## Sources

[^rna2]: Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 15:R29.
[^rna3]: Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK (2025). edgeR v4: powerful differential analysis of sequencing data with expanded functionality. *Nucleic Acids Research* 53:gkaf018.
[^19]: [RNA-seq workflow: gene-level exploratory analysis and ...](https://www.bioconductor.org/packages//release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html)
[^20]: [RNA-seq workflow: gene-level exploratory analysis and ...](https://bioconductor.org/help/course-materials/2022/CSAMA/lab/2-tuesday/lab-03-rnaseq/rnaseqGene_CSAMA2022.html)
[^21]: [Analyzing RNA-seq data with DESeq2](https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
[^22]: [edgeR: differential analysis of sequence read count data User's Guide](https://bioconductor.org/packages//release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
[^rna1]: Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
[^robinson]: Robinson MD, Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11:R25. [doi](https://doi.org/10.1186/gb-2010-11-3-r25)
[^evans]: Evans C, Hardin J, Stoebel DM (2018). Selecting between-sample RNA-Seq normalization methods from the perspective of their assumptions. *Briefings in Bioinformatics* 19(5):776-792. [doi](https://doi.org/10.1093/bib/bbx008)
[^bourgon]: Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
[^zhu]: Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084-2092. [doi](https://doi.org/10.1093/bioinformatics/bty895)
[^treat]: McCarthy DJ, Smyth GK (2009). Testing significance relative to a fold-change threshold is a TREAT. *Bioinformatics* 25(6):765-771. [doi](https://doi.org/10.1093/bioinformatics/btp053)
[^liu]: Liu Y, Zhou J, White KP (2014). RNA-seq differential expression studies: more sequence or more replication? *Bioinformatics* 30(3):301-304. [doi](https://doi.org/10.1093/bioinformatics/btt688)
[^schurch]: Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
[^li]: Li Y, Ge X, Peng F, Li W, Li JJ (2022). Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 23:79. [doi](https://doi.org/10.1186/s13059-022-02648-4)
[^himes]: Himes BE, et al. (2014). RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS One* 9(6):e99625. [doi](https://doi.org/10.1371/journal.pone.0099625)
[^toker]: Toker L, Feng M, Pavlidis P (2016). Whose sample is it anyway? Widespread misannotation of samples in transcriptomics studies. *F1000Research* 5:2103. [doi](https://doi.org/10.12688/f1000research.9471.2)
[^separation]: Heinze G, Schemper M (2002). A solution to the problem of separation in logistic regression. *Statistics in Medicine* 21(16):2409-2419. [doi](https://doi.org/10.1002/sim.1047)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 40: Designing a simulation study](topic-40-designing-a-simulation-study.md) | Next: [Topic 21: Single-cell RNA-seq: replicated inference](topic-21-single-cell-rna-seq-replicated-inference.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
