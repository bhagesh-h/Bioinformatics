# Topic 23: DNA methylation and epigenomics

**Notebook:** `23` [Python](../../statsPy/notebooks/bioinformatics/23_methylation_epigenomics.ipynb) | [R](../../statsR/notebooks/bioinformatics/23_methylation_epigenomics.Rmd), step 51 of 72 in the [reading order](../guide/reading-order.md).

## The question

Methylation is a bounded proportion measured with strong probe-level and
cell-composition [confounding](../terms/confounder.md). On which scale do we model, and what is the
confounder?[^meth1][^meth2]

## Key equations

**Beta and [M-values](../terms/beta-value-and-m-value.md).** From methylated and unmethylated intensities,

$$\beta = \frac{M_{\text{int}}}{M_{\text{int}} + U_{\text{int}} + \alpha}, \qquad
M = \log_2\frac{\beta}{1-\beta}. \tag{23.1}$$

where $M_{\text{int}}$ and $U_{\text{int}}$ are the methylated and unmethylated
probe intensities, $\alpha$ a small constant, $\beta$ the beta value (fraction
methylated) and $M$ the M-value (2.4).

![Beta versus M-values](../figures/topics/t23_beta_m.png)

*The same 3,000 CpGs: on the beta scale the spread depends on the mean (squeezed near 0 and 1); on the M scale it is roughly constant, as linear models assume.*

The constant $\alpha$ (typically 100) stabilises low-intensity probes. The
[variance](../terms/variance.md) of a beta value is intrinsically [heteroscedastic](../terms/heteroscedasticity.md) - near 0 or 1 it is
compressed by the boundary - so [linear models](../terms/linear-regression.md) on $\beta$ have systematically
wrong [standard errors](../terms/standard-error.md) for extreme probes. **Model on M, report on $\beta$.**[^du]
Convert an M-value effect back for reporting with
$\beta = 2^M/(2^M+1)$.

**Bisulfite sequencing** gives counts, not intensities: $y_{ij}$ methylated of
$N_{ij}$ total reads. Use a **[beta-binomial](../terms/beta-binomial-distribution.md)** [GLM](../terms/generalised-linear-model.md):

$$y_{ij}\mid \pi_{ij} \sim \mathrm{Bin}(N_{ij},\pi_{ij}), \quad
\pi_{ij}\sim\mathrm{Beta}(a_{ij},b_{ij}), \quad
\operatorname{logit}\mathbb{E}[\pi_{ij}] = \mathbf{x}_j^\top\boldsymbol\beta_i, \tag{23.2}$$

where $y_{ij}$ is the number of methylated reads at [CpG](../terms/cpg.md) $i$ in sample $j$,
$N_{ij}$ the total reads (coverage), $\pi_{ij}$ the sample's true methylation
fraction, $\mathrm{Beta}(a, b)$ the [beta distribution](../terms/beta-distribution.md)
for a fraction $\pi \in (0,1)$, with density
$\pi^{a-1}(1-\pi)^{b-1}/B(a,b)$, shapes $a, b > 0$ and mean $a/(a+b)$, $\mathbf{x}_j$ the sample's [covariates](../terms/covariate.md) and
$\boldsymbol\beta_i$ their effects at CpG $i$; the [overdispersion](../terms/overdispersion.md) below uses
$\rho = 1/(a+b+1)$.

Its variance $N\pi(1-\pi)[1+(N-1)\rho]$ carries the overdispersion that a
plain [binomial](../terms/binomial-distribution.md) misses. Coverage varies enormously across CpGs, and a binomial
model would treat a 200x site as 100x more certain than a 2x site without
accounting for biological variability.[^dolzhenko] DSS also shares information between CpGs, which
helps most with few replicates.[^feng]

**Cell composition is the dominant confounder.** Whole blood methylation mostly
measures *which cells are present*: in five published studies of age, cell composition
explained much of the variation.[^jaffe] The standard reference-based [deconvolution](../terms/deconvolution.md)
(Houseman[^houseman]) solves a constrained regression of the sample profile against a
reference matrix $\mathbf{R}$ of cell-type-specific methylation:

$$\hat{\mathbf{w}}_j = \arg\min_{\mathbf{w}\ge 0,\ \sum_c w_c = 1}
\big\|\mathbf{y}_j - \mathbf{R}\mathbf{w}\big\|_2^2. \tag{23.3}$$

where $\mathbf{y}_j$ is the methylation profile of sample $j$ across CpGs,
$\mathbf{R}$ the reference matrix (one column per cell type $c$), $\mathbf{w}$
the cell-type proportions ($w_c \ge 0$, summing to 1), and $\hat{\mathbf{w}}_j$
the estimated proportions for sample $j$.

Then decide, from biology, whether the estimated proportions $\hat{\mathbf{w}}$
are a **confounder** (adjust for them), a **[mediator](../terms/mediator.md)** (adjusting removes the
effect you wanted - see Topic 32), or the **outcome** itself.

**Probe-wise testing** is limma on M-values with [empirical Bayes](../terms/shrinkage-and-empirical-bayes.md) (20.6), followed
by [BH](../terms/benjamini-hochberg.md) across ~850,000 probes. For EPIC arrays the proposed 5% family-wise
threshold is $p < 9\times10^{-8}$.[^mansell] Mandatory filtering, all outcome-independent:
detection [p-value](../terms/p-value.md) failures, cross-reactive probes (6% of the 450K array[^chen]), probes overlapping common
[SNPs](../terms/snp.md), and sex chromosomes (unless sex is the question).

**Regions, not just positions.** Neighbouring CpGs are spatially correlated, so
a DMR is more interpretable and better powered than isolated DMPs. Region-level
methods combine adjacent statistics with a kernel and assess significance by
[permutation](../terms/permutation-test.md), accounting for the [correlation](../terms/correlation.md) that makes naive combination
anticonservative.[^bump]

**Differential variability** is a distinct hypothesis,

$$H_0: \operatorname{Var}(M_{ij} \mid \text{group } 1) = \operatorname{Var}(M_{ij} \mid \text{group } 2), \qquad
\text{tested on } \ |M_{ij} - \tilde{M}_{i,\text{group}(j)}| \tag{23.3a}$$

where $M_{ij}$ is the M-value of CpG $i$ in sample $j$ and
$\tilde{M}_{i,\text{group}(j)}$ the median of CpG $i$ in sample $j$'s group: a
group whose samples scatter more has larger absolute deviations, and a
moderated [t-test](../terms/t-test.md) on those deviations compares the spreads (a Levene-type
test). The method DiffVar tests this for cancer and ageing data.[^diffvar]

**[Enrichment](../terms/gene-set-and-enrichment.md) [bias](../terms/bias.md).** Genes are represented by unequal numbers of probes on the
array (promoter CpG islands are densely covered), so a naive gene-set test on
"genes with a significant CpG" is biased toward gene length / probe count.
Correct for probes-per-gene (this is what `missMethyl::gometh` does).[^geeleher][^meth1]

**Epigenetic clocks.** A clock predicts age from methylation[^horvath] (more in Topic 54):

$$\widehat{\text{age}}_j = w_0 + \sum_{i \in \text{clock}} w_i\,\beta_{ij}, \qquad
\text{AgeAccel}_j = \widehat{\text{age}}_j - \big(\hat c_0 + \hat c_1\,\text{age}_j\big) \tag{23.3b}$$

where $\beta_{ij}$ is the beta value of clock CpG $i$ in sample $j$, $w_i$ the
weights learned by an elastic-net regression, $\text{age}_j$ chronological age,
and $\hat c_0 + \hat c_1\,\text{age}_j$ the fitted line of predicted on
chronological age across samples. A clock is a [penalised regression](../terms/lasso-and-ridge-regression.md), so everything in
Topic 31 applies: [normalisation](../terms/normalisation.md) and feature selection inside the fold, split by
donor, and validate externally. "[Age acceleration](../terms/age-acceleration.md)" is the *[residual](../terms/residual.md)* from
regressing predicted on chronological age; using raw predicted age as a
phenotype re-introduces the age signal you meant to remove.

## Decision rules

1. Model M, report $\beta$. Model bisulfite counts as beta-binomial.
2. Decide the causal role of cell composition before adjusting.
3. Filter probes by outcome-independent quality criteria first.
4. Use region-level inference for spatially correlated CpGs.
5. Correct gene-set tests for probe-number bias.

## Why this topic matters

Learn the distinct roles of beta values, M-values, probe design, cell composition, genomic annotation, and region-level inference. Current methylation workflows cover quality control, filtering, normalization, probe-wise differential methylation, regions, differential variability, gene-set analysis, and cell-composition estimation.[^31][^32]

### What it covers

- IDAT intensities, detection p-values, beta values, M-values, and probe annotations.
- Background correction, dye bias, and normalization.
- Cross-reactive probes, SNP-affected probes, sex chromosomes, replicate probes, and failed measurements.
- Beta values for interpretation versus M-values for modelling.
- Differentially methylated positions and regions.
- Differential variability.
- Cell-type composition estimation and adjustment.
- Age, smoking, sex, ancestry, and technical confounding.
- [Batch effects](../terms/batch-effect.md) and unwanted variation.
- Probe-wise linear models and empirical Bayes moderation.
- [Multiple testing](../terms/multiple-testing.md) and spatially correlated CpGs.
- Enrichment bias caused by unequal probe representation per gene.
- Epigenetic clocks: training, [calibration](../terms/calibration.md), transportability, and [leakage](../terms/data-leakage.md).

The `missMethyl` workflow uses linear models and empirical Bayes methods for differential methylation and supports differential variability; its workflow recommends M-values for formal probe-wise modelling after appropriate normalization and filtering.[^33][^31]

### Data to practise on

- Illumina methylation-array IDAT data.
- CpG beta and M-value matrices.
- Bisulfite-sequencing methylated and total read counts.
- Epigenetic-age scores with chronological age and phenotype metadata.

### What you should be able to decide

- Choose a modelling scale separately from a presentation scale.
- Decide whether cell composition is a confounder, mediator, or biological outcome.
- Separate site-level and region-level hypotheses.
- Prevent leakage when evaluating methylation-based predictors.

## Real data to try

**`minfiData`** for a small worked 450k example; **TCGA 450k/EPIC** via
`curatedTCGAData` for a real cohort.

The module's central point - that beta values are heteroscedastic and M-values
are the right scale for testing - is easiest to see on real data by plotting
the mean-variance relationship of both scales.

## Sources

[^31]: [Contents](https://bioconductor.org/packages/release/bioc/vignettes/missMethyl/inst/doc/missMethyl.html)
[^32]: [A cross-package Bioconductor workflow for analysing ...](https://www.bioconductor.org/packages/release/workflows/vignettes/methylationArrayAnalysis/inst/doc/methylationArrayAnalysis.html)
[^33]: [missMethyl.pdf](https://bioconductor.org/packages/devel/bioc/manuals/missMethyl/man/missMethyl.pdf)
[^meth1]: Phipson B, Maksimovic J, Oshlack A (2016). missMethyl: an R package for analyzing data from Illumina's HumanMethylation450 platform. *Bioinformatics* 32(2):286-288. [doi](https://doi.org/10.1093/bioinformatics/btv560)
[^meth2]: Maksimovic J, Phipson B, Oshlack A (2016). A cross-package Bioconductor workflow for analysing methylation array data. *F1000Research* 5:1281. [doi](https://doi.org/10.12688/f1000research.8839.3)
[^du]: Du P, et al. (2010). Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics* 11:587. [doi](https://doi.org/10.1186/1471-2105-11-587)
[^geeleher]: Geeleher P, et al. (2013). Gene-set analysis is severely biased when applied to genome-wide methylation data. *Bioinformatics* 29(15):1851-1857. [doi](https://doi.org/10.1093/bioinformatics/btt311)
[^dolzhenko]: Dolzhenko E, Smith AD (2014). Using beta-binomial regression for high-precision differential methylation analysis in multifactor whole-genome bisulfite sequencing experiments. *BMC Bioinformatics* 15:215. [doi](https://doi.org/10.1186/1471-2105-15-215)
[^feng]: Feng H, Conneely KN, Wu H (2014). A Bayesian hierarchical model to detect differentially methylated loci from single nucleotide resolution sequencing data. *Nucleic Acids Research* 42(8):e69. [doi](https://doi.org/10.1093/nar/gku154)
[^jaffe]: Jaffe AE, Irizarry RA (2014). Accounting for cellular heterogeneity is critical in epigenome-wide association studies. *Genome Biology* 15:R31. [doi](https://doi.org/10.1186/gb-2014-15-2-r31)
[^houseman]: Houseman EA, et al. (2012). DNA methylation arrays as surrogate measures of cell mixture distribution. *BMC Bioinformatics* 13:86. [doi](https://doi.org/10.1186/1471-2105-13-86)
[^mansell]: Mansell G, et al. (2019). Guidance for DNA methylation studies: statistical insights from the Illumina EPIC array. *BMC Genomics* 20:366. [doi](https://doi.org/10.1186/s12864-019-5761-7)
[^chen]: Chen YA, et al. (2013). Discovery of cross-reactive probes and polymorphic CpGs in the Illumina Infinium HumanMethylation450 microarray. *Epigenetics* 8(2):203-209. [doi](https://doi.org/10.4161/epi.23470)
[^bump]: Jaffe AE, et al. (2012). Bump hunting to identify differentially methylated regions in epigenetic epidemiology studies. *International Journal of Epidemiology* 41(1):200-209. [doi](https://doi.org/10.1093/ije/dyr238)
[^diffvar]: Phipson B, Oshlack A (2014). DiffVar: a new method for detecting differential variability with application to methylation in cancer and aging. *Genome Biology* 15:465. [doi](https://doi.org/10.1186/s13059-014-0465-4)
[^horvath]: Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 22: Flow, mass, and imaging cytometry](topic-22-flow-mass-and-imaging-cytometry.md) | Next: [Topic 58: Peaks: CUT&RUN, CUT&Tag and ChIP-seq](topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
