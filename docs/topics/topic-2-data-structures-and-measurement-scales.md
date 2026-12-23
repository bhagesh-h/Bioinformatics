# Topic 2: Data structures and measurement scales

**Notebook:** `02` [Python](../../statsPy/notebooks/core/02_data_structures_and_scales.ipynb) | [R](../../statsR/notebooks/core/02_data_structures_and_scales.Rmd), step 10 of 74 in the [reading order](../guide/reading-order.md).

## The question

Two matrices of the same shape can require entirely different [likelihoods](../terms/likelihood-and-maximum-likelihood.md). What
does a *number* in this assay physically represent, and what constraints does
that impose?

## Key equations

**The assay triple.** Every omics dataset is a triple
$(\mathbf{Y}, \mathbf{R}, \mathbf{C})$ where $\mathbf{Y}$ is $G \times n$
(features x samples), $\mathbf{R}$ is $G \times q$ feature metadata, and
$\mathbf{C}$ is $n \times r$ sample metadata. The binding contract is

$$\text{colnames}(\mathbf{Y}) = \text{rownames}(\mathbf{C}), \qquad
\text{rownames}(\mathbf{Y}) = \text{rownames}(\mathbf{R}). \tag{2.1}$$

`SummarizedExperiment` exists to enforce (2.1) under subsetting and reordering;
a bare matrix plus a separate metadata frame does not.[^se1][^se2] Silent
violation of (2.1) - a sorted metadata table, a dropped sample - produces
analyses that run without error and are entirely wrong.

**Scale determines support, and support determines likelihood.**

| Measurement | Support | Natural model |
|---|---|---|
| Read counts | $\{0,1,2,\dots\}$ | [Poisson](../terms/poisson-distribution.md) / [negative binomial](../terms/negative-binomial-distribution.md) |
| Counts out of a known total | $\{0,\dots,N\}$ | [Binomial](../terms/binomial-distribution.md) / [beta-binomial](../terms/beta-binomial-distribution.md) |
| Log intensity | $\mathbb{R}$ | Normal |
| Methylation beta | $[0,1]$ | Beta, or logit-transformed normal |
| Relative abundance | Simplex $\mathcal{S}^{D-1}$ | Log-ratio / Dirichlet-multinomial |
| Time to event | $[0,\infty)$ with censoring | Survival / [hazard](../terms/hazard-and-hazard-ratio.md) model |
| Pathology grade | Ordered categories | Ordinal (proportional odds) |

**The three standard transformations, and exactly what they do.**

*Log with pseudocount* stabilises multiplicative noise:

$$y \mapsto \log_2(y + c). \tag{2.2}$$

where $y$ is a raw value (a count or intensity), $c > 0$ the *pseudocount*
added so that zeros have a logarithm, and $\mapsto$ "is transformed into".

The pseudocount $c$ is not cosmetic. For counts with mean $\mu$ and
negative-binomial [variance](../terms/variance.md) $\mu + \phi\mu^2$, the delta method gives

$$\operatorname{Var}\!\big(\log_2(Y+c)\big) \approx
\frac{1}{(\ln 2)^2}\cdot\frac{\mu + \phi\mu^2}{(\mu+c)^2}, \tag{2.3}$$

which for large $\mu$ tends to $\phi/(\ln 2)^2$ - constant, which is the point
- but for small $\mu$ is dominated by $c$. Small $c$ inflates the variance of
low-count features; that is why filtering low counts and choosing $c$ are the
same decision.

*Logit ([M-value](../terms/beta-value-and-m-value.md))* maps a bounded proportion to the whole real line:

$$M = \log_2\!\left(\frac{\beta}{1-\beta}\right), \qquad \beta\in(0,1). \tag{2.4}$$

where $\beta$ is the methylation *beta value* at one [CpG](../terms/cpg.md) (methylated signal
divided by total signal, a fraction between 0 and 1), $\beta/(1-\beta)$ the odds
that a copy is methylated, and $M$ the log2 of that odds. $M = 0$ means 50%
methylated; $M = 1$ means twice as many methylated as unmethylated copies
($\beta = 2/3$); $\beta = 0.99$ gives $M = 6.6$.

Methylation beta values are [heteroscedastic](../terms/heteroscedasticity.md) - variance is compressed near 0 and
1 - which violates linear-model assumptions; M-values are approximately
homoscedastic and are the recommended scale for *modelling*, while beta values
remain the scale for *reporting* because they mean "fraction methylated".[^mm1]

*Inverse hyperbolic sine (arcsinh)* behaves like a linear function near zero and
a log far from it, which is what cytometry intensities need:

$$y \mapsto \operatorname{arcsinh}\!\left(\frac{y}{c}\right)
= \ln\!\left(\frac{y}{c} + \sqrt{\frac{y^2}{c^2} + 1}\right). \tag{2.5}$$

where $y$ is a raw intensity, $c$ the *cofactor*, $\ln$ the natural log, and
$\operatorname{arcsinh}$ the inverse hyperbolic sine: close to $y/c$ for
$|y| \ll c$ and to $\ln(2y/c)$ for $y \gg c$.

![Three transformations](../figures/topics/t02_scales.png)

*Left: the pseudocount $c$ decides how far zeros are pushed below the ones. Middle: arcsinh is straight near zero (and accepts negative intensities) but bends into a log for large values; the cofactor sets where. Right: M-values stretch beta values near 0 and 1.*

The cofactor $c$ sets the width of the linear region: $c = 5$ is conventional
for mass cytometry, $c = 150$ for fluorescence flow. Unlike $\log$, (2.5) is
defined for the negative values that compensation produces.

**[Compositional](../terms/compositional-data.md) closure.** If only relative abundance is observed, the data live
on the simplex

$$\mathcal{S}^{D-1} = \Big\{ (x_1,\dots,x_D) : x_d > 0, \ \sum_{d=1}^{D} x_d = 1 \Big\}. \tag{2.6}$$

where $D$ is the number of parts (taxa, cell types), $x_d$ the share of
part $d$, and $\mathcal{S}^{D-1}$ the *simplex*, the set of all positive
share vectors that add up to 1. It has only $D - 1$ free dimensions: the last
share is fixed by the others.

The constraint in (2.6) has a hard consequence: the [covariance](../terms/covariance.md) of any closed
composition satisfies

$$\sum_{d=1}^{D}\operatorname{Cov}(x_c, x_d) = 0 \quad\text{for every } c, \tag{2.7}$$

so at least one covariance with every component must be negative. **Negative
[correlations](../terms/correlation.md) between taxa are guaranteed by arithmetic, not by ecology.** This
is developed in Topic 26.

## Decision rules

1. Ask what the number counts or measures before choosing a test.
2. Keep counts as counts for inference; use transformed values for
   visualisation, distances, and [PCA](../terms/principal-component-analysis.md).
3. Model on the scale where the variance is stable; report on the scale a
   biologist can interpret. These need not be the same (beta vs M is the
   canonical example).
4. Verify (2.1) programmatically at the top of every script. Assert, do not assume.

## Why this topic matters

Learn how biological measurement technologies create different statistical objects. A feature-by-sample matrix is not sufficient to determine the model; counts, intensities, proportions, and [censored](../terms/censoring.md) observations have different data-generating mechanisms.

### What it covers

- Wide matrices, tidy/long data, sparse matrices, delayed/on-disk matrices, and genomic ranges.
- Assay data, row metadata, column metadata, and provenance.
- `SummarizedExperiment`, `RangedSummarizedExperiment`, `SingleCellExperiment`, `TreeSummarizedExperiment`, and `MultiAssayExperiment` concepts.
- Raw versus normalized measurements.
- Integer counts, continuous intensities, ratios, proportions, probabilities, ranks, and categories.
- Feature-level annotation: genes, transcripts, peaks, CpGs, proteins, taxa, cells, and genomic intervals.
- Sample identifiers, donor identifiers, aliquots, repeated specimens, and assay-specific identifiers.
- Missingness, zeros, values below detection, structural zeros, and absent features.
- Longitudinal and survival representations.

`SummarizedExperiment` stores one or more matrix-like assays with rows commonly representing genomic features and columns representing samples; feature and sample annotations travel with the measurements. `MultiAssayExperiment` adds coordination across different assays and partially overlapping sample sets, including an explicit map from assay-specific samples to biological units.[^2][^3][^4][^5]

### Data to practise on

- Bulk RNA-seq gene counts.
- Microarray expression intensities.
- DNA methylation beta and M-values.
- Cytometry event-by-marker matrices and sample-level summaries.
- Proteomics intensity matrices with missing values.
- Microbiome taxon-count tables.
- [Genotype](../terms/genotype.md) matrices coded as [allele](../terms/allele.md) dosage.
- Multi-omics cohorts with partially overlapping samples.

### What you should be able to decide

- Determine which object is the assay, which dimension contains samples, and which identifier defines [independence](../terms/independence-of-observations.md).
- Decide which scale is suitable for visualization and which for formal inference.
- Detect accidental misalignment between assay columns and metadata rows.

## Sources

[^se1]: Bioconductor. *SummarizedExperiment: coordinating experimental assays, samples, and regions of interest.* https://bioconductor.org/packages/SummarizedExperiment
[^se2]: Bioconductor. *MultiAssayExperiment quick-start guide.* https://bioconductor.org/packages/MultiAssayExperiment
[^mm1]: Du P, Zhang X, Huang CC, Jafari N, Kibbe WA, Hou L, Lin SM (2010). Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics* 11:587.
[^2]: [SummarizedExperiment](https://bioconductor.org/packages/release/bioc/html/SummarizedExperiment.html) - The SummarizedExperiment container contains one or more assays, each represented by a matrix-like ob...
[^3]: [MultiAssayExperiment](https://www.bioconductor.org/packages/devel/bioc/manuals/MultiAssayExperiment/man/MultiAssayExperiment.pdf)
[^4]: [SummarizedExperiment for Coordinating Experimental Assays, Samples, and Regions of Interest](https://www.bioconductor.org/packages/release/bioc/vignettes/SummarizedExperiment/inst/doc/SummarizedExperiment.html)
[^5]: [MultiAssayExperiment: Quick Start Guide](https://www.bioconductor.org/packages/devel/bioc/vignettes/MultiAssayExperiment/inst/doc/QuickStartMultiAssay.html)

- Ahlmann-Eltze C, Huber W (2023). Comparison of transformations for single-cell RNA-seq data. *Nature Methods* 20(5):665-672. [doi](https://doi.org/10.1038/s41592-023-01814-1)
- Du P, et al. (2010). Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics* 11:587. [doi](https://doi.org/10.1186/1471-2105-11-587)
- Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ (2017). Microbiome datasets are compositional: and this is not optional. *Frontiers in Microbiology* 8:2224. [doi](https://doi.org/10.3389/fmicb.2017.02224)
- Lovell D, et al. (2015). Proportionality: a valid alternative to correlation for relative data. *PLoS Computational Biology* 11(3):e1004075. [doi](https://doi.org/10.1371/journal.pcbi.1004075)
- Nowicka M, et al. (2019). CyTOF workflow: differential discovery in high-throughput high-dimensional cytometry datasets. *F1000Research* 6:748. [doi](https://doi.org/10.12688/f1000research.11622.3)
- Toker L, Feng M, Pavlidis P (2016). Whose sample is it anyway? Widespread misannotation of samples in transcriptomics studies. *F1000Research* 5:2103. [doi](https://doi.org/10.12688/f1000research.9471.2)
- Westra HJ, et al. (2011). MixupMapper: correcting sample mix-ups in genome-wide datasets increases power to detect small genetic effects. *Bioinformatics* 27(15):2104-2111. [doi](https://doi.org/10.1093/bioinformatics/btr323)
- Wickham H (2014). Tidy data. *Journal of Statistical Software* 59(10):1-23. [doi](https://doi.org/10.18637/jss.v059.i10)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 1: Statistical thinking for biological experiments](topic-1-statistical-thinking-for-biological-experiments.md) | Next: [Topic 3: Exploratory data analysis](topic-3-exploratory-data-analysis.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
