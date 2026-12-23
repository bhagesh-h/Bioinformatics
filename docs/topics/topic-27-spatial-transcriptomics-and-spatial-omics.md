# Topic 27: Spatial transcriptomics and spatial omics

**Notebook:** `27` [Python](../../statsPy/notebooks/bioinformatics/27_spatial_omics.ipynb) | [R](../../statsR/notebooks/bioinformatics/27_spatial_omics.Rmd), step 61 of 72 in the [reading order](../guide/reading-order.md).

## The question

Neighbouring spots are correlated by construction. What is a spatial claim, and
what is a patient-level claim?[^spa1]

## Key equations

**Spatial [autocorrelation](../terms/autocorrelation.md): [Moran's I](../terms/morans-i.md).** With spatial weights $w_{ij}$
(e.g. $k$-nearest-neighbour or a distance kernel) and $W = \sum_{i\ne j} w_{ij}$:

$$I = \frac{n}{W}\cdot\frac{\sum_{i}\sum_{j} w_{ij}(x_i-\bar{x})(x_j-\bar{x})}
{\sum_i (x_i-\bar{x})^2}, \qquad \mathbb{E}_0[I] = -\frac{1}{n-1}. \tag{27.1}$$

$I$ is a spatially weighted [correlation](../terms/correlation.md): positive means nearby locations are
similar. Note $\mathbb{E}_0[I] = -1/(n-1)$, **not zero**: a common error in
reporting.

**Geary's C** is more sensitive to local differences:

$$C = \frac{(n-1)\sum_i\sum_j w_{ij}(x_i-x_j)^2}{2W\sum_i (x_i-\bar{x})^2},
\qquad \mathbb{E}_0[C] = 1. \tag{27.2}$$

where $C$ is Geary's statistic, $x_i$ the value at location $i$, $w_{ij}$ the
spatial weights and $W$ their sum as in (27.1). $C < 1$ means neighbours are
similar, $C > 1$ that they differ.

![Moran's I](../figures/topics/t27_morans_i.png)

*Three spatial patterns of one gene and their Moran's I: near 0 for random, near +1 for patches, negative for alternation.*

Significance is best assessed by permuting values over locations, because the
normal approximation is poor for irregular lattices and [skewed](../terms/skewness.md) expression.
In a comparison of 14 methods on 96 datasets SPARK-X[^sparkx] was best and Moran's I was
competitive, but most methods gave poorly calibrated p-values.[^svgbench]

**Two smooth maps match by chance.** The usual correlation test between two genes assumes
independent spots. In the simulation of Module 27 it gave a false alarm for 8 of 10 pairs of
unrelated smooth maps. Use a test that keeps the smoothness of the maps.[^viladomat]

**Spatially variable genes.** The Gaussian-process formulation (SpatialDE[^spatialde], nnSVG[^nnsvg]; SPARK[^spark] does it for counts) decomposes
expression [variance](../terms/variance.md) into a spatial and a non-spatial part:

$$\mathbf{y}_g \sim \mathcal{N}\big(\mu_g\mathbf{1},\ \sigma_{s,g}^2\mathbf{K}(\boldsymbol\ell) + \sigma_{n,g}^2\mathbf{I}\big), \tag{27.3}$$

with $\mathbf{K}$ a kernel on the spatial coordinates (e.g. squared exponential
with length scale $\ell$). The test is $H_0: \sigma_{s,g}^2 = 0$ - a
variance-component test on the boundary, so the null is again a $\chi^2$ mixture
(Topic 14), not $\chi^2_1$.

**Counts remain counts.** Visium spots have widely varying total [UMI](../terms/umi.md), so use
an [offset](../terms/offset.md):

$$\log\mathbb{E}[Y_{gs}] = \log(\text{total}_s) + f_g(\text{location}_s). \tag{27.4}$$

where $Y_{gs}$ is the count of gene $g$ in spot $s$, $\text{total}_s$ the
spot's total UMI count, and $f_g$ a smooth function of the spot's coordinates
(for example a 2-D [spline](../terms/spline.md) or [Gaussian](../terms/normal-distribution.md) process).

The total is not only noise: it follows the structure of the tissue, and removing it makes it
harder to find tissue areas.[^libsize] Use the offset for questions about single genes, and look
at the map of the total before you search for areas.

**[Deconvolution](../terms/deconvolution.md).** Each spot mixes several cells, so spot expression is
approximately a convex combination of cell-type profiles:

$$\mathbb{E}[\mathbf{y}_s] = \sum_{c} w_{cs}\boldsymbol\theta_c, \qquad
w_{cs}\ge0,\ \sum_c w_{cs} = 1. \tag{27.5}$$

where $\mathbf{y}_s$ is the expression vector of spot $s$, $c$ indexes cell
types, $\boldsymbol\theta_c$ the expression profile of cell type $c$ (from a
single-cell reference), and $w_{cs}$ the fraction of spot $s$ made of cell type
$c$.

RCTD[^rctd] and cell2location[^c2l] were among the best of 16 compared methods for this
task.[^deconvbench] The estimated $\hat{w}_{cs}$ are uncertain, above all with few reads. Propagate it ([bootstrap](../terms/bootstrap.md) or [posterior](../terms/prior-and-posterior.md) draws) or
state the limitation.

**Colocalisation.** Whether two cell types are closer than chance is assessed
against a null of random labelling - permute cell-type labels while keeping
coordinates fixed, which preserves tissue geometry and density. Use a
multi-scale summary (a function of radius, such as Ripley's cross-$K$,

$$\hat K_{ab}(r) = \frac{|\mathcal{W}|}{n_a n_b}\sum_{i \in a}\sum_{j \in b} \mathbb{1}\{d_{ij} \le r\}, \qquad \mathbb{E}_{\text{random}}\big[K_{ab}(r)\big] = \pi r^2 \tag{27.5a}$$

where $a$ and $b$ are two cell types with $n_a$ and $n_b$ cells, $|\mathcal{W}|$
the tissue area, $d_{ij}$ the distance between cells $i$ and $j$, and $r$ the
radius; $\hat K_{ab}(r) > \pi r^2$ means more $b$ cells within $r$ of $a$ cells
than random placement predicts, ignoring edge corrections), because
colocalisation is scale-dependent: two types can be co-localised at 50 µm and
segregated at 500 µm. CRAWDAD[^crawdad] shows this for many distances.

**The replication trap, which is the central issue.** A tissue section contains
thousands of spots but is **one observation of one patient**. Spot-level
[p-values](../terms/p-value.md) describe that section. A condition-level claim needs multiple patients:
compute a per-section summary (mean domain composition, Moran's I, cell-type
proportion), then model those $n_{\text{patients}}$ summaries - or use a mixed
model with a patient [random effect](../terms/fixed-and-random-effects.md) (Topic 14). This is exactly (1.5) again, and
methods for replicated, sample-level comparisons exist.[^spa1][^cside][^spicyr] Methods
that ignore the variation between replicates find many false differences.[^squair]

**Edge effects.** Locations near the tissue boundary have fewer neighbours,
biasing $I$ and $K$. Use a toroidal correction, a buffer zone, or an
edge-corrected [estimator](../terms/estimator.md).

## Decision rules

1. Never treat spots or cells as patient replicates.
2. Build the neighbourhood graph deliberately ($k$, radius, kernel) and report
   sensitivity to it.
3. Use [permutation](../terms/permutation-test.md) nulls that preserve tissue geometry.
4. Keep counts as counts with a total-UMI offset (27.4).
5. Propagate deconvolution uncertainty or state that you did not.

## Why this topic matters

Learn that neighbouring spots or cells are not independent and that spatial questions concern gradients, domains, neighbourhoods, colocalization, and sample-level differences. Recent Bioconductor developments include functional-data methods and tests for multiscale colocalization and spatial patterns in replicated studies.[^41]

### What it covers

- Spots, cells, fields of view, slides, tissue sections, patients, and spatial coordinates.
- Spatial autocorrelation and neighbourhood graphs.
- Spatially variable genes.
- Tissue domains and boundary detection.
- Cell-type deconvolution and uncertainty.
- Spatial colocalization and [interaction](../terms/interaction.md).
- Differential spatial patterns between conditions.
- Replication at patient or specimen level.
- Nested slide, region, and patient structure.
- [Multiple testing](../terms/multiple-testing.md) across genes, cell pairs, scales, and regions.
- Edge effects, tissue geometry, and uneven cell density.
- Registration and alignment uncertainty.

### Data to practise on

- Visium spot-by-gene counts.
- Imaging-based cell-by-gene matrices with coordinates.
- Spatial proteomics or imaging cytometry.
- Multi-patient tissue sections.

### What you should be able to decide

- Distinguish within-section spatial evidence from between-patient biological inference.
- Select statistics that account for autocorrelation and tissue geometry.
- Avoid treating spots or cells as independent patient replicates.
- Separate descriptive maps from replicated condition comparisons.

## Real data to try

**`STexampleData::Visium_humanDLPFC()`**, Maynard, Collado-Torres *et al.*
2021, *Nature Neuroscience*; full dataset via `spatialLIBD`

The packaged sample is 151673, one of **12 samples from 3 donors**. That ratio
is module 27's entire lesson: thousands of spots, but three independent
biological units.

## Sources

[^spa1]: Bioconductor. *Orchestrating Spatial Transcriptomics Analysis (OSTA)*, differential colocalization. https://bioconductor.org/books/release/OSTA/
[^41]: [36 Differential colocalization - Orchestrating Spatial Transcriptomics ...](https://bioconductor.org/books/release/OSTA/pages/mult-diff-colocalization.html) - CRAWDAD (Dos Santos Peixoto et al. 2025) is an R package for multi-scale characterization of spatial...
[^sparkx]: Zhu J, Sun S, Zhou X (2021). SPARK-X: non-parametric modeling enables scalable and robust detection of spatial expression patterns for large spatial transcriptomic studies. *Genome Biology* 22:184. [doi](https://doi.org/10.1186/s13059-021-02404-0)
[^svgbench]: Li Z, et al. (2025). Systematic benchmarking of computational methods to identify spatially variable genes. *Genome Biology* 26:285. [doi](https://doi.org/10.1186/s13059-025-03731-2)
[^viladomat]: Viladomat J, et al. (2014). Assessing the significance of global and local correlations under spatial autocorrelation: a nonparametric approach. *Biometrics* 70(2):409-418. [doi](https://doi.org/10.1111/biom.12139)
[^spatialde]: Svensson V, Teichmann SA, Stegle O (2018). SpatialDE: identification of spatially variable genes. *Nature Methods* 15(5):343-346. [doi](https://doi.org/10.1038/nmeth.4636)
[^nnsvg]: Weber LM, et al. (2023). nnSVG for the scalable identification of spatially variable genes using nearest-neighbor Gaussian processes. *Nature Communications* 14:4059. [doi](https://doi.org/10.1038/s41467-023-39748-z)
[^spark]: Sun S, Zhu J, Zhou X (2020). Statistical analysis of spatial expression patterns for spatially resolved transcriptomic studies. *Nature Methods* 17(2):193-200. [doi](https://doi.org/10.1038/s41592-019-0701-7)
[^libsize]: Bhuva DD, et al. (2024). Library size confounds biology in spatial transcriptomics data. *Genome Biology* 25:99. [doi](https://doi.org/10.1186/s13059-024-03241-7)
[^rctd]: Cable DM, et al. (2022b). Robust decomposition of cell type mixtures in spatial transcriptomics. *Nature Biotechnology* 40(4):517-526. [doi](https://doi.org/10.1038/s41587-021-00830-w)
[^c2l]: Kleshchevnikov V, et al. (2022). Cell2location maps fine-grained cell types in spatial transcriptomics. *Nature Biotechnology* 40(5):661-671. [doi](https://doi.org/10.1038/s41587-021-01139-4)
[^deconvbench]: Li B, et al. (2022). Benchmarking spatial and single-cell transcriptomics integration methods for transcript distribution prediction and cell type deconvolution. *Nature Methods* 19(6):662-670. [doi](https://doi.org/10.1038/s41592-022-01480-9)
[^crawdad]: Dos Santos Peixoto R, et al. (2025). Characterizing cell-type spatial relationships across length scales in spatially resolved omics data. *Nature Communications* 16:350. [doi](https://doi.org/10.1038/s41467-024-55700-1)
[^cside]: Cable DM, et al. (2022a). Cell type-specific inference of differential expression in spatial transcriptomics. *Nature Methods* 19(9):1076-1087. [doi](https://doi.org/10.1038/s41592-022-01575-3)
[^spicyr]: Canete NP, et al. (2022). spicyR: spatial analysis of in situ cytometry data in R. *Bioinformatics* 38(11):3099-3105. [doi](https://doi.org/10.1093/bioinformatics/btac268)
[^squair]: Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 26: Microbiome and compositional data](topic-26-microbiome-and-compositional-data.md) | Next: [Topic 29: Functional enrichment and pathway statistics](topic-29-functional-enrichment-and-pathway-statistics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
