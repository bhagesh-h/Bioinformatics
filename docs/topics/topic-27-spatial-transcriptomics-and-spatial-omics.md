# Topic 27: Spatial transcriptomics and spatial omics

**Notebook:** `27` [Python](../../statsPy/notebooks/bioinformatics/27_spatial_omics.ipynb) | [R](../../statsR/notebooks/bioinformatics/27_spatial_omics.Rmd), step 58 of 70 in the [reading order](../guide/reading-order.md).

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

**Spatially variable genes.** The Gaussian-process formulation decomposes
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

**[Deconvolution](../terms/deconvolution.md).** Each spot mixes several cells, so spot expression is
approximately a convex combination of cell-type profiles:

$$\mathbb{E}[\mathbf{y}_s] = \sum_{c} w_{cs}\boldsymbol\theta_c, \qquad
w_{cs}\ge0,\ \sum_c w_{cs} = 1. \tag{27.5}$$

where $\mathbf{y}_s$ is the expression vector of spot $s$, $c$ indexes cell
types, $\boldsymbol\theta_c$ the expression profile of cell type $c$ (from a
single-cell reference), and $w_{cs}$ the fraction of spot $s$ made of cell type
$c$.

The estimated $\hat{w}_{cs}$ carry substantial uncertainty that downstream
analyses almost always ignore. Propagate it ([bootstrap](../terms/bootstrap.md) or [posterior](../terms/prior-and-posterior.md) draws) or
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
segregated at 500 µm.

**The replication trap, which is the central issue.** A tissue section contains
thousands of spots but is **one observation of one patient**. Spot-level
[p-values](../terms/p-value.md) describe that section. A condition-level claim needs multiple patients:
compute a per-section summary (mean domain composition, Moran's I, cell-type
proportion), then model those $n_{\text{patients}}$ summaries - or use a mixed
model with a patient [random effect](../terms/fixed-and-random-effects.md) (Topic 14). This is exactly (1.5) again, and
recent spatial methods are explicitly moving toward replicated, sample-level
comparisons.[^spa1]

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

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 26: Microbiome and compositional data](topic-26-microbiome-and-compositional-data.md) | Next: [Topic 29: Functional enrichment and pathway statistics](topic-29-functional-enrichment-and-pathway-statistics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
