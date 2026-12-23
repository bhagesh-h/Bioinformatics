# Topic 42: Deconvolution, integration, and zero-inflation

**Notebook:** `42` [Python](../../statsPy/notebooks/bioinformatics/42_deconvolution_and_integration.ipynb) | [R](../../statsR/notebooks/bioinformatics/42_deconvolution_and_integration.Rmd), step 68 of 74 in the [reading order](../guide/reading-order.md).

## The question

Bulk tissue is a mixture. Batches differ. Single-cell counts are mostly zeros.
Which of those three is a modelling problem and which is a myth?

## Key equations

**[Deconvolution](../terms/deconvolution.md).** A bulk profile is a weighted sum of cell-type signatures,

$$y = S w + \varepsilon, \qquad w_k \ge 0, \quad \sum_k w_k = 1, \tag{42.1}$$

with $S$ the signature matrix ($G \times K$) and $w$ the proportions. Solve by
constrained [least squares](../terms/least-squares.md),

$$\hat w = \arg\min_{w \ge 0,\ \mathbf{1}^\top w = 1} \| y - Sw \|_2^2, \tag{42.2}$$

optionally with support vector regression or a weighted loss to downweight
high-variance genes. MuSiC, for example, gives more weight to genes that behave the same in all
people.[^music] Work on the linear scale, not on logs: the parts add up in counts.[^avila]

Four things break it: a cell type that is in the tissue but not in $S$ (results get much worse
with every method[^avila]); signatures from the wrong tissue or platform; collinear
signatures for related cell types, which makes $\hat w$ unstable in exactly the
way collinear predictors do in Topic 11; and the fact that the estimates are
**[compositional](../terms/compositional-data.md)** (Topic 26), so one cell type rising forces others to fall.

**[Batch integration](../terms/batch-integration.md).** Mutual nearest neighbours (MNN)[^mnn] estimates a correction from
cells that are reciprocally nearest across batches,

$$\delta_i = \frac{1}{|\mathcal{M}_i|}\sum_{j \in \mathcal{M}_i} (x_j - x_i), \tag{42.3}$$

where $x_i$ is the expression vector of cell $i$, $\mathcal{M}_i$ the set of its
mutual nearest neighbours in the other batch (cells $j$ such that $j$ is among
$i$'s nearest neighbours *and* $i$ among $j$'s), $|\mathcal{M}_i|$ their number,
and $\delta_i$ (delta) the average shift between cell $i$ and its matches: the
estimated batch shift at that point.

MNN then adds a smoothed version of $\delta$ to the cells of the second batch. The mutual criterion is what
stops it forcing together populations present in only one batch.

Integration trades mixing against biological preservation. Any correction
strong enough to remove all batch signal will remove biology that is correlated
with batch, and if the design is confounded there is no correction that
distinguishes them (Topic 19). Report both a mixing metric and a
biology-preservation metric, never one alone.[^luecken] A correction can also create errors where
nothing was wrong: in a test of eight methods most changed the data in measurable ways, and only
Harmony[^harmony] did well in all tests.[^antonsson] An earlier comparison also recommended
Harmony first.[^tran]

**[Zero-inflation](../terms/zero-inflation.md).** A zero-inflated [negative binomial](../terms/negative-binomial-distribution.md) adds a point mass:

$$\Pr(Y = 0) = \pi + (1-\pi)\,\text{NB}(0; \mu, \phi), \qquad
\Pr(Y = y > 0) = (1-\pi)\,\text{NB}(y; \mu, \phi). \tag{42.4}$$

where $\pi$ is the probability of a structural zero (13.10) and
$\text{NB}(y;\mu,\phi)$ the negative binomial probability (0.21) of count $y$
with mean $\mu$ and [dispersion](../terms/dispersion.md) $\phi$.

The question is whether $\pi > 0$ is needed. For **UMI-based** protocols the
answer is generally no:[^sarkar] the negative binomial already predicts the observed
number of zeros once the mean-variance relationship is fitted, because a small
$\mu$ produces many zeros by itself. Fitting an unnecessary $\pi$ costs [power](../terms/power.md)
and can distort $\mu$.

The diagnostic is direct: compare observed zeros per gene against the NB
prediction

$$\Pr(Y = 0) = \left(\frac{1/\phi}{1/\phi + \mu}\right)^{1/\phi}. \tag{42.5}$$

This is (0.21) at $k = 0$ with $r = 1/\phi$: a gene with $\mu = 0.1$ and
$\phi = 0.5$ is zero in about 91% of cells with no inflation at all.

![Zeros in UMI data](../figures/topics/t42_zero_fraction.png)

*Fraction of zero counts per gene against its mean: the points follow the NB prediction (42.5) without any zero inflation; [Poisson](../terms/poisson-distribution.md) (blue) under-predicts zeros only slightly.*

Excess zeros beyond this curve are evidence for inflation; agreement is
evidence against it. Do the check inside each cell type: a gene that only some cell types use has
extra zeros in the mixture, and these are biology. Where zeros come from can differ between
protocols (with and without [UMI](../terms/umi.md)), so check your own data.[^jiang]

Filling zeros with values of similar cells (imputation) can create false connections between genes.
In a test of 18 methods most did not improve the later steps.[^hou]

**Cell-cell communication** scores a ligand-receptor pair by combining its
expression in a sender and a receiver cell type,

$$C_{LR}^{(a \to b)} = f\big(\bar{x}_L^{(a)},\ \bar{x}_R^{(b)}\big), \tag{42.6}$$

where $L$ and $R$ are a ligand gene and its receptor gene, $a$ the sender
cell type, $b$ the receiver cell type, $\bar x_L^{(a)}$ the mean expression of
the ligand in type $a$, $\bar x_R^{(b)}$ that of the receptor in type $b$, $f$ a
combining function (commonly the product or geometric mean), and
$C_{LR}^{(a \to b)}$ the communication score.

Each pair is tested by permuting cell-type labels, as in CellPhoneDB.[^cpdb] That null permutes labels but keeps
the same cells, so it tests "is this pair unusual for these cell types", not "do
these cells talk". Scores are also driven by expression magnitude, so abundant
ligands dominate. The choice of the method and of the list of pairs changes the results
strongly.[^dimitrov]

## Decision rules

1. Deconvolution signatures must match the tissue and platform, and the output
   is compositional.
2. Report mixing **and** biology preservation after integration.
3. Test for zero-inflation before modelling it. For UMI data, expect not to
   need it.
4. Treat communication scores as a ranked hypothesis list, not inference.

## Why this topic matters

**The decision it supports:** Estimate cell mix and integrate batches with checks.

**What goes wrong without it:** Biology removed with the batch.

## Sources

[^music]: Wang X, Park J, Susztak K, Zhang NR, Li M (2019). Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. *Nature Communications* 10:380. [doi](https://doi.org/10.1038/s41467-018-08023-x)
[^avila]: Avila Cobos F, et al. (2020). Benchmarking of cell type deconvolution pipelines for transcriptomics data. *Nature Communications* 11:5650. [doi](https://doi.org/10.1038/s41467-020-19015-1)
[^mnn]: Haghverdi L, Lun ATL, Morgan MD, Marioni JC (2018). Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. *Nature Biotechnology* 36(5):421-427. [doi](https://doi.org/10.1038/nbt.4091)
[^luecken]: Luecken MD, et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods* 19(1):41-50. [doi](https://doi.org/10.1038/s41592-021-01336-8)
[^harmony]: Korsunsky I, et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* 16(12):1289-1296. [doi](https://doi.org/10.1038/s41592-019-0619-0)
[^antonsson]: Antonsson SE, Melsted P (2025). Batch correction methods used in single-cell RNA sequencing analyses are often poorly calibrated. *Genome Research* 35(8):1832-1841. [doi](https://doi.org/10.1101/gr.279886.124)
[^tran]: Tran HTN, et al. (2020). A benchmark of batch-effect correction methods for single-cell RNA sequencing data. *Genome Biology* 21:12. [doi](https://doi.org/10.1186/s13059-019-1850-9)
[^sarkar]: Sarkar A, Stephens M (2021). Separating measurement and expression models clarifies confusion in single-cell RNA sequencing analysis. *Nature Genetics* 53(6):770-777. [doi](https://doi.org/10.1038/s41588-021-00873-4)
[^jiang]: Jiang R, Sun T, Song D, Li JJ (2022). Statistics or biology: the zero-inflation controversy about scRNA-seq data. *Genome Biology* 23:31. [doi](https://doi.org/10.1186/s13059-022-02601-5)
[^hou]: Hou W, Ji Z, Ji H, Hicks SC (2020). A systematic evaluation of single-cell RNA-sequencing imputation methods. *Genome Biology* 21:218. [doi](https://doi.org/10.1186/s13059-020-02132-x)
[^cpdb]: Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R (2020). CellPhoneDB: inferring cell-cell communication from combined expression of multi-subunit ligand-receptor complexes. *Nature Protocols* 15(4):1484-1506. [doi](https://doi.org/10.1038/s41596-020-0292-x)
[^dimitrov]: Dimitrov D, et al. (2022). Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. *Nature Communications* 13:3224. [doi](https://doi.org/10.1038/s41467-022-30755-0)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 41: Trajectory inference and pseudotime](topic-41-trajectory-inference-and-pseudotime.md) | Next: [Topic 43: Fine-mapping, colocalisation, and heritability](topic-43-fine-mapping-colocalisation-and-heritability.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
