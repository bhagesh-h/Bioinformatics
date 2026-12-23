# Topic 26: Microbiome and compositional data

**Notebook:** `26` [Python](../../statsPy/notebooks/bioinformatics/26_microbiome_compositional.ipynb) | [R](../../statsR/notebooks/bioinformatics/26_microbiome_compositional.Rmd), step 60 of 74 in the [reading order](../guide/reading-order.md).

## The question

Sequencing measures *relative* abundance. Which questions can relative data
answer, and which require absolute quantification? The total number of microbes differs up to
tenfold between healthy people, and relative data do not show it.[^load]

## Key equations

**The problem, stated precisely.** Observed counts are a [multinomial](../terms/multinomial-distribution.md) sample of
unknown depth from unknown absolute abundances $\mathbf{A}$:

$$\mathbf{Y}_j \sim \mathrm{Multinomial}\big(N_j,\ \mathbf{A}_j/\textstyle\sum_d A_{dj}\big). \tag{26.1}$$

![Compositional closure](../figures/topics/t26_closure.png)

*Two taxa whose absolute abundances are independent (left) look correlated once each sample is turned into shares (right), because a third taxon's bloom shrinks both shares together.*

Only the *ratios* in $\mathbf{A}_j$ are identifiable. If one taxon blooms, every
other taxon's relative abundance falls even with constant absolute abundance.
By (2.7) the induced [covariances](../terms/covariance.md) must sum to zero.

**Log-ratio transformations** map the simplex to real space, where standard
methods are valid. With $g(\mathbf{x}) = \big(\prod_d x_d\big)^{1/D}$ the
geometric mean:

$$\operatorname{clr}(\mathbf{x}) = \left(\log\frac{x_1}{g(\mathbf{x})},\dots,\log\frac{x_D}{g(\mathbf{x})}\right), \tag{26.2}$$

$$\operatorname{alr}(\mathbf{x}) = \left(\log\frac{x_1}{x_D},\dots,\log\frac{x_{D-1}}{x_D}\right). \tag{26.3}$$

where $\mathbf{x} = (x_1, \dots, x_D)$ are the abundances of the $D$ taxa in
one sample and $g(\mathbf{x}) = (x_1 x_2 \cdots x_D)^{1/D}$ their geometric mean;
[clr](../terms/centred-log-ratio.md) divides by $g(\mathbf{x})$, alr by the last taxon $x_D$.

clr is symmetric across taxa but its components sum to zero, so the clr
covariance matrix is singular (rank $D-1$) - you cannot invert it for a
graphical model without a further step. alr breaks the symmetry by picking a
reference; ilr uses an orthonormal basis and is non-singular but not directly
interpretable per taxon. The **Aitchison distance** (18.5) is the Euclidean
distance between clr vectors and is the principled distance for compositions.

**Zeros are the practical obstacle.** $\log 0$ is undefined, and microbiome
tables are full of zeros. Distinguish:
- *Sampling zeros* - present but not observed at this depth. A pseudocount or a
  Bayesian-multiplicative replacement is reasonable.
- *Structural zeros* - genuinely absent from that environment. These should be
  modelled, not filled.

In a comparison of models for zeros, simple count models were enough in most cases.[^zeros]

Report the pseudocount and show that conclusions survive a change in it: a
sensitivity analysis over $c \in \{0.5, 1, \text{Bayesian}\}$ is cheap and
frequently changes results.

**ANCOM-BC's [bias](../terms/bias.md) correction.** The model recognises that observed counts
reflect a sample-specific sampling fraction $d_j$:

$$\mathbb{E}\big[\log Y_{dj}\big] = \log A_{dj} + \log d_j, \tag{26.4}$$

and estimates the nuisance $\log d_j$ from the data (as a location shift common
to all taxa within a sample), then tests taxon-wise [linear models](../terms/linear-regression.md) on the
bias-corrected log abundances with [covariates](../terms/covariate.md), repeated measures and
multiplicity control.[^mb1][^mb2] In the simulation of Module 26, tests on plain shares call about
75 of 89 unchanged species different. On 38 real datasets, 14 methods found drastically different
sets of species, so compare at least two methods.[^nearing]

**Alpha diversity.** Within-sample summaries:

$$H = -\sum_{d} p_d \ln p_d \ \ (\text{Shannon}), \qquad
D_{\text{Simpson}} = 1 - \sum_d p_d^2, \qquad
\text{Chao1} = S_{\text{obs}} + \frac{f_1^2}{2f_2}. \tag{26.5}$$

where $p_d$ is the relative abundance of taxon $d$ in the sample, $\ln$ the
natural log, $H$ the Shannon index, $D_{\text{Simpson}}$ the chance that two
reads drawn at random come from different taxa, $S_{\text{obs}}$ the number of
taxa observed, and $f_1$, $f_2$ the numbers of taxa seen exactly once and
exactly twice (many singletons signal many unseen taxa).

All are **depth-dependent**: deeper sequencing finds more taxa. Rarefy to a
common depth *for diversity estimation* or use a coverage-based [estimator](../terms/estimator.md) -
for diversity, rarefaction controlled uneven depth best in a recent comparison.[^schloss] For
differential abundance it discards data and costs [power](../terms/power.md).[^waste] Others prefer models of the unseen
species.[^willis]

**Beta diversity and [PERMANOVA](../terms/permanova.md).** Test group differences on a distance matrix by
partitioning sums of squares (from the distances alone, via the Gower-centred
matrix) and permuting labels:

$$F = \frac{\mathrm{SS}_{\text{between}}/(a-1)}{\mathrm{SS}_{\text{within}}/(N-a)},
\qquad p \ \text{from } B \ \text{label permutations (4.12)}. \tag{26.6}$$

where $a$ is the number of groups, $N$ the number of samples, $B$ the number of
label [permutations](../terms/permutation-test.md), and the sums of squares are computed from the pairwise
distances $d_{ij}$: $\mathrm{SS}_{\text{total}} = \frac1N\sum_{i<j} d_{ij}^2$,
$\mathrm{SS}_{\text{within}} = \sum_{\text{groups}} \frac{1}{n_g}\sum_{i<j \in g} d_{ij}^2$,
and $\mathrm{SS}_{\text{between}} = \mathrm{SS}_{\text{total}} - \mathrm{SS}_{\text{within}}$.

**The essential caveat:** PERMANOVA is sensitive to differences in *dispersion*
as well as in *location*. A significant result may mean "the groups have
different centroids" or "one group is more variable". Always run a dispersion
test (`betadisper`/PERMDISP[^disp]) alongside, and report both. With unequal group sizes and unequal
spread PERMANOVA gives false alarms or loses power; a Welch version exists.[^welch]

**[Correlation](../terms/correlation.md) networks.** Pearson correlation on relative abundances is invalid
by (2.7). Use proportionality ($\varphi$, $\rho_p$) or SparCC[^sparcc]/SPIEC-EASI[^spiec], which
operate on log-ratios; SPIEC-EASI estimates a sparse [precision matrix](../terms/precision-matrix-and-partial-correlation.md) (10.6).

## Decision rules

1. State whether the claim is about relative or absolute abundance. Only [spike-in](../terms/spike-in-normalisation.md)
   or qPCR-anchored data support absolute claims.
2. Transform with log-ratios before distance, ordination, correlation or [PCA](../terms/principal-component-analysis.md).
3. Handle zeros explicitly; report the choice and a sensitivity analysis.
4. Use bias-corrected differential abundance (26.4), and pair every PERMANOVA
   with a dispersion test.
5. Rarefy only for diversity, never for differential abundance.

## Why this topic matters

Learn why relative abundances are constrained and ordinary correlations or unconstrained tests can be misleading. Current ANCOM-BC2 methods address sample-specific sampling fractions and taxon-specific sequencing-efficiency bias and support covariates, repeated measurements, and multi-group testing.[^38][^39][^40]

### What it covers

- Counts of species or of sequences. How they are made from reads: [Topic 60](topic-60-from-reads-to-species-otus-and-asvs.md) and [Topic 61](topic-61-shotgun-metagenomics.md).
- [Library size](../terms/library-size.md), prevalence, sparsity, and structural zeros.
- Relative abundance and the simplex.
- [Compositional](../terms/compositional-data.md) closure and spurious correlations.
- Log-ratio transformations: additive, centred, and isometric log ratios.
- Zero handling and pseudocount sensitivity.
- Alpha diversity and its uncertainty.
- Beta diversity, PERMANOVA, [dispersion](../terms/dispersion.md), and constrained ordination.
- Differential abundance with bias correction.
- Repeated measures and covariate adjustment.
- Taxonomic hierarchy and phylogenetic structure.
- Correlation networks under compositional constraints.

### Data to practise on

- 16S taxon-count tables.
- Shotgun metagenomic species or pathway counts.
- Absolute abundance measurements with spike-ins.
- Longitudinal microbiome samples.

### What you should be able to decide

- Determine whether the claim concerns relative or absolute abundance.
- Avoid ordinary correlation on closed compositions without justification.
- Distinguish location differences from dispersion differences in multivariate distance tests.
- Define prevalence and filtering rules independently of the outcome when possible.

## Real data to try

**`curatedMetagenomicData`**, Pasolli *et al.*, 5,716 uniformly processed
samples across 34 diseases and 28 countries, MetaPhlAn/HUMAnN profiles with
curated per-participant metadata. `phyloseq::GlobalPatterns` for a quick
example.

```r
library(curatedMetagenomicData)
se <- curatedMetagenomicData("ZellerG_2014.relative_abundance", dryrun = FALSE)
```

Relative abundances are compositional by construction - the closure problem
module 26 is built around.

## Sources

[^38]: [ANCOMBC.pdf](https://www.bioconductor.org/packages/devel/bioc/manuals/ANCOMBC/man/ANCOMBC.pdf)
[^39]: [dar: Differential Abundance Analysis by Consensus](https://bioconductor.org/packages//release/bioc/manuals/dar/man/dar.pdf)
[^40]: [ANCOM-BC Tutorial - Bioconductorwww.bioconductor.org > devel > bioc > vignettes > ANCOMBC > inst > doc](https://www.bioconductor.org/packages/devel/bioc/vignettes/ANCOMBC/inst/doc/ANCOMBC.html)
[^mb1]: Lin H, Peddada SD (2020). Analysis of compositions of microbiomes with bias correction. *Nature Communications* 11:3514. [doi](https://doi.org/10.1038/s41467-020-17041-7)
[^mb2]: Lin H, Peddada SD (2024). Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures. *Nature Methods* 21(1):83-91. [doi](https://doi.org/10.1038/s41592-023-02092-7)
[^load]: Vandeputte D, et al. (2017). Quantitative microbiome profiling links gut community variation to microbial load. *Nature* 551:507-511. [doi](https://doi.org/10.1038/nature24460)
[^zeros]: Silverman JD, Roche K, Mukherjee S, David LA (2020). Naught all zeros in sequence count data are the same. *Computational and Structural Biotechnology Journal* 18:2789-2798. [doi](https://doi.org/10.1016/j.csbj.2020.09.014)
[^nearing]: Nearing JT, et al. (2022). Microbiome differential abundance methods produce different results across 38 datasets. *Nature Communications* 13:342. [doi](https://doi.org/10.1038/s41467-022-28034-z)
[^schloss]: Schloss PD (2024). Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses. *mSphere* 9(2):e00354-23. [doi](https://doi.org/10.1128/msphere.00354-23)
[^waste]: McMurdie PJ, Holmes S (2014). Waste not, want not: why rarefying microbiome data is inadmissible. *PLoS Computational Biology* 10(4):e1003531. [doi](https://doi.org/10.1371/journal.pcbi.1003531)
[^willis]: Willis AD (2019). Rarefaction, alpha diversity, and statistics. *Frontiers in Microbiology* 10:2407. [doi](https://doi.org/10.3389/fmicb.2019.02407)
[^disp]: Anderson MJ (2006). Distance-based tests for homogeneity of multivariate dispersions. *Biometrics* 62(1):245-253. [doi](https://doi.org/10.1111/j.1541-0420.2005.00440.x)
[^welch]: Alekseyenko AV (2016). Multivariate Welch t-test on distances. *Bioinformatics* 32(23):3552-3558. [doi](https://doi.org/10.1093/bioinformatics/btw524)
[^sparcc]: Friedman J, Alm EJ (2012). Inferring correlation networks from genomic survey data. *PLoS Computational Biology* 8(9):e1002687. [doi](https://doi.org/10.1371/journal.pcbi.1002687)
[^spiec]: Kurtz ZD, et al. (2015). Sparse and compositionally robust inference of microbial ecological networks. *PLoS Computational Biology* 11(5):e1004226. [doi](https://doi.org/10.1371/journal.pcbi.1004226)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 25: Proteomics and metabolomics](topic-25-proteomics-and-metabolomics.md) | Next: [Topic 60: From reads to species: OTUs and ASVs](topic-60-from-reads-to-species-otus-and-asvs.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
