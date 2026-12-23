# Topic 21: Single-cell RNA-seq: replicated inference

**Notebook:** `21` [Python](../../statsPy/notebooks/bioinformatics/21_single_cell_pseudobulk.ipynb) | [R](../../statsR/notebooks/bioinformatics/21_single_cell_pseudobulk.Rmd), step 49 of 74 in the [reading order](../guide/reading-order.md).

## The question

You have 200,000 cells from 8 donors. What is $n$? The answer is 8, and
everything else follows.[^sc1][^sc2][^sc3][^sc4]

## Key equations

**The [pseudoreplication](../terms/pseudoreplication.md) inflation, restated for single cells.** Cells within a
donor share $b_i$ in (1.4). Treating $N = \sum_i m_i$ cells as independent
inflates the [test statistic](../terms/test-statistic.md) by roughly $\sqrt{1+(m-1)\rho}$ from (1.8). With
$m = 2000$ cells/donor and $\rho = 0.02$, that is $\sqrt{40.98} \approx 6.4$ -
so a true $t = 0.5$ is reported as $t = 3.2$. This is the mechanism behind the
documented false-discovery inflation of naive per-cell tests.[^sc2][^sc4]

**[Pseudobulk](../terms/pseudobulk.md) aggregation**: the recommended default. For cell type $c$, sample
$i$, gene $g$:

$$K^{\text{pb}}_{gci} = \sum_{k \in \text{cells}(c,i)} K_{gk}. \tag{21.1}$$

![Per-cell tests versus pseudobulk](../figures/topics/t21_pseudobulk.png)

*1,000 simulated experiments with donor effects but no condition effect. Testing cells as if independent flags most experiments; the pseudobulk test on donor means keeps the 5% rate.*

Then analyse $\{K^{\text{pb}}_{gci}\}_i$ with the bulk machinery of Topic 20 -
DESeq2/edgeR/limma-voom - where $n$ is the number of samples, exactly as it
should be. Compute the [size factors](../terms/size-factor.md) from the median of ratios (20.2), not
from the total count: when many genes change, the total count makes unchanged
genes look changed.[^robinson]

**Sum, not mean of normalised values.** Summing raw counts preserves the
count nature *and* the information about how many cells contributed, so that
sample-cell-type combinations with more cells naturally receive more weight
through the [NB](../terms/negative-binomial-distribution.md) [variance](../terms/variance.md). Averaging normalised expression discards that and gives
a 3-cell pseudobulk the same influence as a 3000-cell one. Guard against
low-information pseudobulks with a minimum-cell rule (commonly $\ge 10$ cells
per sample x cell type) applied **before** looking at the outcome.

**[Mixed model](../terms/mixed-model.md) alternative.** Keep cell-level data and model the hierarchy:

$$\log \mathbb{E}[K_{gk}] = \log s_k + \mathbf{x}_{i(k)}^\top\boldsymbol\beta_g + u_{i(k)},
\qquad u_i \sim \mathcal{N}(0,\sigma_{u,g}^2), \tag{21.2}$$

where $K_{gk}$ is the count of gene $g$ in cell $k$, $s_k$ that cell's size
factor, $i(k)$ the sample cell $k$ came from, $\mathbf{x}_{i(k)}$ the sample's
[covariates](../terms/covariate.md) (condition, donor), and $u_i$ a [random intercept](../terms/fixed-and-random-effects.md) for sample $i$ with
variance $\sigma_{u,g}^2$: the shift that all cells of one sample share.

This is a [Poisson](../terms/poisson-distribution.md)/NB GLMM with a random intercept. This retains
within-donor information (useful with very unbalanced cell numbers or
cell-level covariates) at much higher computational cost and with convergence
issues across 20,000 genes. For most two-condition designs, (21.1) and (21.2)
give similar answers, and (21.1) is easier to defend and audit. Which one is
better is still argued: Zimmerman et al. (2021) found pseudobulk too cautious,
while Murphy and Skene (2022) reran the comparison with a balanced score and
found pseudobulk best.[^zimmerman][^murphy] In a comparison of 18 methods, pseudobulk
methods were the best overall, and both families were better than tests on cells.[^sc4] With few donors, take mixed-model
p-values from a $t$ distribution with few [degrees of freedom](../terms/degrees-of-freedom.md), not from the
normal.[^luke]

**Differential expression vs differential state vs differential abundance.**

$$\underbrace{\text{DE}}_{\text{marker genes between cell types}} \ne
\underbrace{\text{DS}}_{\text{expression change within a cell type across conditions}} \ne
\underbrace{\text{DA}}_{\text{change in the proportion of that cell type}}. \tag{21.3}$$

where DE is differential expression between clusters, DS differential
state (a change within one cell type between conditions), and DA differential
abundance (a change in how common a cell type is).

Only DS and DA are condition-level claims requiring replication; marker-gene DE
between clusters defined on the same data is **circular** (Topic 18) and its
[p-values](../terms/p-value.md) are not valid.[^zhang]

**Differential abundance is [compositional](../terms/compositional-data.md).** Cell-type proportions per sample sum
to 1, so (2.7) applies: a genuine expansion of one population forces apparent
contraction of the others. Analyse counts with a total-cell [offset](../terms/offset.md),

$$Y_{ci} \sim \mathrm{NB}(\mu_{ci}, \phi_c), \qquad
\log\mu_{ci} = \log(\text{total cells}_i) + \mathbf{x}_i^\top\boldsymbol\beta_c, \tag{21.4}$$

where $Y_{ci}$ is the number of cells of type $c$ in sample $i$, $\mu_{ci}$
its [expected value](../terms/expected-value.md), $\phi_c$ the NB [dispersion](../terms/dispersion.md) (0.21) for that cell type, and
$\boldsymbol\beta_c$ the [log fold changes](../terms/fold-change-and-log-fold-change.md) in abundance. The offset
$\log(\text{total cells}_i)$ turns the model into one for proportions.

Alternatively, use a compositional method (Topic 26), for example scCODA for cell
types.[^buettner] Never run a [t-test](../terms/t-test.md) on raw proportions
and report all significant populations as independently changed.

**[Normalisation](../terms/normalisation.md) is task-specific.** Log-normalised or SCTransform values are for
visualisation, [clustering](../terms/clustering.md) and [embedding](../terms/embedding.md). Count-based testing uses raw counts
with an offset. Do not feed log-normalised values into a negative-binomial model.

**Batch/integration caution.** Integration (Harmony, [MNN](../terms/batch-integration.md), scVI) produces a
corrected *representation* for clustering. It does not produce valid corrected
expression values for inference. Keep an inferential path that returns to raw
counts with batch in the design (19.4).

## Decision rules

1. Donors are replicates. Cells are measurements. Always.
2. Pseudobulk by (cell type x sample) with sums; require a minimum cell count;
   analyse with bulk tools.
3. Separate DS from DA, and treat DA compositionally.
4. Multiplicity family = genes x cell types x [contrasts](../terms/contrast.md). Say which you adjusted.
5. Never use cluster-marker p-values as evidence of a condition effect.

## Why this topic matters

Separate cell-level exploration from sample-level inference. For multi-sample condition comparisons, evidence consistently favours methods that preserve the biological replicate-typically pseudobulk aggregation or appropriate mixed models-over tests that incorrectly treat cells from one donor as independent.[^22][^23][^24][^25]

### What it covers

- Cells, libraries, samples, donors, conditions, and nested hierarchy.
- Quality control and filtering without condition-dependent [bias](../terms/bias.md).
- Normalization for visualization versus count-based testing.
- Cell-type annotation uncertainty.
- Differential expression versus differential state versus differential abundance.
- Pseudobulk aggregation by cell type and biological sample.
- Sum aggregation versus means of normalized expression.
- Negative-binomial or voom analysis of pseudobulks.
- Mixed models for cell-level or pseudobulk outcomes.
- Donor blocking, paired designs, repeated measures, and incomplete cell-type/sample combinations.
- Minimum cell counts and low-information pseudobulks.
- [Multiple testing](../terms/multiple-testing.md) across genes, clusters, and contrasts.
- Compositional changes in cell populations.
- Integration methods versus inferential models.

`muscat` supports differential-state analysis using either cell-level mixed models or pseudobulk data, with pseudobulk measurements aggregated at the cluster-by-sample level and analysed by bulk RNA-seq frameworks. Recent benchmarking continues to find that naive cell-level analyses can inflate false positives, while pseudobulk and subject-aware mixed models provide better error control.[^26][^23][^27][^24][^25]

### Data to practise on

- Multi-donor [scRNA-seq](../terms/single-cell-data.md) count matrices.
- Cell metadata containing donor, condition, batch, and cell type.
- Paired pre/post single-cell studies.
- Nested multi-centre or repeated-visit single-cell studies.

### What you should be able to decide

- Define donors-not cells-as replicates for condition-level claims.
- Decide between pseudobulk and mixed models based on hierarchy, sample size, and computational cost.
- Distinguish changes within a cell type from changes in cell-type abundance.
- Perform integration for representation cautiously and preserve a valid sample-level inferential path.

## Real data to try

**`muscData::Kang18_8vs8()`**, GEO
[GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583),
Kang *et al.* 2018[^kang]

10x PBMCs from **8 lupus patients before and after IFN-beta stimulation**. The
8-vs-8 patient structure with thousands of cells per patient is precisely the
setting of module 21: the cells are not replicates, the patients are.

```r
library(muscData); sce <- Kang18_8vs8()
# `ind` = patient, `stim` = condition, `cell` = annotated cell type
```

Aggregate to pseudobulk per (patient x cell type) and compare against a
per-cell test. The false-positive inflation you measured in the simulation is
visible here as implausibly small p-values.

## Sources

[^sc1]: Crowell HL, et al. (2020). muscat detects subpopulation-specific state transitions from multi-sample multi-condition scRNA-seq data. *Nature Communications* 11:6077. [doi](https://doi.org/10.1038/s41467-020-19894-4)
[^sc3]: Bioconductor. *Differential state analysis with muscat.* https://bioconductor.org/packages/muscat
[^22]: [edgeR: differential analysis of sequence read count data User's Guide](https://bioconductor.org/packages//release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
[^23]: [Differential state analysis with muscat](https://bioconductor.org/packages/release/bioc/vignettes/muscat/inst/doc/analysis.html)
[^24]: [Confronting false discoveries in single-cell differential expression](https://www.nature.com/articles/s41467-021-25960-2) - Differential expression analysis of single-cell transcriptomics allows scientists to dissect cell-ty...
[^25]: [Benchmarking methods for detecting differential states ... - PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC9487674/) - Single-cell RNA-sequencing (scRNA-seq) enables researchers to quantify transcriptomes of thousands o...
[^26]: [[PDF] muscat: Multi-sample multi-group scRNA-seq data analysis tools](https://www.bioconductor.org/packages/devel/bioc/manuals/muscat/man/muscat.pdf)
[^27]: [Single-cell differential expression analysis between conditions within nested settings](https://www.biorxiv.org/content/10.1101/2024.08.01.606200v1.full.pdf)
[^robinson]: Robinson MD, Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11:R25. [doi](https://doi.org/10.1186/gb-2010-11-3-r25)
[^sc2]: Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
[^sc4]: Junttila S, Smolander J, Elo LL (2022). Benchmarking methods for detecting differential states between conditions from multi-subject single-cell RNA-seq data. *Briefings in Bioinformatics* 23(5):bbac286. [doi](https://doi.org/10.1093/bib/bbac286)
[^zimmerman]: Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications* 12:738. [doi](https://doi.org/10.1038/s41467-021-21038-1)
[^murphy]: Murphy AE, Skene NG (2022). A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. *Nature Communications* 13:7851. [doi](https://doi.org/10.1038/s41467-022-35519-4)
[^luke]: Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
[^zhang]: Zhang JM, Kamath GM, Tse DN (2019). Valid post-clustering differential analysis for single-cell RNA-seq. *Cell Systems* 9(4):383-392. [doi](https://doi.org/10.1016/j.cels.2019.07.012)
[^buettner]: Buettner M, Ostner J, Mueller CL, Theis FJ, Schubert B (2021). scCODA is a Bayesian model for compositional single-cell data analysis. *Nature Communications* 12:6876. [doi](https://doi.org/10.1038/s41467-021-27150-6)
[^kang]: Kang HM, et al. (2018). Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nature Biotechnology* 36(1):89-94. [doi](https://doi.org/10.1038/nbt.4042)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 20: Bulk RNA-seq differential expression](topic-20-bulk-rna-seq-differential-expression.md) | Next: [Topic 22: Flow, mass, and imaging cytometry](topic-22-flow-mass-and-imaging-cytometry.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
