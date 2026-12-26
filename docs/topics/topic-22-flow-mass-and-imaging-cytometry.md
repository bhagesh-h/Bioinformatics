# Topic 22: Flow, mass, and imaging cytometry

**Notebook:** `22` [Python](../../statsPy/notebooks/bioinformatics/22_cytometry_differential_abundance.ipynb) | [R](../../statsR/notebooks/bioinformatics/22_cytometry_differential_abundance.Rmd), step 50 of 74 in the [reading order](../guide/reading-order.md).

## The question

Millions of events, tens of markers, but a handful of specimens. The inferential
unit is the specimen.[^cyt1][^cyt2]

## Key equations

**Transformation.** Fluorescence and mass intensities span decades and can be
negative after compensation, so use arcsinh (2.5) with a modality-appropriate
cofactor: $c = 5$ for CyTOF, $c \approx 150$ for flow. The transformation can change the
result of automated gating, so look at the [histograms](../terms/histogram.md).[^finak] [Clustering](../terms/clustering.md) and gating
happen on the transformed scale.

**From events to sample-level statistics.** After clustering, reduce to two
sample-level tables:

$$\text{counts } Y_{ci} \ (\text{cluster } c, \text{ sample } i), \qquad
\text{state } \bar{m}_{cji} = \operatorname{median}_{k \in (c,i)} m_{jk}. \tag{22.1}$$

where $Y_{ci}$ is the number of events (cells) of cluster $c$ in sample $i$,
$m_{jk}$ the (arcsinh-transformed) intensity of marker $j$ in event $k$, and
$\bar m_{cji}$ its median over the events of cluster $c$ in sample $i$.

**Differential abundance** uses a count model with a total-events [offset](../terms/offset.md) - the
same structure as (21.4), which is why `diffcyt` uses edgeR internally:

$$Y_{ci} \sim \mathrm{NB}(\mu_{ci},\phi_c), \qquad
\log \mu_{ci} = \log(\text{total}_i) + \mathbf{x}_i^\top\boldsymbol\beta_c. \tag{22.2}$$

where $\text{total}_i$ is the number of events (cells) recorded for sample
$i$ and the other symbols are as in (21.4).

**Differential state** uses limma on the median (or a suitable summary) marker
intensity per cluster per sample:

$$\bar{m}_{cji} = \mathbf{x}_i^\top\boldsymbol\beta_{cj} + \varepsilon, \tag{22.3}$$

where $\boldsymbol\beta_{cj}$ are the condition effects for marker $j$ in
cluster $c$ and $\varepsilon$ the sample-level error.

Fit it with empirical-Bayes moderation (20.6) across the cluster x marker grid.

**Rare populations.** With $Y_{ci}$ small, the [NB](../terms/negative-binomial-distribution.md) [variance](../terms/variance.md) is dominated by the
[Poisson](../terms/poisson-distribution.md) term. The relative [standard error](../terms/standard-error.md) of a proportion estimate is
approximately

$$\mathrm{RSE} \approx \frac{1}{\sqrt{Y_{ci}}}, \tag{22.4}$$

![Rare populations](../figures/topics/t22_rare_populations.png)

*Counting noise alone: 10 cells in a population give a 32% relative SE (left). Right: identical samples of a 0.1% population measured with 20,000 versus 500,000 events.*

so 100 events gives 10% RSE and 25 events gives 20%. Donors differ as well: if their true
shares vary by a relative amount $\sqrt{\phi_c}$, the relative error of one sample is
$\sqrt{1/Y_{ci} + \phi_c}$, and more events stop helping. Set a minimum-event
threshold from (22.4), pre-specified and outcome-independent.

**Batch/acquisition day** is a first-order effect in cytometry: include it in the
design (19.4), use bead [normalisation](../terms/normalisation.md) and a bridging reference sample in every
run, and check marker-wise distributions per day.[^schuyler][^cytonorm] In one month of
measurements of the same blood sample, the median signal moved by up to 4.9-fold; after
correction with metal beads the range was 1.3-fold.[^finck] Best is to measure all samples of a
donor on the same day.

**Multiplicity family** = clusters x markers x [contrasts](../terms/contrast.md). A 20-cluster x 15-state
marker panel with 3 contrasts is 900 hypotheses.

## Decision rules

1. Specimen/donor is $n$; events are not replicates.
2. Counts with an offset for abundance; moderated [linear models](../terms/linear-regression.md) on medians for
   state.
3. Pre-specify minimum event counts and cluster resolution; report sensitivity
   to both.
4. Model acquisition batch; verify with reference samples.

## Why this topic matters

Learn statistical analysis of event-level marker measurements while preserving sample-level replication. Current `diffcyt` methods combine high-resolution clustering with empirical-Bayes moderated tests; differential abundance commonly uses edgeR-style count models and differential state uses limma-style models.[^28][^29][^30]

### What it covers

- FCS data, events, samples, markers, panels, and batch metadata.
- Compensation, spillover (smaller but present in mass cytometry[^chevrier]), transformation, bead normalization, and quality control.
- Arcsinh transformations and modality-specific cofactors.
- Manual gating versus clustering; several methods work well, and FlowSOM is very fast.[^clust] Milo tests overlapping neighbourhoods instead of clusters.[^milo]
- Marker roles: lineage/type versus state/function markers.
- Sample-level cell counts, frequencies, and median marker expression.
- Differential abundance of clusters or populations.
- Differential state within populations.
- Design and contrast matrices for paired, blocked, or factorial studies.
- Rare populations and minimum-event thresholds.
- Batch and acquisition-day effects.
- [Multiple testing](../terms/multiple-testing.md) across clusters, markers, and contrasts.
- Cluster stability and annotation uncertainty.

The current `diffcyt` workflow accepts FCS-derived objects or preprocessed CATALYST objects, constructs design and contrast matrices, and calculates sample-by-cluster counts and marker medians before differential testing.[^29]

### Data to practise on

- Conventional flow cytometry event-by-marker data.
- CyTOF data with sample and marker annotations.
- Imaging mass-cytometry cell-level measurements.
- Sample-level manually gated frequencies.

### What you should be able to decide

- Keep the specimen or donor as the inferential unit.
- Choose count models for abundance and continuous-expression models for state.
- Decide whether a finding is a population-size change, marker-state change, or both.
- Account for panel, batch, acquisition day, and pairing in the design.

## Real data to try

**`HDCytoData::Bodenmiller_BCR_XL_flowSet()`**, Bodenmiller *et al.* 2012,[^boden]
packaged by Weber & Soneson 2019, *F1000Research* 8:1459

16 paired samples (**8 donors x unstimulated / BCR-XL stimulated**), 172,791
cells, 24 markers. Paired design, [compositional](../terms/compositional-data.md) cell-type proportions - both
of the traps module 22 is about.

## Sources

[^cyt2]: Nowicka M, et al. (2019). CyTOF workflow: differential discovery in high-throughput high-dimensional cytometry datasets. *F1000Research* 6:748. [doi](https://doi.org/10.12688/f1000research.11622.3)
[^28]: [CATALYST: Cytometry dATa anALYSis Tools](https://bioconductor.org/packages/release/bioc/manuals/CATALYST/man/CATALYST.pdf)
[^29]: [diffcyt workflow - Bioconductor](https://www.bioconductor.org/packages/release/bioc/vignettes/diffcyt/inst/doc/diffcyt_workflow.html)
[^30]: [diffcyt.pdf](https://www.bioconductor.org/packages/devel/bioc/manuals/diffcyt/man/diffcyt.pdf)
[^cyt1]: Weber LM, Nowicka M, Soneson C, Robinson MD (2019). diffcyt: Differential discovery in high-dimensional cytometry via high-resolution clustering. *Communications Biology* 2:183. [doi](https://doi.org/10.1038/s42003-019-0415-5)
[^finak]: Finak G, Perez JM, Weng A, Gottardo R (2010). Optimizing transformations for automated, high throughput analysis of flow cytometry data. *BMC Bioinformatics* 11:546. [doi](https://doi.org/10.1186/1471-2105-11-546)
[^schuyler]: Schuyler RP, et al. (2019). Minimizing batch effects in mass cytometry data. *Frontiers in Immunology* 10:2367. [doi](https://doi.org/10.3389/fimmu.2019.02367)
[^cytonorm]: Van Gassen S, Gaudilliere B, Angst MS, Saeys Y, Aghaeepour N (2020). CytoNorm: a normalization algorithm for cytometry data. *Cytometry Part A* 97(3):268-278. [doi](https://doi.org/10.1002/cyto.a.23904)
[^finck]: Finck R, et al. (2013). Normalization of mass cytometry data with bead standards. *Cytometry Part A* 83(5):483-494. [doi](https://doi.org/10.1002/cyto.a.22271)
[^chevrier]: Chevrier S, et al. (2018). Compensation of signal spillover in suspension and imaging mass cytometry. *Cell Systems* 6(5):612-620. [doi](https://doi.org/10.1016/j.cels.2018.02.010)
[^clust]: Weber LM, Robinson MD (2016). Comparison of clustering methods for high-dimensional single-cell flow and mass cytometry data. *Cytometry Part A* 89(12):1084-1096. [doi](https://doi.org/10.1002/cyto.a.23030)
[^milo]: Dann E, Henderson NC, Teichmann SA, Morgan MD, Marioni JC (2022). Differential abundance testing on single-cell data using k-nearest neighbor graphs. *Nature Biotechnology* 40(2):245-253. [doi](https://doi.org/10.1038/s41587-021-01033-z)
[^boden]: Bodenmiller B, et al. (2012). Multiplexed mass cytometry profiling of cellular states perturbed by small-molecule regulators. *Nature Biotechnology* 30(9):858-867. [doi](https://doi.org/10.1038/nbt.2317)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 21: Single-cell RNA-seq: replicated inference](topic-21-single-cell-rna-seq-replicated-inference.md) | Next: [Topic 23: DNA methylation and epigenomics](topic-23-dna-methylation-and-epigenomics.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
