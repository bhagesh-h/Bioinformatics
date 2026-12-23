# Topic 25: Proteomics and metabolomics

**Notebook:** `25` [Python](../../statsPy/notebooks/bioinformatics/25_proteomics_missing_values.ipynb) | [R](../../statsR/notebooks/bioinformatics/25_proteomics_missing_values.Rmd), step 59 of 72 in the [reading order](../guide/reading-order.md).

## The question

Continuous intensities with run-order drift, plex effects, and many missing
values whose mechanism depends on abundance.[^prot1][^prot2]

## Key equations

**[Log transform](../terms/log-transform.md) first.** MS intensities are multiplicative-error, right-skewed,
and span orders of magnitude:

$$y = \log_2(\text{intensity}). \tag{25.1}$$

where intensity is the raw MS signal of a peptide or protein and $y$ its log2
value, on which a difference of 1 is a two-fold change.

On the log scale, differences are [log fold changes](../terms/fold-change-and-log-fold-change.md) (5.11) and the [variance](../terms/variance.md) is
approximately constant - both prerequisites for [linear models](../terms/linear-regression.md).

**[Normalisation](../terms/normalisation.md).** Median (or [quantile](../terms/quantile.md), or VSN) normalisation removes
sample-loading differences:

$$y^{*}_{gj} = y_{gj} - \operatorname{median}_g(y_{gj}) + \operatorname{median}_j\operatorname{median}_g(y_{gj}). \tag{25.2}$$

where $y_{gj}$ is the log intensity of protein $g$ in sample $j$,
$\operatorname{median}_g(y_{gj})$ sample $j$'s median over proteins, and the last
term (the median of those sample medians) keeps values on the original scale. This assumes that
most proteins do not change. In a comparison on data with known answers, VSN reduced the variation
between repeated measurements most.[^vsn]

For metabolomics with pooled QC samples injected throughout the run, fit a
LOESS curve of QC intensity against injection order per feature and correct the
drift.[^dunn] Always plot intensity vs run order before and after.

**Peptide-to-protein summarisation.** Median polish or a robust linear model on
peptide-level data,

$$y_{pij} = \mu_i + \text{peptide}_p + \text{sample}_j + \varepsilon, \tag{25.3}$$

is far more robust than summing intensities,[^sticker] because peptides differ by orders
of magnitude in ionisation efficiency and a missing high-intensity peptide would
otherwise look like protein down-regulation. Shared (razor) peptides should be
excluded or explicitly modelled.

**Missingness is abundance-dependent.** Plot per-protein missingness rate vs
mean observed intensity; a strong negative slope is the signature of
left-censoring (Topic 15). The right treatment is a mixture:

![Abundance-dependent missingness](../figures/topics/t25_missing_intensity.png)

*Left: proteins with low observed intensity are missing most often. Right: the values that go missing are the low ones, which is the MNAR pattern that imputation must respect.*

- Proteins missing **systematically in one condition** -> MNAR; impute from a
  down-shifted distribution (as the program Perseus does[^perseus]) or model with (15.8).
- Proteins missing **sporadically** -> MAR; use a MAR-appropriate imputer (kNN,
  MissForest) or a model that tolerates missingness.

Applying one imputer to both classes is the standard mistake, and it creates
either false positives (down-shifting MAR values) or false negatives
(mean-imputing MNAR values).[^lazar]

**Never fill a gap with the mean of the same condition.** That uses the group
label, which is the thing being tested. Every filled value repeats its group
average, so the scatter shrinks and the test becomes over-confident. In the
simulation of Module 25 about one in three discoveries was then false. No imputation
method is best for every dataset,[^webb] and a method should be judged on its
variance estimates and its [false discovery rate](../terms/false-discovery-rate.md) too, not only on how close the
filled values are.[^msimpute] Filling can also hide comparisons that the data do not allow at
all.[^obrien] A hurdle model avoids filling: it models if a peptide was seen, and how strong it
was.[^hurdle]

**Testing with moderated linear models.** With few replicates, borrow strength
across proteins exactly as in (20.6). Include plex/batch/run in the design:

$$y_{gj} = \beta_{0g} + \beta_{1g}\,\text{condition}_j + \gamma_{g,\text{plex}(j)} + \varepsilon_{gj}. \tag{25.4}$$

where $y_{gj}$ is the log intensity of protein $g$ in sample $j$,
$\beta_{1g}$ the condition effect, and $\gamma_{g,\text{plex}(j)}$ (gamma) the
shift of the TMT plex (batch) in which sample $j$ was measured.

For TMT designs, the plex is a **block**, and the within-plex comparison is the
precise one - design so that each plex contains a balanced set of conditions plus
a common reference channel. `MSstatsTMT` fits mixed models for such designs.[^tmt]

## Decision rules

1. Log-transform, then normalise, then summarise to protein level - in that
   order, and inspect after each step.
2. Diagnose the missingness mechanism before choosing an imputer, and classify
   features into MNAR and MAR groups.
3. Model plex/batch/run-order structure explicitly.
4. Report how many proteins were quantified in how many samples; a "significant"
   protein observed in 3 of 20 samples is a QC finding, not a biological one.

## Why this topic matters

Learn statistics for continuous abundance measurements with [heteroscedasticity](../terms/heteroscedasticity.md), [batch effects](../terms/batch-effect.md), peptide-to-protein summarization, missing values, and [censoring](../terms/censoring.md). Current Bioconductor tools include integrated filtering, normalization, imputation, and limma-based testing in DEP, and model-based protein significance analysis in MSstats.[^36][^37]

### What it covers

- DDA, DIA, targeted assays, label-free, and isobaric designs.
- Peptide-spectrum matches, peptides, proteins, metabolites, and features.
- Log transformation and variance stabilization.
- Normalization and run-order drift.
- Peptide-to-protein summarization.
- Shared peptides and ambiguous identifiers.
- Missing-at-random versus abundance-dependent censoring.
- Batch, plate, run, channel, and plex effects.
- Linear models, [mixed models](../terms/mixed-model.md), and [empirical Bayes](../terms/shrinkage-and-empirical-bayes.md) moderation.
- Differential abundance and fold-change thresholds.
- Quality-control pools and reference channels.
- [Multiple testing](../terms/multiple-testing.md) and pathway analysis.

### Data to practise on

- Label-free protein-intensity matrices.
- TMT reporter-ion data with plex metadata.
- Peptide-level DIA measurements.
- Metabolite intensities with pooled QC and run order.

### What you should be able to decide

- Decide whether missing values reflect censoring, stochastic identification, or technical failure.
- Choose the level-peptide, protein, or metabolite-at which the hypothesis is defined.
- Include run, plex, and batch structure in the analysis rather than relying only on global correction.

## Real data to try

**PRIDE** ([ebi.ac.uk/pride](https://www.ebi.ac.uk/pride/)) for raw
submissions; **CPTAC** for cancer proteogenomics; `msdata` for small examples.

Plot detection rate against mean abundance. The monotone relationship you see
is what makes the missingness MNAR, and it is why module 25 warns against
imputing as though it were MCAR.

## Sources

[^prot1]: Zhang X, et al. (2018). Proteome-wide identification of ubiquitin interactions using UbIA-MS (DEP). *Nature Protocols* 13:530-550. [doi](https://doi.org/10.1038/nprot.2017.147)
[^36]: [DEP: Differential Enrichment analysis of Proteomics data](https://bioconductor.org/packages/release/bioc/manuals/DEP/man/DEP.pdf)
[^37]: [MSstats](https://www.bioconductor.org/packages//release/bioc/manuals/MSstats/man/MSstats.pdf)
[^lazar]: Lazar C, et al. (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *Journal of Proteome Research* 15(4):1116-1125. [doi](https://doi.org/10.1021/acs.jproteome.5b00981)
[^webb]: Webb-Robertson BJM, et al. (2015). Review, evaluation, and discussion of the challenges of missing value imputation for mass spectrometry-based label-free global proteomics. *Journal of Proteome Research* 14(5):1993-2001. [doi](https://doi.org/10.1021/pr501138h)
[^msimpute]: Hediyeh-zadeh S, Webb AI, Davis MJ (2023). MsImpute: estimation of missing peptide intensity data in label-free quantitative mass spectrometry. *Molecular & Cellular Proteomics* 22(8):100558. [doi](https://doi.org/10.1016/j.mcpro.2023.100558)
[^prot2]: Choi M, et al. (2014). MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments. *Bioinformatics* 30(17):2524-2526. [doi](https://doi.org/10.1093/bioinformatics/btu305)
[^vsn]: Vaelikangas T, Suomi T, Elo LL (2018). A systematic evaluation of normalization methods in quantitative label-free proteomics. *Briefings in Bioinformatics* 19(1):1-11. [doi](https://doi.org/10.1093/bib/bbw095)
[^dunn]: Dunn WB, et al. (2011). Procedures for large-scale metabolic profiling of serum and plasma using gas chromatography and liquid chromatography coupled to mass spectrometry. *Nature Protocols* 6(7):1060-1083. [doi](https://doi.org/10.1038/nprot.2011.335)
[^sticker]: Sticker A, Goeminne L, Martens L, Clement L (2020). Robust summarization and inference in proteome-wide label-free quantification. *Molecular & Cellular Proteomics* 19(7):1209-1219. [doi](https://doi.org/10.1074/mcp.RA119.001624)
[^obrien]: O'Brien JJ, et al. (2018). The effects of nonignorable missing data on label-free mass spectrometry proteomics experiments. *Annals of Applied Statistics* 12(4):2075-2095. [doi](https://doi.org/10.1214/18-AOAS1144)
[^hurdle]: Goeminne LJE, et al. (2020). MSqRob takes the missing hurdle: uniting intensity- and count-based proteomics. *Analytical Chemistry* 92(9):6278-6287. [doi](https://doi.org/10.1021/acs.analchem.9b04375)
[^tmt]: Huang T, et al. (2020). MSstatsTMT: statistical detection of differentially abundant proteins in experiments with isobaric labeling and multiple mixtures. *Molecular & Cellular Proteomics* 19(10):1706-1723. [doi](https://doi.org/10.1074/mcp.RA120.002105)
[^perseus]: Tyanova S, et al. (2016). The Perseus computational platform for comprehensive analysis of (prote)omics data. *Nature Methods* 13(9):731-740. [doi](https://doi.org/10.1038/nmeth.3901)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 57: Reading the output of real tools](topic-57-reading-the-output-of-real-tools.md) | Next: [Topic 26: Microbiome and compositional data](topic-26-microbiome-and-compositional-data.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
