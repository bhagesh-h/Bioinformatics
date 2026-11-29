# Statistics and Mathematics for Bioinformatics: A Formal Companion

> **What this document is.** The sibling file
> [`CURRICULUM.md`](CURRICULUM.md)
> tells you *which decision* to make. This document tells you *what the mathematics
> underneath that decision actually says*: the estimator, its distribution, the
> assumptions that make it valid, and the algebra that connects it to everything
> else you already know.
>
> **What this document is not.** It is not a package manual. Every equation here
> is implemented, from scratch where instructive, in the numbered scripts under
> [`statsPy/`](statsPy/) and [`statsR/`](statsR/). Read a section, then run the
> matching module and watch the identity hold numerically.

## Table of contents

- [How to use this document](#how-to-use-this-document)
- [Notation](#notation)
- [Module map](#module-map)
- [Part 0 - Starting from zero](#part-0-starting-from-zero) *(no maths assumed)*
  - [0.1 What statistics is actually for](#01-what-statistics-is-actually-for)
  - [0.2 Variables: the things you measure](#02-variables-the-things-you-measure)
  - [0.3 Populations and samples](#03-populations-and-samples)
  - [0.4 Probability from scratch](#04-probability-from-scratch)
  - [0.5 Distributions](#05-distributions)
  - [0.6 Estimates, standard errors, and why averaging works](#06-estimates-standard-errors-and-why-averaging-works)
  - [0.7 Confidence intervals](#07-confidence-intervals)
  - [0.8 p-values: what they are, the kinds, and how thresholds get chosen](#08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen)
  - [0.9 How statistics connects variables](#09-how-statistics-connects-variables)
  - [0.10 A plain-English glossary](#010-a-plain-english-glossary)
  - [0.11 Where to go next](#011-where-to-go-next)
  - [0.12 A little more maths: logs, slopes and matrices](#012-a-little-more-maths-logs-slopes-and-matrices)
- [Part I - Foundations](#part-i-foundations)
  - [Topic 1 - Statistical thinking for biological experiments](#topic-1-statistical-thinking-for-biological-experiments)
  - [Topic 2 - Data structures and measurement scales](#topic-2-data-structures-and-measurement-scales)
  - [Topic 3 - Exploratory data analysis](#topic-3-exploratory-data-analysis)
  - [Topic 4 - Probability models and sampling distributions](#topic-4-probability-models-and-sampling-distributions)
- [Part II - Inference](#part-ii-inference)
  - [Topic 5 - Estimation, effect sizes, and confidence intervals](#topic-5-estimation-effect-sizes-and-confidence-intervals)
  - [Topic 6 - Hypothesis tests and p-values](#topic-6-hypothesis-tests-and-p-values)
  - [Topic 7 - t-tests, rank tests, and permutation tests](#topic-7-t-tests-rank-tests-and-permutation-tests)
  - [Topic 8 - Multiple testing and selective inference](#topic-8-multiple-testing-and-selective-inference)
  - [Topic 9 - Power, sample size, and design optimisation](#topic-9-power-sample-size-and-design-optimisation)
- [Part III - Association and models](#part-iii-association-and-models)
  - [Topic 10 - Correlation and dependence](#topic-10-correlation-and-dependence)
  - [Topic 11 - Linear regression as the core framework](#topic-11-linear-regression-as-the-core-framework)
  - [Topic 12 - ANOVA, factorial designs, and contrasts](#topic-12-anova-factorial-designs-and-contrasts)
  - [Topic 13 - Generalised linear models](#topic-13-generalised-linear-models)
  - [Topic 14 - Mixed, multilevel, and repeated-measures models](#topic-14-mixed-multilevel-and-repeated-measures-models)
  - [Topic 15 - Missing data, censoring, and measurement limits](#topic-15-missing-data-censoring-and-measurement-limits)
- [Part IV - Multivariate statistics](#part-iv-multivariate-statistics)
  - [Topic 16 - Matrix algebra for high-dimensional biology](#topic-16-matrix-algebra-for-high-dimensional-biology)
  - [Topic 17 - Principal component analysis](#topic-17-principal-component-analysis)
  - [Topic 18 - Distances, clustering, and embeddings](#topic-18-distances-clustering-and-embeddings)
  - [Topic 19 - Batch effects and unwanted variation](#topic-19-batch-effects-and-unwanted-variation)
- [Part V - Modality-specific statistics](#part-v-modality-specific-statistics)
  - [Topic 20 - Bulk RNA-seq differential expression](#topic-20-bulk-rna-seq-differential-expression)
  - [Topic 21 - Single-cell RNA-seq: replicated inference](#topic-21-single-cell-rna-seq-replicated-inference)
  - [Topic 22 - Flow, mass, and imaging cytometry](#topic-22-flow-mass-and-imaging-cytometry)
  - [Topic 23 - DNA methylation and epigenomics](#topic-23-dna-methylation-and-epigenomics)
  - [Topic 24 - Genotypes, GWAS, and statistical genetics](#topic-24-genotypes-gwas-and-statistical-genetics)
  - [Topic 25 - Proteomics and metabolomics](#topic-25-proteomics-and-metabolomics)
  - [Topic 26 - Microbiome and compositional data](#topic-26-microbiome-and-compositional-data)
  - [Topic 27 - Spatial transcriptomics and spatial omics](#topic-27-spatial-transcriptomics-and-spatial-omics)
  - [Topic 28 - Time-course, longitudinal, and survival data](#topic-28-time-course-longitudinal-and-survival-data)
- [Part VI - Gene sets and systems-level inference](#part-vi-gene-sets-and-systems-level-inference)
  - [Topic 29 - Functional enrichment and pathway statistics](#topic-29-functional-enrichment-and-pathway-statistics)
  - [Topic 30 - Networks and multivariate integration](#topic-30-networks-and-multivariate-integration)
- [Part VII - Prediction and causal reasoning](#part-vii-prediction-and-causal-reasoning)
  - [Topic 31 - Statistical learning and biomarker prediction](#topic-31-statistical-learning-and-biomarker-prediction)
  - [Topic 32 - Causal inference for observational bioinformatics](#topic-32-causal-inference-for-observational-bioinformatics)
  - [Topic 33 - Bayesian reasoning and hierarchical shrinkage](#topic-33-bayesian-reasoning-and-hierarchical-shrinkage)
- [Part VIII - Reliability and reproducibility](#part-viii-reliability-and-reproducibility)
  - [Topic 34 - Model diagnostics and sensitivity analysis](#topic-34-model-diagnostics-and-sensitivity-analysis)
  - [Topic 35 - Reproducible statistical workflows](#topic-35-reproducible-statistical-workflows)
- [Part IX - Modern methods and extensions](#part-ix-modern-methods-and-extensions)
  - [Topic 36 - Multiple testing beyond Benjamini-Hochberg](#topic-36-multiple-testing-beyond-benjamini-hochberg)
  - [Topic 37 - Measurement error, attenuation, and regression to the mean](#topic-37-measurement-error-attenuation-and-regression-to-the-mean)
  - [Topic 38 - Meta-analysis and evidence synthesis](#topic-38-meta-analysis-and-evidence-synthesis)
  - [Topic 39 - Conformal prediction and distribution-free uncertainty](#topic-39-conformal-prediction-and-distribution-free-uncertainty)
  - [Topic 40 - Designing a simulation study](#topic-40-designing-a-simulation-study)
  - [Topic 41 - Trajectory inference and pseudotime](#topic-41-trajectory-inference-and-pseudotime)
  - [Topic 42 - Deconvolution, integration, and zero-inflation](#topic-42-deconvolution-integration-and-zero-inflation)
  - [Topic 43 - Fine-mapping, colocalisation, and heritability](#topic-43-fine-mapping-colocalisation-and-heritability)
  - [Topic 44 - Power and design for omics experiments](#topic-44-power-and-design-for-omics-experiments)
  - [Topic 45 - Longitudinal and time-varying causal inference](#topic-45-longitudinal-and-time-varying-causal-inference)
  - [Topic 46 - Model interpretation and pretrained models](#topic-46-model-interpretation-and-pretrained-models)
- [Part X - Methods every lab meets](#part-x-methods-every-lab-meets)
  - [Topic 47 - Paired, ordered and many-group tests](#topic-47-paired-ordered-and-many-group-tests)
  - [Topic 48 - Choosing a model, and ordered outcomes](#topic-48-choosing-a-model-and-ordered-outcomes)
  - [Topic 49 - Curves, qPCR and derived quantities](#topic-49-curves-qpcr-and-derived-quantities)
  - [Topic 50 - Time, rhythms and hidden states](#topic-50-time-rhythms-and-hidden-states)
  - [Topic 51 - Mixtures, the EM algorithm, and information](#topic-51-mixtures-the-em-algorithm-and-information)
  - [Topic 52 - Trees, forests, embeddings and NMF](#topic-52-trees-forests-embeddings-and-nmf)
  - [Topic 53 - An epigenome-wide association study, start to finish](#topic-53-an-epigenome-wide-association-study-start-to-finish)
  - [Topic 54 - Aging clocks and mortality scores](#topic-54-aging-clocks-and-mortality-scores)
  - [Topic 55 - Statistics for intervention studies](#topic-55-statistics-for-intervention-studies)
  - [Topic 56 - Instruments, mediation and heritability](#topic-56-instruments-mediation-and-heritability)
  - [Topic 57 - Reading the output of real tools](#topic-57-reading-the-output-of-real-tools)
- [Appendix A - Distribution reference sheet](#appendix-a-distribution-reference-sheet)
- [Appendix B - Identities worth memorising](#appendix-b-identities-worth-memorising)
- [Appendix C - Symbol-to-code dictionary](#appendix-c-symbol-to-code-dictionary)
- [References](#references)

## How to use this document

For a lookup card of the notation, definitions and every numbered equation in
this document, see [`cheatsheet.md`](cheatsheet.md). It uses the same equation
numbers, so it doubles as an index into this document.

Each topic follows the same seven-part skeleton, so you can navigate by role
rather than by reading linearly:

| Heading | What it gives you |
|---|---|
| **Module** | The script/notebook that implements this topic in Python and R |
| **The question** | The scientific question the mathematics is built to answer |
| **Model** | The probability statement that defines the estimand |
| **Key equations** | Numbered, derived, and explained term by term |
| **Assumptions** | What must be true, and what breaks when it is not |
| **Diagnostics** | How to check the assumptions on real data |
| **Decision rules** | The practical "if...then" summary |

Equations are numbered `(topic.index)`. Equation `(11.4)` is the fourth
equation of Topic 11. The scripts refer to these numbers in their comments, so
`# implements stats.md eq. (11.4)` always resolves.

**A reading order that works.** Do not read Topics 1-35 in sequence on a first
pass. Follow the five stages in the decision-centred curriculum:

1. **Core inference**: Topics 1-9. Stop when you can state an estimand.
2. **Unified modelling**: Topics 10-15. Stop when a *t*-test looks like `lm()`.
3. **High-dimensional analysis**: Topics 16-19, 29, 35.
4. **Modality tracks**: pick three of Topics 20-28.
5. **Advanced reasoning**: Topics 30-34.

## Notation

| Symbol | Meaning |
|---|---|
| $n$ | Number of independent experimental units (**not** number of cells or reads) |
| $p$ | Number of parameters in a model; also number of predictors |
| $G$ | Number of features (genes, CpGs, proteins, taxa, variants) tested |
| $i, j$ | Index over units $i = 1,\dots,n$ and features $g = 1,\dots,G$ |
| $Y, y$ | Random outcome variable; its realised value |
| $\mathbf{y}$ | The $n \times 1$ outcome vector |
| $\mathbf{X}$ | The $n \times p$ design matrix |
| $\boldsymbol\beta$ | The $p \times 1$ coefficient vector; $\hat{\boldsymbol\beta}$ its estimate |
| $\boldsymbol\varepsilon$ | Residual/error vector |
| $\theta$ | A generic parameter; $\hat\theta$ a generic estimator |
| $\mathbb{E}[\cdot]$, $\operatorname{Var}(\cdot)$ | Expectation and variance |
| $\operatorname{Cov}(\cdot,\cdot)$ | Covariance |
| $\sim$ | "is distributed as" |
| $\mathcal{N}(\mu, \sigma^2)$ | Normal with mean $\mu$, variance $\sigma^2$ |
| $\stackrel{d}{\to}$ | Convergence in distribution |
| $\ell(\theta)$ | Log-likelihood $\log L(\theta)$ |
| $\mathcal{I}(\theta)$ | Fisher information |
| $\mathbf{I}_n$ | $n \times n$ identity matrix |
| $\mathbf{1}_n$ | $n \times 1$ vector of ones |
| $\|\mathbf{v}\|$ | Euclidean norm $\sqrt{\mathbf{v}^\top\mathbf{v}}$ |
| $\mathbb{1}\{A\}$ | Indicator: 1 if $A$ is true, 0 otherwise |
| $\alpha$ | Type I error rate; $1-\beta$ is power |
| $\text{logit}(\pi)$ | $\log\!\big(\pi/(1-\pi)\big)$ |

**Vectors are columns.** $\mathbf{x}^\top\mathbf{y}$ is a scalar (inner product);
$\mathbf{x}\mathbf{y}^\top$ is a matrix (outer product). Getting this wrong is
the commonest source of dimension errors in omics code.

## Module map

Every topic below is implemented by a runnable module in both languages, and
**a module's number is its topic number**. Topic 24 is
`bioinformatics/24_gwas_association`; Topic 36 is
`core/36_modern_multiple_testing`. Prefix with `statsPy/` and `.py`, or with
`statsR/` and `.R`, and you have the file.

That is the whole cross-reference scheme: no lookup table is needed to get
from this document to the code, or back. Each topic states its module under
the heading, and each module states its topic and equation range in the header
comment, so either file tells you where the other one is.

There are exactly three exceptions:

| Exception | Why |
|---|---|
| `28a` and `28b` | Topic 28 is long enough to need two modules: `core/28a_survival_and_longitudinal` builds the machinery, `bioinformatics/28b_survival_biomarkers` applies it to molecular data. |
| `34` covers Topics 34 and 35 | Diagnostics and reproducible workflows are taught as one module, because the second is what you do with the first. |
| `00` | Setup and house rules. It has no topic of its own; it leans on Topic 35. |

### Reading order

The numbers follow `stats.md`, so they are **not** the order you read them in.
The applied modules are numbered 20-30 because that is where their topics sit,
but they come after the core track. This is the order:

<!-- BEGIN crossref:reading-order -->
| Stage | Modules, in order | Case study |
|---|---|---|
| Absolute basics | `F1` `F2` `F3` `F4` `F5` `F6` `F7` | - |
| Foundations | `00` `01` `02` `03` `04` `05` `06` `07` `47` `08` `09` | `C1` design audit |
| Models | `10` `11` `12` `13` `48` `49` `14` `50` `15` | - |
| High-dimensional | `16` `17` `18` `51` `19` | - |
| Inference and validation | `28a` `31` `52` `32` `33` `34` | `C3` prediction audit, `C4` causal question |
| Modern core methods | `36` `37` `55` `38` `39` `40` | - |
| Applied assays | `20` `21` `22` `23` `24` `53` `54` `57` `25` `26` `27` `28b` `29` `30` | `C2` RNA-seq end to end |
| Advanced applied | `41` `42` `43` `56` `44` `45` `46` | `C5` real data, real problems |
<!-- END crossref:reading-order -->

### Part 0: start here if you are new to statistics

`Part 0` of this document has no prerequisites and assumes no mathematics.
These six modules are its runnable companions.

<!-- BEGIN crossref:foundations -->
| # | Module | Covers |
|---|---|---|
| `F1` | `F1_variables_populations_samples` | §0.2-§0.3 |
| `F2` | `F2_probability_basics` | §0.4 |
| `F3` | `F3_distributions` | §0.5 |
| `F4` | `F4_estimates_and_standard_errors` | §0.6 |
| `F5` | `F5_confidence_intervals_and_pvalues` | §0.7-§0.8 |
| `F6` | `F6_connecting_variables` | §0.9 |
| `F7` | `F7_maths_and_one_gene` | §0.12 |
<!-- END crossref:foundations -->

### Topic to module

<!-- BEGIN crossref:concordance -->
| `stats.md` topic | Title | Module (add `statsPy/`+`.py` or `statsR/`+`.R`) |
|---|---|---|
| 1 | Statistical thinking for biological experiments | `core/01_study_design_and_estimands` |
| 2 | Data structures and measurement scales | `core/02_data_structures_and_scales` |
| 3 | Exploratory data analysis | `core/03_exploratory_data_analysis` |
| 4 | Probability models and sampling distributions | `core/04_probability_and_sampling` |
| 5 | Estimation, effect sizes, and confidence intervals | `core/05_estimation_and_intervals` |
| 6 | Hypothesis tests and p-values | `core/06_hypothesis_tests_and_pvalues` |
| 7 | t-tests, rank tests, and permutation tests | `core/07_ttests_ranks_permutation` |
| 8 | Multiple testing and selective inference | `core/08_multiple_testing` |
| 9 | Power, sample size, and design optimisation | `core/09_power_and_sample_size` |
| 10 | Correlation and dependence | `core/10_correlation_and_dependence` |
| 11 | Linear regression as the core framework | `core/11_linear_models` |
| 12 | ANOVA, factorial designs, and contrasts | `core/12_anova_and_contrasts` |
| 13 | Generalised linear models | `core/13_generalized_linear_models` |
| 14 | Mixed, multilevel, and repeated-measures models | `core/14_mixed_models` |
| 15 | Missing data, censoring, and measurement limits | `core/15_missing_data_and_censoring` |
| 16 | Matrix algebra for high-dimensional biology | `core/16_matrix_algebra` |
| 17 | Principal component analysis | `core/17_pca` |
| 18 | Distances, clustering, and embeddings | `core/18_distances_and_clustering` |
| 19 | Batch effects and unwanted variation | `core/19_batch_effects` |
| 20 | Bulk RNA-seq differential expression | `bioinformatics/20_bulk_rnaseq_differential_expression` |
| 21 | Single-cell RNA-seq: replicated inference | `bioinformatics/21_single_cell_pseudobulk` |
| 22 | Flow, mass, and imaging cytometry | `bioinformatics/22_cytometry_differential_abundance` |
| 23 | DNA methylation and epigenomics | `bioinformatics/23_methylation_epigenomics` |
| 24 | Genotypes, GWAS, and statistical genetics | `bioinformatics/24_gwas_association` |
| 25 | Proteomics and metabolomics | `bioinformatics/25_proteomics_missing_values` |
| 26 | Microbiome and compositional data | `bioinformatics/26_microbiome_compositional` |
| 27 | Spatial transcriptomics and spatial omics | `bioinformatics/27_spatial_omics` |
| 28 | Time-course, longitudinal, and survival data | `core/28a_survival_and_longitudinal`<br>`bioinformatics/28b_survival_biomarkers` |
| 29 | Functional enrichment and pathway statistics | `bioinformatics/29_gene_set_enrichment` |
| 30 | Networks and multivariate integration | `bioinformatics/30_networks_and_multiomics` |
| 31 | Statistical learning and biomarker prediction | `core/31_prediction_and_validation` |
| 32 | Causal inference for observational bioinformatics | `core/32_causal_inference` |
| 33 | Bayesian reasoning and hierarchical shrinkage | `core/33_bayesian_and_shrinkage` |
| 34 | Model diagnostics and sensitivity analysis | `core/34_diagnostics_and_reproducibility` |
| 35 | Reproducible statistical workflows | `core/00_setup_and_environment`<br>`core/34_diagnostics_and_reproducibility` |
| 36 | Multiple testing beyond Benjamini-Hochberg | `core/36_modern_multiple_testing` |
| 37 | Measurement error, attenuation, and regression to the mean | `core/37_measurement_error_and_regression` |
| 38 | Meta-analysis and evidence synthesis | `core/38_meta_analysis` |
| 39 | Conformal prediction and distribution-free uncertainty | `core/39_conformal_prediction` |
| 40 | Designing a simulation study | `core/40_simulation_and_benchmarking` |
| 41 | Trajectory inference and pseudotime | `bioinformatics/41_trajectory_and_pseudotime` |
| 42 | Deconvolution, integration, and zero-inflation | `bioinformatics/42_deconvolution_and_integration` |
| 43 | Fine-mapping, colocalisation, and heritability | `bioinformatics/43_advanced_statistical_genetics` |
| 44 | Power and design for omics experiments | `bioinformatics/44_power_and_design_for_omics` |
| 45 | Longitudinal and time-varying causal inference | `bioinformatics/45_longitudinal_causal` |
| 46 | Model interpretation and pretrained models | `bioinformatics/46_interpretation_and_foundation_models` |
| 47 | Paired, ordered and many-group tests | `core/47_paired_and_categorical_tests` |
| 48 | Choosing a model, and ordered outcomes | `core/48_model_selection_and_ordinal` |
| 49 | Curves, qPCR and derived quantities | `core/49_dose_response_and_qpcr` |
| 50 | Time, rhythms and hidden states | `core/50_time_series_and_hidden_states` |
| 51 | Mixtures, the EM algorithm, and information | `core/51_mixtures_and_information` |
| 52 | Trees, forests, embeddings and NMF | `core/52_trees_embeddings_and_nmf` |
| 53 | An epigenome-wide association study, start to finish | `bioinformatics/53_ewas_start_to_finish` |
| 54 | Aging clocks and mortality scores | `bioinformatics/54_aging_clocks` |
| 55 | Statistics for intervention studies | `core/55_intervention_studies` |
| 56 | Instruments, mediation and heritability | `bioinformatics/56_instruments_mediation_heritability` |
| 57 | Reading the output of real tools | `bioinformatics/57_reading_tool_output` |
<!-- END crossref:concordance -->

### Case studies

Each case study combines several topics into one realistic analysis, worked
step by step.

<!-- BEGIN crossref:case-studies -->
| # | Case study | Topics combined |
|---|---|---|
| `C1` | `C1_design_audit` | 1, 7, 9, 14, 19 |
| `C2` | `C2_rnaseq_end_to_end` | 8, 13, 20, 29 |
| `C3` | `C3_prediction_audit` | 18, 21, 31 |
| `C4` | `C4_causal_question` | 11, 15, 32, 34 |
| `C5` | `C5_messy_real_data` | 2, 3, 13, 15, 31, 50 |
<!-- END crossref:case-studies -->

See `docs/GUIDE.md` for how to run these. The tables above are generated by
`tools/build_crossref.py`; edit that, not them.

# Part 0: Starting from zero

> **Read this part if you have never studied statistics.** It assumes no
> mathematics beyond arithmetic. Every symbol is defined the first time it
> appears, and every idea is introduced in plain English before any notation.
> If you already know what a standard error is, skip to
> [Part I](#part-i-foundations).
>
> The runnable companions are `statsPy/foundations/` and `statsR/foundations/`
> (modules `F1`-`F6`). Read a section here, then run the matching module and
> watch the idea happen to actual numbers.

## 0.1 What statistics is actually for

You did an experiment on six mice. You want to say something about mice in
general.

That sentence contains the whole problem. You measured **six** animals, but you
want to make a claim about **all** animals of that kind - including the ones
you did not measure and never will. Statistics is the set of tools for doing
that honestly: for saying how far a conclusion drawn from the few reaches
toward the many, and for being explicit about how often that reach fails.

Three things follow, and they shape everything else in this document.

**Your data is not the answer. It is evidence about the answer.** The average
of your six mice is not "the effect". It is one noisy glimpse of the effect. Run
the experiment again with six different mice and you get a different number.
Statistics is largely the study of *how different* that second number would be.

**Uncertainty is not failure.** A result reported without uncertainty is not a
stronger result, it is a less honest one. "The treatment lowered the marker by
2.3 units" is worth much less than "by 2.3 units, and the data are consistent
with anywhere from 0.4 to 4.2".

**Most errors are errors of judgement, not arithmetic.** Computers do the
arithmetic. What goes wrong is deciding what counts as an independent
observation, what question you are actually answering, and what you decided
*after* looking at the data. Those are the subject of this course.

### Two jobs statistics does

| Job | The question | Example |
|---|---|---|
| **Description** | What happened in the data I have? | "The treated mice averaged 12.4 units." |
| **Inference** | What does that imply about data I do *not* have? | "Treatment changes the marker by 2.3 units (95% CI 0.4 to 4.2)." |

Description is arithmetic and is never wrong. Inference is a *leap* - from the
measured to the unmeasured - and it is the leap that can fail. Almost every
technique in this document exists to make one particular leap safer.

## 0.2 Variables: the things you measure

A **[variable](glossary.md#variable)** is anything you record that can differ
between the things you measure. Weight is a variable. Treatment group is a
variable. So is the count of reads mapping to a gene.

A **[unit](glossary.md#unit)** (or *observation*, or *case*) is the thing
being measured: a mouse, a patient, a cell, a tumour sample. Deciding what your
unit is turns out to be the most consequential decision in experimental
biology, and Topic 1 is devoted to it.

Data is usually laid out with one row per unit and one column per variable:

| mouse | treatment | weight_g | marker | [genotype](glossary.md#genotype) |
|---|---|---|---|---|
| m1 | control | 24.1 | 12.6 | wild-type |
| m2 | control | 22.8 | 11.9 | wild-type |
| m3 | drug | 23.5 | 10.2 | mutant |

To talk about a column in general, give the variable a capital letter and its
value in row $i$ a lower-case letter with that index. The weights above are
$y_1 = 24.1$, $y_2 = 22.8$, $y_3 = 23.5$, and $n = 3$ is the number of units.

### The first summary: the mean

The simplest thing to do with a column of numbers is average it. The **sample
[mean](glossary.md#mean)** is

$$\bar{y} = \frac{1}{n}\sum_{i=1}^{n} y_i \tag{0.1}$$

where $y_i$ is the value for unit $i$, $n$ is the number of units, and
$\sum_{i=1}^{n}$ (a capital Greek "sigma") means "add up what follows for
$i = 1, 2, \dots, n$". The bar over the $y$ is read "y-bar" and always means
*the average of the $y$ values*.

For the three weights: $\bar{y} = (24.1 + 22.8 + 23.5)/3 = 70.4/3 = 23.47$ g.

The mean is the balance point of the data. It is pulled towards extreme values,
which is why the [median](glossary.md#median) (the middle value once the data
are sorted) is sometimes the better summary:

![Mean and median](docs/figures/glossary/mean_median.png)

### The types of variable, and why the type matters

The type determines which arithmetic is *meaningful*, which determines which
methods are valid. This is not pedantry: it is the source of a large fraction
of real analysis errors. Each type below is given as the set of values it can
take, because that set is what rules methods in or out.

![The types of variable](docs/figures/stats/variable_types.png)

**[Continuous](glossary.md#continuous-variable)**: any value in a range, and
differences are meaningful. Weight, concentration, temperature,
log-expression. Formally $y_i \in \mathbb{R}$, the real numbers (or an
interval of them). You can average it.

**[Count](glossary.md#count-variable)**: a whole number of things: reads,
colonies, cells, events. Formally $y_i \in \{0, 1, 2, \dots\}$. Counts are
never negative, and their *spread grows with their size*: a gene averaging
10,000 reads varies by hundreds, one averaging 10 reads varies by two or three.
(§0.4 turns "spread" into a number, the variance, and §0.5 gives the formula
for exactly how it grows.) This is why RNA-seq cannot be analysed with methods
designed for continuous data, and it is the whole subject of Topics 13 and 20.

**[Binary](glossary.md#binary-variable)**: exactly two possible values:
responded or not, alive or dead, mutated or wild-type. Coded
$y_i \in \{0, 1\}$, which makes the mean the *proportion* of 1s, a fact used
constantly:

$$\bar{y} = \frac{1}{n}\sum_{i=1}^{n} y_i = \frac{\#\{i : y_i = 1\}}{n} \tag{0.2}$$

where $\#\{i : y_i = 1\}$ means "the number of units whose value is 1". Five
patients with responses 1, 0, 1, 1, 0 have $\bar{y} = 3/5 = 0.6$: 60% responded.

**[Categorical](glossary.md#categorical-variable)** (nominal): several
unordered labels: cell type, treatment arm, sequencing centre. Formally
$y_i \in \{c_1, \dots, c_K\}$ for $K$ labels. There is no meaningful average of
"B cell" and "T cell". Software must be told these are labels, not numbers;
forgetting is a classic error, and one that produces no warning.

**[Ordinal](glossary.md#ordinal-variable)**: ordered labels with no fixed
spacing: tumour grade I < II < III, "mild < moderate < severe". Grade III is
worse than grade II, but it is not "one unit" worse in any defensible sense.
Treating ordinal data as continuous is sometimes defensible and always a
decision you should make consciously.

**[Proportion or compositional](glossary.md#compositional-data)**: parts of a
whole: cell-type fractions, microbiome relative abundances. If part $k$ has
true amount $c_k$, what you observe is its share of the total,

$$p_k = \frac{c_k}{\sum_{j=1}^{D} c_j},\qquad p_1 + p_2 + \dots + p_D = 1 \tag{0.3}$$

where $D$ is the number of parts. Because the shares must add to 1, if one
component goes up the others *must* go down, whether or not anything happened
to them. Two cell types at 100 cells each are 50%/50%; double the first to 200
and the second becomes 33%, although it never changed:

![Compositional closure](docs/figures/glossary/compositional.png)

Topics 22 and 26 exist because of this.

**Time-to-event (censored)**: how long until something happens, where for some
units it has not happened yet when the study ends. You know patient 7 survived
*at least* 400 days, not how long they will survive. Each unit contributes an
observed time $t_i$ and an indicator $\delta_i$ (1 if the event was seen, 0 if
the unit was [censored](glossary.md#censoring)). That partial information is
precious and discarding it is a serious error. This is Topic 28.

> **Why this matters immediately.** Nearly every "which test should I use?"
> question is answered by naming the variable type of the outcome and the
> structure of the design. Get the type right and the method usually follows.

## 0.3 Populations and samples

The **[population](glossary.md#population)** is everything you want to draw a
conclusion about: all laboratory mice of this strain, all patients with this
tumour subtype, all cells in this tissue. It is usually infinite, hypothetical,
and unobservable. If it has $N$ units with values $Y_1, \dots, Y_N$, its mean is

$$\mu = \frac{1}{N}\sum_{k=1}^{N} Y_k \tag{0.4}$$

where $\mu$ (Greek "mu") is the **population mean**, $N$ the population size,
and $Y_k$ the value of population unit $k$. Compare eq. (0.1): same recipe, but
over *everyone*, not just the $n$ you measured.

The **[sample](glossary.md#sample)** is what you actually measured: $n$ units,
with $n$ usually tiny compared with $N$.

A number describing the population is a **[parameter](glossary.md#parameter)**.
It is fixed, unknown, and what you would like to know. A number computed from
your sample is a **[statistic](glossary.md#statistic)** (or an
**[estimate](glossary.md#estimate)**). It is known, and it varies from sample
to sample.

The convention throughout this document, and in essentially all of statistics:

| | Population (unknown, fixed) | Sample (known, varies) |
|---|---|---|
| Mean | $\mu$ ("mu"), eq. (0.4) | $\bar{y}$ ("y-bar"), eq. (0.1) |
| Standard deviation | $\sigma$ ("sigma") | $s$ |
| Proportion | $\pi$ | $\hat{\pi}$ ("pi-hat") |
| Any parameter | $\theta$ ("theta") | $\hat{\theta}$ ("theta-hat") |

The standard deviation is defined in §0.4. **Greek letters are truth; Latin
letters and hats are guesses.** That one rule makes most statistical notation
readable.

### Random sampling, and what it buys you

A **[simple random sample](glossary.md#simple-random-sample)** means every
member of the population had an equal chance of being picked, independently of
the others. This is the assumption that licenses the leap from sample to
population. It is also almost never literally true in biology: you used the
mice the facility sent, the patients who consented at your hospital.

The practical question is never "was this a perfect random sample?" (no) but
"is the way it departed from random *related to what I am measuring*?" If your
control mice came from one cage and your treated mice from another, the
departure is related to the comparison, and your experiment is compromised. If
they were randomly assigned across cages, it is not. That difference is the
subject of Topic 1, and the reason
**[randomisation](glossary.md#randomisation)** is worth more than any analysis
method.

### The bit everyone finds surprising

> Precision depends almost entirely on the **size of your sample**, not on what
> fraction of the population it represents.

A sample of 1,000 people tells you about as much about the United States (330
million) as about Iceland (400 thousand). Your intuition says the second should
be far more precise because it covers a much larger share. It is not. What
matters is $n$, not $n/N$. This is why "we sequenced 90% of the cells in the
sample" is not the reassurance it sounds like: if those cells all came from
three patients, your $n$ is three. §0.6 proves this with a formula, eq. (0.32),
once the tools to do so exist.

## 0.4 Probability from scratch

Probability is the mathematics of *things that could have come out otherwise*.
You need it because your sample could have come out otherwise.

### Events, and the rules

An **[event](glossary.md#event)** is something that either happens or does
not on one run of an experiment: "the coin lands heads", "this gene gets more
than 10 reads", "the patient responds". Events are named with capital letters,
$A$, $B$, and $P(A)$ is the **[probability](glossary.md#probability)** of $A$:
the fraction of runs in which $A$ happens, in the long run.

![Probability as a long-run proportion](docs/figures/glossary/probability.png)

A probability is a number between 0 and 1. Zero means impossible, one means
certain, 0.5 means it happens half the time in the long run.

**Everything sums to one.** If you list every possible outcome, their
probabilities add to 1. Something must happen:

$$\sum_{\text{all outcomes } o} P(o) = 1 \tag{0.5}$$

where $o$ runs over every distinct outcome (for a die: 1, 2, 3, 4, 5, 6).

**Either/or adds**, when two events cannot both happen (they are *mutually
exclusive*):

$$P(A \text{ or } B) = P(A) + P(B) \qquad \text{(if } A, B \text{ cannot both happen)} \tag{0.6}$$

where $A$ and $B$ are events. The chance a die shows 1 or 2 is
$1/6 + 1/6 = 1/3$.

**Both-of multiplies only if independent.** Two events are
**[independent](glossary.md#independent-events)** when knowing one happened
tells you nothing about the other:

$$P(A \text{ and } B) = P(A) \times P(B) \qquad \text{(if } A, B \text{ are independent)} \tag{0.7}$$

where $A$ and $B$ are two events, $P(A \text{ and } B)$ the chance that both
happen, and $P(A)$, $P(B)$ their separate chances.

Two coin flips: $P(\text{two heads}) = 0.5 \times 0.5 = 0.25$. For two readings
of the *same* thing, the product is wrong:

![Independent and dependent events](docs/figures/glossary/independence.png)

> **Independence is the assumption that fails most often in biology**, and
> eq. (0.7) is where the damage starts. Twenty cells from the same mouse are not
> twenty independent observations of the treatment: they share that mouse's
> genetics, cage, handling and mood. Treat them as independent and you multiply
> probabilities that should not be multiplied, and the resulting p-value can be
> wrong by many orders of magnitude. This is
> **[pseudoreplication](glossary.md#pseudoreplication)**, and it is the single
> most common fatal flaw in published biology. Topic 1 quantifies it; case study
> `C1` shows a cell-level *p* smaller than one in a hundred million that grows
> by many orders of magnitude once the mouse is the unit, for an effect that
> cannot be separated from imaging day.

### Conditional probability: probability given that you know something

$P(A \mid B)$, read "the probability of $A$ **given** $B$", is the chance of $A$
in the restricted world where $B$ is known to have happened:

$$P(A \mid B) = \frac{P(A \text{ and } B)}{P(B)} \tag{0.8}$$

where the vertical bar $\mid$ is read "given". Dividing by $P(B)$ rescales the
world so that the $B$ runs are the only ones that count.

This is the most misread idea in applied statistics, because
$P(A \mid B) \neq P(B \mid A)$. The probability that someone is wet given that
it is raining is high. The probability that it is raining given that someone is
wet is much lower: they might be swimming. The two are linked by
**[Bayes' theorem](glossary.md#bayes-theorem)**, which follows from applying
eq. (0.8) twice:

$$P(A \mid B) = \frac{P(B \mid A)\,P(A)}{P(B)} \tag{0.9}$$

where $P(A)$ is how likely $A$ was *before* you learned $B$ (the *prior*) and
$P(A \mid B)$ how likely it is *after* (the *[posterior](glossary.md#prior-and-posterior)*).

**Worked example.** 1% of people have a disease. A test catches 90% of cases
and falsely flags 5% of healthy people. Out of 10,000 people: 100 are ill, of
whom 90 test positive; 9,900 are healthy, of whom 495 test positive. So among
the $90 + 495 = 585$ positives only 90 are ill:
$P(\text{ill} \mid +) = 90/585 = 0.15$, although $P(+ \mid \text{ill}) = 0.90$.

![Bayes' theorem as counts](docs/figures/glossary/bayes.png)

That asymmetry is exactly the mistake people make with p-values. A p-value is
$P(\text{data this extreme} \mid \text{no real effect})$. It is *not*
$P(\text{no real effect} \mid \text{data})$. Confusing the two is the
**prosecutor's fallacy**, and §0.8 returns to it.

### Random variables, and expectation

A **[random variable](glossary.md#random-variable)** is a measurement whose
value depends on chance, written with a capital letter such as $X$ or $Y$.
Before you run the experiment, the weight of the next mouse is a random
variable. After you weigh it, it is just a number, written lower-case.

The **[expected value](glossary.md#expected-value)** $E[X]$ is the long-run
average: each possible value weighted by how often it occurs,

$$E[X] = \sum_{x} x \, P(X = x) = \mu \tag{0.10}$$

where the sum runs over every value $x$ that $X$ can take. (For a continuous
variable the sum becomes an integral, the same idea for infinitely many values.)
For a population it *is* the population mean $\mu$ of eq. (0.4). A fair die has
$E[X] = (1 + 2 + 3 + 4 + 5 + 6)/6 = 3.5$: a value it never shows, but its
long-run average.

### Variance: how spread out

Two sets of mice can have the same mean weight and yet one set can be far more
variable. The **[variance](glossary.md#variance)** puts a number on that
spread: take each value's [distance](glossary.md#distance) from the mean, *square* it (so that being
2 g below counts the same as being 2 g above, and large distances count more),
and average. For a random variable:

$$\operatorname{Var}(X) = E\big[(X - \mu)^2\big] = \sigma^2 \tag{0.11}$$

where $X - \mu$ is the distance of a value from the population mean and
$\sigma^2$ ("sigma squared") is the population variance.

You never know $\mu$, so from a sample you measure distances from $\bar{y}$
instead and divide by $n - 1$ rather than $n$:

$$s^2 = \frac{1}{n - 1}\sum_{i=1}^{n}\big(y_i - \bar{y}\big)^2 \tag{0.12}$$

where $s^2$ is the **sample variance**, $y_i - \bar{y}$ is how far value $i$
sits from the sample mean, and $n - 1$ is the number of
**[degrees of freedom](glossary.md#degrees-of-freedom)**. Why $n - 1$: the
sample mean sits in the middle of *your* data by construction, so distances to
it are slightly smaller than distances to the true $\mu$ would be. Dividing by
$n - 1$ instead of $n$ corrects that exactly, on average. (Module `F4`,
problem 1, shows what goes wrong otherwise.)

**Worked example.** Five mice weigh 20, 22, 24, 23 and 21 g. The mean is 22.
The distances are $-2, 0, +2, +1, -1$; squared, $4, 0, 4, 1, 1$; they add to
10; dividing by $n - 1 = 4$ gives $s^2 = 2.5\ \text{g}^2$. Each orange square
below is one squared distance, and the variance is their total area divided by
$n-1$:

![Variance as squared distances](docs/figures/glossary/variance.png)

Squaring makes the units awkward (squared grams), so we usually take the square
root and get back to the original units. That is the
**[standard deviation](glossary.md#standard-deviation)**:

$$\sigma = \sqrt{\operatorname{Var}(X)},\qquad s = \sqrt{s^2} \tag{0.13}$$

where $\sigma$ ("sigma") is the population standard deviation, the square
root of the variance $\operatorname{Var}(X)$ of (0.11), and $s$ the sample
standard deviation, the square root of the sample variance $s^2$ of (0.12).
Both are in the units of the data (grams, not grams squared).

In the example $s = \sqrt{2.5} = 1.58$ g.

**Standard deviation is the natural measure of "how spread out".** For
bell-shaped data, about 68% of values lie within one SD of the mean and 95%
within two. If mouse weights average 24 g with a standard deviation of 2 g,
most mice weigh roughly 22-26 g:

![Standard deviation](docs/figures/glossary/standard_deviation.png)

### Two rules for variances

Two facts about variance do a great deal of work later. The first says what
happens when you *rescale* a measurement, the second what happens when you
*add* two of them.

$$\operatorname{Var}(aX) = a^2\operatorname{Var}(X) \tag{0.14}$$

where $X$ is a random variable and $a$ is any fixed number (a *constant*, not
random). Multiplying by $a$ stretches every distance from the mean by $a$, and
variance works in squared distances, so it grows by $a^2$. Example: weights in
grams have variance $4\ \text{g}^2$; in kilograms ($a = 0.001$) the variance is
$0.001^2 \times 4 = 4 \times 10^{-6}\ \text{kg}^2$, and the SD goes from 2 g to
0.002 kg, which is the same spread.

For two random variables $X$ and $Y$,

$$\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y) + 2\operatorname{Cov}(X, Y) \tag{0.15}$$

where $\operatorname{Cov}(X, Y)$ is their **[covariance](glossary.md#covariance)**,
a measure of whether they tend to move together:

$$\operatorname{Cov}(X, Y) = E\big[(X - \mu_X)(Y - \mu_Y)\big] \tag{0.16}$$

with $\mu_X$ and $\mu_Y$ the means of $X$ and $Y$. The product
$(X - \mu_X)(Y - \mu_Y)$ is positive when both are above (or both below) their
means at the same time, so positive covariance means "they rise and fall
together". **If $X$ and $Y$ are independent their covariance is 0**, and
eq. (0.15) simplifies to the famous rule *variances of independent things add*:
$\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y)$.

![The two variance rules](docs/figures/stats/variance_rules.png)

The covariance term is why eq. (0.15) is the most important line in Part 0.
When observations are independent it vanishes, noise partially cancels when you
average, and larger samples are more precise (§0.6 does the calculation). When
observations are *not* independent (cells from one mouse, repeated measures on
one patient) the covariance is positive, it does not vanish, and every standard
error computed as if it did is too small.

## 0.5 Distributions

A **[distribution](glossary.md#distribution)** describes which values a
variable takes and how often. It is the full picture, of which the mean and
standard deviation are two summaries.

You can see a distribution in your data as a
**[histogram](glossary.md#histogram)**. The idealised, infinite-population
version is a mathematical curve, and a handful of these curves describe most
biological measurements. You do not need to memorise them, but each one is
written out below, because a formula is what tells you *where the shape comes
from*: which situation produces which shape, which in turn determines the right
method.

### Three ways to write a distribution

For a variable that takes separate values (a count), the distribution is a list
of probabilities, the *probability mass function* (pmf). For a continuous
variable, the probability of any exact value is zero, so the distribution is a
curve, the *probability density function* (pdf), whose **area** over a range is
the probability of landing in that range. Either can be summarised by the
*cumulative distribution function* (cdf), the chance of being at or below a
value:

$$p(y) = P(Y = y) \quad\text{(pmf)};\qquad P(a \le Y \le b) = \int_a^b f(y)\,dy \quad\text{(pdf)};\qquad F(y) = P(Y \le y) \quad\text{(cdf)} \tag{0.17}$$

where $y$ is a possible value, $a$ and $b$ are the ends of a range, $f$ is the
density, $\int_a^b f(y)\,dy$ means "the area under $f$ between $a$ and $b$", and
$F$ is the cdf, a running total of probability from the left that climbs from 0
to 1.
The pmf adds up to 1 and the pdf has total area 1, by eq. (0.5).

![pmf, pdf and cdf](docs/figures/glossary/distribution.png)

### The ones that matter

**[Normal](glossary.md#normal-distribution)** (Gaussian, "bell curve").
Symmetric, centred at $\mu$, with spread $\sigma$:

$$f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(y - \mu)^2}{2\sigma^2}\right),\qquad E[Y] = \mu,\quad \operatorname{Var}(Y) = \sigma^2 \tag{0.18}$$

where $\mu$ is the centre, $\sigma$ the standard deviation, $\pi \approx 3.14159$,
and $\exp(z) = e^{z}$ with $e \approx 2.718$. The shape comes from the
$-(y - \mu)^2$ in the exponent: the density falls off with the *square* of the
distance from the centre, which is why the tails are thin. Written
$Y \sim \mathcal{N}(\mu, \sigma^2)$, where "$\sim$" means "is distributed as".
Roughly 68% of values fall within one $\sigma$ of the mean, 95% within two,
99.7% within three:

![The normal distribution](docs/figures/glossary/normal.png)

It appears constantly for a deep reason (§0.6), not because biology is
intrinsically bell-shaped. Heights, log-expression values and measurement
errors are often close to normal. Raw counts and concentrations usually are not.

**[Binomial](glossary.md#binomial-distribution).** The number of successes in
$n$ independent yes/no trials, each with the same success probability $\pi$:
how many of 50 patients respond, how many of 200 cells are positive.

$$P(Y = k) = \binom{n}{k}\pi^{k}(1 - \pi)^{n - k},\qquad E[Y] = n\pi,\quad \operatorname{Var}(Y) = n\pi(1 - \pi) \tag{0.19}$$

where $k$ is the number of successes ($0 \le k \le n$), $\pi$ here is a
probability (not 3.14159), and $\binom{n}{k} = \frac{n!}{k!\,(n-k)!}$ ("$n$
choose $k$") counts the ways of choosing which $k$ of the $n$ trials succeed,
with $n! = n \times (n - 1) \times \dots \times 1$. The formula reads: *pick
which $k$ trials succeed, times the chance those $k$ succeed, times the chance
the other $n - k$ fail.* With $n = 10$ cells and $\pi = 0.3$,
$P(Y = 3) = 120 \times 0.3^3 \times 0.7^7 = 0.267$.

![Binomial](docs/figures/glossary/binomial.png)

**[Poisson](glossary.md#poisson-distribution).** The number of events in a
fixed window when events happen independently at a constant rate: reads from a
gene in repeated sequencing of the *same* library, mutations per megabase,
colonies per plate.

$$P(Y = k) = \frac{e^{-\lambda}\lambda^{k}}{k!},\qquad E[Y] = \operatorname{Var}(Y) = \lambda \tag{0.20}$$

where $\lambda$ ("lambda") is the average number of events per window and
$k = 0, 1, 2, \dots$. Its defining and very restrictive property is that **the
variance equals the mean**: a gene averaging 4 reads has variance 4, SD 2. With
$\lambda = 4$, $P(Y = 0) = e^{-4} = 0.018$ and $P(Y = 2) = e^{-4} \times 16/2 = 0.147$.

![Poisson](docs/figures/glossary/poisson.png)

**[Negative binomial](glossary.md#negative-binomial-distribution).** Real
biological count data are almost always more variable than the Poisson allows,
because mice, patients and cultures genuinely differ: each sample has its *own*
rate. This extra spread is called
**[overdispersion](glossary.md#overdispersion)**. The negative binomial adds
one parameter, the **[dispersion](glossary.md#dispersion)** $\phi$, to absorb
it, and is the workhorse of RNA-seq (Topic 20):

$$P(Y = k) = \frac{\Gamma(k + r)}{\Gamma(r)\,k!}\left(\frac{r}{r + \mu}\right)^{r}\left(\frac{\mu}{r + \mu}\right)^{k},\qquad r = \frac{1}{\phi},\qquad E[Y] = \mu,\quad \operatorname{Var}(Y) = \mu + \phi\mu^{2} \tag{0.21}$$

where $\mu$ is the mean count, $\phi \ge 0$ the dispersion ($\phi = 0$ gives
back the Poisson), $r = 1/\phi$ the equivalent "size" parameter, and $\Gamma$
the gamma function, which extends the factorial to non-whole numbers
($\Gamma(r) = (r - 1)!$ when $r$ is a whole number).

Where the $\phi\mu^2$ comes from is worth seeing, because it is eq. (0.15)
again. Suppose each sample's true rate $\Lambda$ varies across biological
replicates with mean $\mu$ and variance $\phi\mu^2$, and given its rate the
count is Poisson. The total variance of a count splits into two parts:

$$\operatorname{Var}(Y) = \underbrace{E\big[\operatorname{Var}(Y \mid \Lambda)\big]}_{\text{Poisson counting noise} \,=\, \mu} + \underbrace{\operatorname{Var}\big(E[Y \mid \Lambda]\big)}_{\text{biological variation} \,=\, \phi\mu^2} \tag{0.22}$$

where $Y \mid \Lambda$ means "the count, for a given value of the rate". The
first term is the noise of counting molecules; the second is real differences
between animals. For a gene with $\mu = 10$ and $\phi = 0.5$: variance
$10 + 50 = 60$ (SD 7.7) against 10 (SD 3.2) for a Poisson, and $P(Y = 0)$ is
$0.028$ instead of $0.00005$. The extra zeros need no special "dropout"
explanation:

![Negative binomial versus Poisson](docs/figures/glossary/negative_binomial.png)

The right-hand panel is the signature to look for: in biological replicates the
variance grows like $\mu^2$, not like $\mu$.

**[Uniform](glossary.md#uniform-distribution).** Every value in a range
equally likely:

$$f(y) = \frac{1}{b - a}\quad\text{for } a \le y \le b \tag{0.23}$$

where $a$ and $b$ are the lowest and highest possible values. It matters for one
reason: **a p-value from a correct test, when there is genuinely no effect, is
uniform between 0 and 1** ($a = 0$, $b = 1$), so $P(p \le 0.05) = 0.05$. That
single fact is the basis of almost every diagnostic in this course: if your
p-values are not uniform under the null, something is wrong, and you can see it
in a histogram:

![p-values under the null are uniform](docs/figures/stats/uniform_pvalues.png)

**[t](glossary.md#t-distribution), [chi-squared](glossary.md#chi-square-distribution), [F](glossary.md#f-distribution).**

These describe not measurements but *test statistics*: numbers computed from
samples. You meet them when testing, not when measuring. The one you meet first
is the **t distribution**, which is what you get when you standardise a sample
mean using the *estimated* standard deviation $s$ instead of the true $\sigma$:

$$T = \frac{\bar{y} - \mu}{s / \sqrt{n}} \ \sim\ t_{n - 1} \tag{0.24}$$

where $t_{n-1}$ is the t distribution with $n - 1$ degrees of freedom (for
normal data). Because $s$ is itself uncertain with few observations, $T$ is
more spread out than a standard normal: its tails are heavier. That is precisely
what stops small studies from being over-confident, and it fades as $n$ grows:

![t versus normal](docs/figures/glossary/t_distribution.png)

The chi-squared distribution with $k$ degrees of freedom is the distribution of
a sum of $k$ squared standard normal values, and the F distribution is a ratio
of two chi-squared values; both are defined in full in the glossary and used
from Topic 6 on.

### Why shape matters

Reporting a mean and standard deviation for a strongly
**[skewed](glossary.md#skewness)** variable is misleading: most values sit
below the mean, and the mean is dragged by a few large ones. Gene expression,
concentrations and survival times are typically right-skewed, which is why so
much of biology is analysed on a **[log scale](glossary.md#log-transform)**:

$$y' = \log_2(y + c) \tag{0.25}$$

where $c$ is a small *pseudocount* (often 1) that keeps $\log(0)$, which is
undefined, out of the calculation. The logarithm turns multiplication into
addition, so a doubling is the same step (+1 on the $\log_2$ scale) wherever it
happens, and a long right tail becomes roughly symmetric:

![The log transform](docs/figures/glossary/log_transform.png)

If $\log Y$ is exactly normal with mean $\mu$ and SD $\sigma$, $Y$ is
**[log-normal](glossary.md#log-normal-distribution)**, and its median and
mean are different numbers:

$$\text{median}(Y) = e^{\mu},\qquad E[Y] = e^{\mu + \sigma^2/2} \tag{0.26}$$

With $\sigma = 0.9$ the mean is $e^{0.405} = 1.5$ times the median: the long
tail pulls the average up, and "the average expression" is not "the typical
expression".

## 0.6 Estimates, standard errors, and why averaging works

You compute $\bar{y} = 12.4$ from six mice. What is that number *worth*?

An **[estimator](glossary.md#estimator)** is the recipe ("take the average of
the sample", eq. (0.1)). An **[estimate](glossary.md#estimate)** is the number
that recipe produced this time (12.4). The distinction matters because the
recipe has properties and the number does not.

### The sampling distribution

Here is the idea everything else rests on. Imagine repeating your entire
experiment thousands of times, each with six fresh mice, computing $\bar{y}$
each time. Those thousands of averages form a distribution: the
**[sampling distribution](glossary.md#sampling-distribution)** of the mean.

![Building a sampling distribution](docs/figures/glossary/sampling_distribution.png)

You never observe it. You get one draw from it. But its *properties* are
exactly what "how much should I trust 12.4?" means, and remarkably, they can be
worked out from a single sample.

### Why averaging makes an estimate more precise

This is where eqs. (0.14) and (0.15) pay off. Let $Y_1, \dots, Y_n$ be $n$
independent observations, each with variance $\sigma^2$. The mean
$\bar{Y} = \frac{1}{n}(Y_1 + \dots + Y_n)$ is a sum multiplied by the constant
$a = 1/n$, so

$$\operatorname{Var}(\bar{Y}) = \frac{1}{n^2}\operatorname{Var}(Y_1 + \dots + Y_n) = \frac{1}{n^2}\big(\underbrace{\sigma^2 + \dots + \sigma^2}_{n \text{ terms}}\big) = \frac{\sigma^2}{n} \tag{0.27}$$

The first step is eq. (0.14) with $a = 1/n$; the second is eq. (0.15) with every
covariance equal to zero because the observations are independent. Averaging
$n$ independent values divides the variance by $n$: the noise partially
cancels. You can see it happen by averaging more and more values:

![Averages of more values vary less](docs/figures/stats/averaging_cancels.png)

### The standard error

The standard deviation of the sampling distribution is called the
**[standard error](glossary.md#standard-error)**. Taking the square root of
eq. (0.27):

$$\mathrm{SE}(\bar{y}) = \frac{\sigma}{\sqrt{n}} \tag{0.28}$$

where $\sigma$ is the standard deviation of individual observations and $n$ the
number of **independent** units. Since $\sigma$ is unknown, we use the
sample's own spread $s$ from eq. (0.13):

$$\widehat{\mathrm{SE}}(\bar{y}) = \frac{s}{\sqrt{n}} \tag{0.29}$$

where the hat marks it as an estimate. With $s = 4$ g and $n = 16$ mice,
$\widehat{\mathrm{SE}} = 4/4 = 1$ g.

> **Standard deviation and standard error are different things and are
> constantly confused.**
>
> * **$s$ (standard deviation)** describes how much *individual mice* vary. It
>   does not shrink as you collect more data: mice are as variable as they are.
> * **$\mathrm{SE}$ (standard error)** describes how much *your estimate* would
>   vary across repeat experiments. It shrinks as $\sqrt{n}$.
>
> Use SD to describe your sample. Use SE to say how precisely you know a
> quantity.

Here is the difference on one dataset. The same ten control and ten treated
values are drawn four ways: as raw points, and as bars with three different
error bars.

![SD, SE and CI error bars on the same data](docs/figures/glossary/sd_vs_se.png)

In the figure, the SD bars (panel 2) are $\sqrt{10} \approx 3.2$ times longer
than the SE bars (panel 3), and the 95% confidence interval (panel 4, §0.7) is
different again. **An unlabelled error bar could be any of the three**, which
is why a figure caption must always say which it is.

**The $\sqrt{n}$ is the tyranny of statistics.** To halve your uncertainty you
must *quadruple* your sample. To improve tenfold you need a hundred times the
data. This is why powerful studies are expensive, and why gains from better
design usually beat gains from more samples.

### Two theorems that make it work

**The [law of large numbers](glossary.md#law-of-large-numbers):** as $n$
grows, the sample mean settles on the population mean,

$$\bar{Y}_n \longrightarrow \mu \quad \text{as } n \to \infty \tag{0.30}$$

where $\bar{Y}_n$ is the mean of the first $n$ observations. It is the sample
version of the coin-flip figure in §0.4, and eq. (0.27) says how fast: the
spread around $\mu$ shrinks like $\sigma/\sqrt{n}$.

**The [central limit theorem](glossary.md#central-limit-theorem):** as $n$
grows, the *shape* of the sampling distribution of $\bar{Y}$ becomes
**normal**, whatever shape the original data had:

$$\frac{\bar{Y} - \mu}{\sigma / \sqrt{n}} \ \xrightarrow{\ d\ }\ \mathcal{N}(0, 1) \tag{0.31}$$

where $\xrightarrow{d}$ means "its distribution gets closer and closer to", and
$\mathcal{N}(0, 1)$ is the normal with mean 0 and SD 1. Averages of skewed,
lumpy, ugly data are still approximately bell-shaped. Below, the raw values are
strongly skewed, yet averages of 30 of them are nearly normal:

![The central limit theorem](docs/figures/glossary/clt.png)

This is why the normal distribution is everywhere in inference, and why methods
based on it work far more often than they have any right to. But how large $n$
must be depends on how skewed the data are: "n = 30 is enough" is folklore.

### Proving the surprising claim of §0.3

§0.3 claimed that precision depends on $n$ and hardly at all on the fraction
$n/N$ of the population sampled. When you sample without replacement from a
finite population of size $N$, eq. (0.28) gains one factor:

$$\mathrm{SE}(\bar{y}) = \frac{\sigma}{\sqrt{n}}\sqrt{\frac{N - n}{N - 1}} \tag{0.32}$$

where the square root is the *finite population correction*. For 1,000 people
from the United States ($N = 3.3 \times 10^8$) it is 0.999998; from Iceland
($N = 400{,}000$) it is 0.9988. Both standard errors are essentially
$\sigma/\sqrt{1000}$: $n$ is what matters.

![Precision depends on n, not n/N](docs/figures/stats/n_not_fraction.png)

### When the observations are not independent

Eq. (0.27) used one assumption: every covariance in eq. (0.15) is zero. If each
unit contributes $m$ correlated measurements (cells from one mouse), each pair
within a unit has correlation $\rho$ (Greek "rho", the
**[intraclass correlation](glossary.md#intraclass-correlation)**), and the
covariance terms no longer vanish:

$$\operatorname{Var}(\bar{Y}) = \frac{\sigma^2}{n m}\big[1 + (m - 1)\rho\big] \tag{0.33}$$

where $n$ is the number of units, $m$ the measurements per unit, and
$1 + (m - 1)\rho$ the **[design effect](glossary.md#design-effect)**. If you
ignore it and use $s/\sqrt{nm}$, your standard error is too small by the square
root of the design effect: with $m = 20$ cells per mouse and $\rho = 0.3$, too
small by a factor of $\sqrt{6.7} = 2.6$.

![How dependence inflates the standard error](docs/figures/stats/dependence_se.png)

You get an SE that is too small, a confidence interval that is too narrow, and a
p-value that is too small. Topic 1 develops this fully.

## 0.7 Confidence intervals

A single number is a poor answer. "The difference was 2.3 units" hides whether
the data could equally well support 0.1 or 5.0.

A **[confidence interval](glossary.md#confidence-interval)** is a range of
values consistent with your data. The standard form, once the central limit
theorem applies:

$$\text{estimate} \ \pm\ c \times \mathrm{SE} \tag{0.34}$$

where $\mathrm{SE}$ is the standard error of the estimate and $c$ is a
*critical value* chosen so that the interval has the coverage you want. For a
95% interval based on the normal distribution, $c = 1.96$, because 95% of a
normal distribution lies within 1.96 standard deviations of its centre (the
glossary's [z-score](glossary.md#standard-normal-and-z-score) entry shows the
picture):

$$\bar{y} \pm 1.96 \times \frac{s}{\sqrt{n}} \tag{0.35}$$

With small samples you use the $t$ distribution of eq. (0.24) instead, whose
critical value is slightly larger and widens the interval appropriately:

$$\bar{y} \pm t_{0.975,\, n - 1} \times \frac{s}{\sqrt{n}} \tag{0.36}$$

where $t_{0.975,\,n-1}$ is the value below which 97.5% of a $t_{n-1}$
distribution lies (2.131 for $n = 16$, 2.776 for $n = 5$), leaving 2.5% in each
tail.

**Worked example.** 16 measurements with $\bar{y} = 50.9$ and $s = 11.4$:
$\widehat{\mathrm{SE}} = 11.4/4 = 2.85$, and the 95% interval is
$50.9 \pm 2.131 \times 2.85 = (44.8,\ 57.0)$.

### What "95% confident" actually means

This is worth getting exactly right, because the natural reading is wrong. The
figure below runs the same experiment 50 times and draws the 50 intervals. The
true value is the dashed line:

![50 confidence intervals](docs/figures/glossary/confidence_interval.png)

> **Correct:** if you repeated the whole experiment many times and computed an
> interval each time, 95% of *those intervals* would contain the true value.

The **procedure** succeeds 95% of the time: in the figure about 47 or 48 of the
50 intervals cross the dashed line. Your particular interval either contains the
truth or does not: there is no probability left in it, because the truth is
fixed and your interval is fixed.

> **Incorrect:** "there is a 95% probability the true value lies in my
> interval."

This is a statement about the truth given the data, and as eq. (0.9) showed,
that is the reverse conditional. Getting a statement of that form requires
Bayesian methods and a prior (Topic 33), which give you a *credible* interval.
In practice people read confidence intervals the Bayesian way and are usually
not badly misled, but the distinction becomes real whenever the two disagree.

### How to read one

The **width** is the information content, and it is the part to read first.
By eq. (0.36) it is $2 \times t \times s/\sqrt{n}$: wide when the data are noisy
or $n$ is small.

* Narrow interval: precise estimate, regardless of where it sits.
* Wide interval: your data is consistent with many different answers.
* Interval excludes zero: "significant" at the matching level. But this is the
  *least* interesting thing about it.

Compare these two results, both "non-significant":

![Two non-significant results that mean different things](docs/figures/stats/ci_two_nonsig.png)

| Result | Reading |
|---|---|
| difference 0.1, CI (-0.2, 0.4) | genuinely no meaningful effect: you have *ruled out* anything large |
| difference 2.5, CI (-0.5, 5.5) | uninformative: a large effect is entirely consistent with this data |

Both have $p > 0.05$. They mean completely different things, and only the
interval tells you which you have. **This is the single strongest practical
argument for reporting intervals rather than p-values**, and it is why "no
significant difference" should never be written as "no difference".

## 0.8 p-values: what they are, the kinds, and how thresholds get chosen

### The logic

A hypothesis test is an argument by contradiction with the contradiction
softened into a probability.

1. Assume, for the sake of argument, that **nothing is going on**. This is the
   **[null hypothesis](glossary.md#null-and-alternative-hypothesis)** $H_0$:
   the treatment does nothing, the difference is zero, the gene is unchanged.
2. Summarise how far the data are from what $H_0$ predicts in one number, a
   **[test statistic](glossary.md#test-statistic)**.
3. Ask: *if $H_0$ were true*, how likely is a test statistic at least as
   extreme as the one you got? That probability is the **p-value**.

Most test statistics are "signal divided by noise":

$$T = \frac{\text{estimate} - \text{value under } H_0}{\mathrm{SE}(\text{estimate})} \tag{0.37}$$

where the numerator is how far the estimate is from what the null predicts (for
"no difference", the null value is 0) and the denominator is its standard error
from §0.6. A difference of 2 g with a standard error of 0.8 g gives $T = 2.5$:
the estimate is 2.5 standard errors away from zero. Eq. (0.24) is this with the
estimate a mean.

Formally, the **[p-value](glossary.md#p-value)** is

$$p = P\big(|T| \ge |t_{\text{obs}}| \ \big|\ H_0 \text{ true}\big) \tag{0.38}$$

where $T$ is the test statistic as a random variable (its value over
imaginary repeat experiments in which $H_0$ is true), $t_{\text{obs}}$ the value
you actually got, and the absolute values $|\cdot|$ count extremes in both
directions (a *two-sided* test). For $t_{\text{obs}} = 2.5$ and a normal null
distribution, $p = 0.012$: the red area below.

![A p-value is a tail area](docs/figures/glossary/p_value.png)

**Note what is on which side of that bar.** The p-value is the probability of
*the data* given the *hypothesis*. It is not the probability of the hypothesis
given the data. A p-value of 0.03 does **not** mean a 3% chance the effect is
not real (eq. (0.9), the disease-test example).

### What a p-value is not

* **Not** the probability the null hypothesis is true.
* **Not** the probability your result was a fluke.
* **Not** a measure of [effect size](glossary.md#effect-size). With 10,000
  samples, a biologically meaningless difference produces a tiny p-value,
  because the SE in eq. (0.37) is tiny. With 4 samples, a huge effect may not
  reach significance. *p tells you about evidence against a hypothesis, never
  about importance.*
* **Not** a statement about replication. $p = 0.04$ does not mean a repeat
  experiment has a 96% chance of working.

### The kinds of p-value

This is the part most introductions skip, and it is where practical confusion
concentrates.

**By how the tail is counted**

* **[Two-sided](glossary.md#one-sided-and-two-sided-tests)**: "different in
  either direction", eq. (0.38). The default, and the right choice almost
  always.
* **One-sided**: "larger", specifically: $p = P(T \ge t_{\text{obs}} \mid H_0)$.
  Half the two-sided p-value, and therefore easier to make significant, which
  is exactly why it is abused. Legitimate only when a difference in the other
  direction would be *acted on identically to no difference*, and only when
  declared before seeing the data. Switching to one-sided after a two-sided
  test gives $p = 0.06$ is a form of cheating with a name: **p-hacking**.

**By how the null distribution is obtained**

* **Parametric**: assumes a distributional form (normal, negative binomial) and
  reads the p-value off that curve. Fast and powerful when the assumption
  roughly holds. Examples: $t$-test, [ANOVA](glossary.md#anova), most [GLMs](glossary.md#generalised-linear-model). (Topic 7)
* **Exact**: enumerates every possible arrangement of the data. No
  distributional assumption at all, but only feasible for small samples or
  simple designs. Example: Fisher's exact test. (Topic 29)
* **[Permutation](glossary.md#permutation-test)**: shuffles the labels many
  times to build the null distribution empirically. Assumes only
  **exchangeability**: that under the null, the labels could equally well have
  been attached to any unit. Robust and widely applicable. *But you must
  shuffle within the structure of your design*: with batches or paired samples,
  free shuffling produces a null that is simply wrong (case study `C2`
  measures this). (Topic 7)
* **Rank-based**: replaces values by their ranks, then tests. Immune to
  [outliers](glossary.md#outlier) and to monotone transformations. Examples: Wilcoxon,
  [Mann-Whitney](glossary.md#mann-whitney-test). Answers a slightly different
  question than the $t$-test, which is a feature when your data is skewed and a
  trap when you wanted a mean difference. (Topic 7)
* **[Bootstrap](glossary.md#bootstrap)**: resamples your data with replacement
  to approximate the sampling distribution directly. Most natural for
  confidence intervals, and invaluable for statistics with no clean formula.
  (Topic 5)

**By what has been done to it afterwards**

* **Raw (nominal)**: as computed, for one test.
* **Adjusted / corrected**: modified to account for having done many tests.
  If $G$ tests are all truly null and each is run at threshold $\alpha$, then

  $$E[\text{number of false positives}] = G\alpha,\qquad \mathrm{FWER} = P(\text{at least one}) = 1 - (1 - \alpha)^{G} \tag{0.39}$$

  where the second formula assumes the tests are independent. With
  $G = 20{,}000$ genes and $\alpha = 0.05$ you expect 1,000 false positives if
  nothing is going on at all:

  ![Many tests, many false positives](docs/figures/stats/multiple_testing.png)

  Two philosophies for correcting it:
  * **[FWER](glossary.md#family-wise-error-rate)** (family-wise error rate;
    [Bonferroni](glossary.md#bonferroni-correction), Holm) controls the probability of *even one* false positive.
    Appropriate when a single false claim is costly. Very conservative with many
    tests.
  * **[FDR](glossary.md#false-discovery-rate)** (false discovery rate;
    [Benjamini-Hochberg](glossary.md#benjamini-hochberg)) controls the *expected proportion* of your discoveries
    that are false. The right default in genomics: you accept that 5% of your
    200-gene list is wrong in exchange for finding the list at all. Adjusted
    values are called **[q-values](glossary.md#q-value)**.
  * This is Topic 8, and it is unavoidable in any genome-scale analysis.

### Where does 0.05 come from?

**It was a convention, chosen by one person, for convenience.** Ronald Fisher
suggested in the 1920s that one-in-twenty was a reasonable line for deciding a
result deserved a second look. It was never a law of nature, and Fisher
explicitly treated it as a rule of thumb rather than a standard of proof.

It persists because it is a shared default, and shared defaults have real value:
they stop people from choosing a threshold after seeing the answer. But it has
no special claim to correctness, and the right threshold depends on what the two
kinds of error cost. Writing $\alpha$ for the
**[significance level](glossary.md#significance-level)** (the threshold) and
$\beta$ for the miss rate:

$$\alpha = P(\text{reject } H_0 \mid H_0 \text{ true}),\qquad \beta = P(\text{do not reject } H_0 \mid H_0 \text{ false}),\qquad \text{power} = 1 - \beta \tag{0.40}$$

* **[Type I error](glossary.md#type-i-error)**: a false positive. You claim an
  effect that is not there. The threshold $\alpha$ *is* your false positive
  rate.
* **[Type II error](glossary.md#type-ii-error)**: a false negative. You miss an
  effect that is there. Its probability is $\beta$, and $1 - \beta$ is the
  **[power](glossary.md#power)**.

The picture makes the trade-off visible: the grey curve is the test statistic's
distribution if nothing is going on, the blue one if the effect is real, and the
dashed line is the threshold. Moving the line right shrinks the red area
($\alpha$) and grows the orange one ($\beta$):

![Power and the two error rates](docs/figures/glossary/power.png)

Lowering $\alpha$ buys fewer false positives at the cost of more false
negatives. So the threshold should follow the consequences: a screening assay
where follow-up is cheap can tolerate $\alpha = 0.1$; a genome-wide association
study conventionally uses $5 \times 10^{-8}$, because it performs about a
million independent tests and a single false claim would be pursued expensively
for years (Topic 24). $5 \times 10^{-8}$ is simply $0.05 / 10^{6}$, the
Bonferroni correction for a million tests.

**The modern consensus**: the American Statistical Association's 2016 statement
and its 2019 follow-up hold that "statistically significant" should not be
treated as a conclusion at all. Report the estimate, the interval, and the
p-value; describe the evidence; do not let a threshold do your thinking. This
document follows that position throughout.

### The dangerous habits, named

* **p-hacking**: trying analyses until one gives $p < 0.05$: dropping outliers,
  adding covariates, switching tests, testing subgroups. Trying $k$ independent
  analyses and reporting the best inflates the false positive rate to
  $1 - (1 - \alpha)^k$ by eq. (0.39): 23% for $k = 5$.
* **HARKing**: Hypothesising After the Results are Known. Presenting a finding
  you discovered in the data as though you had predicted it.
* **Optional stopping**: peeking at the data and continuing to collect until
  significance appears. This reaches $p < 0.05$ eventually with probability 1,
  even when nothing is happening.
* **The threshold cliff**: treating $p = 0.049$ and $p = 0.051$ as different
  findings. They are the same finding.

The protection against all four is the same: **decide the analysis before
seeing the outcome**, and report everything you tried. Topics 8 and 34 make this
concrete, and module `34` shows what a pre-specified analysis plan looks like.

## 0.9 How statistics connects variables

Most real questions are not "what is the average?" but "does this relate to
that?": does the drug change the marker, does expression predict survival. The
first step is always to look: a **[scatter plot](glossary.md#scatter-plot)**
puts one dot per unit, and the **[correlation](glossary.md#correlation)**
$r = s_{xy}/(s_x s_y)$ summarises how close the dots come to a straight line,
where $s_{xy}$ is the sample covariance (eq. (0.16), computed on the data) and
$s_x$, $s_y$ the two standard deviations:

![Correlation](docs/figures/glossary/correlation.png)

The last panel is a warning: $r$ only measures *straight-line* association.

### The vocabulary of roles

A variable's *type* (§0.2) is a fact about how it was measured. Its **role** is
a decision you make about the question you are asking. The same column can be
an outcome in one analysis and a covariate in another.

* **[Outcome](glossary.md#outcome)** (dependent variable, response, $Y$):
  what you are trying to explain or predict. Expression level, survival time,
  response status.
* **[Predictor](glossary.md#predictor)** (independent variable, explanatory
  variable, feature, $X$): what you use to explain it. Treatment group, dose,
  age, genotype.
* **[Covariate](glossary.md#covariate)**: a predictor that is not the focus but
  is included anyway, usually to improve precision or to adjust for a
  difference between groups.

### Four roles that look identical in the data and are not

This is the most important idea in §0.9, and the reason Topic 32 exists.
Suppose you are studying whether a drug changes a marker.

![Confounder, mediator and collider](docs/figures/glossary/causal_roles.png)

**[Confounder](glossary.md#confounder)**: a variable that causes *both* the
predictor and the outcome. Sicker patients are more likely to be given the drug
*and* have worse markers. The crude drug-marker comparison mixes the drug's
effect with the fact that treated patients were sicker to begin with. How much
it mixes is a formula: if the true drug effect is $\beta_X$, severity $C$ moves
the marker by $\beta_C$ per unit, and each unit of severity raises the chance
or dose of the drug by $\gamma$ ("gamma"), the unadjusted slope is

$$\hat\beta_{X,\ \text{unadjusted}} \approx \beta_X + \beta_C\,\gamma \tag{0.41}$$

The second term is pure [bias](glossary.md#bias). It vanishes if severity does not affect the
marker ($\beta_C = 0$) or does not affect who gets the drug ($\gamma = 0$, which
is what randomisation guarantees). **You must adjust for confounders**, and
failing to do so is the classic reason observational studies mislead: case study
`C4` contains one that flips the sign of the answer.

![A confounder creates a false slope](docs/figures/stats/confounding_example.png)

**[Mediator](glossary.md#mediator)**: a variable on the causal path *from* the
predictor *to* the outcome. The drug works *by* changing an enzyme. If the drug
changes the enzyme by $\alpha_M$ per unit and the enzyme changes the marker by
$\beta_M$ per unit, the total effect splits into a direct part and a part that
flows through the mediator:

$$\text{total effect} = \underbrace{\beta_X}_{\text{direct}} + \underbrace{\alpha_M\,\beta_M}_{\text{through the mediator}} \tag{0.42}$$

Adjusting for the enzyme deletes the second term: part of the very effect you
are trying to measure. **Do not adjust for mediators** unless you specifically
want the direct effect.

**[Collider](glossary.md#collider)**: a variable caused by *both* the
predictor and the outcome (or by the predictor and something that causes the
outcome), such as toxicity caused by both the drug and frailty. Here is the
counter-intuitive part: adjusting for a collider, or selecting units on it,
**creates** a spurious association that was not there. Conditioning on a common
effect makes its causes appear related. **Adjusting for more variables is not
safer.** In `C4` this bias is large, and every statistical signal
(significance, $R^2$, residual variance) says to include the variable.

**Precision variable**: causes the outcome but not the predictor. Adjusting for
it does not change the estimate but reduces its noise (it shrinks the
residual variance, and so the SE). Free precision; include it.

> **Nothing in your data distinguishes these four.** A confounder and a collider
> can look statistically identical. The distinction comes from knowledge of how
> the data were generated (from biology and from the time order of events),
> which is why you draw the causal diagram *before* you fit anything, and why
> automatic variable selection is not a substitute for thinking.
>
> One reliable rule: **never adjust for anything measured after the
> treatment**, because it is a mediator or a collider or both.

### The one model behind almost everything

Nearly every method in this course is a variation on one line:

$$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \cdots + \beta_p X_p + \varepsilon \tag{0.43}$$

where $Y$ is the outcome, $X_1, \dots, X_p$ the $p$ predictors, $\beta_0$ the
baseline (the expected $Y$ when every $X$ is 0), $\beta_j$ the change in expected
$Y$ per unit change in $X_j$ with the other predictors held fixed, and
$\varepsilon$ the part of $Y$ the predictors do not explain.

In words: *the outcome equals a baseline, plus a contribution from each
predictor, plus what is left over.*

* $Y$ is the outcome and $X_1, \dots, X_p$ are the $p$ predictors.
* $\beta_0$ ("beta-nought") is the **intercept**: the expected outcome when all
  predictors are zero.
* $\beta_1$ is the **[coefficient](glossary.md#coefficient)** (or slope) of
  $X_1$: how much $Y$ changes on average per one-unit increase in $X_1$,
  **holding the other predictors fixed**. That last clause is what "adjusting
  for" means, and it is the whole of confounder control (it is how eq. (0.41)'s
  bias term is removed).
* $\varepsilon$ ("epsilon") is the **error** or
  **[residual](glossary.md#residual)**: everything the [model](glossary.md#model) does not explain,
  assumed to average zero.

Fitted to data, eq. (0.43) with one predictor is a straight line through a
scatter plot, and the residuals are the vertical gaps between each dot and the
line:

![A fitted line and its residuals](docs/figures/glossary/regression.png)

Once you can read eq. (0.43), a surprising amount of statistics becomes the
same thing wearing different clothes:

| Method | Is really eq. (0.43) with... |
|---|---|
| Two-sample $t$-test | one binary predictor |
| ANOVA | one categorical predictor |
| Multiple regression | several predictors |
| ANCOVA | a predictor of interest plus covariates |
| [Logistic regression](glossary.md#logistic-regression-and-odds-ratio) | a binary outcome, modelled on the log-odds scale |
| Poisson / negative binomial regression | a count outcome, modelled on the log scale |
| [Mixed model](glossary.md#mixed-model) | plus a term for each group, to handle non-independence |
| Cox regression | applied to the [hazard](glossary.md#hazard-and-hazard-ratio) of an event over time |

That is why Topic 11 calls the [linear model](glossary.md#linear-regression) "the core framework" and why it
repays more study than any individual test. Learning twenty tests is memorising.
Learning eq. (0.43) and its extensions is understanding.

### Association is not causation

A coefficient in eq. (0.43) is an **association**: when $X$ differs by one unit,
$Y$ tends to differ by $\beta$. Whether that reflects $X$ *causing* $Y$ depends
on the design, not on the arithmetic.

* **Randomised experiment**: you assigned $X$ yourself, so nothing can have
  caused both $X$ and $Y$: $\gamma = 0$ in eq. (0.41). Confounding is eliminated
  *by design*. This is why randomisation is worth more than any amount of
  statistical adjustment.
* **Observational study**: $X$ happened for reasons you did not control, and
  those reasons may also affect $Y$. You can adjust for confounders you measured
  and thought of. You cannot adjust for the ones you did not. Every causal claim
  from observational data rests on an assumption that is not checkable from the
  data (Topic 32).

## 0.10 A plain-English glossary

Each term below links to its full entry in [`glossary.md`](glossary.md), which
adds the formula, a worked example, a picture, and the code in both languages.

| Term | In one sentence | Formula |
|---|---|---|
| **[Population](glossary.md#population)** | Everything you want to conclude about. | $\mu$, eq. (0.4) |
| **[Sample](glossary.md#sample)** | What you actually measured. | $y_1, \dots, y_n$ |
| **[Unit](glossary.md#unit)** | The thing measured, and the thing that must be independent. | $i = 1, \dots, n$ |
| **[Parameter](glossary.md#parameter)** | A fixed unknown number describing the population ($\mu$, $\sigma$). | $\theta$ |
| **[Statistic / estimate](glossary.md#statistic)** | A number computed from your sample ($\bar{y}$, $s$). | $\hat\theta$ |
| **[Estimator](glossary.md#estimator)** | The recipe that produces the estimate. | $\hat\theta = g(Y_1, \dots, Y_n)$ |
| **[Mean](glossary.md#mean)** | The average. | eq. (0.1) |
| **[Median](glossary.md#median)** | The middle value; unaffected by extremes. | middle of the sorted values |
| **[Variance](glossary.md#variance)** | Average squared distance from the mean. | eqs. (0.11), (0.12) |
| **[Standard deviation (SD)](glossary.md#standard-deviation)** | Typical distance of an *observation* from the mean. | eq. (0.13) |
| **[Standard error (SE)](glossary.md#standard-error)** | Typical distance of an *estimate* from the truth; shrinks as $\sqrt{n}$. | eqs. (0.28), (0.29) |
| **[Distribution](glossary.md#distribution)** | Which values occur and how often. | eq. (0.17) |
| **[Normal distribution](glossary.md#normal-distribution)** | The bell curve; what averages look like (CLT). | eq. (0.18) |
| **[Overdispersion](glossary.md#overdispersion)** | More variability than the assumed model allows. | $\operatorname{Var}(Y) > E[Y]$ |
| **[Independence](glossary.md#independence-of-observations)** | Knowing one observation tells you nothing about another. | eq. (0.7); covariance 0 |
| **[Pseudoreplication](glossary.md#pseudoreplication)** | Counting non-independent measurements as independent. | eq. (0.33) |
| **[Sampling distribution](glossary.md#sampling-distribution)** | How an estimate would vary across repeat experiments. | eq. (0.27) |
| **[Confidence interval](glossary.md#confidence-interval)** | A range consistent with the data; the *procedure* covers the truth 95% of the time. | eqs. (0.34)-(0.36) |
| **[Null hypothesis](glossary.md#null-and-alternative-hypothesis)** | The assumption that nothing is going on. | $H_0$ |
| **[p-value](glossary.md#p-value)** | P(data this extreme \| nothing going on). Not P(nothing going on \| data). | eq. (0.38) |
| **[Type I error](glossary.md#type-i-error)** | False positive; its rate is $\alpha$. | eq. (0.40) |
| **[Type II error](glossary.md#type-ii-error)** | False negative; its rate is $\beta$. | eq. (0.40) |
| **[Power](glossary.md#power)** | $1-\beta$; the chance of detecting a real effect. | eq. (0.40) |
| **[Effect size](glossary.md#effect-size)** | How big the difference is: the thing a p-value does *not* tell you. | $d = (\bar y_B - \bar y_A)/s_p$ |
| **[FWER](glossary.md#family-wise-error-rate)** | Probability of *any* false positive across many tests. | eq. (0.39) |
| **[FDR](glossary.md#false-discovery-rate)** | Expected *proportion* of your discoveries that are false. | $E[V/\max(R,1)]$ |
| **[q-value](glossary.md#q-value)** | A p-value adjusted for [multiple testing](glossary.md#multiple-testing) under FDR. | Topic 8 |
| **[Outcome](glossary.md#outcome)** | What you are explaining ($Y$). | eq. (0.43) |
| **[Predictor](glossary.md#predictor) / [covariate](glossary.md#covariate)** | What you explain it with ($X$). | eq. (0.43) |
| **[Confounder](glossary.md#confounder)** | Causes both predictor and outcome: **adjust for it**. | eq. (0.41) |
| **[Mediator](glossary.md#mediator)** | Sits on the path from predictor to outcome: **do not adjust**. | eq. (0.42) |
| **[Collider](glossary.md#collider)** | Caused by both: **adjusting creates false associations**. | Topic 32 |
| **[Coefficient ($\beta$)](glossary.md#coefficient)** | Change in $Y$ per unit of $X$, holding others fixed. | eq. (0.43) |
| **[Residual](glossary.md#residual)** | What the model failed to explain. | $e_i = y_i - \hat y_i$ |
| **[Randomisation](glossary.md#randomisation)** | Assigning treatment by chance; eliminates confounding by design. | $\gamma = 0$ in eq. (0.41) |

## 0.11 Where to go next

You now have the vocabulary for the rest of this document.

| If you want to... | Read | Run |
|---|---|---|
| See these ideas in code | - | `statsPy/foundations/F1`-`F6` |
| Understand why $n$ is the hardest question | [Topic 1](#topic-1-statistical-thinking-for-biological-experiments) | `01_study_design_and_estimands` |
| Go deeper on probability | [Topic 4](#topic-4-probability-models-and-sampling-distributions) | `04_probability_and_sampling` |
| Go deeper on intervals | [Topic 5](#topic-5-estimation-effect-sizes-and-confidence-intervals) | `05_estimation_and_intervals` |
| Go deeper on p-values | [Topic 6](#topic-6-hypothesis-tests-and-p-values) | `06_hypothesis_tests_and_pvalues` |
| Handle thousands of tests | [Topic 8](#topic-8-multiple-testing-and-selective-inference) | `08_multiple_testing` |
| Master eq. (0.43) | [Topic 11](#topic-11-linear-regression-as-the-core-framework) | `11_linear_models` |
| Reason about causes | [Topic 32](#topic-32-causal-inference-for-observational-bioinformatics) | `32_causal_inference` |

A reasonable first pass: read this Part, run `F1`-`F6`, then read Topic 1 and
run its module. Topic 1 is where the beginner material and the professional
material meet, and it is the topic that matters most.

## 0.12 A little more maths: logs, slopes and matrices

**Notebook:** `foundations/F7_maths_and_one_gene`

Three more pieces of maths appear throughout Topics 4 to 46.

**Logs turn ratios into differences.**

$$\log(ab) = \log a + \log b, \qquad \log_2\frac{a}{b} = \log_2 a - \log_2 b, \qquad 2^{\log_2 x} = x. \tag{0.44}$$

where $a, b, x > 0$ and $\log_2$ counts doublings. A doubling is $+1$ and a
halving $-1$ on the $\log_2$ scale, which is why [fold changes](glossary.md#fold-change-and-log-fold-change) are reported
there.

**Slopes.** The derivative of $f$ at $x$ is the slope of the curve there:

$$f'(x) = \lim_{h \to 0}\frac{f(x + h) - f(x)}{h}. \tag{0.45}$$

where $h$ is a small step. At a maximum the slope is zero, so maximum
[likelihood](glossary.md#likelihood-and-maximum-likelihood) estimates (Topic 4) solve $\ell'(\theta) = 0$; for Poisson counts
$y_1, \dots, y_n$ this gives $\hat\lambda = \bar y$.

**Vectors and matrices.**

$$\mathbf a^\top\mathbf b = \sum_j a_j b_j, \qquad (\mathbf X\boldsymbol\beta)_i = \sum_j X_{ij}\beta_j. \tag{0.46}$$

where $\mathbf a$, $\mathbf b$ are vectors of the same length, $\mathbf X$ is a
matrix with one row per sample, and $\boldsymbol\beta$ a vector with one entry
per column of $\mathbf X$: one prediction per sample in a single product.

**Two groups as a linear model.**

$$\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon, \qquad \hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y. \tag{0.47}$$

where $\mathbf X$ has a column of 1s and a 0/1 column for the second group,
$\boldsymbol\varepsilon$ is the noise, and $\hat{\boldsymbol\beta}$ holds the
first group's mean and the difference in means: the two-sample [t-test](glossary.md#t-test) is
this model's test of the second coefficient (Topics 7 and 11).

# Part I: Foundations

## Topic 1: Statistical thinking for biological experiments

**Module:** `core/01_study_design_and_estimands`

### The question

Before any formula: *what number, defined on what population, would answer the
biological question if we could measure everyone?* That number is the
**[estimand](glossary.md#estimand)**. Everything else - [estimator](glossary.md#estimator), [standard error](glossary.md#standard-error), [p-value](glossary.md#p-value) - is
machinery for approximating it from a finite, noisy sample.

### Model

Let the population be a probability distribution $P$ over units. A study draws
$n$ units. For unit $i$ we observe an outcome $Y_i$, an exposure or treatment
$A_i \in \{0,1\}$, and [covariates](glossary.md#covariate) $\mathbf{Z}_i$.

Under the **potential-outcomes** notation, $Y_i(1)$ and $Y_i(0)$ are the
outcomes unit $i$ *would* show under treatment and control. Only one is ever
observed - the **fundamental problem of causal inference**:

$$Y_i = A_i Y_i(1) + (1 - A_i) Y_i(0). \tag{1.1}$$

where $Y_i$ is what we actually record for unit $i$. When $A_i = 1$ the
formula keeps $Y_i(1)$ and drops $Y_i(0)$; when $A_i = 0$ it does the opposite.
The other potential outcome, the *counterfactual*, is never seen, so a single
unit's treatment effect $Y_i(1) - Y_i(0)$ can never be computed directly.

### Key equations

**Average treatment effect (ATE).** The canonical experimental estimand:

$$\tau = \mathbb{E}\big[Y(1) - Y(0)\big]. \tag{1.2}$$

where $\tau$ (tau) is the average treatment effect, $Y(1)$ and $Y(0)$ are the
two potential outcomes of a unit, $Y(1) - Y(0)$ is that unit's own treatment
effect (never observable, by (1.1)), and $\mathbb{E}[\cdot]$ averages it over the
whole population $P$.

[Randomisation](glossary.md#randomisation) makes $A \perp\!\!\!\perp \big(Y(1), Y(0)\big)$, which turns the
unobservable $(1.2)$ into an observable [contrast](glossary.md#contrast) of group means:

$$\tau = \mathbb{E}[Y \mid A=1] - \mathbb{E}[Y \mid A=0]. \tag{1.3}$$

where $\mathbb{E}[Y \mid A=1]$ is read "the average observed outcome among
units that received treatment", and $A \perp\!\!\!\perp B$ means "$A$ is
independent of $B$": under randomisation, which units get treated carries no
information about their potential outcomes.

This one line is why randomisation matters. Without it, $(1.3)$ estimates an
*association*, and the gap between $(1.2)$ and $(1.3)$ is [confounding](glossary.md#confounder) [bias](glossary.md#bias).

**[Variance](glossary.md#variance) components and the unit of inference.** Suppose unit $i$ (a donor)
has true value $\mu_i$, and we take $m$ technical measurements $Y_{ij}$ of it:

$$Y_{ij} = \mu + b_i + e_{ij}, \qquad
b_i \sim (0, \sigma_b^2), \quad e_{ij} \sim (0, \sigma_e^2), \tag{1.4}$$

with $b_i$ (biological) and $e_{ij}$ (technical) independent. The mean of all
$nm$ observations, $\bar{Y}_{\cdot\cdot}$, has variance

$$\operatorname{Var}(\bar{Y}_{\cdot\cdot})
= \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}. \tag{1.5}$$

**Read equation (1.5) carefully - it is the most consequential formula in this
entire document.** The biological variance term $\sigma_b^2/n$ is divided by
$n$, the number of *donors*, and is completely unaffected by $m$. As
$m \to \infty$ the second term vanishes but the first does not:

$$\lim_{m\to\infty}\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n}. \tag{1.6}$$

Sequencing one donor a million times, or profiling 50,000 cells from three
mice, buys you precision about *those three mice* and nothing about the
population of mice. [Pseudoreplication](glossary.md#pseudoreplication) is the error of putting $nm$ where
equation (1.5) demands $n$; the standard error is then too small by a factor of
roughly $\sqrt{1 + (m-1)\rho}$, where

$$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2} \tag{1.7}$$

is the **[intraclass correlation](glossary.md#intraclass-correlation) (ICC)**. The quantity

$$\mathrm{DE} = 1 + (m-1)\rho \tag{1.8}$$

is the **[design effect](glossary.md#design-effect)**: the factor by which clustering inflates the true
variance relative to the naive independent-sample formula. With $m = 500$ cells
per donor and a modest $\rho = 0.05$, $\mathrm{DE} \approx 25.95$, so naive
cell-level standard errors are about $\sqrt{25.95} \approx 5.1$ times too
small. That single number explains most false discoveries in early single-cell
differential-expression literature.[^sc1][^sc2]

![Design effect](docs/figures/topics/t01_design_effect.png)

*Left: how many times too small a naive standard error is, as cells per donor grow, for three ICCs. Right: the true variance of the mean (blue) levels off at $\sigma_b^2/n$ while the naive formula (red) keeps falling: the gap is pseudoreplication.*

**Effective sample size.** Clustering reduces $nm$ observations to

$$n_{\text{eff}} = \frac{nm}{1 + (m-1)\rho}. \tag{1.9}$$

With $n = 3$ donors, $m = 500$ cells, $\rho = 0.05$: $n_{\text{eff}} \approx 57.8$
- not 1500. And note it can never usefully exceed $n/\rho$.

### Assumptions

| Assumption | Meaning | What breaks it |
|---|---|---|
| SUTVA | One unit's treatment does not affect another's outcome | Shared media, cross-contamination, co-housed animals |
| Exchangeability | Treated and control units comparable before treatment | Non-random allocation, batch-confounded groups |
| Positivity | $0 < \Pr(A=1 \mid \mathbf{Z}) < 1$ | A covariate stratum in which everyone got treatment |
| Consistency | The observed $Y$ equals $Y(a)$ for the received $a$ | Ill-defined or heterogeneous "treatment" |

### Diagnostics

- Draw the data-generating hierarchy as a tree before writing code. Count the
  branch points, not the leaves; $n$ lives at the highest randomised level.
- Tabulate design factors against batch. If `table(condition, batch)` is
  block-diagonal, the effect is **unidentifiable**, and no software can fix it.
- Estimate the ICC from pilot data and compute (1.8) before trusting any
  cell-level or read-level p-value.

### Decision rules

1. Write the estimand as an equation before opening the data.
2. $n$ = the number of units that were independently randomised or independently
   sampled from the population of interest. Cells, reads, wells and technical
   replicates are *measurements of* units, not units.
3. If a factor was used to block or pair, it must appear in the model. Pairing
   that is designed in but analysed out throws away the precision you paid for.
4. Confounded designs are a design failure, not an analysis problem.

## Topic 2: Data structures and measurement scales

**Module:** `core/02_data_structures_and_scales`

### The question

Two matrices of the same shape can require entirely different [likelihoods](glossary.md#likelihood-and-maximum-likelihood). What
does a *number* in this assay physically represent, and what constraints does
that impose?

### Key equations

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
| Read counts | $\{0,1,2,\dots\}$ | [Poisson](glossary.md#poisson-distribution) / [negative binomial](glossary.md#negative-binomial-distribution) |
| Counts out of a known total | $\{0,\dots,N\}$ | [Binomial](glossary.md#binomial-distribution) / [beta-binomial](glossary.md#beta-binomial-distribution) |
| Log intensity | $\mathbb{R}$ | Normal |
| Methylation beta | $[0,1]$ | Beta, or logit-transformed normal |
| Relative abundance | Simplex $\mathcal{S}^{D-1}$ | Log-ratio / Dirichlet-multinomial |
| Time to event | $[0,\infty)$ with censoring | Survival / [hazard](glossary.md#hazard-and-hazard-ratio) model |
| Pathology grade | Ordered categories | Ordinal (proportional odds) |

**The three standard transformations, and exactly what they do.**

*Log with pseudocount* stabilises multiplicative noise:

$$y \mapsto \log_2(y + c). \tag{2.2}$$

where $y$ is a raw value (a count or intensity), $c > 0$ the *pseudocount*
added so that zeros have a logarithm, and $\mapsto$ "is transformed into".

The pseudocount $c$ is not cosmetic. For counts with mean $\mu$ and
negative-binomial [variance](glossary.md#variance) $\mu + \phi\mu^2$, the delta method gives

$$\operatorname{Var}\!\big(\log_2(Y+c)\big) \approx
\frac{1}{(\ln 2)^2}\cdot\frac{\mu + \phi\mu^2}{(\mu+c)^2}, \tag{2.3}$$

which for large $\mu$ tends to $\phi/(\ln 2)^2$ - constant, which is the point
- but for small $\mu$ is dominated by $c$. Small $c$ inflates the variance of
low-count features; that is why filtering low counts and choosing $c$ are the
same decision.

*Logit ([M-value](glossary.md#beta-value-and-m-value))* maps a bounded proportion to the whole real line:

$$M = \log_2\!\left(\frac{\beta}{1-\beta}\right), \qquad \beta\in(0,1). \tag{2.4}$$

where $\beta$ is the methylation *beta value* at one [CpG](glossary.md#cpg) (methylated signal
divided by total signal, a fraction between 0 and 1), $\beta/(1-\beta)$ the odds
that a copy is methylated, and $M$ the log2 of that odds. $M = 0$ means 50%
methylated; $M = 1$ means twice as many methylated as unmethylated copies
($\beta = 2/3$); $\beta = 0.99$ gives $M = 6.6$.

Methylation beta values are [heteroscedastic](glossary.md#heteroscedasticity) - variance is compressed near 0 and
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

![Three transformations](docs/figures/topics/t02_scales.png)

*Left: the pseudocount $c$ decides how far zeros are pushed below the ones. Middle: arcsinh is straight near zero (and accepts negative intensities) but bends into a log for large values; the cofactor sets where. Right: M-values stretch beta values near 0 and 1.*

The cofactor $c$ sets the width of the linear region: $c = 5$ is conventional
for mass cytometry, $c = 150$ for fluorescence flow. Unlike $\log$, (2.5) is
defined for the negative values that compensation produces.

**[Compositional](glossary.md#compositional-data) closure.** If only relative abundance is observed, the data live
on the simplex

$$\mathcal{S}^{D-1} = \Big\{ (x_1,\dots,x_D) : x_d > 0, \ \sum_{d=1}^{D} x_d = 1 \Big\}. \tag{2.6}$$

where $D$ is the number of parts (taxa, cell types), $x_d$ the share of
part $d$, and $\mathcal{S}^{D-1}$ the *simplex*, the set of all positive
share vectors that add up to 1. It has only $D - 1$ free dimensions: the last
share is fixed by the others.

The constraint in (2.6) has a hard consequence: the [covariance](glossary.md#covariance) of any closed
composition satisfies

$$\sum_{d=1}^{D}\operatorname{Cov}(x_c, x_d) = 0 \quad\text{for every } c, \tag{2.7}$$

so at least one covariance with every component must be negative. **Negative
[correlations](glossary.md#correlation) between taxa are guaranteed by arithmetic, not by ecology.** This
is developed in Topic 26.

### Decision rules

1. Ask what the number counts or measures before choosing a test.
2. Keep counts as counts for inference; use transformed values for
   visualisation, distances, and [PCA](glossary.md#principal-component-analysis).
3. Model on the scale where the variance is stable; report on the scale a
   biologist can interpret. These need not be the same (beta vs M is the
   canonical example).
4. Verify (2.1) programmatically at the top of every script. Assert, do not assume.

## Topic 3: Exploratory data analysis

**Module:** `core/03_exploratory_data_analysis`

### The question

Does the data match what the assay was supposed to produce - and is any
structure I see technical rather than biological?

### Key equations

**Order statistics and [quantiles](glossary.md#quantile).** Sort the sample to get
$y_{(1)} \le \dots \le y_{(n)}$. The empirical CDF is

$$\hat{F}_n(t) = \frac{1}{n}\sum_{i=1}^{n}\mathbb{1}\{y_i \le t\}, \tag{3.1}$$

and the quantile function is its generalised inverse
$\hat{F}_n^{-1}(q) = \inf\{t : \hat{F}_n(t) \ge q\}$. The Dvoretzky-Kiefer-Wolfowitz
inequality bounds how far $\hat F_n$ can stray from the truth:

$$\Pr\Big(\sup_t |\hat{F}_n(t) - F(t)| > \epsilon\Big) \le 2e^{-2n\epsilon^2}. \tag{3.2}$$

where $\hat F_n(t)$ is the empirical cdf (the fraction of the $n$ observations
at or below $t$), $F(t)$ the true cdf, $\sup_t$ "the largest gap over all
values $t$", and $\epsilon$ (epsilon) any tolerance you choose. With $n = 6$ and
$\epsilon = 0.3$ the bound is $2e^{-2 \cdot 6 \cdot 0.09} = 2e^{-1.08} \approx 0.68$:
the ECDF may be off by 0.3 somewhere with probability up to 68%.

Equation (3.2) is why an ECDF plot from $n = 6$ tells you very little about
distributional shape, and why "the data look non-normal" is a weak basis for
switching tests in small samples.

**Robust spread.** The median absolute deviation,

$$\mathrm{MAD} = \operatorname{median}_i\big(|y_i - \operatorname{median}(y)|\big), \tag{3.3}$$

is rescaled by $1.4826$ to be a consistent [estimator](glossary.md#estimator) of $\sigma$ under
normality, because $\Phi^{-1}(0.75) \approx 0.6745$ and $1/0.6745 \approx 1.4826$:

$$\hat\sigma_{\mathrm{MAD}} = 1.4826 \times \mathrm{MAD}. \tag{3.4}$$

MAD has a breakdown point of 50% (half the data can be arbitrarily corrupted
before it fails) versus 0% for the [standard deviation](glossary.md#standard-deviation). This is why MAD-based
[outlier](glossary.md#outlier) thresholds are the scverse-recommended default for single-cell QC:

$$\text{flag cell } i \ \text{if} \ |y_i - \operatorname{median}(y)| > k \cdot \hat\sigma_{\mathrm{MAD}}, \quad k \in \{3,5\}. \tag{3.5}$$

where $y_i$ is the QC metric of cell $i$ (for example log total counts),
$\operatorname{median}(y)$ its median over all cells, $\hat\sigma_{\mathrm{MAD}}$
the rescaled median absolute deviation (3.3), and $k$ the number of robust SDs a
cell may deviate before it is flagged.

**The mean-variance relationship is the assay's fingerprint.** For each feature
$g$ compute $(\bar{y}_g, s_g^2)$ and plot. Then:

$$s_g^2 \approx \bar{y}_g \ \Rightarrow \text{Poisson}; \qquad
s_g^2 \approx \bar{y}_g + \phi \bar{y}_g^2 \ \Rightarrow \text{negative binomial}; \qquad
s_g^2 \approx \text{const} \ \Rightarrow \text{Gaussian-ready}. \tag{3.6}$$

![Mean-variance fingerprint and robust spread](docs/figures/topics/t03_mean_variance.png)

*Left: each dot is one simulated gene; real counts follow the [NB](glossary.md#negative-binomial-distribution) curve, far above the [Poisson](glossary.md#poisson-distribution) line. Right: replacing a growing share of 50 values by an outlier: the SD explodes at the first bad value, the MAD holds until almost half the data are bad.*

Fitting a curve to (3.6) and reading off $\phi$ is exactly what `edgeR` and
`DESeq2` do internally, and what `voom` converts into precision weights.

**[Skewness](glossary.md#skewness) and kurtosis.** With $m_k = n^{-1}\sum_i (y_i - \bar y)^k$:

$$g_1 = \frac{m_3}{m_2^{3/2}}, \qquad g_2 = \frac{m_4}{m_2^{2}} - 3. \tag{3.7}$$

Under normality $\operatorname{Var}(g_1) \approx 6/n$, so with $n = 10$ the
[standard error](glossary.md#standard-error) of skewness is about $0.77$ - a sample skewness of 1.0 is
entirely unremarkable noise. Do not "test for normality and then choose a test";
the test has no [power](glossary.md#power) when you need it and excessive power when you do not.

**Kernel density estimate.** A [histogram](glossary.md#histogram) depends on where the bins start; a
kernel density estimate does not. Put a small bell (the kernel $K$, usually
the [standard normal](glossary.md#standard-normal-and-z-score) density) on every data point and add them up:

$$\hat f(t) = \frac{1}{nh}\sum_{i=1}^{n} K\!\left(\frac{t - y_i}{h}\right), \qquad h = 0.9\,\min\!\left(s, \frac{\mathrm{IQR}}{1.34}\right) n^{-1/5} \tag{3.8}$$

where $\hat f(t)$ is the estimated density at $t$, $y_i$ the $n$ data points,
$h$ the bandwidth (the width of each bell), $s$ the sample SD and [IQR](glossary.md#range-and-interquartile-range) the
interquartile range. The second formula is Silverman's rule of thumb. A small
$h$ turns noise into peaks; a large $h$ smooths real peaks away. Violin,
raincloud and ridgeline plots are kernel density estimates drawn in different
ways; always show the points or state $h$.

**Outlier and distribution tests used in QC.** Grubbs' test for the single
most extreme value of a sample assumed normal:

$$G = \frac{\max_i |y_i - \bar y|}{s}, \qquad G_{\text{crit}} = \frac{n - 1}{\sqrt n}\sqrt{\frac{t^2}{n - 2 + t^2}}, \quad t = t_{\alpha/(2n),\, n-2}. \tag{3.9}$$

where $\bar y$ and $s$ are the sample mean and SD and $t_{\alpha/(2n), n-2}$ the
upper $\alpha/(2n)$ quantile of a [t distribution](glossary.md#t-distribution) with $n-2$ degrees of
freedom. On skewed data it flags real values; repeated removal compounds this.

The two-sample Kolmogorov-Smirnov statistic is the largest vertical gap
between two ECDFs (3.1):

$$D = \sup_y \big|\hat F_1(y) - \hat F_2(y)\big|. \tag{3.10}$$

where $\hat F_1$ and $\hat F_2$ are the ECDFs of the two samples; it responds
to any difference in location, spread or shape.

A robust distance of sample $i$ from the centre of a PCA plot, over $K$
components with scores $u_{ik}$:

$$z_i = \sqrt{\sum_{k=1}^{K}\left(\frac{u_{ik} - \operatorname{median}_j u_{jk}}{\operatorname{MAD}_k}\right)^2}. \tag{3.11}$$

where $\operatorname{MAD}_k$ is the scaled median absolute deviation (3.4) of
component $k$. Large $z_i$ marks a sample to inspect, not to drop.

### Diagnostics worth running every time

| Plot | Detects |
|---|---|
| [Library size](glossary.md#library-size) / total intensity per sample | Failed or outlier libraries |
| Features detected vs library size | Depth-driven detection [bias](glossary.md#bias) |
| Mean-variance scatter (log-log) | The correct [likelihood](glossary.md#likelihood-and-maximum-likelihood) family (3.6) |
| Sample-sample [correlation](glossary.md#correlation) heatmap | Swaps, batches, outlier specimens |
| [PCA](glossary.md#principal-component-analysis) coloured by every metadata column | Which technical factor dominates |
| Missingness vs mean abundance | MNAR/left-censoring (Topic 15, 25) |
| Per-batch [boxplots](glossary.md#box-plot) of a QC metric | Acquisition drift |

### Decision rules

1. Explore to diagnose data quality and choose a *likelihood*, not to choose a
   *hypothesis*. Choosing the hypothesis after seeing the outcome is HARKing and
   invalidates the [p-value](glossary.md#p-value) you later report.
2. Never delete an outlier without a documented, outcome-independent reason.
   Prefer robust methods or a reported sensitivity analysis (Topic 34).
3. Any preprocessing step that uses the outcome - filtering by group means,
   outcome-aware [normalisation](glossary.md#normalisation) - must be either abandoned or moved inside the
   resampling loop (Topic 31).

## Topic 4: Probability models and sampling distributions

**Module:** `core/04_probability_and_sampling`

### The question

Where does a [standard error](glossary.md#standard-error) come from? Every reported uncertainty is a
consequence of an assumed data-generating process; name it.

### Key equations

**[Expectation](glossary.md#expected-value) and [variance](glossary.md#variance) rules.** For constants $a, b$ and random $X, Y$:

$$\mathbb{E}[aX + bY] = a\mathbb{E}[X] + b\mathbb{E}[Y], \tag{4.1}$$

$$\operatorname{Var}(aX + bY) = a^2\operatorname{Var}(X) + b^2\operatorname{Var}(Y) + 2ab\operatorname{Cov}(X,Y). \tag{4.2}$$

where $X$ and $Y$ are [random variables](glossary.md#random-variable), $a$ and $b$ fixed numbers, $\mathbb{E}$
the expected value, and $\operatorname{Cov}(X,Y)$ their [covariance](glossary.md#covariance) (10.1). (4.1)
says averages pass through sums; (4.2) that variances do not, unless the
covariance is 0.

Equation (4.2) is the reason paired designs are powerful: for a difference
$D = Y_{\text{post}} - Y_{\text{pre}}$ with [correlation](glossary.md#correlation) $r$ between the members
of a pair,

$$\operatorname{Var}(D) = \sigma^2_{\text{post}} + \sigma^2_{\text{pre}} - 2r\,\sigma_{\text{post}}\sigma_{\text{pre}}
\;\xrightarrow{\ \sigma_{\text{pre}}=\sigma_{\text{post}}=\sigma\ }\; 2\sigma^2(1-r). \tag{4.3}$$

With $r = 0.8$, pairing cuts the variance of the estimated effect by a factor of
5 relative to an unpaired comparison of the same $2n$ measurements.

**The law of total variance** decomposes hierarchy:

$$\operatorname{Var}(Y) = \underbrace{\mathbb{E}\big[\operatorname{Var}(Y \mid Z)\big]}_{\text{within-group}}
+ \underbrace{\operatorname{Var}\big(\mathbb{E}[Y \mid Z]\big)}_{\text{between-group}}. \tag{4.4}$$

where $Z$ is the grouping variable (for example which donor a cell came from),
$\operatorname{Var}(Y \mid Z)$ the variance of $Y$ inside one group, its average
$\mathbb{E}[\operatorname{Var}(Y \mid Z)]$ the typical within-group spread, and
$\mathbb{E}[Y \mid Z]$ the group mean, whose variance across groups is the
between-group spread. It is (0.22) with the rate $\Lambda$ replaced by any
grouping $Z$.

This is the formal statement behind (1.4)-(1.5) and behind every variance
component in a [mixed model](glossary.md#mixed-model).

**[Central limit theorem](glossary.md#central-limit-theorem).** For i.i.d. $Y_i$ with mean $\mu$ and finite variance
$\sigma^2$,

$$\sqrt{n}\,\frac{\bar{Y}_n - \mu}{\sigma} \stackrel{d}{\to} \mathcal{N}(0,1). \tag{4.5}$$

The CLT is a statement about the *[sampling distribution](glossary.md#sampling-distribution) of the mean*, not about
the data. Normality of [residuals](glossary.md#residual) is never required for the validity of a
large-sample t-interval; it is required for exactness in small samples.
The Berry-Esseen theorem quantifies the approximation error:

$$\sup_t \Big| \Pr\Big(\tfrac{\sqrt{n}(\bar Y_n - \mu)}{\sigma} \le t\Big) - \Phi(t)\Big|
\le \frac{C\,\mathbb{E}|Y - \mu|^3}{\sigma^3\sqrt{n}}, \quad C < 0.4748. \tag{4.6}$$

where $\bar Y_n$ is the mean of $n$ observations,
$\sqrt n(\bar Y_n - \mu)/\sigma$ its [z-score](glossary.md#standard-normal-and-z-score), $\Phi(t)$ the standard normal cdf at
$t$, $\sup_t$ the largest gap over all $t$, $\mathbb{E}|Y-\mu|^3$ the third
absolute central moment (large when the distribution is [skewed](glossary.md#skewness) or has heavy
tails), and $C$ a universal constant proven to be below 0.4748. The left side
is how far the true distribution of the z-score is from the normal curve.

Convergence is $O(n^{-1/2})$ and degrades with skewness - which is precisely
the situation for low-count genes, cytokine concentrations, and rare taxa.

**The key discrete distributions.**

*[Poisson](glossary.md#poisson-distribution)*, the model for counts with no extra variability:

$$\Pr(Y = y) = \frac{\lambda^y e^{-\lambda}}{y!}, \quad
\mathbb{E}[Y] = \operatorname{Var}(Y) = \lambda. \tag{4.7}$$

where $y = 0, 1, 2, \dots$ is a count, $\lambda$ (lambda) the expected count,
and $y! = y(y-1)\cdots 1$ with $0! = 1$. This is (0.20) again.

*[Negative binomial](glossary.md#negative-binomial-distribution)* as a gamma-Poisson mixture. If $Y \mid \Lambda \sim \text{Poisson}(\Lambda)$
and $\Lambda \sim \text{Gamma}(\text{shape}=1/\phi, \text{scale}=\mu\phi)$, then
marginally

$$\Pr(Y=y) = \frac{\Gamma(y + 1/\phi)}{\Gamma(1/\phi)\, y!}
\left(\frac{1}{1+\mu\phi}\right)^{1/\phi}\!\left(\frac{\mu\phi}{1+\mu\phi}\right)^{y}, \tag{4.8}$$

where $\Lambda$ is one sample's unobserved true rate, $\Gamma(\cdot)$ the gamma
function ($\Gamma(k+1) = k!$), $\mu$ the mean count, and $\phi$ (phi) the
[dispersion](glossary.md#dispersion). Writing $r = 1/\phi$ turns (4.8) into (0.21).

The negative binomial has the mean-variance relationship that defines all of count-based omics:

$$\mathbb{E}[Y] = \mu, \qquad \operatorname{Var}(Y) = \mu + \phi\mu^2. \tag{4.9}$$

where $\mu$ is the mean count and $\phi$ the dispersion: the variance is the
Poisson part $\mu$ plus the biological part $\phi\mu^2$.

![Gamma-Poisson mixture](docs/figures/topics/t04_gamma_poisson.png)

*The negative binomial built in two steps: every mouse gets its own rate (left), then reads are counted from that rate (right). The total variance is the Poisson part plus the between-mouse part, $10 + 50 = 60$.*

Deriving (4.9) from (4.4) takes one line and is worth doing once:
$\operatorname{Var}(Y) = \mathbb{E}[\operatorname{Var}(Y\mid\Lambda)] + \operatorname{Var}(\mathbb{E}[Y\mid\Lambda])
= \mathbb{E}[\Lambda] + \operatorname{Var}(\Lambda) = \mu + \phi\mu^2$.
The parameter $\phi$ (the **dispersion**; `edgeR` reports $\sqrt{\phi}$ as the
biological [coefficient of variation](glossary.md#coefficient-of-variation)) captures donor-to-donor variability that
Poisson sampling cannot produce. Technical resequencing of one library is
Poisson; biological replicates are not.

*[Binomial](glossary.md#binomial-distribution) and [beta-binomial](glossary.md#beta-binomial-distribution).* For $y$ successes in $N$ trials with probability
$\pi$: $\operatorname{Var}(Y) = N\pi(1-\pi)$. Allowing $\pi \sim \text{Beta}(a,b)$
gives [overdispersion](glossary.md#overdispersion) with $\operatorname{Var}(Y) = N\pi(1-\pi)\big(1 + (N-1)\rho\big)$,
the same design-effect structure as (1.8). Bisulfite-sequencing methylation
counts and "positive cells out of total cells" both need this.

**[Likelihood](glossary.md#likelihood-and-maximum-likelihood), score, information.** With log-likelihood $\ell(\theta)$:

$$U(\theta) = \frac{\partial \ell}{\partial\theta}, \qquad
\mathcal{I}(\theta) = -\mathbb{E}\!\left[\frac{\partial^2 \ell}{\partial\theta^2}\right], \tag{4.10}$$

and under regularity the MLE satisfies

$$\sqrt{n}(\hat\theta - \theta) \stackrel{d}{\to} \mathcal{N}\big(0, \mathcal{I}_1(\theta)^{-1}\big),
\qquad \widehat{\operatorname{Var}}(\hat\theta) \approx \mathcal{I}(\hat\theta)^{-1}. \tag{4.11}$$

where $\theta$ is the parameter, $\ell(\theta) = \log L(\theta)$ the
log-likelihood, $U(\theta)$ the *score* (the slope of $\ell$; zero at the MLE
$\hat\theta$), $\mathcal{I}(\theta)$ the *Fisher information* (the expected
curvature of $\ell$; a sharply peaked likelihood has large information and a
small SE), $\mathcal{I}_1$ the information in one observation (so
$\mathcal{I} = n\,\mathcal{I}_1$ for i.i.d. data), and $\stackrel{d}{\to}$
"has a distribution that approaches". Example: for a Poisson mean,
$\mathcal{I}_1(\lambda) = 1/\lambda$, so $\widehat{\operatorname{Var}}(\hat\lambda) = \hat\lambda/n$.

Every Wald standard error printed by `glm`, `lm`, `coxph`, `DESeq2` and
`statsmodels` is (4.11) evaluated at the estimate. The **Cramér-Rao bound**
says no unbiased [estimator](glossary.md#estimator) can beat $\mathcal{I}(\theta)^{-1}$.

**[Monte Carlo](glossary.md#monte-carlo-simulation) and [permutation](glossary.md#permutation-test).** If $T$ is a statistic and $\pi$ ranges over a
group of label permutations under which the null makes the data exchangeable,
the exact [p-value](glossary.md#p-value) from $B$ random permutations is

$$\hat{p} = \frac{1 + \sum_{b=1}^{B}\mathbb{1}\{T(\pi_b(\mathbf{y})) \ge T_{\text{obs}}\}}{B + 1}. \tag{4.12}$$

The $+1$ in both numerator and denominator is not a fudge: it includes the
observed labelling in the reference set and is what makes $\hat p$ a valid
p-value ($\Pr(\hat p \le \alpha) \le \alpha$) for finite $B$. Omitting it can
produce $\hat p = 0$, which is never a valid p-value. The minimum attainable
p-value is $1/(B+1)$ - so $B \ge 999$ if you want to reach $0.001$.

### Decision rules

1. Name the distribution and the source of randomness before computing a
   standard error.
2. Check overdispersion: if $s^2 \gg \bar y$ for counts, Poisson inference will
   be anticonservative - often dramatically.
3. Prefer permutation when the design justifies exchangeability and $n$ is too
   small for (4.5); prefer likelihood when a parametric mean-variance model is
   credible and $G$ is large enough to borrow strength (Topic 33).

# Part II: Inference

## Topic 5: Estimation, effect sizes, and confidence intervals

**Module:** `core/05_estimation_and_intervals`

### The question

How large is the effect, in units a biologist can act on, and how precisely do
we know it? Contemporary statistical guidance is explicit that estimation, not
dichotomised testing, is the primary task.[^asa1][^asa2][^asa3]

### Key equations

**The bias-variance decomposition** of an [estimator](glossary.md#estimator)'s [mean squared error](glossary.md#mean-squared-error):

$$\mathrm{MSE}(\hat\theta) = \mathbb{E}\big[(\hat\theta - \theta)^2\big]
= \underbrace{\big(\mathbb{E}[\hat\theta] - \theta\big)^2}_{\text{bias}^2}
+ \underbrace{\operatorname{Var}(\hat\theta)}_{\text{variance}}. \tag{5.1}$$

where $\hat\theta$ is an estimator of $\theta$, $\mathrm{MSE}$ its mean squared
error (the average squared distance from the truth over repeated experiments),
$\mathbb{E}[\hat\theta] - \theta$ its *bias* (how far off it is on average), and
$\operatorname{Var}(\hat\theta)$ its variance (how much it scatters).

Equation (5.1) licenses every [shrinkage](glossary.md#shrinkage-and-empirical-bayes) method in omics: `limma`'s moderated
[variances](glossary.md#variance), `DESeq2`'s `lfcShrink`, [ridge regression](glossary.md#lasso-and-ridge-regression) and empirical-Bayes
[dispersion](glossary.md#dispersion) estimation all accept a little [bias](glossary.md#bias) to remove a lot of variance, and
by (5.1) that is a net win whenever the variance reduction exceeds the squared
bias introduced.

**[Standard error](glossary.md#standard-error) of a mean, and the t-interval.**

$$\widehat{\operatorname{SE}}(\bar{Y}) = \frac{s}{\sqrt{n}}, \qquad
s^2 = \frac{1}{n-1}\sum_{i=1}^{n}(y_i - \bar{y})^2. \tag{5.2}$$

$$\bar{Y} \pm t_{1-\alpha/2,\,n-1}\cdot \frac{s}{\sqrt{n}}. \tag{5.3}$$

where $\alpha$ is one minus the confidence level ($\alpha = 0.05$ for 95%) and
$t_{1-\alpha/2,\,n-1}$ the $1-\alpha/2$ [quantile](glossary.md#quantile) of the [t distribution](glossary.md#t-distribution) with
$n-1$ [degrees of freedom](glossary.md#degrees-of-freedom): 2.57 for $n = 6$, against 1.96 for the normal.

The $n-1$ in (5.2) is Bessel's correction: $\sum(y_i - \bar y)^2$ uses up one
degree of freedom estimating $\bar y$, so dividing by $n$ would underestimate
$\sigma^2$ by a factor $(n-1)/n$.

**Interpretation of a [confidence interval](glossary.md#confidence-interval).** A 95% CI is a procedure whose
intervals cover the true $\theta$ in 95% of repetitions. It is *not* a 95%
probability statement about $\theta$ given this dataset - that is the credible
interval of Topic 33. Operationally, a CI is the set of parameter values not
rejected at level $\alpha$:

$$\mathrm{CI}_{1-\alpha} = \{\theta_0 : p(\theta_0) > \alpha\}. \tag{5.4}$$

This **duality** in (5.4) is the cleanest way to see that a CI carries strictly
more information than the [p-value](glossary.md#p-value) for $\theta_0 = 0$.

**Standardised mean difference.** Cohen's $d$ with the pooled SD:

$$s_p = \sqrt{\frac{(n_1-1)s_1^2 + (n_2-1)s_2^2}{n_1+n_2-2}}, \qquad
d = \frac{\bar{y}_1 - \bar{y}_2}{s_p}. \tag{5.5}$$

$d$ is biased upward in small samples. Hedges' correction multiplies by

$$J(\nu) = \frac{\Gamma(\nu/2)}{\sqrt{\nu/2}\;\Gamma\big((\nu-1)/2\big)}
\approx 1 - \frac{3}{4\nu - 1}, \qquad \nu = n_1 + n_2 - 2, \tag{5.6}$$

where $\Gamma$ is the gamma function (see (0.21)), $\nu$ (nu) the degrees of
freedom of $s_p$, $d$ Cohen's d from (5.5), and $g = J(\nu)\,d$ Hedges' g.

Multiplying gives Hedges' $g = J(\nu)\,d$. With $n_1=n_2=4$ (so $\nu=6$), $J \approx 0.87$: an
uncorrected $d$ overstates the standardised effect by about 15%. Note the deeper caution: $d$ is a *ratio*, so a "large $d$" can mean a
small numerator over a tiny denominator. Always report the raw difference too.

**Effect measures for binary and time-to-event outcomes.** From a $2\times2$
table with cells $a,b,c,d$ (exposed/unexposed x event/no event):

$$\widehat{\mathrm{OR}} = \frac{ad}{bc}, \qquad
\widehat{\operatorname{Var}}\big(\log \widehat{\mathrm{OR}}\big)
= \frac{1}{a}+\frac{1}{b}+\frac{1}{c}+\frac{1}{d}, \tag{5.7}$$

$$\widehat{\mathrm{RR}} = \frac{a/(a+b)}{c/(c+d)}, \qquad
\widehat{\operatorname{Var}}\big(\log\widehat{\mathrm{RR}}\big)
= \frac{1}{a} - \frac{1}{a+b} + \frac{1}{c} - \frac{1}{c+d}. \tag{5.8}$$

where $a, b, c, d$ are the four cells of the $2\times2$ table (exposed with
and without the event, unexposed with and without the event),
$\widehat{\mathrm{OR}}$ the [odds ratio](glossary.md#logistic-regression-and-odds-ratio) $ad/bc$ and $\widehat{\mathrm{RR}}$ the risk
ratio, each with the variance of its logarithm.

Both are computed on the **log scale**, where the [sampling distribution](glossary.md#sampling-distribution) is far
closer to normal, and then exponentiated - never symmetrically on the ratio
scale. The [hazard ratio](glossary.md#hazard-and-hazard-ratio) (Topic 28) follows the same pattern.

**The delta method** is the engine behind (5.7)-(5.8). For a smooth $g$:

$$\operatorname{Var}\big(g(\hat\theta)\big) \approx \big[g'(\theta)\big]^2 \operatorname{Var}(\hat\theta). \tag{5.9}$$

Multivariate version, needed whenever you transform a vector of coefficients
(e.g. converting a logistic model's linear predictor to a probability):

$$\operatorname{Var}\big(g(\hat{\boldsymbol\theta})\big) \approx
\nabla g(\boldsymbol\theta)^\top \boldsymbol\Sigma \,\nabla g(\boldsymbol\theta). \tag{5.10}$$

where $\hat{\boldsymbol\theta}$ is a vector of estimates, $g$ the function
applied to it, $\nabla g$ the vector of partial derivatives of $g$ (its
gradient), $\boldsymbol\Sigma$ the [covariance](glossary.md#covariance) matrix of $\hat{\boldsymbol\theta}$
(variances on the diagonal, covariances off it), and $^\top$ the transpose. With
a single parameter this is (5.9).

**[Log fold change](glossary.md#fold-change-and-log-fold-change).** In omics, [effect size](glossary.md#effect-size) is almost always a log ratio:

$$\mathrm{LFC}_g = \log_2 \frac{\mu_{g,\text{treated}}}{\mu_{g,\text{control}}}
= \log_2 \mu_{g,\text{treated}} - \log_2 \mu_{g,\text{control}}. \tag{5.11}$$

where $\mu_{g,\text{treated}}$ and $\mu_{g,\text{control}}$ are the mean
expression of gene $g$ in the two conditions. $\mathrm{LFC} = 1$ is a doubling,
$-1$ a halving, $0$ no change.

A difference of coefficients on the log scale *is* a log fold change - which is
why [GLMs](glossary.md#generalised-linear-model) with a log link (Topic 13) give differential expression for free.

**[Bootstrap](glossary.md#bootstrap) intervals.** Resample $n$ units with replacement $B$ times, recompute
$\hat\theta^{*(b)}$.

*Percentile:* $\big(\hat\theta^*_{(\alpha/2)},\ \hat\theta^*_{(1-\alpha/2)}\big)$.

*Basic (reverse percentile), which corrects for bias in the wrong direction from
what most people guess:*

$$\big(2\hat\theta - \hat\theta^*_{(1-\alpha/2)},\ \ 2\hat\theta - \hat\theta^*_{(\alpha/2)}\big). \tag{5.12}$$

where $\hat\theta$ is the estimate from the data, $\hat\theta^*$ the estimates
from the bootstrap resamples, and $\hat\theta^*_{(q)}$ their $q$ quantile.

![Bootstrap](docs/figures/topics/t05_bootstrap.png)

*Left: bootstrap distribution of a median and its percentile interval. Right: with 5 donors x 200 cells, resampling cells gives intervals several times too narrow; resampling donors gives roughly the right width.*

*BCa*, adjusting for bias and [skewness](glossary.md#skewness), uses

$$\hat{z}_0 = \Phi^{-1}\!\left(\frac{\#\{\hat\theta^{*(b)} < \hat\theta\}}{B}\right), \qquad
\hat{a} = \frac{\sum_i \big(\hat\theta_{(\cdot)} - \hat\theta_{(i)}\big)^3}
{6\Big[\sum_i \big(\hat\theta_{(\cdot)} - \hat\theta_{(i)}\big)^2\Big]^{3/2}}, \tag{5.13}$$

where $\hat\theta_{(i)}$ is the jackknife (leave-one-out) estimate, then reads
percentiles at adjusted levels
$\alpha_1 = \Phi\big(\hat z_0 + \frac{\hat z_0 + z_\alpha}{1 - \hat a(\hat z_0 + z_\alpha)}\big)$.

**Critical bootstrap rule for bioinformatics:** resample *[experimental units](glossary.md#unit-of-replication)*,
never cells, reads or repeated measurements. Resampling the wrong level
reproduces the [pseudoreplication](glossary.md#pseudoreplication) of (1.5) inside the resampling loop.

**Robust (sandwich) standard errors.** When the variance model is wrong but the
mean model is right:

$$\widehat{\operatorname{Var}}_{\mathrm{HC}}(\hat{\boldsymbol\beta})
= (\mathbf{X}^\top\mathbf{X})^{-1}
\left(\sum_{i=1}^{n} \omega_i\, e_i^2\, \mathbf{x}_i\mathbf{x}_i^\top\right)
(\mathbf{X}^\top\mathbf{X})^{-1}, \tag{5.14}$$

with $\omega_i = 1$ (HC0), $n/(n-p)$ (HC1), $1/(1-h_{ii})$ (HC2), or
$1/(1-h_{ii})^2$ (HC3). **Use HC3 when $n < 250$**: HC0 is badly
anticonservative in small samples, which is most bioinformatics experiments.

**Equivalence testing (TOST).** To claim "no meaningful difference", specify a
margin $\Delta$ and run two [one-sided](glossary.md#one-sided-and-two-sided-tests) tests:

$$H_{01}: \theta \le -\Delta \quad\text{and}\quad H_{02}: \theta \ge +\Delta. \tag{5.15}$$

where $H_{01}$ and $H_{02}$ are two [null hypotheses](glossary.md#null-and-alternative-hypothesis) ("the effect is at or
below $-\Delta$" and "at or above $+\Delta$"), $\theta$ the true effect, and
$\Delta$ (delta) the equivalence margin: the largest difference you would call
scientifically negligible, fixed before seeing the data.

Reject both at level $\alpha$ $\iff$ the $100(1-2\alpha)\%$ CI lies entirely
within $(-\Delta, +\Delta)$. This is the *only* correct way to argue for
absence of an effect; $p > 0.05$ is not evidence of no effect.

### Decision rules

1. Report direction, magnitude, interval and the units. "Upregulated,
   $p = 0.003$" is not a result; "$\mathrm{LFC} = 1.8$, 95% CI $[1.1, 2.5]$,
   i.e. a 3.5-fold increase" is.
2. Build intervals on the scale where the sampling distribution is symmetric
   (log for ratios, Fisher $z$ for [correlations](glossary.md#correlation), logit for proportions), then
   back-transform.
3. To claim equivalence, pre-specify $\Delta$ and use (5.15).
4. Bootstrap the experimental unit, and keep every learned preprocessing step
   inside the resample.

## Topic 6: Hypothesis tests and p-values

**Module:** `core/06_hypothesis_tests_and_pvalues`

### The question

What exactly is the probability that a [p-value](glossary.md#p-value) reports? Misinterpretation here
propagates into every downstream claim.[^asa1][^asa4]

### Key equations

**Definition.** Given a [test statistic](glossary.md#test-statistic) $T$ with observed value $t_{\text{obs}}$
and a null distribution $F_0$, the (upper-tail) p-value is

$$p = \Pr\big(T \ge t_{\text{obs}} \;\big|\; H_0 \text{ and all model assumptions}\big). \tag{6.1}$$

Three things follow immediately from (6.1) and are constantly forgotten:

- $p$ is conditional on $H_0$ **and the entire model**: distribution, [independence](glossary.md#independence-of-observations),
  the [design matrix](glossary.md#design-matrix), the filtering rule. A small $p$ indicts the *conjunction*,
  not just $H_0$.
- $p$ is *not* $\Pr(H_0 \mid \text{data})$. Reversing the conditioning is the
  prosecutor's fallacy.
- $p$ carries no information about magnitude. With $n$ large, any
  $\theta \ne 0$ gives $p \to 0$.

**Uniformity under the null.** If $T$ is continuous with null CDF $F_0$, then
$p = 1 - F_0(T)$ satisfies

$$p \mid H_0 \ \sim\ \mathrm{Uniform}(0,1). \tag{6.2}$$

![p-value histograms](docs/figures/topics/t08_pvalue_histograms.png)

*The three shapes to recognise, 10,000 tests each: flat when every null is true, a spike on a flat floor when some effects are real, and a sloping hill when the null distribution itself is wrong.*

Equation (6.2) is the foundation of all multiple-testing machinery in Topic 8,
and it is the most useful diagnostic you own: plot the [histogram](glossary.md#histogram) of all
$G$ p-values. Flat with a spike at 0 = healthy. A hump in the middle = wrong
null or correlated features. A slope toward 1 = conservative/discrete test. A
spike at 1 = a discreteness or filtering artefact.

For discrete statistics (small-count Fisher tests, [permutation](glossary.md#permutation-test) p-values),
$\Pr(p \le \alpha) \le \alpha$ with strict inequality - the test is
*conservative*, and lumping discrete with continuous p-values distorts [FDR](glossary.md#false-discovery-rate)
estimation.

**Error rates.**

$$\alpha = \Pr(\text{reject} \mid H_0), \qquad
\beta = \Pr(\text{fail to reject} \mid H_1), \qquad
\text{power} = 1 - \beta. \tag{6.3}$$

where $\alpha$ is the [type I error](glossary.md#type-i-error) rate (rejecting a true null), $\beta$ the
[type II error](glossary.md#type-ii-error) rate (missing a real effect), $H_0$ and $H_1$ the null and
[alternative hypotheses](glossary.md#null-and-alternative-hypothesis), and power the chance of detecting a real effect.

**False positive risk.** The quantity researchers actually care about - the
probability that a "significant" result is a false alarm - depends on the prior
probability $\pi$ that $H_1$ is true:

$$\mathrm{PPV} = \Pr(H_1 \mid \text{reject})
= \frac{(1-\beta)\pi}{(1-\beta)\pi + \alpha(1-\pi)}. \tag{6.4}$$

Substitute a realistic screening scenario: $\pi = 0.10$, [power](glossary.md#power) $= 0.5$
(typical for underpowered biology), $\alpha = 0.05$. Then
$\mathrm{PPV} = (0.5)(0.1)/[(0.5)(0.1) + (0.05)(0.9)] = 0.05/0.095 = 0.526$.
**Nearly half of "significant" findings in that setting are false**, even with
perfect statistical practice. Equation (6.4) is why power (Topic 9) and
multiplicity (Topic 8) are not bureaucracy.

**Type S and Type M errors.** Under low power, conditioning on significance
selects for exaggerated estimates. Define, for true effect $\theta$:

$$\text{Type S} = \Pr\big(\operatorname{sign}(\hat\theta) \ne \operatorname{sign}(\theta) \;\big|\; |\hat\theta| > c\big), \qquad
\text{Type M} = \mathbb{E}\big[|\hat\theta| \;\big|\; |\hat\theta| > c\big] \big/ |\theta|. \tag{6.5}$$

where $\hat\theta$ is the estimate, $\theta$ the true effect, $c$ the value an
estimate must exceed to be significant (for example $1.96 \times \mathrm{SE}$),
Type S ("sign") the chance a significant estimate points the wrong way, and
Type M ("magnitude") the factor by which significant estimates exaggerate the
true effect on average.

![Type S and Type M errors](docs/figures/topics/t06_type_m.png)

*20,000 repeats of an underpowered experiment (true effect 0.5, SE 1). Only the coloured estimates are significant; they average several times the true effect, and some point the wrong way.*

The Type M ratio (the **winner's curse**) routinely exceeds 2-3 in underpowered
studies: published [effect sizes](glossary.md#effect-size) are systematically too big, which is why
replication "fails" even when the effect is real.

**[One-sided](glossary.md#one-sided-and-two-sided-tests) vs two-sided.** A one-sided test at $\alpha$ has the power of a
two-sided test at $2\alpha$ in the predicted direction and *zero* power against
the opposite direction:

$$p_{\text{one-sided}} = \Pr_{H_0}\big(T \ge t_{\text{obs}}\big), \qquad
p_{\text{two-sided}} = 2\min\Big\{\Pr_{H_0}\big(T \ge t_{\text{obs}}\big),\ \Pr_{H_0}\big(T \le t_{\text{obs}}\big)\Big\} \tag{6.5a}$$

where $T$ is the test statistic as it would vary under $H_0$ and $t_{\text{obs}}$
the value computed from the data. For $t_{\text{obs}} = 1.8$ on a $\mathcal N(0,1)$
null, $p_{\text{one-sided}} = 0.036$ and $p_{\text{two-sided}} = 0.072$. Choose the
side from the design, before seeing data, or do not use it.

**Combining independent p-values.** Fisher's method:

$$X^2 = -2\sum_{k=1}^{K}\log p_k \ \sim\ \chi^2_{2K} \quad\text{under } H_0. \tag{6.6}$$

where $p_1, \dots, p_K$ are p-values from $K$ independent studies and
$\chi^2_{2K}$ the [chi-squared distribution](glossary.md#chi-square-distribution) with $2K$ [degrees of freedom](glossary.md#degrees-of-freedom): a
[uniform](glossary.md#uniform-distribution) $p$ gives $-2\log p \sim \chi^2_2$, and independent chi-squares add.

Stouffer's weighted $z$ method is often preferable because it preserves direction:

$$Z = \frac{\sum_k w_k \Phi^{-1}(1 - p_k)}{\sqrt{\sum_k w_k^2}}, \qquad w_k \propto \sqrt{n_k}. \tag{6.7}$$

where $\Phi^{-1}$ is the [standard normal](glossary.md#standard-normal-and-z-score) [quantile](glossary.md#quantile) function (it turns a
one-sided p-value back into a z-score: $\Phi^{-1}(1 - 0.025) = 1.96$), $w_k$ the
weight of study $k$, $n_k$ its sample size, and $Z$ the combined z-score,
compared with $\mathcal N(0,1)$.

**p as surprise: the S-value.** A p-value is easier to keep in proportion on
a log scale:

$$s = -\log_2 p \tag{6.8}$$

where $s$ is the number of heads in a row from a fair coin that would be as
surprising as the result: $p = 0.05$ gives $s = 4.3$, $p = 0.005$ gives
$s = 7.6$. Each halving of $p$ adds one coin flip, so a "significant" $p = 0.04$
is only about one flip more surprising than a "non-significant" $p = 0.08$.
The $-\log_{10} p$ axis of Manhattan and volcano plots (Topics 8, 24) is the
same idea in base 10.

### Decision rules

1. Report the exact p-value alongside the estimate and interval. Never report
   only stars, and never report "$p = \text{n.s.}$".
2. "$p > 0.05$" means the data are compatible with $H_0$ - and also with many
   non-zero effects. Use (5.15) if you want to claim equivalence.
3. Decide sidedness, stopping rule, [covariates](glossary.md#covariate), filtering and the multiplicity
   family **before** the analysis. Everything decided afterwards is exploratory.
4. Check the p-value histogram (6.2) before adjusting anything.

## Topic 7: t-tests, rank tests, and permutation tests

**Module:** `core/07_ttests_ranks_permutation`

### The question

Two groups differ - by how much, under which assumptions, and is a *t*-test even
a different thing from a regression? (It is not.)

### Key equations

**One-sample and paired.** With $d_i$ the within-pair differences:

$$t = \frac{\bar{d} - \mu_0}{s_d/\sqrt{n}} \ \sim\ t_{n-1} \quad \text{under } H_0. \tag{7.1}$$

where $t$ is the [test statistic](glossary.md#test-statistic), $\bar d$ and $s_d$ the mean and SD of the $n$
differences, $\mu_0$ the mean difference claimed by the [null hypothesis](glossary.md#null-and-alternative-hypothesis) $H_0$
(usually 0), and $t_{n-1}$ the [t distribution](glossary.md#t-distribution) with $n-1$ [degrees of freedom](glossary.md#degrees-of-freedom).

A paired [t-test](glossary.md#t-test) *is* a one-sample t-test on differences. By (4.3) it is the
right analysis whenever pairing exists in the design, regardless of how the data
look.

**Pooled-variance two-sample:**

$$t = \frac{\bar{y}_1 - \bar{y}_2}{s_p\sqrt{\tfrac{1}{n_1} + \tfrac{1}{n_2}}}
\ \sim\ t_{n_1+n_2-2}, \tag{7.2}$$

where $t$ is the test statistic, $\bar y_1, \bar y_2$ the two group means,
$n_1, n_2$ the group sizes, $s_p$ the pooled SD from (5.5), and
$t_{n_1+n_2-2}$ the t distribution the statistic follows under $H_0$. This
assumes $\sigma_1^2 = \sigma_2^2$.

**Welch's test** drops that assumption:

$$t_W = \frac{\bar{y}_1 - \bar{y}_2}{\sqrt{\tfrac{s_1^2}{n_1} + \tfrac{s_2^2}{n_2}}}, \tag{7.3}$$

$$\nu = \frac{\left(\tfrac{s_1^2}{n_1} + \tfrac{s_2^2}{n_2}\right)^{2}}
{\dfrac{\left(s_1^2/n_1\right)^2}{n_1-1} + \dfrac{\left(s_2^2/n_2\right)^2}{n_2-1}}
\quad\text{(Welch-Satterthwaite).} \tag{7.4}$$

where $t_W$ is Welch's statistic, $s_1^2, s_2^2$ the two sample [variances](glossary.md#variance),
and $\nu$ (nu) the approximate degrees of freedom used to look up its [p-value](glossary.md#p-value).

![Welch versus Student](docs/figures/topics/t07_welch.png)

*No true difference, $n = 5$ versus $n = 20$. As the small group's SD grows, the pooled t-test and even Mann-Whitney reject far more than 5% of the time; Welch stays at 5%.*

The df in (7.4) is generally non-integer and satisfies
$\min(n_1,n_2)-1 \le \nu \le n_1+n_2-2$. **Welch should be the default.** It
costs almost nothing when variances are equal and protects substantially when
they are not - especially under unequal group sizes, where the pooled test is
anticonservative if the smaller group has the larger variance. This is why
`t.test()` in R defaults to `var.equal = FALSE`. Do not "pre-test" variances
with Levene/F and then choose: the two-stage procedure has a distorted Type I
error rate.

**The t-test is a [linear model](glossary.md#linear-regression).** Coding $x_i = \mathbb{1}\{\text{group 2}\}$,

$$y_i = \beta_0 + \beta_1 x_i + \varepsilon_i, \qquad
\hat\beta_1 = \bar{y}_2 - \bar{y}_1, \tag{7.5}$$

and the t-statistic for $H_0: \beta_1 = 0$ is *numerically identical* to (7.2).
The scripts verify this to machine precision. Once you see (7.5), [ANOVA](glossary.md#anova),
[covariate](glossary.md#covariate) adjustment, blocking, [interactions](glossary.md#interaction) and `limma` are all the same object.

**[Mann-Whitney](glossary.md#mann-whitney-test) / Wilcoxon rank-sum.** Rank all $N = n_1+n_2$ observations; let
$R_1$ be the rank sum in group 1:

$$U_1 = R_1 - \frac{n_1(n_1+1)}{2}, \qquad
\mathbb{E}[U_1] = \frac{n_1 n_2}{2}, \qquad
\operatorname{Var}(U_1) = \frac{n_1 n_2 (N+1)}{12}. \tag{7.6}$$

where $R_1$ is the sum of group 1's ranks, $n_1(n_1+1)/2$ the smallest value
$R_1$ can take, and $U_1$ the Mann-Whitney statistic: the number of
(group 1, group 2) pairs in which the group-1 value is larger, ties counting
1/2.

The key interpretive identity - the statistic estimates a **probabilistic
index**, not a median difference:

$$\frac{U_1}{n_1 n_2} = \widehat{\Pr}(Y_1 > Y_2) + \tfrac{1}{2}\widehat{\Pr}(Y_1 = Y_2)
= \widehat{\mathrm{AUC}}. \tag{7.7}$$

where $Y_1$ and $Y_2$ are a random value from group 1 and one from group 2,
$\widehat{\Pr}$ a proportion over all $n_1 n_2$ pairs, and $\widehat{\mathrm{AUC}}$
the area under the ROC curve. $U_1/(n_1 n_2) = 0.5$ means neither group tends to
be larger.

Equation (7.7) says the Mann-Whitney statistic *is* the ROC area under the curve
(Topic 31). It tests medians **only** under the extra assumption of a pure
location shift with identical shapes. Under unequal variances or different
shapes, a significant Wilcoxon result can occur with identical medians. The
common claim "use Wilcoxon to compare medians" is false in general.

The rank-biserial [correlation](glossary.md#correlation) is a clean [effect size](glossary.md#effect-size):
$r_{rb} = 2U_1/(n_1n_2) - 1 \in [-1,1]$.

**[Permutation test](glossary.md#permutation-test).** Under the null of exchangeability (guaranteed by
[randomisation](glossary.md#randomisation)), every relabelling is equally likely, so (4.12) gives an exact
p-value. For paired data the exchangeable group is sign flips within pairs,
giving $2^n$ possible assignments:

$$p = \frac{\#\big\{\mathbf{s} \in \{-1,+1\}^n : \big|\sum_i s_i d_i\big| \ge \big|\sum_i d_i\big|\big\}}{2^n} \tag{7.7a}$$

where $d_i$ is the difference in pair $i$ and $\mathbf{s}$ a choice of sign for
every pair: under $H_0$ each difference is equally likely to have come out
positive or negative. With $n = 6$ pairs there are only $2^6 = 64$ sign
patterns, so the smallest possible [two-sided](glossary.md#one-sided-and-two-sided-tests) p-value is $2/64 = 0.031$. Permutation tests are **exact** for Type I
error regardless of the distribution - but they still assume exchangeability,
which [batch effects](glossary.md#batch-effect) and clustering destroy. Permuting labels across donors when
observations are cells is invalid for the same reason (1.5) is: it breaks the
dependence structure that the null must preserve.

**More than two groups: Kruskal-Wallis.** Rank all $N$ values together. If
the groups do not differ, each group's average rank should be near the overall
average $(N+1)/2$:

$$H = \frac{12}{N(N+1)}\sum_{j=1}^{k}\frac{R_j^2}{n_j} - 3(N+1) \ \sim\ \chi^2_{k-1} \text{ under } H_0 \tag{7.8}$$

where $k$ is the number of groups, $n_j$ the size and $R_j$ the rank sum of
group $j$, and $\chi^2_{k-1}$ the [chi-squared distribution](glossary.md#chi-square-distribution) with $k - 1$ degrees
of freedom (the approximation needs groups of about 5 or more; ties need a
small correction). Like Mann-Whitney it detects groups that tend to give larger
values; a significant $H$ says some group differs, not which.

**Yes/no outcomes: chi-squared and Fisher's exact test.** Two groups and a
yes/no outcome give a $2 \times 2$ table with cells $a, b$ (first row), $c, d$
(second row) and $n = a + b + c + d$. The chi-squared test compares each observed
count $O$ with the count $E$ expected if rows and columns were unrelated:

$$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \qquad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_1 \text{ under } H_0 \tag{7.9}$$

It is an approximation and needs every $E$ to be about 5 or more. Fisher's
exact test needs none: with the row and column totals fixed, the top-left count
follows the [hypergeometric distribution](glossary.md#hypergeometric-distribution)
(drawing without replacement):

$$P(a) = \frac{\binom{a+b}{a}\binom{c+d}{c}}{\binom{n}{a+c}}, \qquad p = \sum_{\text{tables with } P \le P(a_{\text{obs}})} P(a) \tag{7.10}$$

where $\binom{n}{k}$ counts the ways to choose $k$ of $n$, and the two-sided
$p$ adds the probabilities of every table at least as unlikely as the observed
one. The same distribution drives gene-set over-representation tests (29.1).

**Choosing among them.**

| Situation | Use |
|---|---|
| Design is paired/blocked | Paired t or within-pair permutation |
| Approximately symmetric, unequal variance | Welch (7.3) |
| [Estimand](glossary.md#estimand) is a mean difference on a meaningful scale | t on that scale |
| Heavy tails, ordinal outcome, estimand is $\Pr(Y_1>Y_2)$ | Mann-Whitney (7.7) |
| Tiny $n$, randomised design | Permutation (4.12) |
| Many features, small $n$ | Moderated t / [empirical Bayes](glossary.md#shrinkage-and-empirical-bayes) (Topic 33) |
| Three or more groups, rank-based estimand | Kruskal-Wallis (7.8) |
| Yes/no outcome in two groups, all expected counts about 5 or more | Chi-squared (7.9) |
| Yes/no outcome, small counts | Fisher's exact test (7.10) |

### Decision rules

1. Pairing comes from the design, never from a normality test.
2. Default to Welch for independent two-group comparisons.
3. Use a rank test when the *estimand* is rank-based, not as a reflex against
   non-normality - and then report (7.7), not a median difference.
4. Normality applies to the [sampling distribution](glossary.md#sampling-distribution) of the estimate, not to the
   raw values. With $n \ge 30$ per group and no extreme skew, (4.5) covers you.

## Topic 8: Multiple testing and selective inference

**Module:** `core/08_multiple_testing`

### The question

You tested $G = 20{,}000$ genes. Which error rate matches the claim you want to
make, and over exactly which family?

### Setting

Of $G$ hypotheses, $G_0$ are true nulls. After thresholding:

|  | Not rejected | Rejected | Total |
|---|---|---|---|
| True null | $U$ | $V$ (false positives) | $G_0$ |
| True alternative | $T$ | $S$ | $G - G_0$ |
| Total | $G - R$ | $R$ | $G$ |

### Key equations

**[Family-wise error rate](glossary.md#family-wise-error-rate)**: the probability of *even one* false positive:

$$\mathrm{FWER} = \Pr(V \ge 1). \tag{8.1}$$

where $V$ is the number of true [null hypotheses](glossary.md#null-and-alternative-hypothesis) rejected in one
experiment, a false positive count.

**[False discovery rate](glossary.md#false-discovery-rate)**: the expected *proportion* of rejections that are false:

$$\mathrm{FDR} = \mathbb{E}\!\left[\frac{V}{\max(R,1)}\right]. \tag{8.2}$$

where $V$ is the number of true null hypotheses rejected (false
discoveries) and $R$ the total number rejected in one experiment; both are
random, so FWER and FDR are averages over repeated experiments.

The $\max(R,1)$ defines $V/R := 0$ when nothing is rejected. FDR is the right
target for discovery screens (you will follow up a list, and you can tolerate a
known fraction of duds); FWER is right for a small number of confirmatory
claims, each of which must stand alone.

**[Bonferroni](glossary.md#bonferroni-correction).** Reject $H_g$ if $p_g \le \alpha/G$. By the union bound,

$$\mathrm{FWER} \le \sum_{g \in \mathcal{H}_0}\Pr(p_g \le \alpha/G) \le G_0\frac{\alpha}{G} \le \alpha, \tag{8.3}$$

with **no [independence](glossary.md#independence-of-observations) assumption whatsoever**: its great virtue. Šidák,
$\alpha_{\text{Šid}} = 1-(1-\alpha)^{1/G}$, is slightly less conservative but
requires independence.

**Holm's step-down** is uniformly more powerful than Bonferroni and equally
assumption-free. Sort $p_{(1)} \le \dots \le p_{(G)}$; reject
$H_{(1)},\dots,H_{(k-1)}$ where

$$k = \min\Big\{ j : p_{(j)} > \frac{\alpha}{G - j + 1} \Big\}. \tag{8.4}$$

**There is never a reason to use Bonferroni instead of Holm** when you want
FWER: Holm rejects everything Bonferroni does, and sometimes more.

**[Benjamini-Hochberg](glossary.md#benjamini-hochberg).** Find

$$k = \max\Big\{ j : p_{(j)} \le \frac{j}{G}\alpha \Big\} \tag{8.5}$$

and reject $H_{(1)},\dots,H_{(k)}$. Under independence or positive regression
dependence (PRDS - which covers the common case of features positively
correlated through shared biology),

$$\mathrm{FDR} \le \frac{G_0}{G}\alpha \le \alpha. \tag{8.6}$$

Equation (8.6) shows BH is *conservative by the factor* $\pi_0 = G_0/G$. If only
20% of genes are truly null, BH at $\alpha = 0.05$ actually delivers
$\mathrm{FDR} \approx 0.01$ - you are leaving discoveries on the table, which
motivates Storey's adaptive version below.

![Benjamini-Hochberg](docs/figures/glossary/bh.png)

*The sorted p-values against their rank. BH rejects every p-value up to the last one under the line $j\alpha/G$, even if some before it are above the line.*

The adjusted [p-values](glossary.md#p-value) (what `p.adjust(method="BH")` returns) enforce monotonicity:

$$\tilde{p}_{(j)} = \min_{m \ge j}\left\{ \min\left( \frac{G}{m} p_{(m)},\ 1 \right) \right\}. \tag{8.7}$$

where $p_{(j)}$ is the $j$-th smallest p-value, $G$ the number of tests, $m$
runs over the ranks $j, j+1, \dots, G$, and $\tilde p_{(j)}$ the BH-adjusted
p-value. Taking the minimum over all larger ranks keeps adjusted p-values in the
same order as the raw ones.

**Benjamini-Yekutieli** is valid under *arbitrary* dependence, at the cost of a
harmonic-number penalty:

$$p_{(j)} \le \frac{j}{G \cdot H_G}\alpha, \qquad H_G = \sum_{m=1}^{G}\frac{1}{m} \approx \ln G + 0.5772. \tag{8.8}$$

where $H_G$ is the $G$-th harmonic number, $m$ the summation index, $\ln$ the
natural log and $0.5772$ Euler's constant. For $G = 20{,}000$,
$H_G \approx 10.5$ - a tenfold price. Use BY only when
negative dependence is genuinely plausible; for expression data, BH is the
standard and defensible choice.

**Storey's [q-value](glossary.md#q-value).** Estimate the null proportion from the flat part of the
p-value [histogram](glossary.md#histogram):

$$\hat\pi_0(\lambda) = \frac{\#\{p_g > \lambda\}}{G(1-\lambda)}, \qquad \lambda \approx 0.5, \tag{8.9}$$

where $p_g$ is the p-value of feature $g$, $\#\{p_g > \lambda\}$ the number of
p-values above the cutoff $\lambda$ (lambda), $G$ the number of features, and
$\hat\pi_0$ the estimated fraction of true nulls.

Then the q-value of the $j$-th smallest p-value is

$$\hat{q}(p_{(j)}) = \min_{t \ge p_{(j)}} \frac{\hat\pi_0 \, G \, t}{\#\{p_m \le t\}}. \tag{8.10}$$

where $\lambda$ (lambda) is a cutoff above which almost all p-values are
assumed to come from nulls (null p-values are [uniform](glossary.md#uniform-distribution), so a fraction
$1 - \lambda$ of them land above $\lambda$), $\hat\pi_0$ the estimated fraction
of true nulls, $t$ a candidate p-value threshold, $\hat\pi_0 G t$ the expected
number of null p-values at or below $t$, $\#\{p_m \le t\}$ the number of
features with p-value at most $t$, and $\hat q$ the q-value.

The q-value of a feature is the minimum FDR at which that feature would be
called. It gains [power](glossary.md#power) exactly when $\pi_0 < 1$.

**Local FDR** is the per-feature [posterior](glossary.md#prior-and-posterior) null probability, the quantity you
actually want for a single gene:

$$\mathrm{fdr}(z) = \frac{\pi_0 f_0(z)}{f(z)}, \tag{8.11}$$

where $z$ is a feature's [test statistic](glossary.md#test-statistic) on the z-scale, $f_0$ the density of
$z$ for null features (usually $\mathcal N(0,1)$), $f_1$ the density for
non-null features, $\pi_0$ the fraction of null features, and
$f = \pi_0 f_0 + (1-\pi_0)f_1$ the observed mixture. FDR is the
*average* of $\mathrm{fdr}$ over the rejection region - so a gene sitting just
past the threshold has a local fdr much worse than the nominal 0.05.

**[Independent filtering](glossary.md#weighted-bh-and-independent-filtering).** Removing features by a statistic $A$ that is
independent of the p-value *under the null* but correlated with power (e.g.
mean expression) increases discoveries without breaking FDR control. The
condition, for a filter that keeps features with $A_g > a$, is

$$\Pr\big(p_g \le t \;\big|\; A_g > a,\ H_{0g}\big) = t \quad \text{for every } t \in [0,1] \tag{8.11a}$$

where $H_{0g}$ says feature $g$ is null: the filter must leave null p-values
uniform. Then $\pi_0$ falls (the filter removes mostly low-power nulls) while
the nulls that remain still behave, so BH on the survivors finds more. Filtering by anything
outcome-dependent (a group-wise [fold change](glossary.md#fold-change-and-log-fold-change), a t-statistic) **invalidates**
everything downstream.

**Defining the family.** This is a scientific decision, not a software default.
If you test 20,000 genes x 8 cell types x 3 [contrasts](glossary.md#contrast), the number of hypotheses
is 480,000. Adjusting within each gene-list separately answers "among the genes
I called in this cell type and contrast, what fraction are wrong?" - a legitimate
but *different* claim from a global one. State which you mean.

### Decision rules

1. FDR (BH) for discovery screens; Holm for a handful of confirmatory claims.
2. Look at the p-value histogram (6.2) first. Adjusting a pathological histogram
   produces confident nonsense.
3. Filter only on outcome-independent statistics, and pre-specify the rule.
4. Rank the surviving list by [effect size](glossary.md#effect-size) and its interval, not by adjusted
   p-value. A gene with $q = 0.001$ and $\mathrm{LFC} = 0.05$ is precise and
   uninteresting.

## Topic 9: Power, sample size, and design optimisation

**Module:** `core/09_power_and_sample_size`

### The question

Given a design, what effects could it reliably detect? Asked *before* the
experiment, this is [power](glossary.md#power) analysis. Asked afterwards, using the observed effect,
it is "post-hoc power" - a deterministic function of the [p-value](glossary.md#p-value) that adds no
information and should never be reported.

### Key equations

**Two-sample z-approximation.** For a difference $\delta$ with common SD
$\sigma$ and $n$ per group, the power of a [two-sided](glossary.md#one-sided-and-two-sided-tests) level-$\alpha$ test is

$$1 - \beta = \Phi\!\left( \frac{\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right)
+ \Phi\!\left( \frac{-\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right), \tag{9.1}$$

where $\delta$ (delta) is the true difference in means, $\sigma$ the SD within
each group, $n$ the number per group, $\sigma\sqrt{2/n}$ the SE of the difference of
two means (each has [variance](glossary.md#variance) $\sigma^2/n$ by (0.28), and variances of
independent quantities add by (0.15)), $\alpha$ the [significance level](glossary.md#significance-level), $\beta$ the [type II error](glossary.md#type-ii-error) rate (so
$1-\beta$ is the power), $\Phi$ the [standard normal](glossary.md#standard-normal-and-z-score) cdf, and $z_q$ the $q$
[quantile](glossary.md#quantile) of $\mathcal N(0,1)$: $z_{0.975} = 1.96$, $z_{0.8} = 0.8416$. The first
term is the chance of a significant result in the right direction, the second
in the wrong direction; the second is negligible unless power is very low.
Inverting the first term gives the sample size per group:

$$n = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \sigma^2}{\delta^2}
 = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2}{d^{2}}, \qquad d = \delta/\sigma. \tag{9.2}$$

**Lehr's rule of thumb.** For $\alpha = 0.05$ two-sided and 80% power,
$(1.96 + 0.8416)^2 \approx 7.85$, so

$$n \approx \frac{16}{d^2} \ \text{per group}. \tag{9.3}$$

$d = 1$ needs 16/group; $d = 0.5$ needs 64/group; $d = 0.2$ needs 400/group.
Commit (9.3) to memory - it instantly exposes the implausibility of "we found a
small but significant effect with $n = 4$".

**Exact t-based power** replaces the normal with a *non-central* $t$:

$$1-\beta = \Pr\big(|T| > t_{1-\alpha/2,\,\nu}\big), \qquad
T \sim t_{\nu}(\lambda), \quad \lambda = \frac{\delta}{\sigma}\sqrt{\frac{n}{2}}, \tag{9.4}$$

where $T$ is the t statistic computed from data with true difference
$\delta$, $t_\nu(\lambda)$ the *non-central* [t distribution](glossary.md#t-distribution) with
$\nu = 2n - 2$ [degrees of freedom](glossary.md#degrees-of-freedom) and non-centrality parameter $\lambda$ (how far
the true effect pushes the statistic away from 0), and $t_{1-\alpha/2,\,\nu}$
the ordinary critical value. (9.2) underestimates $n$ by 1-2
per group at small sizes; use (9.4) or `pwr::pwr.t.test` for real planning.

**Paired designs.** Substituting (4.3), the effective SD becomes
$\sigma\sqrt{2(1-r)}$, so the required number of *pairs* is

$$n_{\text{pairs}} = \frac{\big(z_{1-\alpha/2}+z_{1-\beta}\big)^2 \cdot 2(1-r)\sigma^2}{\delta^2}. \tag{9.5}$$

At $r = 0.7$, pairing needs 30% of the subjects of the unpaired design.

**Clustered designs.** Multiply by the [design effect](glossary.md#design-effect) (1.8):

$$n_{\text{clustered}} = n_{\text{indep}} \times \big[1 + (m-1)\rho\big]. \tag{9.6}$$

where $n_{\text{indep}}$ is the sample size from (9.2), $m$ the number of
observations per cluster (for example cells per donor), and $\rho$ (rho) the
[intraclass correlation](glossary.md#intraclass-correlation) (1.7).

The optimal allocation question for single-cell studies falls straight out of
(1.5): with cost $C = n(c_{\text{donor}} + m\,c_{\text{cell}})$, the variance
$\sigma_b^2/n + \sigma_e^2/(nm)$ is minimised subject to fixed cost at

$$m^{*} = \sqrt{\frac{\sigma_e^2}{\sigma_b^2}\cdot\frac{c_{\text{donor}}}{c_{\text{cell}}}}. \tag{9.7}$$

Equation (9.7) is the formal answer to "more donors or more cells per donor?"
Because $\sigma_b^2$ (donor variability) is typically large in human studies,
$m^*$ is modest and **more donors nearly always wins**.

**Power for [negative-binomial](glossary.md#negative-binomial-distribution) counts.** For [log fold change](glossary.md#fold-change-and-log-fold-change) $\lambda = \log(\mathrm{FC})$,
mean count $\mu$, [dispersion](glossary.md#dispersion) $\phi$, $n$ per group, the variance of the estimated
log fold change is approximately

$$\operatorname{Var}(\hat\lambda) \approx \frac{2}{n}\left(\frac{1}{\mu} + \phi\right), \tag{9.8}$$

so

$$n \approx \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \left(\tfrac{1}{\mu} + \phi\right)}{\lambda^2}. \tag{9.9}$$

where $\lambda = \log(\mathrm{FC})$ is the true log fold change, $\mu$ the mean
count, $\phi$ the dispersion, and $z_q$ normal quantiles as in (9.1). The
$1/\mu$ term is counting noise, reduced by deeper sequencing; the $\phi$ term is
biological variation, reduced only by more samples.

![Depth versus replicates](docs/figures/topics/t09_depth_vs_reps.png)

*Power from (9.8) for a 1.5-fold change: more sequencing depth helps only until $1/\mu$ is small next to $\phi$; after that, each curve is stuck at a ceiling that only more samples raise.*

Equation (9.9) contains the entire depth-versus-replicates argument: increasing
sequencing depth raises $\mu$ and shrinks $1/\mu$, but **cannot touch $\phi$**.
Once $\mu \gg 1/\phi$, extra reads buy nothing and only extra samples help. With
a typical human $\phi \approx 0.16$ (BCV $= 0.4$), the floor is reached around
$\mu \approx 6$ counts - which most expressed genes clear easily.

**Multiplicity burden.** Genome-wide testing requires replacing $\alpha$ with the
effective threshold. For [FWER](glossary.md#family-wise-error-rate) control, $\alpha/G$; substituting into (9.2), the
required $n$ grows like $(z_{1-\alpha/(2G)} + z_{1-\beta})^2$, which is only
*logarithmic* in $G$ - a relief. For $G = 10^6$ ([GWAS](glossary.md#gwas), $\alpha = 5\times10^{-8}$),
$z \approx 5.45$ versus $1.96$, so $n$ must grow by a factor of about
$\big((5.45+0.84)/(1.96+0.84)\big)^2 \approx 5.0$.

**Simulation-based power** is the general tool, and the only honest one for
[mixed models](glossary.md#mixed-model), GLMMs and multi-stage pipelines:

$$\widehat{\text{power}} = \frac{1}{B}\sum_{b=1}^{B}\mathbb{1}\{\text{analysis of simulated dataset } b \text{ rejects}\}. \tag{9.10}$$

where $B$ is the number of simulated datasets and
$\mathbb{1}\{\cdot\}$ is 1 when the analysis rejects $H_0$ and 0 otherwise: power
is simply the fraction of simulated experiments that reach significance.

Simulate from the *assumed* generative model, run the *exact* analysis pipeline
you will use (including filtering and multiplicity), and count rejections. Its
[Monte Carlo](glossary.md#monte-carlo-simulation) SE is $\sqrt{\hat\pi(1-\hat\pi)/B}$, so $B = 1000$ gives about
$\pm 1.5\%$ - adequate.

### Decision rules

1. Power analysis is prospective. Report the *minimum detectable effect* for the
   design you actually ran, not post-hoc power.
2. State every input ($\delta$, $\sigma$ or $\phi$, $\rho$, $\alpha$, $G$) and
   show a sensitivity curve, because pilot variance estimates are optimistic and
   [biased](glossary.md#bias) downward.
3. Spend on biological replicates before depth, cells, or technical replicates -
   equations (1.6), (9.7) and (9.9) all say the same thing.
4. For any design with clustering or a non-standard model, simulate (9.10).

# Part III: Association and models

## Topic 10: Correlation and dependence

**Module:** `core/10_correlation_and_dependence`

### The question

Two measurements move together. On what scale, under what dependence structure,
and does "together" mean linear, monotone, or merely non-independent?

### Key equations

**[Covariance](glossary.md#covariance) and Pearson [correlation](glossary.md#correlation).**

$$\operatorname{Cov}(X,Y) = \mathbb{E}\big[(X-\mu_X)(Y-\mu_Y)\big], \qquad
\rho = \frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y} \in [-1,1]. \tag{10.1}$$

where $\mu_X, \mu_Y$ are the means, $\sigma_X, \sigma_Y$ the SDs,
$\operatorname{Cov}(X,Y)$ the covariance (the average product of deviations:
positive when $X$ and $Y$ tend to be above their means together), and $\rho$
(rho) the correlation, the covariance rescaled to lie between $-1$ and $1$.

$$\hat\rho = r = \frac{\sum_i (x_i-\bar x)(y_i - \bar y)}
{\sqrt{\sum_i (x_i - \bar x)^2}\sqrt{\sum_i (y_i-\bar y)^2}}. \tag{10.2}$$

$r$ measures **linear** association only. $r = 0$ does not imply [independence](glossary.md#independence-of-observations)
($Y = X^2$ with symmetric $X$ gives $r = 0$), and $r$ is not invariant to
monotone transformation - $r(\log x, \log y) \ne r(x,y)$. Since log
transformation is ubiquitous in omics, always state the scale.

**Fisher's z-transform** makes the [sampling distribution](glossary.md#sampling-distribution) approximately normal
with a [variance](glossary.md#variance) that does not depend on $\rho$:

$$z = \operatorname{artanh}(r) = \tfrac12\ln\frac{1+r}{1-r},
\qquad z \ \dot\sim\ \mathcal{N}\!\left(\operatorname{artanh}(\rho), \frac{1}{n-3}\right). \tag{10.3}$$

Build the CI for $z$ using $\pm z_{1-\alpha/2}/\sqrt{n-3}$ and map back with
$r = \tanh(z)$. Never build a symmetric interval on $r$ directly - the interval
would escape $[-1,1]$.

**[Spearman](glossary.md#rank-correlation)** is Pearson on ranks; **Kendall's** $\tau$ counts concordant ($C$)
minus discordant ($D$) pairs:

$$\tau = \frac{C - D}{\binom{n}{2}}, \qquad
\operatorname{Var}_0(\tau) = \frac{2(2n+5)}{9n(n-1)}. \tag{10.4}$$

$\tau$ has a direct probabilistic reading:
$\tau = \Pr(\text{concordant}) - \Pr(\text{discordant})$. It handles ties better
than Spearman and is preferable for small $n$ and ordinal data.

**[Partial correlation](glossary.md#precision-matrix-and-partial-correlation)**: association after linearly removing $Z$:

$$r_{XY\cdot Z} = \frac{r_{XY} - r_{XZ}r_{YZ}}{\sqrt{(1-r_{XZ}^2)(1-r_{YZ}^2)}}. \tag{10.5}$$

The multivariate generalisation is the **precision matrix**
$\boldsymbol\Omega = \boldsymbol\Sigma^{-1}$:

$$r_{ij \cdot \text{rest}} = \frac{-\Omega_{ij}}{\sqrt{\Omega_{ii}\Omega_{jj}}}. \tag{10.6}$$

Equation (10.6) is the basis of [Gaussian](glossary.md#normal-distribution) graphical models (Topic 30): a zero in
the *precision* matrix means conditional independence, whereas a zero in the
covariance matrix means marginal independence. These are very different claims.

**Simpson's paradox and repeated measures.** Pooling correlated observations
from the same donors can *reverse* the sign of an association. The
repeated-measures correlation removes between-subject variation by fitting a
common within-subject slope:

$$r_{rm} = \operatorname{sign}(\hat\beta)\sqrt{\frac{SS_{\text{model}}}{SS_{\text{model}} + SS_{\text{error}}}}
\quad \text{from } \ y \sim x + \text{factor(subject)}. \tag{10.7}$$

where $r_{rm}$ is the repeated-measures correlation, $\hat\beta$ the common
within-subject slope of $y$ on $x$, $SS_{\text{model}}$ the sum of squares
explained by $x$ after the subject means are removed, and $SS_{\text{error}}$
the [residual](glossary.md#residual) sum of squares.

**Correlation is not agreement.** Two assays can correlate at $r = 0.99$ and
disagree by a constant factor of two. Use Bland-Altman limits of agreement on
the differences $d_i = y_{1i} - y_{2i}$:

$$\mathrm{LoA} = \bar d \pm 1.96\, s_d, \tag{10.8}$$

and Lin's concordance correlation coefficient, which penalises both scatter and
systematic shift:

$$\rho_c = \frac{2\sigma_{XY}}{\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2}. \tag{10.9}$$

where $\sigma_{XY}$ is the covariance of the two assays, $\sigma_X^2$ and
$\sigma_Y^2$ their variances, and $\mu_X$, $\mu_Y$ their means; the extra
$(\mu_X - \mu_Y)^2$ in the denominator penalises a systematic [offset](glossary.md#offset).

![Correlation traps](docs/figures/topics/t10_correlation_traps.png)

*Anscombe's four data sets share $r = 0.82$ and the same fitted line. Right: two assays correlate at $r = 0.98$ yet one reads twice the other; the Bland-Altman plot of differences shows it at once.*

Note $\rho_c = \rho$ only when means and variances match exactly; otherwise
$\rho_c < \rho$.

**Spurious correlation from closure.** For [compositional data](glossary.md#compositional-data), apply
$\log$-ratios (Topic 26) before correlating. As a concrete demonstration: draw
three *independent* absolute abundances and close them to proportions; the
resulting proportions show strong negative correlations that were not present in
the absolute data. Equation (2.7) guarantees it.

**Correlation under multiplicity.** A $G \times G$ correlation matrix contains
$G(G-1)/2$ tests. For $G = 1000$ that is 499,500 hypotheses; at $\alpha = 0.05$
you expect ~25,000 false positives. Co-expression networks built from unadjusted
correlations are mostly noise. [Shrinkage](glossary.md#shrinkage-and-empirical-bayes) [estimators](glossary.md#estimator) (Ledoit-Wolf) stabilise the
matrix:

$$\hat{\boldsymbol\Sigma}_{\text{shrunk}} = (1-\lambda)\mathbf{S} + \lambda \mathbf{T}, \tag{10.10}$$

with $\mathbf{T}$ a structured target (e.g. $\bar{s}^2\mathbf{I}$) and $\lambda$
chosen to minimise expected squared error. This is essential when $G > n$, where
$\mathbf{S}$ is singular and $\mathbf{S}^{-1}$ in (10.6) does not exist.

**Comparing two correlations.** For correlations $r_1$ and $r_2$ from
independent groups of sizes $n_1$ and $n_2$,

$$z = \frac{\operatorname{atanh}(r_1) - \operatorname{atanh}(r_2)}{\sqrt{c/(n_1 - 3) + c/(n_2 - 3)}}. \tag{10.11}$$

where $c = 1$ for Pearson correlations and $c \approx 1.06$ for Spearman
correlations (Fieller, Hartley and Pearson). A difference in $r$ can arise
from a difference in the spread of $x$ alone; compare slopes (an [interaction](glossary.md#interaction),
Topic 12) to compare effects.

**Biweight midcorrelation.** With $u_i = (x_i - \operatorname{med} x)/(9\,\operatorname{MAD}_{\text{raw}}(x))$
and weights $w_i = (1 - u_i^2)^2\,\mathbb 1(|u_i| < 1)$,

$$\text{bicor}(x, y) = \frac{\sum_i \tilde x_i \tilde y_i}{\sqrt{\sum_i \tilde x_i^2 \sum_i \tilde y_i^2}}, \qquad \tilde x_i = (x_i - \operatorname{med} x)\,w_i. \tag{10.12}$$

where $\tilde y_i$ is defined from $y$ in the same way and
$\operatorname{MAD}_{\text{raw}}$ is the unscaled median absolute deviation.
Points beyond 9 MADs get weight 0, so single extreme samples do not drive
it (used by WGCNA).

### Decision rules

1. Pearson for linear association on a justified scale; Spearman/Kendall for
   monotone association or ordinal data; distance correlation when you need to
   detect any dependence.
2. Handle donor structure explicitly - (10.7) or a [mixed model](glossary.md#mixed-model) - before
   interpreting a correlation across repeated measurements.
3. Use Fisher's $z$ (10.3) for intervals and tests.
4. For method comparison, report (10.8)-(10.9), not $r$.
5. Apply log-ratio transformation before correlating compositions.

## Topic 11: Linear regression as the core framework

**Module:** `core/11_linear_models`

### The question

Almost every classical method in this curriculum is $\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon$
with a different $\mathbf{X}$. Learn the algebra once.

### Model

$$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon, \qquad
\mathbb{E}[\boldsymbol\varepsilon] = \mathbf{0}, \quad
\operatorname{Var}(\boldsymbol\varepsilon) = \sigma^2\mathbf{I}_n. \tag{11.1}$$

where $\mathbf{y}$ is the $n$-vector of outcomes, $\mathbf{X}$ the $n \times p$
*[design matrix](glossary.md#design-matrix)* (one row per observation, one column per coefficient; the first
column is usually all 1s for the intercept), $\boldsymbol\beta$ the $p$
coefficients, $\boldsymbol\varepsilon$ the errors, and $\mathbf{I}_n$ the
identity matrix: errors independent with equal [variance](glossary.md#variance) $\sigma^2$.

### Key equations

**[Least squares](glossary.md#least-squares).** Minimising $\|\mathbf{y}-\mathbf{X}\boldsymbol\beta\|^2$ gives
the normal equations $\mathbf{X}^\top\mathbf{X}\boldsymbol\beta = \mathbf{X}^\top\mathbf{y}$, hence

$$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}. \tag{11.2}$$

Geometrically, $\hat{\mathbf{y}} = \mathbf{H}\mathbf{y}$ is the orthogonal
projection of $\mathbf{y}$ onto the column space of $\mathbf{X}$, where

$$\mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top \tag{11.3}$$

is the **hat matrix**: symmetric, idempotent ($\mathbf{H}^2=\mathbf{H}$), with
$\operatorname{tr}(\mathbf{H}) = p$. In practice never invert
$\mathbf{X}^\top\mathbf{X}$ numerically; use the QR or [SVD](glossary.md#eigenvalue-and-singular-value) decomposition, which
is what `lm()` and `numpy.linalg.lstsq` do. Forming $\mathbf{X}^\top\mathbf{X}$
squares the condition number and destroys precision on collinear designs.

**[Sampling distribution](glossary.md#sampling-distribution).**

$$\operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1},
\qquad \hat\sigma^2 = \frac{\|\mathbf{y}-\hat{\mathbf{y}}\|^2}{n-p} = \frac{\mathrm{RSS}}{n-p}. \tag{11.4}$$

$$t_j = \frac{\hat\beta_j}{\widehat{\operatorname{SE}}(\hat\beta_j)} \ \sim\ t_{n-p}
\quad\text{under } H_0:\beta_j = 0. \tag{11.5}$$

where $\hat\beta_j$ is the $j$-th fitted coefficient,
$\widehat{\operatorname{SE}}(\hat\beta_j)$ its [standard error](glossary.md#standard-error) (the square root of
the $j$-th diagonal entry of (11.4) with $\hat\sigma^2$ plugged in), $t_j$ its
t statistic, and $t_{n-p}$ the [t distribution](glossary.md#t-distribution) with $n - p$ [degrees of freedom](glossary.md#degrees-of-freedom).

By the **Gauss-Markov theorem**, $\hat{\boldsymbol\beta}$ is the best linear
unbiased [estimator](glossary.md#estimator) under (11.1) - note that this requires neither normality nor
any distributional assumption beyond the first two moments. Normality is needed
only for the *exactness* of (11.5) in small samples.

**Interpretation of a coefficient.** $\beta_j$ is the expected change in $y$ per
unit change in $x_j$ **holding all other predictors in the model fixed**:

$$\beta_j = \mathbb{E}\big[y \mid x_j = v + 1,\ \mathbf{x}_{-j}\big] - \mathbb{E}\big[y \mid x_j = v,\ \mathbf{x}_{-j}\big] \tag{11.5a}$$

where $v$ is any value of $x_j$ and $\mathbf{x}_{-j}$ all the other predictors,
held at the same values in both terms. Change
the [covariate](glossary.md#covariate) set and $\beta_j$ changes meaning - this is not instability, it is
a different [estimand](glossary.md#estimand). It is also why adding covariates without a causal argument
(Topic 32) is not "being careful".

**Nested-model comparison (partial F).**

$$F = \frac{(\mathrm{RSS}_0 - \mathrm{RSS}_1)/(p_1 - p_0)}{\mathrm{RSS}_1/(n-p_1)}
\ \sim\ F_{p_1-p_0,\; n-p_1}. \tag{11.6}$$

where $F$ is the F statistic, $\mathrm{RSS}_0$ and $\mathrm{RSS}_1$ the [residual](glossary.md#residual)
sums of squares of the smaller and the larger model, $p_0 < p_1$ their numbers
of coefficients, and $F_{a,b}$ the [F distribution](glossary.md#f-distribution) with $a$ and $b$ degrees of
freedom. The numerator is the drop in unexplained variation per added
coefficient; the denominator is $\hat\sigma^2$ of the larger model.

**Variance explained.**

$$R^2 = 1 - \frac{\mathrm{RSS}}{\mathrm{TSS}}, \qquad
R^2_{\text{adj}} = 1 - \frac{\mathrm{RSS}/(n-p)}{\mathrm{TSS}/(n-1)}. \tag{11.7}$$

where $\mathrm{RSS} = \sum_i (y_i - \hat y_i)^2$ is the residual sum of squares,
$\mathrm{TSS} = \sum_i (y_i - \bar y)^2$ the total sum of squares, $R^2$ the
fraction of variance explained, and $R^2_{\text{adj}}$ the version that divides
each by its degrees of freedom.

$R^2$ never decreases when predictors are added, so it cannot be used for model
selection; $R^2_{\text{adj}}$ penalises $p$ but is still not a validation metric
(Topic 31).

**Two intervals that are constantly confused.** For a new point $\mathbf{x}_0$:

$$\text{CI for the mean: } \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{\mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}, \tag{11.8}$$

$$\text{PI for an observation: } \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{1 + \mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}. \tag{11.9}$$

where $\mathbf{x}_0$ is the covariate vector of the new point,
$\hat y_0 = \mathbf{x}_0^\top\hat{\boldsymbol\beta}$ its prediction,
$t_{1-\alpha/2,n-p}$ the t [quantile](glossary.md#quantile) with $n - p$ degrees of freedom, and
$\hat\sigma$ the residual SD from (11.4).

The extra $1$ in (11.9) is the irreducible noise of a single new observation.
The [prediction interval](glossary.md#prediction-interval) does **not** shrink to zero as $n \to \infty$.

**[Leverage](glossary.md#leverage-and-cooks-distance), residuals, influence.**

$$h_{ii} = \mathbf{x}_i^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_i,
\qquad r_i = \frac{e_i}{\hat\sigma\sqrt{1-h_{ii}}}, \tag{11.10}$$

$$D_i = \frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}
\quad\text{(Cook's distance).} \tag{11.11}$$

where $\mathbf{x}_i$ is row $i$ of $\mathbf{X}$, $h_{ii}$ its *leverage* (how
far $\mathbf{x}_i$ sits from the centre of the covariates; the $h_{ii}$ sum to
$p$), $e_i = y_i - \hat y_i$ the raw residual, $r_i$ the *standardised residual*
(the residual divided by its own SD), and $D_i$ *Cook's distance* (how much the
fitted values move when observation $i$ is deleted).

![Intervals and influence](docs/figures/topics/t11_ci_pi_influence.png)

*Left: the narrow band is where the mean line could be (11.8); the wide band is where a new observation will land (11.9). Right: one point far out in $x$ (high leverage) with a residual drags the fit; Cook's distance flags it.*

Rules of thumb: flag $h_{ii} > 2p/n$ and $D_i > 4/n$. Note the two are distinct -
high leverage means unusual *predictors*, large residual means unusual
*outcome*; influence requires both.

**Collinearity.**

$$\mathrm{VIF}_j = \frac{1}{1 - R_j^2}, \tag{11.12}$$

where $R_j^2$ is from regressing $x_j$ on the other predictors. $\mathrm{VIF}_j$
multiplies $\operatorname{Var}(\hat\beta_j)$. [VIF](glossary.md#variance-inflation-factor) $> 10$ ($R_j^2 > 0.9$) is
serious. Perfect collinearity makes $\mathbf{X}^\top\mathbf{X}$ singular - this
is exactly what happens when batch is confounded with condition, and it is the
algebraic form of "the design cannot answer the question".

**Nonlinearity via basis expansion.** [Linear models](glossary.md#linear-regression) are linear *in the
parameters*, not in the covariates. With a [spline](glossary.md#spline) basis $\{B_k\}$:

$$\mathbb{E}[y \mid x] = \beta_0 + \sum_{k=1}^{K}\beta_k B_k(x). \tag{11.13}$$

where $B_1(x), \dots, B_K(x)$ are $K$ fixed curves in $x$ (for a spline,
smooth cubic pieces joined at points called *knots*), $\beta_k$ their
coefficients, and $K$ the number of basis functions, which sets how wiggly the
fitted curve can be.

Natural cubic splines constrain the fit to be linear beyond the boundary knots,
which controls the wild tail behaviour of unrestricted polynomials. This is the
right way to model dose-response and time courses (Topic 28).

**Centering changes interpretation, not fit.** In $y = \beta_0 + \beta_1 x_1 +
\beta_2 x_2 + \beta_3 x_1x_2$, $\beta_1$ is the effect of $x_1$ **when
$x_2 = 0$**. If $x_2 = 0$ is outside the observed range, $\beta_1$ is an
extrapolation. Centering $x_2$ at its mean makes $\beta_1$ the effect at the
average $x_2$ - usually what you meant.

### Assumptions, in order of how much they matter

1. **[Independence](glossary.md#independence-of-observations)**: violation is catastrophic and invisible in residual plots.
   Fix by design or with Topic 14.
2. **Correct mean structure (linearity)**: biases the estimate itself.
3. **Homoscedasticity**: biases standard errors; fix with (5.14) or weights.
4. **Normality of residuals**: least important; the [CLT](glossary.md#central-limit-theorem) (4.5) handles it for
   inference on $\hat\beta$ at moderate $n$.

### Diagnostics

`plot(lm_fit)` gives all four you need: residuals vs fitted (linearity),
Q-Q (normality), scale-location ([heteroscedasticity](glossary.md#heteroscedasticity)), residuals vs leverage with
Cook's contours (influence). Inspect the design matrix with `qr(X)$rank` before
fitting $G$ feature-wise models - a rank-deficient design fails identically for
all 20,000 genes.

### Decision rules

1. Write the design matrix and check its rank first.
2. Choose covariates from a causal diagram (Topic 32), not from stepwise
   selection, which invalidates all subsequent [p-values](glossary.md#p-value).
3. Centre continuous predictors involved in [interactions](glossary.md#interaction).
4. Prefer robust SEs (5.14) over dropping data when variance is non-constant.

## Topic 12: ANOVA, factorial designs, and contrasts

**Module:** `core/12_anova_and_contrasts`

### The question

With three or more groups, which comparisons actually encode the biology? The
omnibus "are they all equal?" is rarely the scientific question.

### Key equations

**The sum-of-squares decomposition.** With $k$ groups, $n_j$ per group,
$N = \sum n_j$:

$$\underbrace{\sum_{j}\sum_{i}(y_{ij}-\bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{total}}}
= \underbrace{\sum_j n_j(\bar{y}_j - \bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{between}}}
+ \underbrace{\sum_j\sum_i (y_{ij}-\bar{y}_j)^2}_{\mathrm{SS}_{\text{within}}}. \tag{12.1}$$

This is Pythagoras in $\mathbb{R}^N$: the two right-hand terms are orthogonal
projections. The omnibus test is their ratio of mean squares:

$$F = \frac{\mathrm{SS}_{\text{between}}/(k-1)}{\mathrm{SS}_{\text{within}}/(N-k)}
\ \sim\ F_{k-1,\,N-k}. \tag{12.2}$$

For $k=2$, $F = t^2$ exactly - [ANOVA](glossary.md#anova) is the [linear model](glossary.md#linear-regression) of (7.5) again.

**[Contrasts](glossary.md#contrast)** are where the science lives. A contrast is a weighted combination
of group means with weights summing to zero:

$$L = \sum_{j=1}^{k} c_j \mu_j, \quad \sum_j c_j = 0; \qquad
\hat{L} = \sum_j c_j \bar{y}_j, \quad
\widehat{\operatorname{Var}}(\hat L) = \hat\sigma^2\sum_j \frac{c_j^2}{n_j}. \tag{12.3}$$

where $k$ is the number of groups, $\mu_j$ and $\bar y_j$ the true and sample
mean of group $j$, $n_j$ its size, $c_j$ the contrast weights, $\hat\sigma^2$ the
residual variance and $N$ the total sample size. Example: $c = (1, -1/2, -1/2)$
compares group 1 with the average of groups 2 and 3.

![Contrasts](docs/figures/topics/t12_contrasts.png)

*One experiment, three questions: each contrast is a set of weights on the four group means, with its own estimate and interval. The trend contrast uses all groups at once.*

Then $t = \hat L/\widehat{\operatorname{SE}}(\hat L) \sim t_{N-k}$. The
zero-sum requirement is what makes $L$ invariant to the grand mean, so it
estimates a *difference* rather than a level.

Useful contrast vectors for $k=4$ ordered dose groups
$(0, 1, 2, 3)$:

| Purpose | $\mathbf{c}$ |
|---|---|
| Treated vs control | $(-1, 1/3, 1/3, 1/3)$ |
| Highest vs lowest | $(-1, 0, 0, 1)$ |
| Linear trend | $(-3, -1, 1, 3)$ |
| Quadratic trend | $(1, -1, -1, 1)$ |

Two contrasts are **orthogonal** when $\sum_j c_j d_j / n_j = 0$; orthogonal
contrasts partition $\mathrm{SS}_{\text{between}}$ into independent pieces and
their tests are uncorrelated.

**Coding schemes determine what the intercept means.**

- *Treatment (dummy) coding*, R's default: $\beta_0 = \mu_{\text{reference}}$
  and $\beta_j = \mu_j - \mu_{\text{reference}}$.
- *Sum-to-zero coding*: $\beta_0 = \bar\mu$ (unweighted grand mean) and
  $\beta_j = \mu_j - \bar\mu$. Required for Type III SS to be interpretable.
- *Helmert*: each level vs the mean of preceding levels.

The fitted values are identical under all codings; only the parameter meanings
change. Reporting "the effect of treatment" without stating the coding is
ambiguous.

**Factorial designs and [interaction](glossary.md#interaction).** For factors $A$ (levels $a$) and $B$
(levels $b$):

$$\mathbb{E}[y_{ijk}] = \mu + \alpha_i + \beta_j + (\alpha\beta)_{ij}. \tag{12.4}$$

The interaction is a *difference of differences*:

$$(\alpha\beta)_{ij} \ \text{captures} \
\big(\mu_{11} - \mu_{12}\big) - \big(\mu_{21} - \mu_{22}\big). \tag{12.5}$$

where $\mu_{ij}$ is the mean at level $i$ of $A$ and level $j$ of $B$: the
interaction is how much the effect of $B$ changes between the levels of $A$.

![Interaction](docs/figures/glossary/interaction.png)

*Left: parallel lines, the drug adds the same amount in both [genotypes](glossary.md#genotype). Right: the lines are not parallel, the effect of the drug depends on genotype; that difference of differences is the interaction.*

**When an interaction is present, a "main effect" is an average over the levels
of the other factor**, which may correspond to no real condition. Report
simple (conditional) effects instead.

The efficiency argument for factorials: in a $2\times2$ design with $N$ units,
every unit is used for *both* main effects. The main effect of $A$ compares the
$N/2$ units at each level of $A$, so

$$\operatorname{Var}\big(\hat\alpha_{\text{factorial}}\big) = \sigma^2\Big(\frac{1}{N/2} + \frac{1}{N/2}\Big) = \frac{4\sigma^2}{N}, \qquad
\operatorname{Var}\big(\hat\alpha_{\text{separate}}\big) = \sigma^2\Big(\frac{1}{N/4} + \frac{1}{N/4}\Big) = \frac{8\sigma^2}{N} \tag{12.5a}$$

where $\hat\alpha$ is the estimated main effect of $A$ (assuming no
interaction) and "separate" means spending the same $N$ units on two
one-factor experiments of $N/2$ each. The factorial halves the [variance](glossary.md#variance), which
is the same as doubling the sample size, and gets the interaction for free.

**Types of sums of squares.** The sum of squares of a term is the drop in
[residual](glossary.md#residual) sum of squares when that term is added to a model:

$$\mathrm{SS}(B \mid A) = \mathrm{RSS}(y \sim A) - \mathrm{RSS}(y \sim A + B) \tag{12.5b}$$

where $\mathrm{RSS}(y \sim A)$ is the residual sum of squares of the model with
$A$ only. The three "types" differ only in which terms are already in the model
before the term is added. For unbalanced designs the order of terms matters:

- **Type I (sequential):** $\mathrm{SS}(A)$, then $\mathrm{SS}(B\mid A)$, then
  $\mathrm{SS}(AB \mid A,B)$. Depends on order. Appropriate when there is a
  genuine hierarchy (e.g. block before treatment).
- **Type II:** each main effect adjusted for the other main effects but not
  interactions. Most powerful when interactions are absent.
- **Type III:** each term adjusted for all others including interactions.
  Requires sum-to-zero contrasts to be meaningful; with treatment coding it
  tests hypotheses nobody wants.

The honest framing: stop arguing about SS types and instead write down the two
models you want to compare with (11.6), plus the contrasts you care about.

**[Effect sizes](glossary.md#effect-size).** $\eta^2 = \mathrm{SS}_{\text{between}}/\mathrm{SS}_{\text{total}}$
is [biased](glossary.md#bias) upward; $\omega^2$ corrects it:

$$\omega^2 = \frac{\mathrm{SS}_{\text{between}} - (k-1)\mathrm{MS}_{\text{within}}}
{\mathrm{SS}_{\text{total}} + \mathrm{MS}_{\text{within}}}. \tag{12.6}$$

**Post-hoc multiplicity.** Tukey's HSD controls [FWER](glossary.md#family-wise-error-rate) across all $\binom{k}{2}$
pairwise comparisons using the studentised range distribution $q_{k,N-k}$:

$$\bar{y}_i - \bar{y}_j \pm \frac{q_{1-\alpha;\,k,\,N-k}}{\sqrt{2}}\,
\hat\sigma\sqrt{\frac{1}{n_i}+\frac{1}{n_j}}. \tag{12.7}$$

Dunnett's test is more powerful when all comparisons are against a single
control. For a handful of pre-specified contrasts, Holm (8.4) is simplest and
valid.

**"Significant in one group, not in the other."** To compare an effect
between two independent subgroups,

$$z = \frac{\hat\beta_1 - \hat\beta_2}{\sqrt{\text{SE}_1^2 + \text{SE}_2^2}}. \tag{12.8}$$

where $\hat\beta_g$ is the effect estimated within subgroup $g$ with standard
error $\text{SE}_g$; in a single model this is the test of the interaction.
A significant effect in one subgroup and a non-significant one in the other
is not evidence that the effects differ (Gelman and Stern 2006).

### Decision rules

1. Pre-specify contrasts. An omnibus F followed by all-pairs testing is rarely
   the best use of the data.
2. Check the interaction before interpreting main effects.
3. For ordered doses, a trend contrast has far more [power](glossary.md#power) than all-pairs tests.
4. Balance your design when you can; it makes contrasts orthogonal and makes the
   SS-type question disappear.

## Topic 13: Generalised linear models

**Module:** `core/13_generalized_linear_models`

### The question

The outcome is a count, a proportion, or a binary indicator. Its [variance](glossary.md#variance)
depends on its mean and its range is bounded. How do we keep the linear-model
machinery?

### Model

A [GLM](glossary.md#generalised-linear-model) has three components:

1. **Random:** $Y_i$ from an exponential-family distribution,

$$f(y;\theta,\varphi) = \exp\!\left\{\frac{y\theta - b(\theta)}{a(\varphi)} + c(y,\varphi)\right\}, \tag{13.1}$$

with the two facts that make everything work:

$$\mathbb{E}[Y] = b'(\theta) = \mu, \qquad
\operatorname{Var}(Y) = b''(\theta)\,a(\varphi) = V(\mu)\,a(\varphi). \tag{13.2}$$

where $y$ is one observation, $f$ its pmf or density, $\theta$ the *natural
parameter* (the mean on a transformed scale), $\varphi$ (phi) the *[dispersion](glossary.md#dispersion)
parameter*, $b(\theta)$ the *cumulant function* whose derivatives $b'$ and $b''$
give the mean and variance, $a(\varphi)$ a scale factor ($a = 1$ for [Poisson](glossary.md#poisson-distribution)
and [binomial](glossary.md#binomial-distribution), $a = \sigma^2$ for the normal), $c(y,\varphi)$ a normalising term
free of $\theta$, and $V(\mu)$ the *variance function*, the variance written as
a function of the mean. Example: the Poisson has $\theta = \log\mu$ and
$b(\theta) = e^{\theta}$, so $b'(\theta) = b''(\theta) = \mu$ and $V(\mu) = \mu$.

2. **Systematic:** $\eta_i = \mathbf{x}_i^\top\boldsymbol\beta$.
3. **Link:** $g(\mu_i) = \eta_i$.

| Family | $V(\mu)$ | Canonical link | Coefficient means |
|---|---|---|---|
| [Gaussian](glossary.md#normal-distribution) | $1$ | identity | mean difference |
| Binomial | $\mu(1-\mu)$ | logit | log [odds ratio](glossary.md#logistic-regression-and-odds-ratio) |
| Poisson | $\mu$ | log | log rate ratio |
| Neg. binomial | $\mu + \phi\mu^2$ | log | [log fold change](glossary.md#fold-change-and-log-fold-change) |
| Gamma | $\mu^2$ | inverse (log in practice) | log ratio of means |

### Key equations

**Fitting: iteratively reweighted [least squares](glossary.md#least-squares).** Define the working response
and weights

$$z_i = \eta_i + (y_i - \mu_i)\,g'(\mu_i), \qquad
w_i = \frac{1}{g'(\mu_i)^2 V(\mu_i)}, \tag{13.3}$$

and iterate weighted least squares to convergence:

$$\boldsymbol\beta^{(t+1)} = (\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{W}\mathbf{z}. \tag{13.4}$$

where $\eta_i = \mathbf{x}_i^\top\boldsymbol\beta$ is the linear predictor,
$\mu_i = g^{-1}(\eta_i)$ the current fitted mean, $g'$ the derivative of the
link, $z_i$ the *working response* ($y_i$ mapped to the link scale by a
first-order Taylor step), $w_i$ its *working weight* (the inverse of its
approximate variance on that scale), $\mathbf{W} = \operatorname{diag}(w_1, \dots, w_n)$,
$\mathbf{z} = (z_1, \dots, z_n)^\top$, and $t$ the iteration number.

Equation (13.4) is Fisher scoring, and it shows a GLM is a *weighted* linear
model applied to a locally linearised response. At convergence,

$$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = a(\varphi)(\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}. \tag{13.5}$$

where $\mathbf{W}$ holds the working weights of (13.3) at convergence and
$a(\varphi)$ the dispersion factor of (13.2).

**Logistic regression.**

$$\log\frac{\pi_i}{1-\pi_i} = \mathbf{x}_i^\top\boldsymbol\beta
\iff \pi_i = \frac{1}{1 + e^{-\mathbf{x}_i^\top\boldsymbol\beta}}. \tag{13.6}$$

where $\pi_i$ is the probability that observation $i$ is a "success",
$\pi_i/(1-\pi_i)$ its odds, $\log$ of that the *logit*, and
$\mathbf{x}_i^\top\boldsymbol\beta$ the linear predictor.

![GLM families and the logistic curve](docs/figures/topics/t13_glm.png)

*Left: each family is a rule for how the variance grows with the mean. Right: logistic regression fits a probability that stays between 0 and 1; each unit of $x$ multiplies the odds by $e^{\beta_1}$.*

$e^{\beta_j}$ is an **odds ratio** per unit increase in $x_j$, conditional on the
other [covariates](glossary.md#covariate). Two warnings: (i) odds ratios are *not* risk ratios unless the
outcome is rare - for a 40% baseline risk, an OR of 2 is a risk ratio of about
1.43; (ii) unlike [linear models](glossary.md#linear-regression), logistic coefficients are **non-collapsible**:
$\beta_j$ changes when you add a covariate even if that covariate is not a
[confounder](glossary.md#confounder). Do not read a shift in the OR as evidence of confounding.

**Separation.** If a covariate perfectly predicts the outcome, the MLE diverges
($|\hat\beta| \to \infty$) and the SE explodes. This is common with small $n$ and
rare outcomes. The fix is **Firth's penalised [likelihood](glossary.md#likelihood-and-maximum-likelihood)**, which adds the
Jeffreys prior:

$$\ell^{*}(\boldsymbol\beta) = \ell(\boldsymbol\beta) + \tfrac12\log\big|\mathcal{I}(\boldsymbol\beta)\big|, \tag{13.7}$$

removing the first-order [bias](glossary.md#bias) and always producing finite estimates.

**Poisson regression with an [offset](glossary.md#offset).** Counts observed over different exposures
([library size](glossary.md#library-size), callable bases, person-time, total cells) model a *rate*:

$$\log\mathbb{E}[Y_i] = \log t_i + \mathbf{x}_i^\top\boldsymbol\beta. \tag{13.8}$$

where $Y_i$ is the count for observation $i$, $t_i$ its exposure (library
size, person-time), and $\mathbf{x}_i^\top\boldsymbol\beta$ the linear predictor;
the model says $\mathbb{E}[Y_i]/t_i$, the rate, is $e^{\mathbf{x}_i^\top\boldsymbol\beta}$.

The $\log t_i$ term has a **fixed coefficient of 1**: that is what makes it an
offset rather than a covariate, and it is what converts counts into rates.
Putting $\log t_i$ in as a free covariate answers a different question.

**[Overdispersion](glossary.md#overdispersion).** Estimate it from the Pearson statistic:

$$\hat\varphi = \frac{1}{n-p}\sum_{i=1}^{n}\frac{(y_i-\hat\mu_i)^2}{V(\hat\mu_i)}. \tag{13.9}$$

where $\hat\mu_i$ is the fitted mean of observation $i$, $V(\hat\mu_i)$ the
variance the model expects there (13.2), and $n - p$ the residual degrees of
freedom. $\hat\varphi \approx 1$ means the variance is as the model assumes.

If $\hat\varphi \gg 1$, Poisson [standard errors](glossary.md#standard-error) are too small by a factor
$\sqrt{\hat\varphi}$. Two principled responses:

- **Quasi-Poisson:** keep $\hat\mu$, multiply all variances by $\hat\varphi$.
  Variance is $\varphi\mu$ - linear in the mean.
- **[Negative binomial](glossary.md#negative-binomial-distribution):** a genuine likelihood with variance $\mu + \phi\mu^2$ -
  quadratic in the mean. This is what RNA-seq needs, and why `edgeR`/`DESeq2`
  are NB-based (Topic 20).

**[Zero inflation](glossary.md#zero-inflation).** A zero-inflated model separates a structural-zero
process from the count process:

$$\Pr(Y=0) = \pi + (1-\pi)f(0;\mu), \qquad
\Pr(Y=y) = (1-\pi)f(y;\mu),\ y>0. \tag{13.10}$$

where $\pi$ is the probability of a *structural zero* (a zero from a separate
"off" process, for example a gene not expressed at all in that cell type),
$f(y;\mu)$ the count distribution (Poisson or NB) with mean $\mu$, and
$f(0;\mu)$ its chance of a *sampling zero*. A *hurdle* model instead sets
$\Pr(Y = 0) = \pi$ and spreads the rest over the positive counts,
$\Pr(Y = y) = (1-\pi) f(y;\mu) / (1 - f(0;\mu))$ for $y > 0$.

Fit one only if you can name the biological mechanism generating structural
zeros. In droplet [scRNA-seq](glossary.md#single-cell-data), [UMI](glossary.md#umi) counts are generally well described by an NB
without zero inflation - the excess zeros are explained by low $\mu$ plus
sampling, and adding a spurious $\pi$ costs [power](glossary.md#power).

**Three tests, one hypothesis.** For $H_0: \boldsymbol\beta_S = \mathbf{0}$:

$$\text{Wald: } \hat{\boldsymbol\beta}_S^\top\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}_S)^{-1}\hat{\boldsymbol\beta}_S, \quad
\text{LRT: } 2\big(\ell_1 - \ell_0\big), \quad
\text{Score: } U(\boldsymbol\beta_0)^\top\mathcal{I}^{-1}U(\boldsymbol\beta_0), \tag{13.11}$$

where $\boldsymbol\beta_S$ is the subset $S$ of coefficients being tested,
$|S|$ how many there are, $\ell_1$ and $\ell_0$ the maximised log-likelihoods
with and without them, $U$ the score and $\mathcal{I}$ the information from
(4.10) evaluated at the null fit $\boldsymbol\beta_0$, and $\chi^2_{|S|}$ the
[chi-squared distribution](glossary.md#chi-square-distribution) with $|S|$ [degrees of freedom](glossary.md#degrees-of-freedom). Wald measures how far
the estimate is from 0, the LRT how much higher the log-likelihood climbs, and
the score test how steep the log-likelihood is at the null.

Under $H_0$ all three are approximately $\chi^2_{|S|}$ (the $\dot\sim$ in older texts). They agree asymptotically but not in finite
samples: **prefer the LRT**, which is invariant to reparameterisation and far
better behaved under near-separation, where the [Wald test](glossary.md#wald-and-likelihood-ratio-tests) can lose power
entirely (the Hauck-Donner effect).

**[Deviance](glossary.md#deviance).**

$$D = 2\big(\ell_{\text{saturated}} - \ell_{\text{model}}\big). \tag{13.12}$$

where $D$ is the deviance, $\ell_{\text{model}}$ the maximised log-likelihood
of the fitted model, and $\ell_{\text{saturated}}$ that of a model with one
parameter per observation, which reproduces every $y_i$ exactly. $D$ is the
GLM version of the [residual](glossary.md#residual) sum of squares: for a normal model with known
$\sigma^2$, $D = \mathrm{RSS}/\sigma^2$. Deviance residuals
$d_i = \operatorname{sign}(y_i - \hat\mu_i)\sqrt{D_i}$, where $D_i$ is
observation $i$'s share of $D = \sum_i D_i$, are the right residuals to plot
for a GLM; raw residuals are [heteroscedastic](glossary.md#heteroscedasticity) by
construction.

### Decision rules

1. Choose the family from the outcome's support and mean-variance relationship
   (3.6), and the link from the [estimand](glossary.md#estimand) you want to report.
2. Counts with varying exposure require an offset (13.8), always.
3. Check (13.9). Overdispersed counts modelled as Poisson produce dramatically
   anticonservative [p-values](glossary.md#p-value).
4. Report both scales: the odds/rate ratio *and* a predicted probability or rate
   at meaningful covariate values.

## Topic 14: Mixed, multilevel, and repeated-measures models

**Module:** `core/14_mixed_models`

### The question

Observations cluster - cells in donors, visits in patients, samples in centres,
mice in litters. How do we get [standard errors](glossary.md#standard-error) that reflect the real number of
independent units (1.5)?

### Model

$$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \mathbf{Z}\mathbf{b} + \boldsymbol\varepsilon,
\qquad \mathbf{b}\sim\mathcal{N}(\mathbf{0},\mathbf{G}),\quad
\boldsymbol\varepsilon\sim\mathcal{N}(\mathbf{0},\mathbf{R}), \quad \mathbf{b}\perp\boldsymbol\varepsilon. \tag{14.1}$$

where $\mathbf{X}$ holds the fixed-effect [covariates](glossary.md#covariate) and $\boldsymbol\beta$ their
coefficients (the population-level question), $\mathbf{Z}$ the random-effect
design (which cluster each row belongs to), $\mathbf{b}$ the [random effects](glossary.md#fixed-and-random-effects) (one
deviation per cluster, for example per donor), $\mathbf{G}$ their [covariance](glossary.md#covariance)
matrix, $\mathbf{R}$ the covariance matrix of the [residual](glossary.md#residual) errors
$\boldsymbol\varepsilon$, and $\perp$ "independent of".

![Random intercepts](docs/figures/glossary/mixed_model.png)

*Each mouse has its own baseline $b_i$ around the population line; the mixed model estimates both the line and how much the baselines vary.*

### Key equations

**Marginal covariance**: the whole point of the model:

$$\operatorname{Var}(\mathbf{y}) = \mathbf{V} = \mathbf{Z}\mathbf{G}\mathbf{Z}^\top + \mathbf{R}. \tag{14.2}$$

where $\mathbf{V}$ is the covariance matrix of all observations, made of the
random-effect part $\mathbf{Z}\mathbf{G}\mathbf{Z}^\top$ (observations sharing a
cluster share its random effect) and the residual part $\mathbf{R}$.

For a random intercept with $\mathbf{G} = \sigma_b^2\mathbf{I}$ and
$\mathbf{R} = \sigma_e^2\mathbf{I}$, $\mathbf{V}$ is block-diagonal:
within a cluster every pair of observations has covariance $\sigma_b^2$, hence
[correlation](glossary.md#correlation)

$$\mathrm{ICC} = \rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}, \tag{14.3}$$

where $\sigma_b^2$ is the between-cluster (for example between-donor)
[variance](glossary.md#variance) and $\sigma_e^2$ the within-cluster variance.

This is exactly (1.7). A [mixed model](glossary.md#mixed-model) is the formal machinery that turns (1.5)
into correct standard errors automatically.

**Estimation.** Given $\mathbf{V}$, the fixed effects are generalised least
squares:

$$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{V}^{-1}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{V}^{-1}\mathbf{y},
\qquad \operatorname{Var}(\hat{\boldsymbol\beta}) = (\mathbf{X}^\top\mathbf{V}^{-1}\mathbf{X})^{-1}. \tag{14.4}$$

Variance components are estimated by **REML**, which maximises the [likelihood](glossary.md#likelihood-and-maximum-likelihood) of
error contrasts $\mathbf{A}^\top\mathbf{y}$ with $\mathbf{A}^\top\mathbf{X}=\mathbf{0}$,
removing the downward [bias](glossary.md#bias) that ML has for variance parameters (the same
$n$ vs $n-1$ issue as (5.2), generalised). **Consequence:** REML fits with
*different fixed effects* are not comparable by likelihood ratio. Refit with ML
before doing an LRT on fixed effects.

**Partial pooling and BLUPs.** The predicted random effect is

$$\hat{\mathbf{b}} = \mathbf{G}\mathbf{Z}^\top\mathbf{V}^{-1}(\mathbf{y}-\mathbf{X}\hat{\boldsymbol\beta}), \tag{14.5}$$

which for a simple random intercept with $n_j$ observations in cluster $j$
reduces to a shrinkage-weighted deviation:

$$\hat{b}_j = \underbrace{\frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2/n_j}}_{\text{shrinkage factor } \lambda_j}\;
\big(\bar{y}_j - \mathbf{x}_j^\top\hat{\boldsymbol\beta}\big). \tag{14.6}$$

where $\hat b_j$ is the predicted random effect of cluster $j$, $\bar y_j$ its
raw mean, $\mathbf{x}_j^\top\hat{\boldsymbol\beta}$ the mean the fixed effects
predict for it, and $\lambda_j$ (lambda), between 0 and 1, the fraction of the
raw deviation that is kept: close to 1 when $n_j$ is large or $\sigma_e^2$ small,
close to 0 when the cluster has little data.

![Partial pooling](docs/figures/topics/t14_partial_pooling.png)

*Arrows go from each cluster's raw mean to its partially pooled estimate (14.6): clusters with few observations move a lot, clusters with many barely move.*

Small clusters ($n_j$ small) are [shrunk](glossary.md#shrinkage-and-empirical-bayes) hard toward the population mean; large
clusters are trusted. This is empirical Bayes (Topic 33) in disguise, and it is
exactly the mechanism by which `limma` borrows strength across genes.

**[Degrees of freedom](glossary.md#degrees-of-freedom).** The null distribution of a fixed-effect t-statistic is
not exactly $t$ with any integer df. Two corrections matter:

- **Satterthwaite:** matches moments of the estimated variance,

  $$\nu \approx \frac{2\,\big[\widehat{\operatorname{Var}}(\hat\beta_j)\big]^2}{\operatorname{Var}\big[\widehat{\operatorname{Var}}(\hat\beta_j)\big]} \tag{14.6a}$$

  where the numerator is the squared estimated variance of the coefficient and
  the denominator how much that variance estimate itself would vary between
  experiments. A variance estimated from 3 donors varies a lot, so $\nu$ is
  small and the t reference distribution has heavy tails.
- **Kenward-Roger:** additionally inflates $\operatorname{Var}(\hat{\boldsymbol\beta})$
  to account for estimating $\mathbf{V}$; the better choice for small,
  unbalanced designs.

Without a correction, [p-values](glossary.md#p-value) from GLMM/LMM software using a $z$
approximation are **anticonservative with few clusters**. Rule of thumb: with
fewer than ~8 clusters per arm, a random-effect variance is poorly estimated;
consider a fixed-effect blocking factor instead.

**Subject-specific vs population-average.** In a GLMM with a nonlinear link, the
conditional (subject-specific) coefficient is **not** the marginal
(population-average) coefficient. For a logistic random-intercept model:

$$\beta^{\text{marginal}} \approx \frac{\beta^{\text{conditional}}}
{\sqrt{1 + 0.346\,\sigma_b^2}}. \tag{14.7}$$

where $\beta^{\text{conditional}}$ is the log [odds ratio](glossary.md#logistic-regression-and-odds-ratio) for a given cluster,
$\beta^{\text{marginal}}$ the log odds ratio averaged over the population, and
$\sigma_b^2$ the random-intercept variance; $0.346 = (16\sqrt3/15\pi)^2$ comes
from approximating the logistic curve by a normal cdf.

GEE estimates the marginal effect directly; GLMM estimates the conditional one.
Say which you mean. (For identity and log links the two coincide, which is why
this trap is invisible in linear and [Poisson](glossary.md#poisson-distribution) models.)

**GEE.** Specify only the mean and a *working* correlation $\mathbf{R}(\alpha)$;
the sandwich [estimator](glossary.md#estimator) (5.14, cluster version) gives valid SEs even if the
working correlation is wrong:

$$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = \mathbf{A}^{-1}
\left(\sum_{j=1}^{J}\mathbf{D}_j^\top\mathbf{V}_j^{-1}\mathbf{e}_j\mathbf{e}_j^\top\mathbf{V}_j^{-1}\mathbf{D}_j\right)\mathbf{A}^{-1}. \tag{14.8}$$

where $J$ is the number of clusters, $\boldsymbol\mu_j$ the fitted means of
cluster $j$, $\mathbf{D}_j = \partial\boldsymbol\mu_j / \partial\boldsymbol\beta$
their derivatives with respect to the coefficients, $\mathbf{V}_j$ the working
covariance of cluster $j$, $\mathbf{e}_j = \mathbf{y}_j - \boldsymbol\mu_j$ its
residuals, and $\mathbf{A} = \sum_j \mathbf{D}_j^\top\mathbf{V}_j^{-1}\mathbf{D}_j$.
The outer $\mathbf{A}^{-1}$ terms are the "bread" (the model-based variance);
the middle sum, the "meat", replaces the assumed covariance by the observed
residual products $\mathbf{e}_j\mathbf{e}_j^\top$.

This robustness requires **many clusters** ($J \ge 40$ is the usual guidance);
with 6 donors the sandwich is badly biased and a mixed model is safer.

**Singular fits.** When $\hat\sigma_b^2 \to 0$ the fit is on the boundary. This
usually means: too few clusters, an over-specified random-effects structure
(random slopes you cannot identify), or genuinely negligible clustering.
Simplify the random structure; do not simply ignore the warning.

Note also that testing $H_0:\sigma_b^2=0$ puts the null on the boundary of the
parameter space, so the LRT statistic is **not** $\chi^2_1$ but a 50:50 mixture
$\tfrac12\chi^2_0 + \tfrac12\chi^2_1$; using $\chi^2_1$ makes the test
conservative by a factor of two in the p-value.

**The [pseudobulk](glossary.md#pseudobulk) alternative.** For balanced designs, aggregating within cluster
and analysing the $J$ cluster-level summaries is simple, robust and often has
*identical* [power](glossary.md#power) to the mixed model. This is why pseudobulk aggregation is the
recommended default for multi-sample single-cell differential
expression.[^sc1][^sc2][^sc3]

### Decision rules

1. Enumerate every level of clustering before modelling. The random effects are
   determined by the design, not by model fit.
2. Fixed blocking effects when clusters are few and you only want to adjust;
   random effects when clusters are many, are a sample from a population, or you
   want to predict cluster values.
3. Use Satterthwaite/Kenward-Roger df, and never trust $z$-based GLMM p-values
   with few clusters.
4. When in doubt with a simple design, aggregate to the cluster level - it is
   transparent and nearly always valid.

## Topic 15: Missing data, censoring, and measurement limits

**Module:** `core/15_missing_data_and_censoring`

### The question

A blank cell in a proteomics matrix could mean "below detection", "peptide not
identified this run", or "sample failed". These require different models, and
`na.rm = TRUE` assumes the most optimistic one.[^md1]

### Key equations

Let $\mathbf{Y} = (\mathbf{Y}_{\text{obs}}, \mathbf{Y}_{\text{mis}})$ and let
$\mathbf{M}$ be the missingness indicator matrix.

$$\textbf{MCAR: } \Pr(\mathbf{M}\mid\mathbf{Y},\boldsymbol\psi) = \Pr(\mathbf{M}\mid\boldsymbol\psi). \tag{15.1}$$

$$\textbf{MAR: } \Pr(\mathbf{M}\mid\mathbf{Y},\boldsymbol\psi) = \Pr(\mathbf{M}\mid\mathbf{Y}_{\text{obs}},\boldsymbol\psi). \tag{15.2}$$

$$\textbf{MNAR: } \Pr(\mathbf{M}\mid\mathbf{Y},\boldsymbol\psi) \ \text{depends on } \mathbf{Y}_{\text{mis}}. \tag{15.3}$$

where $\mathbf{Y}_{\text{obs}}$ are the values we see, $\mathbf{Y}_{\text{mis}}$
the values that exist but are missing, $\mathbf{M}$ holds a 1 for every missing
entry and a 0 otherwise, and $\boldsymbol\psi$ (psi) are the parameters of the
process that causes missingness. In words: MCAR, missingness is unrelated to
any values; MAR, it depends only on values we can see; MNAR, it depends on the
missing values themselves (a protein is missing *because* its abundance is
low).

![Missingness mechanisms](docs/figures/topics/t15_missingness.png)

*The same 4,000 values under three mechanisms. Under MCAR the observed values look like all values; under MAR and MNAR the observed mean is biased, and under MNAR nothing in the observed data reveals by how much.*

Under MCAR, complete-case analysis is unbiased but wasteful. Under MAR, it is
[biased](glossary.md#bias) in general, but likelihood-based methods and multiple imputation that
*condition on the variables driving missingness* are valid. Under MNAR, **no
method is valid without an untestable assumption** - you can only do sensitivity
analysis. Critically, **MAR vs MNAR cannot be distinguished from the observed
data**; it is an assumption you argue for, not test.

**Multiple imputation and Rubin's rules.** Generate $M$ completed datasets,
analyse each, then combine:

$$\bar{Q} = \frac{1}{M}\sum_{m=1}^{M} \hat{Q}_m \qquad \text{(pooled estimate)}, \tag{15.4}$$

$$\bar{U} = \frac{1}{M}\sum_m U_m \ \text{(within-imputation variance)}, \qquad
B = \frac{1}{M-1}\sum_m (\hat{Q}_m - \bar{Q})^2 \ \text{(between)}, \tag{15.5}$$

$$T = \bar{U} + \left(1 + \frac{1}{M}\right)B. \tag{15.6}$$

where $M$ is the number of imputed datasets, $m$ indexes them, $\hat Q_m$ the
estimate (for example a regression coefficient) from dataset $m$, $U_m$ its
squared [standard error](glossary.md#standard-error), $\bar Q$ and $\bar U$ their averages, $B$ the [variance](glossary.md#variance) of
the estimates across datasets (extra uncertainty caused by not knowing the
missing values), and $T$ the total variance, so $\sqrt{T}$ is the SE to report.

The $(1+1/M)B$ term in (15.6) is exactly what single imputation omits - which
is why single imputation gives standard errors that are too small and CIs that
undercover. The fraction of missing information is
$\gamma = (1+1/M)B / T$, and the pooled df is

$$\nu = (M-1)\left(1 + \frac{\bar{U}}{(1+1/M)B}\right)^2. \tag{15.7}$$

where $\nu$ (nu) is the [degrees of freedom](glossary.md#degrees-of-freedom) for the t reference distribution
of the pooled estimate: large when $B$ is small relative to $\bar U$ (the missing
values hardly matter), small when imputation dominates the uncertainty.

**The imputation model must be at least as rich as the analysis model**: it
must include the outcome, all [covariates](glossary.md#covariate), and any [interactions](glossary.md#interaction) or nonlinear
terms you will later fit. Omitting the outcome from the imputation model biases
associations toward zero.

**Left-censoring (limit of detection).** For proteomics/metabolomics, a value
below LOD $L$ is not missing - it is *known to be below $L$*. The correct
[likelihood](glossary.md#likelihood-and-maximum-likelihood) is a [censored](glossary.md#censoring) (Tobit) likelihood:

$$L(\mu,\sigma) = \prod_{i:\,y_i > L}\frac{1}{\sigma}\phi\!\left(\frac{y_i-\mu}{\sigma}\right)
\prod_{i:\,y_i \le L}\Phi\!\left(\frac{L-\mu}{\sigma}\right). \tag{15.8}$$

where $L$ is the limit of detection, $\phi$ (small phi) the [standard normal](glossary.md#standard-normal-and-z-score)
*density* and $\Phi$ (capital phi) the standard normal *cdf*. Each detected value
contributes the height of the normal curve at $y_i$; each undetected value
contributes the area of the curve below $L$, the probability of falling below
the limit.

Substituting $L/2$ or $L/\sqrt{2}$ is a crude approximation to (15.8) that
biases variance estimates downward. The common proteomics practice of imputing
all missing values from a shifted low-abundance distribution (e.g.
`MinProb`/`QRILC`) assumes *all* missingness is censoring - which is false when
identification also fails stochastically. Modern practice separates the two:
MNAR-style imputation for features missing systematically in one condition, MAR
imputation for sporadic gaps.

**Diagnostic for the mechanism.** Plot the per-feature missingness rate against
the observed mean abundance. A strong negative trend is evidence of
abundance-dependent (MNAR/censoring) missingness; a flat cloud suggests MAR.
This single plot should be in every proteomics QC report.

**Inverse-probability weighting.** Model the probability of being observed,
$\pi_i = \Pr(M_i = 0 \mid \mathbf{Z}_i)$, and weight complete cases by $1/\pi_i$:

$$\hat\theta_{\mathrm{IPW}} = \frac{\sum_i \frac{\mathbb{1}\{M_i=0\}}{\hat\pi_i} h(Y_i)}
{\sum_i \frac{\mathbb{1}\{M_i=0\}}{\hat\pi_i}}. \tag{15.9}$$

where $M_i = 0$ if unit $i$ is observed, $\mathbb{1}\{\cdot\}$ is 1 when the
condition inside holds and 0 otherwise, $\hat\pi_i$ the estimated chance that
unit $i$ is observed given covariates $\mathbf{Z}_i$, and $h(Y_i)$ the quantity
being averaged ($h(Y) = Y$ for a mean). A unit with $\hat\pi_i = 0.25$ stands in
for itself and three similar units that went missing.

Weights become unstable when $\hat\pi_i$ is near zero; truncate or stabilise them.

**Missingness in prediction pipelines.** Imputation is a *learned transformation*.
Fitting it on the full dataset before [cross-validation](glossary.md#cross-validation) leaks test information
into training and inflates apparent performance. It must go inside the fold
(Topic 31).

### Decision rules

1. Name the mechanism for each variable and justify it from how the assay works.
2. Never impute the outcome to create observations; model it instead.
3. Use $M \ge 20$ imputations when the fraction of missing information is
   substantial - the old "$M=5$" advice is outdated for efficiency.
4. Model detection limits as censoring (15.8), not as missingness.
5. Report a sensitivity analysis over plausible MNAR departures. This is not
   optional for proteomics.

# Part IV: Multivariate statistics

## Topic 16: Matrix algebra for high-dimensional biology

**Module:** `core/16_matrix_algebra`

### The question

A $20{,}000 \times 12$ expression matrix has more features than samples. What
does that do to the algebra, and which decomposition answers which question?

### Key equations

**Inner product, norm, projection.**

$$\mathbf{a}^\top\mathbf{b} = \sum_k a_k b_k = \|\mathbf{a}\|\|\mathbf{b}\|\cos\theta, \qquad
\|\mathbf{a}\| = \sqrt{\mathbf{a}^\top\mathbf{a}}. \tag{16.1}$$

where $\mathbf{a}, \mathbf{b}$ are vectors with entries $a_k, b_k$,
$\mathbf{a}^\top\mathbf{b}$ their inner (dot) product, $\|\mathbf{a}\|$ the
length of $\mathbf{a}$, and $\theta$ the angle between them. For centred vectors,
$\cos\theta$ is exactly the [correlation](glossary.md#correlation) $r$ of (10.2).

The projection of $\mathbf{y}$ onto the span of $\mathbf{x}$:

$$\mathrm{proj}_{\mathbf{x}}(\mathbf{y}) = \frac{\mathbf{x}^\top\mathbf{y}}{\mathbf{x}^\top\mathbf{x}}\,\mathbf{x}. \tag{16.2}$$

where $\mathrm{proj}_{\mathbf{x}}(\mathbf{y})$ is the point on the line through
$\mathbf{x}$ closest to $\mathbf{y}$; the fraction in front is the [least-squares](glossary.md#least-squares)
slope of $\mathbf{y}$ on $\mathbf{x}$ (no intercept).

Compare the scalar in (16.2) with (11.2): **simple regression is a projection**,
and $\hat\beta_1$ is the coordinate of $\mathbf{y}$ along $\mathbf{x}$. If
$\mathbf{x}$ and $\mathbf{y}$ are centred, the same scalar times
$\|\mathbf{x}\|/\|\mathbf{y}\|$ is the correlation (10.2). The three ideas are
one idea.

**Centering and the Gram matrix.** The centering matrix

$$\mathbf{C} = \mathbf{I}_n - \tfrac{1}{n}\mathbf{1}_n\mathbf{1}_n^\top \tag{16.3}$$

is symmetric and idempotent. With $\mathbf{X}$ an $n\times p$ sample-by-feature
matrix and $\tilde{\mathbf{X}} = \mathbf{C}\mathbf{X}$,

$$\mathbf{S} = \frac{1}{n-1}\tilde{\mathbf{X}}^\top\tilde{\mathbf{X}} \quad (p\times p, \text{ covariance}),
\qquad \mathbf{K} = \tilde{\mathbf{X}}\tilde{\mathbf{X}}^\top \quad (n\times n, \text{ Gram}). \tag{16.4}$$

$\mathbf{S}$ and $\mathbf{K}$ share the same non-zero [eigenvalues](glossary.md#eigenvalue-and-singular-value). **When
$p \gg n$, always decompose the smaller $n\times n$ matrix.** For 20,000 genes x
12 samples that is a $12\times12$ eigenproblem rather than a
$20{,}000\times20{,}000$ one.

**Rank and identifiability.**

$$\operatorname{rank}(\mathbf{X}) \le \min(n,p). \tag{16.5}$$

where $\operatorname{rank}(\mathbf{X})$ is the number of linearly independent
columns of $\mathbf{X}$ (columns that cannot be written as combinations of the
others), $n$ its number of rows and $p$ its number of columns.

If $\operatorname{rank}(\mathbf{X}) < p$, then $\mathbf{X}^\top\mathbf{X}$ is
singular, (11.2) has no unique solution, and some coefficients are
**not identifiable**. This is the algebra of a confounded design: if batch is
nested perfectly inside condition, the corresponding columns are linearly
dependent, and no amount of software cleverness recovers the separate effects.

**Singular value decomposition - the most useful factorisation.**

$$\mathbf{X} = \mathbf{U}\mathbf{D}\mathbf{V}^\top, \qquad
\mathbf{U}^\top\mathbf{U} = \mathbf{V}^\top\mathbf{V} = \mathbf{I},\quad
\mathbf{D} = \operatorname{diag}(d_1 \ge \dots \ge d_r > 0). \tag{16.6}$$

where $\mathbf{X}$ is any $n \times p$ matrix of rank $r$, $\mathbf{U}$
($n \times r$) holds the *left singular vectors* (sample patterns), $\mathbf{V}$
($p \times r$) the *right singular vectors* (feature patterns), $\mathbf{D}$ the
diagonal matrix of *singular values* $d_1 \ge \dots \ge d_r$ (how much of $\mathbf{X}$
each pattern pair carries), $\mathbf{I}$ the identity (columns of unit length and
mutually perpendicular), and $\operatorname{diag}(\cdot)$ a matrix with the listed
values on its diagonal and zeros elsewhere.

Consequences you will use constantly:

$$\mathbf{X}^\top\mathbf{X} = \mathbf{V}\mathbf{D}^2\mathbf{V}^\top, \qquad
\mathbf{X}\mathbf{X}^\top = \mathbf{U}\mathbf{D}^2\mathbf{U}^\top, \tag{16.7}$$

so SVD gives both eigendecompositions at once, and does so without ever forming
$\mathbf{X}^\top\mathbf{X}$ - which is why it is numerically superior.

**Eckart-Young theorem.** The best rank-$k$ approximation in Frobenius (and
spectral) norm is the truncated SVD:

$$\mathbf{X}_k = \sum_{j=1}^{k} d_j \mathbf{u}_j\mathbf{v}_j^\top
= \arg\min_{\operatorname{rank}(\mathbf{B})\le k}\|\mathbf{X}-\mathbf{B}\|_F, \qquad
\|\mathbf{X}-\mathbf{X}_k\|_F^2 = \sum_{j>k} d_j^2. \tag{16.8}$$

where $\mathbf{u}_j$ and $\mathbf{v}_j$ are the $j$-th columns of $\mathbf{U}$
and $\mathbf{V}$, $\mathbf{X}_k$ the sum of the first $k$ rank-one layers
$d_j\mathbf{u}_j\mathbf{v}_j^\top$, $\mathbf{B}$ any competing matrix of rank at
most $k$, and $\|\mathbf{M}\|_F = \sqrt{\sum_{ij} M_{ij}^2}$ the *Frobenius norm*
(root sum of squared entries).

![Projection and SVD](docs/figures/topics/t16_svd.png)

*Left: the projection is the closest point on the line, and the [residual](glossary.md#residual) meets it at a right angle. Middle: a 60 x 40 matrix made of 3 patterns plus noise has 3 large singular values. Right: the squared error left after keeping $k$ components drops sharply until $k = 3$.*

Equation (16.8) is the theoretical justification for PCA-based denoising, for
latent-factor models, and for the "keep the top $k$ PCs" step in every
single-cell pipeline.

**Moore-Penrose pseudoinverse** handles rank deficiency gracefully:

$$\mathbf{X}^{+} = \mathbf{V}\mathbf{D}^{-1}\mathbf{U}^\top, \qquad
\hat{\boldsymbol\beta}_{\text{min-norm}} = \mathbf{X}^{+}\mathbf{y}. \tag{16.9}$$

where $\mathbf{X}^{+}$ is the pseudoinverse and $\mathbf{D}^{-1}$ inverts only
the non-zero singular values.

This returns the minimum-norm solution among infinitely many - useful, but never
silently: if you needed (16.9), your design was rank-deficient and you should
know why.

**Condition number** quantifies numerical fragility:

$$\kappa(\mathbf{X}) = \frac{d_1}{d_r}. \tag{16.10}$$

where $d_1$ and $d_r$ are the largest and smallest non-zero singular values
of $\mathbf{X}$ (16.6), and $\kappa$ (kappa) the *condition number*.

$\kappa > 10^3$ signals near-collinearity; $\kappa(\mathbf{X}^\top\mathbf{X}) = \kappa(\mathbf{X})^2$,
which is why forming the normal equations loses half your significant digits.

**Quadratic forms.** For $\mathbf{y}\sim\mathcal{N}(\boldsymbol\mu,\sigma^2\mathbf{I})$
and symmetric idempotent $\mathbf{A}$ of rank $r$:

$$\frac{\mathbf{y}^\top\mathbf{A}\mathbf{y}}{\sigma^2} \sim \chi^2_{r}\!\left(\frac{\boldsymbol\mu^\top\mathbf{A}\boldsymbol\mu}{\sigma^2}\right). \tag{16.11}$$

where $\mathbf{A}$ is symmetric ($\mathbf{A}^\top = \mathbf{A}$) and
idempotent ($\mathbf{A}\mathbf{A} = \mathbf{A}$, like the hat matrix
$\mathbf{H}$), $r$ its rank, and $\chi^2_r(\cdot)$ the [chi-squared distribution](glossary.md#chi-square-distribution)
with $r$ [degrees of freedom](glossary.md#degrees-of-freedom) and the non-centrality in brackets (0 when the
null holds).

This is the engine behind every [ANOVA](glossary.md#anova) table: $\mathrm{SS}$ terms are quadratic
forms in projection matrices, their df are the ranks, and Cochran's theorem
gives their independence.

### Decision rules

1. Decide which dimension you are decomposing - samples or features - before
   interpreting any output.
2. Use SVD/QR, not explicit inverses.
3. Check $\operatorname{rank}(\mathbf{X})$ and $\kappa(\mathbf{X})$ before
   fitting $G$ models with the same design.
4. Exploit $\mathbf{S} \leftrightarrow \mathbf{K}$ duality (16.4) when $p \gg n$.

## Topic 17: Principal component analysis

**Module:** `core/17_pca`

### The question

What are the dominant axes of variation, and is the largest one biology or
technology? [PCA](glossary.md#principal-component-analysis) answers the first; only metadata answers the second.[^pca1][^pca2]

### Key equations

**Definition.** PCA finds orthonormal directions maximising projected [variance](glossary.md#variance):

$$\mathbf{v}_1 = \arg\max_{\|\mathbf{v}\|=1} \operatorname{Var}(\tilde{\mathbf{X}}\mathbf{v})
= \arg\max_{\|\mathbf{v}\|=1} \mathbf{v}^\top\mathbf{S}\mathbf{v}. \tag{17.1}$$

where $\tilde{\mathbf{X}}$ is the centred data matrix ($n$ samples by $p$
features, each column shifted to mean 0), $\mathbf{v}$ a direction in feature
space of unit length, $\tilde{\mathbf{X}}\mathbf{v}$ the coordinates of all
samples along that direction, and
$\mathbf{S} = \tilde{\mathbf{X}}^\top\tilde{\mathbf{X}}/(n-1)$ the sample [covariance](glossary.md#covariance)
matrix.

The Lagrangian $\mathbf{v}^\top\mathbf{S}\mathbf{v} - \lambda(\mathbf{v}^\top\mathbf{v}-1)$
differentiates to $\mathbf{S}\mathbf{v} = \lambda\mathbf{v}$: **the solution is
the leading eigenvector**, and the maximised variance is the [eigenvalue](glossary.md#eigenvalue-and-singular-value). That
two-line derivation is all PCA is.

**Via SVD.** With $\tilde{\mathbf{X}} = \mathbf{U}\mathbf{D}\mathbf{V}^\top$
($n$ samples x $p$ features, centred):

$$\underbrace{\mathbf{Z} = \tilde{\mathbf{X}}\mathbf{V} = \mathbf{U}\mathbf{D}}_{\text{scores } (n\times k)},
\qquad \underbrace{\mathbf{V}}_{\text{loadings } (p\times k)}, \qquad
\lambda_j = \frac{d_j^2}{n-1}. \tag{17.2}$$

$$\mathrm{PVE}_j = \frac{d_j^2}{\sum_{m} d_m^2} = \frac{\lambda_j}{\sum_m \lambda_m}. \tag{17.3}$$

where $d_j$ is the $j$-th singular value, $\lambda_j$ (lambda) the variance
along PC $j$, $m$ runs over all PCs, and $\mathrm{PVE}_j$ the proportion of
variance explained by PC $j$.

![Principal component analysis](docs/figures/glossary/pca.png)

*Left: PC1 is the direction of greatest spread in two correlated genes. Right: 60 samples x 500 genes projected onto the first two PCs.*

**Scores** are sample coordinates (plot these to see sample structure);
**loadings** are feature weights (read these to interpret what a PC means). The
reconstruction is $\tilde{\mathbf{X}} \approx \mathbf{Z}_k\mathbf{V}_k^\top$.

**Centering is mandatory; scaling is a decision.** Without centering, PC1 just
points at the mean vector. Scaling to unit variance means

$$\text{correlation PCA} \iff \text{covariance PCA on standardised features}. \tag{17.4}$$

where "correlation PCA" means PCA of the correlation matrix; it equals PCA of the
covariance matrix after each feature is scaled to mean 0 and SD 1.

Choose:
- **Scale** when features have different units or wildly different variances for
  technical reasons (raw clinical biomarkers: mg/dL vs cells/µL).
- **Do not scale** when features share units and the variance differences are the
  biology you want (log-expression, [M-values](glossary.md#beta-value-and-m-value), arcsinh cytometry). Scaling
  log-expression up-weights the noisiest low-expressed genes.

**How many components?** Three defensible answers:

*Broken stick / parallel analysis (Horn's):* keep $\lambda_j$ exceeding the
$95$th percentile of eigenvalues from permuted data (each feature permuted
independently to destroy [correlation](glossary.md#correlation) while preserving marginals).

*Random-matrix threshold (Marchenko-Pastur):* for pure noise with $p/n \to \gamma$,
eigenvalues of the sample correlation matrix are bounded above by

$$\lambda_{+} = \big(1+\sqrt{\gamma}\big)^2. \tag{17.5}$$

![Parallel analysis](docs/figures/topics/t17_parallel_analysis.png)

*Variance explained by each PC in real data (blue) against data with each gene shuffled independently (grey): only PCs above the grey curve carry structure.*

Components above $\lambda_+$ carry signal. With $p = 2000$, $n = 50$,
$\gamma = 40$, so $\lambda_+ = (1+6.32)^2 \approx 53.6$ - a sobering reminder of
how large noise eigenvalues get when $p \gg n$.

*Scree elbow:* useful, informal, and seed-independent - but do not over-read it.

**Sign and rotation indeterminacy.** If $(\mathbf{u}_j, \mathbf{v}_j)$ is a
solution so is $(-\mathbf{u}_j, -\mathbf{v}_j)$; PC signs are arbitrary and vary
between software versions. Never interpret the sign of a PC as direction of
biology without anchoring it to a known feature. Moreover, if
$\lambda_j \approx \lambda_{j+1}$, the individual eigenvectors are unstable
(only the subspace they span is well defined) - a genuine reproducibility trap.

**PCA is not batch correction and not a test.** Two specific errors:

1. *Overinterpreting separation.* Random data in high dimensions always separate
   in the top PCs of a small sample. Permute the group labels and recompute the
   between-group separation in PC space to get a null distribution.
2. *Circularity / double dipping.* Selecting features by a PC and then testing
   those features against the same PC or the same grouping guarantees
   significance. If you must do both, split the data or use selective-inference
   corrections.

**Associating PCs with metadata** is the most valuable PCA output in
bioinformatics. For each PC $j$ and each metadata variable $w$, regress
$\mathbf{z}_j$ on $w$ and record $R^2$ and a [p-value](glossary.md#p-value):

$$R^2_{j,w} = \operatorname{cor}^2(\mathbf{z}_j, w) \quad\text{(continuous } w). \tag{17.6}$$

Tabulate PC x [covariate](glossary.md#covariate) $R^2$. If PC1 is 60% explained by processing date, you
have a batch problem (Topic 19), not a discovery.

**Robust, sparse, and probabilistic variants.**
- *Sparse PCA* adds an $\ell_1$ penalty on loadings for interpretability.
- *Probabilistic PCA* models $\mathbf{x} = \mathbf{W}\mathbf{z} + \boldsymbol\mu + \boldsymbol\epsilon$
  with $\boldsymbol\epsilon\sim\mathcal{N}(0,\sigma^2\mathbf{I})$, which handles
  missing values properly via EM instead of requiring imputation first.
- *GLM-PCA* replaces the [Gaussian](glossary.md#normal-distribution) reconstruction loss with a count [likelihood](glossary.md#likelihood-and-maximum-likelihood) -
  the principled choice for raw [UMI](glossary.md#umi) counts, avoiding the log(x+1) distortion.

### Decision rules

1. Always centre. Scale only with a stated reason.
2. Interpret PCs through loadings and metadata associations (17.6), never
   through the appearance of a [scatter plot](glossary.md#scatter-plot).
3. Report the PVE for every displayed component, and use equal aspect ratio so
   distances are not visually distorted.
4. Keep PCA used for QC separate from PCs used as model covariates, and never
   test features on the same data that defined the component.

## Topic 18: Distances, clustering, and embeddings

**Module:** `core/18_distances_and_clustering`

### The question

[Clustering](glossary.md#clustering) always returns clusters. Which of them would survive a different
distance, a different seed, or a different half of the data?

### Key equations

**Distances, and when each is right.**

$$d_{\text{Euclid}}(\mathbf{x},\mathbf{y}) = \sqrt{\sum_k (x_k-y_k)^2}, \qquad
d_{\text{Manh}} = \sum_k |x_k - y_k|. \tag{18.1}$$

$$d_{\text{corr}}(\mathbf{x},\mathbf{y}) = 1 - r_{\mathbf{x}\mathbf{y}}, \qquad
d_{\cos} = 1 - \frac{\mathbf{x}^\top\mathbf{y}}{\|\mathbf{x}\|\|\mathbf{y}\|}. \tag{18.2}$$

where $\mathbf{x}, \mathbf{y}$ are two profiles with entries $x_k, y_k$,
$r_{\mathbf{x}\mathbf{y}}$ their Pearson [correlation](glossary.md#correlation) (10.2), and
$\|\cdot\|$ the vector length (16.1).

Correlation distance ignores magnitude - right for grouping genes by *shape* of
expression profile, wrong for samples whose overall level matters.

$$d_{\text{Jaccard}}(A,B) = 1 - \frac{|A\cap B|}{|A\cup B|} \quad\text{(presence/absence)}, \tag{18.3}$$

$$d_{\text{BC}}(\mathbf{x},\mathbf{y}) = \frac{\sum_k |x_k - y_k|}{\sum_k (x_k + y_k)} \quad\text{(abundance, ecology)}, \tag{18.4}$$

$$d_{\text{Aitchison}}(\mathbf{x},\mathbf{y}) = \big\|\operatorname{clr}(\mathbf{x}) - \operatorname{clr}(\mathbf{y})\big\|_2
\quad\text{(compositions; see Topic 26).} \tag{18.5}$$

where $A$ and $B$ are sets (for example the taxa present in two samples),
$|A \cap B|$ the number in both, $|A \cup B|$ the number in either, BC is
Bray-Curtis dissimilarity on non-negative abundances, and
$\operatorname{clr}(\mathbf{x}) = \log(\mathbf{x}/g(\mathbf{x}))$ the centred
log-ratio, with $g(\mathbf{x})$ the geometric mean of the entries.

There is an important identity linking Euclidean distance to correlation for
standardised vectors:

$$d^2_{\text{Euclid}}(\mathbf{z}_x,\mathbf{z}_y) = 2(p-1)\big(1 - r_{xy}\big), \tag{18.6}$$

where $\mathbf{z}_x, \mathbf{z}_y$ are the two profiles each standardised to
mean 0 and SD 1 across their $p$ entries, and $r_{xy}$ the correlation of the
original profiles.

So clustering z-scored features by Euclidean distance *is* clustering by
correlation. Knowing this prevents a lot of confused method-shopping.

**The curse of dimensionality.** As $p \to \infty$ with independent features,

$$\frac{\max_j d(\mathbf{x},\mathbf{x}_j) - \min_j d(\mathbf{x},\mathbf{x}_j)}{\min_j d(\mathbf{x},\mathbf{x}_j)} \to 0. \tag{18.7}$$

where $\mathbf{x}$ is a query point, $\mathbf{x}_j$ the other points, and
$d$ the Euclidean distance: the gap between the farthest and the nearest
neighbour shrinks relative to the nearest distance.

![Distance concentration](docs/figures/topics/t18_distance_concentration.png)

*As the number of features grows, the nearest and farthest neighbours become almost equally far (left); with 1,000 features all distances pile up near the average (right).*

All points become equidistant, and "nearest neighbour" loses meaning. This is why
every [scRNA-seq](glossary.md#single-cell-data) pipeline computes neighbours in the top ~30 PCs rather than in
20,000-dimensional gene space.

**Hierarchical clustering.** All standard linkages are special cases of the
Lance-Williams update, which gives the distance from a merged cluster
$(i\cup j)$ to $k$:

$$d_{(ij),k} = \alpha_i d_{ik} + \alpha_j d_{jk} + \beta d_{ij} + \gamma|d_{ik}-d_{jk}|. \tag{18.8}$$

where $d_{ik}$ is the distance between clusters $i$ and $k$, and
$\alpha_i, \alpha_j, \beta, \gamma$ (gamma) constants that define the linkage:
single linkage uses $\alpha_i = \alpha_j = 1/2$, $\beta = 0$, $\gamma = -1/2$
(giving $\min(d_{ik}, d_{jk})$); complete linkage the same with $\gamma = +1/2$
(giving the max); average linkage $\alpha_i = n_i/(n_i+n_j)$, $\beta = \gamma = 0$.

| Linkage | Behaviour | Typical use |
|---|---|---|
| Single | Chaining; finds elongated shapes | Rarely useful for omics |
| Complete | Compact, equal-diameter clusters | Default for sample heatmaps |
| Average (UPGMA) | Between the two | Phylogenetics, microbiome |
| Ward.D2 | Minimises within-cluster SS | Spherical clusters; **requires Euclidean** |

Ward's criterion minimises the increase in error sum of squares:

$$\Delta_{ij} = \frac{n_i n_j}{n_i + n_j}\|\bar{\mathbf{x}}_i - \bar{\mathbf{x}}_j\|^2. \tag{18.9}$$

where $\Delta_{ij}$ is the increase in within-cluster sum of squares caused by
merging clusters $i$ and $j$, $n_i, n_j$ their sizes, and
$\bar{\mathbf{x}}_i, \bar{\mathbf{x}}_j$ their centroids. In R, `ward.D2`
implements this on ordinary `dist()` output, while `ward.D` implements it only
when given *squared* distances; passing ordinary distances to `ward.D` is a
common and silent error.

**[k-means](glossary.md#k-means-and-silhouette)** minimises within-cluster sum of squares:

$$\min_{C_1,\dots,C_K}\sum_{k=1}^{K}\sum_{i\in C_k}\|\mathbf{x}_i - \boldsymbol\mu_k\|^2,
\qquad \boldsymbol\mu_k = \frac{1}{|C_k|}\sum_{i\in C_k}\mathbf{x}_i. \tag{18.10}$$

where $C_1, \dots, C_K$ are the $K$ clusters (sets of points), $|C_k|$ the
number of points in cluster $k$, and $\boldsymbol\mu_k$ its centroid.

![Clustering finds clusters](docs/figures/glossary/clustering.png)

*k-means with $K = 3$ on data with three groups (left) and on data with no groups at all (right): it returns three clusters either way.*

Lloyd's algorithm converges to a *local* optimum, so results depend on
initialisation: use k-means++ and `nstart >= 25`. k-means implicitly assumes
spherical, equally-sized clusters and is only meaningful with Euclidean
distance. Use PAM/k-medoids for arbitrary dissimilarities.

**Choosing $K$.**

*Silhouette*, for point $i$ with mean within-cluster distance $a(i)$ and mean
distance to the nearest other cluster $b(i)$:

$$s(i) = \frac{b(i)-a(i)}{\max\{a(i),b(i)\}} \in [-1,1]. \tag{18.11}$$

*Gap statistic*, comparing to a null of no structure:

$$\mathrm{Gap}(K) = \mathbb{E}^{*}\big[\log W_K\big] - \log W_K, \tag{18.12}$$

with $W_K$ the pooled within-cluster dispersion and the [expectation](glossary.md#expected-value) taken over
[uniform](glossary.md#uniform-distribution) reference data in the bounding box of the PCA-rotated data. Select the
smallest $K$ with $\mathrm{Gap}(K) \ge \mathrm{Gap}(K+1) - s_{K+1}$.

*Stability* is the most honest criterion for biology: subsample 80% of units
$B$ times, recluster, and measure the co-clustering frequency of each pair.
Unstable clusters should not be named cell types.

**Graph-based clustering** (Louvain/Leiden) maximises modularity

$$Q = \frac{1}{2m}\sum_{i,j}\left(A_{ij} - \frac{k_ik_j}{2m}\right)\delta(c_i,c_j), \tag{18.13}$$

where $A_{ij}$ is 1 if cells $i$ and $j$ are joined by an edge in the
nearest-neighbour graph (0 otherwise), $k_i = \sum_j A_{ij}$ the degree of cell
$i$, $m$ the total number of edges, $c_i$ the community cell $i$ is assigned to,
and $\delta(c_i, c_j)$ equal to 1 when $i$ and $j$ share a community (0
otherwise). $k_i k_j / 2m$ is the number of edges expected between $i$ and $j$
if edges were placed at random with the same degrees, so $Q$ compares observed
within-community edges to a degree-preserving null. The *resolution*
parameter multiplies that null term: larger values give more, smaller
communities.
Resolution is a free parameter that *determines* the number of clusters; there is
no "correct" resolution, so report sensitivity across a range. Use Leiden over
Louvain: Louvain can return internally disconnected communities.

**t-SNE and UMAP are visualisations, not analyses.** t-SNE minimises

$$\mathrm{KL}(P\|Q) = \sum_{i\ne j} p_{ij}\log\frac{p_{ij}}{q_{ij}}, \qquad
q_{ij} \propto \big(1+\|\mathbf{y}_i-\mathbf{y}_j\|^2\big)^{-1}. \tag{18.14}$$

where $p_{ij}$ is how similar cells $i$ and $j$ are in the original space (a
[Gaussian](glossary.md#normal-distribution) kernel on their distance, scaled so each cell has a fixed effective
number of neighbours, the *perplexity*), $\mathbf{y}_i$ the 2-D position of cell
$i$ in the plot, $q_{ij}$ the similarity in the plot (a heavy-tailed Student-t
kernel), $P$ and $Q$ the collections of all $p_{ij}$ and $q_{ij}$, and
$\mathrm{KL}$ the [Kullback-Leibler divergence](glossary.md#kullback-leibler-divergence), a non-negative measure of how
different $Q$ is from $P$ (0 only if they are equal).

The asymmetric KL in (18.14) penalises putting near points far apart far more
than far points near, so **local structure is preserved and global distances are
not**. Consequences that are routinely violated in figures:

- Between-cluster distances are meaningless.
- Cluster sizes/areas are meaningless.
- Results depend on perplexity, seed, initialisation, and the number of PCs.
- Apparent gaps can be artefacts of the optimisation.

Report the seed and every parameter, and never quantify anything on [embedding](glossary.md#embedding)
coordinates.

**Double dipping.** Defining clusters from the data and then testing for
differences between those clusters using the same features and same data
produces small [p-values](glossary.md#p-value) even when the data are a single homogeneous Gaussian.
Remedies: data splitting (cluster on half, test on the other half), or
selective-inference tests that condition on the clustering event.

### Decision rules

1. Pick the distance from the measurement scale: (18.4)/(18.5) for compositions,
   (18.2) for profile shape, (18.3) for binary, Euclidean on a
   variance-stabilised scale otherwise.
2. Cluster in a reduced space (top PCs) for high-dimensional data (18.7).
3. Report $K$-selection evidence *and* stability, not just a coloured plot.
4. Never test the features that defined the clusters on the same data.

## Topic 19: Batch effects and unwanted variation

**Module:** `core/19_batch_effects`

### The question

Was the difference between groups produced by biology or by the week each group
was processed? Prevention beats correction; diagnostics beat faith.[^batch1]

### Key equations

**The additive-plus-multiplicative model** (the location-scale model that
`ComBat` formalises). For feature $g$, sample $j$ in batch $i$:

$$Y_{ijg} = \alpha_g + \mathbf{x}_j^\top\boldsymbol\beta_g + \gamma_{ig} + \delta_{ig}\varepsilon_{ijg}. \tag{19.1}$$

Here $\gamma_{ig}$ shifts the mean and $\delta_{ig}$ scales the [variance](glossary.md#variance) of
feature $g$ in batch $i$. ComBat estimates $(\gamma_{ig}, \delta_{ig})$ with
empirical-Bayes [shrinkage](glossary.md#shrinkage-and-empirical-bayes) across features (Topic 33), which is what makes it
stable with few samples per batch, and produces

$$Y^{*}_{ijg} = \frac{\hat\sigma_g}{\hat\delta_{ig}}\Big(Y_{ijg} - \hat\alpha_g - \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g - \hat\gamma_{ig}\Big)
+ \hat\alpha_g + \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g. \tag{19.2}$$

![Batch effects](docs/figures/glossary/batch_effect.png)

*Left: both conditions in both batches, so batch and condition can be separated. Right: batch equals condition; no method can tell the two apart.*

**The single most important operational point about (19.2):** the biological
[covariates](glossary.md#covariate) $\mathbf{x}_j$ must be supplied to the correction. Correcting without
the design model removes batch *and* any biology correlated with batch. And
even done correctly, the corrected values have **understated uncertainty** -
the correction was estimated, but downstream tests treat $Y^*$ as observed.

**Identifiability.** Write the design with batch $\mathbf{B}$ and condition
$\mathbf{A}$:

$$\mathbf{X} = [\mathbf{1}\ \ \mathbf{A}\ \ \mathbf{B}]. \tag{19.3}$$

![Confounded design](docs/figures/topics/t19_confounded_design.png)

*Sample layouts (left, middle) and the price of partial confounding (right): the standard error of the condition effect grows as $1/\sqrt{1 - R^2}$ and becomes infinite at full confounding.*

If every sample in batch 1 is control and every sample in batch 2 is treated,
the columns satisfy a linear dependency, $\operatorname{rank}(\mathbf{X}) < p$,
and by (16.5) the condition effect is **not identifiable**. No method - ComBat,
SVA, Harmony, [MNN](glossary.md#batch-integration) - can recover it. The correct response is to report the
[confounding](glossary.md#confounder), not to correct and proceed.

**Partial confounding** is quantifiable: the variance inflation of the condition
coefficient is (11.12) with $R^2$ from regressing condition on batch. If
$R^2 = 0.8$, $\mathrm{VIF} = 5$ and your SE is $\sqrt{5} \approx 2.24\times$
larger - recoverable but expensive.

**Model-based adjustment (usually preferred over correcting the matrix).** Simply
include batch in the design:

$$\mathbb{E}[Y_{g}] = \beta_{0g} + \beta_{1g}\,\text{condition} + \sum_{b}\gamma_{bg}\,\mathbb{1}\{\text{batch}=b\}. \tag{19.4}$$

where $Y_g$ is the expression of gene $g$, $\beta_{0g}$ its baseline,
$\beta_{1g}$ the condition effect, $b$ indexes batches, $\gamma_{bg}$ (gamma) the
shift of batch $b$ for gene $g$, and $\mathbb{1}\{\text{batch} = b\}$ equal to 1
for samples in batch $b$ and 0 otherwise.

This propagates the uncertainty of the batch estimates into the [standard error](glossary.md#standard-error)
of $\beta_{1g}$, which (19.2) does not. **Rule: correct the matrix for
visualisation and distance-based methods; adjust in the model for inference.**

**Latent unwanted variation.** When batch is unrecorded, estimate surrogate
variables. SVA decomposes the [residuals](glossary.md#residual) after removing the biological model,

$$\mathbf{R} = \mathbf{Y} - \hat{\mathbf{Y}}_{\text{bio}} = \mathbf{U}\mathbf{D}\mathbf{V}^\top, \tag{19.5}$$

where $\mathbf{Y}$ is the expression matrix, $\hat{\mathbf{Y}}_{\text{bio}}$ its
fit from the biological design alone, $\mathbf{R}$ the residuals, and
$\mathbf{U}\mathbf{D}\mathbf{V}^\top$ their [SVD](glossary.md#eigenvalue-and-singular-value) (16.6); the leading singular
vectors that describe patterns across samples are the surrogate variables.

SVA takes the top singular vectors as surrogate variables, and adds them as covariates in
(19.4). RUV instead uses **negative control features**: genes assumed unaffected
by the biology (spike-ins, housekeeping genes):

$$\mathbf{Y}_{\text{ctl}} = \mathbf{W}\boldsymbol\alpha_{\text{ctl}} + \mathbf{E}
\ \Rightarrow\ \hat{\mathbf{W}} \ \text{from SVD of } \mathbf{Y}_{\text{ctl}}, \tag{19.6}$$

where $\mathbf{Y}_{\text{ctl}}$ is the expression of the control genes,
$\mathbf{W}$ the unknown unwanted factors (one row per sample),
$\boldsymbol\alpha_{\text{ctl}}$ their effects on the controls, and $\mathbf{E}$
noise. Because controls carry no biology, whatever structure they share must be
unwanted variation.

RUV then includes $\hat{\mathbf{W}}$ in the design for all features. The validity of
RUV rests entirely on the control genes being genuinely unaffected - an
assumption to defend, not assume.

**Diagnostics, before and after.**

| Metric | What it shows | Want |
|---|---|---|
| PC x metadata $R^2$ table (17.6) | Which factor dominates variance | Batch $R^2$ drops, condition $R^2$ preserved |
| PVCA / variance partition | Fraction of variance per factor | Batch fraction falls |
| kBET / iLISI (neighbourhood mixing) | Local batch mixing | Batches mixed |
| cLISI / label preservation | Biological label purity | Preserved |
| [Silhouette](glossary.md#k-means-and-silhouette) by batch vs by condition | Global separation | Batch silhouette $\to 0$; condition stable |
| Known positive/negative controls | Biological sanity | Positives retained |

Report at least one **mixing** metric and one **biology-preservation** metric.
Reporting only mixing rewards overcorrection, which is the dominant failure mode
of integration methods.

### Decision rules

1. Prevent: randomise samples across batches, balance conditions within batch,
   include bridging/reference samples in every batch, record every processing
   variable.
2. Diagnose before correcting: cross-tabulate condition x batch and build the
   PC x metadata table.
3. If completely confounded, stop and say so.
4. Adjust in the model (19.4) for inference; correct the matrix (19.2) only for
   visualisation, [clustering](glossary.md#clustering) and prediction - and then keep the correction
   inside [cross-validation](glossary.md#cross-validation) folds (Topic 31).
5. Always evaluate both batch removal and biology preservation.

# Part V: Modality-specific statistics

## Topic 20: Bulk RNA-seq differential expression

**Module:** `bioinformatics/20_bulk_rnaseq_differential_expression`

### The question

Which genes change between conditions, given counts whose [variance](glossary.md#variance) grows
quadratically with the mean and only a handful of replicates?[^rna1][^rna2][^rna3]

### Model

$$K_{gj} \sim \mathrm{NB}\big(\mu_{gj},\ \phi_g\big), \qquad
\log \mu_{gj} = \log s_j + \mathbf{x}_j^\top\boldsymbol\beta_g, \tag{20.1}$$

with $\operatorname{Var}(K_{gj}) = \mu_{gj} + \phi_g\mu_{gj}^2$ from (4.9). Note
the structure: this is exactly the [GLM](glossary.md#generalised-linear-model) of (13.8) with a size-factor [offset](glossary.md#offset),
applied $G$ times, plus information sharing across $g$ to estimate $\phi_g$.

### Key equations

**Why raw counts and not [TPM](glossary.md#tpm-and-cpm).** TPM/FPKM are ratios that have already divided out
[library size](glossary.md#library-size); feeding them to (20.1) discards the count information that
determines the variance. A gene at 5 counts and a gene at 5000 counts can have
the same TPM but vastly different precision. [Normalisation](glossary.md#normalisation) belongs in the
**offset** $\log s_j$, not in the response.

**Median-of-ratios [size factors](glossary.md#size-factor) (DESeq2).**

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
precision-weighted mean of the middle. Both correct *composition* [bias](glossary.md#bias): if one
gene takes 40% of the library in treated samples, every other gene appears
down-regulated unless corrected.

**[Dispersion](glossary.md#dispersion) estimation with [empirical Bayes](glossary.md#shrinkage-and-empirical-bayes).** With $n = 3$ per group, the
gene-wise $\hat\phi_g$ is hopeless on its own. The fix is to fit a mean-dispersion
trend across all genes and shrink toward it:

$$\log\hat\phi_g \ \big|\ \phi^{\text{trend}}(\bar\mu_g) \ \sim\
\mathcal{N}\big(\log\phi^{\text{trend}}(\bar\mu_g),\ \sigma_{\mathrm{lfc}}^2\big), \tag{20.3}$$

![Dispersion shrinkage and MA plot](docs/figures/topics/t20_dispersion_ma.png)

*Left: with 3 replicates per gene, dispersion estimates scatter wildly; shrinking toward the fitted trend (blue) stabilises them. Right: low-count genes produce huge raw fold changes; shrinkage pulls them in.*

and take the [posterior](glossary.md#prior-and-posterior) mode as $\hat\phi_g^{\mathrm{MAP}}$. Genes with extreme
gene-wise dispersion are shrunk least (they are flagged as [outliers](glossary.md#outlier)), genes with
little information are shrunk most. This is (5.1) in action: accepting bias to
crush variance.

**Quasi-likelihood F-test (edgeR).** Rather than assuming $\hat\phi_g$ is known,
a QL model adds a gene-specific quasi-dispersion $\sigma_g^2$ on top of the [NB](glossary.md#negative-binomial-distribution)
trended dispersion, shrinks it with empirical Bayes, and tests with an
$F$-distribution that carries the uncertainty of that estimate:

$$F_g = \frac{\text{deviance-based statistic}}{\tilde\sigma_g^2}
\ \sim\ F_{d_1,\; d_2 + d_0}. \tag{20.4}$$

The extra $d_0$ df from the prior is why QL tests control the error rate better
than [likelihood-ratio tests](glossary.md#wald-and-likelihood-ratio-tests) at small $n$ - this is the currently recommended
edgeR workflow.[^rna3]

**voom: turning counts into weighted Gaussians.** Compute
$y_{gj} = \log_2\!\big((K_{gj}+0.5)/(N_j+1)\times 10^6\big)$ (the log-CPM of
gene $g$ in sample $j$, with $K_{gj}$ its count and $N_j$ the library size),
fit a LOWESS curve $\mathrm{lo}(\cdot)$ of the *square root* of each gene's
[residual](glossary.md#residual) [standard deviation](glossary.md#standard-deviation) against its mean log-count, and derive a **per
observation** precision weight

$$w_{gj} = \frac{1}{\big[\mathrm{lo}(\hat\mu_{gj})\big]^{4}}, \tag{20.5}$$

where $\hat\mu_{gj}$ is the fitted log-count of gene $g$ in sample $j$ and
$\mathrm{lo}(\hat\mu_{gj})$ the curve's predicted $\sqrt{\mathrm{SD}}$ at that
level, so $\mathrm{lo}^4$ is a predicted variance and $w_{gj}$ its inverse: low
counts, which are noisier on the log scale, get small weights. Then run
weighted `limma` [linear models](glossary.md#linear-regression). voom's advantage is access to the whole
linear-model toolkit - arbitrary designs, `duplicateCorrelation` for repeated
measures, [contrasts](glossary.md#contrast) - while still respecting the mean-variance trend.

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
Equation (20.6) buys you $d_0$ extra [degrees of freedom](glossary.md#degrees-of-freedom) - often the equivalent of
several extra samples - and removes the pathology where a gene with an
accidentally tiny $s_g$ tops the list.

**[Log fold-change](glossary.md#fold-change-and-log-fold-change) shrinkage.** The MLE of $\beta_g$ is wildly noisy for
low-count genes. `apeglm`/`ashr` place a heavy-tailed prior on $\beta_g$ and
report the posterior:

$$\hat\beta_g^{\text{shrunk}} = \arg\max_{\beta}\ \big[\ell_g(\beta) + \log \pi(\beta)\big]. \tag{20.7}$$

**Use shrunken LFCs for ranking, visualisation and thresholds; use the
unshrunken [test statistic](glossary.md#test-statistic) for the hypothesis test.** Mixing them up (ranking by
raw LFC) puts noise at the top of your gene list.

**[Independent filtering](glossary.md#weighted-bh-and-independent-filtering).** Remove genes with low counts *before* multiplicity
adjustment using an outcome-independent criterion - e.g. edgeR's
`filterByExpr`, which requires a minimum CPM in at least the size of the
smallest group. Because mean expression is independent of the [p-value](glossary.md#p-value) under the
null but strongly predicts [power](glossary.md#power), this raises discoveries without breaking [FDR](glossary.md#false-discovery-rate)
control (Topic 8).

**Testing against a threshold.** To find genes whose change exceeds a
biologically meaningful $\tau$, test

$$H_0: |\beta_g| \le \tau \quad \text{versus} \quad H_1: |\beta_g| > \tau \tag{20.7a}$$

where $\beta_g$ is the log2 fold change of gene $g$ and $\tau$ (tau) the
smallest change worth reporting ($\tau = \log_2 1.5 = 0.585$ for a 1.5-fold
change). Use DESeq2's `lfcThreshold` or limma's `treat` rather than filtering a
$\beta_g = 0$ result list by $|\hat\beta_g| > \tau$. The latter has no error
control for the threshold claim.

### Diagnostics

Dispersion-vs-mean plot (should show shrinkage toward a smooth trend), MA plot
(symmetric around zero; asymmetry means a normalisation problem), p-value
[histogram](glossary.md#histogram) (6.2), sample-distance heatmap and [PCA](glossary.md#principal-component-analysis) coloured by every [covariate](glossary.md#covariate),
and [Cook's distance](glossary.md#leverage-and-cooks-distance) for count outliers.

### Decision rules

1. Raw integer counts into the count model; never rounded TPMs.
2. Put every known nuisance factor in the design (19.4) rather than correcting
   the count matrix.
3. Filter low counts by an outcome-independent rule, before FDR.
4. Report shrunken LFC + adjusted p-value + base mean, and verify your contrast
   encodes the comparison you meant.

## Topic 21: Single-cell RNA-seq: replicated inference

**Module:** `bioinformatics/21_single_cell_pseudobulk`

### The question

You have 200,000 cells from 8 donors. What is $n$? The answer is 8, and
everything else follows.[^sc1][^sc2][^sc3][^sc4]

### Key equations

**The [pseudoreplication](glossary.md#pseudoreplication) inflation, restated for single cells.** Cells within a
donor share $b_i$ in (1.4). Treating $N = \sum_i m_i$ cells as independent
inflates the [test statistic](glossary.md#test-statistic) by roughly $\sqrt{1+(m-1)\rho}$ from (1.8). With
$m = 2000$ cells/donor and $\rho = 0.02$, that is $\sqrt{40.98} \approx 6.4$ -
so a true $t = 0.5$ is reported as $t = 3.2$. This is the mechanism behind the
documented false-discovery inflation of naive per-cell tests.[^sc2][^sc4]

**[Pseudobulk](glossary.md#pseudobulk) aggregation**: the recommended default. For cell type $c$, sample
$i$, gene $g$:

$$K^{\text{pb}}_{gci} = \sum_{k \in \text{cells}(c,i)} K_{gk}. \tag{21.1}$$

![Per-cell tests versus pseudobulk](docs/figures/topics/t21_pseudobulk.png)

*1,000 simulated experiments with donor effects but no condition effect. Testing cells as if independent flags most experiments; the pseudobulk test on donor means keeps the 5% rate.*

Then analyse $\{K^{\text{pb}}_{gci}\}_i$ with the bulk machinery of Topic 20 -
DESeq2/edgeR/limma-voom - where $n$ is the number of samples, exactly as it
should be.

**Sum, not mean of normalised values.** Summing raw counts preserves the
count nature *and* the information about how many cells contributed, so that
sample-cell-type combinations with more cells naturally receive more weight
through the [NB](glossary.md#negative-binomial-distribution) [variance](glossary.md#variance). Averaging normalised expression discards that and gives
a 3-cell pseudobulk the same influence as a 3000-cell one. Guard against
low-information pseudobulks with a minimum-cell rule (commonly $\ge 10$ cells
per sample x cell type) applied **before** looking at the outcome.

**[Mixed model](glossary.md#mixed-model) alternative.** Keep cell-level data and model the hierarchy:

$$\log \mathbb{E}[K_{gk}] = \log s_k + \mathbf{x}_{i(k)}^\top\boldsymbol\beta_g + u_{i(k)},
\qquad u_i \sim \mathcal{N}(0,\sigma_{u,g}^2), \tag{21.2}$$

where $K_{gk}$ is the count of gene $g$ in cell $k$, $s_k$ that cell's size
factor, $i(k)$ the donor cell $k$ came from, $\mathbf{x}_{i(k)}$ the donor's
[covariates](glossary.md#covariate) (condition), and $u_i$ a [random intercept](glossary.md#fixed-and-random-effects) for donor $i$ with
variance $\sigma_{u,g}^2$: the donor effect $b_i$ of (1.4) on the log scale.

This is a [Poisson](glossary.md#poisson-distribution)/NB GLMM with a donor random intercept. This retains
within-donor information (useful with very unbalanced cell numbers or
cell-level covariates) at much higher computational cost and with convergence
issues across 20,000 genes. For most two-condition designs, (21.1) and (21.2)
give similar answers, and (21.1) is easier to defend and audit.

**Differential expression vs differential state vs differential abundance.**

$$\underbrace{\text{DE}}_{\text{marker genes between cell types}} \ne
\underbrace{\text{DS}}_{\text{expression change within a cell type across conditions}} \ne
\underbrace{\text{DA}}_{\text{change in the proportion of that cell type}}. \tag{21.3}$$

where DE is differential expression between clusters, DS differential
state (a change within one cell type between conditions), and DA differential
abundance (a change in how common a cell type is).

Only DS and DA are condition-level claims requiring replication; marker-gene DE
between clusters defined on the same data is **circular** (Topic 18) and its
[p-values](glossary.md#p-value) are not valid.

**Differential abundance is [compositional](glossary.md#compositional-data).** Cell-type proportions per sample sum
to 1, so (2.7) applies: a genuine expansion of one population forces apparent
contraction of the others. Analyse counts with a total-cell [offset](glossary.md#offset),

$$Y_{ci} \sim \mathrm{NB}(\mu_{ci}, \phi_c), \qquad
\log\mu_{ci} = \log(\text{total cells}_i) + \mathbf{x}_i^\top\boldsymbol\beta_c, \tag{21.4}$$

where $Y_{ci}$ is the number of cells of type $c$ in sample $i$, $\mu_{ci}$
its [expected value](glossary.md#expected-value), $\phi_c$ the NB [dispersion](glossary.md#dispersion) (0.21) for that cell type, and
$\boldsymbol\beta_c$ the [log fold changes](glossary.md#fold-change-and-log-fold-change) in abundance. The offset
$\log(\text{total cells}_i)$ turns the model into one for proportions.

Alternatively, use a compositional method (Topic 26). Never run a [t-test](glossary.md#t-test) on raw proportions
and report all significant populations as independently changed.

**[Normalisation](glossary.md#normalisation) is task-specific.** Log-normalised or SCTransform values are for
visualisation, [clustering](glossary.md#clustering) and [embedding](glossary.md#embedding). Count-based testing uses raw counts
with an offset. Do not feed log-normalised values into a negative-binomial model.

**Batch/integration caution.** Integration (Harmony, [MNN](glossary.md#batch-integration), scVI) produces a
corrected *representation* for clustering. It does not produce valid corrected
expression values for inference. Keep an inferential path that returns to raw
counts with batch in the design (19.4).

### Decision rules

1. Donors are replicates. Cells are measurements. Always.
2. Pseudobulk by (cell type x sample) with sums; require a minimum cell count;
   analyse with bulk tools.
3. Separate DS from DA, and treat DA compositionally.
4. Multiplicity family = genes x cell types x [contrasts](glossary.md#contrast). Say which you adjusted.
5. Never use cluster-marker p-values as evidence of a condition effect.

## Topic 22: Flow, mass, and imaging cytometry

**Module:** `bioinformatics/22_cytometry_differential_abundance`

### The question

Millions of events, tens of markers, but a handful of specimens. The inferential
unit is the specimen.[^cyt1][^cyt2]

### Key equations

**Transformation.** Fluorescence and mass intensities span decades and can be
negative after compensation, so use arcsinh (2.5) with a modality-appropriate
cofactor: $c = 5$ for CyTOF, $c \approx 150$ for flow. [Clustering](glossary.md#clustering) and gating
happen on the transformed scale.

**From events to sample-level statistics.** After clustering, reduce to two
sample-level tables:

$$\text{counts } Y_{ci} \ (\text{cluster } c, \text{ sample } i), \qquad
\text{state } \bar{m}_{cji} = \operatorname{median}_{k \in (c,i)} m_{jk}. \tag{22.1}$$

where $Y_{ci}$ is the number of events (cells) of cluster $c$ in sample $i$,
$m_{jk}$ the (arcsinh-transformed) intensity of marker $j$ in event $k$, and
$\bar m_{cji}$ its median over the events of cluster $c$ in sample $i$.

**Differential abundance** uses a count model with a total-events [offset](glossary.md#offset) - the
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

**Rare populations.** With $Y_{ci}$ small, the [NB](glossary.md#negative-binomial-distribution) [variance](glossary.md#variance) is dominated by the
[Poisson](glossary.md#poisson-distribution) term. The relative [standard error](glossary.md#standard-error) of a proportion estimate is
approximately

$$\mathrm{RSE} \approx \frac{1}{\sqrt{Y_{ci}}}, \tag{22.4}$$

![Rare populations](docs/figures/topics/t22_rare_populations.png)

*Counting noise alone: 10 cells in a population give a 32% relative SE (left). Right: identical samples of a 0.1% population measured with 20,000 versus 500,000 events.*

so 100 events gives 10% RSE and 25 events gives 20%. Set a minimum-event
threshold from (22.4), pre-specified and outcome-independent.

**Batch/acquisition day** is a first-order effect in cytometry: include it in the
design (19.4), use bead [normalisation](glossary.md#normalisation) and a bridging reference sample in every
run, and check marker-wise distributions per day.

**Multiplicity family** = clusters x markers x [contrasts](glossary.md#contrast). A 20-cluster x 15-state
marker panel with 3 contrasts is 900 hypotheses.

### Decision rules

1. Specimen/donor is $n$; events are not replicates.
2. Counts with an offset for abundance; moderated [linear models](glossary.md#linear-regression) on medians for
   state.
3. Pre-specify minimum event counts and cluster resolution; report sensitivity
   to both.
4. Model acquisition batch; verify with reference samples.

## Topic 23: DNA methylation and epigenomics

**Module:** `bioinformatics/23_methylation_epigenomics`

### The question

Methylation is a bounded proportion measured with strong probe-level and
cell-composition [confounding](glossary.md#confounder). On which scale do we model, and what is the
confounder?[^meth1][^meth2]

### Key equations

**Beta and [M-values](glossary.md#beta-value-and-m-value).** From methylated and unmethylated intensities,

$$\beta = \frac{M_{\text{int}}}{M_{\text{int}} + U_{\text{int}} + \alpha}, \qquad
M = \log_2\frac{\beta}{1-\beta}. \tag{23.1}$$

where $M_{\text{int}}$ and $U_{\text{int}}$ are the methylated and unmethylated
probe intensities, $\alpha$ a small constant, $\beta$ the beta value (fraction
methylated) and $M$ the M-value (2.4).

![Beta versus M-values](docs/figures/topics/t23_beta_m.png)

*The same 3,000 CpGs: on the beta scale the spread depends on the mean (squeezed near 0 and 1); on the M scale it is roughly constant, as linear models assume.*

The constant $\alpha$ (typically 100) stabilises low-intensity probes. The
[variance](glossary.md#variance) of a beta value is intrinsically [heteroscedastic](glossary.md#heteroscedasticity) - near 0 or 1 it is
compressed by the boundary - so [linear models](glossary.md#linear-regression) on $\beta$ have systematically
wrong [standard errors](glossary.md#standard-error) for extreme probes. **Model on M, report on $\beta$.**[^meth1]
Convert an M-value effect back for reporting with
$\beta = 2^M/(2^M+1)$.

**Bisulfite sequencing** gives counts, not intensities: $y_{ij}$ methylated of
$N_{ij}$ total reads. Use a **[beta-binomial](glossary.md#beta-binomial-distribution)** [GLM](glossary.md#generalised-linear-model):

$$y_{ij}\mid \pi_{ij} \sim \mathrm{Bin}(N_{ij},\pi_{ij}), \quad
\pi_{ij}\sim\mathrm{Beta}(a_{ij},b_{ij}), \quad
\operatorname{logit}\mathbb{E}[\pi_{ij}] = \mathbf{x}_j^\top\boldsymbol\beta_i, \tag{23.2}$$

where $y_{ij}$ is the number of methylated reads at [CpG](glossary.md#cpg) $i$ in sample $j$,
$N_{ij}$ the total reads (coverage), $\pi_{ij}$ the sample's true methylation
fraction, $\mathrm{Beta}(a, b)$ the [beta distribution](glossary.md#beta-distribution)
for a fraction $\pi \in (0,1)$, with density
$\pi^{a-1}(1-\pi)^{b-1}/B(a,b)$, shapes $a, b > 0$ and mean $a/(a+b)$, $\mathbf{x}_j$ the sample's [covariates](glossary.md#covariate) and
$\boldsymbol\beta_i$ their effects at CpG $i$; the [overdispersion](glossary.md#overdispersion) below uses
$\rho = 1/(a+b+1)$.

Its variance $N\pi(1-\pi)[1+(N-1)\rho]$ carries the overdispersion that a
plain [binomial](glossary.md#binomial-distribution) misses. Coverage varies enormously across CpGs, and a binomial
model would treat a 200x site as 100x more certain than a 2x site without
accounting for biological variability.

**Cell composition is the dominant confounder.** Whole blood methylation mostly
measures *which cells are present*. The standard reference-based [deconvolution](glossary.md#deconvolution)
(Houseman) solves a constrained regression of the sample profile against a
reference matrix $\mathbf{R}$ of cell-type-specific methylation:

$$\hat{\mathbf{w}}_j = \arg\min_{\mathbf{w}\ge 0,\ \sum_c w_c = 1}
\big\|\mathbf{y}_j - \mathbf{R}\mathbf{w}\big\|_2^2. \tag{23.3}$$

where $\mathbf{y}_j$ is the methylation profile of sample $j$ across CpGs,
$\mathbf{R}$ the reference matrix (one column per cell type $c$), $\mathbf{w}$
the cell-type proportions ($w_c \ge 0$, summing to 1), and $\hat{\mathbf{w}}_j$
the estimated proportions for sample $j$.

Then decide, from biology, whether the estimated proportions $\hat{\mathbf{w}}$
are a **confounder** (adjust for them), a **[mediator](glossary.md#mediator)** (adjusting removes the
effect you wanted - see Topic 32), or the **outcome** itself.

**Probe-wise testing** is limma on M-values with [empirical Bayes](glossary.md#shrinkage-and-empirical-bayes) (20.6), followed
by [BH](glossary.md#benjamini-hochberg) across ~850,000 probes. Mandatory filtering, all outcome-independent:
detection [p-value](glossary.md#p-value) failures, cross-reactive probes, probes overlapping common
[SNPs](glossary.md#snp), and sex chromosomes (unless sex is the question).

**Regions, not just positions.** Neighbouring CpGs are spatially correlated, so
a DMR is more interpretable and better powered than isolated DMPs. Region-level
methods combine adjacent statistics with a kernel and assess significance by
[permutation](glossary.md#permutation-test), accounting for the [correlation](glossary.md#correlation) that makes naive combination
anticonservative.

**Differential variability** is a distinct hypothesis,

$$H_0: \operatorname{Var}(M_{ij} \mid \text{group } 1) = \operatorname{Var}(M_{ij} \mid \text{group } 2), \qquad
\text{tested on } \ |M_{ij} - \tilde{M}_{i,\text{group}(j)}| \tag{23.3a}$$

where $M_{ij}$ is the M-value of CpG $i$ in sample $j$ and
$\tilde{M}_{i,\text{group}(j)}$ the median of CpG $i$ in sample $j$'s group: a
group whose samples scatter more has larger absolute deviations, and a
moderated [t-test](glossary.md#t-test) on those deviations compares the spreads (a Levene-type
test). Changes in *variance* without mean changes are a real
epigenetic phenomenon.

**[Enrichment](glossary.md#gene-set-and-enrichment) [bias](glossary.md#bias).** Genes are represented by unequal numbers of probes on the
array (promoter CpG islands are densely covered), so a naive gene-set test on
"genes with a significant CpG" is biased toward gene length / probe count.
Correct for probes-per-gene (this is what `missMethyl::gometh` does).[^meth1]

**Epigenetic clocks.** A clock predicts age from methylation,

$$\widehat{\text{age}}_j = w_0 + \sum_{i \in \text{clock}} w_i\,\beta_{ij}, \qquad
\text{AgeAccel}_j = \widehat{\text{age}}_j - \big(\hat c_0 + \hat c_1\,\text{age}_j\big) \tag{23.3b}$$

where $\beta_{ij}$ is the beta value of clock CpG $i$ in sample $j$, $w_i$ the
weights learned by an elastic-net regression, $\text{age}_j$ chronological age,
and $\hat c_0 + \hat c_1\,\text{age}_j$ the fitted line of predicted on
chronological age across samples. A clock is a [penalised regression](glossary.md#lasso-and-ridge-regression), so everything in
Topic 31 applies: [normalisation](glossary.md#normalisation) and feature selection inside the fold, split by
donor, and validate externally. "[Age acceleration](glossary.md#age-acceleration)" is the *[residual](glossary.md#residual)* from
regressing predicted on chronological age; using raw predicted age as a
phenotype re-introduces the age signal you meant to remove.

### Decision rules

1. Model M, report $\beta$. Model bisulfite counts as beta-binomial.
2. Decide the causal role of cell composition before adjusting.
3. Filter probes by outcome-independent quality criteria first.
4. Use region-level inference for spatially correlated CpGs.
5. Correct gene-set tests for probe-number bias.

## Topic 24: Genotypes, GWAS, and statistical genetics

**Module:** `bioinformatics/24_gwas_association`

### The question

A million variants, [population structure](glossary.md#population-structure), relatedness, and linkage
disequilibrium. What makes an association real?[^gwas1]

### Key equations

**Additive model.** Code the [genotype](glossary.md#genotype) as [allele](glossary.md#allele) dosage $g \in \{0,1,2\}$:

$$\mathbb{E}[y_i \mid g_i] = \beta_0 + \beta_g g_i + \mathbf{z}_i^\top\boldsymbol\gamma. \tag{24.1}$$

where $y_i$ is the phenotype of person $i$, $g_i$ the number of copies of the
effect allele they carry, $\beta_g$ the change in mean phenotype per copy,
$\mathbf{z}_i$ [covariates](glossary.md#covariate) (age, sex, ancestry PCs) and $\boldsymbol\gamma$
(gamma) their coefficients.

$\beta_g$ is the per-allele effect. The additive coding has good [power](glossary.md#power) even when
the true model is dominant or recessive, which is why it is the default; test
non-additive models only with a reason.

**Hardy-Weinberg equilibrium** as a QC filter. With allele frequency $p$, the
expected genotype counts are $n p^2, 2np(1-p), n(1-p)^2$, and

$$X^2_{\mathrm{HWE}} = \sum_{k} \frac{(O_k - E_k)^2}{E_k} \ \sim\ \chi^2_1. \tag{24.2}$$

where $k$ runs over the three genotype classes, $O_k$ and $E_k$ are the
observed and expected counts, and $\chi^2_1$ the [chi-squared distribution](glossary.md#chi-square-distribution) with
1 degree of freedom (3 classes, minus 1 for the fixed total, minus 1 for
estimating $p$).

Strong HWE deviation in *controls* usually indicates genotyping error. Apply it
to controls only - a real disease association can cause HWE deviation in cases.

**Population structure.** Ancestry creates allele-frequency differences
correlated with phenotype, producing [confounding](glossary.md#confounder) at genome-wide scale. Two
standard fixes:

*Principal components of the genotype matrix* added as covariates in (24.1),
usually the top 10.

*Linear [mixed model](glossary.md#mixed-model) with a genetic relationship matrix*
$\mathbf{K} = \frac{1}{m}\tilde{\mathbf{G}}\tilde{\mathbf{G}}^\top$, where
$\tilde{\mathbf{G}}$ is the $n \times m$ matrix of standardised genotypes of $n$
people at $m$ [SNPs](glossary.md#snp), so $K_{ik}$ is how genetically similar persons $i$ and $k$
are. It handles both structure and cryptic relatedness:

$$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \mathbf{u} + \boldsymbol\varepsilon, \qquad
\mathbf{u}\sim\mathcal{N}(\mathbf{0},\sigma_g^2\mathbf{K}). \tag{24.3}$$

where $\mathbf{X}$ holds the SNP being tested plus covariates, $\mathbf{u}$ the
polygenic background effect of each person, $\sigma_g^2$ the genetic [variance](glossary.md#variance),
$\sigma_e^2$ the [residual](glossary.md#residual) variance of $\boldsymbol\varepsilon$, and
$h^2_{\mathrm{SNP}}$ the SNP [heritability](glossary.md#heritability).

The SNP heritability follows directly:
$h^2_{\mathrm{SNP}} = \sigma_g^2/(\sigma_g^2+\sigma_e^2)$.

**Genomic inflation factor.** Under the null, the median of a $\chi^2_1$ is
$0.4549$, so

$$\lambda_{\mathrm{GC}} = \frac{\operatorname{median}(\chi^2_{\text{obs}})}{0.4549}. \tag{24.4}$$

![Manhattan and Q-Q plots](docs/figures/topics/t24_manhattan_qq.png)

*Each dot is a SNP; three loci pass the genome-wide line. In the Q-Q plot, the bulk follows the diagonal ($\lambda_{GC}$ near 1) and only true signals lift off at the end.*

$\lambda \approx 1$ means calibrated. $\lambda > 1.05$ suggests residual
structure - **but** polygenic traits genuinely inflate $\lambda$ with large $n$,
so use [LD](glossary.md#linkage-disequilibrium) score regression to separate polygenicity (slope) from confounding
(intercept). A QQ plot of $-\log_{10}p$ is the visual version.

**Genome-wide significance.** The conventional threshold

$$\alpha_{\mathrm{GW}} = 5\times 10^{-8} \approx \frac{0.05}{10^6} \tag{24.5}$$

is a [Bonferroni correction](glossary.md#bonferroni-correction) for the ~1 million effectively independent common
variants in European-ancestry LD structure. It is not universal: denser
sequencing data and other ancestries need a stricter threshold.

**Linkage disequilibrium.** For alleles $A$ and $B$:

$$D = p_{AB} - p_A p_B, \qquad r^2 = \frac{D^2}{p_A(1-p_A)p_B(1-p_B)}. \tag{24.6}$$

where $p_A$ and $p_B$ are the frequencies of alleles $A$ and $B$ at two
nearby SNPs, $p_{AB}$ the frequency of chromosomes carrying both, $D$ the
*linkage disequilibrium* coefficient (0 if the two alleles occur together as
often as chance predicts), and $r^2$ the squared [correlation](glossary.md#correlation) between the two
allele indicators.

LD means significant variants come in correlated blocks. Clumping ($r^2 < 0.1$
within 250 kb) yields approximately independent signals; conditional analysis
and [fine-mapping](glossary.md#fine-mapping-and-credible-set) (computing [posterior](glossary.md#prior-and-posterior) inclusion probabilities and 95% credible
sets) identify likely causal variants. **The lead SNP is usually not the causal
variant.**

**Rare variants.** Single-variant tests have no power at [MAF](glossary.md#minor-allele-frequency) $< 0.1\%$, so
aggregate within a gene. Burden tests assume one direction of effect; SKAT is a
variance-component score test that does not:

$$Q = \sum_{j=1}^{J} w_j S_j^2, \qquad S_j = \mathbf{g}_j^\top(\mathbf{y}-\hat{\boldsymbol\mu}), \tag{24.7}$$

where $J$ is the number of rare variants in the gene, $\mathbf{g}_j$ the vector
of allele dosages of variant $j$ across individuals, $\hat{\boldsymbol\mu}$ the
fitted values of the null model (covariates only), $S_j$ the score of variant
$j$ (large when carriers have unusual phenotypes), $w_j$ a weight that usually
up-weights rarer variants, and $Q$ the SKAT statistic, which follows a mixture
of $\chi^2_1$s. Squaring $S_j$ is what lets effects of opposite sign add up
instead of cancelling. SKAT-O adaptively combines the two.

**[Polygenic scores](glossary.md#polygenic-score).**

$$\mathrm{PGS}_i = \sum_{j=1}^{m} \hat\beta_j g_{ij}. \tag{24.8}$$

where $\hat\beta_j$ is the [GWAS](glossary.md#gwas) effect estimate of variant $j$, $g_{ij}$ the
dosage of person $i$ at variant $j$, and $m$ the number of variants in the
score.

Three failure modes: (i) weights fitted and evaluated on overlapping samples
([leakage](glossary.md#data-leakage)); (ii) LD not accounted for (use LDpred/lassosum rather than raw
clumping when possible); (iii) **portability decay**: scores trained in
European-ancestry cohorts typically lose 50-80% of their predictive $R^2$ in
African-ancestry cohorts because LD patterns and allele frequencies differ.
Report the ancestry of both training and test data.

**Mendelian [randomisation](glossary.md#randomisation).** Using variants as instruments for exposure $X$ on
outcome $Y$, the inverse-variance-weighted estimate is

$$\hat\beta_{\mathrm{IVW}} = \frac{\sum_j \hat\beta_{Xj}\hat\beta_{Yj}/\sigma_{Yj}^2}
{\sum_j \hat\beta_{Xj}^2/\sigma_{Yj}^2}. \tag{24.9}$$

Valid only under three assumptions: relevance ($\beta_{Xj}\ne0$; check the
F-statistic $> 10$), independence (no confounding of instrument-outcome), and
**exclusion restriction** (no pathway from instrument to outcome except through
$X$). The third is untestable; MR-Egger's intercept and weighted-median
[estimators](glossary.md#estimator) are sensitivity analyses for horizontal pleiotropy, not proofs.

### Decision rules

1. Do QC first: call rates, MAF, HWE in controls, sex checks, relatedness,
   heterozygosity [outliers](glossary.md#outlier).
2. Control structure with PCs or an LMM; verify with $\lambda_{\mathrm{GC}}$ and
   a QQ plot.
3. Clump before counting "independent loci"; fine-map before naming a gene.
4. Never evaluate a PGS in samples that contributed to its weights, and report
   ancestry transferability.

## Topic 25: Proteomics and metabolomics

**Module:** `bioinformatics/25_proteomics_missing_values`

### The question

Continuous intensities with run-order drift, plex effects, and 20-50% missing
values whose mechanism depends on abundance.[^prot1][^prot2]

### Key equations

**[Log transform](glossary.md#log-transform) first.** MS intensities are multiplicative-error, right-skewed,
and span orders of magnitude:

$$y = \log_2(\text{intensity}). \tag{25.1}$$

where intensity is the raw MS signal of a peptide or protein and $y$ its log2
value, on which a difference of 1 is a two-fold change.

On the log scale, differences are [log fold changes](glossary.md#fold-change-and-log-fold-change) (5.11) and the [variance](glossary.md#variance) is
approximately constant - both prerequisites for [linear models](glossary.md#linear-regression).

**[Normalisation](glossary.md#normalisation).** Median (or [quantile](glossary.md#quantile), or VSN) normalisation removes
sample-loading differences:

$$y^{*}_{gj} = y_{gj} - \operatorname{median}_g(y_{gj}) + \operatorname{median}_j\operatorname{median}_g(y_{gj}). \tag{25.2}$$

where $y_{gj}$ is the log intensity of protein $g$ in sample $j$,
$\operatorname{median}_g(y_{gj})$ sample $j$'s median over proteins, and the last
term (the median of those sample medians) keeps values on the original scale.

For metabolomics with pooled QC samples injected throughout the run, fit a
LOESS curve of QC intensity against injection order per feature and correct the
drift. Always plot intensity vs run order before and after.

**Peptide-to-protein summarisation.** Median polish or a robust linear model on
peptide-level data,

$$y_{pij} = \mu_i + \text{peptide}_p + \text{sample}_j + \varepsilon, \tag{25.3}$$

is far more robust than summing intensities, because peptides differ by orders
of magnitude in ionisation efficiency and a missing high-intensity peptide would
otherwise look like protein down-regulation. Shared (razor) peptides should be
excluded or explicitly modelled.

**Missingness is abundance-dependent.** Plot per-protein missingness rate vs
mean observed intensity; a strong negative slope is the signature of
left-censoring (Topic 15). The right treatment is a mixture:

![Abundance-dependent missingness](docs/figures/topics/t25_missing_intensity.png)

*Left: proteins with low observed intensity are missing most often. Right: the values that go missing are the low ones, which is the MNAR pattern that imputation must respect.*

- Proteins missing **systematically in one condition** -> MNAR; impute from a
  down-shifted distribution or model with (15.8).
- Proteins missing **sporadically** -> MAR; use a MAR-appropriate imputer (kNN,
  MissForest) or a model that tolerates missingness.

Applying one imputer to both classes is the standard mistake, and it creates
either false positives (down-shifting MAR values) or false negatives
(mean-imputing MNAR values).

**Testing with moderated linear models.** With few replicates, borrow strength
across proteins exactly as in (20.6). Include plex/batch/run in the design:

$$y_{gj} = \beta_{0g} + \beta_{1g}\,\text{condition}_j + \gamma_{g,\text{plex}(j)} + \varepsilon_{gj}. \tag{25.4}$$

where $y_{gj}$ is the log intensity of protein $g$ in sample $j$,
$\beta_{1g}$ the condition effect, and $\gamma_{g,\text{plex}(j)}$ (gamma) the
shift of the TMT plex (batch) in which sample $j$ was measured.

For TMT designs, the plex is a **block**, and the within-plex comparison is the
precise one - design so that each plex contains a balanced set of conditions plus
a common reference channel.

### Decision rules

1. Log-transform, then normalise, then summarise to protein level - in that
   order, and inspect after each step.
2. Diagnose the missingness mechanism before choosing an imputer, and classify
   features into MNAR and MAR groups.
3. Model plex/batch/run-order structure explicitly.
4. Report how many proteins were quantified in how many samples; a "significant"
   protein observed in 3 of 20 samples is a QC finding, not a biological one.

## Topic 26: Microbiome and compositional data

**Module:** `bioinformatics/26_microbiome_compositional`

### The question

Sequencing measures *relative* abundance. Which questions can relative data
answer, and which require absolute quantification?[^mb1][^mb2]

### Key equations

**The problem, stated precisely.** Observed counts are a [multinomial](glossary.md#multinomial-distribution) sample of
unknown depth from unknown absolute abundances $\mathbf{A}$:

$$\mathbf{Y}_j \sim \mathrm{Multinomial}\big(N_j,\ \mathbf{A}_j/\textstyle\sum_d A_{dj}\big). \tag{26.1}$$

![Compositional closure](docs/figures/topics/t26_closure.png)

*Two taxa whose absolute abundances are independent (left) look correlated once each sample is turned into shares (right), because a third taxon's bloom shrinks both shares together.*

Only the *ratios* in $\mathbf{A}_j$ are identifiable. If one taxon blooms, every
other taxon's relative abundance falls even with constant absolute abundance.
By (2.7) the induced [covariances](glossary.md#covariance) must sum to zero.

**Log-ratio transformations** map the simplex to real space, where standard
methods are valid. With $g(\mathbf{x}) = \big(\prod_d x_d\big)^{1/D}$ the
geometric mean:

$$\operatorname{clr}(\mathbf{x}) = \left(\log\frac{x_1}{g(\mathbf{x})},\dots,\log\frac{x_D}{g(\mathbf{x})}\right), \tag{26.2}$$

$$\operatorname{alr}(\mathbf{x}) = \left(\log\frac{x_1}{x_D},\dots,\log\frac{x_{D-1}}{x_D}\right). \tag{26.3}$$

where $\mathbf{x} = (x_1, \dots, x_D)$ are the abundances of the $D$ taxa in
one sample and $g(\mathbf{x}) = (x_1 x_2 \cdots x_D)^{1/D}$ their geometric mean;
[clr](glossary.md#centred-log-ratio) divides by $g(\mathbf{x})$, alr by the last taxon $x_D$.

clr is symmetric across taxa but its components sum to zero, so the clr
covariance matrix is singular (rank $D-1$) - you cannot invert it for a
graphical model without a further step. alr breaks the symmetry by picking a
reference; ilr uses an orthonormal basis and is non-singular but not directly
interpretable per taxon. The **Aitchison distance** (18.5) is the Euclidean
distance between clr vectors and is the principled distance for compositions.

**Zeros are the practical obstacle.** $\log 0$ is undefined, and microbiome
tables are 70-90% zeros. Distinguish:
- *Sampling zeros* - present but not observed at this depth. A pseudocount or a
  Bayesian-multiplicative replacement is reasonable.
- *Structural zeros* - genuinely absent from that environment. These should be
  modelled, not filled.

Report the pseudocount and show that conclusions survive a change in it: a
sensitivity analysis over $c \in \{0.5, 1, \text{Bayesian}\}$ is cheap and
frequently changes results.

**ANCOM-BC's [bias](glossary.md#bias) correction.** The model recognises that observed counts
reflect a sample-specific sampling fraction $d_j$:

$$\mathbb{E}\big[\log Y_{dj}\big] = \log A_{dj} + \log d_j, \tag{26.4}$$

and estimates the nuisance $\log d_j$ from the data (as a location shift common
to all taxa within a sample), then tests taxon-wise [linear models](glossary.md#linear-regression) on the
bias-corrected log abundances with [covariates](glossary.md#covariate), repeated measures and
multiplicity control.[^mb1][^mb2] This is why ANCOM-BC2 controls [FDR](glossary.md#false-discovery-rate) where
naive relative-abundance tests do not.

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
common depth *for diversity estimation* or use a coverage-based [estimator](glossary.md#estimator) -
this is one of the few places where rarefying is defensible, unlike for
differential abundance where it discards data.

**Beta diversity and [PERMANOVA](glossary.md#permanova).** Test group differences on a distance matrix by
partitioning sums of squares (from the distances alone, via the Gower-centred
matrix) and permuting labels:

$$F = \frac{\mathrm{SS}_{\text{between}}/(a-1)}{\mathrm{SS}_{\text{within}}/(N-a)},
\qquad p \ \text{from } B \ \text{label permutations (4.12)}. \tag{26.6}$$

where $a$ is the number of groups, $N$ the number of samples, $B$ the number of
label [permutations](glossary.md#permutation-test), and the sums of squares are computed from the pairwise
distances $d_{ij}$: $\mathrm{SS}_{\text{total}} = \frac1N\sum_{i<j} d_{ij}^2$,
$\mathrm{SS}_{\text{within}} = \sum_{\text{groups}} \frac{1}{n_g}\sum_{i<j \in g} d_{ij}^2$,
and $\mathrm{SS}_{\text{between}} = \mathrm{SS}_{\text{total}} - \mathrm{SS}_{\text{within}}$.

**The essential caveat:** PERMANOVA is sensitive to differences in *dispersion*
as well as in *location*. A significant result may mean "the groups have
different centroids" or "one group is more variable". Always run a dispersion
test (`betadisper`/PERMDISP) alongside, and report both.

**[Correlation](glossary.md#correlation) networks.** Pearson correlation on relative abundances is invalid
by (2.7). Use proportionality ($\varphi$, $\rho_p$) or SparCC/SPIEC-EASI, which
operate on log-ratios and estimate a sparse [precision matrix](glossary.md#precision-matrix-and-partial-correlation) (10.6).

### Decision rules

1. State whether the claim is about relative or absolute abundance. Only spike-in
   or qPCR-anchored data support absolute claims.
2. Transform with log-ratios before distance, ordination, correlation or [PCA](glossary.md#principal-component-analysis).
3. Handle zeros explicitly; report the choice and a sensitivity analysis.
4. Use bias-corrected differential abundance (26.4), and pair every PERMANOVA
   with a dispersion test.
5. Rarefy only for diversity, never for differential abundance.

## Topic 27: Spatial transcriptomics and spatial omics

**Module:** `bioinformatics/27_spatial_omics`

### The question

Neighbouring spots are correlated by construction. What is a spatial claim, and
what is a patient-level claim?[^spa1]

### Key equations

**Spatial [autocorrelation](glossary.md#autocorrelation): [Moran's I](glossary.md#morans-i).** With spatial weights $w_{ij}$
(e.g. $k$-nearest-neighbour or a distance kernel) and $W = \sum_{i\ne j} w_{ij}$:

$$I = \frac{n}{W}\cdot\frac{\sum_{i}\sum_{j} w_{ij}(x_i-\bar{x})(x_j-\bar{x})}
{\sum_i (x_i-\bar{x})^2}, \qquad \mathbb{E}_0[I] = -\frac{1}{n-1}. \tag{27.1}$$

$I$ is a spatially weighted [correlation](glossary.md#correlation): positive means nearby locations are
similar. Note $\mathbb{E}_0[I] = -1/(n-1)$, **not zero**: a common error in
reporting.

**Geary's C** is more sensitive to local differences:

$$C = \frac{(n-1)\sum_i\sum_j w_{ij}(x_i-x_j)^2}{2W\sum_i (x_i-\bar{x})^2},
\qquad \mathbb{E}_0[C] = 1. \tag{27.2}$$

where $C$ is Geary's statistic, $x_i$ the value at location $i$, $w_{ij}$ the
spatial weights and $W$ their sum as in (27.1). $C < 1$ means neighbours are
similar, $C > 1$ that they differ.

![Moran's I](docs/figures/topics/t27_morans_i.png)

*Three spatial patterns of one gene and their Moran's I: near 0 for random, near +1 for patches, negative for alternation.*

Significance is best assessed by permuting values over locations, because the
normal approximation is poor for irregular lattices and [skewed](glossary.md#skewness) expression.

**Spatially variable genes.** The Gaussian-process formulation decomposes
expression [variance](glossary.md#variance) into a spatial and a non-spatial part:

$$\mathbf{y}_g \sim \mathcal{N}\big(\mu_g\mathbf{1},\ \sigma_{s,g}^2\mathbf{K}(\boldsymbol\ell) + \sigma_{n,g}^2\mathbf{I}\big), \tag{27.3}$$

with $\mathbf{K}$ a kernel on the spatial coordinates (e.g. squared exponential
with length scale $\ell$). The test is $H_0: \sigma_{s,g}^2 = 0$ - a
variance-component test on the boundary, so the null is again a $\chi^2$ mixture
(Topic 14), not $\chi^2_1$.

**Counts remain counts.** Visium spots have widely varying total [UMI](glossary.md#umi), so use
an [offset](glossary.md#offset):

$$\log\mathbb{E}[Y_{gs}] = \log(\text{total}_s) + f_g(\text{location}_s). \tag{27.4}$$

where $Y_{gs}$ is the count of gene $g$ in spot $s$, $\text{total}_s$ the
spot's total UMI count, and $f_g$ a smooth function of the spot's coordinates
(for example a 2-D [spline](glossary.md#spline) or [Gaussian](glossary.md#normal-distribution) process).

**[Deconvolution](glossary.md#deconvolution).** Each spot mixes several cells, so spot expression is
approximately a convex combination of cell-type profiles:

$$\mathbb{E}[\mathbf{y}_s] = \sum_{c} w_{cs}\boldsymbol\theta_c, \qquad
w_{cs}\ge0,\ \sum_c w_{cs} = 1. \tag{27.5}$$

where $\mathbf{y}_s$ is the expression vector of spot $s$, $c$ indexes cell
types, $\boldsymbol\theta_c$ the expression profile of cell type $c$ (from a
single-cell reference), and $w_{cs}$ the fraction of spot $s$ made of cell type
$c$.

The estimated $\hat{w}_{cs}$ carry substantial uncertainty that downstream
analyses almost always ignore. Propagate it ([bootstrap](glossary.md#bootstrap) or [posterior](glossary.md#prior-and-posterior) draws) or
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
[p-values](glossary.md#p-value) describe that section. A condition-level claim needs multiple patients:
compute a per-section summary (mean domain composition, Moran's I, cell-type
proportion), then model those $n_{\text{patients}}$ summaries - or use a mixed
model with a patient [random effect](glossary.md#fixed-and-random-effects) (Topic 14). This is exactly (1.5) again, and
recent spatial methods are explicitly moving toward replicated, sample-level
comparisons.[^spa1]

**Edge effects.** Locations near the tissue boundary have fewer neighbours,
biasing $I$ and $K$. Use a toroidal correction, a buffer zone, or an
edge-corrected [estimator](glossary.md#estimator).

### Decision rules

1. Never treat spots or cells as patient replicates.
2. Build the neighbourhood graph deliberately ($k$, radius, kernel) and report
   sensitivity to it.
3. Use [permutation](glossary.md#permutation-test) nulls that preserve tissue geometry.
4. Keep counts as counts with a total-UMI offset (27.4).
5. Propagate deconvolution uncertainty or state that you did not.

## Topic 28: Time-course, longitudinal, and survival data

**Module:** `core/28a_survival_and_longitudinal`, `bioinformatics/28b_survival_biomarkers`

### The question

Time enters as a trajectory (repeated measurements) or as an outcome
(time-to-event with [censoring](glossary.md#censoring)). These need different machinery.[^surv1]

### Part A: longitudinal trajectories

**Do not analyse repeated visits as independent.** The model is (14.1) with a
[random intercept](glossary.md#fixed-and-random-effects) and slope:

$$y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i})t_{ij} + \mathbf{x}_i^\top\boldsymbol\gamma + \varepsilon_{ij}, \tag{28.1}$$

$$\begin{pmatrix} b_{0i}\\ b_{1i}\end{pmatrix} \sim
\mathcal{N}\!\left(\mathbf{0},\ \begin{pmatrix}\tau_0^2 & \tau_{01}\\ \tau_{01} & \tau_1^2\end{pmatrix}\right). \tag{28.2}$$

where $y_{ij}$ is the outcome of subject $i$ at visit $j$, $t_{ij}$ the time
of that visit, $\beta_0$ and $\beta_1$ the population intercept and slope,
$b_{0i}$ and $b_{1i}$ subject $i$'s deviations from them, $\mathbf{x}_i$
baseline [covariates](glossary.md#covariate) with coefficients $\boldsymbol\gamma$ (gamma), $\tau_0^2$
and $\tau_1^2$ (tau) the [variances](glossary.md#variance) of intercepts and slopes across subjects, and
$\tau_{01}$ their [covariance](glossary.md#covariance).

The **treatment x time [interaction](glossary.md#interaction)** is the [estimand](glossary.md#estimand) for "do the groups diverge
over time"; a main effect of treatment in (28.1) only describes the baseline
difference.

**Nonlinear trajectories.** Replace $t$ with a [spline](glossary.md#spline) basis (11.13), and test
the difference between smooth curves with a partial F (11.6) comparing
`y ~ ns(t,df) + group` against `y ~ ns(t,df)*group`. This is the standard
approach for expression time courses.

**Cross-sectional $\ne$ longitudinal.** A cross-sectional age association mixes
between-person differences (cohort effects, survival [bias](glossary.md#bias)) with within-person
change. Separate them explicitly by including both the person-mean and the
within-person deviation:

$$y_{ij} = \beta_B\,\bar{t}_i + \beta_W\,(t_{ij}-\bar{t}_i) + \dots \tag{28.3}$$

where $t_{ij}$ is the time-varying covariate (for example age) of person $i$
at visit $j$, $\bar t_i$ that person's average, $\beta_B$ the between-person
effect (do people with higher average $t$ have higher $y$?) and $\beta_W$ the
within-person effect (does $y$ change when the same person's $t$ changes?) -
usually the biological question.

### Part B: survival

**Fundamental quantities.**

$$S(t) = \Pr(T>t), \qquad
h(t) = \lim_{\Delta\to0}\frac{\Pr(t\le T<t+\Delta \mid T\ge t)}{\Delta}
= -\frac{d}{dt}\log S(t), \tag{28.4}$$

$$S(t) = \exp\!\left(-\int_0^t h(u)\,du\right) = \exp\big(-H(t)\big). \tag{28.5}$$

where $T$ is the time to the event, $S(t)$ the *survival function* (the
chance of still being event-free at $t$), $h(t)$ the *[hazard](glossary.md#hazard-and-hazard-ratio)* (the event rate
among those still at risk at $t$), $\Delta$ (delta) a short time window,
$H(t) = \int_0^t h(u)\,du$ the *cumulative hazard*, and $u$ a dummy time
variable for the integral.

**Censoring.** With right-censoring we observe $(\tilde{T}_i, \delta_i)$ where
$\tilde{T}_i = \min(T_i, C_i)$ and $\delta_i = \mathbb{1}\{T_i \le C_i\}$.
Validity requires **non-informative censoring**: $T \perp C$ given covariates.
Dropping censored subjects, or treating the censoring time as an event, both
bias the estimate badly.

**[Kaplan-Meier](glossary.md#kaplan-meier-curve).** At distinct event times $t_{(1)}<\dots<t_{(k)}$ with $d_i$
events among $n_i$ at risk:

$$\hat{S}(t) = \prod_{t_{(i)}\le t}\left(1 - \frac{d_i}{n_i}\right), \tag{28.6}$$

with **Greenwood's** variance

$$\widehat{\operatorname{Var}}\big(\hat{S}(t)\big) = \hat{S}(t)^2
\sum_{t_{(i)}\le t}\frac{d_i}{n_i(n_i-d_i)}. \tag{28.7}$$

where $\hat S(t)$ is the Kaplan-Meier estimate (28.6) and the sum runs over
event times up to $t$, with $d_i$ events among $n_i$ at risk at each.

Build CIs on the $\log(-\log S)$ scale so they stay inside $[0,1]$. Always
display the number-at-risk table: the right tail of a KM curve is estimated from
very few subjects and looks far more precise than it is.

![Kaplan-Meier curves](docs/figures/glossary/kaplan_meier.png)

*Each step down is an event; ticks mark patients censored (still event-free when last seen).*

**[Log-rank test](glossary.md#log-rank-test).** Summing over event times, with $E_{1i}$ the expected events in
group 1 under $H_0$ and $V_i$ the [hypergeometric](glossary.md#hypergeometric-distribution) variance:

$$Z = \frac{\sum_i (d_{1i} - E_{1i})}{\sqrt{\sum_i V_i}} \ \dot\sim\ \mathcal{N}(0,1),
\qquad E_{1i} = d_i\frac{n_{1i}}{n_i},\quad
V_i = \frac{d_i(n_i-d_i)n_{1i}n_{2i}}{n_i^2(n_i-1)}. \tag{28.8}$$

where $i$ runs over the distinct event times, $d_i$ is the number of events
at that time, $n_i$ the number at risk, $d_{1i}$, $n_{1i}$ and $n_{2i}$ the
events in group 1 and the numbers at risk in groups 1 and 2, and $Z$ the
log-rank statistic: observed minus expected events in group 1, in SE units.

The log-rank test is most powerful under **proportional hazards** and can have
near-zero [power](glossary.md#power) when curves cross.

**Cox proportional hazards.**

$$h_i(t) = h_0(t)\exp\big(\mathbf{x}_i^\top\boldsymbol\beta\big), \tag{28.9}$$

with $h_0$ left unspecified. $\boldsymbol\beta$ is estimated from the partial
[likelihood](glossary.md#likelihood-and-maximum-likelihood), which conditions on the risk set at each event and so cancels $h_0$:

$$L(\boldsymbol\beta) = \prod_{i:\ \delta_i=1}
\frac{\exp(\mathbf{x}_i^\top\boldsymbol\beta)}{\sum_{j\in R(t_i)}\exp(\mathbf{x}_j^\top\boldsymbol\beta)}. \tag{28.10}$$

where the product runs over subjects with an observed event ($\delta_i = 1$),
$t_i$ is subject $i$'s event time, $R(t_i)$ the *risk set* (everyone still
under observation just before $t_i$), and $\mathbf{x}_i$ subject $i$'s
covariates. Each factor is the chance that, given one event happened at $t_i$,
it happened to subject $i$ rather than anyone else at risk.

$e^{\beta_k}$ is a **hazard ratio**: a ratio of instantaneous event rates among
those still at risk, *not* a risk ratio and not a ratio of survival times.
Effective sample size for a Cox model is the **number of events**, not the
number of subjects - the usual guidance is $\ge 10$ events per covariate.

**Checking proportional hazards.** Scaled Schoenfeld [residuals](glossary.md#residual) should have zero
slope against (transformed) time:

$$\mathbb{E}\big[s^{*}_{ik}\big] + \hat\beta_k \approx \beta_k(t). \tag{28.11}$$

where $s^{*}_{ik}$ is the scaled Schoenfeld residual of covariate $k$ at the
$i$-th event, $\hat\beta_k$ its Cox coefficient, and $\beta_k(t)$ the coefficient
allowed to change with time. A flat line of $s^* + \hat\beta_k$ against time
means proportional hazards hold.

If PH fails: stratify on the offending covariate, add a time-varying
coefficient $\beta_k(t)$, or switch estimand to restricted mean survival time,

$$\mathrm{RMST}(\tau) = \int_0^{\tau} S(t)\,dt, \tag{28.12}$$

where $\tau$ (tau) is a fixed time horizon chosen in advance and
$\mathrm{RMST}(\tau)$ the area under the survival curve up to $\tau$: the
average event-free time within the first $\tau$ units.

The RMST difference between groups is interpretable in months of life gained and
requires no PH assumption. RMST is increasingly preferred when hazards are
non-proportional.

**[Competing risks](glossary.md#competing-risks).** With a competing event, $1 - \hat{S}_{\mathrm{KM}}$
**overestimates** the probability of the event of interest. Use the cause-specific
cumulative incidence function:

$$\mathrm{CIF}_k(t) = \int_0^t S(u^-)\,h_k(u)\,du. \tag{28.13}$$

where $k$ labels the event type of interest, $h_k$ its cause-specific hazard,
$S(u^-)$ the chance of being free of *every* event type just before time $u$,
and $\mathrm{CIF}_k(t)$ the probability of having had event $k$ by time $t$.

![RMST and competing risks](docs/figures/topics/t28_rmst_competing.png)

*Left: the shaded area between the survival curves up to $\tau$ is the RMST difference, in years. Right: when death prevents relapse, 1 - KM (red) overstates the risk of relapse; the cumulative incidence (blue) does not.*

Model cause-specific hazards for aetiology; use Fine-Gray subdistribution
hazards for absolute risk prediction.

**Two biases to name explicitly.**

*[Immortal time bias](glossary.md#selection-bias-and-immortal-time)*: classifying subjects by an exposure that can only occur
after time zero (e.g. "responders") guarantees the exposed group survived long
enough to be classified. Fix with time-dependent covariates or landmark
analysis.

*Optimal cut-point bias*: dichotomising a continuous biomarker at the
"most significant" cut-point and reporting the resulting [p-value](glossary.md#p-value) is a
maximally-selected statistic with a badly inflated [Type I error](glossary.md#type-i-error). Keep the
biomarker continuous (with splines if needed), or pre-specify the cut-point and
validate externally.

### Decision rules

1. Repeated measures -> [mixed model](glossary.md#mixed-model) with treatment x time (28.1); report the
   interaction, and separate between- from within-person effects (28.3).
2. Time-to-event -> Kaplan-Meier + Cox, with a PH check (28.11) and an
   at-risk table.
3. Count events, not subjects, when judging power.
4. Competing risks -> CIF (28.13), never $1-\mathrm{KM}$.
5. Never dichotomise a biomarker at a data-chosen optimal cut-point.

# Part VI: Gene sets and systems-level inference

## Topic 29: Functional enrichment and pathway statistics

**Module:** `bioinformatics/29_gene_set_enrichment`

### The question

Your gene list is enriched for "immune response". Against what background, under
which [null hypothesis](glossary.md#null-and-alternative-hypothesis), and does gene-gene [correlation](glossary.md#correlation) invalidate the [p-value](glossary.md#p-value)?
(Usually, yes.)[^gsea1][^gsea2]

### Key equations

**Over-representation analysis (ORA).** With $N$ genes in the universe, $K$ in
the pathway, $n$ in your list and $k$ in the overlap, the null of random
selection gives the [hypergeometric](glossary.md#hypergeometric-distribution) distribution:

$$\Pr(X = k) = \frac{\binom{K}{k}\binom{N-K}{n-k}}{\binom{N}{n}}, \qquad
p = \Pr(X \ge k) = \sum_{x=k}^{\min(n,K)}\Pr(X=x). \tag{29.1}$$

(Equation (29.1) is Fisher's exact test on the $2\times2$ overlap table.) Three
ways ORA goes wrong:

1. **The universe $N$.** It must be the set of genes *that could have been
   detected and tested* - not all annotated genes in the genome. Using the whole
   genome when you tested 12,000 expressed genes makes every p-value too
   *small*: a larger $N$ shrinks the expected overlap $nK/N$, so the observed
   overlap looks more extreme than it is.
2. **The threshold.** A gene at $q = 0.051$ contributes nothing while one at
   $q = 0.049$ contributes fully. ORA discards the ranking.
3. **Detectability [bias](glossary.md#bias).** Long, highly expressed genes are more likely to reach
   significance. Pathways enriched for long genes (e.g. neuronal, ECM) come out
   significant in almost any RNA-seq screen unless you correct for it.

**Competitive vs self-contained nulls.** This distinction determines what your
p-value means:

$$H_0^{\text{self}}: \text{no gene in the set is associated with the phenotype}, \tag{29.2}$$

$$H_0^{\text{comp}}: \text{genes in the set are no more associated than genes outside it}. \tag{29.3}$$

where $H_0^{\text{self}}$ and $H_0^{\text{comp}}$ are the self-contained and
competitive null hypotheses.

Permuting **sample labels** tests (29.2); permuting **gene labels** tests (29.3).
They answer different questions and can disagree. GSEA's classic [permutation](glossary.md#permutation-test) is
over samples but its null distribution is built across [gene sets](glossary.md#gene-set-and-enrichment), which makes it
a hybrid - one reason its p-values have been criticised.

**GSEA enrichment score.** With genes ranked by a statistic $r_g$, walk the
ranked list and accumulate:

$$\mathrm{ES} = \max_{i}\left|\ \sum_{g_j \in S,\ j\le i}\frac{|r_j|^{w}}{N_R}
\;-\; \sum_{g_j \notin S,\ j\le i}\frac{1}{N - N_S}\ \right|, \quad
N_R = \sum_{g_j\in S}|r_j|^{w}. \tag{29.4}$$

where $S$ is the gene set, $N$ the number of genes ranked, $N_S$ the number in
the set, $g_j$ the gene at rank $j$, $r_j$ its statistic, $w$ a weight exponent,
and $N_R$ a normaliser that makes the in-set steps sum to 1. Walking down the
list, the running sum goes up at each set member and down at each non-member;
ES is its largest excursion from 0.

![GSEA running sum](docs/figures/topics/t29_gsea.png)

*Walking down 2,000 ranked genes, the running sum steps up at each member of the set (middle strip) and down otherwise; the peak is the enrichment score.*

With $w = 0$ this is a Kolmogorov-Smirnov statistic; $w = 1$ (the default) weights
by effect magnitude. The ES is normalised (NES) by the mean of the null
distribution for sets of that size, because ES scales with set size.

**Inter-gene correlation destroys the naive null.** Genes in a pathway are
co-regulated, so they are not independent draws. The [variance](glossary.md#variance) of the mean
statistic in a set of $m$ correlated genes is inflated by exactly the design
effect (1.8):

$$\mathrm{VIF} = 1 + (m-1)\bar\rho, \tag{29.5}$$

where $\bar\rho$ is the mean pairwise inter-gene correlation. With $m = 100$ and
a modest $\bar\rho = 0.05$, $\mathrm{VIF} \approx 5.95$ - the naive test
statistic is inflated by $\sqrt{5.95} \approx 2.4$. **`CAMERA` estimates
$\bar\rho$ from the data and divides it out**, which is the most important
reason to prefer it over an uncorrected competitive test. Note that (29.5) is
the *same* formula as (1.8) and (21.x): correlated units, whether cells in a
donor or genes in a pathway, always inflate variance the same way.

**Rotation tests (ROAST)** give a self-contained test valid for small samples by
rotating [residual](glossary.md#residual) vectors instead of permuting labels, which works when there are
too few samples for permutation to have resolution ($n = 3$ per group gives only
$\binom{6}{3} = 20$ permutations, so the minimum p-value is $0.05$).

**Multiplicity across pathways.** GO has ~20,000 terms in a deeply nested
hierarchy, so tests are massively redundant - a significant child term drags its
parents along. [BH](glossary.md#benjamini-hochberg) across terms is the minimum; better, report leading-edge genes,
collapse redundant terms (semantic similarity [clustering](glossary.md#clustering)), and show the overlap
structure.

**Identifier and annotation versioning.** Gene symbols change (and Excel still
converts `SEPT7` to a date). Map to stable identifiers (Ensembl/Entrez), record
the annotation database version, and report how many genes failed to map -
unmapped genes silently shrink the universe.

### Decision rules

1. Prefer ranked/competitive tests using the full statistic vector over
   threshold-based ORA.
2. Define the universe as the tested, detectable genes.
3. Use a method that accounts for inter-gene correlation (29.5).
4. Correct for detectability bias (gene length, probe number, expression level).
5. Report leading-edge genes and set overlap, and record annotation versions.

## Topic 30: Networks and multivariate integration

**Module:** `bioinformatics/30_networks_and_multiomics`

### The question

Which coordinated programmes exist across features and assays, and would they
appear again in an independent cohort?

### Key equations

**Co-expression networks (WGCNA).** Soft-threshold the [correlation](glossary.md#correlation) to
approximate a scale-free topology:

$$a_{ij} = \big|\operatorname{cor}(x_i,x_j)\big|^{\beta}. \tag{30.1}$$

where $a_{ij}$ is the connection strength between genes $i$ and $j$, $x_i$
and $x_j$ their expression profiles, and $\beta$ the soft-thresholding power:
with $\beta = 6$, a correlation of 0.9 gives $a = 0.53$ and 0.5 gives
$a = 0.016$.

Choosing $\beta$ by scale-free fit avoids the arbitrariness of a hard cutoff and
emphasises strong correlations. The topological overlap measure adds shared
neighbourhood information, which is more robust to noise than pairwise
correlation:

$$\mathrm{TOM}_{ij} = \frac{\sum_{u\ne i,j} a_{iu}a_{uj} + a_{ij}}
{\min(k_i,k_j) + 1 - a_{ij}}, \qquad k_i = \sum_u a_{iu}. \tag{30.2}$$

where $a_{ij}$ is the connection strength between genes $i$ and $j$,
$x_i$ the expression profile of gene $i$ across samples, $\beta$ the
soft-thresholding power (commonly 6-12), $k_i$ the *connectivity* of gene $i$,
$u$ runs over all other genes, and $\mathrm{TOM}_{ij}$ the topological overlap,
high when $i$ and $j$ share many strong neighbours.

![Soft thresholding and partial correlation](docs/figures/topics/t30_networks.png)

*Left: raising $|r|$ to a [power](glossary.md#power) keeps strong correlations and suppresses weak ones. Right: in a chain A -> B -> C, A and C are correlated, but their [partial correlation](glossary.md#precision-matrix-and-partial-correlation) given B is near zero.*

Modules come from hierarchical [clustering](glossary.md#clustering) on $1-\mathrm{TOM}$; the **module
eigengene** is the first PC of the module's expression:

$$\mathbf{e}_M = \text{PC1 of } \mathbf{X}_M. \tag{30.3}$$

where $\mathbf{X}_M$ is the expression matrix of the genes in module $M$ and
$\mathbf{e}_M$ its first principal component score across samples.

Module-trait association then regresses $\mathbf{e}_M$ on the phenotype. Note the
sample-size trap: correlations estimated from $n < 20$ samples are so noisy that
modules are unstable. WGCNA's own guidance is $n \ge 15$, preferably $\ge 20$.

**Graphical models.** Marginal correlation confuses direct and indirect
association. The graphical [lasso](glossary.md#lasso-and-ridge-regression) estimates a sparse precision matrix (10.6):

$$\hat{\boldsymbol\Theta} = \arg\max_{\boldsymbol\Theta \succ 0}
\Big\{\log\det\boldsymbol\Theta - \operatorname{tr}(\mathbf{S}\boldsymbol\Theta)
- \lambda\|\boldsymbol\Theta\|_1\Big\}. \tag{30.4}$$

where $\boldsymbol\Theta$ is the *precision matrix* (the inverse of the
[covariance](glossary.md#covariance) matrix), $\mathbf{S}$ the sample covariance, $\succ 0$ "positive
definite" (a valid precision matrix), $\log\det$ and $\operatorname{tr}$ the
log-determinant and trace (sum of diagonal entries), $\|\boldsymbol\Theta\|_1$
the sum of absolute entries, and $\lambda$ (lambda) the penalty strength:
larger $\lambda$, more entries set exactly to 0, fewer edges.

An edge is absent iff $\Theta_{ij}=0$, meaning conditional [independence](glossary.md#independence-of-observations) given all
other features. The $\ell_1$ penalty makes (30.4) solvable when $p > n$, where
$\mathbf{S}$ is singular.

**Two-block integration.** Canonical correlation analysis finds paired directions
maximising cross-block correlation:

$$\max_{\mathbf{a},\mathbf{b}}\ \operatorname{cor}\big(\mathbf{X}\mathbf{a},\ \mathbf{Y}\mathbf{b}\big). \tag{30.5}$$

where $\mathbf{X}$ and $\mathbf{Y}$ are two assays measured on the same
samples, and $\mathbf{a}$, $\mathbf{b}$ weight vectors whose combinations
$\mathbf{X}\mathbf{a}$ and $\mathbf{Y}\mathbf{b}$ are as correlated as
possible.

Classical CCA requires $n > p_X + p_Y$ and is useless in omics; **sparse CCA**
adds $\ell_1$ penalties on $\mathbf{a},\mathbf{b}$. PLS instead maximises
*covariance*, which is more stable because it does not divide by nearly-singular
within-block covariance matrices.

**Multi-block latent factors (MOFA-style).** Decompose $M$ assays sharing samples
into common factors plus assay-specific loadings:

$$\mathbf{Y}^{(m)} = \mathbf{Z}\mathbf{W}^{(m)\top} + \mathbf{E}^{(m)}, \qquad m = 1,\dots,M. \tag{30.6}$$

where $M$ is the number of assays, $m$ indexes them, $\mathbf{Y}^{(m)}$ the
data of assay $m$ (samples by features), $\mathbf{Z}$ the factor values of each
sample, shared by all assays, $\mathbf{W}^{(m)}$ the loadings of assay $m$ (how
each feature responds to each factor), and $\mathbf{E}^{(m)}$ noise.

The interpretable output is the **[variance](glossary.md#variance) explained by each factor in each
assay**: a factor loading on all assays is shared biology (or a shared technical
artefact); a factor confined to one assay is assay-specific. Always check factors
against technical metadata before calling them biology - assays processed in the
same batches share technical factors, which (30.6) will happily merge into a
"shared" component.

**Validation is the whole game.** Modules and factors are unsupervised summaries
and will always be produced. Minimum standards:

- **Preservation statistics** in an independent dataset (WGCNA's $Z_{\text{summary}}$).
- **[Permutation](glossary.md#permutation-test) null** for module-trait associations.
- **Stability** across subsamples and hyperparameters.
- **[Cross-validation](glossary.md#cross-validation) at the biological-unit level** if anything is predictive.

### Decision rules

1. Decide the goal - visualisation, latent biology, prediction, or mechanism -
   before picking a method; they have different validation standards.
2. Use partial correlation / graphical models for "direct" association claims.
3. Check that shared factors are not shared batches.
4. Report module preservation or factor reproducibility in independent data.

# Part VII: Prediction and causal reasoning

## Topic 31: Statistical learning and biomarker prediction

**Module:** `core/31_prediction_and_validation`

### The question

Will this classifier work on the next patient, from the next hospital, on the
next platform? Association and prediction are different objectives with
different validation standards.

### Key equations

**Risk and its decomposition.** For loss $L$ and a fitted $\hat{f}$:

$$R(\hat{f}) = \mathbb{E}_{(X,Y)\sim P}\big[L\big(Y,\hat{f}(X)\big)\big]. \tag{31.1}$$

where $\hat f$ is the fitted prediction rule, $(X, Y)$ a new case drawn from
the population $P$, $L$ the loss (for example $(Y - \hat f(X))^2$, or 0/1 for a
misclassification), and $R(\hat f)$ the *risk*, the average loss on new data.

For squared error the expected test error at $x_0$ decomposes as

$$\mathbb{E}\big[(y_0-\hat{f}(x_0))^2\big] =
\underbrace{\sigma^2}_{\text{irreducible}} +
\underbrace{\mathrm{Bias}^2\big[\hat{f}(x_0)\big]}_{\text{underfitting}} +
\underbrace{\operatorname{Var}\big[\hat{f}(x_0)\big]}_{\text{overfitting}}, \tag{31.2}$$

![Overfitting](docs/figures/glossary/overfitting.png)

*A flexible model fits the training data ever better (right, blue) while its error on new data turns up (red): the variance term of (31.2) takes over.*

which is (5.1) plus the noise floor. Regularisation moves you along this
trade-off.

**[Cross-validation](glossary.md#cross-validation).**

$$\widehat{\mathrm{CV}} = \frac{1}{K}\sum_{k=1}^{K}
\frac{1}{|F_k|}\sum_{i\in F_k} L\big(y_i, \hat{f}^{-k}(x_i)\big). \tag{31.3}$$

where $K$ is the number of folds, $F_k$ the set of samples in fold $k$,
$|F_k|$ its size, and $\hat f^{-k}$ the model fitted to all folds except $k$.

$K=5$ or $10$ balances [bias](glossary.md#bias) and [variance](glossary.md#variance); leave-one-out has low bias but high
variance and is unstable for classification. Repeat CV with several random
partitions and report the spread - a single 5-fold CV estimate has substantial
[Monte Carlo](glossary.md#monte-carlo-simulation) noise.

**Nested CV.** If you tune hyperparameters using CV and then report that same CV
score, the score is optimistically biased (you selected on it). The outer loop
estimates performance; the inner loop tunes:

$$\widehat{\mathrm{CV}}_{\text{nested}} = \frac{1}{K_{\text{out}}}\sum_{k}
L\Big(y_{F_k},\ \hat{f}^{-k}_{\hat\lambda^{-k}}(x_{F_k})\Big), \tag{31.4}$$

where $\hat\lambda^{-k}$ is tuned *within* the training part of fold $k$ only.

**[Leakage](glossary.md#data-leakage): the dominant cause of irreproducible biomarkers.** Every learned
transformation must be fitted inside the training fold:

| Step | Leaks if fitted on all data |
|---|---|
| [Normalisation](glossary.md#normalisation) / scaling / [quantile](glossary.md#quantile) | Yes |
| Imputation (Topic 15) | Yes |
| Batch correction (19.2) | Yes |
| Feature selection / filtering by outcome | Yes, severely |
| Hyperparameter tuning | Yes |
| Splitting cells/repeats of one donor across folds | Yes, severely |

The last row deserves emphasis: **group-aware splitting by donor is mandatory**.
Random splitting of a donor's cells puts near-duplicates in both train and test,
and the model memorises the donor. A classic demonstration of the
feature-selection leak: select the 100 features most correlated with a *random*
outcome using all $n$ samples, then cross-validate - apparent accuracy is far
above 50% on pure noise.

**[Penalised regression](glossary.md#lasso-and-ridge-regression).**

$$\hat{\boldsymbol\beta}_{\text{ridge}} = \arg\min_{\boldsymbol\beta}
\|\mathbf{y}-\mathbf{X}\boldsymbol\beta\|^2 + \lambda\|\boldsymbol\beta\|_2^2
= (\mathbf{X}^\top\mathbf{X}+\lambda\mathbf{I})^{-1}\mathbf{X}^\top\mathbf{y}, \tag{31.5}$$

$$\hat{\boldsymbol\beta}_{\text{lasso}} = \arg\min_{\boldsymbol\beta}
\|\mathbf{y}-\mathbf{X}\boldsymbol\beta\|^2 + \lambda\|\boldsymbol\beta\|_1, \tag{31.6}$$

$$\text{elastic net: } \lambda\Big(\alpha\|\boldsymbol\beta\|_1 + \tfrac{1-\alpha}{2}\|\boldsymbol\beta\|_2^2\Big). \tag{31.7}$$

where $\lambda \ge 0$ is the penalty strength (chosen by cross-validation),
$\|\boldsymbol\beta\|_2^2 = \sum_j \beta_j^2$ the ridge penalty,
$\|\boldsymbol\beta\|_1 = \sum_j |\beta_j|$ the lasso penalty, $\mathbf{I}$ the
identity matrix, and $\alpha \in [0,1]$ the elastic-net mix ($\alpha = 1$ is the
lasso, $\alpha = 0$ ridge).

The $\lambda\mathbf{I}$ in (31.5) makes the inverse exist even when $p>n$ - ridge
always has a solution. Lasso's $\ell_1$ geometry has corners on the axes, which is
why it sets coefficients exactly to zero. **But with correlated features (always,
in omics) lasso selects one member of a correlated group arbitrarily**, so its
selected feature set is unstable across resamples. Elastic net's grouping effect
mitigates this. Never interpret lasso-selected features as "the important genes"
without a stability-selection analysis.

**Discrimination.** ROC-AUC has the same probabilistic reading as (7.7):

$$\mathrm{AUC} = \Pr\big(\hat{s}(X_{\text{case}}) > \hat{s}(X_{\text{control}})\big). \tag{31.8}$$

where $\hat s(X)$ is the model's score for a case, $X_{\text{case}}$ and
$X_{\text{control}}$ a randomly chosen case and control: AUC is the chance the
case gets the higher score.

[AUC](glossary.md#auc) is **prevalence-independent**, which is a virtue for comparing models and a
trap for judging usefulness. With 1% prevalence, an AUC of 0.90 can still give a
positive predictive value below 10%. Report **precision-recall** curves, whose
baseline is the prevalence itself, for imbalanced problems.

**[Calibration](glossary.md#calibration)** is separate from discrimination and is usually ignored.

$$\text{Brier} = \frac{1}{n}\sum_i (\hat{p}_i - y_i)^2, \tag{31.9}$$

which decomposes (Murphy) into

$$\text{Brier} = \underbrace{\text{reliability}}_{\text{miscalibration, want }0}
- \underbrace{\text{resolution}}_{\text{discrimination, want large}}
+ \underbrace{\text{uncertainty}}_{\bar{p}(1-\bar{p}),\ \text{fixed}}. \tag{31.10}$$

where $\bar p$ is the overall event rate; reliability measures how far
predicted probabilities are from observed frequencies, resolution how much
the observed frequencies differ between prediction groups.

The **calibration slope** is the coefficient from regressing the outcome on the
predicted log-odds:

$$\operatorname{logit}\Pr(Y=1) = a + b\cdot\operatorname{logit}(\hat{p}). \tag{31.11}$$

where $\hat p$ is the model's predicted probability, $a$ the calibration
intercept (0 if predictions are right on average), and $b$ the calibration
slope.

![Calibration, ROC and precision-recall](docs/figures/topics/t31_calibration_pr.png)

*Left: an overfitted model's predictions are too extreme (slope below 1). Middle and right: the same scores at 1% prevalence give an AUC near 0.9 yet only about one alarm in ten is real.*

$b = 1$ is perfect; $b < 1$ (the usual finding) means predictions are too extreme
- [overfitting](glossary.md#overfitting). $b$ is also the uniform shrinkage factor you should apply.

**Clinical utility.** Net benefit at threshold probability $p_t$:

$$\mathrm{NB}(p_t) = \frac{\mathrm{TP}}{n} - \frac{\mathrm{FP}}{n}\cdot\frac{p_t}{1-p_t}. \tag{31.12}$$

A decision curve plots (31.12) against $p_t$ versus "treat all" and "treat none".
A model can have excellent AUC and still be useless by (31.12).

**Sample size.** Events-per-variable is

$$\mathrm{EPV} = \frac{\text{number of events (the rarer outcome class)}}{\text{number of candidate predictor parameters}} \tag{31.12a}$$

so 40 cases, 60 controls and 8 candidate predictors give $\mathrm{EPV} = 5$.
Heuristics such as EPV $\ge 10$ are crude;
modern approaches target a small expected optimism in the calibration slope and
typically demand far more data than EPV suggests. High-dimensional biomarker
discovery with $n = 60$ and $p = 20{,}000$ will not produce a reliable
predictor, no matter which algorithm is used.

### Decision rules

1. Split by donor/patient, always. Group-aware CV is not optional.
2. Put every learned step inside the fold; build a single pipeline object so
   this is enforced structurally rather than by discipline.
3. Use nested CV (31.4) whenever you tune.
4. Report discrimination **and** calibration **and** (for clinical models)
   net benefit.
5. Distinguish apparent, internally validated, and externally validated
   performance in the text. Only the third predicts the next cohort.

## Topic 32: Causal inference for observational bioinformatics

**Module:** `core/32_causal_inference`

### The question

Adjusting for more [covariates](glossary.md#covariate) feels safer. It is not. Which covariates to adjust
for is determined by the assumed causal structure, and some adjustments *create*
[bias](glossary.md#bias).

### Key equations

**[Estimands](glossary.md#estimand).**

$$\mathrm{ATE} = \mathbb{E}[Y(1)-Y(0)], \qquad
\mathrm{ATT} = \mathbb{E}\big[Y(1)-Y(0)\mid A=1\big]. \tag{32.1}$$

where $Y(1)$ and $Y(0)$ are potential outcomes (1.1), $A = 1$ marks the
treated, ATE is the average effect in the whole population and ATT the average
effect among those actually treated.

**Identification.** The ATE is identified from observational data under
conditional exchangeability, positivity and consistency:

$$\mathrm{ATE} = \mathbb{E}_{\mathbf{Z}}\Big[\mathbb{E}[Y\mid A=1,\mathbf{Z}] - \mathbb{E}[Y\mid A=0,\mathbf{Z}]\Big]. \tag{32.2}$$

where $\mathbf{Z}$ is the adjustment set and $\mathbb{E}_{\mathbf{Z}}$ averages
over its distribution in the whole population; *conditional exchangeability*
means no unmeasured confounding given $\mathbf{Z}$, *positivity* that every
$\mathbf{Z}$ stratum has treated and untreated units, and *consistency* that
the observed $Y$ equals $Y(a)$ for the treatment $a$ actually received.

Equation (32.2) is **standardisation** (g-formula). Note it averages the
conditional [contrast](glossary.md#contrast) over the covariate distribution - which is *not* the same as
reading a regression coefficient off a model with an [interaction](glossary.md#interaction), and not the
same as the marginal coefficient for non-collapsible measures (Topic 13).

**DAGs and the backdoor criterion.** A set $\mathbf{Z}$ suffices for adjustment
if it (i) blocks every backdoor path from $A$ to $Y$ and (ii) contains no
descendant of $A$. Such a set turns the causal quantity into observable
averages, the *adjustment formula*:

$$\mathbb{E}\big[Y(a)\big] = \sum_{\mathbf{z}} \mathbb{E}\big[Y \mid A = a,\ \mathbf{Z} = \mathbf{z}\big]\,\Pr(\mathbf{Z} = \mathbf{z}) \tag{32.2a}$$

where $Y(a)$ is the potential outcome under treatment level $a$ (1.1) and the
sum runs over all strata $\mathbf{z}$ of the adjustment set: compare treated
and untreated *within* each stratum, then average the strata by how common they
are in the whole population. The three elementary structures:

| Structure | Path | Adjusting for $M$... |
|---|---|---|
| Chain ([mediator](glossary.md#mediator)) | $A \to M \to Y$ | **blocks** the indirect effect - removes real signal |
| Fork ([confounder](glossary.md#confounder)) | $A \leftarrow C \to Y$ | **removes** confounding - do this |
| [Collider](glossary.md#collider) | $A \to K \leftarrow Y$ | **creates** spurious association - never do this |

**Collider bias is the counterintuitive one and it is everywhere in
bioinformatics.** Selecting samples on a variable caused by both exposure and
outcome (hospital admission, sample availability, cell-quality filters that
depend on both condition and a phenotype, "responders only" cohorts) induces an
association where none exists. Adjusting for a collider does the same thing.

![Collider bias](docs/figures/topics/t32_collider.png)

*X and Y are independent in all samples (grey). Keeping only samples that pass a filter depending on both (red) creates a strong negative [correlation](glossary.md#correlation).*

**[Propensity score](glossary.md#propensity-score).**

$$e(\mathbf{Z}) = \Pr(A=1\mid\mathbf{Z}). \tag{32.3}$$

where $e(\mathbf{Z})$ is the *propensity score*: the probability of receiving
treatment for a unit with covariates $\mathbf{Z}$.

The balancing property: conditioning on $e(\mathbf{Z})$ alone suffices -
$A \perp \mathbf{Z} \mid e(\mathbf{Z})$. Inverse probability of treatment
weighting:

$$w_i = \frac{A_i}{\hat{e}(\mathbf{Z}_i)} + \frac{1-A_i}{1-\hat{e}(\mathbf{Z}_i)},
\qquad
\widehat{\mathrm{ATE}} = \frac{1}{n}\sum_i w_i(2A_i-1)Y_i. \tag{32.4}$$

where $A_i$ is 1 for treated and 0 for control, $\hat e(\mathbf{Z}_i)$ the
estimated propensity score, and $w_i$ the weight: a treated unit with
$\hat e = 0.2$ counts 5 times, because it represents the many similar units that
were not treated.

Diagnose with **overlap**: plot the propensity distributions by arm. Propensities
near 0 or 1 produce enormous weights and unstable estimates; that is a positivity
violation, and trimming or restricting to the region of common support is more
honest than extrapolating. Check covariate balance after weighting using
standardised mean differences (target $< 0.1$) - **not** by [p-values](glossary.md#p-value), which
depend on sample size.

**Doubly robust (AIPW).** Combine an outcome model $\hat{m}_a$ and a propensity
model:

$$\hat\tau_{\mathrm{AIPW}} = \frac{1}{n}\sum_i\left[
\hat{m}_1(\mathbf{Z}_i) - \hat{m}_0(\mathbf{Z}_i)
+ \frac{A_i\big(Y_i-\hat{m}_1(\mathbf{Z}_i)\big)}{\hat{e}(\mathbf{Z}_i)}
- \frac{(1-A_i)\big(Y_i-\hat{m}_0(\mathbf{Z}_i)\big)}{1-\hat{e}(\mathbf{Z}_i)}\right]. \tag{32.5}$$

where $\hat m_a(\mathbf{Z})$ is the outcome model's prediction for covariates
$\mathbf{Z}$ under treatment $a$, and $\hat\tau_{\mathrm{AIPW}}$ the estimated
average treatment effect (1.2). The last two terms re-weight the outcome
model's [residuals](glossary.md#residual) to correct its bias.

Consistent if **either** model is correct - a genuine robustness gain.

**Mediation.** Decompose a total effect into direct and indirect parts:

$$\mathrm{TE} = \underbrace{\mathrm{NDE}}_{\text{not through } M} + \underbrace{\mathrm{NIE}}_{\text{through } M}, \tag{32.6}$$

$$\mathrm{NIE} = \mathbb{E}\big[Y\big(1, M(1)\big)\big] - \mathbb{E}\big[Y\big(1, M(0)\big)\big]. \tag{32.7}$$

where $M$ is the mediator, $M(a)$ its value under treatment $a$, and
$Y(a, m)$ the outcome under treatment $a$ with the mediator set to $m$. TE is
the total effect, NDE the natural direct effect (not through $M$), and NIE the
natural indirect effect: the change in $Y$ when only the mediator is moved from
its untreated to its treated value.

The classic Baron-Kenny product-of-coefficients approach is valid only without
exposure-mediator interaction and requires **no unmeasured mediator-outcome
confounding** - a strong assumption that randomising $A$ does not deliver. This
is the correct framing for "is the methylation effect mediated by cell
composition?" and for high-dimensional mediation in omics.

**Sensitivity analysis: the [E-value](glossary.md#e-value-sensitivity-analysis).** The minimum strength of association (on
the risk-ratio scale) that an unmeasured confounder would need with *both*
exposure and outcome to explain away an observed $\mathrm{RR}$:

$$\text{E-value} = \mathrm{RR} + \sqrt{\mathrm{RR}\,(\mathrm{RR}-1)}. \tag{32.8}$$

For $\mathrm{RR} = 2$, E-value $= 2 + \sqrt{2} \approx 3.41$. Reporting it turns
"residual confounding is possible" into a quantitative claim a reader can judge.

**Target trial emulation.** Write down the [randomised](glossary.md#randomisation) trial you would run -
eligibility, treatment strategies, assignment, time zero, outcome, follow-up,
estimand - and then emulate each component with the observational data.
Mismatches between "time zero" and "eligibility assessment" are the source of
[immortal time bias](glossary.md#selection-bias-and-immortal-time) (Topic 28).

### Decision rules

1. Draw the DAG first. Adjustment sets come from the graph, not from
   "everything available" or stepwise selection.
2. Never adjust for a mediator when estimating a total effect; never adjust for
   or select on a collider.
3. Check positivity and covariate balance, not just model fit.
4. State the untestable assumptions explicitly and quantify sensitivity (32.8).
5. Batch, selection and technical filtering are causal structures too - draw them
   in the DAG.

## Topic 33: Bayesian reasoning and hierarchical shrinkage

**Module:** `core/33_bayesian_and_shrinkage`

### The question

With 3 replicates per group and 20,000 genes, each gene alone is uninformative -
but the *ensemble* is not. How do we borrow strength legitimately?

### Key equations

**[Bayes' theorem](glossary.md#bayes-theorem).**

$$p(\theta\mid y) = \frac{p(y\mid\theta)\,p(\theta)}{p(y)}
\ \propto\ \underbrace{L(\theta;y)}_{\text{likelihood}}\ \underbrace{p(\theta)}_{\text{prior}}. \tag{33.1}$$

where $\theta$ is the unknown parameter, $y$ the data, $p(\theta)$ the *prior*
(belief before the data), $p(y \mid \theta) = L(\theta; y)$ the likelihood,
$p(\theta \mid y)$ the *[posterior](glossary.md#prior-and-posterior)* (belief after), $p(y)$ a normalising constant,
and $\propto$ "proportional to".

A **[credible interval](glossary.md#credible-interval)** is a probability statement about $\theta$ given the data -
which is what most people wrongly believe a [confidence interval](glossary.md#confidence-interval) to be.

**Conjugate cases worth knowing by heart.**

*[Beta-binomial](glossary.md#beta-binomial-distribution)* ([allele](glossary.md#allele) frequencies, methylation proportions, response rates):

$$\theta\sim\mathrm{Beta}(a,b),\ y\sim\mathrm{Bin}(n,\theta)
\ \Rightarrow\ \theta\mid y \sim \mathrm{Beta}(a+y,\ b+n-y). \tag{33.2}$$

where $\theta$ is a proportion, $\mathrm{Beta}(a, b)$ its prior, $n$ the number
of trials and $y$ the number of successes: the posterior simply adds the
successes to $a$ and the failures to $b$.

The prior acts as $a+b$ pseudo-observations - an intuitive way to calibrate how
informative it is.

*Normal-normal*, which shows [shrinkage](glossary.md#shrinkage-and-empirical-bayes) explicitly. With
$y\mid\theta\sim\mathcal{N}(\theta,\sigma^2)$ and
$\theta\sim\mathcal{N}(\mu_0,\tau^2)$:

$$\theta\mid y \sim \mathcal{N}\big(\lambda y + (1-\lambda)\mu_0,\ \lambda\sigma^2\big),
\qquad \lambda = \frac{\tau^2}{\tau^2+\sigma^2}. \tag{33.3}$$

where $y$ is the observation, $\theta$ the true value, $\sigma^2$ the noise
[variance](glossary.md#variance), $\mu_0$ and $\tau^2$ (tau) the prior mean and variance, and $\lambda$
(lambda) the weight given to the data: near 1 when the data are precise
relative to the prior ($\sigma^2 \ll \tau^2$), near 0 when they are noisy.

![Prior, likelihood, posterior](docs/figures/topics/t33_prior_posterior.png)

*The same observation $y = 3$ measured noisily (left) or precisely (right): the posterior (blue) moves from the prior toward the data in proportion to the data's precision.*

The posterior mean is a **precision-weighted average** of the data and the prior.
Compare (33.3) with the mixed-model BLUP (14.6) - they are the same formula.
Empirical Bayes, `limma`'s moderated variance (20.6), DESeq2's [dispersion](glossary.md#dispersion)
shrinkage (20.3) and partial pooling are all instances of (33.3).

**Hierarchical model.** The structure that makes borrowing legitimate:

$$y_g \mid \theta_g \sim f(\cdot\mid\theta_g), \qquad
\theta_g \mid \boldsymbol\eta \sim \pi(\cdot\mid\boldsymbol\eta), \qquad
\boldsymbol\eta \sim p(\boldsymbol\eta). \tag{33.4}$$

where $y_g$ are the data of feature $g$, $f$ their [likelihood](glossary.md#likelihood-and-maximum-likelihood), $\theta_g$ the
feature's true value, $\pi(\cdot \mid \boldsymbol\eta)$ the prior describing how
true values vary across features, $\boldsymbol\eta$ (eta) its parameters, and
$p(\boldsymbol\eta)$ a prior on those.

**Empirical Bayes** estimates $\boldsymbol\eta$ from the marginal distribution of
all $G$ features and then plugs it in:

$$\hat{\boldsymbol\eta} = \arg\max_{\boldsymbol\eta} \prod_{g=1}^{G} \int f(y_g \mid \theta_g)\,\pi(\theta_g \mid \boldsymbol\eta)\,d\theta_g \tag{33.4a}$$

where the integral is the probability of feature $g$'s data averaged over all
values its true $\theta_g$ could take under the prior; the product over the
$G$ features is the likelihood of $\boldsymbol\eta$. This understates uncertainty slightly (it
ignores the error in $\hat{\boldsymbol\eta}$), but with $G$ in the thousands that
error is negligible - which is exactly why empirical Bayes is so effective in
omics and rarely worth replacing with full [MCMC](glossary.md#markov-chain-monte-carlo-mcmc) for routine differential
expression.

**Why shrinkage wins: the James-Stein result.** For $G \ge 3$ independent normal
means, the [estimator](glossary.md#estimator)

$$\hat\theta^{\mathrm{JS}} = \left(1 - \frac{(G-2)\sigma^2}{\|\mathbf{y}\|^2}\right)\mathbf{y} \tag{33.5}$$

![Shrinkage](docs/figures/glossary/shrinkage.png)

*Each gene's raw estimate (red) and its shrunken estimate (blue): noisy estimates (top) move furthest toward the centre.*

has **uniformly lower total risk** than the obvious $\hat\theta = \mathbf{y}$,
for every true $\boldsymbol\theta$. The intuition is (5.1): pulling extreme
estimates toward the centre removes far more variance than it adds [bias](glossary.md#bias). This is
not a Bayesian assumption - it is a frequentist theorem, and it is the
theoretical licence for every shrinkage method in this document.

**Priors are assumptions, and should be visible.** Prefer weakly informative,
regularising priors (e.g. $\mathcal{N}(0, 2.5^2)$ on standardised logistic
coefficients) over "non-informative" flat priors, which are improper, can produce
improper posteriors, and are not actually neutral after transformation. Always
run a **prior predictive check**: simulate data from the prior and confirm it
produces biologically possible values.

**Posterior predictive check.** Simulate replicated data from the posterior and
compare a [test statistic](glossary.md#test-statistic) $T$ to the observed value:

$$p_{\text{post}} = \Pr\big(T(\mathbf{y}^{\text{rep}}) \ge T(\mathbf{y}) \mid \mathbf{y}\big). \tag{33.6}$$

Values near 0 or 1 indicate the model cannot reproduce that feature of the data
(e.g. the proportion of zeros, the maximum count). This is the Bayesian analogue
of [residual](glossary.md#residual) diagnostics and is more informative than any single fit statistic.

**[Bayes factors](glossary.md#bayes-factor) and their fragility.**

$$\mathrm{BF}_{10} = \frac{p(y\mid H_1)}{p(y\mid H_0)}. \tag{33.7}$$

where $p(y \mid H)$ is the *marginal likelihood*, the probability of the data
averaged over the prior under hypothesis $H$, and $\mathrm{BF}_{10}$ the Bayes
factor for $H_1$ against $H_0$ ($\mathrm{BF}_{10} = 10$: the data are ten times
more probable under $H_1$).

The marginal likelihood in (33.7) depends on the prior even when the posterior
does not (Lindley's paradox: a diffuse prior under $H_1$ drives
$\mathrm{BF}_{10}$ toward favouring $H_0$ regardless of the data). If you report
a Bayes factor, report its sensitivity across prior scales.

**MCMC diagnostics.** Run $m$ chains of $n$ draws each and compare the spread
within chains with the spread between them:

$$W = \frac{1}{m}\sum_{c=1}^{m} s_c^2, \qquad B = \frac{n}{m-1}\sum_{c=1}^{m}\big(\bar\theta_c - \bar\theta\big)^2, \qquad
\hat R = \sqrt{\frac{\frac{n-1}{n}W + \frac{1}{n}B}{W}} \tag{33.7a}$$

where $s_c^2$ and $\bar\theta_c$ are the variance and mean of the draws in chain
$c$, $\bar\theta$ the mean over all chains, $W$ the average within-chain
variance and $B$ the between-chain variance (scaled by $n$). If the chains have mixed, they
agree, $B$ is small and $\hat R \approx 1$. Never report a posterior without:
$\hat{R} < 1.01$ (rank-normalised split-$\hat{R}$), bulk and tail effective
sample size $> 400$, zero divergent transitions (for HMC/NUTS), and visual
inspection of trace plots.

### Decision rules

1. Use empirical Bayes shrinkage whenever you have many parallel features and
   few replicates - it is the single biggest practical win in small-$n$ omics.
2. Report credible intervals as probability statements, and say so; do not call
   them confidence intervals.
3. Make priors explicit, weakly informative, and checked (prior + posterior
   predictive).
4. Check convergence before interpreting anything.

# Part VIII: Reliability and reproducibility

## Topic 34: Model diagnostics and sensitivity analysis

**Module:** `core/34_diagnostics_and_reproducibility`

### The question

Would this conclusion survive a different reasonable analyst making different
reasonable choices?

### Key equations

**[Residual](glossary.md#residual) diagnostics by model family.**

| Model | Residual to plot | Looks wrong when |
|---|---|---|
| Linear | Standardised $r_i$ (11.10) vs fitted | Curvature, funnel shape |
| [GLM](glossary.md#generalised-linear-model) | [Deviance](glossary.md#deviance) or [randomised](glossary.md#randomisation) [quantile](glossary.md#quantile) residuals | Trend, [overdispersion](glossary.md#overdispersion) |
| Mixed | Conditional and marginal residuals, per level | Structure within cluster |
| Cox | Scaled Schoenfeld (28.11), martingale, deviance | Time trend in $\beta$ |
| Count omics | Mean-variance (3.6), [dispersion](glossary.md#dispersion) plot | Trend not captured |

**[Randomised quantile residuals](glossary.md#randomised-quantile-residual)** deserve a special mention because they solve
the awkwardness of discrete-outcome residuals:

$$r_i = \Phi^{-1}\big(u_i\big), \quad
u_i \sim \mathrm{Uniform}\big(F(y_i - 1;\hat\theta),\ F(y_i;\hat\theta)\big). \tag{34.1}$$

where $y_i$ is an observed count, $F(\cdot;\hat\theta)$ the fitted model's cdf,
$u_i$ a random number drawn uniformly between the cdf just below $y_i$ and at
$y_i$ (this spreads the probability step of a discrete count over an interval),
$\Phi^{-1}$ the [standard normal](glossary.md#standard-normal-and-z-score) quantile function, and $r_i$ the randomised
quantile residual.

![Randomised quantile residuals](docs/figures/topics/t34_rqr.png)

*Left: raw residuals of counts fall on bands and are hard to judge. Middle: randomised quantile residuals from a correct model lie on the diagonal. Right: the same residuals reveal a Poisson model fitted to overdispersed data.*

Under a correct model these are exactly $\mathcal{N}(0,1)$, so a Q-Q plot is
interpretable even for [Poisson](glossary.md#poisson-distribution)/[NB](glossary.md#negative-binomial-distribution)/[binomial](glossary.md#binomial-distribution) outcomes - where raw residuals form
useless discrete bands.

**Influence.** [Cook's distance](glossary.md#leverage-and-cooks-distance) (11.11); for GLM/Cox use `dfbeta`:

$$\mathrm{dfbeta}_{ik} = \hat\beta_k - \hat\beta_k^{(-i)}. \tag{34.2}$$

where $\hat\beta_k$ is coefficient $k$ fitted on all data and
$\hat\beta_k^{(-i)}$ the same coefficient fitted without observation $i$.

For omics, the analogous question is **leave-one-sample-out** and
**leave-one-batch-out**: refit the whole pipeline $n$ times and record how the
result list changes. If dropping one sample removes 40% of your discoveries,
that is the headline, not a footnote.

**Specification curve / multiverse analysis.** Enumerate the defensible analytic
choices - [normalisation](glossary.md#normalisation) $\times$ filtering $\times$ [covariate](glossary.md#covariate) set $\times$
transformation $\times$ test - fit all $S$ combinations, and plot the estimate
and interval for each, ordered by magnitude:

$$\big\{\hat\theta_s, \mathrm{CI}_s\big\}_{s=1}^{S}, \qquad
S = \prod_{c} (\text{options in choice } c). \tag{34.3}$$

where $s$ indexes specifications, $\hat\theta_s$ and $\mathrm{CI}_s$ are the
estimate and interval from specification $s$, $c$ runs over the analysis
choices, and $S$ the total number of specifications (2 normalisations
$\times$ 3 filters $\times$ 2 covariate sets $\times$ 2 transforms $\times$
2 tests gives $S = 48$).

Then ask: is the sign stable across the curve? What fraction of specifications
give $p<0.05$? Which single choice moves the result most? A conclusion that
holds in 5 of 48 specifications is a specification-dependent conclusion, and
saying so is a scientific finding.

**Negative and positive controls.** Run the exact pipeline on:
- permuted outcome labels - should produce a flat [p-value](glossary.md#p-value) [histogram](glossary.md#histogram) and
  near-zero discoveries. If not, the pipeline is broken (usually [leakage](glossary.md#data-leakage) or an
  unmodelled dependence);
- a known-true positive (sex genes with sex, a spike-in, a known treatment
  effect) - should be recovered.

These two checks catch more real bugs than any amount of code review.

**Simulation-based calibration** for any complex pipeline: simulate data from the
assumed model with known parameters, run the analysis, and verify that nominal
95% intervals cover in about 95% of replicates and that the false-positive rate
is at its nominal level.

### Decision rules

1. Diagnose every model you report, using residuals appropriate to its family.
2. Run leave-one-sample-out and leave-one-batch-out for any small-$n$ omics
   result.
3. Pre-register or at least pre-specify the primary analysis; report the
   multiverse around it.
4. Always run the permuted-label negative control.

## Topic 35: Reproducible statistical workflows

**Module:** `core/00_setup_and_environment`, `core/34_diagnostics_and_reproducibility`

### The question

Can someone else - including you in a year - regenerate every number, figure and
decision from the raw data?

### Principles, with the statistical reason for each

**Separate immutable inputs from generated outputs.**

```
data/raw/        # read-only, never written by code, checksummed
data/derived/    # regenerable; safe to delete and rebuild
results/         # figures, tables; regenerable
```

If `results/` cannot be deleted and rebuilt by one command, the analysis is not
reproducible.

**Seeds.** Every stochastic step - [permutation](glossary.md#permutation-test) (4.12), [bootstrap](glossary.md#bootstrap) (5.12), [k-means](glossary.md#k-means-and-silhouette)
(18.10), t-SNE/UMAP (18.14), [MCMC](glossary.md#markov-chain-monte-carlo-mcmc), CV splits (31.3) - must be seeded, and the
seed recorded. Seeding once at the top of a script is not enough if execution
order can change; seed at the point of use for anything you will report.
Parallel execution requires a parallel-safe RNG (R: `RNGkind("L'Ecuyer-CMRG")`;
Python: spawn child `Generator`s from a `SeedSequence`) - otherwise workers
silently share or duplicate streams.

**Environment capture.** Record R/Python version, every package version, and the
OS. `sessionInfo()` / `pip freeze` in the output, a lockfile in the repo
(`renv.lock`, `requirements.txt`), and a container image for the strong
guarantee. Statistical results *do* change across versions - default
`p.adjust` methods, RNG algorithms, optimiser defaults and package internals all
shift.

**Annotation provenance.** [Gene sets](glossary.md#gene-set-and-enrichment), genome builds and annotation databases are
versioned data. "GO enrichment" without the GO release date and the
organism-annotation version is not reproducible, and results change materially
between releases.

**Literate analysis.** Keep narrative, code and output together (`.Rmd`/`.qmd`,
Jupyter). A figure in a slide deck with no code path to the raw data is an
orphan. Parameterised reports let one document serve many datasets.

**Testing statistical code.** Unit tests for analysis code are different from
software tests - test *properties*:

- **Known-answer:** your permutation [t-test](glossary.md#t-test) reproduces `t.test` on a fixed seed;
  your from-scratch OLS matches `lm` to $10^{-10}$.
- **Invariance:** results are unchanged by row permutation of the input; scaling
  the outcome scales coefficients predictably.
- **Alignment:** assert (2.1) - sample identifiers match between assay and
  metadata - at every join.
- **Null calibration:** under a simulated null, the false-positive rate is
  $\approx\alpha$ (34.x).
- **Boundary:** zero counts, single-sample groups, all-missing features, and
  constant features do not crash or silently return nonsense.

**Machine-readable results.** Write result tables as CSV/TSV/Parquet with the
full statistic vector (estimate, SE, statistic, raw p, adjusted p, n), not just
the filtered significant rows. Someone will want to re-threshold, meta-analyse,
or run a competitive gene-set test - all of which need the complete vector
(Topic 29).

### Decision rules

1. One command rebuilds everything from `data/raw/`.
2. Seed everything stochastic, at the point of use; record the seeds.
3. Pin the environment; ship a container.
4. Version-stamp annotations and gene sets.
5. Export full statistic tables, not filtered lists.
6. Test properties, calibration and alignment - not just that the code runs.

# Part IX: Modern methods and extensions

> These eleven topics were added after the first pass. Each one either corrects
> a lesson earlier in this document or covers a method that a working
> bioinformatician now meets routinely. They assume Parts I to VIII.

## Topic 36: Multiple testing beyond Benjamini-Hochberg

**Module:** `core/36_modern_multiple_testing`

### The question

Topic 8 gave you [BH](glossary.md#benjamini-hochberg). BH treats every hypothesis as exchangeable and assumes a
dependence structure you cannot check. What do you use when neither holds?

### Key equations

**[Weighted BH](glossary.md#weighted-bh-and-independent-filtering).** Attach a non-negative weight $w_i$ to each hypothesis, with

$$\frac{1}{m}\sum_{i=1}^m w_i = 1, \tag{36.1}$$

where $m$ is the number of hypotheses and $w_i$ the weight of hypothesis $i$:
a weight of 2 halves its [p-value](glossary.md#p-value), so the average weight must be 1 for the
budget to balance.

Then apply BH to the weighted p-values $p_i / w_i$. [FDR](glossary.md#false-discovery-rate) control survives for any
weights chosen **independently of the p-values**. That independence is the whole
game: weights from the data you are testing invalidate the guarantee.

**Independent hypothesis weighting (IHW).** Choose the weights from a [covariate](glossary.md#covariate)
$X_i$ that is informative about [power](glossary.md#power) but independent of $p_i$ under the null.
Mean expression is the canonical choice in RNA-seq. IHW stratifies on $X$, then
learns weights by cross-weighting: hypotheses are split into $K$ folds, and the
weights applied to fold $k$ are estimated from the other folds,

$$\hat{w}^{(k)} = \arg\max_{w}\ \#\{\text{rejections in folds} \ne k\}, \tag{36.2}$$

which keeps the weights independent of the p-values they are applied to and
gives finite-sample FDR control.[^ihw]

Independent filtering (Topic 8) is the special case $w_i \in \{0, c\}$: a hard
in-or-out weight. IHW is the smooth version, and recovers power that a binary
filter discards.

**E-values.** An [e-value](glossary.md#e-value-multiple-testing) is a non-negative statistic with

$$\mathbb{E}_{H_0}[e] \le 1. \tag{36.3}$$

where $e$ is the e-value, $H_0$ the [null hypothesis](glossary.md#null-and-alternative-hypothesis), and
$\mathbb{E}_{H_0}$ the average over data generated under $H_0$. By Markov's
inequality $\Pr_{H_0}(e \ge 1/\alpha) \le \alpha$, so an e-value of 20 is
evidence at level 0.05.

Whereas a p-value is calibrated by its tail probability, an e-value is
calibrated by its mean, which makes e-values **combine by averaging** and remain
valid under arbitrary dependence. The e-BH procedure sorts $e_{(1)} \ge \cdots
\ge e_{(m)}$ and rejects the $k^*$ largest, where

$$k^* = \max\Big\{k : \frac{m}{k\,\alpha} \le e_{(k)}\Big\}. \tag{36.4}$$

e-BH controls FDR at $\alpha$ **for any dependence whatsoever**, which BH does
not.[^ebh] A p-value can be converted to an e-value, at a cost in power.

**[Knockoffs](glossary.md#knockoff-filter).** Construct synthetic variables $\tilde{X}_j$ that reproduce the
[covariance](glossary.md#covariance) structure of $X$ but are conditionally independent of the response.
For a feature statistic $Z_j$ (a [lasso](glossary.md#lasso-and-ridge-regression) coefficient magnitude, say) define

$$W_j = Z_j - \tilde{Z}_j, \tag{36.5}$$

which is symmetric about zero for null features. The knockoff+ threshold is

$$\tau = \min\Big\{ t > 0 : \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}} \le \alpha \Big\}, \tag{36.6}$$

where $Z_j$ and $\tilde Z_j$ are the importance statistics of feature $j$ and
of its knockoff copy, $W_j$ their difference (large and positive when the real
feature beats its fake twin), $t$ a candidate threshold, $\#\{\cdot\}$ "the
number of features with", $\alpha$ the target FDR, and $\tau$ (tau) the chosen
threshold.

![Knockoff statistics](docs/figures/topics/t36_knockoffs.png)

*Null features give $W_j$ symmetric around 0; real features give large positive $W_j$. The count below $-\tau$ estimates how many selections above $+\tau$ are false.*

Rejecting $\{j : W_j \ge \tau\}$ controls FDR in finite samples with **no
assumption of [independence](glossary.md#independence-of-observations) between features**. The denominator counts
discoveries; the numerator estimates false ones from the negative side of a
distribution that is symmetric under the null. Knockoffs are [randomised](glossary.md#randomisation), so
repeated runs disagree; derandomised knockoffs aggregate several runs through
e-values (36.3) to fix this.[^knock]

### Decision rules

1. Genome-scale testing with an informative, null-independent covariate
   (mean expression, [variance](glossary.md#variance), prior evidence) $\rightarrow$ IHW.
2. Strong or unknown dependence between tests $\rightarrow$ e-BH, or BY if you
   want the classical route.
3. Selecting features in a regression where the features are correlated
   $\rightarrow$ knockoffs, derandomised if the instability matters.
4. Never derive weights from the p-values you are about to adjust.

## Topic 37: Measurement error, attenuation, and regression to the mean

**Module:** `core/37_measurement_error_and_regression`

### The question

Your predictor is an assay readout, so it is measured with error. What does
that do to your effect estimate, and why did the patients you selected for
extreme values move back toward average?

### Key equations

**Classical measurement error.** You observe $W$ instead of the true $X$:

$$W = X + U, \qquad \mathbb{E}[U] = 0, \quad U \perp X. \tag{37.1}$$

**[Attenuation](glossary.md#reliability-ratio-and-attenuation).** Regressing $Y$ on $W$ rather than $X$ shrinks the slope by the
reliability ratio

$$\lambda = \frac{\sigma_X^2}{\sigma_X^2 + \sigma_U^2} \in (0, 1], \tag{37.2}$$

$$\mathbb{E}[\hat\beta_W] = \lambda \beta_X. \tag{37.3}$$

where $X$ is the true value, $W$ the measured value, $U$ the measurement error,
$\sigma_X^2$ and $\sigma_U^2$ their [variances](glossary.md#variance), $\lambda$ (lambda) the
*reliability ratio* (the share of the observed variance that is real signal),
$\beta_X$ the slope on the true $X$, and $\hat\beta_W$ the slope estimated
using $W$.

![Attenuation and regression to the mean](docs/figures/topics/t37_attenuation.png)

*Left: noise in the predictor halves the slope when reliability is 0.5. Right: people selected for extreme first measurements are closer to average the second time, with no treatment at all.*

Noise in a **predictor** biases its coefficient toward zero. Noise in the
**outcome** does not [bias](glossary.md#bias) the slope, it only inflates the [standard error](glossary.md#standard-error). That
asymmetry surprises people and it decides where to spend assay effort.

If $\lambda$ is known from replicate measurements, correct by

$$\hat\beta_X = \hat\beta_W / \hat\lambda, \qquad
\widehat{\operatorname{Var}}(\hat\beta_X) = \widehat{\operatorname{Var}}(\hat\beta_W)/\hat\lambda^2. \tag{37.4}$$

With a second noisy measurement available, regression calibration or SIMEX give
the same correction without assuming $\lambda$ known.

**The multivariable trap.** With several predictors measured with error, the
bias is no longer a simple [shrinkage](glossary.md#shrinkage-and-empirical-bayes): error in one predictor can bias the
coefficients of the *others* in either direction. "It only attenuates" is true
for simple regression and false in general.

**[Regression to the mean](glossary.md#regression-to-the-mean).** Let $(Y_1, Y_2)$ be two measurements with common
mean $\mu$, common SD $\sigma$ and [correlation](glossary.md#correlation) $\rho$. Then

$$\mathbb{E}[Y_2 \mid Y_1 = y_1] = \mu + \rho\,(y_1 - \mu), \tag{37.5}$$

so selecting subjects with extreme $y_1$ guarantees an expected move toward
$\mu$ of

$$\mathbb{E}[Y_2 - Y_1 \mid Y_1 = y_1] = (\rho - 1)(y_1 - \mu), \tag{37.6}$$

with **no treatment and no biology required**. The effect is largest when
$\rho$ is small, which is exactly when the assay is noisy.

### Decision rules

1. Selection on a baseline value $\rightarrow$ expect (37.6) and include a
   control group. A single-arm before-and-after study in a selected group
   measures regression to the mean.
2. Report assay reliability $\lambda$ when a predictor is an assay readout.
3. Do not interpret a small coefficient on a noisy predictor as a small effect.
4. Never adjust for the baseline by selecting on it; adjust for it in the model.

## Topic 38: Meta-analysis and evidence synthesis

**Module:** `core/38_meta_analysis`

### The question

Five studies, five [effect sizes](glossary.md#effect-size). What is the combined estimate, and is a single
combined number even the right summary?

### Key equations

**Fixed-effect (common-effect) model.** Assume every study estimates the same
$\theta$. Weight by inverse [variance](glossary.md#variance):

$$w_i = 1/\sigma_i^2, \qquad
\hat\theta_{\text{FE}} = \frac{\sum w_i \hat\theta_i}{\sum w_i}, \qquad
\operatorname{Var}(\hat\theta_{\text{FE}}) = \frac{1}{\sum w_i}. \tag{38.1}$$

where $k$ is the number of studies, $\hat\theta_i$ study $i$'s estimate,
$\sigma_i$ its [standard error](glossary.md#standard-error), $w_i$ its weight (precise studies count more), and
$\hat\theta_{\text{FE}}$ the pooled estimate.

**Heterogeneity.** Cochran's $Q$ tests whether the studies are consistent:

$$Q = \sum_i w_i (\hat\theta_i - \hat\theta_{\text{FE}})^2 \sim \chi^2_{k-1}
  \ \ \text{under homogeneity}. \tag{38.2}$$

$$I^2 = \max\left(0, \frac{Q - (k-1)}{Q}\right) \tag{38.3}$$

where $Q$ is Cochran's heterogeneity statistic, $\chi^2_{k-1}$ the [chi-squared](glossary.md#chi-square-distribution)
distribution with $k-1$ [degrees of freedom](glossary.md#degrees-of-freedom) (its mean is $k - 1$), and $I^2$ the
share of the variation between estimates beyond what sampling error alone would
produce.

$I^2$ is a **proportion, not an amount**: a large
$I^2$ with tiny studies can still mean small absolute heterogeneity.

**Random-effects model.** Allow $\theta_i \sim N(\theta, \tau^2)$. The
DerSimonian-Laird [estimator](glossary.md#estimator) is

$$\hat\tau^2 = \max\left(0, \frac{Q - (k-1)}{\sum w_i - \sum w_i^2 / \sum w_i}\right), \tag{38.4}$$

$$w_i^* = \frac{1}{\sigma_i^2 + \hat\tau^2}, \qquad
\hat\theta_{\text{RE}} = \frac{\sum w_i^* \hat\theta_i}{\sum w_i^*}. \tag{38.5}$$

where $\tau^2$ (tau) is the between-study variance of the true effects
$\theta_i$, $\hat\tau^2$ its DerSimonian-Laird estimate, $w_i^*$ the
random-effects weight, and $\hat\theta_{\text{RE}}$ the estimated mean of the
distribution of true effects.

[Random effects](glossary.md#fixed-and-random-effects) do not "fix" heterogeneity. They change the [estimand](glossary.md#estimand) from "the
effect" to "the mean of a distribution of effects", and they up-weight small
studies, which is dangerous when small studies are the [biased](glossary.md#bias) ones.

**The [prediction interval](glossary.md#prediction-interval)** is the honest summary when $\tau^2 > 0$, because it
covers where a *new* study would land rather than where the mean sits:

$$\hat\theta_{\text{RE}} \pm t_{k-2}\sqrt{\hat\tau^2 + \operatorname{Var}(\hat\theta_{\text{RE}})}. \tag{38.6}$$

![Forest plot](docs/figures/topics/t38_forest.png)

*Eight studies with 95% CIs (box size = weight), the fixed-effect and random-effects summaries, and the wider prediction interval for a new study.*

**Combining [p-values](glossary.md#p-value) is not [meta-analysis](glossary.md#meta-analysis).** Fisher's method,

$$-2\sum_i \ln p_i \sim \chi^2_{2k}, \tag{38.7}$$

where $t_{k-2}$ in (38.6) is the 97.5% [quantile](glossary.md#quantile) of the [t distribution](glossary.md#t-distribution) with
$k-2$ degrees of freedom, $p_i$ the p-value of study $i$, and $\chi^2_{2k}$ the
chi-squared distribution with $2k$ degrees of freedom, as in (6.6).

Fisher's method tests the global null that *no* study has an effect. It gives no effect size, no
direction and no interval, and a single strong study can carry it.

### Decision rules

1. Report $\tau^2$, $I^2$ and a prediction interval, not just the pooled point.
2. Substantial heterogeneity is a finding, not a nuisance to be averaged away.
3. Check small-study effects (funnel asymmetry, Egger regression) before
   trusting a random-effects mean.
4. Use (38.7) only when the question really is "did anything happen anywhere".

## Topic 39: Conformal prediction and distribution-free uncertainty

**Module:** `core/39_conformal_prediction`

### The question

Topic 31 gave you [calibration](glossary.md#calibration) for probabilities. What if you want an interval
around each prediction with a coverage guarantee that holds without believing
your model?

### Key equations

**Split [conformal](glossary.md#conformal-prediction).** Hold out a calibration set of size $n$, disjoint from
training. Define a nonconformity score, for regression typically

$$s_i = |y_i - \hat{f}(x_i)|. \tag{39.1}$$

Take the empirical [quantile](glossary.md#quantile)

$$\hat{q} = \text{the } \Big\lceil (n+1)(1-\alpha) \Big\rceil \text{-th smallest of } \{s_i\}, \tag{39.2}$$

and predict the interval $\hat{f}(x_{\text{new}}) \pm \hat{q}$. Then

$$\Pr\big(y_{\text{new}} \in \hat{C}(x_{\text{new}})\big) \ge 1 - \alpha \tag{39.3}$$

where $\hat C(x_{\text{new}}) = [\hat f(x_{\text{new}}) - \hat q,\ \hat f(x_{\text{new}}) + \hat q]$
is the [prediction interval](glossary.md#prediction-interval) for a new case, $y_{\text{new}}$ its true outcome,
and $1 - \alpha$ the target coverage (0.9 for 90%). *Exchangeable* means the
calibration and test cases are like draws from the same bag, in any order.

![Conformal prediction](docs/figures/topics/t39_conformal.png)

*Left: a split-conformal 90% band around a flexible fit. Right: across 300 calibrations the coverage centres on 90% when test data resemble the calibration data, and falls when they come from a shifted batch.*

This holds in **finite samples, for any model, with no distributional assumption**. The
only requirement is exchangeability between calibration and test data.

Note the ceiling and the $n+1$ in (39.2). They are not cosmetic: they are what
make the guarantee exact rather than asymptotic.

**What it does not give.** Coverage in (39.3) is *marginal*, averaged over the
population. It does not promise 90% coverage within every subgroup. Conformalised
quantile regression fixes the width to vary with $x$,

$$s_i = \max\big(\hat{q}_{\alpha/2}(x_i) - y_i,\ y_i - \hat{q}_{1-\alpha/2}(x_i)\big), \tag{39.4}$$

giving intervals that widen where the model is genuinely less certain.

**Classification.** With $\hat{\pi}_y(x)$ the predicted probability of class
$y$, score $s_i = 1 - \hat\pi_{y_i}(x_i)$ and the prediction *set* is

$$\hat{C}(x) = \{y : 1 - \hat\pi_y(x) \le \hat{q}\}, \tag{39.5}$$

where $\hat C(x)$ is the set of class labels $y$ that are not too surprising
for $x$.

The set may contain zero, one, or several labels. An empty set means "this sample
is unlike anything I was calibrated on", which is information a point prediction
destroys.

**Exchangeability is the assumption that fails.** Exchangeability means

$$\big(Z_1, \dots, Z_{n+1}\big) \stackrel{d}{=} \big(Z_{\sigma(1)}, \dots, Z_{\sigma(n+1)}\big) \quad \text{for every reordering } \sigma \tag{39.5a}$$

where $Z_i = (x_i, y_i)$ are the $n$ calibration cases plus the new case and
$\stackrel{d}{=}$ "has the same joint distribution": no case is special, so
the new case's score is equally likely to fall at any rank among the
calibration scores. Under distribution shift, a
new batch, a new site, a new platform, the guarantee lapses. That is the same
grouping problem as Topic 1, and conformal prediction does not solve it.

### Decision rules

1. Any model used for a decision $\rightarrow$ report a conformal set, not a
   point.
2. [Heteroscedastic](glossary.md#heteroscedasticity) outcomes $\rightarrow$ CQR (39.4) rather than constant width.
3. Grouped data (patients, sites) $\rightarrow$ split by group, exactly as in
   [cross-validation](glossary.md#cross-validation).
4. Report set size as well as coverage: 100% coverage with useless width is
   easy.

## Topic 40: Designing a simulation study

**Module:** `core/40_simulation_and_benchmarking`

### The question

Every module in this course evaluates a method by simulation. How do you design
such a study so its conclusions mean something?

### Key equations

**ADEMP.** State the Aims, the Data-generating mechanism, the [Estimand](glossary.md#estimand), the
Methods compared, and the Performance measures, before writing code.[^ademp]

**Performance measures**, for estimates $\hat\theta_1, \dots, \hat\theta_{n_{\text{sim}}}$:

$$\widehat{\text{Bias}} = \bar{\hat\theta} - \theta, \qquad
\widehat{\text{EmpSE}} = \sqrt{\tfrac{1}{n_{\text{sim}}-1}\sum(\hat\theta_j - \bar{\hat\theta})^2}, \tag{40.1}$$

$$\widehat{\text{MSE}} = \tfrac{1}{n_{\text{sim}}}\sum(\hat\theta_j - \theta)^2
 = \widehat{\text{Bias}}^2 + \tfrac{n_{\text{sim}}-1}{n_{\text{sim}}}\widehat{\text{EmpSE}}^2. \tag{40.2}$$

where $\theta$ is the true value used to simulate, $\hat\theta_j$ the estimate
from simulated dataset $j$, $n_{\text{sim}}$ the number of simulated datasets,
$\bar{\hat\theta}$ their average, and EmpSE the empirical standard error.

**[Monte Carlo](glossary.md#monte-carlo-simulation) [standard error](glossary.md#standard-error).** A simulation is itself an experiment and its
results carry uncertainty. For a coverage or rejection proportion $\hat{p}$,

$$\text{MCSE}(\hat p) = \sqrt{\frac{\hat p (1-\hat p)}{n_{\text{sim}}}}, \tag{40.3}$$

so the number of repetitions needed for a target precision is

$$n_{\text{sim}} = \frac{\hat p (1 - \hat p)}{\text{MCSE}^2}. \tag{40.4}$$

where $\hat p$ is the proportion being estimated (for example a rejection
rate) and MCSE the Monte Carlo standard error you want to achieve.

![Monte Carlo standard error](docs/figures/topics/t40_mcse.png)

*Left: the MCSE of an estimated rate falls only as $1/\sqrt{n_{sim}}$. Right: 100 simulation runs cannot distinguish a 5% error rate from 4% or 6%; 2,000 can.*

Checking whether a test holds its 5% level to within 0.5% needs
$n_{\text{sim}} \approx 1900$. Reporting "the false positive rate was 4%" from
100 runs reports noise.

For [bias](glossary.md#bias), $\text{MCSE}(\widehat{\text{Bias}}) = \widehat{\text{EmpSE}}/\sqrt{n_{\text{sim}}}$.

**Common random numbers.** Comparing methods on the *same* simulated datasets
removes between-dataset variation from the comparison. By (0.15),

$$\operatorname{Var}\big(\hat\theta_A - \hat\theta_B\big) = \operatorname{Var}(\hat\theta_A) + \operatorname{Var}(\hat\theta_B) - 2\operatorname{Cov}(\hat\theta_A, \hat\theta_B) \tag{40.4a}$$

where $\hat\theta_A$ and $\hat\theta_B$ are the performance estimates of methods
$A$ and $B$. On shared datasets the two are positively correlated, the
[covariance](glossary.md#covariance) term is large, and the MCSE of the difference shrinks sharply.
Always compare paired.

### Decision rules

1. Write ADEMP down before coding. A simulation without a stated estimand
   cannot be wrong, which means it cannot be right.
2. Report MCSE alongside every simulated performance number.
3. Compare methods on shared datasets, not independent ones.
4. Include a case where the method should fail. A benchmark every method passes
   discriminates nothing.
5. Vary one thing at a time, and include the null.

## Topic 41: Trajectory inference and pseudotime

**Module:** `bioinformatics/41_trajectory_and_pseudotime`

### The question

Cells are captured once and killed. What licenses ordering them along a
continuum and calling that time?

### Key equations

**[Pseudotime](glossary.md#pseudotime) as a projection.** Fit a one-dimensional curve $g(t)$ through the
reduced-dimension cloud and assign each cell the arclength of its projection:

$$t_i = \arg\min_t \| z_i - g(t) \|^2. \tag{41.1}$$

where $z_i$ is cell $i$'s position in the reduced space (for example its top
PC scores), $g(t)$ the fitted curve at position $t$ along it, and $t_i$ the
pseudotime of cell $i$: the spot on the curve closest to the cell.

Pseudotime is an **ordering**, not a duration. Equal pseudotime steps are not
equal real-time steps, and the units are arbitrary.

**Testing along a trajectory.** Model expression as a smooth function of
pseudotime with a generalised additive model,

$$\log \mathbb{E}[Y_{gi}] = \log s_i + \sum_{k=1}^{K} \beta_{gk} b_k(t_i), \tag{41.2}$$

where $Y_{gi}$ is the count of gene $g$ in cell $i$, $t_i$ its pseudotime, $b_k$
the $K$ [spline](glossary.md#spline) basis functions (11.13), $\beta_{gk}$ their coefficients, and $s_i$
the [size factor](glossary.md#size-factor); then test
$H_0: \beta_{g1} = \cdots = \beta_{gK} = 0$.

![Pseudotime](docs/figures/topics/t41_pseudotime.png)

*Left: cells in PC space are projected onto a fitted curve; the position along it is the pseudotime. Right: one gene's counts against pseudotime with a smooth fit (41.2).*

**The double-dipping problem.** The pseudotime $t_i$ in (41.2) was estimated
from the same expression matrix $Y$. Testing genes for association with a
variable derived from those genes inflates the error rate exactly as testing
genes that defined a cluster does (Topic 18). Under a null of no trajectory at
all, (41.2) still produces "significant" genes, because the curve was fitted to
whatever structure the noise contained.

Defences: fit the trajectory on one set of cells and test on another; or use
only a subset of genes to build the trajectory and test the held-out genes; or
compare against a null trajectory fitted to permuted data.

**Uncertainty in the ordering is rarely propagated.** [Bootstrap](glossary.md#bootstrap) the cells,
refit, and compare orderings; the spread is often large near branch points, and
downstream [p-values](glossary.md#p-value) that ignore it are overconfident.

**RNA velocity** estimates a direction from the unspliced-to-spliced ratio,

$$\frac{du}{dt} = \alpha - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s, \tag{41.3}$$

with the steady-state assumption giving $\gamma$ from the slope of $s$ on $u$.
The model assumes constant kinetic rates across cells and genes, which is
frequently violated, and the resulting arrows can be confidently wrong. Treat
velocity as a hypothesis generator.

### Decision rules

1. Report pseudotime as an ordering. Never convert it to hours without external
   calibration.
2. Never test for trajectory-associated genes using the trajectory those genes
   built, unless you split the data.
3. Fit a trajectory to a null dataset before believing yours.
4. Branch assignments near a bifurcation are the least stable part of the
   output; bootstrap them.

## Topic 42: Deconvolution, integration, and zero-inflation

**Module:** `bioinformatics/42_deconvolution_and_integration`

### The question

Bulk tissue is a mixture. Batches differ. Single-cell counts are mostly zeros.
Which of those three is a modelling problem and which is a myth?

### Key equations

**[Deconvolution](glossary.md#deconvolution).** A bulk profile is a weighted sum of cell-type signatures,

$$y = S w + \varepsilon, \qquad w_k \ge 0, \quad \sum_k w_k = 1, \tag{42.1}$$

with $S$ the signature matrix ($G \times K$) and $w$ the proportions. Solve by
constrained [least squares](glossary.md#least-squares),

$$\hat w = \arg\min_{w \ge 0,\ \mathbf{1}^\top w = 1} \| y - Sw \|_2^2, \tag{42.2}$$

optionally with support vector regression or a weighted loss to downweight
high-variance genes.

Three things break it: signatures from the wrong tissue or platform; collinear
signatures for related cell types, which makes $\hat w$ unstable in exactly the
way collinear predictors do in Topic 11; and the fact that the estimates are
**[compositional](glossary.md#compositional-data)** (Topic 26), so one cell type rising forces others to fall.

**[Batch integration](glossary.md#batch-integration).** Mutual nearest neighbours estimates a correction from
cells that are reciprocally nearest across batches,

$$\delta_i = \frac{1}{|\mathcal{M}_i|}\sum_{j \in \mathcal{M}_i} (x_j - x_i), \tag{42.3}$$

where $x_i$ is the expression vector of cell $i$, $\mathcal{M}_i$ the set of its
mutual nearest neighbours in the other batch (cells $j$ such that $j$ is among
$i$'s nearest neighbours *and* $i$ among $j$'s), $|\mathcal{M}_i|$ their number,
and $\delta_i$ (delta) the average shift between cell $i$ and its matches: the
estimated batch shift at that point.

MNN then subtracts a smoothed version of $\delta$. The mutual criterion is what
stops it forcing together populations present in only one batch.

Integration trades mixing against biological preservation. Any correction
strong enough to remove all batch signal will remove biology that is correlated
with batch, and if the design is confounded there is no correction that
distinguishes them (Topic 19). Report both a mixing metric and a
biology-preservation metric, never one alone.

**[Zero-inflation](glossary.md#zero-inflation).** A zero-inflated [negative binomial](glossary.md#negative-binomial-distribution) adds a point mass:

$$\Pr(Y = 0) = \pi + (1-\pi)\,\text{NB}(0; \mu, \phi), \qquad
\Pr(Y = y > 0) = (1-\pi)\,\text{NB}(y; \mu, \phi). \tag{42.4}$$

where $\pi$ is the probability of a structural zero (13.10) and
$\text{NB}(y;\mu,\phi)$ the negative binomial probability (0.21) of count $y$
with mean $\mu$ and [dispersion](glossary.md#dispersion) $\phi$.

The question is whether $\pi > 0$ is needed. For **UMI-based** protocols the
answer is generally no: the negative binomial already predicts the observed
number of zeros once the mean-variance relationship is fitted, because a small
$\mu$ produces many zeros by itself. Fitting an unnecessary $\pi$ costs [power](glossary.md#power)
and can distort $\mu$.

The diagnostic is direct: compare observed zeros per gene against the NB
prediction

$$\Pr(Y = 0) = \left(\frac{1/\phi}{1/\phi + \mu}\right)^{1/\phi}. \tag{42.5}$$

This is (0.21) at $k = 0$ with $r = 1/\phi$: a gene with $\mu = 0.1$ and
$\phi = 0.5$ is zero in about 91% of cells with no inflation at all.

![Zeros in UMI data](docs/figures/topics/t42_zero_fraction.png)

*Fraction of zero counts per gene against its mean: the points follow the NB prediction (42.5) without any zero inflation; [Poisson](glossary.md#poisson-distribution) (blue) under-predicts zeros only slightly.*

Excess zeros beyond this curve are evidence for inflation; agreement is
evidence against it. Read-based and plate-based protocols behave differently
from [UMI](glossary.md#umi) protocols, so the answer is assay-specific, not universal.

**Cell-cell communication** scores a ligand-receptor pair by combining its
expression in a sender and a receiver cell type,

$$C_{LR}^{(a \to b)} = f\big(\bar{x}_L^{(a)},\ \bar{x}_R^{(b)}\big), \tag{42.6}$$

where $L$ and $R$ are a ligand gene and its receptor gene, $a$ the sender
cell type, $b$ the receiver cell type, $\bar x_L^{(a)}$ the mean expression of
the ligand in type $a$, $\bar x_R^{(b)}$ that of the receptor in type $b$, $f$ a
combining function (commonly the product or geometric mean), and
$C_{LR}^{(a \to b)}$ the communication score.

Each pair is tested by permuting cell-type labels. That null permutes labels but keeps
the same cells, so it tests "is this pair unusual for these cell types", not "do
these cells talk". Scores are also driven by expression magnitude, so abundant
ligands dominate. False-positive rates in benchmarks are high.

### Decision rules

1. Deconvolution signatures must match the tissue and platform, and the output
   is compositional.
2. Report mixing **and** biology preservation after integration.
3. Test for zero-inflation before modelling it. For UMI data, expect not to
   need it.
4. Treat communication scores as a ranked hypothesis list, not inference.

## Topic 43: Fine-mapping, colocalisation, and heritability

**Module:** `bioinformatics/43_advanced_statistical_genetics`

### The question

Topic 24 found associated loci. Which variant is causal, does it act through
the trait you care about, and how much of the trait is genetic at all?

### Key equations

**Approximate [Bayes factors](glossary.md#bayes-factor).** For a variant with effect estimate $\hat\beta$
and [standard error](glossary.md#standard-error) $s$, under a prior $\beta \sim N(0, W)$,

$$\text{ABF} = \sqrt{\frac{s^2}{s^2 + W}}\ \exp\!\left(\frac{W}{s^2+W}\cdot\frac{\hat\beta^2}{2s^2}\right). \tag{43.1}$$

where $W$ is the prior [variance](glossary.md#variance) of true effects (how large causal effects
typically are) and ABF the Bayes factor for "this variant has an effect"
against "it has none": the first factor penalises the vague alternative, the
exponential rewards a large $z^2 = \hat\beta^2/s^2$.

**[Posterior](glossary.md#prior-and-posterior) inclusion probability** under a single-causal-variant assumption:

$$\text{PIP}_j = \frac{\text{ABF}_j}{\sum_{k \in \text{locus}} \text{ABF}_k}. \tag{43.2}$$

where $\text{ABF}_j$ is the approximate Bayes factor (43.1) of variant $j$
and the sum runs over all variants in the locus.

**[Credible set](glossary.md#fine-mapping-and-credible-set).** Sort PIPs descending and take the smallest set with

$$\sum_{j \in \mathcal{C}} \text{PIP}_j \ge 0.95. \tag{43.3}$$

where $\mathcal{C}$ is the credible set, $\text{PIP}_j$ the posterior inclusion
probability (43.2) of variant $j$, and the locus is the set of candidate
variants in the region.

![Fine-mapping a locus](docs/figures/topics/t43_finemap.png)

*Top: association [p-values](glossary.md#p-value) coloured by LD with the causal variant; several variants are nearly as significant. Bottom: posterior inclusion probabilities and the 95% credible set.*

A 95% credible set of 40 variants in tight [LD](glossary.md#linkage-disequilibrium) is an honest answer, and far more
useful than naming the lead [SNP](glossary.md#snp). The single-causal assumption is the weak point;
methods such as SuSiE relax it to several.

**[Colocalisation](glossary.md#colocalisation)** asks whether two traits share a causal variant at a locus,
enumerating five hypotheses (neither, one only, the other only, both with
distinct variants, both with a shared variant) and computing

$$\Pr(H_4 \mid \text{data}) \propto \sum_{j} \text{ABF}_j^{(1)}\,\text{ABF}_j^{(2)}\,p_{12}. \tag{43.4}$$

where $H_4$ is the hypothesis that both traits share one causal variant,
$\text{ABF}_j^{(1)}$ and $\text{ABF}_j^{(2)}$ are variant $j$'s Bayes factors for
the two traits, and $p_{12}$ the prior probability that a variant is causal for
both.

High $\Pr(H_4)$ supports a shared mechanism. Note that LD alone can produce
high $\Pr(H_3)$ that is easy to misread as sharing.

**LD score regression.** Under polygenicity, the expected association
[chi-square](glossary.md#chi-square-distribution) at variant $j$ grows with its LD score $\ell_j = \sum_k r_{jk}^2$:

$$\mathbb{E}[\chi^2_j] = \frac{N h^2}{M}\,\ell_j + 1 + Na, \tag{43.5}$$

so the **slope** estimates [heritability](glossary.md#heritability)

$$\hat h^2 = \frac{M}{N} \times \text{slope}, \tag{43.6}$$

where $\chi^2_j$ is the association chi-square of variant $j$ (its $z^2$),
$N$ the [GWAS](glossary.md#gwas) sample size, $M$ the number of variants, $h^2$ the SNP
heritability, $\ell_j$ the LD score (how many variants $j$ tags), and $a$ a
term for [confounding](glossary.md#confounder) such as residual population structure.

The **intercept** above 1 estimates confounding such as residual population
structure. This is the key separation: genomic inflation $\lambda$ cannot tell
polygenicity from confounding, and (43.5) can.

**Mendelian [randomisation](glossary.md#randomisation) with invalid instruments.** IVW (24.9) assumes every
instrument is valid. Relaxations:

$$\hat\beta_j = \beta_0 + \beta\,\hat\gamma_j + \epsilon_j \quad \text{(MR-Egger)}, \tag{43.7}$$

where $\hat\gamma_j$ is instrument $j$'s estimated effect on the exposure,
$\hat\beta_j$ its estimated effect on the outcome, $\beta$ the causal effect of
exposure on outcome, $\epsilon_j$ noise, and the intercept $\beta_0$ the average
direct (pleiotropic) effect of the instruments on the outcome. $\beta_0 \ne 0$
indicates directional pleiotropy, and the slope remains consistent under the
InSIDE condition (pleiotropic effects independent of instrument strength). The weighted median is
consistent if over half the weight comes from valid instruments; the mode-based
[estimator](glossary.md#estimator) needs only that valid instruments form the largest cluster. These
assumptions are ordered from strong to weak and the estimators from precise to
imprecise, so report all of them and compare.

**Winner's curse.** An effect estimated in the same data that selected it is
[biased](glossary.md#bias) away from the null by roughly

$$\mathbb{E}[\hat\beta \mid |\hat\beta| > c] \approx \beta + s\,\frac{\phi(c/s - \beta/s)}{1 - \Phi(c/s - \beta/s)}, \tag{43.8}$$

where $\beta$ is the true effect, $\hat\beta$ its estimate with standard error
$s$, $c$ the significance threshold on the effect scale ($c \approx 5.45\,s$ at
$p = 5 \times 10^{-8}$), and $\phi$ and $\Phi$ the [standard normal](glossary.md#standard-normal-and-z-score) density and
cdf. The fraction is the mean of a normal curve cut off below $c$; it is
large when $\beta$ is close to $c$, the typical case in underpowered GWAS.

This is why discovery [effect sizes](glossary.md#effect-size) shrink in replication and why PRS weights
from discovery data [over-fit](glossary.md#overfitting).

### Decision rules

1. Report credible sets, not lead SNPs.
2. Use the LDSC intercept, not $\lambda$, to argue that inflation is polygenic.
3. Report IVW with Egger, weighted median and mode. Agreement is the evidence;
   a single estimator is not.
4. Estimate PRS weights in data disjoint from both discovery and evaluation.

## Topic 44: Power and design for omics experiments

**Module:** `bioinformatics/44_power_and_design_for_omics`

### The question

Given a fixed budget, how many donors, how many cells per donor, and how deep?

### Key equations

**[Variance](glossary.md#variance) of a [pseudobulk](glossary.md#pseudobulk) estimate.** With $n$ donors, $m$ cells per donor and
depth-driven per-cell noise $\sigma_c^2$,

$$\operatorname{Var}(\bar{Y}) = \frac{\sigma_d^2}{n} + \frac{\sigma_c^2}{nm}, \tag{44.1}$$

![Cells versus donors](docs/figures/topics/t44_cells_vs_donors.png)

*Variance of a pseudobulk estimate (44.1): each curve flattens at $\sigma_d^2/n$ (dotted) once cells per donor pass about 100; only more donors move the floor down.*

which is eq. (1.5) again. Topic 1 drew the conclusion that cells hit a floor at
$\sigma_d^2/n$, and that is correct. The refinement that matters in practice is
**where** the floor is: in [scRNA-seq](glossary.md#single-cell-data) $\sigma_c^2$ is large, because a single
cell's count for a given gene is a tiny, noisy sample, so the second term
dominates until $m$ is in the hundreds. Cells do buy [power](glossary.md#power), up to a plateau,
and then they buy nothing.

**Three-way design.** Total cost is roughly

$$\text{cost} = n\,(c_d + m\,c_c) \quad\text{with reads per cell } r, \tag{44.2}$$

and detection power depends on $n$, $m$ and $r$ jointly: the probability a cell
type is captured at all,

$$\Pr(\text{cell type observed}) = 1 - (1 - q)^m \tag{44.3}$$

for a type at frequency $q$, and the expression detection probability rising
with $r$ then saturating. Shallow sequencing of many cells usually beats deep
sequencing of few, because (44.3) and the $1/(nm)$ term both improve.[^scpower]

**The [estimand](glossary.md#estimand) decides the design.** Power for differential expression
**between donors** is governed by $n$; power to *find* a rare cell type is
governed by $m$; power to quantify a lowly expressed gene within a cell is
governed by $r$. These are different questions with different optima, and a
design optimal for one can be poor for another.

### Decision rules

1. Name the estimand first, then optimise. "More cells" is not an aim.
2. For between-condition inference, donors dominate. For discovery of rare
   populations, cells dominate.
3. Compute (44.3) before assuming a rare type will appear.
4. Simulate the actual analysis pipeline under the proposed design, rather than
   using a closed-form power formula that does not match it.

## Topic 45: Longitudinal and time-varying causal inference

**Module:** `bioinformatics/45_longitudinal_causal`

### The question

Treatment changes over time, and the thing that drives the next treatment
decision is also affected by the last one. Standard adjustment fails here in a
way that no amount of [covariates](glossary.md#covariate) fixes.

### Key equations

**The time-varying [confounding](glossary.md#confounder) structure.** With treatment $A_t$, confounder
$L_t$ and outcome $Y$:

$$A_0 \rightarrow L_1 \rightarrow A_1 \rightarrow Y, \qquad L_1 \rightarrow Y, \qquad A_0 \rightarrow Y. \tag{45.1}$$

$L_1$ is simultaneously a **confounder** of the $A_1 \to Y$ relationship and a
**[mediator](glossary.md#mediator)** of the $A_0 \to Y$ relationship. Adjusting for it blocks part of
the effect of $A_0$; not adjusting leaves $A_1$ confounded. No single regression
can do both, which is the entire motivation for g-methods.

**Marginal structural model.** Model the counterfactual mean under a treatment
history $\bar{a}$,

$$\mathbb{E}[Y^{\bar{a}}] = \beta_0 + \beta_1 \operatorname{cum}(\bar{a}), \tag{45.2}$$

and fit it by weighting each subject by the stabilised inverse probability of
their own observed treatment history,

$$SW_i = \prod_{t=0}^{T} \frac{\Pr(A_t = a_{it} \mid \bar{A}_{t-1})}{\Pr(A_t = a_{it} \mid \bar{A}_{t-1}, \bar{L}_t)}. \tag{45.3}$$

where $SW_i$ is subject $i$'s stabilised weight, $t = 0, \dots, T$ the visits,
$A_t$ the treatment at visit $t$, $a_{it}$ the treatment subject $i$ actually
received, $\bar A_{t-1}$ the treatment history before $t$, and $\bar L_t$ the
history of time-varying confounders up to $t$. The denominator is the chance
of the treatment received given everything that drove it; the numerator the
same without the confounders, which keeps the weights near 1.

![Time-varying confounding](docs/figures/topics/t45_time_varying.png)

*A simulated study where $L_1$ is caused by the first treatment and drives the second. Ignoring $L_1$ and adjusting for it are both [biased](glossary.md#bias); the weighted marginal structural model recovers the truth.*

The weights create a pseudo-population in which $L_t$ no longer predicts $A_t$,
so the confounding is removed without conditioning on the mediator.

Weights multiply across time, so they grow unstable quickly. Report the weight
distribution, and truncate with a stated rule.

**Multi-state models.** Generalise survival to several states with transition
intensities

$$\lambda_{gh}(t) = \lim_{\Delta \to 0} \frac{\Pr(X_{t+\Delta} = h \mid X_t = g)}{\Delta}, \tag{45.4}$$

where $X_t$ is the state occupied at time $t$ (for example healthy, relapse,
death), $g$ and $h$ are two states, $\Delta$ (delta) a short time window, and
$\lambda_{gh}(t)$ (lambda) the *transition intensity*, the [hazard](glossary.md#hazard-and-hazard-ratio) (28.4) of
moving from $g$ to $h$.

Transition probabilities come from the Aalen-Johansen [estimator](glossary.md#estimator), the matrix
generalisation of [Kaplan-Meier](glossary.md#kaplan-meier-curve). [Competing risks](glossary.md#competing-risks) (Topic 28) is the special case
with absorbing states and no recovery.

### Decision rules

1. Treatment measured repeatedly plus a confounder affected by prior treatment
   $\rightarrow$ g-methods, not regression adjustment.
2. Always report the stabilised weight distribution and any truncation.
3. Illness-death and recovery processes $\rightarrow$ multi-state, not a
   sequence of separate survival models.
4. As ever, none of this addresses unmeasured confounding.

## Topic 46: Model interpretation and pretrained models

**Module:** `bioinformatics/46_interpretation_and_foundation_models`

### The question

The model predicts well. What is it using, and can you believe the explanation?

### Key equations

**[Permutation](glossary.md#permutation-test) importance.** Break the association between feature $j$ and the
outcome by shuffling it, and measure the loss increase:

$$\text{PI}_j = \mathbb{E}\big[L(y, \hat f(x^{(j\text{-perm})}))\big] - \mathbb{E}\big[L(y, \hat f(x))\big]. \tag{46.1}$$

where $\hat f$ is the fitted model, $L$ the loss (31.1), $x$ the test features,
and $x^{(j\text{-perm})}$ the same features with column $j$ randomly shuffled
across samples.

![Permutation importance with correlated features](docs/figures/topics/t46_importance.png)

*Adding a near-copy of $x_1$ splits its importance between the two copies, although the information is the same.*

**Shapley values.** Distribute the prediction across features by averaging each
feature's marginal contribution over all orderings:

$$\phi_j = \sum_{S \subseteq F \setminus \{j\}}
  \frac{|S|!\,(|F|-|S|-1)!}{|F|!}\,\big[v(S \cup \{j\}) - v(S)\big], \tag{46.2}$$

with the additivity property

$$\hat f(x) = \phi_0 + \sum_{j} \phi_j. \tag{46.3}$$

where $F$ is the set of all features, $S$ a subset not containing $j$, $|S|$
its size, $v(S)$ the model's average prediction when only the features in $S$
are known (the others averaged over), $v(S \cup \{j\}) - v(S)$ the change when
feature $j$ is revealed, $\phi_j$ (phi) the Shapley value of feature $j$, and
$\phi_0 = v(\emptyset)$ the average prediction. The factorial fraction is the
share of all feature orderings in which exactly the features of $S$ come
before $j$.

**Where both fail.** With correlated features, (46.1) evaluates the model at
input combinations that never occur, so the importance reported is the
behaviour of the model off the data manifold rather than on it. Correlated
features also **split** their credit: two copies of the same informative
variable each look half as important as either alone, and a genuinely important
feature can therefore appear unimportant. This is the same instability that
makes [lasso](glossary.md#lasso-and-ridge-regression) selection arbitrary under collinearity (Topic 31).

An explanation is a statement about the **model**, not about biology. A feature
can be important to a model because it proxies batch.

**Evaluation of pretrained models.** When a model has been pretrained on a
large public corpus, the usual train/test split no longer bounds optimism,
because your test set may be inside the pretraining data. The relevant checks
are: whether your evaluation samples appear in the pretraining corpus; whether
the reported gain survives against a simple baseline on the same splits; and
whether the [embedding](glossary.md#embedding) separates batch rather than biology. Report the baseline.
A large model that does not beat a [linear model](glossary.md#linear-regression) on [pseudobulk](glossary.md#pseudobulk) has not been
shown to be useful.

### Decision rules

1. Report importance with a stated method and its assumptions; they disagree.
2. Under correlated features, interpret groups rather than individual features.
3. An explanation describes the model. Validate the claim experimentally before
   calling it biology.
4. For pretrained models, state the pretraining corpus and check for overlap
   with the evaluation data. Always report a simple baseline.

# Part X: Methods every lab meets

> These topics fill gaps found by a review of the course against what bench
> scientists and omics papers use every day: tests for paired and ordered
> data, model choice, curves and qPCR, time and hidden states, mixtures and
> information, trees and embeddings, and the full workflows behind
> epigenome-wide studies, aging clocks and intervention trials. Each topic
> assumes the topics it names.

## Topic 47: Paired, ordered and many-group tests

**Module:** `core/47_paired_and_categorical_tests`

### The question

Topic 7 compares two independent groups and gives Kruskal-Wallis and the
[chi-squared](glossary.md#chi-square-distribution) test for a $2 \times 2$ table. Which tests do you use when the
same subjects are measured twice or under several conditions, when only the
direction of a change is trusted, when Kruskal-Wallis has found "some
difference", and when a table is bigger than $2 \times 2$ or has ordered
columns?

### Key equations

**[Wilcoxon signed-rank test](glossary.md#wilcoxon-signed-rank-test)** for paired measurements. Rank the absolute
differences and add the ranks of the positive ones:

$$W^{+} = \sum_{i:\, d_i > 0} \operatorname{rank}(|d_i|), \qquad \mathbb{E}[W^{+}] = \frac{n(n+1)}{4}, \qquad \operatorname{Var}(W^{+}) = \frac{n(n+1)(2n+1)}{24}. \tag{47.1}$$

where $d_i$ is the difference within pair $i$, $n$ the number of non-zero
differences, and the mean and [variance](glossary.md#variance) hold under no change. Under the null
every subset of the ranks $1, \dots, n$ is equally likely to be the positive
set, so the exact distribution of $W^+$ is found by counting subsets.

**[Sign test](glossary.md#sign-test).** Only the directions are used:

$$S = \#\{i : d_i > 0\} \sim \text{Binomial}\!\left(n, \tfrac12\right), \qquad p = \min\!\Big(1,\ 2\Pr\big(\text{Binomial}(n, \tfrac12) \le \min(S, n - S)\big)\Big). \tag{47.2}$$

where $S$ is the number of positive changes among $n$ non-zero changes. Its
main omics use is replication by direction: the number of replicated
findings whose sign agrees with the discovery study.

**[McNemar's test](glossary.md#mcnemars-test)** for a paired yes/no outcome, with $b$ and $c$ the two
discordant counts of the paired $2 \times 2$ table:

$$X^2_{\text{McNemar}} = \frac{(b - c)^2}{b + c} \ \sim\ \chi^2_1, \qquad \text{exact: } b \sim \text{Binomial}\!\left(b + c, \tfrac12\right). \tag{47.3}$$

where $b$ counts subjects positive only on the first occasion and $c$ those
positive only on the second. Concordant subjects carry no information about
change.

**[Friedman's test](glossary.md#friedman-test)** for $k$ conditions measured on each of $n$ blocks
(donors, animals):

$$Q = \frac{12}{n\,k\,(k+1)}\sum_{j=1}^{k} R_j^2 - 3n(k+1) \ \sim\ \chi^2_{k-1}. \tag{47.4}$$

where the values are ranked within each block and $R_j$ is the sum over
blocks of the ranks of condition $j$. Ranking within blocks removes the
differences between blocks.

**[Dunn's test](glossary.md#dunns-test)** compares groups $i$ and $j$ after Kruskal-Wallis, using the
joint ranking of all $N$ values:

$$z_{ij} = \frac{\bar R_i - \bar R_j}{\sqrt{\dfrac{N(N+1)}{12}\left(\dfrac{1}{n_i} + \dfrac{1}{n_j}\right)}}. \tag{47.5}$$

where $\bar R_i$ is the mean rank and $n_i$ the size of group $i$. Each
$z_{ij}$ is compared with $N(0,1)$ and the $\binom{k}{2}$ [p-values](glossary.md#p-value) are
adjusted (Holm, eq. (8.4)).

**Chi-squared test for an $r \times c$ table.**

$$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \qquad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_{(r-1)(c-1)}. \tag{47.6}$$

where $O$ and $E$ are the observed and expected counts and $n$ the grand
total. With the margins fixed, $(r-1)(c-1)$ cells are free.

**[Cochran-Armitage trend test](glossary.md#trend-test)** for a proportion across ordered columns
with scores $t_j$:

$$Z = \frac{\sum_j t_j\,(r_j - n_j \bar p)}{\sqrt{\bar p(1 - \bar p)\left[\sum_j n_j t_j^2 - \big(\sum_j n_j t_j\big)^2 / N\right]}} \ \sim\ N(0, 1). \tag{47.7}$$

where column $j$ has $n_j$ subjects of whom $r_j$ are cases, $N = \sum_j n_j$
and $\bar p$ is the overall proportion of cases. It equals the score test
(eq. (13.11)) for the slope of a [logistic regression](glossary.md#logistic-regression-and-odds-ratio) on $t$; with [genotype](glossary.md#genotype)
scores 0, 1, 2 it is the allelic trend test of genetic association.

### Assumptions

- Signed-rank: the differences are symmetric about their centre under the
  null; the exact distribution assumes no ties (use the normal form with a
  tie correction otherwise).
- McNemar: the asymptotic form needs $b + c$ of about 10 or more; use the
  exact form below that.
- Friedman and Dunn: independent blocks (Friedman) or independent values
  (Dunn); both lose a little [power](glossary.md#power) to ties.
- Chi-squared: expected counts of about 5 or more in most cells.

### Decision rules

1. Paired data need paired tests: signed-rank for a [skewed](glossary.md#skewness) measurement,
   McNemar for yes/no, Friedman for several conditions per subject.
2. "Do the replications agree in direction?" is a sign test.
3. After Kruskal-Wallis, use Dunn with Holm's adjustment; if you can, prefer
   a model with [contrasts](glossary.md#contrast), which gives [effect sizes](glossary.md#effect-size) and intervals.
4. If the columns of a table have an order, test for a trend: one degree of
   freedom spent on the pattern you expect.
5. Do not cut a measurement into bins to run Kruskal-Wallis. Binning
   discards the values and the order; use a [rank correlation](glossary.md#rank-correlation), a regression,
   or an ordinal model (Topic 48).

## Topic 48: Choosing a model, and ordered outcomes

**Module:** `core/48_model_selection_and_ordinal`

### The question

A model with more terms always fits the data in hand better. How do you
choose between candidate models without fooling yourself, and how do you
model an outcome that is a set of ordered categories (grades, stages,
scores)?

### Key equations

**Information criteria.** For a model with maximised log-likelihood
$\hat\ell$ and $k$ estimated parameters, fitted to $n$ observations,

$$\text{AIC} = -2\hat\ell + 2k, \qquad \text{AIC}_c = \text{AIC} + \frac{2k(k+1)}{n - k - 1}, \tag{48.1}$$

$$\text{BIC} = -2\hat\ell + k \log n. \tag{48.2}$$

where lower values are better. [AIC](glossary.md#aic-and-bic) estimates the expected out-of-sample
prediction error (up to a constant) and is asymptotically equivalent to
leave-one-out [cross-validation](glossary.md#cross-validation); AIC$_c$ corrects its [bias](glossary.md#bias) when $n/k$ is
small. BIC approximates $-2$ times the log of the model's marginal [likelihood](glossary.md#likelihood-and-maximum-likelihood)
and is consistent: if one candidate is true, BIC picks it as $n \to \infty$.
For a [linear model](glossary.md#linear-regression) with normal errors
$\hat\ell = -\tfrac{n}{2}[\log(2\pi\,\mathrm{RSS}/n) + 1]$, and $k$ includes
the noise [variance](glossary.md#variance).

**Akaike weights.** For models $m = 1, \dots, M$ fitted to the same data,

$$w_m = \frac{\exp(-\Delta_m / 2)}{\sum_{m'} \exp(-\Delta_{m'} / 2)}, \qquad \Delta_m = \text{AIC}_m - \min_{m'} \text{AIC}_{m'}. \tag{48.3}$$

where $w_m$ is the relative support for model $m$ within the set. A
$\Delta$ above about 10 means essentially no support.

**[Proportional-odds model](glossary.md#proportional-odds-model)** for an outcome $Y$ with ordered levels
$0, \dots, K-1$:

$$\log\frac{P(Y \le j \mid \mathbf x)}{P(Y > j \mid \mathbf x)} = \theta_j - \mathbf x^\top\boldsymbol\beta, \qquad j = 0, \dots, K-2. \tag{48.4}$$

where $\theta_0 < \dots < \theta_{K-2}$ are thresholds and $\boldsymbol\beta$
is shared by all cut points. It is the model you get if a latent variable
$Y^* = \mathbf x^\top\boldsymbol\beta + \varepsilon$, with logistic
$\varepsilon$, is cut at the thresholds. $e^{\beta_k}$ is the [odds ratio](glossary.md#logistic-regression-and-odds-ratio) for
$Y > j$ per unit of $x_k$, the same for every $j$. The probability of level
$j$ is $P(Y \le j) - P(Y \le j - 1)$.

**Checking proportional odds.** Fit a separate logistic regression for each
cut:

$$\log\frac{P(Y > j \mid \mathbf x)}{P(Y \le j \mid \mathbf x)} = \alpha_j + \mathbf x^\top\boldsymbol\beta_j, \qquad j = 0, \dots, K-2. \tag{48.5}$$

where $\alpha_j$ and $\boldsymbol\beta_j$ belong to cut $j$ alone. Under the
model all $\boldsymbol\beta_j$ equal $\boldsymbol\beta$ of (48.4); a steady
trend in them beyond their uncertainty means the assumption fails.

### Assumptions

- Information criteria compare models fitted by maximum likelihood to the
  same observations of the same outcome (not $y$ against $\log y$).
- [p-values](glossary.md#p-value) computed after choosing a model on the same data are too small.
- Proportional odds: one $\boldsymbol\beta$ for all cut points; independent
  observations.

### Decision rules

1. A planned question about one term in nested models: likelihood-ratio or
   F test.
2. Choosing a model for prediction: AIC (AIC$_c$ when $n/k < 40$) or
   cross-validation. Looking for the true small model: BIC.
3. Report how the chosen model does on data that played no part in choosing
   it.
4. An ordered outcome: proportional-odds model, not separate pairwise tests
   and not a linear model on the codes 0, 1, 2, 3. Check the assumption with
   one logistic regression per cut.

## Topic 49: Curves, qPCR and derived quantities

**Module:** `core/49_dose_response_and_qpcr`

### The question

How do you estimate the potency of a drug from an S-shaped dose-response
curve, analyse qPCR cycle numbers correctly, and know how much error a
computed variable (LDL by formula, HOMA-IR, a predicted protein) carries?

### Key equations

**[Four-parameter logistic](glossary.md#four-parameter-logistic-curve) (Hill) curve.**

$$y = \text{bottom} + \frac{\text{top} - \text{bottom}}{1 + \left(x / EC_{50}\right)^{h}}. \tag{49.1}$$

where $x$ is the dose, top and bottom the two plateaus, $EC_{50}$ the dose
giving the half-way response and $h$ the Hill slope. Fit $\log EC_{50}$, not
$EC_{50}$.

**Gauss-Newton step** for nonlinear [least squares](glossary.md#least-squares) $y = f(x, \boldsymbol\beta) + \varepsilon$:

$$\boldsymbol\beta^{(t+1)} = \boldsymbol\beta^{(t)} + (\mathbf J^\top\mathbf J)^{-1}\mathbf J^\top\big(\mathbf y - f(\mathbf x, \boldsymbol\beta^{(t)})\big), \qquad J_{ik} = \frac{\partial f(x_i, \boldsymbol\beta)}{\partial \beta_k}. \tag{49.2}$$

where $\mathbf J$ is the Jacobian at the current estimate. At convergence
$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = \hat\sigma^2(\mathbf J^\top\mathbf J)^{-1}$
with $\hat\sigma^2 = \mathrm{RSS}/(n - p)$, as in Topic 11 with $\mathbf J$
for $\mathbf X$.

**qPCR efficiency** from a standard curve $C_t = a + s\log_{10}(\text{input})$:

$$E = 10^{-1/s} - 1. \tag{49.3}$$

where $s$ is the slope; perfect doubling ($E = 1$) gives $s = -3.32$.

**[Delta-delta Ct](glossary.md#delta-delta-ct) and the Pfaffl ratio.**

$$\Delta\Delta C_t = \overline{\Delta C_t}_{\text{treated}} - \overline{\Delta C_t}_{\text{control}}, \quad \text{fold change} = 2^{-\Delta\Delta C_t}, \quad \text{ratio}_{\text{Pfaffl}} = \frac{(1 + E_t)^{\Delta C_t^{t}}}{(1 + E_r)^{\Delta C_t^{r}}}. \tag{49.4}$$

where $\Delta C_t = C_t^{\text{target}} - C_t^{\text{ref}}$ per biological
sample, and in the Pfaffl ratio $\Delta C_t^{t}$ and $\Delta C_t^{r}$ are
control minus treated mean $C_t$ for the target and reference genes, with
efficiencies $E_t$ and $E_r$. Tests and intervals use the $\Delta C_t$
values of biological samples, on the log scale.

**Error in derived variables** (delta method, eq. (5.10), independent input
errors):

$$\operatorname{Var}(a X + b Y) = a^2\sigma_X^2 + b^2\sigma_Y^2, \qquad \mathrm{CV}^2(XY) \approx \mathrm{CV}^2(X) + \mathrm{CV}^2(Y). \tag{49.5}$$

where $\sigma$ are measurement SDs and CV = SD / mean. Friedewald LDL
($\mathrm{TC} - \mathrm{HDL} - \mathrm{TG}/5$) adds the input [variances](glossary.md#variance);
HOMA-IR (glucose $\times$ insulin $/22.5$) adds squared CVs.

**A predicted variable used as a predictor** (a generated regressor). If the
outcome depends on $P$ with slope $\beta$ and the second model uses a
prediction $\hat S$ of $P$,

$$\mathbb E[\hat\beta_{\hat S}] \approx \beta\,\frac{\operatorname{Cov}(P, \hat S)}{\operatorname{Var}(\hat S)}. \tag{49.6}$$

where the ratio is below 1 when $\hat S$ carries estimation noise from a
small first-stage sample. The naive SE of $\hat\beta_{\hat S}$ ignores the
first stage; a [bootstrap](glossary.md#bootstrap) that refits both stages does not.

### Decision rules

1. Fit sigmoid curves with the 4PL and report $EC_{50}$ with an interval
   from $\log EC_{50}$; choose doses that cover both plateaus.
2. Compare potencies with one $EC_{50}$ per independent experiment.
3. qPCR: average technical wells, test $\Delta C_t$ across biological
   samples, and use efficiency-corrected ratios when $E$ is far from 1.
4. Propagate input errors into derived variables, and beware formulas used
   outside their range (Friedewald above TG 400 mg/dL).
5. For predicted variables in a second model, expect a [shrunken](glossary.md#shrinkage-and-empirical-bayes) slope and
   bootstrap both stages for the SE.

## Topic 50: Time, rhythms and hidden states

**Module:** `core/50_time_series_and_hidden_states`

### The question

Measurements taken in order (over time, or along a chromosome) are
correlated with their neighbours. How much does that shrink the
information they carry, how do you detect a daily rhythm, and how do you
recover hidden states such as copy-number segments from noisy ordered data?

### Key equations

**[Autocorrelation](glossary.md#autocorrelation)** at lag $k$ of a series $y_1, \dots, y_n$:

$$r_k = \frac{\sum_{t=1}^{n-k} (y_t - \bar y)(y_{t+k} - \bar y)}{\sum_{t=1}^{n} (y_t - \bar y)^2}. \tag{50.1}$$

where $\bar y$ is the series mean. For an AR(1) process
$y_t = \rho y_{t-1} + \varepsilon_t$, the autocorrelation is $\rho^k$.

**Effective sample size** of the mean of an AR(1) series:

$$n_{\text{eff}} = n\,\frac{1 - \rho}{1 + \rho}, \qquad \operatorname{Var}(\bar y) \approx \frac{\sigma_y^2}{n_{\text{eff}}}. \tag{50.2}$$

where $\sigma_y^2$ is the [variance](glossary.md#variance) of a single reading. Ignoring the
[correlation](glossary.md#correlation) understates the SE by the factor $\sqrt{n/n_{\text{eff}}}$.

**Cosinor model** for a rhythm of period $\tau$:

$$y_t = M + \beta_1 \cos\!\left(\frac{2\pi t}{\tau}\right) + \beta_2 \sin\!\left(\frac{2\pi t}{\tau}\right) + \varepsilon_t, \quad A = \sqrt{\beta_1^2 + \beta_2^2}, \quad \phi = \frac{\tau}{2\pi}\operatorname{atan2}(\beta_2, \beta_1). \tag{50.3}$$

where $M$ is the mesor (mean level), $A$ the amplitude and $\phi$ the time
of the peak. The model is linear in $M, \beta_1, \beta_2$; the F test
against $y_t = M + \varepsilon_t$ tests for a rhythm.

**Stationary distribution** of a Markov chain with transition matrix
$\mathbf P$ ($P_{ij}$ = probability of moving from state $i$ to $j$):

$$\boldsymbol\pi^\top \mathbf P = \boldsymbol\pi^\top, \qquad \sum_i \pi_i = 1. \tag{50.4}$$

where $\pi_i$ is the long-run share of time in state $i$: the eigenvector
of $\mathbf P^\top$ with [eigenvalue](glossary.md#eigenvalue-and-singular-value) 1. A state kept with probability
$P_{ii}$ lasts on average $1/(1 - P_{ii})$ steps.

**Viterbi recursion** for a [hidden Markov model](glossary.md#hidden-markov-model) with emission densities
$f(y \mid j)$:

$$V_t(j) = \log f(y_t \mid j) + \max_i \big[V_{t-1}(i) + \log P_{ij}\big]. \tag{50.5}$$

where $V_t(j)$ is the highest log probability of any state path that ends in
state $j$ at position $t$. Storing the maximising $i$ at each step and
tracing back from $\arg\max_j V_n(j)$ gives the single most likely path.
The parameters ($\mathbf P$, emission means and variances) are estimated by
the [EM algorithm](glossary.md#mixture-model-and-em) (Baum-Welch, Topic 51).

### Decision rules

1. Before computing an SE for ordered data, look at the autocorrelation;
   use $n_{\text{eff}}$ or a model with correlated errors.
2. Test rhythms with a cosinor (or harmonic regression), sampling at least
   every 4 hours over at least one full period.
3. Segment ordered noisy data (copy number, chromatin states) with an HMM or
   a changepoint method rather than probe-by-probe calls.

## Topic 51: Mixtures, the EM algorithm, and information

**Module:** `core/51_mixtures_and_information`

### The question

How do you find hidden groups in a variable with several humps (a marker
that is on in some cells and off in others), and how do you measure
uncertainty, the difference between two distributions, and dependence of
any shape?

### Key equations

**[Gaussian](glossary.md#normal-distribution) mixture.**

$$f(y) = \sum_{k=1}^{K} \pi_k\, \phi(y;\, \mu_k, \sigma_k^2), \qquad \sum_k \pi_k = 1. \tag{51.1}$$

where $\pi_k$ is the share of component $k$ and $\phi$ the normal density
with mean $\mu_k$ and [variance](glossary.md#variance) $\sigma_k^2$. The model has $3K - 1$ free
parameters; choose $K$ with [BIC](glossary.md#aic-and-bic) (eq. (48.2)).

**[EM algorithm](glossary.md#mixture-model-and-em).** Alternate

$$\gamma_{ik} = \frac{\pi_k\,\phi(y_i; \mu_k, \sigma_k^2)}{\sum_{l}\pi_l\,\phi(y_i; \mu_l, \sigma_l^2)}, \qquad \pi_k = \frac{\sum_i \gamma_{ik}}{n}, \quad \mu_k = \frac{\sum_i \gamma_{ik} y_i}{\sum_i \gamma_{ik}}, \quad \sigma_k^2 = \frac{\sum_i \gamma_{ik}(y_i - \mu_k)^2}{\sum_i \gamma_{ik}}. \tag{51.2}$$

where $\gamma_{ik}$ (E-step) is the [posterior](glossary.md#prior-and-posterior) probability that observation
$i$ belongs to component $k$, and the M-step updates are weighted by it.
Each iteration does not decrease the log-likelihood; it can converge to a
local maximum, so use several starts. Component labels are arbitrary
(label switching).

**[Entropy](glossary.md#entropy).**

$$H(X) = -\sum_x p(x) \log_2 p(x). \tag{51.3}$$

where $p(x)$ is the probability of outcome $x$, in bits.

**Normalised methylome entropy** over $N$ [CpGs](glossary.md#cpg) with methylation levels
$\beta_j$:

$$H_{\text{methylome}} = \frac{1}{N}\sum_{j=1}^{N} \Big[-\beta_j \log_2 \beta_j - (1 - \beta_j)\log_2(1 - \beta_j)\Big]. \tag{51.4}$$

where each term is 0 for $\beta_j \in \{0, 1\}$ and 1 for $\beta_j = 0.5$.

**[Kullback-Leibler divergence](glossary.md#kullback-leibler-divergence).**

$$D_{\text{KL}}(p \,\|\, q) = \sum_x p(x) \log\frac{p(x)}{q(x)} \ \ge\ 0. \tag{51.5}$$

where $p$ and $q$ are distributions on the same outcomes. It is the expected
log-likelihood ratio under $p$, zero only if $p = q$, and not symmetric.
[Maximum likelihood](glossary.md#likelihood-and-maximum-likelihood) minimises $D_{\text{KL}}$ from the data distribution to
the model.

**[Mutual information](glossary.md#mutual-information).**

$$I(X; Y) = \sum_{x, y} p(x, y) \log_2\frac{p(x, y)}{p(x)\,p(y)} = D_{\text{KL}}\big(p(x, y) \,\|\, p(x)p(y)\big). \tag{51.6}$$

where $p(x, y)$ is the joint and $p(x)$, $p(y)$ the marginal
distributions. $I = 0$ if and only if $X$ and $Y$ are independent. Binned
estimates are [biased](glossary.md#bias) upwards; compare with permuted data.

### Decision rules

1. For a marker with several humps, fit a mixture and report
   responsibilities rather than hard gates; pick $K$ with BIC.
2. Run EM from several starts and sort components by a parameter.
3. Use mutual information (with a [permutation](glossary.md#permutation-test) null) when dependence may be
   non-linear; use [correlation](glossary.md#correlation) when you want the strength of a straight-line
   trend.

## Topic 52: Trees, forests, embeddings and NMF

**Module:** `core/52_trees_embeddings_and_nmf`

### The question

Which prediction tools find [interactions](glossary.md#interaction) and thresholds without being told,
how should they be validated, what can and cannot be read from t-SNE and
UMAP pictures, and how do you split non-negative data into additive parts?

### Key equations

**Gini impurity** of a node with class shares $p_c$:

$$G = 1 - \sum_{c} p_c^2. \tag{52.1}$$

where $G = 0$ for a pure node. A tree chooses, at each node, the split with
the lowest size-weighted impurity of its two children (greedy, one split at
a time).

**Averaging correlated trees.** For $B$ trees, each with prediction [variance](glossary.md#variance)
$\sigma^2$ and pairwise [correlation](glossary.md#correlation) $\rho$,

$$\operatorname{Var}\Big(\frac{1}{B}\sum_{b=1}^{B} T_b\Big) = \rho\,\sigma^2 + \frac{1 - \rho}{B}\,\sigma^2. \tag{52.2}$$

where $T_b$ is tree $b$'s prediction. [Bootstrap](glossary.md#bootstrap) samples and random feature
subsets lower $\rho$; more trees shrink the second term ([random forest](glossary.md#random-forest)).

**Gradient boosting** (squared error):

$$F_m(x) = F_{m-1}(x) + \nu\, h_m(x), \qquad h_m = \arg\min_{h} \sum_i \big(y_i - F_{m-1}(x_i) - h(x_i)\big)^2. \tag{52.3}$$

where $h_m$ is a small tree fitted to the current [residuals](glossary.md#residual) and $\nu$ the
learning rate. The number of rounds is a tuning parameter chosen by
[cross-validation](glossary.md#cross-validation).

**NMF by multiplicative updates** for a non-negative matrix
$\mathbf V \approx \mathbf W\mathbf H$:

$$\mathbf H \leftarrow \mathbf H \odot \frac{\mathbf W^\top\mathbf V}{\mathbf W^\top\mathbf W\mathbf H}, \qquad \mathbf W \leftarrow \mathbf W \odot \frac{\mathbf V\mathbf H^\top}{\mathbf W\mathbf H\mathbf H^\top}. \tag{52.4}$$

where $\odot$ and the division act entry-wise and all entries stay
non-negative. Each update does not increase

$$\|\mathbf V - \mathbf W\mathbf H\|_F^2 = \sum_{i,j}\big(V_{ij} - (\mathbf W\mathbf H)_{ij}\big)^2. \tag{52.5}$$

where $\|\cdot\|_F$ is the Frobenius norm. Rows of $\mathbf H$ are parts
(signatures, cell-type profiles) and $\mathbf W$ their amounts; unlike [PCA](glossary.md#principal-component-analysis)
(Topic 17) the parts are additive. The rank is chosen in advance and the
solution is unique only up to order and scaling.

**[Embeddings](glossary.md#embedding).** t-SNE matches neighbour probabilities (set by the
perplexity) between the data and a 2-D map; UMAP builds a nearest-neighbour
graph (set by the number of neighbours) and lays it out. Both preserve local
neighbourhoods; cluster sizes, distances between clusters and axes are not
interpretable, and results change with the settings and the seed.

### Decision rules

1. Tune tree depth, forest size or boosting rounds by cross-validation, with
   all selection inside the folds (Topic 31).
2. Treat importance scores as model descriptions, not causal or biological
   rankings; correlated features share importance.
3. Use t-SNE and UMAP for looking; quantify on the original data.
4. Use NMF for additive non-negative mixtures (signatures, [deconvolution](glossary.md#deconvolution));
   check the stability of the parts across ranks and starts.

## Topic 53: An epigenome-wide association study, start to finish

**Module:** `bioinformatics/53_ewas_start_to_finish`

### The question

How do you run an epigenome-wide association study ([EWAS](glossary.md#ewas)) from one model per
[CpG](glossary.md#cpg) to replication, [meta-analysis](glossary.md#meta-analysis) and [enrichment](glossary.md#gene-set-and-enrichment), and where does each step
go wrong?

### Key equations

**One model per CpG**, the same design for all $J$ CpGs:

$$M_{ij} = \beta_{0j} + \beta_{1j}\,x_i + \boldsymbol\gamma_j^\top \mathbf c_i + \varepsilon_{ij}, \qquad \hat{\mathbf B} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf M^\top. \tag{53.1}$$

where $M_{ij}$ is the [M-value](glossary.md#beta-value-and-m-value) of CpG $j$ in person $i$, $x_i$ the exposure,
$\mathbf c_i$ the [covariates](glossary.md#covariate) (age, sex, batch, cell-type proportions), and
$\hat{\mathbf B}$ holds all CpGs' coefficients in its columns. Cell mix is a
common [confounder](glossary.md#confounder) when the exposure changes blood composition.

**Genomic inflation.**

$$\lambda = \frac{\operatorname{median}(z_j^2)}{\chi^2_{1,\,0.5}} = \frac{\operatorname{median}(z_j^2)}{0.455}. \tag{53.2}$$

where $z_j$ is the [test statistic](glossary.md#test-statistic) of CpG $j$. $\lambda > 1$ arises from [bias](glossary.md#bias)
(confounding, batch) and also from many true small effects, which are common
in EWAS; dividing $z_j^2$ by $\lambda$ removes both.

**Empirical null.**

$$z^*_j = \frac{z_j - \hat\mu_0}{\hat\sigma_0}, \qquad \hat\mu_0 = \operatorname{median}(z), \quad \hat\sigma_0 = \frac{\mathrm{IQR}(z)}{1.349}. \tag{53.3}$$

where $\hat\mu_0$ and $\hat\sigma_0$ estimate the null distribution from the
centre of the z-values (Efron; `bacon` fits a mixture). No correction can
distinguish widespread true signal from bias; design must remove bias.

**Fixed-effect meta-analysis across cohorts** $k = 1, \dots, K$:

$$\hat\beta_{\text{meta}} = \frac{\sum_k w_k \hat\beta_k}{\sum_k w_k}, \quad w_k = \frac{1}{\mathrm{SE}_k^2}, \quad \mathrm{SE}_{\text{meta}} = \Big(\sum_k w_k\Big)^{-1/2}, \quad Q = \sum_k w_k(\hat\beta_k - \hat\beta_{\text{meta}})^2 \sim \chi^2_{K-1}. \tag{53.4}$$

where $Q$ is Cochran's heterogeneity statistic (Topic 38). Replication is
judged by [FDR](glossary.md#false-discovery-rate) in the replication set plus direction agreement, tested with
the [sign test](glossary.md#sign-test) (eq. (47.2)).

**Matched-background enrichment.**

$$p = \frac{1 + \#\{b : E_b \ge E_{\text{obs}}\}}{1 + B}. \tag{53.5}$$

where $E_{\text{obs}}$ counts hits in an annotation and $E_b$ the same count
for random CpG set $b$ drawn to match the hits on properties that affect
detection (mean methylation, probe density, CpG content), $B$ sets in all.
Region-based tools (GREAT) instead weight by the genomic span of each gene's
regulatory domain.

### Decision rules

1. Adjust for age, sex, batch and estimated cell proportions; check whether
   the exposure changes cell mix.
2. Treat $\lambda > 1$ as a warning, not a correction factor; report results
   with and without any correction.
3. Replicate by FDR and sign, then meta-analyse and inspect heterogeneity.
4. Test enrichment against a matched background, never against all probes
   when detection depends on probe properties.

## Topic 54: Aging clocks and mortality scores

**Module:** `bioinformatics/54_aging_clocks`

### The question

How is an epigenetic aging clock built and validated, how should "age
acceleration" be defined, and how do mortality-trained clocks (PhenoAge,
GrimAge) turn risk into years?

### Key equations

**One-SE rule** for choosing the penalty of a [penalised regression](glossary.md#lasso-and-ridge-regression) by
$K$-fold [cross-validation](glossary.md#cross-validation):

$$\lambda_{1\text{SE}} = \max\big\{\lambda : \overline{\text{CV}}(\lambda) \le \overline{\text{CV}}(\lambda_{\min}) + \text{SE}(\lambda_{\min})\big\}, \qquad \text{SE}(\lambda) = \frac{\operatorname{SD}_k\big(\text{CV}_k(\lambda)\big)}{\sqrt{K}}. \tag{54.1}$$

where $\text{CV}_k(\lambda)$ is the error on fold $k$ and $\lambda_{\min}$
minimises the mean error. It trades a negligible loss of accuracy for a
sparser, more stable model.

**Horvath's age transform.**

$$F(a) = \begin{cases} \log(a + 1) - \log 21, & a \le 20, \\ (a - 20)/21, & a > 20. \end{cases} \tag{54.2}$$

where $a$ is age in years. The clock predicts $F(a)$ and is back-transformed
with $F^{-1}$; the log part reflects faster methylation change in childhood.

**[Age acceleration](glossary.md#age-acceleration).**

$$\text{AA}_{\text{diff}} = \hat a - a, \qquad \text{AMAR} = \hat a / a, \qquad \text{AA}_{\text{res}} = \hat a - (\hat\alpha + \hat\beta a). \tag{54.3}$$

where $\hat a$ is the predicted age and $\hat\alpha + \hat\beta a$ the fitted
regression of $\hat a$ on $a$. Penalised predictions shrink toward the
training mean ($\hat\beta < 1$), so the difference and the ratio are
correlated with age by construction; the [residual](glossary.md#residual) is not.

**Range restriction.** If age is restricted to a band whose SD is a
fraction $u$ of the full SD,

$$r_{\text{restricted}} = \frac{r\,u}{\sqrt{1 - r^2 + r^2 u^2}}. \tag{54.4}$$

where $r$ is the [correlation](glossary.md#correlation) in the full range (bivariate normal
approximation). Compare clocks by error in years, not by $r$ from cohorts of
different spread.

**Gompertz proportional [hazards](glossary.md#hazard-and-hazard-ratio)** and $t$-year risk:

$$h(t \mid \mathbf x) = e^{\mathbf x^\top\boldsymbol\beta} e^{\gamma t}, \qquad P(T \le t \mid \mathbf x) = 1 - \exp\!\Big[-e^{\mathbf x^\top\boldsymbol\beta}\,\frac{e^{\gamma t} - 1}{\gamma}\Big]. \tag{54.5}$$

where $\gamma > 0$ is the rate at which the hazard grows (the Weibull
alternative, $h(t \mid \mathbf x) = e^{\mathbf x^\top\boldsymbol\beta} k t^{k-1}$,
grows as a [power](glossary.md#power) of $t$ instead). The log-likelihood
is $\sum_i [\delta_i(\eta_i + \gamma t_i) - e^{\eta_i}(e^{\gamma t_i} - 1)/\gamma]$
with $\eta_i = \mathbf x_i^\top\boldsymbol\beta$ and $\delta_i$ the event
indicator.

**Phenotypic age.** With $\beta_{\text{age}}$ the age coefficient and
$\bar\eta(a)$ the linear predictor at age $a$ with average biomarkers,

$$\text{PhenoAge} = a + \frac{\eta - \bar\eta(a)}{\beta_{\text{age}}}. \tag{54.6}$$

where $\eta$ is the person's linear predictor. Equal phenotypic age means
equal $t$-year risk.

**Rescaling a score to years** (GrimAge):

$$s_{\text{years}} = \bar a + \frac{\operatorname{SD}(a)}{\operatorname{SD}(s)}\,(s - \bar s). \tag{54.7}$$

where $s$ is the score; a linear change of units only.

**Time-dependent [AUC](glossary.md#auc)** (cumulative cases, dynamic controls):

$$\text{AUC}(t) = P\big(\eta_i > \eta_j \mid T_i \le t,\ \delta_i = 1,\ T_j > t\big). \tag{54.8}$$

where $i$ is a case by time $t$ and $j$ a control still at risk at $t$; with
[censoring](glossary.md#censoring) before $t$, inverse-probability-of-censoring weights are needed.

### Decision rules

1. Train and tune on a training set split by family; report test-set error
   in years, $r$ and the [calibration](glossary.md#calibration) slope.
2. Define age acceleration as the residual on age.
3. Use penalised Cox for marker selection and a parametric (Gompertz) model
   when risk must be converted to years.
4. Report the gain over age alone, not only the AUC or C-index.
5. With related people, use cluster-robust [standard errors](glossary.md#standard-error) (or a frailty
   model).

## Topic 55: Statistics for intervention studies

**Module:** `core/55_intervention_studies`

### The question

When a biomarker (such as an aging clock) is measured before and after an
intervention, which designs and analyses can show a real, meaningful effect,
and how should many biomarkers and many studies be combined?

### Key equations

**ANCOVA for a [randomised](glossary.md#randomisation) pre/post trial.**

$$y_{\text{post}} = \alpha + \beta\, y_{\text{pre}} + \tau\, T + \varepsilon. \tag{55.1}$$

where $T$ is 1 for treated and 0 for control, and $\tau$ the treatment
effect. The change-score analysis fixes $\beta = 1$; with baseline-follow-up
[correlation](glossary.md#correlation) $\rho < 1$ the ANCOVA estimate of $\tau$ has [variance](glossary.md#variance) smaller by
the factor $(1 + \rho)/2$ relative to the change score (equal variances
assumed), and both are unbiased under randomisation. A single-arm pre/post
change confounds the effect with [regression to the mean](glossary.md#regression-to-the-mean) (Topic 37) and time
trends.

**Standardising by a reference cohort.**

$$d_k = \frac{\hat\Delta_k}{\operatorname{SD}_{\text{ref}}(e_k)}. \tag{55.2}$$

where $\hat\Delta_k$ is the estimated effect on biomarker $k$ and $e_k$ its
age-residual in an external reference cohort, so effects on different
biomarkers share one scale.

**[Effective number of tests](glossary.md#effective-number-of-tests)** from the [eigenvalues](glossary.md#eigenvalue-and-singular-value) $\lambda_1, \dots,
\lambda_M$ of the outcomes' correlation matrix (Li and Ji 2005):

$$M_e = \sum_{k=1}^{M}\Big[\mathbb 1(\lambda_k \ge 1) + (\lambda_k - \lfloor\lambda_k\rfloor)\Big], \qquad \alpha_{\text{per test}} = \alpha / M_e. \tag{55.3}$$

where $\mathbb 1(\cdot)$ is 1 if true and $\lfloor\cdot\rfloor$ rounds down.
$1 \le M_e \le M$; nominal $\alpha$ corresponds to $M_e = 1$.

**Random-effects pooling of study effects** (DerSimonian-Laird):

$$\hat\mu = \frac{\sum_s w_s\hat\theta_s}{\sum_s w_s}, \quad w_s = \frac{1}{v_s + \hat\tau^2}, \quad \hat\tau^2 = \max\!\Big(0, \frac{Q - (S - 1)}{\sum_s v_s^{-1} - \sum_s v_s^{-2}/\sum_s v_s^{-1}}\Big). \tag{55.4}$$

where $\hat\theta_s$ and $v_s$ are study $s$'s estimate and its variance, $S$
the number of studies and $Q$ Cochran's statistic (Topic 38). An
equal-weight [t-test](glossary.md#t-test) of the $\hat\theta_s$ ignores their precision.

**Reading an interval against a [minimal clinically important difference](glossary.md#minimal-clinically-important-difference).**

$$\text{benefit shown if } \text{CI}_{\text{upper}} < -\delta; \qquad \text{no meaningful effect if } -\delta < \text{CI}_{\text{lower}} \text{ and } \text{CI}_{\text{upper}} < \delta. \tag{55.5}$$

where $\delta > 0$ is the MCID and negative effects are benefits; the second
case is an equivalence test (Topic 6).

### Decision rules

1. Do not claim an effect from a single-arm pre/post design; randomise a
   control arm enrolled the same way.
2. Analyse randomised pre/post trials by ANCOVA, and compare arms directly.
3. Standardise effects by an external reference SD before comparing
   biomarkers.
4. With many correlated outcomes, test at $\alpha/M_e$ and report $M_e$.
5. Pool studies by random-effects [meta-analysis](glossary.md#meta-analysis) and inspect a funnel plot.
6. Interpret effects against an MCID; without one, a significant change is
   not evidence of benefit.

## Topic 56: Instruments, mediation and heritability

**Module:** `bioinformatics/56_instruments_mediation_heritability`

### The question

How do you check the genetic instruments of a [Mendelian randomisation](glossary.md#instrumental-variable-and-mendelian-randomisation)
analysis, test an indirect (mediated) effect, and estimate [heritability](glossary.md#heritability)
from families?

### Key equations

**[Wald ratio](glossary.md#wald-ratio)** for one instrument $G$, exposure $X$ and outcome $Y$:

$$\hat\theta = \frac{\hat\beta_{GY}}{\hat\beta_{GX}}, \qquad \text{SE}(\hat\theta) \approx \sqrt{\frac{\text{SE}_{GY}^2}{\hat\beta_{GX}^2} + \frac{\hat\beta_{GY}^2\,\text{SE}_{GX}^2}{\hat\beta_{GX}^4}}. \tag{56.1}$$

where $\hat\beta_{GX}$ and $\hat\beta_{GY}$ are the regression slopes of $X$
and $Y$ on $G$ with [standard errors](glossary.md#standard-error) $\text{SE}_{GX}$ and $\text{SE}_{GY}$
(delta method, eq. (5.10)).

**Instrument strength.**

$$F = \frac{\hat\beta_{GX}^2}{\text{SE}_{GX}^2}. \tag{56.2}$$

where $F$ is the first-stage statistic for one instrument. With $F < 10$ the
ratio is unstable and, in one-sample designs, [biased](glossary.md#bias) toward the confounded
observational estimate.

**[Outlier](glossary.md#outlier) screen** (a simple form of GSMR's HEIDI-outlier step) for
instrument $j$ with Wald ratio $r_j$:

$$z_j = \frac{r_j - \hat\theta_{\text{IVW}}}{\text{SE}(r_j)}. \tag{56.3}$$

where $\hat\theta_{\text{IVW}}$ is the inverse-variance weighted estimate;
instruments with large $|z_j|$ (likely pleiotropic) are removed and the
estimate recomputed.

**Steiger direction test.**

$$z_{\text{Steiger}} = \frac{\operatorname{atanh}(r_{GX}) - \operatorname{atanh}(r_{GY})}{\sqrt{1/(n_X - 3) + 1/(n_Y - 3)}}. \tag{56.4}$$

where $r_{GX}$ and $r_{GY}$ are the [correlations](glossary.md#correlation) of the instrument (score)
with $X$ and $Y$ in samples of size $n_X$ and $n_Y$. If $X$ causes $Y$ the
instruments explain more [variance](glossary.md#variance) in $X$, so $z_{\text{Steiger}} > 0$.

**[Sobel test](glossary.md#sobel-test) of an indirect effect** $ab$ (exposure $\to$ [mediator](glossary.md#mediator) with
coefficient $a$, mediator $\to$ outcome given exposure with coefficient
$b$):

$$z = \frac{\hat a\hat b}{\sqrt{\hat b^2\,\text{SE}_a^2 + \hat a^2\,\text{SE}_b^2}}. \tag{56.5}$$

where $\text{SE}_a$ and $\text{SE}_b$ are the coefficients' SEs. The product
is [skewed](glossary.md#skewness), so a percentile [bootstrap](glossary.md#bootstrap) interval for $\hat a\hat b$ is
preferred. Neither establishes the causal order of the three variables.

**Variance components with a kinship matrix.**

$$\mathbf y = \mathbf X\boldsymbol\beta + \mathbf g + \mathbf e, \quad \mathbf g \sim N(\mathbf 0, 2\boldsymbol\Phi\sigma_g^2), \quad \mathbf e \sim N(\mathbf 0, \mathbf I\sigma_e^2), \quad h^2 = \frac{\sigma_g^2}{\sigma_g^2 + \sigma_e^2}. \tag{56.6}$$

where $\boldsymbol\Phi$ is the kinship matrix (0.5 on the diagonal, 0.25 for
parent-child and full siblings) and $h^2$ the narrow-sense heritability,
estimated by (restricted) [maximum likelihood](glossary.md#likelihood-and-maximum-likelihood). Shared family environment,
if not modelled, inflates $h^2$.

### Decision rules

1. Report the first-stage $F$ for every instrument; avoid $F < 10$.
2. Screen for pleiotropic outliers and check direction with the Steiger
   test before interpreting an MR estimate.
3. Test indirect effects with a bootstrap interval; justify the causal order
   from design or timing.
4. Distinguish family-based from SNP-based heritability; model shared
   environment where possible.

## Topic 57: Reading the output of real tools

**Module:** `bioinformatics/57_reading_tool_output`

### The question

What does each column of a DESeq2, limma or PLINK results table mean, and
how does it connect to the [estimators](glossary.md#estimator) built by hand in this course?

### Key equations

**DESeq2's model** for the count $K_{gj}$ of gene $g$ in sample $j$:

$$K_{gj} \sim \text{NB}(\mu_{gj}, \alpha_g), \qquad \log \mu_{gj} = \log s_j + \mathbf x_j^\top\boldsymbol\beta_g. \tag{57.1}$$

where $s_j$ is the median-of-ratios [size factor](glossary.md#size-factor) (eq. (20.2)), $\alpha_g$ the
[dispersion](glossary.md#dispersion) [shrunk](glossary.md#shrinkage-and-empirical-bayes) toward a fitted trend, and $\boldsymbol\beta_g$ fitted by
IRLS (eqs. (13.3)-(13.5)).

**DESeq2's results columns** for a coefficient $\beta_{g1}$:

$$\texttt{log2FoldChange} = \frac{\hat\beta_{g1}}{\log 2}, \quad \texttt{lfcSE} = \frac{\text{SE}(\hat\beta_{g1})}{\log 2}, \quad \texttt{stat} = \frac{\hat\beta_{g1}}{\text{SE}(\hat\beta_{g1})}, \quad \texttt{pvalue} = 2\,\Phi(-|\texttt{stat}|). \tag{57.2}$$

where $\Phi$ is the [standard normal](glossary.md#standard-normal-and-z-score) CDF; `baseMean` is the mean of
$K_{gj}/s_j$, and `padj` is the [Benjamini-Hochberg](glossary.md#benjamini-hochberg) adjustment (eq. (8.7))
after [independent filtering](glossary.md#weighted-bh-and-independent-filtering) on `baseMean`. `NA` [p-values](glossary.md#p-value) mark Cook's-distance
[outliers](glossary.md#outlier); `NA` `padj` marks filtered genes.

**limma's moderated t** for coefficient $\beta_g$ with unscaled [variance](glossary.md#variance)
$c_g$:

$$\tilde s_g^2 = \frac{d_0 s_0^2 + d_g s_g^2}{d_0 + d_g}, \qquad \tilde t_g = \frac{\hat\beta_g}{\tilde s_g\sqrt{c_g}} \sim t_{d_0 + d_g}. \tag{57.3}$$

where $s_g^2$ is the [residual](glossary.md#residual) variance on $d_g$ [degrees of freedom](glossary.md#degrees-of-freedom) and
$d_0$, $s_0^2$ the prior degrees of freedom and variance estimated by
moments of $\log s_g^2$ (Smyth 2004). `logFC` is $\hat\beta_g$, `AveExpr`
the mean log2 expression, `B` the log [posterior](glossary.md#prior-and-posterior) odds of differential
expression.

**PLINK's additive test** for variant [allele](glossary.md#allele) count $G_i \in \{0, 1, 2\}$:

$$\operatorname{logit} P(Y_i = 1) = \beta_0 + \beta_1 G_i + \boldsymbol\gamma^\top\mathbf c_i, \qquad \texttt{OR} = e^{\hat\beta_1}, \quad \texttt{STAT} = \hat\beta_1/\text{SE}(\hat\beta_1). \tag{57.4}$$

where $G_i$ counts copies of allele A1 and $\mathbf c_i$ are [covariates](glossary.md#covariate);
`--linear` reports `BETA` $= \hat\beta_1$ for a quantitative trait.

### Decision rules

1. Map every column of a results table to its model quantity before
   interpreting it.
2. Treat `NA` values as deliberate filters, and report how many there are.
3. Check the reference level (DESeq2) and the effect allele (PLINK) before
   reading signs or comparing studies.
4. Compare [GWAS](glossary.md#gwas) p-values with $5 \times 10^{-8}$, omics p-values after
   multiple-testing adjustment.

# Appendix A: Distribution reference sheet

| Distribution | Support | PMF / PDF | Mean | [Variance](glossary.md#variance) | Bioinformatics use |
|---|---|---|---|---|---|
| [Bernoulli](glossary.md#bernoulli-distribution)$(\pi)$ | $\{0,1\}$ | $\pi^y(1-\pi)^{1-y}$ | $\pi$ | $\pi(1-\pi)$ | Mutation present/absent |
| [Binomial](glossary.md#binomial-distribution)$(N,\pi)$ | $\{0..N\}$ | $\binom{N}{y}\pi^y(1-\pi)^{N-y}$ | $N\pi$ | $N\pi(1-\pi)$ | [Allele](glossary.md#allele) counts, methylated reads |
| [Beta-binomial](glossary.md#beta-binomial-distribution) | $\{0..N\}$ | see (23.2) | $N\pi$ | $N\pi(1-\pi)[1+(N-1)\rho]$ | [Overdispersed](glossary.md#overdispersion) bisulfite counts |
| [Poisson](glossary.md#poisson-distribution)$(\lambda)$ | $\{0,1,..\}$ | $\lambda^ye^{-\lambda}/y!$ | $\lambda$ | $\lambda$ | Technical read counts |
| Neg. binomial$(\mu,\phi)$ | $\{0,1,..\}$ | (4.8) | $\mu$ | $\mu+\phi\mu^2$ | RNA-seq, [scRNA-seq](glossary.md#single-cell-data), cluster counts |
| [Multinomial](glossary.md#multinomial-distribution)$(N,\mathbf{p})$ | simplex counts | $N!\prod p_d^{y_d}/y_d!$ | $Np_d$ | $Np_d(1-p_d)$ | Microbiome, cell-type counts |
| Dirichlet-multinomial | simplex counts | - | $Np_d$ | overdispersed | Microbiome with variability |
| Normal$(\mu,\sigma^2)$ | $\mathbb{R}$ | $\frac{1}{\sigma\sqrt{2\pi}}e^{-(y-\mu)^2/2\sigma^2}$ | $\mu$ | $\sigma^2$ | Log intensities, [M-values](glossary.md#beta-value-and-m-value) |
| [Log-normal](glossary.md#log-normal-distribution) | $(0,\infty)$ | - | $e^{\mu+\sigma^2/2}$ | $(e^{\sigma^2}-1)e^{2\mu+\sigma^2}$ | Raw intensities, concentrations |
| Beta$(a,b)$ | $(0,1)$ | $\frac{y^{a-1}(1-y)^{b-1}}{B(a,b)}$ | $\frac{a}{a+b}$ | $\frac{ab}{(a+b)^2(a+b+1)}$ | Methylation beta values |
| Gamma$(k,\vartheta)$ | $(0,\infty)$ | - | $k\vartheta$ | $k\vartheta^2$ | Positive continuous, [NB](glossary.md#negative-binomial-distribution) mixing |
| Exponential$(\lambda)$ | $(0,\infty)$ | $\lambda e^{-\lambda y}$ | $1/\lambda$ | $1/\lambda^2$ | Constant-hazard survival |
| Weibull$(k,\lambda)$ | $(0,\infty)$ | - | $\lambda\Gamma(1+1/k)$ | - | Parametric survival |
| $\chi^2_\nu$ | $(0,\infty)$ | - | $\nu$ | $2\nu$ | LRT, variance tests |
| $t_\nu$ | $\mathbb{R}$ | - | $0\ (\nu>1)$ | $\frac{\nu}{\nu-2}\ (\nu>2)$ | Small-sample inference |
| $F_{d_1,d_2}$ | $(0,\infty)$ | - | $\frac{d_2}{d_2-2}$ | - | [ANOVA](glossary.md#anova), QL tests |

# Appendix B: Identities worth memorising

$$\operatorname{Var}(X) = \mathbb{E}[X^2] - \big(\mathbb{E}[X]\big)^2 \tag{B.1}$$

$$\operatorname{Var}(Y) = \mathbb{E}\big[\operatorname{Var}(Y\mid Z)\big] + \operatorname{Var}\big(\mathbb{E}[Y\mid Z]\big) \tag{B.2}$$

$$\operatorname{Var}(\bar{Y}) = \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}
\quad\text{(the pseudoreplication equation)} \tag{B.3}$$

$$\mathrm{DE} = 1+(m-1)\rho \quad\text{- clustering, and inter-gene correlation, inflate variance identically} \tag{B.4}$$

$$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y},
\qquad \operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1} \tag{B.5}$$

$$t^2 = F \ \text{(2 groups)}, \qquad
\text{t-test} = \text{ANOVA} = \text{linear model} \tag{B.6}$$

$$\mathrm{AUC} = \Pr(X_{\text{case}} > X_{\text{control}}) = \frac{U}{n_1n_2}
\quad\text{(Mann-Whitney = ROC)} \tag{B.7}$$

$$\mathbb{E}[\text{posterior mean}] = \lambda\,(\text{data}) + (1-\lambda)(\text{prior}),
\quad \lambda = \frac{\tau^2}{\tau^2+\sigma^2}
\quad\text{(shrinkage = BLUP = empirical Bayes)} \tag{B.8}$$

$$\text{MSE} = \text{bias}^2 + \text{variance}
\quad\text{(why shrinkage helps)} \tag{B.9}$$

$$S(t) = e^{-H(t)}, \qquad h(t) = -\frac{d}{dt}\log S(t) \tag{B.10}$$

$$\text{Bonferroni} \prec \text{Holm} \prec \text{BH}
\quad\text{(increasing power, decreasing strictness of guarantee)} \tag{B.11}$$

$$n \approx \frac{16}{d^2} \ \text{per group}
\quad(\alpha=0.05,\ \text{power}=0.8) \tag{B.12}$$

# Appendix C: Symbol-to-code dictionary

| Maths | R | Python |
|---|---|---|
| $\bar{y}$, $s^2$ | `mean(y)`, `var(y)` | `y.mean()`, `y.var(ddof=1)` |
| $\Phi(z)$, $\Phi^{-1}(q)$ | `pnorm(z)`, `qnorm(q)` | `scipy.stats.norm.cdf/ppf` |
| $t_{1-\alpha/2,\nu}$ | `qt(1-a/2, nu)` | `scipy.stats.t.ppf(1-a/2, nu)` |
| Eq. (7.3) Welch | `t.test(x, y)` | `scipy.stats.ttest_ind(x, y, equal_var=False)` |
| Eq. (7.6) [Mann-Whitney](glossary.md#mann-whitney-test) | `wilcox.test(x, y)` | `scipy.stats.mannwhitneyu(x, y)` |
| Eq. (8.5) [BH](glossary.md#benjamini-hochberg) | `p.adjust(p, "BH")` | `statsmodels.stats.multitest.multipletests(p,method="fdr_bh")` |
| Eq. (8.4) Holm | `p.adjust(p, "holm")` | `...method="holm"` |
| Eq. (11.2) OLS | `lm(y ~ x)` | `statsmodels.formula.api.ols("y ~ x", d).fit()` |
| Eq. (11.6) partial F | `anova(fit0, fit1)` | `fit1.compare_f_test(fit0)` |
| Eq. (11.11) Cook's D | `cooks.distance(fit)` | `fit.get_influence().cooks_distance` |
| Eq. (5.14) robust SE | `sandwich::vcovHC(fit,"HC3")` | `fit.get_robustcov_results("HC3")` |
| Eq. (13.6) logistic | `glm(y~x, family=binomial)` | `smf.logit("y ~ x", d).fit()` |
| Eq. (13.8) [Poisson](glossary.md#poisson-distribution) + [offset](glossary.md#offset) | `glm(y~x+offset(log(t)), family=poisson)` | `smf.glm(..., offset=np.log(t), family=Poisson())` |
| [NB](glossary.md#negative-binomial-distribution) [GLM](glossary.md#generalised-linear-model) | `MASS::glm.nb(y ~ x)` | `smf.glm(..., family=NegativeBinomial(alpha=phi))` |
| Eq. (14.1) LMM | `nlme::lme(y~x, random=~1\|id)` / `lme4::lmer(y~x+(1\|id))` | `smf.mixedlm("y ~ x", d, groups=d.id).fit()` |
| Eq. (12.3) [contrasts](glossary.md#contrast) | `emmeans::contrast(...)` | `fit.t_test(contrast_matrix)` |
| Eq. (17.2) [PCA](glossary.md#principal-component-analysis) | `prcomp(X, center=TRUE)` | `sklearn.decomposition.PCA()` |
| Eq. (16.6) [SVD](glossary.md#eigenvalue-and-singular-value) | `svd(X)` | `numpy.linalg.svd(X)` |
| Eq. (18.10) [k-means](glossary.md#k-means-and-silhouette) | `kmeans(X, k, nstart=25)` | `sklearn.cluster.KMeans(n_init=25)` |
| Eq. (18.11) silhouette | `cluster::silhouette(cl, d)` | `sklearn.metrics.silhouette_score` |
| Eq. (28.6) [Kaplan-Meier](glossary.md#kaplan-meier-curve) | `survival::survfit(Surv(t,e)~g)` | `lifelines.KaplanMeierFitter` |
| Eq. (28.10) Cox | `survival::coxph(Surv(t,e)~x)` | `lifelines.CoxPHFitter` |
| Eq. (28.11) PH check | `cox.zph(fit)` | `fit.check_assumptions(df)` |
| Eq. (31.5) ridge / [lasso](glossary.md#lasso-and-ridge-regression) | `glmnet::glmnet(x,y,alpha=0/1)` | `sklearn.linear_model.Ridge/Lasso` |
| Eq. (31.8) [AUC](glossary.md#auc) | `pROC::roc(y, s)$auc` | `sklearn.metrics.roc_auc_score` |
| Eq. (29.1) [hypergeometric](glossary.md#hypergeometric-distribution) | `phyper(k-1,K,N-K,n,lower=FALSE)` | `scipy.stats.hypergeom.sf(k-1,N,K,n)` |
| Eq. (4.12) [permutation](glossary.md#permutation-test) | manual / `coin::` | manual with `numpy.random.Generator` |
| [Bootstrap](glossary.md#bootstrap) (5.12) | `boot::boot`, `boot.ci` | `scipy.stats.bootstrap` |
| Seeding | `set.seed(1); RNGkind("L'Ecuyer-CMRG")` | `rng = np.random.default_rng(1)` |

# References

[^se1]: Bioconductor. *SummarizedExperiment: coordinating experimental assays, samples, and regions of interest.* https://bioconductor.org/packages/SummarizedExperiment
[^se2]: Bioconductor. *MultiAssayExperiment quick-start guide.* https://bioconductor.org/packages/MultiAssayExperiment
[^asa1]: Wasserstein RL, Lazar NA (2016). The ASA statement on p-values: context, process, and purpose. *The American Statistician* 70(2):129-133.
[^asa2]: Wasserstein RL, Schirm AL, Lazar NA (2019). Moving to a world beyond "p < 0.05". *The American Statistician* 73(sup1):1-19.
[^asa3]: Benjamini Y, et al. (2021). ASA President's Task Force statement on statistical significance and replicability. *Annals of Applied Statistics*.
[^asa4]: Greenland S, et al. (2016). Statistical tests, p-values, confidence intervals, and power: a guide to misinterpretations. *European Journal of Epidemiology* 31:337-350.
[^sc1]: Crowell HL, et al. (2020). muscat detects subpopulation-specific state transitions from multi-sample multi-condition scRNA-seq data. *Nature Communications* 11:6077.
[^sc2]: Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692.
[^sc3]: Bioconductor. *Differential state analysis with muscat.* https://bioconductor.org/packages/muscat
[^sc4]: Junttila S, Smolander J, Elo LL (2022). Benchmarking methods for detecting differential states between conditions from multi-subject single-cell RNA-seq data. *Briefings in Bioinformatics* 23(5):bbac286.
[^rna1]: Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550.
[^rna2]: Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 15:R29.
[^rna3]: Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK (2025). edgeR v4: powerful differential analysis of sequencing data with expanded functionality. *Nucleic Acids Research* 53:gkaf018.
[^pca1]: Lever J, Krzywinski M, Altman N (2017). Principal component analysis. *Nature Methods* 14:641-642.
[^pca2]: Ma S, Dai Y (2011). Principal component analysis based methods in bioinformatics studies. *Briefings in Bioinformatics* 12(6):714-722.
[^batch1]: Zhou X, et al. (2024). Assessing and mitigating batch effects in large-scale omics studies. *Genome Biology* 25:254.
[^md1]: CRAN Task View: Missing Data. https://cran.r-project.org/view=MissingData
[^cyt1]: Weber LM, et al. (2019). diffcyt: differential discovery in high-dimensional cytometry via high-resolution clustering. *Communications Biology* 2:183.
[^cyt2]: Nowicka M, et al. (2019). CyTOF workflow: differential discovery in high-throughput high-dimensional cytometry datasets. *F1000Research* 6:748.
[^meth1]: Phipson B, Maksimovic J, Oshlack A (2016). missMethyl: an R package for analyzing data from Illumina's HumanMethylation450 platform. *Bioinformatics* 32(2):286-288.
[^meth2]: Maksimovic J, Phipson B, Oshlack A (2017). A cross-package Bioconductor workflow for analysing methylation array data. *F1000Research* 5:1281.
[^ihw]: Ignatiadis N, Klaus B, Zaugg JB, Huber W (2016). Data-driven hypothesis weighting increases detection power in genome-scale multiple testing. *Nature Methods* 13:577-580.
[^ebh]: Wang R, Ramdas A (2022). False discovery rate control with e-values. *Journal of the Royal Statistical Society B* 84(3):822-852.
[^knock]: Barber RF, Candes EJ (2015). Controlling the false discovery rate via knockoffs. *Annals of Statistics* 43(5):2055-2085. Ren Z, Barber RF (2024). Derandomised knockoffs. *JRSS B* 86(1):122-154.
[^ademp]: Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38(11):2074-2102.
[^scpower]: Schmid KT, et al. (2021). scPower accelerates and optimizes the design of multi-sample single cell transcriptomic studies. *Nature Communications* 12:6625.
[^mm1]: Du P, Zhang X, Huang CC, Jafari N, Kibbe WA, Hou L, Lin SM (2010). Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics* 11:587.
[^gwas1]: Uffelmann E, et al. (2021). Genome-wide association studies. *Nature Reviews Methods Primers* 1:59.
[^prot1]: Zhang X, et al. (2018). Proteome-wide identification of ubiquitin interactions using UbIA-MS (DEP). *Nature Protocols* 13:530-550.
[^prot2]: Choi M, et al. (2014). MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments. *Bioinformatics* 30(17):2524-2526.
[^mb1]: Lin H, Peddada SD (2020). Analysis of compositions of microbiomes with bias correction. *Nature Communications* 11:3514.
[^mb2]: Lin H, Peddada SD (2024). Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures (ANCOM-BC2). *Nature Methods* 21:83-91.
[^spa1]: Bioconductor. *Orchestrating Spatial Transcriptomics Analysis (OSTA)*, differential colocalization. https://bioconductor.org/books/release/OSTA/
[^surv1]: Therneau TM, Grambsch PM (2000). *Modeling Survival Data: Extending the Cox Model.* Springer.
[^gsea1]: Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* 40(17):e133.
[^gsea2]: Subramanian A, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS* 102(43):15545-15550.

### Further standard references

- Efron B, Hastie T (2016). *Computer Age Statistical Inference.* Cambridge.
- Gelman A, et al. (2013). *Bayesian Data Analysis*, 3rd ed. CRC.
- Hastie T, Tibshirani R, Friedman J (2009). *The Elements of Statistical Learning*, 2nd ed. Springer.
- Hernán MA, Robins JM (2020). *Causal Inference: What If.* CRC.
- Harrell FE (2015). *Regression Modeling Strategies*, 2nd ed. Springer.
- Holmes S, Huber W (2018). *Modern Statistics for Modern Biology.* Cambridge.
- Amezquita RA, et al. (2020). Orchestrating single-cell analysis with Bioconductor. *Nature Methods* 17:137-145.
- van Buuren S (2018). *Flexible Imputation of Missing Data*, 2nd ed. CRC.
- Aitchison J (1986). *The Statistical Analysis of Compositional Data.* Chapman & Hall.
