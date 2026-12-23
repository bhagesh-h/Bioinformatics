# Module map

Every topic below is implemented by a runnable module in both languages, and
**a module's number is its topic number**. Topic 24 is
`bioinformatics/24_gwas_association`; Topic 36 is
`core/36_modern_multiple_testing`. Prefix with `statsPy/` and `.py`, or with
`statsR/` and `.R`, and you have the file.

That is the whole cross-reference scheme: no lookup table is needed to get
from a topic page to the code, or back. Each topic page names its notebooks
at the top, and each module states its topic and equation range in its
header, so either one tells you where the other is.

There are exactly three exceptions:

| Exception | Why |
|---|---|
| `28a` and `28b` | Topic 28 is long enough to need two modules: `core/28a_survival_and_longitudinal` builds the machinery, `bioinformatics/28b_survival_biomarkers` applies it to molecular data. |
| `34` covers Topics 34 and 35 | Diagnostics and reproducible workflows are taught as one module, because the second is what you do with the first. |
| `00` | Setup and house rules. It has no topic of its own; it leans on Topic 35. |

The order to read them in is on the [reading order](reading-order.md) page.

## Part 0: start here if you are new to statistics

Part 0 (the topic pages starting "0.") has no prerequisites and assumes no
mathematics. These modules are its runnable companions.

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

## Topic to module

<!-- BEGIN crossref:concordance -->
| Topic | Title | Module (add `statsPy/`+`.py` or `statsR/`+`.R`) |
|---|---|---|
| 1 | [Statistical thinking for biological experiments](../topics/topic-1-statistical-thinking-for-biological-experiments.md) | `core/01_study_design_and_estimands` |
| 2 | [Data structures and measurement scales](../topics/topic-2-data-structures-and-measurement-scales.md) | `core/02_data_structures_and_scales` |
| 3 | [Exploratory data analysis](../topics/topic-3-exploratory-data-analysis.md) | `core/03_exploratory_data_analysis` |
| 4 | [Probability models and sampling distributions](../topics/topic-4-probability-models-and-sampling-distributions.md) | `core/04_probability_and_sampling` |
| 5 | [Estimation, effect sizes, and confidence intervals](../topics/topic-5-estimation-effect-sizes-and-confidence-intervals.md) | `core/05_estimation_and_intervals` |
| 6 | [Hypothesis tests and p-values](../topics/topic-6-hypothesis-tests-and-p-values.md) | `core/06_hypothesis_tests_and_pvalues` |
| 7 | [t-tests, rank tests, and permutation tests](../topics/topic-7-t-tests-rank-tests-and-permutation-tests.md) | `core/07_ttests_ranks_permutation` |
| 8 | [Multiple testing and selective inference](../topics/topic-8-multiple-testing-and-selective-inference.md) | `core/08_multiple_testing` |
| 9 | [Power, sample size, and design optimisation](../topics/topic-9-power-sample-size-and-design-optimisation.md) | `core/09_power_and_sample_size` |
| 10 | [Correlation and dependence](../topics/topic-10-correlation-and-dependence.md) | `core/10_correlation_and_dependence` |
| 11 | [Linear regression as the core framework](../topics/topic-11-linear-regression-as-the-core-framework.md) | `core/11_linear_models` |
| 12 | [ANOVA, factorial designs, and contrasts](../topics/topic-12-anova-factorial-designs-and-contrasts.md) | `core/12_anova_and_contrasts` |
| 13 | [Generalised linear models](../topics/topic-13-generalised-linear-models.md) | `core/13_generalized_linear_models` |
| 14 | [Mixed, multilevel, and repeated-measures models](../topics/topic-14-mixed-multilevel-and-repeated-measures-models.md) | `core/14_mixed_models` |
| 15 | [Missing data, censoring, and measurement limits](../topics/topic-15-missing-data-censoring-and-measurement-limits.md) | `core/15_missing_data_and_censoring` |
| 16 | [Matrix algebra for high-dimensional biology](../topics/topic-16-matrix-algebra-for-high-dimensional-biology.md) | `core/16_matrix_algebra` |
| 17 | [Principal component analysis](../topics/topic-17-principal-component-analysis.md) | `core/17_pca` |
| 18 | [Distances, clustering, and embeddings](../topics/topic-18-distances-clustering-and-embeddings.md) | `core/18_distances_and_clustering` |
| 19 | [Batch effects and unwanted variation](../topics/topic-19-batch-effects-and-unwanted-variation.md) | `core/19_batch_effects` |
| 20 | [Bulk RNA-seq differential expression](../topics/topic-20-bulk-rna-seq-differential-expression.md) | `bioinformatics/20_bulk_rnaseq_differential_expression` |
| 21 | [Single-cell RNA-seq: replicated inference](../topics/topic-21-single-cell-rna-seq-replicated-inference.md) | `bioinformatics/21_single_cell_pseudobulk` |
| 22 | [Flow, mass, and imaging cytometry](../topics/topic-22-flow-mass-and-imaging-cytometry.md) | `bioinformatics/22_cytometry_differential_abundance` |
| 23 | [DNA methylation and epigenomics](../topics/topic-23-dna-methylation-and-epigenomics.md) | `bioinformatics/23_methylation_epigenomics` |
| 24 | [Genotypes, GWAS, and statistical genetics](../topics/topic-24-genotypes-gwas-and-statistical-genetics.md) | `bioinformatics/24_gwas_association` |
| 25 | [Proteomics and metabolomics](../topics/topic-25-proteomics-and-metabolomics.md) | `bioinformatics/25_proteomics_missing_values` |
| 26 | [Microbiome and compositional data](../topics/topic-26-microbiome-and-compositional-data.md) | `bioinformatics/26_microbiome_compositional` |
| 27 | [Spatial transcriptomics and spatial omics](../topics/topic-27-spatial-transcriptomics-and-spatial-omics.md) | `bioinformatics/27_spatial_omics` |
| 28 | [Time-course, longitudinal, and survival data](../topics/topic-28-time-course-longitudinal-and-survival-data.md) | `core/28a_survival_and_longitudinal`<br>`bioinformatics/28b_survival_biomarkers` |
| 29 | [Functional enrichment and pathway statistics](../topics/topic-29-functional-enrichment-and-pathway-statistics.md) | `bioinformatics/29_gene_set_enrichment` |
| 30 | [Networks and multivariate integration](../topics/topic-30-networks-and-multivariate-integration.md) | `bioinformatics/30_networks_and_multiomics` |
| 31 | [Statistical learning and biomarker prediction](../topics/topic-31-statistical-learning-and-biomarker-prediction.md) | `core/31_prediction_and_validation` |
| 32 | [Causal inference for observational bioinformatics](../topics/topic-32-causal-inference-for-observational-bioinformatics.md) | `core/32_causal_inference` |
| 33 | [Bayesian reasoning and hierarchical shrinkage](../topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md) | `core/33_bayesian_and_shrinkage` |
| 34 | [Model diagnostics and sensitivity analysis](../topics/topic-34-model-diagnostics-and-sensitivity-analysis.md) | `core/34_diagnostics_and_reproducibility` |
| 35 | [Reproducible statistical workflows](../topics/topic-35-reproducible-statistical-workflows.md) | `core/00_setup_and_environment`<br>`core/34_diagnostics_and_reproducibility` |
| 36 | [Multiple testing beyond Benjamini-Hochberg](../topics/topic-36-multiple-testing-beyond-benjamini-hochberg.md) | `core/36_modern_multiple_testing` |
| 37 | [Measurement error, attenuation, and regression to the mean](../topics/topic-37-measurement-error-attenuation-and-regression-to-the-mean.md) | `core/37_measurement_error_and_regression` |
| 38 | [Meta-analysis and evidence synthesis](../topics/topic-38-meta-analysis-and-evidence-synthesis.md) | `core/38_meta_analysis` |
| 39 | [Conformal prediction and distribution-free uncertainty](../topics/topic-39-conformal-prediction-and-distribution-free-uncertainty.md) | `core/39_conformal_prediction` |
| 40 | [Designing a simulation study](../topics/topic-40-designing-a-simulation-study.md) | `core/40_simulation_and_benchmarking` |
| 41 | [Trajectory inference and pseudotime](../topics/topic-41-trajectory-inference-and-pseudotime.md) | `bioinformatics/41_trajectory_and_pseudotime` |
| 42 | [Deconvolution, integration, and zero-inflation](../topics/topic-42-deconvolution-integration-and-zero-inflation.md) | `bioinformatics/42_deconvolution_and_integration` |
| 43 | [Fine-mapping, colocalisation, and heritability](../topics/topic-43-fine-mapping-colocalisation-and-heritability.md) | `bioinformatics/43_advanced_statistical_genetics` |
| 44 | [Power and design for omics experiments](../topics/topic-44-power-and-design-for-omics-experiments.md) | `bioinformatics/44_power_and_design_for_omics` |
| 45 | [Longitudinal and time-varying causal inference](../topics/topic-45-longitudinal-and-time-varying-causal-inference.md) | `bioinformatics/45_longitudinal_causal` |
| 46 | [Model interpretation and pretrained models](../topics/topic-46-model-interpretation-and-pretrained-models.md) | `bioinformatics/46_interpretation_and_foundation_models` |
| 47 | [Paired, ordered and many-group tests](../topics/topic-47-paired-ordered-and-many-group-tests.md) | `core/47_paired_and_categorical_tests` |
| 48 | [Choosing a model, and ordered outcomes](../topics/topic-48-choosing-a-model-and-ordered-outcomes.md) | `core/48_model_selection_and_ordinal` |
| 49 | [Curves, qPCR and derived quantities](../topics/topic-49-curves-qpcr-and-derived-quantities.md) | `core/49_dose_response_and_qpcr` |
| 50 | [Time, rhythms and hidden states](../topics/topic-50-time-rhythms-and-hidden-states.md) | `core/50_time_series_and_hidden_states` |
| 51 | [Mixtures, the EM algorithm, and information](../topics/topic-51-mixtures-the-em-algorithm-and-information.md) | `core/51_mixtures_and_information` |
| 52 | [Trees, forests, embeddings and NMF](../topics/topic-52-trees-forests-embeddings-and-nmf.md) | `core/52_trees_embeddings_and_nmf` |
| 53 | [An epigenome-wide association study, start to finish](../topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md) | `bioinformatics/53_ewas_start_to_finish` |
| 54 | [Aging clocks and mortality scores](../topics/topic-54-aging-clocks-and-mortality-scores.md) | `bioinformatics/54_aging_clocks` |
| 55 | [Statistics for intervention studies](../topics/topic-55-statistics-for-intervention-studies.md) | `core/55_intervention_studies` |
| 56 | [Instruments, mediation and heritability](../topics/topic-56-instruments-mediation-and-heritability.md) | `bioinformatics/56_instruments_mediation_heritability` |
| 57 | [Reading the output of real tools](../topics/topic-57-reading-the-output-of-real-tools.md) | `bioinformatics/57_reading_tool_output` |
| 58 | [Peaks: CUT&RUN, CUT&Tag and ChIP-seq](../topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md) | `bioinformatics/58_peaks_and_binding` |
| 59 | [Where clock signal comes from, and clocks measured over time](../topics/topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md) | `bioinformatics/59_clock_signal_and_change` |
| 60 | [From reads to species: OTUs and ASVs](../topics/topic-60-from-reads-to-species-otus-and-asvs.md) | `bioinformatics/60_reads_to_species` |
| 61 | [Shotgun metagenomics](../topics/topic-61-shotgun-metagenomics.md) | `bioinformatics/61_shotgun_metagenomics` |
<!-- END crossref:concordance -->

## Case studies

Each case study combines several topics into one realistic analysis, worked
step by step.

<!-- BEGIN crossref:case-studies -->
| # | Case study | Topics combined |
|---|---|---|
| `C1` | `C1_design_audit` | 1, 7, 9, 14, 19 |
| `C2` | `C2_rnaseq_end_to_end` | 8, 17, 19, 20 |
| `C3` | `C3_prediction_audit` | 18, 21, 31 |
| `C4` | `C4_causal_question` | 11, 15, 32, 34 |
| `C5` | `C5_messy_real_data` | 2, 3, 13, 15, 31, 50 |
<!-- END crossref:case-studies -->

See [running a module](running-a-module-as-a-script.md) for how to run these. The tables above are generated by
`tools/build_crossref.py`; edit that, not them.

## The parts of the maths

The topics are grouped into parts.

### Part 0: Starting from zero

> **Read this part if you have never studied statistics.** It assumes no
> mathematics beyond arithmetic. Every symbol is defined the first time it
> appears, and every idea is introduced in plain English before any notation.
> If you already know what a standard error is, skip to
> Part I.
>
> The runnable companions are `statsPy/foundations/` and `statsR/foundations/`
> (modules `F1`-`F6`). Read a section here, then run the matching notebook and
> watch the idea happen to actual numbers.

### Part I: Foundations

### Part II: Inference

### Part III: Association and models

### Part IV: Multivariate statistics

### Part V: Modality-specific statistics

### Part VI: Gene sets and systems-level inference

### Part VII: Prediction and causal reasoning

### Part VIII: Reliability and reproducibility

### Part IX: Modern methods and extensions

> These eleven topics were added after the first pass. Each one either corrects
> a lesson earlier in this course or covers a method that a working
> bioinformatician now meets routinely. They assume Parts I to VIII.

### Part X: Methods every lab meets

> These topics fill gaps found by a review of the course against what bench
> scientists and omics papers use every day: tests for paired and ordered
> data, model choice, curves and qPCR, time and hidden states, mixtures and
> information, trees and embeddings, and the full workflows behind
> epigenome-wide studies, aging clocks and intervention trials. Each topic
> assumes the topics it names.

