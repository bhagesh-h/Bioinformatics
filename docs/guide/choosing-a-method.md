# Choosing a method

## Worked scenarios

Each line is a situation you will meet, with the choice and the reason.
Cover the right-hand columns and decide first, then compare. The numbers
are notebook numbers.

| Situation | Method | Why (notebook) |
|---|---|---|
| Skewed marker, same 12 patients before and after | Wilcoxon signed-rank | Paired and skewed (47) |
| Test result yes/no, same patients before and after | McNemar | Paired yes/no; only discordant pairs count (47) |
| Four conditions on each of 8 donors | Friedman, or a mixed model | Donors are blocks (47, 14) |
| Four ordered plaque grades as the outcome | Proportional-odds model | Uses the order; do not bin and pairwise test (48) |
| RNA-seq counts, two groups, 6 vs 6 | NB GLM with shrunken dispersions (DESeq2) | Overdispersed counts, few samples (13, 20, 57) |
| 20,000 tests | Benjamini-Hochberg FDR | Many questions (08) |
| 20 correlated clocks | Bonferroni at $\alpha/M_e$ | Effective number of tests (55) |
| Cells from 3 donors per group | Pseudobulk per donor | The donor is the unit (21) |
| Pre/post trial with a control arm | ANCOVA on baseline | More power than change scores (55) |
| Pre/post with no control arm | No causal claim | Regression to the mean (37, 55) |
| Effect in men $p = 0.01$, women $p = 0.2$ | Test the interaction | The difference must be tested directly (12) |
| Sigmoid dose-response | 4PL curve, compare $\log EC_{50}$ across runs | Nonlinear model; experiments are the unit (49) |
| Daily measurements over weeks | Check autocorrelation; cosinor for rhythms | Neighbours are alike (50) |
| Two-humped marker | Gaussian mixture | Hidden groups (51) |
| Predicting a diagnosis from 300 features | Penalised regression or a forest, cross-validated | Validation discipline (31, 52) |
| Pictures of single cells | UMAP for looking; measure on the data | Embeddings distort sizes and distances (52) |

## First model by type of outcome

| If the outcome is... | First model family to understand | Typical bioinformatics example | Main complication |
|---|---|---|---|
| Continuous and approximately symmetric | Linear model | Log protein intensity | Heteroscedasticity, batch, missingness |
| Continuous and strongly skewed | Transformation, robust model, or suitable GLM | Cytokine concentration | Outliers and detection limits |
| Binary | Logistic regression | Case/control status | Separation, imbalance, calibration |
| Count | Poisson or negative-binomial GLM | RNA-seq reads, cluster counts | Overdispersion and exposure/library size |
| Proportion with denominator | Binomial or beta-binomial model | Positive cells out of total cells | Overdispersion and dependence |
| Continuous proportion in 0-1 | Beta or transformed model | Methylation beta value | Boundary values and interpretability |
| Composition | Log-ratio or composition-aware model | Microbiome relative abundance | Closure and zeros |
| Ordinal | Ordinal regression | Pathology grade | Proportional-odds assumption |
| Repeated or clustered | Mixed model, GEE, or aggregation | Multiple cells/visits per donor | Correct unit of inference |
| Time-to-event | Survival model | Time to relapse | Censoring and proportional hazards |
| High-dimensional multivariate | PCA/factor model for exploration | Expression matrix | Scaling, batch, circular interpretation |
| Multiple linked assays | Multi-block/integrative model | RNA, protein, methylation | Sample matching and shared technical effects |

## Questions to answer first

Every analysis should begin with these questions. They matter more than
the choice of package.

| Decision | Questions to answer | Consequence of a wrong decision |
|---|---|---|
| Biological unit | Is the independent unit a patient, donor, animal, tissue, library, well, cell, spot, read, or feature? | Treating cells, reads, or technical replicates as independent can create pseudoreplication and underestimated uncertainty. |
| Outcome | Is it continuous, binary, count, proportion, ordinal, compositional, censored, time-to-event, or multivariate? | The wrong outcome distribution produces inappropriate standard errors, confidence intervals, and predictions. |
| Experimental structure | Is the design independent, paired, blocked, longitudinal, nested, crossed, factorial, or multi-centre? | Dependence may be ignored, and treatment effects may be confounded with donor or batch effects. |
| Scientific estimand | Is the target a mean difference, fold change, odds ratio, rate ratio, hazard ratio, correlation, variance component, abundance difference, or prediction error? | A valid model may still answer the wrong scientific question. |
| Scale | Should analysis use raw counts, log counts, M-values, beta values, arcsinh intensities, proportions, ranks, or transformed compositions? | Effect estimates and assumptions change with scale. |
| Covariates | Which variables are confounders, precision variables, mediators, colliders, batches, or nuisance factors? | Unnecessary or inappropriate adjustment can bias rather than improve an estimate. |
| Multiplicity | What constitutes the family of hypotheses: all genes, all cell types, all contrasts, all time points, or all pathways? | Error control may not match the actual scientific claim. |
| Validation | Is the goal explanation, discovery, estimation, classification, prognosis, or causal inference? | Validation and performance criteria differ substantially across goals. |

## When comparing two groups

1. What is the independent biological unit?
2. Are observations paired, blocked, nested, or independent?
3. Is the target a mean, median, distributional shift, proportion, count rate, or fold change?
4. Is a Gaussian sampling model plausible after an interpretable transformation?
5. Is variance similar enough for a pooled model, or should Welch/heteroscedastic methods be used?
6. Is the sample size sufficient for asymptotic inference, or is randomization/permutation justified by design?
7. What effect is biologically meaningful?
8. How many outcomes or features are tested?

## When testing thousands of features

1. What filtering is independent of the outcome?
2. What model matches the assay's mean-variance relationship?
3. Which covariates and blocks belong in the design matrix?
4. What is the exact contrast?
5. What defines the multiplicity family?
6. Are effect estimates shrunken, moderated, transformed, or directly interpretable?
7. Do diagnostics support the fitted model?
8. Are pathway analyses based on all tested features and a valid background?

## When analysing single-cell or cytometry data

1. Are donors or specimens replicated across conditions?
2. Which operations are cell-level exploration and which produce sample-level inference?
3. Is the target differential abundance, differential state, or differential expression?
4. Should cells be aggregated by sample and cell type?
5. Are low-cell sample-cluster combinations informative enough?
6. Is cell-type annotation fixed, uncertain, or outcome-dependent?
7. Are multiple genes, markers, populations, and contrasts jointly accounted for?

## When building a predictor

1. What population and future use does the test set represent?
2. Are all samples from the same donor assigned to one resampling partition?
3. Are normalization, imputation, batch handling, and feature selection estimated only from training data?
4. Is the metric aligned with the intended decision and class prevalence?
5. Is performance calibrated as well as discriminative?
6. Has the complete pipeline been externally validated?
