# Topic 19: Batch effects and unwanted variation

**Notebook:** `19` [Python](../../statsPy/notebooks/core/19_batch_effects.ipynb) | [R](../../statsR/notebooks/core/19_batch_effects.Rmd), step 32 of 72 in the [reading order](../guide/reading-order.md).

## The question

Was the difference between groups produced by biology or by the week each group
was processed? Prevention beats correction; diagnostics beat faith.[^batch1]

## Key equations

**The additive-plus-multiplicative model** (the location-scale model that
`ComBat` formalises). For feature $g$, sample $j$ in batch $i$:

$$Y_{ijg} = \alpha_g + \mathbf{x}_j^\top\boldsymbol\beta_g + \gamma_{ig} + \delta_{ig}\varepsilon_{ijg}. \tag{19.1}$$

Here $\gamma_{ig}$ shifts the mean and $\delta_{ig}$ scales the [variance](../terms/variance.md) of
feature $g$ in batch $i$. ComBat estimates $(\gamma_{ig}, \delta_{ig})$ with
empirical-Bayes [shrinkage](../terms/shrinkage-and-empirical-bayes.md) across features (Topic 33), which is what makes it
stable with few samples per batch, and produces

$$Y^{*}_{ijg} = \frac{\hat\sigma_g}{\hat\delta_{ig}}\Big(Y_{ijg} - \hat\alpha_g - \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g - \hat\gamma_{ig}\Big)
+ \hat\alpha_g + \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g. \tag{19.2}$$

![Batch effects](../figures/glossary/batch_effect.png)

*Left: both conditions in both batches, so batch and condition can be separated. Right: batch equals condition; no method can tell the two apart.*

**The single most important operational point about (19.2):** the biological
[covariates](../terms/covariate.md) $\mathbf{x}_j$ must be supplied to the correction. Correcting without
the design model removes batch *and* any biology correlated with batch. And
even done correctly, the corrected values have **understated uncertainty** -
the correction was estimated, but downstream tests treat $Y^*$ as observed.
Nygaard et al. (2016) showed that this gives too many small [p-values](../terms/p-value.md) when the
groups are spread unevenly over the batches.[^nygaard] Equation (19.2) is the
ComBat model of Johnson et al. (2007).[^johnson]

**Identifiability.** Write the design with batch $\mathbf{B}$ and condition
$\mathbf{A}$:

$$\mathbf{X} = [\mathbf{1}\ \ \mathbf{A}\ \ \mathbf{B}]. \tag{19.3}$$

![Confounded design](../figures/topics/t19_confounded_design.png)

*Sample layouts (left, middle) and the price of partial confounding (right): the standard error of the condition effect grows as $1/\sqrt{1 - R^2}$ and becomes infinite at full confounding.*

If every sample in batch 1 is control and every sample in batch 2 is treated,
the columns satisfy a linear dependency, $\operatorname{rank}(\mathbf{X}) < p$,
and by (16.5) the condition effect is **not identifiable**. No method - ComBat,
SVA, Harmony, [MNN](../terms/batch-integration.md) - can recover it. The correct response is to report the
[confounding](../terms/confounder.md), not to correct and proceed.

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

This propagates the uncertainty of the batch estimates into the [standard error](../terms/standard-error.md)
of $\beta_{1g}$, which (19.2) does not. **Rule: correct the matrix for
visualisation and distance-based methods; adjust in the model for inference.**

**Latent unwanted variation.** When batch is unrecorded, estimate surrogate
variables. The first step decomposes the [residuals](../terms/residual.md) after removing the biological model,

$$\mathbf{R} = \mathbf{Y} - \hat{\mathbf{Y}}_{\text{bio}} = \mathbf{U}\mathbf{D}\mathbf{V}^\top, \tag{19.5}$$

where $\mathbf{Y}$ is the expression matrix, $\hat{\mathbf{Y}}_{\text{bio}}$ its
fit from the biological design alone, $\mathbf{R}$ the residuals, and
$\mathbf{U}\mathbf{D}\mathbf{V}^\top$ their [SVD](../terms/eigenvalue-and-singular-value.md) (16.6); the leading singular
vectors describe patterns across samples.

**These patterns alone are not enough.** Residuals stand at a right angle to the
condition, so they cannot contain the part of the batch that goes together with
the condition. In an uneven design, adding them to (19.4) leaves the false
effects in place and makes them look more certain (Module 19 shows this in a
simulation). SVA therefore uses the residuals only to find the genes that carry
each pattern. It then builds the surrogate variables from the *original* values
of those genes, so that they may be correlated with the condition.[^sva] These
go into (19.4) as covariates.

RUV[^ruv] instead uses **negative control features**: genes assumed unaffected
by the biology ([spike-ins](../terms/spike-in-normalisation.md), housekeeping genes):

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
| [Silhouette](../terms/k-means-and-silhouette.md) by batch vs by condition | Global separation | Batch silhouette $\to 0$; condition stable |
| Known positive/negative controls | Biological sanity | Positives retained |

Report at least one **mixing** metric and one **biology-preservation** metric.
Reporting only mixing rewards overcorrection, which is the dominant failure mode
of integration methods.

## Decision rules

1. Prevent: randomise samples across batches, balance conditions within batch,
   include bridging/reference samples in every batch, record every processing
   variable.
2. Diagnose before correcting: cross-tabulate condition x batch and build the
   PC x metadata table.
3. If completely confounded, stop and say so.
4. Adjust in the model (19.4) for inference; correct the matrix (19.2) only for
   visualisation, [clustering](../terms/clustering.md) and prediction - and then keep the correction
   inside [cross-validation](../terms/cross-validation.md) folds (Topic 31).
5. Always evaluate both batch removal and biology preservation.

## Why this topic matters

Learn to prevent, diagnose, model, and-in carefully justified settings-correct technical variation. [Batch effects](../terms/batch-effect.md) can create false patterns when ignored, while overcorrection can erase biology; recent reviews recommend design-stage controls, diagnostics before and after correction, and explicit assessment of biological preservation.[^18]

### What it covers

- Sources of batch effects across laboratories, machines, operators, plates, runs, and pipelines.
- [Randomization](../terms/randomisation.md) and balanced allocation across batches.
- Reference samples, pooled controls, and bridging samples.
- Confounding between batch and phenotype.
- [PCA](../terms/principal-component-analysis.md), variance decomposition, quality metrics, and control-feature diagnostics.
- Including batch in the [design matrix](../terms/design-matrix.md).
- Location-scale correction, factor models, neighbourhood methods, and latent-variable approaches.
- Surrogate variables and unwanted-factor estimation.
- Correction for visualization versus modelling raw/appropriately transformed data with covariates.
- Overcorrection, biological signal removal, and unverifiable correction under complete confounding.
- Pre/post-correction evaluation and sensitivity analysis.

### Data to practise on

- Multi-batch RNA-seq.
- Multi-centre proteomics.
- Cytometry acquired over several days.
- Integrated single-cell datasets.
- Multi-omics reference-material studies.

### What you should be able to decide

- Prefer prevention and balanced design over post-hoc correction.
- Determine whether batch is observed, latent, crossed with biology, or completely confounded.
- Decide whether correction is for visualization, integration, prediction, or inference.
- Verify that adjustment reduces technical variation without removing protected biological effects.

## Sources

[^batch1]: Zhou X, et al. (2024). Assessing and mitigating batch effects in large-scale omics studies. *Genome Biology* 25:254.
[^18]: [Assessing and mitigating batch effects in large-scale omics studies - Genome Biology](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03401-9) - Batch effects in omics data are notoriously common technical variations unrelated to study objective...
[^nygaard]: Nygaard V, Rodland EA, Hovig E (2016). Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics* 17(1):29-39. [doi](https://doi.org/10.1093/biostatistics/kxv027)
[^johnson]: Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 8(1):118-127. [doi](https://doi.org/10.1093/biostatistics/kxj037)
[^sva]: Leek JT, Storey JD (2007). Capturing heterogeneity in gene expression studies by surrogate variable analysis. *PLoS Genetics* 3(9):1724-1735. [doi](https://doi.org/10.1371/journal.pgen.0030161)
[^ruv]: Gagnon-Bartsch JA, Speed TP (2012). Using control genes to correct for unwanted variation in microarray data. *Biostatistics* 13(3):539-552. [doi](https://doi.org/10.1093/biostatistics/kxr034)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 51: Mixtures, the EM algorithm, and information](topic-51-mixtures-the-em-algorithm-and-information.md) | Next: [Topic 28: Time-course, longitudinal, and survival data](topic-28-time-course-longitudinal-and-survival-data.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
