# Topic 56: Instruments, mediation and heritability

**Notebook:** `56` [Python](../../statsPy/notebooks/bioinformatics/56_instruments_mediation_heritability.ipynb) | [R](../../statsR/notebooks/bioinformatics/56_instruments_mediation_heritability.Rmd), step 70 of 74 in the [reading order](../guide/reading-order.md).

## The question

How do you check the genetic instruments of a [Mendelian randomisation](../terms/instrumental-variable-and-mendelian-randomisation.md)
analysis, test an indirect (mediated) effect, and estimate [heritability](../terms/heritability.md)
from families?

## Key equations

**[Wald ratio](../terms/wald-ratio.md)** for one instrument $G$, exposure $X$ and outcome $Y$:

$$\hat\theta = \frac{\hat\beta_{GY}}{\hat\beta_{GX}}, \qquad \text{SE}(\hat\theta) \approx \sqrt{\frac{\text{SE}_{GY}^2}{\hat\beta_{GX}^2} + \frac{\hat\beta_{GY}^2\,\text{SE}_{GX}^2}{\hat\beta_{GX}^4}}. \tag{56.1}$$

where $\hat\beta_{GX}$ and $\hat\beta_{GY}$ are the regression slopes of $X$
and $Y$ on $G$ with [standard errors](../terms/standard-error.md) $\text{SE}_{GX}$ and $\text{SE}_{GY}$
(delta method, eq. (5.10)).

**Instrument strength.**

$$F = \frac{\hat\beta_{GX}^2}{\text{SE}_{GX}^2}. \tag{56.2}$$

where $F$ is the first-stage statistic for one instrument. With $F < 10$ the
ratio is unstable and, in one-sample designs, [biased](../terms/bias.md) toward the confounded
observational estimate.

**[Outlier](../terms/outlier.md) screen** (a simple form of GSMR's HEIDI-outlier step) for
instrument $j$ with Wald ratio $r_j$:

$$z_j = \frac{r_j - \hat\theta_{\text{IVW}}}{\text{SE}(r_j)}. \tag{56.3}$$

where $\hat\theta_{\text{IVW}}$ is the inverse-variance weighted estimate;
instruments with large $|z_j|$ (likely pleiotropic) are removed and the
estimate recomputed.

**Steiger direction test.**

$$z_{\text{Steiger}} = \frac{\operatorname{atanh}(r_{GX}) - \operatorname{atanh}(r_{GY})}{\sqrt{1/(n_X - 3) + 1/(n_Y - 3)}}. \tag{56.4}$$

where $r_{GX}$ and $r_{GY}$ are the [correlations](../terms/correlation.md) of the instrument (score)
with $X$ and $Y$ in samples of size $n_X$ and $n_Y$. If $X$ causes $Y$ the
instruments explain more [variance](../terms/variance.md) in $X$, so $z_{\text{Steiger}} > 0$.

**[Sobel test](../terms/sobel-test.md) of an indirect effect** $ab$ (exposure $\to$ [mediator](../terms/mediator.md) with
coefficient $a$, mediator $\to$ outcome given exposure with coefficient
$b$):

$$z = \frac{\hat a\hat b}{\sqrt{\hat b^2\,\text{SE}_a^2 + \hat a^2\,\text{SE}_b^2}}. \tag{56.5}$$

where $\text{SE}_a$ and $\text{SE}_b$ are the coefficients' SEs. The product
is [skewed](../terms/skewness.md), so a percentile [bootstrap](../terms/bootstrap.md) interval for $\hat a\hat b$ is
preferred. Neither establishes the causal order of the three variables.

**Variance components with a kinship matrix.**

$$\mathbf y = \mathbf X\boldsymbol\beta + \mathbf g + \mathbf e, \quad \mathbf g \sim N(\mathbf 0, 2\boldsymbol\Phi\sigma_g^2), \quad \mathbf e \sim N(\mathbf 0, \mathbf I\sigma_e^2), \quad h^2 = \frac{\sigma_g^2}{\sigma_g^2 + \sigma_e^2}. \tag{56.6}$$

where $\boldsymbol\Phi$ is the kinship matrix (0.5 on the diagonal, 0.25 for
parent-child and full siblings) and $h^2$ the narrow-sense heritability,
estimated by (restricted) [maximum likelihood](../terms/likelihood-and-maximum-likelihood.md). Shared family environment,
if not modelled, inflates $h^2$.

## Decision rules

1. Report the first-stage $F$ for every instrument; avoid $F < 10$.
2. Screen for pleiotropic outliers and check direction with the Steiger
   test before interpreting an MR estimate.
3. Test indirect effects with a bootstrap interval; justify the causal order
   from design or timing.
4. Distinguish family-based from SNP-based heritability; model shared
   environment where possible.

## Why this topic matters

**The decision it supports:** Wald ratio, F, outliers, Steiger; bootstrap mediation; kinship.

**What goes wrong without it:** Weak or pleiotropic instruments; Sobel misuse.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 43: Fine-mapping, colocalisation, and heritability](topic-43-fine-mapping-colocalisation-and-heritability.md) | Next: [Topic 44: Power and design for omics experiments](topic-44-power-and-design-for-omics-experiments.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
