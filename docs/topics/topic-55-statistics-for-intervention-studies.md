# Topic 55: Statistics for intervention studies

**Notebook:** `55` [Python](../../statsPy/notebooks/core/55_intervention_studies.ipynb) | [R](../../statsR/notebooks/core/55_intervention_studies.Rmd), step 44 of 70 in the [reading order](../guide/reading-order.md).

## The question

When a biomarker (such as an aging clock) is measured before and after an
intervention, which designs and analyses can show a real, meaningful effect,
and how should many biomarkers and many studies be combined?

## Key equations

**ANCOVA for a [randomised](../terms/randomisation.md) pre/post trial.**

$$y_{\text{post}} = \alpha + \beta\, y_{\text{pre}} + \tau\, T + \varepsilon. \tag{55.1}$$

where $T$ is 1 for treated and 0 for control, and $\tau$ the treatment
effect. The change-score analysis fixes $\beta = 1$; with baseline-follow-up
[correlation](../terms/correlation.md) $\rho < 1$ the ANCOVA estimate of $\tau$ has [variance](../terms/variance.md) smaller by
the factor $(1 + \rho)/2$ relative to the change score (equal variances
assumed), and both are unbiased under randomisation. A single-arm pre/post
change confounds the effect with [regression to the mean](../terms/regression-to-the-mean.md) (Topic 37) and time
trends.

**Standardising by a reference cohort.**

$$d_k = \frac{\hat\Delta_k}{\operatorname{SD}_{\text{ref}}(e_k)}. \tag{55.2}$$

where $\hat\Delta_k$ is the estimated effect on biomarker $k$ and $e_k$ its
age-residual in an external reference cohort, so effects on different
biomarkers share one scale.

**[Effective number of tests](../terms/effective-number-of-tests.md)** from the [eigenvalues](../terms/eigenvalue-and-singular-value.md) $\lambda_1, \dots,
\lambda_M$ of the outcomes' correlation matrix (Li and Ji 2005):

$$M_e = \sum_{k=1}^{M}\Big[\mathbb 1(\lambda_k \ge 1) + (\lambda_k - \lfloor\lambda_k\rfloor)\Big], \qquad \alpha_{\text{per test}} = \alpha / M_e. \tag{55.3}$$

where $\mathbb 1(\cdot)$ is 1 if true and $\lfloor\cdot\rfloor$ rounds down.
$1 \le M_e \le M$; nominal $\alpha$ corresponds to $M_e = 1$.

**Random-effects pooling of study effects** (DerSimonian-Laird):

$$\hat\mu = \frac{\sum_s w_s\hat\theta_s}{\sum_s w_s}, \quad w_s = \frac{1}{v_s + \hat\tau^2}, \quad \hat\tau^2 = \max\!\Big(0, \frac{Q - (S - 1)}{\sum_s v_s^{-1} - \sum_s v_s^{-2}/\sum_s v_s^{-1}}\Big). \tag{55.4}$$

where $\hat\theta_s$ and $v_s$ are study $s$'s estimate and its variance, $S$
the number of studies and $Q$ Cochran's statistic (Topic 38). An
equal-weight [t-test](../terms/t-test.md) of the $\hat\theta_s$ ignores their precision.

**Reading an interval against a [minimal clinically important difference](../terms/minimal-clinically-important-difference.md).**

$$\text{benefit shown if } \text{CI}_{\text{upper}} < -\delta; \qquad \text{no meaningful effect if } -\delta < \text{CI}_{\text{lower}} \text{ and } \text{CI}_{\text{upper}} < \delta. \tag{55.5}$$

where $\delta > 0$ is the MCID and negative effects are benefits; the second
case is an equivalence test (Topic 6).

## Decision rules

1. Do not claim an effect from a single-arm pre/post design; randomise a
   control arm enrolled the same way.
2. Analyse randomised pre/post trials by ANCOVA, and compare arms directly.
3. Standardise effects by an external reference SD before comparing
   biomarkers.
4. With many correlated outcomes, test at $\alpha/M_e$ and report $M_e$.
5. Pool studies by random-effects [meta-analysis](../terms/meta-analysis.md) and inspect a funnel plot.
6. Interpret effects against an MCID; without one, a significant change is
   not evidence of benefit.

## Why this topic matters

**The decision it supports:** ANCOVA, reference SDs, effective tests, [random effects](../terms/fixed-and-random-effects.md), MCID.

**What goes wrong without it:** Single-arm "effects"; equal-weight pooling.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 37: Measurement error, attenuation, and regression to the mean](topic-37-measurement-error-attenuation-and-regression-to-the-mean.md) | Next: [Topic 38: Meta-analysis and evidence synthesis](topic-38-meta-analysis-and-evidence-synthesis.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
