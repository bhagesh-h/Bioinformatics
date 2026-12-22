# Topic 38: Meta-analysis and evidence synthesis

**Notebook:** `38` [Python](../../statsPy/notebooks/core/38_meta_analysis.ipynb) | [R](../../statsR/notebooks/core/38_meta_analysis.Rmd), step 44 of 72 in the [reading order](../guide/reading-order.md).

## The question

Five studies, five [effect sizes](../terms/effect-size.md). What is the combined estimate, and is a single
combined number even the right summary?

## Key equations

**Fixed-effect (common-effect) model.** Assume every study estimates the same
$\theta$. Weight by inverse [variance](../terms/variance.md):

$$w_i = 1/\sigma_i^2, \qquad
\hat\theta_{\text{FE}} = \frac{\sum w_i \hat\theta_i}{\sum w_i}, \qquad
\operatorname{Var}(\hat\theta_{\text{FE}}) = \frac{1}{\sum w_i}. \tag{38.1}$$

where $k$ is the number of studies, $\hat\theta_i$ study $i$'s estimate,
$\sigma_i$ its [standard error](../terms/standard-error.md), $w_i$ its weight (precise studies count more), and
$\hat\theta_{\text{FE}}$ the pooled estimate.

**Heterogeneity.** Cochran's $Q$ tests whether the studies are consistent:

$$Q = \sum_i w_i (\hat\theta_i - \hat\theta_{\text{FE}})^2 \sim \chi^2_{k-1}
  \ \ \text{under homogeneity}. \tag{38.2}$$

$$I^2 = \max\left(0, \frac{Q - (k-1)}{Q}\right) \tag{38.3}$$

where $Q$ is Cochran's heterogeneity statistic, $\chi^2_{k-1}$ the [chi-squared](../terms/chi-square-distribution.md)
distribution with $k-1$ [degrees of freedom](../terms/degrees-of-freedom.md) (its mean is $k - 1$), and $I^2$ the
share of the variation between estimates beyond what sampling error alone would
produce.

$I^2$ is a **proportion, not an amount**: a large
$I^2$ with tiny studies can still mean small absolute heterogeneity.

**Random-effects model.** Allow $\theta_i \sim N(\theta, \tau^2)$. The
DerSimonian-Laird [estimator](../terms/estimator.md) is

$$\hat\tau^2 = \max\left(0, \frac{Q - (k-1)}{\sum w_i - \sum w_i^2 / \sum w_i}\right), \tag{38.4}$$

$$w_i^* = \frac{1}{\sigma_i^2 + \hat\tau^2}, \qquad
\hat\theta_{\text{RE}} = \frac{\sum w_i^* \hat\theta_i}{\sum w_i^*}. \tag{38.5}$$

where $\tau^2$ (tau) is the between-study variance of the true effects
$\theta_i$, $\hat\tau^2$ its DerSimonian-Laird estimate, $w_i^*$ the
random-effects weight, and $\hat\theta_{\text{RE}}$ the estimated mean of the
distribution of true effects.

[Random effects](../terms/fixed-and-random-effects.md) do not "fix" heterogeneity. They change the [estimand](../terms/estimand.md) from "the
effect" to "the mean of a distribution of effects", and they up-weight small
studies, which is dangerous when small studies are the [biased](../terms/bias.md) ones.

**The [prediction interval](../terms/prediction-interval.md)** is the honest summary when $\tau^2 > 0$, because it
covers where a *new* study would land rather than where the mean sits:

$$\hat\theta_{\text{RE}} \pm t_{k-2}\sqrt{\hat\tau^2 + \operatorname{Var}(\hat\theta_{\text{RE}})}. \tag{38.6}$$

![Forest plot](../figures/topics/t38_forest.png)

*Eight studies with 95% CIs (box size = weight), the fixed-effect and random-effects summaries, and the wider prediction interval for a new study.*

**Combining [p-values](../terms/p-value.md) is not [meta-analysis](../terms/meta-analysis.md).** Fisher's method,

$$-2\sum_i \ln p_i \sim \chi^2_{2k}, \tag{38.7}$$

where $t_{k-2}$ in (38.6) is the 97.5% [quantile](../terms/quantile.md) of the [t distribution](../terms/t-distribution.md) with
$k-2$ degrees of freedom, $p_i$ the p-value of study $i$, and $\chi^2_{2k}$ the
chi-squared distribution with $2k$ degrees of freedom, as in (6.6).

Fisher's method tests the global null that *no* study has an effect. It gives no effect size, no
direction and no interval, and a single strong study can carry it.

## Decision rules

1. Report $\tau^2$, $I^2$ and a prediction interval, not just the pooled point.
2. Substantial heterogeneity is a finding, not a nuisance to be averaged away.
3. Check small-study effects (funnel asymmetry, Egger regression) before
   trusting a random-effects mean.
4. Use (38.7) only when the question really is "did anything happen anywhere".

## Why this topic matters

**The decision it supports:** Pool studies with weights and model heterogeneity.

**What goes wrong without it:** Equal-weight votes; hidden small-study bias.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 37: Measurement error, attenuation, and regression to the mean](topic-37-measurement-error-attenuation-and-regression-to-the-mean.md) | Next: [Topic 55: Statistics for intervention studies](topic-55-statistics-for-intervention-studies.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
