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
produce.[^higgins] With few studies the test of $Q$ misses real differences, so do not use
it to decide whether the studies agree.

$I^2$ is a **proportion, not an amount**: a large
$I^2$ can go with small absolute differences when the studies are very precise. Report
$\hat\tau$ from (38.4) next to it.

**Random-effects model.** Allow $\theta_i \sim N(\theta, \tau^2)$. The
DerSimonian-Laird [estimator](../terms/estimator.md) is

$$\hat\tau^2 = \max\left(0, \frac{Q - (k-1)}{\sum w_i - \sum w_i^2 / \sum w_i}\right), \tag{38.4}$$

$$w_i^* = \frac{1}{\sigma_i^2 + \hat\tau^2}, \qquad
\hat\theta_{\text{RE}} = \frac{\sum w_i^* \hat\theta_i}{\sum w_i^*}. \tag{38.5}$$

where $\tau^2$ (tau) is the between-study variance of the true effects
$\theta_i$, $\hat\tau^2$ its DerSimonian-Laird estimate, $w_i^*$ the
random-effects weight, and $\hat\theta_{\text{RE}}$ the estimated mean of the
distribution of true effects. In [simulation studies](../terms/monte-carlo-simulation.md) the Paule-Mandel and (for continuous
data) the REML estimates of $\tau^2$ do better than DerSimonian-Laird.[^veroniki]

**The interval for the mean.** The classic interval
$\hat\theta_{\text{RE}} \pm 1.96/\sqrt{\sum w_i^*}$ treats $\hat\tau$ as known, and is too short with few
studies: its false alarm rate could exceed 30% instead of 5%.[^inthout14] The
Hartung-Knapp interval is better:

$$\hat\theta_{\text{RE}} \pm t_{k-1}\sqrt{\frac{H}{\sum w_i^*}}, \qquad
H = \max\left(1, \frac{\sum w_i^* (\hat\theta_i - \hat\theta_{\text{RE}})^2}{k-1}\right), \tag{38.5a}$$

where $t_{k-1}$ is the 97.5% [quantile](../terms/quantile.md) of the t distribution with $k-1$ degrees of
freedom. The lower limit of 1 is a later change, recommended for few studies of unequal
size.[^roever]

[Random effects](../terms/fixed-and-random-effects.md) do not "fix" heterogeneity. They change the [estimand](../terms/estimand.md) from "the
effect" to "the mean of a distribution of effects", and they up-weight small
studies, which is dangerous when small studies are the [biased](../terms/bias.md) ones.

**The [prediction interval](../terms/prediction-interval.md)** is the honest summary when $\tau^2 > 0$, because it
covers where a *new* study would land rather than where the mean sits:

$$\hat\theta_{\text{RE}} \pm t_{k-2}\sqrt{\hat\tau^2 + \operatorname{Var}(\hat\theta_{\text{RE}})}. \tag{38.6}$$

where $t_{k-2}$ is the 97.5% quantile of the [t distribution](../terms/t-distribution.md) with $k-2$ degrees of
freedom. In 72.4% of 479 significant Cochrane meta-analyses with $I^2 > 0$, this interval
included no effect or an effect in the opposite direction.[^inthout16]

![Forest plot](../figures/topics/t38_forest.png)

*Eight studies with 95% CIs (box size = weight), the fixed-effect and random-effects summaries, and the wider prediction interval for a new study.*

**Combining [p-values](../terms/p-value.md) is not [meta-analysis](../terms/meta-analysis.md).** Fisher's method,

$$-2\sum_i \ln p_i \sim \chi^2_{2k}, \tag{38.7}$$

where $p_i$ is the p-value of study $i$, and $\chi^2_{2k}$ the
chi-squared distribution with $2k$ degrees of freedom, as in (6.6).

Fisher's method tests the global null that *no* study has an effect. It gives no effect size, no
direction and no interval, and a single strong study can carry it.

**Missing studies.** Of 74 registered antidepressant trials, 94% of those in the journals
looked positive, but 51% of all; the effect in the journals was 32% larger.[^turner] A funnel
plot and Egger's regression can show that small studies are missing,[^egger] but with few studies
the test often stays silent.

**Gene expression.** A meta-analysis becomes more accurate with more datasets, also at the
same total number of samples.[^sweeney]

## Decision rules

1. Report $\tau$, $I^2$ and a prediction interval, not just the pooled point. Use (38.5a)
   for the interval of the mean.
2. Substantial heterogeneity is a finding, not a nuisance to be averaged away.
3. Check small-study effects (funnel asymmetry, Egger regression) before
   trusting a random-effects mean.
4. Use (38.7) only when the question really is "did anything happen anywhere".

## Why this topic matters

**The decision it supports:** Pool studies with weights and model heterogeneity.

**What goes wrong without it:** Equal-weight votes; hidden small-study bias.

## Sources

[^higgins]: Higgins JP, Thompson SG (2002). Quantifying heterogeneity in a meta-analysis. *Statistics in Medicine* 21(11):1539-1558. [doi](https://doi.org/10.1002/sim.1186)
[^veroniki]: Veroniki AA, et al. (2016). Methods to estimate the between-study variance and its uncertainty in meta-analysis. *Research Synthesis Methods* 7(1):55-79. [doi](https://doi.org/10.1002/jrsm.1164)
[^inthout14]: IntHout J, Ioannidis JP, Borm GF (2014). The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. *BMC Medical Research Methodology* 14:25. [doi](https://doi.org/10.1186/1471-2288-14-25)
[^roever]: Roever C, Knapp G, Friede T (2015). Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. *BMC Medical Research Methodology* 15:99. [doi](https://doi.org/10.1186/s12874-015-0091-1)
[^inthout16]: IntHout J, Ioannidis JP, Rovers MM, Goeman JJ (2016). Plea for routinely presenting prediction intervals in meta-analysis. *BMJ Open* 6(7):e010247. [doi](https://doi.org/10.1136/bmjopen-2015-010247)
[^turner]: Turner EH, et al. (2008). Selective publication of antidepressant trials and its influence on apparent efficacy. *New England Journal of Medicine* 358(3):252-260. [doi](https://doi.org/10.1056/NEJMsa065779)
[^egger]: Egger M, Davey Smith G, Schneider M, Minder C (1997). Bias in meta-analysis detected by a simple, graphical test. *BMJ* 315(7109):629-634. [doi](https://doi.org/10.1136/bmj.315.7109.629)
[^sweeney]: Sweeney TE, et al. (2017). Methods to increase reproducibility in differential gene expression via meta-analysis. *Nucleic Acids Research* 45(1):e1. [doi](https://doi.org/10.1093/nar/gkw797)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 37: Measurement error, attenuation, and regression to the mean](topic-37-measurement-error-attenuation-and-regression-to-the-mean.md) | Next: [Topic 55: Statistics for intervention studies](topic-55-statistics-for-intervention-studies.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
