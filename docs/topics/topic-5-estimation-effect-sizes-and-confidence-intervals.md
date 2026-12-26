# Topic 5: Estimation, effect sizes, and confidence intervals

**Notebook:** `05` [Python](../../statsPy/notebooks/core/05_estimation_and_intervals.ipynb) | [R](../../statsR/notebooks/core/05_estimation_and_intervals.Rmd), step 13 of 74 in the [reading order](../guide/reading-order.md).

## The question

How large is the effect, in units a biologist can act on, and how precisely do
we know it? Contemporary statistical guidance is explicit that estimation, not
dichotomised testing, is the primary task.[^asa1][^asa2][^asa3]

## Key equations

**The bias-variance decomposition** of an [estimator](../terms/estimator.md)'s [mean squared error](../terms/mean-squared-error.md):

$$\mathrm{MSE}(\hat\theta) = \mathbb{E}\big[(\hat\theta - \theta)^2\big]
= \underbrace{\big(\mathbb{E}[\hat\theta] - \theta\big)^2}_{\text{bias}^2} + \underbrace{\operatorname{Var}(\hat\theta)}_{\text{variance}}. \tag{5.1}$$

where $\hat\theta$ is an estimator of $\theta$, $\mathrm{MSE}$ its mean squared
error (the average squared distance from the truth over repeated experiments),
$\mathbb{E}[\hat\theta] - \theta$ its *bias* (how far off it is on average), and
$\operatorname{Var}(\hat\theta)$ its variance (how much it scatters).

Equation (5.1) licenses every [shrinkage](../terms/shrinkage-and-empirical-bayes.md) method in omics: `limma`'s moderated
[variances](../terms/variance.md), `DESeq2`'s `lfcShrink`, [ridge regression](../terms/lasso-and-ridge-regression.md) and empirical-Bayes
[dispersion](../terms/dispersion.md) estimation all accept a little [bias](../terms/bias.md) to remove a lot of variance, and
by (5.1) that is a net win whenever the variance reduction exceeds the squared
bias introduced.

**[Standard error](../terms/standard-error.md) of a mean, and the t-interval.**

$$\widehat{\operatorname{SE}}(\bar{Y}) = \frac{s}{\sqrt{n}}, \qquad
s^2 = \frac{1}{n-1}\sum_{i=1}^{n}(y_i - \bar{y})^2. \tag{5.2}$$

$$\bar{Y} \pm t_{1-\alpha/2,\,n-1}\cdot \frac{s}{\sqrt{n}}. \tag{5.3}$$

where $\alpha$ is one minus the confidence level ($\alpha = 0.05$ for 95%) and
$t_{1-\alpha/2,\,n-1}$ the $1-\alpha/2$ [quantile](../terms/quantile.md) of the [t distribution](../terms/t-distribution.md) with
$n-1$ [degrees of freedom](../terms/degrees-of-freedom.md): 2.57 for $n = 6$, against 1.96 for the normal.

The $n-1$ in (5.2) is Bessel's correction: $\sum(y_i - \bar y)^2$ uses up one
degree of freedom estimating $\bar y$, so dividing by $n$ would underestimate
$\sigma^2$ by a factor $(n-1)/n$.

**Interpretation of a [confidence interval](../terms/confidence-interval.md).** A 95% CI is a procedure whose
intervals cover the true $\theta$ in 95% of repetitions. It is *not* a 95%
probability statement about $\theta$ given this dataset - that is the credible
interval of Topic 33. Operationally, a CI is the set of parameter values not
rejected at level $\alpha$:

$$\mathrm{CI}_{1-\alpha} = \{\theta_0 : p(\theta_0) > \alpha\}. \tag{5.4}$$

This **duality** in (5.4) is the cleanest way to see that a CI carries strictly
more information than the [p-value](../terms/p-value.md) for $\theta_0 = 0$.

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
$\widehat{\mathrm{OR}}$ the [odds ratio](../terms/logistic-regression-and-odds-ratio.md) $ad/bc$ and $\widehat{\mathrm{RR}}$ the risk
ratio, each with the variance of its logarithm.

Both are computed on the **log scale**, where the [sampling distribution](../terms/sampling-distribution.md) is far
closer to normal, and then exponentiated - never symmetrically on the ratio
scale. The [hazard ratio](../terms/hazard-and-hazard-ratio.md) (Topic 28) follows the same pattern.

**The delta method** is the engine behind (5.7)-(5.8). For a smooth $g$:

$$\operatorname{Var}\big(g(\hat\theta)\big) \approx \big[g'(\theta)\big]^2 \operatorname{Var}(\hat\theta). \tag{5.9}$$

Multivariate version, needed whenever you transform a vector of coefficients
(e.g. converting a logistic model's linear predictor to a probability):

$$\operatorname{Var}\big(g(\hat{\boldsymbol\theta})\big) \approx
\nabla g(\boldsymbol\theta)^\top \boldsymbol\Sigma \,\nabla g(\boldsymbol\theta). \tag{5.10}$$

where $\hat{\boldsymbol\theta}$ is a vector of estimates, $g$ the function
applied to it, $\nabla g$ the vector of partial derivatives of $g$ (its
gradient), $\boldsymbol\Sigma$ the [covariance](../terms/covariance.md) matrix of $\hat{\boldsymbol\theta}$
(variances on the diagonal, covariances off it), and $^\top$ the transpose. With
a single parameter this is (5.9).

**[Log fold change](../terms/fold-change-and-log-fold-change.md).** In omics, [effect size](../terms/effect-size.md) is almost always a log ratio:

$$\mathrm{LFC}_g = \log_2 \frac{\mu_{g,\text{treated}}}{\mu_{g,\text{control}}}
= \log_2 \mu_{g,\text{treated}} - \log_2 \mu_{g,\text{control}}. \tag{5.11}$$

where $\mu_{g,\text{treated}}$ and $\mu_{g,\text{control}}$ are the mean
expression of gene $g$ in the two conditions. $\mathrm{LFC} = 1$ is a doubling,
$-1$ a halving, $0$ no change.

A difference of coefficients on the log scale *is* a log fold change - which is
why [GLMs](../terms/generalised-linear-model.md) with a log link (Topic 13) give differential expression for free.

**[Bootstrap](../terms/bootstrap.md) intervals.** Resample $n$ units with replacement $B$ times, recompute
$\hat\theta^{*(b)}$.

*Percentile:* $\big(\hat\theta^*_{(\alpha/2)},\ \hat\theta^*_{(1-\alpha/2)}\big)$.

*Basic (reverse percentile), which corrects for bias in the wrong direction from
what most people guess:*

$$\big(2\hat\theta - \hat\theta^*_{(1-\alpha/2)},\ \ 2\hat\theta - \hat\theta^*_{(\alpha/2)}\big). \tag{5.12}$$

where $\hat\theta$ is the estimate from the data, $\hat\theta^*$ the estimates
from the bootstrap resamples, and $\hat\theta^*_{(q)}$ their $q$ quantile.

![Bootstrap](../figures/topics/t05_bootstrap.png)

*Left: bootstrap distribution of a median and its percentile interval. Right: with 5 donors x 200 cells, resampling cells gives intervals several times too narrow; resampling donors gives roughly the right width.*

*BCa*, adjusting for bias and [skewness](../terms/skewness.md), uses

$$\hat{z}_0 = \Phi^{-1}\!\left(\frac{\#\{\hat\theta^{*(b)} < \hat\theta\}}{B}\right), \qquad
\hat{a} = \frac{\sum_i \big(\hat\theta_{(\cdot)} - \hat\theta_{(i)}\big)^3}
{6\Big[\sum_i \big(\hat\theta_{(\cdot)} - \hat\theta_{(i)}\big)^2\Big]^{3/2}}, \tag{5.13}$$

where $\hat\theta_{(i)}$ is the jackknife (leave-one-out) estimate, then reads
percentiles at adjusted levels
$\alpha_1 = \Phi\big(\hat z_0 + \frac{\hat z_0 + z_\alpha}{1 - \hat a(\hat z_0 + z_\alpha)}\big)$.

**Critical bootstrap rule for bioinformatics:** resample *[experimental units](../terms/unit-of-replication.md)*,
never cells, reads or repeated measurements. Resampling the wrong level
reproduces the [pseudoreplication](../terms/pseudoreplication.md) of (1.5) inside the resampling loop.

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
margin $\Delta$ and run two [one-sided](../terms/one-sided-and-two-sided-tests.md) tests:

$$H_{01}: \theta \le -\Delta \quad\text{and}\quad H_{02}: \theta \ge +\Delta. \tag{5.15}$$

where $H_{01}$ and $H_{02}$ are two [null hypotheses](../terms/null-and-alternative-hypothesis.md) ("the effect is at or
below $-\Delta$" and "at or above $+\Delta$"), $\theta$ the true effect, and
$\Delta$ (delta) the equivalence margin: the largest difference you would call
scientifically negligible, fixed before seeing the data.

Reject both at level $\alpha$ $\iff$ the $100(1-2\alpha)\%$ CI lies entirely
within $(-\Delta, +\Delta)$. This is the *only* correct way to argue for
absence of an effect; $p > 0.05$ is not evidence of no effect.

## Decision rules

1. Report direction, magnitude, interval and the units. "Upregulated,
   $p = 0.003$" is not a result; "$\mathrm{LFC} = 1.8$, 95% CI $[1.1, 2.5]$,
   i.e. a 3.5-fold increase" is.
2. Build intervals on the scale where the sampling distribution is symmetric
   (log for ratios, Fisher $z$ for [correlations](../terms/correlation.md), logit for proportions), then
   back-transform.
3. To claim equivalence, pre-specify $\Delta$ and use (5.15).
4. Bootstrap the experimental unit, and keep every learned preprocessing step
   inside the resample.

## Why this topic matters

Treat effect estimation as the primary scientific task and hypothesis tests as one component of uncertainty assessment. Current statistical guidance emphasizes that p-values do not measure effect magnitude or practical importance and should be interpreted alongside estimates and intervals.[^6][^7][^8]

### What it covers

- Point estimates, bias, consistency, efficiency, and robustness.
- Standard errors and confidence intervals.
- Absolute versus relative effect measures.
- Mean and median differences.
- Standardized mean differences and their limitations.
- Correlation coefficients and coefficients of determination.
- Odds ratios, risk ratios, risk differences, rate ratios, and hazard ratios.
- Log2 fold changes and shrinkage estimates.
- Minimum biologically meaningful effects and equivalence margins.
- Bootstrap percentile, basic, and bias-corrected intervals.
- Profile-likelihood and robust/sandwich intervals.
- Practical significance versus statistical compatibility.

### Data to practise on

- Continuous biomarker concentrations.
- Binary disease outcomes.
- RNA-seq log2 fold changes.
- Cell-population proportions.
- Time-to-event clinical outcomes.

### What you should be able to decide

- Choose an effect measure interpretable for the biological question.
- Report direction, magnitude, uncertainty, and biological relevance together.
- Distinguish evidence of absence from absence of evidence.

## Sources

[^asa1]: Wasserstein RL, Lazar NA (2016). The ASA statement on p-values: context, process, and purpose. *The American Statistician* 70(2):129-133.
[^asa2]: Wasserstein RL, Schirm AL, Lazar NA (2019). Moving to a world beyond "p < 0.05". *The American Statistician* 73(sup1):1-19.
[^asa3]: Benjamini Y, et al. (2021). ASA President's Task Force statement on statistical significance and replicability. *Annals of Applied Statistics*.
[^6]: [The ASA Statement on p-Values: Context, Process, and Purpose](https://www.tandfonline.com/doi/full/10.1080/00031305.2016.1154108) - Published in The American Statistician (Vol. 70, No. 2, 2016)
[^7]: [ASA President's Task Force Statement on Statistical Significance ...](https://magazine.amstat.org/blog/2021/08/01/task-force-statement-p-value/)
[^8]: [Moving to a World Beyond "p < 0.05" - Taylor & Francis](https://www.tandfonline.com/doi/full/10.1080/00031305.2019.1583913) - Published in The American Statistician (Vol. 73, No. sup1, 2019)

- Altman DG, Bland JM (1995). Absence of evidence is not evidence of absence. *BMJ* 311:485. [doi](https://doi.org/10.1136/bmj.311.7003.485)
- Efron B, Tibshirani R (1986). Bootstrap methods for standard errors, confidence intervals, and other measures of statistical accuracy. *Statistical Science* 1(1):54-75. [doi](https://doi.org/10.1214/ss/1177013815)
- Field CA, Welsh AH (2007). Bootstrapping clustered data. *Journal of the Royal Statistical Society B* 69(3):369-390. [doi](https://doi.org/10.1111/j.1467-9868.2007.00593.x)
- Hedges LV (1981). Distribution theory for Glass's estimator of effect size and related estimators. *Journal of Educational Statistics* 6(2):107-128. [doi](https://doi.org/10.3102/10769986006002107)
- Lakens D (2017). Equivalence tests: a practical primer for t tests, correlations, and meta-analyses. *Social Psychological and Personality Science* 8(4):355-362. [doi](https://doi.org/10.1177/1948550617697177)
- Long JS, Ervin LH (2000). Using heteroscedasticity consistent standard errors in the linear regression model. *The American Statistician* 54(3):217-224. [doi](https://doi.org/10.1080/00031305.2000.10474549)
- Schuirmann DJ (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *Journal of Pharmacokinetics and Biopharmaceutics* 15(6):657-680. [doi](https://doi.org/10.1007/BF01068419)
- White H (1980). A heteroskedasticity-consistent covariance matrix estimator and a direct test for heteroskedasticity. *Econometrica* 48(4):817-838. [doi](https://doi.org/10.2307/1912934)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 4: Probability models and sampling distributions](topic-4-probability-models-and-sampling-distributions.md) | Next: [Topic 6: Hypothesis tests and p-values](topic-6-hypothesis-tests-and-p-values.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
