# Topic 39: Conformal prediction and distribution-free uncertainty

**Notebook:** `39` [Python](../../statsPy/notebooks/core/39_conformal_prediction.ipynb) | [R](../../statsR/notebooks/core/39_conformal_prediction.Rmd), step 46 of 74 in the [reading order](../guide/reading-order.md).

## The question

Topic 31 gave you [calibration](../terms/calibration.md) for probabilities. What if you want an interval
around each prediction with a coverage guarantee that holds without believing
your model?

## Key equations

**Split [conformal](../terms/conformal-prediction.md).** Hold out a calibration set of size $n$, disjoint from
training. Define a nonconformity score, for regression typically

$$s_i = |y_i - \hat{f}(x_i)|. \tag{39.1}$$

Take the empirical [quantile](../terms/quantile.md)

$$\hat{q} = \text{the } \Big\lceil (n+1)(1-\alpha) \Big\rceil \text{-th smallest of } \{s_i\}, \tag{39.2}$$

and predict the interval $\hat{f}(x_{\text{new}}) \pm \hat{q}$. Then

$$\Pr\big(y_{\text{new}} \in \hat{C}(x_{\text{new}})\big) \ge 1 - \alpha \tag{39.3}$$

where $\hat C(x_{\text{new}}) = [\hat f(x_{\text{new}}) - \hat q,\ \hat f(x_{\text{new}}) + \hat q]$
is the [prediction interval](../terms/prediction-interval.md) for a new case, $y_{\text{new}}$ its true outcome,
and $1 - \alpha$ the target coverage (0.9 for 90%). *Exchangeable* means the
calibration and test cases are like draws from the same bag, in any order.

![Conformal prediction](../figures/topics/t39_conformal.png)

*Left: a split-conformal 90% band around a flexible fit. Right: across 300 calibrations the coverage centres on 90% when test data resemble the calibration data, and falls when they come from a shifted batch.*

This holds in **finite samples, for any model, with no distributional assumption**.[^lei] The
only requirement is exchangeability between calibration and test data.

Note the ceiling and the $n+1$ in (39.2). They are not cosmetic: they are what
make the guarantee exact rather than asymptotic.

**What it does not give.** Coverage in (39.3) is *marginal*, averaged over the
population. It does not promise 90% coverage within every subgroup. An exact promise for
every single case is impossible without assumptions about the distribution.[^barber]
Conformalised quantile regression (CQR) lets the width vary with $x$,[^romano]

$$s_i = \max\big(\hat{q}_{\alpha/2}(x_i) - y_i,\ y_i - \hat{q}_{1-\alpha/2}(x_i)\big), \tag{39.4}$$

where $\hat{q}_{\alpha/2}$ and $\hat{q}_{1-\alpha/2}$ are the predicted lower and upper quantiles. The
intervals are wide where the outcomes vary more, and tend to be shorter on average.

**Classification.** With $\hat{\pi}_y(x)$ the predicted probability of class
$y$, score $s_i = 1 - \hat\pi_{y_i}(x_i)$ and the prediction *set* is

$$\hat{C}(x) = \{y : 1 - \hat\pi_y(x) \le \hat{q}\}, \tag{39.5}$$

where $\hat C(x)$ is the set of class labels $y$ that are not too surprising
for $x$.

The set may contain zero, one, or several labels. Several labels mean doubt between
known classes. An empty set means that no class is probable enough. Neither tells you
that a sample is of an unknown kind: the probabilities only compare the known classes, so
a cell of a new type can get one confident, wrong label. For that question use another
score, for example the distance to the nearest known class.

**Exchangeability is the assumption that fails.** Exchangeability means

$$\big(Z_1, \dots, Z_{n+1}\big) \stackrel{d}{=} \big(Z_{\sigma(1)}, \dots, Z_{\sigma(n+1)}\big) \quad \text{for every reordering } \sigma \tag{39.5a}$$

where $Z_i = (x_i, y_i)$ are the $n$ calibration cases plus the new case and
$\stackrel{d}{=}$ "has the same joint distribution": no case is special, so
the new case's score is equally likely to fall at any rank among the
calibration scores. Under distribution shift, a
new batch, a new site, a new platform, the guarantee lapses.

If only the distribution of $x$ changes, and not the relation between $x$ and $y$, weights
repair the threshold:[^tibshirani]

$$\hat q(x) = \min\Big\{s : \sum_{i:\,s_i \le s} w(x_i) \ge (1-\alpha)\Big(\sum_{i=1}^n w(x_i) + w(x)\Big)\Big\} \tag{39.6}$$

where $w(x)$ is the density of $x$ in the new population divided by the density in the
calibration population. With equal weights this is (39.2). If the relation itself changes,
you need new calibration cases.

**In the clinic.** A review found 14 papers with clinical uses, most of them made without
practising clinicians.[^vazquez]

## Decision rules

1. Any model used for a decision $\rightarrow$ report a conformal set, not a
   point.
2. [Heteroscedastic](../terms/heteroscedasticity.md) outcomes $\rightarrow$ CQR (39.4) rather than constant width.
3. Grouped data (patients, sites) $\rightarrow$ split by group, exactly as in
   [cross-validation](../terms/cross-validation.md).
4. Report set size as well as coverage: 100% coverage with useless width is
   easy.

## Why this topic matters

**The decision it supports:** Give prediction intervals with guaranteed coverage.

**What goes wrong without it:** Over-confident individual predictions.

## Sources

[^lei]: Lei J, G'Sell M, Rinaldo A, Tibshirani RJ, Wasserman L (2018). Distribution-free predictive inference for regression. *Journal of the American Statistical Association* 113(523):1094-1111. [doi](https://doi.org/10.1080/01621459.2017.1307116)
[^barber]: Barber RF, Candes EJ, Ramdas A, Tibshirani RJ (2021). The limits of distribution-free conditional predictive inference. *Information and Inference* 10(2):455-482. [doi](https://doi.org/10.1093/imaiai/iaaa017)
[^romano]: Romano Y, Patterson E, Candes EJ (2019). Conformalized quantile regression. *Advances in Neural Information Processing Systems* 32. [doi](https://doi.org/10.48550/arXiv.1905.03222)
[^tibshirani]: Tibshirani RJ, Barber RF, Candes EJ, Ramdas A (2019). Conformal prediction under covariate shift. *Advances in Neural Information Processing Systems* 32. [doi](https://doi.org/10.48550/arXiv.1904.06019)
[^vazquez]: Vazquez J, Facelli JC (2022). Conformal prediction in clinical medical sciences. *Journal of Healthcare Informatics Research* 6(3):241-252. [doi](https://doi.org/10.1007/s41666-021-00113-8)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 55: Statistics for intervention studies](topic-55-statistics-for-intervention-studies.md) | Next: [Topic 40: Designing a simulation study](topic-40-designing-a-simulation-study.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
