# Topic 48: Choosing a model, and ordered outcomes

**Notebook:** `48` [Python](../../statsPy/notebooks/core/48_model_selection_and_ordinal.ipynb) | [R](../../statsR/notebooks/core/48_model_selection_and_ordinal.Rmd), step 23 of 74 in the [reading order](../guide/reading-order.md).

## The question

A model with more terms always fits the data in hand better. How do you
choose between candidate models without fooling yourself, and how do you
model an outcome that is a set of ordered categories (grades, stages,
scores)?

## Key equations

**Information criteria.** For a model with maximised log-likelihood
$\hat\ell$ and $k$ estimated parameters, fitted to $n$ observations,

$$\text{AIC} = -2\hat\ell + 2k, \qquad \text{AIC}_c = \text{AIC} + \frac{2k(k+1)}{n - k - 1}, \tag{48.1}$$

$$\text{BIC} = -2\hat\ell + k \log n. \tag{48.2}$$

where lower values are better. [AIC](../terms/aic-and-bic.md) estimates the expected out-of-sample
prediction error (up to a constant) and is asymptotically equivalent to
leave-one-out [cross-validation](../terms/cross-validation.md); AIC$_c$ corrects its [bias](../terms/bias.md) when $n/k$ is
small. BIC approximates $-2$ times the log of the model's marginal [likelihood](../terms/likelihood-and-maximum-likelihood.md)
and is consistent: if one candidate is true, BIC picks it as $n \to \infty$.
For a [linear model](../terms/linear-regression.md) with normal errors
$\hat\ell = -\tfrac{n}{2}[\log(2\pi\,\mathrm{RSS}/n) + 1]$, and $k$ includes
the noise [variance](../terms/variance.md).

**Akaike weights.** For models $m = 1, \dots, M$ fitted to the same data,

$$w_m = \frac{\exp(-\Delta_m / 2)}{\sum_{m'} \exp(-\Delta_{m'} / 2)}, \qquad \Delta_m = \text{AIC}_m - \min_{m'} \text{AIC}_{m'}. \tag{48.3}$$

where $w_m$ is the relative support for model $m$ within the set. A
$\Delta$ above about 10 means essentially no support.

**[Proportional-odds model](../terms/proportional-odds-model.md)** for an outcome $Y$ with ordered levels
$0, \dots, K-1$:

$$\log\frac{P(Y \le j \mid \mathbf x)}{P(Y > j \mid \mathbf x)} = \theta_j - \mathbf x^\top\boldsymbol\beta, \qquad j = 0, \dots, K-2. \tag{48.4}$$

where $\theta_0 < \dots < \theta_{K-2}$ are thresholds and $\boldsymbol\beta$
is shared by all cut points. It is the model you get if a latent variable
$Y^* = \mathbf x^\top\boldsymbol\beta + \varepsilon$, with logistic
$\varepsilon$, is cut at the thresholds. $e^{\beta_k}$ is the [odds ratio](../terms/logistic-regression-and-odds-ratio.md) for
$Y > j$ per unit of $x_k$, the same for every $j$. The probability of level
$j$ is $P(Y \le j) - P(Y \le j - 1)$.

**Checking proportional odds.** Fit a separate logistic regression for each
cut:

$$\log\frac{P(Y > j \mid \mathbf x)}{P(Y \le j \mid \mathbf x)} = \alpha_j + \mathbf x^\top\boldsymbol\beta_j, \qquad j = 0, \dots, K-2. \tag{48.5}$$

where $\alpha_j$ and $\boldsymbol\beta_j$ belong to cut $j$ alone. Under the
model all $\boldsymbol\beta_j$ equal $\boldsymbol\beta$ of (48.4); a steady
trend in them beyond their uncertainty means the assumption fails.

## Assumptions

- Information criteria compare models fitted by maximum likelihood to the
  same observations of the same outcome (not $y$ against $\log y$).
- [p-values](../terms/p-value.md) computed after choosing a model on the same data are too small.
- Proportional odds: one $\boldsymbol\beta$ for all cut points; independent
  observations.

## Decision rules

1. A planned question about one term in nested models: likelihood-ratio or
   F test.
2. Choosing a model for prediction: AIC (AIC$_c$ when $n/k < 40$) or
   cross-validation. Looking for the true small model: BIC.
3. Report how the chosen model does on data that played no part in choosing
   it.
4. An ordered outcome: proportional-odds model, not separate pairwise tests
   and not a linear model on the codes 0, 1, 2, 3. Check the assumption with
   one logistic regression per cut.

## Why this topic matters

**The decision it supports:** AIC, BIC, cross-validation; proportional odds.

**What goes wrong without it:** Picking the best-fitting model; binning ordered grades.

## Sources

- Akaike H (1974). A new look at the statistical model identification. *IEEE Transactions on Automatic Control* 19(6):716-723. [doi](https://doi.org/10.1109/TAC.1974.1100705)
- Brant R (1990). Assessing proportionality in the proportional odds model for ordinal logistic regression. *Biometrics* 46(4):1171-1178. [doi](https://doi.org/10.2307/2532457)
- Burnham KP, Anderson DR (2004). Multimodel inference: understanding AIC and BIC in model selection. *Sociological Methods and Research* 33(2):261-304. [doi](https://doi.org/10.1177/0049124104268644)
- Heinze G, Wallisch C, Dunkler D (2018). Variable selection - a review and recommendations for the practicing statistician. *Biometrical Journal* 60(3):431-449. [doi](https://doi.org/10.1002/bimj.201700067)
- Hurvich CM, Tsai CL (1989). Regression and time series model selection in small samples. *Biometrika* 76(2):297-307. [doi](https://doi.org/10.1093/biomet/76.2.297)
- McCullagh P (1980). Regression models for ordinal data. *Journal of the Royal Statistical Society B* 42(2):109-127. [doi](https://doi.org/10.1111/j.2517-6161.1980.tb01109.x)
- Schwarz G (1978). Estimating the dimension of a model. *Annals of Statistics* 6(2):461-464. [doi](https://doi.org/10.1214/aos/1176344136)
- Stone M (1977). An asymptotic equivalence of choice of model by cross-validation and Akaike's criterion. *Journal of the Royal Statistical Society B* 39(1):44-47. [doi](https://doi.org/10.1111/j.2517-6161.1977.tb01603.x)
- Vrieze SI (2012). Model selection and psychological theory: a discussion of the differences between the Akaike information criterion (AIC) and the Bayesian information criterion (BIC). *Psychological Methods* 17(2):228-243. [doi](https://doi.org/10.1037/a0027127)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 13: Generalised linear models](topic-13-generalised-linear-models.md) | Next: [Topic 14: Mixed, multilevel, and repeated-measures models](topic-14-mixed-multilevel-and-repeated-measures-models.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
