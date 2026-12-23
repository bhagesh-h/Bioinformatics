# Topic 13: Generalised linear models

**Notebook:** `13` [Python](../../statsPy/notebooks/core/13_generalized_linear_models.ipynb) | [R](../../statsR/notebooks/core/13_generalized_linear_models.Rmd), step 22 of 74 in the [reading order](../guide/reading-order.md).

## The question

The outcome is a count, a proportion, or a binary indicator. Its [variance](../terms/variance.md)
depends on its mean and its range is bounded. How do we keep the linear-model
machinery?

## Model

A [GLM](../terms/generalised-linear-model.md) has three components:

1. **Random:** $Y_i$ from an exponential-family distribution,

$$f(y;\theta,\varphi) = \exp\!\left\{\frac{y\theta - b(\theta)}{a(\varphi)} + c(y,\varphi)\right\}, \tag{13.1}$$

with the two facts that make everything work:

$$\mathbb{E}[Y] = b'(\theta) = \mu, \qquad
\operatorname{Var}(Y) = b''(\theta)\,a(\varphi) = V(\mu)\,a(\varphi). \tag{13.2}$$

where $y$ is one observation, $f$ its pmf or density, $\theta$ the *natural
parameter* (the mean on a transformed scale), $\varphi$ (phi) the *[dispersion](../terms/dispersion.md)
parameter*, $b(\theta)$ the *cumulant function* whose derivatives $b'$ and $b''$
give the mean and variance, $a(\varphi)$ a scale factor ($a = 1$ for [Poisson](../terms/poisson-distribution.md)
and [binomial](../terms/binomial-distribution.md), $a = \sigma^2$ for the normal), $c(y,\varphi)$ a normalising term
free of $\theta$, and $V(\mu)$ the *variance function*, the variance written as
a function of the mean. Example: the Poisson has $\theta = \log\mu$ and
$b(\theta) = e^{\theta}$, so $b'(\theta) = b''(\theta) = \mu$ and $V(\mu) = \mu$.

2. **Systematic:** $\eta_i = \mathbf{x}_i^\top\boldsymbol\beta$.
3. **Link:** $g(\mu_i) = \eta_i$.

| Family | $V(\mu)$ | Canonical link | Coefficient means |
|---|---|---|---|
| [Gaussian](../terms/normal-distribution.md) | $1$ | identity | mean difference |
| Binomial | $\mu(1-\mu)$ | logit | log [odds ratio](../terms/logistic-regression-and-odds-ratio.md) |
| Poisson | $\mu$ | log | log rate ratio |
| Neg. binomial | $\mu + \phi\mu^2$ | log | [log fold change](../terms/fold-change-and-log-fold-change.md) |
| Gamma | $\mu^2$ | inverse (log in practice) | log ratio of means |

## Key equations

**Fitting: iteratively reweighted [least squares](../terms/least-squares.md).** Define the working response
and weights

$$z_i = \eta_i + (y_i - \mu_i)\,g'(\mu_i), \qquad
w_i = \frac{1}{g'(\mu_i)^2 V(\mu_i)}, \tag{13.3}$$

and iterate weighted least squares to convergence:

$$\boldsymbol\beta^{(t+1)} = (\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{W}\mathbf{z}. \tag{13.4}$$

where $\eta_i = \mathbf{x}_i^\top\boldsymbol\beta$ is the linear predictor,
$\mu_i = g^{-1}(\eta_i)$ the current fitted mean, $g'$ the derivative of the
link, $z_i$ the *working response* ($y_i$ mapped to the link scale by a
first-order Taylor step), $w_i$ its *working weight* (the inverse of its
approximate variance on that scale), $\mathbf{W} = \operatorname{diag}(w_1, \dots, w_n)$,
$\mathbf{z} = (z_1, \dots, z_n)^\top$, and $t$ the iteration number.

Equation (13.4) is Fisher scoring, and it shows a GLM is a *weighted* linear
model applied to a locally linearised response. At convergence,

$$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = a(\varphi)(\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}. \tag{13.5}$$

where $\mathbf{W}$ holds the working weights of (13.3) at convergence and
$a(\varphi)$ the dispersion factor of (13.2).

**Logistic regression.**

$$\log\frac{\pi_i}{1-\pi_i} = \mathbf{x}_i^\top\boldsymbol\beta
\iff \pi_i = \frac{1}{1 + e^{-\mathbf{x}_i^\top\boldsymbol\beta}}. \tag{13.6}$$

where $\pi_i$ is the probability that observation $i$ is a "success",
$\pi_i/(1-\pi_i)$ its odds, $\log$ of that the *logit*, and
$\mathbf{x}_i^\top\boldsymbol\beta$ the linear predictor.

![GLM families and the logistic curve](../figures/topics/t13_glm.png)

*Left: each family is a rule for how the variance grows with the mean. Right: logistic regression fits a probability that stays between 0 and 1; each unit of $x$ multiplies the odds by $e^{\beta_1}$.*

$e^{\beta_j}$ is an **odds ratio** per unit increase in $x_j$, conditional on the
other [covariates](../terms/covariate.md). Two warnings: (i) odds ratios are *not* risk ratios unless the
outcome is rare - for a 40% baseline risk, an OR of 2 is a risk ratio of about
1.43; (ii) unlike [linear models](../terms/linear-regression.md), logistic coefficients are **non-collapsible**:
$\beta_j$ changes when you add a covariate even if that covariate is not a
[confounder](../terms/confounder.md). Do not read a shift in the OR as evidence of confounding.

**Separation.** If a covariate perfectly predicts the outcome, the MLE diverges
($|\hat\beta| \to \infty$) and the SE explodes. This is common with small $n$ and
rare outcomes. The fix is **Firth's penalised [likelihood](../terms/likelihood-and-maximum-likelihood.md)**, which adds the
Jeffreys prior:

$$\ell^{*}(\boldsymbol\beta) = \ell(\boldsymbol\beta) + \tfrac12\log\big|\mathcal{I}(\boldsymbol\beta)\big|, \tag{13.7}$$

removing the first-order [bias](../terms/bias.md) and always producing finite estimates.

**Poisson regression with an [offset](../terms/offset.md).** Counts observed over different exposures
([library size](../terms/library-size.md), callable bases, person-time, total cells) model a *rate*:

$$\log\mathbb{E}[Y_i] = \log t_i + \mathbf{x}_i^\top\boldsymbol\beta. \tag{13.8}$$

where $Y_i$ is the count for observation $i$, $t_i$ its exposure (library
size, person-time), and $\mathbf{x}_i^\top\boldsymbol\beta$ the linear predictor;
the model says $\mathbb{E}[Y_i]/t_i$, the rate, is $e^{\mathbf{x}_i^\top\boldsymbol\beta}$.

The $\log t_i$ term has a **fixed coefficient of 1**: that is what makes it an
offset rather than a covariate, and it is what converts counts into rates.
Putting $\log t_i$ in as a free covariate answers a different question.

**[Overdispersion](../terms/overdispersion.md).** Estimate it from the Pearson statistic:

$$\hat\varphi = \frac{1}{n-p}\sum_{i=1}^{n}\frac{(y_i-\hat\mu_i)^2}{V(\hat\mu_i)}. \tag{13.9}$$

where $\hat\mu_i$ is the fitted mean of observation $i$, $V(\hat\mu_i)$ the
variance the model expects there (13.2), and $n - p$ the residual degrees of
freedom. $\hat\varphi \approx 1$ means the variance is as the model assumes.

If $\hat\varphi \gg 1$, Poisson [standard errors](../terms/standard-error.md) are too small by a factor
$\sqrt{\hat\varphi}$. Two principled responses:

- **Quasi-Poisson:** keep $\hat\mu$, multiply all variances by $\hat\varphi$.
  Variance is $\varphi\mu$ - linear in the mean.
- **[Negative binomial](../terms/negative-binomial-distribution.md):** a genuine likelihood with variance $\mu + \phi\mu^2$ -
  quadratic in the mean. This is what RNA-seq needs, and why `edgeR`/`DESeq2`
  are NB-based (Topic 20).

**[Zero inflation](../terms/zero-inflation.md).** A zero-inflated model separates a structural-zero
process from the count process:

$$\Pr(Y=0) = \pi + (1-\pi)f(0;\mu), \qquad
\Pr(Y=y) = (1-\pi)f(y;\mu),\ y>0. \tag{13.10}$$

where $\pi$ is the probability of a *structural zero* (a zero from a separate
"off" process, for example a gene not expressed at all in that cell type),
$f(y;\mu)$ the count distribution (Poisson or NB) with mean $\mu$, and
$f(0;\mu)$ its chance of a *sampling zero*. A *hurdle* model instead sets
$\Pr(Y = 0) = \pi$ and spreads the rest over the positive counts,
$\Pr(Y = y) = (1-\pi) f(y;\mu) / (1 - f(0;\mu))$ for $y > 0$.

Fit one only if you can name the biological mechanism generating structural
zeros. In droplet [scRNA-seq](../terms/single-cell-data.md), [UMI](../terms/umi.md) counts are generally well described by an NB
without zero inflation - the excess zeros are explained by low $\mu$ plus
sampling, and adding a spurious $\pi$ costs [power](../terms/power.md).

**Three tests, one hypothesis.** For $H_0: \boldsymbol\beta_S = \mathbf{0}$:

$$\text{Wald: } \hat{\boldsymbol\beta}_S^\top\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}_S)^{-1}\hat{\boldsymbol\beta}_S, \quad
\text{LRT: } 2\big(\ell_1 - \ell_0\big), \quad
\text{Score: } U(\boldsymbol\beta_0)^\top\mathcal{I}^{-1}U(\boldsymbol\beta_0), \tag{13.11}$$

where $\boldsymbol\beta_S$ is the subset $S$ of coefficients being tested,
$|S|$ how many there are, $\ell_1$ and $\ell_0$ the maximised log-likelihoods
with and without them, $U$ the score and $\mathcal{I}$ the information from
(4.10) evaluated at the null fit $\boldsymbol\beta_0$, and $\chi^2_{|S|}$ the
[chi-squared distribution](../terms/chi-square-distribution.md) with $|S|$ [degrees of freedom](../terms/degrees-of-freedom.md). Wald measures how far
the estimate is from 0, the LRT how much higher the log-likelihood climbs, and
the score test how steep the log-likelihood is at the null.

Under $H_0$ all three are approximately $\chi^2_{|S|}$ (the $\dot\sim$ in older texts). They agree asymptotically but not in finite
samples: **prefer the LRT**, which is invariant to reparameterisation and far
better behaved under near-separation, where the [Wald test](../terms/wald-and-likelihood-ratio-tests.md) can lose power
entirely (the Hauck-Donner effect).

**[Deviance](../terms/deviance.md).**

$$D = 2\big(\ell_{\text{saturated}} - \ell_{\text{model}}\big). \tag{13.12}$$

where $D$ is the deviance, $\ell_{\text{model}}$ the maximised log-likelihood
of the fitted model, and $\ell_{\text{saturated}}$ that of a model with one
parameter per observation, which reproduces every $y_i$ exactly. $D$ is the
GLM version of the [residual](../terms/residual.md) sum of squares: for a normal model with known
$\sigma^2$, $D = \mathrm{RSS}/\sigma^2$. Deviance residuals
$d_i = \operatorname{sign}(y_i - \hat\mu_i)\sqrt{D_i}$, where $D_i$ is
observation $i$'s share of $D = \sum_i D_i$, are the right residuals to plot
for a GLM; raw residuals are [heteroscedastic](../terms/heteroscedasticity.md) by
construction.

## Decision rules

1. Choose the family from the outcome's support and mean-variance relationship
   (3.6), and the link from the [estimand](../terms/estimand.md) you want to report.
2. Counts with varying exposure require an offset (13.8), always.
3. Check (13.9). Overdispersed counts modelled as Poisson produce dramatically
   anticonservative [p-values](../terms/p-value.md).
4. Report both scales: the odds/rate ratio *and* a predicted probability or rate
   at meaningful covariate values.

## Why this topic matters

Extend regression to outcomes whose variance and range make Gaussian models unsuitable. This module provides the conceptual basis for logistic regression, count models, differential expression, differential abundance, and rate modelling.

### What it covers

- Exponential-family distributions, [link functions](../terms/link-function.md), linear predictors, and likelihood.
- Logistic regression for binary outcomes.
- Binomial regression for proportions with known denominators.
- Poisson regression for event counts and rates.
- Negative-binomial regression for overdispersed counts.
- Offsets for exposure time, library size, or sampling effort.
- [Multinomial](../terms/multinomial-distribution.md) and ordinal regression.
- Zero-inflated and hurdle models.
- Deviance, likelihood-ratio, Wald, and score tests.
- Dispersion, residuals, [calibration](../terms/calibration.md), separation, and [overfitting](../terms/overfitting.md).
- Effect interpretation on link and response scales.

### Data to practise on

- Disease status or response/no-response outcomes.
- Mutation counts per genomic region with callable-bases offsets.
- RNA-seq and CRISPR-screen counts.
- Cell counts or microbial counts per sample.
- Ordinal pathology scores.

### What you should be able to decide

- Match the distribution and link to the outcome and estimand.
- Distinguish counts from rates and include appropriate offsets.
- Interpret odds ratios, rate ratios, and predicted probabilities correctly.
- Detect overdispersion and choose a negative-binomial or quasi-likelihood approach when needed.

## Sources

- Firth D (1993). Bias reduction of maximum likelihood estimates. *Biometrika* 80(1):27-38. [doi](https://doi.org/10.1093/biomet/80.1.27)
- Greenland S, Pearl J, Robins JM (1999). Confounding and collapsibility in causal inference. *Statistical Science* 14(1):29-46. [doi](https://doi.org/10.1214/ss/1009211805)
- Hauck WW, Donner A (1977). Wald's test as applied to hypotheses in logit analysis. *Journal of the American Statistical Association* 72(360a):851-853. [doi](https://doi.org/10.1080/01621459.1977.10479969)
- Heinze G, Schemper M (2002). A solution to the problem of separation in logistic regression. *Statistics in Medicine* 21(16):2409-2419. [doi](https://doi.org/10.1002/sim.1047)
- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
- Nelder JA, Wedderburn RWM (1972). Generalized linear models. *Journal of the Royal Statistical Society A* 135(3):370-384. [doi](https://doi.org/10.2307/2344614)
- Norton EC, Dowd BE (2018). Log odds and the interpretation of logit models. *Health Services Research* 53(2):859-878. [doi](https://doi.org/10.1111/1475-6773.12712)
- Townes FW, Hicks SC, Aryee MJ, Irizarry RA (2019). Feature selection and dimension reduction for single-cell RNA-Seq based on a multinomial model. *Genome Biology* 20:295. [doi](https://doi.org/10.1186/s13059-019-1861-6)
- Zhang J, Yu KF (1998). What's the relative risk? A method of correcting the odds ratio in cohort studies of common outcomes. *JAMA* 280(19):1690-1691. [doi](https://doi.org/10.1001/jama.280.19.1690)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 12: ANOVA, factorial designs, and contrasts](topic-12-anova-factorial-designs-and-contrasts.md) | Next: [Topic 48: Choosing a model, and ordered outcomes](topic-48-choosing-a-model-and-ordered-outcomes.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
