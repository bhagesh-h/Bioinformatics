# Topic 4: Probability models and sampling distributions

**Notebook:** `04` [Python](../../statsPy/notebooks/core/04_probability_and_sampling.ipynb) | [R](../../statsR/notebooks/core/04_probability_and_sampling.Rmd), step 12 of 74 in the [reading order](../guide/reading-order.md).

## The question

Where does a [standard error](../terms/standard-error.md) come from? Every reported uncertainty is a
consequence of an assumed data-generating process; name it.

## Key equations

**[Expectation](../terms/expected-value.md) and [variance](../terms/variance.md) rules.** For constants $a, b$ and random $X, Y$:

$$\mathbb{E}[aX + bY] = a\mathbb{E}[X] + b\mathbb{E}[Y], \tag{4.1}$$

$$\operatorname{Var}(aX + bY) = a^2\operatorname{Var}(X) + b^2\operatorname{Var}(Y) + 2ab\operatorname{Cov}(X,Y). \tag{4.2}$$

where $X$ and $Y$ are [random variables](../terms/random-variable.md), $a$ and $b$ fixed numbers, $\mathbb{E}$
the expected value, and $\operatorname{Cov}(X,Y)$ their [covariance](../terms/covariance.md) (10.1). (4.1)
says averages pass through sums; (4.2) that variances do not, unless the
covariance is 0.

Equation (4.2) is the reason paired designs are powerful: for a difference
$D = Y_{\text{post}} - Y_{\text{pre}}$ with [correlation](../terms/correlation.md) $r$ between the members
of a pair,

$$\operatorname{Var}(D) = \sigma^2_{\text{post}} + \sigma^2_{\text{pre}} - 2r\,\sigma_{\text{post}}\sigma_{\text{pre}}
\;\xrightarrow{\ \sigma_{\text{pre}}=\sigma_{\text{post}}=\sigma\ }\; 2\sigma^2(1-r). \tag{4.3}$$

With $r = 0.8$, pairing cuts the variance of the estimated effect by a factor of
5 relative to an unpaired comparison of the same $2n$ measurements.

**The law of total variance** decomposes hierarchy:

$$\operatorname{Var}(Y) = \underbrace{\mathbb{E}\big[\operatorname{Var}(Y \mid Z)\big]}_{\text{within-group}}
+ \underbrace{\operatorname{Var}\big(\mathbb{E}[Y \mid Z]\big)}_{\text{between-group}}. \tag{4.4}$$

where $Z$ is the grouping variable (for example which donor a cell came from),
$\operatorname{Var}(Y \mid Z)$ the variance of $Y$ inside one group, its average
$\mathbb{E}[\operatorname{Var}(Y \mid Z)]$ the typical within-group spread, and
$\mathbb{E}[Y \mid Z]$ the group mean, whose variance across groups is the
between-group spread. It is (0.22) with the rate $\Lambda$ replaced by any
grouping $Z$.

This is the formal statement behind (1.4)-(1.5) and behind every variance
component in a [mixed model](../terms/mixed-model.md).

**[Central limit theorem](../terms/central-limit-theorem.md).** For i.i.d. $Y_i$ with mean $\mu$ and finite variance
$\sigma^2$,

$$\sqrt{n}\,\frac{\bar{Y}_n - \mu}{\sigma} \stackrel{d}{\to} \mathcal{N}(0,1). \tag{4.5}$$

The CLT is a statement about the *[sampling distribution](../terms/sampling-distribution.md) of the mean*, not about
the data. Normality of [residuals](../terms/residual.md) is never required for the validity of a
large-sample t-interval; it is required for exactness in small samples.
The Berry-Esseen theorem quantifies the approximation error:

$$\sup_t \Big| \Pr\Big(\tfrac{\sqrt{n}(\bar Y_n - \mu)}{\sigma} \le t\Big) - \Phi(t)\Big|
\le \frac{C\,\mathbb{E}|Y - \mu|^3}{\sigma^3\sqrt{n}}, \quad C < 0.4748. \tag{4.6}$$

where $\bar Y_n$ is the mean of $n$ observations,
$\sqrt n(\bar Y_n - \mu)/\sigma$ its [z-score](../terms/standard-normal-and-z-score.md), $\Phi(t)$ the standard normal cdf at
$t$, $\sup_t$ the largest gap over all $t$, $\mathbb{E}|Y-\mu|^3$ the third
absolute central moment (large when the distribution is [skewed](../terms/skewness.md) or has heavy
tails), and $C$ a universal constant proven to be below 0.4748. The left side
is how far the true distribution of the z-score is from the normal curve.

Convergence is $O(n^{-1/2})$ and degrades with skewness - which is precisely
the situation for low-count genes, cytokine concentrations, and rare taxa.

**The key discrete distributions.**

*[Poisson](../terms/poisson-distribution.md)*, the model for counts with no extra variability:

$$\Pr(Y = y) = \frac{\lambda^y e^{-\lambda}}{y!}, \quad
\mathbb{E}[Y] = \operatorname{Var}(Y) = \lambda. \tag{4.7}$$

where $y = 0, 1, 2, \dots$ is a count, $\lambda$ (lambda) the expected count,
and $y! = y(y-1)\cdots 1$ with $0! = 1$. This is (0.20) again.

*[Negative binomial](../terms/negative-binomial-distribution.md)* as a gamma-Poisson mixture. If $Y \mid \Lambda \sim \text{Poisson}(\Lambda)$
and $\Lambda \sim \text{Gamma}(\text{shape}=1/\phi, \text{scale}=\mu\phi)$, then
marginally

$$\Pr(Y=y) = \frac{\Gamma(y + 1/\phi)}{\Gamma(1/\phi)\, y!}
\left(\frac{1}{1+\mu\phi}\right)^{1/\phi}\!\left(\frac{\mu\phi}{1+\mu\phi}\right)^{y}, \tag{4.8}$$

where $\Lambda$ is one sample's unobserved true rate, $\Gamma(\cdot)$ the gamma
function ($\Gamma(k+1) = k!$), $\mu$ the mean count, and $\phi$ (phi) the
[dispersion](../terms/dispersion.md). Writing $r = 1/\phi$ turns (4.8) into (0.21).

The negative binomial has the mean-variance relationship that defines all of count-based omics:

$$\mathbb{E}[Y] = \mu, \qquad \operatorname{Var}(Y) = \mu + \phi\mu^2. \tag{4.9}$$

where $\mu$ is the mean count and $\phi$ the dispersion: the variance is the
Poisson part $\mu$ plus the biological part $\phi\mu^2$.

![Gamma-Poisson mixture](../figures/topics/t04_gamma_poisson.png)

*The negative binomial built in two steps: every mouse gets its own rate (left), then reads are counted from that rate (right). The total variance is the Poisson part plus the between-mouse part, $10 + 50 = 60$.*

Deriving (4.9) from (4.4) takes one line and is worth doing once:
$\operatorname{Var}(Y) = \mathbb{E}[\operatorname{Var}(Y\mid\Lambda)] + \operatorname{Var}(\mathbb{E}[Y\mid\Lambda])
= \mathbb{E}[\Lambda] + \operatorname{Var}(\Lambda) = \mu + \phi\mu^2$.
The parameter $\phi$ (the **dispersion**; `edgeR` reports $\sqrt{\phi}$ as the
biological [coefficient of variation](../terms/coefficient-of-variation.md)) captures donor-to-donor variability that
Poisson sampling cannot produce. Technical resequencing of one library is
Poisson; biological replicates are not.

*[Binomial](../terms/binomial-distribution.md) and [beta-binomial](../terms/beta-binomial-distribution.md).* For $y$ successes in $N$ trials with probability
$\pi$: $\operatorname{Var}(Y) = N\pi(1-\pi)$. Allowing $\pi \sim \text{Beta}(a,b)$
gives [overdispersion](../terms/overdispersion.md) with $\operatorname{Var}(Y) = N\pi(1-\pi)\big(1 + (N-1)\rho\big)$,
the same design-effect structure as (1.8). Bisulfite-sequencing methylation
counts and "positive cells out of total cells" both need this.

**[Likelihood](../terms/likelihood-and-maximum-likelihood.md), score, information.** With log-likelihood $\ell(\theta)$:

$$U(\theta) = \frac{\partial \ell}{\partial\theta}, \qquad
\mathcal{I}(\theta) = -\mathbb{E}\!\left[\frac{\partial^2 \ell}{\partial\theta^2}\right], \tag{4.10}$$

and under regularity the MLE satisfies

$$\sqrt{n}(\hat\theta - \theta) \stackrel{d}{\to} \mathcal{N}\big(0, \mathcal{I}_1(\theta)^{-1}\big),
\qquad \widehat{\operatorname{Var}}(\hat\theta) \approx \mathcal{I}(\hat\theta)^{-1}. \tag{4.11}$$

where $\theta$ is the parameter, $\ell(\theta) = \log L(\theta)$ the
log-likelihood, $U(\theta)$ the *score* (the slope of $\ell$; zero at the MLE
$\hat\theta$), $\mathcal{I}(\theta)$ the *Fisher information* (the expected
curvature of $\ell$; a sharply peaked likelihood has large information and a
small SE), $\mathcal{I}_1$ the information in one observation (so
$\mathcal{I} = n\,\mathcal{I}_1$ for i.i.d. data), and $\stackrel{d}{\to}$
"has a distribution that approaches". Example: for a Poisson mean,
$\mathcal{I}_1(\lambda) = 1/\lambda$, so $\widehat{\operatorname{Var}}(\hat\lambda) = \hat\lambda/n$.

Every Wald standard error printed by `glm`, `lm`, `coxph`, `DESeq2` and
`statsmodels` is (4.11) evaluated at the estimate. The **Cramér-Rao bound**
says no unbiased [estimator](../terms/estimator.md) can beat $\mathcal{I}(\theta)^{-1}$.

**[Monte Carlo](../terms/monte-carlo-simulation.md) and [permutation](../terms/permutation-test.md).** If $T$ is a statistic and $\pi$ ranges over a
group of label permutations under which the null makes the data exchangeable,
the exact [p-value](../terms/p-value.md) from $B$ random permutations is

$$\hat{p} = \frac{1 + \sum_{b=1}^{B}\mathbb{1}\{T(\pi_b(\mathbf{y})) \ge T_{\text{obs}}\}}{B + 1}. \tag{4.12}$$

The $+1$ in both numerator and denominator is not a fudge: it includes the
observed labelling in the reference set and is what makes $\hat p$ a valid
p-value ($\Pr(\hat p \le \alpha) \le \alpha$) for finite $B$. Omitting it can
produce $\hat p = 0$, which is never a valid p-value. The minimum attainable
p-value is $1/(B+1)$ - so $B \ge 999$ if you want to reach $0.001$.

## Decision rules

1. Name the distribution and the source of randomness before computing a
   standard error.
2. Check overdispersion: if $s^2 \gg \bar y$ for counts, Poisson inference will
   be anticonservative - often dramatically.
3. Prefer permutation when the design justifies exchangeability and $n$ is too
   small for (4.5); prefer likelihood when a parametric mean-variance model is
   credible and $G$ is large enough to borrow strength (Topic 33).

## Why this topic matters

Learn the probability distributions underlying common bioinformatics models. Focus on why standard errors and likelihoods change across continuous measurements, counts, binary outcomes, proportions, and survival times.

### What it covers

- Random variables, parameters, estimators, statistics, and likelihood.
- [Bernoulli](../terms/bernoulli-distribution.md), binomial, [multinomial](../terms/multinomial-distribution.md), Poisson, negative-binomial, normal, [log-normal](../terms/log-normal-distribution.md), beta, gamma, and [zero-inflated](../terms/zero-inflation.md) distributions.
- Expectation, variance, covariance, [conditional probability](../terms/conditional-probability.md), and [independence](../terms/independence-of-observations.md).
- Sampling distributions, [law of large numbers](../terms/law-of-large-numbers.md), and central limit theorem.
- Overdispersion and underdispersion.
- Mixtures, latent variables, [censoring](../terms/censoring.md), and truncation.
- Frequentist probability versus Bayesian probability.
- Monte Carlo reasoning and permutation null distributions.

### Data to practise on

- RNA-seq counts for Poisson versus negative-binomial thinking.
- Mutation presence/absence for Bernoulli models.
- [Allele](../terms/allele.md) counts for binomial models.
- Protein intensities for normal or log-normal models.
- Cell-type counts across samples for multinomial or count models.

### What you should be able to decide

- Match the outcome to a plausible distribution.
- Recognize when variance exceeds the mean and a Poisson model is inadequate.
- Understand what assumptions produce a reported standard error.

## Sources

- Phipson B, Smyth GK (2010). Permutation P-values should never be zero: calculating exact P-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular Biology* 9:39. [doi](https://doi.org/10.2202/1544-6115.1585)
- Robinson MD, Smyth GK (2007). Moderated statistical tests for assessing differences in tag abundance. *Bioinformatics* 23(21):2881-2887. [doi](https://doi.org/10.1093/bioinformatics/btm453)
- Shevtsova I (2011). On the absolute constants in the Berry-Esseen type inequalities for identically distributed summands. *arXiv* 1111.6554. [doi](https://doi.org/10.48550/arXiv.1111.6554)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 3: Exploratory data analysis](topic-3-exploratory-data-analysis.md) | Next: [Topic 5: Estimation, effect sizes, and confidence intervals](topic-5-estimation-effect-sizes-and-confidence-intervals.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
