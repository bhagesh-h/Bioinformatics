# 0.6 Estimates, standard errors, and why averaging works

**Notebook:** `F4` [Python](../../statsPy/notebooks/foundations/F4_estimates_and_standard_errors.ipynb) | [R](../../statsR/notebooks/foundations/F4_estimates_and_standard_errors.Rmd), step 4 of 74 in the [reading order](../guide/reading-order.md).

You compute $\bar{y} = 12.4$ from six mice. What is that number *worth*?

An **[estimator](../terms/estimator.md)** is the recipe ("take the average of
the [sample](../terms/sample.md)", eq. (0.1)). An **[estimate](../terms/estimate.md)** is the number
that recipe produced this time (12.4). The distinction matters because the
recipe has properties and the number does not.

## The sampling distribution

Here is the idea everything else rests on. Imagine repeating your entire
experiment thousands of times, each with six fresh mice, computing $\bar{y}$
each time. Those thousands of averages form a [distribution](../terms/distribution.md): the
**[sampling distribution](../terms/sampling-distribution.md)** of the [mean](../terms/mean.md).

![Building a sampling distribution](../figures/glossary/sampling_distribution.png)

You never observe it. You get one draw from it. But its *properties* are
exactly what "how much should I trust 12.4?" means, and remarkably, they can be
worked out from a single sample.

## Why averaging makes an estimate more precise

This is where eqs. (0.14) and (0.15) pay off. Let $Y_1, \dots, Y_n$ be $n$
[independent observations](../terms/independence-of-observations.md), each with [variance](../terms/variance.md) $\sigma^2$. The mean
$\bar{Y} = \frac{1}{n}(Y_1 + \dots + Y_n)$ is a sum multiplied by the constant
$a = 1/n$, so

$$\operatorname{Var}(\bar{Y}) = \frac{1}{n^2}\operatorname{Var}(Y_1 + \dots + Y_n) = \frac{1}{n^2}\big(\underbrace{\sigma^2 + \dots + \sigma^2}_{n \text{ terms}}\big) = \frac{\sigma^2}{n} \tag{0.27}$$

The first step is eq. (0.14) with $a = 1/n$; the second is eq. (0.15) with every
[covariance](../terms/covariance.md) equal to zero because the observations are independent. Averaging
$n$ independent values divides the variance by $n$: the noise partially
cancels. You can see it happen by averaging more and more values:

![Averages of more values vary less](../figures/stats/averaging_cancels.png)

## The standard error

The [standard deviation](../terms/standard-deviation.md) of the sampling distribution is called the
**[standard error](../terms/standard-error.md)**. Taking the square root of
eq. (0.27):

$$\mathrm{SE}(\bar{y}) = \frac{\sigma}{\sqrt{n}} \tag{0.28}$$

where $\sigma$ is the standard deviation of individual observations and $n$ the
number of **independent** [units](../terms/unit.md). Since $\sigma$ is unknown, we use the
sample's own spread $s$ from eq. (0.13):

$$\widehat{\mathrm{SE}}(\bar{y}) = \frac{s}{\sqrt{n}} \tag{0.29}$$

where the hat marks it as an estimate. With $s = 4$ g and $n = 16$ mice,
$\widehat{\mathrm{SE}} = 4/4 = 1$ g.

> **Standard deviation and standard error are different things and are
> constantly confused.**
>
> * **$s$ (standard deviation)** describes how much *individual mice* vary. It
>   does not shrink as you collect more data: mice are as [variable](../terms/variable.md) as they are.
> * **$\mathrm{SE}$ (standard error)** describes how much *your estimate* would
>   vary across repeat experiments. It shrinks as $\sqrt{n}$.
>
> Use SD to describe your sample. Use SE to say how precisely you know a
> quantity.

Here is the difference on one dataset. The same ten control and ten treated
values are drawn four ways: as raw points, and as bars with three different
error bars.

![SD, SE and CI error bars on the same data](../figures/glossary/sd_vs_se.png)

In the figure, the SD bars (panel 2) are $\sqrt{10} \approx 3.2$ times longer
than the SE bars (panel 3), and the 95% [confidence interval](../terms/confidence-interval.md) (panel 4, §0.7) is
different again. **An unlabelled error bar could be any of the three**, which
is why a figure caption must always say which it is.

**The $\sqrt{n}$ is the tyranny of statistics.** To halve your uncertainty you
must *quadruple* your sample. To improve tenfold you need a hundred times the
data. This is why powerful studies are expensive, and why gains from better
design usually beat gains from more samples.

## Two theorems that make it work

**The [law of large numbers](../terms/law-of-large-numbers.md):** as $n$
grows, the sample mean settles on the [population](../terms/population.md) mean,

$$\bar{Y}_n \longrightarrow \mu \quad \text{as } n \to \infty \tag{0.30}$$

where $\bar{Y}_n$ is the mean of the first $n$ observations. It is the sample
version of the coin-flip figure in §0.4, and eq. (0.27) says how fast: the
spread around $\mu$ shrinks like $\sigma/\sqrt{n}$.

**The [central limit theorem](../terms/central-limit-theorem.md):** as $n$
grows, the *shape* of the sampling distribution of $\bar{Y}$ becomes
**normal**, whatever shape the original data had:

$$\frac{\bar{Y} - \mu}{\sigma / \sqrt{n}} \ \xrightarrow{\ d\ }\ \mathcal{N}(0, 1) \tag{0.31}$$

where $\xrightarrow{d}$ means "its distribution gets closer and closer to", and
$\mathcal{N}(0, 1)$ is the normal with mean 0 and SD 1. Averages of [skewed](../terms/skewness.md),
lumpy, ugly data are still approximately bell-shaped. Below, the raw values are
strongly skewed, yet averages of 30 of them are nearly normal:

![The central limit theorem](../figures/glossary/clt.png)

This is why the [normal distribution](../terms/normal-distribution.md) is everywhere in inference, and why methods
based on it work far more often than they have any right to. But how large $n$
must be depends on how skewed the data are: "n = 30 is enough" is folklore.

## Proving the surprising claim of §0.3

§0.3 claimed that precision depends on $n$ and hardly at all on the fraction
$n/N$ of the population sampled. When you sample without replacement from a
finite population of size $N$, eq. (0.28) gains one factor:

$$\mathrm{SE}(\bar{y}) = \frac{\sigma}{\sqrt{n}}\sqrt{\frac{N - n}{N - 1}} \tag{0.32}$$

where the square root is the *finite population correction*. For 1,000 people
from the United States ($N = 3.3 \times 10^8$) it is 0.999998; from Iceland
($N = 400{,}000$) it is 0.9988. Both standard errors are essentially
$\sigma/\sqrt{1000}$: $n$ is what matters.

![Precision depends on n, not n/N](../figures/stats/n_not_fraction.png)

## When the observations are not independent

Eq. (0.27) used one assumption: every covariance in eq. (0.15) is zero. If each
unit contributes $m$ correlated measurements (cells from one mouse), each pair
within a unit has [correlation](../terms/correlation.md) $\rho$ (Greek "rho", the
**[intraclass correlation](../terms/intraclass-correlation.md)**), and the
covariance terms no longer vanish:

$$\operatorname{Var}(\bar{Y}) = \frac{\sigma^2}{n m}\big[1 + (m - 1)\rho\big] \tag{0.33}$$

where $n$ is the number of units, $m$ the measurements per unit, and
$1 + (m - 1)\rho$ the **[design effect](../terms/design-effect.md)**. If you
ignore it and use $s/\sqrt{nm}$, your standard error is too small by the square
root of the design effect: with $m = 20$ cells per mouse and $\rho = 0.3$, too
small by a factor of $\sqrt{6.7} = 2.6$.

![How dependence inflates the standard error](../figures/stats/dependence_se.png)

You get an SE that is too small, a confidence interval that is too narrow, and a
[p-value](../terms/p-value.md) that is too small. Topic 1 develops this fully.

## Sources

- Cumming G, Fidler F, Vaux DL (2007). Error bars in experimental biology. *Journal of Cell Biology* 177(1):7-11. [doi](https://doi.org/10.1083/jcb.200611141)
- Efron B, Tibshirani R (1986). Bootstrap methods for standard errors, confidence intervals, and other measures of statistical accuracy. *Statistical Science* 1(1):54-75. [doi](https://doi.org/10.1214/ss/1177013815)
- Lumley T, Diehr P, Emerson S, Chen L (2002). The importance of the normality assumption in large public health data sets. *Annual Review of Public Health* 23:151-169. [doi](https://doi.org/10.1146/annurev.publhealth.23.100901.140546)
- Nagele P (2003). Misuse of standard error of the mean (SEM) when reporting variability of a sample. A critical evaluation of four anaesthesia journals. *British Journal of Anaesthesia* 90(4):514-516. [doi](https://doi.org/10.1093/bja/aeg087)

<!-- BEGIN crossref:nav -->
---

Previous: [0.5 Distributions](basics-05-distributions.md) | Next: [0.7 Confidence intervals](basics-07-confidence-intervals.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
