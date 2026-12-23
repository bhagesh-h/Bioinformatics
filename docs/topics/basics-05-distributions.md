# 0.5 Distributions

**Notebook:** `F3` [Python](../../statsPy/notebooks/foundations/F3_distributions.ipynb) | [R](../../statsR/notebooks/foundations/F3_distributions.Rmd), step 3 of 74 in the [reading order](../guide/reading-order.md).

A **[distribution](../terms/distribution.md)** describes which values a
[variable](../terms/variable.md) takes and how often. It is the full picture, of which the [mean](../terms/mean.md) and
[standard deviation](../terms/standard-deviation.md) are two summaries.

You can see a distribution in your data as a
**[histogram](../terms/histogram.md)**. The idealised, infinite-population
version is a mathematical curve, and a handful of these curves describe most
biological measurements. You do not need to memorise them, but each one is
written out below, because a formula is what tells you *where the shape comes
from*: which situation produces which shape, which in turn determines the right
method.

## Three ways to write a distribution

For a variable that takes separate values (a count), the distribution is a list
of probabilities, the *[probability](../terms/probability.md) mass function* (pmf). For a continuous
variable, the probability of any exact value is zero, so the distribution is a
curve, the *probability density function* (pdf), whose **area** over a range is
the probability of landing in that range. Either can be summarised by the
*cumulative distribution function* (cdf), the chance of being at or below a
value:

$$p(y) = P(Y = y) \quad\text{(pmf)};\qquad P(a \le Y \le b) = \int_a^b f(y)\,dy \quad\text{(pdf)};\qquad F(y) = P(Y \le y) \quad\text{(cdf)} \tag{0.17}$$

where $y$ is a possible value, $a$ and $b$ are the ends of a range, $f$ is the
density, $\int_a^b f(y)\,dy$ means "the area under $f$ between $a$ and $b$", and
$F$ is the cdf, a running total of probability from the left that climbs from 0
to 1.
The pmf adds up to 1 and the pdf has total area 1, by eq. (0.5).

![pmf, pdf and cdf](../figures/glossary/distribution.png)

## The ones that matter

**[Normal](../terms/normal-distribution.md)** (Gaussian, "bell curve").
Symmetric, centred at $\mu$, with spread $\sigma$:

$$f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(y - \mu)^2}{2\sigma^2}\right),\qquad E[Y] = \mu,\quad \operatorname{Var}(Y) = \sigma^2 \tag{0.18}$$

where $\mu$ is the centre, $\sigma$ the standard deviation, $\pi \approx 3.14159$,
and $\exp(z) = e^{z}$ with $e \approx 2.718$. The shape comes from the
$-(y - \mu)^2$ in the exponent: the density falls off with the *square* of the
[distance](../terms/distance.md) from the centre, which is why the tails are thin. Written
$Y \sim \mathcal{N}(\mu, \sigma^2)$, where "$\sim$" means "is distributed as".
Roughly 68% of values fall within one $\sigma$ of the mean, 95% within two,
99.7% within three:

![The normal distribution](../figures/glossary/normal.png)

It appears constantly for a deep reason (§0.6), not because biology is
intrinsically bell-shaped. Heights, log-expression values and measurement
errors are often close to normal. Raw counts and concentrations usually are not.

**[Binomial](../terms/binomial-distribution.md).** The number of successes in
$n$ independent yes/no trials, each with the same success probability $\pi$:
how many of 50 patients respond, how many of 200 cells are positive.

$$P(Y = k) = \binom{n}{k}\pi^{k}(1 - \pi)^{n - k},\qquad E[Y] = n\pi,\quad \operatorname{Var}(Y) = n\pi(1 - \pi) \tag{0.19}$$

where $k$ is the number of successes ($0 \le k \le n$), $\pi$ here is a
probability (not 3.14159), and $\binom{n}{k} = \frac{n!}{k!\,(n-k)!}$ ("$n$
choose $k$") counts the ways of choosing which $k$ of the $n$ trials succeed,
with $n! = n \times (n - 1) \times \dots \times 1$. The formula reads: *pick
which $k$ trials succeed, times the chance those $k$ succeed, times the chance
the other $n - k$ fail.* With $n = 10$ cells and $\pi = 0.3$,
$P(Y = 3) = 120 \times 0.3^3 \times 0.7^7 = 0.267$.

![Binomial](../figures/glossary/binomial.png)

**[Poisson](../terms/poisson-distribution.md).** The number of [events](../terms/event.md) in a
fixed window when events happen independently at a constant rate: reads from a
gene in repeated sequencing of the *same* library, mutations per megabase,
colonies per plate.

$$P(Y = k) = \frac{e^{-\lambda}\lambda^{k}}{k!},\qquad E[Y] = \operatorname{Var}(Y) = \lambda \tag{0.20}$$

where $\lambda$ ("lambda") is the average number of events per window and
$k = 0, 1, 2, \dots$. Its defining and very restrictive property is that **the
[variance](../terms/variance.md) equals the mean**: a gene averaging 4 reads has variance 4, SD 2. With
$\lambda = 4$, $P(Y = 0) = e^{-4} = 0.018$ and $P(Y = 2) = e^{-4} \times 16/2 = 0.147$.

![Poisson](../figures/glossary/poisson.png)

**[Negative binomial](../terms/negative-binomial-distribution.md).** Real
biological count data are almost always more variable than the Poisson allows,
because mice, patients and cultures genuinely differ: each [sample](../terms/sample.md) has its *own*
rate. This extra spread is called
**[overdispersion](../terms/overdispersion.md)**. The negative binomial adds
one [parameter](../terms/parameter.md), the **[dispersion](../terms/dispersion.md)** $\phi$, to absorb
it, and is the workhorse of RNA-seq (Topic 20):

$$P(Y = k) = \frac{\Gamma(k + r)}{\Gamma(r)\,k!}\left(\frac{r}{r + \mu}\right)^{r}\left(\frac{\mu}{r + \mu}\right)^{k},\qquad r = \frac{1}{\phi},\qquad E[Y] = \mu,\quad \operatorname{Var}(Y) = \mu + \phi\mu^{2} \tag{0.21}$$

where $\mu$ is the mean count, $\phi \ge 0$ the dispersion ($\phi = 0$ gives
back the Poisson), $r = 1/\phi$ the equivalent "size" parameter, and $\Gamma$
the gamma function, which extends the factorial to non-whole numbers
($\Gamma(r) = (r - 1)!$ when $r$ is a whole number).

Where the $\phi\mu^2$ comes from is worth seeing, because it is eq. (0.15)
again. Suppose each sample's true rate $\Lambda$ varies across biological
replicates with mean $\mu$ and variance $\phi\mu^2$, and given its rate the
count is Poisson. The total variance of a count splits into two parts:

$$\operatorname{Var}(Y) = \underbrace{E\big[\operatorname{Var}(Y \mid \Lambda)\big]}_{\text{Poisson counting noise} \,=\, \mu} + \underbrace{\operatorname{Var}\big(E[Y \mid \Lambda]\big)}_{\text{biological variation} \,=\, \phi\mu^2} \tag{0.22}$$

where $Y \mid \Lambda$ means "the count, for a given value of the rate". The
first term is the noise of counting molecules; the second is real differences
between animals. For a gene with $\mu = 10$ and $\phi = 0.5$: variance
$10 + 50 = 60$ (SD 7.7) against 10 (SD 3.2) for a Poisson, and $P(Y = 0)$ is
$0.028$ instead of $0.00005$. The extra zeros need no special "dropout"
explanation:

![Negative binomial versus Poisson](../figures/glossary/negative_binomial.png)

The right-hand panel is the signature to look for: in biological replicates the
variance grows like $\mu^2$, not like $\mu$.

**[Uniform](../terms/uniform-distribution.md).** Every value in a range
equally likely:

$$f(y) = \frac{1}{b - a}\quad\text{for } a \le y \le b \tag{0.23}$$

where $a$ and $b$ are the lowest and highest possible values. It matters for one
reason: **a [p-value](../terms/p-value.md) from a correct test, when there is genuinely no effect, is
uniform between 0 and 1** ($a = 0$, $b = 1$), so $P(p \le 0.05) = 0.05$. That
single fact is the basis of almost every diagnostic in this course: if your
p-values are not uniform under the null, something is wrong, and you can see it
in a histogram:

![p-values under the null are uniform](../figures/stats/uniform_pvalues.png)

**[t](../terms/t-distribution.md), [chi-squared](../terms/chi-square-distribution.md), [F](../terms/f-distribution.md).**

These describe not measurements but *[test statistics](../terms/test-statistic.md)*: numbers computed from
samples. You meet them when testing, not when measuring. The one you meet first
is the **t distribution**, which is what you get when you standardise a sample
mean using the *estimated* standard deviation $s$ instead of the true $\sigma$:

$$T = \frac{\bar{y} - \mu}{s / \sqrt{n}} \ \sim\ t_{n - 1} \tag{0.24}$$

where $t_{n-1}$ is the t distribution with $n - 1$ [degrees of freedom](../terms/degrees-of-freedom.md) (for
normal data). Because $s$ is itself uncertain with few observations, $T$ is
more spread out than a [standard normal](../terms/standard-normal-and-z-score.md): its tails are heavier. That is precisely
what stops small studies from being over-confident, and it fades as $n$ grows:

![t versus normal](../figures/glossary/t_distribution.png)

The chi-squared distribution with $k$ degrees of freedom is the distribution of
a sum of $k$ squared standard normal values, and the F distribution is a ratio
of two chi-squared values; both are defined in full in the glossary and used
from Topic 6 on.

## Why shape matters

Reporting a mean and standard deviation for a strongly
**[skewed](../terms/skewness.md)** variable is misleading: most values sit
below the mean, and the mean is dragged by a few large ones. Gene expression,
concentrations and survival times are typically right-skewed, which is why so
much of biology is analysed on a **[log scale](../terms/log-transform.md)**:

$$y' = \log_2(y + c) \tag{0.25}$$

where $c$ is a small *pseudocount* (often 1) that keeps $\log(0)$, which is
undefined, out of the calculation. The logarithm turns multiplication into
addition, so a doubling is the same step (+1 on the $\log_2$ scale) wherever it
happens, and a long right tail becomes roughly symmetric:

![The log transform](../figures/glossary/log_transform.png)

If $\log Y$ is exactly normal with mean $\mu$ and SD $\sigma$, $Y$ is
**[log-normal](../terms/log-normal-distribution.md)**, and its [median](../terms/median.md) and
mean are different numbers:

$$\text{median}(Y) = e^{\mu},\qquad E[Y] = e^{\mu + \sigma^2/2} \tag{0.26}$$

With $\sigma = 0.9$ the mean is $e^{0.405} = 1.5$ times the median: the long
tail pulls the average up, and "the average expression" is not "the typical
expression".

## Sources

- Limpert E, Stahel WA, Abbt M (2001). Log-normal distributions across the sciences: keys and clues. *BioScience* 51(5):341-352. [doi](https://doi.org/10.1641/0006-3568%282001%29051%5B0341:LNDATS%5D2.0.CO%3B2)
- Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
- Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* 26(1):139-140. [doi](https://doi.org/10.1093/bioinformatics/btp616)

<!-- BEGIN crossref:nav -->
---

Previous: [0.4 Probability from scratch](basics-04-probability-from-scratch.md) | Next: [0.6 Estimates, standard errors, and why averaging works](basics-06-estimates-standard-errors-and-why-averaging-works.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
