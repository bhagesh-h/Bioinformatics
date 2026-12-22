# Topic 51: Mixtures, the EM algorithm, and information

**Notebook:** `51` [Python](../../statsPy/notebooks/core/51_mixtures_and_information.ipynb) | [R](../../statsR/notebooks/core/51_mixtures_and_information.Rmd), step 32 of 72 in the [reading order](../guide/reading-order.md).

## The question

How do you find hidden groups in a variable with several humps (a marker
that is on in some cells and off in others), and how do you measure
uncertainty, the difference between two distributions, and dependence of
any shape?

## Key equations

**[Gaussian](../terms/normal-distribution.md) mixture.**

$$f(y) = \sum_{k=1}^{K} \pi_k\, \phi(y;\, \mu_k, \sigma_k^2), \qquad \sum_k \pi_k = 1. \tag{51.1}$$

where $\pi_k$ is the share of component $k$ and $\phi$ the normal density
with mean $\mu_k$ and [variance](../terms/variance.md) $\sigma_k^2$. The model has $3K - 1$ free
parameters; choose $K$ with [BIC](../terms/aic-and-bic.md) (eq. (48.2)).

**[EM algorithm](../terms/mixture-model-and-em.md).** Alternate

$$\gamma_{ik} = \frac{\pi_k\,\phi(y_i; \mu_k, \sigma_k^2)}{\sum_{l}\pi_l\,\phi(y_i; \mu_l, \sigma_l^2)}, \qquad \pi_k = \frac{\sum_i \gamma_{ik}}{n}, \quad \mu_k = \frac{\sum_i \gamma_{ik} y_i}{\sum_i \gamma_{ik}}, \quad \sigma_k^2 = \frac{\sum_i \gamma_{ik}(y_i - \mu_k)^2}{\sum_i \gamma_{ik}}. \tag{51.2}$$

where $\gamma_{ik}$ (E-step) is the [posterior](../terms/prior-and-posterior.md) probability that observation
$i$ belongs to component $k$, and the M-step updates are weighted by it.
Each iteration does not decrease the log-likelihood; it can converge to a
local maximum, so use several starts. Component labels are arbitrary
(label switching).

**[Entropy](../terms/entropy.md).**

$$H(X) = -\sum_x p(x) \log_2 p(x). \tag{51.3}$$

where $p(x)$ is the probability of outcome $x$, in bits.

**Normalised methylome entropy** over $N$ [CpGs](../terms/cpg.md) with methylation levels
$\beta_j$:

$$H_{\text{methylome}} = \frac{1}{N}\sum_{j=1}^{N} \Big[-\beta_j \log_2 \beta_j - (1 - \beta_j)\log_2(1 - \beta_j)\Big]. \tag{51.4}$$

where each term is 0 for $\beta_j \in \{0, 1\}$ and 1 for $\beta_j = 0.5$.

**[Kullback-Leibler divergence](../terms/kullback-leibler-divergence.md).**

$$D_{\text{KL}}(p \,\|\, q) = \sum_x p(x) \log\frac{p(x)}{q(x)} \ \ge\ 0. \tag{51.5}$$

where $p$ and $q$ are distributions on the same outcomes. It is the expected
log-likelihood ratio under $p$, zero only if $p = q$, and not symmetric.
[Maximum likelihood](../terms/likelihood-and-maximum-likelihood.md) minimises $D_{\text{KL}}$ from the data distribution to
the model.

**[Mutual information](../terms/mutual-information.md).**

$$I(X; Y) = \sum_{x, y} p(x, y) \log_2\frac{p(x, y)}{p(x)\,p(y)} = D_{\text{KL}}\big(p(x, y) \,\|\, p(x)p(y)\big). \tag{51.6}$$

where $p(x, y)$ is the joint and $p(x)$, $p(y)$ the marginal
distributions. $I = 0$ if and only if $X$ and $Y$ are independent. Binned
estimates are [biased](../terms/bias.md) upwards; compare with permuted data.

## Decision rules

1. For a marker with several humps, fit a mixture and report
   responsibilities rather than hard gates; pick $K$ with BIC.
2. Run EM from several starts and sort components by a parameter.
3. Use mutual information (with a [permutation](../terms/permutation-test.md) null) when dependence may be
   non-linear; use [correlation](../terms/correlation.md) when you want the strength of a straight-line
   trend.

## Why this topic matters

**The decision it supports:** EM for hidden groups; entropy, KL, mutual information.

**What goes wrong without it:** Hard gates; missed non-linear dependence.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 18: Distances, clustering, and embeddings](topic-18-distances-clustering-and-embeddings.md) | Next: [Topic 19: Batch effects and unwanted variation](topic-19-batch-effects-and-unwanted-variation.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
