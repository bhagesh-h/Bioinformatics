# 0.12 A little more maths: logs, slopes and matrices

**Notebook:** `F7` [Python](../../statsPy/notebooks/foundations/F7_maths_and_one_gene.ipynb) | [R](../../statsR/notebooks/foundations/F7_maths_and_one_gene.Rmd), step 7 of 74 in the [reading order](../guide/reading-order.md).

Three more pieces of maths appear throughout Topics 4 to 46.

**Logs turn ratios into differences.**

$$\log(ab) = \log a + \log b, \qquad \log_2\frac{a}{b} = \log_2 a - \log_2 b, \qquad 2^{\log_2 x} = x. \tag{0.44}$$

where $a, b, x > 0$ and $\log_2$ counts doublings. A doubling is $+1$ and a
halving $-1$ on the $\log_2$ scale, which is why [fold changes](../terms/fold-change-and-log-fold-change.md) are reported
there.

**Slopes.** The derivative of $f$ at $x$ is the slope of the curve there:

$$f'(x) = \lim_{h \to 0}\frac{f(x + h) - f(x)}{h}. \tag{0.45}$$

where $h$ is a small step. At a maximum the slope is zero, so maximum
[likelihood](../terms/likelihood-and-maximum-likelihood.md) [estimates](../terms/estimate.md) (Topic 4) solve $\ell'(\theta) = 0$; for [Poisson](../terms/poisson-distribution.md) counts
$y_1, \dots, y_n$ this gives $\hat\lambda = \bar y$.

**Vectors and matrices.**

$$\mathbf a^\top\mathbf b = \sum_j a_j b_j, \qquad (\mathbf X\boldsymbol\beta)_i = \sum_j X_{ij}\beta_j. \tag{0.46}$$

where $\mathbf a$, $\mathbf b$ are vectors of the same length, $\mathbf X$ is a
matrix with one row per [sample](../terms/sample.md), and $\boldsymbol\beta$ a vector with one entry
per column of $\mathbf X$: one prediction per sample in a single product.

**Two groups as a [linear model](../terms/linear-regression.md).**

$$\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon, \qquad \hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y. \tag{0.47}$$

where $\mathbf X$ has a column of 1s and a 0/1 column for the second group,
$\boldsymbol\varepsilon$ is the noise, and $\hat{\boldsymbol\beta}$ holds the
first group's [mean](../terms/mean.md) and the difference in means: the two-sample [t-test](../terms/t-test.md) is
this [model](../terms/model.md)'s test of the second [coefficient](../terms/coefficient.md) (Topics 7 and 11).

## Sources

- Law CW, et al. (2020). A guide to creating design matrices for gene expression experiments. *F1000Research* 9:1444. [doi](https://doi.org/10.12688/f1000research.27893.1)
- Limpert E, Stahel WA, Abbt M (2001). Log-normal distributions across the sciences: keys and clues. *BioScience* 51(5):341-352. [doi](https://doi.org/10.1641/0006-3568%282001%29051%5B0341:LNDATS%5D2.0.CO%3B2)

<!-- BEGIN crossref:nav -->
---

Previous: [0.11 Where to go next](basics-11-where-to-go-next.md) | Next: [Topic 1: Statistical thinking for biological experiments](topic-1-statistical-thinking-for-biological-experiments.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
