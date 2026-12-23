# Topic 47: Paired, ordered and many-group tests

**Notebook:** `47` [Python](../../statsPy/notebooks/core/47_paired_and_categorical_tests.ipynb) | [R](../../statsR/notebooks/core/47_paired_and_categorical_tests.Rmd), step 17 of 74 in the [reading order](../guide/reading-order.md).

## The question

Topic 7 compares two independent groups and gives Kruskal-Wallis and the
[chi-squared](../terms/chi-square-distribution.md) test for a $2 \times 2$ table. Which tests do you use when the
same subjects are measured twice or under several conditions, when only the
direction of a change is trusted, when Kruskal-Wallis has found "some
difference", and when a table is bigger than $2 \times 2$ or has ordered
columns?

## Key equations

**[Wilcoxon signed-rank test](../terms/wilcoxon-signed-rank-test.md)** for paired measurements. Rank the absolute
differences and add the ranks of the positive ones:

$$W^{+} = \sum_{i:\, d_i > 0} \operatorname{rank}(|d_i|), \qquad \mathbb{E}[W^{+}] = \frac{n(n+1)}{4}, \qquad \operatorname{Var}(W^{+}) = \frac{n(n+1)(2n+1)}{24}. \tag{47.1}$$

where $d_i$ is the difference within pair $i$, $n$ the number of non-zero
differences, and the mean and [variance](../terms/variance.md) hold under no change. Under the null
every subset of the ranks $1, \dots, n$ is equally likely to be the positive
set, so the exact distribution of $W^+$ is found by counting subsets.

**[Sign test](../terms/sign-test.md).** Only the directions are used:

$$S = \#\{i : d_i > 0\} \sim \text{Binomial}\!\left(n, \tfrac12\right), \qquad p = \min\!\Big(1,\ 2\Pr\big(\text{Binomial}(n, \tfrac12) \le \min(S, n - S)\big)\Big). \tag{47.2}$$

where $S$ is the number of positive changes among $n$ non-zero changes. Its
main omics use is replication by direction: the number of replicated
findings whose sign agrees with the discovery study.

**[McNemar's test](../terms/mcnemars-test.md)** for a paired yes/no outcome, with $b$ and $c$ the two
discordant counts of the paired $2 \times 2$ table:

$$X^2_{\text{McNemar}} = \frac{(b - c)^2}{b + c} \ \sim\ \chi^2_1, \qquad \text{exact: } b \sim \text{Binomial}\!\left(b + c, \tfrac12\right). \tag{47.3}$$

where $b$ counts subjects positive only on the first occasion and $c$ those
positive only on the second. Concordant subjects carry no information about
change.

**[Friedman's test](../terms/friedman-test.md)** for $k$ conditions measured on each of $n$ blocks
(donors, animals):

$$Q = \frac{12}{n\,k\,(k+1)}\sum_{j=1}^{k} R_j^2 - 3n(k+1) \ \sim\ \chi^2_{k-1}. \tag{47.4}$$

where the values are ranked within each block and $R_j$ is the sum over
blocks of the ranks of condition $j$. Ranking within blocks removes the
differences between blocks.

**[Dunn's test](../terms/dunns-test.md)** compares groups $i$ and $j$ after Kruskal-Wallis, using the
joint ranking of all $N$ values:

$$z_{ij} = \frac{\bar R_i - \bar R_j}{\sqrt{\dfrac{N(N+1)}{12}\left(\dfrac{1}{n_i} + \dfrac{1}{n_j}\right)}}. \tag{47.5}$$

where $\bar R_i$ is the mean rank and $n_i$ the size of group $i$. Each
$z_{ij}$ is compared with $N(0,1)$ and the $\binom{k}{2}$ [p-values](../terms/p-value.md) are
adjusted (Holm, eq. (8.4)).

**Chi-squared test for an $r \times c$ table.**

$$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \qquad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_{(r-1)(c-1)}. \tag{47.6}$$

where $O$ and $E$ are the observed and expected counts and $n$ the grand
total. With the margins fixed, $(r-1)(c-1)$ cells are free.

**[Cochran-Armitage trend test](../terms/trend-test.md)** for a proportion across ordered columns
with scores $t_j$:

$$Z = \frac{\sum_j t_j\,(r_j - n_j \bar p)}{\sqrt{\bar p(1 - \bar p)\left[\sum_j n_j t_j^2 - \big(\sum_j n_j t_j\big)^2 / N\right]}} \ \sim\ N(0, 1). \tag{47.7}$$

where column $j$ has $n_j$ subjects of whom $r_j$ are cases, $N = \sum_j n_j$
and $\bar p$ is the overall proportion of cases. It equals the score test
(eq. (13.11)) for the slope of a [logistic regression](../terms/logistic-regression-and-odds-ratio.md) on $t$; with [genotype](../terms/genotype.md)
scores 0, 1, 2 it is the allelic trend test of genetic association.

## Assumptions

- Signed-rank: the differences are symmetric about their centre under the
  null; the exact distribution assumes no ties (use the normal form with a
  tie correction otherwise).
- McNemar: the asymptotic form needs $b + c$ of about 10 or more; use the
  exact form below that.
- Friedman and Dunn: independent blocks (Friedman) or independent values
  (Dunn); both lose a little [power](../terms/power.md) to ties.
- Chi-squared: the usual advice is an expected count of 5 or more in most
  cells. The 5 is a convention; for $2 \times 2$ tables see Topic 7.

## Decision rules

1. Paired data need paired tests: signed-rank for a [skewed](../terms/skewness.md) measurement,
   McNemar for yes/no, Friedman for several conditions per subject.
2. "Do the replications agree in direction?" is a sign test.
3. After Kruskal-Wallis, use Dunn with Holm's adjustment; if you can, prefer
   a model with [contrasts](../terms/contrast.md), which gives [effect sizes](../terms/effect-size.md) and intervals.
4. If the columns of a table have an order, test for a trend: one degree of
   freedom spent on the pattern you expect.
5. Do not cut a measurement into bins to run Kruskal-Wallis. Binning
   discards the values and the order; use a [rank correlation](../terms/rank-correlation.md), a regression,
   or an ordinal model (Topic 48).

## Why this topic matters

**The decision it supports:** Signed-rank, McNemar, Friedman, Dunn, trend tests.

**What goes wrong without it:** Unpaired tests on paired data; binned outcomes.

## Sources

- Armitage P (1955). Tests for linear trends in proportions and frequencies. *Biometrics* 11(3):375-386. [doi](https://doi.org/10.2307/3001775)
- Dinno A (2015). Nonparametric pairwise multiple comparisons in independent groups using Dunn's test. *The Stata Journal* 15(1):292-300. [doi](https://doi.org/10.1177/1536867X1501500117)
- Dunn OJ (1964). Multiple comparisons using rank sums. *Technometrics* 6(3):241-252. [doi](https://doi.org/10.1080/00401706.1964.10490181)
- Fagerland MW, Lydersen S, Laake P (2013). The McNemar test for binary matched-pairs data: mid-p and asymptotic are better than exact conditional. *BMC Medical Research Methodology* 13:91. [doi](https://doi.org/10.1186/1471-2288-13-91)
- Royston P, Altman DG, Sauerbrei W (2006). Dichotomizing continuous predictors in multiple regression: a bad idea. *Statistics in Medicine* 25(1):127-141. [doi](https://doi.org/10.1002/sim.2331)
- Sasieni PD (1997). From genotypes to genes: doubling the sample size. *Biometrics* 53(4):1253-1261. [doi](https://doi.org/10.2307/2533494)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 8: Multiple testing and selective inference](topic-8-multiple-testing-and-selective-inference.md) | Next: [Topic 9: Power, sample size, and design optimisation](topic-9-power-sample-size-and-design-optimisation.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
