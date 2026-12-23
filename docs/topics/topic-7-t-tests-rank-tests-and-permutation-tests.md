# Topic 7: t-tests, rank tests, and permutation tests

**Notebook:** `07` [Python](../../statsPy/notebooks/core/07_ttests_ranks_permutation.ipynb) | [R](../../statsR/notebooks/core/07_ttests_ranks_permutation.Rmd), step 15 of 74 in the [reading order](../guide/reading-order.md).

## The question

Two groups differ - by how much, under which assumptions, and is a *t*-test even
a different thing from a regression? (It is not.)

## Key equations

**One-sample and paired.** With $d_i$ the within-pair differences:

$$t = \frac{\bar{d} - \mu_0}{s_d/\sqrt{n}} \ \sim\ t_{n-1} \quad \text{under } H_0. \tag{7.1}$$

where $t$ is the [test statistic](../terms/test-statistic.md), $\bar d$ and $s_d$ the mean and SD of the $n$
differences, $\mu_0$ the mean difference claimed by the [null hypothesis](../terms/null-and-alternative-hypothesis.md) $H_0$
(usually 0), and $t_{n-1}$ the [t distribution](../terms/t-distribution.md) with $n-1$ [degrees of freedom](../terms/degrees-of-freedom.md).

A paired [t-test](../terms/t-test.md) *is* a one-sample t-test on differences. By (4.3) it is the
right analysis whenever pairing exists in the design, regardless of how the data
look.

**Pooled-variance two-sample:**

$$t = \frac{\bar{y}_1 - \bar{y}_2}{s_p\sqrt{\tfrac{1}{n_1} + \tfrac{1}{n_2}}}
\ \sim\ t_{n_1+n_2-2}, \tag{7.2}$$

where $t$ is the test statistic, $\bar y_1, \bar y_2$ the two group means,
$n_1, n_2$ the group sizes, $s_p$ the pooled SD from (5.5), and
$t_{n_1+n_2-2}$ the t distribution the statistic follows under $H_0$. This
assumes $\sigma_1^2 = \sigma_2^2$.

**Welch's test** drops that assumption:

$$t_W = \frac{\bar{y}_1 - \bar{y}_2}{\sqrt{\tfrac{s_1^2}{n_1} + \tfrac{s_2^2}{n_2}}}, \tag{7.3}$$

$$\nu = \frac{\left(\tfrac{s_1^2}{n_1} + \tfrac{s_2^2}{n_2}\right)^{2}}
{\dfrac{\left(s_1^2/n_1\right)^2}{n_1-1} + \dfrac{\left(s_2^2/n_2\right)^2}{n_2-1}}
\quad\text{(Welch-Satterthwaite).} \tag{7.4}$$

where $t_W$ is Welch's statistic, $s_1^2, s_2^2$ the two sample [variances](../terms/variance.md),
and $\nu$ (nu) the approximate degrees of freedom used to look up its [p-value](../terms/p-value.md).

![Welch versus Student](../figures/topics/t07_welch.png)

*No true difference, $n = 5$ versus $n = 20$. As the small group's SD grows, the pooled t-test and even Mann-Whitney reject far more than 5% of the time; Welch stays at 5%.*

The df in (7.4) is generally non-integer and satisfies
$\min(n_1,n_2)-1 \le \nu \le n_1+n_2-2$. **Welch should be the default.** It
costs almost nothing when variances are equal and protects substantially when
they are not - especially under unequal group sizes, where the pooled test is
anticonservative if the smaller group has the larger variance. This is why
`t.test()` in R defaults to `var.equal = FALSE`. Do not "pre-test" variances
with Levene/F and then choose: the two-stage procedure has a distorted Type I
error rate.

**The t-test is a [linear model](../terms/linear-regression.md).** Coding $x_i = \mathbb{1}\{\text{group 2}\}$,

$$y_i = \beta_0 + \beta_1 x_i + \varepsilon_i, \qquad
\hat\beta_1 = \bar{y}_2 - \bar{y}_1, \tag{7.5}$$

and the t-statistic for $H_0: \beta_1 = 0$ is *numerically identical* to (7.2).
The scripts verify this to machine precision. Once you see (7.5), [ANOVA](../terms/anova.md),
[covariate](../terms/covariate.md) adjustment, blocking, [interactions](../terms/interaction.md) and `limma` are all the same object.

**[Mann-Whitney](../terms/mann-whitney-test.md) / Wilcoxon rank-sum.** Rank all $N = n_1+n_2$ observations; let
$R_1$ be the rank sum in group 1:

$$U_1 = R_1 - \frac{n_1(n_1+1)}{2}, \qquad
\mathbb{E}[U_1] = \frac{n_1 n_2}{2}, \qquad
\operatorname{Var}(U_1) = \frac{n_1 n_2 (N+1)}{12}. \tag{7.6}$$

where $R_1$ is the sum of group 1's ranks, $n_1(n_1+1)/2$ the smallest value
$R_1$ can take, and $U_1$ the Mann-Whitney statistic: the number of
(group 1, group 2) pairs in which the group-1 value is larger, ties counting
1/2.

The key interpretive identity - the statistic estimates a **probabilistic
index**, not a median difference:

$$\frac{U_1}{n_1 n_2} = \widehat{\Pr}(Y_1 > Y_2) + \tfrac{1}{2}\widehat{\Pr}(Y_1 = Y_2)
= \widehat{\mathrm{AUC}}. \tag{7.7}$$

where $Y_1$ and $Y_2$ are a random value from group 1 and one from group 2,
$\widehat{\Pr}$ a proportion over all $n_1 n_2$ pairs, and $\widehat{\mathrm{AUC}}$
the area under the ROC curve. $U_1/(n_1 n_2) = 0.5$ means neither group tends to
be larger.

Equation (7.7) says the Mann-Whitney statistic *is* the ROC area under the curve
(Topic 31). It tests medians **only** under the extra assumption of a pure
location shift with identical shapes. Under unequal variances or different
shapes, a significant Wilcoxon result can occur with identical medians. The
common claim "use Wilcoxon to compare medians" is false in general.

The rank-biserial [correlation](../terms/correlation.md) is a clean [effect size](../terms/effect-size.md):
$r_{rb} = 2U_1/(n_1n_2) - 1 \in [-1,1]$.

**[Permutation test](../terms/permutation-test.md).** Under the null of exchangeability (guaranteed by
[randomisation](../terms/randomisation.md)), every relabelling is equally likely, so (4.12) gives an exact
p-value. For paired data the exchangeable group is sign flips within pairs,
giving $2^n$ possible assignments:

$$p = \frac{\#\big\{\mathbf{s} \in \{-1,+1\}^n : \big|\sum_i s_i d_i\big| \ge \big|\sum_i d_i\big|\big\}}{2^n} \tag{7.7a}$$

where $d_i$ is the difference in pair $i$ and $\mathbf{s}$ a choice of sign for
every pair: under $H_0$ each difference is equally likely to have come out
positive or negative. With $n = 6$ pairs there are only $2^6 = 64$ sign
patterns, so the smallest possible [two-sided](../terms/one-sided-and-two-sided-tests.md) p-value is $2/64 = 0.031$. Permutation tests are **exact** for Type I
error regardless of the distribution - but they still assume exchangeability,
which [batch effects](../terms/batch-effect.md) and clustering destroy. Permuting labels across donors when
observations are cells is invalid for the same reason (1.5) is: it breaks the
dependence structure that the null must preserve.

**More than two groups: Kruskal-Wallis.** Rank all $N$ values together. If
the groups do not differ, each group's average rank should be near the overall
average $(N+1)/2$:

$$H = \frac{12}{N(N+1)}\sum_{j=1}^{k}\frac{R_j^2}{n_j} - 3(N+1) \ \sim\ \chi^2_{k-1} \text{ under } H_0 \tag{7.8}$$

where $k$ is the number of groups, $n_j$ the size and $R_j$ the rank sum of
group $j$, and $\chi^2_{k-1}$ the [chi-squared distribution](../terms/chi-square-distribution.md) with $k - 1$ degrees
of freedom (the approximation needs groups of about 5 or more; ties need a
small correction). Like Mann-Whitney it detects groups that tend to give larger
values; a significant $H$ says some group differs, not which.

**Yes/no outcomes: chi-squared and Fisher's exact test.** Two groups and a
yes/no outcome give a $2 \times 2$ table with cells $a, b$ (first row), $c, d$
(second row) and $n = a + b + c + d$. The chi-squared test compares each observed
count $O$ with the count $E$ expected if rows and columns were unrelated:

$$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \qquad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_1 \text{ under } H_0 \tag{7.9}$$

It is an approximation. The usual advice is that every $E$ should be 5 or more,
but the 5 was chosen arbitrarily. For $2 \times 2$ tables Campbell (2007)
recommends the "N-1" version, $X^2 (n - 1)/n$, whenever every $E$ is at least 1,
and Fisher's test below that. Fisher's exact test needs no minimum: with the row and column totals fixed, the top-left count
follows the [hypergeometric distribution](../terms/hypergeometric-distribution.md)
(drawing without replacement):

$$P(a) = \frac{\binom{a+b}{a}\binom{c+d}{c}}{\binom{n}{a+c}}, \qquad p = \sum_{\text{tables with } P \le P(a_{\text{obs}})} P(a) \tag{7.10}$$

where $\binom{n}{k}$ counts the ways to choose $k$ of $n$, and the two-sided
$p$ adds the probabilities of every table at least as unlikely as the observed
one. The same distribution drives gene-set over-representation tests (29.1).

**Choosing among them.**

| Situation | Use |
|---|---|
| Design is paired/blocked | Paired t or within-pair permutation |
| Approximately symmetric, unequal variance | Welch (7.3) |
| [Estimand](../terms/estimand.md) is a mean difference on a meaningful scale | t on that scale |
| Heavy tails, ordinal outcome, estimand is $\Pr(Y_1>Y_2)$ | Mann-Whitney (7.7) |
| Tiny $n$, randomised design | Permutation (4.12) |
| Many features, small $n$ | Moderated t / [empirical Bayes](../terms/shrinkage-and-empirical-bayes.md) (Topic 33) |
| Three or more groups, rank-based estimand | Kruskal-Wallis (7.8) |
| Yes/no outcome in two groups, every expected count at least 1 | Chi-squared (7.9), times $(n-1)/n$ when counts are small |
| Yes/no outcome, an expected count below 1 | Fisher's exact test (7.10) |

## Decision rules

1. Pairing comes from the design, never from a normality test.
2. Default to Welch for independent two-group comparisons.
3. Use a rank test when the *estimand* is rank-based, not as a reflex against
   non-normality - and then report (7.7), not a median difference.
4. Normality applies to the [sampling distribution](../terms/sampling-distribution.md) of the estimate, not to the
   raw values. With $n \ge 30$ per group and no extreme skew, (4.5) covers you.

## Why this topic matters

Use simple group comparisons to learn the connection between design, estimand, assumptions, and regression. The t-test should become a special case of a linear model rather than a memorized endpoint.

### What it covers

- One-sample, independent two-sample, Welch, pooled-variance, and paired t-tests.
- Mean difference, [standard error](../terms/standard-error.md), degrees of freedom, and [confidence interval](../terms/confidence-interval.md).
- Normality of observations versus normality of [residuals](../terms/residual.md) or the sampling distribution.
- Variance heterogeneity and why Welch is usually safer than an equal-variance test.
- Mann-Whitney/Wilcoxon rank-sum and [Wilcoxon signed-rank tests](../terms/wilcoxon-signed-rank-test.md).
- Why rank tests do not automatically test medians.
- Randomization and permutation tests under exchangeability.
- Robust location [estimators](../terms/estimator.md) and trimmed-mean tests.
- Effect sizes for independent and paired data.
- Multiple-group extensions through ANOVA and linear models.

### Data to practise on

- Normally distributed log-intensity measurements.
- [Skewed](../terms/skewness.md) cytokine concentrations.
- Paired pre/post expression or cytometry summaries.
- Small randomized experiments suitable for exact permutation.

### What you should be able to decide

- Choose paired or independent analysis from the design, not from a normality test.
- Decide whether the scientific estimand is a mean difference, distributional shift, or rank-based probability.
- Use Welch, transformation, robust methods, or permutation based on the inferential target and assumptions.

## Sources

- Campbell I (2007). Chi-squared and Fisher-Irwin tests of two-by-two tables with small sample recommendations. *Statistics in Medicine* 26(19):3661-3675. [doi](https://doi.org/10.1002/sim.2832)
- Delacre M, Lakens D, Leys C (2017). Why psychologists should by default use Welch's t-test instead of Student's t-test. *International Review of Social Psychology* 30(1):92-101. [doi](https://doi.org/10.5334/irsp.82)
- Divine GW, Norton HJ, Baron AE, Juarez-Colunga E (2018). The Wilcoxon-Mann-Whitney procedure fails as a test of medians. *The American Statistician* 72(3):278-286. [doi](https://doi.org/10.1080/00031305.2017.1305291)
- Fay MP, Proschan MA (2010). Wilcoxon-Mann-Whitney or t-test? On assumptions for hypothesis tests and multiple interpretations of decision rules. *Statistics Surveys* 4:1-39. [doi](https://doi.org/10.1214/09-SS051)
- Kruskal WH, Wallis WA (1952). Use of ranks in one-criterion variance analysis. *Journal of the American Statistical Association* 47(260):583-621. [doi](https://doi.org/10.1080/01621459.1952.10483441)
- Ruxton GD (2006). The unequal variance t-test is an underused alternative to Student's t-test and the Mann-Whitney U test. *Behavioral Ecology* 17(4):688-690. [doi](https://doi.org/10.1093/beheco/ark016)
- Winkler AM, et al. (2014). Permutation inference for the general linear model. *NeuroImage* 92:381-397. [doi](https://doi.org/10.1016/j.neuroimage.2014.01.060)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 6: Hypothesis tests and p-values](topic-6-hypothesis-tests-and-p-values.md) | Next: [Topic 8: Multiple testing and selective inference](topic-8-multiple-testing-and-selective-inference.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
