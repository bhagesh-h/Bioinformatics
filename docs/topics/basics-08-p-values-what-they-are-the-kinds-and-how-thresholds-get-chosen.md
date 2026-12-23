# 0.8 p-values: what they are, the kinds, and how thresholds get chosen

**Notebook:** `F5` [Python](../../statsPy/notebooks/foundations/F5_confidence_intervals_and_pvalues.ipynb) | [R](../../statsR/notebooks/foundations/F5_confidence_intervals_and_pvalues.Rmd), step 5 of 74 in the [reading order](../guide/reading-order.md).

## The logic

A hypothesis test is an argument by contradiction with the contradiction
softened into a [probability](../terms/probability.md).

1. Assume, for the sake of argument, that **nothing is going on**. This is the
   **[null hypothesis](../terms/null-and-alternative-hypothesis.md)** $H_0$:
   the treatment does nothing, the difference is zero, the gene is unchanged.
2. Summarise how far the data are from what $H_0$ predicts in one number, a
   **[test statistic](../terms/test-statistic.md)**.
3. Ask: *if $H_0$ were true*, how likely is a test [statistic](../terms/statistic.md) at least as
   extreme as the one you got? That probability is the **p-value**.

Most test statistics are "signal divided by noise":

$$T = \frac{\text{estimate} - \text{value under } H_0}{\mathrm{SE}(\text{estimate})} \tag{0.37}$$

where the numerator is how far the [estimate](../terms/estimate.md) is from what the null predicts (for
"no difference", the null value is 0) and the denominator is its [standard error](../terms/standard-error.md)
from §0.6. A difference of 2 g with a standard error of 0.8 g gives $T = 2.5$:
the estimate is 2.5 standard errors away from zero. Eq. (0.24) is this with the
estimate a [mean](../terms/mean.md).

Formally, the **[p-value](../terms/p-value.md)** is

$$p = P\big(|T| \ge |t_{\text{obs}}| \ \big|\ H_0 \text{ true}\big) \tag{0.38}$$

where $T$ is the test statistic as a [random variable](../terms/random-variable.md) (its value over
imaginary repeat experiments in which $H_0$ is true), $t_{\text{obs}}$ the value
you actually got, and the absolute values $|\cdot|$ count extremes in both
directions (a *two-sided* test). For $t_{\text{obs}} = 2.5$ and a normal null
[distribution](../terms/distribution.md), $p = 0.012$: the red area below.

![A p-value is a tail area](../figures/glossary/p_value.png)

**Note what is on which side of that bar.** The p-value is the probability of
*the data* given the *hypothesis*. It is not the probability of the hypothesis
given the data. A p-value of 0.03 does **not** mean a 3% chance the effect is
not real (eq. (0.9), the disease-test example).

## What a p-value is not

* **Not** the probability the null hypothesis is true.
* **Not** the probability your result was a fluke.
* **Not** a measure of [effect size](../terms/effect-size.md). With 10,000
  [samples](../terms/sample.md), a biologically meaningless difference produces a tiny p-value,
  because the SE in eq. (0.37) is tiny. With 4 samples, a huge effect may not
  reach significance. *p tells you about evidence against a hypothesis, never
  about importance.*
* **Not** a statement about replication. $p = 0.04$ does not mean a repeat
  experiment has a 96% chance of working.

## The kinds of p-value

This is the part most introductions skip, and it is where practical confusion
concentrates.

**By how the tail is counted**

* **[Two-sided](../terms/one-sided-and-two-sided-tests.md)**: "different in
  either direction", eq. (0.38). The default, and the right choice almost
  always.
* **One-sided**: "larger", specifically: $p = P(T \ge t_{\text{obs}} \mid H_0)$.
  Half the two-sided p-value, and therefore easier to make significant, which
  is exactly why it is abused. Legitimate only when a difference in the other
  direction would be *acted on identically to no difference*, and only when
  declared before seeing the data. Switching to one-sided after a two-sided
  test gives $p = 0.06$ is a form of cheating with a name: **p-hacking**.

**By how the null distribution is obtained**

* **Parametric**: assumes a distributional form (normal, [negative binomial](../terms/negative-binomial-distribution.md)) and
  reads the p-value off that curve. Fast and powerful when the assumption
  roughly holds. Examples: $t$-test, [ANOVA](../terms/anova.md), most [GLMs](../terms/generalised-linear-model.md). (Topic 7)
* **Exact**: enumerates every possible arrangement of the data. No
  distributional assumption at all, but only feasible for small samples or
  simple designs. Example: Fisher's exact test. (Topic 29)
* **[Permutation](../terms/permutation-test.md)**: shuffles the labels many
  times to build the null distribution empirically. Assumes only
  **exchangeability**: that under the null, the labels could equally well have
  been attached to any [unit](../terms/unit.md). Robust and widely applicable. *But you must
  shuffle within the structure of your design*: with batches or paired samples,
  free shuffling produces a null that is simply wrong (case study `C2`
  swaps the labels only inside the pairs). (Topic 7)
* **Rank-based**: replaces values by their ranks, then tests. Immune to
  [outliers](../terms/outlier.md) and to monotone transformations. Examples: Wilcoxon,
  [Mann-Whitney](../terms/mann-whitney-test.md). Answers a slightly different
  question than the $t$-test, which is a feature when your data is [skewed](../terms/skewness.md) and a
  trap when you wanted a mean difference. (Topic 7)
* **[Bootstrap](../terms/bootstrap.md)**: resamples your data with replacement
  to approximate the [sampling distribution](../terms/sampling-distribution.md) directly. Most natural for
  [confidence intervals](../terms/confidence-interval.md), and invaluable for statistics with no clean formula.
  (Topic 5)

**By what has been done to it afterwards**

* **Raw (nominal)**: as computed, for one test.
* **Adjusted / corrected**: modified to account for having done many tests.
  If $G$ tests are all truly null and each is run at threshold $\alpha$, then

  $$E[\text{number of false positives}] = G\alpha,\qquad \mathrm{FWER} = P(\text{at least one}) = 1 - (1 - \alpha)^{G} \tag{0.39}$$

  where the second formula assumes the tests are independent. With
  $G = 20{,}000$ genes and $\alpha = 0.05$ you expect 1,000 false positives if
  nothing is going on at all:

  ![Many tests, many false positives](../figures/stats/multiple_testing.png)

  Two philosophies for correcting it:
  * **[FWER](../terms/family-wise-error-rate.md)** (family-wise error rate;
    [Bonferroni](../terms/bonferroni-correction.md), Holm) controls the probability of *even one* false positive.
    Appropriate when a single false claim is costly. Very conservative with many
    tests.
  * **[FDR](../terms/false-discovery-rate.md)** (false discovery rate;
    [Benjamini-Hochberg](../terms/benjamini-hochberg.md)) controls the *expected proportion* of your discoveries
    that are false. The right default in genomics: you accept that 5% of your
    200-gene list is wrong in exchange for finding the list at all. Adjusted
    values are called **[q-values](../terms/q-value.md)**.
  * This is Topic 8, and it is unavoidable in any genome-scale analysis.

## Where does 0.05 come from?

**It was a convention, chosen by one person, for convenience.** Ronald Fisher
suggested in the 1920s that one-in-twenty was a reasonable line for deciding a
result deserved a second look. It was never a law of nature, and Fisher
explicitly treated it as a rule of thumb rather than a standard of proof.

It persists because it is a shared default, and shared defaults have real value:
they stop people from choosing a threshold after seeing the answer. But it has
no special claim to correctness, and the right threshold depends on what the two
kinds of error cost. Writing $\alpha$ for the
**[significance level](../terms/significance-level.md)** (the threshold) and
$\beta$ for the miss rate:

$$\alpha = P(\text{reject } H_0 \mid H_0 \text{ true}),\qquad \beta = P(\text{do not reject } H_0 \mid H_0 \text{ false}),\qquad \text{power} = 1 - \beta \tag{0.40}$$

* **[Type I error](../terms/type-i-error.md)**: a false positive. You claim an
  effect that is not there. The threshold $\alpha$ *is* your false positive
  rate.
* **[Type II error](../terms/type-ii-error.md)**: a false negative. You miss an
  effect that is there. Its probability is $\beta$, and $1 - \beta$ is the
  **[power](../terms/power.md)**.

The picture makes the trade-off visible: the grey curve is the test statistic's
distribution if nothing is going on, the blue one if the effect is real, and the
dashed line is the threshold. Moving the line right shrinks the red area
($\alpha$) and grows the orange one ($\beta$):

![Power and the two error rates](../figures/glossary/power.png)

Lowering $\alpha$ buys fewer false positives at the cost of more false
negatives. So the threshold should follow the consequences: a screening assay
where follow-up is cheap can tolerate $\alpha = 0.1$; a genome-wide association
study conventionally uses $5 \times 10^{-8}$, because it performs about a
million independent tests and a single false claim would be pursued expensively
for years (Topic 24). $5 \times 10^{-8}$ is simply $0.05 / 10^{6}$, the
Bonferroni correction for a million tests.

**The modern consensus**: the American Statistical Association's 2016 statement
and its 2019 follow-up hold that "statistically significant" should not be
treated as a conclusion at all. Report the estimate, the interval, and the
p-value; describe the evidence; do not let a threshold do your thinking. This
document follows that position throughout.

## The dangerous habits, named

* **p-hacking**: trying analyses until one gives $p < 0.05$: dropping outliers,
  adding [covariates](../terms/covariate.md), switching tests, testing subgroups. Trying $k$ independent
  analyses and reporting the best inflates the false positive rate to
  $1 - (1 - \alpha)^k$ by eq. (0.39): 23% for $k = 5$.
* **HARKing**: Hypothesising After the Results are Known. Presenting a finding
  you discovered in the data as though you had predicted it.
* **Optional stopping**: peeking at the data and continuing to collect until
  significance appears. This reaches $p < 0.05$ eventually with probability 1,
  even when nothing is happening.
* **The threshold cliff**: treating $p = 0.049$ and $p = 0.051$ as different
  findings. They are the same finding.

The protection against all four is the same: **decide the analysis before
seeing the [outcome](../terms/outcome.md)**, and report everything you tried. Topics 8 and 34 make this
concrete, and module `34` shows what a pre-specified analysis plan looks like.

## Sources

- Altman DG, Bland JM (1995). Absence of evidence is not evidence of absence. *BMJ* 311:485. [doi](https://doi.org/10.1136/bmj.311.7003.485)
- Armitage P, McPherson CK, Rowe BC (1969). Repeated significance tests on accumulating data. *Journal of the Royal Statistical Society A* 132(2):235-244. [doi](https://doi.org/10.2307/2343787)
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57(1):289-300. [doi](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Colquhoun D (2014). An investigation of the false discovery rate and the misinterpretation of p-values. *Royal Society Open Science* 1(3):140216. [doi](https://doi.org/10.1098/rsos.140216)
- Greenland S, et al. (2016). Statistical tests, P values, confidence intervals, and power: a guide to misinterpretations. *European Journal of Epidemiology* 31:337-350. [doi](https://doi.org/10.1007/s10654-016-0149-3)
- Ioannidis JPA (2005). Why most published research findings are false. *PLoS Medicine* 2(8):e124. [doi](https://doi.org/10.1371/journal.pmed.0020124)
- Phipson B, Smyth GK (2010). Permutation P-values should never be zero: calculating exact P-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular Biology* 9:39. [doi](https://doi.org/10.2202/1544-6115.1585)
- Simmons JP, Nelson LD, Simonsohn U (2011). False-positive psychology: undisclosed flexibility in data collection and analysis allows presenting anything as significant. *Psychological Science* 22(11):1359-1366. [doi](https://doi.org/10.1177/0956797611417632)

<!-- BEGIN crossref:nav -->
---

Previous: [0.7 Confidence intervals](basics-07-confidence-intervals.md) | Next: [0.9 How statistics connects variables](basics-09-how-statistics-connects-variables.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
