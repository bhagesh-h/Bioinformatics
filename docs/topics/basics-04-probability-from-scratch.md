# 0.4 Probability from scratch

**Notebook:** `F2` [Python](../../statsPy/notebooks/foundations/F2_probability_basics.ipynb) | [R](../../statsR/notebooks/foundations/F2_probability_basics.Rmd), step 2 of 74 in the [reading order](../guide/reading-order.md).

Probability is the mathematics of *things that could have come out otherwise*.
You need it because your [sample](../terms/sample.md) could have come out otherwise.

## Events, and the rules

An **[event](../terms/event.md)** is something that either happens or does
not on one run of an experiment: "the coin lands heads", "this gene gets more
than 10 reads", "the patient responds". Events are named with capital letters,
$A$, $B$, and $P(A)$ is the **[probability](../terms/probability.md)** of $A$:
the fraction of runs in which $A$ happens, in the long run.

![Probability as a long-run proportion](../figures/glossary/probability.png)

A probability is a number between 0 and 1. Zero [means](../terms/mean.md) impossible, one means
certain, 0.5 means it happens half the time in the long run.

**Everything sums to one.** If you list every possible [outcome](../terms/outcome.md), their
probabilities add to 1. Something must happen:

$$\sum_{\text{all outcomes } o} P(o) = 1 \tag{0.5}$$

where $o$ runs over every distinct outcome (for a die: 1, 2, 3, 4, 5, 6).

**Either/or adds**, when two events cannot both happen (they are *mutually
exclusive*):

$$P(A \text{ or } B) = P(A) + P(B) \qquad \text{(if } A, B \text{ cannot both happen)} \tag{0.6}$$

where $A$ and $B$ are events. The chance a die shows 1 or 2 is
$1/6 + 1/6 = 1/3$.

**Both-of multiplies only if independent.** Two events are
**[independent](../terms/independent-events.md)** when knowing one happened
tells you nothing about the other:

$$P(A \text{ and } B) = P(A) \times P(B) \qquad \text{(if } A, B \text{ are independent)} \tag{0.7}$$

where $A$ and $B$ are two events, $P(A \text{ and } B)$ the chance that both
happen, and $P(A)$, $P(B)$ their separate chances.

Two coin flips: $P(\text{two heads}) = 0.5 \times 0.5 = 0.25$. For two readings
of the *same* thing, the product is wrong:

![Independent and dependent events](../figures/glossary/independence.png)

> **[Independence](../terms/independence-of-observations.md) is the assumption that fails most often in biology**, and
> eq. (0.7) is where the damage starts. Twenty cells from the same mouse are not
> twenty independent observations of the treatment: they share that mouse's
> genetics, cage, handling and mood. Treat them as independent and you multiply
> probabilities that should not be multiplied, and the resulting [p-value](../terms/p-value.md) can be
> wrong by many orders of magnitude. This is
> **[pseudoreplication](../terms/pseudoreplication.md)**, and it is the single
> most common fatal flaw in published biology. Topic 1 quantifies it; case study
> `C1` shows a cell-level *p* smaller than one in a hundred million that grows
> by many orders of magnitude once the mouse is the [unit](../terms/unit.md), for an effect that
> cannot be separated from imaging day.

## Conditional probability: probability given that you know something

$P(A \mid B)$, read "the probability of $A$ **given** $B$", is the chance of $A$
in the restricted world where $B$ is known to have happened:

$$P(A \mid B) = \frac{P(A \text{ and } B)}{P(B)} \tag{0.8}$$

where the vertical bar $\mid$ is read "given". Dividing by $P(B)$ rescales the
world so that the $B$ runs are the only ones that count.

Many people mix up the two directions, but
$P(A \mid B) \neq P(B \mid A)$. The probability that someone is wet given that
it is raining is high. The probability that it is raining given that someone is
wet is much lower: they might be swimming. The two are linked by
**[Bayes' theorem](../terms/bayes-theorem.md)**, which follows from applying
eq. (0.8) twice:

$$P(A \mid B) = \frac{P(B \mid A)\,P(A)}{P(B)} \tag{0.9}$$

where $P(A)$ is how likely $A$ was *before* you learned $B$ (the *prior*) and
$P(A \mid B)$ how likely it is *after* (the *[posterior](../terms/prior-and-posterior.md)*).

**Worked example.** 1% of people have a disease. A test catches 90% of cases
and falsely flags 5% of healthy people. Out of 10,000 people: 100 are ill, of
whom 90 test positive; 9,900 are healthy, of whom 495 test positive. So among
the $90 + 495 = 585$ positives only 90 are ill:
$P(\text{ill} \mid +) = 90/585 = 0.15$, although $P(+ \mid \text{ill}) = 0.90$.

![Bayes' theorem as counts](../figures/glossary/bayes.png)

That asymmetry is exactly the mistake people make with p-values. A p-value is
$P(\text{data this extreme} \mid \text{no real effect})$. It is *not*
$P(\text{no real effect} \mid \text{data})$. Confusing the two is the
**prosecutor's fallacy**, and §0.8 returns to it.

## Random variables, and expectation

A **[random variable](../terms/random-variable.md)** is a measurement whose
value depends on chance, written with a capital letter such as $X$ or $Y$.
Before you run the experiment, the weight of the next mouse is a random
[variable](../terms/variable.md). After you weigh it, it is just a number, written lower-case.

The **[expected value](../terms/expected-value.md)** $E[X]$ is the long-run
average: each possible value weighted by how often it occurs,

$$E[X] = \sum_{x} x \, P(X = x) = \mu \tag{0.10}$$

where the sum runs over every value $x$ that $X$ can take. (For a continuous
variable the sum becomes an integral, the same idea for infinitely many values.)
For a [population](../terms/population.md) it *is* the population mean $\mu$ of eq. (0.4). A fair die has
$E[X] = (1 + 2 + 3 + 4 + 5 + 6)/6 = 3.5$: a value it never shows, but its
long-run average.

## Variance: how spread out

Two sets of mice can have the same mean weight and yet one set can be far more
variable. The **[variance](../terms/variance.md)** puts a number on that
spread: take each value's [distance](../terms/distance.md) from the mean, *square* it (so that being
2 g below counts the same as being 2 g above, and large distances count more),
and average. For a random variable:

$$\operatorname{Var}(X) = E\big[(X - \mu)^2\big] = \sigma^2 \tag{0.11}$$

where $X - \mu$ is the distance of a value from the population mean and
$\sigma^2$ ("sigma squared") is the population variance.

You never know $\mu$, so from a sample you measure distances from $\bar{y}$
instead and divide by $n - 1$ rather than $n$:

$$s^2 = \frac{1}{n - 1}\sum_{i=1}^{n}\big(y_i - \bar{y}\big)^2 \tag{0.12}$$

where $s^2$ is the **sample variance**, $y_i - \bar{y}$ is how far value $i$
sits from the sample mean, and $n - 1$ is the number of
**[degrees of freedom](../terms/degrees-of-freedom.md)**. Why $n - 1$: the
sample mean sits in the middle of *your* data by construction, so distances to
it are slightly smaller than distances to the true $\mu$ would be. Dividing by
$n - 1$ instead of $n$ corrects that exactly, on average. (Module `F4`,
problem 1, shows what goes wrong otherwise.)

**Worked example.** Five mice weigh 20, 22, 24, 23 and 21 g. The mean is 22.
The distances are $-2, 0, +2, +1, -1$; squared, $4, 0, 4, 1, 1$; they add to
10; dividing by $n - 1 = 4$ gives $s^2 = 2.5\ \text{g}^2$. Each orange square
below is one squared distance, and the variance is their total area divided by
$n-1$:

![Variance as squared distances](../figures/glossary/variance.png)

Squaring makes the units awkward (squared grams), so we usually take the square
root and get back to the original units. That is the
**[standard deviation](../terms/standard-deviation.md)**:

$$\sigma = \sqrt{\operatorname{Var}(X)},\qquad s = \sqrt{s^2} \tag{0.13}$$

where $\sigma$ ("sigma") is the population standard deviation, the square
root of the variance $\operatorname{Var}(X)$ of (0.11), and $s$ the sample
standard deviation, the square root of the sample variance $s^2$ of (0.12).
Both are in the units of the data (grams, not grams squared).

In the example $s = \sqrt{2.5} = 1.58$ g.

**Standard deviation is the natural measure of "how spread out".** For
bell-shaped data, about 68% of values lie within one SD of the mean and 95%
within two. If mouse weights average 24 g with a standard deviation of 2 g,
most mice weigh roughly 22-26 g:

![Standard deviation](../figures/glossary/standard_deviation.png)

## Two rules for variances

Two facts about variance do a great deal of work later. The first says what
happens when you *rescale* a measurement, the second what happens when you
*add* two of them.

$$\operatorname{Var}(aX) = a^2\operatorname{Var}(X) \tag{0.14}$$

where $X$ is a random variable and $a$ is any fixed number (a *constant*, not
random). Multiplying by $a$ stretches every distance from the mean by $a$, and
variance works in squared distances, so it grows by $a^2$. Example: weights in
grams have variance $4\ \text{g}^2$; in kilograms ($a = 0.001$) the variance is
$0.001^2 \times 4 = 4 \times 10^{-6}\ \text{kg}^2$, and the SD goes from 2 g to
0.002 kg, which is the same spread.

For two random variables $X$ and $Y$,

$$\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y) + 2\operatorname{Cov}(X, Y) \tag{0.15}$$

where $\operatorname{Cov}(X, Y)$ is their **[covariance](../terms/covariance.md)**,
a measure of whether they tend to move together:

$$\operatorname{Cov}(X, Y) = E\big[(X - \mu_X)(Y - \mu_Y)\big] \tag{0.16}$$

with $\mu_X$ and $\mu_Y$ the means of $X$ and $Y$. The product
$(X - \mu_X)(Y - \mu_Y)$ is positive when both are above (or both below) their
means at the same time, so positive covariance means "they rise and fall
together". **If $X$ and $Y$ are independent their covariance is 0**, and
eq. (0.15) simplifies to the famous rule *variances of independent things add*:
$\operatorname{Var}(X + Y) = \operatorname{Var}(X) + \operatorname{Var}(Y)$.

![The two variance rules](../figures/stats/variance_rules.png)

The covariance term is why eq. (0.15) is the most important line in Part 0.
When observations are independent it vanishes, noise partially cancels when you
average, and larger samples are more precise (§0.6 does the calculation). When
observations are *not* independent (cells from one mouse, repeated measures on
one patient) the covariance is positive, it does not vanish, and every standard
error computed as if it did is too small.

## Sources

- Colquhoun D (2014). An investigation of the false discovery rate and the misinterpretation of p-values. *Royal Society Open Science* 1(3):140216. [doi](https://doi.org/10.1098/rsos.140216)

<!-- BEGIN crossref:nav -->
---

Previous: [0.3 Populations and samples](basics-03-populations-and-samples.md) | Next: [0.5 Distributions](basics-05-distributions.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
