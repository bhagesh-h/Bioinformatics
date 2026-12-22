# p-value

**In words.** The probability of getting a result at least as extreme as the
one observed, **if the null hypothesis were true**. It is *not* the probability
that the null is true, and it is not the size of the effect.

**Formula.** For a two-sided test with observed statistic $t_{\text{obs}}$,

$$p = \Pr\big(|T| \ge |t_{\text{obs}}| \ \big|\ H_0\big)$$

where $T$ is the test statistic as a random variable. When $H_0$ is true,
$p$ has a [uniform](uniform-distribution.md) distribution on $[0, 1]$.

**Example.** $t_{\text{obs}} = 2.5$ with a normal null: $p = 2 \times (1 - \Phi(2.5)) = 0.012$.

**Picture.** ![p-value as a tail area](../figures/glossary/p_value.png)

**Where it appears.** [§0.8](../topics/basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md), Topic 6; modules `F5`, `06`.
