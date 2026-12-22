# Overdispersion

**In words.** Count data that vary more than the Poisson allows. It is the
rule, not the exception, for biological replicates, and ignoring it makes
p-values far too small.

**Formula.** Data are overdispersed when

$$\operatorname{Var}(Y) > \mathbb{E}[Y],$$

and under the [negative binomial](negative-binomial-distribution.md) the
dispersion can be estimated from a sample mean $\bar y$ and variance $s^2$ by

$$\hat\phi = \frac{s^2 - \bar y}{\bar y^{2}}$$

where the hat marks an estimate; a value near 0 means Poisson-like, larger
means more biological variation.

**Example.** Counts with mean 10 and variance 60 give
$\hat\phi = (60 - 10)/100 = 0.5$.

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topics 13, 20; modules `F3`, `13`, `20`.
