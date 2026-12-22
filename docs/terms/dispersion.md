# Dispersion

**In words.** The number that controls how much extra spread a
[negative binomial](negative-binomial-distribution.md) has beyond Poisson noise.
The square root of the dispersion is roughly the *biological coefficient of
variation*: $\phi = 0.1$ means replicates typically differ by about 30%.

**Formula.**

$$\phi = \frac{\operatorname{Var}(Y) - \mathbb{E}[Y]}{\mathbb{E}[Y]^2},\qquad \sqrt{\phi} \approx \text{biological CV}$$

where CV is the [coefficient of variation](coefficient-of-variation.md).

**Where it appears.** [Topic 20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `20`, `21`.
