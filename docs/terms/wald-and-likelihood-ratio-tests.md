# Wald and likelihood ratio tests

**In words.** Two general ways to test a coefficient in a fitted model. The
Wald test divides the estimate by its standard error; the likelihood ratio
test compares how well the model fits with and without the coefficient.

**Formula.**

$$z = \frac{\hat\beta}{\mathrm{SE}(\hat\beta)},\qquad \mathrm{LR} = 2\big(\ell_1 - \ell_0\big) \sim \chi^2_{q}$$

where $\hat\beta$ is the estimate, $\ell_1$ and $\ell_0$ the maximised
log-likelihoods of the larger and smaller model, and $q$ the number of
parameters removed.

**Example.** $\hat\beta = 0.9$, $\mathrm{SE} = 0.3$ gives $z = 3$, $p = 0.0027$.
Log-likelihoods $-100.0$ and $-104.5$ give $\mathrm{LR} = 9.0$ on 1 df,
$p = 0.0027$.

**Where it appears.** Topics [13](../topics/topic-13-generalised-linear-models.md), [23](../topics/topic-23-dna-methylation-and-epigenomics.md), [41](../topics/topic-41-trajectory-inference-and-pseudotime.md); modules `13`, `23`, `41`.
