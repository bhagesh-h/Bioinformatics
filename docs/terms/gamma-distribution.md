# Gamma distribution

**In words.** A flexible, right-skewed distribution for positive quantities.
It is the sum of several exponential waiting times, and in genomics it is the
distribution of the *true* expression rate across biological replicates, which
is what turns Poisson counts into [negative binomial](negative-binomial-distribution.md) counts.

**Formula.**

$$f(y) = \frac{y^{k-1} e^{-y/\theta}}{\Gamma(k)\,\theta^{k}},\ y > 0;\qquad \mathbb{E}[Y] = k\theta,\quad \operatorname{Var}(Y) = k\theta^2$$

where $k$ is the *shape* (how skewed: small $k$ is very skewed), $\theta$
("theta") the *scale* (how stretched), and $\Gamma$ the gamma function.

**Example.** $k = 2$, $\theta = 5$: mean 10, variance 50.

**In code.**

| Python | R |
|---|---|
| `rng.gamma(2, 5, size=1000)` (shape, scale) | `rgamma(1000, shape = 2, scale = 5)` |

**Where it appears.** [Topic 4](../topics/topic-4-probability-models-and-sampling-distributions.md) eq. (4.8); modules `04`, `42`.
