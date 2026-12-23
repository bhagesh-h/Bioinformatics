# Prior and posterior

**In words.** In Bayesian statistics the **prior** is what you believe about a
parameter before seeing the data; the **posterior** is the updated belief after
the data. The data enter through the likelihood.

**Formula.** By Bayes' theorem applied to a parameter,

$$p(\theta \mid y) = \frac{p(y \mid \theta)\,p(\theta)}{p(y)} \propto L(\theta; y)\,p(\theta)$$

where $\theta$ is the parameter, $y$ the data, $p(\theta)$ the prior,
$L(\theta; y) = p(y \mid \theta)$ the likelihood, $p(\theta \mid y)$ the
posterior and $p(y)$ a constant that makes the posterior integrate to 1.

**Example.** A methylation proportion with a flat prior Beta(1, 1) and 14
methylated reads out of 20 has posterior Beta(1 + 14, 1 + 6) = Beta(15, 7),
with mean $15/22 = 0.68$.

**Where it appears.** [Topic 33](../topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md) eq. (33.1)-(33.3); modules `33`, `43`.
