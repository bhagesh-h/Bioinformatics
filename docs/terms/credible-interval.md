# Credible interval

**In words.** The Bayesian counterpart of a confidence interval: a range that
contains the parameter with a stated posterior probability.

**Formula.** A central $1-\alpha$ credible interval $[L, U]$ satisfies

$$\Pr(L \le \theta \le U \mid y) = 1 - \alpha$$

where the probability is taken over the posterior $p(\theta \mid y)$; $L$ and
$U$ are its $\alpha/2$ and $1-\alpha/2$ quantiles.

**Example.** For the posterior Beta(15, 7) the 2.5% and 97.5% quantiles are
about 0.48 and 0.85: given the data and prior, $\theta$ lies in that range
with probability 0.95.

**Where it appears.** [Topic 33](../topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md); module `33`.
