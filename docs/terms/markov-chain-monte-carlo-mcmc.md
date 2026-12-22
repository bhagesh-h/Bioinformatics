# Markov chain Monte Carlo (MCMC)

**In words.** A way to draw samples from a posterior that has no formula: a
random walk whose steps are accepted or rejected so that, in the long run, it
visits values in proportion to their posterior probability.

**Formula.** The Metropolis rule proposes $\theta'$ near the current $\theta$
and accepts it with probability

$$a = \min\left\{1,\ \frac{p(\theta' \mid y)}{p(\theta \mid y)}\right\}$$

Several chains are compared with $\hat R$ (eq. (33.7a)); values near 1 mean
they agree.

**Example.** Four chains started at different values that all settle around
0.68 with $\hat R = 1.00$ have mixed; chains that never meet ($\hat R = 1.8$)
have not.

**Where it appears.** [Topic 33](../topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md); module `33`.
