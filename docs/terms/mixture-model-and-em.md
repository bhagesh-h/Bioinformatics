# Mixture model and EM

**In words.** A mixture model explains a distribution with several humps as
hidden groups. The EM algorithm fits it by alternating two steps: work out
each point's chance of belonging to each group, then update each group's
mean and spread with those chances as weights.

**Formula.** $f(y) = \sum_k \pi_k\,\phi(y; \mu_k, \sigma_k^2)$, where $\pi_k$
are the group shares and $\phi$ the normal density.

**Where it appears.** [Topic 51](../topics/topic-51-mixtures-the-em-algorithm-and-information.md); modules `51`, `50`.
