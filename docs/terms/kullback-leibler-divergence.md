# Kullback-Leibler divergence

**In words.** How different one distribution is from another: the average
log-likelihood ratio when data come from the first. It is zero only when
they are the same, and it is not symmetric.

**Formula.** $D_{\text{KL}}(p \,\|\, q) = \sum_x p(x)\log[p(x)/q(x)]$.

**Where it appears.** [Topic 51](../topics/topic-51-mixtures-the-em-algorithm-and-information.md); modules `51`, `33`.
