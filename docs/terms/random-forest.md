# Random forest

**In words.** Many deep decision trees, each grown on a bootstrap sample
and allowed only a random subset of features, whose votes are averaged.
Averaging decorrelated trees reduces variance.

**Formula.** For $B$ trees with variance $\sigma^2$ and pairwise correlation
$\rho$, the average has variance $\rho\sigma^2 + (1-\rho)\sigma^2/B$.

**Where it appears.** [Topic 52](../topics/topic-52-trees-forests-embeddings-and-nmf.md); module `52`.
