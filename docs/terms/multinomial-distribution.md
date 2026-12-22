# Multinomial distribution

**In words.** The counts in $K$ categories when $n$ items are sorted
independently into them, such as reads assigned to $K$ taxa. Because the
counts must add up to $n$, one category rising pushes the others down.

**Formula.**

$$\Pr(Y_1 = y_1, \dots, Y_K = y_K) = \frac{n!}{y_1!\cdots y_K!}\,p_1^{y_1}\cdots p_K^{y_K},\qquad \sum_k y_k = n$$

$$\mathbb{E}[Y_k] = np_k,\quad \operatorname{Var}(Y_k) = np_k(1-p_k),\quad \operatorname{Cov}(Y_j, Y_k) = -np_jp_k$$

where $p_k$ is the probability of category $k$ (the $p_k$ add up to 1). The
negative covariance is the mathematical form of
[compositional](compositional-data.md) closure.

**Where it appears.** Topics [22](../topics/topic-22-flow-mass-and-imaging-cytometry.md), [26](../topics/topic-26-microbiome-and-compositional-data.md); modules `22`, `26`.
