# Mann-Whitney test

**In words.** A rank-based comparison of two groups (also called the Wilcoxon
rank-sum test). It does **not** test medians; it tests whether a value from
one group tends to be larger than a value from the other.

**Formula.**

$$U = \sum_{i \in B}\sum_{j \in A}\mathbb{1}\{y_i > y_j\},\qquad \frac{U}{n_A n_B} = \widehat{\Pr}(Y_B > Y_A)$$

where the double sum counts, over all pairs, how often the B value beats the
A value.

**Where it appears.** [Topic 7](../topics/topic-7-t-tests-rank-tests-and-permutation-tests.md) eqs. (7.6)-(7.7); modules `07`, `40`.
