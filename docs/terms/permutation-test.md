# Permutation test

**In words.** A test that builds the null distribution by shuffling the group
labels many times and recomputing the statistic. If the labels do not matter,
the observed statistic should look like the shuffled ones.

**Formula.** With $B$ shuffles giving statistics $T^{(1)}, \dots, T^{(B)}$,

$$p = \frac{1 + \#\{b : |T^{(b)}| \ge |t_{\text{obs}}|\}}{1 + B}$$

where the $+1$ counts the observed arrangement as one of the possibilities.
It assumes the units are exchangeable under the null.

**Where it appears.** [Topic 7](../topics/topic-7-t-tests-rank-tests-and-permutation-tests.md); modules `07`, `29`.
