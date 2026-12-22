# Parametric and nonparametric methods

**In words.** A parametric method assumes the data follow a distribution
family described by a few parameters (normal, Poisson); a nonparametric method
avoids that assumption, usually by working with ranks or permutations.

**Formula.** The two-sample t-test (parametric) uses
$t = (\bar y_1 - \bar y_2)/\mathrm{SE}$; the Mann-Whitney test (nonparametric)
uses only ranks,

$$U = R_1 - \frac{n_1(n_1+1)}{2}$$

where $R_1$ is the sum of the ranks of group 1 in the pooled sample and $n_1$
its size.

**Example.** Replacing the largest value by 1,000,000 changes $t$ a lot but $U$
not at all: ranks are unaffected by how extreme the extreme value is.

**Where it appears.** [Topic 7](../topics/topic-7-t-tests-rank-tests-and-permutation-tests.md); module `07`.

---

# 6. Testing: could this have happened by chance?

An estimate is rarely exactly zero even when nothing is going on. A test asks
whether the observed result is surprising under the assumption that nothing
is going on.
