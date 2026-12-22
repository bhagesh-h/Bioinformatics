# Effective number of tests

**In words.** How many independent tests a set of correlated tests is
worth. Testing each at $\alpha$ divided by this number is less strict than
Bonferroni and more honest than no correction.

**Formula.** Li and Ji: $M_e = \sum_k [\mathbb 1(\lambda_k \ge 1) + (\lambda_k - \lfloor\lambda_k\rfloor)]$,
where $\lambda_k$ are the eigenvalues of the tests' correlation matrix.

**Where it appears.** [Topic 55](../topics/topic-55-statistics-for-intervention-studies.md); module `55`.
