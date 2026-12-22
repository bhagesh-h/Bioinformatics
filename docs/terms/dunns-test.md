# Dunn's test

**In words.** Pairwise comparisons after a Kruskal-Wallis test, using the
mean ranks of the groups from one joint ranking, followed by a
multiple-testing adjustment.

**Formula.** $z_{ij} = (\bar R_i - \bar R_j) / \sqrt{\tfrac{N(N+1)}{12}(1/n_i + 1/n_j)}$,
where $\bar R_i$ and $n_i$ are the mean rank and size of group $i$ and $N$
the total number of values.

**Where it appears.** [Topic 47](../topics/topic-47-paired-ordered-and-many-group-tests.md); module `47`.
