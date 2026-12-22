# Trend test

**In words.** A test that a proportion rises (or falls) steadily across
ordered groups, such as 0, 1 or 2 copies of an allele. It spends one degree
of freedom on that one pattern, so it has more power than a general test
when the pattern is there.

**Formula.** Cochran-Armitage:
$Z = \sum_j t_j(r_j - n_j\bar p) / \sqrt{\bar p(1-\bar p)[\sum_j n_j t_j^2 - (\sum_j n_j t_j)^2/N]}$,
where group $j$ has score $t_j$, $n_j$ members and $r_j$ cases, $N$ is the
total and $\bar p$ the overall share of cases.

**Where it appears.** [Topic 47](../topics/topic-47-paired-ordered-and-many-group-tests.md); modules `47`, `24`.
