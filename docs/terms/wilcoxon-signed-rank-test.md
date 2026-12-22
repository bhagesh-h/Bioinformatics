# Wilcoxon signed-rank test

**In words.** A test for paired measurements that ranks the sizes of the
changes and adds up the ranks of the ones that went up. It uses more
information than the sign test and does not assume normality.

**Formula.** $W^{+} = \sum_{i: d_i > 0} \operatorname{rank}(|d_i|)$, with mean
$n(n+1)/4$ and variance $n(n+1)(2n+1)/24$ under no change, where $d_i$ are
the non-zero paired differences and $n$ their number.

**Where it appears.** [Topic 47](../topics/topic-47-paired-ordered-and-many-group-tests.md); module `47`.
