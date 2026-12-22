# Variant allele fraction

**In words.** The share of sequencing reads at a site that carry a mutation.
For a mutation present in one copy in a clone of blood cells, it is about
half the share of cells in the clone. Small clones give few mutant reads, so
at low sequencing depth they are often missed.

**Formula.** With depth $d$ (reads covering the site) and variant allele
fraction $f$, the number of mutant reads is $A \sim \text{Binomial}(d, f)$, and a
caller that needs at least $a$ mutant reads finds the mutation with
probability

$$P(A \ge a) = 1 - \sum_{k=0}^{a-1} \binom{d}{k} f^k (1-f)^{d-k}.$$

**Example.** At 40x depth, needing 3 mutant reads: a clone with $f = 2\%$ is
found with probability 0.05, one with $f = 10\%$ with probability 0.78.

**In code.** Python `scipy.stats.binom.sf(a - 1, d, f)`; R
`stats::pbinom(a - 1, d, f, lower.tail = FALSE)`.

**Where it appears.** [Topic 53](../topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md), eq. (53.6); module `53`.
