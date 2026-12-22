# Sign test

**In words.** A test that uses only the direction of each change (up or
down), not its size. If nothing is going on, ups and downs are equally
likely.

**Formula.** With $S$ rises among $n$ non-zero changes,

$$S \sim \text{Binomial}\!\left(n, \tfrac12\right)$$

under no effect; the p-value adds the binomial probabilities at least as
extreme as $S$.

**Example.** 40 of 50 replicated CpGs move in the same direction as in the
discovery study: $p \approx 2 \times 10^{-5}$.

**Where it appears.** [Topic 47](../topics/topic-47-paired-ordered-and-many-group-tests.md); modules `47`, `53`.
