# Multiple testing

**In words.** Running many tests at once, so that some false positives are
all but guaranteed unless the threshold is adjusted.

**Formula.** With $G$ independent true-null tests at level $\alpha$,

$$\mathbb{E}[\text{false positives}] = G\alpha,\qquad \Pr(\text{at least one}) = 1 - (1-\alpha)^{G}$$

**Example.** $G = 20$ tests at $\alpha = 0.05$: $1 - 0.95^{20} = 0.64$.

**Where it appears.** [Topic 8](../topics/topic-8-multiple-testing-and-selective-inference.md); modules `08`, `36`.
