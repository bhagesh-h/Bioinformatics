# pi0

**In words.** The proportion of tested hypotheses that are truly null. Because
null p-values are uniform, it can be estimated from how many p-values lie in
the flat right-hand part of their histogram.

**Formula.**

$$\hat\pi_0(\lambda) = \frac{\#\{p_g > \lambda\}}{G(1 - \lambda)}$$

where $\lambda$ (typically 0.5) marks the start of the region assumed to
contain only nulls.

**Where it appears.** [Topic 8](../topics/topic-8-multiple-testing-and-selective-inference.md) eq. (8.9); modules `08`, `36`.
