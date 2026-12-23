# q-value

**In words.** The smallest FDR at which a given test would be called
significant. A gene with $q = 0.03$ is on the list if you are willing to
accept 3% false discoveries.

**Formula.** $\hat q(p_{(j)}) = \min_{t \ge p_{(j)}} \dfrac{\hat\pi_0\, G\, t}{\#\{p_m \le t\}}$,
where $\hat\pi_0$ is the estimated [proportion of nulls](pi0.md).

**Where it appears.** [Topic 8](../topics/topic-8-multiple-testing-and-selective-inference.md) eq. (8.10); module `08`.
