# E-value (multiple testing)

**In words.** A statistic whose average under the null hypothesis is at most
1; large values are evidence against the null. E-values can be averaged and
remain valid under any dependence between tests.

**Formula.**

$$\mathbb{E}_{H_0}[e] \le 1,\qquad \Pr_{H_0}(e \ge 1/\alpha) \le \alpha$$

where the second statement follows from Markov's inequality.

**Example.** A likelihood ratio $e = \exp(\mu z - \mu^2/2)$ has null mean 1; an
e-value of 20 is evidence at level 0.05. (Not the same as the E-value of a
sensitivity analysis.)

**Where it appears.** [Topic 36](../topics/topic-36-multiple-testing-beyond-benjamini-hochberg.md) eq. (36.3)-(36.4); module `36`.
