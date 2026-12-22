# Weighted BH and independent filtering

**In words.** Ways to spend the multiple-testing budget where it is most
useful: drop hypotheses that cannot be significant (filtering), or give each
hypothesis a weight from information that is independent of its p-value.

**Formula.** With weights $w_i \ge 0$ averaging 1 (eq. (36.1)),

$$\frac{1}{m}\sum_{i=1}^{m} w_i = 1,\qquad \text{apply BH to } p_i / w_i$$

where $m$ is the number of hypotheses. Filtering is the special case of
weights 0 or a constant.

**Example.** Weights 0.4, 0.8, 1.2, 1.6 turn p-values 0.01, 0.02, 0.03, 0.04
into 0.025 each.

**Where it appears.** Topics [8](../topics/topic-8-multiple-testing-and-selective-inference.md), [36](../topics/topic-36-multiple-testing-beyond-benjamini-hochberg.md); modules `08`, `36`, `20`.
