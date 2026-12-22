# Effect size

**In words.** *How big* a difference or association is, as opposed to whether
it is statistically detectable. A p-value tells you the second; an effect size
tells you the first, and is usually what matters.

**Formula.** Cohen's $d$ expresses a difference in means in standard-deviation
units:

$$d = \frac{\bar y_B - \bar y_A}{s_p},\qquad s_p = \sqrt{\frac{(n_A - 1)s_A^2 + (n_B - 1)s_B^2}{n_A + n_B - 2}}$$

where $\bar y_A$, $\bar y_B$ are the group means, $s_A$, $s_B$ their SDs,
$n_A$, $n_B$ their sizes, and $s_p$ the pooled SD.

**Example.** Means 24 and 26 g, pooled SD 2 g: $d = 1$, a large effect.

**Where it appears.** [§0.8](../topics/basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md), Topic 5; modules `F5`, `05`, `09`.
