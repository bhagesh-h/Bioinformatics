# Confidence interval

**In words.** A range computed from the data by a procedure that, across
repeated experiments, contains the true value a stated fraction of the time
(usually 95%). The 95% describes the *procedure*, not your particular
interval.

**Formula.** For a mean,

$$\bar y \ \pm\ t_{1-\alpha/2,\ n-1}\,\frac{s}{\sqrt{n}}$$

where $t_{1-\alpha/2,\,n-1}$ is the value of the
[t distribution](t-distribution.md) with $n-1$ degrees of freedom that leaves
$\alpha/2$ in the upper tail (2.131 for $n = 16$, $\alpha = 0.05$), and
$1 - \alpha$ is the coverage (0.95).

**Example.** $\bar y = 50.9$, $s = 11.4$, $n = 16$: $50.9 \pm 2.131 \times 2.85 = (44.8,\ 57.0)$.

**Picture.** ![Confidence intervals](../figures/glossary/confidence_interval.png)

**Where it appears.** [§0.7](../topics/basics-07-confidence-intervals.md), Topic 5; modules `F5`, `05`.
