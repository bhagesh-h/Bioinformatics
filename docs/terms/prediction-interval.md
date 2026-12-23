# Prediction interval

**In words.** A range for a **new observation** (or a new study), rather than
for a mean. It is always wider than the confidence interval for the mean,
because it adds the new observation's own variability.

**Formula.** For a normal sample of size $n$ with mean $\bar y$ and SD $s$,

$$\bar y \pm t_{1-\alpha/2,\,n-1}\, s\sqrt{1 + \frac{1}{n}}$$

where $t_{1-\alpha/2,\,n-1}$ is the $t$ quantile with $n-1$ degrees of freedom.

**Example.** With $n = 25$, $\bar y = 10$, $s = 2$: $10 \pm 2.064 \times 2 \times 1.02 = 10 \pm 4.2$,
against $10 \pm 0.83$ for the mean.

**Where it appears.** Topics [38](../topics/topic-38-meta-analysis-and-evidence-synthesis.md), [39](../topics/topic-39-conformal-prediction-and-distribution-free-uncertainty.md) eq. (38.6); modules `38`, `39`.
