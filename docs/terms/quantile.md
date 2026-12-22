# Quantile

**In words.** The value below which a given fraction of the data lies. The
median is the 0.5 quantile; the 0.9 quantile has 90% of values below it.
*Percentile* is the same thing on a 0-100 scale.

**Formula.** The $q$-quantile $Q(q)$ satisfies

$$\frac{\#\{i : y_i \le Q(q)\}}{n} \approx q,\qquad 0 < q < 1$$

where $\#\{\cdot\}$ counts the values satisfying the condition.

**Example.** For 1, 2, ..., 100, the 0.9 quantile is about 90.

**In code.**

| Python | R |
|---|---|
| `np.quantile(x, 0.9)` | `quantile(x, 0.9)` |

**Where it appears.** [Topic 3](../topics/topic-3-exploratory-data-analysis.md); modules `03`, `39`.
