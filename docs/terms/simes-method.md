# Simes' method

**In words.** A way to combine several p-values into one that tests "none
of these hypotheses is false". csaw uses it to turn the p-values of the
windows in a region into one p-value per region, so the false discovery
rate can be controlled over regions rather than windows.

**Formula.** With $p_{(1)} \le \dots \le p_{(m)}$ the sorted p-values of
$m$ windows,

$$p_{\text{Simes}} = \min_{i = 1,\dots,m} \frac{m\, p_{(i)}}{i}.$$

It is valid when the p-values are independent or positively correlated.

**Example.** Window p-values 0.001, 0.2 and 0.5 give
$\min(3 \times 0.001, 1.5 \times 0.2, 0.5) = 0.003$.

**In code.** Python `np.min(m * np.sort(p) / np.arange(1, m + 1))`; R
`min(length(p) * sort(p) / seq_along(p))`.

**Where it appears.** [Topic 58](../topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md), eq. (58.8); module `58`; see also
[Benjamini-Hochberg](benjamini-hochberg.md).
