# Outlier

**In words.** A value far from the rest. It may be an error or the most
interesting point in the dataset; either way it should be looked at, not
silently removed.

**Formula.** A common flagging rule (Tukey's fences) calls $y_i$ an outlier if

$$y_i < Q(0.25) - 1.5\,\text{IQR} \quad\text{or}\quad y_i > Q(0.75) + 1.5\,\text{IQR}$$

where $Q(0.25)$, $Q(0.75)$ and IQR are defined under [range and interquartile range](range-and-interquartile-range.md).

**Where it appears.** [Topic 3](../topics/topic-3-exploratory-data-analysis.md); module `03`.
