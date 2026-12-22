# Box plot

**In words.** A compact picture of a distribution: a box from the first to the
third quartile with a line at the median, "whiskers" out to the most extreme
non-outlying values, and dots for [outliers](outlier.md).

**Formula.** The five numbers drawn are
$\min,\ Q(0.25),\ Q(0.5),\ Q(0.75),\ \max$, with whiskers ending at the most
extreme values inside $Q(0.25) - 1.5\,\text{IQR}$ and $Q(0.75) + 1.5\,\text{IQR}$.

**Picture.** ![Box plot](../figures/glossary/box_plot.png)

**In code.**

| Python | R |
|---|---|
| `plt.boxplot(x)` | `boxplot(x)` |

**Where it appears.** [Topic 3](../topics/topic-3-exploratory-data-analysis.md); modules `03`, `12`.
