# Histogram

**In words.** A bar chart of how many values fall in each of a series of
equal-width bins. It shows the *shape* of the data: where it is centred, how
spread out, whether it is skewed or has two humps.

**Formula.** For bins $[b_k, b_{k+1})$ of width $h$, bar $k$ has height

$$\text{count}_k = \#\{i : b_k \le y_i < b_{k+1}\}\qquad\text{or}\qquad \text{density}_k = \frac{\text{count}_k}{n h}$$

where the *density* version makes the total area of the bars equal to 1, so
it can be overlaid on a [distribution](distribution.md) curve.

**Picture.** ![Histogram](../figures/glossary/histogram.png)

**In code.**

| Python | R |
|---|---|
| `plt.hist(x, bins=30)` | `hist(x, breaks = 30)` |

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topic 3; nearly every module.
