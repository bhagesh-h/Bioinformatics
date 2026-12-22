# Correlation

**In words.** Covariance rescaled to lie between -1 and +1, so it no longer
depends on units. +1 is a perfect rising straight line, -1 a perfect falling
line, 0 no *linear* relationship (there may still be a curved one).

**Formula.** The Pearson correlation is

$$r = \frac{s_{xy}}{s_x\, s_y}$$

where $s_{xy}$ is the [covariance](covariance.md) and $s_x$, $s_y$ are the
[standard deviations](standard-deviation.md) of $x$ and $y$.

**Example.** Continuing the covariance example: $s_x = 1$, $s_y = 2$, so
$r = 2 / (1 \times 2) = 1$, a perfect line.

**Picture.** ![Correlation](../figures/glossary/correlation.png)

**In code.**

| Python | R |
|---|---|
| `np.corrcoef(x, y)[0, 1]` | `cor(x, y)` |

**Where it appears.** [§0.9](../topics/basics-09-how-statistics-connects-variables.md), Topic 10; modules `F6`, `10`.
