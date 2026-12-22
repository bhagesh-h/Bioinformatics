# Mean

**In words.** The average: add the values up and divide by how many there are.
It is the balance point of the data, and it is pulled by extreme values.

**Formula.**

$$\bar{y} = \frac{1}{n}\sum_{i=1}^{n} y_i$$

where $y_i$ is the $i$-th value, $n$ the number of values, and $\bar{y}$
("y-bar") the sample mean. For a whole population the same quantity is written
$\mu$.

**Example.** Weights 22.1, 24.8, 23.0, 25.5, 21.9: sum 117.3, divided by 5 is
$\bar{y} = 23.46$ g.

**Picture.** ![Mean and median](../figures/glossary/mean_median.png)

**In code.**

| Python | R |
|---|---|
| `np.mean(weight)` | `mean(weight)` |

**Where it appears.** [§0.2](../topics/basics-02-variables-the-things-you-measure.md), eq. (0.1); modules `F1`, `F3`.
