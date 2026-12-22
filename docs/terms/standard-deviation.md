# Standard deviation

**In words.** The square root of the variance, which puts spread back in the
original units. Roughly, the typical distance of a value from the mean.

**Formula.**

$$s = \sqrt{s^2} = \sqrt{\frac{1}{n-1}\sum_{i=1}^{n}(y_i - \bar{y})^2}$$

where $s^2$ is the sample [variance](variance.md). The population version is
$\sigma = \sqrt{\sigma^2}$.

**Example.** $s^2 = 4\ \text{g}^2$ gives $s = 2$ g. For roughly bell-shaped
data, about 68% of values lie within $\bar y \pm s$ and 95% within
$\bar y \pm 2s$.

**Picture.** ![Standard deviation](../figures/glossary/standard_deviation.png)

**In code.**

| Python | R |
|---|---|
| `np.std(x, ddof=1)` | `sd(x)` |

**Where it appears.** [§0.5](../topics/basics-05-distributions.md); modules `F3`, `F4`.
