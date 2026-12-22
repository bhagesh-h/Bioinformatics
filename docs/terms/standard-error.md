# Standard error

**In words.** The standard deviation of an *estimate* across repeat
experiments: how much the answer itself would wobble. It shrinks as the
sample grows, unlike the [standard deviation](standard-deviation.md) of the
data, which does not.

**Formula.** For a sample mean,

$$\operatorname{SE}(\bar y) = \frac{\sigma}{\sqrt{n}} \approx \frac{s}{\sqrt{n}}$$

where $\sigma$ is the population SD, $s$ the sample SD used in its place, and
$n$ the number of **independent** units.

**Example.** $s = 4$ g, $n = 16$ mice: SE $= 4/4 = 1$ g. With 64 mice it is
0.5 g: four times the data for half the uncertainty.

**Picture.** ![SD vs SE error bars](../figures/glossary/sd_vs_se.png)

**In code.**

| Python | R |
|---|---|
| `np.std(x, ddof=1) / np.sqrt(len(x))` | `sd(x) / sqrt(length(x))` |

**Where it appears.** [§0.6](../topics/basics-06-estimates-standard-errors-and-why-averaging-works.md), eqs. (0.27)-(0.29); modules `F4`, `F5`, `05`.
