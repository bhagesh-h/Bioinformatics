# Variance

**In words.** How spread out the values are. It is the average of the
*squared* distances of each value from the mean. Squaring makes every distance
positive and weights large distances heavily.

**Formula.** For a sample,

$$s^2 = \frac{1}{n-1}\sum_{i=1}^{n}\left(y_i - \bar{y}\right)^2$$

and for a random variable,

$$\sigma^2 = \operatorname{Var}(Y) = \mathbb{E}\big[(Y - \mu)^2\big]$$

where $y_i - \bar{y}$ is how far value $i$ lies from the sample mean,
$n - 1$ is the [degrees of freedom](degrees-of-freedom.md) (dividing by $n-1$
rather than $n$ corrects for measuring distances from $\bar y$ rather than
from the true $\mu$), $\mathbb{E}$ is the [expected value](expected-value.md),
and $\sigma^2$ ("sigma squared") the population variance.

**Example.** Weights 20, 22, 24 g. Mean 22. Distances $-2, 0, +2$; squared
$4, 0, 4$; sum 8; divide by $n-1 = 2$: $s^2 = 4\ \text{g}^2$.

**Picture.** ![Variance as squared distances](../figures/glossary/variance.png)

**In code.**

| Python | R |
|---|---|
| `np.var(x, ddof=1)` (the `ddof=1` means divide by $n-1$) | `var(x)` (always divides by $n-1$) |

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md), eqs. (0.11)-(0.15); modules `F3`, `F4`.
