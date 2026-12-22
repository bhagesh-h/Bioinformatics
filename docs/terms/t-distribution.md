# t distribution

**In words.** A bell curve with heavier tails than the normal, used whenever
you divide by an *estimated* standard deviation instead of the true one. With
few observations that estimate is itself uncertain, so extreme values are more
likely. As the [degrees of freedom](degrees-of-freedom.md) grow it becomes the
normal.

**Formula.** If $\bar y$ is the mean of $n$ normal observations and $s$ their
sample SD,

$$T = \frac{\bar y - \mu}{s/\sqrt{n}} \sim t_{n-1},\qquad f(t) \propto \left(1 + \frac{t^2}{\nu}\right)^{-(\nu+1)/2}$$

where $t_{\nu}$ is the t distribution with $\nu$ ("nu") degrees of freedom,
here $\nu = n - 1$, and $\propto$ means "proportional to".

**Example.** The value leaving 2.5% in each tail is 1.96 for the normal but
$t_{0.975,\,15} = 2.131$ with 15 degrees of freedom and $2.776$ with 4.

**Picture.** ![t vs normal](../figures/glossary/t_distribution.png)

**In code.**

| Python | R |
|---|---|
| `st.t.ppf(0.975, df=15)` | `qt(0.975, df = 15)` |

**Where it appears.** [§0.7](../topics/basics-07-confidence-intervals.md), Topics 5, 7; modules `F5`, `05`, `07`.
