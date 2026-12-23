# t-test

**In words.** A test for differences in means that uses the
[t distribution](t-distribution.md) because the standard deviation is
estimated. The *Welch* version allows the two groups to have different
spreads and is the safe default.

**Formula.** Welch's statistic for groups A and B:

$$t = \frac{\bar y_B - \bar y_A}{\sqrt{\dfrac{s_A^2}{n_A} + \dfrac{s_B^2}{n_B}}}$$

where $\bar y$, $s$ and $n$ are each group's mean, SD and size. A *paired*
t-test is a one-sample t-test on the within-pair differences.

**In code.**

| Python | R |
|---|---|
| `st.ttest_ind(a, b, equal_var=False)` | `t.test(a, b)` (Welch by default) |

**Where it appears.** [Topic 7](../topics/topic-7-t-tests-rank-tests-and-permutation-tests.md) eq. (7.3); modules `07`, `40`.
