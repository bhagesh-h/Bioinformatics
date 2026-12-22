# Skewness

**In words.** How lopsided a distribution is. *Right-skewed* data have a long
tail of large values (incomes, gene expression, concentrations); the mean then
sits to the right of the median.

**Formula.**

$$\text{skew} = \frac{\frac{1}{n}\sum_{i=1}^{n}(y_i - \bar y)^3}{s^3}$$

where cubing keeps the sign of each distance, so large values above the mean
make the result positive.

**Example.** Expression values 1, 2, 2, 3, 40 have skewness near 1.5: one very
large value drags the mean (9.6) far above the median (2).

**Picture.** ![Skewness](../figures/glossary/skewness.png)

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topic 3; modules `F3`, `F4`, `03`.
