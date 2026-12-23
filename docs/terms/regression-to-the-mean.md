# Regression to the mean

**In words.** Units selected for an extreme first measurement are, on
average, less extreme when measured again, with no treatment at all.

**Formula.** For two measurements with mean $\mu$ and correlation $\rho$,

$$\mathbb E[Y_2 - Y_1 \mid Y_1 = y_1] = (\rho - 1)(y_1 - \mu)$$

**Example.** Mean 100, $\rho = 0.6$, first value 130: the expected second value
is 118, an apparent improvement of 12.

**Where it appears.** [Topic 37](../topics/topic-37-measurement-error-attenuation-and-regression-to-the-mean.md) eq. (37.5)-(37.6); module `37`.
