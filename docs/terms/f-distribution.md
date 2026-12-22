# F distribution

**In words.** The ratio of two independent chi-square variables, each divided
by its degrees of freedom. It is the distribution of the ANOVA test
statistic: "how much larger is the variation between groups than within
them?"

**Formula.**

$$F = \frac{X_1 / d_1}{X_2 / d_2} \sim F_{d_1, d_2},\qquad X_1 \sim \chi^2_{d_1},\ X_2 \sim \chi^2_{d_2}$$

where $d_1$ and $d_2$ are the two degrees of freedom. With $d_1 = 1$,
$F = T^2$ for a $t$ statistic with $d_2$ degrees of freedom.

**Where it appears.** Topics [11](../topics/topic-11-linear-regression-as-the-core-framework.md), [12](../topics/topic-12-anova-factorial-designs-and-contrasts.md); modules `07`, `11`, `12`.
