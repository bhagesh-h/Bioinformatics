# Spline

**In words.** A smooth curve built from pieces of polynomials joined at knots,
used to let an effect bend without choosing a formula in advance.

**Formula.** A regression spline writes the effect of $x$ as

$$f(x) = \sum_{k=1}^{K} \beta_k\, b_k(x)$$

where $b_k$ are fixed basis functions (for example cubic B-splines) and
$\beta_k$ coefficients estimated like any other regression coefficients.

**Example.** With $K = 4$ basis functions a dose-response curve can rise and
then flatten, using 4 coefficients instead of 1.

**Where it appears.** Topics [11](../topics/topic-11-linear-regression-as-the-core-framework.md), [28](../topics/topic-28-time-course-longitudinal-and-survival-data.md), [41](../topics/topic-41-trajectory-inference-and-pseudotime.md) eq. (11.13), (41.2); modules `11`, `28b`, `41`.
