# Leverage and Cook's distance

**In words.** Leverage measures how unusual an observation's predictor values
are; Cook's distance measures how much the fitted coefficients move when that
observation is removed.

**Formula.**

$$h_{ii} = \big[\mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\big]_{ii},\qquad D_i = \frac{e_i^2}{p\,s^2}\cdot\frac{h_{ii}}{(1-h_{ii})^2}$$

where $h_{ii}$ is the leverage (a diagonal element of the hat matrix),
$e_i$ the residual, $p$ the number of coefficients and $s^2$ the residual
variance. The leverages sum to $p$.

**Example.** One sample at age 85 among ages 20-60 has high leverage and, if
its value is also unusual, a large Cook's distance: it alone creates a slope.

**Where it appears.** Topics [11](../topics/topic-11-linear-regression-as-the-core-framework.md), [34](../topics/topic-34-model-diagnostics-and-sensitivity-analysis.md) eq. (11.10)-(11.11); modules `11`, `34`.
