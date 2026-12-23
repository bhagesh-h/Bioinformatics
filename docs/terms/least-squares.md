# Least squares

**In words.** The standard way to fit a linear model: choose the coefficients
that make the sum of squared residuals as small as possible.

**Formula.**

$$\hat{\boldsymbol\beta} = \arg\min_{\boldsymbol\beta} \sum_{i=1}^{n}\big(y_i - \mathbf{x}_i^\top\boldsymbol\beta\big)^2 = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}$$

where $\mathbf{x}_i^\top$ is row $i$ of the design matrix, $^\top$ means
transpose, and $^{-1}$ matrix inverse.

**Where it appears.** [Topic 11](../topics/topic-11-linear-regression-as-the-core-framework.md) eq. (11.2); modules `11`, `16`.
