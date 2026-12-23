# Lasso and ridge regression

**In words.** Regression with a penalty on the size of the coefficients.
Ridge shrinks all coefficients smoothly; the lasso sets some exactly to 0 and
so selects features; the elastic net mixes the two.

**Formula.**

$$\hat{\boldsymbol\beta} = \arg\min_{\boldsymbol\beta}\ \|\mathbf y - \mathbf X\boldsymbol\beta\|^2 + \lambda\Big(\alpha\sum_j|\beta_j| + \frac{1-\alpha}{2}\sum_j\beta_j^2\Big)$$

where $\lambda \ge 0$ is the penalty strength; $\alpha = 1$ is the lasso,
$\alpha = 0$ ridge, in between the elastic net. Ridge has the closed form
$(\mathbf X^\top\mathbf X + \lambda\mathbf I)^{-1}\mathbf X^\top\mathbf y$.

**Example.** With two nearly identical features, the lasso keeps one of them
(which one changes between resamples) while ridge keeps both with half the
coefficient each.

**Where it appears.** Topics [23](../topics/topic-23-dna-methylation-and-epigenomics.md), [31](../topics/topic-31-statistical-learning-and-biomarker-prediction.md) eq. (31.5)-(31.7); module `31`.
