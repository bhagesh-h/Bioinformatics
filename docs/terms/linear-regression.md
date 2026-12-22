# Linear regression

**In words.** A model in which the expected outcome is a straight-line (or
flat-plane) function of the predictors. It is the core framework: t-tests,
ANOVA and many other tests are special cases of it.

**Formula.**

$$y_i = \beta_0 + \beta_1 x_{i1} + \dots + \beta_p x_{ip} + \varepsilon_i,\qquad \varepsilon_i \sim \mathcal{N}(0, \sigma^2)$$

or in matrix form $\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon$, where
$\beta_0$ is the intercept, $\beta_j$ the slope for predictor $j$, and
$\mathbf{X}$ the [design matrix](design-matrix.md).

**Picture.** ![Linear regression](../figures/glossary/regression.png)

**In code.**

| Python | R |
|---|---|
| `smf.ols("y ~ x", data=df).fit()` | `lm(y ~ x, data = df)` |

**Where it appears.** [Topic 11](../topics/topic-11-linear-regression-as-the-core-framework.md); module `11`.
