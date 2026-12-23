# Topic 11: Linear regression as the core framework

**Notebook:** `11` [Python](../../statsPy/notebooks/core/11_linear_models.ipynb) | [R](../../statsR/notebooks/core/11_linear_models.Rmd), step 20 of 74 in the [reading order](../guide/reading-order.md).

## The question

Almost every classical method in this curriculum is $\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon$
with a different $\mathbf{X}$. Learn the algebra once.

## Model

$$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon, \qquad
\mathbb{E}[\boldsymbol\varepsilon] = \mathbf{0}, \quad
\operatorname{Var}(\boldsymbol\varepsilon) = \sigma^2\mathbf{I}_n. \tag{11.1}$$

where $\mathbf{y}$ is the $n$-vector of outcomes, $\mathbf{X}$ the $n \times p$
*[design matrix](../terms/design-matrix.md)* (one row per observation, one column per coefficient; the first
column is usually all 1s for the intercept), $\boldsymbol\beta$ the $p$
coefficients, $\boldsymbol\varepsilon$ the errors, and $\mathbf{I}_n$ the
identity matrix: errors independent with equal [variance](../terms/variance.md) $\sigma^2$.

## Key equations

**[Least squares](../terms/least-squares.md).** Minimising $\|\mathbf{y}-\mathbf{X}\boldsymbol\beta\|^2$ gives
the normal equations $\mathbf{X}^\top\mathbf{X}\boldsymbol\beta = \mathbf{X}^\top\mathbf{y}$, hence

$$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}. \tag{11.2}$$

Geometrically, $\hat{\mathbf{y}} = \mathbf{H}\mathbf{y}$ is the orthogonal
projection of $\mathbf{y}$ onto the column space of $\mathbf{X}$, where

$$\mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top \tag{11.3}$$

is the **hat matrix**: symmetric, idempotent ($\mathbf{H}^2=\mathbf{H}$), with
$\operatorname{tr}(\mathbf{H}) = p$. In practice never invert
$\mathbf{X}^\top\mathbf{X}$ numerically; use the QR or [SVD](../terms/eigenvalue-and-singular-value.md) decomposition, which
is what `lm()` and `numpy.linalg.lstsq` do. Forming $\mathbf{X}^\top\mathbf{X}$
squares the condition number and destroys precision on collinear designs.

**[Sampling distribution](../terms/sampling-distribution.md).**

$$\operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1},
\qquad \hat\sigma^2 = \frac{\|\mathbf{y}-\hat{\mathbf{y}}\|^2}{n-p} = \frac{\mathrm{RSS}}{n-p}. \tag{11.4}$$

$$t_j = \frac{\hat\beta_j}{\widehat{\operatorname{SE}}(\hat\beta_j)} \ \sim\ t_{n-p}
\quad\text{under } H_0:\beta_j = 0. \tag{11.5}$$

where $\hat\beta_j$ is the $j$-th fitted coefficient,
$\widehat{\operatorname{SE}}(\hat\beta_j)$ its [standard error](../terms/standard-error.md) (the square root of
the $j$-th diagonal entry of (11.4) with $\hat\sigma^2$ plugged in), $t_j$ its
t statistic, and $t_{n-p}$ the [t distribution](../terms/t-distribution.md) with $n - p$ [degrees of freedom](../terms/degrees-of-freedom.md).

By the **Gauss-Markov theorem**, $\hat{\boldsymbol\beta}$ is the best linear
unbiased [estimator](../terms/estimator.md) under (11.1) - note that this requires neither normality nor
any distributional assumption beyond the first two moments. Normality is needed
only for the *exactness* of (11.5) in small samples.

**Interpretation of a coefficient.** $\beta_j$ is the expected change in $y$ per
unit change in $x_j$ **holding all other predictors in the model fixed**:

$$\beta_j = \mathbb{E}\big[y \mid x_j = v + 1,\ \mathbf{x}_{-j}\big] - \mathbb{E}\big[y \mid x_j = v,\ \mathbf{x}_{-j}\big] \tag{11.5a}$$

where $v$ is any value of $x_j$ and $\mathbf{x}_{-j}$ all the other predictors,
held at the same values in both terms. Change
the [covariate](../terms/covariate.md) set and $\beta_j$ changes meaning - this is not instability, it is
a different [estimand](../terms/estimand.md). It is also why adding covariates without a causal argument
(Topic 32) is not "being careful".

**Nested-model comparison (partial F).**

$$F = \frac{(\mathrm{RSS}_0 - \mathrm{RSS}_1)/(p_1 - p_0)}{\mathrm{RSS}_1/(n-p_1)}
\ \sim\ F_{p_1-p_0,\; n-p_1}. \tag{11.6}$$

where $F$ is the F statistic, $\mathrm{RSS}_0$ and $\mathrm{RSS}_1$ the [residual](../terms/residual.md)
sums of squares of the smaller and the larger model, $p_0 < p_1$ their numbers
of coefficients, and $F_{a,b}$ the [F distribution](../terms/f-distribution.md) with $a$ and $b$ degrees of
freedom. The numerator is the drop in unexplained variation per added
coefficient; the denominator is $\hat\sigma^2$ of the larger model.

**Variance explained.**

$$R^2 = 1 - \frac{\mathrm{RSS}}{\mathrm{TSS}}, \qquad
R^2_{\text{adj}} = 1 - \frac{\mathrm{RSS}/(n-p)}{\mathrm{TSS}/(n-1)}. \tag{11.7}$$

where $\mathrm{RSS} = \sum_i (y_i - \hat y_i)^2$ is the residual sum of squares,
$\mathrm{TSS} = \sum_i (y_i - \bar y)^2$ the total sum of squares, $R^2$ the
fraction of variance explained, and $R^2_{\text{adj}}$ the version that divides
each by its degrees of freedom.

$R^2$ never decreases when predictors are added, so it cannot be used for model
selection; $R^2_{\text{adj}}$ penalises $p$ but is still not a validation metric
(Topic 31).

**Two intervals that are constantly confused.** For a new point $\mathbf{x}_0$:

$$\text{CI for the mean: } \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{\mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}, \tag{11.8}$$

$$\text{PI for an observation: } \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{1 + \mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}. \tag{11.9}$$

where $\mathbf{x}_0$ is the covariate vector of the new point,
$\hat y_0 = \mathbf{x}_0^\top\hat{\boldsymbol\beta}$ its prediction,
$t_{1-\alpha/2,n-p}$ the t [quantile](../terms/quantile.md) with $n - p$ degrees of freedom, and
$\hat\sigma$ the residual SD from (11.4).

The extra $1$ in (11.9) is the irreducible noise of a single new observation.
The [prediction interval](../terms/prediction-interval.md) does **not** shrink to zero as $n \to \infty$.

**[Leverage](../terms/leverage-and-cooks-distance.md), residuals, influence.**

$$h_{ii} = \mathbf{x}_i^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_i,
\qquad r_i = \frac{e_i}{\hat\sigma\sqrt{1-h_{ii}}}, \tag{11.10}$$

$$D_i = \frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}
\quad\text{(Cook's distance).} \tag{11.11}$$

where $\mathbf{x}_i$ is row $i$ of $\mathbf{X}$, $h_{ii}$ its *leverage* (how
far $\mathbf{x}_i$ sits from the centre of the covariates; the $h_{ii}$ sum to
$p$), $e_i = y_i - \hat y_i$ the raw residual, $r_i$ the *standardised residual*
(the residual divided by its own SD), and $D_i$ *Cook's distance* (how much the
fitted values move when observation $i$ is deleted).

![Intervals and influence](../figures/topics/t11_ci_pi_influence.png)

*Left: the narrow band is where the mean line could be (11.8); the wide band is where a new observation will land (11.9). Right: one point far out in $x$ (high leverage) with a residual drags the fit; Cook's distance flags it.*

Rules of thumb: flag $h_{ii} > 2p/n$ and $D_i > 4/n$. Note the two are distinct -
high leverage means unusual *predictors*, large residual means unusual
*outcome*; influence requires both.

**Collinearity.**

$$\mathrm{VIF}_j = \frac{1}{1 - R_j^2}, \tag{11.12}$$

where $R_j^2$ is from regressing $x_j$ on the other predictors. $\mathrm{VIF}_j$
multiplies $\operatorname{Var}(\hat\beta_j)$. [VIF](../terms/variance-inflation-factor.md) $> 10$ ($R_j^2 > 0.9$) is
serious. Perfect collinearity makes $\mathbf{X}^\top\mathbf{X}$ singular - this
is exactly what happens when batch is confounded with condition, and it is the
algebraic form of "the design cannot answer the question".

**Nonlinearity via basis expansion.** [Linear models](../terms/linear-regression.md) are linear *in the
parameters*, not in the covariates. With a [spline](../terms/spline.md) basis $\{B_k\}$:

$$\mathbb{E}[y \mid x] = \beta_0 + \sum_{k=1}^{K}\beta_k B_k(x). \tag{11.13}$$

where $B_1(x), \dots, B_K(x)$ are $K$ fixed curves in $x$ (for a spline,
smooth cubic pieces joined at points called *knots*), $\beta_k$ their
coefficients, and $K$ the number of basis functions, which sets how wiggly the
fitted curve can be.

Natural cubic splines constrain the fit to be linear beyond the boundary knots,
which controls the wild tail behaviour of unrestricted polynomials. This is the
right way to model dose-response and time courses (Topic 28).

**Centering changes interpretation, not fit.** In $y = \beta_0 + \beta_1 x_1 +
\beta_2 x_2 + \beta_3 x_1x_2$, $\beta_1$ is the effect of $x_1$ **when
$x_2 = 0$**. If $x_2 = 0$ is outside the observed range, $\beta_1$ is an
extrapolation. Centering $x_2$ at its mean makes $\beta_1$ the effect at the
average $x_2$ - usually what you meant.

## Assumptions, in order of how much they matter

1. **[Independence](../terms/independence-of-observations.md)**: violation is catastrophic and invisible in residual plots.
   Fix by design or with Topic 14.
2. **Correct mean structure (linearity)**: biases the estimate itself.
3. **Homoscedasticity**: biases standard errors; fix with (5.14) or weights.
4. **Normality of residuals**: least important; the [CLT](../terms/central-limit-theorem.md) (4.5) handles it for
   inference on $\hat\beta$ at moderate $n$.

## Diagnostics

`plot(lm_fit)` gives all four you need: residuals vs fitted (linearity),
Q-Q (normality), scale-location ([heteroscedasticity](../terms/heteroscedasticity.md)), residuals vs leverage with
Cook's contours (influence). Inspect the design matrix with `qr(X)$rank` before
fitting $G$ feature-wise models - a rank-deficient design fails identically for
all 20,000 genes.

## Decision rules

1. Write the design matrix and check its rank first.
2. Choose covariates from a causal diagram (Topic 32), not from stepwise
   selection, which invalidates all subsequent [p-values](../terms/p-value.md).
3. Centre continuous predictors involved in [interactions](../terms/interaction.md).
4. Prefer robust SEs (5.14) over dropping data when variance is non-constant.

## Why this topic matters

Treat linear regression as the common language connecting [t-tests](../terms/t-test.md), [ANOVA](../terms/anova.md), covariate adjustment, factorial experiments, trends, interactions, and many omics methods.

### What it covers

- Response, predictors, coefficients, residuals, fitted values, and design matrices.
- Intercepts, reference levels, dummy variables, and [contrasts](../terms/contrast.md).
- Simple and multiple regression.
- Continuous and categorical predictors.
- [Confounder](../terms/confounder.md) adjustment and precision covariates.
- Interactions and effect modification.
- Polynomial terms, splines, and nonlinear trends.
- Nested-model comparison and partial F-tests.
- Prediction intervals versus [confidence intervals](../terms/confidence-interval.md).
- Centering, scaling, and interpretable parameterization.
- Collinearity, rank deficiency, aliasing, and variance inflation.
- Residual normality, linearity, independence, homoscedasticity, and influential observations.
- Robust standard errors and robust regression.

### Data to practise on

- Continuous biomarker outcome with age, sex, treatment, and batch covariates.
- Microarray or transformed proteomics intensities.
- Time-course measurements using splines and treatment-by-time interactions.
- A factorial perturbation experiment.

### What you should be able to decide

- Interpret coefficients conditionally and on the correct scale.
- Distinguish confounding from [mediation](../terms/mediator.md) and effect modification.
- Diagnose a design matrix before fitting thousands of feature-wise models.
- Select contrasts that directly represent the biological hypothesis.

## Sources

- Cook RD (1977). Detection of influential observation in linear regression. *Technometrics* 19(1):15-18. [doi](https://doi.org/10.1080/00401706.1977.10489493)
- Kim JH (2019). Multicollinearity and misleading statistical results. *Korean Journal of Anesthesiology* 72(6):558-569. [doi](https://doi.org/10.4097/kja.19087)
- Law CW, et al. (2020). A guide to creating design matrices for gene expression experiments. *F1000Research* 9:1444. [doi](https://doi.org/10.12688/f1000research.27893.1)
- Perperoglou A, Sauerbrei W, Abrahamowicz M, Schmid M (2019). A review of spline function procedures in R. *BMC Medical Research Methodology* 19:46. [doi](https://doi.org/10.1186/s12874-019-0666-3)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 10: Correlation and dependence](topic-10-correlation-and-dependence.md) | Next: [Topic 12: ANOVA, factorial designs, and contrasts](topic-12-anova-factorial-designs-and-contrasts.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
