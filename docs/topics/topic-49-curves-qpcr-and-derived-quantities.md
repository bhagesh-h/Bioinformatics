# Topic 49: Curves, qPCR and derived quantities

**Notebook:** `49` [Python](../../statsPy/notebooks/core/49_dose_response_and_qpcr.ipynb) | [R](../../statsR/notebooks/core/49_dose_response_and_qpcr.Rmd), step 25 of 72 in the [reading order](../guide/reading-order.md).

## The question

How do you estimate the potency of a drug from an S-shaped dose-response
curve, analyse qPCR cycle numbers correctly, and know how much error a
computed variable (LDL by formula, HOMA-IR, a predicted protein) carries?

## Key equations

**[Four-parameter logistic](../terms/four-parameter-logistic-curve.md) (Hill) curve.**

$$y = \text{bottom} + \frac{\text{top} - \text{bottom}}{1 + \left(x / EC_{50}\right)^{h}}. \tag{49.1}$$

where $x$ is the dose, top and bottom the two plateaus, $EC_{50}$ the dose
giving the half-way response and $h$ the Hill slope. Fit $\log EC_{50}$, not
$EC_{50}$.

**Gauss-Newton step** for nonlinear [least squares](../terms/least-squares.md) $y = f(x, \boldsymbol\beta) + \varepsilon$:

$$\boldsymbol\beta^{(t+1)} = \boldsymbol\beta^{(t)} + (\mathbf J^\top\mathbf J)^{-1}\mathbf J^\top\big(\mathbf y - f(\mathbf x, \boldsymbol\beta^{(t)})\big), \qquad J_{ik} = \frac{\partial f(x_i, \boldsymbol\beta)}{\partial \beta_k}. \tag{49.2}$$

where $\mathbf J$ is the Jacobian at the current estimate. At convergence
$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = \hat\sigma^2(\mathbf J^\top\mathbf J)^{-1}$
with $\hat\sigma^2 = \mathrm{RSS}/(n - p)$, as in Topic 11 with $\mathbf J$
for $\mathbf X$.

**qPCR efficiency** from a standard curve $C_t = a + s\log_{10}(\text{input})$:

$$E = 10^{-1/s} - 1. \tag{49.3}$$

where $s$ is the slope; perfect doubling ($E = 1$) gives $s = -3.32$.

**[Delta-delta Ct](../terms/delta-delta-ct.md) and the Pfaffl ratio.**

$$\Delta\Delta C_t = \overline{\Delta C_t}_{\text{treated}} - \overline{\Delta C_t}_{\text{control}}, \quad \text{fold change} = 2^{-\Delta\Delta C_t}, \quad \text{ratio}_{\text{Pfaffl}} = \frac{(1 + E_t)^{\Delta C_t^{t}}}{(1 + E_r)^{\Delta C_t^{r}}}. \tag{49.4}$$

where $\Delta C_t = C_t^{\text{target}} - C_t^{\text{ref}}$ per biological
sample, and in the Pfaffl ratio $\Delta C_t^{t}$ and $\Delta C_t^{r}$ are
control minus treated mean $C_t$ for the target and reference genes, with
efficiencies $E_t$ and $E_r$. Tests and intervals use the $\Delta C_t$
values of biological samples, on the log scale.

**Error in derived variables** (delta method, eq. (5.10), independent input
errors):

$$\operatorname{Var}(a X + b Y) = a^2\sigma_X^2 + b^2\sigma_Y^2, \qquad \mathrm{CV}^2(XY) \approx \mathrm{CV}^2(X) + \mathrm{CV}^2(Y). \tag{49.5}$$

where $\sigma$ are measurement SDs and CV = SD / mean. Friedewald LDL
($\mathrm{TC} - \mathrm{HDL} - \mathrm{TG}/5$) adds the input [variances](../terms/variance.md);
HOMA-IR (glucose $\times$ insulin $/22.5$) adds squared CVs.

**A predicted variable used as a predictor** (a generated regressor). If the
outcome depends on $P$ with slope $\beta$ and the second model uses a
prediction $\hat S$ of $P$,

$$\mathbb E[\hat\beta_{\hat S}] \approx \beta\,\frac{\operatorname{Cov}(P, \hat S)}{\operatorname{Var}(\hat S)}. \tag{49.6}$$

where the ratio is below 1 when $\hat S$ carries estimation noise from a
small first-stage sample. The naive SE of $\hat\beta_{\hat S}$ ignores the
first stage; a [bootstrap](../terms/bootstrap.md) that refits both stages does not.

## Decision rules

1. Fit sigmoid curves with the 4PL and report $EC_{50}$ with an interval
   from $\log EC_{50}$; choose doses that cover both plateaus.
2. Compare potencies with one $EC_{50}$ per independent experiment.
3. qPCR: average technical wells, test $\Delta C_t$ across biological
   samples, and use efficiency-corrected ratios when $E$ is far from 1.
4. Propagate input errors into derived variables, and beware formulas used
   outside their range (Friedewald above TG 400 mg/dL).
5. For predicted variables in a second model, expect a [shrunken](../terms/shrinkage-and-empirical-bayes.md) slope and
   bootstrap both stages for the SE.

## Why this topic matters

**The decision it supports:** 4PL dose-response, delta-delta Ct, error propagation.

**What goes wrong without it:** Well-level [pseudoreplication](../terms/pseudoreplication.md); ignored efficiency.

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 48: Choosing a model, and ordered outcomes](topic-48-choosing-a-model-and-ordered-outcomes.md) | Next: [Topic 14: Mixed, multilevel, and repeated-measures models](topic-14-mixed-multilevel-and-repeated-measures-models.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
