# 0.9 How statistics connects variables

**Notebook:** `F6` [Python](../../statsPy/notebooks/foundations/F6_connecting_variables.ipynb) | [R](../../statsR/notebooks/foundations/F6_connecting_variables.Rmd), step 6 of 74 in the [reading order](../guide/reading-order.md).

Most real questions are not "what is the average?" but "does this relate to
that?": does the drug change the marker, does expression predict survival. The
first step is always to look: a **[scatter plot](../terms/scatter-plot.md)**
puts one dot per [unit](../terms/unit.md), and the **[correlation](../terms/correlation.md)**
$r = s_{xy}/(s_x s_y)$ summarises how close the dots come to a straight line,
where $s_{xy}$ is the [sample](../terms/sample.md) [covariance](../terms/covariance.md) (eq. (0.16), computed on the data) and
$s_x$, $s_y$ the two [standard deviations](../terms/standard-deviation.md):

![Correlation](../figures/glossary/correlation.png)

The last panel is a warning: $r$ only measures *straight-line* association.

## The vocabulary of roles

A [variable](../terms/variable.md)'s *type* (§0.2) is a fact about how it was measured. Its **role** is
a decision you make about the question you are asking. The same column can be
an outcome in one analysis and a covariate in another.

* **[Outcome](../terms/outcome.md)** (dependent variable, response, $Y$):
  what you are trying to explain or predict. Expression level, survival time,
  response status.
* **[Predictor](../terms/predictor.md)** (independent variable, explanatory
  variable, feature, $X$): what you use to explain it. Treatment group, dose,
  age, [genotype](../terms/genotype.md).
* **[Covariate](../terms/covariate.md)**: a predictor that is not the focus but
  is included anyway, usually to improve precision or to adjust for a
  difference between groups.

## Four roles that look identical in the data and are not

This is the most important idea in §0.9, and the reason Topic 32 exists.
Suppose you are studying whether a drug changes a marker.

![Confounder, mediator and collider](../figures/glossary/causal_roles.png)

**[Confounder](../terms/confounder.md)**: a variable that causes *both* the
predictor and the outcome. Sicker patients are more likely to be given the drug
*and* have worse markers. The crude drug-marker comparison mixes the drug's
effect with the fact that treated patients were sicker to begin with. How much
it mixes is a formula: if the true drug effect is $\beta_X$, severity $C$ moves
the marker by $\beta_C$ per unit, and each unit of severity raises the chance
or dose of the drug by $\gamma$ ("gamma"), the unadjusted slope is

$$\hat\beta_{X,\ \text{unadjusted}} \approx \beta_X + \beta_C\,\gamma \tag{0.41}$$

The second term is pure [bias](../terms/bias.md). It vanishes if severity does not affect the
marker ($\beta_C = 0$) or does not affect who gets the drug ($\gamma = 0$, which
is what [randomisation](../terms/randomisation.md) guarantees). **You must adjust for confounders**, and
failing to do so is the classic reason observational studies mislead: case study
`C4` contains one that flips the sign of the answer.

![A confounder creates a false slope](../figures/stats/confounding_example.png)

**[Mediator](../terms/mediator.md)**: a variable on the causal path *from* the
predictor *to* the outcome. The drug works *by* changing an enzyme. If the drug
changes the enzyme by $\alpha_M$ per unit and the enzyme changes the marker by
$\beta_M$ per unit, the total effect splits into a direct part and a part that
flows through the mediator:

$$\text{total effect} = \underbrace{\beta_X}_{\text{direct}} + \underbrace{\alpha_M\,\beta_M}_{\text{through the mediator}} \tag{0.42}$$

Adjusting for the enzyme deletes the second term: part of the very effect you
are trying to measure. **Do not adjust for mediators** unless you specifically
want the direct effect.

**[Collider](../terms/collider.md)**: a variable caused by *both* the
predictor and the outcome (or by the predictor and something that causes the
outcome), such as toxicity caused by both the drug and frailty. Here is the
counter-intuitive part: adjusting for a collider, or selecting units on it,
**creates** a spurious association that was not there. Conditioning on a common
effect makes its causes appear related. **Adjusting for more variables is not
safer.** In `C4` this bias is large, and every statistical signal
(significance, $R^2$, residual [variance](../terms/variance.md)) says to include the variable.

**Precision variable**: causes the outcome but not the predictor. Adjusting for
it does not change the [estimate](../terms/estimate.md) but reduces its noise (it shrinks the
residual variance, and so the SE). Free precision; include it.

> **Nothing in your data distinguishes these four.** A confounder and a collider
> can look statistically identical. The distinction comes from knowledge of how
> the data were generated (from biology and from the time order of [events](../terms/event.md)),
> which is why you draw the causal diagram *before* you fit anything, and why
> automatic variable selection is not a substitute for thinking.
>
> One reliable rule: **never adjust for anything measured after the
> treatment**, because it is a mediator or a collider or both.

## The one model behind almost everything

Nearly every method in this course is a variation on one line:

$$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \cdots + \beta_p X_p + \varepsilon \tag{0.43}$$

where $Y$ is the outcome, $X_1, \dots, X_p$ the $p$ predictors, $\beta_0$ the
baseline (the expected $Y$ when every $X$ is 0), $\beta_j$ the change in expected
$Y$ per unit change in $X_j$ with the other predictors held fixed, and
$\varepsilon$ the part of $Y$ the predictors do not explain.

In words: *the outcome equals a baseline, plus a contribution from each
predictor, plus what is left over.*

* $Y$ is the outcome and $X_1, \dots, X_p$ are the $p$ predictors.
* $\beta_0$ ("beta-nought") is the **intercept**: the expected outcome when all
  predictors are zero.
* $\beta_1$ is the **[coefficient](../terms/coefficient.md)** (or slope) of
  $X_1$: how much $Y$ changes on average per one-unit increase in $X_1$,
  **holding the other predictors fixed**. That last clause is what "adjusting
  for" [means](../terms/mean.md), and it is the whole of confounder control (it is how eq. (0.41)'s
  bias term is removed).
* $\varepsilon$ ("epsilon") is the **error** or
  **[residual](../terms/residual.md)**: everything the [model](../terms/model.md) does not explain,
  assumed to average zero.

Fitted to data, eq. (0.43) with one predictor is a straight line through a
scatter plot, and the residuals are the vertical gaps between each dot and the
line:

![A fitted line and its residuals](../figures/glossary/regression.png)

Once you can read eq. (0.43), a surprising amount of statistics becomes the
same thing wearing different clothes:

| Method | Is really eq. (0.43) with... |
|---|---|
| Two-sample $t$-test | one binary predictor |
| [ANOVA](../terms/anova.md) | one categorical predictor |
| Multiple regression | several predictors |
| ANCOVA | a predictor of interest plus covariates |
| [Logistic regression](../terms/logistic-regression-and-odds-ratio.md) | a binary outcome, modelled on the log-odds scale |
| [Poisson](../terms/poisson-distribution.md) / [negative binomial](../terms/negative-binomial-distribution.md) regression | a count outcome, modelled on the log scale |
| [Mixed model](../terms/mixed-model.md) | plus a term for each group, to handle non-independence |
| Cox regression | applied to the [hazard](../terms/hazard-and-hazard-ratio.md) of an event over time |

That is why Topic 11 calls the [linear model](../terms/linear-regression.md) "the core framework" and why it
repays more study than any individual test. Learning twenty tests is memorising.
Learning eq. (0.43) and its extensions is understanding.

## Association is not causation

A coefficient in eq. (0.43) is an **association**: when $X$ differs by one unit,
$Y$ tends to differ by $\beta$. Whether that reflects $X$ *causing* $Y$ depends
on the design, not on the arithmetic.

* **Randomised experiment**: you assigned $X$ yourself, so nothing can have
  caused both $X$ and $Y$: $\gamma = 0$ in eq. (0.41). Confounding is eliminated
  *by design*. This is why randomisation is worth more than any amount of
  statistical adjustment.
* **Observational study**: $X$ happened for reasons you did not control, and
  those reasons may also affect $Y$. You can adjust for confounders you measured
  and thought of. You cannot adjust for the ones you did not. Every causal claim
  from observational data rests on an assumption that is not checkable from the
  data (Topic 32).

## Sources

- Cole SR, et al. (2010). Illustrating bias due to conditioning on a collider. *International Journal of Epidemiology* 39(2):417-420. [doi](https://doi.org/10.1093/ije/dyp334)
- Greenland S, Pearl J, Robins JM (1999). Causal diagrams for epidemiologic research. *Epidemiology* 10(1):37-48. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9888278/)
- Griffith GJ, et al. (2020). Collider bias undermines our understanding of COVID-19 disease risk and severity. *Nature Communications* 11:5749. [doi](https://doi.org/10.1038/s41467-020-19478-2)
- Kievit RA, Frankenhuis WE, Waldorp LJ, Borsboom D (2013). Simpson's paradox in psychological science: a practical guide. *Frontiers in Psychology* 4:513. [doi](https://doi.org/10.3389/fpsyg.2013.00513)
- Schisterman EF, Cole SR, Platt RW (2009). Overadjustment bias and unnecessary adjustment in epidemiologic studies. *Epidemiology* 20(4):488-495. [doi](https://doi.org/10.1097/EDE.0b013e3181a819a1)

<!-- BEGIN crossref:nav -->
---

Previous: [0.8 p-values: what they are, the kinds, and how thresholds get chosen](basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md) | Next: [0.10 A plain-English glossary](basics-10-a-plain-english-glossary.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
