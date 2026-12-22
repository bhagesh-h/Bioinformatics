# Breusch-Pagan test

**In words.** A test of whether the spread of a regression's residuals
changes with a predictor, that is, of heteroscedasticity. Fit the
regression, then regress the squared residuals on the predictor; if the
second regression explains anything, the variance is not constant.

**Formula.** Koenker's version:

$$e_i^2 = \gamma_0 + \gamma_1 x_i + u_i, \qquad \text{LM} = n R^2_{e^2} \sim \chi^2_1 \text{ under } H_0\!: \gamma_1 = 0,$$

where $e_i$ are the residuals of the first regression and $R^2_{e^2}$ the
$R^2$ of the second.

**Example.** For a CpG whose SD grows from 0.03 at age 20 to 0.11 at age
90 while its mean stays put, 400 people give an LM in the tens (p far below
0.001), while the regression on age finds nothing.

**In code.** Python
`statsmodels.stats.diagnostic.het_breuschpagan(resid, exog)`; R
`lmtest::bptest(fit)` (studentised by default).

**Where it appears.** [Topic 59](../topics/topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md), eq. (59.4); module `59`; see also
[heteroscedasticity](heteroscedasticity.md).
