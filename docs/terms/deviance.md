# Deviance

**In words.** The GLM version of the residual sum of squares: how far the
fitted model is from a perfect fit, measured on the log-likelihood scale.

**Formula.**

$$D = 2\big(\ell_{\text{saturated}} - \ell_{\text{model}}\big)$$

where $\ell_{\text{saturated}}$ is the log-likelihood of a model with one
parameter per observation and $\ell_{\text{model}}$ that of the fitted model.
For a normal linear model $D$ is the residual sum of squares divided by
$\sigma^2$.

**Example.** A Poisson GLM with residual deviance 120 on 100 degrees of
freedom fits about as well as Poisson noise allows; 400 on 100 signals
overdispersion.

**Where it appears.** Topics [13](../topics/topic-13-generalised-linear-models.md), [20](../topics/topic-20-bulk-rna-seq-differential-expression.md); modules `13`, `20`.
