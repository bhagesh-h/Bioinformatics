# Randomised quantile residual

**In words.** A residual for count or binary outcomes that is exactly
standard normal when the model is right, so a Q-Q plot can be read as usual.

**Formula.**

$$r_i = \Phi^{-1}(u_i),\qquad u_i \sim \mathrm{Uniform}\big(F(y_i - 1;\hat\theta),\ F(y_i;\hat\theta)\big)$$

where $F$ is the fitted model's cumulative distribution function and
$\Phi^{-1}$ the standard normal quantile function.

**Example.** A Poisson model fitted to overdispersed counts gives quantile
residuals whose Q-Q plot fans out at both ends.

**Where it appears.** [Topic 34](../topics/topic-34-model-diagnostics-and-sensitivity-analysis.md) eq. (34.1); module `34`.
