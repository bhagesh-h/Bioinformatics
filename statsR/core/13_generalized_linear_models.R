#' ---
#' title: "Module 13 - [Generalised linear models](../../../glossary.md#generalised-linear-model)"
#' output: html_notebook
#' ---
#'

#' # Module 13: Generalised linear models
#'
#' **Curriculum link:** `stats.md` -> Topic 13, equations (13.1)-(13.12)
#' ([Topic 13](../../../stats.md#topic-13-generalised-linear-models))
#' **Assumes:** `11`, `04`.
#'
#' **Next:** [Module 14 Mixed models](14_mixed_models.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | family, [link function](../../../glossary.md#link-function), [variance](../../../glossary.md#variance) function, eqs. (13.1)-(13.2) | `glm(y ~ x, family = ...)` |
#' | fitting by iteratively reweighted [least squares](../../../glossary.md#least-squares), eqs. (13.3)-(13.5) | a loop that converges |
#' | [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio) and odds ratios, eq. (13.6) | `exp(coef(fit))` |
#' | [offsets](../../../glossary.md#offset) for rates, eq. (13.8) | `offset(log(t))` |
#' | [overdispersion](../../../glossary.md#overdispersion) and the [negative binomial](../../../glossary.md#negative-binomial-distribution), eq. (13.9) | `MASS::glm.nb` |
#' | Wald, LRT and score tests; [deviance](../../../glossary.md#deviance), eqs. (13.11)-(13.12) | |
#'
#' **Where this fits.** [Linear models](../../../glossary.md#linear-regression) (11-12) assume normal errors; counts and
#' yes/no outcomes do not. Generalised linear models add a link function and a
#' suitable distribution ([Poisson](../../../glossary.md#poisson-distribution), negative binomial, [binomial](../../../glossary.md#binomial-distribution)): the engine of
#' RNA-seq analysis. Module 14 adds correlated observations.
#'
#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table`, and the fill-in tools `.___`, `exercise` and
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("13_generalized_linear_models")
set.seed(13)

#' ## 1. The three parts of a GLM
#'
#' A GLM has a random part (an exponential-family distribution), a linear
#' predictor $\eta_i = \mathbf x_i^\top\boldsymbol\beta$, and a link
#' $g(\mu_i) = \eta_i$ (eqs. (13.1)-(13.2)):
#'
#' $$f(y;\theta,\varphi) = \exp\!\left\{\frac{y\theta - b(\theta)}{a(\varphi)} + c(y,\varphi)\right\}, \qquad \mathbb{E}[Y] = b'(\theta) = \mu, \quad \operatorname{Var}(Y) = V(\mu)\,a(\varphi)$$
#'
#' where $\theta$ is the natural parameter, $\varphi$ the [dispersion](../../../glossary.md#dispersion), $b$ the
#' cumulant function and $V(\mu)$ the variance function: $V = 1$ (normal),
#' $V = \mu$ (Poisson), $V = \mu(1-\mu)$ (binomial), $V = \mu + \phi\mu^2$ (NB).
#'
#' **What this cell does.** Plots the four variance functions. **Output:** a figure.

#+ varfun
show_plot("variance_functions", function() {
  par(mfrow = c(1, 2)); mu <- seq(0.01, 10, length.out = 300)
  plot(mu, mu + 0.2 * mu^2, type = "l", col = COL["red"], lwd = 2, xlab = "mean", ylab = "variance", main = "Counts")
  lines(mu, mu, col = COL["blue"], lwd = 2); abline(h = 2, col = "grey40", lwd = 2)
  legend("topleft", c("normal: V = const", "Poisson: V = mu", "NB: mu + 0.2 mu^2"), col = c("grey40", COL[c("blue", "red")]), lwd = 2, bty = "n")
  curve(x * (1 - x), 0, 1, col = COL["green"], lwd = 2, xlab = "probability mu", ylab = "variance", main = "Binomial: V = mu (1 - mu)")
}, width = 11, height = 3.6)

#' **What you see.** The family is a statement about how noise depends on the
#' mean; choosing it is choosing this curve (Module 03's mean-variance plot).
#'
#' ## 2. Fitting by iteratively reweighted least squares
#'
#' Each step linearises the problem and solves a weighted least squares
#' (eqs. (13.3)-(13.5)):
#'
#' $$z_i = \eta_i + (y_i - \mu_i)\,g'(\mu_i), \quad w_i = \frac{1}{g'(\mu_i)^2 V(\mu_i)}, \qquad \boldsymbol\beta^{(t+1)} = (\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{W}\mathbf{z}, \qquad \widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = a(\varphi)(\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}$$
#'
#' where $z_i$ is the working response, $w_i$ the working weight and $\mathbf W$
#' the diagonal matrix of weights. For Poisson with log link $g'(\mu) = 1/\mu$ and
#' $w_i = \mu_i$.
#'
#' **What this cell does.** Implements IRLS for a Poisson regression and compares
#' with the library. **Output:** the iterations and a comparison table.

#+ irls
n <- 200
x <- runif(n, 0, 2); y <- rpois(n, exp(0.5 + 0.8 * x))
X <- cbind(1, x); beta <- c(0, 0)
for (it in 1:8) {
  eta <- X %*% beta; mu_i <- exp(eta)
  z <- eta + (y - mu_i) / mu_i; W <- as.vector(mu_i)
  beta <- solve(crossprod(X, W * X), crossprod(X, W * z))
  cat(sprintf("iteration %d: beta = %.6f %.6f\n", it, beta[1], beta[2]))
}
se <- sqrt(diag(solve(crossprod(X, as.vector(exp(X %*% beta)) * X))))
lib <- glm(y ~ x, family = poisson)
show_table(data.frame(term = c("intercept", "x"), IRLS_beta = as.vector(beta), IRLS_SE = se, library_beta = coef(lib),
                      library_SE = summary(lib)$coef[, 2]), digits = 5)

#' **What you see.** IRLS converges in a few steps to the library's answer, and
#' $(\mathbf X^\top \mathbf W \mathbf X)^{-1}$ gives the same SEs. A GLM is a
#' weighted linear model.
#'

#' **What this cell does.** Re-runs the IRLS iterations, keeping every step,
#' and plots how the two coefficients converge. **Output:** a figure.

#+ fig_irls_path
path <- matrix(0, 9, 2); bb <- c(0, 0)
for (it in 1:8) { eta <- drop(X %*% bb); mu_i <- exp(eta); bb <- drop(solve(crossprod(X, mu_i * X), crossprod(X, mu_i * (eta + (y - mu_i) / mu_i)))); path[it + 1, ] <- bb }
show_plot("irls_path", function() {
  matplot(0:8, path, type = "o", pch = c(19, 15), lty = 1, col = COL[c("blue", "red")], xlab = "iteration", ylab = "coefficient",
          main = "IRLS converges in a few steps (dotted: truth)")
  abline(h = c(0.5, 0.8), lty = 3, col = COL[c("blue", "red")])
  legend("bottomright", c("intercept", "slope"), col = COL[c("blue", "red")], pch = c(19, 15), lty = 1, bty = "n", cex = 0.8)
}, width = 6, height = 3.6)

#' **What you see.** Starting from zero, each weighted least-squares step moves
#' the coefficients most of the way; after four or five iterations they stop
#' changing (they settle near, not exactly on, the true values because of
#' sampling noise).
#'
#' ## 3. Logistic regression and odds ratios
#'
#' (eq. (13.6)):
#'
#' $$\log\frac{\pi_i}{1-\pi_i} = \mathbf{x}_i^\top\boldsymbol\beta \iff \pi_i = \frac{1}{1 + e^{-\mathbf{x}_i^\top\boldsymbol\beta}}$$
#'
#' where $\pi_i$ is the probability of response and $e^{\beta_j}$ the odds ratio
#' per unit of $x_j$.
#'
#' **What this cell does.** Simulates response to a marker (500 patients), fits
#' logistic regression, reports the odds ratio with its CI, and plots the fitted
#' curve. **Output:** a table and a figure.

#+ logistic
lg <- data.frame(marker = rnorm(500)); lg$resp <- rbinom(500, 1, plogis(-0.5 + 1.2 * lg$marker))
fl <- glm(resp ~ marker, family = binomial, data = lg)
ci <- exp(confint.default(fl)["marker", ])
cat(sprintf("odds ratio per unit marker: %.2f (95%% CI %.2f to %.2f)\n", exp(coef(fl)["marker"]), ci[1], ci[2]))
show_plot("logistic", function() {
  plot(lg$marker, jitter(lg$resp, 0.1), pch = 16, cex = 0.5, col = adjustcolor("grey40", 0.5), xlab = "marker",
       ylab = "P(response)", main = "Logistic fit: probabilities stay in [0, 1]")
  g <- seq(-3, 3, length.out = 200); lines(g, predict(fl, data.frame(marker = g), type = "response"), col = COL["blue"], lwd = 2)
})

#' **What you see.** An OR of about 3.3 per unit: each unit multiplies the *odds*
#' (not the probability) by 3.3. Odds ratios are not risk ratios unless the
#' outcome is rare.
#'
#' ## 4. Offsets: counts versus rates
#'
#' (eq. (13.8)):
#'
#' $$\log\mathbb{E}[Y_i] = \log t_i + \mathbf{x}_i^\top\boldsymbol\beta$$
#'
#' where $t_i$ is the exposure ([library size](../../../glossary.md#library-size), person-time) with its coefficient
#' fixed at 1, so the model is for the rate $\mathbb E[Y_i]/t_i$.
#'
#' **What this cell does.** Two groups with the **same rate** but group B sequenced
#' twice as deeply. Fits Poisson regression without and with the offset.

#+ offset
off <- data.frame(group = rep(c("A", "B"), each = 50))
off$depth <- ifelse(off$group == "A", 1, 2) * runif(100, 0.8, 1.2)
off$y <- rpois(100, 20 * off$depth)
no_off <- glm(y ~ group, family = poisson, data = off)
with_off <- glm(y ~ group + offset(log(depth)), family = poisson, data = off)
show_table(data.frame(model = c("no offset", "offset log(depth)"),
                      rate_ratio_B_over_A = exp(c(coef(no_off)["groupB"], coef(with_off)["groupB"])),
                      p = c(summary(no_off)$coef["groupB", 4], summary(with_off)$coef["groupB", 4])), digits = 4)

#' **What you see.** Without the offset, B looks twice as high with a tiny
#' [p-value](../../../glossary.md#p-value), purely from sequencing depth; with it, the ratio is about 1.
#'

#' **What this cell does.** Plots each sample's count against its sequencing
#' depth, coloured by group, with the line of a common rate of 20 per unit
#' depth. **Output:** a figure.

#+ fig_offset
show_plot("offset", function() {
  plot(off$depth, off$y, pch = 19, col = ifelse(off$group == "B", COL["red"], COL["blue"]), xlab = "sequencing depth", ylab = "count",
       main = "B has more reads, not a higher rate")
  abline(0, 20, lty = 2)
  legend("topleft", c("group A", "group B", "same rate for both groups"), col = c(COL[c("blue", "red")], "black"), pch = c(19, 19, NA), lty = c(NA, NA, 2), bty = "n", cex = 0.8)
}, width = 6, height = 4)

#' **What you see.** Both groups lie on the same line: counts per unit depth
#' are equal. Without the offset the model sees B's higher counts as a real
#' difference; with $\log(\text{depth})$ as an offset it compares rates.
#'
#' ## 5. Overdispersion
#'
#' Estimate the dispersion from the Pearson statistic (eq. (13.9)):
#'
#' $$\hat\varphi = \frac{1}{n-p}\sum_{i=1}^{n}\frac{(y_i-\hat\mu_i)^2}{V(\hat\mu_i)}$$
#'
#' where $\hat\mu_i$ is the fitted mean; $\hat\varphi \approx 1$ for Poisson data.
#'
#' **What this cell does.** Fits Poisson and NB models to overdispersed counts with
#' **no** group effect, repeated 500 times, and records the false positive rate.

#+ overdisp
fp_pois <- fp_nb <- 0; phis <- numeric(500)
for (r in 1:500) {
  dd <- data.frame(g = rep(0:1, each = 10)); dd$y <- rpois(20, rgamma(20, shape = 2, scale = 50))   # phi = 0.5
  fp_ <- glm(y ~ g, family = poisson, data = dd)
  phis[r] <- sum(residuals(fp_, "pearson")^2) / fp_$df.residual
  fn_ <- suppressWarnings(MASS::glm.nb(y ~ g, data = dd))
  fp_pois <- fp_pois + (summary(fp_)$coef["g", 4] < 0.05); fp_nb <- fp_nb + (summary(fn_)$coef["g", 4] < 0.05)
}
show_table(data.frame(model = c("Poisson", "negative binomial"), false_positive_rate = c(fp_pois, fp_nb) / 500))
cat(sprintf("median Pearson dispersion under Poisson: %.1f (should be about 1)\n", median(phis)))

#' **What you see.** $\hat\varphi$ is about 50: the Poisson model understates the
#' variance fiftyfold and "finds" differences in most null datasets. The NB model
#' holds its error rate near 5% (a little above with only 10 per group, because
#' the dispersion is estimated).
#'

#' **What this cell does.** Draws the [histogram](../../../glossary.md#histogram) of the Pearson dispersion
#' statistic from the 500 Poisson fits; a correct Poisson model gives values
#' near 1. **Output:** a figure.

#+ fig_overdispersion
show_plot("overdispersion", function() {
  hist(phis, 40, col = COL["orange"], border = "white", xlim = c(0, max(phis)), xlab = "Pearson chi-square / residual df", ylab = "simulations",
       main = "Counts vary far more than Poisson allows"); abline(v = 1, lty = 2)
}, width = 6, height = 3.6)

#' **What you see.** The statistic is typically in the tens, not 1: the Poisson
#' model underestimates the variance by that factor, so its [standard errors](../../../glossary.md#standard-error) are
#' too small and its false positive rate is far above 5%.
#'
#' ## 6. Three tests and the deviance
#'
#' (eqs. (13.11)-(13.12)):
#'
#' $$\text{Wald: } \frac{\hat\beta^2}{\widehat{\operatorname{Var}}(\hat\beta)}, \qquad \text{LRT: } 2(\ell_1 - \ell_0), \qquad D = 2\big(\ell_{\text{saturated}} - \ell_{\text{model}}\big)$$
#'
#' where $\ell_1$, $\ell_0$ are the maximised log-likelihoods with and without the
#' term, all approximately $\chi^2_1$, and $D$ the deviance.
#'
#' **What this cell does.** Compares the Wald and LR tests for the marker in the
#' logistic model, and shows deviance [residuals](../../../glossary.md#residual) against fitted values.

#+ lrt
f0 <- glm(resp ~ 1, family = binomial, data = lg)
lrt <- 2 * (logLik(fl) - logLik(f0)); wald <- (coef(fl)["marker"] / summary(fl)$coef["marker", 2])^2
cat(sprintf("Wald chi2 = %.2f, LRT chi2 = %.2f (both on 1 df)\n", wald, lrt))
show_plot("deviance_residuals", function() {
  plot(fitted(fl), residuals(fl, "deviance"), pch = 16, cex = 0.5, col = adjustcolor(COL["purple"], 0.5),
       xlab = "fitted probability", ylab = "deviance residual", main = "Deviance residuals: two bands for 0/1 data"); abline(h = 0)
}, width = 6.5, height = 3.5)

#' **What you see.** Wald and LRT agree here; with small samples or near
#' separation they diverge and the LRT is preferred. For binary outcomes even
#' deviance residuals form two bands; [randomised](../../../glossary.md#randomisation) [quantile](../../../glossary.md#quantile) residuals (Module 34)
#' fix that.
#'
#' # Problems
#'
#' ## Problem 1: Odds ratio versus risk ratio
#'
#' **Your task.** At a baseline risk of 40%, compute the risk after multiplying the
#' odds by 2, and the resulting risk ratio.
#'
#' **Hint.** odds = p / (1 - p); p = odds / (1 + odds).
#'
#' **What you should see.** New risk 0.571, risk ratio 1.43: an OR of 2 is not a
#' doubling of risk.

#+ problem1
exercise({
  p0 <- 0.4; odds0 <- p0 / (1 - p0)
  odds1 <- odds0 * .___
  p1 <- odds1 / (1 + .___)
  cat(sprintf("new risk %.3f;  risk ratio %.2f\n", p1, p1 / p0))
})
## SOLUTION (uncomment to check)
# p0 <- 0.4; odds0 <- p0 / (1 - p0)
# odds1 <- odds0 * 2
# p1 <- odds1 / (1 + odds1)
# cat(sprintf("new risk %.3f;  risk ratio %.2f\n", p1, p1 / p0))

#' **Explanation.** Odds and probabilities agree only for rare outcomes.
#'
#' ## Problem 2: Pearson dispersion by hand
#'
#' **Your task.** For the Poisson fit `lib` of section 2, compute $\hat\varphi$ by
#' eq. (13.9).
#'
#' **What you should see.** About 1: those data really are Poisson.

#+ problem2
exercise({
  mu_hat <- fitted(lib)
  phi_hat <- sum((y - mu_hat)^2 / .___) / (n - .___)
  cat(sprintf("phi_hat = %.3f\n", phi_hat))
})
## SOLUTION (uncomment to check)
# mu_hat <- fitted(lib)
# phi_hat <- sum((y - mu_hat)^2 / mu_hat) / (n - 2)
# cat(sprintf("phi_hat = %.3f\n", phi_hat))

#' **Explanation.** For Poisson $V(\mu) = \mu$; $\hat\varphi \gg 1$ would call for
#' an NB or quasi-Poisson model.
#'
#' ## What to take away
#'
#' 1. A GLM = family (variance function) + linear predictor + link.
#' 2. It is fitted as an iteratively reweighted linear model.
#' 3. $e^\beta$ in logistic regression is an odds ratio, not a risk ratio.
#' 4. Use an offset for exposure; never divide counts yourself.
#' 5. Check overdispersion; use NB for biological counts.
#' 6. Prefer the LRT; plot deviance or [quantile residuals](../../../glossary.md#randomised-quantile-residual).
#'
#' **Next:** [Module 14](14_mixed_models.nb.html).
