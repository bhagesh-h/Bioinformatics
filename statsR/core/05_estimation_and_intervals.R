#' ---
#' title: "Module 05 - Estimation, effect sizes, and [confidence intervals](../../../glossary.md#confidence-interval)"
#' output: html_notebook
#' ---
#'

#' # Module 05: Estimation, effect sizes, and confidence intervals
#'
#' **Curriculum link:** `stats.md` -> Topic 5, equations (5.1)-(5.15)
#' ([Topic 5](../../../stats.md#topic-5-estimation-effect-sizes-and-confidence-intervals))
#' **Assumes:** `04`, `F4`, `F5`.
#'
#' **Next:** [Module 06 Hypothesis tests and p-values](06_hypothesis_tests_and_pvalues.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | bias-variance trade-off and [MSE](../../../glossary.md#mean-squared-error), eq. (5.1) | |
#' | CI coverage and the CI/test duality, eqs. (5.3)-(5.4) | |
#' | [effect sizes](../../../glossary.md#effect-size): Cohen's d, Hedges' g, eqs. (5.5)-(5.6) | `gamma` |
#' | [odds ratios](../../../glossary.md#logistic-regression-and-odds-ratio), risk ratios and the delta method, eqs. (5.7)-(5.10) | 2x2 tables |
#' | [bootstrap](../../../glossary.md#bootstrap) intervals; resample the unit, eqs. (5.12)-(5.13) | |
#' | robust (sandwich) SEs, eq. (5.14); equivalence (TOST), eq. (5.15) | manual sandwich |
#'
#' **Where this fits.** Module 04 described how data are generated; here we go
#' the other way, estimating unknown parameters from a sample, with standard
#' errors, confidence intervals and the bootstrap. Module 06 adds hypothesis
#' tests.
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

course_setup("05_estimation_and_intervals")
set.seed(5)

#' ## 1. Bias, variance and mean squared error
#'
#' (eq. (5.1)):
#'
#' $$\mathrm{MSE}(\hat\theta) = \mathbb{E}\big[(\hat\theta - \theta)^2\big] = \big(\mathbb{E}[\hat\theta] - \theta\big)^2 + \operatorname{Var}(\hat\theta)$$
#'
#' where $\hat\theta$ is an [estimator](../../../glossary.md#estimator) of $\theta$; the first term is the squared
#' [bias](../../../glossary.md#bias), the second the [variance](../../../glossary.md#variance). A slightly biased
#' estimator with much smaller variance can have a smaller MSE: this is what
#' every [shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes) method
#' does.
#'
#' **What this cell does.** Estimates a true mean of 1 from 5 values with SD 3,
#' using the sample mean and "shrunk" versions $w \bar y$ for $w$ between 0 and 1.
#' It plots bias$^2$, variance and MSE against $w$. **Output:** a figure.

#+ biasvar
theta <- 1; sd_ <- 3; n <- 5
ybars <- rowMeans(matrix(rnorm(50000 * n, theta, sd_), ncol = n))
ws <- seq(0, 1, length.out = 41)
bias2 <- (ws * mean(ybars) - theta)^2; vv <- sapply(ws, function(w) var(w * ybars))
show_plot("bias_variance", function() {
  plot(ws, bias2 + vv, type = "l", lwd = 3, col = COL["red"], ylim = c(0, max(bias2 + vv)),
       xlab = "shrinkage weight w (1 = plain sample mean)", ylab = "value",
       main = "Accepting a little bias can remove a lot of variance")
  lines(ws, bias2, col = COL["orange"], lwd = 2); lines(ws, vv, col = COL["blue"], lwd = 2)
  best <- ws[which.min(bias2 + vv)]; abline(v = best, lty = 3); text(best, max(vv) * 0.8, sprintf("best w = %.2f", best), pos = 4)
  legend("topleft", c("MSE", "bias^2", "variance"), col = COL[c("red", "orange", "blue")], lwd = 2, bty = "n")
})

#' **What you see.** The unbiased sample mean ($w = 1$) is not the best: shrinking
#' toward 0 by about 40% gives a lower MSE here, because the data are so noisy.
#' With more data the best $w$ moves toward 1.
#'
#' ## 2. The CI/test duality
#'
#' A confidence interval is the set of null values a test would not reject
#' (eqs. (5.3)-(5.4)):
#'
#' $$\bar{Y} \pm t_{1-\alpha/2,\,n-1}\cdot \frac{s}{\sqrt{n}}, \qquad \mathrm{CI}_{1-\alpha} = \{\theta_0 : p(\theta_0) > \alpha\}$$
#'
#' where $p(\theta_0)$ is the [p-value](../../../glossary.md#p-value) of the test of $H_0: \theta = \theta_0$ and
#' $\alpha$ the [significance level](../../../glossary.md#significance-level).
#'
#' **What this cell does.** For one sample of 12 it computes the one-sample
#' [t-test](../../../glossary.md#t-test) p-value for every candidate $\theta_0$ on a grid, and marks where it
#' crosses 0.05: those points are the 95% CI. **Output:** the CI both ways and a
#' figure (the "p-value function").

#+ duality
y <- rnorm(12, 10, 2)
grid <- seq(7, 13, length.out = 400)
pvals <- sapply(grid, function(t0) t.test(y, mu = t0)$p.value)
inside <- grid[pvals > 0.05]
cat(sprintf("t-interval:              (%.3f, %.3f)\n", t.test(y)$conf.int[1], t.test(y)$conf.int[2]))
cat(sprintf("values with p > 0.05:    (%.3f, %.3f)\n", min(inside), max(inside)))
show_plot("p_value_function", function() {
  plot(grid, pvals, type = "l", lwd = 2, col = COL["blue"], xlab = "null value theta_0", ylab = "p-value",
       main = "The 95% CI is where p > 0.05")
  rect(min(inside), -1, max(inside), 2, col = adjustcolor(COL["red"], 0.1), border = NA); abline(h = 0.05, lty = 2, col = COL["red"])
}, width = 7, height = 3.6)

#' **What you see.** The two intervals agree (up to the grid). A CI carries
#' strictly more information than one p-value: it is the p-value for every null
#' at once.
#'
#' ## 3. Standardised effect sizes
#'
#' (eqs. (5.5)-(5.6)):
#'
#' $$d = \frac{\bar{y}_1 - \bar{y}_2}{s_p}, \quad s_p^2 = \frac{(n_1 - 1)s_1^2 + (n_2 - 1)s_2^2}{n_1 + n_2 - 2}, \qquad g = J(\nu)\,d, \quad J(\nu) = \frac{\Gamma(\nu/2)}{\sqrt{\nu/2}\;\Gamma\big((\nu-1)/2\big)}$$
#'
#' where $s_p$ is the pooled SD, $\nu = n_1 + n_2 - 2$, $\Gamma$ the gamma
#' function and $g$ Hedges' bias-corrected effect size.
#'
#' **What this cell does.** Simulates 20,000 experiments with a true $d = 0.8$
#' and $n = 4$ per group, and compares the average $d$ and $g$. **Output:** a
#' table and [histograms](../../../glossary.md#histogram).

#+ hedges
n1 <- 4; n2 <- 4; nu <- n1 + n2 - 2
J <- gamma(nu / 2) / (sqrt(nu / 2) * gamma((nu - 1) / 2))
a <- matrix(rnorm(20000 * n1, 0.8), ncol = n1); b <- matrix(rnorm(20000 * n2), ncol = n2)
sp <- sqrt(((n1 - 1) * apply(a, 1, var) + (n2 - 1) * apply(b, 1, var)) / nu)
d <- (rowMeans(a) - rowMeans(b)) / sp
show_table(data.frame(estimator = c("Cohen's d", "Hedges' g = J d"), average = c(mean(d), mean(J * d)), truth = 0.8))
cat(sprintf("J(6) = %.4f\n", J))
show_plot("hedges", function() {
  hist(pmin(pmax(d, -3), 6), breaks = 80, col = "grey70", border = NA, xlab = "estimated effect size (n = 4 per group)",
       main = "Small samples overstate d; Hedges' J corrects it")
  abline(v = 0.8, lwd = 2); abline(v = mean(d), col = COL["red"], lty = 2, lwd = 2); abline(v = mean(J * d), col = COL["blue"], lty = 2, lwd = 2)
  legend("topright", c("truth 0.8", "mean d", "mean g"), col = c("black", COL[c("red", "blue")]), lty = c(1, 2, 2), lwd = 2, bty = "n")
})

#' **What you see.** With 4 per group $d$ averages about 0.95, overstating the
#' truth by about 15%; $g$ averages 0.8. Also note the enormous spread: with $n =
#' 4$, any single $d$ is very uncertain. Always report the raw difference too.
#'
#' ## 4. Ratio measures and the delta method
#'
#' For a $2 \times 2$ table with cells $a, b$ (exposed with/without the event) and
#' $c, d$ (unexposed with/without), eqs. (5.7) and (5.9):
#'
#' $$\widehat{\mathrm{OR}} = \frac{ad}{bc}, \quad \widehat{\operatorname{Var}}\big(\log \widehat{\mathrm{OR}}\big) = \frac{1}{a}+\frac{1}{b}+\frac{1}{c}+\frac{1}{d}; \qquad \operatorname{Var}\big(g(\hat\theta)\big) \approx \big[g'(\theta)\big]^2 \operatorname{Var}(\hat\theta)$$
#'
#' where OR is the odds ratio and the second formula is the **delta method**: the
#' variance of a transformed estimate is the slope squared times the variance.
#' Intervals are built on the log scale, then exponentiated.
#'
#' **What this cell does.** Simulates 20,000 studies (100 exposed with risk 0.3,
#' 100 unexposed with risk 0.15), and compares the SD of $\log \widehat{\mathrm{OR}}$
#' with the formula. **Output:** a table and a histogram on both scales.

#+ oddsratio
ev1 <- rbinom(20000, 100, 0.3); ev0 <- rbinom(20000, 100, 0.15)
logor <- log((ev1 * (100 - ev0)) / ((100 - ev1) * ev0))
formula <- sqrt(1 / 30 + 1 / 70 + 1 / 15 + 1 / 85)
show_table(data.frame(quantity = c("true OR", "median estimated OR", "SD of log OR (simulated)", "delta-method SE"),
                      value = c((0.3 / 0.7) / (0.15 / 0.85), median(exp(logor)), sd(logor), formula)))
show_plot("odds_ratio", function() {
  par(mfrow = c(1, 2))
  hist(exp(logor), breaks = 80, col = COL["purple"], border = NA, main = "OR: skewed", xlab = "estimated odds ratio")
  hist(logor, breaks = 80, col = COL["green"], border = NA, main = "log OR: symmetric, near normal", xlab = "log odds ratio")
}, width = 11, height = 3.4)

#' **What you see.** The formula matches the simulation. The OR itself is [skewed](../../../glossary.md#skewness);
#' its log is symmetric, which is why intervals are computed on the log scale.
#'
#' ## 5. Bootstrap intervals, and resampling the unit
#'
#' The percentile interval takes [quantiles](../../../glossary.md#quantile) of the bootstrap estimates
#' $\hat\theta^*$; the basic interval reflects them around $\hat\theta$
#' (eq. (5.12)):
#'
#' $$\big(\hat\theta^*_{(\alpha/2)},\ \hat\theta^*_{(1-\alpha/2)}\big) \ \text{(percentile)}, \qquad \big(2\hat\theta - \hat\theta^*_{(1-\alpha/2)},\ 2\hat\theta - \hat\theta^*_{(\alpha/2)}\big) \ \text{(basic)}$$
#'
#' where $\hat\theta^*_{(q)}$ is the $q$ quantile of the bootstrap estimates.
#'
#' **What this cell does.** Five donors with 100 cells each; it builds a 95%
#' bootstrap CI for the overall mean by resampling cells and by resampling
#' donors, repeats that for 300 datasets, and records how often each interval
#' contains the true mean. **Output:** a table.

#+ bootunit
cover_cell <- cover_donor <- 0
for (r in 1:300) {
  cells <- rnorm(5) + matrix(rnorm(500), nrow = 5)
  bc <- replicate(500, mean(sample(as.vector(cells), replace = TRUE)))
  cover_cell <- cover_cell + (quantile(bc, 0.025) <= 0 & 0 <= quantile(bc, 0.975))
  bd <- replicate(500, mean(cells[sample(5, replace = TRUE), ]))
  cover_donor <- cover_donor + (quantile(bd, 0.025) <= 0 & 0 <= quantile(bd, 0.975))
}
show_table(data.frame(resample = c("cells", "donors"), coverage = c(cover_cell, cover_donor) / 300))

#' **What you see.** Resampling cells covers the truth in only about a quarter of
#' datasets: the bootstrap reproduces [pseudoreplication](../../../glossary.md#pseudoreplication). Resampling donors comes
#' much closer to 95% (with only 5 donors the percentile interval is still a bit
#' narrow). Always resample the **[experimental unit](../../../glossary.md#unit-of-replication)**.
#'

#' **What this cell does.** Draws the coverage of the two bootstrap intervals
#' (resampling cells versus resampling donors) against the 95% target.
#' **Output:** a figure.

#+ fig_boot_unit
show_plot("boot_unit", function() {
  barplot(c("resample cells" = cover_cell, "resample donors" = cover_donor) / 300, col = COL[c("red", "blue")], ylim = c(0, 1.05),
          ylab = "coverage of the 95% interval", main = "Resample the unit that was sampled"); abline(h = 0.95, lty = 2)
}, width = 5.5, height = 3.4)

#' **What you see.** Resampling cells treats 500 correlated cells as
#' independent and gives intervals that miss the truth most of the time;
#' resampling the 5 donors gives much better coverage (with only 5 donors,
#' still a little under 95%).
#'
#' ## 6. Robust (sandwich) standard errors
#'
#' If the noise variance differs across observations, the usual OLS SE is wrong.
#' The sandwich estimator (eq. (5.14)) uses each observation's own squared
#' [residual](../../../glossary.md#residual):
#'
#' $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = (\mathbf{X}^\top\mathbf{X})^{-1}\Big(\sum_i \hat e_i^2\, \mathbf{x}_i\mathbf{x}_i^\top\Big)(\mathbf{X}^\top\mathbf{X})^{-1}$$
#'
#' where $\mathbf X$ is the [design matrix](../../../glossary.md#design-matrix), $\mathbf x_i$ its row $i$ and $\hat e_i$
#' the residual of observation $i$.
#'
#' **What this cell does.** 2,000 datasets where the noise SD grows with $x$;
#' compares the coverage of 95% intervals for the slope using the usual SE and the
#' sandwich SE. **Output:** a table.

#+ sandwich
cov_ols <- cov_hc <- 0
for (r in 1:2000) {
  x <- runif(40, 0, 3); y <- 1 + 0.5 * x + rnorm(40, 0, 0.2 + x^2)
  fit <- lm(y ~ x); X <- model.matrix(fit); e <- resid(fit); h <- hatvalues(fit)
  XtXi <- solve(crossprod(X))
  V_hc3 <- XtXi %*% crossprod(X * (e / (1 - h))) %*% XtXi          # HC3 sandwich
  cov_ols <- cov_ols + (abs(coef(fit)[2] - 0.5) < qt(0.975, 38) * summary(fit)$coef[2, 2])
  cov_hc <- cov_hc + (abs(coef(fit)[2] - 0.5) < 1.96 * sqrt(V_hc3[2, 2]))
}
show_table(data.frame(SE = c("usual OLS", "sandwich (HC3)"), coverage = c(cov_ols, cov_hc) / 2000))

#' **What you see.** The usual SE under-covers (the high-$x$ points are noisier
#' and carry more [leverage](../../../glossary.md#leverage-and-cooks-distance)); the sandwich SE is close to 95%.
#'

#' **What this cell does.** Simulates one data set from the same model (noise
#' SD grows with $x$) and draws it with its fitted line, next to the coverage
#' of the two kinds of confidence interval. **Output:** a two-panel figure.

#+ fig_heteroscedastic
xh <- runif(40, 0, 3); yh <- 1 + 0.5 * xh + rnorm(40, 0, 0.2 + xh^2)
show_plot("heteroscedastic", function() {
  par(mfrow = c(1, 2))
  plot(xh, yh, pch = 19, col = COL["blue"], xlab = "x", ylab = "y", main = "Noise grows with x"); abline(lm(yh ~ xh), col = COL["red"], lwd = 2)
  barplot(c("usual OLS" = cov_ols, "sandwich (HC3)" = cov_hc) / 2000, col = COL[c("red", "blue")], ylim = c(0, 1.05), ylab = "coverage",
          main = "Coverage of the slope's 95% CI"); abline(h = 0.95, lty = 2)
}, width = 10, height = 3.8)

#' **What you see.** The points fan out to the right. The usual [standard error](../../../glossary.md#standard-error)
#' assumes constant noise and gives intervals that are too short; the sandwich
#' standard error estimates the variance from the residuals themselves and
#' brings coverage close to 95%.
#'
#' ## 7. Equivalence: the only valid way to claim "no meaningful difference"
#'
#' Test two [one-sided](../../../glossary.md#one-sided-and-two-sided-tests) nulls against a margin $\Delta$ (eq. (5.15)):
#'
#' $$H_{01}: \theta \le -\Delta \quad\text{and}\quad H_{02}: \theta \ge +\Delta$$
#'
#' Reject both at level $\alpha$ exactly when the $100(1-2\alpha)\%$ CI lies within
#' $(-\Delta, +\Delta)$.
#'
#' **What this cell does.** Draws the 90% CIs of three studies against a margin of
#' $\pm 0.5$. **Output:** a figure.

#+ tost
studies <- data.frame(name = c("equivalent", "inconclusive", "different"), est = c(0.05, 0.1, 0.9), se = c(0.12, 0.35, 0.15))
show_plot("tost", function() {
  lo <- studies$est - 1.645 * studies$se; hi <- studies$est + 1.645 * studies$se
  ok <- lo > -0.5 & hi < 0.5
  plot(NA, xlim = c(-1, 1.4), ylim = c(0.5, 3.5), yaxt = "n", ylab = "", xlab = "effect (90% CI); shaded = equivalence margin",
       main = "Equivalence is shown only when the whole CI sits inside the margin")
  rect(-0.5, 0, 0.5, 4, col = adjustcolor(COL["green"], 0.08), border = NA)
  segments(lo, 1:3, hi, 1:3, lwd = 6, col = ifelse(ok, COL["green"], "grey60")); points(studies$est, 1:3, pch = 19)
  axis(2, 1:3, studies$name, las = 1, cex.axis = 0.8); abline(v = 0)
}, width = 7, height = 3)

#' **What you see.** Only the first study demonstrates equivalence. The second is
#' "not significant" but proves nothing; $p > 0.05$ is never evidence of no
#' effect.
#'
#' # Problems
#'
#' ## Problem 1: Hedges' J for different sample sizes
#'
#' **Your task.** Compute $J(\nu)$ exactly and with the approximation
#' $1 - 3/(4\nu - 1)$ for $n$ = 3, 5, 10, 30 per group ($\nu = 2n - 2$).
#'
#' **What you should see.** $J$ climbs from about 0.80 to 0.99; the approximation
#' is accurate throughout.

#+ problem1
exercise({
  res <- data.frame()
  for (n in c(3, 5, 10, 30)) {
    nu <- 2 * n - .___
    exact <- gamma(nu / 2) / (sqrt(nu / 2) * gamma((nu - 1) / 2))
    res <- rbind(res, data.frame(n_per_group = n, nu = nu, J_exact = exact, approx = 1 - 3 / (4 * nu - .___)))
  }
  show_table(res, digits = 4)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (n in c(3, 5, 10, 30)) {
#   nu <- 2 * n - 2
#   exact <- gamma(nu / 2) / (sqrt(nu / 2) * gamma((nu - 1) / 2))
#   res <- rbind(res, data.frame(n_per_group = n, nu = nu, J_exact = exact, approx = 1 - 3 / (4 * nu - 1)))
# }
# show_table(res, digits = 4)

#' **Explanation.** The bias of $d$ matters mostly at the tiny sample sizes common
#' in biology.
#'
#' ## Problem 2: A delta-method SE for a log fold change
#'
#' If the mean count in a group is estimated with SE 0.8 at mean 10, the delta
#' method gives the SE of $\log_2 \hat\mu$ as $\frac{1}{\mu \ln 2} \times 0.8$
#' (the derivative of $\log_2 \mu$ is $1/(\mu \ln 2)$).
#'
#' **Your task.** Compute it, and check by simulating $\hat\mu \sim \mathcal N(10, 0.8^2)$.
#'
#' **What you should see.** Both about 0.115.

#+ problem2
exercise({
  mu <- 10; se_mu <- 0.8
  delta_se <- se_mu / (mu * log(.___))
  sim_se <- sd(log2(rnorm(200000, mu, .___)))
  cat(sprintf("delta method %.4f;  simulation %.4f\n", delta_se, sim_se))
})
## SOLUTION (uncomment to check)
# mu <- 10; se_mu <- 0.8
# delta_se <- se_mu / (mu * log(2))
# sim_se <- sd(log2(rnorm(200000, mu, se_mu)))
# cat(sprintf("delta method %.4f;  simulation %.4f\n", delta_se, sim_se))

#' **Explanation.** The delta method works when the SE is small relative to the
#' mean; for low counts it breaks down (Module 02, section 3).
#'
#' ## What to take away
#'
#' 1. MSE = bias$^2$ + variance: shrinkage trades a little bias for less variance.
#' 2. A CI is the set of nulls not rejected.
#' 3. $d$ is biased upward in small samples; report $g$ and the raw difference.
#' 4. Ratios: compute on the log scale; delta method for SEs.
#' 5. Bootstrap the **unit**.
#' 6. Sandwich SEs for unequal variances; TOST to claim equivalence.
#'
#' **Next:** [Module 06](06_hypothesis_tests_and_pvalues.nb.html).
