#' ---
#' title: "Module 05 - Estimation, effect sizes, and [confidence intervals](../../../docs/terms/confidence-interval.md)"
#' output: html_notebook
#' ---
#'

#' # Module 05: Estimation, effect sizes, and confidence intervals
#'
#' **Curriculum link:** Topic 5, equations (5.1)-(5.15)
#' ([Topic 5](../../../docs/topics/topic-5-estimation-effect-sizes-and-confidence-intervals.md))
#' **Assumes:** `04`, `F4`, `F5`.
#' **Reading order:** step 13 of 74, about 105 minutes.
#'
#' **Next:** [Module 06 Hypothesis tests and p-values](06_hypothesis_tests_and_pvalues.nb.html).
#'

#' ## Where we are
#'
#' Module 04 ended with the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md): a model gives an estimate, and the
#' curvature of the likelihood gives its [standard error](../../../docs/terms/standard-error.md). This module is about
#' what to report. Which estimate is "best"? How should an effect be put on a
#' scale people can compare? How do you get an interval when there is no
#' formula, or when the formula's assumptions fail? And how do you show that
#' two things are *the same*, which a non-significant test never does?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | bias-variance trade-off and [MSE](../../../docs/terms/mean-squared-error.md), eq. (5.1) | |
#' | CI coverage and the CI/test duality, eqs. (5.3)-(5.4) | a p-value function |
#' | [effect sizes](../../../docs/terms/effect-size.md): Cohen's d, Hedges' g, eqs. (5.5)-(5.6) | the gamma function, `gamma()` |
#' | [odds ratios](../../../docs/terms/logistic-regression-and-odds-ratio.md) and the delta method, eqs. (5.7)-(5.10) | a 2 x 2 table function returning an interval |
#' | [bootstrap](../../../docs/terms/bootstrap.md) intervals; resample the unit, eqs. (5.12)-(5.13) | a cluster bootstrap for the library |
#' | robust (sandwich) SEs, eq. (5.14); equivalence (TOST), eq. (5.15) | the sandwich formula with matrices |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
distributions <- course$library("distributions")   # course library
estimation <- course$library("estimation")
plots <- course$library("plots")
simulate <- course$library("simulate")

course$setup("05_estimation_and_intervals")
set.seed(5)

#' ## 1. Bias, variance and mean squared error
#'
#' F4 asked whether an estimator is unbiased. That is not the whole story: an
#' estimator can be right on average and still be far off in any one
#' experiment. The **mean squared error** (MSE) counts both kinds of error
#' (eq. (5.1)):
#'
#' $$\mathrm{MSE}(\hat\theta) = \mathbb{E}\big[(\hat\theta - \theta)^2\big] = \big(\mathbb{E}[\hat\theta] - \theta\big)^2 + \operatorname{Var}(\hat\theta)$$
#'
#' where $\hat\theta$ is an [estimator](../../../docs/terms/estimator.md) of
#' $\theta$; the first term is the squared [bias](../../../docs/terms/bias.md),
#' the second the [variance](../../../docs/terms/variance.md). A slightly biased
#' estimator with much smaller variance can have a smaller MSE. Every
#' [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md) method in
#' the course (limma, DESeq2's [fold changes](../../../docs/terms/fold-change-and-log-fold-change.md), [ridge regression](../../../docs/terms/lasso-and-ridge-regression.md)) uses this.
#'
#' A test case: estimate a true mean of 1 from 5 values with SD 3, using the
#' sample mean multiplied by a weight $w$ between 0 and 1. $w = 1$ is the
#' ordinary, unbiased mean; smaller $w$ pulls the estimate towards 0.

#+ fig_bias_variance
# Squared bias, variance and MSE of a vector of repeated estimates.
bias_variance_mse <- function(estimates, truth) {
  bias_squared <- (mean(estimates) - truth)^2
  variance <- mean((estimates - mean(estimates))^2)
  c(bias_squared = bias_squared, variance = variance, mse = bias_squared + variance)
}

sample_means <- rowMeans(simulate$many_samples(distributions$normal_model(1, 3), 5, 50000))
weights <- seq(0, 1, length.out = 41)
results <- t(sapply(weights, function(w) bias_variance_mse(w * sample_means, truth = 1)))
best_weight <- weights[which.min(results[, "mse"])]

course$show_plot("bias_variance", function() {
  colours <- plots$PALETTE[c("orange", "blue", "red")]
  graphics::matplot(weights, results, type = "l", lty = 1, lwd = c(1.5, 1.5, 2.5), col = colours,
                    xlab = "shrinkage weight w (1 = plain sample mean)", ylab = "value",
                    main = "Accepting a little bias can remove a lot of variance")
  graphics::abline(v = best_weight, lty = 3)
  graphics::text(best_weight, max(results[, "variance"]) * 0.8, sprintf("best w = %.2f", best_weight), pos = 4)
  graphics::legend("top", bty = "n", lwd = 2, col = colours,
                   legend = c("bias^2", "variance", "MSE = bias^2 + variance"))
})

#' `which.min` gives the position of the smallest value.
#'
#' **What you see.** The unbiased sample mean ($w = 1$) is not the best:
#' shrinking towards 0 by about 40% gives a lower MSE here, because the data
#' are so noisy. With more data the best $w$ moves towards 1. (In real data we
#' do not know the truth, so shrinkage methods estimate how much to shrink;
#' Topic 33.)
#'

#' ## 2. The CI/test duality
#'
#' F5 built intervals and p-values as two separate tools. They are the same
#' tool. A confidence interval is the set of null values a test would not
#' reject (eqs. (5.3)-(5.4)):
#'
#' $$\bar{Y} \pm t_{1-\alpha/2,\,n-1}\cdot \frac{s}{\sqrt{n}}, \qquad \mathrm{CI}_{1-\alpha} = \{\theta_0 : p(\theta_0) > \alpha\}$$
#'
#' where $p(\theta_0)$ is the [p-value](../../../docs/terms/p-value.md) of the
#' test of $H_0: \theta = \theta_0$ and $\alpha$ the
#' [significance level](../../../docs/terms/significance-level.md).
#'
#' To see it, compute the one-sample [t-test](../../../docs/terms/t-test.md) p-value
#' (`stats::t.test(sample, mu = theta_0)`) for every candidate $\theta_0$ on a
#' grid. The curve of p against $\theta_0$ is called the **p-value function**;
#' it crosses 0.05 exactly at the ends of the 95% CI, which
#' `estimation$t_interval` from F5 gives directly.

#+ fig_p_value_function
one_sample <- distributions$normal_model(10, 2)$draw(12)
null_values <- seq(7, 13, length.out = 400)
p_function <- sapply(null_values, function(null) stats::t.test(one_sample, mu = null)$p.value)
not_rejected <- null_values[p_function > 0.05]
interval <- estimation$t_interval(one_sample)

cat(sprintf("t-interval:           (%.3f, %.3f)\n", interval$low, interval$high))
cat(sprintf("values with p > 0.05: (%.3f, %.3f)\n", min(not_rejected), max(not_rejected)))

course$show_plot("p_value_function", function() {
  graphics::plot(null_values, p_function, type = "l", lwd = 2, col = plots$PALETTE[["blue"]],
                 xlab = "null value theta_0", ylab = "p-value", main = "The 95% CI is where p > 0.05")
  graphics::rect(interval$low, 0, interval$high, 1,
                 col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.1), border = NA)
  graphics::abline(h = 0.05, lty = 2, col = plots$PALETTE[["red"]])
}, width = 7, height = 3.8)

#' **What you see.** The two intervals agree (up to the grid). A CI carries
#' strictly more information than one p-value: it is the p-value for every
#' null at once.
#'

#' ## 3. Standardised effect sizes
#'
#' A difference of 2 units means little until you know the units. To compare
#' effects across studies and assays, they are often divided by the SD,
#' giving a standardised effect size (eqs. (5.5)-(5.6)):
#'
#' $$d = \frac{\bar{y}_1 - \bar{y}_2}{s_p}, \quad s_p^2 = \frac{(n_1 - 1)s_1^2 + (n_2 - 1)s_2^2}{n_1 + n_2 - 2}, \qquad g = J(\nu)\,d, \quad J(\nu) = \frac{\Gamma(\nu/2)}{\sqrt{\nu/2}\;\Gamma\big((\nu-1)/2\big)}$$
#'
#' where $d$ is Cohen's d, $s_p$ the pooled SD, $\nu = n_1 + n_2 - 2$ the
#' [degrees of freedom](../../../docs/terms/degrees-of-freedom.md), $\Gamma$ the gamma function (base R's `gamma`) and $g$
#' Hedges' bias-corrected effect size (Hedges 1981). Both go into the library.

#+ effect_size_functions
# Saved in the course library as biostat/estimation.R
# Small-sample correction factor J(nu) of eq. (5.6).
hedges_j <- function(degrees_of_freedom) {
  nu <- degrees_of_freedom
  gamma(nu / 2) / (sqrt(nu / 2) * gamma((nu - 1) / 2))
}

# Cohen's d and Hedges' g for group_1 minus group_2 (eqs. (5.5)-(5.6)).
standardised_effect <- function(group_1, group_2) {
  n_1 <- length(group_1)
  n_2 <- length(group_2)
  nu <- n_1 + n_2 - 2
  pooled_sd <- sqrt(((n_1 - 1) * stats::var(group_1) + (n_2 - 1) * stats::var(group_2)) / nu)
  d <- (mean(group_1) - mean(group_2)) / pooled_sd
  c(d = d, g = hedges_j(nu) * d)
}

#' How biased is $d$ in a small study? 20,000 experiments with a true
#' $d = 0.8$ and 4 animals per group:

#+ fig_hedges
effects <- t(replicate(20000, standardised_effect(stats::rnorm(4, 0.8), stats::rnorm(4, 0))))
course$show_table(data.frame(estimator = c("Cohen's d", "Hedges' g = J d"),
                             average = c(mean(effects[, "d"]), mean(effects[, "g"])),
                             truth = c(0.8, 0.8)))
cat(sprintf("J(6) = %.4f\n", hedges_j(6)))

course$show_plot("hedges", function() {
  plots$hist_with_lines(pmin(pmax(effects[, "d"], -3), 6), breaks = 80, col = plots$PALETTE[["grey"]],
                        lines = stats::setNames(c(0.8, mean(effects[, "d"]), mean(effects[, "g"])),
                                                c("truth 0.8", sprintf("mean d %.2f", mean(effects[, "d"])),
                                                  sprintf("mean g %.2f", mean(effects[, "g"])))),
                        main = "Small samples overstate d; Hedges' J corrects it",
                        xlab = "estimated effect size (n = 4 per group)", ylab = "experiments")
})

#' `pmin(pmax(x, -3), 6)` clips values to the range -3 to 6, so a few extreme
#' estimates do not stretch the axis.
#'
#' **What you see.** With 4 per group $d$ averages about 0.92 (theory:
#' $0.8/J(6) = 0.92$), overstating the truth by about 15%; $g$ averages 0.8.
#' Notice also the enormous spread: with $n = 4$ any single $d$ is very
#' uncertain. Always report the raw difference too.
#'

#' ### Example 1: Hedges' J for different sample sizes
#'
#' **Goal.** Compute $J(\nu)$ with `hedges_j` and with the approximation
#' $1 - 3/(4\nu - 1)$ for $n$ = 3, 5, 10, 30 per group ($\nu = 2n - 2$).

#+ example_1
n <- c(3, 5, 10, 30)
nu <- 2 * n - 2
course$show_table(data.frame(n_per_group = n, nu = nu, J_exact = hedges_j(nu),
                             J_approx = 1 - 3 / (4 * nu - 1)), digits = 4)

#' **What you see.** $J$ climbs from about 0.80 to 0.99; the
#' approximation is accurate throughout.
#'
#' **Why.** The bias of $d$ matters mostly at the tiny sample sizes
#' common in biology.
#'

#' ## 4. Ratio measures and the delta method
#'
#' For yes/no outcomes the natural effect is a ratio: how much more likely is
#' the event in the exposed? Ratios are skewed (they cannot go below 0 but can
#' be huge), so their intervals are built on the log scale. For a
#' $2 \times 2$ table with cells $a, b$ (exposed with and without the event)
#' and $c, d$ (unexposed with and without), eqs. (5.7) and (5.9):
#'
#' $$\widehat{\mathrm{OR}} = \frac{ad}{bc}, \quad \widehat{\operatorname{Var}}\big(\log \widehat{\mathrm{OR}}\big) = \frac{1}{a}+\frac{1}{b}+\frac{1}{c}+\frac{1}{d}; \qquad \operatorname{Var}\big(g(\hat\theta)\big) \approx \big[g'(\theta)\big]^2 \operatorname{Var}(\hat\theta)$$
#'
#' where OR is the odds ratio and the second formula is the **delta method**
#' met in Module 02: the variance of a transformed estimate is about the slope
#' squared times the variance.
#'
#' The library function returns an interval object (F5): the interval is
#' built for $\log$ OR as estimate $\pm 1.96$ SE, and its ends are
#' exponentiated. [GWAS](../../../docs/terms/gwas.md) (Topic 24) and [enrichment](../../../docs/terms/gene-set-and-enrichment.md) (Topic 29) report odds ratios
#' this way.

#+ odds_ratio_function
# Saved in the course library as biostat/estimation.R
# Odds ratio of a 2 x 2 table [[a, b], [c, d]] with a log-scale interval.
# a, b: exposed with / without the event; c, d: unexposed with / without.
# Returns a list: the interval for the OR, and the SE of log OR (eq. (5.9)).
odds_ratio <- function(a, b, c, d, level = 0.95) {
  log_or <- log((a * d) / (b * c))
  se <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
  z <- stats::qnorm(1 - (1 - level) / 2)
  list(interval = new_interval(exp(log_or), exp(log_or - z * se), exp(log_or + z * se), level),
       se = se)
}

#' In the library, `new_interval` sits higher up in the same file. Here we
#' give it its short name first, then check the delta-method SE on 20,000
#' simulated studies (100 exposed with risk 0.3, 100 unexposed with risk
#' 0.15).

#+ fig_odds_ratio
new_interval <- estimation$new_interval

events_exposed <- stats::rbinom(20000, 100, 0.3)
events_unexposed <- stats::rbinom(20000, 100, 0.15)
log_ors <- log((events_exposed * (100 - events_unexposed)) / ((100 - events_exposed) * events_unexposed))
typical_study <- odds_ratio(30, 70, 15, 85)

course$show_table(data.frame(
  quantity = c("true OR", "median estimated OR", "SD of log OR (simulated)", "delta-method SE"),
  value = c((0.3 / 0.7) / (0.15 / 0.85), stats::median(exp(log_ors)), stats::sd(log_ors),
            typical_study$se)))
cat("the typical study, 30/100 vs 15/100:", estimation$interval_text(typical_study$interval), "\n")

course$show_plot("odds_ratio", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::hist(exp(log_ors), breaks = 80, col = plots$PALETTE[["purple"]], border = "white",
                 main = "OR: skewed", xlab = "estimated odds ratio", ylab = "studies")
  graphics::hist(log_ors, breaks = 80, col = plots$PALETTE[["green"]], border = "white",
                 main = "log OR: symmetric, near normal", xlab = "log odds ratio", ylab = "studies")
}, width = 11, height = 3.6)

#' **What you see.** The formula matches the simulation. The OR itself is
#' [skewed](../../../docs/terms/skewness.md); its log is symmetric, which is why
#' intervals are computed on the log scale. Note that the interval for the
#' typical study is not symmetric around 2.43.
#'

#' ## 5. Bootstrap intervals, and resampling the unit
#'
#' Odds ratios had a formula. Many statistics do not: a median, a ratio of two
#' medians, the slope of a robust line. F4 met the bootstrap SE; here it gives
#' an interval (Efron and Tibshirani 1986). The **percentile** interval takes
#' the [quantiles](../../../docs/terms/quantile.md) of the bootstrap estimates $\hat\theta^*$; the **basic**
#' interval reflects them around $\hat\theta$ (eq. (5.12)):
#'
#' $$\big(\hat\theta^*_{(\alpha/2)},\ \hat\theta^*_{(1-\alpha/2)}\big) \ \text{(percentile)}, \qquad \big(2\hat\theta - \hat\theta^*_{(1-\alpha/2)},\ 2\hat\theta - \hat\theta^*_{(\alpha/2)}\big) \ \text{(basic)}$$
#'
#' where $\hat\theta^*_{(q)}$ is the $q$ quantile of the bootstrap estimates.
#'
#' The bootstrap has one rule that matters more than any formula: resample the
#' units that were *sampled independently*. With cells inside donors that
#' means resampling whole donors, each with all its cells: a **cluster
#' bootstrap** (Field and Welsh 2007) (eq. (5.13)). The library function does
#' either: give it `units` and it resamples units; leave them out and it
#' resamples single values.

#+ bootstrap_function
# Saved in the course library as biostat/estimation.R
# Bootstrap confidence interval for statistic(values), returned as an interval.
#   units   optional: the unit (donor, mouse) of each value. If given, whole
#           units are resampled with replacement (a cluster bootstrap).
#   method  "percentile" or "basic" (eq. (5.12))
bootstrap_interval <- function(values, statistic, units = NULL, n_resamples = 2000,
                               level = 0.95, method = "percentile") {
  estimate <- statistic(values)
  groups <- if (is.null(units)) as.list(values) else split(values, units)
  resampled <- numeric(n_resamples)
  for (b in 1:n_resamples) {
    chosen <- sample(length(groups), length(groups), replace = TRUE)
    resampled[b] <- statistic(unlist(groups[chosen]))
  }
  quantiles <- stats::quantile(resampled, c((1 - level) / 2, 1 - (1 - level) / 2), names = FALSE)
  if (method == "basic") {
    return(new_interval(estimate, 2 * estimate - quantiles[2], 2 * estimate - quantiles[1], level))
  }
  new_interval(estimate, quantiles[1], quantiles[2], level)
}

#' `split(values, units)` makes a list with one element per unit, holding
#' that unit's values; picking list elements at random then resamples whole
#' units.
#'
#' Five donors with 100 cells each, true mean 0. For 300 datasets we build a
#' 95% bootstrap interval for the mean twice, resampling cells and resampling
#' donors, and count how often each contains 0.

#+ fig_boot_unit
covered_cells <- 0
covered_donors <- 0
for (d in 1:300) {
  data <- simulate$clustered_sample(5, 100, 1, 1)
  covered_cells <- covered_cells + bootstrap_interval(data$values, mean, n_resamples = 500)$contains(0)
  covered_donors <- covered_donors +
    bootstrap_interval(data$values, mean, units = data$unit, n_resamples = 500)$contains(0)
}
coverage <- data.frame(resample = c("cells", "donors"),
                       coverage_of_95_ci = c(covered_cells, covered_donors) / 300)
course$show_table(coverage)

course$show_plot("boot_unit", function() {
  graphics::barplot(coverage$coverage_of_95_ci, names.arg = paste("resample", coverage$resample),
                    col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]]), ylim = c(0, 1.05),
                    ylab = "coverage of the 95% interval", main = "Resample the unit that was sampled")
  graphics::abline(h = 0.95, lty = 2)
}, width = 5.5, height = 3.4)

#' **What you see.** Resampling cells covers the truth in fewer than a
#' quarter of datasets: the bootstrap faithfully reproduces
#' [pseudoreplication](../../../docs/terms/pseudoreplication.md). Resampling
#' donors comes much closer to 95% (with only 5 donors the percentile
#' interval is still a bit narrow). Always resample the
#' **[experimental unit](../../../docs/terms/unit-of-replication.md)**.
#'

#' ## 6. Robust (sandwich) standard errors
#'
#' The bootstrap repairs an interval when the data are clustered. A second
#' common failure is unequal noise: if the variance of the outcome differs
#' across observations, the usual [least-squares](../../../docs/terms/least-squares.md) SE is wrong. The **sandwich**
#' estimator replaces the single noise variance by each observation's own
#' squared [residual](../../../docs/terms/residual.md) (White 1980; eq. (5.14)):
#'
#' $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = (\mathbf{X}^\top\mathbf{X})^{-1}\Big(\sum_i \hat e_i^2\, \mathbf{x}_i\mathbf{x}_i^\top\Big)(\mathbf{X}^\top\mathbf{X})^{-1}$$
#'
#' where $\mathbf X$ is the [design matrix](../../../docs/terms/design-matrix.md), $\mathbf x_i$ its row $i$ and
#' $\hat e_i$ the residual of observation $i$. The two outer factors are the
#' "bread" and the middle sum the "meat". The common HC3 version divides each
#' $\hat e_i^2$ by $(1 - h_{ii})^2$, where $h_{ii}$ is the [leverage](../../../docs/terms/leverage-and-cooks-distance.md) of point
#' $i$ (how strongly it pulls the fit); that corrects the residuals of
#' high-leverage points, which are too small. Long and Ervin (2000) recommend
#' HC3: in their simulations it worked well with samples as small as 25.
#'
#' The library function writes the formula out with matrices: `t(X)` is the
#' transpose, `%*%` matrix multiplication and `solve` the inverse. (The
#' `sandwich` package does the same; we write it out once.)

#+ sandwich_function
# Saved in the course library as biostat/models.R
# Robust standard errors of least-squares coefficients (eq. (5.14)).
#   design     the n x p design matrix X (include a column of 1s)
#   residuals  the n residuals of the least-squares fit
#   kind       "HC0" uses e_i^2; "HC3" uses e_i^2 / (1 - h_ii)^2
sandwich_standard_errors <- function(design, residuals, kind = "HC3") {
  X <- as.matrix(design)
  bread <- solve(t(X) %*% X)
  leverage <- rowSums((X %*% bread) * X)                 # h_ii, the diagonal of X (X'X)^-1 X'
  weights <- if (kind == "HC0") residuals^2 else residuals^2 / (1 - leverage)^2
  meat <- t(X * weights) %*% X
  sqrt(diag(bread %*% meat %*% bread))
}

#' One dataset in which the noise SD grows with $x$, fitted with
#' `stats::lm`. `stats::model.matrix(fit)` returns the design matrix the fit
#' used, and `stats::residuals(fit)` its residuals.

#+ sandwich_example
# y = 1 + 0.5 x with noise SD 0.2 + x^2: the noise grows with x.
heteroscedastic_data <- function(n = 40) {
  x <- stats::runif(n, 0, 3)
  data.frame(x = x, y = 1 + 0.5 * x + stats::rnorm(n, 0, 0.2 + x^2))
}

example <- heteroscedastic_data()
usual_fit <- stats::lm(y ~ x, data = example)
robust <- sandwich_standard_errors(stats::model.matrix(usual_fit), stats::residuals(usual_fit))
cat(sprintf("usual SE of the slope: %.4f;  sandwich SE (HC3): %.4f\n",
            summary(usual_fit)$coefficients["x", "Std. Error"], robust[["x"]]))

#' Now the real test: 2,000 such datasets, and the coverage of 95% intervals
#' for the slope with each SE.

#+ fig_heteroscedastic
covered_usual <- 0
covered_sandwich <- 0
for (d in 1:2000) {
  data <- heteroscedastic_data()
  fit <- stats::lm(y ~ x, data = data)
  slope <- stats::coef(fit)[["x"]]
  usual_se <- summary(fit)$coefficients["x", "Std. Error"]
  robust_se <- sandwich_standard_errors(stats::model.matrix(fit), stats::residuals(fit))[["x"]]
  covered_usual <- covered_usual + (abs(slope - 0.5) < stats::qt(0.975, 38) * usual_se)
  covered_sandwich <- covered_sandwich + (abs(slope - 0.5) < 1.96 * robust_se)
}

course$show_plot("heteroscedastic", function() {
  graphics::par(mfrow = c(1, 2))
  plots$scatter_with_line(example$x, example$y, stats::coef(usual_fit)[[1]], stats::coef(usual_fit)[[2]],
                          main = "Noise grows with x")
  graphics::barplot(c(covered_usual, covered_sandwich) / 2000, names.arg = c("usual OLS", "sandwich (HC3)"),
                    col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]]), ylim = c(0, 1.05),
                    ylab = "coverage", main = "Coverage of the slope's 95% CI")
  graphics::abline(h = 0.95, lty = 2)
}, width = 10, height = 3.8)
cat(sprintf("coverage: usual %.3f, sandwich %.3f\n", covered_usual / 2000, covered_sandwich / 2000))

#' **What you see.** The points fan out to the right; the usual SE assumes
#' constant noise and gives intervals that are too short, while the sandwich
#' SE estimates the variance from the residuals themselves and brings coverage
#' close to 95%.
#'

#' ## 7. Equivalence: the only valid way to claim "no meaningful difference"
#'
#' Sections 2 to 6 all built intervals. The last use of an interval is the one
#' most often skipped: showing that an effect is *small*. A non-significant
#' test cannot do it ("absence of evidence", Altman and Bland 1995). The **two
#' one-sided tests** (TOST) procedure can (Schuirmann 1987; Lakens 2017).
#' Choose a margin $\Delta$ below which a difference does not matter, and test
#' two [one-sided](../../../docs/terms/one-sided-and-two-sided-tests.md) nulls (eq. (5.15)):
#'
#' $$H_{01}: \theta \le -\Delta \quad\text{and}\quad H_{02}: \theta \ge +\Delta$$
#'
#' Both are rejected at level $\alpha$ exactly when the $100(1-2\alpha)\%$ CI
#' (90% for $\alpha = 0.05$) lies inside $(-\Delta, +\Delta)$. The library
#' function returns that interval and the verdict.

#+ tost_function
# Saved in the course library as biostat/testing.R
# TOST (eq. (5.15)) with a normal approximation: equivalence is shown when the
# 100(1 - 2 alpha)% interval lies inside (-margin, +margin). Returns a list.
equivalence_test <- function(estimate, se, margin, alpha = 0.05) {
  z <- stats::qnorm(1 - alpha)
  interval <- estimation$new_interval(estimate, estimate - z * se, estimate + z * se, 1 - 2 * alpha)
  list(interval = interval, equivalent = (-margin < interval$low) && (interval$high < margin))
}

#+ fig_tost
studies <- list(equivalent = c(0.05, 0.12), inconclusive = c(0.1, 0.35), different = c(0.9, 0.15))
tost_results <- lapply(studies, function(s) equivalence_test(s[1], s[2], margin = 0.5))
for (name in names(tost_results)) {
  result <- tost_results[[name]]
  cat(sprintf("%-13s 90%% CI (%+.2f, %+.2f)  equivalent: %s\n", name, result$interval$low,
              result$interval$high, result$equivalent))
}

course$show_plot("tost", function() {
  graphics::par(mar = c(4.2, 8, 2.6, 1))
  colours <- ifelse(sapply(tost_results, function(r) r$equivalent), plots$PALETTE[["green"]],
                    plots$PALETTE[["grey"]])
  plots$interval_plot(lapply(tost_results, function(r) r$interval), labels = names(studies),
                      reference = 0, cols = colours, xlim = c(-0.7, 1.3),
                      xlab = "effect (90% CI); shaded = equivalence margin",
                      main = "Equivalence is shown only when the whole CI sits inside the margin")
  graphics::rect(-0.5, 0, 0.5, 4, col = grDevices::adjustcolor(plots$PALETTE[["green"]], 0.08), border = NA)
}, width = 7.5, height = 3)

#' **What you see.** Only the first study demonstrates equivalence. The
#' second is "not significant" but proves nothing: $p > 0.05$ is never
#' evidence of no effect. The forest plot is the F5 library function again.
#'
#' [Module 06](06_hypothesis_tests_and_pvalues.nb.html) turns to the other
#' half of the duality of Section 2, the hypothesis test, and asks what a
#' p-value can and cannot tell you.
#'

#' ### Example 2: A bootstrap interval for a median ratio
#'
#' Two groups of 15 skewed measurements. The effect of interest is the ratio
#' of their medians, which has no simple SE formula.
#'
#' **Goal.** Bootstrap the ratio of medians by hand: in each of 2,000
#' rounds, resample each group on its own (each keeps its 15 values), compute
#' the ratio of the two medians, and finally take the 2.5% and 97.5%
#' quantiles of the 2,000 ratios.

#+ example_2
group_1 <- distributions$log_normal_model(median = 20, sigma_log = 0.6)$draw(15)
group_2 <- distributions$log_normal_model(median = 10, sigma_log = 0.6)$draw(15)

ratios <- numeric(2000)
for (b in 1:2000) {
  resample_1 <- sample(group_1, replace = TRUE)
  resample_2 <- sample(group_2, replace = TRUE)
  ratios[b] <- stats::median(resample_1) / stats::median(resample_2)
}
estimate <- stats::median(group_1) / stats::median(group_2)
limits <- stats::quantile(ratios, c(0.025, 0.975))
cat(sprintf("median ratio %.2f, 95%% percentile interval (%.2f, %.2f)\n", estimate, limits[1], limits[2]))

#' **What you see.** An estimate near 2 (the true ratio) with an
#' interval that is not symmetric around it.
#'
#' **Why.** Each group is resampled on its own, because the groups
#' were sampled independently and each must keep its size. The interval is
#' asymmetric, like the odds ratio's, because ratios are skewed.
#'

#' ## What to take away
#'
#' 1. MSE = bias$^2$ + variance: shrinkage trades a little bias for less
#'    variance.
#' 2. A CI is the set of nulls not rejected.
#' 3. $d$ is biased upward in small samples; report $g$ and the raw
#'    difference.
#' 4. Ratios: compute on the log scale; the delta method gives the SE.
#' 5. Bootstrap the **unit** that was sampled independently.
#' 6. Sandwich SEs for unequal variances; TOST to claim equivalence.
#'
#' ## Sources
#'
#' - Altman DG, Bland JM (1995). Absence of evidence is not evidence of absence. *BMJ* 311:485. [doi](https://doi.org/10.1136/bmj.311.7003.485)
#' - Efron B, Tibshirani R (1986). Bootstrap methods for standard errors, confidence intervals, and other measures of statistical accuracy. *Statistical Science* 1(1):54-75. [doi](https://doi.org/10.1214/ss/1177013815)
#' - Field CA, Welsh AH (2007). Bootstrapping clustered data. *Journal of the Royal Statistical Society B* 69(3):369-390. [doi](https://doi.org/10.1111/j.1467-9868.2007.00593.x)
#' - Hedges LV (1981). Distribution theory for Glass's estimator of effect size and related estimators. *Journal of Educational Statistics* 6(2):107-128. [doi](https://doi.org/10.3102/10769986006002107)
#' - Lakens D (2017). Equivalence tests: a practical primer for t tests, correlations, and meta-analyses. *Social Psychological and Personality Science* 8(4):355-362. [doi](https://doi.org/10.1177/1948550617697177)
#' - Long JS, Ervin LH (2000). Using heteroscedasticity consistent standard errors in the linear regression model. *The American Statistician* 54(3):217-224. [doi](https://doi.org/10.1080/00031305.2000.10474549)
#' - Schuirmann DJ (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *Journal of Pharmacokinetics and Biopharmaceutics* 15(6):657-680. [doi](https://doi.org/10.1007/BF01068419)
#' - White H (1980). A heteroskedasticity-consistent covariance matrix estimator and a direct test for heteroskedasticity. *Econometrica* 48(4):817-838. [doi](https://doi.org/10.2307/1912934)
#'
#' **Next:** [Module 06](06_hypothesis_tests_and_pvalues.nb.html).
