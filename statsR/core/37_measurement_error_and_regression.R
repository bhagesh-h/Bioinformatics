#' ---
#' title: "Module 37 - Measurement error, [attenuation](../../../glossary.md#reliability-ratio-and-attenuation), and [regression to the mean](../../../glossary.md#regression-to-the-mean)"
#' output: html_notebook
#' ---
#'

#' # Module 37: Measurement error, attenuation, and regression to the mean
#'
#' **Curriculum link:** `stats.md` -> Topic 37, equations (37.1)-(37.6)
#' ([Topic 37](../../../stats.md#topic-37-measurement-error-attenuation-and-regression-to-the-mean))
#' **Assumes:** `10`, `11`.
#'
#' **Next:** [Module 38 Meta-analysis](38_meta_analysis.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the classical error model and the reliability ratio, eq. (37.1)-(37.3) | adding noise to a simulated variable |
#' | error in X biases the slope; error in Y does not | fitting slopes with `lm` |
#' | correcting with replicate measurements, eq. (37.4) | [covariance](../../../glossary.md#covariance) of two replicates |
#' | error in one predictor biases the others | multiple regression |
#' | regression to the mean, eq. (37.5)-(37.6) | selecting extreme samples |
#' | change scores versus adjusting for baseline | comparing [estimators](../../../glossary.md#estimator) by simulation |
#'
#' The story: every assay measures with error. Where the error sits (in the
#' predictor or in the outcome) and how samples were selected decide whether it
#' merely adds noise or creates false conclusions.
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

course_setup("37_measurement_error_and_regression")
set.seed(37)
slope <- function(x, y) unname(coef(lm(y ~ x))[2])

#' ## 1. Error in X shrinks the slope; error in Y does not
#'
#' The classical model (eq. (37.1)): we observe $W = X + U$ with
#' $\mathbb E[U] = 0$ and $U$ independent of $X$, where $X$ is the true value and
#' $U$ the measurement error. Regressing $Y$ on $W$ gives (eq. (37.2)-(37.3))
#'
#' $$\mathbb E[\hat\beta_W] = \lambda\beta_X,\qquad \lambda = \frac{\sigma_X^2}{\sigma_X^2+\sigma_U^2}$$
#'
#' where $\beta_X$ is the slope on the true $X$, $\sigma_X^2$ and $\sigma_U^2$
#' the [variances](../../../glossary.md#variance) of $X$ and $U$, and $\lambda$ the **reliability ratio** (the
#' share of the observed variance that is real).
#'
#' **What this cell does.** Simulates 500 samples with true slope 1, then fits
#' the slope three ways: true $X$ and $Y$; noisy $W$ ($\sigma_U = 1$, so
#' $\lambda = 0.5$); and true $X$ with extra noise in $Y$. **Output:** a
#' three-panel figure.

#+ attenuation
n <- 500
X <- rnorm(n); Y <- 1.0 * X + rnorm(n, 0, 0.5)
Wx <- X + rnorm(n)                                 # error in the predictor, lambda = 0.5
Yn <- Y + rnorm(n)                                 # error in the outcome
show_plot("attenuation", function() {
  par(mfrow = c(1, 3))
  sets <- list(list(X, Y, "true X, true Y", "blue"), list(Wx, Y, "noisy X (W)", "red"), list(X, Yn, "noisy Y", "orange"))
  for (s in sets) {
    b <- slope(s[[1]], s[[2]])
    plot(s[[1]], s[[2]], pch = 19, cex = 0.4, col = adjustcolor(COL[s[[4]]], 0.5), xlim = c(-4, 4), ylim = range(c(Y, Yn)),
         xlab = "predictor", ylab = "outcome", main = sprintf("%s: slope %.2f", s[[3]], b))
    abline(lm(s[[2]] ~ s[[1]])); abline(0, 1, lty = 2, col = COL["grey"])
  }
}, width = 11, height = 3.8)

#' **What you see.** With true values the slope is about 1 (dashed line). Noise
#' in the predictor flattens the cloud horizontally and halves the slope, as
#' $\lambda = 0.5$ predicts. Noise in the outcome only spreads points vertically:
#' the slope stays near 1, it is just less precise. Spend assay effort on the
#' predictor.
#'
#' ## 2. Attenuation is bias, not just noise
#'
#' **What this cell does.** Repeats the experiment 1,000 times with $n = 100$
#' and collects the slope on $X$, on $W$, and the corrected slope
#' $\hat\beta_W/\hat\lambda$ of section 3 (defined here so the three can be
#' compared on one figure). $\hat\lambda$ comes from two replicate measurements
#' $W_1, W_2$ of each sample: $\hat\lambda = \widehat{\mathrm{Cov}}(W_1, W_2)/\widehat{\mathrm{Var}}(W_1)$,
#' because the covariance of two replicates contains only the true variance
#' $\sigma_X^2$. **Output:** a figure.

#+ sampling
one_study <- function(n_ = 100) {
  x <- rnorm(n_); y <- x + rnorm(n_, 0, 0.5)
  w1 <- x + rnorm(n_); w2 <- x + rnorm(n_)
  lam_hat <- cov(w1, w2) / var(w1)
  c(true = slope(x, y), noisy = slope(w1, y), corrected = slope(w1, y) / lam_hat)
}
sims <- t(replicate(1000, one_study()))
show_plot("attenuation_sampling", function() {
  br <- seq(0, 2, length.out = 61); cols <- COL[c("blue", "red", "green")]
  labs <- c("slope on true X", "slope on noisy W", "corrected W slope / lambda-hat")
  hist(pmin(pmax(sims[, 1], 0), 2), br, col = adjustcolor(cols[1], 0.6), border = NA, ylim = c(0, 400),
       xlab = "estimated slope (truth = 1)", ylab = "studies", main = "Error in X biases; correction removes bias, adds variance")
  for (j in 2:3) hist(pmin(pmax(sims[, j], 0), 2), br, col = adjustcolor(cols[j], 0.6), border = NA, add = TRUE)
  abline(v = 1, lty = 2)
  legend("topright", sprintf("%s: mean %.2f", labs, colMeans(sims)), fill = adjustcolor(cols, 0.6), bty = "n", cex = 0.75)
}, width = 6.5, height = 4)

#' **What you see.** The noisy-$W$ slopes cluster tightly around 0.5: a precise
#' but wrong answer, so [confidence intervals](../../../glossary.md#confidence-interval) for $\beta$ almost never contain 1.
#' The corrected slopes centre on 1 but spread more: the price of removing [bias](../../../glossary.md#bias).
#'
#' ## 3. Correcting for attenuation
#'
#' With a reliability estimate, eq. (37.4) corrects the slope and its variance:
#'
#' $$\hat\beta_X = \hat\beta_W/\hat\lambda,\qquad \widehat{\operatorname{Var}}(\hat\beta_X) = \widehat{\operatorname{Var}}(\hat\beta_W)/\hat\lambda^2$$
#'
#' where $\hat\lambda$ is estimated from replicates (as above) or from a
#' validation study. Averaging $k$ replicates raises reliability to
#' $\sigma_X^2/(\sigma_X^2 + \sigma_U^2/k)$.
#'
#' **What this cell does.** Plots the reliability of the mean of $k$ replicates
#' for three error levels. **Output:** a figure.

#+ reliability
k <- 1:10
show_plot("reliability_replicates", function() {
  plot(NA, xlim = c(1, 10), ylim = c(0, 1.02), xlab = "replicates averaged, k", ylab = "reliability lambda", main = "Replicates buy reliability")
  su2 <- c(0.25, 1, 4); cols <- COL[c("blue", "orange", "red")]
  for (i in 1:3) lines(k, 1 / (1 + su2[i] / k), type = "o", pch = 19, col = cols[i])
  legend("bottomright", sprintf("sigma_U^2 / sigma_X^2 = %s", su2), col = cols, lwd = 1, pch = 19, bty = "n", cex = 0.8)
}, width = 6, height = 3.8)

#' **What you see.** A noisy assay (red) needs many replicates to reach a
#' reliability of 0.8; a precise one (blue) is already there with one.
#'
#' ## 4. With several predictors, error is not just shrinkage
#'
#' **What this cell does.** The outcome depends only on $X_1$ (slope 1), not on
#' $X_2$; the two are correlated ($r = 0.7$). $X_1$ is measured with error.
#' Compares the fitted coefficients using true and noisy $X_1$. **Output:** a
#' figure.

#+ multivariable
n4 <- 5000
X1 <- rnorm(n4); X2 <- 0.7 * X1 + sqrt(1 - 0.49) * rnorm(n4)
Y4 <- 1.0 * X1 + rnorm(n4, 0, 0.5)
W1 <- X1 + rnorm(n4)
coefs <- rbind("true X1" = coef(lm(Y4 ~ X1 + X2))[2:3], "noisy X1" = coef(lm(Y4 ~ W1 + X2))[2:3])
colnames(coefs) <- c("coef of X1", "coef of X2")
show_plot("multivariable_error", function() {
  barplot(coefs, beside = TRUE, col = COL[c("blue", "red")], names.arg = c("X1 (truth 1)", "X2 (truth 0)"),
          ylab = "coefficient", main = "Error in X1 leaks its effect into X2")
  abline(h = 0); legend("topright", c("using true X1", "using noisy X1"), fill = COL[c("blue", "red")], bty = "n", cex = 0.8)
}, width = 6, height = 3.6)
show_table(coefs)

#' **What you see.** With noisy $X_1$ its coefficient shrinks and $X_2$, which
#' has no effect, picks up a clearly non-zero coefficient because it carries
#' information about the true $X_1$. This is [residual](../../../glossary.md#residual) [confounding](../../../glossary.md#confounder): adjusting for
#' a noisily measured confounder only partly removes it.
#'
#' ## 5. Regression to the mean
#'
#' Two measurements $Y_1, Y_2$ with mean $\mu$, equal SD and [correlation](../../../glossary.md#correlation) $\rho$
#' satisfy (eq. (37.5)-(37.6))
#'
#' $$\mathbb E[Y_2\mid Y_1=y_1] = \mu + \rho(y_1-\mu),\qquad \mathbb E[Y_2 - Y_1 \mid Y_1 = y_1] = (\rho-1)(y_1-\mu)$$
#'
#' so samples selected for an extreme first value move towards $\mu$ the second
#' time, with no treatment at all.
#'
#' **What this cell does.** 2,000 people with a biomarker measured twice
#' ($\mu = 100$, SD 15, $\rho = 0.5$), no intervention. Selects the top 10% at
#' the first visit and plots both visits. **Output:** a two-panel figure.

#+ rtm
mu <- 100; sd_ <- 15; rho <- 0.5
z1 <- rnorm(2000); z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(2000)
Y1 <- mu + sd_ * z1; Y2 <- mu + sd_ * z2
top <- Y1 > quantile(Y1, 0.9)
show_plot("regression_to_mean", function() {
  par(mfrow = c(1, 2))
  plot(Y1, Y2, pch = 19, cex = 0.3, col = ifelse(top, COL["red"], adjustcolor(COL["grey"], 0.4)), xlab = "visit 1", ylab = "visit 2",
       main = "No treatment was given")
  abline(0, 1, lty = 2); abline(mu - rho * mu, rho, col = COL["blue"], lwd = 2)
  legend("topleft", c("selected: top 10% at visit 1", "no change", "E[Y2 | Y1] (37.5)"), col = c(COL["red"], "black", COL["blue"]),
         pch = c(19, NA, NA), lty = c(NA, 2, 1), bty = "n", cex = 0.75)
  plot(1:2, c(mean(Y1[top]), mean(Y2[top])), type = "o", pch = 19, lwd = 2, col = COL["red"], xlim = c(0.7, 2.3), xaxt = "n",
       ylim = c(mu - 2, mean(Y1[top]) + 2), xlab = "", ylab = "mean of selected group",
       main = sprintf("Selected group 'improves' by %.1f\n(37.6) predicts %.1f", mean(Y2[top]) - mean(Y1[top]), (rho - 1) * (mean(Y1[top]) - mu)))
  axis(1, at = 1:2, labels = c("visit 1", "visit 2")); abline(h = mu, lty = 2, col = COL["grey"])
}, width = 10, height = 4)

#' **What you see.** The selected group's mean falls by about half its distance
#' from 100, exactly as (37.6) predicts with $\rho = 0.5$. A single-arm
#' "before and after" study in a selected group measures this, not a treatment.
#'
#' ## 6. Change scores versus adjusting for baseline
#'
#' In a [randomised](../../../glossary.md#randomisation) trial with a baseline measurement there are three estimators
#' of the treatment effect: the difference in follow-up values; the difference in
#' change scores ($Y_2 - Y_1$); and ANCOVA, the treatment coefficient in
#' $Y_2 \sim \text{treatment} + Y_1$. All are unbiased under randomisation; they
#' differ in precision.
#'
#' **What this cell does.** 1,000 trials of 60 patients ($\rho = 0.5$, true
#' effect $-5$); compares the spread of the three estimators. **Output:** a box
#' plot.

#+ ancova
trial <- function(n_ = 60, effect = -5) {
  trt <- rep(0:1, each = n_ / 2)
  z1 <- rnorm(n_); z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n_)
  y1 <- mu + sd_ * z1; y2 <- mu + sd_ * z2 + effect * trt
  c(follow = mean(y2[trt == 1]) - mean(y2[trt == 0]),
    change = mean((y2 - y1)[trt == 1]) - mean((y2 - y1)[trt == 0]),
    ancova = unname(coef(lm(y2 ~ trt + y1))["trt"]))
}
est <- t(replicate(1000, trial()))
show_plot("ancova_vs_change", function() {
  par(mar = c(4.5, 13, 3, 1))
  boxplot(est, horizontal = TRUE, las = 1, names = sprintf(c("follow-up only (SD %.2f)", "change score (SD %.2f)", "ANCOVA (SD %.2f)"), apply(est, 2, sd)),
          xlab = "estimated treatment effect (truth -5)", main = "All unbiased; ANCOVA is the most precise", cex.axis = 0.8)
  abline(v = -5, lty = 2, col = COL["red"])
}, width = 6.5, height = 3.8)

#' **What you see.** All three centre on $-5$. With $\rho = 0.5$ the change
#' score is no better than follow-up alone (subtracting a noisy baseline adds as
#' much noise as it removes); ANCOVA uses the baseline optimally and is the most
#' precise. In observational comparisons of groups that differ at baseline the
#' estimators answer different questions and can disagree (Lord's paradox).
#'
#' # Problems
#'
#' ## Problem 1: Correct an attenuated slope
#'
#' **Your task.** A predictor has true variance 1 and error variance 0.5. The
#' observed slope is 0.6. Compute $\lambda$ (eq. (37.2)) and the corrected slope
#' (eq. (37.4)).
#'
#' **What you should see.** $\lambda = 0.667$; corrected slope 0.9.

#+ problem1
exercise({
  var_x <- 1; var_u <- 0.5; b_obs <- 0.6
  lam <- var_x / (var_x + .___)
  cat(sprintf("lambda = %.3f;  corrected slope = %.2f\n", lam, b_obs / lam))
})
## SOLUTION (uncomment to check)
# var_x <- 1; var_u <- 0.5; b_obs <- 0.6
# lam <- var_x / (var_x + var_u)
# cat(sprintf("lambda = %.3f;  corrected slope = %.2f\n", lam, b_obs / lam))

#' **Explanation.** A third of the observed variance is noise, so the slope was
#' [shrunk](../../../glossary.md#shrinkage-and-empirical-bayes) by a third.
#'
#' ## Problem 2: Predict regression to the mean
#'
#' **Your task.** A biomarker has population mean 100 and test-retest
#' correlation 0.6. A patient scores 130 at screening. Predict the expected
#' second value and change (eq. (37.5)-(37.6)).
#'
#' **What you should see.** Expected 118, a change of $-12$.

#+ problem2
exercise({
  mu2 <- 100; rho2 <- 0.6; y1 <- 130
  expected <- mu2 + rho2 * (y1 - .___)
  cat(sprintf("expected second value %.0f;  change %.0f\n", expected, expected - y1))
})
## SOLUTION (uncomment to check)
# mu2 <- 100; rho2 <- 0.6; y1 <- 130
# expected <- mu2 + rho2 * (y1 - mu2)
# cat(sprintf("expected second value %.0f;  change %.0f\n", expected, expected - y1))

#' **Explanation.** A 12-point "improvement" is expected with no treatment; any
#' claimed effect must be measured against a control group selected the same way.
#'
#' ## Problem 3: Where should the assay budget go?
#'
#' **Your task.** Error variance equals true variance ($\sigma_U^2 = \sigma_X^2 = 1$).
#' Compute the reliability of the mean of $k = 1, 2, 4$ replicates of the
#' predictor.
#'
#' **What you should see.** 0.50, 0.67, 0.80.

#+ problem3
exercise({
  for (k_ in c(1, 2, 4)) cat(sprintf("k = %d: reliability %.2f\n", k_, 1 / (1 + 1 / .___)))
})
## SOLUTION (uncomment to check)
# for (k_ in c(1, 2, 4)) cat(sprintf("k = %d: reliability %.2f\n", k_, 1 / (1 + 1 / k_)))

#' **Explanation.** Replicating the predictor removes bias from the slope;
#' replicating the outcome would only have improved precision.
#'
#' ## What to take away
#'
#' 1. Error in a predictor biases its slope towards zero by $\lambda$; error in
#'    the outcome only costs precision.
#' 2. Estimate reliability from replicates and correct, accepting more variance.
#' 3. With several predictors, error in one biases the others (residual
#'    confounding).
#' 4. Selecting on an extreme value guarantees regression to the mean; use a
#'    control group.
#' 5. In randomised trials adjust for baseline (ANCOVA) rather than analysing
#'    change scores.
#'
#' **Next:** [Module 38](38_meta_analysis.nb.html).
