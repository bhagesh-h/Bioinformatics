#' ---
#' title: "Module 48 - Choosing a model, and ordered outcomes"
#' output: html_notebook
#' ---
#'

#' # Module 48: Choosing a model, and ordered outcomes
#'
#' **Curriculum link:** Topic 48, equations (48.1)-(48.5)
#' ([Topic 48](../../../docs/topics/topic-48-choosing-a-model-and-ordered-outcomes.md))
#' **Assumes:** `11`, `13`.
#' **Reading order:** step 23 of 74, about 90 minutes.
#'
#' **Next:** [Module 14 Mixed, multilevel, and repeated-measures models](14_mixed_models.nb.html).
#'

#' ## Where we are
#'
#' Modules 11 and 13 fitted one model and tested its terms. Real analyses
#' meet two more questions. First, **which model?** Should age enter as a
#' straight line or a curve, should batch be in the model, how many terms are
#' enough? A model with more terms always fits the data in hand better, so
#' "best fit" cannot be the rule. We need a score that also charges for
#' complexity: the [likelihood-ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) when the question is planned, and
#' [AIC](../../../docs/terms/aic-and-bic.md), BIC or [cross-validation](../../../docs/terms/cross-validation.md) when it is not.
#'
#' Second, some outcomes are **ordered categories**: plaque grade none, thin,
#' moderate, thick; tumour stage I to IV; a symptom score. Module 47 showed
#' that cutting a measurement into bins loses information. When the outcome
#' *is* a set of ordered categories, the [proportional-odds model](../../../docs/terms/proportional-odds-model.md) of
#' section 4 uses both the categories and their order.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | why the training fit always improves, and the test fit does not | |
#' | AIC and BIC from the log-likelihood, eqs. (48.1)-(48.2) | |
#' | Akaike weights, eq. (48.3), and cross-validation | `split` for folds |
#' | which tool for which question | |
#' | the proportional-odds model for ordered outcomes, eq. (48.4) | `stats::optim`; a numerical second derivative |
#' | checking the proportional-odds assumption, eq. (48.5) | |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")
estimation <- course$library("estimation")

course$setup("48_model_selection_and_ordinal")
set.seed(48)

#' ## 1. More terms always fit better, on the data you have
#'
#' Sixty samples, an expression level that depends on age through a gentle
#' curve (a cubic), plus noise. We fit polynomials of degree 1 to 8: degree
#' $d$ uses the columns $1, x, x^2, \dots, x^d$ in the [design matrix](../../../docs/terms/design-matrix.md) of
#' Module 11. For each fit we record the [residual](../../../docs/terms/residual.md) sum of squares on the 60
#' training samples, and the [mean squared error](../../../docs/terms/mean-squared-error.md) on 1,000 new samples drawn
#' the same way.

#+ fig_overfitting
polynomial_design <- function(x, degree) outer(x, 0:degree, "^")   # columns 1, x, ..., x^degree
true_curve <- function(x) 1 + 0.8 * x - 0.5 * x^2 + 0.3 * x^3

x_train <- stats::runif(60, -2, 2)
y_train <- true_curve(x_train) + stats::rnorm(60)
x_test <- stats::runif(1000, -2, 2)
y_test <- true_curve(x_test) + stats::rnorm(1000)

degrees <- 1:8
fits <- lapply(degrees, function(d) models$linear_model(polynomial_design(x_train, d), y_train,
                                                         names = paste0("x^", 0:d)))
training_error <- vapply(fits, function(fit) fit$rss / 60, numeric(1))
test_error <- vapply(degrees, function(d) mean((y_test - polynomial_design(x_test, d) %*% fits[[d]]$coef)^2),
                     numeric(1))

course$show_plot("overfitting", function() {
  graphics::par(mfrow = c(1, 2))
  grid <- seq(-2, 2, length.out = 200)
  graphics::plot(x_train, y_train, pch = 19, cex = 0.6, col = plots$PALETTE[["grey"]],
                 xlab = "age (standardised)", ylab = "expression", main = "Degree 8 chases the noise at the edges")
  for (d in c(1, 3, 8)) {
    graphics::lines(grid, polynomial_design(grid, d) %*% fits[[d]]$coef, lwd = 2,
                    col = plots$PALETTE[[c("1" = "blue", "3" = "green", "8" = "red")[[as.character(d)]]]])
  }
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2, legend = paste("degree", c(1, 3, 8)),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["green"]], plots$PALETTE[["red"]]))
  graphics::plot(degrees, training_error, type = "o", pch = 19, col = plots$PALETTE[["blue"]],
                 ylim = range(0.6, training_error, test_error), xlab = "polynomial degree",
                 ylab = "mean squared error", main = "Training error falls; new-data error does not")
  graphics::lines(degrees, test_error, type = "o", pch = 15, col = plots$PALETTE[["red"]])
  graphics::abline(h = 1, lty = 3)
  graphics::legend("topright", bty = "n", cex = 0.8, pch = c(19, 15, NA), lty = c(1, 1, 3),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]], "black"),
                   legend = c("training data (60 samples)", "new data (1,000 samples)", "noise variance"))
}, width = 11, height = 4)

#' `outer(x, 0:d, "^")` raises every value of $x$ to every [power](../../../docs/terms/power.md) from 0 to
#' $d$, giving the design matrix in one call. **What you see.** The training
#' error falls with every added term, all the way to degree 8. The error on
#' new data falls until the true degree (3), then creeps up: the extra terms
#' fit noise that will not come back. No model gets below the noise [variance](../../../docs/terms/variance.md)
#' of 1. So we need a score that can be computed from the training data
#' alone but behaves like the error on new data.
#'

#' ## 2. AIC and BIC: the fit, plus a charge for each parameter
#'
#' Both scores (Akaike 1974; Schwarz 1978) start from the maximised
#' log-likelihood $\hat\ell$ (Module 04) and add a penalty for the number of
#' parameters $k$ (eqs. (48.1)-(48.2)):
#'
#' $$\text{AIC} = -2\hat\ell + 2k, \qquad \text{AIC}_c = \text{AIC} + \frac{2k(k+1)}{n - k - 1}, \qquad \text{BIC} = -2\hat\ell + k \log n$$
#'
#' where $n$ is the number of observations. Lower is better. AIC$_c$ is AIC
#' with a correction for small samples (Hurvich and Tsai 1989); it matters
#' when $n/k$ is below about 40, and it turns into AIC as $n$ grows. For a
#' [linear model](../../../docs/terms/linear-regression.md) with normal errors the maximised log-likelihood is
#' $\hat\ell = -\tfrac{n}{2}\left[\log\!\left(2\pi\,\mathrm{RSS}/n\right) + 1\right]$,
#' and $k$ counts the coefficients plus one for the noise variance. AIC aims
#' at the best predictions; in large samples it chooses like cross-validation
#' (Stone 1977). BIC's charge grows with $\log n$ (it is larger than AIC's 2
#' once $n \ge 8$), so it picks smaller models; it aims at the true model, if
#' one of the candidates is true (Vrieze 2012).
#'
#' To compare several models, turn AIC differences into **Akaike weights**
#' (Burnham and Anderson 2004) (eq. (48.3)):
#'
#' $$w_m = \frac{\exp(-\Delta_m / 2)}{\sum_{m'} \exp(-\Delta_{m'} / 2)}, \qquad \Delta_m = \text{AIC}_m - \min_{m'} \text{AIC}_{m'}$$
#'
#' which add up to 1 and can be read as the relative support for each model
#' within the set compared.

#+ criteria_functions
# Saved in the course library as biostat/models.R
# Maximised log-likelihood of a linear model with normal errors.
gaussian_loglik <- function(rss, n) -n / 2 * (log(2 * pi * rss / n) + 1)

# AIC, small-sample AICc and BIC (eqs. (48.1)-(48.2)); lower is better.
information_criteria <- function(loglik, n_parameters, n) {
  k <- n_parameters
  aic <- -2 * loglik + 2 * k
  c(AIC = aic, AICc = aic + 2 * k * (k + 1) / (n - k - 1), BIC = -2 * loglik + k * log(n))
}

# Relative support for each model in a set (eq. (48.3)).
akaike_weights <- function(aic) {
  weights <- exp(-(aic - min(aic)) / 2)
  weights / sum(weights)
}

# Mean squared prediction error of a least-squares fit, estimated by
# n_folds-fold cross-validation (Module 31).
cross_validated_error <- function(X, y, n_folds) {
  folds <- split(sample(seq_along(y)), rep(seq_len(n_folds), length.out = length(y)))
  errors <- vapply(folds, function(held_out) {
    coef <- qr.solve(X[-held_out, , drop = FALSE], y[-held_out])
    mean((y[held_out] - X[held_out, , drop = FALSE] %*% coef)^2)
  }, numeric(1))
  mean(errors)
}

#' `sample(seq_along(y))` shuffles the sample numbers and `split` deals them
#' into 10 folds. `X[-held_out, ]` drops the held-out rows, and `qr.solve`
#' solves [least squares](../../../docs/terms/least-squares.md) directly. Now every score for every degree:

#+ fig_aic_bic
selection <- do.call(rbind, lapply(degrees, function(d) {
  loglik <- gaussian_loglik(fits[[d]]$rss, 60)
  scores <- information_criteria(loglik, d + 2, 60)     # d + 1 coefficients, plus the noise variance
  data.frame(degree = d, loglik = loglik, AIC = scores[["AIC"]], AICc = scores[["AICc"]], BIC = scores[["BIC"]],
             cv_error = cross_validated_error(polynomial_design(x_train, d), y_train, 10))
}))
selection$weight_AICc <- akaike_weights(selection$AICc)
course$show_table(selection, digits = 3)

course$show_plot("aic_bic", function() {
  graphics::matplot(degrees, sweep(as.matrix(selection[, c("AIC", "AICc", "BIC")]), 2,
                                   apply(selection[, c("AIC", "AICc", "BIC")], 2, min)),
                    type = "o", pch = 19, lty = 1,
                    col = c(plots$PALETTE[["light"]], plots$PALETTE[["blue"]], plots$PALETTE[["orange"]]),
                    xlab = "polynomial degree", ylab = "score minus its minimum",
                    main = "Which degree does each score pick?")
  graphics::legend("top", bty = "n", cex = 0.8, lwd = 2, legend = c("AIC", "AICc", "BIC"),
                   col = c(plots$PALETTE[["light"]], plots$PALETTE[["blue"]], plots$PALETTE[["orange"]]))
}, width = 7, height = 4)

#' `sweep(m, 2, mins)` subtracts each column's minimum from that column.
#' **What you see.** The log-likelihood climbs with every term, as the
#' training error fell, while AIC$_c$, BIC and the cross-validated error all
#' turn around near the true degree, 3. Plain AIC charges only 2 per
#' parameter, which with 60 samples is too little: it can let a large model
#' that happens to fit the noise score as well as the true one, which is
#' exactly what AIC$_c$ corrects. BIC punishes the large models more steeply
#' still. Note that these scores only mean something as differences between
#' models fitted to the *same* data; a single AIC has no scale.
#'

#' ### Example 1: AIC by hand for two models
#'
#' **Goal.** Compute the AIC of the straight line (degree 1) and of the cubic
#' (degree 3) from their residual sums of squares, and their Akaike weights
#' when only these two are compared.

#+ example_1
aic_line <- -2 * gaussian_loglik(fits[[1]]$rss, 60) + 2 * 3
aic_cubic <- -2 * gaussian_loglik(fits[[3]]$rss, 60) + 2 * 5
cat(sprintf("AIC: line %.1f, cubic %.1f;  weights %s\n", aic_line, aic_cubic,
            paste(round(akaike_weights(c(aic_line, aic_cubic)), 4), collapse = " ")))

#' **What you see.** The cubic's AIC is far lower, and it takes nearly all
#' the weight. The line has 3 parameters (intercept, slope, noise variance),
#' the cubic 5.
#'
#' **Why.** An AIC difference of more than about 10 means the worse model has
#' essentially no support ($e^{-10/2} \approx 0.007$ relative to the best).
#'

#' ## 3. Which tool for which question
#'
#' | Question | Tool |
#' |---|---|
#' | Is this one pre-planned term needed? The small model is nested in the big one. | Likelihood-ratio or F test (Modules 11, 13) |
#' | Which of several models will predict best? | AIC, or cross-validation if you can afford it |
#' | Which small model is the true one (if one is)? | BIC |
#' | How well does the chosen model do on new data? | Cross-validation or a held-out set (Module 31), never the same data used to choose |
#'
#' Two warnings. A [p-value](../../../docs/terms/p-value.md) from a model chosen by AIC or by stepwise selection
#' is too small, because the same data chose the model and then tested it
#' (selective inference, Topic 8; Heinze et al. 2018). And the AIC formula
#' assumes the model was fitted by [maximum likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) to the same
#' observations: you cannot compare the AIC of a model for $y$ with one for
#' $\log y$.
#'

#' ## 4. Ordered outcomes: the proportional-odds model
#'
#' Two hundred patients, a lipid marker, and a plaque grade: 0 none, 1 thin, 2
#' moderate, 3 thick. Picture a hidden continuous "plaque burden" that grows
#' with the marker; the grade records which of four ranges it fell in. The
#' **proportional-odds model** (McCullagh 1980) describes the chance of being
#' at or below each grade (eq. (48.4)):
#'
#' $$\log\frac{P(Y \le j \mid x)}{P(Y > j \mid x)} = \theta_j - x\beta, \qquad j = 0, 1, \dots, K - 2$$
#'
#' where $Y$ is the grade, $K$ the number of grades, $\theta_0 < \theta_1 <
#' \dots$ the **thresholds** (the cut points of the hidden scale, on the
#' log-odds scale) and $\beta$ the effect of $x$. One $\beta$ serves every
#' cut point: that is the "proportional odds" assumption. $e^\beta$ is the
#' [odds ratio](../../../docs/terms/logistic-regression-and-odds-ratio.md) of being in a *higher* grade rather than a lower one, for
#' each unit of $x$, whichever cut point you use.
#'
#' The probability of grade $j$ is the difference of two neighbouring
#' cumulative probabilities. We maximise the log-likelihood with
#' `stats::optim`. To keep the thresholds in order, the optimiser works with
#' the first threshold and the logs of the gaps between them. The standard
#' errors come from the curvature of the log-likelihood at its maximum (the
#' Fisher information of Module 04), which we compute by small finite
#' differences.

#+ ordinal_functions
# Saved in the course library as biostat/models.R
# Matrix of second derivatives of `f` at `point`, by central differences.
numerical_hessian <- function(f, point, step = 1e-4) {
  k <- length(point)
  hessian <- matrix(0, k, k)
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      shift_i <- replace(numeric(k), i, step)
      shift_j <- replace(numeric(k), j, step)
      hessian[i, j] <- (f(point + shift_i + shift_j) - f(point + shift_i - shift_j) -
                          f(point - shift_i + shift_j) + f(point - shift_i - shift_j)) / (4 * step^2)
    }
  }
  hessian
}

# Proportional-odds (ordinal logistic) model, eq. (48.4), by maximum likelihood.
#   X         n x p matrix of predictors, without an intercept column
#   y         the outcome coded 0, 1, ..., n_levels - 1
# Returns a list: thresholds, beta, se (of beta), loglik and
# probabilities(X_new), the probability of each level for new rows.
proportional_odds <- function(X, y, n_levels) {
  X <- as.matrix(X)
  n_cuts <- n_levels - 1
  level_probabilities <- function(thresholds, beta, X_rows) {
    eta <- as.vector(X_rows %*% beta)
    cumulative <- stats::plogis(outer(-eta, thresholds, "+"))          # P(Y <= j)
    t(apply(cbind(0, cumulative, 1), 1, diff))
  }
  negative_loglik <- function(thresholds, beta) {
    probabilities <- level_probabilities(thresholds, beta, X)[cbind(seq_along(y), y + 1)]
    -sum(log(pmax(probabilities, 1e-300)))
  }
  unpack <- function(free) {                    # first threshold, then log gaps, then beta
    list(thresholds = cumsum(c(free[1], exp(free[seq_len(n_cuts - 1) + 1]))), beta = free[-seq_len(n_cuts)])
  }
  shares <- cumsum(tabulate(y + 1, n_levels))[seq_len(n_cuts)] / length(y)
  start_thresholds <- stats::qlogis(shares)
  start <- c(start_thresholds[1], log(diff(start_thresholds)), numeric(ncol(X)))
  fit <- stats::optim(start, function(free) do.call(negative_loglik, unpack(free)), method = "BFGS",
                      control = list(reltol = 1e-12, maxit = 1000))
  best <- unpack(fit$par)
  natural <- c(best$thresholds, best$beta)
  hessian <- numerical_hessian(function(v) negative_loglik(v[seq_len(n_cuts)], v[-seq_len(n_cuts)]), natural)
  se <- sqrt(diag(solve(hessian)))
  list(thresholds = best$thresholds, beta = best$beta, se = se[-seq_len(n_cuts)], loglik = -fit$value,
       probabilities = function(X_new) level_probabilities(best$thresholds, best$beta, as.matrix(X_new)))
}

#' A few new pieces. `stats::plogis` is the logistic function
#' $1/(1 + e^{-z})$ and `stats::qlogis` its inverse. `outer(-eta, thresholds,
#' "+")` makes the table of $\theta_j - x_i\beta$ for every patient and cut
#' point. `apply(..., 1, diff)` takes differences along each row, turning
#' cumulative probabilities into the probability of each level (and `t()`
#' turns the result back so patients are rows). Indexing a matrix with a
#' two-column matrix, `m[cbind(rows, columns)]`, picks one entry per
#' patient: the probability of the grade they actually have.
#' `stats::optim(start, f, method = "BFGS")` searches for the parameters that
#' make `f` smallest.

#+ fig_ordinal
grades <- c("none", "thin", "moderate", "thick")
marker <- stats::rnorm(200)
burden <- 1.2 * marker + stats::rlogis(200)              # the hidden scale
grade <- findInterval(burden, c(-1, 0.5, 2))             # four ordered grades: 0, 1, 2, 3
ordinal <- proportional_odds(cbind(marker = marker), grade, 4)
reference <- MASS::polr(factor(grade) ~ marker, Hess = TRUE)
cat("grade counts:", paste(grades, tabulate(grade + 1, 4), sep = " ", collapse = ", "), "\n")
cat(sprintf("beta = %.3f (SE %.3f);  MASS::polr %.3f (SE %.3f)\n", ordinal$beta, ordinal$se,
            stats::coef(reference)[["marker"]], sqrt(diag(stats::vcov(reference)))[["marker"]]))
cat("thresholds:", round(ordinal$thresholds, 3), " (true -1.0, 0.5, 2.0)\n")
odds_ratio <- estimation$new_interval(exp(ordinal$beta), exp(ordinal$beta - 1.96 * ordinal$se),
                                      exp(ordinal$beta + 1.96 * ordinal$se))
cat("odds ratio of a higher grade, per unit of marker:", estimation$interval_text(odds_ratio), "\n")

course$show_plot("ordinal", function() {
  graphics::par(mfrow = c(1, 2))
  grid <- seq(-3, 3, length.out = 200)
  shares <- ordinal$probabilities(cbind(grid))
  cumulative <- t(apply(shares, 1, cumsum))
  colours <- c(plots$PALETTE[["light"]], plots$PALETTE[["blue"]], plots$PALETTE[["orange"]], plots$PALETTE[["red"]])
  graphics::plot(NA, xlim = range(grid), ylim = c(0, 1), xlab = "lipid marker",
                 ylab = "probability of each grade", main = "Fitted grade probabilities")
  lower <- rep(0, length(grid))
  for (level in 1:4) {
    graphics::polygon(c(grid, rev(grid)), c(cumulative[, level], rev(lower)), col = colours[level], border = NA)
    lower <- cumulative[, level]
  }
  graphics::legend("left", bty = "n", cex = 0.8, fill = colours, legend = grades)
  graphics::plot(marker, grade + stats::runif(200, -0.15, 0.15), pch = 19, cex = 0.5,
                 col = plots$PALETTE[["grey"]], yaxt = "n", xlab = "lipid marker", ylab = "",
                 main = "The data: 200 patients by grade")
  graphics::axis(2, at = 0:3, labels = grades, las = 1)
}, width = 11, height = 4)

#' `findInterval(x, cuts)` gives each value the number of cut points below
#' it, so the grades come out as 0 to 3. Each coloured band is drawn with
#' `graphics::polygon` between two running totals of the probabilities.
#' **What you see.** Our fit matches `MASS::polr`, and the thresholds sit
#' near the cut points used to make the grades. One number summarises the
#' marker: each unit multiplies the odds of being in a higher grade by about
#' $e^{\beta}$. The left panel shows what that means: as the marker rises,
#' "none" gives way to "thin", then "moderate", then "thick".
#'

#' ### Example 2: What the odds ratio means for one patient
#'
#' **Goal.** Use the fitted ordinal model to compare a patient with marker 0
#' and one with marker 1: the probability of each grade, and the odds of
#' being above "thin".

#+ example_2
two_patients <- ordinal$probabilities(cbind(c(0, 1)))
dimnames(two_patients) <- list(c("marker 0", "marker 1"), grades)
print(round(two_patients, 3))
odds_above_thin <- rowSums(two_patients[, 3:4]) / rowSums(two_patients[, 1:2])
cat(sprintf("odds of a grade above thin: %.3f and %.3f; ratio %.3f = exp(beta) = %.3f\n",
            odds_above_thin[1], odds_above_thin[2], odds_above_thin[2] / odds_above_thin[1], exp(ordinal$beta)))

#' **What you see.** The ratio of the two odds equals $e^\beta$ exactly.
#'
#' **Why.** Under the model, $\log$ odds of $Y > j$ is $x\beta - \theta_j$, so
#' one unit of $x$ adds $\beta$ to it at every cut point: that is the
#' "proportional odds".
#'

#' ## 5. Checking the proportional-odds assumption
#'
#' The model assumes the same $\beta$ at every cut point. To check, fit an
#' ordinary logistic regression (Module 13) for each cut on its own: "grade
#' above none", "above thin", "above moderate" (Brant 1990 turns this
#' comparison into a test) (eq. (48.5)):
#'
#' $$\log\frac{P(Y > j \mid x)}{P(Y \le j \mid x)} = \alpha_j + x\beta_j, \qquad j = 0, 1, \dots, K - 2$$
#'
#' where $\alpha_j$ and $\beta_j$ are that cut's own intercept and slope. If
#' the slopes $\beta_j$ agree within their uncertainty, one common $\beta$ is
#' fine. If they differ a lot, the marker acts differently at different
#' grades, and a model with separate slopes (or a [multinomial](../../../docs/terms/multinomial-distribution.md) model) is
#' needed.

#+ fig_proportional_odds_check
X_marker <- cbind(intercept = 1, marker = marker)
cut_labels <- c("above none", "above thin", "above moderate")
cut_slopes <- lapply(0:2, function(j) {
  cut_fit <- models$generalized_linear_model(X_marker, as.numeric(grade > j), family = "binomial")
  estimation$new_interval(cut_fit$coef[2], cut_fit$coef[2] - 1.96 * cut_fit$se[2], cut_fit$coef[2] + 1.96 * cut_fit$se[2])
})
for (j in 1:3) cat(sprintf("%15s: slope %s\n", cut_labels[j], estimation$interval_text(cut_slopes[[j]])))

course$show_plot("proportional_odds_check", function() {
  graphics::par(mar = c(4.5, 9, 3, 1))
  plots$interval_plot(cut_slopes, labels = cut_labels, cols = rep(plots$PALETTE[["blue"]], 3),
                      xlab = "slope of the marker (log-odds)", main = "One slope per cut point, with 95% intervals")
  graphics::abline(v = ordinal$beta, col = plots$PALETTE[["red"]], lty = 2)
}, width = 7, height = 3)

#' **What you see.** The three slopes scatter around the common slope
#' (dashed line), and their intervals overlap. The data were made with one
#' common slope, so this scatter is what sampling noise alone looks like
#' with 200 patients. With real data, the warning sign is a steady trend in
#' the slopes that is large compared with these intervals.
#'

#' ## What to take away
#'
#' 1. More terms always fit the data in hand better; judge a model on new
#'    data or with a score that charges for complexity.
#' 2. AIC $= -2\hat\ell + 2k$ aims at prediction (use AIC$_c$ in small
#'    samples); BIC $= -2\hat\ell + k\log n$ picks smaller models; compare
#'    them only across models for the same data.
#' 3. Use a likelihood-ratio test for a planned question, cross-validation to
#'    check predictions, and never test a model on the data that chose it.
#' 4. For ordered categories use the proportional-odds model: one odds ratio
#'    for "a higher category", and thresholds for the cut points.
#' 5. Check the assumption by fitting one logistic regression per cut point.
#'
#' ## Sources
#'
#' - Akaike H (1974). A new look at the statistical model identification. *IEEE Transactions on Automatic Control* 19(6):716-723. [doi](https://doi.org/10.1109/TAC.1974.1100705)
#' - Brant R (1990). Assessing proportionality in the proportional odds model for ordinal logistic regression. *Biometrics* 46(4):1171-1178. [doi](https://doi.org/10.2307/2532457)
#' - Burnham KP, Anderson DR (2004). Multimodel inference: understanding AIC and BIC in model selection. *Sociological Methods and Research* 33(2):261-304. [doi](https://doi.org/10.1177/0049124104268644)
#' - Heinze G, Wallisch C, Dunkler D (2018). Variable selection - a review and recommendations for the practicing statistician. *Biometrical Journal* 60(3):431-449. [doi](https://doi.org/10.1002/bimj.201700067)
#' - Hurvich CM, Tsai CL (1989). Regression and time series model selection in small samples. *Biometrika* 76(2):297-307. [doi](https://doi.org/10.1093/biomet/76.2.297)
#' - McCullagh P (1980). Regression models for ordinal data. *Journal of the Royal Statistical Society B* 42(2):109-127. [doi](https://doi.org/10.1111/j.2517-6161.1980.tb01109.x)
#' - Schwarz G (1978). Estimating the dimension of a model. *Annals of Statistics* 6(2):461-464. [doi](https://doi.org/10.1214/aos/1176344136)
#' - Stone M (1977). An asymptotic equivalence of choice of model by cross-validation and Akaike's criterion. *Journal of the Royal Statistical Society B* 39(1):44-47. [doi](https://doi.org/10.1111/j.2517-6161.1977.tb01603.x)
#' - Vrieze SI (2012). Model selection and psychological theory: a discussion of the differences between the Akaike information criterion (AIC) and the Bayesian information criterion (BIC). *Psychological Methods* 17(2):228-243. [doi](https://doi.org/10.1037/a0027127)
#'
#' **Next:** [Module 14 Mixed, multilevel, and repeated-measures models](14_mixed_models.nb.html).
