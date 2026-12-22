#' ---
#' title: "Module 15 - Missing data, censoring, and detection limits"
#' output: html_notebook
#' ---
#'

#' # Module 15: Missing data, censoring, and detection limits
#'
#' **Curriculum link:** Topic 15, equations (15.1)-(15.9)
#' ([Topic 15](../../../docs/topics/topic-15-missing-data-censoring-and-measurement-limits.md))
#' **Assumes:** `11`, `13`.
#' **Reading order:** step 27 of 72, about 135 minutes.
#'
#' **Next:** [Module 16 Matrix algebra](16_matrix_algebra.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 11 fitted a line, Module 13 modelled counts and
#' yes/no outcomes, and Module 14 allowed for donors. All three took a complete
#' table for granted: every row had every value.
#'
#' Real tables have holes. A patient missed a visit. A protein was too faint to
#' detect. A tube broke. Most software drops the rows with holes without a
#' word. Sometimes that is harmless and sometimes it gives a wrong answer with
#' a small standard error. Which of the two happens depends on one question:
#' **why is the value missing?** This module starts with that question and then
#' builds the repair that fits each answer.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | three reasons for missing values: MCAR, MAR, MNAR, eqs. (15.1)-(15.3) | a TRUE/FALSE vector marks the gaps |
#' | why filling each gap once is not enough | |
#' | multiple imputation and Rubin's rules, eqs. (15.4)-(15.7) | two functions built by hand |
#' | why the outcome belongs in the imputation | |
#' | detection limits are [censoring](../../../docs/terms/censoring.md), eq. (15.8) | maximising a [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) with `stats::optim` |
#' | inverse-probability weighting, eq. (15.9) | weighted means |
#' | what to do when the reason is the value itself | a sensitivity analysis |
#'

#' ## 0. Setup
#'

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

course$setup("15_missing_data_and_censoring")
set.seed(15)

#' ## 1. Why is the value missing?
#'
#' Take 5,000 patients. We know everybody's age. A blood marker $y$ rises with
#' age, and 40% of its values are missing. There are three kinds of reason:
#'
#' - **Missing completely at random (MCAR).** The tube broke. The gaps have
#'   nothing to do with the patient (eq. (15.1)).
#' - **Missing at random (MAR).** Older patients skip the blood test more often.
#'   The gaps depend on something we *did* record, the age (eq. (15.2)).
#' - **Missing not at random (MNAR).** The machine cannot see low values. The
#'   gaps depend on the value that is missing (eq. (15.3)).
#'
#' With $M_i = 1$ when the marker of patient $i$ is missing and $M_i = 0$ when
#' it is present, the three cases read
#'
#' $$\text{MCAR: } P(M_i = 1) \text{ is constant}, \qquad \text{MAR: } P(M_i = 1) \text{ depends on } \text{age}_i, \qquad \text{MNAR: } P(M_i = 1) \text{ depends on } y_i$$
#'
#' The name "missing at random" is unlucky. It does not mean "by chance". It
#' means that once we take the recorded values into account, chance is all that
#' is left.
#'
#' Because we simulate, we can remove values in all three ways from the same
#' patients and compare with the full data. The analysis is the usual one: use
#' only the patients who have a value (**complete cases**).
#'

#+ three_reasons
n_patients <- 5000
age <- stats::rnorm(n_patients, 50, 10)
marker <- 10 + 0.1 * age + stats::rnorm(n_patients)

missing <- list("MCAR: tubes broke" = stats::runif(n_patients) < 0.4,
                "MAR: older patients skip" = stats::runif(n_patients) < stats::plogis((age - 52.5) / 3),
                "MNAR: low values not seen" = marker < stats::quantile(marker, 0.4))

# Slope of the least-squares line of y on x.
slope_on <- function(x, y) stats::cov(x, y) / stats::var(x)

summary_rows <- rbind("full data" = c(mean(marker), slope_on(age, marker)),
                      t(sapply(missing, function(gone) c(mean(marker[!gone]), slope_on(age[!gone], marker[!gone])))))
colnames(summary_rows) <- c("mean_of_the_marker", "slope_on_age")
course$show_table(summary_rows)

course$show_plot("three_reasons", function() {
  graphics::par(mfrow = c(1, 3))
  for (reason in names(missing)) {
    gone <- missing[[reason]]
    graphics::plot(age, marker, type = "n", xlab = "age", ylab = "blood marker", main = reason)
    graphics::points(age[gone], marker[gone], pch = 19, cex = 0.3, col = plots$PALETTE[["light"]])
    graphics::points(age[!gone], marker[!gone], pch = 19, cex = 0.3,
                     col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.4))
    graphics::abline(h = mean(marker))
    graphics::abline(h = mean(marker[!gone]), col = plots$PALETTE[["red"]], lwd = 2, lty = 2)
    if (reason == names(missing)[1]) {
      graphics::legend("topleft", bty = "n", pch = 19, col = plots$PALETTE[c("light", "blue")],
                       legend = c("missing", "observed"))
    }
  }
}, width = 13, height = 4)

#' `stats::runif(n) < p` is TRUE with probability `p`, which is how we decide
#' which values go missing; `!gone` means "not gone". `stats::plogis` turns the
#' age into a probability between 0 and 1. **What you see.** The black line is
#' the mean of all patients, the red dashed line the mean of the observed ones.
#'
#' - MCAR: the lines agree. We lost data, not accuracy.
#' - MAR: the observed mean is too low, because the missing patients are older.
#'   But the *slope* is right. Within each age the observed patients are a fair
#'   sample.
#' - MNAR: the mean and the slope are both wrong.
#'
#' Can the data tell us which case we have? No. MAR and MNAR differ only in the
#' values we cannot see. Sterne et al. (2009) put it plainly: it is not possible
#' to tell MAR from MNAR using the observed data. You have to argue for it, from
#' how the values were collected.
#'

#' ## 2. Filling each gap once
#'
#' From here to section 4 the reason is MAR: older patients skip the test. We
#' want the mean of the marker for all patients. An obvious idea is to fill each
#' gap with a good guess. Here are three ways to guess:
#'
#' 1. the mean of the observed values;
#' 2. the value on the regression line for that patient's age;
#' 3. the value on the line plus random noise of the right size.
#'

#+ single_filling
gone <- missing[["MAR: older patients skip"]]
observed_line <- stats::lm(y ~ x, data.frame(x = age[!gone], y = marker[!gone]))
on_the_line <- stats::coef(observed_line)[[1]] + stats::coef(observed_line)[[2]] * age[gone]
residual_sd <- stats::sigma(observed_line)

fillings <- list("mean of the observed" = rep(mean(marker[!gone]), sum(gone)),
                 "regression line" = on_the_line,
                 "line plus noise" = on_the_line + stats::rnorm(sum(gone), 0, residual_sd))
fill_with <- function(values) {
  filled <- marker
  filled[gone] <- values
  filled
}
describe <- function(y) c(mean = mean(y), SD = stats::sd(y), slope_on_age = slope_on(age, y),
                          correlation_with_age = stats::cor(age, y))

course$show_plot("single_filling", function() {
  graphics::par(mfrow = c(1, 3))
  for (name in names(fillings)) {
    graphics::plot(age[!gone], marker[!gone], pch = 19, cex = 0.3, xlim = range(age), ylim = range(marker),
                   col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.3), xlab = "age", ylab = "blood marker", main = name)
    graphics::points(age[gone], fillings[[name]], pch = 19, cex = 0.3,
                     col = grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.5))
    if (name == names(fillings)[1]) {
      graphics::legend("topleft", bty = "n", pch = 19, col = plots$PALETTE[c("blue", "orange")],
                       legend = c("observed", "filled in"))
    }
  }
}, width = 13, height = 4)
course$show_table(rbind("full data" = describe(marker), t(sapply(fillings, function(v) describe(fill_with(v))))))

#' **What you see.**
#'
#' - Filling with the mean puts a flat stripe through the picture. The mean is
#'   still wrong, the spread is too small and the slope is damaged. It is the
#'   worst choice, and also a common one.
#' - The regression line repairs the mean and the slope. But the filled values
#'   have no scatter, so the [correlation](../../../docs/terms/correlation.md) with age looks stronger than it is.
#' - Line plus noise looks like the real data, and all four numbers are right.
#'
#' So is the third way the answer? Not yet. A computer that receives the filled
#' table does not know that 40% of it is guesswork. It will report a standard
#' error for 5,000 measured patients. Sterne et al. (2009) list this as the
#' usual fault of filling in once: standard errors that are too small, because
#' nobody accounts for our uncertainty about the missing values.
#'

#' ## 3. Multiple imputation: fill in several times
#'
#' The repair is simple to say. Fill the gaps $M$ times, each time with new
#' random draws. Analyse each of the $M$ tables in the usual way. If the answers
#' differ a lot, the missing values matter a lot. Then combine.
#'
#' **Step 1, the draws.** We draw from the regression line plus noise, as
#' above. But the line itself is an estimate, so we also draw a new line each
#' time, from the range of lines that fit the observed data. Skipping this would
#' again understate the uncertainty. With $\hat{\boldsymbol\beta}$, $\mathbf X$
#' and $\hat\sigma^2$ from the observed rows (Module 11), one draw is
#'
#' $$\sigma_*^2 = \frac{(n_{\text{obs}} - p)\,\hat\sigma^2}{\chi^2_{n_{\text{obs}} - p}}, \qquad \boldsymbol\beta_* \sim \mathcal N\!\big(\hat{\boldsymbol\beta},\ \sigma_*^2(\mathbf X^\top\mathbf X)^{-1}\big), \qquad y_i^* = \mathbf x_i^\top\boldsymbol\beta_* + \mathcal N(0, \sigma_*^2)$$
#'
#' where $n_{\text{obs}}$ is the number of observed rows, $p$ the number of
#' coefficients and $\chi^2_{n_{\text{obs}} - p}$ a random draw from the
#' [chi-square distribution](../../../docs/terms/chi-square-distribution.md) with that many [degrees of freedom](../../../docs/terms/degrees-of-freedom.md).
#'
#' **Step 2, Rubin's rules** (eqs. (15.4)-(15.7)). Table $m$ gives an estimate
#' $\hat Q_m$ and its squared standard error $U_m$. Combine them:
#'
#' $$\bar Q = \frac1M\sum_m \hat Q_m, \qquad \bar U = \frac1M\sum_m U_m, \qquad B = \frac{1}{M-1}\sum_m(\hat Q_m - \bar Q)^2, \qquad T = \bar U + \Big(1 + \frac1M\Big)B$$
#'
#' where $\bar Q$ is the final estimate, $\bar U$ the usual uncertainty, $B$ the
#' spread between the tables (the price of the gaps) and $T$ the total
#' [variance](../../../docs/terms/variance.md), so the [standard error](../../../docs/terms/standard-error.md) is $\sqrt T$. The interval uses a
#' [$t$ distribution](../../../docs/terms/t-distribution.md) with
#' $\nu = (M-1)\big(1 + \bar U/((1 + 1/M)B)\big)^2$ degrees of freedom. The share
#' $(1 + 1/M)B/T$ is the **fraction of missing information**.
#'

#+ imputation_functions
# Saved in the course library as biostat/estimation.R
# One random completion of y (eq. (15.4) needs several).
#   X        design matrix, complete, with an intercept column
#   y        the values; entries where `missing` is TRUE are ignored
#   missing  TRUE where y has to be filled in
# A new regression line and a new noise SD are drawn each time, so repeated
# calls show the full uncertainty about the missing values.
impute_by_regression <- function(X, y, missing) {
  X_observed <- X[!missing, , drop = FALSE]
  y_observed <- y[!missing]
  df <- nrow(X_observed) - ncol(X_observed)
  inverse <- solve(crossprod(X_observed))
  coef <- inverse %*% crossprod(X_observed, y_observed)
  rss <- sum((y_observed - X_observed %*% coef)^2)
  sigma <- sqrt(rss / stats::rchisq(1, df))
  drawn_coef <- coef + sigma * t(chol(inverse)) %*% stats::rnorm(ncol(X))
  y[missing] <- X[missing, , drop = FALSE] %*% drawn_coef + stats::rnorm(sum(missing), 0, sigma)
  y
}

# Rubin's rules (eqs. (15.4)-(15.7)) for the results of M imputed tables.
# Returns a list: interval (the pooled interval), within (U bar), between (B),
# total (T), df (nu) and missing_information.
pool_imputations <- function(estimates, squared_ses, level = 0.95) {
  M <- length(estimates)
  within <- mean(squared_ses)
  between <- stats::var(estimates)
  extra <- (1 + 1 / M) * between
  total <- within + extra
  df <- (M - 1) * (1 + within / extra)^2
  half <- stats::qt(1 - (1 - level) / 2, df) * sqrt(total)
  centre <- mean(estimates)
  list(interval = new_interval(centre, centre - half, centre + half, level),
       within = within, between = between, total = total, df = df, missing_information = extra / total)
}

#' We fill the 5,000 patients 20 times and pool the 20 means.
#'

#+ imputations
X_age <- cbind(1, age)
completed_tables <- replicate(20, estimation$impute_by_regression(X_age, marker, gone))    # one column per table
completed_means <- colMeans(completed_tables)
completed_variances <- apply(completed_tables, 2, stats::var) / n_patients
pooled <- estimation$pool_imputations(completed_means, completed_variances)

standard_error <- function(y) stats::sd(y) / sqrt(length(y))
line_filled <- fill_with(fillings[["regression line"]])
course$show_table(data.frame(
  mean_of_the_marker = c(mean(marker), mean(marker[!gone]), mean(line_filled), pooled$interval$estimate),
  standard_error = c(standard_error(marker), standard_error(marker[!gone]), standard_error(line_filled), sqrt(pooled$total)),
  row.names = c("full data", "complete cases", "filled once (line)", "20 imputations, pooled")), digits = 4)
cat(sprintf("fraction of missing information: %.2f\n", pooled$missing_information))

course$show_plot("imputations", function() {
  graphics::plot(completed_means, stats::runif(20, -0.12, 0.12), pch = 19, col = plots$PALETTE[["blue"]], yaxt = "n", ylab = "",
                 ylim = c(-0.5, 0.9), xlim = range(completed_means, marker[!gone] |> mean(), pooled$interval$low, pooled$interval$high),
                 xlab = "mean of the marker", main = "The spread of the dots is the price of the gaps")
  graphics::segments(pooled$interval$low, -0.3, pooled$interval$high, -0.3, lwd = 4, col = plots$PALETTE[["blue"]])
  graphics::abline(v = mean(marker[!gone]), col = plots$PALETTE[["red"]], lty = 2, lwd = 2)
  graphics::abline(v = mean(marker), lwd = 2)
  graphics::legend("top", bty = "n", cex = 0.75, ncol = 2, pch = c(19, NA, NA, NA), lty = c(NA, 1, 2, 1), lwd = c(NA, 4, 2, 2),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["blue"]], plots$PALETTE[["red"]], "black"),
                   legend = c("20 completed tables", "pooled 95% interval", "complete cases", "full data"))
}, width = 8, height = 3.4)

#' **What you see.** The complete cases are far off. The 20 completed tables all
#' land near the full-data mean, and they differ a little from each other. That
#' difference enters the pooled standard error, which is now *larger* than the
#' one from the full data. It should be: we know less than if we had measured
#' everybody. The table filled once claims a standard error *smaller* than the
#' full data, which cannot be right.
#'
#' One dataset shows the standard errors. To see which intervals keep their
#' promise we repeat the study 1,000 times with 200 patients, and count how
#' often a 95% interval contains the true mean of 15.
#'

#+ coverage
# One small study with MAR gaps. TRUE for each method whose 95% interval contains 15.
interval_covers <- function(n = 200) {
  a <- stats::rnorm(n, 50, 10)
  y <- 10 + 0.1 * a + stats::rnorm(n)
  m <- stats::runif(n) < stats::plogis((a - 52.5) / 3)
  X <- cbind(1, a)
  b <- slope_on(a[!m], y[!m])
  mean_filled <- ifelse(m, mean(y[!m]), y)
  line_filled <- ifelse(m, mean(y[!m]) + b * (a - mean(a[!m])), y)
  completed <- replicate(20, estimation$impute_by_regression(X, y, m))
  pooled <- estimation$pool_imputations(colMeans(completed), apply(completed, 2, stats::var) / n)
  intervals <- list(estimation$t_interval(y), estimation$t_interval(y[!m]), estimation$t_interval(mean_filled),
                    estimation$t_interval(line_filled), pooled$interval)
  vapply(intervals, function(interval) interval$contains(15), logical(1))
}

coverage <- rowMeans(replicate(1000, interval_covers()))
names(coverage) <- c("full data", "complete cases", "filled with the mean", "filled with the line", "multiple imputation")
course$show_table(data.frame(share_of_intervals_that_contain_the_truth = coverage))

course$show_plot("coverage", function() {
  graphics::par(mar = c(5, 10, 4, 1))
  graphics::barplot(rev(coverage), horiz = TRUE, las = 1, xlim = c(0, 1), col = plots$PALETTE[c("green", "orange", "red", "red", "grey")],
                    xlab = "share of 95% intervals that contain the true mean", main = "Only multiple imputation keeps the promise")
  graphics::abline(v = 0.95, lty = 2)
}, width = 8, height = 3.8)

#' **What you see.** Complete cases and filling with the mean almost never
#' contain the truth, although they claim 95%. Filling with the line is centred
#' correctly but its intervals are too short, so it misses too often. Multiple
#' imputation is close to 95%.
#'
#' How many imputations? Sterne et al. (2009) note that five were once thought
#' enough and that at least 20 may be better, because with few imputations the
#' answer changes from one run to the next. White et al. (2011) give practical
#' guidance on the choice.
#'

#' ### Example 1: Rubin's rules by hand
#'
#' **Goal.** Three imputed tables give the estimates 2.0, 2.4 and 2.2, each with
#' a standard error of 0.3. Pool them.
#'

#+ example_1
Q <- c(2.0, 2.4, 2.2)
within <- 0.3^2
between <- stats::var(Q)
total <- within + (1 + 1 / 3) * between
cat(sprintf("estimate %.2f;  within %.3f, between %.3f, total %.3f;  SE %.3f\n", mean(Q), within, between, total, sqrt(total)))
cat("with the library function:", estimation$interval_text(estimation$pool_imputations(Q, c(0.09, 0.09, 0.09))$interval), "\n")

#' **What you see.** The pooled estimate is the average, 2.2. Its standard error
#' is 0.38 instead of 0.30.
#'
#' **Why.** The three tables disagree with a variance of 0.04. Rubin's rules add
#' that disagreement, times $1 + 1/3$, to the usual variance of 0.09.
#'

#' ## 4. Do not leave the outcome out
#'
#' So far the *outcome* had gaps. Often a *predictor* has them. Then there is a
#' trap, and a well-known study fell into it.
#'
#' QRISK is a score for heart disease risk, built on a large database of British
#' family doctors. In the first published version, cholesterol seemed to have
#' nothing to do with heart disease, which surprised everybody. Sterne et al.
#' (2009) tell what had happened. Most cholesterol values were missing (70% for
#' HDL cholesterol). They had been imputed, but the imputation did not use the
#' outcome, heart disease. A second fault, extreme cholesterol ratios, came from
#' dividing imputed values. After the repair the link was there.
#'
#' Why must the outcome be used? A patient who became ill probably had higher
#' cholesterol. If we ignore the illness, we give sick and healthy patients the
#' same guesses. For the 70% with guessed values there is then no link at all,
#' and the average link shrinks.
#'
#' We copy the situation: a risk score that rises by 0.5 for each unit of
#' cholesterol, and 70% of the cholesterol values missing completely at random.
#'

#+ outcome_left_out
n_people <- 2000
cholesterol <- stats::rnorm(n_people)                          # standardised
risk <- 0.5 * cholesterol + stats::rnorm(n_people)
no_cholesterol <- stats::runif(n_people) < 0.7

# Impute cholesterol from the given columns, then pool the slope of risk on cholesterol.
pooled_slope <- function(imputation_columns, n_imputations = 20) {
  fits <- replicate(n_imputations, {
    completed <- estimation$impute_by_regression(imputation_columns, cholesterol, no_cholesterol)
    fit <- models$linear_model(cbind(intercept = 1, cholesterol = completed), risk)
    c(fit$coef[2], fit$se[2]^2)
  })
  estimation$pool_imputations(fits[1, ], fits[2, ])$interval
}

have <- !no_cholesterol
complete_fit <- models$linear_model(cbind(intercept = 1, cholesterol = cholesterol[have]), risk[have])
results <- list("complete cases" = complete_fit$intervals()[[2]],
                "imputed without the outcome" = pooled_slope(matrix(1, n_people, 1)),
                "imputed with the outcome" = pooled_slope(cbind(1, risk)))
for (name in names(results)) cat(sprintf("%28s: slope %s\n", name, estimation$interval_text(results[[name]])))

course$show_plot("outcome_left_out", function() {
  graphics::par(mar = c(5, 13, 4, 1))
  plots$interval_plot(results, labels = names(results), reference = 0.5,
                      main = "Leaving the outcome out hides most of the link", xlab = "slope of risk on cholesterol (true value 0.5)")
}, width = 8.5, height = 3.4)

#' **What you see.** Imputing without the outcome gives a slope of about 0.15,
#' and an interval that is far from the truth. That is the expected damage:
#' only the 30% with real values carry the link, and $0.3 \times 0.5 = 0.15$.
#' Imputing with the outcome recovers 0.5.
#'
#' Is it cheating to use the outcome? No. The imputed value should look like the
#' value that was lost, and the lost value was related to the outcome. The rule
#' from Sterne et al. (2009): put in every variable of your analysis, the outcome
#' included, and every variable that predicts the gaps.
#'
#' The complete cases are also fine here, because these gaps are MCAR. They
#' only waste data.
#'

#' ## 5. Below the detection limit: not missing, but censored
#'
#' An instrument has a lowest amount it can see, the **limit of detection** $L$.
#' A result "below $L$" is not a gap. It tells us that the value lies between
#' zero and $L$. Such a value is called **[censored](../../../docs/terms/censoring.md)**.
#'
#' To use that fact, write down how probable the data are for a given mean $\mu$
#' and [standard deviation](../../../docs/terms/standard-deviation.md) $\sigma$. A detected value contributes the height
#' of the normal curve at that value. An undetected one contributes the area
#' under the curve below $L$, which is the probability of being undetected
#' (eq. (15.8)):
#'
#' $$\text{likelihood}(\mu,\sigma) = \prod_{\text{detected}}\frac{1}{\sigma}\,\phi\!\left(\frac{y_i-\mu}{\sigma}\right)\ \times \prod_{\text{undetected}}\Phi\!\left(\frac{L-\mu}{\sigma}\right)$$
#'
#' where $\phi$ is the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) curve and $\Phi$ the area to its left. We
#' look for the $\mu$ and $\sigma$ that make this product largest.
#'

#+ censored_normal
# Saved in the course library as biostat/estimation.R
# Mean and SD of a normal distribution when values below `limit` are only
# known to be below it (eq. (15.8)), by maximum likelihood.
censored_normal <- function(values, detected, limit) {
  seen <- values[detected]
  n_unseen <- sum(!detected)
  negative_loglik <- function(parameters) {
    mu <- parameters[1]
    sigma <- exp(parameters[2])                          # the log keeps sigma positive
    -(sum(stats::dnorm(seen, mu, sigma, log = TRUE)) + n_unseen * stats::pnorm(limit, mu, sigma, log.p = TRUE))
  }
  result <- stats::optim(c(mean(seen), log(stats::sd(seen))), negative_loglik, method = "BFGS")
  list(mean = result$par[1], sd = exp(result$par[2]))
}

#' We try it on 400 concentrations. On the natural-log scale they are normal with
#' mean 5 and standard deviation 2, and the limit hides the lowest 35%. Two
#' shortcuts are common in practice: drop the undetected values, or replace each
#' by half the limit, $L/2$. On the log scale half the limit is $\log L - \log 2$.
#'

#+ censored_likelihood
log_concentration <- stats::rnorm(400, 5, 2)
log_limit <- stats::quantile(log_concentration, 0.35)[[1]]
detected <- log_concentration > log_limit
half_limit <- ifelse(detected, log_concentration, log_limit - log(2))
fitted <- estimation$censored_normal(log_concentration, detected, log_limit)
course$show_table(data.frame(
  mean = c(mean(log_concentration[detected]), mean(half_limit), fitted$mean, 5),
  SD = c(stats::sd(log_concentration[detected]), stats::sd(half_limit), fitted$sd, 2),
  row.names = c("drop undetected", "replace by L/2", "censored likelihood", "truth")), digits = 2)

course$show_plot("censored_likelihood", function() {
  bars <- graphics::hist(log_concentration[detected], breaks = 25, plot = FALSE)
  bars$density <- bars$density * mean(detected)                # the detected values are 65% of the area
  grid <- seq(-2, 12, length.out = 300)
  curve_height <- stats::dnorm(grid, fitted$mean, fitted$sd)
  graphics::plot(bars, freq = FALSE, xlim = c(-2, 12), ylim = c(0, max(bars$density, curve_height)), border = "white",
                 col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6), xlab = "log concentration", ylab = "density",
                 main = "The fit uses how many values fell below the limit")
  below <- grid < log_limit
  graphics::polygon(c(grid[below], log_limit, -2), c(curve_height[below], 0, 0), border = NA,
                    col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.2))
  graphics::lines(grid, curve_height, lwd = 2, col = plots$PALETTE[["red"]])
  graphics::abline(v = log_limit, lty = 2)
  graphics::legend("topright", bty = "n", cex = 0.75, pch = c(15, NA, 15, NA), lty = c(NA, 1, NA, 2),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]], grDevices::adjustcolor(plots$PALETTE[["red"]], 0.3), "black"),
                   legend = c("detected values", "fitted curve", "35% known only to be here", "limit of detection"))
}, width = 8, height = 4.2)

#' **What you see.** Dropping the undetected values gives a mean that is too high
#' and a spread that is too small. Replacing by $L/2$ helps the mean but the
#' spread is still too small. The censored likelihood comes closest to 5 and 2.
#' It never invents a value; it only uses the count of values in the red area.
#'
#' Is $L/2$ always wrong? No, and that makes it treacherous. We repeat the study
#' 200 times for three true spreads, always with 35% undetected.
#'

#+ half_limit
# Estimated SD divided by the true SD: with L/2, and with the censored likelihood.
sd_ratios <- function(true_sd) {
  y <- stats::rnorm(400, 5, true_sd)
  limit <- stats::quantile(y, 0.35)[[1]]
  seen <- y > limit
  replaced <- ifelse(seen, y, limit - log(2))
  c("replace by L/2" = stats::sd(replaced), "censored likelihood" = estimation$censored_normal(y, seen, limit)$sd) / true_sd
}

true_sds <- c(0.5, 1, 2)
ratios <- t(sapply(true_sds, function(s) rowMeans(replicate(200, sd_ratios(s)))))
rownames(ratios) <- paste("true SD", true_sds)
course$show_table(ratios, digits = 2)

course$show_plot("half_limit", function() {
  graphics::plot(1:3, ratios[, 1], type = "o", pch = 19, col = plots$PALETTE[["red"]], ylim = range(ratios, 1), xaxt = "n", xlab = "",
                 ylab = "estimated SD / true SD", main = "Half the limit is right only by luck")
  graphics::lines(1:3, ratios[, 2], type = "o", pch = 19, col = plots$PALETTE[["blue"]])
  graphics::axis(1, at = 1:3, labels = rownames(ratios))
  graphics::abline(h = 1, lty = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, pch = 19, lty = 1, col = plots$PALETTE[c("red", "blue")], legend = colnames(ratios))
}, width = 6.5, height = 3.8)

#' **What you see.** The censored likelihood is right every time (ratio 1). Half
#' the limit makes the spread about 24% too large when the true value is 0.5,
#' about right at 1, and about 18% too small at 2. You do not know the true
#' spread, so you cannot know which case you are in. Lubin et al. (2004) came to
#' the same advice by simulation: substitution can be [biased](../../../docs/terms/bias.md) unless only 5-10% of
#' the values are below the limit.
#'

#' ### Example 2: One undetected value, by hand
#'
#' **Goal.** The limit is 3. Under a normal curve with mean 5 and standard
#' deviation 2, how probable is an undetected value? And with mean 4?
#'

#+ example_2
for (mean_value in c(5, 4)) {
  cat(sprintf("mean %d: P(value < 3) = %.3f\n", mean_value, stats::pnorm((3 - mean_value) / 2)))
}

#' **What you see.** 0.159 with mean 5, and 0.309 with mean 4.
#'
#' **Why.** Each undetected value makes the lower mean about twice as believable
#' as the higher one. That is how the censored values pull the estimate down
#' without anybody inventing a number for them.
#'

#' ## 6. Weighting: let the observed speak for the missing
#'
#' Back to the older patients who skip the blood test. There is a repair that
#' fills in nothing. If a patient of age 60 had only a 1 in 4 chance of being
#' measured, then each measured patient of that age stands for four: themselves
#' and three who are missing. So give them the weight 4, one divided by the
#' chance of being observed (eq. (15.9)):
#'
#' $$\hat\theta_{\text{IPW}} = \frac{\sum_{i\ \text{observed}} y_i/\hat\pi_i}{\sum_{i\ \text{observed}} 1/\hat\pi_i}$$
#'
#' where $\hat\pi_i$ is the estimated chance that patient $i$ is observed. We
#' estimate it with the [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) of Module 13, observed or not
#' against age. This is **inverse-probability weighting**.
#'

#+ weighting
observed <- !gone
chance_model <- models$generalized_linear_model(cbind(intercept = 1, age = (age - 50) / 10), as.numeric(observed), family = "binomial")
chance <- stats::plogis(chance_model$coef[1] + chance_model$coef[2] * (age - 50) / 10)
weights <- 1 / chance[observed]
weighted_mean <- sum(weights * marker[observed]) / sum(weights)
cat(sprintf("complete cases %.2f;  weighted %.2f;  full data %.2f\n", mean(marker[observed]), weighted_mean, mean(marker)))
top <- sort(weights, decreasing = TRUE)[seq_len(ceiling(length(weights) / 100))]
cat(sprintf("largest weight %.0f; the 1%% largest weights hold %.0f%% of the total\n", max(weights), 100 * sum(top) / sum(weights)))

course$show_plot("weighting", function() {
  graphics::plot(age[gone], marker[gone], cex = 0.5, col = plots$PALETTE[["light"]], xlim = range(age), ylim = range(marker),
                 xlab = "age", ylab = "blood marker", main = "The few older patients we did measure stand in for the rest")
  graphics::points(age[observed], marker[observed], pch = 19, cex = pmin(0.35 * sqrt(weights), 3),
                   col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.4))
  graphics::legend("topleft", bty = "n", cex = 0.8, pch = c(1, 19), col = plots$PALETTE[c("light", "blue")],
                   legend = c("missing", "observed (size: weight)"))
}, width = 8, height = 4.4)

#' **What you see.** The dots grow with age. The weighted mean is close to the
#' full data. The price is visible too: a handful of older patients carry much
#' of the weight, so the answer depends on them. Seaman and White (2013) review
#' how to check the weights and how to limit the largest ones.
#'
#' Weighting and imputation solve the same MAR problem from two sides. Imputation
#' needs a model for the *marker*. Weighting needs a model for the *gaps*. Case
#' study C4 uses the same weights to compare treatments.
#'

#' ## 7. When the reason is the value itself
#'
#' Everything so far, except the detection limit, assumed MAR. What if patients
#' drop out *because they feel worse*? Then the values we lost are lower than
#' age and treatment predict, and no method can see it in the data.
#'
#' What we can do is ask **how wrong MAR would have to be to change our
#' conclusion**. This is a **sensitivity analysis**, and Sterne et al.
#' (2009) recommend it.
#'
#' Take a trial with 150 patients per arm. The treatment raises the score by 0.5,
#' with a standard deviation of 1. In the treated arm 30% drop out, in the
#' control arm 10%. First we impute under MAR, within each arm. Then we make the
#' imputed values of the treated arm worse, by a shift $\delta$ (delta), and
#' raise $\delta$ step by step.
#'

#+ sensitivity
n_arm <- 150
treated <- rep(c(0, 1), each = n_arm)
score <- 0.5 * treated + stats::rnorm(2 * n_arm)
dropped <- stats::runif(2 * n_arm) < ifelse(treated == 1, 0.30, 0.10)
X_trial <- cbind(intercept = 1, treated = treated)

shifts <- seq(0, 2, 0.25)
completed_scores <- replicate(50, estimation$impute_by_regression(X_trial, score, dropped))
effects <- lapply(shifts, function(shift) {
  fits <- apply(completed_scores, 2, function(completed) {
    worse <- completed - shift * (dropped & treated == 1)
    fit <- models$linear_model(X_trial, worse)
    c(fit$coef[2], fit$se[2]^2)
  })
  estimation$pool_imputations(fits[1, ], fits[2, ])$interval
})
lows <- vapply(effects, function(e) e$low, numeric(1))
highs <- vapply(effects, function(e) e$high, numeric(1))
centres <- vapply(effects, function(e) e$estimate, numeric(1))
cat("assuming MAR: effect", estimation$interval_text(effects[[1]]), "\n")
cat(if (any(lows <= 0)) sprintf("the interval first includes 0 at a shift of %.2f\n", shifts[which(lows <= 0)[1]])
    else "the interval never includes 0\n")

course$show_plot("sensitivity", function() {
  colours <- ifelse(lows > 0, plots$PALETTE[["blue"]], plots$PALETTE[["red"]])
  graphics::plot(shifts, centres, pch = 19, col = colours, ylim = range(lows, highs, 0),
                 xlab = "how much worse the treated drop-outs did than MAR assumes (delta, in SDs)",
                 ylab = "treatment effect, 95% interval", main = "How wrong can the assumption be before the conclusion changes?")
  graphics::segments(shifts, lows, shifts, highs, col = colours, lwd = 2)
  graphics::abline(h = 0, lty = 2)
}, width = 7.5, height = 4.2)

#' **What you see.** At $\delta = 0$ the treatment works. As the drop-outs are
#' made worse, the effect shrinks, and at some point (red) the interval includes
#' 0. This is the **tipping point**.
#'
#' The figure does not say which $\delta$ is true. It turns a hidden assumption
#' into a question that a doctor can answer: could treated patients who dropped
#' out really have done that much worse than those who stayed? If that is not
#' believable, the conclusion stands. If it is, say so in the paper.
#'

#' ## 8. Which repair for which gap?
#'
#' | Why is it missing? | Use |
#' |---|---|
#' | Bad luck (MCAR) | complete cases are fair, imputation wastes less data |
#' | Something you recorded (MAR), gaps in the outcome only | a regression that includes that variable, on complete cases |
#' | Something you recorded (MAR), gaps in several variables | multiple imputation with the outcome in the model, or weighting |
#' | Below a detection limit | the censored likelihood |
#' | The value itself (MNAR) | multiple imputation plus a sensitivity analysis |
#'
#' Whatever you use, report how many values were missing, in which groups, and
#' why you believe your assumption. In a survey of 59 medical papers that used
#' multiple imputation, Sterne et al. (2009) found that 56 did not discuss whether
#' MAR was plausible.
#'

#' ## What to take away
#'
#' 1. Ask *why* the value is missing before you choose a method. The data cannot
#'    tell MAR from MNAR.
#' 2. Dropping incomplete rows is fair under MCAR. Under MAR it is fair for a
#'    regression that includes the cause of the gaps, not for a simple mean.
#' 3. Never fill gaps with the mean. Filling once, even well, gives standard
#'    errors that are too small.
#' 4. Multiple imputation fills several times and adds the disagreement to the
#'    variance.
#' 5. The imputation must use the outcome.
#' 6. A value below the detection limit is censored. Use the censored likelihood,
#'    not half the limit.
#' 7. When MNAR is possible, show how large the departure must be to change your
#'    conclusion.
#'
#' ## Sources
#'
#' - Lubin JH, et al. (2004). Epidemiologic evaluation of measurement data in the presence of detection limits. *Environmental Health Perspectives* 112(17):1691-1696. [doi](https://doi.org/10.1289/ehp.7199)
#' - Seaman SR, White IR (2013). Review of inverse probability weighting for dealing with missing data. *Statistical Methods in Medical Research* 22(3):278-295. [doi](https://doi.org/10.1177/0962280210395740)
#' - Sterne JAC, et al. (2009). Multiple imputation for missing data in epidemiological and clinical research: potential and pitfalls. *BMJ* 338:b2393. [doi](https://doi.org/10.1136/bmj.b2393)
#' - White IR, Royston P, Wood AM (2011). Multiple imputation using chained equations: issues and guidance for practice. *Statistics in Medicine* 30(4):377-399. [doi](https://doi.org/10.1002/sim.4067)
#'
#' **Next:** [Module 16 Matrix algebra](16_matrix_algebra.nb.html).
#'
