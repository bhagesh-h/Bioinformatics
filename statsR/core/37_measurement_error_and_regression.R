#' ---
#' title: "Module 37 - Measurement error, [attenuation](../../../docs/terms/reliability-ratio-and-attenuation.md), and [regression to the mean](../../../docs/terms/regression-to-the-mean.md)"
#' output: html_notebook
#' ---
#'

#' # Module 37: Measurement error, attenuation, and regression to the mean
#'
#' **Curriculum link:** Topic 37, equations (37.1)-(37.6)
#' ([Topic 37](../../../docs/topics/topic-37-measurement-error-attenuation-and-regression-to-the-mean.md))
#' **Assumes:** `10`, `11`.
#' **Reading order:** step 43 of 74, about 60 minutes.
#'
#' **Next:** [Module 38 Meta-analysis and evidence synthesis](38_meta_analysis.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 11 fitted a line: how much does the outcome change when the predictor grows by one? The model had an error term
#' for the *outcome*. It took the predictor as known exactly.
#'
#' In the laboratory this is never true. A blood pressure, a gene count, a methylation value: measure again and you get another number. **What does
#' this do to our results?** Many people answer: "It adds noise, so we only lose precision." We will see that this is wrong in three ways. Noise in a predictor makes effects
#' too small. It can give an effect to a variable that has none. And it can make untreated patients seem to
#' recover.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | noise in the predictor and noise in the outcome, eqs. (37.1)-(37.3) | repeated studies in a loop |
#' | reliability, and how to correct a slope, eq. (37.4) | the [covariance](../../../docs/terms/covariance.md) of two measurements |
#' | noise in one predictor changes the others | regression with two predictors |
#' | regression to the mean, eqs. (37.5)-(37.6) | selecting extreme values |
#' | how to use a baseline value in a trial | comparing three analyses |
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

course$setup("37_measurement_error_and_regression")
set.seed(37)

#' ## 1. The same noise, two different effects
#'
#' The true predictor is $X$. We measure (eq. (37.1))
#'
#' $$W = X + U$$
#'
#' where $U$ is the measurement error. It is zero on average and has nothing to do with $X$. We simulate 500 samples in which the outcome $Y$ grows by
#' exactly 1 when $X$ grows by 1. Then we add the same noise once to the predictor and once to the outcome.
#'

#+ two_kinds_of_noise
X <- stats::rnorm(500)
Y <- X + stats::rnorm(500, 0, 0.5)
panels <- list("no noise added" = list(x = X, y = Y), "noise in the predictor" = list(x = X + stats::rnorm(500), y = Y), "noise in the outcome" = list(x = X, y = Y + stats::rnorm(500)))

course$show_plot("two_kinds_of_noise", function() {
  graphics::par(mfrow = c(1, 3))
  for (i in 1:3) {
    panel <- panels[[i]]
    fit <- stats::coef(stats::lm(y ~ x, data = panel))
    graphics::plot(panel$x, panel$y, pch = 19, cex = 0.4, col = plots$PALETTE[[c("blue", "red", "orange")[i]]], xlim = c(-4.5, 4.5), ylim = c(-4.5, 4.5), xlab = "measured predictor", ylab = "measured outcome", main = names(panels)[i])
    graphics::abline(0, 1, lty = 2)
    graphics::abline(fit, lwd = 2.5)
    graphics::legend("topleft", bty = "n", lty = c(2, 1), lwd = c(1, 2.5), legend = c("truth: slope 1", sprintf("fitted: slope %.2f", fit[2])))
  }
}, width = 13, height = 4.6)

#' **What you see.** Noise in the outcome moves the points up and down. The line stays where it is. Noise in the predictor moves the points left and right. The
#' cloud becomes wider, and the line becomes flatter. The slope is only about half of the truth.
#'
#' How much flatter? The **reliability** $\lambda$ (lambda) is the share of the measured [variance](../../../docs/terms/variance.md) that is real (eqs. (37.2)-(37.3)):
#'
#' $$\lambda = \frac{\sigma_X^2}{\sigma_X^2 + \sigma_U^2}, \qquad \text{expected slope} = \lambda \cdot \text{true slope}$$
#'
#' where $\sigma_X^2$ is the variance of the true values and $\sigma_U^2$ the variance of the error. Here both are 1, so $\lambda = 0.5$. This flattening is called
#' **attenuation**.
#'
#' It matters in real studies. Clarke et al. (1999) used repeated blood pressure and cholesterol measurements from two large cohorts.
#' With one baseline value, the link between these factors and disease was underestimated by about a third in the first decade, and by about a half in the second.
#'

#' ## 2. Measure twice, then correct
#'
#' To know $\lambda$ we need a second measurement of the same samples. The real part is the same in both, the error is new. So the *covariance* of the two
#' measurements contains only the real variance:
#'
#' $$\hat\lambda = \frac{\widehat{\mathrm{Cov}}(W_1, W_2)}{\widehat{\mathrm{Var}}(W_1)}, \qquad \hat\beta_{\text{corrected}} = \frac{\hat\beta_W}{\hat\lambda}$$
#'
#' where $W_1$ and $W_2$ are the two measurements and $\hat\beta_W$ is the slope that we got with the noisy predictor (eq. (37.4)).
#'

#+ reliability_function
# Saved in the course library as biostat/estimation.R
# Share of the variance that is real, from two measurements of the same samples.
reliability <- function(first, second) stats::cov(first, second) / mean(c(stats::var(first), stats::var(second)))

#' Is a bigger study a cure? We repeat the study 1,000 times, with 100 and with 1,000 samples.
#'

#+ correction
estimation <- course$library("estimation")

one_study <- function(n) {
  x <- stats::rnorm(n)
  y <- x + stats::rnorm(n, 0, 0.5)
  first <- x + stats::rnorm(n)
  second <- x + stats::rnorm(n)
  slope <- stats::cov(first, y) / stats::var(first)
  c("noisy predictor" = slope, corrected = slope / estimation$reliability(first, second))
}

studies <- lapply(c("100 samples" = 100, "1000 samples" = 1000), function(n) replicate(1000, one_study(n)))
course$show_plot("correction", function() {
  graphics::par(mfrow = c(1, 2))
  colours <- grDevices::adjustcolor(plots$PALETTE[c("red", "green")], 0.6)
  for (size in names(studies)) {
    graphics::hist(studies[[size]][1, ], seq(0, 3, by = 0.02), col = colours[1], border = NA, xlim = c(0.2, 1.8), ylim = c(0, if (size == "100 samples") 190 else 480), xlab = "slope", ylab = "studies", main = size)
    graphics::hist(studies[[size]][2, ], seq(0, 3, by = 0.02), col = colours[2], border = NA, add = TRUE)
    graphics::abline(v = 1, lty = 2)
    graphics::legend("topright", bty = "n", fill = colours, border = NA, legend = c("noisy predictor", "corrected"))
  }
}, width = 12, height = 4.2)
course$show_table(do.call(rbind, lapply(names(studies), function(size) {
  data.frame(average_slope = rowMeans(studies[[size]]), standard_deviation = apply(studies[[size]], 1, stats::sd), row.names = paste(size, rownames(studies[[size]]), sep = ", "))
})), digits = 2)

#' **What you see.** With more samples the uncorrected slope does not move towards 1. It becomes *more certain of the wrong value*. The corrected
#' slope is right on average. It varies more, because $\hat\lambda$ is also an estimate.
#'

#' ### Example 1: Correct a published slope
#'
#' **Goal.** A study reports a slope of 0.6. A pilot study says: variance of the true values 1, variance of the error 0.5. What is
#' the slope without measurement error?
#'

#+ example_1
reliability <- 1 / (1 + 0.5)
cat(sprintf("reliability %.2f, corrected slope %.2f\n", reliability, 0.6 / reliability))

#' **What you see.** 0.9.
#'
#' **Why.** One third of the measured variance is noise, so one third of the slope was lost.
#'

#' ### Example 2: How many replicates?
#'
#' **Goal.** The mean of $k$ measurements has only $1/k$ of the error variance. How reliable is it for a good, a medium and a
#' poor assay?
#'

#+ example_2
replicates <- c(1, 2, 4, 8)
course$show_table(data.frame(error_variance_0.25 = 1 / (1 + 0.25 / replicates), error_variance_1 = 1 / (1 + 1 / replicates), error_variance_4 = 1 / (1 + 4 / replicates), row.names = paste("mean of", replicates)), digits = 2)

#' **What you see.** The good assay is fine with one measurement. The medium one needs four to reach 0.8. The poor one does not get there
#' with eight.
#'
#' **Why.** If the assay is your *predictor*, replicates remove [bias](../../../docs/terms/bias.md). If it is your *outcome*, they only make the result more precise, and more patients do
#' that too. So spend replicates on the predictor.
#'

#' ## 3. Noise in one predictor, a false effect in another
#'
#' "Measurement error only makes effects smaller." This is one of the five myths that van Smeden et al. (2020) describe. With two predictors
#' it can be wrong.
#'
#' Smoking ($X_1$) damages the lung. A gene ($X_2$) is higher in smokers but does nothing to the lung. We want to know if the gene matters, so we adjust for
#' smoking. Once we know the true smoking dose, and once we have only a questionnaire.
#'

#+ two_predictors
n <- 5000
smoking <- stats::rnorm(n)
gene <- 0.7 * smoking + sqrt(1 - 0.7^2) * stats::rnorm(n)
damage <- 1 * smoking + stats::rnorm(n, 0, 0.5)                            # the gene is not in this line
questionnaire <- smoking + stats::rnorm(n)

effects <- rbind("true smoking dose" = stats::coef(stats::lm(damage ~ smoking + gene))[2:3],
                 questionnaire = stats::coef(stats::lm(damage ~ questionnaire + gene))[2:3], truth = c(1, 0))
course$show_table(as.data.frame(effects), digits = 2)

#' **What you see.** With the questionnaire the gene gets a clear effect. It has none.
#'
#' **Why.** The questionnaire tells only a part of the smoking. The gene knows some of the rest, so the regression uses it. This is
#' **[residual](../../../docs/terms/residual.md) [confounding](../../../docs/terms/confounder.md)**: adjusting for a badly measured confounder adjusts only partly (Module 32). More samples do not help.
#'

#' ## 4. Recovery without treatment
#'
#' We measure a biomarker in 2,000 people and invite the highest 10%. They come back a month later. Nobody was treated.
#'
#' If two measurements have the same mean $\mu$ and [standard deviation](../../../docs/terms/standard-deviation.md) and the [correlation](../../../docs/terms/correlation.md) $\rho$ (rho), then (eqs. (37.5)-(37.6))
#'
#' $$\text{expected second value} = \mu + \rho\,(y_1 - \mu), \qquad \text{expected change} = (\rho - 1)(y_1 - \mu)$$
#'
#' where $y_1$ is the first value. This is **regression to the mean**.
#'

#+ regression_to_the_mean
two_visits <- function(n, correlation, mean = 100, sd = 15) {
  first <- stats::rnorm(n)
  second <- correlation * first + sqrt(1 - correlation^2) * stats::rnorm(n)
  data.frame(first = mean + sd * first, second = mean + sd * second)
}

visits <- two_visits(2000, 0.5)
invited <- visits$first > stats::quantile(visits$first, 0.9)
means <- colMeans(visits[invited, ])
cat(sprintf("invited group: first visit %.1f, second visit %.1f, change %+.1f (eq. (37.6): %+.1f)\n", means[1], means[2], means[2] - means[1], (0.5 - 1) * (means[1] - 100)))
cat(sprintf("everybody:     first visit %.1f, second visit %.1f\n", mean(visits$first), mean(visits$second)))

course$show_plot("regression_to_the_mean", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(visits$first, visits$second, pch = 19, cex = 0.4, col = ifelse(invited, plots$PALETTE[["red"]], "grey80"), xlab = "first visit", ylab = "second visit")
  graphics::abline(0, 1, lty = 2)
  graphics::abline(50, 0.5, col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.85, pch = c(19, NA, NA), lty = c(NA, 2, 1), col = c(plots$PALETTE[["red"]], "black", plots$PALETTE[["blue"]]), legend = c("invited: highest 10%", "no change", "expected second value"))
  some <- which(invited)[1:40]
  graphics::matplot(1:2, t(visits[some, ]), type = "l", lty = 1, col = "grey80", xlim = c(0.7, 2.3), xaxt = "n", xlab = "", ylab = "biomarker")
  graphics::axis(1, at = 1:2, labels = c("first visit", "second visit"))
  graphics::lines(1:2, means, type = "o", pch = 19, lwd = 3, col = plots$PALETTE[["red"]])
  graphics::abline(h = 100, lty = 2)
  graphics::legend("bottomleft", bty = "n", cex = 0.85, lty = c(1, 2), lwd = c(3, 1), col = c(plots$PALETTE[["red"]], "black"), legend = c("mean of the invited", "mean of everybody"))
}, width = 12, height = 4.8)

#' **What you see.** The invited people improve by about 12 points. The group as a whole does not change.
#'
#' **Why.** A very high first value is partly a high person and partly a high moment. The person comes back, the moment does not.
#'
#' Barnett et al. (2005) call this a ubiquitous phenomenon that should always be considered when a change is seen. It is stronger when the measurement is noisy. Only a **control group, chosen in the same way**, shows what the
#' treatment adds.
#'

#' ### Example 3: Expect the drop
#'
#' **Goal.** The population mean is 100 and two measurements have a correlation of 0.6. A patient has 130. What do we expect next
#' time, without treatment?
#'

#+ example_3
expected <- 100 + 0.6 * (130 - 100)
cat(sprintf("expected %.0f, change %+.0f\n", expected, expected - 130))

#' **What you see.** 118, so 12 points less.
#'
#' **Why.** A drug that "lowers the value by 12 points" in such patients has done nothing.
#'

#' ## 5. How to use the first value in a trial
#'
#' In a [randomised](../../../docs/terms/randomisation.md) trial we measure before and after. There are three ways to compare the groups:
#'
#' - **after only:** compare the second values;
#' - **change:** compare the differences, second minus first;
#' - **adjusted** (ANCOVA): regression of the second value on group and first value.
#'
#' The true effect is -5. We repeat a trial with 60 patients 2,000 times, for a noisy, a medium and a stable biomarker.
#'

#+ baseline
trial <- function(correlation, n = 60) {
  drug <- rep(0:1, each = n / 2)
  visits <- two_visits(n, correlation)
  after <- visits$second - 5 * drug
  change <- after - visits$first
  c("after only" = mean(after[drug == 1]) - mean(after[drug == 0]), change = mean(change[drug == 1]) - mean(change[drug == 0]),
    adjusted = stats::lm.fit(cbind(1, drug, visits$first), after)$coefficients[[2]])
}

estimates <- lapply(c("correlation 0.2" = 0.2, "correlation 0.5" = 0.5, "correlation 0.8" = 0.8), function(correlation) replicate(2000, trial(correlation)))
averages <- as.data.frame(sapply(estimates, rowMeans))
errors <- as.data.frame(sapply(estimates, function(values) apply(values, 1, stats::sd)))
rownames(averages) <- paste0(rownames(averages), ": average estimate")
rownames(errors) <- paste0(rownames(errors), ": standard error")
course$show_table(averages, digits = 1)
course$show_table(errors, digits = 2)

course$show_plot("baseline", function() {
  graphics::par(mfrow = c(1, 3))
  for (name in names(estimates)) {
    graphics::boxplot(t(estimates[[name]]), outline = FALSE, medcol = plots$PALETTE[["red"]], col = "white", ylim = c(-19, 9), ylab = "estimated effect (truth: -5)", main = name)
    graphics::abline(h = -5, lty = 2)
  }
}, width = 13, height = 4.2)

#' **What you see.** All three are right on average. They differ in precision. When the biomarker is noisy, the change is the worst: it adds the noise of
#' the first value. When it is stable, "after only" is the worst: it throws information away. The adjusted analysis is the best or equal to the best each
#' time.
#'
#' Vickers (2001) found the same in simulations, and percentage change was the weakest of all. This is for *randomised* trials. If the groups already differ at
#' the start and nobody randomised them, "change" and "adjusted" can contradict each other, and neither is safe (Van Breukelen 2006).
#'

#' ## 6. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | the predictor is an assay | measure some samples twice and report the reliability |
#' | a small effect of a noisy predictor | do not call the effect small; correct it or say that it is attenuated |
#' | the confounder is badly measured | expect residual confounding; measure it better |
#' | you can afford replicates | give them to the predictor |
#' | patients were chosen for extreme values | control group chosen in the same way |
#' | randomised trial with a baseline | adjust for the baseline |
#' | percentage change | avoid it as an outcome |
#'

#' ## What to take away
#'
#' 1. Noise in the outcome costs precision. Noise in a predictor makes its slope too small.
#' 2. A larger study does not repair this. It makes the wrong answer more certain.
#' 3. Two measurements of the same samples give the reliability and the correction.
#' 4. Noise in one predictor can create an effect in another.
#' 5. Extreme values move towards the mean on their own.
#' 6. In a randomised trial, adjust for the first value.
#'
#' ## Sources
#'
#' - Barnett AG, van der Pols JC, Dobson AJ (2005). Regression to the mean: what it is and how to deal with it. *International Journal of Epidemiology* 34(1):215-220. [doi](https://doi.org/10.1093/ije/dyh299)
#' - Clarke R, et al. (1999). Underestimation of risk associations due to regression dilution in long-term follow-up of prospective studies. *American Journal of Epidemiology* 150(4):341-353. [doi](https://doi.org/10.1093/oxfordjournals.aje.a010013)
#' - Van Breukelen GJ (2006). ANCOVA versus change from baseline: more power in randomized studies, more bias in nonrandomized studies. *Journal of Clinical Epidemiology* 59(9):920-925. [doi](https://doi.org/10.1016/j.jclinepi.2006.02.007)
#' - van Smeden M, Lash TL, Groenwold RHH (2020). Reflection on modern methods: five myths about measurement error in epidemiological research. *International Journal of Epidemiology* 49(1):338-347. [doi](https://doi.org/10.1093/ije/dyz251)
#' - Vickers AJ (2001). The use of percentage change from baseline as an outcome in a controlled trial is statistically inefficient: a simulation study. *BMC Medical Research Methodology* 1:6. [doi](https://doi.org/10.1186/1471-2288-1-6)
#'
#' **Next:** [Module 38 Meta-analysis and evidence synthesis](38_meta_analysis.nb.html).
#'
