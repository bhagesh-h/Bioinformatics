#' ---
#' title: "Module 04 - Probability models and [sampling distributions](../../../glossary.md#sampling-distribution)"
#' output: html_notebook
#' ---
#'

#' # Module 04: Probability models and sampling distributions
#'
#' **Curriculum link:** `stats.md` -> Topic 4, equations (4.1)-(4.12)
#' ([Topic 4](../../../stats.md#topic-4-probability-models-and-sampling-distributions))
#' **Assumes:** `F2`-`F4`, `03`.
#'
#' **Next:** [Module 05 Estimation and intervals](05_estimation_and_intervals.nb.html).
#'
#' ## Where we are
#'
#' Module 03 looked at data and saw patterns that need explaining: two
#' measurements of the same mouse that move together, cells whose spread
#' splits into a donor part and a cell part, counts that vary far more than a
#' [Poisson](../../../glossary.md#poisson-distribution) allows. This module gives the probability rules behind each of
#' those, and ends with the idea that turns a probability model into an
#' estimate with a standard error: the **likelihood**. Module 05 builds on
#' it.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [variance](../../../glossary.md#variance) algebra and why pairing works, eqs. (4.1)-(4.3) | a paired-measurement simulator for the library |
#' | the law of total variance, eq. (4.4) | splitting variance into within and between parts |
#' | how fast the [CLT](../../../glossary.md#central-limit-theorem) works, eqs. (4.5)-(4.6) | the largest gap between two CDFs |
#' | [NB](../../../glossary.md#negative-binomial-distribution) as a gamma-Poisson mixture, eqs. (4.7)-(4.9) | reusing the F3 negative binomial object |
#' | [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood), score, Fisher information, eqs. (4.10)-(4.11) | maximising a function numerically (`stats::optimize`) |
#' | the +1 in [permutation](../../../glossary.md#permutation-test) [p-values](../../../glossary.md#p-value), eq. (4.12) | reusing `testing$permutation_test` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
describe <- course$library("describe")              # course library
distributions <- course$library("distributions")
plots <- course$library("plots")
simulate <- course$library("simulate")
testing <- course$library("testing")

course$setup("04_probability_and_sampling")
set.seed(4)

#' ## 1. Variance algebra: why pairing works
#'
#' The first pattern: measuring the same mouse twice gives two numbers that
#' move together. That is good news, and the variance rule of F2 says why.
#' For any two quantities $X$, $Y$ and constants $a$, $b$ (eqs.
#' (4.1)-(4.3)):
#'
#' $$\operatorname{Var}(aX + bY) = a^2\operatorname{Var}(X) + b^2\operatorname{Var}(Y) + 2ab\operatorname{Cov}(X,Y), \qquad \operatorname{Var}(Y_{\text{post}} - Y_{\text{pre}}) = 2\sigma^2(1 - r)$$
#'
#' The second formula takes $a = 1$, $b = -1$: each mouse is measured before
#' and after, with SD $\sigma$ each time and
#' [correlation](../../../glossary.md#correlation) $r$ between its two
#' measurements. The [covariance](../../../glossary.md#covariance) term is subtracted, so the more the two
#' measurements share, the less the difference varies.
#'
#' To simulate measurements with a chosen correlation $r$, give each mouse a
#' stable level with variance $r\sigma^2$ and each measurement its own noise
#' with variance $(1 - r)\sigma^2$. Both measurements then have variance
#' $\sigma^2$, and the share they have in common is $r$. Paired data come back
#' in Topic 7 (the paired [t-test](../../../glossary.md#t-test)), so the simulator goes into the library.

#+ paired_function
# Saved in the course library as biostat/simulate.R
# Two measurements per unit (before, after), each with SD sigma and the given
# correlation between them; `after` is shifted by `effect`. Each unit has a
# stable level (variance r sigma^2) shared by both measurements, plus its own
# noise (variance (1 - r) sigma^2) each time. Returns a list.
paired_measurements <- function(n, sigma, correlation, mean_before = 0, effect = 0) {
  level <- stats::rnorm(n, 0, sqrt(correlation) * sigma)
  before <- mean_before + level + stats::rnorm(n, 0, sqrt(1 - correlation) * sigma)
  after <- mean_before + effect + level + stats::rnorm(n, 0, sqrt(1 - correlation) * sigma)
  list(before = before, after = after)
}

#+ fig_pairing
pairing <- data.frame()
for (r in c(0, 0.3, 0.6, 0.9)) {
  pair <- paired_measurements(100000, sigma = 2, correlation = r)
  difference <- pair$after - pair$before
  pairing <- rbind(pairing, data.frame(r = r, observed_corr = stats::cor(pair$before, pair$after),
                                       var_of_difference = mean((difference - mean(difference))^2),
                                       formula = 2 * 4 * (1 - r)))
}
course$show_table(pairing)

course$show_plot("pairing", function() {
  graphics::plot(pairing$r, pairing$var_of_difference, pch = 19, cex = 1.6, col = plots$PALETTE[["red"]],
                 xlim = c(0, 1), ylim = c(0, 9), xlab = "within-mouse correlation r",
                 ylab = "variance of the difference", main = "Pairing removes the shared mouse level")
  graphics::curve(8 * (1 - x), from = 0, to = 1, add = TRUE, col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::abline(h = 8, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::legend("bottomleft", bty = "n", cex = 0.8, pch = c(19, NA, NA), lty = c(NA, 1, 2),
                   col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]], plots$PALETTE[["grey"]]),
                   legend = c("simulated", "2 sigma^2 (1 - r)", "two independent groups"))
}, width = 6.5, height = 3.8)

#' `graphics::curve(8 * (1 - x), ...)` draws a formula written in terms of
#' `x`.
#'
#' **What you see.** At $r = 0.9$ the difference has one fifth of the
#' variance of a comparison between independent groups: pairing cancels the
#' part of the variation each mouse carries into both measurements.
#'

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("4.1", "4.3")

#' ## 2. The law of total variance
#'
#' The second pattern: cells from several donors have a spread that is
#' partly "which donor" and partly "which cell". The law of total variance
#' splits any variance into exactly those two parts (eq. (4.4)):
#'
#' $$\operatorname{Var}(Y) = \underbrace{\mathbb{E}\big[\operatorname{Var}(Y \mid Z)\big]}_{\text{within-group}} + \underbrace{\operatorname{Var}\big(\mathbb{E}[Y \mid Z]\big)}_{\text{between-group}}$$
#'
#' where $Z$ is the grouping (the donor), $\operatorname{Var}(Y \mid Z)$ the
#' variance inside one group and $\mathbb{E}[Y \mid Z]$ the group mean. In
#' words: total spread = average spread inside the groups + spread of the
#' group means. A small library function computes the two parts from data;
#' mixed models (Topic 14) and [batch effects](../../../glossary.md#batch-effect) (Topic 19) use the same split.

#+ variance_parts
# Saved in the course library as biostat/describe.R
# Split the variance of `values` into within-group and between-group parts
# (eq. (4.4)). Uses divide-by-n variances so the parts add up exactly when
# every group has the same size.
variance_parts <- function(values, groups) {
  divide_by_n_variance <- function(v) mean((v - mean(v))^2)
  within <- mean(tapply(values, groups, divide_by_n_variance))
  between <- divide_by_n_variance(tapply(values, groups, mean))
  c(within = within, between = between, sum = within + between,
    total = divide_by_n_variance(values))
}

#' Fifty donors with 400 cells each, from the F2 simulator: between-donor SD
#' 1.5, within-donor SD 1.

#+ fig_total_variance
cells <- simulate$clustered_sample(50, 400, sd_between = 1.5, sd_within = 1)
parts <- variance_parts(cells$values, cells$unit)
course$show_table(data.frame(part = names(parts), value = unname(parts)))

donor_means <- tapply(cells$values, cells$unit, mean)
donor_sds <- tapply(cells$values, cells$unit, stats::sd)
order_by_mean <- order(donor_means)
course$show_plot("total_variance", function() {
  graphics::plot(1:50, donor_means[order_by_mean], pch = 19, cex = 0.6, col = plots$PALETTE[["blue"]],
                 ylim = range(donor_means - donor_sds, donor_means + donor_sds),
                 xlab = "donor (sorted by mean)", ylab = "cell values: mean +/- SD",
                 main = "Between-donor spread (dots) + within-donor spread (bars)")
  graphics::segments(1:50, (donor_means - donor_sds)[order_by_mean], 1:50,
                     (donor_means + donor_sds)[order_by_mean],
                     col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6))
})

#' **What you see.** The within part is close to the true $1^2 = 1$ and the
#' between part close to the true $1.5^2 = 2.25$ (with only 50 donors it is
#' itself an estimate, so it can miss by half a unit or so), and the two parts add up
#' exactly to the total. Every variance component in a
#' [mixed model](../../../glossary.md#mixed-model) (Topic 14), and the NB
#' variance in Section 4, is this identity.
#'

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("4.4")

#' ## 3. How fast does the CLT work?
#'
#' F4 showed that averages become normal; Problem 2 of F3 showed it can be
#' slow. How slow can be bounded (eqs. (4.5)-(4.6)):
#'
#' $$\sqrt{n}\,\frac{\bar{Y}_n - \mu}{\sigma} \stackrel{d}{\to} \mathcal{N}(0,1), \qquad \sup_t \Big|\Pr\Big(\tfrac{\sqrt n(\bar Y_n - \mu)}{\sigma} \le t\Big) - \Phi(t)\Big| \le \frac{C\,\mathbb{E}|Y - \mu|^3}{\sigma^3\sqrt{n}}$$
#'
#' where $\Phi$ is the
#' [standard normal](../../../glossary.md#standard-normal-and-z-score) CDF and
#' $C < 0.4748$ (the Berry-Esseen bound). The largest gap between the real CDF
#' of a standardised mean and $\Phi$ shrinks like $1/\sqrt n$, and it is
#' larger for more [skewed](../../../glossary.md#skewness) data ($\mathbb{E}|Y - \mu|^3$ grows with skew).
#'
#' The function below measures that largest gap from simulated averages,
#' using the ECDF from Module 03.

#+ fig_berry_esseen
# Largest distance between the ECDF of standardised averages and Phi.
largest_gap_to_normal <- function(averages) {
  standardised <- (averages - mean(averages)) / stats::sd(averages)
  steps <- describe$ecdf_values(standardised)
  max(abs(steps$fractions - stats::pnorm(steps$values)))
}

sizes <- c(2, 5, 10, 30, 100)
sources <- list("exponential (skew 2)" = distributions$exponential_model(1),
                "log-normal (skew 6)" = distributions$log_normal_model(1, 1))
gaps <- sapply(sources, function(source) {
  sapply(sizes, function(n) largest_gap_to_normal(rowMeans(simulate$many_samples(source, n, 20000))))
})

course$show_plot("berry_esseen", function() {
  colours <- plots$PALETTE[c("blue", "red")]
  graphics::matplot(sizes, gaps, type = "b", pch = 19, lty = 1, col = colours, log = "xy",
                    xlab = "n averaged", ylab = "largest CDF gap to normal",
                    main = "Skewed sources need a larger n")
  graphics::legend("topright", bty = "n", pch = 19, lty = 1, col = colours, legend = names(sources))
}, width = 6.5, height = 3.8)

#' `graphics::matplot` draws each column of a matrix as its own line.
#'
#' **What you see.** Both gaps shrink roughly like $1/\sqrt n$ (a straight
#' line on log-log axes), but the
#' [log-normal](../../../glossary.md#log-normal-distribution) line sits well
#' above: low-count genes and rare taxa need more data before normal
#' approximations hold.
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("4.5", "4.6")

#' ## 4. The negative binomial as a gamma-Poisson mixture
#'
#' The third pattern: counts that vary more than a Poisson allows. F3 built
#' the negative binomial object by drawing a gamma-distributed rate for each
#' sample and then a Poisson count. Now we can see why that gives the NB
#' variance (eqs. (4.7)-(4.9)):
#'
#' $$\Pr(Y = y) = \frac{\lambda^y e^{-\lambda}}{y!}, \qquad Y \mid \Lambda \sim \text{Poisson}(\Lambda),\ \Lambda \sim \text{Gamma}(1/\phi,\ \mu\phi) \ \Rightarrow\ \mathbb{E}[Y] = \mu,\ \operatorname{Var}(Y) = \mu + \phi\mu^2$$
#'
#' where $\lambda$ is a Poisson rate, $\Lambda$ each sample's own random rate
#' with mean $\mu$ and variance $\phi\mu^2$, and $\phi$ the
#' [dispersion](../../../glossary.md#dispersion). The law of total variance
#' (Section 2) with "rate" as the grouping gives the result in one line:
#' $\operatorname{Var}(Y) = \mathbb{E}[\operatorname{Var}(Y \mid \Lambda)] + \operatorname{Var}(\mathbb{E}[Y \mid \Lambda]) = \mathbb{E}[\Lambda] + \operatorname{Var}(\Lambda) = \mu + \phi\mu^2$.
#'
#' The library's `plot_model` draws the simulation against the NB formula;
#' we add the Poisson with the same mean.

#+ fig_gamma_poisson
nb_model <- distributions$negative_binomial_model(mu = 20, phi = 0.3)
draws <- nb_model$draw(200000)
count_grid <- 0:79

course$show_plot("gamma_poisson", function() {
  distributions$plot_model(nb_model, values = count_grid, col = plots$PALETTE[["grey"]], xlab = "count")
  graphics::lines(count_grid, distributions$poisson_model(20)$formula(count_grid),
                  col = plots$PALETTE[["blue"]], lwd = 2, lty = 2)
  graphics::mtext(sprintf("variance: simulated %.0f, formula %.0f, Poisson 20 (dashed)",
                          stats::var(draws), nb_model$variance), side = 3, line = 0.1, cex = 0.8)
})

#' **What you see.** The simulation matches the NB formula, and it is far
#' wider than a Poisson of the same mean (dashed), with many more zeros.
#'

#+ watch_4
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("4.7", "4.9")

#' ## 5. Likelihood and Fisher information give the standard error
#'
#' The three models above describe data. To *learn* from data we turn a model
#' around: instead of asking "how likely are these data, for this
#' parameter?", we ask "which parameter makes these data most likely?". The
#' **log-likelihood** $\ell(\theta)$ is the log of the probability of the
#' data, seen as a function of the parameter $\theta$. Its maximum is the
#' **maximum likelihood estimate** (MLE) $\hat\theta$, and its curvature at the
#' maximum gives the standard error (eqs. (4.10)-(4.11)):
#'
#' $$U(\theta) = \frac{\partial \ell}{\partial\theta}, \qquad \mathcal{I}(\theta) = -\mathbb{E}\!\left[\frac{\partial^2 \ell}{\partial\theta^2}\right], \qquad \widehat{\operatorname{Var}}(\hat\theta) \approx \mathcal{I}(\hat\theta)^{-1}$$
#'
#' where $U$ is the slope of $\ell$ (the "score", zero at the maximum) and
#' $\mathcal I$ the **Fisher information**, minus the expected second
#' derivative: a sharply peaked likelihood carries a lot of information and
#' gives a small SE. For $n$ Poisson counts, $\hat\lambda = \bar y$ and
#' $\mathcal I(\lambda) = n/\lambda$.
#'
#' The library function below does this for any one-parameter model.
#' `stats::optimize(f, interval, maximum = TRUE)` finds the maximum of `f`
#' between two bounds. The second derivative is estimated from three nearby
#' points, the **finite-difference** formula
#' $\ell''(\theta) \approx [\ell(\theta + h) - 2\ell(\theta) + \ell(\theta - h)]/h^2$,
#' and the SE is $1/\sqrt{-\ell''(\hat\theta)}$ (the "observed information").
#' Module 47 and many models later use this function.

#+ mle_function
# Saved in the course library as biostat/models.R
# Maximise a one-parameter log-likelihood between `bounds`. Returns the
# estimate, its standard error from the curvature at the maximum
# (1 / sqrt(observed information)), and the maximum value.
maximum_likelihood <- function(log_likelihood, bounds, step = 1e-4) {
  result <- stats::optimize(log_likelihood, interval = bounds, maximum = TRUE)
  estimate <- result$maximum
  curvature <- (log_likelihood(estimate + step) - 2 * log_likelihood(estimate) +
                  log_likelihood(estimate - step)) / step^2
  list(estimate = estimate, se = 1 / sqrt(-curvature), max_log_likelihood = result$objective)
}

#' Thirty Poisson counts with true mean 4. The log-likelihood is a sum of
#' log-probabilities, `stats::dpois(counts, rate, log = TRUE)`. We compare the
#' numerical answer with the formulas, and the SE with the spread of
#' $\hat\lambda$ over 5,000 repeat experiments.

#+ fig_likelihood
counts <- distributions$poisson_model(4)$draw(30)
poisson_log_likelihood <- function(rate) sum(stats::dpois(counts, rate, log = TRUE))

fit <- maximum_likelihood(poisson_log_likelihood, bounds = c(0.1, 20))
repeat_means <- rowMeans(simulate$many_samples(distributions$poisson_model(4), 30, 5000))
course$show_table(data.frame(
  quantity = c("MLE (numerical)", "sample mean (formula)", "SE from the curvature",
               "SE from Fisher information sqrt(lambda/n)", "SD over 5000 repeats"),
  value = c(fit$estimate, mean(counts), fit$se, sqrt(fit$estimate / 30), stats::sd(repeat_means))),
  digits = 4)

course$show_plot("likelihood", function() {
  rate_grid <- seq(2, 7, length.out = 200)
  graphics::plot(rate_grid, sapply(rate_grid, poisson_log_likelihood), type = "l", lwd = 2,
                 col = plots$PALETTE[["blue"]], xlab = "lambda", ylab = "log-likelihood",
                 main = "A sharper peak means more information and a smaller SE")
  limits <- graphics::par("usr")
  graphics::rect(fit$estimate - 1.96 * fit$se, limits[3], fit$estimate + 1.96 * fit$se, limits[4],
                 col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.1), border = NA)
  graphics::abline(v = fit$estimate, lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("bottom", bty = "n", cex = 0.8, lty = c(2, NA), pch = c(NA, 15),
                   col = c(plots$PALETTE[["red"]], grDevices::adjustcolor(plots$PALETTE[["red"]], 0.2)),
                   legend = c(sprintf("MLE %.2f", fit$estimate), "MLE +/- 1.96 SE"))
}, width = 6.5, height = 3.8)

#' **What you see.** The numerical maximum equals $\bar y$, and the SE from
#' the curvature matches both the formula and the spread over repeat
#' experiments. Every [GLM](../../../glossary.md#generalised-linear-model)
#' [standard error](../../../glossary.md#standard-error) in this course comes
#' from this curvature (Topic 13).
#'

#+ watch_5
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("4.10", "4.11")

#' ## 6. Permutation p-values and the +1
#'
#' Likelihood gives SEs from a model. The permutation test of F5 gives
#' p-values with almost no model, and it had one detail worth checking: the
#' +1 (eq. (4.12)):
#'
#' $$\hat{p} = \frac{1 + \sum_{b=1}^{B}\mathbb{1}\{T(\pi_b(\mathbf{y})) \ge T_{\text{obs}}\}}{B + 1}$$
#'
#' where $B$ is the number of random permutations $\pi_b$ of the labels, $T$
#' the [test statistic](../../../glossary.md#test-statistic) and
#' $T_{\text{obs}}$ its observed value. The +1 counts the observed arrangement
#' itself as one of the permutations.
#'
#' Is the +1 only cosmetic? `testing$permutation_test` from F5 returns the
#' observed difference and all shuffled differences, so from one call we can
#' compute the p-value both ways. We do it for 10,000 null datasets with only
#' $B = 100$ shuffles each, where the difference is easiest to see.

#+ fig_plus_one
with_plus_one <- 0
without_plus_one <- 0
for (d in 1:10000) {
  result <- testing$permutation_test(stats::rnorm(8), stats::rnorm(8), n_permutations = 100)
  as_extreme <- sum(abs(result$null) >= abs(result$observed))
  with_plus_one <- with_plus_one + (result$p_value <= 0.05)
  without_plus_one <- without_plus_one + (as_extreme / 100 <= 0.05)
}
plus_one <- data.frame(formula = c("(1 + count) / (B + 1)", "count / B"),
                       rejection_rate_under_null = c(with_plus_one, without_plus_one) / 10000)
course$show_table(plus_one)

course$show_plot("plus_one", function() {
  graphics::barplot(plus_one$rejection_rate_under_null, names.arg = plus_one$formula,
                    col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]]),
                    ylab = "P(p <= 0.05) with no effect", main = "The +1 keeps the test valid")
  graphics::abline(h = 0.05, lty = 2)
}, width = 5.5, height = 3.4)

#' **What you see.** With the +1 the error rate is about 5% (in theory
#' exactly 5/101 = 0.0495; the simulation adds a little noise); without it,
#' about 6% (6/101). Under the null the observed arrangement is just one of
#' $B + 1$ equally likely ones, so its rank among them is [uniform](../../../glossary.md#uniform-distribution): the +1
#' version rejects when at most 4 of the 100 shuffles are as extreme (5 of
#' 101 arrangements), the naive version also when 5 are (6 of 101). The naive
#' formula is anti-conservative, and it can return $p = 0$, which no finite
#' number of shuffles can justify.
#'
#' [Module 05](05_estimation_and_intervals.nb.html) builds on Section 5: once
#' a model gives an estimate and an SE, how do we report an effect and its
#' uncertainty well?
#'
#' # Problems
#'

#+ watch_6
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("4.12")

#' ## Problem 1: How much does pairing buy?
#'
#' **Your task.** With $\sigma = 2$ and $n = 10$ mice, compute the SE of the
#' treatment effect for two independent groups of 10 ($\sqrt{2\sigma^2/10}$)
#' and for 10 paired mice ($\sqrt{2\sigma^2(1-r)/10}$) at $r = 0.7$.
#'
#' **What you should see.** 0.89 versus 0.49: pairing needs about 30% of the
#' mice for the same precision (Topic 9, eq. (9.5)).

#+ problem1
exercise({
  sigma <- 2
  n <- 10
  r <- 0.7
  se_independent <- sqrt(2 * sigma^2 / n)
  se_paired <- sqrt(2 * sigma^2 * (1 - .___) / .___)
  cat(sprintf("independent groups: SE %.2f;  paired: SE %.2f;  ratio of variances %.2f\n",
              se_independent, se_paired, (se_paired / se_independent)^2))
})
## SOLUTION (uncomment to check)
# sigma <- 2
# n <- 10
# r <- 0.7
# se_independent <- sqrt(2 * sigma^2 / n)
# se_paired <- sqrt(2 * sigma^2 * (1 - r) / n)
# cat(sprintf("independent groups: SE %.2f;  paired: SE %.2f;  ratio of variances %.2f\n",
#             se_independent, se_paired, (se_paired / se_independent)^2))

#' **Explanation.** The variance ratio is $1 - r = 0.3$. The same logic is why
#' blocking by donor or batch is so powerful.
#'
#' ## Problem 2: Maximum likelihood for a proportion
#'
#' Twelve of 50 patients respond. For a [binomial](../../../glossary.md#binomial-distribution) proportion the MLE is
#' $\hat\pi = k/n$ and the Fisher information is
#' $\mathcal I(\pi) = n/[\pi(1-\pi)]$.
#'
#' **Your task.** Write the binomial log-likelihood with
#' `stats::dbinom(12, 50, p, log = TRUE)`, fit it with `maximum_likelihood`
#' between 0.01 and 0.99, and compare its SE with $\sqrt{\hat\pi(1-\hat\pi)/n}$.
#'
#' **What you should see.** Estimate 0.24 and both SEs about 0.060.

#+ problem2
exercise({
  binomial_log_likelihood <- function(p) stats::dbinom(12, 50, .___, log = TRUE)
  proportion_fit <- maximum_likelihood(binomial_log_likelihood, bounds = c(.___, 0.99))
  estimate <- proportion_fit$estimate
  cat(sprintf("MLE %.3f;  SE from curvature %.4f;  formula %.4f\n", estimate, proportion_fit$se,
              sqrt(estimate * (1 - estimate) / 50)))
})
## SOLUTION (uncomment to check)
# binomial_log_likelihood <- function(p) stats::dbinom(12, 50, p, log = TRUE)
# proportion_fit <- maximum_likelihood(binomial_log_likelihood, bounds = c(0.01, 0.99))
# estimate <- proportion_fit$estimate
# cat(sprintf("MLE %.3f;  SE from curvature %.4f;  formula %.4f\n", estimate, proportion_fit$se,
#             sqrt(estimate * (1 - estimate) / 50)))

#' **Explanation.** $1/\sqrt{\mathcal I}$ is the SE the logistic-regression
#' and Wald machinery uses (Topic 13). The same function fitted a Poisson
#' rate and a proportion: only the log-likelihood changed.
#'
#' ## What to take away
#'
#' 1. $\operatorname{Var}(\text{difference}) = 2\sigma^2(1 - r)$: pairing and
#'    blocking cancel shared variation.
#' 2. Total variance = within + between (eq. (4.4)): the backbone of mixed
#'    models and of the NB.
#' 3. The CLT's error shrinks like $1/\sqrt n$ and grows with skew.
#' 4. NB = Poisson with a gamma-distributed rate: $\mu + \phi\mu^2$.
#' 5. The maximum of the log-likelihood is the estimate; its curvature gives
#'    the SE.
#' 6. Permutation p-values need the +1.
#'
#' **Next:** [Module 05](05_estimation_and_intervals.nb.html).
