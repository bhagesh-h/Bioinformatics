#' ---
#' title: "Foundations 5 - Confidence intervals and p-values"
#' output: html_notebook
#' ---
#'

#' # Foundations 5: Confidence intervals and p-values
#'
#' **Curriculum link:** Part 0, §0.7-§0.8, equations (0.34)-(0.40)
#' ([0.7 Confidence intervals](../../../docs/topics/basics-07-confidence-intervals.md),
#' [0.8 p-values](../../../docs/topics/basics-08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen.md))
#' **Assumes:** `F1`-`F4`.
#' **Reading order:** step 5 of 74, about 120 minutes.
#'
#' **Next:** [F6 Connecting variables](F6_connecting_variables.nb.html).
#'

#' ## Where we are
#'
#' F4 ended with a number that says how precise an [estimate](../../../docs/terms/estimate.md) is, the standard
#' error. A standard error on its own is hard to act on. Papers turn it into
#' two things: a **[confidence interval](../../../docs/terms/confidence-interval.md)**, the range of values the data are
#' compatible with, and a **[p-value](../../../docs/terms/p-value.md)**, how surprising the data would be if
#' nothing were going on. They are reported everywhere and often misread:
#' Greenland et al. (2016) list 25 common misinterpretations. Both describe a
#' **procedure** repeated many times, not your particular result. This
#' notebook builds both from scratch and checks them by simulation.
#'
#' On the code side, we make a small object for intervals, the same way F3
#' made [distribution](../../../docs/terms/distribution.md) objects, and add a permutation test to the library.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | building a 95% CI, and what "95%" [means](../../../docs/terms/mean.md) | an interval object: values and functions in one list |
#' | reading the width, not just "excludes 0" | a plot function for many intervals (the basis of a forest plot) |
#' | a p-value from shuffling labels (a [permutation test](../../../docs/terms/permutation-test.md)) | shuffling (`sample(x)`) |
#' | kinds of p-value; one- vs [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md); p-hacking | ready-made tests: `stats::t.test`, `stats::wilcox.test` |
#' | [type I](../../../docs/terms/type-i-error.md) and [type II](../../../docs/terms/type-ii-error.md) errors, [power](../../../docs/terms/power.md), [multiple testing](../../../docs/terms/multiple-testing.md) | reusing library functions from F2-F4 |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
distributions <- course$library("distributions")    # course library
estimation <- course$library("estimation")
plots <- course$library("plots")
probability <- course$library("probability")
simulate <- course$library("simulate")

course$setup("F5_confidence_intervals_and_pvalues")
set.seed(4)

#' ## 1. Building a confidence interval
#'
#' A standard error says how far an estimate typically lands from the truth.
#' A confidence interval turns that into a range. Every interval in this
#' course has the same shape (eqs. (0.34)-(0.36)):
#'
#' $$\text{estimate} \pm c \times \mathrm{SE}, \qquad \bar{y} \pm t_{0.975,\, n - 1} \times \frac{s}{\sqrt{n}}$$
#'
#' where SE is the [standard error](../../../docs/terms/standard-error.md)
#' (F4), $c$ a critical value chosen so that the procedure succeeds 95% of the
#' time, $\bar y$ and $s$ the [sample](../../../docs/terms/sample.md) mean and SD, and $t_{0.975, n-1}$ the
#' 97.5% [quantile](../../../docs/terms/quantile.md) of the
#' [t distribution](../../../docs/terms/t-distribution.md) with $n - 1$
#' [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). With a known
#' $\sigma$ we would use the normal value 1.96; with $\sigma$ estimated we
#' need the slightly larger t value (F3, Section 7).
#'
#' An interval is three numbers that belong together (the estimate and the
#' two ends) plus two questions we keep asking of it: does it contain a given
#' value, and how wide is it? As in F3, that becomes one object: a list with
#' the numbers, two small functions, and the class label "interval".
#' `interval_text` writes an interval as readable text.
#'
#' `t_interval` then builds an interval from data with the formula above,
#' using `describe_sample` from F4 for the mean and SE.

#+ interval_class
# Saved in the course library as biostat/estimation.R
# A confidence interval: an estimate with a lower and an upper end.
# interval$contains(value) is TRUE if value lies inside; interval$width()
# is high - low.
new_interval <- function(estimate, low, high, level = 0.95) {
  interval <- list(estimate = estimate, low = low, high = high, level = level,
                   contains = function(value) low <= value & value <= high,
                   width = function() high - low)
  class(interval) <- "interval"
  interval
}

# An interval as text, e.g. "50.88 (95% CI 44.81 to 56.95)".
interval_text <- function(interval, digits = 2) {
  sprintf("%.*f (%g%% CI %.*f to %.*f)", digits, interval$estimate, 100 * interval$level,
          digits, interval$low, digits, interval$high)
}

# t confidence interval for the mean of `values` (eq. (0.36)).
t_interval <- function(values, level = 0.95) {
  summary <- describe_sample(values)
  t_cutoff <- stats::qt(1 - (1 - level) / 2, summary$n - 1)
  new_interval(summary$mean, summary$mean - t_cutoff * summary$se,
               summary$mean + t_cutoff * summary$se, level)
}

#' In the library file `describe_sample` sits just above (it was built in
#' F4). In this notebook it lives in the `estimation` box, so, as in F4, one
#' line gives it its short name here. Then we build one interval for a sample
#' of 16 from a [population](../../../docs/terms/population.md) with $\mu = 50$, $\sigma = 10$, and print every
#' ingredient.

#+ one_interval
describe_sample <- estimation$describe_sample

population <- distributions$normal_model(50, 10)
one_sample <- population$draw(16)
summary <- describe_sample(one_sample)
interval <- t_interval(one_sample)

cat(sprintf("ybar = %.3f,  s = %.3f,  SE = s/sqrt(n) = %.3f\n", summary$mean, summary$sd, summary$se))
cat(sprintf("critical value t(0.975, 15) = %.3f   (normal would be 1.960)\n", stats::qt(0.975, 15)))
cat(interval_text(interval), "\n")
cat(sprintf("width %.2f;  contains the truth 50? %s\n", interval$width(), interval$contains(50)))

#' **What you see.** Because $s$ comes from only 16 values, the t cut-off
#' (2.13) is a little larger than 1.96.
#'
#' Many later figures show several intervals side by side: repeat
#' experiments here, studies in a [meta-analysis](../../../docs/terms/meta-analysis.md) (Topic 38), genes or [hazard](../../../docs/terms/hazard-and-hazard-ratio.md)
#' ratios later on. One library function draws them all: each interval is a
#' horizontal line with a dot at its estimate, intervals that miss a
#' reference value are drawn red, and a dashed line marks that value. Drawn
#' for studies, this is a **forest plot**.

#+ interval_plot
# Saved in the course library as biostat/plots.R
# Horizontal confidence intervals, one per row (a forest plot).
#   intervals  a list of objects with $estimate, $low and $high
#   labels     text for each row (optional)
#   reference  draw a dashed line here; intervals missing it are drawn red
#   log        "x" for a logarithmic axis (used for ratios)
interval_plot <- function(intervals, labels = NULL, reference = NULL, cols = NULL,
                          main = "", xlab = "", xlim = NULL, log = "") {
  n <- length(intervals)
  lows <- sapply(intervals, function(i) i$low)
  highs <- sapply(intervals, function(i) i$high)
  estimates <- sapply(intervals, function(i) i$estimate)
  if (is.null(xlim)) xlim <- range(c(lows, highs, reference))
  if (is.null(cols)) {
    misses <- if (is.null(reference)) rep(FALSE, n) else (lows > reference | highs < reference)
    cols <- ifelse(misses, "#b2182b", "#2166ac")
  }
  rows <- n:1                                   # first interval at the top
  graphics::plot(NA, xlim = xlim, ylim = c(0.4, n + 0.6), yaxt = "n", ylab = "",
                 xlab = xlab, main = main, log = log)
  graphics::segments(lows, rows, highs, rows, col = cols, lwd = 2)
  graphics::points(estimates, rows, pch = 19, cex = 0.6, col = cols)
  if (!is.null(reference)) graphics::abline(v = reference, lty = 2)
  if (!is.null(labels)) graphics::axis(2, at = rows, labels = labels, las = 1, cex.axis = 0.8)
  invisible(NULL)
}

#+ fig_build_ci
course$show_plot("build_ci", function() {
  graphics::par(mfrow = c(2, 1))
  graphics::plot(one_sample, rep(1, 16), pch = 19, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.5),
                 ylim = c(0.5, 1.5), yaxt = "n", ylab = "", xlab = "value",
                 xlim = range(c(one_sample, interval$low, interval$high)),
                 main = "One sample (dots), one interval (line), the truth (dashed)")
  graphics::segments(interval$low, 0.75, interval$high, 0.75, col = plots$PALETTE[["blue"]], lwd = 3)
  graphics::points(interval$estimate, 0.75, pch = 19, col = plots$PALETTE[["blue"]])
  graphics::abline(v = 50, lty = 2)
  z_grid <- seq(-4, 4, length.out = 300)
  graphics::plot(z_grid, stats::dnorm(z_grid), type = "l", col = plots$PALETTE[["grey"]],
                 xlab = "standardised distance", ylab = "density", main = "")
  graphics::lines(z_grid, stats::dt(z_grid, 15), col = plots$PALETTE[["purple"]])
  graphics::abline(v = c(1.96, stats::qt(0.975, 15)), lty = 3,
                   col = c(plots$PALETTE[["grey"]], plots$PALETTE[["purple"]]))
  graphics::legend("topright", bty = "n", cex = 0.8, lwd = 1,
                   col = c(plots$PALETTE[["grey"]], plots$PALETTE[["purple"]]),
                   legend = c("normal", "t, 15 df"))
}, width = 7, height = 5)

#' **What you see.** Top: the 16 values, the interval built from them, and the
#' truth inside it. Bottom: why the interval uses 2.13 rather than 1.96. The t
#' distribution with 15 degrees of freedom has heavier tails, so its 97.5%
#' point (purple dotted line) sits a little further out.
#'

#' ## 2. What "95% confident" means
#'
#' The interval above contains the truth. Was that luck? A confidence level
#' is a promise about the **method**: build intervals this way in many
#' experiments, and the stated share of them will contain $\mu$. We can test
#' the promise because, in a simulation, we know $\mu$.
#'
#' The loop builds 10,000 intervals at each of four levels and counts how
#' many contain 50, using the `contains` function each interval carries.

#+ fig_coverage
levels <- c(0.80, 0.90, 0.95, 0.99)
coverage <- numeric(length(levels))
for (i in seq_along(levels)) {
  hits <- 0
  for (r in 1:10000) {
    if (t_interval(population$draw(16), levels[i])$contains(50)) hits <- hits + 1
  }
  coverage[i] <- hits / 10000
}
course$show_table(data.frame(level = levels, fraction_containing_mu = coverage))

fifty_intervals <- lapply(1:50, function(i) t_interval(population$draw(16)))
course$show_plot("coverage", function() {
  interval_plot(fifty_intervals, reference = 50, xlab = "value",
                main = "95% intervals from 50 experiments: red ones miss mu")
  graphics::mtext("50 repeat experiments", side = 2, line = 1)
}, width = 7.5, height = 4.6)

#' **What you see.** Each level keeps its promise, and in the picture about 1
#' in 20 intervals (red) misses. The correct reading is about the method: "if
#' I repeated this experiment, 95% of the intervals I built would contain
#' $\mu$". The common reading, "there is a 95%
#' [probability](../../../docs/terms/probability.md) that $\mu$ is in *my*
#' interval", is wrong: your interval is now fixed, and $\mu$ either is in it
#' or is not. (That second statement is what a Bayesian
#' [credible interval](../../../docs/terms/credible-interval.md) gives, Topic
#' 33.)
#'

#' ## 3. Read the width, not just whether it excludes zero
#'
#' Because an interval is a range of compatible values, its width carries
#' half the message. Two studies of the same effect: a large precise one
#' (estimate 0.1, SE 0.15) and a small noisy one (estimate 2.5, SE 1.55). With
#' a known SE the interval uses the normal cut-off: estimate
#' $\pm 1.96 \times$ SE.

#+ fig_width
studies <- data.frame(study = c("large, precise", "small, noisy"),
                      estimate = c(0.1, 2.5), SE = c(0.15, 1.55))
studies$ci_low <- studies$estimate - 1.96 * studies$SE
studies$ci_high <- studies$estimate + 1.96 * studies$SE
studies$p <- 2 * stats::pnorm(abs(studies$estimate / studies$SE), lower.tail = FALSE)
course$show_table(studies)

study_intervals <- lapply(1:2, function(i) {
  new_interval(studies$estimate[i], studies$ci_low[i], studies$ci_high[i])
})
course$show_plot("width", function() {
  graphics::par(mar = c(4.2, 8, 2.6, 1))
  interval_plot(study_intervals, labels = studies$study, reference = 0, xlab = "effect",
                cols = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]]),
                main = "Both cross zero; only the width tells them apart")
}, width = 7.5, height = 2.6)

#' **What you see.** The precise study rules out anything bigger than about
#' 0.4: an informative result ("the effect, if any, is small"). The noisy
#' study is compatible with 0, with 2 and with 5: absence of evidence, not
#' evidence of absence (Altman and Bland 1995). Writing both as "no
#' significant difference" throws away what tells them apart.
#'

#' ## 4. What a p-value is
#'
#' An interval asks "which values fit the data?". A p-value asks one narrower
#' question: does the data fit *no effect*? Assume nothing is going on (the
#' [null hypothesis](../../../docs/terms/null-and-alternative-hypothesis.md),
#' $H_0$) and ask how surprising your data would be (eqs. (0.37)-(0.38)):
#'
#' $$T = \frac{\text{estimate} - \text{value under } H_0}{\mathrm{SE}(\text{estimate})}, \qquad p = P\big(|T| \ge |t_{\text{obs}}| \ \big|\ H_0 \text{ true}\big)$$
#'
#' where $T$ is the [test statistic](../../../docs/terms/test-statistic.md) and
#' $t_{\text{obs}}$ its value in your data.
#'
#' A **permutation test** computes this probability directly, with no
#' formula. If the group labels mean nothing ($H_0$), then shuffling them
#' gives differences that chance alone produces. Repeat the shuffle many
#' times and count how often chance does at least as well as the real labels.
#' One detail: the real labelling is itself one of the possible shuffles, so
#' we add 1 to both the count and the number of shuffles. That keeps the
#' p-value from ever being exactly 0, which a finite number of shuffles cannot
#' justify (Phipson and Smyth 2010). The function returns all three things we
#' need, as a list: the observed difference, the p-value, and every shuffled
#' difference (for the picture). `sample(x)` returns the values of `x` in a
#' random order.

#+ permutation_function
# Saved in the course library as biostat/testing.R
# Two-sided permutation test for a difference in means (b minus a). Shuffles
# the group labels n_permutations times. Returns a list with the observed
# difference, the p-value (the share of shuffles at least as extreme, counting
# the observed labelling as one of them) and the vector of shuffled
# differences.
permutation_test <- function(group_a, group_b, n_permutations = 20000) {
  observed <- mean(group_b) - mean(group_a)
  pooled <- c(group_a, group_b)
  n_a <- length(group_a)
  shuffled_differences <- numeric(n_permutations)
  for (i in 1:n_permutations) {
    shuffled <- sample(pooled)
    shuffled_differences[i] <- mean(shuffled[-(1:n_a)]) - mean(shuffled[1:n_a])
  }
  as_extreme <- sum(abs(shuffled_differences) >= abs(observed))
  p_value <- (as_extreme + 1) / (n_permutations + 1)
  list(observed = observed, p_value = p_value, null = shuffled_differences)
}

#' `shuffled[-(1:n_a)]` uses a minus sign to mean "all elements except the
#' first `n_a`".

#+ fig_permutation
group_a <- distributions$normal_model(50, 2)$draw(14)
group_b <- distributions$normal_model(52.4, 2)$draw(14)
result <- permutation_test(group_a, group_b)

cat(sprintf("observed difference = %+.3f\n", result$observed))
cat(sprintf("p (permutation) = %.4f;  p (t-test) = %.4f\n", result$p_value,
            stats::t.test(group_b, group_a, var.equal = TRUE)$p.value))

course$show_plot("permutation", function() {
  plots$hist_with_lines(result$null, breaks = 80, col = plots$PALETTE[["light"]],
                        lines = stats::setNames(c(result$observed, -result$observed),
                                                c(sprintf("observed %+.2f", result$observed),
                                                  "mirror image")),
                        main = "The p-value is the share of shuffles beyond the lines",
                        xlab = "difference in means", ylab = "shuffles")
})

#' **What you see.** Shuffled labels rarely produce a difference as large as
#' the observed one, so $p$ is small, and the
#' [t-test](../../../docs/terms/t-test.md) agrees. Read the definition off the
#' picture: $p = P(\text{data this extreme} \mid H_0)$. It is **not**
#' $P(H_0 \mid \text{data})$ (F2 Section 7; Example 2 below).
#'

#' ## 5. Several kinds of p-value for one comparison
#'
#' The permutation test is one way to get a p-value. There are many, and they
#' differ in what they assume. The function below runs five of them on the
#' same two groups and lists their assumptions. The bootstrap p-value
#' resamples each group with replacement (F4, Example 3) and asks how often
#' the resampled difference falls on the other side of zero.
#'
#' `stats::t.test(a, b, var.equal = TRUE)` is Student's t-test, leaving out
#' `var.equal` gives Welch's, and `stats::wilcox.test(a, b)` is the
#' [Mann-Whitney](../../../docs/terms/mann-whitney-test.md) rank test (Topic 7).

#+ fig_p_kinds
# Five p-values for the same two-group comparison, with their assumptions.
five_pvalues <- function(group_a, group_b) {
  bootstrap_differences <- numeric(20000)
  for (i in 1:20000) {
    bootstrap_differences[i] <- mean(sample(group_b, replace = TRUE)) -
      mean(sample(group_a, replace = TRUE))
  }
  below <- (sum(bootstrap_differences <= 0) + 1) / (20000 + 1)
  above <- (sum(bootstrap_differences >= 0) + 1) / (20000 + 1)
  bootstrap_p <- min(1, 2 * min(below, above))
  data.frame(
    method = c("Student t-test", "Welch t-test", "permutation", "Mann-Whitney (ranks)", "bootstrap"),
    assumes = c("normal, equal variances", "normal", "labels exchangeable",
                "nothing about shape", "sample represents population"),
    p = c(stats::t.test(group_a, group_b, var.equal = TRUE)$p.value,
          stats::t.test(group_a, group_b)$p.value,
          permutation_test(group_a, group_b)$p_value,
          stats::wilcox.test(group_a, group_b)$p.value,
          bootstrap_p))
}

kinds <- five_pvalues(distributions$normal_model(0, 1)$draw(14),
                      distributions$normal_model(0.9, 1)$draw(14))
course$show_table(kinds, digits = 4)

course$show_plot("p_kinds", function() {
  graphics::par(mar = c(4.2, 11, 2.6, 1))
  graphics::barplot(rev(kinds$p), names.arg = rev(kinds$method), horiz = TRUE, log = "x",
                    col = plots$PALETTE[["blue"]], las = 1, xlab = "p-value (log scale)",
                    main = "Different assumptions, similar answers")
  graphics::abline(v = 0.05, lty = 2, col = plots$PALETTE[["red"]])
}, width = 7, height = 3.4)

#' **What you see.** On clean data the five agree closely. They part company
#' when their assumptions do (skew, [outliers](../../../docs/terms/outlier.md),
#' structure in the data). A permutation must shuffle **within** the design's
#' structure (within batches, within pairs), or it builds the wrong null
#' (case study C2).
#'

#' ## 6. One-sided tests and p-hacking
#'
#' Having several methods to choose from creates a temptation. A one-sided
#' p-value is half the two-sided one when the effect goes the predicted way,
#' and it is legitimate only if declared in advance. Trying several analyses
#' and reporting the smallest p inflates the false-positive rate (Simmons et
#' al. 2011). The loop below makes 5,000 experiments with **no** effect and
#' analyses each one four ways (two-sided t, each one-sided t, Mann-Whitney);
#' `alternative = "less"` asks for a one-sided test.

#+ fig_p_hacking
honest <- 0
hacked <- 0
for (r in 1:5000) {
  x <- stats::rnorm(15)
  y <- stats::rnorm(15)
  pvalues <- c(stats::t.test(x, y, var.equal = TRUE)$p.value,
               stats::t.test(x, y, var.equal = TRUE, alternative = "less")$p.value,
               stats::t.test(x, y, var.equal = TRUE, alternative = "greater")$p.value,
               stats::wilcox.test(x, y)$p.value)
  honest <- honest + (pvalues[1] < 0.05)
  hacked <- hacked + (min(pvalues) < 0.05)
}
rates <- data.frame(strategy = c("pre-specified test", "smallest of 4 analyses"),
                    false_positive_rate = c(honest, hacked) / 5000)
course$show_table(rates)

course$show_plot("p_hacking", function() {
  graphics::barplot(rates$false_positive_rate, names.arg = rates$strategy,
                    col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]]),
                    ylab = "false positive rate", main = "Nothing is going on in any experiment")
  graphics::abline(h = 0.05, lty = 2)
}, width = 6, height = 3.4)

#' **What you see.** The pre-specified test keeps its 5%; picking the best of
#' four roughly doubles it. A p-value describes the procedure that produced
#' it, and "try things until one works" does not have a 5% error rate. Decide
#' the analysis before seeing the [outcome](../../../docs/terms/outcome.md).
#'

#' ## 7. Two kinds of error, and many tests at once
#'
#' A test can go wrong in two directions, and there is a third problem when
#' you run many tests (eqs. (0.39)-(0.40)):
#'
#' $$\alpha = P(\text{reject } H_0 \mid H_0 \text{ true}), \qquad \beta = P(\text{do not reject } H_0 \mid H_0 \text{ false}), \qquad \mathrm{FWER} = 1 - (1 - \alpha)^{G}$$
#'
#' where $\alpha$ is the [significance level](../../../docs/terms/significance-level.md)
#' (the type I error rate), $\beta$ the type II error rate, $1 - \beta$ the
#' power, and FWER the
#' [family-wise error rate](../../../docs/terms/family-wise-error-rate.md): the
#' chance of at least one false positive among $G$ independent null tests.
#'
#' F3's library function `simulate$two_group_pvalues` already runs thousands
#' of t-tests, so each row of the table below comes from two calls: one with
#' no effect (the type I rate) and one with an effect of 1 SD (the power), at
#' $n = 15$ per group.

#+ fig_errors
null_pvalues <- simulate$two_group_pvalues(0, 15, 3000)
effect_pvalues <- simulate$two_group_pvalues(1, 15, 3000)

alphas <- c(0.20, 0.10, 0.05, 0.01, 0.001)
errors <- data.frame(alpha = alphas,
                     type_I_rate = sapply(alphas, function(a) mean(null_pvalues < a)),
                     power = sapply(alphas, function(a) mean(effect_pvalues < a)))
course$show_table(errors)

course$show_plot("errors", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(errors$type_I_rate, errors$power, type = "b", pch = 19,
                 col = plots$PALETTE[["purple"]], xlab = "false positive rate", ylab = "power",
                 main = "Stricter alpha: fewer false alarms, less power")
  graphics::text(errors$type_I_rate, errors$power, paste("alpha =", errors$alpha),
                 pos = 4, cex = 0.7)
  n_tests <- 1:100
  graphics::plot(n_tests, 1 - 0.95^n_tests, type = "l", lwd = 2, col = plots$PALETTE[["red"]],
                 xlab = "number of null tests G", ylab = "P(at least one p < 0.05)",
                 main = "FWER = 1 - 0.95^G")
}, width = 11, height = 3.8)

#' **What you see.** The type I rate equals $\alpha$ by construction, and
#' lowering $\alpha$ also lowers power. With 14 null tests the chance of at
#' least one false positive already passes 50%; with 20,000 genes it is
#' certain. That is why genomics controls the [false discovery rate](../../../docs/terms/false-discovery-rate.md) instead
#' (Benjamini and Hochberg 1995; Topic 8). And 0.05 is a convention, not a
#' law.
#'
#' F6, the last foundation, moves from one [variable](../../../docs/terms/variable.md) to the relationship
#' between two.
#'

#' ### Example 1: Does the interval still work on ugly data?
#'
#' The t-interval assumes the sample mean is roughly normal. Here is a
#' [skewed](../../../docs/terms/skewness.md)
#' ([log-normal](../../../docs/terms/log-normal-distribution.md)) population
#' whose true mean we know from the object's `mean` (eq. (0.26)).

#+ fig_skewed_population
skewed <- distributions$log_normal_model(median = 1, sigma_log = 1.2)
population_mean <- skewed$mean
draws <- skewed$draw(100000)

course$show_plot("skewed_population", function() {
  plots$hist_with_lines(draws[draws < 12], breaks = 80, col = plots$PALETTE[["purple"]],
                        lines = stats::setNames(population_mean,
                                                sprintf("true mean %.2f", population_mean)),
                        main = "A skewed population", xlab = "value")
}, width = 7, height = 3.4)

#' **Goal.** For $n$ = 5, 15, 50, 200, build 5,000 95% intervals with
#' `t_interval` and record how often they contain `population_mean`.

#+ example_1
sizes <- c(5, 15, 50, 200)
coverage <- numeric(4)
for (i in 1:4) {
  hits <- 0
  for (r in 1:5000) {
    if (t_interval(skewed$draw(sizes[i]))$contains(population_mean)) hits <- hits + 1
  }
  coverage[i] <- hits / 5000
}
course$show_table(data.frame(n = sizes, coverage = coverage))

#' **What you see.** Coverage well below 95% at small $n$ (about 80% at
#' $n = 5$), approaching 95% as $n$ grows: the
#' [CLT](../../../docs/terms/central-limit-theorem.md) at work.
#'
#' **Why.** With skewed data and small $n$ the sample mean is itself
#' skewed, so the symmetric interval misses too often, mostly on one side.
#' Remedies: analyse on the log scale, or use a
#' [bootstrap](../../../docs/terms/bootstrap.md) interval (Topic 5).
#'

#' ### Example 2: The p-value is not the probability you are wrong
#'
#' Suppose only 10% of the hypotheses a lab tests are true, and its
#' experiments have power 50%. This is the F2 screening test in disguise:
#' "has the disease" becomes "the effect is real", and "tests positive"
#' becomes "p < 0.05".
#'
#' **Goal.** Use `probability$screening_test` from the library with
#' prevalence 0.1, sensitivity 0.5 (the power) and [specificity](../../../docs/terms/sensitivity-and-specificity.md) 0.95 (one minus
#' $\alpha$). Among the significant results (`positive`), what fraction are
#' null (not `diseased`)?

#+ example_2
experiments <- probability$screening_test(20000, prevalence = 0.1, sensitivity = 0.5,
                                          specificity = 0.95)
significant <- experiments[experiments$positive, ]
cat("significant results:", nrow(significant), "\n")
cat(sprintf("fraction of significant results that are null: %.3f\n",
            mean(!significant$diseased)))

#' **What you see.** About 47% of "significant" findings are false,
#' matching $\alpha(1-\pi)/[\alpha(1-\pi) + (1-\beta)\pi] = 0.045/0.095$
#' (Topic 6, eq. (6.4)).
#'
#' **Why.** $p < 0.05$ controls $P(\text{significant} \mid H_0)$, not
#' $P(H_0 \mid \text{significant})$. With low prior plausibility and modest
#' power, nearly half of significant findings are false: the screening-test
#' result of F2 again, with the same function doing the work. Ioannidis (2005)
#' and Colquhoun (2014) make this argument in full.
#'

#' ### Example 3: Optional stopping
#'
#' A common practice: test after every 5 new samples per group and stop as
#' soon as $p < 0.05$ (or at 100 per group).
#'
#' **Goal.** Simulate 2,000 such studies with **no** real effect and
#' report the fraction that end "significant".
#'
#' **Hints.** `c(x, stats::rnorm(5))` adds 5 values to a group. A `while`
#' loop repeats as long as its condition is TRUE; `break` leaves it early.

#+ example_3
stopped_significant <- 0
for (r in 1:2000) {
  x <- stats::rnorm(5)
  y <- stats::rnorm(5)
  while (length(x) <= 100) {
    if (stats::t.test(x, y, var.equal = TRUE)$p.value < 0.05) {
      stopped_significant <- stopped_significant + 1
      break
    }
    x <- c(x, stats::rnorm(5))
    y <- c(y, stats::rnorm(5))
  }
}
cat(sprintf("false positive rate with optional stopping: %.3f\n", stopped_significant / 2000))

#' **What you see.** Far more than 5% (around 20 to 25%).
#'
#' **Why.** Each look is another chance to cross 0.05 by luck; 20 looks push
#' the error rate to 20% or more (Armitage et al. 1969 worked out the
#' numbers), and unlimited looks guarantee significance eventually. Fix the
#' sample size in advance, or use a design built for interim looks.
#'

#' ## What to take away
#'
#' 1. A 95% CI is a **procedure** that captures the truth 95% of the time.
#' 2. Read the **width**: "not significant" can mean "small" or "unknown".
#' 3. A p-value is $P(\text{data this extreme} \mid H_0)$, never
#'    $P(H_0 \mid \text{data})$.
#' 4. Many kinds of p-value exist; each has assumptions.
#' 5. Flexibility (p-hacking, optional stopping) destroys the error rate.
#' 6. $\alpha$ trades against power; many tests need multiplicity control.
#' 7. In R: an object made of values and small functions (the interval) keeps
#'    a result and its questions together; library functions from earlier
#'    notebooks (`two_group_pvalues`, `screening_test`) answer new questions
#'    with one call.
#'
#' ## Sources
#'
#' - Altman DG, Bland JM (1995). Absence of evidence is not evidence of absence. *BMJ* 311:485. [doi](https://doi.org/10.1136/bmj.311.7003.485)
#' - Armitage P, McPherson CK, Rowe BC (1969). Repeated significance tests on accumulating data. *Journal of the Royal Statistical Society A* 132(2):235-244. [doi](https://doi.org/10.2307/2343787)
#' - Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57(1):289-300. [doi](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
#' - Colquhoun D (2014). An investigation of the false discovery rate and the misinterpretation of p-values. *Royal Society Open Science* 1(3):140216. [doi](https://doi.org/10.1098/rsos.140216)
#' - Greenland S, et al. (2016). Statistical tests, P values, confidence intervals, and power: a guide to misinterpretations. *European Journal of Epidemiology* 31:337-350. [doi](https://doi.org/10.1007/s10654-016-0149-3)
#' - Ioannidis JPA (2005). Why most published research findings are false. *PLoS Medicine* 2(8):e124. [doi](https://doi.org/10.1371/journal.pmed.0020124)
#' - Phipson B, Smyth GK (2010). Permutation P-values should never be zero: calculating exact P-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular Biology* 9:39. [doi](https://doi.org/10.2202/1544-6115.1585)
#' - Simmons JP, Nelson LD, Simonsohn U (2011). False-positive psychology: undisclosed flexibility in data collection and analysis allows presenting anything as significant. *Psychological Science* 22(11):1359-1366. [doi](https://doi.org/10.1177/0956797611417632)
#'
#' **Next:** [F6 Connecting variables](F6_connecting_variables.nb.html).
