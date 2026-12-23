#' ---
#' title: "Module 09 - Power, sample size, and design"
#' output: html_notebook
#' ---
#'

#' # Module 09: Power, sample size, and design
#'
#' **Curriculum link:** Topic 9, equations (9.1)-(9.10)
#' ([Topic 9](../../../docs/topics/topic-9-power-sample-size-and-design-optimisation.md))
#' **Assumes:** `01`, `04`, `06`, `07`, `08`.
#' **Reading order:** step 18 of 74, about 90 minutes.
#'
#' **Next:** [Module 10 Correlation and dependence](10_correlation_and_dependence.nb.html).
#'

#' ## Where we are
#'
#' Module 08 ended with a list of genes. How long that list could ever be was
#' decided before any data existed: with 8 samples per group the screen found
#' most of the real genes, and with 4 per group the same screen finds far
#' fewer. The chance that an experiment detects an effect that is really
#' there is its [power](../../../docs/terms/power.md), $1 - \beta$ (F5 met it
#' next to $\alpha$). It depends on three things known before the experiment:
#' how big the effect is, how noisy the measurements are, and the design (how
#' many samples, paired or not, donors or cells, replicates or reads).
#'
#' This module computes power three ways. First by simulation, which always
#' works: make many fake experiments with the effect built in and count how
#' often the test finds it. Then by formula, which turns the same curve into a
#' sample-size rule. Then for the design choices biologists actually face.
#' Each calculation becomes a library function, so later modules, and your own
#' experiments, can be planned in one line.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | power by simulation, eq. (9.10) | a function that takes another function as an argument; `...` |
#' | power and sample size by formula, eqs. (9.1)-(9.4) | the noncentral t, `stats::pt(..., ncp = )`; `stats::power.t.test` to check |
#' | why "observed power" adds nothing | |
#' | pairing gains and the cost of nested (clustered) measurements, eqs. (9.5)-(9.6) | |
#' | donors versus cells on a budget, eq. (9.7) | |
#' | replicates versus sequencing depth, eqs. (9.8)-(9.9) | a power heatmap |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
design <- course$library("design")
simulate <- course$library("simulate")
testing <- course$library("testing")

course$setup("09_power_and_sample_size")
set.seed(9)

#' ## 1. Power is a rate you can simulate
#'
#' Take the simplest experiment: two groups of $n$ mice and a true difference
#' of $d$ [standard deviations](../../../docs/terms/standard-deviation.md) between them ($d = 0.8$ is what Cohen 1992 calls
#' a large effect). Run it once and the [t-test](../../../docs/terms/t-test.md) either rejects $H_0$ or it does
#' not. Run it thousands of times on the computer, with the effect built in,
#' and the share of rejections is the power (eq. (9.10)):
#'
#' $$\widehat{\text{power}} = \frac{1}{B}\sum_{b=1}^{B}\mathbb{1}\{\text{analysis of simulated dataset } b \text{ rejects}\}$$
#'
#' where $B$ is the number of simulated datasets and $\mathbb{1}\{\cdot\}$ is
#' 1 when the analysis rejects and 0 when it does not. The answer is itself an
#' estimate from $B$ tries, so it has a Monte Carlo [standard error](../../../docs/terms/standard-error.md),
#' $\sqrt{\widehat{\text{power}}\,(1 - \widehat{\text{power}})/B}$ (Topic 40).
#'
#' The library function below does not know what the experiment is. It is
#' handed a function, `one_experiment`, that simulates and analyses one
#' dataset and returns its p-value, and it simply calls it `n_simulations`
#' times. Any extra named arguments (`n = 10, d = 0.8`) are collected by `...`
#' and passed on to `one_experiment`. That is what makes it reusable: section
#' 7 hands it a single-cell experiment instead.
#'
#' One R detail: R accepts the start of an argument's name, so `n = 10` would
#' be taken as `n_simulations = 10`. Arguments placed after `...` must be
#' written in full, so `n_simulations` and `alpha` come last and the settings
#' for the experiment can be called anything.

#+ simulated_power_function
# Saved in the course library as biostat/design.R
# Power by simulation (eq. (9.10)): the share of simulated experiments whose
# p-value is below alpha.
#   one_experiment  a function one_experiment(...) that simulates one dataset
#                   with the effect built in, analyses it and returns its p-value
#   ...             named arguments for one_experiment (n = 10, d = 0.8, ...)
#   n_simulations   how many experiments to simulate (give it by its full name)
# Returns c(power, mcse): the estimate and its Monte Carlo standard error.
simulated_power <- function(one_experiment, ..., n_simulations = 1000, alpha = 0.05) {
  pvalues <- vapply(seq_len(n_simulations), function(i) one_experiment(...), numeric(1))
  power <- mean(pvalues < alpha)
  c(power = power, mcse = sqrt(power * (1 - power) / n_simulations))
}

#' `vapply(seq_len(B), f, numeric(1))` calls `f` once for each of the numbers
#' 1 to $B$ and collects the results, each one number. The experiment itself
#' is a small function: two groups of $n$ Normal values, the treated group
#' shifted by $d$, compared with a pooled t-test.

#+ fig_simulated_power
two_group_experiment <- function(n, d) {
  control <- stats::rnorm(n, 0, 1)
  treated <- stats::rnorm(n, d, 1)
  stats::t.test(treated, control, var.equal = TRUE)$p.value
}

result <- simulated_power(two_group_experiment, n = 10, d = 0.8, n_simulations = 2000)
cat(sprintf("n = 10 per group, d = 0.8: simulated power %.3f (Monte Carlo SE %.3f)\n",
            result[["power"]], result[["mcse"]]))

sizes <- seq(4, 40, by = 4)
simulated <- t(sapply(sizes, function(n) simulated_power(two_group_experiment, n = n, d = 0.8, n_simulations = 2000)))

course$show_plot("simulated_power", function() {
  graphics::plot(sizes, simulated[, "power"], pch = 19, col = plots$PALETTE[["blue"]], ylim = c(0, 1),
                 xlab = "n per group", ylab = "power",
                 main = "d = 0.8: the chance of a significant result grows with n")
  graphics::arrows(sizes, simulated[, "power"] - 1.96 * simulated[, "mcse"],
                   sizes, simulated[, "power"] + 1.96 * simulated[, "mcse"],
                   angle = 90, code = 3, length = 0.04, col = plots$PALETTE[["blue"]])
  graphics::abline(h = 0.8, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::legend("bottomright", bty = "n", pch = c(19, NA), lty = c(NA, 2),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["grey"]]),
                   legend = c("simulated, 2,000 experiments each", "80% power"))
})

#' **What you see.** With 10 mice per group a large effect is found in only
#' about 4 experiments out of 10; it takes about 26 per group to reach the
#' usual 80%. Each point is the share of 2,000 simulated experiments that
#' rejected, with a 95% band for its [Monte Carlo](../../../docs/terms/monte-carlo-simulation.md) error.
#'

#' ## 2. The same curve from a formula
#'
#' Simulation always works but is slow and a little noisy. For this simple
#' design the curve has a formula. Under $H_0$ the t statistic is centred at
#' 0; with a true difference it is centred at $d\sqrt{n/2}$, the difference
#' divided by its standard error. Power is the share of that shifted
#' distribution beyond the cut-off (eq. (9.1)):
#'
#' $$1 - \beta \approx \Phi\!\left( \frac{\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right), \qquad d = \frac{\delta}{\sigma}$$
#'
#' where $\delta$ is the true difference, $\sigma$ the SD, $\Phi$ the normal
#' CDF and $z_{1-\alpha/2}$ its cut-off (1.96). This ignores the far tail on
#' the wrong side, which is tiny. The exact version (eq. (9.4)) replaces the
#' normal by the [t distribution](../../../docs/terms/t-distribution.md) with $2n - 2$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) and the
#' shifted centre by a **noncentral t** with noncentrality
#' $\lambda = d\sqrt{n/2}$; `stats::pt` takes it as `ncp`. Turning the
#' formula round gives the sample size for a target power (eqs. (9.2)-(9.3)):
#'
#' $$n = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2}{d^{2}} \approx \frac{16}{d^2} \text{ per group}$$
#'
#' where 16 is $2(1.96 + 0.84)^2$, the value for 80% power at $\alpha = 0.05$
#' (Lehr 1992).

#+ power_functions
# Saved in the course library as biostat/design.R
# Power of a two-sided, two-sample t-test with n per group and true
# standardised difference d (eq. (9.4)): the share of the noncentral t beyond
# the two critical values.
power_two_groups <- function(d, n, alpha = 0.05) {
  df <- 2 * n - 2
  critical <- stats::qt(1 - alpha / 2, df)
  centre <- d * sqrt(n / 2)
  stats::pt(critical, df, ncp = centre, lower.tail = FALSE) + stats::pt(-critical, df, ncp = centre)
}

# The smallest n per group whose exact power (power_two_groups) reaches
# `power`; the normal formula (9.2) gives the starting point.
sample_size_two_groups <- function(d, power = 0.8, alpha = 0.05) {
  guess <- 2 * (stats::qnorm(1 - alpha / 2) + stats::qnorm(power))^2 / d^2
  n <- max(2, floor(guess) - 2)
  while (power_two_groups(d, n, alpha) < power) n <- n + 1
  n
}

#' `sample_size_two_groups` starts just below the normal-formula answer and
#' counts up until the exact power reaches the target: a `while` loop runs for
#' as long as its condition is true. Below, the formula curves are drawn over
#' the simulated points of section 1, and the table checks the library
#' against `stats::power.t.test`.

#+ fig_power_curves
grid <- 3:60
course$show_plot("power_curves", function() {
  graphics::plot(NULL, xlim = range(grid), ylim = c(0, 1), xlab = "n per group", ylab = "power",
                 main = "Exact power (lines) agrees with simulation (points)")
  effect_colours <- c("0.5" = plots$PALETTE[["red"]], "0.8" = plots$PALETTE[["orange"]], "1.2" = plots$PALETTE[["blue"]])
  for (d in c(0.5, 0.8, 1.2)) {
    graphics::lines(grid, power_two_groups(d, grid), col = effect_colours[[as.character(d)]], lwd = 2)
  }
  graphics::points(sizes, simulated[, "power"], pch = 21, bg = plots$PALETTE[["orange"]])
  graphics::abline(h = 0.8, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::legend("bottomright", bty = "n", lwd = c(2, 2, 2, NA), pch = c(NA, NA, NA, 21),
                   col = c(effect_colours, "black"), pt.bg = plots$PALETTE[["orange"]],
                   legend = c("d = 0.5", "d = 0.8", "d = 1.2", "simulated (d = 0.8)"))
})

effect_sizes <- c(0.5, 0.8, 1.2, 2.0)
course$show_table(data.frame(
  d = effect_sizes,
  rule_16_over_d2 = 16 / effect_sizes^2,
  library_exact_n = sapply(effect_sizes, sample_size_two_groups),
  power_t_test_n = sapply(effect_sizes, function(d) stats::power.t.test(delta = d, sd = 1, power = 0.8)$n)
), digits = 1)

#' **What you see.** The exact curve for $d = 0.8$ runs through the simulated
#' points. A large effect needs 26 per group for 80% power and a medium one
#' ($d = 0.5$) needs 64; the 16/$d^2$ rule is within one or two of the exact
#' answer, and `power.t.test` agrees (it reports the unrounded $n$).
#'
#' One picture summarises what a design can see. Each square below is the
#' power for one [effect size](../../../docs/terms/effect-size.md) and one $n$:

#+ fig_power_map
effects <- c(0.2, 0.5, 0.8, 1.2, 1.5, 2.0, 3.0)
group_sizes <- c(3, 4, 5, 6, 8, 10, 15, 20, 30, 50)
power_map <- outer(effects, group_sizes, power_two_groups)
viridis <- c("#440154", "#21908C", "#FDE725")
course$show_plot("power_map", function() {
  plots$heatmap(100 * power_map, row_labels = sprintf("d = %.1f", effects), column_labels = group_sizes,
                colours = viridis, zlim = c(0, 100), annotate = TRUE, number_format = "%.0f%%",
                main = "Power of a two-group t-test (columns: n per group)", key_label = "power (%)")
}, width = 8, height = 3.8)

#' `outer(effects, group_sizes, power_two_groups)` calls the function for
#' every pair of an effect and a group size and returns the matrix.
#'
#' **What you see.** Experiments with 3 to 6 animals per group sit in the left
#' columns. They are common: across 703 physiology papers, the smallest group
#' in a figure had a median of 4 [independent observations](../../../docs/terms/independence-of-observations.md), and half of the
#' papers had 3 to 6 (Weissgerber et al. 2015). With 6 per group only effects
#' of about 2 standard deviations are found reliably (88% of the time); with 3
#' per group even $d = 2$ is found less than half the time, and $d = 1.2$ one
#' time in five.
#'

#' ## 3. "Observed power" adds nothing
#'
#' Papers sometimes report "post-hoc" power, computed by plugging the observed
#' effect into the formula. It is a fixed function of the
#' [p-value](../../../docs/terms/p-value.md): turn $p$ into its [z-score](../../../docs/terms/standard-normal-and-z-score.md) and the
#' observed power follows, with nothing new in it. The curve below is that
#' function, using the normal version of eq. (9.1).

#+ fig_observed_power
pvalues <- seq(0.001, 0.5, length.out = 200)
z_observed <- stats::qnorm(1 - pvalues / 2)
observed_power <- stats::pnorm(z_observed - 1.96) + stats::pnorm(-z_observed - 1.96)
course$show_plot("observed_power", function() {
  graphics::plot(pvalues, observed_power, type = "l", lwd = 2, col = plots$PALETTE[["purple"]],
                 xlab = "p-value", ylab = "'observed power'",
                 main = "p = 0.05 always gives an observed power of 0.5")
  graphics::abline(v = 0.05, lty = 3, col = plots$PALETTE[["grey"]])
}, width = 6.5, height = 3.3)

#' **What you see.** One p-value, one observed power: it restates the result
#' and cannot explain a non-significant one (Hoenig and Heisey 2001). Plan
#' power before the experiment, from an effect that would matter
#' scientifically.
#'

#' ## 4. Pairing gains, nested measurements cost
#'
#' The design changes the noise, and with it the sample size. Module 04
#' showed (eq. (4.3)) that the difference of two measurements on the same
#' mouse has [variance](../../../docs/terms/variance.md) $2\sigma^2(1 - r)$, where $r$ is the [correlation](../../../docs/terms/correlation.md) between
#' the two measurements. A paired design therefore needs (eq. (9.5))
#'
#' $$n_{\text{pairs}} = \frac{\big(z_{1-\alpha/2}+z_{1-\beta}\big)^2 \cdot 2(1-r)\sigma^2}{\delta^2},$$
#'
#' which is the per-group $n$ of an unpaired design times $(1 - r)$.
#' Nested measurements work the other way. Module 01 showed that $m$ measurements on
#' one unit, with [intraclass correlation](../../../docs/terms/intraclass-correlation.md) $\rho$, count as
#' only $m / [1 + (m-1)\rho]$ independent ones, so (eq. (9.6))
#'
#' $$n_{\text{clustered}} = n_{\text{indep}} \times \big[1 + (m-1)\rho\big]$$
#'
#' measurements are needed, where the bracket is the
#' [design effect](../../../docs/terms/design-effect.md) from the library.
#' Dividing by $m$ gives the number of units. As $m$ grows, the units needed
#' fall towards $n_{\text{indep}} \times \rho$ and never below it: extra cells
#' cannot replace mice.

#+ fig_pairing_and_clustering
n_independent <- sample_size_two_groups(0.8)
correlations <- seq(0, 0.9, length.out = 50)
cells_per_mouse <- unique(round(10^seq(0, 3, length.out = 40)))
rho <- 0.2
mice_needed <- n_independent * design$design_effect(cells_per_mouse, rho) / cells_per_mouse

course$show_plot("pairing_and_clustering", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(correlations, n_independent * (1 - correlations), type = "l", lwd = 2,
                 col = plots$PALETTE[["green"]], ylim = c(0, n_independent * 1.05),
                 xlab = "correlation r between the two measurements", ylab = "pairs needed",
                 main = "Pairing: (1 - r) times the unpaired n")
  graphics::abline(h = n_independent, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::legend("bottomleft", bty = "n", lty = 2, col = plots$PALETTE[["grey"]],
                   legend = "unpaired: n per group")
  graphics::plot(cells_per_mouse, mice_needed, type = "l", lwd = 2, log = "x", col = plots$PALETTE[["orange"]],
                 ylim = c(0, max(mice_needed)), xlab = "cells measured per mouse, m",
                 ylab = "mice needed per group", main = sprintf("Clustering (rho = %.1f): cells cannot replace mice", rho))
  graphics::abline(h = n_independent * rho, lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topright", bty = "n", lty = 2, col = plots$PALETTE[["red"]],
                   legend = sprintf("floor: n x rho = %.1f", n_independent * rho))
}, width = 11, height = 3.8)

#' **What you see.** With $d = 0.8$ an unpaired design needs 26 mice per
#' group. Measuring each mouse before and after with $r = 0.8$ cuts that to
#' about 5 pairs. Measuring many cells per mouse helps only up to a point:
#' with $\rho = 0.2$ no number of cells brings the mice needed below about 5
#' per group.
#'
#' The pairing formula is an approximation, so we check it by simulation
#' with the library's `paired_measurements` (F3) and a paired t-test:

#+ paired_check
paired_experiment <- function(n_pairs, d, correlation) {
  pair <- simulate$paired_measurements(n_pairs, 1, correlation, effect = d)
  stats::t.test(pair$after, pair$before, paired = TRUE)$p.value
}

for (pairs in 5:7) {
  result <- simulated_power(paired_experiment, n_pairs = pairs, d = 0.8, correlation = 0.8, n_simulations = 4000)
  cat(sprintf("%d pairs, r = 0.8: simulated power %.2f (+/- %.2f)\n", pairs,
              result[["power"]], 1.96 * result[["mcse"]]))
}

#' **What you see.** The formula's 5 pairs give about 60% power, not 80%:
#' with so few pairs the t distribution has only 4 degrees of freedom and its
#' heavy tails cost power. Two more pairs restore it. With small numbers,
#' check a formula's answer by simulation or use the exact t version.
#'

#' ## 5. More donors or more cells, on a budget
#'
#' Single-cell studies pay twice: for every donor (recruitment, a sample, a
#' library) and for every cell sequenced. With $n$ donors and $m$ cells each,
#' the cost is $n(c_{\text{donor}} + m\,c_{\text{cell}})$ (eq. (44.2)) and
#' the variance of the mean is $\sigma_b^2/n + \sigma_e^2/(nm)$ (eq. (1.5),
#' `design$variance_of_grand_mean`). For a fixed budget the variance is
#' smallest at (eq. (9.7))
#'
#' $$m^{*} = \sqrt{\frac{\sigma_e^2}{\sigma_b^2}\cdot\frac{c_{\text{donor}}}{c_{\text{cell}}}}$$
#'
#' where $\sigma_b^2$ is the between-donor and $\sigma_e^2$ the within-donor
#' variance, and $c_{\text{donor}}$, $c_{\text{cell}}$ the costs of one donor
#' and one cell. Expensive donors or noisy cells push $m^*$ up; a large
#' donor-to-donor variance pushes it down.

#+ best_cells_function
# Saved in the course library as biostat/design.R
# Cells per donor that make the variance of the mean smallest for a fixed
# budget (eq. (9.7)).
best_cells_per_donor <- function(var_between, var_within, cost_donor, cost_cell) {
  sqrt(var_within / var_between * cost_donor / cost_cell)
}

#+ fig_donors_vs_cells
budget <- 50000
cost_donor <- 1000
cost_cell <- 2
var_between <- 0.2
var_within <- 4
m <- 1:1000
donors <- budget / (cost_donor + m * cost_cell)
variance <- design$variance_of_grand_mean(donors, m, sqrt(var_between), sqrt(var_within))
m_star <- best_cells_per_donor(var_between, var_within, cost_donor, cost_cell)

course$show_plot("donors_vs_cells", function() {
  graphics::plot(m, variance, type = "l", lwd = 2, log = "x", col = plots$PALETTE[["blue"]],
                 xlab = "cells per donor, m (budget fixed at 50,000)", ylab = "variance of the estimate",
                 main = sprintf("The optimum: %.0f cells x %.0f donors", m_star,
                                budget / (cost_donor + m_star * cost_cell)))
  graphics::abline(v = m_star, lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topright", bty = "n", lty = 2, col = plots$PALETTE[["red"]],
                   legend = sprintf("m* = %.0f cells per donor", m_star))
})

#' **What you see.** A flat-bottomed curve. Around 100 cells per donor is
#' best here (with about 42 donors); 30 or 300 cells per donor cost only about
#' 20% more variance, while 1,000 cells per donor doubles it by spending the
#' budget on cells and leaving too few donors.
#'

#' ## 6. Replicates or sequencing depth in RNA-seq
#'
#' For a gene with mean count $\mu$ and [dispersion](../../../docs/terms/dispersion.md) $\phi$
#' (the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) of F3 and Topic 4), the log fold change between two
#' groups of $n$ has variance (eq. (9.8))
#'
#' $$\operatorname{Var}(\hat\lambda) \approx \frac{2}{n}\left(\frac{1}{\mu} + \phi\right)$$
#'
#' where $\hat\lambda$ is the estimated [log fold change](../../../docs/terms/fold-change-and-log-fold-change.md).
#' The $1/\mu$ part is counting noise and shrinks with sequencing depth; the
#' $\phi$ part is real biological variation between samples and does not.
#' Power follows as in eq. (9.1), and turning it round gives the replicates
#' needed (eq. (9.9)):
#'
#' $$n \approx \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \left(\tfrac{1}{\mu} + \phi\right)}{\lambda^2}.$$

#+ rnaseq_functions
# Saved in the course library as biostat/design.R
# Approximate power to detect a fold change for a negative binomial gene
# (eq. (9.8)): the log fold change over its standard error
# sqrt((2 / n) (1 / mu + phi)), compared with the normal cut-off.
rnaseq_power <- function(n_per_group, mean_count, dispersion, fold_change, alpha = 0.05) {
  se <- sqrt(2 / n_per_group * (1 / mean_count + dispersion))
  z <- stats::qnorm(1 - alpha / 2)
  shift <- log(fold_change) / se
  stats::pnorm(shift - z) + stats::pnorm(-shift - z)
}

# Replicates per group for the target power (eq. (9.9)), rounded up.
rnaseq_sample_size <- function(mean_count, dispersion, fold_change, power = 0.8, alpha = 0.05) {
  z_sum <- stats::qnorm(1 - alpha / 2) + stats::qnorm(power)
  ceiling(2 * z_sum^2 * (1 / mean_count + dispersion) / log(fold_change)^2)
}

#+ fig_depth_vs_replicates
depths <- 10^seq(-0.5, 3, length.out = 200)
replicates <- c(3, 4, 6, 8, 10, 15, 20)
mean_counts <- c(1, 3, 10, 30, 100, 300, 1000)
grid_power <- outer(replicates, mean_counts, function(n, mu) rnaseq_power(n, mu, 0.1, 1.5))

course$show_plot("depth_vs_replicates", function() {
  graphics::layout(matrix(1:2, nrow = 1), widths = c(1, 1.1))
  replicate_colours <- c(plots$PALETTE[["red"]], plots$PALETTE[["orange"]], plots$PALETTE[["blue"]], plots$PALETTE[["green"]])
  graphics::plot(NULL, xlim = range(depths), ylim = c(0, 1), log = "x",
                 xlab = "mean count of the gene (sequencing depth)", ylab = "power",
                 main = "Fold change 1.5, dispersion 0.1")
  for (k in 1:4) {
    graphics::lines(depths, rnaseq_power(c(3, 5, 10, 20)[k], depths, 0.1, 1.5), col = replicate_colours[k], lwd = 2)
  }
  graphics::abline(h = 0.8, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::legend("topleft", bty = "n", lwd = 2, col = replicate_colours, legend = paste("n =", c(3, 5, 10, 20)))
  plots$heatmap(100 * grid_power, row_labels = paste("n =", replicates), column_labels = mean_counts,
                colours = viridis, zlim = c(0, 100), annotate = TRUE, number_format = "%.0f%%",
                main = "Rows: replicates; columns: mean count", key_label = "power (%)")
}, width = 12, height = 3.9)

cat("replicates for 80% power at mean count 100:", rnaseq_sample_size(100, 0.1, 1.5), "\n")

#' **What you see.** Every curve levels off: once a gene has about 100 reads,
#' $1/\mu$ is small next to $\phi$ and more depth buys little (in a real
#' cell-line experiment, reads beyond 10 million per sample added little
#' power, while replicates always helped; Liu et al. 2014). The ceiling is set
#' by the replicates. With 3 per group no depth gives more than about 35%
#' power for a 1.5-fold change; 10 per group reach about 80% for
#' well-expressed genes, and eq. (9.9) asks for 11. A yeast experiment with 48
#' replicates per condition agrees: with 3 replicates most tools found only
#' 20% to 40% of the changed genes, and the authors advise at least 6, or 12
#' when small changes matter (Schurch et al. 2016).
#'

#' ### Example 1: The 16/d^2 rule
#'
#' **Goal.** Use the rule to find $n$ per group for $d = 1$ and $d = 2$,
#' then check the exact power at that $n$ with `power_two_groups`.

#+ example_1
for (d in c(1, 2)) {
  n <- ceiling(16 / d^2)
  cat(sprintf("d = %.0f: n = %d per group, exact power %.3f\n", d, n, power_two_groups(d, n)))
}

#' **What you see.** 16 and 4 per group. At 16 the exact power is
#' 78%, just short of 80%; at 4 it is only 66%.
#'
#' **Why.** The rule uses the [normal distribution](../../../docs/terms/normal-distribution.md). With 4 per group
#' the t-test has only 6 degrees of freedom, and the t distribution's heavier
#' tails cost real power. For small $n$, add one or two, or let
#' `sample_size_two_groups` count up exactly (it says 6).
#'

#' ## 7. Simulation for a design no formula covers
#'
#' Real designs are often messier than the formulas: cells nested in donors,
#' a [pseudobulk](../../../docs/terms/pseudobulk.md) test, a particular number of cells. Simulation handles them
#' with the same function as section 1. One experiment: two groups of donors,
#' each donor with its own level (SD 0.45) and cells around it (SD 0.9, so
#' $\rho = 0.2$), the treated donors shifted by 0.6; the analysis is the
#' pseudobulk t-test of Module 01 (`testing$unit_level_ttest`), which averages
#' each donor's cells first.

#+ fig_single_cell_power
single_cell_experiment <- function(donors, cells, shift, sd_between = 0.45, sd_within = 0.9) {
  control <- simulate$clustered_sample(donors, cells, sd_between, sd_within)
  treated <- simulate$clustered_sample(donors, cells, sd_between, sd_within, mean = shift)
  values <- c(control$values, treated$values)
  units <- c(control$unit, treated$unit + donors)
  groups <- rep(c("control", "treated"), each = donors * cells)
  testing$unit_level_ttest(values, units, groups)
}

donor_counts <- c(3, 4, 6, 10)
cell_counts <- c(10, 50, 500)
single_cell_grid <- sapply(cell_counts, function(m) sapply(donor_counts, function(n)
  simulated_power(single_cell_experiment, donors = n, cells = m, shift = 0.6, n_simulations = 400)[["power"]]))

course$show_plot("single_cell_power", function() {
  plots$heatmap(100 * single_cell_grid, row_labels = paste(donor_counts, "donors"),
                column_labels = paste(cell_counts, "cells"), colours = viridis, zlim = c(0, 100),
                annotate = TRUE, number_format = "%.0f%%", main = "Simulated power, pseudobulk t-test",
                key_label = "power (%)")
}, width = 6, height = 3.6)

#' **What you see.** Power climbs down the rows, with more donors. Across the
#' columns it rises a little from 10 to 50 cells and then stops: 500 cells
#' per donor are worth about the same as 50. About 10 donors per group, with
#' 50 or more cells each, come close to 80% power here. Each square is 400
#' simulated experiments analysed exactly as planned, which is the honest way
#' to plan any design.
#'

#' ### Example 2: Cells or donors?
#'
#' **Goal.** With 4 donors per group, simulate the power for 10, 50 and
#' 500 cells per donor, using `single_cell_experiment` from section 7.

#+ example_2
for (m in c(10, 50, 500)) {
  result <- simulated_power(single_cell_experiment, donors = 4, cells = m, shift = 0.6, n_simulations = 400)
  cat(sprintf("%d cells per donor: power %.2f\n", m, result[["power"]]))
}

#' **What you see.** Power rises a little from 10 to 50 cells and not
#' at all from 50 to 500; with 4 donors it stays near 30%.
#'
#' **Why.** As eq. (1.5) says, more cells shrink only the
#' within-donor term $\sigma_e^2/(nm)$. The between-donor term $\sigma_b^2/n$
#' stays, and only more donors reduce it.
#'

#' ### Example 3: How many pairs?
#'
#' **Goal.** A before/after measurement has $r = 0.6$. Use eq. (9.5),
#' with the unpaired $n$ from `sample_size_two_groups`, to find the pairs
#' needed for $d = 0.8$; then check the power by simulation with
#' `paired_experiment`.

#+ example_3
pairs <- ceiling(sample_size_two_groups(0.8) * (1 - 0.6))
result <- simulated_power(paired_experiment, n_pairs = pairs, d = 0.8, correlation = 0.6, n_simulations = 4000)
cat(sprintf("%d pairs: simulated power %.2f\n", pairs, result[["power"]]))

#' **What you see.** 11 pairs, with simulated power of about 75%:
#' a little short of 80%.
#'
#' **Why.** Eq. (9.5) is a normal approximation; with 11 pairs the
#' t-test has 10 degrees of freedom, which still costs a little power, and
#' one more pair reaches 80%. Even so, pairing with $r = 0.6$ needs fewer
#' than half of the 26 mice per group.
#'

#' ## What to take away
#'
#' 1. Power is the share of experiments that detect a real effect. Simulation
#'    (9.10) gives it for any design; formulas (9.1)-(9.4) give it for simple ones.
#' 2. About $16/d^2$ per group for 80% power: a large effect needs 26, and
#'    3 to 6 animals per group detect only very large effects.
#' 3. "Observed power" restates the p-value; plan power before the experiment.
#' 4. Pairing multiplies the needed $n$ by $(1 - r)$; nesting (cells within
#'    donors) multiplies the measurements by the design effect, and cells never
#'    replace donors.
#' 5. On a budget, use eq. (9.7) for cells per donor; in RNA-seq, depth
#'    plateaus and replicates do not.
#'
#' ## Sources
#'
#' - Cohen J (1992). A power primer. *Psychological Bulletin* 112(1):155-159. [doi](https://doi.org/10.1037/0033-2909.112.1.155)
#' - Hoenig JM, Heisey DM (2001). The abuse of power: the pervasive fallacy of power calculations for data analysis. *The American Statistician* 55(1):19-24. [doi](https://doi.org/10.1198/000313001300339897)
#' - Lehr R (1992). Sixteen S-squared over D-squared: a relation for crude sample size estimates. *Statistics in Medicine* 11(8):1099-1102. [doi](https://doi.org/10.1002/sim.4780110811)
#' - Liu Y, Zhou J, White KP (2014). RNA-seq differential expression studies: more sequence or more replication? *Bioinformatics* 30(3):301-304. [doi](https://doi.org/10.1093/bioinformatics/btt688)
#' - Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
#' - Weissgerber TL, Milic NM, Winham SJ, Garovic VD (2015). Beyond bar and line graphs: time for a new data presentation paradigm. *PLoS Biology* 13(4):e1002128. [doi](https://doi.org/10.1371/journal.pbio.1002128)
#'
#' **Next:** [Module 10 Correlation and dependence](10_correlation_and_dependence.nb.html).
