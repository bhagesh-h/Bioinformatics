#' ---
#' title: "Module 10 - Correlation and dependence"
#' output: html_notebook
#' ---
#'

#' # Module 10: Correlation and dependence
#'
#' **Curriculum link:** Topic 10, equations (10.1)-(10.12)
#' ([Topic 10](../../../docs/topics/topic-10-correlation-and-dependence.md))
#' **Assumes:** `F6`, `05`, `09`.
#' **Reading order:** step 19 of 74, about 120 minutes.
#'
#' **Next:** [Module 11 Linear models](11_linear_models.nb.html).
#'

#' ## Where we are
#'
#' Modules 06-09 compared groups: treated against control, one gene at a
#' time. Many questions are about two measurements that vary together. Does a
#' transcription factor's expression rise with its target's? Does a cheap new
#' assay agree with the old one? Which of 30 genes move as a module?
#'
#' F6 met the [correlation](../../../docs/terms/correlation.md) coefficient as covariance on a
#' $-1$ to $1$ scale. This module takes it apart: what it measures and what it
#' misses, how sure we can be of it, how to tell a direct link from one
#' passed through a third variable, why repeated measurements and method
#' comparisons need something else, and what happens with many genes at once.
#' The functions go into a new library file, `biostat/association.R`, and two
#' new plots into `biostat/plots.R`.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | Pearson's $r$, eqs. (10.1)-(10.2) | $r$ written from its formula, checked against `stats::cor` |
#' | [rank correlations](../../../docs/terms/rank-correlation.md): Spearman and Kendall's $\tau$, eq. (10.4) | `rank`; all pairs with `utils::combn` |
#' | a [confidence interval](../../../docs/terms/confidence-interval.md) for $r$, eq. (10.3) | `atanh`, `tanh` |
#' | [partial correlation](../../../docs/terms/precision-matrix-and-partial-correlation.md) and the precision matrix, eqs. (10.5)-(10.6) | `solve` |
#' | repeated measures and Simpson's paradox, eq. (10.7) | `ave` |
#' | agreement is not correlation: Bland-Altman and Lin's CCC, eqs. (10.8)-(10.9) | a Bland-Altman plot for the library |
#' | many genes at once: a clustered heatmap, shrinkage, eq. (10.10) | `stats::hclust` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
estimation <- course$library("estimation")

course$setup("10_correlation_and_dependence")
set.seed(10)

#' ## 1. One number for "moving together"
#'
#' Forty tissue samples, each with the expression of a transcription factor
#' and of a gene it regulates. When the factor is above its average, is the
#' target above its average too? The [covariance](../../../docs/terms/covariance.md) (F6) averages the
#' product of the two distances from the means; dividing by both standard
#' deviations puts it on a $-1$ to $1$ scale (eqs. (10.1)-(10.2)):
#'
#' $$\rho = \frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}, \qquad r = \frac{\sum_i (x_i-\bar x)(y_i - \bar y)}{\sqrt{\sum_i (x_i - \bar x)^2}\sqrt{\sum_i (y_i-\bar y)^2}}$$
#'
#' where $\rho$ is the correlation in the population, $r$ its estimate from
#' the $n$ pairs $(x_i, y_i)$, and $\bar x$, $\bar y$ the sample means. Each
#' product in the numerator is positive when a sample is on the same side of
#' both means and negative when it is on opposite sides; $r = 1$ means all
#' points lie on a rising straight line.

#+ pearson_function
# Saved in the course library as biostat/association.R
# Pearson's r (eq. (10.2)): the sum of the products of the distances from the
# two means, divided by the square roots of the two sums of squares.
pearson <- function(x, y) {
  dx <- x - mean(x)
  dy <- y - mean(y)
  sum(dx * dy) / sqrt(sum(dx^2) * sum(dy^2))
}

#+ fig_factor_and_target
factor_expression <- stats::rnorm(40, 8, 1)
target <- 2 + 0.7 * factor_expression + stats::rnorm(40, 0, 0.6)
cat(sprintf("r from the formula: %.4f\nstats::cor:         %.4f\n",
            pearson(factor_expression, target), stats::cor(factor_expression, target)))

course$show_plot("factor_and_target", function() {
  graphics::plot(factor_expression, target, pch = 19, cex = 0.8, col = plots$PALETTE[["blue"]],
                 xlab = "transcription factor (log expression)", ylab = "target gene (log expression)",
                 main = sprintf("Most samples sit in the matching quarters: r = %.2f",
                                pearson(factor_expression, target)))
  graphics::abline(v = mean(factor_expression), h = mean(target), lty = 3, col = plots$PALETTE[["grey"]])
}, width = 5.5, height = 4)

#' **What you see.** The dotted lines are the two means. Most samples lie
#' above both or below both, where the products are positive, so $r$ is
#' clearly positive (about 0.75).
#'

#' ## 2. What $r$ measures, and what it misses
#'
#' $r$ measures how well a *straight line* fits. A perfect curve that goes up
#' and then down can have $r = 0$, and one extreme point can make $r$ large on
#' its own. Two rank-based alternatives are steadier. **Spearman's** $r_s$ is
#' Pearson's $r$ computed on the ranks of the values. **Kendall's** $\tau$
#' looks at every pair of samples: a pair is *concordant* if $x$ and $y$ go
#' the same way between them and *discordant* if they go opposite ways
#' (eq. (10.4)):
#'
#' $$\tau = \frac{C - D}{\binom{n}{2}}, \qquad \operatorname{Var}_0(\tau) = \frac{2(2n+5)}{9n(n-1)}$$
#'
#' where $C$ and $D$ count the concordant and discordant pairs among all
#' $\binom{n}{2} = n(n-1)/2$ pairs, and $\operatorname{Var}_0$ is its [variance](../../../docs/terms/variance.md)
#' when there is no association. Both depend only on the order of the
#' values, so they measure any relationship that keeps going up (or down),
#' straight or not, and one wild value can move them only a little.

#+ rank_functions
# Saved in the course library as biostat/association.R
# Spearman's rank correlation: Pearson's r on the ranks.
spearman <- function(x, y) {
  pearson(rank(x), rank(y))
}

# Kendall's tau (eq. (10.4)): (concordant - discordant pairs) / all pairs.
kendall_tau <- function(x, y) {
  pairs <- utils::combn(length(x), 2)                  # every pair once, one per column
  agreement <- sign(x[pairs[1, ]] - x[pairs[2, ]]) * sign(y[pairs[1, ]] - y[pairs[2, ]])
  (sum(agreement > 0) - sum(agreement < 0)) / ncol(pairs)
}

#' `utils::combn(n, 2)` lists every pair of the numbers 1 to $n$ as the
#' columns of a matrix. A product of signs is $+1$ for a concordant pair and
#' $-1$ for a discordant one. Four datasets show what the three numbers see:

#+ fig_what_r_misses
x <- stats::runif(100, -2, 2)
outlier_x <- stats::rnorm(30)
outlier_y <- stats::rnorm(30)
outlier_x[1] <- 8
outlier_y[1] <- 8
datasets <- list("straight line" = list(x, 2 * x + stats::rnorm(100, 0, 0.8)),
                 "rising curve" = list(x, exp(1.5 * x) * exp(stats::rnorm(100, 0, 0.1))),
                 "U-shape" = list(x, x^2 + stats::rnorm(100, 0, 0.3)),
                 "one extreme point" = list(outlier_x, outlier_y))

course$show_plot("what_r_misses", function() {
  graphics::par(mfrow = c(1, 4))
  for (name in names(datasets)) {
    u <- datasets[[name]][[1]]
    v <- datasets[[name]][[2]]
    graphics::plot(u, v, pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]], xlab = "", ylab = "",
                   main = sprintf("%s\nr %.2f, Spearman %.2f, tau %.2f", name, pearson(u, v),
                                  spearman(u, v), kendall_tau(u, v)), cex.main = 0.85)
  }
}, width = 14, height = 3.4)

curve_data <- datasets[["rising curve"]]
cat(sprintf("Kendall's tau: ours %.4f, stats::cor %.4f\n", kendall_tau(curve_data[[1]], curve_data[[2]]),
            stats::cor(curve_data[[1]], curve_data[[2]], method = "kendall")))
cat(sprintf("Spearman:      ours %.4f, stats::cor %.4f\n", spearman(curve_data[[1]], curve_data[[2]]),
            stats::cor(curve_data[[1]], curve_data[[2]], method = "spearman")))

#' **What you see.** On the rising curve Spearman is almost 1 while $r$ is
#' lower: the relationship is perfectly ordered but not straight. The U-shape
#' gives about 0 on all three, so zero correlation does not mean no
#' relationship. The single extreme point creates a large $r$ out of pure
#' noise; the rank correlations barely notice it. Kendall's $\tau$ runs on a
#' smaller scale than the other two: for a straight-line relationship it is
#' about $(2/\pi)\arcsin(r)$, so $r = 0.95$ goes with $\tau \approx 0.8$. Plot
#' the data before quoting any correlation (Schober et al. 2018). Our
#' functions match `stats::cor`.
#'

#' ## 3. How sure are we about $r$?
#'
#' With 40 samples $r = 0.75$ looks convincing, but $r$ from small samples
#' swings a lot, and its [sampling distribution](../../../docs/terms/sampling-distribution.md) is lopsided near $\pm 1$
#' because it cannot pass 1. Fisher's transform straightens it out
#' (eq. (10.3)):
#'
#' $$z = \operatorname{artanh}(r) = \tfrac12\ln\frac{1+r}{1-r}, \qquad z \ \dot\sim\ \mathcal{N}\!\left(\operatorname{artanh}(\rho), \frac{1}{n-3}\right)$$
#'
#' where $\dot\sim$ means "approximately distributed as". On the $z$ scale the
#' interval is the usual estimate $\pm 1.96$ SE (F5); `tanh` turns its ends
#' back into correlations. The library function returns the interval object
#' of Module 05.

#+ fisher_function
# Saved in the course library as biostat/association.R
# Confidence interval for a correlation r from n pairs (eq. (10.3)):
# symmetric on the Fisher z scale, then transformed back with tanh.
fisher_interval <- function(r, n, level = 0.95) {
  cutoff <- stats::qnorm(1 - (1 - level) / 2)
  z <- atanh(r)
  se <- 1 / sqrt(n - 3)
  estimation$new_interval(r, tanh(z - cutoff * se), tanh(z + cutoff * se), level)
}

#+ fig_correlation_intervals
cat("factor and target:", estimation$interval_text(fisher_interval(pearson(factor_expression, target), 40)), "\n")

true_rho <- 0.8
draw_pairs <- function(n) {
  shared <- stats::rnorm(n)
  cbind(shared, true_rho * shared + sqrt(1 - true_rho^2) * stats::rnorm(n))
}
intervals <- lapply(1:40, function(i) {
  pairs <- draw_pairs(20)
  fisher_interval(pearson(pairs[, 1], pairs[, 2]), 20)
})
coverage <- mean(replicate(5000, {
  pairs <- draw_pairs(20)
  fisher_interval(pearson(pairs[, 1], pairs[, 2]), 20)$contains(true_rho)
}))
course$show_plot("correlation_intervals", function() {
  plots$interval_plot(intervals, reference = true_rho,
                      main = sprintf("40 samples of 20 pairs (rho = 0.8); coverage over 5,000: %.3f", coverage),
                      xlab = "correlation, with 95% interval")
}, width = 6.5, height = 5)

#' `draw_pairs` makes pairs with correlation 0.8: both share the part
#' `shared`, and the second adds its own noise in just the right amount.
#'
#' **What you see.** Each interval stretches further below its $r$ than above
#' it, because $r$ cannot exceed 1. About 1 in 20 misses the true 0.8 (red),
#' as a 95% interval should: the coverage over 5,000 repeats is close to
#' 0.95. With only 20 pairs an observed $r$ around 0.8 is compatible with
#' anything from about 0.55 to 0.92.
#'

#' ### Example 1: Is r = 0.6 with n = 10 convincing?
#'
#' **Goal.** Use `fisher_interval` for $r = 0.6$ with $n = 10$ and with
#' $n = 100$.

#+ example_1
for (n in c(10, 100)) {
  cat(sprintf("n = %d: %s\n", n, estimation$interval_text(fisher_interval(0.6, n))))
}

#' **What you see.** About $-0.04$ to $0.89$ for $n = 10$, which
#' includes no correlation at all, and about $0.46$ to $0.71$ for $n = 100$.
#'
#' **Why.** The SE on the $z$ scale is $1/\sqrt{n - 3}$: 0.38 for 10
#' pairs, 0.10 for 100. Correlations from small samples are very imprecise,
#' so always report the interval.
#'

#' ## 4. Direct or indirect? Partial correlation
#'
#' Two genes can correlate strongly without touching each other, because a
#' third one regulates both. The **partial correlation** asks how $X$ and $Y$
#' move together once $Z$ is held fixed (eq. (10.5)):
#'
#' $$r_{XY\cdot Z} = \frac{r_{XY} - r_{XZ}r_{YZ}}{\sqrt{(1-r_{XZ}^2)(1-r_{YZ}^2)}}$$
#'
#' where $r_{XY}$, $r_{XZ}$, $r_{YZ}$ are the ordinary correlations: the part
#' of $r_{XY}$ that $Z$ explains, $r_{XZ}r_{YZ}$, is removed. With many
#' variables, all partial correlations come at once from the inverse of the
#' correlation matrix, the **precision matrix** $\boldsymbol\Omega$
#' (eq. (10.6)):
#'
#' $$r_{ij \cdot \text{rest}} = \frac{-\Omega_{ij}}{\sqrt{\Omega_{ii}\Omega_{jj}}}$$
#'
#' A zero there means no direct link between $i$ and $j$ once everything else
#' is held fixed. Gene networks (Topic 30) are built on this (de la Fuente et
#' al. 2004).

#+ partial_functions
# Saved in the course library as biostat/association.R
# Correlation of x and y with z held fixed (eq. (10.5)).
partial_correlation <- function(x, y, z) {
  r_xy <- pearson(x, y)
  r_xz <- pearson(x, z)
  r_yz <- pearson(y, z)
  (r_xy - r_xz * r_yz) / sqrt((1 - r_xz^2) * (1 - r_yz^2))
}

# Every partial correlation at once (eq. (10.6)), from the precision matrix,
# the inverse of the correlation matrix. data: samples x variables.
partial_correlation_matrix <- function(data) {
  precision <- solve(stats::cor(data))
  scale <- sqrt(diag(precision))
  partial <- -precision / outer(scale, scale)
  diag(partial) <- 1
  partial
}

#' A regulator $Z$ drives two genes $X$ and $Y$, which do not affect each
#' other. `solve(matrix)` inverts a matrix; `outer(scale, scale)` is the
#' table of all products $\sqrt{\Omega_{ii}\Omega_{jj}}$.

#+ fig_partial_correlation
regulator <- stats::rnorm(500)
gene_x <- regulator + stats::rnorm(500, 0, 0.6)
gene_y <- regulator + stats::rnorm(500, 0, 0.6)
genes <- cbind(X = gene_x, Y = gene_y, "Z (regulator)" = regulator)

cat(sprintf("r(X, Y) = %.3f;  partial r(X, Y | Z) = %.3f\n", pearson(gene_x, gene_y),
            partial_correlation(gene_x, gene_y, regulator)))
correlation_colours <- c("#2166ac", "#f7f7f7", "#b2182b")
course$show_plot("partial_correlation", function() {
  graphics::par(mfrow = c(1, 2), mar = c(6, 7, 3, 2))
  plots$heatmap(stats::cor(genes), colours = correlation_colours, zlim = c(-1, 1), annotate = TRUE,
                main = "Correlations: everything is linked", key_label = "r")
  plots$heatmap(partial_correlation_matrix(genes), colours = correlation_colours, zlim = c(-1, 1),
                annotate = TRUE, main = "Partial correlations: only direct links", key_label = "partial r")
}, width = 10, height = 3.8)

#' **What you see.** $X$ and $Y$ correlate at about 0.75, entirely through
#' $Z$: with $Z$ held fixed their partial correlation is about 0. The
#' regulator keeps strong direct links to both. The two formulas, (10.5) for
#' one pair and (10.6) for the whole matrix, give the same number.
#'

#' ### Example 2: Partial correlation as leftovers
#'
#' **Goal.** Using `gene_x`, `gene_y` and `regulator` from section 4,
#' remove the regulator from each gene with a straight-line fit and correlate
#' the [residuals](../../../docs/terms/residual.md). Compare with `partial_correlation`.

#+ example_2
left_x <- stats::residuals(stats::lm(gene_x ~ regulator))
left_y <- stats::residuals(stats::lm(gene_y ~ regulator))
cat(sprintf("correlation of the residuals %.4f; partial r %.4f\n", pearson(left_x, left_y),
            partial_correlation(gene_x, gene_y, regulator)))

#' **What you see.** The same number twice.
#'
#' **Why.** A partial correlation is the correlation of what is left
#' after removing $Z$ from both variables: the same "holding fixed" idea as
#' adjusting for a variable in a regression (F6, Module 11).
#'

#' ## 5. Repeated measures and Simpson's paradox
#'
#' Eight people, each measured ten times. Within each person $y$ falls when
#' $x$ rises, but people with high $x$ on average also have high $y$. Pooling
#' all 80 points mixes the two and gives a *positive* correlation: Simpson's
#' paradox (Kievit et al. 2013). The repeated-measures correlation (eq.
#' (10.7)) uses only the variation within each person (Bakdash and Marusich
#' 2017):
#'
#' $$r_{rm} = \operatorname{sign}(\hat\beta)\sqrt{\frac{SS_{\text{model}}}{SS_{\text{model}} + SS_{\text{error}}}} \quad \text{from } \ y \sim x + \text{factor(subject)}$$
#'
#' where $\hat\beta$ is the common within-person slope and the sums of
#' squares come from that model (Topic 11). The same number comes out in a
#' simpler way: subtract each person's own mean from their $x$ and $y$, then
#' correlate what is left. That is how the library computes it; the model
#' checks it.

#+ repeated_measures_function
# Saved in the course library as biostat/association.R
# The within-subject correlation (eq. (10.7)): subtract each subject's own
# mean from x and from y, then correlate what is left.
repeated_measures_correlation <- function(x, y, subject) {
  pearson(x - stats::ave(x, subject), y - stats::ave(y, subject))
}

#' `stats::ave(x, subject)` gives every value its own subject's mean, so the
#' subtraction centres each person on zero.

#+ fig_repeated_measures
repeated <- do.call(rbind, lapply(0:7, function(person) {
  xs <- stats::rnorm(10, person, 0.5)
  data.frame(subject = person, x = xs, y = 2 * person - 0.8 * (xs - person) + stats::rnorm(10, 0, 0.3))
}))

r_rm <- repeated_measures_correlation(repeated$x, repeated$y, repeated$subject)
full <- stats::lm(y ~ x + factor(subject), data = repeated)
subjects_only <- stats::lm(y ~ factor(subject), data = repeated)
ss_error <- sum(stats::residuals(full)^2)
ss_model <- sum(stats::residuals(subjects_only)^2) - ss_error
cat(sprintf("r_rm by centring: %.4f;  by the model, eq. (10.7): %.4f\n", r_rm,
            sign(stats::coef(full)[["x"]]) * sqrt(ss_model / (ss_model + ss_error))))

course$show_plot("repeated_measures", function() {
  graphics::plot(repeated$x, repeated$y, pch = 19, cex = 0.7,
                 col = plots$UNIT_COLOURS[repeated$subject %% length(plots$UNIT_COLOURS) + 1],
                 xlab = "x", ylab = "y",
                 main = sprintf("pooled r = %.2f;  within people r_rm = %.2f", pearson(repeated$x, repeated$y), r_rm))
})

#' **What you see.** Pooled, the correlation is strongly positive; within
#' people it is strongly negative. Which is right depends on the question:
#' "do people with high $x$ have high $y$?" is about between-person
#' differences, "when my $x$ rises, does my $y$ fall?" is about within-person
#' change. Pooling answers neither.
#'

#' ## 6. Correlation is not agreement
#'
#' A new assay is compared with the reference on 80 samples. It reads 30%
#' higher across the board, yet $r$ is almost 1, because $r$ only asks whether
#' the points lie on *some* straight line, not on the line $y = x$. Agreement
#' needs its own tools (Lin 1989; Giavarina 2015). The Bland-Altman limits of
#' agreement (eq. (10.8)) and Lin's concordance correlation (eq. (10.9)):
#'
#' $$\mathrm{LoA} = \bar d \pm 1.96\, s_d, \qquad \rho_c = \frac{2\sigma_{XY}}{\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2}$$
#'
#' where $d_i$ is the difference between the two methods on sample $i$,
#' $\bar d$ its mean (the [bias](../../../docs/terms/bias.md)) and $s_d$ its SD; $\sigma_{XY}$ is the
#' covariance of the two methods, $\sigma_X^2$, $\sigma_Y^2$ their variances
#' and $\mu_X$, $\mu_Y$ their means. $\rho_c$ is 1 only when every point lies
#' on $y = x$.

#+ agreement_functions
# Saved in the course library as biostat/association.R
# Bland-Altman (eq. (10.8)): the mean difference b - a (the bias) and the
# limits bias +/- 1.96 SD of the differences. Returns a list.
limits_of_agreement <- function(a, b) {
  difference <- b - a
  bias <- mean(difference)
  sd_difference <- stats::sd(difference)
  list(bias = bias, lower = bias - 1.96 * sd_difference, upper = bias + 1.96 * sd_difference)
}

# Lin's concordance correlation (eq. (10.9)): like r, but any shift or change
# of scale away from the line y = x lowers it.
concordance_correlation <- function(a, b) {
  covariance <- mean((a - mean(a)) * (b - mean(b)))
  2 * covariance / (mean((a - mean(a))^2) + mean((b - mean(b))^2) + (mean(a) - mean(b))^2)
}

#+ bland_altman_function
# Saved in the course library as biostat/plots.R
# Bland-Altman plot: the difference of two methods against their mean, with
# the bias and the limits of agreement (from limits_of_agreement).
bland_altman <- function(a, b, limits, main = "", xlab = "mean of the two methods",
                         ylab = "difference (second - first)") {
  graphics::plot((a + b) / 2, b - a, pch = 19, cex = 0.7, col = "#762a83", xlab = xlab, ylab = ylab, main = main)
  graphics::abline(h = 0, lwd = 0.8)
  graphics::abline(h = limits$bias, col = "#b2182b", lwd = 2)
  graphics::abline(h = c(limits$lower, limits$upper), col = "#e08214", lty = 2, lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lty = c(1, 2), lwd = 2, col = c("#b2182b", "#e08214"),
                   legend = c(sprintf("bias %.2f", limits$bias),
                              sprintf("limits %.2f to %.2f", limits$lower, limits$upper)))
}

#+ fig_agreement
truth <- stats::runif(80, 5, 15)
reference <- truth + stats::rnorm(80, 0, 0.4)
new_assay <- 1.3 * truth + stats::rnorm(80, 0, 0.4)
limits <- limits_of_agreement(reference, new_assay)

course$show_plot("agreement", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(reference, new_assay, pch = 19, cex = 0.6, col = plots$PALETTE[["blue"]],
                 xlab = "reference assay", ylab = "new assay",
                 main = sprintf("r = %.3f, but Lin's CCC = %.2f", pearson(reference, new_assay),
                                concordance_correlation(reference, new_assay)))
  graphics::abline(0, 1, lty = 2)
  graphics::legend("topleft", bty = "n", lty = 2, legend = "y = x (perfect agreement)")
  plots$bland_altman(reference, new_assay, limits, main = "The disagreement grows with the level")
}, width = 11, height = 3.9)

#' **What you see.** $r$ is about 0.99 while the new assay reads 30% high:
#' Lin's CCC is much lower, and the Bland-Altman plot shows the problem
#' directly. The differences average about 3 units and grow with the level (a
#' proportional bias), so the limits of agreement are wide and a single bias
#' correction would not fix it.
#'

#' ### Example 3: Perfect correlation, poor agreement
#'
#' **Goal.** A second reader always scores 2 units higher than the first.
#' Compute $r$ and Lin's CCC for `first = truth` and `second = truth + 2`,
#' using `truth` from section 6.

#+ example_3
first <- truth
second <- truth + 2
cat(sprintf("r = %.3f, CCC = %.3f\n", pearson(first, second), concordance_correlation(first, second)))

#' **What you see.** $r = 1$ exactly, but a CCC clearly below 1.
#'
#' **Why.** Shifting every value by the same amount leaves the
#' straight line, and so $r$, untouched. The $(\mu_X - \mu_Y)^2$ term in the
#' CCC's denominator is what notices the shift.
#'

#' ## 7. Many genes at once
#'
#' With 30 genes there are 435 correlations. A heatmap shows them all, and
#' reordering its rows and columns by hierarchical [clustering](../../../docs/terms/clustering.md) (Topic 18)
#' makes groups of co-expressed genes appear as blocks. The library function
#' below computes the clustering with `stats::hclust`, draws the tree of
#' merges (a dendrogram) on top, and the reordered heatmap under it, using
#' the library's `heatmap` from Module 03.

#+ heatmap_alias
heatmap <- plots$heatmap      # the library heatmap, so the function below can use it by name

#+ clustered_heatmap_function
# Saved in the course library as biostat/plots.R
# A similarity matrix (e.g. correlations) with rows and columns reordered by
# average-linkage hierarchical clustering on 1 - matrix, and the dendrogram
# above it. Draws two panels, so call it on its own figure. Returns the order.
clustered_heatmap <- function(matrix, labels = rownames(matrix), main = "", zlim = c(-1, 1),
                              colours = c("#2166ac", "#f7f7f7", "#b2182b"), key_label = "correlation") {
  tree <- stats::hclust(stats::as.dist(1 - matrix), method = "average")
  order <- tree$order
  n <- nrow(matrix)
  graphics::layout(base::matrix(1:2, nrow = 2), heights = c(1, 4))
  graphics::par(mar = c(0, 7, 2.5, 2))
  graphics::plot(stats::as.dendrogram(tree), leaflab = "none", axes = FALSE, xlim = c(0.5, n + 1.6),
                 xaxs = "i", main = main)
  graphics::par(mar = c(5, 7, 0.5, 2))
  heatmap(matrix[order, order], row_labels = labels[order], column_labels = labels[order],
          colours = colours, zlim = zlim, key_label = key_label)
  invisible(order)
}

#' `stats::as.dist(1 - matrix)` turns correlations into distances (genes that
#' move together are close); `tree$order` is the order of the genes along the
#' tree. `base::matrix` is written in full because the argument of the
#' function is also called `matrix`.
#'
#' Thirty genes in 20 samples: three modules of 8 genes, each driven by its
#' own hidden factor, and 6 unrelated genes, listed in a shuffled order.

#+ fig_coexpression_heatmap
samples <- 20
columns <- list()
gene_names <- character(0)
for (module in c("A", "B", "C")) {
  driver <- stats::rnorm(samples)
  for (g in 1:8) {
    columns[[length(columns) + 1]] <- driver + stats::rnorm(samples, 0, 0.7)
    gene_names <- c(gene_names, paste0(module, g))
  }
}
for (g in 1:6) {
  columns[[length(columns) + 1]] <- stats::rnorm(samples)
  gene_names <- c(gene_names, paste0("x", g))
}
shuffle <- sample(length(columns))
expression <- do.call(cbind, columns)[, shuffle]
gene_names <- gene_names[shuffle]
correlations <- stats::cor(expression)

course$show_plot("coexpression_measured_order", function() {
  graphics::par(mar = c(5, 7, 3, 2))
  plots$heatmap(correlations, row_labels = gene_names, column_labels = gene_names,
                colours = correlation_colours, zlim = c(-1, 1), main = "In the order measured",
                key_label = "correlation")
}, width = 6.5, height = 6.5)
course$show_plot("coexpression_clustered", function() {
  clustered_heatmap(correlations, gene_names, main = "Clustered: three modules appear")
}, width = 6.5, height = 7.5)

#' **What you see.** In the measured order the matrix looks like noise. After
#' clustering, three red blocks of strongly correlated genes stand out (the
#' modules A, B and C), and the unrelated genes x1-x6 sit apart. With only 20
#' samples, though, even unrelated genes reach correlations of $\pm 0.4$ by
#' chance, which is the next problem.
#'
#' **Too few samples for the genes.** When there are more genes than samples
#' the sample correlation matrix is noisy, and it cannot even be inverted
#' (some [eigenvalues](../../../docs/terms/eigenvalue-and-singular-value.md) are exactly 0), so the partial correlations of section 4
#' are out of reach. Shrinking it toward a simple target helps (Schafer and
#' Strimmer 2005) (eq. (10.10)):
#'
#' $$\hat{\boldsymbol\Sigma}_{\text{shrunk}} = (1-\lambda)\mathbf{S} + \lambda \mathbf{T}$$
#'
#' where $\mathbf{S}$ is the sample correlation matrix, $\mathbf{T}$ the
#' target (here the identity: no correlation) and $\lambda$ between 0 and 1
#' the [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)
#' intensity. Every correlation is pulled toward 0 by the factor
#' $1 - \lambda$.

#+ shrink_function
# Saved in the course library as biostat/association.R
# Shrink a correlation matrix toward the identity (eq. (10.10)):
# (1 - lam) * matrix + lam * identity.
shrink_correlation <- function(matrix, lam) {
  (1 - lam) * matrix + lam * diag(nrow(matrix))
}

#+ fig_shrinkage
independent <- base::matrix(stats::rnorm(10 * 50), nrow = 10)     # 10 samples, 50 unrelated genes
sample_matrix <- stats::cor(independent)
shrunk <- shrink_correlation(sample_matrix, 0.5)
upper <- upper.tri(sample_matrix)
cat(sprintf("smallest eigenvalue: sample %.1e, shrunk %.2f\n",
            min(eigen(sample_matrix, symmetric = TRUE, only.values = TRUE)$values),
            min(eigen(shrunk, symmetric = TRUE, only.values = TRUE)$values)))
cat(sprintf("pairs with |r| > 0.6: %d of %d\n", sum(abs(sample_matrix[upper]) > 0.6), sum(upper)))

course$show_plot("shrinkage", function() {
  breaks <- seq(-1, 1, length.out = 41)
  graphics::hist(sample_matrix[upper], breaks = breaks, col = grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.7),
                 border = "white", xlab = "correlation between two unrelated genes (n = 10)", ylab = "pairs",
                 main = "With 10 samples, large correlations happen by chance")
  graphics::hist(shrunk[upper], breaks = breaks, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6),
                 border = "white", add = TRUE)
  graphics::legend("topright", bty = "n", fill = c(plots$PALETTE[["grey"]], plots$PALETTE[["blue"]]),
                   legend = c("sample (truth is 0)", "shrunk, lambda = 0.5"))
}, width = 6.5, height = 3.4)

#' **What you see.** All 1,225 pairs are truly unrelated, yet dozens of them
#' have $|r| > 0.6$. The sample matrix has eigenvalues of essentially 0 (it
#' cannot be inverted); the shrunk one's smallest eigenvalue is 0.5, so
#' network methods can use it. Topic 33 shows how to choose $\lambda$ from
#' the data. `upper.tri` picks the entries above the diagonal, each pair once.
#'

#' ## 8. Comparing two correlations, and a robust correlation
#'
#' A clinical paper finds that a lipid marker correlates with plaque
#' thickness in women ($r = 0.45$, $n = 150$) but less in men ($r = 0.25$,
#' $n = 140$), and writes "the association is stronger in women". Is the
#' difference itself real? On the Fisher $z$ scale of Section 1 each
#' correlation is nearly normal with variance $1/(n - 3)$, so the two are
#' compared with a z test (eq. (10.11)):
#'
#' $$z = \frac{\operatorname{atanh}(r_1) - \operatorname{atanh}(r_2)}{\sqrt{\dfrac{c}{n_1 - 3} + \dfrac{c}{n_2 - 3}}}$$
#'
#' where $r_1, r_2$ are the two correlations from independent groups of sizes
#' $n_1, n_2$, and $c = 1$ for Pearson's $r$. For Spearman's correlation the
#' variance is a little larger; a common correction uses $c = 1.06$ (Fieller,
#' Hartley and Pearson), and Bonett and Wright (2000) propose a better one.

#+ compare_correlations_function
# Saved in the course library as biostat/association.R
# z test for two correlations from independent groups (eq. (10.11)).
compare_correlations <- function(r1, n1, r2, n2, spearman = FALSE) {
  c_factor <- if (spearman) 1.06 else 1
  z <- (atanh(r1) - atanh(r2)) / sqrt(c_factor / (n1 - 3) + c_factor / (n2 - 3))
  c(z = z, p = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
}

#+ compare_correlations
test <- compare_correlations(0.45, 150, 0.25, 140, spearman = TRUE)
cat(sprintf("women r = 0.45 (n = 150), men r = 0.25 (n = 140): z = %.2f, p = %.3f\n", test[["z"]], test[["p"]]))

#' **What you see.** A difference of 0.20 in Spearman's correlation between
#' groups of this size is not clearly beyond chance ($p$ above 0.05). "Stronger
#' in women" needs this test, not two separate [p-values](../../../docs/terms/p-value.md).
#'
#' **A different $r$ is not a different slope.** The correlation depends on
#' how spread out $x$ is (range restriction, Module 54). If men's marker
#' values vary less, their $r$ is smaller even when the marker changes
#' plaque by exactly the same amount in both sexes (2,000 people each, so the
#' slopes are well estimated):

#+ slope_vs_r
women_x <- stats::rnorm(2000, 0, 1)
men_x <- stats::rnorm(2000, 0, 0.5)
women_y <- 0.5 * women_x + stats::rnorm(2000, 0, 0.8)
men_y <- 0.5 * men_x + stats::rnorm(2000, 0, 0.8)
for (group in list(list("women", women_x, women_y), list("men", men_x, men_y))) {
  cat(sprintf("%5s: r = %.2f, slope = %.2f, SD of the marker = %.2f\n", group[[1]], pearson(group[[2]], group[[3]]),
              stats::coef(stats::lm(group[[3]] ~ group[[2]]))[[2]], stats::sd(group[[2]])))
}

#' **What you see.** Both sexes have a slope near the true 0.5, but the
#' correlation in men is much lower, only because their marker varies less.
#' To ask whether the *effect* differs, compare slopes (an [interaction](../../../docs/terms/interaction.md) in a
#' [linear model](../../../docs/terms/linear-regression.md), Module 12), not correlations.
#'
#' **A robust correlation.** Pearson's $r$ can be dragged by a single extreme
#' sample. Spearman's correlation uses ranks. The **biweight midcorrelation**
#' (bicor), used in the WGCNA package (Langfelder and Horvath 2012) and by the
#' GrimAge authors (Lu et al. 2019), keeps the values but down-weights points
#' far from the median (eq. (10.12)):
#'
#' $$u_i = \frac{x_i - \operatorname{med}(x)}{9\,\operatorname{MAD}(x)}, \quad w_i = (1 - u_i^2)^2\,\mathbb 1(|u_i| < 1), \quad \tilde x_i = (x_i - \operatorname{med}(x))\,w_i, \qquad \text{bicor} = \frac{\sum_i \tilde x_i \tilde y_i}{\sqrt{\sum_i \tilde x_i^2 \sum_i \tilde y_i^2}}$$
#'
#' where MAD is the raw median absolute deviation and $\tilde y_i$ is built
#' from $y$ in the same way. Points more than 9 MADs from the median get
#' weight 0.

#+ bicor_function
# Saved in the course library as biostat/association.R
# Biweight midcorrelation (eq. (10.12)).
biweight_midcorrelation <- function(x, y) {
  weighted <- function(values) {
    centre <- stats::median(values)
    u <- (values - centre) / (9 * stats::median(abs(values - centre)))
    (values - centre) * (1 - u^2)^2 * (abs(u) < 1)
  }
  a <- weighted(x)
  b <- weighted(y)
  sum(a * b) / sqrt(sum(a^2) * sum(b^2))
}

#+ bicor
x_clean <- stats::rnorm(40)
y_clean <- stats::rnorm(40)                       # no relation
x_out <- c(x_clean, 12)                            # one extreme sample
y_out <- c(y_clean, 12)
course$show_table(data.frame(
  data = c("40 unrelated samples", "plus one extreme sample"),
  pearson = c(pearson(x_clean, y_clean), pearson(x_out, y_out)),
  spearman = c(spearman(x_clean, y_clean), spearman(x_out, y_out)),
  bicor = c(biweight_midcorrelation(x_clean, y_clean), biweight_midcorrelation(x_out, y_out))), digits = 3)

#' **What you see.** Without the extreme sample all three are near 0. One
#' extreme sample makes Pearson's $r$ large; Spearman's changes much less, and
#' bicor ignores the point entirely, because it lies far beyond 9 MADs.
#'

#' ## What to take away
#'
#' 1. $r$ measures how well a straight line fits; plot first, and use
#'    Spearman or Kendall for curved or outlier-prone data.
#' 2. Report $r$ with its Fisher-z interval; small samples give wide ones.
#'    Compare two correlations with a z test, and remember that $r$ depends
#'    on the spread of $x$: compare slopes to compare effects.
#' 3. Partial correlation separates direct links from links through a third
#'    variable; the precision matrix gives them all at once.
#' 4. Do not pool repeated measures (Simpson's paradox), and do not use $r$
#'    to judge agreement: use Bland-Altman and Lin's CCC.
#' 5. With many genes, cluster the correlation heatmap to see modules, and
#'    shrink the matrix when genes outnumber samples.
#'
#' ## Sources
#'
#' - Bakdash JZ, Marusich LR (2017). Repeated measures correlation. *Frontiers in Psychology* 8:456. [doi](https://doi.org/10.3389/fpsyg.2017.00456)
#' - Bonett DG, Wright TA (2000). Sample size requirements for estimating Pearson, Kendall and Spearman correlations. *Psychometrika* 65(1):23-28. [doi](https://doi.org/10.1007/BF02294183)
#' - de la Fuente A, Bing N, Hoeschele I, Mendes P (2004). Discovery of meaningful associations in genomic data using partial correlation coefficients. *Bioinformatics* 20(18):3565-3574. [doi](https://doi.org/10.1093/bioinformatics/bth445)
#' - Giavarina D (2015). Understanding Bland Altman analysis. *Biochemia Medica* 25(2):141-151. [doi](https://doi.org/10.11613/BM.2015.015)
#' - Kievit RA, Frankenhuis WE, Waldorp LJ, Borsboom D (2013). Simpson's paradox in psychological science: a practical guide. *Frontiers in Psychology* 4:513. [doi](https://doi.org/10.3389/fpsyg.2013.00513)
#' - Langfelder P, Horvath S (2012). Fast R functions for robust correlations and hierarchical clustering. *Journal of Statistical Software* 46(11):1-17. [doi](https://doi.org/10.18637/jss.v046.i11)
#' - Lin LI (1989). A concordance correlation coefficient to evaluate reproducibility. *Biometrics* 45(1):255-268. [doi](https://doi.org/10.2307/2532051)
#' - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
#' - Schafer J, Strimmer K (2005). A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. *Statistical Applications in Genetics and Molecular Biology* 4(1):32. [doi](https://doi.org/10.2202/1544-6115.1175)
#' - Schober P, Boer C, Schwarte LA (2018). Correlation coefficients: appropriate use and interpretation. *Anesthesia and Analgesia* 126(5):1763-1768. [doi](https://doi.org/10.1213/ANE.0000000000002864)
#'
#' **Next:** [Module 11 Linear models](11_linear_models.nb.html).
