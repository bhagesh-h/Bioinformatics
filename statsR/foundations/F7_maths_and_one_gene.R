#' ---
#' title: "Foundations 7 - A little more maths, and one gene from start to finish"
#' output: html_notebook
#' ---
#'

#' # Foundations 7: A little more maths, and one gene from start to finish
#'
#' **Curriculum link:** Part 0, §0.12, equations (0.44)-(0.47)
#' ([§0.12](../../../docs/topics/basics-12-a-little-more-maths-logs-slopes-and-matrices.md))
#' **Assumes:** `F1`-`F6`.
#' **Reading order:** step 7 of 74, about 30 minutes.
#'
#' **Next:** [Module 00 setup](../core/00_setup_and_environment.nb.html), then Topic 1.
#'
#' ## Where we are
#'
#' Foundations 1 to 6 built the ideas of [statistics](../../../docs/terms/statistic.md) with as little maths as
#' possible. The core modules use three more pieces of maths all the time:
#'
#' - **logs and exponentials**, because biology multiplies ([fold changes](../../../docs/terms/fold-change-and-log-fold-change.md),
#'   growth, doubling; Limpert et al. 2001);
#' - **slopes (derivatives)**, because "the best [estimate](../../../docs/terms/estimate.md)" is usually the top
#'   of a curve, where the slope is zero;
#' - **vectors and matrices**, because a [model](../../../docs/terms/model.md) for many [samples](../../../docs/terms/sample.md) is written as
#'   one matrix product.
#'
#' This notebook explains each with one small example, then puts everything
#' together on a single gene, from raw numbers to a test, a confidence
#' interval and the same answer from a [linear model](../../../docs/terms/linear-regression.md). It is the bridge from
#' the foundations to the core modules.
#'
#' ## What you will learn
#'
#' | Maths and statistics | R |
#' |---|---|
#' | logs turn ratios into differences, eq. (0.44) | `log2`, `exp` |
#' | the slope of a curve, and why a maximum has slope zero, eq. (0.45) | a slope from two nearby points |
#' | vectors, dot products and matrix-vector products, eq. (0.46) | the `%*%` operator |
#' | one gene: [mean](../../../docs/terms/mean.md), SE, [t-test](../../../docs/terms/t-test.md), interval, and the same as a linear model, eq. (0.47) | |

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

course$setup("F7_maths_and_one_gene")
set.seed(7)

#' ## 1. Logs turn ratios into differences
#'
#' A gene that doubles and a gene that halves have changed by the same amount,
#' in opposite directions. On the raw scale they do not look like it: one
#' goes from 100 to 200 (+100), the other from 100 to 50 (-50). The logarithm
#' fixes this, because it turns multiplication into addition (eq. (0.44)):
#'
#' $$\log(a \times b) = \log a + \log b, \qquad \log_2\frac{a}{b} = \log_2 a - \log_2 b, \qquad 2^{\log_2 x} = x$$
#'
#' where $\log_2$ is the logarithm to base 2 (how many doublings). A doubling
#' is $\log_2 2 = +1$, a halving $\log_2 \tfrac12 = -1$: equal and opposite. The
#' natural log $\ln$ (base $e \approx 2.718$, written `log` in R) behaves the
#' same way, and $e^x$ (`exp`) undoes it.

#+ logs
before <- c(100, 100, 100)
after <- c(200, 50, 100)
cat("raw change:   ", after - before, "\n")
cat("log2 change:  ", log2(after) - log2(before), " (+1 = doubled, -1 = halved)\n")
cat("back to ratio:", 2^(log2(after) - log2(before)), "\n")

#' **What you see.** On the log2 scale doubling and halving are +1 and -1,
#' and raising 2 to the difference gives the ratio back. That is why fold
#' changes in omics are reported on the log2 scale.
#'
#' ## 2. The slope of a curve, and the top of a hill
#'
#' The **slope** of a curve at a point is how fast it rises there: the rise
#' over the run between two very close points (eq. (0.45)):
#'
#' $$f'(x) = \lim_{h \to 0}\frac{f(x + h) - f(x)}{h}$$
#'
#' where $f'(x)$ is the slope (the **derivative**) at $x$ and $h$ a tiny step.
#' At the top of a hill the curve is flat, so $f'(x) = 0$ there. This is how
#' "the best estimate" is usually found: write down how likely the data are
#' for each value of the unknown (the **log-likelihood**, Module 04) and find
#' where its slope is zero.
#'
#' Example: counts of colonies on 6 plates, assumed [Poisson](../../../docs/terms/poisson-distribution.md) (Foundations 3)
#' with unknown mean $\lambda$. The log-likelihood is
#' $\ell(\lambda) = \sum_i (y_i \log\lambda - \lambda) + \text{constant}$, and
#' its slope is $\sum_i y_i/\lambda - n$. Setting the slope to zero gives
#' $\hat\lambda = \bar y$: the sample mean is the best estimate.

#+ fig_slope
colonies <- c(12, 9, 15, 11, 8, 13)
colony_loglik <- function(lam) sum(colonies * log(lam) - lam)
slope <- function(f, x, h = 1e-5) (f(x + h) - f(x - h)) / (2 * h)      # eq. (0.45)
for (lam in c(9, mean(colonies), 14)) {
  cat(sprintf("lambda = %5.2f: slope of the log-likelihood = %+.3f\n", lam, slope(colony_loglik, lam)))
}

course$show_plot("slope", function() {
  grid <- seq(6, 18, length.out = 300)
  loglik <- vapply(grid, colony_loglik, numeric(1))
  graphics::plot(grid, loglik, type = "l", lwd = 2, col = plots$PALETTE[["blue"]], ylim = c(min(loglik), max(loglik) + 2),
                 xlab = "lambda (mean colonies per plate)", ylab = "log-likelihood",
                 main = "Dashed lines: slopes. At the top (red) the slope is zero")
  colours <- c(plots$PALETTE[["orange"]], plots$PALETTE[["red"]], plots$PALETTE[["green"]])
  points_at <- c(9, mean(colonies), 14)
  for (k in 1:3) {
    graphics::lines(grid, colony_loglik(points_at[k]) + slope(colony_loglik, points_at[k]) * (grid - points_at[k]),
                    lty = 2, col = colours[k])
    graphics::points(points_at[k], colony_loglik(points_at[k]), pch = 19, col = colours[k])
  }
}, width = 6.5, height = 4)

#' **What you see.** Left of the top the slope is positive (the curve
#' rises), right of it negative, and at $\bar y = 11.33$ it is zero: the
#' maximum. Every "fit" in the core modules, from [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) to
#' [mixed models](../../../docs/terms/mixed-model.md), finds such a flat point, often with a computer search.
#'
#' ## 3. Vectors and matrices: many calculations at once
#'
#' A **vector** is a list of numbers; a **matrix** is a table of them. The
#' **dot product** of two vectors multiplies them element by element and adds
#' up; a matrix times a vector does one dot product per row (eq. (0.46)):
#'
#' $$\mathbf a^\top\mathbf b = \sum_j a_j b_j, \qquad (\mathbf X\boldsymbol\beta)_i = \sum_j X_{ij}\beta_j$$
#'
#' where $\mathbf X$ has one row per sample and one column per [predictor](../../../docs/terms/predictor.md), and
#' $\boldsymbol\beta$ holds one number per column. So $\mathbf X\boldsymbol\beta$
#' gives a prediction for every sample at once: this is how every model of
#' Modules 11 to 14 is written. In R, `%*%` is matrix multiplication.

#+ matrices
X <- matrix(c(1, 0,          # sample 1: intercept 1, treated 0
              1, 0,          # sample 2
              1, 1,          # sample 3: treated
              1, 1),         # sample 4
            nrow = 4, byrow = TRUE)
beta <- c(5, 2)              # baseline 5, treatment adds 2
cat("predictions X %*% beta:", X %*% beta, "\n")
cat("dot product of row 3 with beta:", sum(X[3, ] * beta), "= 1 x 5 + 1 x 2\n")

#' **What you see.** The first column of 1s carries the baseline to every
#' sample; the second column switches the treatment effect on for treated
#' samples. One matrix product makes all four predictions.
#'
#' ## 4. One gene, from start to finish
#'
#' Now everything together. A gene's expression (log2 scale) in 4 control and
#' 4 treated mice. We compute what the foundations taught (means, SDs,
#' [standard error](../../../docs/terms/standard-error.md), [confidence interval](../../../docs/terms/confidence-interval.md), t-test), then get the *same* answer
#' from a linear model written with the matrix of Section 3, which is how the
#' core modules work. The link is (eq. (0.47)):
#'
#' $$\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon, \qquad \hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$$
#'
#' where $\mathbf y$ holds the 8 expression values, $\mathbf X$ the
#' intercept and treatment columns, and $\boldsymbol\varepsilon$ the noise;
#' $\hat{\boldsymbol\beta}$ is the [least-squares](../../../docs/terms/least-squares.md) estimate (Foundations 6,
#' Module 11). Its second number is exactly the difference in means.

#+ fig_one_gene
control <- 8 + stats::rnorm(4, 0, 0.5)
treated <- 9 + stats::rnorm(4, 0, 0.5)
difference <- mean(treated) - mean(control)
pooled_sd <- sqrt((stats::var(control) + stats::var(treated)) / 2)
se <- pooled_sd * sqrt(1 / 4 + 1 / 4)
t_value <- difference / se
cutoff <- stats::qt(0.975, 6)
interval <- estimation$new_interval(difference, difference - cutoff * se, difference + cutoff * se)
cat(sprintf("means: control %.2f, treated %.2f;  difference %s log2 units\n", mean(control), mean(treated),
            estimation$interval_text(interval)))
cat(sprintf("t = %.2f on 6 df, p = %.4f;  fold change 2^difference = %.2f\n", t_value,
            2 * stats::pt(abs(t_value), 6, lower.tail = FALSE), 2^difference))
cat(sprintf("stats::t.test: p = %.4f\n", stats::t.test(treated, control, var.equal = TRUE)$p.value))

y <- c(control, treated)
X_gene <- cbind(intercept = 1, treated = rep(c(0, 1), each = 4))
beta_hat <- solve(t(X_gene) %*% X_gene, t(X_gene) %*% y)
cat(sprintf("linear model: intercept %.3f (= control mean), treatment %.3f (= difference)\n", beta_hat[1], beta_hat[2]))

course$show_plot("one_gene", function() {
  graphics::plot(rep(0:1, each = 4) + stats::runif(8, -0.05, 0.05), y, pch = 19, col = plots$PALETTE[["grey"]],
                 xlim = c(-0.4, 1.6), ylim = range(y, mean(control) + interval$high), xaxt = "n", xlab = "",
                 ylab = "expression (log2)", main = sprintf("One gene: %.1f-fold higher in treated mice", 2^difference))
  graphics::axis(1, at = 0:1, labels = c("control", "treated"))
  graphics::segments(c(-0.15, 0.85), c(mean(control), mean(treated)), c(0.15, 1.15), c(mean(control), mean(treated)),
                     col = plots$PALETTE[["blue"]], lwd = 4)
  graphics::arrows(1.3, mean(control) + interval$low, 1.3, mean(control) + interval$high, angle = 90, code = 3,
                   length = 0.05, col = plots$PALETTE[["red"]], lwd = 2)
  graphics::points(1.3, mean(treated), pch = 19, col = plots$PALETTE[["red"]])
  graphics::text(1.3, mean(control) + interval$low, "95% CI of the difference,\nfrom the control mean", pos = 1, cex = 0.7)
}, width = 5.5, height = 4.2)

#' `solve(A, b)` solves $\mathbf A\mathbf x = \mathbf b$, here the
#' least-squares equations. **What you see.** The hand-made t-test agrees with
#' `stats::t.test`, and the linear model's two numbers are exactly the control
#' mean and the difference in means. The red bar shows the difference with its
#' 95% interval, placed on top of the control mean. Every core module builds
#' on this: Module 07 extends the t-test, Module 11 the linear model, Module
#' 20 does this for 20,000 genes at once. (Law et al. 2020 show how to write
#' $\mathbf X$ for many gene expression designs.)
#'
#' ## What to take away
#'
#' 1. Logs turn ratios into differences; omics effects live on the log2
#'    scale, and $2^{\text{difference}}$ turns them back into fold changes.
#' 2. A slope is rise over run for a tiny step; the best estimate sits where
#'    the slope of the log-likelihood is zero.
#' 3. A matrix times a vector makes one prediction per row; models are
#'    written as $\mathbf X\boldsymbol\beta$.
#' 4. A t-test of two groups is a linear model with an intercept and a 0/1
#'    column.
#'
#' ## Sources
#'
#' - Law CW, et al. (2020). A guide to creating design matrices for gene expression experiments. *F1000Research* 9:1444. [doi](https://doi.org/10.12688/f1000research.27893.1)
#' - Limpert E, Stahel WA, Abbt M (2001). Log-normal distributions across the sciences: keys and clues. *BioScience* 51(5):341-352. [doi](https://doi.org/10.1641/0006-3568%282001%29051%5B0341:LNDATS%5D2.0.CO%3B2)
#'
#' **Next:** [Module 00 setup](../core/00_setup_and_environment.nb.html), then Topic 1.
