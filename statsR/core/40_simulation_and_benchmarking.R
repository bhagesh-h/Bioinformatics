#' ---
#' title: "Module 40 - Designing a [simulation study](../../../glossary.md#monte-carlo-simulation)"
#' output: html_notebook
#' ---
#'

#' # Module 40: Designing a simulation study
#'
#' **Curriculum link:** `stats.md` -> Topic 40, equations (40.1)-(40.4a)
#' ([Topic 40](../../../stats.md#topic-40-designing-a-simulation-study))
#' **Assumes:** `05`, `07`, `09`.
#'
#' **Next:** the applied modules, starting with [Module 20 Bulk RNA-seq](../bioinformatics/20_bulk_rnaseq_differential_expression.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | ADEMP: aims, data, [estimand](../../../glossary.md#estimand), methods, performance | writing a simulation as a function |
#' | [bias](../../../glossary.md#bias), empirical SE, [MSE](../../../glossary.md#mean-squared-error), coverage, rejection rate, eq. (40.1)-(40.2) | vectorised [t-tests](../../../glossary.md#t-test) over thousands of data sets |
#' | Monte Carlo [standard error](../../../glossary.md#standard-error) and how many repetitions, eq. (40.3)-(40.4) | running means |
#' | common random numbers, eq. (40.4a) | paired versus independent comparisons |
#' | scenarios where a method should fail | looping over a grid of settings |
#'
#' The story: every module in this course checks a method by simulation. A
#' simulation study is itself an experiment, with a design, an estimand and
#' sampling error, and it can be done well or badly.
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

course_setup("40_simulation_and_benchmarking")
set.seed(40)

#' ## 1. ADEMP, written before any code
#'
#' | | This module's study |
#' |---|---|
#' | **A**ims | Does Student's t-test or Welch's t-test give valid inference for a difference in means when group sizes and [variances](../../../glossary.md#variance) differ? |
#' | **D**ata | Two normal groups; sizes $n_1, n_2$; SDs $\sigma_1, \sigma_2$; true difference $\delta$ |
#' | **E**stimand | $\delta = \mu_1 - \mu_2$ |
#' | **M**ethods | Student's t (pooled variance) and Welch's t (separate variances), both with 95% CIs |
#' | **P**erformance | bias, empirical SE, coverage of the 95% CI, rejection rate at $\alpha = 0.05$ ([type I error](../../../glossary.md#type-i-error) when $\delta = 0$) |
#'
#' **What this cell does.** Writes the data-generating mechanism and both
#' methods as vectorised functions: each row of `x` and `y` is one simulated data
#' set. Welch's [degrees of freedom](../../../glossary.md#degrees-of-freedom) come from the Welch-Satterthwaite formula.
#' **Inputs:** number of data sets, $n_1, n_2, \sigma_1, \sigma_2, \delta$.
#' **Output:** functions only.

#+ functions
generate <- function(n_sim, n1, n2, sd1, sd2, delta)
  list(x = matrix(rnorm(n_sim * n1, delta, sd1), n_sim), y = matrix(rnorm(n_sim * n2, 0, sd2), n_sim))
row_var <- function(M) rowSums((M - rowMeans(M))^2) / (ncol(M) - 1)
two_tests <- function(x, y) {       # estimate, and p-value and 95% CI from Student and Welch, for every row
  n1 <- ncol(x); n2 <- ncol(y)
  d <- rowMeans(x) - rowMeans(y); v1 <- row_var(x); v2 <- row_var(y)
  sp2 <- ((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)
  se_w <- sqrt(v1 / n1 + v2 / n2)
  df_w <- se_w^4 / ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))               # Welch-Satterthwaite
  meth <- list(Student = list(se = sqrt(sp2 * (1 / n1 + 1 / n2)), df = n1 + n2 - 2), Welch = list(se = se_w, df = df_w))
  list(d = d, out = lapply(meth, function(m) { tc <- qt(0.975, m$df)
    list(p = 2 * pt(-abs(d / m$se), m$df), lo = d - tc * m$se, hi = d + tc * m$se) }))
}

#' ## 2. Performance measures, each with its Monte Carlo error
#'
#' For estimates $\hat\theta_1,\dots,\hat\theta_{n_{\text{sim}}}$ of a true
#' $\theta$ (eq. (40.1)-(40.2)):
#'
#' $$\widehat{\text{Bias}} = \bar{\hat\theta}-\theta,\quad \widehat{\text{EmpSE}} = \sqrt{\tfrac{1}{n_{\text{sim}}-1}\sum_j(\hat\theta_j-\bar{\hat\theta})^2},\quad \widehat{\text{MSE}} = \tfrac{1}{n_{\text{sim}}}\sum_j(\hat\theta_j-\theta)^2$$
#'
#' where $n_{\text{sim}}$ is the number of simulated data sets and
#' $\bar{\hat\theta}$ the average estimate. A coverage or rejection rate
#' $\hat p$ has Monte Carlo SE (eq. (40.3))
#' $\text{MCSE}(\hat p) = \sqrt{\hat p(1-\hat p)/n_{\text{sim}}}$, and the bias
#' has $\text{MCSE} = \widehat{\text{EmpSE}}/\sqrt{n_{\text{sim}}}$.
#'
#' **What this cell does.** 4,000 data sets with $\delta = 0$, a small group with
#' large SD ($n_1 = 10$, $\sigma_1 = 2$) and a large group with small SD
#' ($n_2 = 30$, $\sigma_2 = 1$). Computes every performance measure with its
#' MCSE. **Output:** a table and a figure.

#+ performance
n_sim <- 4000
g <- generate(n_sim, 10, 30, 2, 1, 0)
tt <- two_tests(g$x, g$y); d <- tt$d
mcse <- function(p_, n_) sqrt(p_ * (1 - p_) / n_)
perf <- do.call(rbind, lapply(names(tt$out), function(nm) { r <- tt$out[[nm]]
  rej <- mean(r$p < 0.05); cov <- mean(r$lo <= 0 & r$hi >= 0)
  data.frame(method = nm, bias = mean(d), MCSE_bias = sd(d) / sqrt(n_sim), EmpSE = sd(d),
             type_I_error = rej, MCSE = mcse(rej, n_sim), coverage = cov, MCSE_cov = mcse(cov, n_sim)) }))
show_table(perf, digits = 4)
show_plot("type1_mcse", function() {
  par(mar = c(4.5, 7, 3, 1))
  plot(perf$type_I_error, 2:1, xlim = range(c(perf$type_I_error + c(-2, 2) * max(perf$MCSE), 0.05)), ylim = c(0.4, 2.6), yaxt = "n",
       pch = 19, col = COL["red"], ylab = "", xlab = "type I error rate (95% Monte Carlo interval)", main = "Student's t is anti-conservative here")
  arrows(perf$type_I_error - 1.96 * perf$MCSE, 2:1, perf$type_I_error + 1.96 * perf$MCSE, 2:1, angle = 90, code = 3, length = 0.05, col = COL["red"])
  axis(2, at = 2:1, labels = perf$method, las = 1); abline(v = 0.05, lty = 2)
}, width = 6, height = 3.6)

#' **What you see.** Both methods are unbiased for $\delta$ (bias within a
#' couple of MCSEs of 0). Student's t rejects far more than 5% of the time and
#' its CI covers much less than 95%, because the pooled variance is dominated by
#' the large, low-variance group. Welch is within Monte Carlo error of 0.05.
#'
#' ## 3. How many repetitions?
#'
#' Rearranging (40.3) gives the repetitions needed for a target MCSE
#' (eq. (40.4)): $n_{\text{sim}} = \hat p(1-\hat p)/\text{MCSE}^2$.
#'
#' **What this cell does.** Plots the running estimate of Welch's type I error
#' as data sets accumulate, with a $\pm 2$ MCSE band. **Output:** a figure.

#+ running
rej_w <- as.numeric(tt$out$Welch$p < 0.05)
k <- 1:n_sim; run <- cumsum(rej_w) / k; band <- 2 * sqrt(0.05 * 0.95 / k)
show_plot("running_estimate", function() {
  plot(k, run, type = "n", log = "x", ylim = c(0, 0.15), xlab = "number of simulated data sets", ylab = "type I error estimate",
       main = "Early estimates are noise")
  polygon(c(k, rev(k)), c(0.05 - band, rev(0.05 + band)), col = adjustcolor(COL["grey"], 0.25), border = NA)
  lines(k, run, col = COL["blue"], lwd = 1.5); abline(v = 100, lty = 3, col = COL["red"]); text(110, 0.12, "100 runs", col = COL["red"], adj = 0, cex = 0.8)
  legend("topright", c("0.05 +/- 2 MCSE", "running rejection rate (Welch)"), fill = c(adjustcolor(COL["grey"], 0.25), NA),
         border = NA, lty = c(NA, 1), col = c(NA, COL["blue"]), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** After 100 data sets the estimate can sit anywhere between
#' about 0.01 and 0.09; it settles only after a few thousand. To tell 5% from 4%
#' you need an MCSE of about 0.005, i.e. $0.05 \times 0.95 / 0.005^2 = 1900$ runs.
#'
#' ## 4. Compare methods on the same data sets
#'
#' For the difference between methods $A$ and $B$ (eq. (40.4a)):
#'
#' $$\operatorname{Var}(\hat\theta_A - \hat\theta_B) = \operatorname{Var}(\hat\theta_A) + \operatorname{Var}(\hat\theta_B) - 2\operatorname{Cov}(\hat\theta_A, \hat\theta_B)$$
#'
#' where $\hat\theta_A, \hat\theta_B$ are the two methods' performance
#' estimates. On shared data sets the [covariance](../../../glossary.md#covariance) is large and positive, so the
#' difference is estimated far more precisely: **common random numbers**.
#'
#' **What this cell does.** Runs 300 small simulation studies (200 data sets
#' each, groups of 20 and 20 with SDs 2 and 1) that estimate the difference in
#' type I error between Student and Welch, once on shared data sets and once on
#' independent ones. **Output:** a figure.

#+ crn
diff_rate <- function(paired) {
  g1 <- generate(200, 20, 20, 2, 1, 0); g2 <- if (paired) g1 else generate(200, 20, 20, 2, 1, 0)
  mean(two_tests(g1$x, g1$y)$out$Student$p < 0.05) - mean(two_tests(g2$x, g2$y)$out$Welch$p < 0.05)
}
dp <- replicate(300, diff_rate(TRUE)); di <- replicate(300, diff_rate(FALSE))
show_plot("common_random_numbers", function() {
  b <- seq(-0.2, 0.2, by = 0.005)
  ymax <- max(hist(dp, b, plot = FALSE)$counts, hist(di, b, plot = FALSE)$counts)
  hist(di, b, col = adjustcolor(COL["orange"], 0.6), border = NA, xlim = c(-0.08, 0.08), ylim = c(0, ymax),
       xlab = "estimated difference in type I error (Student - Welch)", ylab = "simulation studies", main = "Pairing makes the comparison far more precise")
  hist(dp, b, col = adjustcolor(COL["blue"], 0.6), border = NA, add = TRUE)
  legend("topright", c(sprintf("independent data sets: SD %.3f", sd(di)), sprintf("same data sets: SD %.3f", sd(dp))),
         fill = adjustcolor(COL[c("orange", "blue")], 0.6), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** Both designs centre on the same small difference, but
#' the paired estimates are many times more precise: with equal group sizes the
#' two tests compute the same $t$ statistic and differ only in degrees of
#' freedom, so on shared data sets they reject almost together and the shared
#' noise cancels. On independent data sets each rate brings its own Monte Carlo
#' noise.
#'
#' ## 5. A benchmark that everything passes is not a benchmark
#'
#' **What this cell does.** Runs both tests over four scenarios, from the easy
#' one (equal sizes, equal SDs) to ones designed to break an assumption, with
#' 2,000 data sets each. **Output:** a figure of type I error with Monte Carlo
#' intervals.

#+ scenarios
scen <- list("equal n, equal SD" = c(20, 20, 1, 1), "equal n, SD 2 vs 1" = c(20, 20, 2, 1),
             "small group has large SD" = c(10, 30, 2, 1), "small group has small SD" = c(10, 30, 1, 2))
grid <- t(sapply(scen, function(s) { g <- generate(2000, s[1], s[2], s[3], s[4], 0)
  sapply(two_tests(g$x, g$y)$out, function(r) mean(r$p < 0.05)) }))
show_plot("scenarios", function() {
  par(mar = c(4.5, 12, 3, 1)); yy <- nrow(grid):1
  plot(NA, xlim = range(c(grid - 0.02, grid + 0.02)), ylim = c(0.5, nrow(grid) + 0.5), yaxt = "n", ylab = "",
       xlab = "type I error (target 0.05)", main = "Only the hard scenarios separate the methods")
  axis(2, at = yy, labels = rownames(grid), las = 1, cex.axis = 0.8); abline(v = 0.05, lty = 2)
  cols <- COL[c("red", "blue")]
  for (j in 1:2) { y0 <- yy + (j - 1.5) * 0.25; p0 <- grid[, j]; m0 <- 1.96 * mcse(p0, 2000)
    points(p0, y0, pch = 19, col = cols[j]); arrows(p0 - m0, y0, p0 + m0, y0, angle = 90, code = 3, length = 0.03, col = cols[j]) }
  legend("topright", colnames(grid), col = cols, pch = 19, bty = "n", cex = 0.8)
}, width = 7.5, height = 4)
show_table(grid)

#' **What you see.** With equal group sizes both tests hold 0.05, even with
#' unequal SDs, so a benchmark built only from balanced designs would call them
#' equivalent. With unequal sizes Student's t is too liberal when the small
#' group is noisier and too conservative in the reverse case; Welch is fine
#' throughout. Always include the null, and scenarios where a method should fail.
#'
#' # Problems
#'
#' ## Problem 1: Repetitions for a target precision
#'
#' **Your task.** How many repetitions give an MCSE of 0.005 for a type I error
#' near 0.05 (eq. (40.4))?
#'
#' **What you should see.** 1900.

#+ problem1
exercise({
  p1 <- 0.05; target <- 0.005
  n_needed <- p1 * (1 - p1) / .___^2
  cat(sprintf("n_sim = %.0f\n", n_needed))
})
## SOLUTION (uncomment to check)
# p1 <- 0.05; target <- 0.005
# n_needed <- p1 * (1 - p1) / target^2
# cat(sprintf("n_sim = %.0f\n", n_needed))

#' **Explanation.** Halving the MCSE needs four times the repetitions.
#'
#' ## Problem 2: Is "4% from 100 runs" evidence of anything?
#'
#' **Your task.** A paper reports a false positive rate of 0.04 from 100
#' simulated data sets. Compute its MCSE and a 95% Monte Carlo interval.
#'
#' **What you should see.** MCSE 0.0196; interval from about 0.002 to 0.078,
#' which includes 0.05.

#+ problem2
exercise({
  p2 <- 0.04; n2 <- 100
  se2 <- sqrt(p2 * (1 - p2) / .___)
  cat(sprintf("MCSE = %.4f;  95%% interval %.3f to %.3f\n", se2, p2 - 1.96 * se2, p2 + 1.96 * se2))
})
## SOLUTION (uncomment to check)
# p2 <- 0.04; n2 <- 100
# se2 <- sqrt(p2 * (1 - p2) / n2)
# cat(sprintf("MCSE = %.4f;  95%% interval %.3f to %.3f\n", se2, p2 - 1.96 * se2, p2 + 1.96 * se2))

#' **Explanation.** 100 runs cannot distinguish 4% from 5% (or from 7%); the
#' reported number is mostly noise.
#'
#' ## Problem 3: The Monte Carlo error of a bias
#'
#' **Your task.** Across 1,000 simulated data sets an [estimator](../../../glossary.md#estimator) has mean bias
#' 0.03 and empirical SE 0.5. Is the bias distinguishable from 0?
#'
#' **What you should see.** MCSE 0.0158; bias / MCSE = 1.9, so not clearly.

#+ problem3
exercise({
  bias3 <- 0.03; empse3 <- 0.5; n3 <- 1000
  mc3 <- empse3 / sqrt(.___)
  cat(sprintf("MCSE(bias) = %.4f;  bias / MCSE = %.1f\n", mc3, bias3 / mc3))
})
## SOLUTION (uncomment to check)
# bias3 <- 0.03; empse3 <- 0.5; n3 <- 1000
# mc3 <- empse3 / sqrt(n3)
# cat(sprintf("MCSE(bias) = %.4f;  bias / MCSE = %.1f\n", mc3, bias3 / mc3))

#' **Explanation.** A bias smaller than about two MCSEs cannot be separated
#' from simulation noise; run more data sets before claiming it.
#'
#' ## What to take away
#'
#' 1. Write ADEMP before coding.
#' 2. Report the MCSE with every simulated performance number.
#' 3. Choose $n_{\text{sim}}$ from the precision you need (about 2,000 for a 5%
#'    error rate).
#' 4. Compare methods on the same simulated data sets.
#' 5. Include the null and scenarios where a method should fail.
#'
#' **Next:** [Module 20](../bioinformatics/20_bulk_rnaseq_differential_expression.nb.html) (the applied modules).
