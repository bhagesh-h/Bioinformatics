#' ---
#' title: "Module 07 - t-tests, rank tests, and permutation tests"
#' output: html_notebook
#' ---
#'

#' # Module 07: t-tests, rank tests, and permutation tests
#'
#' **Curriculum link:** `stats.md` -> Topic 7, equations (7.1)-(7.7a)
#' ([Topic 7](../../../stats.md#topic-7-t-tests-rank-tests-and-permutation-tests))
#' **Assumes:** `06`.
#'
#' **Next:** [Module 08 Multiple testing](08_multiple_testing.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | paired, pooled and Welch [t-tests](../../../glossary.md#t-test) from their formulas, eqs. (7.1)-(7.4) | writing a test function |
#' | why Welch is the safe default | `t.test(x, y)` |
#' | a t-test is a [linear model](../../../glossary.md#linear-regression), eq. (7.5) | `lm` |
#' | what [Mann-Whitney](../../../glossary.md#mann-whitney-test) tests: $P(Y_1 > Y_2)$, eqs. (7.6)-(7.7) | ranks (`rank`) |
#' | exact sign-flip [permutation](../../../glossary.md#permutation-test) for pairs, eq. (7.7a) | enumerating all sign patterns |
#'
#' **Where this fits.** Module 06 built the general logic of tests; here it is
#' applied to two-group comparisons with t-tests, rank tests and permutation
#' tests, with their assumptions. Omics runs thousands of such tests at once,
#' which is the problem of Module 08.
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

course_setup("07_ttests_ranks_permutation")
set.seed(7)

#' ## 1. The three t-tests from their formulas
#'
#' Paired (7.1), pooled (7.2) and Welch (7.3)-(7.4):
#'
#' $$t = \frac{\bar{d}}{s_d/\sqrt{n}}, \qquad t = \frac{\bar{y}_1 - \bar{y}_2}{s_p\sqrt{1/n_1 + 1/n_2}}, \qquad t_W = \frac{\bar{y}_1 - \bar{y}_2}{\sqrt{s_1^2/n_1 + s_2^2/n_2}}, \quad \nu = \frac{\left(s_1^2/n_1 + s_2^2/n_2\right)^{2}}{\frac{(s_1^2/n_1)^2}{n_1-1} + \frac{(s_2^2/n_2)^2}{n_2-1}}$$
#'
#' where $\bar d$, $s_d$ are the mean and SD of $n$ paired differences, $s_p$ the
#' pooled SD, $s_1^2, s_2^2$ the group [variances](../../../glossary.md#variance) and $\nu$ Welch's degrees of
#' freedom (non-integer).
#'
#' **What this cell does.** Writes Welch's test from the formula and checks it
#' against the built-in function; also shows that a paired t-test is a one-sample
#' test on differences. **Output:** a table.

#+ ttests
welch <- function(a, b) {
  va <- var(a) / length(a); vb <- var(b) / length(b)
  t <- (mean(a) - mean(b)) / sqrt(va + vb)
  nu <- (va + vb)^2 / (va^2 / (length(a) - 1) + vb^2 / (length(b) - 1))
  c(t = t, nu = nu, p = 2 * pt(abs(t), nu, lower.tail = FALSE))
}
a <- rnorm(8, 1, 1); b <- rnorm(20, 0, 2)
w <- welch(a, b)
pre <- rnorm(10, 10, 2); post <- pre + rnorm(10, 0.8, 0.7)
show_table(data.frame(test = c("Welch by hand", "Welch built in", "paired", "one-sample on differences"),
                      t = c(w["t"], t.test(a, b)$statistic, t.test(post, pre, paired = TRUE)$statistic, t.test(post - pre)$statistic),
                      p = c(w["p"], t.test(a, b)$p.value, t.test(post, pre, paired = TRUE)$p.value, t.test(post - pre)$p.value)), digits = 5)
cat(sprintf("Welch df = %.2f (not an integer)\n", w["nu"]))

#' **What you see.** The hand-written test matches the library exactly, and the
#' paired test *is* the one-sample test on differences.
#'
#' ### Why Welch should be the default
#'
#' **What this cell does.** With $n_1 = 5$, $n_2 = 20$ and no true difference,
#' varies the SD of the small group and records the false positive rates of the
#' pooled t, Welch and Mann-Whitney tests. **Output:** a figure.

#+ welchcal
ratios <- c(1, 1.5, 2, 3, 4)
res <- sapply(ratios, function(r) rowMeans(replicate(2000, { A <- rnorm(5, 0, r); B <- rnorm(20)
  c(t.test(A, B, var.equal = TRUE)$p.value, t.test(A, B)$p.value, wilcox.test(A, B)$p.value) < 0.05 })))
show_plot("welch_calibration", function() {
  matplot(ratios, t(res), type = "b", pch = 19, lty = 1, col = COL[c("red", "blue", "orange")],
          xlab = "SD of the small group / SD of the large group", ylab = "false positive rate",
          main = "Unequal spread and unequal n: only Welch holds 5%")
  abline(h = 0.05, lty = 2); legend("topleft", c("pooled t", "Welch", "Mann-Whitney"), col = COL[c("red", "blue", "orange")], lwd = 2, bty = "n")
}, width = 7, height = 3.6)

#' **What you see.** When the small group is the noisier one, the pooled t-test
#' and Mann-Whitney reject far more than 5%; Welch stays at 5%. Welch costs almost
#' nothing when variances are equal, so use it by default.
#'
#' ## 2. A t-test is a linear model
#'
#' Coding $x_i = 1$ for group 2 and 0 for group 1 (eq. (7.5)):
#'
#' $$y_i = \beta_0 + \beta_1 x_i + \varepsilon_i, \qquad \hat\beta_1 = \bar{y}_2 - \bar{y}_1$$
#'
#' **What this cell does.** Fits the regression and the pooled t-test on the same
#' data. **Output:** estimate, t and p from both.

#+ tlm
g <- data.frame(x = rep(0:1, each = 12)); g$y <- 5 + g$x + rnorm(24, 0, 1.5)
f <- lm(y ~ x, g); tt <- t.test(y ~ x, g, var.equal = TRUE)
show_table(data.frame(method = c("regression slope", "pooled t-test"),
                      estimate = c(coef(f)["x"], diff(tt$estimate)),
                      t = c(summary(f)$coef["x", 3], -tt$statistic), p = c(summary(f)$coef["x", 4], tt$p.value)), digits = 6)

#' **What you see.** Identical to machine precision. Everything that follows
#' ([ANOVA](../../../glossary.md#anova), [covariates](../../../glossary.md#covariate), limma) extends this model.
#'

#' **What this cell does.** Plots the 24 values against the group code (0 or
#' 1), the two group means, and the regression line through them. **Output:** a
#' figure.

#+ fig_ttest_as_lm
show_plot("ttest_as_lm", function() {
  plot(g$x + runif(24, -0.05, 0.05), g$y, pch = 19, col = COL["blue"], xaxt = "n", xlab = "", ylab = "y", main = "A two-group comparison is a straight line")
  axis(1, at = 0:1, labels = c("group 0", "group 1")); segments(0, coef(f)[1], 1, sum(coef(f)), col = COL["red"], lwd = 2)
  legend("topleft", sprintf("slope = %.2f = difference in means", coef(f)[2]), col = COL["red"], lwd = 2, bty = "n", cex = 0.8)
}, width = 5.5, height = 3.8)

#' **What you see.** With $x$ coded 0 and 1 the regression line joins the two
#' group means, so its slope is the difference in means and its t-test is the
#' pooled t-test.
#'
#' ## 3. What Mann-Whitney actually tests
#'
#' Rank all $N = n_1 + n_2$ values; $R_1$ is the rank sum of group 1
#' (eqs. (7.6)-(7.7)):
#'
#' $$U_1 = R_1 - \frac{n_1(n_1+1)}{2}, \qquad \frac{U_1}{n_1 n_2} = \widehat{\Pr}(Y_1 > Y_2) + \tfrac{1}{2}\widehat{\Pr}(Y_1 = Y_2) = \widehat{\mathrm{AUC}}$$
#'
#' where $U_1$ counts the pairs in which the group-1 value is larger. It tests
#' $P(Y_1 > Y_2) = 0.5$, which is a median test only if the two shapes are
#' identical.
#'
#' **What this cell does.** Two groups with the **same median** (0) but different
#' shapes (one symmetric, one [skewed](../../../glossary.md#skewness) right with a long tail), $n = 200$ each.
#' Computes the medians, $\widehat{\Pr}(Y_1 > Y_2)$ and the Mann-Whitney [p-value](../../../glossary.md#p-value),
#' and plots both distributions. **Output:** a table and a figure.

#+ mw
y1 <- rnorm(200); y2 <- rexp(200) - log(2)                # median exactly 0, right-skewed
wt <- wilcox.test(y1, y2)
show_table(data.frame(quantity = c("median group 1", "median group 2", "P(Y1 > Y2) = U / (n1 n2)", "Mann-Whitney p"),
                      value = c(median(y1), median(y2), wt$statistic / (200 * 200), wt$p.value)), digits = 4)
show_plot("mann_whitney", function() {
  br <- seq(-4, 6, length.out = 60)
  hist(y1, breaks = br, col = adjustcolor(COL["blue"], 0.6), border = NA, main = "Same medians, different shapes", xlab = "value", ylim = c(0, 40))
  hist(y2[y2 < 6], breaks = br, col = adjustcolor(COL["red"], 0.6), border = NA, add = TRUE); abline(v = 0, lwd = 2)
  legend("topright", c("group 1 (normal)", "group 2 (skewed)", "both medians = 0"), fill = c(adjustcolor(COL[c("blue", "red")], 0.6), NA),
         border = NA, lwd = c(NA, NA, 2), bty = "n")
})

#' **What you see.** The medians agree, yet $P(Y_1 > Y_2)$ is not 0.5 and the
#' p-value may be small: Mann-Whitney detected a difference in *distribution*,
#' not in medians. Report it as a probabilistic index (an [AUC](../../../glossary.md#auc)), not as "the
#' medians differ".
#'
#' ## 4. Exact permutation for paired data
#'
#' Under $H_0$ each paired difference is equally likely to be positive or
#' negative, so flipping signs gives the null distribution (eq. (7.7a)):
#'
#' $$p = \frac{\#\big\{\mathbf{s} \in \{-1,+1\}^n : \big|\sum_i s_i d_i\big| \ge \big|\sum_i d_i\big|\big\}}{2^n}$$
#'
#' where $d_i$ are the $n$ differences and $\mathbf s$ a choice of sign for each.
#'
#' **What this cell does.** For 8 paired differences, enumerates all $2^8 = 256$
#' sign patterns, plots the null distribution of $\sum s_i d_i$ and compares the
#' exact p-value with the paired t-test.
#'
#' **New code.** `expand.grid(rep(list(c(-1, 1)), 8))` lists all 256 sign patterns.

#+ signflip
d <- (post - pre)[1:8]
signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), 8)))
null <- signs %*% d
p_exact <- mean(abs(null) >= abs(sum(d)))
cat(sprintf("exact sign-flip p = %.4f;  paired t-test p = %.4f\n", p_exact, t.test(d)$p.value))
show_plot("sign_flip", function() {
  hist(null, breaks = 40, col = "grey70", border = "white", main = "All 256 sign patterns: the exact null distribution",
       xlab = "sum of signed differences"); abline(v = c(sum(d), -sum(d)), col = COL["red"], lwd = 2, lty = c(1, 2))
}, width = 7, height = 3.4)

#' **What you see.** The exact p-value is close to the t-test's. With 8 pairs the
#' smallest possible [two-sided](../../../glossary.md#one-sided-and-two-sided-tests) p is $2/256$: exact tests have a granular set of
#' possible p-values. Permutation is exact only when the permuted units are
#' exchangeable under $H_0$ (never shuffle cells across donors).
#'
#' # Problems
#'
#' ## Problem 1: Welch degrees of freedom
#'
#' **Your task.** Using `welch()`, compute $\nu$ for (a) two groups of 10 with
#' equal SD and (b) $n_1 = 5$ with SD 4 and $n_2 = 30$ with SD 1.
#'
#' **What you should see.** About 18 in (a); close to 4 in (b): Welch uses the
#' small, noisy group's [degrees of freedom](../../../glossary.md#degrees-of-freedom).

#+ problem1
exercise({
  nu_a <- welch(rnorm(10), rnorm(10))["nu"]
  nu_b <- welch(rnorm(5, 0, .___), rnorm(.___, 0, 1))["nu"]
  cat(sprintf("(a) nu = %.1f;  (b) nu = %.1f\n", nu_a, nu_b))
})
## SOLUTION (uncomment to check)
# nu_a <- welch(rnorm(10), rnorm(10))["nu"]
# nu_b <- welch(rnorm(5, 0, 4), rnorm(30, 0, 1))["nu"]
# cat(sprintf("(a) nu = %.1f;  (b) nu = %.1f\n", nu_a, nu_b))

#' **Explanation.** When one group dominates the SE, its degrees of freedom
#' dominate $\nu$, and the critical value widens accordingly.
#'
#' ## Problem 2: Mann-Whitney as an AUC
#'
#' **Your task.** Compute $\widehat{\Pr}(Y_1 > Y_2)$ directly by comparing every
#' pair (for `y1`, `y2` of section 3) and check it equals $U/(n_1 n_2)$.
#'
#' **Hint.** All pairwise comparisons: `outer(y1, y2, ">")`.
#'
#' **What you should see.** Two identical numbers: the pairwise proportion equals $U/(n_1 n_2)$.

#+ problem2
exercise({
  auc <- mean(outer(y1, .___, ">"))
  cat(sprintf("pairwise P(Y1 > Y2) = %.4f;  U / (n1 n2) = %.4f\n", auc, wilcox.test(y1, y2)$statistic / 40000))
})
## SOLUTION (uncomment to check)
# auc <- mean(outer(y1, y2, ">"))
# cat(sprintf("pairwise P(Y1 > Y2) = %.4f;  U / (n1 n2) = %.4f\n", auc, wilcox.test(y1, y2)$statistic / 40000))

#' **Explanation.** They are identical: the Mann-Whitney statistic is the ROC AUC
#' of Topic 31.
#'
#' ## What to take away
#'
#' 1. Paired t = one-sample t on differences; Welch is the safe two-sample default.
#' 2. A t-test is a linear model with a 0/1 predictor.
#' 3. Mann-Whitney tests $P(Y_1 > Y_2)$, not medians.
#' 4. Permutation tests are exact under exchangeability.
#'
#' **Next:** [Module 08](08_multiple_testing.nb.html).
