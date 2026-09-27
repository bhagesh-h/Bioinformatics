#' ---
#' title: "Foundations 5 - Confidence intervals and p-values"
#' output: html_notebook
#' ---
#'

#' # Foundations 5: Confidence intervals and p-values
#'
#' **Curriculum link:** `stats.md` -> Part 0, §0.7-§0.8, equations (0.34)-(0.40)
#' ([0.7 Confidence intervals](../../../stats.md#07-confidence-intervals),
#' [0.8 p-values](../../../stats.md#08-p-values-what-they-are-the-kinds-and-how-thresholds-get-chosen))
#' **Assumes:** `F1`-`F4`.
#'
#' **Next:** [F6 Connecting variables](F6_connecting_variables.nb.html).
#'
#' ## Why this module matters most
#'
#' [Confidence intervals](../../../glossary.md#confidence-interval) and
#' [p-values](../../../glossary.md#p-value) are what every paper reports and what is
#' most often misread. Both describe a **procedure** repeated many times, not your
#' particular result. This module builds both from scratch and checks them by
#' simulation.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | building a 95% CI, and what "95%" [means](../../../glossary.md#mean) | t [quantiles](../../../glossary.md#quantile) (`qt`) |
#' | reading the width, not just "excludes 0" | a function that returns two numbers |
#' | a p-value from shuffling labels (a [permutation test](../../../glossary.md#permutation-test)) | shuffling (`sample`) |
#' | kinds of p-value; one- vs [two-sided](../../../glossary.md#one-sided-and-two-sided-tests); p-hacking | built-in tests (`t.test`, `wilcox.test`) |
#' | [type I](../../../glossary.md#type-i-error)/[type II](../../../glossary.md#type-ii-error) errors, [power](../../../glossary.md#power), [multiple testing](../../../glossary.md#multiple-testing) | |
#'
#' **Where this fits.** F4 measured how much an [estimate](../../../glossary.md#estimate) varies. Here that
#' uncertainty becomes the two tools every paper reports: a confidence interval
#' (the range of plausible values) and a p-value (how surprising the data would
#' be if nothing were going on). F6 moves from one [variable](../../../glossary.md#variable) to the relationship
#' between two.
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

course_setup("F5_confidence_intervals_and_pvalues")
set.seed(4)
TRUE_MU <- 50; TRUE_SIGMA <- 10

#' ## 1. Building a confidence interval
#'
#' Every interval in this course has one shape (eqs. (0.34)-(0.36)):
#'
#' $$\text{estimate} \pm c \times \mathrm{SE}, \qquad \bar{y} \pm t_{0.975,\, n - 1} \times \frac{s}{\sqrt{n}}$$
#'
#' where SE is the [standard error](../../../glossary.md#standard-error) (F4), $c$ a critical value chosen so the
#' procedure succeeds 95% of the time, $\bar y$ and $s$ the [sample](../../../glossary.md#sample) mean and SD,
#' and $t_{0.975, n-1}$ the 97.5% quantile of the [t distribution](../../../glossary.md#t-distribution) with $n - 1$
#' [degrees of freedom](../../../glossary.md#degrees-of-freedom) (1.96 would be the normal value; with $\sigma$ estimated we
#' need the slightly larger t value).
#'
#' **What this cell does.** Draws 16 values from $\mathcal{N}(50, 10^2)$ and builds
#' the interval step by step. **Output:** each ingredient and the interval.

#+ build
n <- 16
s_ <- rnorm(n, TRUE_MU, TRUE_SIGMA)
ybar <- mean(s_); s <- sd(s_); se <- s / sqrt(n)
crit <- qt(0.975, n - 1)
lo <- ybar - crit * se; hi <- ybar + crit * se
cat(sprintf("ybar = %.3f,  s = %.3f,  SE = s/sqrt(n) = %.3f\n", ybar, s, se))
cat(sprintf("critical value t(0.975, %d) = %.3f   (normal would be 1.960)\n", n - 1, crit))
cat(sprintf("95%% CI = %.2f +/- %.3f x %.3f = (%.2f, %.2f);  truth %.0f\n", ybar, crit, se, lo, hi, TRUE_MU))


#' **What this cell does.** Draws the 16 values, their mean, the 95% interval
#' built from them, and the truth; below, the $t$ [distribution](../../../glossary.md#distribution) with 15 degrees
#' of freedom against the normal, with the two critical values. **Output:** a
#' two-panel figure.

#+ fig_build_ci
show_plot("build_ci", function() {
  par(mfrow = c(2, 1), mar = c(4, 2, 2.5, 1))
  plot(s_, rep(0, n), pch = 19, col = adjustcolor(COL["blue"], 0.6), ylim = c(-0.5, 1), yaxt = "n", ylab = "", xlab = "value", main = "One sample, one interval")
  arrows(lo, 0.5, hi, 0.5, angle = 90, code = 3, length = 0.05, col = COL["red"], lwd = 2); points(ybar, 0.5, pch = 15, col = COL["red"]); abline(v = TRUE_MU, lty = 2)
  curve(dnorm(x), -4, 4, col = COL["grey"], xlab = "standardised distance", ylab = ""); curve(dt(x, n - 1), -4, 4, add = TRUE, col = COL["purple"])
  abline(v = c(1.96, crit), lty = 3, col = COL[c("grey", "purple")])
  legend("topright", c("normal", "t, 15 df"), col = COL[c("grey", "purple")], lty = 1, bty = "n", cex = 0.8)
}, width = 7, height = 4.6)

#' **What you see.** The interval is the sample mean plus or minus a critical
#' value times the SE. Because $s$ is estimated from only 16 values, the $t$
#' distribution has heavier tails than the normal, so its critical value (2.13)
#' is a little larger than 1.96.
#'
#' ## 2. What "95% confident" means
#'
#' **What this cell does.** Defines a function `ci()` that returns an interval,
#' builds 10,000 intervals at four confidence levels and counts how often each
#' contains the truth, then draws 50 of them.
#' **Output:** a coverage table and a figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `def ci(x, level=0.95): ... return lo, hi` | `ci <- function(x, level = 0.95) { ...; c(lo, hi) }` | a function with a default argument that returns two numbers |

#+ coverage
ci <- function(x, level = 0.95) {
  se_ <- sd(x) / sqrt(length(x))
  cc <- qt(0.5 + level / 2, length(x) - 1)
  c(mean(x) - cc * se_, mean(x) + cc * se_)
}
res <- data.frame()
for (level in c(0.80, 0.90, 0.95, 0.99)) {
  hits <- mean(replicate(10000, { iv <- ci(rnorm(16, TRUE_MU, TRUE_SIGMA), level); iv[1] <= TRUE_MU & TRUE_MU <= iv[2] }))
  res <- rbind(res, data.frame(level = level, fraction_containing_mu = hits))
}
show_table(res)
show_plot("coverage", function() {
  plot(NA, xlim = c(35, 65), ylim = c(1, 50), yaxt = "n", xlab = "value", ylab = "50 repeat experiments",
       main = "95% intervals from 50 experiments: red ones miss mu")
  for (i in 1:50) {
    iv <- ci(rnorm(16, TRUE_MU, TRUE_SIGMA)); ok <- iv[1] <= TRUE_MU & TRUE_MU <= iv[2]
    segments(iv[1], i, iv[2], i, col = if (ok) COL["blue"] else COL["red"], lwd = if (ok) 1.2 else 2.5)
  }
  abline(v = TRUE_MU, lty = 2)
}, height = 4.8)

#' **What you see.** Each level delivers its promise. In the picture about 1 in
#' 20 intervals (red) misses. The correct reading is about the **method**: "if I
#' repeated this experiment, 95% of the intervals I built would contain $\mu$".
#' The common reading, "95% [probability](../../../glossary.md#probability) that $\mu$ is in *my* interval", is wrong:
#' your interval is now fixed, and $\mu$ either is in it or is not. (That
#' statement is a Bayesian [credible interval](../../../glossary.md#credible-interval), Topic 33.)
#'
#' ## 3. Read the width, not just whether it excludes zero
#'
#' **What this cell does.** Two studies, both "not significant": a large precise
#' one (estimate 0.1, SE 0.15) and a small noisy one (estimate 2.5, SE 1.55). It
#' computes their intervals and p-values and draws them.

#+ width
studies <- data.frame(study = c("large, precise", "small, noisy"), estimate = c(0.1, 2.5), SE = c(0.15, 1.55))
studies$CI_low <- studies$estimate - 1.96 * studies$SE
studies$CI_high <- studies$estimate + 1.96 * studies$SE
studies$p <- 2 * pnorm(abs(studies$estimate / studies$SE), lower.tail = FALSE)
show_table(studies)
show_plot("width", function() {
  plot(NA, xlim = c(-1, 6), ylim = c(0.4, 2.6), yaxt = "n", xlab = "effect", ylab = "",
       main = "Both cross zero; only the width tells them apart")
  axis(2, at = 1:2, labels = studies$study, las = 1, cex.axis = 0.8)
  segments(studies$CI_low, 1:2, studies$CI_high, 1:2, lwd = 6, col = COL[c("blue", "red")])
  points(studies$estimate, 1:2, pch = 19); abline(v = 0, lty = 2)
}, height = 2.8)

#' **What you see.** The precise study rules out anything bigger than about 0.4:
#' an informative result ("the effect, if any, is small"). The noisy study is
#' compatible with 0, with 2 and with 5: absence of evidence, not evidence of
#' absence. Writing both as "no significant difference" throws away what
#' distinguishes them.
#'
#' ## 4. What a p-value is
#'
#' Assume nothing is going on ($H_0$, the
#' [null hypothesis](../../../glossary.md#null-and-alternative-hypothesis)); ask how
#' surprising your data would be (eqs. (0.37)-(0.38)):
#'
#' $$T = \frac{\text{estimate} - \text{value under } H_0}{\mathrm{SE}(\text{estimate})}, \qquad p = P\big(|T| \ge |t_{\text{obs}}| \ \big|\ H_0 \text{ true}\big)$$
#'
#' where $T$ is the [test statistic](../../../glossary.md#test-statistic) and
#' $t_{\text{obs}}$ its value in your data. A **permutation test** computes this
#' probability directly: if the group labels are meaningless under $H_0$,
#' shuffling them shows the differences chance alone produces.
#'
#' **What this cell does.** Two groups of 14 with a real shift of 2.4. It shuffles
#' the pooled values 20,000 times, recomputes the difference each time, and counts
#' how often chance matches the observed difference; then compares with a [t-test](../../../glossary.md#t-test).
#' **Output:** two p-values and a [histogram](../../../glossary.md#histogram).
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `np.concatenate([a, b])` | `c(a, b)` | join two vectors |
#' | `rng.permutation(x)` | `sample(x)` | the same values in a random order |

#+ permutation
NPG <- 14; SHIFT <- 2.4
ga <- rnorm(NPG, 50, 2); gb <- rnorm(NPG, 50 + SHIFT, 2)
obs <- mean(gb) - mean(ga)
pooled <- c(ga, gb)
null_diffs <- replicate(20000, { perm <- sample(pooled); mean(perm[(NPG + 1):(2 * NPG)]) - mean(perm[1:NPG]) })
p_perm <- mean(abs(null_diffs) >= abs(obs))
cat(sprintf("observed difference = %+.3f\n", obs))
cat(sprintf("p (permutation) = %.4f;  p (t-test) = %.4f\n", p_perm, t.test(gb, ga, var.equal = TRUE)$p.value))
show_plot("permutation", function() {
  hist(null_diffs, breaks = 80, col = "grey70", border = NA, xlim = range(c(null_diffs, obs, -obs)),
       main = "The p-value is the share of shuffles beyond the red lines",
       xlab = "difference in means", ylab = "shuffles")
  abline(v = obs, col = COL["red"], lwd = 2); abline(v = -obs, col = COL["red"], lty = 2)
})

#' **What you see.** Shuffled labels almost never produce a difference as large
#' as the observed one, so $p$ is tiny, and the t-test agrees. Read the
#' definition off the picture: $p = P(\text{data this extreme} \mid H_0)$. It is
#' **not** $P(H_0 \mid \text{data})$ (F2, section 5; problem 2 below).
#'
#' ## 5. Several kinds of p-value for one comparison
#'
#' **What this cell does.** Tests one comparison (14 vs 14, true shift 0.9) five
#' ways and lists what each assumes. **Output:** a table.

#+ kinds
a <- rnorm(14, 0, 1); b <- rnorm(14, 0.9, 1)
pool <- c(a, b); ob <- mean(b) - mean(a)
nd <- replicate(20000, { q <- sample(pool); mean(q[15:28]) - mean(q[1:14]) })
boot <- replicate(20000, mean(sample(b, replace = TRUE)) - mean(sample(a, replace = TRUE)))
show_table(data.frame(
  method = c("Student t-test", "Welch t-test", "permutation", "Mann-Whitney (ranks)", "bootstrap"),
  assumes = c("normal, equal variances", "normal", "labels exchangeable", "nothing about shape",
              "sample represents population"),
  p = c(t.test(a, b, var.equal = TRUE)$p.value, t.test(a, b)$p.value, mean(abs(nd) >= abs(ob)),
        wilcox.test(a, b)$p.value, 2 * min(mean(boot <= 0), mean(boot >= 0)))), digits = 4)

#' **What you see.** On clean data they agree closely. They diverge when their
#' assumptions diverge (skew, [outliers](../../../glossary.md#outlier), structure). A permutation must shuffle
#' **within** the design's structure (within batches, within pairs), or it builds
#' the wrong null (exercise E2).
#'

#' **What this cell does.** Plots the five p-values for the same comparison on
#' a log scale, with the 0.05 line. **Output:** a figure.

#+ fig_p_kinds
p_list <- c(t.test(a, b, var.equal = TRUE)$p.value, t.test(a, b)$p.value, mean(abs(nd) >= abs(ob)), wilcox.test(a, b)$p.value, 2 * min(mean(boot <= 0), mean(boot >= 0)))
show_plot("p_kinds", function() {
  par(mar = c(4.5, 8, 3, 1))
  barplot(rev(pmax(p_list, 1e-5)), names.arg = rev(c("Student t", "Welch t", "permutation", "Mann-Whitney", "bootstrap")), horiz = TRUE, las = 1, log = "x",
          col = COL["blue"], xlab = "p-value (log scale)", main = "Different assumptions, similar answers")
  abline(v = 0.05, lty = 2, col = COL["red"])
}, width = 7, height = 3.4)

#' **What you see.** All five methods agree roughly here because the data are
#' well behaved; they differ in what they assume, which matters when data are
#' skewed, small or unequal in spread.
#'
#' ## 6. One-sided tests and p-hacking
#'
#' A one-sided p-value is half the two-sided one when the effect goes the
#' predicted way; it is legitimate only if declared in advance. Trying several
#' analyses and reporting the smallest p inflates the false positive rate.
#'
#' **What this cell does.** 5,000 experiments with **no** real difference, each
#' analysed four ways (two-sided t, each one-sided t, [Mann-Whitney](../../../glossary.md#mann-whitney-test)). Compares
#' "decide in advance" with "report the smallest of four". **Output:** a table and
#' a bar chart.

#+ phacking
honest <- hacked <- 0
for (r in 1:5000) {
  x <- rnorm(15); y <- rnorm(15)
  ps <- c(t.test(x, y, var.equal = TRUE)$p.value, t.test(x, y, var.equal = TRUE, alternative = "less")$p.value,
          t.test(x, y, var.equal = TRUE, alternative = "greater")$p.value, wilcox.test(x, y)$p.value)
  honest <- honest + (ps[1] < 0.05); hacked <- hacked + (min(ps) < 0.05)
}
rates <- data.frame(strategy = c("pre-specified test", "smallest of 4 analyses"),
                    false_positive_rate = c(honest, hacked) / 5000)
show_table(rates)
show_plot("p_hacking", function() {
  barplot(rates$false_positive_rate, names.arg = rates$strategy, col = COL[c("blue", "red")],
          ylab = "false positive rate", main = "Nothing is going on in any experiment")
  abline(h = 0.05, lty = 2)
}, width = 6, height = 3.2)

#' **What you see.** The pre-specified test keeps 5%; picking the best of four
#' roughly doubles it. A p-value describes the procedure that produced it, and
#' "try things until one works" does not have a 5% error rate. Decide the
#' analysis before seeing the [outcome](../../../glossary.md#outcome).
#'
#' ## 7. Two kinds of error, and many tests at once
#'
#' (eqs. (0.39)-(0.40)):
#'
#' $$\alpha = P(\text{reject } H_0 \mid H_0 \text{ true}), \qquad \beta = P(\text{do not reject } H_0 \mid H_0 \text{ false}), \qquad \mathrm{FWER} = 1 - (1 - \alpha)^{G}$$
#'
#' where $\alpha$ is the [significance level](../../../glossary.md#significance-level)
#' (type I error rate), $\beta$ the type II error rate, $1 - \beta$ the power, and
#' FWER the [family-wise error rate](../../../glossary.md#family-wise-error-rate):
#' the chance of at least one false positive among $G$ independent null tests.
#'
#' **What this cell does.** For several $\alpha$ it measures the false positive rate
#' (no effect) and power (true effect of 1 SD, $n = 15$ per group), and plots
#' the FWER against $G$. **Output:** a table and a two-panel figure.

#+ errors
errs <- data.frame()
for (alpha in c(0.20, 0.10, 0.05, 0.01, 0.001)) {
  fp <- mean(replicate(3000, t.test(rnorm(15), rnorm(15), var.equal = TRUE)$p.value < alpha))
  tp <- mean(replicate(3000, t.test(rnorm(15), rnorm(15, 1), var.equal = TRUE)$p.value < alpha))
  errs <- rbind(errs, data.frame(alpha = alpha, type_I_rate = fp, power = tp))
}
show_table(errs)
show_plot("errors", function() {
  par(mfrow = c(1, 2))
  plot(errs$type_I_rate, errs$power, type = "b", pch = 19, col = COL["purple"], xlab = "false positive rate",
       ylab = "power", main = "Stricter alpha: fewer false alarms, less power")
  text(errs$type_I_rate, errs$power, paste("alpha =", errs$alpha), pos = 4, cex = 0.7)
  G <- 1:100
  plot(G, 1 - 0.95^G, type = "l", lwd = 2, col = COL["red"], xlab = "number of null tests G",
       ylab = "P(at least one p < 0.05)", main = "FWER = 1 - 0.95^G")
}, width = 11, height = 3.6)

#' **What you see.** The type I rate equals $\alpha$ by construction; lowering
#' $\alpha$ also lowers power. With 14 null tests the chance of at least one
#' false positive already passes 50%; with 20,000 genes it is certain, which is
#' why genomics controls the [false discovery rate](../../../glossary.md#false-discovery-rate) instead (Topic 8). 0.05 is a
#' convention, not a law.
#'
#' # Problems
#'
#' ## Problem 1: Does the interval still work on ugly data?
#'
#' The t-interval assumes the mean is roughly normal. Here is a [skewed](../../../glossary.md#skewness)
#' ([log-normal](../../../glossary.md#log-normal-distribution)) [population](../../../glossary.md#population) whose true mean we know:
#'
#' **What this cell does.** Computes the true mean of a log-normal population
#' from its formula (eq. (0.26)), draws 100,000 values to show the population's
#' shape, and marks the true mean. **Output:** a figure.

#+ problem1_setup
pop_mean <- exp(0 + 1.2^2 / 2)               # mean of a log-normal, eq. (0.26)
draws <- rlnorm(100000, 0, 1.2)
show_plot("skewed_population", function() {
  hist(draws[draws < 12], breaks = 80, col = COL["purple"], border = NA, main = "A skewed population",
       xlab = "value", ylab = "count")
  abline(v = pop_mean, col = COL["red"], lwd = 2)
}, width = 7, height = 3.2)

#' **Your task.** For $n$ = 5, 15, 50, 200, build 5,000 95% intervals with `ci()`
#' and record how often they contain `pop_mean`.
#'
#' **What you should see.** Coverage well below 95% at small $n$ (about 80% at
#' $n = 5$), approaching 95% as $n$ grows: the [CLT](../../../glossary.md#central-limit-theorem) at work.

#+ problem1
exercise({
  res <- data.frame()
  for (n in c(5, 15, 50, 200)) {
    hits <- mean(replicate(5000, { iv <- ci(rlnorm(.___, 0, 1.2)); iv[1] <= .___ & pop_mean <= iv[2] }))
    res <- rbind(res, data.frame(n = n, coverage = hits))
  }
  show_table(res)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (n in c(5, 15, 50, 200)) {
#   hits <- mean(replicate(5000, { iv <- ci(rlnorm(n, 0, 1.2)); iv[1] <= pop_mean & pop_mean <= iv[2] }))
#   res <- rbind(res, data.frame(n = n, coverage = hits))
# }
# show_table(res)

#' **Explanation.** With skewed data and small $n$ the mean is itself skewed, so
#' the symmetric interval misses too often, mostly on one side. Remedies: analyse
#' on the log scale, or use a [bootstrap](../../../glossary.md#bootstrap) interval (Topic 5).
#'
#' ## Problem 2: The p-value is not the probability you are wrong
#'
#' Suppose only 10% of the hypotheses a lab tests are true, with power 50%.
#'
#' **Your task.** Simulate 20,000 experiments: each is true with probability 0.1;
#' a true effect gives $p < 0.05$ half the time, a null one 5% of the time. Among
#' the significant results, what fraction are null?
#'
#' **Hint.** A null experiment is significant with probability 0.05; a true one
#' with probability 0.5 (the power).
#'
#' **What you should see.** About 47% of "significant" findings are false,
#' matching $\alpha(1-\pi)/[\alpha(1-\pi) + (1-\beta)\pi] = 0.045/0.095$ (Topic 6,
#' eq. (6.4)).

#+ problem2
exercise({
  true_effect <- runif(20000) < .___
  significant <- ifelse(true_effect, runif(20000) < 0.5, runif(20000) < .___)
  cat("significant results:", sum(significant), "\n")
  cat(sprintf("fraction of significant results that are null: %.3f\n", mean(!true_effect[significant])))
})
## SOLUTION (uncomment to check)
# true_effect <- runif(20000) < 0.1
# significant <- ifelse(true_effect, runif(20000) < 0.5, runif(20000) < 0.05)
# cat("significant results:", sum(significant), "\n")
# cat(sprintf("fraction of significant results that are null: %.3f\n", mean(!true_effect[significant])))

#' **Explanation.** $p < 0.05$ controls $P(\text{significant} \mid H_0)$, not
#' $P(H_0 \mid \text{significant})$. With low prior plausibility and modest
#' power, nearly half of significant findings are false: the screening-test
#' result of F2 again.
#'
#' ## Problem 3: Optional stopping
#'
#' A common practice: test after every 5 new samples per group and stop as soon
#' as $p < 0.05$ (or at 100 per group).
#'
#' **Your task.** Simulate 2,000 such studies with **no** real effect and report
#' the fraction that end "significant".
#'
#' **Hints.** Add 5 values to each group per step with
#' `c(x, rnorm(5))`; test with
#' `t.test(x, y, var.equal = TRUE)$p.value`.
#'
#' **What you should see.** Far more than 5% (around 20 to 25%).

#+ problem3
exercise({
  stopped_sig <- 0
  for (r in 1:2000) {
    x <- rnorm(5); y <- rnorm(5)
    while (length(x) <= 100) {
      if (t.test(x, y, var.equal = TRUE)$p.value < .___) { stopped_sig <- stopped_sig + 1; break }
      x <- c(x, rnorm(.___)); y <- c(y, rnorm(5))
    }
  }
  cat(sprintf("false positive rate with optional stopping: %.3f\n", stopped_sig / 2000))
})
## SOLUTION (uncomment to check)
# stopped_sig <- 0
# for (r in 1:2000) {
#   x <- rnorm(5); y <- rnorm(5)
#   while (length(x) <= 100) {
#     if (t.test(x, y, var.equal = TRUE)$p.value < 0.05) { stopped_sig <- stopped_sig + 1; break }
#     x <- c(x, rnorm(5)); y <- c(y, rnorm(5))
#   }
# }
# cat(sprintf("false positive rate with optional stopping: %.3f\n", stopped_sig / 2000))

#' **Explanation.** Each look is another chance to cross 0.05 by luck; 20 looks
#' push the error rate to about 20%, and unlimited looks guarantee significance
#' eventually. Fix the sample size in advance, or use a design built for
#' interim looks.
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
#'
#' **Next:** [F6 Connecting variables](F6_connecting_variables.nb.html).
