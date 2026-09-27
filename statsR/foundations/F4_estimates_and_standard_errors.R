#' ---
#' title: "Foundations 4 - Estimates, standard errors, and the central limit theorem"
#' output: html_notebook
#' ---
#'

#' # Foundations 4: Estimates, standard errors, and the central limit theorem
#'
#' **Curriculum link:** `stats.md` -> Part 0, §0.6, equations (0.12), (0.27)-(0.33)
#' ([0.6 Estimates, standard errors, and why averaging works](../../../stats.md#06-estimates-standard-errors-and-why-averaging-works))
#' **Assumes:** `F1`, `F2`, `F3`.
#'
#' **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.nb.html).
#'
#' ## The question this module answers
#'
#' You computed an average. **How much should you trust it?** Imagine running the
#' whole experiment again: how different would the answer be? That spread is the
#' **[standard error](../../../glossary.md#standard-error)**, and it can be
#' estimated from the single [sample](../../../glossary.md#sample) you have.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [estimator](../../../glossary.md#estimator) vs [estimate](../../../glossary.md#estimate) | a function you write yourself (`f <- function(x) {}`) |
#' | the [sampling distribution](../../../glossary.md#sampling-distribution) and the SE | many experiments at once with a matrix |
#' | SD vs SE vs 95% CI, and what an error bar shows | error bars (`arrows`) |
#' | the [central limit theorem](../../../glossary.md#central-limit-theorem) | skewness |
#' | [bootstrap](../../../glossary.md#bootstrap) SEs for [statistics](../../../glossary.md#statistic) with no formula | resampling (`sample(x, replace = TRUE)`) |
#'
#' **Where this fits.** With [distributions](../../../glossary.md#distribution) in hand (F3) we can ask how much an
#' estimate, such as a sample [mean](../../../glossary.md#mean), would change from one sample to the next:
#' its sampling distribution, summarised by the standard error. F5 turns
#' standard errors into [confidence intervals](../../../glossary.md#confidence-interval) and [p-values](../../../glossary.md#p-value).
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

course_setup("F4_estimates_and_standard_errors")
set.seed(3)
TRUE_MU <- 20; TRUE_SIGMA <- 4; N <- 12

#' ## 1. Estimator vs estimate
#'
#' An **estimator** is a recipe ("take the average of the sample"); an
#' **estimate** is the number it produced this time. Properties such as "unbiased"
#' or "has standard error $\sigma/\sqrt n$" belong to the **recipe**, i.e. to its
#' behaviour across all the experiments you might have run.
#'
#' **What this cell does.** Draws one sample of 12 from a [population](../../../glossary.md#population) with
#' $\mu = 20$, $\sigma = 4$ and prints the estimate next to the truth.

#+ estimate
sample1 <- rnorm(N, TRUE_MU, TRUE_SIGMA)
cat("estimator: take the average of the sample\n")
cat(sprintf("estimate : %.3f   (this sample)\n", mean(sample1)))
cat(sprintf("truth mu : %.3f   (unknown in real life)\n", TRUE_MU))


#' **What this cell does.** Draws the one sample as dots with its mean (the
#' estimate) and the true $\mu$. **Output:** a figure.

#+ fig_one_estimate
show_plot("one_estimate", function() {
  plot(sample1, rep(0, length(sample1)), pch = 19, col = adjustcolor(COL["blue"], 0.6), yaxt = "n", ylab = "", xlab = "value",
       main = "The estimator is the rule; the estimate is its result")
  abline(v = mean(sample1), col = COL["red"], lwd = 2); abline(v = TRUE_MU, lty = 2)
  legend("topleft", c(sprintf("estimate (sample mean) %.2f", mean(sample1)), sprintf("truth mu %.2f", TRUE_MU)), col = c(COL["red"], "black"), lty = c(1, 2), bty = "n", cex = 0.8)
}, width = 7, height = 2.2)

#' **What you see.** The red line (this sample's estimate) sits near, but not
#' on, the dashed truth. A different sample would put it somewhere else;
#' section 2 shows where it can land.
#'
#' ## 2. The sampling distribution; its spread is the standard error
#'
#' Repeat the experiment many times and the estimates form a distribution, the
#' **sampling distribution**. Its SD is the standard error. For a mean of $n$
#' independent values it follows from the [variance](../../../glossary.md#variance) rules of F2 (eqs.
#' (0.27)-(0.28)):
#'
#' $$\operatorname{Var}(\bar Y) = \frac{1}{n^2}\big(\sigma^2 + \dots + \sigma^2\big) = \frac{\sigma^2}{n}, \qquad \mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#'
#' where $\bar Y$ is the sample mean as a random quantity, $\sigma$ the SD of one
#' observation and $n$ the sample size.
#'
#' **What this cell does.** Runs the 12-mouse experiment 50,000 times at once:
#' a matrix with 50,000 rows (experiments) and 12 columns (mice); the mean of each
#' row is one experiment's estimate. It compares their spread with
#' $\sigma/\sqrt{n}$ and plots the [histogram](../../../glossary.md#histogram).
#' **Output:** a table and a figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `rng.normal(mu, s, (50000, 12))` | `matrix(rnorm(50000 * 12, mu, s), ncol = 12)` | a matrix: 50,000 rows x 12 columns |
#' | `m.mean(axis=1)` | `rowMeans(m)` | the mean of each row |

#+ sampling
estimates <- rowMeans(matrix(rnorm(50000 * N, TRUE_MU, TRUE_SIGMA), ncol = N))
true_se <- TRUE_SIGMA / sqrt(N)
show_table(data.frame(quantity = c("centre of the 50,000 estimates", "SD of the estimates",
                                   "sigma / sqrt(n)  (0.28)", "fraction within 1 SE of mu",
                                   "fraction within 2 SE of mu"),
                      value = c(mean(estimates), sd(estimates), true_se,
                                mean(abs(estimates - TRUE_MU) < true_se),
                                mean(abs(estimates - TRUE_MU) < 2 * true_se))), digits = 4)
show_plot("sampling_distribution", function() {
  h <- hist(estimates, breaks = 80, col = adjustcolor(COL["blue"], 0.7), border = NA,
            main = "The sampling distribution of the mean",
            xlab = "sample mean of one experiment (n = 12)", ylab = "experiments")
  abline(v = TRUE_MU, col = COL["red"], lwd = 2)
  abline(v = TRUE_MU + c(-1, 1) * true_se, lty = 2)
  text(TRUE_MU + true_se + 0.1, max(h$counts) * 0.8, "mu +/- 1 SE", adj = 0, cex = 0.85)
})

#' **What you see.** The estimates centre on 20 (no [bias](../../../glossary.md#bias)) and their SD equals
#' $4/\sqrt{12} = 1.155$. About 68% land within 1 SE and 95% within 2 SE of the
#' truth. **The spread of this histogram is the standard error**; everything else
#' is machinery for estimating it without repeating the experiment.
#'
#' ## 3. SD, SE and confidence interval: three different error bars
#'
#' The **SD** describes how much individual observations vary; the **SE**
#' describes how precisely you know the mean. The sample SD (eqs. (0.12)-(0.13))
#' and the estimated SE (eq. (0.29)) are
#'
#' $$s = \sqrt{\frac{1}{n - 1}\sum_{i=1}^{n}(y_i - \bar y)^2}, \qquad \widehat{\mathrm{SE}}(\bar y) = \frac{s}{\sqrt n}$$
#'
#' where $y_i$ are the $n$ observations and $\bar y$ their mean (F4 problem 1
#' explains the $n - 1$). A 95% confidence interval (F5) is about
#' $\bar y \pm 2.26\,\widehat{\mathrm{SE}}$ for $n = 10$.
#'
#' **What this cell does.** Simulates one small experiment (10 control and 10
#' treated mice) and draws the same data four ways: the raw points, then bars with
#' SD, SE and 95% CI error bars.
#' **Output:** a four-panel figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `ax.bar(x, heights, yerr=e, capsize=5)` | `barplot(...)` then `arrows(x, lo, x, hi, angle = 90, code = 3)` | bars with error bars from `height - e` to `height + e` |
#' | `st.t.ppf(0.975, n - 1)` | `qt(0.975, n - 1)` | the t cut-off for a 95% interval (2.26 for n = 10) |

#+ errorbars
ctrl <- rnorm(10, 22, 5); trt <- rnorm(10, 25, 3)
means <- c(mean(ctrl), mean(trt)); sds <- c(sd(ctrl), sd(trt))
ses <- sds / sqrt(10); cis <- qt(0.975, 9) * ses
show_plot("error_bars", function() {
  par(mfrow = c(1, 4))
  stripchart(list(control = ctrl, treated = trt), vertical = TRUE, method = "jitter", pch = 19,
             col = COL[c("blue", "red")], main = "raw data", ylab = "measurement", ylim = c(0, 35))
  for (k in 1:3) {
    err <- list(sds, ses, cis)[[k]]
    b <- barplot(means, names.arg = c("control", "treated"), col = adjustcolor(COL[c("blue", "red")], 0.35),
                 ylim = c(0, 35), main = c("mean +/- SD", "mean +/- SE", "mean +/- 95% CI")[k])
    arrows(b, means - err, b, means + err, angle = 90, code = 3, length = 0.06)
    text(b, means + err + 1.5, sprintf("+/-%.1f", err), cex = 0.85)
  }
}, width = 13, height = 3.6)

#' **What you see.** The same two groups look very different depending on the
#' bar. SD bars (panel 2) show how much individual mice vary: they overlap
#' heavily, because mice differ a lot. SE bars (panel 3) are $\sqrt{10} \approx 3.2$
#' times shorter because they describe the precision of the *mean*, which is why
#' they make differences look more convincing. The 95% CI bars (panel 4) are
#' about 2.3 SE wide on each side and are the ones that answer "how precisely do
#' we know each mean?". A caption must say which bar is shown, or the figure
#' cannot be read.
#'
#' **What this cell does.** Shows how SD and SE behave as $n$ grows: for each $n$
#' it simulates 4,000 experiments and averages their SD and computes the spread of
#' their means. **Output:** a table and a figure.

#+ sdse
ns <- c(5, 20, 100, 500)
sdse <- data.frame()
for (n in ns) {
  m <- matrix(rnorm(4000 * n, TRUE_MU, TRUE_SIGMA), ncol = n)
  sdse <- rbind(sdse, data.frame(n = n, average_SD = mean(apply(m, 1, sd)),
                                 SE_of_mean = sd(rowMeans(m)), sigma_over_sqrt_n = TRUE_SIGMA / sqrt(n)))
}
show_table(sdse)
show_plot("sd_vs_se", function() {
  plot(ns, sdse$average_SD, type = "b", pch = 19, col = COL["orange"], log = "x", ylim = c(0, 4.5),
       xlab = "n", ylab = "value", main = "SD stays at sigma = 4; SE shrinks as 1/sqrt(n)")
  lines(ns, sdse$SE_of_mean, type = "b", pch = 19, col = COL["blue"])
  legend("right", c("SD of the data", "SE of the mean"), col = COL[c("orange", "blue")], lwd = 2, bty = "n")
}, width = 6.5, height = 3.6)

#' **What you see.** The SD column does not move: it estimates $\sigma = 4$, a
#' fact about mice that no amount of data changes. The SE column shrinks with
#' $\sqrt n$ because it describes your knowledge of the mean. Use the SD to
#' **describe** data and the SE (or a CI) to say how **precisely** you know
#' something.
#'
#' ## 4. Estimating the SE from one sample
#'
#' **What this cell does.** Six separate experiments of 12 mice; for each it
#' computes the mean, $s$, and $s/\sqrt{12}$, next to the true SE.

#+ oneSE
res <- data.frame()
for (trial in 1:6) {
  s_ <- rnorm(N, TRUE_MU, TRUE_SIGMA)
  res <- rbind(res, data.frame(experiment = trial, mean = mean(s_), s = sd(s_),
                               estimated_SE = sd(s_) / sqrt(N), true_SE = true_se))
}
show_table(res)

#' **What you see.** Each experiment's estimated SE is close to 1.155 without
#' repeating anything: the variability *within* one sample tells you how much the
#' estimate would vary *between* samples. This works because variances of
#' independent values add (F2). If the values are not independent, $s/\sqrt n$
#' estimates the wrong thing (problem 2).
#'

#' **What this cell does.** Plots the SE estimated from each of the six
#' experiments against the true SE. **Output:** a figure.

#+ fig_se_estimates
show_plot("se_estimates", function() {
  plot(res$experiment, res$estimated_SE, pch = 19, cex = 1.4, col = COL["blue"], ylim = c(0, true_se * 1.8), xlab = "experiment", ylab = "SE",
       main = "One sample is enough to estimate the SE"); abline(h = true_se, lty = 2, col = COL["red"])
  legend("bottomright", c("s / sqrt(n) from one experiment", "true SE"), col = COL[c("blue", "red")], pch = c(19, NA), lty = c(NA, 2), bty = "n", cex = 0.8)
}, width = 6, height = 3.4)

#' **What you see.** Each experiment's $s/\sqrt n$ lands close to the true SE
#' (dashed): you do not need to repeat an experiment to know roughly how
#' precise its mean is.
#'
#' ## 5. The central limit theorem
#'
#' Whatever the shape of the data, the mean of $n$ independent values becomes
#' normal as $n$ grows (eqs. (0.30)-(0.31)):
#'
#' $$\bar{Y}_n \longrightarrow \mu, \qquad \frac{\bar{Y} - \mu}{\sigma / \sqrt{n}} \ \xrightarrow{\ d\ }\ \mathcal{N}(0, 1)$$
#'
#' where the first is the [law of large numbers](../../../glossary.md#law-of-large-numbers)
#' (the mean settles on $\mu$) and the second the CLT ($\xrightarrow{d}$ means "its
#' distribution approaches"). The **[skewness](../../../glossary.md#skewness)**
#' $g = \frac{1}{n}\sum (y_i - \bar y)^3 / s^3$ measures asymmetry (0 =
#' symmetric).
#'
#' **What this cell does.** For four very different sources it averages $k$
#' values 30,000 times and reports the skewness of the averages; then it plots
#' standardised averages of a skewed (exponential) source against the normal
#' curve. **Output:** a table and a figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `st.skew(x)` | `mean((x - mean(x))^3) / sd(x)^3` | skewness |
#' | `def draw(k): ...` | `draw <- function(k) {...}` | define your own function |

#+ clt
skew <- function(x) mean((x - mean(x))^3) / sd(x)^3
draw <- list(uniform = function(k) matrix(runif(30000 * k), ncol = k),
             exponential = function(k) matrix(rexp(30000 * k), ncol = k),
             coin_flips = function(k) matrix(rbinom(30000 * k, 1, 0.5), ncol = k),
             log_normal = function(k) matrix(rlnorm(30000 * k, 0, 1.5), ncol = k))
ks <- c(1, 2, 5, 30, 200)
tab <- sapply(draw, function(f) sapply(ks, function(k) skew(rowMeans(f(k)))))
rownames(tab) <- paste("n =", ks)
print(round(tab, 2))
show_plot("clt", function() {
  plot(NA, xlim = c(-4, 4), ylim = c(0, 0.9), xlab = "standardised average", ylab = "density",
       main = "Averages of a skewed (exponential) variable become normal")
  cols <- COL[c("red", "orange", "blue")]; kk <- c(1, 2, 30)
  for (j in 1:3) {
    v <- rowMeans(matrix(rexp(40000 * kk[j]), ncol = kk[j])); z <- (v - mean(v)) / sd(v)
    h <- hist(z[abs(z) < 4], breaks = seq(-4, 4, 0.1), plot = FALSE)
    lines(h$mids, h$density, type = "s", col = cols[j], lwd = 2)
  }
  curve(dnorm(x), add = TRUE, lty = 2, lwd = 2)
  legend("topright", c(paste("average of", kk), "normal curve"), col = c(cols, "black"),
         lty = c(1, 1, 1, 2), lwd = 2, bty = "n")
})

#' **What you see.** Every column marches toward 0: flat, skewed and 0/1 data all
#' give bell-shaped averages. That is why methods built on the normal work far
#' more often than the data look normal: they need the *estimate* to be normal,
#' not the data. But the [log-normal](../../../glossary.md#log-normal-distribution) column is still skewed at $n = 30$: "$n = 30$
#' is enough" is folklore.
#'
#' ## 6. Precision is expensive
#'
#' Because $\mathrm{SE} = \sigma/\sqrt n$, halving the SE needs four times the
#' data. **What this cell does.** Tabulates the SE for $n$ = 10, 40, 160, 640.

#+ cost
show_table(data.frame(n = c(10, 40, 160, 640), SE = TRUE_SIGMA / sqrt(c(10, 40, 160, 640))))

#' **What you see.** Each row costs 4 times the previous one and halves the SE.
#' **Better design beats more data**: pairing, blocking or a better assay reduce
#' $\sigma$ itself instead of fighting the square root (Topic 9).
#'

#' **What this cell does.** Plots the standard error $\sigma/\sqrt n$ against
#' $n$, marking the four sample sizes in the table. **Output:** a figure.

#+ fig_se_cost
show_plot("se_cost", function() {
  curve(TRUE_SIGMA / sqrt(x), 5, 700, col = COL["blue"], lwd = 2, xlab = "sample size n", ylab = "SE of the mean", main = "Each halving of the SE costs 4 times the samples")
  nn_ <- c(10, 40, 160, 640); points(nn_, TRUE_SIGMA / sqrt(nn_), pch = 19, col = COL["red"]); text(nn_ + 15, TRUE_SIGMA / sqrt(nn_) + 0.05, paste("n =", nn_), adj = 0, cex = 0.7)
}, width = 6.5, height = 3.6)

#' **What you see.** The curve falls steeply at first and then flattens: going
#' from 10 to 40 samples halves the SE, but so does going from 160 to 640.
#'
#' # Problems
#'
#' ## Problem 1: Why divide by $n - 1$?
#'
#' The sample variance divides by $n - 1$. The reason: the deviations are
#' measured from $\bar y$, which is fitted to the same data and so sits closer to
#' the data than the true $\mu$ does.
#'
#' **Your task.** For each $n$, simulate 100,000 samples from
#' $\mathcal{N}(20, 4^2)$ (true variance 16) and average the variance computed
#' both ways.
#'
#' **Hints.** `apply(m, 1, function(v) sum((v - mean(v))^2) / length(v))`
#' divides by $n$; `apply(m, 1, var)` divides by $n - 1$.
#'
#' **What you should see.** Dividing by $n$ is too small by the factor $(n-1)/n$
#' (8 instead of 16 at $n = 2$); dividing by $n - 1$ is right at every $n$.
#'
#' **What this cell does.** For [intraclass correlations](../../../glossary.md#intraclass-correlation) $\rho$ = 0, 0.1, 0.3
#' and 0.6, simulates 4,000 studies of 5 [units](../../../glossary.md#unit) x 10 measurements and compares
#' the true SE of the mean, the naive $s/\sqrt{50}$ and eq. (0.33). **Fill
#' in:** the within-unit variance $1-\rho$ and the $\rho$ in the design effect.
#' **Output:** a table.

#+ problem1
exercise({
  res <- data.frame()
  for (n in c(2, 3, 5, 10, 50)) {
    m <- matrix(rnorm(100000 * n, TRUE_MU, TRUE_SIGMA), ncol = n)
    ss <- rowSums((m - rowMeans(m))^2)          # sum of squared deviations, each row
    res <- rbind(res, data.frame(n = n, divide_by_n = mean(ss / .___),
                                 divide_by_n_minus_1 = mean(ss / (.___)), truth = 16))
  }
  show_table(res)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (n in c(2, 3, 5, 10, 50)) {
#   m <- matrix(rnorm(100000 * n, TRUE_MU, TRUE_SIGMA), ncol = n)
#   ss <- rowSums((m - rowMeans(m))^2)          # sum of squared deviations, each row
#   res <- rbind(res, data.frame(n = n, divide_by_n = mean(ss / n),
#                                divide_by_n_minus_1 = mean(ss / (n - 1)), truth = 16))
# }
# show_table(res)

#' **Explanation.** Measuring distances from $\bar y$ uses up one piece of
#' information (one [degree of freedom](../../../glossary.md#degrees-of-freedom)),
#' so the sum of squares is on average $(n - 1)\sigma^2$, not $n\sigma^2$. The
#' bias matters most in exactly the small samples biology uses.
#'
#' ## Problem 2: Does $s/\sqrt{n}$ survive correlated observations?
#'
#' **Your task.** 50 measurements come as 5 units x 10 sub-samples. Vary the intraclass correlation
#' $\rho$ and compare the true SE of the mean with $s/\sqrt{50}$ and with the
#' formula (0.33), $\sqrt{\sigma^2 [1 + (m-1)\rho] / (nm)}$.
#'
#' **Hints.** With total variance 1, the unit effect has SD $\sqrt\rho$ and the
#' within-unit noise SD $\sqrt{1 - \rho}$.
#'
#' **What you should see.** At $\rho = 0$ all agree; at $\rho = 0.6$ the naive
#' value is about 2.5 times too small.
#'
#' **What this cell does.** For intraclass correlations $\rho$ = 0, 0.1, 0.3
#' and 0.6, simulates 4,000 studies of 5 units x 10 measurements and compares
#' the true SE of the mean, the naive $s/\sqrt{50}$ and eq. (0.33). **Fill
#' in:** the within-unit variance $1-\rho$ and the $\rho$ in the design effect.
#' **Output:** a table.

#+ problem2
exercise({
  res <- data.frame()
  for (rho in c(0, 0.1, 0.3, 0.6)) {
    means <- naive <- numeric(4000)
    for (r in 1:4000) {
      unit <- rnorm(5, 0, sqrt(rho))
      y <- rep(unit, each = 10) + rnorm(50, 0, sqrt(.___))
      means[r] <- mean(y); naive[r] <- sd(y) / sqrt(50)
    }
    res <- rbind(res, data.frame(rho = rho, true_SE = sd(means), naive_SE = mean(naive),
                                 eq_0.33 = sqrt((1 + (10 - 1) * .___) / 50)))
  }
  show_table(res)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (rho in c(0, 0.1, 0.3, 0.6)) {
#   means <- naive <- numeric(4000)
#   for (r in 1:4000) {
#     unit <- rnorm(5, 0, sqrt(rho))
#     y <- rep(unit, each = 10) + rnorm(50, 0, sqrt(1 - rho))
#     means[r] <- mean(y); naive[r] <- sd(y) / sqrt(50)
#   }
#   res <- rbind(res, data.frame(rho = rho, true_SE = sd(means), naive_SE = mean(naive),
#                                eq_0.33 = sqrt((1 + (10 - 1) * rho) / 50)))
# }
# show_table(res)

#' **Explanation.** $s/\sqrt{n}$ assumes 50 independent values; with 5 units the
#' data carry far less information. Eq. (0.33) gets it right because it includes
#' the [design effect](../../../glossary.md#design-effect) $1 + (m - 1)\rho$.
#'
#' ## Problem 3: A standard error with no formula: the bootstrap
#'
#' $s/\sqrt n$ is the SE of a *mean*. The [median](../../../glossary.md#median) has no simple formula. The
#' **bootstrap** estimates any SE by resampling your own data *with replacement*
#' many times and taking the SD of the statistic across resamples. Here is the one
#' skewed sample we have:
#'
#' **What this cell does.** Draws one sample of 60 values from a skewed (log-
#' normal) distribution, the only data the bootstrap below is allowed to see,
#' and marks its median. **Output:** a figure.

#+ problem3_setup
dat <- rlnorm(60, 3, 0.8)
show_plot("bootstrap_data", function() {
  hist(dat, breaks = 20, col = COL["purple"], border = "white", main = "One sample of 60 skewed values",
       xlab = "value", ylab = "count")
  abline(v = median(dat), col = COL["orange"], lwd = 2)
}, width = 7, height = 3.2)

#' **Your task.** Write a function that returns the bootstrap SE of any statistic,
#' apply it to the mean and the median, and compare with the true SEs (from
#' repeating the whole experiment, which only a simulation can do).
#'
#' **Hints.** One resample: `sample(x, replace = TRUE)`.
#'
#' **What you should see.** For the mean, the bootstrap SE is close to
#' $s/\sqrt{60}$ and to the truth; for the median, the bootstrap is close to the
#' truth although no formula exists.

#+ problem3
bootstrap_se <- function(x, statistic, B = 4000) {
  # SD of `statistic` over B resamples of x drawn with replacement
  sd(replicate(B, statistic(sample(x, replace = TRUE))))
}
exercise({
  truth_mean <- sd(replicate(4000, mean(rlnorm(60, 3, 0.8))))
  truth_median <- sd(replicate(4000, median(rlnorm(60, 3, 0.8))))
  show_table(data.frame(statistic = c("mean", "median"),
                        formula_SE = c(sd(dat) / sqrt(60), NA),
                        bootstrap_SE = c(bootstrap_se(dat, mean), bootstrap_se(dat, .___)),
                        true_SE = c(truth_mean, .___)))
})
## SOLUTION (uncomment to check)
# truth_mean <- sd(replicate(4000, mean(rlnorm(60, 3, 0.8))))
# truth_median <- sd(replicate(4000, median(rlnorm(60, 3, 0.8))))
# show_table(data.frame(statistic = c("mean", "median"),
#                       formula_SE = c(sd(dat) / sqrt(60), NA),
#                       bootstrap_SE = c(bootstrap_se(dat, mean), bootstrap_se(dat, median)),
#                       true_SE = c(truth_mean, truth_median)))

#' **Explanation.** Resampling the data mimics drawing new samples from the
#' population, because the sample is our best picture of the population. It works
#' for any statistic, but it inherits every flaw of the sample: resample the
#' **independent units** ([donors](../../../glossary.md#donor), not cells), or the bootstrap repeats the
#' [pseudoreplication](../../../glossary.md#pseudoreplication) error (Topic 5).
#'
#' ## What to take away
#'
#' 1. Properties belong to the **estimator** (the recipe), not the estimate.
#' 2. The **standard error** is the spread of an estimate across repeat
#'    experiments, estimable from one sample as $s/\sqrt n$.
#' 3. **SD describes data; SE (and CI) describe your knowledge.** An error bar is
#'    uninterpretable unless the caption says which.
#' 4. The **CLT** makes averages normal, but not instantly.
#' 5. Precision costs $n$ squared; better design beats more samples.
#' 6. All of it rests on **[independence](../../../glossary.md#independence-of-observations)**.
#'
#' **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.nb.html).
