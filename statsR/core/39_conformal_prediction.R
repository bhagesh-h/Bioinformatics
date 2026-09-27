#' ---
#' title: "Module 39 - [Conformal prediction](../../../glossary.md#conformal-prediction) and distribution-free uncertainty"
#' output: html_notebook
#' ---
#'

#' # Module 39: Conformal prediction and distribution-free uncertainty
#'
#' **Curriculum link:** `stats.md` -> Topic 39, equations (39.1)-(39.5a)
#' ([Topic 39](../../../stats.md#topic-39-conformal-prediction-and-distribution-free-uncertainty))
#' **Assumes:** `31`.
#'
#' **Next:** [Module 40 Designing a simulation study](40_simulation_and_benchmarking.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | split conformal [prediction intervals](../../../glossary.md#prediction-interval), eq. (39.1)-(39.3) | [residual](../../../glossary.md#residual) scores and an order statistic |
#' | why the $\lceil (n+1)(1-\alpha)\rceil$ correction matters | simulation of coverage |
#' | marginal versus conditional coverage | coverage within bins |
#' | conformalised [quantile](../../../glossary.md#quantile) regression, eq. (39.4) | nearest-neighbour quantiles |
#' | prediction sets for classification, eq. (39.5) | class probabilities and sets |
#' | exchangeability, eq. (39.5a), and what breaks it | [covariate](../../../glossary.md#covariate) shift |
#'
#' The story: any model, even a wrong one, can be wrapped to give prediction
#' intervals with a guaranteed coverage, using only a held-out calibration set.
#' The guarantee is real but narrow: it is on average over cases, and only if
#' new cases resemble the calibration cases.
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

course_setup("39_conformal_prediction")
set.seed(39)

#' ## 1. Split conformal on a deliberately wrong model
#'
#' Split the data: fit any model $\hat f$ on a training set; on a separate
#' **calibration** set of size $n$ compute scores (eq. (39.1))
#' $s_i = |y_i - \hat f(x_i)|$; take (eq. (39.2))
#'
#' $$\hat q = \text{the } \big\lceil (n+1)(1-\alpha)\big\rceil\text{-th smallest of } \{s_i\}$$
#'
#' and predict $\hat f(x_{\text{new}}) \pm \hat q$. Then (eq. (39.3))
#' $\Pr\big(y_{\text{new}} \in \hat C(x_{\text{new}})\big) \ge 1-\alpha$,
#' where $1-\alpha$ is the target coverage (0.9 here) and $\lceil\cdot\rceil$
#' rounds up. The only assumption is **exchangeability** (eq. (39.5a)): the
#' calibration cases and the new case are like draws from the same
#' distribution, so the new score is equally likely to take any rank.
#'
#' **What this cell does.** Generates a curved relationship whose noise grows
#' with $x$, fits a straight line (a wrong model on purpose), calibrates on 500
#' cases and checks coverage on 2,000 new ones. **Output:** a figure.

#+ split
gen <- function(n, lo = 0, hi = 3) { x <- runif(n, lo, hi); list(x = x, y = 2 * sin(2 * x) + x + rnorm(n, 0, 0.2 + 0.4 * x)) }
conformal_q <- function(scores, alpha) {          # the ceil((n+1)(1-alpha))-th smallest score (39.2)
  n_ <- length(scores); k <- ceiling((n_ + 1) * (1 - alpha))
  if (k > n_) Inf else sort(scores)[k]
}
tr <- gen(500); cal <- gen(500); te <- gen(2000)
fit <- lm(y ~ x, data = tr); f <- function(x) predict(fit, data.frame(x = x))   # the (wrong) model
q <- conformal_q(abs(cal$y - f(cal$x)), 0.1)                                    # (39.1)-(39.2)
covered <- abs(te$y - f(te$x)) <= q
show_plot("split_conformal", function() {
  xs <- seq(0, 3, length.out = 100)
  plot(te$x, te$y, pch = 19, cex = 0.3, col = ifelse(covered, adjustcolor(COL["grey"], 0.6), COL["red"]), xlab = "x", ylab = "y",
       main = sprintf("Test coverage %.3f (red = outside)", mean(covered)))
  polygon(c(xs, rev(xs)), c(f(xs) - q, rev(f(xs) + q)), col = adjustcolor(COL["blue"], 0.15), border = NA)
  lines(xs, f(xs), col = COL["blue"], lwd = 2)
  legend("topleft", c("linear fit (wrong model)", sprintf("conformal 90%% band (q = %.2f)", q)), col = c(COL["blue"], adjustcolor(COL["blue"], 0.3)),
         lwd = c(2, 8), bty = "n", cex = 0.8)
}, width = 6.5, height = 4.2)

#' **What you see.** The line misses the curve badly, yet about 90% of new
#' points fall inside the band: conformal prediction does not need the model to
#' be right. But look where the red points are: nearly all at large $x$, where
#' the noise is big. Hold that thought for section 3.
#'
#' ## 2. The finite-sample correction is not cosmetic
#'
#' **What this cell does.** For calibration sizes 10, 20, 50 and 100, repeats
#' the calibration 1,000 times and measures the average coverage of the band
#' built from (a) the $\lceil(n+1)(1-\alpha)\rceil$-th score and (b) the plain
#' 90% sample quantile of the scores. **Output:** a figure.

#+ finite
avg_coverage <- function(n_cal, rule, reps = 1000) {
  mean(replicate(reps, {
    cl <- gen(n_cal); tt <- gen(200); s <- abs(cl$y - f(cl$x))
    qq <- if (rule == "conformal") conformal_q(s, 0.1) else quantile(s, 0.9)
    mean(abs(tt$y - f(tt$x)) <= qq)
  }))
}
ns <- c(10, 20, 50, 100)
res2 <- sapply(c("conformal", "plain"), function(rule) sapply(ns, avg_coverage, rule = rule))
show_plot("finite_sample", function() {
  plot(ns, res2[, "conformal"], type = "o", pch = 19, col = COL["blue"], log = "x", xaxt = "n", ylim = range(c(res2, 0.9)),
       xlab = "calibration set size n", ylab = "average test coverage", main = "The plain quantile undercovers at small n")
  axis(1, at = ns); lines(ns, res2[, "plain"], type = "o", pch = 15, col = COL["red"]); abline(h = 0.9, lty = 2)
  legend("bottomright", c("ceil((n+1)(1-alpha))-th score (39.2)", "plain 90% quantile"), col = COL[c("blue", "red")], pch = c(19, 15), lty = 1, bty = "n", cex = 0.8)
}, width = 6, height = 3.8)

#' **What you see.** The conformal rule stays at or above 0.9 at every $n$ (a
#' little above at small $n$, by design). The plain quantile falls short, most
#' at $n = 10$. The "+1" accounts for the new case being one more exchangeable
#' draw.
#'
#' ## 3. The guarantee is marginal, not conditional
#'
#' Eq. (39.3) holds **on average over all new cases**. It says nothing about
#' coverage for cases with a particular $x$ (conditional coverage).
#'
#' **What this cell does.** Splits the test set into 6 bins of $x$ and computes
#' the coverage of the section 1 band in each. **Output:** a figure.

#+ conditional
edges <- seq(0, 3, length.out = 7); mids <- (head(edges, -1) + edges[-1]) / 2
bin_te <- pmin(findInterval(te$x, edges), 6)
by_bin <- tapply(covered, factor(bin_te, levels = 1:6), mean)
show_plot("conditional_coverage", function() {
  barplot(by_bin, names.arg = sprintf("%.2f", mids), col = COL["blue"], ylim = c(0, 1.05), xlab = "x (bin centre)", ylab = "coverage in bin",
          main = sprintf("Overall %.2f, but from %.2f to %.2f by x", mean(covered), min(by_bin), max(by_bin)))
  abline(h = 0.9, lty = 2)
}, width = 6, height = 3.6)

#' **What you see.** Near $x = 0$ (little noise) the band covers almost every
#' case; at large $x$ it covers far fewer than 90%. For a patient in the noisy
#' region the "90% interval" is not a 90% interval.
#'
#' ## 4. Conformalised quantile regression (CQR)
#'
#' Fit models for the lower and upper quantiles, $\hat q_{\alpha/2}(x)$ and
#' $\hat q_{1-\alpha/2}(x)$, and calibrate them with the score (eq. (39.4))
#'
#' $$s_i = \max\big(\hat q_{\alpha/2}(x_i) - y_i,\ y_i - \hat q_{1-\alpha/2}(x_i)\big)$$
#'
#' (positive when $y_i$ falls outside the fitted band); the interval is
#' $[\hat q_{\alpha/2}(x) - \hat Q,\ \hat q_{1-\alpha/2}(x) + \hat Q]$ with $\hat Q$
#' from (39.2). The width now follows the data.
#'
#' **What this cell does.** Uses a simple quantile model: the 5% and 95%
#' quantiles of $y$ among the 50 training points nearest in $x$. Calibrates it,
#' draws the band and compares coverage by bin with section 3. **Output:** a
#' two-panel figure.

#+ cqr
knn_quantile <- function(x0, tau, k = 50) sapply(x0, function(x) quantile(tr$y[order(abs(tr$x - x))[1:k]], tau, names = FALSE))
lo_c <- knn_quantile(cal$x, 0.05); hi_c <- knn_quantile(cal$x, 0.95)
Qc <- conformal_q(pmax(lo_c - cal$y, cal$y - hi_c), 0.1)            # (39.4)
lo_t <- knn_quantile(te$x, 0.05) - Qc; hi_t <- knn_quantile(te$x, 0.95) + Qc
cov_cqr <- te$y >= lo_t & te$y <= hi_t
by_cqr <- tapply(cov_cqr, factor(bin_te, levels = 1:6), mean)
show_plot("cqr", function() {
  par(mfrow = c(1, 2)); o <- order(te$x)
  plot(te$x, te$y, pch = 19, cex = 0.3, col = ifelse(cov_cqr, adjustcolor(COL["grey"], 0.6), COL["red"]), xlab = "x", ylab = "y",
       main = sprintf("CQR: coverage %.3f", mean(cov_cqr)))
  polygon(c(te$x[o], rev(te$x[o])), c(lo_t[o], rev(hi_t[o])), col = adjustcolor(COL["green"], 0.2), border = NA)
  legend("topleft", "CQR 90% band", fill = adjustcolor(COL["green"], 0.3), bty = "n", cex = 0.8)
  barplot(rbind(by_bin, by_cqr), beside = TRUE, names.arg = sprintf("%.2f", mids), col = COL[c("blue", "green")], ylim = c(0, 1.15),
          xlab = "x (bin centre)", ylab = "coverage in bin", main = "Adaptive width evens out coverage")
  abline(h = 0.9, lty = 2)
  legend("topright", c("split conformal", "CQR"), fill = COL[c("blue", "green")], bty = "n", cex = 0.8, ncol = 2)
}, width = 11, height = 4)

#' **What you see.** The CQR band is narrow where the data are tight and wide
#' where they are noisy, and coverage is close to 0.9 in every bin, while still
#' carrying the same overall guarantee.
#'
#' ## 5. Classification: prediction sets
#'
#' With predicted class probabilities $\hat\pi_y(x)$, use the score
#' $1 - \hat\pi_{y_i}(x_i)$ of the **true** class on the calibration set, get
#' $\hat q$ from (39.2), and report the set (eq. (39.5))
#'
#' $$\hat C(x) = \{y : 1 - \hat\pi_y(x) \le \hat q\}$$
#'
#' of all labels that are not too surprising. Ambiguous cells get several
#' labels; a very unusual cell can get none.
#'
#' **What this cell does.** Three overlapping cell types in a 2-D marker space;
#' a simple [Gaussian](../../../glossary.md#normal-distribution) classifier (class means from training data, SD 0.8);
#' calibrates at 90% and summarises set sizes on 1,000 test cells. **Output:** a
#' two-panel figure.

#+ sets
centres <- rbind(c(0, 0), c(1.5, 0), c(0.75, 1.3)); cnames <- c("T cell", "NK cell", "B cell")
cells <- function(n_) { lab <- sample(1:3, n_, replace = TRUE); list(X = centres[lab, ] + matrix(rnorm(2 * n_, 0, 0.8), n_), lab = lab) }
trc <- cells(300); calc <- cells(300); tec <- cells(1000)
mu_hat <- t(sapply(1:3, function(c) colMeans(trc$X[trc$lab == c, ])))
probs <- function(X) {
  e <- sapply(1:3, function(c) exp(-rowSums(sweep(X, 2, mu_hat[c, ])^2) / (2 * 0.8^2)))
  e / rowSums(e)
}
qc <- conformal_q(1 - probs(calc$X)[cbind(1:300, calc$lab)], 0.1)
sets <- (1 - probs(tec$X)) <= qc                                 # (39.5): one row per cell, one column per class
size <- rowSums(sets)
show_plot("prediction_sets", function() {
  par(mfrow = c(1, 2)); cols <- COL[c("red", "green", "orange", "purple")]
  plot(tec$X, pch = 19, cex = 0.4, col = cols[size + 1], xlab = "marker 1", ylab = "marker 2", main = "Ambiguous cells get larger sets")
  text(centres[, 1], centres[, 2], cnames, font = 2, cex = 0.8)
  legend("bottomright", paste("set size", 0:3), col = cols, pch = 19, bty = "n", cex = 0.8)
  barplot(sapply(0:3, function(s) mean(size == s)), names.arg = 0:3, col = cols, xlab = "prediction set size",
          ylab = "fraction of test cells", main = sprintf("Coverage %.3f (target 0.9)", mean(sets[cbind(1:1000, tec$lab)])))
}, width = 10, height = 4.2)

#' **What you see.** Cells near one centre get a single label; cells between
#' types get two or three. Coverage of the true type is about 0.9. A set of size
#' 3 is an honest "cannot tell", which a single predicted label would hide.
#'
#' ## 6. When exchangeability breaks
#'
#' If new cases differ systematically from the calibration cases (a new site,
#' a different patient group, **covariate shift**), eq. (39.3) no longer holds.
#'
#' **What this cell does.** Tests both methods on new cases drawn only from
#' $2.4 \le x \le 3$ (the noisy region), as if the deployment population were
#' older or sicker than the calibration one. **Output:** a figure.

#+ shift
sh <- gen(2000, 2.4, 3)
shift <- rbind("split conformal" = c(mean(covered), mean(abs(sh$y - f(sh$x)) <= q)),
               "CQR" = c(mean(cov_cqr), mean(sh$y >= knn_quantile(sh$x, 0.05) - Qc & sh$y <= knn_quantile(sh$x, 0.95) + Qc)))
show_plot("shift", function() {
  barplot(shift, beside = TRUE, col = COL[c("blue", "green")], names.arg = c("same population", "shifted to x >= 2.4"), ylim = c(0, 1.1),
          ylab = "coverage", main = "Covariate shift breaks the marginal guarantee")
  abline(h = 0.9, lty = 2); legend("bottomleft", rownames(shift), fill = COL[c("blue", "green")], bty = "n", cex = 0.8)
}, width = 6, height = 3.8)

#' **What you see.** The constant-width band loses a large part of its coverage
#' in the shifted population. CQR degrades less because its width already
#' depends on $x$, but nothing guarantees that. Calibrate on data like the data
#' you will predict for (same sites, platforms, patient groups); with grouped
#' data (cells within patients), calibrate at the patient level.
#'
#' # Problems
#'
#' ## Problem 1: Which score is the threshold?
#'
#' **Your task.** Compute the rank $\lceil (n+1)(1-\alpha)\rceil$ for
#' $n = 19$ and $n = 8$ at $\alpha = 0.1$. What happens when the rank exceeds $n$?
#'
#' **What you should see.** Rank 18 for $n = 19$; rank 9 for $n = 8$, which
#' exceeds $n$, so the interval must be infinite.

#+ problem1
exercise({
  for (n_ in c(19, 8)) {
    rank <- ceiling((n_ + 1) * (1 - .___))
    cat(sprintf("n = %d: rank %d%s\n", n_, rank, if (rank > n_) "  -> exceeds n: infinite interval" else ""))
  }
})
## SOLUTION (uncomment to check)
# for (n_ in c(19, 8)) {
#   rank <- ceiling((n_ + 1) * (1 - 0.1))
#   cat(sprintf("n = %d: rank %d%s\n", n_, rank, if (rank > n_) "  -> exceeds n: infinite interval" else ""))
# }

#' **Explanation.** With fewer than $1/\alpha - 1 = 9$ calibration cases a 90%
#' guarantee is impossible: no finite interval can promise it.
#'
#' ## Problem 2: A conformal interval by hand
#'
#' **Your task.** Nine calibration residuals are 0.2, 1.1, 0.4, 0.9, 0.3, 1.6,
#' 0.7, 0.5, 0.8. For $\alpha = 0.2$ find $\hat q$ and the interval for a new
#' prediction $\hat f(x) = 5$.
#'
#' **What you should see.** Rank 8, $\hat q = 1.1$, interval 3.9 to 6.1.

#+ problem2
exercise({
  s2 <- c(0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5, 0.8)
  q2 <- conformal_q(s2, .___)
  cat(sprintf("q = %.1f;  interval %.1f to %.1f\n", q2, 5 - q2, 5 + q2))
})
## SOLUTION (uncomment to check)
# s2 <- c(0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5, 0.8)
# q2 <- conformal_q(s2, 0.2)
# cat(sprintf("q = %.1f;  interval %.1f to %.1f\n", q2, 5 - q2, 5 + q2))

#' **Explanation.** $\lceil 10 \times 0.8\rceil = 8$; the sorted residuals are
#' 0.2, 0.3, 0.4, 0.5, 0.7, 0.8, 0.9, 1.1, 1.6, so the 8th is 1.1.
#'
#' ## Problem 3: Which labels enter the set?
#'
#' **Your task.** A cell has predicted probabilities 0.6 (T), 0.3 (NK), 0.1 (B),
#' and $\hat q = 0.75$. Apply eq. (39.5).
#'
#' **What you should see.** The set {T, NK}.

#+ problem3
exercise({
  pr <- c(T = 0.6, NK = 0.3, B = 0.1); q3 <- 0.75
  cat("set:", names(pr)[1 - pr <= .___], "\n")
})
## SOLUTION (uncomment to check)
# pr <- c(T = 0.6, NK = 0.3, B = 0.1); q3 <- 0.75
# cat("set:", names(pr)[1 - pr <= q3], "\n")

#' **Explanation.** A label enters when its probability is at least
#' $1 - \hat q = 0.25$; B (0.1) is too surprising.
#'
#' ## What to take away
#'
#' 1. Split conformal wraps any model and guarantees marginal coverage from a
#'    calibration set, with the $\lceil (n+1)(1-\alpha)\rceil$ rank.
#' 2. The guarantee is on average over cases, not for each kind of case; use
#'    CQR (or group-wise calibration) when noise varies.
#' 3. For classification, report prediction sets; large sets flag ambiguity.
#' 4. Everything rests on exchangeability; calibrate on data like the target
#'    population.
#'
#' **Next:** [Module 40](40_simulation_and_benchmarking.nb.html).
