#' ---
#' title: "Module 36 - [Multiple testing](../../../glossary.md#multiple-testing) beyond Benjamini-Hochberg"
#' output: html_notebook
#' ---
#'

#' # Module 36: Multiple testing beyond Benjamini-Hochberg
#'
#' **Curriculum link:** `stats.md` -> Topic 36, equations (36.1)-(36.6)
#' ([Topic 36](../../../stats.md#topic-36-multiple-testing-beyond-benjamini-hochberg))
#' **Assumes:** `08`.
#'
#' **Next:** [Module 37 Measurement error](37_measurement_error_and_regression.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [weighted BH](../../../glossary.md#weighted-bh-and-independent-filtering), eq. (36.1); covariate-based weights with cross-fitting, eq. (36.2) | binning a [covariate](../../../glossary.md#covariate); per-bin estimates |
#' | why weights must not peek at the [p-values](../../../glossary.md#p-value) | repeated simulation of an error rate |
#' | what BH promises under dependence: the [FDP](../../../glossary.md#false-discovery-proportion) lottery | a shared factor to create [correlation](../../../glossary.md#correlation) |
#' | [e-values](../../../glossary.md#e-value-multiple-testing) and e-BH, eq. (36.3)-(36.4) | likelihood-ratio e-values |
#' | [knockoffs](../../../glossary.md#knockoff-filter), eq. (36.5)-(36.6) | building fake copies of features |
#'
#' The story: [BH](../../../glossary.md#benjamini-hochberg) treats every gene alike and says nothing about how
#' variable the realised false discovery proportion is. When some genes are more
#' likely to be real, or tests are correlated, or features are selected in a
#' regression, there are better tools.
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

course_setup("36_modern_multiple_testing")
set.seed(36)

bh <- function(p, alpha = 0.05) p.adjust(p, "BH") <= alpha   # TRUE for rejected hypotheses

#' ## 1. A screen in which power depends on a covariate
#'
#' In RNA-seq, highly expressed genes have more reads, so a real change is easier
#' to detect. Mean expression is known **before** testing and is unrelated to
#' the p-value when the null is true: an ideal covariate.
#'
#' **What this cell does.** Simulates 10,000 genes with log10 mean expression
#' between 0 and 4; 10% are truly changed, with a signal that grows with
#' expression; computes [two-sided](../../../glossary.md#one-sided-and-two-sided-tests) z-test p-values and draws their [histograms](../../../glossary.md#histogram) in
#' three expression bands. **Output:** a figure.

#+ screen
m <- 10000
logmean <- runif(m, 0, 4); true <- runif(m) < 0.1
z <- rnorm(m, ifelse(true, 0.5 + 0.9 * logmean, 0), 1)
p <- 2 * pnorm(-abs(z))
band <- findInterval(logmean, c(4 / 3, 8 / 3))
show_plot("p_by_covariate", function() {
  par(mfrow = c(1, 3))
  for (b in 0:2) hist(p[band == b], breaks = 20, col = COL["blue"], border = "white", xlab = "p-value", ylab = "genes",
                      main = paste(c("low", "middle", "high")[b + 1], "mean expression"))
}, width = 11, height = 3.5)

#' **What you see.** All three bands have the same flat floor (the true nulls),
#' but the spike near 0 grows with expression: the low band carries almost no
#' detectable signal and only adds to the multiple-testing burden.
#'
#' ## 2. Filtering and weighting
#'
#' **Weighted BH.** Give hypothesis $i$ a weight $w_i \ge 0$ with (eq. (36.1))
#'
#' $$\frac1m\sum_{i=1}^m w_i = 1$$
#'
#' where $m$ is the number of hypotheses, and apply BH to $p_i/w_i$. A weight of
#' 2 halves a p-value; the average must be 1 so the error budget balances. [FDR](../../../glossary.md#false-discovery-rate)
#' control holds for any weights chosen **independently of the p-values**.
#'
#' **Independent filtering** is the special case of weights 0 (dropped) or a
#' constant. **IHW** learns smooth weights by cross-weighting (eq. (36.2)):
#' hypotheses are split into folds and the weights for fold $k$ are learned only
#' from the other folds. IHW chooses weights that maximise rejections; to keep
#' the code short we use a simpler rule with the same cross-fitting: weight each
#' expression bin by its estimated fraction of real effects,
#' $\hat\pi_1 = 1 - \hat\pi_0$ (Storey, eq. (8.9)), learned on the other fold.
#'
#' **What this cell does.** Compares plain BH, filtering out the lowest 40% of
#' expression, and cross-fitted weights (10 bins, 2 folds). Because this is a
#' simulation we know the truth and can compute each method's FDP.
#' **Output:** a two-panel figure and a table.

#+ weighting
bins <- findInterval(logmean, quantile(logmean, seq(0.1, 0.9, 0.1)))   # 10 bins, 0..9
fold <- sample(0:1, m, replace = TRUE)
w <- numeric(m)
for (k in 0:1) {
  other <- fold != k
  pi1 <- sapply(0:9, function(b) max(0, 1 - mean(p[other & bins == b] > 0.5) / 0.5))
  wk <- pi1[bins[fold == k] + 1] + 0.01
  w[fold == k] <- wk / mean(wk)                          # mean weight 1 within the fold (36.1)
}
keep <- logmean > quantile(logmean, 0.4)
filt <- rep(FALSE, m); filt[keep] <- bh(p[keep])
res <- list("BH" = bh(p), "filter lowest 40%, then BH" = filt, "weighted BH (cross-fitted)" = bh(p / w))
tab <- data.frame(discoveries = sapply(res, sum), true_discoveries = sapply(res, function(r) sum(r & true)),
                  FDP = sapply(res, function(r) sum(r & !true) / max(1, sum(r))))
show_plot("weighting", function() {
  par(mfrow = c(1, 2)); par(mar = c(4.5, 4.5, 3, 1))
  plot(logmean, w, pch = 19, cex = 0.2, col = ifelse(fold == 0, COL["blue"], COL["orange"]), xlab = "log10 mean expression",
       ylab = "weight w_i", main = "Learned weights (colour = fold)")
  par(mar = c(4.5, 13, 3, 1))
  barplot(t(cbind(tab$true_discoveries, tab$discoveries - tab$true_discoveries)), horiz = TRUE, names.arg = rownames(tab), las = 1,
          col = COL[c("green", "red")], xlab = "discoveries at FDR 0.05", main = "More power, same error rate", cex.names = 0.8)
  legend("bottomright", c("true", "false"), fill = COL[c("green", "red")], bty = "n", cex = 0.8)
}, width = 10, height = 3.8)
show_table(tab)

#' **What you see.** The weights rise with expression, as the p-value histograms
#' suggested. Filtering and weighting both find more real genes than plain BH,
#' and their FDP stays near or below 0.05. Weighting keeps the low-expression
#' genes in play with a small weight instead of discarding them.
#'
#' ## 3. The trap: weights that peek at the p-values
#'
#' **What this cell does.** On data with **no** real effects (1,000 genes, all
#' null), a "clever" rule gives weight 5 to genes with $p < 0.1$ and rescales the
#' rest so the mean is 1. Repeats 1,000 times and counts how often at least one
#' gene is declared significant; with all nulls true this equals the FDR.
#' **Output:** a figure.

#+ peeking
any_rejection <- function(peek) {
  p0 <- runif(1000)
  if (!peek) return(any(bh(p0)))
  small <- p0 < 0.1; w0 <- ifelse(small, 5, (1000 - 5 * sum(small)) / sum(!small))   # mean weight 1
  any(bh(p0 / w0))
}
fdr <- c("BH" = mean(replicate(1000, any_rejection(FALSE))),
         "weights from the same p-values" = mean(replicate(1000, any_rejection(TRUE))))
show_plot("peeking", function() {
  par(mar = c(4.5, 14, 3, 1))
  barplot(rev(fdr), horiz = TRUE, las = 1, col = COL[c("red", "blue")], xlab = "FDR when every null is true (target 0.05)",
          main = "Peeking at the p-values breaks the guarantee")
  abline(v = 0.05, lty = 2)
}, width = 6, height = 3.2)
print(fdr)

#' **What you see.** BH holds 0.05; the peeking rule roughly quadruples the
#' error rate. Covariates must be fixed before testing and independent of the
#' p-values under the null (mean expression, not [fold change](../../../glossary.md#fold-change-and-log-fold-change) or [variance](../../../glossary.md#variance)
#' computed with the group labels).
#'
#' ## 4. Under dependence, the FDP is a lottery
#'
#' BH controls the *expected* FDP (the FDR) under [independence](../../../glossary.md#independence-of-observations) and positive
#' dependence. With strongly correlated tests the FDR can still be near its
#' target on average while the FDP of any single experiment varies wildly.
#'
#' **What this cell does.** 500 experiments of 1,000 tests (10% real, shift 3),
#' once independent and once with a shared factor giving correlation 0.8 between
#' [test statistics](../../../glossary.md#test-statistic). Plots the FDP distribution. **Output:** a figure.

#+ dependence
fdp_run <- function(rho) {
  tr <- 1:1000 <= 100
  zz <- 3 * tr + sqrt(rho) * rnorm(1) + sqrt(1 - rho) * rnorm(1000)
  r <- bh(2 * pnorm(-abs(zz)))
  sum(r & !tr) / max(1, sum(r))
}
fdps <- list("0" = replicate(500, fdp_run(0)), "0.8" = replicate(500, fdp_run(0.8)))
show_plot("fdp_dependence", function() {
  br <- seq(0, 1, length.out = 41)
  h <- lapply(fdps, function(f) hist(f, br, plot = FALSE)$counts)
  plot(NA, xlim = c(0, 1), ylim = c(1, 500), log = "y", xlab = "false discovery proportion in one experiment",
       ylab = "experiments (log scale)", main = "Same FDR target, very different FDP spread")
  for (i in 1:2) rect(br[-41], 1, br[-1], pmax(h[[i]], 1), col = adjustcolor(COL[c("blue", "red")[i]], 0.6), border = NA)
  abline(v = 0.05, lty = 2)
  legend("topright", sprintf("correlation %s: mean FDP %.3f", names(fdps), sapply(fdps, mean)),
         fill = adjustcolor(COL[c("blue", "red")], 0.6), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** With independent tests the FDP is always close to 0.05 or
#' below. With correlated tests most experiments have an FDP near 0 but some
#' have a large one; the average still looks fine. An FDR guarantee is about the
#' average over experiments, not about yours.
#'
#' ## 5. E-values and e-BH
#'
#' An **e-value** is a non-negative statistic whose mean under the null is at
#' most 1 (eq. (36.3)): $\mathbb E_{H_0}[e] \le 1$. By Markov's inequality
#' $\Pr_{H_0}(e \ge 1/\alpha) \le \alpha$, so $e \ge 20$ is evidence at level
#' 0.05. A [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) ratio is an e-value: for $z\sim\mathcal N(0,1)$ under $H_0$
#' and $\mathcal N(\mu, 1)$ under the alternative, $e = \exp(\mu z - \mu^2/2)$.
#' **e-BH** sorts $e_{(1)} \ge \dots \ge e_{(m)}$ and rejects the $k^*$ largest
#' (eq. (36.4)):
#'
#' $$k^* = \max\Big\{k : \frac{m}{k\,\alpha} \le e_{(k)}\Big\}$$
#'
#' where $\alpha$ is the target FDR. It controls FDR under **any** dependence.
#'
#' **What this cell does.** Checks numerically that the likelihood-ratio e-value
#' has null mean 1; then, for one experiment from section 4 (independent, 1,000
#' tests), computes e-values with $\mu = 3$ and compares e-BH with BH on the
#' one-sided p-values. **Output:** a figure of the e-BH rule.

#+ ebh
grid <- seq(-12, 12, length.out = 20001)
cat(sprintf("null mean of exp(3z - 4.5): %.4f\n", sum(exp(3 * grid - 4.5) * dnorm(grid)) * diff(grid)[1]))
tr5 <- 1:1000 <= 100; z5 <- 3 * tr5 + rnorm(1000)
e5 <- exp(3 * z5 - 4.5)                                   # likelihood-ratio e-values
ebh <- function(e, alpha = 0.05) {
  m_ <- length(e); es <- sort(e, decreasing = TRUE); k <- seq_len(m_)
  ok <- which(es >= m_ / (k * alpha)); if (length(ok)) max(ok) else 0
}
k_e <- ebh(e5); k_p <- sum(bh(pnorm(-z5)))
show_plot("ebh", function() {
  kk <- 1:1000
  plot(kk, sort(e5, decreasing = TRUE), type = "l", col = COL["blue"], log = "xy", xlab = "rank k", ylab = "e-value",
       main = sprintf("e-BH rejects %d; BH on p-values rejects %d", k_e, k_p), ylim = c(1e-6, 1e8))
  lines(kk, 1000 / (kk * 0.05), col = COL["red"], lty = 2); abline(v = max(k_e, 1), lty = 3, col = COL["grey"])
  legend("topright", c("sorted e-values e_(k)", "threshold m / (k alpha)"), col = COL[c("blue", "red")], lty = c(1, 2), bty = "n", cex = 0.8)
}, width = 6.5, height = 4)

#' **What you see.** The null mean is 1.0000. e-BH rejects where the sorted
#' e-values stay above the threshold curve; it finds fewer genes than BH here:
#' the price of a guarantee that holds under any dependence.
#'
#' ## 6. Knockoffs: FDR control for feature selection
#'
#' For regression-style selection, create a **knockoff** copy $\tilde X_j$ of
#' each feature that mimics its correlations but is unrelated to the outcome.
#' Compare each feature with its copy (eq. (36.5)): $W_j = Z_j - \tilde Z_j$,
#' where $Z_j$ and $\tilde Z_j$ are importance statistics of feature $j$ and its
#' knockoff. Null $W_j$ are symmetric around 0. The knockoff+ threshold
#' (eq. (36.6)) is
#'
#' $$\tau = \min\Big\{ t > 0 : \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}} \le \alpha \Big\}$$
#'
#' where $\#\{\cdot\}$ counts features, $t$ is a candidate threshold and $\alpha$
#' the target FDR; select $\{j: W_j \ge \tau\}$. The negative side estimates how
#' many selections on the positive side are false.
#'
#' **What this cell does.** Uses 200 independent [standard normal](../../../glossary.md#standard-normal-and-z-score) features (so a
#' valid knockoff is simply a fresh independent copy; correlated features need
#' a model-based construction), $n = 300$ samples, 20 true effects of 0.3. The
#' importance is $Z_j = |\mathbf x_j^\top\mathbf y|/n$. **Output:** a figure of
#' the $W_j$ with $\pm\tau$ at $\alpha = 0.1$.

#+ knockoffs
n6 <- 300; p6 <- 200
X6 <- matrix(rnorm(n6 * p6), n6); Xk <- matrix(rnorm(n6 * p6), n6)   # knockoffs
beta6 <- ifelse(1:p6 <= 20, 0.3, 0); y6 <- drop(X6 %*% beta6) + rnorm(n6)
W <- abs(drop(crossprod(X6, y6))) / n6 - abs(drop(crossprod(Xk, y6))) / n6   # (36.5)
knockoff_tau <- function(W, alpha = 0.1) {
  for (t in sort(abs(W[W != 0]))) if ((1 + sum(W <= -t)) / max(1, sum(W >= t)) <= alpha) return(t)   # (36.6)
  Inf
}
tau <- knockoff_tau(W); sel <- W >= tau; real <- beta6 != 0
show_plot("knockoffs", function() {
  o <- order(-W)
  barplot(W[o], col = ifelse(real[o], COL["red"], COL["grey"]), border = NA, space = 0, xlab = "feature (sorted by W)",
          ylab = "W_j = Z_j - Z~_j", main = sprintf("Selected %d (red = real): false %d, tau = %.3f", sum(sel), sum(sel & !real), tau))
  abline(h = c(tau, -tau), lty = 2, col = COL["blue"])
}, width = 7, height = 4)

#' **What you see.** Real features (red) have large positive $W$; nulls
#' scatter symmetrically around 0. Everything above $+\tau$ is selected; the
#' count below $-\tau$ bounds the false selections. Knockoffs are random, so a
#' rerun gives a slightly different set; derandomised knockoffs combine many
#' runs through e-values.
#'
#' # Problems
#'
#' ## Problem 1: Normalise weights
#'
#' **Your task.** Four hypotheses have raw weights 1, 2, 3, 4. Rescale them to
#' satisfy eq. (36.1) and compute the weighted p-values for
#' $p = (0.01, 0.02, 0.03, 0.04)$.
#'
#' **What you should see.** Weights 0.4, 0.8, 1.2, 1.6; weighted p-values all
#' 0.025.

#+ problem1
exercise({
  raw <- c(1, 2, 3, 4); p1 <- c(0.01, 0.02, 0.03, 0.04)
  w1 <- raw / .___               # divide by the mean weight
  cat("weights:", w1, " weighted p:", p1 / w1, "\n")
})
## SOLUTION (uncomment to check)
# raw <- c(1, 2, 3, 4); p1 <- c(0.01, 0.02, 0.03, 0.04)
# w1 <- raw / mean(raw)
# cat("weights:", w1, " weighted p:", p1 / w1, "\n")

#' **Explanation.** Dividing by the mean makes the average weight 1, so the
#' weights redistribute the error budget without enlarging it.
#'
#' ## Problem 2: The cost of converting a p-value to an e-value
#'
#' **Your task.** A valid p-to-e calibrator is $e = \tfrac12 p^{-1/2}$. Convert
#' $p = 0.001$ and decide whether $e \ge 1/\alpha$ at $\alpha = 0.05$.
#'
#' **What you should see.** $e = 15.8$, below 20: not significant as an e-value.

#+ problem2
exercise({
  p2 <- 0.001
  e2 <- 0.5 * p2^(-.___)
  cat(sprintf("e = %.1f;  significant at 0.05: %s\n", e2, e2 >= 1 / 0.05))
})
## SOLUTION (uncomment to check)
# p2 <- 0.001
# e2 <- 0.5 * p2^(-0.5)
# cat(sprintf("e = %.1f;  significant at 0.05: %s\n", e2, e2 >= 1 / 0.05))

#' **Explanation.** Calibrated e-values are much more conservative than
#' p-values; e-values built directly as likelihood ratios (section 5) lose less.
#'
#' ## Problem 3: The knockoff+ ratio
#'
#' **Your task.** At a threshold $t$, 12 features have $W_j \ge t$ and 1 has
#' $W_j \le -t$. Compute the knockoff+ estimate of the FDP (eq. (36.6)); is it
#' $\le 0.1$? What is the smallest number of selections that could ever pass
#' at $\alpha = 0.1$?
#'
#' **What you should see.** 0.167, not accepted; at least 10 selections.

#+ problem3
exercise({
  n_pos <- 12; n_neg <- 1; alpha <- 0.1
  ratio <- (1 + .___) / n_pos
  cat(sprintf("ratio = %.3f, accepted: %s;  minimum selections = %d\n", ratio, ratio <= alpha, ceiling(1 / alpha)))
})
## SOLUTION (uncomment to check)
# n_pos <- 12; n_neg <- 1; alpha <- 0.1
# ratio <- (1 + n_neg) / n_pos
# cat(sprintf("ratio = %.3f, accepted: %s;  minimum selections = %d\n", ratio, ratio <= alpha, ceiling(1 / alpha)))

#' **Explanation.** The "+1" makes knockoff+ valid but means it can never select
#' fewer than $1/\alpha$ features: with few real signals it may select nothing.
#'
#' ## What to take away
#'
#' 1. Use a covariate that predicts [power](../../../glossary.md#power) but is independent of the null
#'    p-values (mean expression) to filter or weight; weight with cross-fitting.
#' 2. Never derive weights from the p-values being weighted.
#' 3. FDR is an average; under dependence your FDP can be far from it.
#' 4. e-BH controls FDR under any dependence, at a cost in power.
#' 5. Knockoffs control FDR for feature selection with correlated features.
#'
#' **Next:** [Module 37](37_measurement_error_and_regression.nb.html).
