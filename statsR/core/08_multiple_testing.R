#' ---
#' title: "Module 08 - [Multiple testing](../../../glossary.md#multiple-testing) and selective inference"
#' output: html_notebook
#' ---
#'

#' # Module 08: Multiple testing and selective inference
#'
#' **Curriculum link:** `stats.md` -> Topic 8, equations (8.1)-(8.11a)
#' ([Topic 8](../../../stats.md#topic-8-multiple-testing-and-selective-inference))
#' **Assumes:** `06`, `07`.
#'
#' **Next:** [Module 09 Power and sample size](09_power_and_sample_size.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [FWER](../../../glossary.md#family-wise-error-rate) and [FDR](../../../glossary.md#false-discovery-rate), eqs. (8.1)-(8.2) | |
#' | [Bonferroni](../../../glossary.md#bonferroni-correction), Holm, [Benjamini-Hochberg](../../../glossary.md#benjamini-hochberg), BY, eqs. (8.3)-(8.8) | `p.adjust(p, method)` |
#' | Storey's $\hat\pi_0$ and [q-values](../../../glossary.md#q-value), eqs. (8.9)-(8.10) | sorting and cumulative minima |
#' | local fdr, eq. (8.11) | |
#' | [independent filtering](../../../glossary.md#weighted-bh-and-independent-filtering), eq. (8.11a) | |
#'
#' **Where this fits.** Running Module 07's test on 20,000 genes produces
#' hundreds of false positives by chance alone. This module controls them with
#' the family-wise error rate and the false discovery rate. Module 09 asks the
#' earlier question: how many samples are needed to find anything?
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

course_setup("08_multiple_testing")
set.seed(8)

#' ## 1. A screen with known truth
#'
#' **What this cell does.** Simulates 10,000 genes, 10% truly changed, each tested
#' with a [t-test](../../../glossary.md#t-test) (4 vs 4 samples). Because we know which genes are real, we can
#' count true and false discoveries. **Output:** a [p-value](../../../glossary.md#p-value) [histogram](../../../glossary.md#histogram).

#+ screen
G <- 10000; n <- 4
real <- runif(G) < 0.10
effect <- ifelse(real, sample(c(-1, 1), G, TRUE) * runif(G, 1.5, 3), 0)
A <- matrix(rnorm(G * n), ncol = n); B <- matrix(rnorm(G * n, rep(effect, n)), ncol = n)
tstat <- (rowMeans(B) - rowMeans(A)) / sqrt((apply(A, 1, var) + apply(B, 1, var)) / n)
p <- 2 * pt(abs(tstat), 2 * n - 2, lower.tail = FALSE)            # pooled t-test for every row at once
show_plot("screen", function() {
  hist(p[!real], breaks = 40, col = "grey70", border = NA, xlab = "p-value", ylab = "genes",
       main = sprintf("%d genes, %d truly changed; %d have p < 0.05", G, sum(real), sum(p < 0.05)))
  hist(p[real], breaks = 40, col = adjustcolor(COL["red"], 0.7), border = NA, add = TRUE)
  legend("topright", c("null genes (flat)", "real effects (spike)"), fill = c("grey70", COL["red"]), border = NA, bty = "n")
})

#' **What you see.** About 450 null genes have $p < 0.05$ by chance (5% of 9,000),
#' so "p < 0.05" alone would give a list that is roughly half false.
#'
#' ## 2. Error rates and the procedures
#'
#' With $V$ false rejections and $R$ total rejections (eqs. (8.1)-(8.2)):
#'
#' $$\mathrm{FWER} = \Pr(V \ge 1), \qquad \mathrm{FDR} = \mathbb{E}\!\left[\frac{V}{\max(R,1)}\right]$$
#'
#' Bonferroni rejects $p_g \le \alpha/G$ (eq. (8.3)); Holm steps down, comparing
#' the $j$-th smallest p-value with $\alpha/(G-j+1)$ (eq. (8.4)); BH finds the
#' largest $j$ with $p_{(j)} \le j\alpha/G$ and rejects the $j$ smallest
#' (eqs. (8.5)-(8.7)):
#'
#' $$k = \max\Big\{ j : p_{(j)} \le \frac{j}{G}\alpha \Big\}, \qquad \tilde{p}_{(j)} = \min_{m \ge j}\min\Big( \frac{G}{m} p_{(m)},\ 1 \Big)$$
#'
#' where $p_{(j)}$ is the $j$-th smallest p-value and $\tilde p$ the BH-adjusted
#' p-value. BY divides the BH line by $H_G = \sum_{m=1}^G 1/m$ (eq. (8.8)) to
#' allow any dependence.
#'
#' **What this cell does.** Implements BH from eq. (8.7), checks it against the
#' library, applies all four procedures at 5%, and counts true and false
#' discoveries. **Output:** a table and a BH plot.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `np.argsort(p)` | `order(p)` | positions that sort the p-values |
#' | `np.minimum.accumulate(x[::-1])[::-1]` | `rev(cummin(rev(x)))` | running minimum from the end |

#+ procedures
bh_adjust <- function(p) {
  o <- order(p); m <- length(p)
  adj <- rev(cummin(rev(p[o] * m / (1:m))))
  out <- numeric(m); out[o] <- pmin(adj, 1); out
}
cat("matches p.adjust:", isTRUE(all.equal(bh_adjust(p), p.adjust(p, "BH"))), "\n")
res <- data.frame()
for (m in c("none", "bonferroni", "holm", "BH", "BY")) {
  rej <- p.adjust(p, m) <= 0.05
  V <- sum(rej & !real); R <- sum(rej)
  res <- rbind(res, data.frame(procedure = m, rejections_R = R, false_V = V, false_share = V / max(R, 1), power = sum(rej & real) / sum(real)))
}
show_table(res)
show_plot("bh", function() {
  ps <- sort(p)[1:1500]; j <- 1:1500
  plot(j, ps, pch = 16, cex = 0.3, col = COL["blue"], ylim = c(0, 0.02), xlab = "rank j", ylab = "p-value",
       main = "BH rejects everything up to the last p-value under the line")
  abline(0, 0.05 / G, col = COL["red"], lwd = 2)
  k <- max(which(ps <= j / G * 0.05)); abline(v = k, lty = 3)
  legend("topleft", c("sorted p-values", "BH line", sprintf("k = %d rejected", k)), col = c(COL[c("blue", "red")], "black"),
         pch = c(16, NA, NA), lty = c(NA, 1, 3), bty = "n")
})

#' **What you see.** No correction: many false positives. Bonferroni and Holm:
#' almost no false positives but low [power](../../../glossary.md#power) (they control the chance of *any*
#' error). BH: the false share stays below 5% while keeping far more power. BY is
#' safer and weaker. For discovery screens, control the FDR.
#'
#' ## 3. Storey's $\hat\pi_0$ and q-values
#'
#' BH controls the FDR at $\pi_0\alpha$, where $\pi_0$ is the fraction of nulls
#' (eq. (8.6)); if $\pi_0 < 1$, estimate it from the flat part of the histogram
#' (eqs. (8.9)-(8.10)):
#'
#' $$\hat\pi_0(\lambda) = \frac{\#\{p_g > \lambda\}}{G(1-\lambda)}, \qquad \hat{q}(p_{(j)}) = \min_{t \ge p_{(j)}} \frac{\hat\pi_0 \, G \, t}{\#\{p_m \le t\}}$$
#'
#' where $\lambda \approx 0.5$ and $\hat q$ is the q-value.
#'
#' **What this cell does.** Estimates $\pi_0$ and computes q-values as
#' $\hat\pi_0 \times$ BH-adjusted p-values. **Output:** counts at 5%.

#+ storey
pi0 <- mean(p > 0.5) / 0.5
q <- pmin(pi0 * bh_adjust(p), 1)
cat(sprintf("estimated pi0 = %.3f (truth %.3f)\n", pi0, 1 - mean(real)))
cat(sprintf("BH rejections: %d;  q-value rejections: %d;  false share %.3f\n", sum(bh_adjust(p) <= 0.05), sum(q <= 0.05), mean(!real[q <= 0.05])))

#' **What you see.** $\hat\pi_0 \approx 0.9$; q-values reject a few more genes
#' while the false share stays near 5%. The gain is largest when many genes are
#' truly changed.
#'

#' **What this cell does.** Draws the p-value histogram with the flat level
#' expected from the true nulls, $\hat\pi_0 G/20$ per bin, estimated from the
#' p-values above 0.5. **Output:** a figure.

#+ fig_pi0
show_plot("pi0", function() {
  hist(p, breaks = seq(0, 1, 0.05), col = COL["blue"], border = "white", xlab = "p-value", ylab = "genes", main = "The flat floor is the true nulls")
  rect(0.5, 0, 1, par("usr")[4], col = adjustcolor(COL["grey"], 0.15), border = NA)
  abline(h = pi0 * length(p) / 20, col = COL["red"], lwd = 2)
  legend("topright", c(sprintf("pi0-hat x G / 20 (pi0-hat = %.2f)", pi0), "region used to estimate pi0"), col = c(COL["red"], NA),
         lwd = c(2, NA), fill = c(NA, adjustcolor(COL["grey"], 0.3)), border = NA, bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)

#' **What you see.** True nulls spread evenly from 0 to 1; real effects pile up
#' near 0. The height of the floor (red) estimates how many genes are null, and
#' q-values use it to be less conservative than BH.
#'
#' ## 4. Local fdr: the gene at the threshold
#'
#' (eq. (8.11)):
#'
#' $$\mathrm{fdr}(z) = \frac{\pi_0 f_0(z)}{f(z)}, \qquad f = \pi_0 f_0 + (1 - \pi_0) f_1$$
#'
#' where $z$ is the [test statistic](../../../glossary.md#test-statistic), $f_0$ its null density, $f_1$ its density
#' for real effects and $f$ the mixture. FDR is an *average* over the list; the
#' local fdr is the probability that one particular gene is null.
#'
#' **What this cell does.** For the genes on the BH list, bins them by p-value and
#' computes the observed fraction null in each bin. **Output:** a figure.

#+ localfdr
on_list <- bh_adjust(p) <= 0.05
edges <- quantile(p[on_list], seq(0, 1, length.out = 9))
mids <- frac <- numeric(8)
for (k in 1:8) { m <- on_list & p >= edges[k] & p <= edges[k + 1]; mids[k] <- median(p[m]); frac[k] <- mean(!real[m]) }
show_plot("local_fdr", function() {
  plot(mids, frac, type = "b", pch = 19, col = COL["red"], log = "x", xlab = "p-value of genes on the BH list",
       ylab = "fraction null (local fdr)", main = "Genes near the threshold are far more likely false")
  abline(h = mean(!real[on_list]), lty = 2)
}, width = 6.5, height = 3.6)

#' **What you see.** The list's average false share is below 5%, but the genes
#' just inside the cut-off are null far more often. Rank by [effect size](../../../glossary.md#effect-size) and
#' confidence, not by position on the list.
#'
#' ## 5. Independent filtering
#'
#' Removing low-information genes before BH raises power, provided the filter is
#' independent of the p-value under the null (eq. (8.11a)):
#'
#' $$\Pr\big(p_g \le t \mid A_g > a,\ H_{0g}\big) = t \quad \text{for every } t$$
#'
#' where $A_g$ is the filter statistic (for example mean expression) and $a$ the
#' cut-off.
#'
#' **What this cell does.** Gives genes a mean expression that raises power but is
#' unrelated to the null p-values, filters out the lowest 40%, and compares BH
#' before and after. It also shows the wrong way: filtering on the observed fold
#' change. **Output:** a table.

#+ filtering
expr <- rlnorm(G, 2, 1)
p2 <- ifelse(real, pmin(p * exp(-expr / 20), 1), p)
keep <- expr > quantile(expr, 0.4)
fc <- abs(rowMeans(B) - rowMeans(A)); keep_bad <- fc > quantile(fc, 0.4)
res <- data.frame()
for (s in c("no filter", "filter on expression", "filter on fold change (wrong)")) {
  mask <- switch(s, "no filter" = rep(TRUE, G), "filter on expression" = keep, keep_bad)
  rej <- rep(FALSE, G); rej[mask] <- bh_adjust(p2[mask]) <= 0.05
  res <- rbind(res, data.frame(strategy = s, discoveries = sum(rej), false_share = if (any(rej)) mean(!real[rej]) else 0,
                               null_p_below_0.05 = mean(p2[mask & !real] < 0.05)))
}
show_table(res)

#' **What you see.** Filtering on expression keeps null p-values [uniform](../../../glossary.md#uniform-distribution) (5% below
#' 0.05) and adds discoveries. Filtering on the observed [fold change](../../../glossary.md#fold-change-and-log-fold-change) keeps the null
#' genes with small p-values (far more than 5% below 0.05), breaking the FDR
#' guarantee.
#'

#' **What this cell does.** Draws, for each strategy, the number of discoveries
#' and the share of them that are false. **Output:** a two-panel figure.

#+ fig_filtering
show_plot("filtering", function() {
  par(mfrow = c(1, 2), mar = c(4.5, 13, 2, 1)); cols_ <- COL[c("grey", "blue", "red")]
  barplot(rev(res$discoveries), names.arg = rev(res$strategy), horiz = TRUE, las = 1, col = rev(cols_), xlab = "discoveries", cex.names = 0.8)
  par(mar = c(4.5, 2, 2, 1))
  barplot(rev(res$false_share), horiz = TRUE, col = rev(cols_), xlab = "share of discoveries that are false"); abline(v = 0.05, lty = 2)
}, width = 10, height = 3.6)

#' **What you see.** Filtering on expression (decided without looking at the
#' groups) adds discoveries and keeps the false share near 5%. Filtering on the
#' fold change uses the outcome, keeps many null genes with small p-values, and
#' breaks the error control.
#'
#' # Problems
#'
#' ## Problem 1: Bonferroni by hand
#'
#' **Your task.** Count the genes with $p \le 0.05/G$, and check against the
#' library's Bonferroni rejections.
#'
#' **What you should see.** The same count by hand and from the library function.

#+ problem1
exercise({
  n_bonf <- sum(p <= 0.05 / .___)
  cat(sprintf("by hand: %d;  library: %d\n", n_bonf, sum(p.adjust(p, "bonferroni") <= 0.05)))
})
## SOLUTION (uncomment to check)
# n_bonf <- sum(p <= 0.05 / G)
# cat(sprintf("by hand: %d;  library: %d\n", n_bonf, sum(p.adjust(p, "bonferroni") <= 0.05)))

#' **Explanation.** With 10,000 tests the threshold is $5 \times 10^{-6}$, which
#' four samples per group can rarely reach.
#'
#' ## Problem 2: How big is the family?
#'
#' A study tests 20,000 genes in 8 cell types for 3 [contrasts](../../../glossary.md#contrast).
#'
#' **Your task.** Compute the number of hypotheses and the Bonferroni threshold,
#' and the BY penalty $H_G$ for that many tests.
#'
#' **What you should see.** 480,000 tests, a threshold of about $10^{-7}$ and
#' $H_G \approx 13.6$.

#+ problem2
exercise({
  G_family <- 20000 * 8 * .___
  H <- sum(1 / (1:G_family))
  cat(sprintf("hypotheses %d;  Bonferroni threshold %.2e;  H_G = %.2f (ln G + 0.5772 = %.2f)\n", G_family, 0.05 / G_family, H, log(G_family) + 0.5772))
})
## SOLUTION (uncomment to check)
# G_family <- 20000 * 8 * 3
# H <- sum(1 / (1:G_family))
# cat(sprintf("hypotheses %d;  Bonferroni threshold %.2e;  H_G = %.2f (ln G + 0.5772 = %.2f)\n", G_family, 0.05 / G_family, H, log(G_family) + 0.5772))

#' **Explanation.** Defining the family is a scientific choice: adjusting within
#' each cell type answers a different question from adjusting globally. State
#' which you did.
#'
#' ## What to take away
#'
#' 1. Without correction, a list of "p < 0.05" genes can be mostly false.
#' 2. FWER methods (Bonferroni, Holm) guard against any error; FDR methods (BH)
#'    control the false share and keep power.
#' 3. $\hat\pi_0$ and q-values recover power when many genes change.
#' 4. Genes near the threshold are much more likely false than the FDR suggests.
#' 5. Filter only on statistics independent of the null p-values.
#'
#' **Next:** [Module 09](09_power_and_sample_size.nb.html).
