#' ---
#' title: "Module 03 - Exploratory data analysis and QC"
#' output: html_notebook
#' ---
#'

#' # Module 03: Exploratory data analysis and QC
#'
#' **Curriculum link:** `stats.md` -> Topic 3, equations (3.1)-(3.7)
#' ([Topic 3](../../../stats.md#topic-3-exploratory-data-analysis))
#' **Assumes:** `02`, `F3`.
#'
#' **Next:** [Module 04 Probability models and sampling](04_probability_and_sampling.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the empirical CDF and how far it can be from the truth, eqs. (3.1)-(3.2) | step plots |
#' | robust spread: the MAD and the single-cell QC rule, eqs. (3.3)-(3.5) | `median`, `mad` |
#' | the mean-variance plot as the assay's fingerprint, eq. (3.6) | per-row means and [variances](../../../glossary.md#variance) |
#' | why "test for normality first" fails, eq. (3.7) | `shapiro.test` |
#' | the standard QC plots: [library size](../../../glossary.md#library-size), [correlation](../../../glossary.md#correlation) heatmap, [PCA](../../../glossary.md#principal-component-analysis) by batch | heatmaps, PCA |
#'
#' **Where this fits.** With the data organised (Module 02), the first step is
#' always to look: distributions, [outliers](../../../glossary.md#outlier), the mean-variance relationship and
#' quality control. What we see here motivates the probability models of Module
#' 04.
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

course_setup("03_exploratory_data_analysis")
set.seed(13)

#' ## 1. The empirical CDF, and how much a small sample can tell you
#'
#' The **empirical CDF** is the fraction of observations at or below each value;
#' the DKW inequality bounds how far it can be from the true CDF (eqs.
#' (3.1)-(3.2)):
#'
#' $$\hat{F}_n(t) = \frac{1}{n}\sum_{i=1}^{n}\mathbb{1}\{y_i \le t\}, \qquad \Pr\Big(\sup_t |\hat{F}_n(t) - F(t)| > \epsilon\Big) \le 2e^{-2n\epsilon^2}$$
#'
#' where $\mathbb{1}\{y_i \le t\}$ is 1 if observation $i$ is at most $t$ and 0
#' otherwise, $F$ the true CDF, $\sup_t$ the largest gap over all $t$, and
#' $\epsilon$ a tolerance. Setting the right side to 0.05 gives a 95% band of
#' half-width $\epsilon = \sqrt{\ln(2/0.05)/(2n)}$.
#'
#' **What this cell does.** Draws $n = 6$ and $n = 200$ values from a normal
#' distribution and plots each ECDF with its 95% DKW band and the true CDF.
#' **Output:** a figure and the two band half-widths.
#'
#' **New code.** `ecdf(y)` returns the ECDF as a function; `plot(ecdf(y))` draws it.

#+ ecdf
show_plot("ecdf_dkw", function() {
  par(mfrow = c(1, 2))
  for (n in c(6, 200)) {
    y <- sort(rnorm(n)); F <- (1:n) / n; eps <- sqrt(log(2 / 0.05) / (2 * n))
    plot(ecdf(y), main = sprintf("n = %d (band +/- %.2f)", n, eps), xlab = "y", ylab = "fraction <= y",
         col = COL["blue"], xlim = c(-3.5, 3.5), do.points = FALSE)
    lines(c(-3.5, y, 3.5), pmin(1, c(0, F, 1) + eps), type = "s", lty = 2, col = COL["blue"])
    lines(c(-3.5, y, 3.5), pmax(0, c(0, F, 1) - eps), type = "s", lty = 2, col = COL["blue"])
    curve(pnorm(x), add = TRUE, col = COL["red"], lwd = 2)
    cat(sprintf("n = %d: band half-width %.3f\n", n, eps))
  }
}, width = 11, height = 3.6)

#' **What you see.** With 6 values the band is $\pm 0.52$: almost any
#' distribution is compatible, so "the data look non-normal" means little in small
#' samples. With 200 values the band is $\pm 0.10$.
#'
#' ## 2. Robust spread and the single-cell QC rule
#'
#' The **median absolute deviation** and the outlier rule used in single-cell QC
#' (eqs. (3.3)-(3.5)):
#'
#' $$\mathrm{MAD} = \operatorname{median}_i |y_i - \operatorname{median}(y)|, \qquad \hat\sigma_{\mathrm{MAD}} = 1.4826 \times \mathrm{MAD}, \qquad \text{flag } i \text{ if } |y_i - \operatorname{median}(y)| > k\,\hat\sigma_{\mathrm{MAD}}$$
#'
#' where 1.4826 makes $\hat\sigma_{\mathrm{MAD}}$ equal to the SD for normal data
#' (because the MAD of a [standard normal](../../../glossary.md#standard-normal-and-z-score) is 0.6745 = 1/1.4826), and $k$ is 3 or 5.
#' The MAD tolerates up to 50% bad values; the SD tolerates none.
#'
#' **What this cell does.** Simulates log total counts of 2,000 cells, 5% of
#' which are damaged (low counts), and applies the SD rule and the MAD rule with
#' $k = 3$. **Output:** a table and a [histogram](../../../glossary.md#histogram) with both thresholds.

#+ mad
good <- rnorm(1900, 9, 0.4); bad <- rnorm(100, 6.5, 0.6)
logc <- c(good, bad); is_bad <- rep(c(FALSE, TRUE), c(1900, 100))
med <- median(logc); sd_mad <- mad(logc)                  # R's mad() already includes 1.4826
flag_sd <- abs(logc - mean(logc)) > 3 * sd(logc)
flag_mad <- abs(logc - med) > 3 * sd_mad
show_table(data.frame(rule = c("mean +/- 3 SD", "median +/- 3 MAD"),
                      damaged_caught = c(sum(flag_sd[is_bad]), sum(flag_mad[is_bad])),
                      good_wrongly_flagged = c(sum(flag_sd[!is_bad]), sum(flag_mad[!is_bad]))))
show_plot("mad_qc", function() {
  hist(logc, breaks = 80, col = "grey70", border = NA, main = "The damaged cells inflate the SD and hide themselves",
       xlab = "log total counts per cell", ylab = "cells")
  abline(v = mean(logc) - 3 * sd(logc), col = COL["red"], lty = 2, lwd = 2)
  abline(v = med - 3 * sd_mad, col = COL["blue"], lwd = 2)
  legend("topleft", c("mean - 3 SD", "median - 3 MAD"), col = COL[c("red", "blue")], lty = c(2, 1), lwd = 2, bty = "n")
})

#' **What you see.** The damaged cells pull the mean down and inflate the SD, so
#' the SD threshold sits too low and misses many of them. The MAD threshold stays
#' anchored to the good cells and catches almost all.
#'
#' ## 3. The mean-variance plot is the assay's fingerprint
#'
#' For each feature $g$ plot its sample variance $s_g^2$ against its mean
#' $\bar y_g$ (eq. (3.6)):
#'
#' $$s_g^2 \approx \bar{y}_g \Rightarrow \text{Poisson}; \qquad s_g^2 \approx \bar{y}_g + \phi \bar{y}_g^2 \Rightarrow \text{negative binomial}; \qquad s_g^2 \approx \text{const} \Rightarrow \text{normal}$$
#'
#' where $\phi$ is the [NB](../../../glossary.md#negative-binomial-distribution) [dispersion](../../../glossary.md#dispersion) (F3).
#'
#' **What this cell does.** Simulates 2,000 genes x 6 samples of NB counts and
#' 2,000 log-intensity features, computes each feature's mean and variance, and
#' plots both on log-log axes. **Output:** a two-panel figure.

#+ meanvar
mu <- exp(runif(2000, log(0.5), log(3000))); phi <- 0.15
counts <- matrix(rpois(2000 * 6, rgamma(2000 * 6, shape = 1 / phi, scale = rep(mu, 6) * phi)), ncol = 6)
intens <- matrix(rnorm(2000 * 6, rep(runif(2000, 8, 16), 6), 0.3), ncol = 6)
show_plot("mean_variance", function() {
  par(mfrow = c(1, 2))
  m_ <- rowMeans(counts); v_ <- apply(counts, 1, var); ok <- m_ > 0 & v_ > 0
  plot(m_[ok], v_[ok], log = "xy", pch = 16, cex = 0.3, col = "grey50", xlab = "feature mean",
       ylab = "feature variance", main = "RNA-seq counts: NB")
  gg <- 10^seq(-0.5, 3.5, length.out = 50)
  lines(gg, gg, col = COL["blue"], lwd = 2); lines(gg, gg + phi * gg^2, col = COL["red"], lwd = 2)
  legend("topleft", c("Poisson", "NB"), col = COL[c("blue", "red")], lwd = 2, bty = "n")
  plot(rowMeans(intens), apply(intens, 1, var), log = "y", pch = 16, cex = 0.3, col = COL["green"],
       xlab = "feature mean", ylab = "feature variance", main = "log intensities: constant variance")
}, width = 11, height = 3.8)

#' **What you see.** Counts follow the NB curve (variance grows like mean
#' squared); log intensities scatter around a constant variance. This plot tells
#' you which [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) to use; `edgeR` and `DESeq2` fit exactly this curve.
#'
#' ## 4. Why "test for normality first, then choose the test" fails
#'
#' Sample [skewness](../../../glossary.md#skewness) and excess kurtosis (eq. (3.7)):
#'
#' $$g_1 = \frac{m_3}{m_2^{3/2}}, \qquad g_2 = \frac{m_4}{m_2^{2}} - 3, \qquad m_k = \frac{1}{n}\sum_i (y_i - \bar y)^k$$
#'
#' where $m_k$ is the $k$-th central moment; under normality
#' $\operatorname{Var}(g_1) \approx 6/n$.
#'
#' **What this cell does.** Runs the Shapiro-Wilk normality test 2,000 times on
#' skewed ([log-normal](../../../glossary.md#log-normal-distribution)) samples of several sizes and reports how often it detects
#' non-normality. **Output:** a table and a line plot.

#+ pretest
sw <- data.frame()
for (n in c(5, 10, 20, 50, 200)) {
  rej <- mean(replicate(2000, shapiro.test(rlnorm(n, 0, 0.5))$p.value < 0.05))
  sw <- rbind(sw, data.frame(n = n, SE_skewness = sqrt(6 / n), shapiro_rejects = rej))
}
show_table(sw)
show_plot("normality_pretest", function() {
  plot(sw$n, sw$shapiro_rejects, type = "b", pch = 19, col = COL["purple"], log = "x", xlab = "sample size n",
       ylab = "power to detect skew", main = "The normality test is blind exactly when n is small")
}, width = 6.5, height = 3.5)

#' **What you see.** With 5 or 10 values the test rarely notices clear skew (when
#' the [t-test](../../../glossary.md#t-test) would be most affected), and with 200 it flags skew so mild the
#' t-test does not care. Choose the method from knowledge of the measurement
#' (section 3), not from a pretest.
#'
#' ## 5. The standard QC battery
#'
#' **What this cell does.** Simulates a 12-sample RNA-seq experiment in two batches
#' with one failed library, then draws three standard QC plots: library size per
#' sample, the sample-sample correlation heatmap, and PCA coloured by batch.

#+ qc
n_s <- 12; G <- 1000
batch <- rep(0:1, each = 6)
base <- exp(rnorm(G, 3, 1.5))
lib <- runif(n_s, 0.8, 1.2) * 1e6 / sum(base); lib[5] <- lib[5] * 0.1       # the 5th sample: a failed library
batch_eff <- rnorm(G, 0, 0.5)
Mu <- outer(base, lib) * exp(outer(batch_eff, batch))
X <- matrix(rpois(length(Mu), rgamma(length(Mu), shape = 10, scale = Mu * 0.1)), nrow = G)
logcpm <- log2(t(t(X) / colSums(X)) * 1e6 + 1)
pc <- prcomp(t(logcpm))
show_plot("qc_battery", function() {
  par(mfrow = c(1, 3))
  barplot(colSums(X) / 1e6, col = COL[c("blue", "orange")][batch + 1], names.arg = 1:n_s,
          xlab = "sample", ylab = "million reads", main = "library size (sample 5 failed)")
  image(1:n_s, 1:n_s, cor(logcpm), col = hcl.colors(50, "viridis"), xlab = "sample", ylab = "sample",
        main = "sample-sample correlation")
  plot(pc$x[, 1], pc$x[, 2], pch = 19, col = COL[c("blue", "orange")][batch + 1], xlab = "PC1", ylab = "PC2",
       main = "PCA: blue = batch 1, orange = batch 2")
}, width = 13, height = 3.8)

#' **What you see.** The failed library stands out in the bar chart and as a
#' darker row in the heatmap; PCA separates the two batches, telling you batch is
#' the largest source of variation (Topic 19). Run these plots before any test.
#'
#' # Problems
#'
#' ## Problem 1: Build the MAD rule yourself
#'
#' **Your task.** Using `logc` from section 2, compute the MAD by its definition
#' (eq. (3.3)), rescale it (eq. (3.4)) and count cells flagged with $k = 5$.
#'
#' **What you should see.** $\hat\sigma_{\mathrm{MAD}} \approx 0.4$ (the SD of the
#' good cells) and roughly 90 cells flagged.

#+ problem1
exercise({
  mad_ <- median(abs(logc - .___))
  sigma_hat <- .___ * mad_
  n_flag <- sum(abs(logc - med) > 5 * sigma_hat)
  cat(sprintf("MAD = %.3f, sigma_hat = %.3f, flagged with k = 5: %d\n", mad_, sigma_hat, n_flag))
})
## SOLUTION (uncomment to check)
# mad_ <- median(abs(logc - median(logc)))
# sigma_hat <- 1.4826 * mad_
# n_flag <- sum(abs(logc - med) > 5 * sigma_hat)
# cat(sprintf("MAD = %.3f, sigma_hat = %.3f, flagged with k = 5: %d\n", mad_, sigma_hat, n_flag))

#' **Explanation.** The median and MAD ignore the damaged tail, so the threshold
#' reflects the good cells. $k = 5$ is more lenient than 3; report which you used.
#'
#' ## Problem 2: Read the dispersion off the mean-variance plot
#'
#' **Your task.** From the simulated `counts` of section 3, estimate $\phi$ for
#' genes with mean above 100 by the moment formula $\hat\phi = (s^2 - \bar y)/\bar y^2$,
#' and take the median.
#'
#' **What you should see.** About 0.15, the value used to simulate.

#+ problem2
exercise({
  m_ <- rowMeans(counts); v_ <- apply(counts, 1, var)
  high <- m_ > .___
  phi_hat <- median((v_[high] - m_[high]) / m_[high]^.___)
  cat(sprintf("median moment estimate of phi: %.3f (truth 0.15)\n", phi_hat))
})
## SOLUTION (uncomment to check)
# m_ <- rowMeans(counts); v_ <- apply(counts, 1, var)
# high <- m_ > 100
# phi_hat <- median((v_[high] - m_[high]) / m_[high]^2)
# cat(sprintf("median moment estimate of phi: %.3f (truth 0.15)\n", phi_hat))

#' **Explanation.** With 6 samples each gene's estimate is noisy (the median is
#' slightly below the truth because the distribution of $s^2$ is skewed), which
#' is why DESeq2 and edgeR borrow strength across genes (Topic 20).
#'
#' ## What to take away
#'
#' 1. With small $n$ the ECDF band is wide: shape tells you little.
#' 2. Use median/MAD for QC thresholds; the SD is dragged by the outliers.
#' 3. The mean-variance plot identifies the likelihood.
#' 4. Do not pretest normality; choose methods from the measurement process.
#' 5. Always plot library sizes, correlations and PCA by every [covariate](../../../glossary.md#covariate).
#'
#' **Next:** [Module 04](04_probability_and_sampling.nb.html).
