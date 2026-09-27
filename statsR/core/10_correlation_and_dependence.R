#' ---
#' title: "Module 10 - Correlation and dependence"
#' output: html_notebook
#' ---
#'

#' # Module 10: Correlation and dependence
#'
#' **Curriculum link:** `stats.md` -> Topic 10, equations (10.1)-(10.10)
#' ([Topic 10](../../../stats.md#topic-10-correlation-and-dependence))
#' **Assumes:** `F6`, `05`, `08`.
#'
#' **Next:** [Module 11 Linear models](11_linear_models.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | Pearson [correlation](../../../glossary.md#correlation) measures straight lines only, eqs. (10.1)-(10.2) | `cor` |
#' | Fisher's z interval for $r$, eq. (10.3); [rank correlation](../../../glossary.md#rank-correlation), eq. (10.4) | `atanh` |
#' | [partial correlation](../../../glossary.md#precision-matrix-and-partial-correlation) and the precision matrix, eqs. (10.5)-(10.6) | `solve` |
#' | repeated measures and Simpson's paradox, eq. (10.7) | |
#' | correlation is not agreement: Bland-Altman and Lin's CCC, eqs. (10.8)-(10.9) | |
#' | shrinking a correlation matrix, eq. (10.10) | |
#'
#' **Where this fits.** So far we compared groups; here we measure association
#' between continuous variables: [covariance](../../../glossary.md#covariance), correlation, rank and partial
#' correlation, and why correlation is not causation. Module 11 describes the
#' association with an equation: regression.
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

course_setup("10_correlation_and_dependence")
set.seed(10)

#' ## 1. What Pearson detects
#'
#' (eqs. (10.1)-(10.2)):
#'
#' $$\rho = \frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}, \qquad r = \frac{\sum_i (x_i-\bar x)(y_i - \bar y)}{\sqrt{\sum_i (x_i - \bar x)^2}\sqrt{\sum_i (y_i-\bar y)^2}}$$
#'
#' where $\rho$ is the population correlation, $r$ its estimate, and the numerator
#' is large when $x$ and $y$ are above their means together.
#'
#' **What this cell does.** Builds four relationships (linear, noisy linear,
#' U-shaped, and a single [outlier](../../../glossary.md#outlier)) and computes Pearson and Spearman correlations.
#' **Output:** a four-panel figure.

#+ pearson
x <- runif(200, -2, 2)
sets <- list(linear = 2 * x + rnorm(200, 0, 0.5), `noisy linear` = x + rnorm(200, 0, 2), `U-shaped` = x^2 + rnorm(200, 0, 0.3))
x_o <- rnorm(30); y_o <- rnorm(30); x_o[1] <- 8; y_o[1] <- 8
show_plot("pearson_limits", function() {
  par(mfrow = c(1, 4))
  for (nm in names(sets)) plot(x, sets[[nm]], pch = 16, cex = 0.5, col = COL["blue"], xlab = "x", ylab = "y",
    main = sprintf("%s\nPearson %.2f, Spearman %.2f", nm, cor(x, sets[[nm]]), cor(x, sets[[nm]], method = "spearman")))
  plot(x_o, y_o, pch = 16, col = COL["red"], xlab = "x", ylab = "y",
       main = sprintf("one outlier\nPearson %.2f, Spearman %.2f", cor(x_o, y_o), cor(x_o, y_o, method = "spearman")))
}, width = 14, height = 3.4)

#' **What you see.** A perfect U-shape gives $r \approx 0$: zero correlation does
#' not mean [independence](../../../glossary.md#independence-of-observations). A single outlier creates a large Pearson $r$ from noise;
#' Spearman (Pearson on ranks) resists it. Always plot.
#'
#' ## 2. A confidence interval for $r$
#'
#' The [sampling distribution](../../../glossary.md#sampling-distribution) of $r$ is [skewed](../../../glossary.md#skewness) near $\pm 1$; Fisher's transform
#' fixes that (eq. (10.3)):
#'
#' $$z = \operatorname{artanh}(r) = \tfrac{1}{2}\ln\frac{1+r}{1-r}, \qquad z \ \dot\sim\ \mathcal{N}\!\left(\operatorname{artanh}(\rho), \frac{1}{n-3}\right)$$
#'
#' Build the interval on the $z$ scale and transform back with tanh.
#'
#' **What this cell does.** Computes a 95% CI for $r$ from 20 points with true
#' $\rho = 0.8$, and checks the coverage over 5,000 repeats. **Output:** the CI and
#' coverage.

#+ fisherz
fisher_ci <- function(r, n) tanh(atanh(r) + c(-1.96, 1.96) / sqrt(n - 3))
mvn <- function(n, rho) { z1 <- rnorm(n); cbind(z1, rho * z1 + sqrt(1 - rho^2) * rnorm(n)) }
xy <- mvn(20, 0.8); r <- cor(xy)[1, 2]
cat(sprintf("r = %.3f, 95%% CI (%.3f, %.3f)\n", r, fisher_ci(r, 20)[1], fisher_ci(r, 20)[2]))
hits <- mean(replicate(5000, { ci <- fisher_ci(cor(mvn(20, 0.8))[1, 2], 20); ci[1] <= 0.8 & 0.8 <= ci[2] }))
cat(sprintf("coverage over 5000 repeats: %.3f\n", hits))

#' **What you see.** The interval is asymmetric (it cannot pass 1) and covers the
#' truth 95% of the time. With $n = 20$ an observed $r = 0.8$ is compatible with
#' anything from about 0.55 to 0.92.
#'

#' **What this cell does.** Draws 40 new samples of 20 pairs (true $r = 0.8$)
#' and their Fisher-$z$ 95% intervals; intervals that miss the truth are red.
#' **Output:** a figure.

#+ fig_r_intervals
show_plot("r_intervals", function() {
  plot(NA, xlim = c(1, 40), ylim = c(0, 1), xlab = "repeat", ylab = "r and 95% CI", main = "Asymmetric intervals, about 95% coverage")
  for (k in 1:40) { r_ <- cor(mvn(20, 0.8))[1, 2]; ci <- fisher_ci(r_, 20); col <- if (ci[1] <= 0.8 & 0.8 <= ci[2]) COL["blue"] else COL["red"]
    segments(k, ci[1], k, ci[2], col = col); points(k, r_, pch = 19, cex = 0.5, col = col) }
  abline(h = 0.8, lty = 2)
}, width = 7, height = 3.6)

#' **What you see.** The intervals are longer below $r$ than above it, because
#' $r$ cannot exceed 1; about 1 in 20 misses 0.8. The Fisher $z$ transform is
#' what makes them come out right.
#'
#' ## 3. Partial correlation: direct or indirect?
#'
#' (eqs. (10.5)-(10.6)):
#'
#' $$r_{XY\cdot Z} = \frac{r_{XY} - r_{XZ}r_{YZ}}{\sqrt{(1-r_{XZ}^2)(1-r_{YZ}^2)}}, \qquad r_{ij \cdot \text{rest}} = \frac{-\Omega_{ij}}{\sqrt{\Omega_{ii}\Omega_{jj}}}$$
#'
#' where $r_{XY\cdot Z}$ is the correlation of $X$ and $Y$ after removing $Z$, and
#' $\boldsymbol\Omega$ the inverse of the correlation matrix (the precision matrix);
#' a zero in $\boldsymbol\Omega$ means "no direct link".
#'
#' **What this cell does.** A regulator $Z$ drives genes $X$ and $Y$, which do not
#' affect each other. Computes the marginal and partial correlations both ways and
#' shows the correlation and precision matrices. **Output:** a table and a figure.

#+ partial
Z <- rnorm(500); X <- Z + rnorm(500, 0, 0.6); Y <- Z + rnorm(500, 0, 0.6)
R <- cor(cbind(X, Y, Z)); Om <- solve(R)
r_xy_z <- (R[1, 2] - R[1, 3] * R[2, 3]) / sqrt((1 - R[1, 3]^2) * (1 - R[2, 3]^2))
show_table(data.frame(quantity = c("marginal r(X, Y)", "partial r(X, Y | Z), eq. (10.5)", "from precision matrix, eq. (10.6)"),
                      value = c(R[1, 2], r_xy_z, -Om[1, 2] / sqrt(Om[1, 1] * Om[2, 2]))))
show_plot("partial_correlation", function() {
  par(mfrow = c(1, 2))
  P <- -Om / sqrt(outer(diag(Om), diag(Om))); diag(P) <- 1
  for (k in 1:2) {
    M <- list(R, P)[[k]]
    image(1:3, 1:3, M, zlim = c(-1, 1), col = colorRampPalette(c(COL["blue"], "white", COL["red"]))(50), axes = FALSE,
          main = c("correlation matrix", "partial correlations")[k], xlab = "", ylab = "")
    axis(1, 1:3, c("X", "Y", "Z")); axis(2, 1:3, c("X", "Y", "Z")); text(rep(1:3, 3), rep(1:3, each = 3), sprintf("%.2f", M))
  }
}, width = 9, height = 3.8)

#' **What you see.** $X$ and $Y$ correlate strongly (about 0.73) only because of
#' $Z$; given $Z$ their partial correlation is about 0. This is the basis of
#' [Gaussian](../../../glossary.md#normal-distribution) graphical models for networks (Topic 30).
#'
#' ## 4. Repeated measures: Simpson's paradox
#'
#' Pooling several measurements per subject mixes between-subject and
#' within-subject associations. The repeated-measures correlation uses only
#' within-subject variation (eq. (10.7)):
#'
#' $$r_{rm} = \operatorname{sign}(\hat\beta)\sqrt{\frac{SS_{\text{model}}}{SS_{\text{model}} + SS_{\text{error}}}} \quad \text{from } y \sim x + \text{factor(subject)}$$
#'
#' where $\hat\beta$ is the common within-subject slope and the sums of squares
#' come from that model.
#'
#' **What this cell does.** 8 subjects, 10 measurements each; within each subject
#' $y$ falls with $x$, but subjects with high $x$ have high $y$. Computes the
#' pooled $r$ and $r_{rm}$. **Output:** a figure.

#+ rmcorr
rm <- do.call(rbind, lapply(0:7, function(s) { xs <- rnorm(10, s, 0.5); data.frame(subject = s, x = xs, y = 2 * s - 0.8 * (xs - s) + rnorm(10, 0, 0.3)) }))
f <- lm(y ~ x + factor(subject), rm); f0 <- lm(y ~ factor(subject), rm)
ss_model <- sum(resid(f0)^2) - sum(resid(f)^2)
r_rm <- sign(coef(f)["x"]) * sqrt(ss_model / (ss_model + sum(resid(f)^2)))
show_plot("repeated_measures", function() {
  plot(rm$x, rm$y, pch = 19, col = hcl.colors(8, "Dark 3")[rm$subject + 1], xlab = "x", ylab = "y",
       main = sprintf("pooled r = %.2f;  repeated-measures r = %.2f", cor(rm$x, rm$y), r_rm))
})

#' **What you see.** Pooled: strongly positive. Within subjects: strongly
#' negative. Which is right depends on the question (between people, or within a
#' person over time); pooling answers neither.
#'
#' ## 5. Correlation is not agreement
#'
#' (eqs. (10.8)-(10.9)):
#'
#' $$\mathrm{LoA} = \bar d \pm 1.96\, s_d, \qquad \rho_c = \frac{2\sigma_{XY}}{\sigma_X^2 + \sigma_Y^2 + (\mu_X - \mu_Y)^2}$$
#'
#' where $d_i = y_{1i} - y_{2i}$ are differences between two assays, LoA the limits
#' of agreement and $\rho_c$ Lin's concordance correlation, which penalises
#' systematic [offsets](../../../glossary.md#offset).
#'
#' **What this cell does.** Assay 2 reads 30% higher than assay 1 plus noise.
#' Computes $r$, $\rho_c$ and the Bland-Altman plot. **Output:** a figure.

#+ agreement
truth <- runif(80, 5, 15); a1 <- truth + rnorm(80, 0, 0.4); a2 <- 1.3 * truth + rnorm(80, 0, 0.4)
d <- a2 - a1; ccc <- 2 * cov(a1, a2) / (var(a1) + var(a2) + (mean(a1) - mean(a2))^2)
show_plot("agreement", function() {
  par(mfrow = c(1, 2))
  plot(a1, a2, pch = 19, col = COL["blue"], xlab = "assay 1", ylab = "assay 2", main = sprintf("r = %.3f, Lin's CCC = %.2f", cor(a1, a2), ccc))
  abline(0, 1, lty = 2)
  plot((a1 + a2) / 2, d, pch = 19, col = COL["purple"], xlab = "mean of the two assays", ylab = "assay 2 - assay 1",
       main = "Bland-Altman: the difference grows with the level")
  abline(h = mean(d) + c(0, -1.96, 1.96) * sd(d), lty = c(1, 2, 2), col = "grey40"); abline(h = 0)
}, width = 11, height = 3.8)

#' **What you see.** $r \approx 0.99$ yet the assays disagree by 30%: Lin's CCC
#' is much lower, and the Bland-Altman plot shows a proportional [bias](../../../glossary.md#bias).
#'
#' ## 6. Shrinking a correlation matrix
#'
#' With more features than samples the sample correlation matrix is noisy and
#' singular. Shrink it toward a simple target (eq. (10.10)):
#'
#' $$\hat{\boldsymbol\Sigma}_{\text{shrunk}} = (1-\lambda)\mathbf{S} + \lambda \mathbf{T}$$
#'
#' where $\mathbf S$ is the sample matrix, $\mathbf T$ a target (here the identity)
#' and $\lambda \in [0,1]$ the [shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes) intensity.
#'
#' **What this cell does.** 50 truly independent genes, 10 samples: plots the
#' distribution of sample correlations and the smallest [eigenvalue](../../../glossary.md#eigenvalue-and-singular-value) before and
#' after shrinkage with $\lambda = 0.5$.

#+ shrink
Xg <- matrix(rnorm(10 * 50), nrow = 10); S <- cor(Xg); off <- S[upper.tri(S)]
Ssh <- 0.5 * S + 0.5 * diag(50)
cat(sprintf("smallest eigenvalue: sample %.2e, shrunk %.2f\n", min(eigen(S, only.values = TRUE)$values), min(eigen(Ssh, only.values = TRUE)$values)))
show_plot("shrinkage", function() {
  br <- seq(-1, 1, length.out = 50)
  hist(off, breaks = br, col = "grey70", border = NA, xlab = "correlation between two independent genes (n = 10)",
       main = "With 10 samples, |r| > 0.6 happens by chance")
  hist(0.5 * off, breaks = br, col = adjustcolor(COL["blue"], 0.6), border = NA, add = TRUE)
  legend("topright", c("sample (truth is 0)", "shrunk, lambda = 0.5"), fill = c("grey70", adjustcolor(COL["blue"], 0.6)), border = NA, bty = "n")
}, width = 6.5, height = 3.5)

#' **What you see.** Among 1,225 truly independent pairs many have $|r| > 0.6$
#' with 10 samples. The sample matrix is singular (eigenvalue 0); the shrunk one is
#' invertible, which network methods need.
#'
#' # Problems
#'
#' ## Problem 1: Is r = 0.6 with n = 10 convincing?
#'
#' **Your task.** Compute the Fisher-z 95% CI for $r = 0.6$ with $n = 10$ and with
#' $n = 100$.
#'
#' **What you should see.** About (-0.04, 0.89) for $n = 10$: compatible with no
#' correlation at all.

#+ problem1
exercise({
  for (n in c(10, 100)) cat(sprintf("n = %d: 95%% CI (%.2f, %.2f)\n", n, fisher_ci(0.6, .___)[1], fisher_ci(0.6, n)[2]))
})
## SOLUTION (uncomment to check)
# for (n in c(10, 100)) cat(sprintf("n = %d: 95%% CI (%.2f, %.2f)\n", n, fisher_ci(0.6, n)[1], fisher_ci(0.6, n)[2]))

#' **Explanation.** Correlations from small samples are very imprecise; report the
#' interval.
#'
#' ## Problem 2: Remove the confounder
#'
#' **Your task.** Using `X`, `Y`, `Z` from section 3, regress `X` on `Z` and `Y`
#' on `Z`, correlate the [residuals](../../../glossary.md#residual), and check it equals the partial correlation.
#'
#' **Hint.** Residuals of a straight-line fit: `resid(lm(X ~ Z))`.
#'
#' **What you should see.** Two identical numbers: the correlation of the residuals equals the partial correlation.

#+ problem2
exercise({
  rx <- resid(lm(X ~ Z)); ry <- resid(lm(.___ ~ Z))
  cat(sprintf("correlation of residuals %.4f;  partial r %.4f\n", cor(rx, ry), r_xy_z))
})
## SOLUTION (uncomment to check)
# rx <- resid(lm(X ~ Z)); ry <- resid(lm(Y ~ Z))
# cat(sprintf("correlation of residuals %.4f;  partial r %.4f\n", cor(rx, ry), r_xy_z))

#' **Explanation.** A partial correlation is the correlation of what is left after
#' removing $Z$ from both: the same "holding fixed" idea as regression (F6).
#'
#' ## What to take away
#'
#' 1. $r$ measures straight-line association only; plot, and use Spearman against
#'    outliers.
#' 2. Use Fisher's z for intervals; small-$n$ correlations are imprecise.
#' 3. Partial correlation separates direct from indirect links.
#' 4. Do not pool repeated measures; do not use $r$ for agreement.
#' 5. Shrink correlation matrices when features outnumber samples.
#'
#' **Next:** [Module 11](11_linear_models.nb.html).
