#' ---
#' title: "Applied 41 - Trajectory inference and pseudotime"
#' output: html_notebook
#' ---
#'

#' # Applied 41: Trajectory inference and pseudotime
#'
#' **Curriculum link:** `stats.md` -> Topic 41, equations (41.1)-(41.3)
#' ([Topic 41](../../../stats.md#topic-41-trajectory-inference-and-pseudotime))
#' **Core modules used:** 11 ([splines](../../../glossary.md#spline)), 13 ([GLMs](../../../glossary.md#generalised-linear-model)), 17 ([PCA](../../../glossary.md#principal-component-analysis)), 18 (double dipping), 21 (single cell)
#'
#' **Next:** [Applied 42 Deconvolution and integration](42_deconvolution_and_integration.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | [scRNA-seq](../../../glossary.md#single-cell-data) of a differentiation process (e.g. haematopoiesis) |
#' | **Here** | 600 cells on a known time course, 100 genes (30 dynamic); cells dwell in a middle stage |
#'
#' **The single most important fact.** Each cell is observed once, at one
#' moment. [Pseudotime](../../../glossary.md#pseudotime) is an ordering inferred from expression, and testing
#' genes against it reuses the same data.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | pseudotime as projection onto a curve, eq. (41.1) | PCA, a fitted curve, nearest points |
#' | testing genes along pseudotime, eq. (41.2) | [Poisson](../../../glossary.md#poisson-distribution) GLM with a polynomial basis, [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) ratio test |
#' | double dipping and a gene-split defence | splitting genes |
#' | pseudotime is not time | [rank correlation](../../../glossary.md#rank-correlation) |
#' | RNA velocity steady state, eq. (41.3) | a phase portrait |
#'
#' **Where this fits.** Single cells (Applied 21) can be ordered along a
#' biological process. This module shows how pseudotime is built from PCA
#' (Module 17) and why testing genes against it repeats the double dipping of
#' Module 18.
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

course_setup("41_trajectory_and_pseudotime")
set.seed(41)

#' ## 1. Cells along a known trajectory
#'
#' **What this cell does.** Draws 600 cells at true times between 0 and 1,
#' with more cells in the middle stage (0.35-0.65), as if cells dwell there.
#' 30 genes change smoothly with time (rising, falling or peaking); 70 do not.
#' Counts are Poisson around a [size factor](../../../glossary.md#size-factor) times the gene's mean. Then
#' log-normalises and computes the first two principal components.
#' **Output:** a figure.

#+ simulate
n <- 600; G <- 100; n_dyn <- 30
cells <- function(n_dyn_ = n_dyn) {
  t_ <- ifelse(runif(n) < 0.6, runif(n, 0.35, 0.65), runif(n))
  s_ <- exp(rnorm(n, 0, 0.3)); base <- exp(rnorm(G, 1, 0.5))
  shape <- matrix(0, n, G)
  if (n_dyn_ > 0) for (g in 1:n_dyn_) shape[, g] <- switch((g - 1) %% 3 + 1, 2.5 * t_, 2.5 * (1 - t_), 3 * exp(-((t_ - 0.5) / 0.15)^2))
  list(t = t_, s = s_, Y = matrix(rpois(n * G, s_ * outer(rep(1, n), base) * exp(shape)), n))
}
pcs <- function(Y_, genes = NULL) {
  L <- log1p(Y_ / rowSums(Y_) * 1e3); if (!is.null(genes)) L <- L[, genes]
  L <- L[, apply(L, 2, sd) > 0, drop = FALSE]; prcomp(L, scale. = TRUE)$x[, 1:2]
}
ce <- cells(); t_true <- ce$t; s <- ce$s; Y <- ce$Y
Zc <- pcs(Y)
show_plot("pca_time", function() {
  pal <- hcl.colors(100, "viridis")
  plot(Zc, pch = 19, cex = 0.5, col = pal[ceiling(t_true * 99) + 1], xlab = "PC1", ylab = "PC2", main = "Cells form a curved path (colour = true time)")
}, width = 5.5, height = 4.4)

#' **What you see.** The cells trace a curved path whose colour runs from early
#' to late: the structure a trajectory method tries to recover.
#'
#' ## 2. Pseudotime as a projection onto a curve
#'
#' Eq. (41.1): $t_i = \arg\min_t\|z_i - g(t)\|^2$, where $z_i$ is cell $i$'s
#' position in PC space, $g(t)$ a curve through the cloud and $t_i$ the
#' pseudotime: where on the curve the cell is closest. We fit a principal curve
#' simply: start from PC1 ranks, fit a cubic polynomial for each PC as a
#' function of $t$, re-project every cell onto the curve, and repeat.
#'
#' **What this cell does.** Fits the curve, rescales pseudotime to [0, 1] by
#' arclength, orients it to start at the early cells' end, and compares it with
#' true time. **Output:** a two-panel figure.

#+ pseudotime
pseudotime <- function(Z_, iters = 5) {
  t_ <- rank(Z_[, 1]) / nrow(Z_); grid <- seq(0, 1, length.out = 300)
  for (it in 1:iters) {
    curve <- sapply(1:2, function(k) predict(lm(Z_[, k] ~ poly(t_, 3, raw = TRUE)), data.frame(t_ = grid)))
    arc <- c(0, cumsum(sqrt(rowSums(diff(curve)^2)))); arc <- arc / arc[length(arc)]
    nearest <- apply(Z_, 1, function(z) which.min(colSums((t(curve) - z)^2)))   # (41.1)
    t_ <- arc[nearest]
  }
  list(t = t_, curve = curve)
}
pf <- pseudotime(Zc); pt <- pf$t
if (cor(pt, t_true, method = "spearman") < 0) pt <- 1 - pt             # orientation needs outside knowledge
show_plot("pseudotime", function() {
  par(mfrow = c(1, 2)); pal <- hcl.colors(100, "Plasma")
  plot(Zc, pch = 19, cex = 0.5, col = pal[ceiling(pt * 99) + 1], xlab = "PC1", ylab = "PC2", main = "Fitted curve; colour = pseudotime")
  lines(pf$curve, lwd = 2)
  plot(t_true, pt, pch = 19, cex = 0.4, col = COL["blue"], xlab = "true time", ylab = "pseudotime",
       main = sprintf("Spearman %.2f; the middle is stretched", cor(pt, t_true, method = "spearman")))
  abline(0, 1, lty = 2)
}, width = 10, height = 4.2)

#' **What you see.** The ordering matches true time well (high rank
#' [correlation](../../../glossary.md#correlation)), but the relation is S-shaped: the crowded middle stage takes up
#' most of the pseudotime axis. Pseudotime is an ordering, not a clock. The
#' direction (which end is "early") also had to be supplied from outside.
#'
#' ## 3. Testing genes along pseudotime
#'
#' Eq. (41.2): $\log\mathbb E[Y_{gi}] = \log s_i + \sum_{k=1}^K\beta_{gk}b_k(t_i)$,
#' where $Y_{gi}$ is gene $g$'s count in cell $i$, $s_i$ its size factor and
#' $b_k$ basis functions of pseudotime (here $t, t^2, t^3$; tradeSeq uses
#' splines). Test $H_0: \beta_{g1} = \dots = \beta_{gK} = 0$ by a likelihood ratio
#' test with $K = 3$ [degrees of freedom](../../../glossary.md#degrees-of-freedom).
#'
#' **What this cell does.** Tests all 100 genes and plots the [p-values](../../../glossary.md#p-value) of
#' dynamic and static genes. **Output:** a figure.

#+ genetests
gene_tests <- function(Y_, t_, s_) sapply(1:ncol(Y_), function(g) {
  f1 <- glm(Y_[, g] ~ t_ + I(t_^2) + I(t_^3) + offset(log(s_)), family = poisson)
  f0 <- glm(Y_[, g] ~ 1 + offset(log(s_)), family = poisson)
  pchisq(2 * (logLik(f1) - logLik(f0)), 3, lower.tail = FALSE)
})
p_real <- gene_tests(Y, pt, s)
show_plot("gene_tests", function() {
  plot(1:G, -log10(pmax(p_real, 1e-300)), pch = 19, col = ifelse(1:G <= n_dyn, COL["red"], COL["grey"]), xlab = "gene (first 30 dynamic)",
       ylab = "-log10 p (capped)", main = sprintf("Static genes significant at 0.05: %.0f%%", 100 * mean(p_real[-(1:n_dyn)] < 0.05)))
  abline(h = -log10(0.05 / G), lty = 2, col = COL["blue"])
}, width = 6.5, height = 3.6)

#' **What you see.** The dynamic genes (red) are extremely significant. Some
#' static genes also pass 0.05, more than the 5% expected: the pseudotime was
#' estimated from all genes, including these, so it has partly aligned with
#' their noise.
#'
#' ## 4. Double dipping, and a defence
#'
#' **What this cell does.** Simulates cells with **no** dynamic genes at all,
#' runs the same pipeline (PCA, curve, pseudotime, tests), and compares with a
#' gene-split version: build the pseudotime from genes 1-50 and test only genes
#' 51-100. **Output:** p-value [histograms](../../../glossary.md#histogram).

#+ doubledip
c0 <- cells(0)
pt0 <- pseudotime(pcs(c0$Y))$t
p_dd <- gene_tests(c0$Y, pt0, c0$s)
pt_split <- pseudotime(pcs(c0$Y, genes = 1:50))$t
p_split <- gene_tests(c0$Y[, 51:100], pt_split, c0$s)
show_plot("double_dipping", function() {
  par(mfrow = c(1, 2))
  hist(p_dd, breaks = seq(0, 1, 0.1), col = COL["red"], border = "white", xlab = "p-value (no real trajectory)", ylab = "genes",
       main = sprintf("same genes build and test: %.0f%% p < 0.05", 100 * mean(p_dd < 0.05)), cex.main = 0.9)
  hist(p_split, breaks = seq(0, 1, 0.1), col = COL["blue"], border = "white", xlab = "p-value (no real trajectory)", ylab = "genes",
       main = sprintf("trajectory from genes 1-50, test 51-100: %.0f%% p < 0.05", 100 * mean(p_split < 0.05)), cex.main = 0.9)
}, width = 10, height = 3.6)

#' **What you see.** Without any trajectory, the pipeline still returns an
#' ordering and "significant" genes when the same genes build and test it. With
#' the genes split, the p-values of the held-out genes are roughly flat. The
#' pipeline never says "there is no trajectory here": compare with a null.
#'
#' ## 5. RNA velocity: a steady-state phase portrait
#'
#' Eq. (41.3): $\frac{du}{dt} = \alpha - \beta u$,
#' $\frac{ds}{dt} = \beta u - \gamma s$, where $u$ and $s$ are unspliced and
#' spliced RNA, $\alpha$ the transcription rate, $\beta$ splicing and $\gamma$
#' degradation. At steady state $s = (\beta/\gamma)u$, so the slope of $s$
#' on $u$ in cells at the extremes estimates $\beta/\gamma$; cells above the line
#' are being switched off, below it switched on.
#'
#' **What this cell does.** Solves the equations for a gene switched on then
#' off (with $\beta = 1$, $\gamma = 0.5$), samples noisy cells along it, and
#' draws the phase portrait. **Output:** a figure.

#+ velocity
dt <- 0.01; tt <- seq(0, 20 - dt, by = dt); u <- sp <- numeric(length(tt))
alpha <- ifelse(tt < 10, 2, 0)
for (i in 2:length(tt)) { u[i] <- u[i - 1] + dt * (alpha[i - 1] - u[i - 1]); sp[i] <- sp[i - 1] + dt * (u[i - 1] - 0.5 * sp[i - 1]) }
idx <- sample(length(tt), 400, replace = TRUE); uo <- u[idx] * rlnorm(400, 0, 0.1); so <- sp[idx] * rlnorm(400, 0, 0.1)
show_plot("velocity", function() {
  plot(so, uo, pch = 19, cex = 0.5, col = ifelse(tt[idx] < 10, COL["red"], COL["blue"]), xlab = "spliced s", ylab = "unspliced u",
       main = "Induction (red) above, repression (blue) below")
  lines(sp, u, lwd = 0.8); abline(0, 0.5, lty = 2, col = COL["grey"])
  legend("topleft", "steady state u = (gamma/beta) s", lty = 2, col = COL["grey"], bty = "n", cex = 0.8)
}, width = 5.5, height = 4.2)

#' **What you see.** Cells being switched on have more unspliced RNA than the
#' steady-state line predicts; cells being switched off have less. Velocity
#' methods read direction from this, assuming constant rates for all cells,
#' which is often false: treat velocity arrows as hypotheses.
#'
#' # Problems
#'
#' ## Problem 1: Steady state of the velocity model
#'
#' **Your task.** With $\alpha = 2$, $\beta = 1$, $\gamma = 0.5$, set both
#' derivatives in eq. (41.3) to 0 and solve for $u^*$ and $s^*$.
#'
#' **What you should see.** $u^* = 2$, $s^* = 4$.

#+ problem1
exercise({
  a1 <- 2; b1 <- 1; g1 <- 0.5
  u_star <- a1 / b1
  cat(sprintf("u* = %.0f;  s* = %.0f\n", u_star, b1 * u_star / .___))
})
## SOLUTION (uncomment to check)
# a1 <- 2; b1 <- 1; g1 <- 0.5
# u_star <- a1 / b1
# cat(sprintf("u* = %.0f;  s* = %.0f\n", u_star, b1 * u_star / g1))

#' **Explanation.** The steady-state slope $s^*/u^* = \beta/\gamma = 2$ is what
#' velocity estimates from extreme cells.
#'
#' ## Problem 2: The critical value of the trajectory test
#'
#' **Your task.** The [likelihood ratio test](../../../glossary.md#wald-and-likelihood-ratio-tests) of eq. (41.2) with $K = 3$ basis
#' functions compares twice the log-likelihood gain with $\chi^2_3$. Find the
#' 5% critical value.
#'
#' **What you should see.** 7.81.

#+ problem2
exercise({
  cat(sprintf("chi-square(3) 95%% quantile: %.2f\n", qchisq(0.95, .___)))
})
## SOLUTION (uncomment to check)
# cat(sprintf("chi-square(3) 95%% quantile: %.2f\n", qchisq(0.95, 3)))

#' **Explanation.** The degrees of freedom are the number of basis
#' coefficients set to zero under $H_0$.
#'
#' ## Problem 3: Why the middle is stretched
#'
#' **Your task.** 60% of cells sit in a stage that lasts 30% of real time.
#' How many times denser (cells per unit time) is that stage than the rest?
#'
#' **What you should see.** 3.5 times.

#+ problem3
exercise({
  frac_cells <- 0.6; frac_time <- 0.3
  ratio <- (frac_cells / frac_time) / ((1 - frac_cells) / (1 - .___))
  cat(sprintf("density ratio = %.1f\n", ratio))
})
## SOLUTION (uncomment to check)
# frac_cells <- 0.6; frac_time <- 0.3
# ratio <- (frac_cells / frac_time) / ((1 - frac_cells) / (1 - frac_time))
# cat(sprintf("density ratio = %.1f\n", ratio))

#' **Explanation.** Pseudotime follows the density of cells, so dense stages
#' are stretched: "halfway through pseudotime" is not "halfway through time".
#'
#' ## What to take away
#'
#' 1. Pseudotime is an ordering fitted to the data, with an externally chosen
#'    direction; it is not a clock.
#' 2. Testing genes against a pseudotime built from them is double dipping;
#'    split genes or cells, or compare with a null.
#' 3. The pipeline always finds a trajectory; check that one exists.
#' 4. RNA velocity rests on strong kinetic assumptions.
#'
#' **Next:** [Applied 42](42_deconvolution_and_integration.nb.html).
