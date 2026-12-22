#' ---
#' title: "Module 19 - Batch effects and unwanted variation"
#' output: html_notebook
#' ---
#'

#' # Module 19: Batch effects and unwanted variation
#'
#' **Curriculum link:** Topic 19, equations (19.1)-(19.6)
#' ([Topic 19](../../../docs/topics/topic-19-batch-effects-and-unwanted-variation.md))
#' **Assumes:** `11`, `17`.
#' **Reading order:** step 32 of 72, about 45 minutes.
#'
#' **Next:** [Case study C1 Audit a confounded, pseudoreplicated experiment](../case_studies/C1_design_audit.nb.html).
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the location-scale [batch effect](../../../docs/terms/batch-effect.md) model, eq. (19.1) | simulating a gene x sample matrix |
#' | diagnosing with [PCA](../../../docs/terms/principal-component-analysis.md) before correcting | |
#' | identifiability and confounded designs, eq. (19.3) | matrix rank |
#' | a ComBat-style correction, with and without the design, eq. (19.2) | per-batch means and SDs |
#' | adjusting in the model instead, eq. (19.4); surrogate variables, eq. (19.5) | |
#'
#' **Where this fits.** PCA and [clustering](../../../docs/terms/clustering.md) (17-18) often reveal batch before
#' biology. This module models batch effects, shows when they can be corrected
#' and when a confounded design cannot be rescued (Module 01), and prepares the
#' applied modules, where batch is everywhere.
#'

#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table` and the checker
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "LICENSE")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("19_batch_effects")
set.seed(19)

#' ## 1. The location-scale model
#'
#' For feature $g$ and sample $j$ in batch $i$ (eq. (19.1)):
#'
#' $$Y_{ijg} = \alpha_g + \mathbf{x}_j^\top\boldsymbol\beta_g + \gamma_{ig} + \delta_{ig}\varepsilon_{ijg}$$
#'
#' where $\alpha_g$ is the feature's baseline, $\mathbf x_j^\top\boldsymbol\beta_g$
#' the biology (condition), $\gamma_{ig}$ a batch shift and $\delta_{ig}$ a batch
#' scaling of the noise $\varepsilon$.
#'
#' **What this cell does.** Simulates 1,000 genes x 24 samples in 3 batches, a
#' condition that changes 100 genes, crossed with batch (balanced design), and
#' shows PCA before any correction. **Output:** a figure.

#+ simulate
G <- 1000; nb <- 3; per <- 8
batch <- rep(1:nb, each = per); cond <- rep(0:1, nb * per / 2)
alpha <- rnorm(G, 8, 2); beta <- ifelse(1:G <= 100, 1, 0)
gamma <- matrix(rnorm(nb * G), nb); delta <- matrix(runif(nb * G, 0.7, 1.5), nb)
Y <- alpha + outer(beta, cond) + t(gamma[batch, ]) + t(delta[batch, ]) * matrix(rnorm(G * nb * per, 0, 0.5), G)
pca2 <- function(M) prcomp(t(M))$x[, 1:2]
pca_plot <- function(Z, title, cnd = cond) plot(Z, pch = c(19, 15, 17)[batch], col = COL[c("blue", "red")][cnd + 1], main = title, xlab = "PC1", ylab = "PC2")
show_plot("pca_before", function() pca_plot(pca2(Y), "Before correction: batch (shape) dominates, condition (colour) hidden"), width = 6, height = 4.2)

#' **What you see.** Samples cluster by batch (marker shape); condition (colour)
#' is invisible. Always look at this plot, coloured by every [covariate](../../../docs/terms/covariate.md), before
#' any test.
#'

#' ## 2. Identifiability
#'
#' With condition column $\mathbf A$ and batch columns $\mathbf B$, the design is
#' (eq. (19.3)) $\mathbf{X} = [\mathbf{1}\ \mathbf{A}\ \mathbf{B}]$. If every
#' control is in one batch and every treated sample in another, $\mathbf A$ is a
#' combination of the $\mathbf B$ columns, the rank drops, and the condition effect
#' is not identifiable. Partial [confounding](../../../docs/terms/confounder.md) inflates the SE by $\sqrt{\mathrm{VIF}}$
#' (eq. (11.12)).
#'
#' **What this cell does.** Checks the rank for the balanced design and for a
#' fully confounded one. **Output:** two ranks.

#+ ident
for (nm in c("balanced", "confounded")) {
  cnd <- if (nm == "balanced") cond else as.integer(batch >= 2)
  Xd <- cbind(1, cnd, batch == 2, batch == 3)
  cat(sprintf("%-11s rank %d of %d\n", nm, qr(Xd)$rank, ncol(Xd)))
}

#' **What you see.** In the confounded case the rank is 3 of 4 (with batches 2
#' and 3 all treated the condition equals their sum): nothing can recover the
#' condition effect. Design balanced experiments.
#'

#' **What this cell does.** Draws which batch each condition's samples fall
#' into, for the balanced and the fully confounded design. **Output:** a two-
#' panel figure.

#+ fig_ident_designs
show_plot("ident_designs", function() {
  par(mfrow = c(1, 2), mar = c(4, 7, 3, 1))
  for (nm in c("balanced", "confounded")) {
    cnd <- if (nm == "balanced") cond else as.integer(batch >= 2); tab_ <- table(factor(cnd, 0:1), factor(batch, 1:nb))
    image(1:nb, 1:2, t(tab_), col = hcl.colors(20, "Blues", rev = TRUE), axes = FALSE, xlab = "", ylab = "", main = paste0(nm, ": samples per cell"))
    text(rep(1:nb, each = 2), rep(1:2, nb), as.vector(tab_), cex = 1.2)
    axis(1, 1:nb, paste("batch", 1:nb)); axis(2, 1:2, c("condition 0", "condition 1"), las = 1) }
}, width = 9, height = 3.2)

#' **What you see.** In the balanced design every batch contains both
#' conditions, so batch and condition can be separated. In the confounded
#' design each batch holds only one condition: the empty cells are exactly why
#' the rank drops.
#'

#' ### Example 1: How much does partial confounding cost?
#'
#' **Goal.** With condition regressed on batch giving $R^2 = 0.8$, compute the
#' [VIF](../../../docs/terms/variance-inflation-factor.md) and the SE inflation factor.

#+ example_1
R2 <- 0.8
vif <- 1 / (1 - R2)
cat(sprintf("VIF = %.1f;  SE inflated %.2fx\n", vif, sqrt(vif)))

#' **What you see.** VIF 5, SE 2.24 times larger.
#'
#' **Why.** Partial confounding is recoverable but expensive; full
#' confounding ($R^2 = 1$) is not recoverable at all.
#'

#' ## 3. A ComBat-style correction, and why the design must go in
#'
#' The correction (eq. (19.2)) standardises each batch, *after* removing the
#' biology the model knows about:
#'
#' $$Y^{*}_{ijg} = \frac{\hat\sigma_g}{\hat\delta_{ig}}\Big(Y_{ijg} - \hat\alpha_g - \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g - \hat\gamma_{ig}\Big) + \hat\alpha_g + \mathbf{x}_j^\top\hat{\boldsymbol\beta}_g$$
#'
#' where hats are estimates, $\hat\sigma_g$ the pooled SD of feature $g$ and
#' $\hat\delta_{ig}$ its SD within batch $i$. (Real ComBat also shrinks
#' $\hat\gamma, \hat\delta$ across features.)
#'
#' **What this cell does.** Implements the correction (a) including condition in
#' the model and (b) ignoring it, for an **unbalanced** design where batch 1 is
#' mostly treated; compares the estimated condition effect with the truth.
#' For the 100 changed genes the table gives the mean estimate and the typical
#' error of one gene, $\sqrt{\tfrac{1}{100}\sum_g(\hat\beta_g - 1)^2}$. For the
#' 900 unchanged genes it counts estimates beyond $\pm 1$, which would look like
#' real changes. **Output:** a table, the estimates of the unchanged genes, and
#' PCA after correction.

#+ combat
cond_u <- c(rep(1, 6), rep(0, 2), rep(0:1, 4), rep(0, 6), rep(1, 2))
Yu <- alpha + outer(beta, cond_u) + t(gamma[batch, ]) + t(delta[batch, ]) * matrix(rnorm(G * 24, 0, 0.5), G)
combat <- function(Ymat, cnd, use_design = TRUE) {
  Xd <- if (use_design) cbind(1, cnd) else matrix(1, 24, 1)
  Xb <- cbind(Xd, sapply(2:nb, function(b_) as.numeric(batch == b_)))
  coef <- qr.solve(Xb, t(Ymat))
  bio <- Xd %*% coef[1:ncol(Xd), , drop = FALSE]; R <- t(Ymat) - Xb %*% coef
  out <- R
  for (b_ in 1:nb) { m <- batch == b_; out[m, ] <- sweep(sweep(R[m, ], 2, apply(R[m, ], 2, sd), "/"), 2, apply(R, 2, sd), "*") }
  t(out + bio)
}
eff <- function(M) rowMeans(M[, cond_u == 1]) - rowMeans(M[, cond_u == 0])
effs <- list(eff(Yu), eff(combat(Yu, cond_u)), eff(combat(Yu, cond_u, FALSE)))
show_table(data.frame(data = c("uncorrected", "corrected with the design", "corrected ignoring the design"),
                      mean_estimate_truth_1 = sapply(effs, function(e) mean(e[1:100])),
                      typical_error_of_one_gene = sapply(effs, function(e) sqrt(mean((e[1:100] - 1)^2))),
                      unchanged_genes_beyond_1 = sapply(effs, function(e) sum(abs(e[101:G]) > 1))))
show_plot("unchanged_genes", function() {
  b <- seq(-4, 4, length.out = 95); e1 <- effs[[1]][101:G]; e2 <- effs[[2]][101:G]
  hist(e2, b, col = adjustcolor(COL["blue"], 0.6), border = NA, xlim = c(-2.5, 2.5), xlab = "estimated effect of an unchanged gene (truth 0)",
       ylab = "genes", main = "Batch shifts look like effects, gene by gene")
  hist(e1, b, col = adjustcolor(COL["red"], 0.6), border = NA, add = TRUE); abline(v = 0, lty = 2)
  legend("topright", c("uncorrected", "corrected with the design"), fill = adjustcolor(COL[c("red", "blue")], 0.6), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)
show_plot("pca_after", function() {
  par(mfrow = c(1, 2))
  pca_plot(pca2(combat(Y, cond)), "Balanced design, corrected with design")
  pca_plot(pca2(combat(Yu, cond_u, FALSE)), "Unbalanced, corrected WITHOUT design", cond_u)
}, width = 11, height = 4)

#' **What you see.** Do not be misled by the first column. Averaged over 100
#' genes, even the uncorrected estimate is close to 1, because batch shifts push
#' some genes up and others down. The second column shows a single gene: without
#' correction it is typically wrong by about 0.5, with correction by about 0.25.
#' The last column shows the damage. Without correction dozens of unchanged genes
#' seem to change by more than 1; after correction none or almost none do.
#'
#' Ignoring the design in an unbalanced experiment removes part of the biology
#' along with the batch: the mean estimate falls to about 0.8.
#'
#' Real ComBat (Johnson et al. 2007) works the same way and also borrows
#' strength across genes. Even a good correction has a cost: Nygaard et al.
#' (2016) showed that when groups are spread unevenly over batches, testing the
#' corrected values gives too much confidence. For testing, put the batch in the
#' model (section 4).
#'

#' ## 4. Adjusting in the model, and surrogate variables
#'
#' Include batch as a covariate (eq. (19.4)); if batch is unrecorded, estimate it
#' from the [residuals](../../../docs/terms/residual.md) (eq. (19.5)):
#'
#' $$\mathbb{E}[Y_{g}] = \beta_{0g} + \beta_{1g}\,\text{condition} + \sum_{b}\gamma_{bg}\,\mathbb{1}\{\text{batch}=b\}, \qquad \mathbf{R} = \mathbf{Y} - \hat{\mathbf{Y}}_{\text{bio}} = \mathbf{U}\mathbf{D}\mathbf{V}^\top$$
#'
#' where the top right singular vectors of the residual matrix $\mathbf R$
#' (patterns across samples) are the surrogate variables.
#'
#' **What this cell does.** Fits, for each of the 100 true genes, $y \sim$
#' condition, $y \sim$ condition + batch, and $y \sim$ condition + 2 surrogate
#' variables; compares the average t statistic. Then plots the first surrogate
#' variable against the true batch. **Output:** a table and a figure.

#+ sva
mean_t <- function(extra) {
  Xd <- cbind(1, cond_u, extra)
  mean(sapply(1:100, function(g) { f <- lm.fit(Xd, Yu[g, ]); s2 <- sum(f$residuals^2) / (24 - ncol(Xd))
    f$coefficients[2] / sqrt(s2 * solve(crossprod(Xd))[2, 2]) }))
}
Xbio <- cbind(1, cond_u)
Rres <- Yu - t(Xbio %*% qr.solve(Xbio, t(Yu)))
sv <- svd(Rres - rowMeans(Rres))$v[, 1:2]
show_table(data.frame(model = c("condition only", "condition + batch", "condition + 2 surrogate variables"),
                      mean_t_true_genes = c(mean_t(NULL), mean_t(cbind(batch == 2, batch == 3)), mean_t(sv))))
show_plot("surrogate", function() {
  plot(1:24, sv[, 1], pch = 19, col = COL[c("blue", "orange", "green")][batch], xlab = "sample", ylab = "surrogate variable 1",
       main = "The first SV recovers the unrecorded batch (colour)")
}, width = 6, height = 3.5)

#' **What you see.** Ignoring batch leaves its variation in the residuals and
#' weakens the tests; adding batch (or surrogate variables, when batch is
#' unknown) restores [power](../../../docs/terms/power.md). The first surrogate variable separates the three
#' batches without being told. The idea is from Leek and Storey (2007); their
#' method, SVA, also chooses how many surrogate variables to use.
#'

#' ### Example 2: Correlate the surrogate variable with batch
#'
#' **Goal.** Compute the $R^2$ of the first surrogate variable on batch
#' (one-way [ANOVA](../../../docs/terms/anova.md): [variance](../../../docs/terms/variance.md) of the batch means of SV1 over the variance of SV1).

#+ example_2
sv1 <- sv[, 1]
cat(sprintf("R^2 of SV1 on batch: %.3f\n", summary(lm(sv1 ~ factor(batch)))$r.squared))

#' **What you see.** Close to 1.
#'
#' **Why.** SVA recovers batch structure from the data; validate it
#' against any recorded technical metadata before trusting it.
#'

#' ## What to take away
#'
#' 1. Diagnose first: PCA coloured by every covariate.
#' 2. A confounded design cannot be corrected; balance batches across conditions.
#' 3. Corrections must include the biological design, or they remove biology.
#' 4. For inference, adjust for batch in the model; correct the matrix only for
#'    visualisation and clustering.
#' 5. Surrogate variables estimate unrecorded batches.
#'
#' ## Sources
#'
#' - Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 8(1):118-127. [doi](https://doi.org/10.1093/biostatistics/kxj037)
#' - Leek JT, Storey JD (2007). Capturing heterogeneity in gene expression studies by surrogate variable analysis. *PLoS Genetics* 3(9):1724-1735. [doi](https://doi.org/10.1371/journal.pgen.0030161)
#' - Nygaard V, Rodland EA, Hovig E (2016). Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics* 17(1):29-39. [doi](https://doi.org/10.1093/biostatistics/kxv027)
#'
#' **Next:** [Case study C1 Audit a confounded, pseudoreplicated experiment](../case_studies/C1_design_audit.nb.html).
