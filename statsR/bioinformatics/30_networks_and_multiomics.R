#' ---
#' title: "Applied 30 - Networks and multi-omics integration"
#' output: html_notebook
#' ---
#'

#' # Applied 30: Networks and multi-omics integration
#'
#' **Curriculum link:** `stats.md` -> Topic 30, equations (30.1)-(30.6)
#' ([Topic 30](../../../stats.md#topic-30-networks-and-multivariate-integration))
#' **Core modules used:** 10 (partial [correlation](../../../glossary.md#correlation)), 16-17 ([SVD](../../../glossary.md#eigenvalue-and-singular-value), [PCA](../../../glossary.md#principal-component-analysis)), 18 ([clustering](../../../glossary.md#clustering)), 19 (batch)
#'
#' **Next:** [Applied 41 Trajectories and pseudotime](41_trajectory_and_pseudotime.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | a cohort with RNA, protein and methylation on the same samples |
#' | **Here** | 60 samples; 300 RNA, 100 protein, 200 methylation features, built from 3 known latent factors (one is a technical batch) |
#'
#' **The recurring failure.** Networks and factors are always found; the
#' question is whether they are stable, and whether they are biology or
#' technique.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | soft-thresholded co-expression and topological overlap, eq. (30.1)-(30.2) | matrix powers and products |
#' | modules and eigengenes, eq. (30.3) | `hclust`; PC1 |
#' | marginal versus [partial correlation](../../../glossary.md#precision-matrix-and-partial-correlation), eq. (30.4), (10.6) | inverting a [covariance](../../../glossary.md#covariance) matrix |
#' | multi-block latent factors, eq. (30.6) | SVD of concatenated blocks |
#' | stability and sample size | Rand index over repeated simulations |
#'
#' **Where this fits.** Beyond single genes, networks and multi-omics
#' integration study joint structure: partial correlation (Module 10), SVD and
#' latent factors (16-17), and the constant risk that a factor is batch (19).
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

course_setup("30_networks_and_multiomics")
set.seed(30)

#' ## 1. A multi-omics cohort built from known factors
#'
#' The multi-block factor model (eq. (30.6)):
#' $\mathbf Y^{(m)} = \mathbf Z\mathbf W^{(m)\top} + \mathbf E^{(m)}$, where
#' $\mathbf Y^{(m)}$ is assay $m$ (samples x features), $\mathbf Z$ the factor
#' values of each sample (shared by all assays), $\mathbf W^{(m)}$ the assay's
#' loadings and $\mathbf E^{(m)}$ noise.
#'
#' **What this cell does.** Simulates 3 factors: factor 1 acts in all three
#' assays, factor 2 in RNA and protein, factor 3 is a processing batch that
#' affects only RNA. Each feature loads on at most one factor. **Output:** a
#' figure of the true loadings.

#+ simulate
make_cohort <- function(n_) {
  Z <- matrix(rnorm(n_ * 3), n_)
  spec <- list(RNA = list(300, list(c(1, 100, 1), c(101, 200, 2), c(201, 250, 3))),
               protein = list(100, list(c(1, 50, 1), c(51, 100, 2))), methylation = list(200, list(c(1, 80, 1))))
  out <- lapply(spec, function(s) {
    p_ <- s[[1]]; W <- matrix(0, p_, 3); lb <- rep(4, p_)
    for (b in s[[2]]) { W[b[1]:b[2], b[3]] <- rnorm(b[2] - b[1] + 1, 0.8, 0.1); lb[b[1]:b[2]] <- b[3] }
    list(Y = Z %*% t(W) + matrix(rnorm(n_ * p_), n_), W = W, lab = lb)
  })
  list(Z = Z, Ys = lapply(out, `[[`, "Y"), Ws = lapply(out, `[[`, "W"), lab = lapply(out, `[[`, "lab"))
}
co <- make_cohort(60); Z <- co$Z; Ys <- co$Ys
show_plot("true_loadings", function() {
  par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
  for (a in names(co$Ws)) image(1:3, 1:nrow(co$Ws[[a]]), t(co$Ws[[a]]), col = hcl.colors(20, "Blues", rev = TRUE), zlim = c(0, 1),
                                 xaxt = "n", xlab = "factor", ylab = "feature", main = paste(a, "loadings"))
}, width = 10, height = 3.6)

#' **What you see.** Blocks of features respond to each factor. The truth is
#' known, so we can check what each method recovers.
#'
#' ## 2. Co-expression networks and modules
#'
#' Soft thresholding (eq. (30.1)): $a_{ij} = |\operatorname{cor}(x_i,x_j)|^\beta$,
#' with $x_i$ gene $i$'s profile and $\beta$ the power (6 here). Topological
#' overlap (eq. (30.2)):
#'
#' $$\mathrm{TOM}_{ij} = \frac{\sum_{u\ne i,j}a_{iu}a_{uj} + a_{ij}}{\min(k_i,k_j) + 1 - a_{ij}},\qquad k_i = \sum_u a_{iu}$$
#'
#' where $k_i$ is gene $i$'s connectivity; TOM is high when two genes share many
#' strong neighbours. Modules come from hierarchical clustering on
#' $1 - \mathrm{TOM}$ (here Ward linkage cut into 4 groups; WGCNA itself uses
#' average linkage with a dynamic tree cut); the module eigengene (eq. (30.3)) is the module's first
#' principal component.
#'
#' **What this cell does.** Builds the RNA network, clusters it into 4
#' modules, draws the adjacency transform and the TOM heatmap (ordered by the
#' clustering), and correlates each eigengene with the true factors.
#' **Output:** a two-panel figure and a table.

#+ tom
tom_modules <- function(Y, k = 4, beta = 6) {
  A <- abs(cor(Y))^beta; diag(A) <- 0                                     # (30.1)
  kc <- rowSums(A); T_ <- (A %*% A + A) / (outer(kc, kc, pmin) + 1 - A); diag(T_) <- 1   # (30.2)
  hc <- hclust(as.dist(1 - T_), "ward.D2")
  list(T = T_, hc = hc, mods = cutree(hc, k))
}
tm <- tom_modules(Ys$RNA); mods <- tm$mods
show_plot("tom", function() {
  par(mfrow = c(1, 2))
  r <- seq(0, 1, length.out = 100); cols <- COL[c("grey", "orange", "red")]
  plot(r, r, type = "l", col = cols[1], xlab = "|correlation|", ylab = "adjacency a_ij", main = "Soft thresholding (30.1)")
  lines(r, r^3, col = cols[2]); lines(r, r^6, col = cols[3])
  legend("topleft", paste("beta =", c(1, 3, 6)), col = cols, lwd = 1, bty = "n", cex = 0.8)
  o <- tm$hc$order; Tm <- pmin(tm$T[o, o], quantile(tm$T, 0.99))
  image(Tm, col = hcl.colors(50, "Inferno", rev = TRUE), axes = FALSE, main = "TOM, genes ordered by clustering")
}, width = 10, height = 4.2)
eigengene <- function(Ym) prcomp(Ym, scale. = TRUE)$x[, 1]              # (30.3)
eg <- lapply(sort(unique(mods)), function(k) eigengene(Ys$RNA[, mods == k]))
names(eg) <- sprintf("module %d (%d genes)", sort(unique(mods)), as.numeric(table(mods)))
show_table(t(sapply(eg, function(v) c("|r| with F1" = abs(cor(v, Z[, 1])), "|r| with F2" = abs(cor(v, Z[, 2])), "|r| with F3 (batch)" = abs(cor(v, Z[, 3]))))))

#' **What you see.** Raising correlations to the 6th power keeps strong ones
#' and wipes out weak ones. The TOM heatmap shows three dark blocks (the three
#' factor-driven gene groups) and a pale background module of noise genes. Each
#' eigengene correlates strongly with one factor, including the batch factor: a
#' module is not automatically biology.
#'
#' ## 3. Marginal versus partial correlation
#'
#' In a chain $A \to B \to C$, $A$ and $C$ are correlated only through $B$. The
#' partial correlation removes that: from the precision matrix
#' $\boldsymbol\Theta = \boldsymbol\Sigma^{-1}$ (eq. (10.6)),
#' $\rho_{ij\cdot\text{rest}} = -\Theta_{ij}/\sqrt{\Theta_{ii}\Theta_{jj}}$, and
#' $\Theta_{ij} = 0$ means no direct edge. The graphical [lasso](../../../glossary.md#lasso-and-ridge-regression) (eq. (30.4))
#' estimates a sparse $\boldsymbol\Theta$ when features outnumber samples; here
#' $n$ is large, so plain inversion suffices.
#'
#' **What this cell does.** Simulates a 5-gene chain and compares the
#' correlation and partial-correlation matrices. **Output:** a two-panel figure.

#+ partial
n3 <- 500; chain <- matrix(0, n3, 5); chain[, 1] <- rnorm(n3)
for (k in 2:5) chain[, k] <- 0.8 * chain[, k - 1] + 0.6 * rnorm(n3)
Cm <- cor(chain); Th <- solve(cov(chain))
Pc <- -Th / sqrt(outer(diag(Th), diag(Th))); diag(Pc) <- 1
show_plot("partial_correlation", function() {
  par(mfrow = c(1, 2), mar = c(3, 3, 3, 1))
  for (k in 1:2) { M_ <- list(Cm, Pc)[[k]]
    image(1:5, 1:5, M_[, 5:1], col = hcl.colors(50, "RdBu", rev = TRUE), zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "",
          main = c("Correlation: everything connected", "Partial correlation: only the chain")[k], cex.main = 0.9)
    axis(1, 1:5, LETTERS[1:5]); axis(2, 1:5, rev(LETTERS[1:5]), las = 1)
    text(rep(1:5, 5), rep(5:1, each = 5), sprintf("%.2f", t(M_)), cex = 0.7) }
}, width = 9, height = 4)

#' **What you see.** The correlation matrix links every pair (A and E are
#' correlated through three intermediates); partial correlations are
#' substantial only between neighbours in the chain. Networks from marginal
#' correlation draw many indirect edges.
#'
#' ## 4. Multi-block latent factors
#'
#' A simple MOFA-like decomposition: standardise every feature, divide each
#' assay by $\sqrt{p_m}$ (so a large assay does not dominate), concatenate, and
#' take the SVD (Module 16); the left singular vectors estimate $\mathbf Z$.
#'
#' **What this cell does.** Extracts 3 factors, computes how much of each
#' assay's [variance](../../../glossary.md#variance) each factor explains, and how well each matches a true
#' factor. **Output:** a heatmap and a table.

#+ factors
blocks <- lapply(Ys, function(Y) scale(Y) / sqrt(ncol(Y)))
sv <- svd(do.call(cbind, blocks)); Zh <- sv$u[, 1:3] %*% diag(sv$d[1:3])
r2 <- function(Yb, f) { fit <- lm.fit(cbind(1, f), Yb); 1 - sum(fit$residuals^2) / sum(scale(Yb, scale = FALSE)^2) }
VE <- t(sapply(blocks, function(Yb) sapply(1:3, function(k) r2(Yb, Zh[, k]))))
show_plot("factor_variance", function() {
  par(mar = c(4, 7, 3, 1))
  image(1:3, 1:3, t(VE[3:1, ]), col = hcl.colors(30, "Greens", rev = TRUE), axes = FALSE, xlab = "", ylab = "", main = "Which assays each factor explains")
  axis(1, 1:3, paste("factor", 1:3)); axis(2, 1:3, rev(rownames(VE)), las = 1)
  text(rep(1:3, each = 3), rep(3:1, 3), sprintf("%.2f", VE), cex = 0.9)
}, width = 5.5, height = 3.6)
show_table(abs(cor(Zh, Z)))

#' **What you see.** One factor explains variance in all three assays (the
#' shared biology), one mainly RNA and protein, and one only RNA: the batch.
#' Nothing in the decomposition says which factor is technical; only recorded
#' metadata (processing date, plate) can tell you that.
#'
#' ## 5. How many samples does a stable network need?
#'
#' **What this cell does.** For sample sizes 10 to 80, simulates new RNA data
#' 10 times, finds 4 TOM modules, and measures agreement with the true gene
#' groups by the Rand index (the fraction of gene pairs that are either grouped
#' together in both or separated in both; 1 is perfect). **Output:** a figure.

#+ stability
rand_index <- function(a, b) { sa <- outer(a, a, "=="); sb <- outer(b, b, "=="); mean((sa == sb)[upper.tri(sa)]) }
ns <- c(10, 15, 20, 40, 80)
ri <- sapply(ns, function(n_) mean(replicate(10, rand_index(tom_modules(make_cohort(n_)$Ys$RNA)$mods, co$lab$RNA))))
show_plot("stability", function() {
  plot(ns, ri, type = "o", pch = 19, col = COL["blue"], ylim = c(0.4, 1.02), xlab = "samples", ylab = "Rand index with true modules",
       main = "Networks from few samples are unstable")
  abline(v = 20, lty = 2, col = COL["grey"]); legend("bottomright", "WGCNA guidance: n >= 20", lty = 2, col = COL["grey"], bty = "n", cex = 0.8)
}, width = 6, height = 3.6)

#' **What you see.** With 10-15 samples the modules only partly match the
#' truth; agreement improves steadily with more samples. Check module stability
#' ([bootstrap](../../../glossary.md#bootstrap), or preservation in an independent cohort) before naming a module
#' a biological programme.
#'
#' # Problems
#'
#' ## Problem 1: Soft thresholding
#'
#' **Your task.** With $\beta = 6$ (eq. (30.1)), compute the adjacency for
#' correlations 0.9 and 0.5.
#'
#' **What you should see.** 0.531 and 0.016.

#+ problem1
exercise({
  for (r1 in c(0.9, 0.5)) cat(sprintf("|r| = %.1f: a = %.3f\n", r1, r1^.___))
})
## SOLUTION (uncomment to check)
# for (r1 in c(0.9, 0.5)) cat(sprintf("|r| = %.1f: a = %.3f\n", r1, r1^6))

#' **Explanation.** A 0.5 correlation becomes almost 0: soft thresholding keeps
#' only strong co-expression.
#'
#' ## Problem 2: Partial correlation from a precision matrix
#'
#' **Your task.** $\boldsymbol\Theta = \begin{pmatrix}2 & -1\\-1 & 2\end{pmatrix}$.
#' Compute $\rho_{12} = -\Theta_{12}/\sqrt{\Theta_{11}\Theta_{22}}$.
#'
#' **What you should see.** 0.5.

#+ problem2
exercise({
  Th2 <- matrix(c(2, -1, -1, 2), 2)
  cat(sprintf("partial correlation = %.2f\n", -Th2[1, 2] / sqrt(Th2[1, 1] * .___)))
})
## SOLUTION (uncomment to check)
# Th2 <- matrix(c(2, -1, -1, 2), 2)
# cat(sprintf("partial correlation = %.2f\n", -Th2[1, 2] / sqrt(Th2[1, 1] * Th2[2, 2])))

#' **Explanation.** A negative off-diagonal precision entry means a positive
#' partial correlation; a zero entry means no direct edge.
#'
#' ## Problem 3: Variance explained
#'
#' **Your task.** An assay has total sum of squares 200; after regressing on a
#' factor the [residual](../../../glossary.md#residual) sum of squares is 150. What fraction does the factor
#' explain?
#'
#' **What you should see.** 0.25.

#+ problem3
exercise({
  ss_tot <- 200; ss_res <- 150
  cat(sprintf("variance explained = %.2f\n", 1 - .___ / ss_tot))
})
## SOLUTION (uncomment to check)
# ss_tot <- 200; ss_res <- 150
# cat(sprintf("variance explained = %.2f\n", 1 - ss_res / ss_tot))

#' **Explanation.** This is the $R^2$ of Module 11, computed per assay and
#' factor.
#'
#' ## What to take away
#'
#' 1. Co-expression modules and eigengenes summarise correlated genes, but may
#'    capture technique (batch) as easily as biology.
#' 2. Marginal correlation networks are full of indirect edges; use partial
#'    correlation or the graphical lasso.
#' 3. Multi-block factors show which assays share variation; metadata decides
#'    what a factor means.
#' 4. Networks need enough samples; check stability and preservation.
#'
#' **Next:** [Applied 41](41_trajectory_and_pseudotime.nb.html).
