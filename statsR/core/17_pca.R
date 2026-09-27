#' ---
#' title: "Module 17 - Principal component analysis"
#' output: html_notebook
#' ---
#'

#' # Module 17: Principal component analysis
#'
#' **Curriculum link:** `stats.md` -> Topic 17, equations (17.1)-(17.6)
#' ([Topic 17](../../../stats.md#topic-17-principal-component-analysis))
#' **Assumes:** `16`.
#'
#' **Next:** [Module 18 Distances and clustering](18_distances_and_clustering.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [PCA](../../../glossary.md#principal-component-analysis) as maximal-variance directions; eigen vs [SVD](../../../glossary.md#eigenvalue-and-singular-value), eqs. (17.1)-(17.3) | `prcomp` |
#' | centring and scaling, eq. (17.4) | |
#' | how many PCs: parallel analysis and Marchenko-Pastur, eq. (17.5) | shuffling columns |
#' | which [covariate](../../../glossary.md#covariate) explains each PC, eq. (17.6) | |
#' | separation in a PCA plot is not evidence | |
#'
#' **Where this fits.** Using the SVD of Module 16, principal component
#' analysis summarises thousands of genes in a few directions of largest
#' variation: the first plot of any omics study, and the tool that reveals
#' [batch effects](../../../glossary.md#batch-effect) (19).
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

course_setup("17_pca")
set.seed(17)

#' ## 1. PCA from scratch
#'
#' The first principal component is the unit direction along which the centred
#' data vary most (eqs. (17.1)-(17.3)):
#'
#' $$\mathbf{v}_1 = \arg\max_{\|\mathbf{v}\|=1} \mathbf{v}^\top\mathbf{S}\mathbf{v}, \qquad \mathbf{Z} = \tilde{\mathbf{X}}\mathbf{V} = \mathbf{U}\mathbf{D}, \quad \lambda_j = \frac{d_j^2}{n-1}, \qquad \mathrm{PVE}_j = \frac{\lambda_j}{\sum_m \lambda_m}$$
#'
#' where $\mathbf S$ is the [covariance](../../../glossary.md#covariance) matrix, $\tilde{\mathbf X} = \mathbf{U}\mathbf{D}\mathbf{V}^\top$
#' the SVD of the centred $n \times p$ data, $\mathbf Z$ the **scores** (sample
#' coordinates), $\mathbf V$ the **loadings** (gene weights), $\lambda_j$ the
#' [variance](../../../glossary.md#variance) along PC $j$ and PVE the proportion of variance explained.
#'
#' **What this cell does.** Simulates 40 samples x 300 genes with two groups (30
#' genes differ) and a batch effect (20 genes), computes PCA by eigen-decomposition
#' and by SVD, checks they agree, and plots PC1 vs PC2. **Output:** a table and a
#' figure.

#+ pca
n <- 40; p <- 300
group <- rep(0:1, each = 20); batch <- rep(0:1, 20)
X <- matrix(rnorm(n * p), n); X[, 1:30] <- X[, 1:30] + 1.5 * group; X[, 31:50] <- X[, 31:50] + batch
pc <- prcomp(X, center = TRUE, scale. = FALSE)
evals <- eigen(cov(X), symmetric = TRUE, only.values = TRUE)$values
lam <- pc$sdev^2
show_table(data.frame(PC = 1:3, eigenvalue_of_S = evals[1:3], d2_over_n_minus_1 = lam[1:3], PVE = lam[1:3] / sum(lam)), digits = 4)
show_plot("pca_scores", function() {
  plot(pc$x[, 1], pc$x[, 2], col = COL[c("blue", "red")][group + 1], pch = c(19, 17)[batch + 1],
       xlab = sprintf("PC1 (%.0f%%)", 100 * lam[1] / sum(lam)), ylab = sprintf("PC2 (%.0f%%)", 100 * lam[2] / sum(lam)),
       main = "PC1 separates the groups, PC2 the batches")
  legend("topright", c("group 0", "group 1", "batch 0", "batch 1"), col = c(COL[c("blue", "red")], "black", "black"),
         pch = c(15, 15, 19, 17), bty = "n", cex = 0.8)
})

#' **What you see.** The eigenvalues of $\mathbf S$ equal $d_j^2/(n-1)$. PC1
#' captures the group difference and PC2 the batch; the PVE values are small
#' because most of the 300 genes are noise.
#'
#' ## 2. Centring is mandatory; scaling is a decision
#'
#' (eq. (17.4)): [correlation](../../../glossary.md#correlation) PCA = covariance PCA on standardised features. With
#' scaling every gene gets variance 1, so low-variance noisy genes gain as much
#' weight as informative ones.
#'
#' **What this cell does.** Adds 5 genes with a huge variance (a technical
#' artefact), and compares PC1 loadings with and without scaling.

#+ scaling
X2 <- X; X2[, 51:55] <- X2[, 51:55] * 20
pc1_top <- function(M, scale) order(-abs(prcomp(M, center = TRUE, scale. = scale)$rotation[, 1]))[1:5]
cat("top PC1 genes, covariance PCA:", pc1_top(X2, FALSE), " <- the 5 artefact genes (51-55)\n")
cat("top PC1 genes, correlation PCA:", pc1_top(X2, TRUE), " <- group genes (1-30)\n")

#' **What you see.** Unscaled PCA is dominated by the five high-variance genes;
#' scaling lets the group signal lead. For log-expression, scaling is usually not
#' done (variance is informative); for mixed units it must be.
#'

#' **What this cell does.** Draws the absolute PC1 loadings of every gene under
#' covariance PCA and correlation PCA, with the five artificially inflated
#' genes in red. **Output:** a two-panel figure.

#+ fig_scaling
show_plot("scaling", function() {
  par(mfrow = c(2, 1), mar = c(3, 4.5, 2.5, 1))
  for (sc_ in c(FALSE, TRUE)) { ld <- abs(prcomp(X2, center = TRUE, scale. = sc_)$rotation[, 1])
    barplot(ld, col = ifelse(seq_along(ld) %in% 51:55, COL["red"], COL["blue"]), border = NA, space = 0, ylab = "|loading|",
            main = if (sc_) "correlation PCA: PC1 = the group genes" else "covariance PCA: PC1 = the 5 inflated genes", cex.main = 0.9) }
}, width = 8, height = 4.6)

#' **What you see.** Without scaling, five genes measured on a 20-fold larger
#' scale take over PC1 although they carry no biology; scaling each gene to SD
#' 1 lets the 30 group genes define PC1. Whether to scale is a decision about
#' what counts as signal.
#'
#' ## 3. How many components?
#'
#' For pure noise with $p/n \to \gamma$, eigenvalues of the correlation matrix do
#' not exceed (eq. (17.5))
#'
#' $$\lambda_{+} = \big(1+\sqrt{\gamma}\big)^2$$
#'
#' where $\gamma = p/n$. **Parallel analysis** instead shuffles each gene
#' independently (destroying correlations) and keeps PCs that beat the shuffled
#' data.
#'
#' **What this cell does.** Computes correlation-PCA eigenvalues for the real data
#' and the 95th percentile over 50 shuffles, and the Marchenko-Pastur edge.
#' **Output:** a scree plot.

#+ parallel
Z <- scale(X)
ev <- prcomp(Z)$sdev^2
perm <- apply(replicate(50, prcomp(apply(Z, 2, sample))$sdev^2), 1, quantile, 0.95)
mp <- (1 + sqrt(p / n))^2
show_plot("parallel_analysis", function() {
  plot(1:15, ev[1:15], type = "b", pch = 19, col = COL["blue"], ylim = range(c(ev[1:15], perm[1:15], mp)), xlab = "PC",
       ylab = "eigenvalue (correlation PCA)", main = sprintf("Components above the shuffled line: %d", sum(ev[1:15] > perm[1:15])))
  lines(1:15, perm[1:15], type = "b", pch = 15, lty = 2, col = "grey50"); abline(h = mp, col = COL["red"], lty = 3)
  legend("topright", c("real data", "95th percentile of shuffled data", "Marchenko-Pastur edge"), col = c(COL["blue"], "grey50", COL["red"]),
         lty = c(1, 2, 3), pch = c(19, 15, NA), bty = "n")
})

#' **What you see.** Two components clear the shuffled curve (group and batch);
#' the rest are noise. (With $p > n$ the MP edge from a fixed-$\gamma$ theory is a
#' rough guide; parallel analysis is more reliable in practice.)
#'
#' ## 4. Which covariate explains each PC?
#'
#' (eq. (17.6)):
#'
#' $$R^2_{j,w} = \operatorname{cor}^2(\mathbf{z}_j, w)$$
#'
#' where $\mathbf z_j$ is the vector of PC $j$ scores and $w$ a sample covariate
#' (for a categorical $w$, the $R^2$ of a one-way [ANOVA](../../../glossary.md#anova) of $\mathbf z_j$ on $w$).
#'
#' **What this cell does.** Tabulates $R^2$ between the first 4 PCs and group,
#' batch and a random covariate, as a heatmap. **Output:** a figure.

#+ pccov
covs <- list(group = group, batch = batch, random = rnorm(n))
R2 <- t(sapply(covs, function(w) sapply(1:4, function(j) cor(pc$x[, j], w)^2)))
print(round(R2, 2))
show_plot("pc_covariates", function() {
  image(1:4, 1:3, t(R2), zlim = c(0, 1), col = colorRampPalette(c("white", COL["red"]))(50), axes = FALSE, xlab = "", ylab = "",
        main = "R^2 between PCs and covariates")
  axis(1, 1:4, paste0("PC", 1:4)); axis(2, 1:3, names(covs), las = 1); text(rep(1:4, each = 3), rep(1:3, 4), sprintf("%.2f", R2))
}, width = 5.5, height = 3.2)

#' **What you see.** PC1 is group, PC2 is batch, the random covariate explains
#' nothing. Always report this table for every recorded covariate.
#'
#' ## 5. Separation in PCA is not evidence
#'
#' **What this cell does.** Pure noise (40 samples x 300 genes, no groups): selects
#' the 20 genes most different between two arbitrary halves, then runs PCA on
#' those genes only.

#+ doubledip
Xn <- matrix(rnorm(40 * 300), 40); lab <- rep(0:1, each = 20)
tv <- apply(Xn, 2, function(g) t.test(g[lab == 0], g[lab == 1])$statistic)
sel <- Xn[, order(-abs(tv))[1:20]]
ps <- prcomp(sel)
show_plot("double_dipping", function() {
  plot(ps$x[, 1], ps$x[, 2], pch = 19, col = COL[c("blue", "red")][lab + 1], xlab = "PC1", ylab = "PC2",
       main = "Pure noise, genes selected on the labels: perfect 'separation'")
}, width = 6, height = 3.8)

#' **What you see.** Clean separation from pure noise, because the genes were
#' chosen to separate the labels. Never select features using the labels and then
#' show "separation" as evidence (double dipping, Topic 18).
#'
#' # Problems
#'
#' ## Problem 1: PVE from singular values
#'
#' **Your task.** Compute the PVE of PC1 and PC2 from `d` (section 1) and check
#' against `lam`.
#'
#' **What you should see.** PVE values identical to those computed from `lam`.

#+ problem1
exercise({
  dd <- svd(scale(X, scale = FALSE))$d
  pve <- dd^2 / sum(.___^2)
  cat(sprintf("PVE PC1 %.3f, PC2 %.3f;  from lam: %.3f, %.3f\n", pve[1], pve[2], lam[1] / sum(lam), lam[2] / sum(lam)))
})
## SOLUTION (uncomment to check)
# dd <- svd(scale(X, scale = FALSE))$d
# pve <- dd^2 / sum(dd^2)
# cat(sprintf("PVE PC1 %.3f, PC2 %.3f;  from lam: %.3f, %.3f\n", pve[1], pve[2], lam[1] / sum(lam), lam[2] / sum(lam)))

#' **Explanation.** PVE uses squared singular values; the $n - 1$ cancels.
#'
#' ## Problem 2: Loadings tell you what a PC means
#'
#' **Your task.** List the 10 genes with the largest absolute PC1 loadings. Which
#' simulated block do they belong to?
#'
#' **What you should see.** Genes 0-29 (Python) / 1-30 (R): the group block.

#+ problem2
exercise({
  top <- order(-abs(pc$rotation[, .___]))[1:10]
  cat("top PC1 genes:", sort(top), "\n")
})
## SOLUTION (uncomment to check)
# top <- order(-abs(pc$rotation[, 1]))[1:10]
# cat("top PC1 genes:", sort(top), "\n")

#' **Explanation.** Scores show sample structure; loadings say which features
#' drive it.
#'
#' ## What to take away
#'
#' 1. PCA = SVD of the centred data; eigenvalues = $d_j^2/(n-1)$.
#' 2. Centre always; scale deliberately.
#' 3. Choose components by parallel analysis, not by eye.
#' 4. Tabulate PC x covariate $R^2$ for every covariate.
#' 5. Separation after selecting features on labels is circular.
#'
#' **Next:** [Module 18](18_distances_and_clustering.nb.html).
