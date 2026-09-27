#' ---
#' title: "Module 18 - Distances, clustering, and [embeddings](../../../glossary.md#embedding)"
#' output: html_notebook
#' ---
#'

#' # Module 18: Distances, clustering, and embeddings
#'
#' **Curriculum link:** `stats.md` -> Topic 18, equations (18.1)-(18.14)
#' ([Topic 18](../../../stats.md#topic-18-distances-clustering-and-embeddings))
#' **Assumes:** `16`, `17`.
#'
#' **Next:** [Module 19 Batch effects](19_batch_effects.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [distances](../../../glossary.md#distance): Euclidean, [correlation](../../../glossary.md#correlation), Bray-Curtis, eqs. (18.1)-(18.6) | `dist` |
#' | the curse of dimensionality, eq. (18.7) | |
#' | hierarchical [clustering](../../../glossary.md#clustering) and linkage, eqs. (18.8)-(18.9) | `hclust` |
#' | [k-means](../../../glossary.md#k-means-and-silhouette) and the silhouette, eqs. (18.10)-(18.11) | `kmeans` |
#' | double dipping: testing the features that made the clusters | |
#'
#' **Where this fits.** [PCA](../../../glossary.md#principal-component-analysis) (17) shows structure; distances and clustering turn
#' it into groups. This module also shows the traps: scaling, choosing the
#' number of clusters, and testing on clusters found from the same data (double
#' dipping). Module 19 handles structure that is technical rather than
#' biological.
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

course_setup("18_distances_and_clustering")
set.seed(18)

#' ## 1. Different distances answer different questions
#'
#' (eqs. (18.1)-(18.2), (18.4), (18.6)):
#'
#' $$d_{\text{Euclid}} = \sqrt{\sum_k (x_k-y_k)^2}, \qquad d_{\text{corr}} = 1 - r_{\mathbf{x}\mathbf{y}}, \qquad d_{\text{BC}} = \frac{\sum_k |x_k - y_k|}{\sum_k (x_k + y_k)}, \qquad d^2_{\text{Euclid}}(\mathbf{z}_x,\mathbf{z}_y) = 2(p-1)(1 - r_{xy})$$
#'
#' where $\mathbf x, \mathbf y$ are two profiles over $p$ features, $r$ their
#' correlation, BC the Bray-Curtis dissimilarity and $\mathbf z$ the profiles
#' standardised to mean 0, SD 1.
#'
#' **What this cell does.** Three gene profiles over 10 time points: A, B (same
#' shape as A, 10 times higher) and C (same level as A, opposite shape). Computes
#' Euclidean and correlation distances, and checks identity (18.6). **Output:**
#' a table and a figure.

#+ distances
t_ <- 0:9
A <- 5 + sin(t_ / 1.5); B <- 10 * A; C <- 5 - sin(t_ / 1.5)
show_table(data.frame(pair = c("A-B", "A-C"), Euclidean = c(sqrt(sum((A - B)^2)), sqrt(sum((A - C)^2))),
                      correlation_distance = c(1 - cor(A, B), 1 - cor(A, C))), digits = 3)
za <- as.vector(scale(A)); zc <- as.vector(scale(C))
cat(sprintf("identity (18.6): %.4f = %.4f\n", sum((za - zc)^2), 2 * 9 * (1 - cor(A, C))))
show_plot("distances", function() {
  plot(t_, A, type = "b", pch = 19, col = COL["blue"], ylim = range(c(A, C)), xlab = "time point", ylab = "expression",
       main = "Euclidean: A is nearer C; correlation: A is nearer B")
  lines(t_, B / 10, type = "b", pch = 19, col = COL["orange"]); lines(t_, C, type = "b", pch = 19, col = COL["red"])
  legend("topright", c("A", "B / 10 (same shape as A)", "C (opposite shape)"), col = COL[c("blue", "orange", "red")], lwd = 2, bty = "n", cex = 0.8)
}, width = 7, height = 3.5)

#' **What you see.** Euclidean distance cares about level, so A is closer to C;
#' correlation distance cares about shape, so A is closer to B. For co-expression
#' (same pattern) use correlation; for samples whose overall level matters,
#' Euclidean on log scale. On z-scored profiles the two are equivalent.
#'
#' ## 2. The curse of dimensionality
#'
#' (eq. (18.7)):
#'
#' $$\frac{\max_j d(\mathbf{x},\mathbf{x}_j) - \min_j d(\mathbf{x},\mathbf{x}_j)}{\min_j d(\mathbf{x},\mathbf{x}_j)} \to 0 \quad \text{as } p \to \infty$$
#'
#' where $\mathbf x$ is a query point and $\mathbf x_j$ the others: nearest and
#' farthest become almost equally far.
#'
#' **What this cell does.** Computes this ratio for 500 random points in 2 to
#' 3,000 dimensions. **Output:** a figure.

#+ curse
dims <- c(2, 5, 10, 50, 200, 1000, 3000)
ratio <- sapply(dims, function(p_) { Xr <- matrix(rnorm(500 * p_), 500); dd <- sqrt(colSums((t(Xr[-1, ]) - Xr[1, ])^2)); (max(dd) - min(dd)) / min(dd) })
show_plot("curse", function() {
  plot(dims, ratio, type = "b", pch = 19, col = COL["blue"], log = "x", xlab = "number of features p",
       ylab = "(farthest - nearest) / nearest", main = "Why neighbours are computed in the top PCs, not in 20,000 genes")
}, width = 6.5, height = 3.5)

#' **What you see.** In 2 dimensions the farthest point is many times farther than
#' the nearest; in thousands the ratio approaches 0.
#'
#' ## 3. Hierarchical clustering and linkage
#'
#' Merges are governed by a linkage rule (eqs. (18.8)-(18.9)); Ward's rule merges
#' the pair that increases the within-cluster sum of squares least:
#'
#' $$d_{(ij),k} = \alpha_i d_{ik} + \alpha_j d_{jk} + \beta d_{ij} + \gamma|d_{ik}-d_{jk}|, \qquad \Delta_{ij} = \frac{n_i n_j}{n_i + n_j}\|\bar{\mathbf{x}}_i - \bar{\mathbf{x}}_j\|^2$$
#'
#' where $d_{ik}$ is the distance between clusters $i$ and $k$, and the constants
#' $\alpha, \beta, \gamma$ define single, complete or average linkage.
#'
#' **What this cell does.** Three groups of samples, one elongated; clusters with
#' single, complete and Ward linkage and draws the dendrograms. **Output:** a
#' figure.

#+ linkage
pts <- rbind(cbind(rnorm(20, 0, 0.4), rnorm(20, 0, 0.4)), cbind(rnorm(20, 4, 0.4), rnorm(20, 0, 0.4)),
             cbind(seq(0, 4, length.out = 20) + rnorm(20, 0, 0.15), 3 + rnorm(20, 0, 0.15)))
truth <- rep(1:3, each = 20)
show_plot("linkage", function() {
  par(mfrow = c(1, 3))
  for (meth in c("single", "complete", "ward.D2")) {
    h <- hclust(dist(pts), method = meth); lab <- cutree(h, 3)
    agree <- sum(apply(table(truth, lab), 1, max)) / length(truth)
    plot(h, labels = FALSE, main = sprintf("%s linkage: %.0f%% grouped as truth", meth, 100 * agree), xlab = "", sub = "")
  }
}, width = 13, height = 3.6)

#' **What you see.** The linkages build different trees from the same distances;
#' single linkage tends to chain, Ward prefers compact groups. The choice of
#' linkage is part of the analysis and must be reported.
#'
#' ## 4. k-means and choosing K with the silhouette
#'
#' (eqs. (18.10)-(18.11)):
#'
#' $$\min_{C_1,\dots,C_K}\sum_{k=1}^{K}\sum_{i\in C_k}\|\mathbf{x}_i - \boldsymbol\mu_k\|^2, \qquad s(i) = \frac{b(i)-a(i)}{\max\{a(i),b(i)\}}$$
#'
#' where $C_k$ are the clusters with centroids $\boldsymbol\mu_k$, $a(i)$ the mean
#' distance of point $i$ to its own cluster and $b(i)$ to the nearest other
#' cluster; $s$ near 1 means well separated.
#'
#' **What this cell does.** Runs k-means for $K = 2..7$ on 4 simulated groups and
#' on pure noise, and plots the average silhouette. **Output:** a figure.

#+ kmeans
four <- do.call(rbind, lapply(list(c(0, 0), c(4, 0), c(0, 4), c(4, 4)), function(cc) cbind(rnorm(30, cc[1], 0.6), rnorm(30, cc[2], 0.6))))
noise <- matrix(rnorm(240), 120)
silhouette_mean <- function(dat, cl) {
  D <- as.matrix(dist(dat)); s <- sapply(seq_len(nrow(dat)), function(i) {
    a <- mean(D[i, cl == cl[i] & seq_along(cl) != i]); b <- min(sapply(setdiff(unique(cl), cl[i]), function(k) mean(D[i, cl == k]))); (b - a) / max(a, b) })
  mean(s)
}
sil4 <- sapply(2:7, function(K) silhouette_mean(four, kmeans(four, K, nstart = 25)$cluster))
siln <- sapply(2:7, function(K) silhouette_mean(noise, kmeans(noise, K, nstart = 25)$cluster))
km <- kmeans(four, 4, nstart = 25)
show_plot("kmeans_silhouette", function() {
  par(mfrow = c(1, 2))
  plot(four, col = COL[km$cluster], pch = 19, cex = 0.7, xlab = "", ylab = "", main = "k-means, K = 4 (x = centroids)"); points(km$centers, pch = 4, cex = 2, lwd = 2)
  plot(2:7, sil4, type = "b", pch = 19, col = COL["blue"], ylim = range(c(sil4, siln)), xlab = "K", ylab = "mean silhouette",
       main = "The silhouette peaks at the true K"); lines(2:7, siln, type = "b", pch = 19, col = COL["red"])
  legend("topright", c("4 real groups", "no groups"), col = COL[c("blue", "red")], lwd = 2, bty = "n")
}, width = 11, height = 3.6)

#' **What you see.** With real groups the silhouette peaks at $K = 4$ at a high
#' value; on pure noise it stays low for every $K$, yet k-means still returns the
#' requested number of clusters. Clustering always finds clusters.
#'
#' ## 5. Double dipping
#'
#' **What this cell does.** Clusters pure-noise cells into 2 groups on 50 genes,
#' then [t-tests](../../../glossary.md#t-test) every gene between the two clusters. **Output:** a [p-value](../../../glossary.md#p-value)
#' [histogram](../../../glossary.md#histogram).

#+ doubledip
cells <- matrix(rnorm(300 * 50), 300)
cl <- kmeans(cells, 2, nstart = 10)$cluster
pv <- apply(cells, 2, function(g) t.test(g[cl == 1], g[cl == 2])$p.value)
show_plot("double_dipping", function() {
  hist(pv, breaks = seq(0, 1, 0.05), col = COL["red"], border = "white", xlab = "p-value (cluster 1 vs 2)",
       main = sprintf("Pure noise: %.0f%% of genes 'differ' between clusters", 100 * mean(pv < 0.05))); abline(h = 2.5, lty = 2)
}, width = 6.5, height = 3.5)

#' **What you see.** Far more than 5% of genes "differ", from pure noise, because
#' the clusters were defined by those same genes. Marker-gene p-values between
#' clusters found on the same data are not valid.
#'
#' # Problems
#'
#' ## Problem 1: Correlation distance by hand
#'
#' **Your task.** Compute the correlation distance between B and C and explain the
#' value.
#'
#' **What you should see.** About 2: perfectly opposite shapes ($r = -1$).

#+ problem1
exercise({ cat(sprintf("d_corr(B, C) = %.3f\n", 1 - cor(B, .___))) })
## SOLUTION (uncomment to check)
# cat(sprintf("d_corr(B, C) = %.3f\n", 1 - cor(B, C)))

#' **Explanation.** Correlation distance runs from 0 (same shape) to 2 (mirror
#' image), whatever the levels.
#'
#' ## Problem 2: Bray-Curtis for abundances
#'
#' **Your task.** For two samples of 4 taxa, (10, 0, 5, 5) and (8, 2, 5, 0),
#' compute Bray-Curtis (eq. (18.4)).
#'
#' **What you should see.** 9 / 35 = 0.257.

#+ problem2
exercise({
  s1 <- c(10, 0, 5, 5); s2 <- c(8, 2, 5, 0)
  bc <- sum(abs(s1 - s2)) / sum(s1 + .___)
  cat(sprintf("Bray-Curtis = %.3f\n", bc))
})
## SOLUTION (uncomment to check)
# s1 <- c(10, 0, 5, 5); s2 <- c(8, 2, 5, 0)
# bc <- sum(abs(s1 - s2)) / sum(s1 + s2)
# cat(sprintf("Bray-Curtis = %.3f\n", bc))

#' **Explanation.** Bray-Curtis compares abundances relative to their total; it is
#' the standard beta-diversity distance (Topic 26).
#'
#' ## What to take away
#'
#' 1. Choose the distance for the question: shape (correlation) or level
#'    (Euclidean).
#' 2. In high dimensions distances concentrate; work in a few PCs.
#' 3. Linkage and $K$ are choices; report them and check stability.
#' 4. Clustering always returns clusters; the silhouette helps judge them.
#' 5. Never test features that defined the clusters on the same data.
#'
#' **Next:** [Module 19](19_batch_effects.nb.html).
