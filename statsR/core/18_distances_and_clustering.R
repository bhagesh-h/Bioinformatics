#' ---
#' title: "Module 18 - Distances, clustering, and embeddings"
#' output: html_notebook
#' ---
#'

#' # Module 18: Distances, clustering, and embeddings
#'
#' **Curriculum link:** Topic 18, equations (18.1)-(18.14)
#' ([Topic 18](../../../docs/topics/topic-18-distances-clustering-and-embeddings.md))
#' **Assumes:** `16`, `17`.
#' **Reading order:** step 30 of 74, about 135 minutes.
#'
#' **Next:** [Module 51 Mixtures, the EM algorithm, and information](51_mixtures_and_information.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 17 drew 300 genes as one picture, and we saw groups
#' with our eyes. It also showed that 40 random labels can be made to separate, if
#' we choose the genes with the labels.
#'
#' **[Clustering](../../../docs/terms/clustering.md)** lets the computer form the groups. Give it a table and it
#' returns a group number for every sample, gene or cell. New cell types and
#' disease subtypes are proposed this way. But the computer *always* returns
#' groups, also when there are none. So the question of this module is not only
#' how clustering works, but when to believe it.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | what "similar" means: four [distances](../../../docs/terms/distance.md), eqs. (18.1)-(18.6) | `stats::dist` |
#' | why thousands of noisy genes hide the neighbours, eq. (18.7) | |
#' | hierarchical clustering, built by hand, eqs. (18.8)-(18.9) | `stats::hclust` |
#' | [k-means](../../../docs/terms/k-means-and-silhouette.md), built by hand, eq. (18.10) | a function with a `repeat` loop |
#' | how many clusters: silhouette and stability, eq. (18.11) | |
#' | clustering on a graph, as in single-cell work, eq. (18.13) | |
#' | pictures that distort | |
#' | testing after clustering, and why the p-values lie | |
#'

#' ## 0. Setup
#'

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
decompose <- course$library("decompose")
cluster <- course$library("cluster")

course$setup("18_distances_and_clustering")
set.seed(18)

#' ## 1. What does "similar" mean?
#'
#' A clustering puts similar things together. So we must first say what similar
#' means, and there is more than one answer. Take three genes measured at 10 time
#' points. A and B rise and fall together, but B is much more active. A and C are
#' equally active, but move in opposite ways. Which gene is most like A?
#'
#' For two profiles $\mathbf x$ and $\mathbf y$ with $p$ values each (eqs.
#' (18.1)-(18.2)):
#'
#' $$d_{\text{Euclid}} = \sqrt{\sum_k (x_k - y_k)^2}, \qquad d_{\text{corr}} = 1 - r_{\mathbf x\mathbf y}$$
#'
#' where $r_{\mathbf x\mathbf y}$ is their [correlation](../../../docs/terms/correlation.md). The Euclidean distance is
#' the ordinary distance of a ruler. The correlation distance looks only at the
#' shape: 0 for the same shape, 1 for unrelated and 2 for opposite shapes.
#'

#+ three_genes
hours <- 0:9
gene_a <- 5 + sin(hours / 1.5)
gene_b <- gene_a + 6
gene_c <- 5 - sin(hours / 1.5)

course$show_plot("three_genes", function() {
  graphics::par(mar = c(5, 4, 4, 15))
  graphics::matplot(hours, cbind(gene_a, gene_b, gene_c), type = "o", pch = 19, lty = 1, lwd = 2, col = plots$PALETTE[c("blue", "orange", "red")],
                    xlab = "hour", ylab = "log expression", main = "Which gene is most like A?")
  graphics::legend("right", inset = c(-0.56, 0), xpd = TRUE, bty = "n", cex = 0.85, lwd = 2, pch = 19, col = plots$PALETTE[c("blue", "orange", "red")],
                   legend = c("A", "B: same shape, higher", "C: same level, opposite shape"))
}, width = 10, height = 4)

euclidean_distance <- function(x, y) sqrt(sum((x - y)^2))
correlation_distance <- function(x, y) 1 - stats::cor(x, y)

course$show_table(data.frame(Euclidean = c(euclidean_distance(gene_a, gene_b), euclidean_distance(gene_a, gene_c)),
                             correlation_distance = c(correlation_distance(gene_a, gene_b), correlation_distance(gene_a, gene_c)),
                             row.names = c("A to B", "A to C")), digits = 2)

#' **What you see.** The two distances disagree completely. By the ruler, C is
#' closer to A. By shape, B is identical to A and C is as far away as possible.
#' Neither is wrong. For "which genes are switched on together?" use the shape. For
#' "which samples have the same levels?" use the ruler.
#'
#' The two are related. Give every gene mean 0 and SD 1 first (call the results
#' $\mathbf z_x$ and $\mathbf z_y$). Then (eq. (18.6))
#'
#' $$d^2_{\text{Euclid}}(\mathbf z_x, \mathbf z_y) = 2(p-1)(1 - r_{\mathbf x\mathbf y})$$
#'
#' so on standardised genes both distances give the same ranking.
#'

#+ identity
standardise <- function(x) (x - mean(x)) / stats::sd(x)

cat(sprintf("left side:  %.4f\n", sum((standardise(gene_a) - standardise(gene_c))^2)))
cat(sprintf("right side: %.4f\n", 2 * (10 - 1) * correlation_distance(gene_a, gene_c)))

#' ### Example 1: Distances between two communities of bacteria
#'
#' **Goal.** Two gut samples hold four species, with the counts (10, 0, 5, 5) and
#' (8, 2, 5, 0). How different are they? Two distances are common for such counts
#' (eqs. (18.3)-(18.4)):
#'
#' $$d_{\text{Jaccard}} = 1 - \frac{\text{species in both}}{\text{species in either}}, \qquad d_{\text{BC}} = \frac{\sum_k|x_k - y_k|}{\sum_k(x_k + y_k)}$$
#'
#' The first only asks who is there. The second, **Bray-Curtis**, asks how many.
#'

#+ example_1
sample_1 <- c(10, 0, 5, 5)
sample_2 <- c(8, 2, 5, 0)
in_both <- sum(sample_1 > 0 & sample_2 > 0)
in_either <- sum(sample_1 > 0 | sample_2 > 0)
cat(sprintf("Jaccard:     1 - %d/%d = %.3f\n", in_both, in_either, 1 - in_both / in_either))
cat(sprintf("Bray-Curtis: %d/%d = %.3f\n", as.integer(sum(abs(sample_1 - sample_2))), as.integer(sum(sample_1 + sample_2)),
            sum(abs(sample_1 - sample_2)) / sum(sample_1 + sample_2)))

#' **What you see.** 0.5 and 0.257.
#'
#' **Why.** Two of the four species are in only one of the samples, which Jaccard counts as
#' half. Bray-Curtis sees that these species are rare, and calls the samples more
#' alike. Module 26 uses it for the microbiome.
#'

#' ## 2. In thousands of dimensions everybody is far away
#'
#' Distances behave strangely when there are many columns. For one point
#' $\mathbf x$ compare its nearest and its farthest neighbour (eq. (18.7)):
#'
#' $$\frac{\text{farthest} - \text{nearest}}{\text{nearest}} \to 0 \quad\text{as the number of columns } p \text{ grows}$$
#'
#' Beyer et al. (1999) showed this under broad conditions, not only for
#' independent columns. They add that it does not happen for every kind of data. It
#' happens when most columns are noise. That is a good description of many
#' omics tables.
#'
#' We look at it twice. First with pure noise. Then with 200 cells from two real
#' cell types, which differ in 10 genes. We add more and more noise genes and ask how
#' often the nearest neighbour of a cell is of the same type.
#'

#+ many_dimensions
# Share of cells whose nearest neighbour has the same type.
nearest_neighbour_is_same_type <- function(X, cell_type) {
  D <- as.matrix(stats::dist(X))
  diag(D) <- Inf                                     # a cell is not its own neighbour
  mean(cell_type[max.col(-D)] == cell_type)          # the column with the smallest distance
}

n_columns <- c(2, 5, 10, 50, 200, 1000, 3000)
gap <- sapply(n_columns, function(p) {
  cloud <- matrix(stats::rnorm(500 * p), 500)
  distances <- sqrt(colSums((t(cloud[-1, ]) - cloud[1, ])^2))
  (max(distances) - min(distances)) / min(distances)
})

cell_type <- rep(c(0, 1), each = 100)
n_noise <- c(0, 50, 200, 1000, 5000)
correct <- sapply(n_noise, function(extra) {
  X <- matrix(stats::rnorm(200 * (10 + extra)), 200)
  X[, 1:10] <- X[, 1:10] + 2 * cell_type
  c(all_genes = nearest_neighbour_is_same_type(X, cell_type),
    components = nearest_neighbour_is_same_type(decompose$pca(X)$scores[, 1:5], cell_type))
})

course$show_plot("many_dimensions", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(n_columns, gap, type = "o", pch = 19, log = "xy", col = plots$PALETTE[["blue"]], xlab = "number of columns",
                 ylab = "(farthest - nearest) / nearest", main = "Pure noise: all points become equally far")
  graphics::matplot(1:5, t(correct), type = "o", pch = 19, lty = 1, col = plots$PALETTE[c("red", "blue")], ylim = c(0.45, 1), xaxt = "n",
                    xlab = "noise genes added to the 10 useful ones", ylab = "nearest neighbour is the same type",
                    main = "Noise genes hide the neighbours, PCA finds them")
  graphics::axis(1, at = 1:5, labels = n_noise)
  graphics::abline(h = 0.5, lty = 2)
  graphics::legend("left", bty = "n", cex = 0.8, lty = c(1, 1, 2), pch = c(19, 19, NA), col = c(plots$PALETTE[c("red", "blue")], "black"),
                   legend = c("distance in all genes", "distance in the first 5 components", "guessing"))
}, width = 12, height = 4.2)
cat("nearest neighbour right, all genes:   ", round(correct[1, ], 2), "\n")
cat("nearest neighbour right, 5 components:", round(correct[2, ], 2), "\n")

#' **What you see.** Left: with 2 columns the farthest point is many times farther
#' than the nearest, with 3,000 they are almost equally far. Right: with only the
#' 10 useful genes almost every neighbour is right. With 5,000 noise genes added,
#' about one neighbour in three is wrong, and pure guessing would get one in two
#' wrong. The first five components of a [PCA](../../../docs/terms/principal-component-analysis.md) keep the useful differences and drop most of
#' the noise, so far more of the neighbours stay right.
#'
#' This is why single-cell pipelines compute a PCA first and look for neighbours
#' there. Ronan et al. (2016) name the high dimension of biological data as the
#' first of three common pitfalls of clustering. We will meet the other two:
#' trying only one method, and not checking whether the result means anything.
#'

#' ## 3. Hierarchical clustering: join the closest, again and again
#'
#' The simplest method needs no number of clusters. Start with every point as its
#' own cluster. Join the two closest clusters. Repeat until one is left. The
#' order of joining gives a tree, the **dendrogram**.
#'
#' One decision is needed: how far apart are two *clusters*? The rule is called
#' the **linkage**.
#'
#' | Linkage | Distance between two clusters |
#' |---|---|
#' | single | their two closest members |
#' | complete | their two farthest members |
#' | average | the average over all pairs |
#' | Ward | how much the scatter inside clusters grows if we join them, eq. (18.9) |
#'
#' $$\Delta_{ij} = \frac{n_i n_j}{n_i + n_j}\,\|\bar{\mathbf x}_i - \bar{\mathbf x}_j\|^2$$
#'
#' For Ward, $n_i$ and $n_j$ are the sizes of the two clusters and
#' $\bar{\mathbf x}_i$, $\bar{\mathbf x}_j$ their centres. (All these rules can be
#' written as one update formula, eq. (18.8), which is how software computes
#' them.) We build single and complete linkage by hand for five patients.
#'

#+ by_hand_tree
patients <- rbind(P1 = c(1.0, 1.0), P2 = c(1.5, 1.2), P3 = c(4.0, 3.0), P4 = c(4.2, 3.9), P5 = c(2.6, 1.9))

# Hierarchical clustering by hand. rule: min (single) or max (complete).
join_step_by_step <- function(X, rule) {
  D <- as.matrix(stats::dist(X))
  clusters <- as.list(rownames(X))
  heights <- c()
  while (length(clusters) > 1) {
    pairs <- utils::combn(length(clusters), 2)
    gaps <- apply(pairs, 2, function(pair) rule(D[clusters[[pair[1]]], clusters[[pair[2]]]]))
    closest <- pairs[, which.min(gaps)]               # the closest pair of clusters
    cat(sprintf("  join %s and %s at distance %.2f\n", paste(clusters[[closest[1]]], collapse = "+"),
                paste(clusters[[closest[2]]], collapse = "+"), min(gaps)))
    heights <- c(heights, min(gaps))
    clusters <- c(clusters[-closest], list(unlist(clusters[closest])))
  }
  heights
}

rules <- list(single = min, complete = max)
trees <- lapply(names(rules), function(method) stats::hclust(stats::dist(patients), method = method))
names(trees) <- names(rules)
for (method in names(rules)) {
  cat(method, "linkage:\n")
  cat("  same heights as stats::hclust:", isTRUE(all.equal(join_step_by_step(patients, rules[[method]]), trees[[method]]$height)), "\n")
}
course$show_plot("by_hand_tree", function() {
  graphics::par(mfrow = c(1, 3))
  graphics::plot(patients, pch = 19, col = plots$PALETTE[["blue"]], xlim = c(0.8, 4.6), ylim = c(0.8, 4.2), xlab = "gene 1", ylab = "gene 2",
                 main = "Five patients")
  graphics::text(patients, labels = rownames(patients), pos = 4)
  for (method in names(trees)) {
    graphics::plot(trees[[method]], hang = -1, xlab = "", sub = "", ylab = "distance at which they join", main = paste(method, "linkage"))
  }
}, width = 13, height = 4)

#' **What you see.** Read a dendrogram from the bottom. P1 and P2 join first,
#' because they are closest. The height of a bar is the distance at which two
#' clusters join. A long vertical line means a cluster that stays alone for a long
#' time. Left and right have no meaning: branches can be turned around.
#'
#' Cutting the tree at some height gives clusters. Eisen et al. (1998) used such
#' trees on yeast expression data, next to a coloured heatmap, and found that genes with known
#' similar functions ended up together. The figure is still common.
#'
#' ### The linkage decides what a cluster looks like
#'
#' We give the same three rules two shapes: two long stripes, and two round clouds
#' that touch. We cut each tree into two clusters.
#'

#+ linkage_shapes
# Share of points in the right one of two clusters, whatever the cluster numbers.
share_correct <- function(truth, labels) max(mean(truth == labels), mean(truth != labels))

stripes <- cbind(rep(seq(0, 10, length.out = 60), 2), rep(c(0, 1.5), each = 60)) + matrix(stats::rnorm(240, 0, 0.15), 120)
clouds <- cbind(rep(c(0, 4), each = 60) + stats::rnorm(120), stats::rnorm(120))
truth <- rep(1:2, each = 60)

course$show_plot("linkage_shapes", function() {
  graphics::par(mfrow = c(2, 3))
  shapes <- list(stripes = stripes, clouds = clouds)
  for (shape in names(shapes)) for (method in c("single", "complete", "ward.D2")) {
    labels <- stats::cutree(stats::hclust(stats::dist(shapes[[shape]]), method = method), k = 2)
    graphics::plot(shapes[[shape]], pch = 19, cex = 0.8, col = plots$PALETTE[c("blue", "orange")][labels], xlab = "", ylab = "",
                   main = sprintf("%s, %s: %.0f%% right", shape, method, 100 * share_correct(truth, labels)))
  }
}, width = 12, height = 6.5)

#' **What you see.** No rule wins twice. Single linkage follows the long stripes
#' perfectly, but on the touching clouds it finds one giant cluster and a stray
#' point or two. Ward likes round clusters of similar size: good on the clouds, and wrong
#' on the stripes, which it cuts across.
#'
#' So the method brings its own idea of what a cluster is. This is the second
#' pitfall of Ronan et al. (2016): using one method and not asking what another one
#' would say.
#'
#' `stats::cutree(tree, k = 2)` cuts the tree into two clusters. In R, Ward's rule
#' for ordinary distances is called `"ward.D2"`.
#'

#' ## 4. k-means: move the centres
#'
#' If we know that we want $K$ clusters, there is a faster way. Look for $K$
#' centres so that every point is close to its own centre (eq. (18.10)):
#'
#' $$\min_{C_1,\dots,C_K}\ \sum_{k=1}^K\sum_{i\in C_k}\|\mathbf x_i - \boldsymbol\mu_k\|^2$$
#'
#' where $C_k$ is cluster $k$ and $\boldsymbol\mu_k$ its centre, the mean of its
#' points. **k-means** repeats two steps until nothing changes:
#'
#' 1. give every point to its nearest centre;
#' 2. move every centre to the mean of its points.
#'
#' Each step can only make the sum smaller. But the end point depends on the
#' start, so we start many times and keep the best.
#'

#+ k_means
# Saved in the course library as biostat/cluster.R
# k-means from given starting centres (one per row). Returns a list: labels,
# centres and total, the sum of squared distances to the own centre.
k_means_once <- function(X, centres) {
  labels <- NULL
  repeat {
    squared <- sapply(seq_len(nrow(centres)), function(k) colSums((t(X) - centres[k, ])^2))     # points x centres
    new_labels <- max.col(-squared, ties.method = "first")
    if (identical(new_labels, labels)) {
      return(list(labels = labels, centres = centres, total = sum(squared[cbind(seq_len(nrow(X)), labels)])))
    }
    labels <- new_labels
    for (k in unique(labels)) centres[k, ] <- colMeans(X[labels == k, , drop = FALSE])
  }
}

# k-means from many random starts; returns the best result (eq. (18.10)).
k_means <- function(X, K, n_starts = 25) {
  runs <- lapply(seq_len(n_starts), function(start) k_means_once(X, X[sample(nrow(X), K), , drop = FALSE]))
  runs[[which.min(sapply(runs, function(run) run$total))]]
}

#+ k_means_steps
corners <- rbind(c(0, 0), c(4, 0), c(0, 4), c(4, 4))
four_groups <- corners[rep(1:4, each = 30), ] + matrix(stats::rnorm(240, 0, 0.6), 120)
four_colours <- plots$PALETTE[c("blue", "orange", "green", "red")]

runs <- lapply(1:50, function(start) cluster$k_means_once(four_groups, four_groups[sample(120, 4), ]))
totals <- sapply(runs, function(run) run$total)
worst <- runs[[which.max(totals)]]

course$show_plot("k_means_steps", function() {
  graphics::par(mfrow = c(1, 4))
  draw <- function(labels, centres, title) {
    graphics::plot(four_groups, pch = 19, cex = 0.8, col = four_colours[labels], xlab = "", ylab = "", main = title)
    graphics::points(centres, pch = 23, cex = 2.4, lwd = 2, bg = four_colours)
  }
  choose <- function(centres) max.col(-sapply(1:4, function(k) colSums((t(four_groups) - centres[k, ])^2)))
  centres <- rbind(c(0.5, 1.5), c(2.5, 0.5), c(1.5, 3.0), c(3.0, 2.5))      # a start near the middle
  draw(choose(centres), centres, "round 1: points choose a centre")
  moved <- t(sapply(1:4, function(k) colMeans(four_groups[choose(centres) == k, ])))
  draw(choose(moved), moved, "round 2: the centres have moved")
  end <- cluster$k_means_once(four_groups, moved)
  draw(end$labels, end$centres, "the end: nothing changes")
  draw(worst$labels, worst$centres, "the worst of 50 random starts")
}, width = 15, height = 4)
cat(sprintf("sum of squares: best start %.1f, worst start %.1f\n", min(totals), max(totals)))
cat("starts that ended at the best result:", sum(abs(totals - min(totals)) < 1e-6), "of 50\n")

#' **What you see.** The crosses are the centres. In each round the points take
#' the colour of the nearest cross, and then the crosses move. At the end each
#' cross sits in one group. The last panel shows a start that went wrong: one
#' centre has to serve two groups, while another group is split between two. The
#' method stopped there, because no small step improves it. The sum of squares
#' gives it away, so always use many starts.
#'

#' ## 5. How many clusters, and are they real?
#'
#' k-means does whatever $K$ we ask for. Two checks help to choose.
#'
#' **The silhouette** asks for each point whether it sits well (eq. (18.11)):
#'
#' $$s(i) = \frac{b(i) - a(i)}{\max\{a(i), b(i)\}}$$
#'
#' where $a(i)$ is the mean distance of point $i$ to the others in its own
#' cluster, and $b(i)$ the mean distance to the nearest other cluster. Near 1: at
#' home. Near 0: on the border. Below 0: probably in the wrong cluster. We average
#' over all points.
#'
#' **Stability** asks whether we would get the same clusters again. Take two random
#' subsets with 80% of the points and cluster each. Look at pairs of points that
#' are together in one of the results. In what share are they together in both?
#'

#+ silhouette
# Saved in the course library as biostat/cluster.R
# The silhouette of every point (eq. (18.11)).
silhouette <- function(X, labels) {
  D <- as.matrix(stats::dist(X))
  sapply(seq_len(nrow(X)), function(i) {
    own <- labels == labels[i]
    if (sum(own) == 1) return(0)                      # alone in its cluster: 0 by convention
    a <- sum(D[i, own]) / (sum(own) - 1)              # the distance to itself is 0
    b <- min(tapply(D[i, !own], labels[!own], mean))
    (b - a) / max(a, b)
  })
}

# How often pairs that are clustered together stay together in another subset.
stability <- function(X, K, n_repeats = 20, share = 0.8) {
  mean(replicate(n_repeats, {
    subsets <- lapply(1:2, function(s) sort(sample(nrow(X), floor(share * nrow(X)))))
    both <- intersect(subsets[[1]], subsets[[2]])
    together <- lapply(subsets, function(subset) {
      labels <- k_means(X[subset, , drop = FALSE], K, n_starts = 10)$labels[match(both, subset)]
      same <- outer(labels, labels, "==")
      same[upper.tri(same)]                           # every pair once
    })
    sum(together[[1]] & together[[2]]) / sum(together[[1]] | together[[2]])
  }))
}

#+ how_many
no_groups <- matrix(stats::rnorm(240), 120)
n_clusters <- 2:7
tables <- list("four real groups" = four_groups, "no groups" = no_groups)
mean_silhouette <- sapply(tables, function(X) sapply(n_clusters, function(K) mean(cluster$silhouette(X, cluster$k_means(X, K)$labels))))
stable <- sapply(tables, function(X) sapply(n_clusters, function(K) cluster$stability(X, K)))

course$show_plot("how_many", function() {
  graphics::par(mfrow = c(1, 3))
  graphics::plot(no_groups, pch = 19, cex = 0.8, col = four_colours[cluster$k_means(no_groups, 4)$labels], xlab = "", ylab = "",
                 main = "No groups at all, and k-means finds four")
  measures <- list("mean silhouette" = mean_silhouette, stability = stable)
  for (title in names(measures)) {
    graphics::matplot(n_clusters, measures[[title]], type = "o", pch = 19, lty = 1, lwd = 2, col = plots$PALETTE[c("blue", "red")], ylim = c(0, 1.05),
                      xlab = "number of clusters K", ylab = title, main = title)
    graphics::legend("bottomright", bty = "n", pch = 19, lwd = 2, col = plots$PALETTE[c("blue", "red")], legend = names(tables))
  }
}, width = 14, height = 4.4)

#' **What you see.** The left panel is the most important one. There is one
#' round cloud, and k-means cuts it into four tidy pieces. Nothing in the output says
#' that they mean nothing.
#'
#' The two checks do say it. With four real groups both measures are highest at
#' $K = 4$, and the stability is close to 1. Without groups the silhouette is low
#' for every $K$, and the stability never comes close to 1.
#'
#' Neither check is proof. They tell you when to doubt. Kiselev et al. (2019)
#' discuss why this is hard for real single cells: there is the computing problem, and
#' there is the question of what a cluster means in biology.
#'

#' ### Example 2: One silhouette by hand
#'
#' **Goal.** Five points on a line: 1, 2 and 3 in cluster one, 7 and 8 in cluster
#' two. Find the silhouette of the point at 3.
#'

#+ example_2
line <- matrix(c(1, 2, 3, 7, 8))
labels <- c(1, 1, 1, 2, 2)
a <- mean(c(3 - 1, 3 - 2))
b <- mean(c(7 - 3, 8 - 3))
cat(sprintf("a = %.1f, b = %.1f, silhouette = %.3f\n", a, b, (b - a) / max(a, b)))
cat("all five, by the function:", round(cluster$silhouette(line, labels), 3), "\n")

#' **What you see.** $a = 1.5$, $b = 4.5$, silhouette 0.667.
#'
#' **Why.** Its own cluster is three times closer than the other one. The point at
#' 2, in the middle of its cluster, does better.
#'

#' ## 6. Clustering on a graph
#'
#' Single-cell tools mostly use a third idea. Join every cell to its nearest
#' neighbours by a line. The result is a **graph**. Groups of cells are then parts
#' of the graph with many lines inside and few lines going out.
#'
#' How do we measure "many"? Compare with chance. The **modularity** does that
#' (eq. (18.13)):
#'
#' $$Q = \frac{1}{2m}\sum_{i,j}\Big(A_{ij} - \gamma\,\frac{k_i k_j}{2m}\Big)\,\delta(c_i, c_j)$$
#'
#' | Symbol | Meaning |
#' |---|---|
#' | $A_{ij}$ | 1 if cells $i$ and $j$ are joined, otherwise 0 |
#' | $k_i$ | number of lines at cell $i$ |
#' | $m$ | number of all lines |
#' | $k_i k_j/2m$ | lines we expect between $i$ and $j$ if lines were drawn at random |
#' | $\delta(c_i, c_j)$ | 1 if both cells are in the same cluster, otherwise 0 |
#' | $\gamma$ (gamma) | the **resolution**: how strict the comparison is, usually 1 |
#'

#+ graph_functions
# Saved in the course library as biostat/cluster.R
# Joins every row of X to its nearest neighbours. Returns a matrix of 0 and 1.
neighbour_graph <- function(X, n_neighbours) {
  D <- as.matrix(stats::dist(X))
  diag(D) <- Inf
  A <- matrix(0, nrow(X), nrow(X))
  for (i in seq_len(nrow(X))) A[i, order(D[i, ])[seq_len(n_neighbours)]] <- 1
  pmax(A, t(A))                                       # a line has no direction
}

# How many more lines lie inside clusters than expected by chance (eq. (18.13)).
modularity <- function(A, labels, resolution = 1) {
  k <- rowSums(A)
  two_m <- sum(k)
  sum((A - resolution * outer(k, k) / two_m) * outer(labels, labels, "==")) / two_m
}

#' ### Example 3: Two triangles
#'
#' **Goal.** Six cells form two triangles, joined by one line. Compute the
#' modularity for three ways to group them.
#'

#+ example_3
triangles <- matrix(0, 6, 6)
lines_between <- rbind(c(1, 2), c(1, 3), c(2, 3), c(4, 5), c(4, 6), c(5, 6), c(3, 4))
triangles[lines_between] <- 1
triangles <- triangles + t(triangles)
groupings <- list("the two triangles" = c(1, 1, 1, 2, 2, 2), "all in one cluster" = rep(1, 6), mixed = c(1, 2, 1, 2, 1, 2))
for (name in names(groupings)) cat(sprintf("%-20s Q = %.3f\n", name, cluster$modularity(triangles, groupings[[name]])))

#' **What you see.** The two triangles win with 0.357. One big cluster gives 0.
#'
#' **Why.** There are 7 lines, and 6 of them, 86%, lie inside the triangles. By
#' chance we would expect 50%, because each triangle has half of all line ends.
#' The difference is 0.357. With everything in one cluster both shares are 100%.
#'
#' ### The resolution chooses the number of clusters
#'
#' Now 160 cells of four types. The types come in two pairs, like two kinds of
#' T cell and two kinds of B cell. Is the right answer 2 or 4? We cut a tree into 1
#' to 12 clusters and let the modularity choose the best cut, for several
#' resolutions.
#'

#+ graph_resolution
type_centres <- rbind(c(0, 0), c(2.4, 0), c(9, 0), c(11.4, 0))
cells <- type_centres[rep(1:4, each = 40), ] + matrix(stats::rnorm(320, 0, 0.6), 160)
graph <- cluster$neighbour_graph(cells, 15)
tree <- stats::hclust(stats::dist(cells), method = "ward.D2")

# The number of clusters (1 to 12) with the highest modularity.
best_cut <- function(resolution) {
  which.max(sapply(1:12, function(K) cluster$modularity(graph, stats::cutree(tree, k = K), resolution)))
}

resolutions <- seq(0.1, 3, 0.1)
chosen <- sapply(resolutions, best_cut)
course$show_plot("graph_resolution", function() {
  graphics::layout(matrix(1:3, nrow = 1), widths = c(1.2, 1.2, 1))
  for (resolution in c(0.1, 1)) {
    K <- best_cut(resolution)
    graphics::plot(cells, type = "n", xlab = "", ylab = "", main = sprintf("resolution %.1f: %d clusters", resolution, K))
    joined <- which(graph == 1 & upper.tri(graph), arr.ind = TRUE)
    graphics::segments(cells[joined[, 1], 1], cells[joined[, 1], 2], cells[joined[, 2], 1], cells[joined[, 2], 2],
                       col = plots$PALETTE[["light"]], lwd = 0.5)
    graphics::points(cells, pch = 19, cex = 0.9, col = plots$PALETTE[c("blue", "orange", "green", "red")][stats::cutree(tree, k = K)])
  }
  graphics::plot(resolutions, chosen, type = "s", lwd = 2, col = plots$PALETTE[["blue"]], xlab = "resolution", ylab = "clusters chosen",
                 main = "The setting decides")
}, width = 15, height = 4.2)

#' **What you see.** The grey lines are the graph. With a low resolution the method
#' reports two clusters, the pairs. With the usual resolution it reports the four
#' types. With a high one it starts to split types that are one group. The data did
#' not change. **"We found 14 cell types" is partly a statement about the
#' resolution**, so report it, and show what happens around it.
#'
#' Real tools do not cut a tree. They move single cells between clusters as long as
#' the modularity rises. The two best known are Louvain and Leiden. Traag et al.
#' (2019) showed that Louvain can return clusters whose cells are not even
#' connected to each other, and proposed Leiden, which guarantees that they are.
#'

#' ## 7. A picture in two dimensions must distort
#'
#' Clusters are usually shown in a t-SNE or UMAP plot, an **[embedding](../../../docs/terms/embedding.md)**. These
#' methods try to keep neighbours together (eq. (18.14); Module 52 draws them). It is
#' tempting to read distances from such a plot: "cluster 3 is close to cluster 5, so
#' they are related". Here is why that is unsafe for *any* flat picture.
#'
#' Ten cell types. Each has one marker gene of its own, which is higher by 6. So every
#' type is exactly as far from every other type. Can a flat picture show that?
#'

#+ flat_picture
ten_types <- rep(1:10, each = 30)
marker_table <- matrix(stats::rnorm(3000), 300) + 6 * diag(10)[ten_types, ]
flat <- decompose$pca(marker_table)$scores[, 1:2]

centre_distances <- function(X) as.vector(stats::dist(rowsum(X, ten_types) / 30))

true_distances <- centre_distances(marker_table)
flat_distances <- centre_distances(flat)
course$show_plot("flat_picture", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(flat, pch = 19, cex = 0.6, col = grDevices::hcl.colors(10, "Dark 3")[ten_types], xlab = "PC1", ylab = "PC2",
                 main = "Ten types, all equally far apart")
  bins <- seq(0, 11, length.out = 34)
  graphics::hist(true_distances, breaks = bins, border = "white", col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.7),
                 xlab = "distance between the centres of two types", ylab = "pairs of types", main = "The picture invents near and far")
  graphics::hist(flat_distances, breaks = bins, border = "white", col = grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.7), add = TRUE)
  graphics::legend("topleft", bty = "n", cex = 0.8, pch = 15, col = plots$PALETTE[c("blue", "orange")],
                   legend = c("in all 10 genes", "in the flat picture"))
}, width = 12, height = 4.6)
cat(sprintf("distances between types, in all genes: %.1f to %.1f;  in the picture: %.1f to %.1f\n",
            min(true_distances), max(true_distances), min(flat_distances), max(flat_distances)))

#' **What you see.** In all genes the 45 pairs of types have nearly the same
#' distance. In the picture some types lie on top of each other and others are far
#' apart. A flat page has room for three points with equal distances, not for
#' ten. We used PCA here, because it is simple, but the lack of room is the same for every
#' method.
#'
#' Chari and Pachter (2023) studied this for single-cell data. They conclude that
#' going from hundreds or thousands of dimensions down to 2 inevitably causes
#' strong distortion, and that such plots can be counter-productive for exploring
#' data. So use the plot to *show* clusters. Compute them, and measure distances
#' between them, in the components of a PCA.
#'

#' ## 8. Testing after clustering
#'
#' A standard analysis goes like this. Cluster the cells. Then test every gene
#' between cluster 1 and cluster 2, and report the "marker genes" with their
#' [p-values](../../../docs/terms/p-value.md).
#'
#' We do this with 300 cells and 50 genes of pure noise: one cell type, no
#' markers. p-values should be spread evenly between 0 and 1, with 5% below 0.05
#' (Module 06). We also try two repairs that sound sensible:
#'
#' - **other cells:** cluster one half of the cells. Give each cell of the other half
#'   to the nearest centre. Test only in the other half.
#' - **other genes:** cluster with 50 genes, and test 50 genes that were not used.
#'

#+ testing_after_clustering
test_every_gene <- function(X, labels) {
  apply(X, 2, function(gene) stats::t.test(gene[labels == 1], gene[labels == 2], var.equal = TRUE)$p.value)
}

p_values <- replicate(30, {
  noise <- matrix(stats::rnorm(300 * 100), 300)
  used <- noise[, 1:50]
  unused <- noise[, 51:100]
  labels <- cluster$k_means(used, 2, n_starts = 5)$labels
  centres <- cluster$k_means(used[1:150, ], 2, n_starts = 5)$centres
  other_half <- used[151:300, ]
  nearest <- max.col(-sapply(1:2, function(k) colSums((t(other_half) - centres[k, ])^2)))
  cbind("same cells, same genes" = test_every_gene(used, labels),
        "other cells, same genes" = test_every_gene(other_half, nearest),
        "same cells, other genes" = test_every_gene(unused, labels))
})                                                    # genes x 3 tests x repeats

course$show_plot("testing_after_clustering", function() {
  graphics::par(mfrow = c(1, 3))
  for (test in 1:3) {
    values <- as.vector(p_values[, test, ])
    graphics::hist(values, breaks = 20, freq = FALSE, border = "white", col = plots$PALETTE[[c("red", "red", "blue")[test]]], ylim = c(0, 11),
                   xlab = "p-value", main = sprintf("%s: %.0f%% below 0.05", dimnames(p_values)[[2]][test], 100 * mean(values < 0.05)))
    graphics::abline(h = 1, lty = 2)
  }
}, width = 14, height = 4)

#' **What you see.**
#'
#' - **Same cells, same genes:** far more than 5% of the genes look like markers.
#'   There is nothing there. The clustering cut the cloud where the genes differ, and
#'   the test then "discovered" that they differ.
#' - **Other cells, same genes:** still several times too many. This surprises many
#'   people. But the new cells were sorted into clusters *by their values in these
#'   genes*, so the values differ between the clusters again.
#' - **Same cells, other genes:** the p-values are flat, as they should be.
#'
#' Zhang et al. (2019) describe the first problem: clustering forces a separation, and
#' using the same data again gives p-values that are too low. Gao et al. (2024)
#' show the second one, that a separate data set does not solve it, and give a test
#' that corrects for the clustering.
#'
#' What to do in practice? Use marker p-values only to *rank* genes. For real claims
#' rely on something that did not form the clusters: genes left out of the
#' clustering (they must not simply copy the used ones), proteins, a known label,
#' or the comparison of donors within one cell type (Module 21).
#'

#' ## 9. Before you name a cluster
#'
#' | Ask | Tool |
#' |---|---|
#' | Does my distance fit the question? | shape: correlation; level: Euclidean; counts of species: Bray-Curtis |
#' | Did I remove the noise first? | a few principal components |
#' | Does another method agree? | another linkage, k-means, a graph |
#' | Would I get it again? | stability in subsets, a second data set |
#' | What if I change $K$ or the resolution? | show a range |
#' | What evidence did *not* go into the clustering? | other genes, proteins, known labels |
#'
#' ## What to take away
#'
#' 1. Choose the distance for the question. Euclidean is about levels,
#'    correlation is about shape.
#' 2. Thousands of noisy columns hide the neighbours. Use a few components.
#' 3. Hierarchical clustering joins the closest clusters. The linkage decides what
#'    shape a cluster can have.
#' 4. k-means needs $K$ and many starts.
#' 5. Clustering always returns clusters. The silhouette and the stability tell
#'    you when to doubt.
#' 6. In graph clustering the resolution sets the number of clusters.
#' 7. Do not read distances from a flat picture.
#' 8. p-values from genes that made the clusters are too small, also in new cells.
#'
#' ## Sources
#'
#' - Beyer K, Goldstein J, Ramakrishnan R, Shaft U (1999). When is "nearest neighbor" meaningful? *Database Theory - ICDT'99*, 217-235. [doi](https://doi.org/10.1007/3-540-49257-7_15)
#' - Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Computational Biology* 19(8):e1011288. [doi](https://doi.org/10.1371/journal.pcbi.1011288)
#' - Eisen MB, Spellman PT, Brown PO, Botstein D (1998). Cluster analysis and display of genome-wide expression patterns. *PNAS* 95(25):14863-14868. [doi](https://doi.org/10.1073/pnas.95.25.14863)
#' - Gao LL, Bien J, Witten D (2024). Selective inference for hierarchical clustering. *Journal of the American Statistical Association* 119(545):332-342. [doi](https://doi.org/10.1080/01621459.2022.2116331)
#' - Kiselev VY, Andrews TS, Hemberg M (2019). Challenges in unsupervised clustering of single-cell RNA-seq data. *Nature Reviews Genetics* 20:273-282. [doi](https://doi.org/10.1038/s41576-018-0088-9)
#' - Ronan T, Qi Z, Naegle KM (2016). Avoiding common pitfalls when clustering biological data. *Science Signaling* 9(432):re6. [doi](https://doi.org/10.1126/scisignal.aad1932)
#' - Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports* 9:5233. [doi](https://doi.org/10.1038/s41598-019-41695-z)
#' - Zhang JM, Kamath GM, Tse DN (2019). Valid post-clustering differential analysis for single-cell RNA-seq. *Cell Systems* 9(4):383-392. [doi](https://doi.org/10.1016/j.cels.2019.07.012)
#'
#' **Next:** [Module 51 Mixtures, the EM algorithm, and information](51_mixtures_and_information.nb.html).
#'
