#' ---
#' title: "Applied 30 - Networks and several assays at once"
#' output: html_notebook
#' ---
#'

#' # Applied 30: Networks and several assays at once
#'
#' **Curriculum link:** Topic 30, equations (30.1)-(30.6)
#' ([Topic 30](../../../docs/topics/topic-30-networks-and-multivariate-integration.md))
#' **Core modules used:** 10 ([correlation](../../../docs/terms/correlation.md), [partial correlation](../../../docs/terms/precision-matrix-and-partial-correlation.md)), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 18 ([clustering](../../../docs/terms/clustering.md)), 19 (batches), 31 ([lasso](../../../docs/terms/lasso-and-ridge-regression.md), new data).
#'
#' **Reading order:** step 65 of 74, about 90 minutes.
#' **Next:** [Case study C2 A differential expression analysis, end to end](../case_studies/C2_rnaseq_end_to_end.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 29 genes that move together were a problem for our tests. Now we turn the question around: *which* genes move together, and why? The answer may be a pathway. It may also be a batch, or a different mixture of cells.
#'
#' The same idea works across assays. Argelaguet et al. (2018) studied 200 patients with a blood cancer. For each they had mutations, RNA, DNA methylation and the response to drugs. A model with a few hidden **factors** found the main differences between the patients, among them an extra chromosome 12.
#'
#' Such methods *always* return something: a network, some modules, a few factors. So the main question of this module is: would we find the same in other samples, and is it biology?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | co-expression networks, eqs. (30.1)-(30.2) | powers of correlations, shared neighbours |
#' | modules and eigengenes, eq. (30.3) | clustering, first principal component |
#' | direct or indirect links, eq. (30.4) | a lasso for each gene |
#' | would we find it again? | the same genes in new samples |
#' | hidden factors in several assays, eq. (30.6) | an [SVD](../../../docs/terms/eigenvalue-and-singular-value.md) of all assays together |
#' | canonical correlation, eq. (30.5) | how it fools you with few samples |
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
prediction <- course$library("prediction")

course$setup("30_networks_and_multiomics")
set.seed(30)

#' ## 1. A cohort where we know the truth
#'
#' We simulate 60 people with three assays: 300 genes (RNA), 100 proteins and 200 methylation sites. Three hidden things make features move together:
#'
#' - **growth** acts on all three assays,
#' - **inflammation** acts on RNA and protein,
#' - the **processing day** in the lab acts only on RNA. It is not biology.
#'
#' 50 genes, no protein and 120 methylation sites follow nothing.
#'

#+ cohort
people <- 60
plan <- list(RNA = list(features = 300, parts = list(c(1, 100, 1), c(101, 200, 2), c(201, 250, 3))),
             protein = list(features = 100, parts = list(c(1, 50, 1), c(51, 100, 2))),
             methylation = list(features = 200, parts = list(c(1, 80, 1))))
truth <- rep(1:4, c(100, 100, 50, 50))                                                   # the group of each gene; 4: follows nothing

# Hidden values (people x 3) and a table for each assay (eq. (30.6)).
cohort <- function(n) {
  hidden <- matrix(stats::rnorm(3 * n), n)
  assays <- lapply(plan, function(assay) {
    loading <- matrix(0, assay$features, 3)
    for (part in assay$parts) loading[part[1]:part[2], part[3]] <- stats::runif(part[2] - part[1] + 1, 0.6, 1.2)
    hidden %*% t(loading) + matrix(stats::rnorm(n * assay$features), n)
  })
  list(hidden = hidden, assays = assays)
}

study <- cohort(people)
hidden <- study$hidden
assays <- study$assays
print(sapply(assays, dim))

#' ## 2. From correlations to modules
#'
#' A **co-expression network** joins genes whose values go up and down together. The method WGCNA (Langfelder and Horvath 2008) does it in three steps.
#'
#' **Step 1: strength.** Do not cut the correlations at some value. Take a [power](../../../docs/terms/power.md), so that weak ones nearly vanish (Zhang and Horvath 2005, eq. (30.1)):
#'
#' $$a_{ij} = |\operatorname{cor}(x_i, x_j)|^{\beta}$$
#'
#' where $x_i$ are the values of gene $i$ in all samples, and $\beta$ is the power, often 6.
#'
#' **Step 2: shared neighbours.** Two genes belong together if they also have the same friends. This is the **topological overlap** (eq. (30.2)):
#'
#' $$\mathrm{TOM}_{ij} = \frac{\sum_{u \ne i,j} a_{iu}a_{uj} + a_{ij}}{\min(k_i, k_j) + 1 - a_{ij}}, \qquad k_i = \sum_{u \ne i} a_{iu}$$
#'
#' where $u$ runs over all other genes and $k_i$ is the sum of all links of gene $i$.
#'
#' **Step 3: modules.** Cluster the genes with $1 - \mathrm{TOM}$ as distance (Module 18).
#'

#' ### Example 1: Two steps by hand
#'
#' **Goal.** Genes A and B have a correlation of 0.9. Genes A and C have 0.5. What is the strength for $\beta = 6$? Then take three genes that are all linked with a strength of 0.5, and compute the TOM of two of them.
#'

#+ example_1
cat(sprintf("0.9 becomes %.2f, 0.5 becomes %.3f\n", 0.9^6, 0.5^6))
cat(sprintf("TOM = (%.2f + 0.5) / (1 + 1 - 0.5) = %.2f\n", 0.5 * 0.5, (0.5 * 0.5 + 0.5) / (1 + 1 - 0.5)))

#' **What you see.** 0.53 and 0.016. The TOM is 0.5.
#'
#' **Why.** A correlation of 0.5 is not much smaller than 0.9, but after the power it is about 30 times weaker. For the TOM: the genes have one shared neighbour ($0.5 \times 0.5$) and their own link (0.5), and each has links of $0.5 + 0.5 = 1$.
#'

#+ modules
# TOM and module labels 1..count for the columns of a table.
find_modules <- function(table, count, beta = 6) {
  a <- abs(stats::cor(table))^beta
  diag(a) <- 0
  k <- colSums(a)
  tom <- (a %*% a + a) / (outer(k, k, pmin) + 1 - a)
  diag(tom) <- 1
  tree <- stats::hclust(stats::as.dist(1 - tom), "ward.D2")
  list(tom = tom, module = stats::cutree(tree, count))
}

rna <- assays$RNA
network <- find_modules(rna, 4)
module <- network$module
eigengene <- sapply(1:4, function(m) decompose$pca(rna[, module == m], scale = TRUE)$scores[, 1])
link <- abs(stats::cor(eigengene, hidden))
dimnames(link) <- list(sprintf("module %d (%d genes)", 1:4, as.integer(table(module))), c("growth", "inflammation", "processing day"))

course$show_plot("modules", function() {
  graphics::par(mfrow = c(1, 2), mar = c(7, 4.5, 2.5, 1))
  order <- order(module)
  sorted <- pmin(network$tom[order, order], stats::quantile(network$tom, 0.98))
  graphics::image(sorted[, 300:1], col = grDevices::hcl.colors(64, "Inferno", rev = TRUE), axes = FALSE, main = "TOM, genes sorted by module", asp = 1, useRaster = TRUE)
  colours <- plots$PALETTE[c("blue", "red", "orange", "grey")]
  graphics::barplot(link, beside = TRUE, border = NA, col = colours, ylim = c(0, 1), ylab = "|correlation| with the hidden value")
  graphics::legend("bottom", inset = c(0, -0.38), xpd = TRUE, ncol = 2, bty = "n", fill = colours, border = NA, legend = rownames(link))
}, width = 11, height = 4.8)
course$show_table(as.data.frame(link), digits = 2)

#' **What you see.** Dark blocks are genes with many shared neighbours. We summarise each module by its first principal component, the **eigengene** (eq. (30.3)). Three modules follow the three hidden things nearly perfectly. The fourth collects the genes that follow nothing, with some weaker genes mixed in, so its eigengene also shows a link.
#'
#' One of these beautiful modules is the *processing day*. Nothing in the network tells you so. Compare every eigengene with everything you wrote down in the lab.
#'
#' **A note on the power.** WGCNA chooses $\beta$ so that the network looks "scale-free" (few genes with very many links). Broido and Clauset (2019) tested nearly 1000 real networks and found that a strong form of this is rare. So use the rule as a habit, not as a law of nature, and try another power.
#'

#' ## 3. A module may be only a mixture of cells
#'
#' Tissue is a mixture. If some samples contain more immune cells, then *all* genes of immune cells go up together, even if no gene regulates another. Farahbod and Pavlidis (2020) showed for brain and blood that this explains a large part of the co-expression.
#'
#' We mix two cell types. Inside each cell type all 200 genes are independent. Only the part of the immune cells changes from sample to sample.
#'

#+ mixture
genes <- 200
in_immune <- exp(stats::rnorm(genes, 3, 1))                                              # typical level in the two cell types
in_other <- exp(stats::rnorm(genes, 3, 1))
immune <- stats::runif(people, 0.1, 0.6)                                                 # part of immune cells in each sample
bulk <- log(outer(immune, in_immune) + outer(1 - immune, in_other)) + matrix(stats::rnorm(people * genes, 0, 0.15), people)

without <- stats::residuals(stats::lm(bulk ~ immune))
sort <- order(in_immune / in_other)
views <- list("tissue" = bulk, "after removing the part of immune cells" = without)
for (title in names(views)) {
  r <- stats::cor(views[[title]])
  cat(sprintf("%s: average |r| %.2f\n", title, mean(abs(r[upper.tri(r)]))))
}

course$show_plot("mixture", function() {
  graphics::par(mfrow = c(1, 2), mar = c(3, 1, 3, 1))
  for (title in names(views)) {
    graphics::image(stats::cor(views[[title]][, sort])[, genes:1], zlim = c(-1, 1), col = grDevices::hcl.colors(64, "Blue-Red 3"), axes = FALSE, main = title, asp = 1, useRaster = TRUE)
    graphics::mtext("genes, sorted by immune / other", side = 1, line = 1)
  }
}, width = 9.5, height = 4.8)

#' **What you see.** Left: two large "modules" and strong links everywhere. Right: they are gone. The genes were never linked. (Independent values also give an average $|r|$ of about 0.1 with 60 samples.)
#'
#' In real life we must estimate the cell parts first (Module 27), and Farahbod and Pavlidis report mixed results with such a correction. Parsana et al. (2019) remove the first principal components before they build the network, which reduced false links. But this can also remove real biology that acts on many genes. If you can, use single cells of one type.
#'

#' ## 4. Direct or indirect?
#'
#' A regulator controls seven genes. Then these seven are also correlated with each other. A correlation network draws all 28 links, but only 7 are direct. In Module 10 we used the **partial correlation**: what is left between two genes if all others are held fixed? It needs the inverse of the [covariance](../../../docs/terms/covariance.md) matrix, and this does not exist if we have more genes than samples.
#'
#' The way out is a penalty. The **graphical lasso** (Friedman et al. 2008, eq. (30.4)) looks for an inverse matrix $\Theta$ with many zeros:
#'
#' $$\hat\Theta = \arg\max_{\Theta}\ \log\det\Theta - \operatorname{tr}(S\Theta) - \lambda\sum_{i,j}|\Theta_{ij}|$$
#'
#' where $S$ is the covariance matrix of the data and $\lambda$ the strength of the penalty. A zero in $\Theta$ means: no direct link. A simpler relative does nearly the same: predict each gene from all others with a lasso (Module 31), and draw a link if both genes choose each other.
#'

#+ two_networks
hubs <- 8
targets <- 7
total <- hubs * (1 + targets)
hub_of <- rep(seq_len(hubs), each = 1 + targets)
is_hub <- (seq_len(total) - 1) %% (1 + targets) == 0
direct <- outer(hub_of, hub_of, "==") & outer(is_hub, is_hub, xor)
indirect <- outer(hub_of, hub_of, "==") & outer(!is_hub, !is_hub, "&")
pair <- upper.tri(direct)

regulated <- function(n) {
  values <- matrix(stats::rnorm(n * total), n)
  strength <- stats::runif(total, 0.6, 0.9)
  for (g in which(!is_hub)) values[, g] <- strength[g] * values[, (hub_of[g] - 1) * (1 + targets) + 1] + sqrt(1 - strength[g]^2) * values[, g]
  prediction$standardise(values)
}

two_networks <- function(n = 50, penalty = 0.25) {
  x <- regulated(n)
  r <- stats::cor(x)[pair]
  by_correlation <- 2 * stats::pt(-abs(r) * sqrt((n - 2) / (1 - r^2)), n - 2) < 0.05 / sum(pair)
  chosen <- matrix(FALSE, total, total)
  for (g in seq_len(total)) chosen[g, -g] <- prediction$elastic_net(x[, -g], x[, g], penalty, n_rounds = 15) != 0
  by_lasso <- (chosen & t(chosen))[pair]
  t(sapply(list(correlation = by_correlation, lasso = by_lasso), function(net) sapply(list(direct, indirect, !(direct | indirect)), function(kind) sum(net & kind[pair]))))
}

networks <- Reduce(`+`, replicate(10, two_networks(), simplify = FALSE)) / 10
colnames(networks) <- c(sprintf("direct (of %d)", sum(direct[pair])), sprintf("indirect (of %d)", sum(indirect[pair])), "no link at all")
course$show_table(as.data.frame(networks), digits = 1)

#' **What you see.** The table counts the links that were drawn, as an average of 10 datasets with 64 genes and only 50 samples. The correlation network finds nearly all direct links, but it draws even more indirect ones. The lasso keeps about 3 of 4 direct links and removes most of the indirect ones. It is not free: some direct links are lost, and a few links are pure chance.
#'
#' **Do not expect too much.** "Direct" means only: not explained by the *measured* genes. A regulator that you did not measure still makes false links. And real networks are hard: in a test of over 30 methods (Marbach et al. 2012) no method was the best everywhere, and even the combined networks for two bacteria were right for only about half of their links.
#'

#' ### Example 2: A partial correlation from the inverse
#'
#' **Goal.** The inverse covariance of two genes is $\Theta = \begin{pmatrix}2 & -1\\ -1 & 2\end{pmatrix}$. Compute the partial correlation (eq. (10.6)).
#'

#+ example_2
theta <- matrix(c(2, -1, -1, 2), 2)
cat("partial correlation:", -theta[1, 2] / sqrt(theta[1, 1] * theta[2, 2]), "\n")

#' **What you see.** 0.5.
#'
#' **Why.** $-(-1)/\sqrt{2 \cdot 2} = 0.5$. Mind the sign: a negative number in the inverse means a positive link.
#'

#' ## 5. Would we find it again?
#'
#' Two checks. First: how many samples do we need to get the true gene groups back? We measure the agreement with the **adjusted Rand index**: 1 is perfect, 0 is what random groups give.
#'

#+ how_many_samples
# Agreement of two groupings: 1 is perfect, 0 is chance.
adjusted_rand <- function(a, b) {
  pairs <- function(x) sum(choose(x, 2))
  both <- table(a, b)
  expected <- pairs(rowSums(both)) * pairs(colSums(both)) / choose(length(a), 2)
  (pairs(both) - expected) / ((pairs(rowSums(both)) + pairs(colSums(both))) / 2 - expected)
}

sizes <- c(6, 10, 15, 20, 40, 80)
agreement <- sapply(sizes, function(n) replicate(10, adjusted_rand(find_modules(cohort(n)$assays$RNA, 4)$module, truth)))
course$show_plot("how_many_samples", function() {
  graphics::plot(rep(sizes, each = 10), agreement, pch = 19, cex = 0.6, col = plots$PALETTE[["grey"]], ylim = c(-0.05, 1.05), xlab = "samples", ylab = "agreement with the truth")
  graphics::lines(sizes, colMeans(agreement), type = "b", pch = 19, lwd = 2, col = plots$PALETTE[["blue"]])
  graphics::legend("bottomright", bty = "n", pch = 19, lwd = c(NA, 2), col = plots$PALETTE[c("grey", "blue")], legend = c("one dataset", "average"))
}, width = 7, height = 4)
print(round(stats::setNames(colMeans(agreement), sizes), 2))

#' **What you see.** With 6 or 10 samples the modules are mostly luck. With 20 they are half right, with 40 mostly right. Real modules are often weaker than ours, so they need more. Ballouz et al. (2015) looked at 1970 RNA-seq samples and found that more than 20 samples are a minimum, and thousands are needed for very good networks.
#'
#' Second check: take the genes of a module and look at them in **new samples**. Do they still move together? We do it for a real cohort and for pure noise.
#'

#+ preservation
average_r <- function(table) {
  r <- stats::cor(table)
  mean(abs(r[upper.tri(r)]))
}

# Average |r| of the tightest module: in the old samples, in new samples, and of as many random genes in the new samples.
tightest <- function(old, new) {
  labels <- find_modules(old, 4)$module
  best <- which.max(sapply(1:4, function(m) if (sum(labels == m) > 1) average_r(old[, labels == m]) else 0))
  chosen <- which(labels == best)
  c("found here" = average_r(old[, chosen]), "new samples" = average_r(new[, chosen]), "random genes" = average_r(new[, sample(ncol(old), length(chosen))]))
}

noise_table <- function() matrix(stats::rnorm(20 * 300), 20)
again <- rbind("real groups" = rowMeans(replicate(20, tightest(cohort(20)$assays$RNA, cohort(20)$assays$RNA))),
               "pure noise" = rowMeans(replicate(20, tightest(noise_table(), noise_table()))))
course$show_table(as.data.frame(again), digits = 2)

#' **What you see.** Look at the first column. The best module of pure noise looks as tight as a real one! With 300 genes and 20 samples there are always some genes that fit together. In new samples the difference becomes clear: the real module still moves together, the noise module is not better than random genes.
#'
#' This idea is called module **preservation**. Langfelder et al. (2011) give several measures for it. It is the most important test for any network.
#'

#' ## 6. Hidden factors in several assays
#'
#' Now we use all three assays. The model says (eq. (30.6)):
#'
#' $$Y^{(m)} = Z\, W^{(m)\top} + E^{(m)}$$
#'
#' where $Y^{(m)}$ is the table of assay $m$ (people x features), $Z$ holds the hidden factors of each person, the *same* for all assays, $W^{(m)}$ says how strongly each feature follows each factor, and $E^{(m)}$ is noise.
#'
#' We solve it in a simple way: scale each feature, divide each assay by the square root of its number of features (so that a large assay does not win only by size), put the tables side by side, and take the SVD (Module 16). MOFA (Argelaguet et al. 2018) does more: it can handle missing assays, counts and yes/no data.
#'

#+ factors
scaled <- lapply(assays, function(table) prediction$standardise(table) / sqrt(ncol(table)))
factors <- svd(do.call(cbind, scaled), nu = 3, nv = 0)$u
explained <- t(sapply(scaled, function(table) rowSums((t(factors) %*% table)^2) / sum(table^2)))
truth_link <- abs(stats::cor(hidden, factors))
rownames(truth_link) <- c("growth", "inflammation", "processing day")

course$show_plot("factors", function() {
  graphics::par(mfrow = c(1, 2), mar = c(3, 8, 3, 1))
  draw <- function(values, title) {
    graphics::image(1:3, 1:3, t(values[3:1, ]), zlim = c(0, max(values) * 1.3), col = grDevices::hcl.colors(64, "Greens", rev = TRUE), axes = FALSE, xlab = "", ylab = "", main = title)
    graphics::text(rep(1:3, each = 3), rep(3:1, 3), sprintf("%.2f", values))
    graphics::axis(1, 1:3, paste("factor", 1:3), tick = FALSE)
    graphics::axis(2, 3:1, rownames(values), tick = FALSE, las = 1)
  }
  draw(explained, "part of the variance explained")
  draw(truth_link, "|correlation| with the truth")
}, width = 11, height = 3.8)

#' **What you see.** Left: the table everybody looks at first. One factor explains something in all assays, one in RNA and protein, one only in RNA. Right: here we know the truth, and each factor fits one hidden thing.
#'
#' With real data you have only the left side. A factor seen in only one assay is suspicious: it is often technical. But a factor in all assays may also be technical, for example if all assays suffered from the same long transport. Compare the factors with your lab notes.
#'
#' Cantini et al. (2021) compared nine such methods on cancer data. Different methods were best for different goals. So first say what you want: groups of patients, a prediction, or an explanation.
#'

#' ## 7. The method that always finds a link
#'
#' **Canonical correlation analysis** (CCA) takes two assays and looks for the combination of features in each that fit together best (eq. (30.5)):
#'
#' $$\max_{a, b}\ \operatorname{cor}(Xa,\ Yb)$$
#'
#' where $X$ and $Y$ are the two tables and $a$, $b$ the weights. This is a search over very many combinations. We know what that means (Module 31). Our two tables have 10 features each. Only the first feature of $X$ and the first of $Y$ are linked, with a correlation of 0.3.
#'

#+ cca
two_tables <- function(n) {
  x <- matrix(stats::rnorm(10 * n), n)
  y <- matrix(stats::rnorm(10 * n), n)
  y[, 1] <- 0.3 * x[, 1] + sqrt(1 - 0.3^2) * y[, 1]
  list(x = scale(x, scale = FALSE), y = scale(y, scale = FALSE))
}

# Weights of the best pair of combinations and their correlation.
cca <- function(x, y) {
  qx <- qr(x)
  qy <- qr(y)
  s <- svd(t(qr.Q(qx)) %*% qr.Q(qy))
  list(a = solve(qr.R(qx), s$u[, 1]), b = solve(qr.R(qy), s$v[, 1]), r = s$d[1])
}

cca_study <- function(n) {
  old <- two_tables(n)
  fit <- cca(old$x, old$y)
  new <- two_tables(1000)
  c("same samples" = fit$r, "new samples" = drop(stats::cor(new$x %*% fit$a, new$y %*% fit$b)))
}

sizes <- c(25, 50, 100, 300, 1000, 3000)
result <- t(sapply(sizes, function(n) rowMeans(replicate(100, cca_study(n)))))
rownames(result) <- sizes
course$show_plot("cca", function() {
  graphics::matplot(sizes, result, type = "b", pch = 19, lty = 1, lwd = 2, log = "x", ylim = c(0, 1), col = plots$PALETTE[c("red", "blue")], xlab = "samples", ylab = "correlation")
  graphics::abline(h = 0.3, lty = 2)
  graphics::legend("topright", bty = "n", lwd = 2, lty = c(1, 1, 2), col = c(plots$PALETTE[c("red", "blue")], "black"), legend = c("in the same samples", "in new samples", "truth"))
}, width = 7.5, height = 4.2)
print(round(result, 2))

#' **What you see.** The truth is 0.3. With 25 samples CCA reports a correlation above 0.95, and in new samples nothing is left. With 100 samples it still reports nearly twice the truth. Only with 1000 or more do the two lines meet.
#'
#' And these are only 10 features. With more features than samples CCA always gives a perfect correlation of 1. Helmer et al. (2024) found the same for brain scans and behaviour: with typical sizes the result is unstable, about 1000 people were not enough, 20,000 were. Versions with a penalty (Witten et al. 2009) work with many features, but the rule stays: report the correlation in new samples.
#'

#' ## 8. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | fewer than 20 samples | no network; use known [gene sets](../../../docs/terms/gene-set-and-enrichment.md) (Module 29) |
#' | tissue samples | think about cell mixtures first |
#' | a module or factor | compare with batch, day, sex, age, cell parts |
#' | "gene A controls gene B" | partial correlation or a graphical lasso for hints; an experiment for proof |
#' | several assays, same people | a factor model; look at the [variance](../../../docs/terms/variance.md) explained in each assay |
#' | two assays, CCA | the correlation in new samples only |
#' | any result here | show that it comes back in other data |
#'

#' ## What to take away
#'
#' 1. Networks, modules and factors always appear, also in noise.
#' 2. Genes move together for many reasons: a pathway, a mixture of cells, a batch.
#' 3. A correlation network is full of indirect links.
#' 4. The best test is new data.
#' 5. The more combinations a method can try, the less its own correlation means.
#'
#' ## Sources
#'
#' - Argelaguet R, et al. (2018). Multi-Omics Factor Analysis - a framework for unsupervised integration of multi-omics data sets. *Molecular Systems Biology* 14(6):e8124. [doi](https://doi.org/10.15252/msb.20178124)
#' - Ballouz S, Verleyen W, Gillis J (2015). Guidance for RNA-seq co-expression network construction and analysis: safety in numbers. *Bioinformatics* 31(13):2123-2130. [doi](https://doi.org/10.1093/bioinformatics/btv118)
#' - Broido AD, Clauset A (2019). Scale-free networks are rare. *Nature Communications* 10:1017. [doi](https://doi.org/10.1038/s41467-019-08746-5)
#' - Cantini L, et al. (2021). Benchmarking joint multi-omics dimensionality reduction approaches for the study of cancer. *Nature Communications* 12:124. [doi](https://doi.org/10.1038/s41467-020-20430-7)
#' - Farahbod M, Pavlidis P (2020). Untangling the effects of cellular composition on coexpression analysis. *Genome Research* 30(6):849-859. [doi](https://doi.org/10.1101/gr.256735.119)
#' - Friedman J, Hastie T, Tibshirani R (2008). Sparse inverse covariance estimation with the graphical lasso. *Biostatistics* 9(3):432-441. [doi](https://doi.org/10.1093/biostatistics/kxm045)
#' - Helmer M, et al. (2024). On the stability of canonical correlation analysis and partial least squares with application to brain-behavior associations. *Communications Biology* 7:217. [doi](https://doi.org/10.1038/s42003-024-05869-4)
#' - Langfelder P, Horvath S (2008). WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics* 9:559. [doi](https://doi.org/10.1186/1471-2105-9-559)
#' - Langfelder P, Luo R, Oldham MC, Horvath S (2011). Is my network module preserved and reproducible? *PLoS Computational Biology* 7(1):e1001057. [doi](https://doi.org/10.1371/journal.pcbi.1001057)
#' - Marbach D, et al. (2012). Wisdom of crowds for robust gene network inference. *Nature Methods* 9(8):796-804. [doi](https://doi.org/10.1038/nmeth.2016)
#' - Parsana P, et al. (2019). Addressing confounding artifacts in reconstruction of gene co-expression networks. *Genome Biology* 20:94. [doi](https://doi.org/10.1186/s13059-019-1700-9)
#' - Witten DM, Tibshirani R, Hastie T (2009). A penalized matrix decomposition, with applications to sparse principal components and canonical correlation analysis. *Biostatistics* 10(3):515-534. [doi](https://doi.org/10.1093/biostatistics/kxp008)
#' - Zhang B, Horvath S (2005). A general framework for weighted gene co-expression network analysis. *Statistical Applications in Genetics and Molecular Biology* 4:17. [doi](https://doi.org/10.2202/1544-6115.1128)
#'
#' **Next:** [Case study C2 A differential expression analysis, end to end](../case_studies/C2_rnaseq_end_to_end.nb.html).
#'
