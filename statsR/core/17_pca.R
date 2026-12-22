#' ---
#' title: "Module 17 - Principal component analysis"
#' output: html_notebook
#' ---
#'

#' # Module 17: Principal component analysis
#'
#' **Curriculum link:** Topic 17, equations (17.1)-(17.6)
#' ([Topic 17](../../../docs/topics/topic-17-principal-component-analysis.md))
#' **Assumes:** `10`, `16`.
#' **Reading order:** step 29 of 72, about 90 minutes.
#'
#' **Next:** [Module 18 Distances and clustering](18_distances_and_clustering.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 16 gave us two ways to see the main patterns of a
#' table. The eigenvectors of the [covariance](../../../docs/terms/covariance.md) matrix are the axes of the cloud of
#' samples. The [SVD](../../../docs/terms/eigenvalue-and-singular-value.md) writes the table as a sum of layers, strongest first.
#'
#' **[Principal component analysis](../../../docs/terms/principal-component-analysis.md)** (PCA) puts them to work. A study
#' measures 300 genes, or 20,000, in 40 samples. We cannot draw 300 axes. PCA
#' finds the few directions in which the samples differ most, and draws those. It
#' is usually the first picture of an omics study. It shows groups, [outliers](../../../docs/terms/outlier.md) and
#' [batch effects](../../../docs/terms/batch-effect.md).
#'
#' It is also easy to read too much into it. So half of this module is about
#' making the picture, and the other half about what it does not say.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the direction of largest variance, eq. (17.1) | |
#' | scores, loadings and variance explained, eqs. (17.2)-(17.3) | a `pca` function built by hand |
#' | why to centre always, and when to scale, eq. (17.4) | |
#' | how many components are more than noise, eq. (17.5) | shuffling with `sample` |
#' | what a component means, eq. (17.6) | an $R^2$ table |
#' | real differences that PCA cannot see | repeating a study many times |
#' | a separation that means nothing | |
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

course$setup("17_pca")
set.seed(17)

#' ## 1. The direction in which samples differ most
#'
#' Start with two genes and 60 samples. We want to describe each sample with *one*
#' number instead of two, and lose as little as possible. So we choose a line,
#' drop every sample onto it (the shadow of Module 16), and keep its position
#' on the line. A good line keeps the samples spread out.
#'
#' With $\mathbf v$ the direction of the line (length 1) and $\mathbf S$ the
#' covariance matrix, the [variance](../../../docs/terms/variance.md) of the shadows is
#' $\mathbf v^\top\mathbf S\mathbf v$. The **first principal component** is the
#' direction that makes it largest (eq. (17.1)):
#'
#' $$\mathbf v_1 = \arg\max_{\|\mathbf v\| = 1}\ \mathbf v^\top\mathbf S\,\mathbf v$$
#'
#' ("arg max" means: the $\mathbf v$ at which the maximum is reached.) We try all
#' angles from 0 to 180 degrees.
#'

#+ best_line
two_genes <- MASS::mvrnorm(60, c(0, 0), rbind(c(1.5, 0.9), c(0.9, 1.0)))
two_genes <- scale(two_genes, center = TRUE, scale = FALSE)
S <- stats::cov(two_genes)
angles <- 0:180
directions <- cbind(cos(angles * pi / 180), sin(angles * pi / 180))
spread <- apply(directions, 1, function(v) sum(v * (S %*% v)))
best <- angles[which.max(spread)]
parts <- eigen(S)

course$show_plot("best_line", function() {
  graphics::par(mfrow = c(1, 3))
  for (title in c("a poor line", "the best line")) {
    angle <- if (title == "the best line") best else (best + 60) %% 180
    v <- directions[angle + 1, ]
    shadows <- outer(as.vector(two_genes %*% v), v)
    graphics::plot(two_genes, pch = 19, cex = 0.6, col = plots$PALETTE[["blue"]], xlim = c(-4.5, 4.5), ylim = c(-4.5, 4.5), asp = 1,
                   xlab = "gene 1", ylab = "gene 2", main = sprintf("%s: variance %.2f", title, spread[angle + 1]))
    graphics::segments(-3.5 * v[1], -3.5 * v[2], 3.5 * v[1], 3.5 * v[2], col = plots$PALETTE[["grey"]])
    graphics::segments(two_genes[, 1], two_genes[, 2], shadows[, 1], shadows[, 2], col = plots$PALETTE[["light"]])
    graphics::points(shadows, pch = 19, cex = 0.6, col = plots$PALETTE[["orange"]])
    graphics::legend("topleft", bty = "n", pch = 19, col = plots$PALETTE[c("blue", "orange")], legend = c("samples", "their shadows"))
  }
  graphics::plot(angles, spread, type = "l", lwd = 2, col = plots$PALETTE[["orange"]], xlab = "angle of the line (degrees)",
                 ylab = "variance of the shadows", main = "Try every angle")
  graphics::abline(v = best, lty = 2)
}, width = 14, height = 4.6)
first <- parts$vectors[, 1]
cat(sprintf("best angle by trying: %d;  angle of the first eigenvector: %.1f\n", best, (atan2(first[2], first[1]) * 180 / pi) %% 180))
cat(sprintf("largest variance by trying: %.4f;  largest eigenvalue: %.4f\n", max(spread), parts$values[1]))

#' **What you see.** On the poor line the orange shadows crowd together and samples
#' that were far apart land on the same spot. On the best line they stay spread
#' out. The best angle is the angle of the first eigenvector, and the largest
#' variance is the first eigenvalue. So we never have to search.
#'
#' The second component is the best direction *at a right angle to the first*, the
#' third at a right angle to both, and so on.
#'

#' ## 2. Three hundred genes
#'
#' Now a table with 40 samples and 300 genes. Half of the samples are patients.
#' In them genes 1 to 15 are higher by 1.5 and genes 16 to 30 lower by 1.5. Half
#' of the samples were processed in a second batch, where genes 31 to 50 are
#' higher by 1.5. The other 250 genes are noise with a [standard deviation](../../../docs/terms/standard-deviation.md) of 1. Every gene has its own average level
#' around 8, as in log expression data. Patients and batches are balanced: each
#' batch holds as many patients as controls.
#'
#' With $\tilde{\mathbf X} = \mathbf U\mathbf D\mathbf V^\top$ the SVD of the centred
#' table, everything we need is (eqs. (17.2)-(17.3)):
#'
#' $$\mathbf Z = \tilde{\mathbf X}\mathbf V = \mathbf U\mathbf D, \qquad \lambda_j = \frac{d_j^2}{n-1}, \qquad \mathrm{PVE}_j = \frac{\lambda_j}{\sum_m\lambda_m}$$
#'
#' | Symbol | Name | What it is |
#' |---|---|---|
#' | $\mathbf Z$ | **scores** | where each sample lies on each component |
#' | $\mathbf V$ | **loadings** | how much each gene contributes to each component |
#' | $\lambda_j$ | variance | the variance of the scores on component $j$ |
#' | $\mathrm{PVE}_j$ | proportion of variance explained | its share of the total |
#'

#+ pca_function
# Saved in the course library as biostat/decompose.R
# Principal component analysis of a samples x genes table (eqs. (17.2)-(17.4)).
#   scale  TRUE divides every gene by its SD first (correlation PCA)
# Returns a list: scores (samples x components), loadings (genes x components),
# variances and share (proportion of variance explained).
pca <- function(X, scale = FALSE) {
  Z <- base::scale(as.matrix(X), center = TRUE, scale = scale)
  parts <- svd(Z)
  variances <- parts$d^2 / (nrow(X) - 1)
  list(scores = parts$u %*% diag(parts$d), loadings = parts$v, variances = variances, share = variances / sum(variances))
}

#+ scores
n_samples <- 40
n_genes <- 300
patient <- rep(c(0, 1), each = 20)
batch <- rep(c(0, 1), 20)
levels <- stats::rnorm(n_genes, 8, 2)
X <- matrix(levels, n_samples, n_genes, byrow = TRUE) + matrix(stats::rnorm(n_samples * n_genes), n_samples)
X[, 1:15] <- X[, 1:15] + 1.5 * patient
X[, 16:30] <- X[, 16:30] - 1.5 * patient
X[, 31:50] <- X[, 31:50] + 1.5 * batch

result <- decompose$pca(X)

# PC1 against PC2: colour shows the group, shape the batch.
score_plot <- function(result, title) {
  graphics::plot(result$scores[, 1:2], pch = c(19, 17)[batch + 1], col = plots$PALETTE[c("blue", "red")][patient + 1], main = title,
                 xlab = sprintf("PC1 (%.0f%% of the variance)", 100 * result$share[1]), ylab = sprintf("PC2 (%.0f%%)", 100 * result$share[2]))
}

course$show_plot("scores", function() {
  graphics::par(mar = c(5, 4, 4, 11))
  score_plot(result, "40 samples, 300 genes, one picture")
  graphics::legend("right", inset = c(-0.48, 0), xpd = TRUE, bty = "n", pch = c(19, 17, 19, 17),
                   col = plots$PALETTE[c("blue", "blue", "red", "red")],
                   legend = c("control, batch 1", "control, batch 2", "patient, batch 1", "patient, batch 2"))
}, width = 7.5, height = 4.8)
from_covariance <- eigen(stats::cov(X), symmetric = TRUE, only.values = TRUE)$values
course$show_table(data.frame(variance_from_the_SVD = result$variances[1:3], eigenvalue_of_the_covariance_matrix = from_covariance[1:3],
                             share = result$share[1:3], row.names = c("PC1", "PC2", "PC3")))

#' **What you see.** PC1 (left to right) separates patients from controls. PC2
#' (bottom to top) separates the batches. PCA was told about neither. The SVD and the covariance matrix give the same variances, as in
#' Module 16.
#'
#' PC1 holds less than a tenth of the variance. Is that bad? No. Most of the 300
#' genes are pure noise here, and noise spreads over all components. A small share
#' can be a clear signal, and a large share can be a nuisance. The share says how
#' *big* a pattern is, not how *important*.
#'

#' ### Example 1: The share of variance by hand
#'
#' **Goal.** A small table has the singular values 6, 3 and 2. What share of the
#' variance does each component hold?
#'

#+ example_1
small_d <- c(6, 3, 2)
cat("squares:", small_d^2, " total:", sum(small_d^2), "\n")
cat("shares: ", round(small_d^2 / sum(small_d^2), 3), "\n")

#' **What you see.** 36, 9 and 4 out of 49: about 73%, 18% and 8%.
#'
#' **Why.** Variances go with the *square* of the singular values. The $n - 1$ is
#' the same for all and cancels.
#'

#' ### Example 2: Which genes make PC1?
#'
#' **Goal.** Find the 10 genes with the largest loadings on PC1, whatever their
#' sign.
#'

#+ example_2
top <- order(-abs(result$loadings[, 1]))[1:10]
cat("top genes of PC1:", sort(top), "\n")
cat("how many are patient genes (1 to 30):", sum(top <= 30), "\n")

#' **What you see.** They come from the block that differs in patients.
#'
#' **Why.** Scores tell you *which samples* differ, loadings tell you *in which
#' genes*. A component without its loadings is an axis without a name.
#'

#' ## 3. Centre always, scale with a reason
#'
#' `pca` subtracts each gene's mean first. What if we forget? And it can divide
#' each gene by its standard deviation, which gives the PCA of the [correlation](../../../docs/terms/correlation.md)
#' matrix instead of the covariance matrix (eq. (17.4)):
#'
#' $$\text{PCA of the correlations} = \text{PCA of the covariances, after every gene was given SD 1}$$
#'
#' To see when this matters we damage the table a little. Five of the noise genes
#' (51 to 55) are reported in another unit, so their numbers are 20 times larger.
#'

#+ centre_and_scale
# The same calculation, but the means stay in.
without_centring <- function(X) {
  parts <- svd(X)
  list(scores = parts$u %*% diag(parts$d), loadings = parts$v, share = parts$d^2 / sum(parts$d^2))
}

other_unit <- X
other_unit[, 51:55] <- 20 * other_unit[, 51:55]
versions <- list("not centred" = without_centring(X), "centred, one unit differs" = decompose$pca(other_unit),
                 "centred and scaled, one unit differs" = decompose$pca(other_unit, scale = TRUE))
course$show_plot("centre_and_scale", function() {
  graphics::par(mfrow = c(2, 3))
  for (name in names(versions)) score_plot(versions[[name]], name)
  colours <- rep(plots$PALETTE[["light"]], n_genes)
  colours[1:30] <- plots$PALETTE[["red"]]
  colours[51:55] <- plots$PALETTE[["orange"]]
  for (version in versions) {
    graphics::plot(abs(version$loadings[, 1]), type = "h", lwd = 1.5, col = colours, ylab = "size of the loading on PC1",
                   xlab = "gene (red: patient genes, orange: other unit)")
  }
}, width = 14, height = 7.5)

#' **What you see.**
#'
#' - **Not centred:** PC1 holds nearly all of the sum of squares and does not
#'   separate the patients. Every gene has a loading. PC1 only says "genes have an
#'   average level", which we knew.
#' - **One unit differs, not scaled:** PC1 is made of orange genes. They have no
#'   biology in them. They won because their numbers are large.
#' - **Scaled:** the unit no longer matters, and the patient genes are back.
#'
#' So centre always. Scale when the columns have different units, for example
#' blood pressure next to a hormone level. When all columns have the same unit, as
#' in log expression, both choices make sense and answer different questions:
#' without scaling, genes that vary more count more; with scaling, every gene has
#' one vote, noisy genes included. Say in your report which one you used.
#'

#' ## 4. How many components are more than noise?
#'
#' PCA always returns components, also from pure noise. And the first one of
#' pure noise is always the largest. So how large must a variance be before we
#' believe it?
#'
#' **Ask the data.** Shuffle each gene on its own, across the samples. Every gene
#' keeps its values, but nothing links the genes any more. The PCA of the
#' shuffled table shows what noise can do. Repeat this, and keep the components
#' whose variance beats 95% of the shuffled ones. This is **parallel analysis**.
#' Buja and Eyuboglu (1992) describe this version with shuffling, and show that
#' it takes account of the luck of a small sample.
#'
#' **Ask theory.** For pure noise with $n$ samples and $p$ genes, all scaled to
#' SD 1, the largest variance comes out near the **Marchenko-Pastur edge**
#' (eq. (17.5)):
#'
#' $$\lambda_+ = \big(1 + \sqrt{p/n}\,\big)^2$$
#'

#+ parallel_function
# Saved in the course library as biostat/decompose.R
# How many components of the scaled table beat shuffled data? Returns a list:
# observed variances, the threshold for each component, and n_keep, the number
# of leading components above their threshold.
parallel_analysis <- function(X, n_shuffles = 50, level = 0.95) {
  observed <- pca(X, scale = TRUE)$variances
  shuffled <- replicate(n_shuffles, pca(apply(X, 2, sample), scale = TRUE)$variances)
  threshold <- apply(shuffled, 1, stats::quantile, probs = level)
  list(observed = observed, threshold = threshold,
       n_keep = sum(cumprod(observed > threshold)))                 # stop at the first failure
}

#+ parallel_analysis
parallel <- decompose$parallel_analysis(X)
edge <- (1 + sqrt(n_genes / n_samples))^2
course$show_plot("parallel_analysis", function() {
  graphics::plot(1:15, parallel$observed[1:15], type = "o", pch = 19, col = plots$PALETTE[["blue"]], xlab = "component", ylab = "variance",
                 ylim = range(parallel$observed[1:15], parallel$threshold[1:15]), main = sprintf("%d components are more than noise", parallel$n_keep))
  graphics::lines(1:15, parallel$threshold[1:15], type = "o", pch = 15, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::abline(h = edge, lty = 3, lwd = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topright", bty = "n", cex = 0.8, pch = c(19, 15, NA), lty = c(1, 2, 3), col = plots$PALETTE[c("blue", "grey", "red")],
                   legend = c("our table", "95% of the shuffled tables stay below", sprintf("Marchenko-Pastur edge, %.1f", edge)))
}, width = 7.5, height = 4.4)

#' **What you see.** Two components rise above the shuffled tables: the patients
#' and the batch, exactly what we put in. From the third on, our table looks like
#' a shuffled one. The theoretical edge gives the same answer with one line of
#' arithmetic.
#'
#' `apply(X, 2, sample)` shuffles every column separately.
#'
#' ### Real, but invisible
#'
#' Does "below the line" mean "nothing there"? No. We repeat the study with
#' smaller and smaller patient differences, and look at how well PC1 matches the
#' patient label. The match is the squared correlation, between 0 and 1. We do
#' this for 40 samples and for 160.
#'

#+ threshold
shifts <- seq(0, 2, 0.2)

# Squared correlation of PC1 with the patient label, in repeated studies.
match_with_label <- function(n, shift, n_repeats = 20) {
  label <- rep(c(0, 1), each = n / 2)
  replicate(n_repeats, {
    table <- matrix(stats::rnorm(n * n_genes), n)
    table[, 1:30] <- table[, 1:30] + shift * label
    stats::cor(decompose$pca(table)$scores[, 1], label)^2
  })
}
matches <- list("40 samples" = sapply(shifts, function(s) match_with_label(40, s)),
                "160 samples" = sapply(shifts, function(s) match_with_label(160, s)))     # one column per shift

course$show_plot("threshold", function() {
  graphics::plot(NA, xlim = c(0, 2), ylim = c(0, 1), xlab = "true difference in 30 of the 300 genes (in SDs)",
                 ylab = "squared correlation of PC1 with the label", main = "Below a threshold PC1 sees nothing, above it nearly everything")
  colours <- plots$PALETTE[c("blue", "orange")]
  for (k in 1:2) {
    graphics::points(rep(shifts, each = 20), matches[[k]], pch = 19, cex = 0.4, col = grDevices::adjustcolor(colours[k], 0.3))
    graphics::lines(shifts, colMeans(matches[[k]]), type = "o", pch = 19, lwd = 2, col = colours[k])
  }
  graphics::legend("bottomright", bty = "n", pch = 19, lwd = 2, col = colours, legend = names(matches))
}, width = 7.5, height = 4.4)

#' **What you see.** The curve does not rise evenly. It lies near 0, then climbs
#' steeply. With 160 samples it climbs earlier. A real difference in 30 genes can
#' be completely absent from PC1.
#'
#' Patterson et al. (2006) describe this for genetic data and call it a "phase
#' change": below a threshold, a difference between two populations is
#' essentially undetectable, and a little above it, detection is easy. The
#' threshold depends on the size of the dataset.
#'
#' So **"we saw no separation in the PCA" does not show that groups are equal.**
#' A test gene by gene (Module 08) can find what PCA misses, because it knows
#' the labels.
#'

#' ## 5. What does a component mean?
#'
#' A component is an axis without a name. To name it, compare its scores with
#' everything you know about the samples: group, batch, age, sex, date. For a
#' variable $w$ the measure is the squared correlation with the scores
#' $\mathbf z_j$ of component $j$ (eq. (17.6)):
#'
#' $$R^2_{j,w} = \operatorname{cor}^2(\mathbf z_j, w)$$
#'
#' (For a variable with more than two groups, take the $R^2$ of a one-way [ANOVA](../../../docs/terms/anova.md),
#' Module 12.) We add an age that has nothing to do with the genes.
#'

#+ naming_components
known <- list(patient = patient, batch = batch, age = stats::rnorm(n_samples, 50, 10))
r_squared <- t(sapply(known, function(w) stats::cor(result$scores[, 1:5], w)^2))
colnames(r_squared) <- paste0("PC", 1:5)
course$show_plot("naming_components", function() {
  plots$heatmap(r_squared, colours = c("white", "#fc9272", "#cb181d"), zlim = c(0, 1), annotate = TRUE,
                main = "Squared correlation of each component with what we know")
}, width = 7, height = 3.2)

#' **What you see.** PC1 is the patients, PC2 is the batch, and age explains
#' little of any component. Make this table for every variable you recorded, the
#' technical ones above all. Leek et al. (2010) looked at published
#' high-throughput studies and found batch effects to be widespread. Module 19
#' deals with what to do then.
#'

#' ### Example 3: Genes draw a map
#'
#' **Goal.** Take 300 people who live on a map, twice as wide as it is high. At
#' each of 1,500 places in the genome, the frequency of a variant changes slowly
#' across the map, in a random direction. Give PCA only the [genotypes](../../../docs/terms/genotype.md) (0, 1 or 2
#' copies of the variant), not the homes. What do PC1 and PC2 show?
#'

#+ genes_draw_a_map
east <- stats::runif(300, 0, 2)
north <- stats::runif(300, 0, 1)
direction <- stats::runif(1500, 0, 2 * pi)
frequency <- 0.5 + 0.2 * (outer(east - 1, cos(direction)) + outer(north - 0.5, sin(direction)))
genotypes <- matrix(stats::rbinom(length(frequency), 2, frequency), 300)
genetic <- decompose$pca(genotypes)

home_colour <- grDevices::rgb(east / 2, 0.35, north)                 # red grows to the east, blue to the north
course$show_plot("genes_draw_a_map", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(east, north, pch = 19, cex = 0.8, col = home_colour, main = "Where people live")
  graphics::plot(genetic$scores[, 1:2], pch = 19, cex = 0.8, col = home_colour, xlab = "PC1 of the genotypes", ylab = "PC2",
                 main = "What PCA draws from the genotypes")
}, width = 12, height = 4.2)
cat(sprintf("squared correlation: PC1 with east %.2f, PC2 with north %.2f\n",
            stats::cor(genetic$scores[, 1], east)^2, stats::cor(genetic$scores[, 2], north)^2))

#' **What you see.** The colours keep their order: PCA has redrawn the map. It may
#' be mirrored, because the sign of a component is free.
#'
#' **Why.** People who live close together share similar variant frequencies.
#' This is our simulation, but it happens in real data. Novembre et al. (2008)
#' found that the first two components of European genotypes look much like a map
#' of Europe. In a genetic study such components are used as [covariates](../../../docs/terms/covariate.md), so
#' that ancestry is not mistaken for disease (Module 24).
#'

#' ## 6. A separation that means nothing
#'
#' A common figure in papers: the authors select the genes that differ most between
#' two groups, run a PCA on those genes, and the groups separate beautifully. Is
#' that evidence?
#'
#' We try it on pure noise. There are 40 samples, 2,000 genes, no groups at all.
#' We hand out the labels "A" and "B" at random, pick the 20 genes with the
#' largest [t statistic](../../../docs/terms/t-test.md) between them, and run PCA.
#'

#+ circular_selection
noise <- matrix(stats::rnorm(40 * 2000), 40)
label <- rep(c(0, 1), each = 20)
t_values <- apply(noise, 2, function(gene) stats::t.test(gene[label == 0], gene[label == 1])$statistic)
selected <- noise[, order(-abs(t_values))[1:20]]

course$show_plot("circular_selection", function() {
  graphics::par(mfrow = c(1, 2))
  tables <- list("all 2,000 genes" = noise, "the 20 genes chosen with the labels" = selected)
  for (title in names(tables)) {
    scores <- decompose$pca(tables[[title]])$scores
    graphics::plot(scores[, 1:2], pch = 19, col = plots$PALETTE[c("blue", "red")][label + 1], xlab = "PC1", ylab = "PC2",
                   main = sprintf("%s: match with PC1 %.2f", title, stats::cor(scores[, 1], label)^2))
    graphics::legend("topleft", bty = "n", cex = 0.8, pch = 19, col = plots$PALETTE[c("blue", "red")], legend = c("label A", "label B"))
  }
}, width = 11, height = 4.6)

#' **What you see.** With all genes the labels are mixed, as they should be. With
#' the selected genes they separate, and there is still nothing there. The labels
#' were used to choose the genes, so the picture can only agree with the labels.
#' This is **circular**.
#'
#' The honest order is the other way round: run the PCA on all genes, or on genes
#' chosen without looking at the labels (for example the most variable ones), and
#' only then colour the points. Module 18 meets the same trap in [clustering](../../../docs/terms/clustering.md) and
#' Module 31 in prediction.
#'

#' ## 7. Reading a PCA plot
#'
#' | You see | It can mean | Do this |
#' |---|---|---|
#' | groups separate | biology, or batch, or chosen genes | the $R^2$ table; ask how genes were chosen |
#' | groups do not separate | no difference, or one below the threshold | a test per gene, with labels |
#' | one point far away | a bad sample, or a special one | look at its quality measures before removing it |
#' | PC1 has a small share | many noisy genes | parallel analysis |
#' | PC1 has a huge share | one strong pattern, a forgotten centring, or one unit that dominates | look at the loadings |
#'
#' In a short guide to the method, Lever et al. (2017) put the limit into one
#' sentence: PCA helps you interpret your data, but it will not always find the
#' important patterns.
#'
#' ## What to take away
#'
#' 1. PC1 is the direction in which the samples differ most. It is the first
#'    eigenvector of the covariance matrix.
#' 2. Scores are about samples, loadings are about genes. Show the share of
#'    variance on both axes.
#' 3. Centre always. Scale when units differ, and say so.
#' 4. PCA returns components even from noise. Compare them with shuffled data.
#' 5. No separation is not proof of no difference.
#' 6. Name components with a table of $R^2$, batch included.
#' 7. Never choose genes with the labels and then show that the labels separate.
#'
#' ## Sources
#'
#' - Buja A, Eyuboglu N (1992). Remarks on parallel analysis. *Multivariate Behavioral Research* 27(4):509-540. [doi](https://doi.org/10.1207/s15327906mbr2704_2)
#' - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
#' - Lever J, Krzywinski M, Altman N (2017). Principal component analysis. *Nature Methods* 14:641-642. [doi](https://doi.org/10.1038/nmeth.4346)
#' - Novembre J, et al. (2008). Genes mirror geography within Europe. *Nature* 456:98-101. [doi](https://doi.org/10.1038/nature07331)
#' - Patterson N, Price AL, Reich D (2006). Population structure and eigenanalysis. *PLoS Genetics* 2(12):e190. [doi](https://doi.org/10.1371/journal.pgen.0020190)
#'
#' **Next:** [Module 18 Distances and clustering](18_distances_and_clustering.nb.html).
#'
