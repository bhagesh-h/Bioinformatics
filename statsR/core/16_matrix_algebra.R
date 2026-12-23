#' ---
#' title: "Module 16 - Matrix algebra for statistics"
#' output: html_notebook
#' ---
#'

#' # Module 16: Matrix algebra for statistics
#'
#' **Curriculum link:** Topic 16, equations (16.1)-(16.11)
#' ([Topic 16](../../../docs/topics/topic-16-matrix-algebra-for-high-dimensional-biology.md))
#' **Assumes:** `F7`, `11`.
#' **Reading order:** step 28 of 74, about 120 minutes.
#'
#' **Next:** [Module 17 PCA](17_pca.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** F7 introduced vectors and matrices as a way to do many
#' calculations at once. Module 11 used them to fit a [linear model](../../../docs/terms/linear-regression.md) with several
#' predictors, and Module 10 measured how two genes move together.
#'
#' From here on we meet tables with thousands of genes and only a few samples.
#' Looking at one gene, or one pair of genes, at a time is no longer enough. We
#' need to ask questions about the whole table: which patterns does it contain?
#' Which questions can it not answer at all? This module gives you five tools
#' for that, and each one starts from a picture. [PCA](../../../docs/terms/principal-component-analysis.md) (17), [clustering](../../../docs/terms/clustering.md)
#' (18) and batch correction (19) are built from them.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a gene as an arrow; correlation is an angle, eq. (16.1) | `sum(a * b)` |
#' | regression is a shadow, eq. (16.2) | |
#' | centring and covariance for all genes at once, eqs. (16.3)-(16.4) | `t(X) %*% X` |
#' | eigenvectors: directions that are only stretched | `eigen` |
#' | rank: designs that cannot answer the question, eq. (16.5) | `qr(X)$rank` |
#' | the SVD: a table as a sum of simple patterns, eqs. (16.6)-(16.8) | `svd` |
#' | shaky answers: condition number and pseudoinverse, eqs. (16.9)-(16.10) | `kappa`, `MASS::ginv` |
#' | why degrees of freedom are ranks, eq. (16.11) | |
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
models <- course$library("models")
decompose <- course$library("decompose")

course$setup("16_matrix_algebra")
set.seed(16)

#' ## 1. A gene is an arrow, and correlation is an angle
#'
#' We measure a gene in 40 samples. That gives 40 numbers, a **vector**. Three
#' numbers can be drawn as an arrow in a room, with one direction in the room
#' for each number. Forty numbers are an arrow in a space with 40 directions.
#' Nobody can picture that space, but two arrows always lie in one flat plane,
#' and a plane we can draw.
#'
#' Two facts about arrows are all we need (eq. (16.1)):
#'
#' $$\mathbf a^\top\mathbf b = \sum_k a_k b_k = \|\mathbf a\|\,\|\mathbf b\|\cos\theta, \qquad \|\mathbf a\| = \sqrt{\mathbf a^\top\mathbf a}$$
#'
#' Here $a_k$ and $b_k$ are the values of the two genes in sample $k$,
#' $\mathbf a^\top\mathbf b$ is their **inner product** (multiply sample by
#' sample, then add), $\|\mathbf a\|$ is the length of the arrow and $\theta$
#' (theta) the angle between the arrows.
#'
#' First we subtract from each gene its own mean, so an arrow shows only how the
#' gene *varies*. We take one gene A and three others: B follows A, C has
#' nothing to do with A, and D goes the other way.
#'

#+ arrows
# The values minus their mean.
centred <- function(values) values - mean(values)

n_samples <- 40
gene_a <- centred(stats::rnorm(n_samples))
others <- list("B follows A" = centred(0.9 * gene_a + stats::rnorm(n_samples, 0, 0.4)),
               "C is unrelated" = centred(stats::rnorm(n_samples)),
               "D goes the other way" = centred(-0.8 * gene_a + stats::rnorm(n_samples, 0, 0.6)))

vector_length <- function(a) sqrt(sum(a^2))
cosine <- function(a, b) sum(a * b) / (vector_length(a) * vector_length(b))   # eq. (16.1), solved for the cosine

draw_arrow <- function(x, y, colour) graphics::arrows(0, 0, x, y, length = 0.12, lwd = 3, col = colour)

course$show_plot("arrows", function() {
  graphics::par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
  for (name in names(others)) {
    graphics::plot(gene_a, others[[name]], pch = 19, cex = 0.7, col = plots$PALETTE[["blue"]],
                   xlab = "gene A (centred)", ylab = "other gene (centred)", main = name)
  }
  for (name in names(others)) {
    angle <- acos(cosine(gene_a, others[[name]]))
    size <- vector_length(others[[name]])
    graphics::plot(NA, xlim = c(-8, 8), ylim = c(-1, 9), asp = 1, xlab = "", ylab = "",
                   main = sprintf("angle %.0f degrees", angle * 180 / pi))
    draw_arrow(vector_length(gene_a), 0, plots$PALETTE[["blue"]])
    draw_arrow(size * cos(angle), size * sin(angle), plots$PALETTE[["red"]])
    graphics::legend("topleft", bty = "n", lwd = 3, col = plots$PALETTE[c("blue", "red")], legend = c("gene A", "other gene"))
  }
}, width = 12, height = 6.4)
course$show_table(data.frame(
  angle_in_degrees = sapply(others, function(gene) acos(cosine(gene_a, gene)) * 180 / pi),
  cosine_of_the_angle = sapply(others, function(gene) cosine(gene_a, gene)),
  correlation = sapply(others, function(gene) stats::cor(gene_a, gene))))

#' **What you see.** The top row shows the usual [scatter plots](../../../docs/terms/scatter-plot.md), the bottom row
#' the same genes as arrows. Genes that rise together point the same way. Genes
#' with nothing in common stand at about a right angle. Genes that go opposite
#' ways point apart. The last two columns of the table are equal: **the
#' [correlation](../../../docs/terms/correlation.md) of two genes is the cosine of the angle between their centred
#' arrows.**
#'
#' `sum(a * b)` is the inner product, and `sqrt(sum(a^2))` the length.
#'

#' ## 2. Regression is a shadow
#'
#' Now predict gene B from gene A. We may only use multiples of A, that is, points
#' on the line along A's arrow. Which point is closest to B? Shine a light
#' straight down on that line. The shadow of B is the answer. It is called the
#' **projection** of $\mathbf y$ onto $\mathbf x$ (eq. (16.2)):
#'
#' $$\mathrm{proj}_{\mathbf x}(\mathbf y) = \hat b\,\mathbf x, \qquad \hat b = \frac{\mathbf x^\top\mathbf y}{\mathbf x^\top\mathbf x}$$
#'
#' where $\hat b$ says how many times $\mathbf x$ we need. What is left over,
#' $\mathbf y - \hat b\,\mathbf x$, is the [residual](../../../docs/terms/residual.md).
#'

#+ shadow
gene_b <- others[["B follows A"]]
multiple <- sum(gene_a * gene_b) / sum(gene_a^2)
shadow <- multiple * gene_a
residual <- gene_b - shadow

angle <- acos(cosine(gene_a, gene_b))
length_b <- vector_length(gene_b)
length_shadow <- vector_length(shadow)
course$show_plot("shadow", function() {
  graphics::plot(NA, xlim = c(0, 1.5 * vector_length(gene_a)), ylim = c(-0.3, 1.1 * length_b * sin(angle)), asp = 1,
                 xlab = "", ylab = "", main = "The residual meets the line at a right angle")
  draw_arrow(vector_length(gene_a), 0, plots$PALETTE[["blue"]])
  draw_arrow(length_b * cos(angle), length_b * sin(angle), plots$PALETTE[["red"]])
  graphics::segments(0, -0.15, length_shadow, -0.15, col = plots$PALETTE[["orange"]], lwd = 6, lend = 1)
  graphics::segments(length_shadow, 0, length_shadow, length_b * sin(angle), lty = 2, lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, lwd = c(3, 3, 6, 2), lty = c(1, 1, 1, 2),
                   col = c(plots$PALETTE[c("blue", "red", "orange")], "black"),
                   legend = c("gene A", "gene B", "shadow of B: the fitted values", "residual"))
}, width = 7, height = 3.8)

line <- models$linear_model(cbind(intercept = 1, gene_a = gene_a), gene_b)
cat(sprintf("multiple of A: %.4f;  regression slope: %.4f\n", multiple, line$coef[2]))
cat(sprintf("inner product of A and the residual: %.1e\n", sum(gene_a * residual)))
cat(sprintf("squared lengths: shadow %.3f + residual %.3f = B %.3f\n", sum(shadow^2), sum(residual^2), sum(gene_b^2)))
cat(sprintf("shadow's share: %.4f;  R squared: %.4f\n", sum(shadow^2) / sum(gene_b^2), line$r_squared()))

#' **What you see.** Four things you already know turn out to be one picture.
#'
#' - The multiple of A is the regression slope of Module 11.
#' - A and the residual are at a right angle, because their inner product is 0
#'   (the tiny number is rounding error). Nothing that A could explain is left in
#'   the residual.
#' - The triangle has a right angle, so the squared lengths add up. These are the
#'   sums of squares of [ANOVA](../../../docs/terms/anova.md) (Module 12).
#' - The shadow's share of the squared length is $R^2$.
#'
#' With several predictors nothing changes. The line becomes a flat sheet that
#' contains all combinations of the predictors, and the fitted values are the
#' shadow on that sheet.
#'

#' ## 3. All genes at once: centring and covariance
#'
#' Put the genes side by side as columns and you have a matrix $\mathbf X$ with
#' $n$ rows (samples) and $p$ columns (genes). One product now does all pairs.
#' With $\tilde{\mathbf X}$ the table after each gene lost its mean (eqs.
#' (16.3)-(16.4)):
#'
#' $$\tilde{\mathbf X} = \mathbf C\mathbf X, \quad \mathbf C = \mathbf I_n - \tfrac1n\mathbf 1_n\mathbf 1_n^\top, \qquad \mathbf S = \tfrac{1}{n-1}\tilde{\mathbf X}^\top\tilde{\mathbf X}$$
#'
#' where $\mathbf I_n$ is the identity matrix (1 on the diagonal, 0 elsewhere)
#' and $\mathbf 1_n$ a column of $n$ ones. $\mathbf C$ is the **centring matrix**:
#' multiplying by it subtracts the mean. $\mathbf S$ is the
#' **[covariance](../../../docs/terms/covariance.md) matrix**. Its entry in row $j$ and column $k$ is the inner
#' product of genes $j$ and $k$, divided by $n - 1$.
#'

#+ covariance
X <- 5 + cbind(A = gene_a, B = others[[1]], C = others[[2]], D = others[[3]])     # four genes, each around 5
C <- diag(n_samples) - matrix(1, n_samples, n_samples) / n_samples
X_centred <- C %*% X
S <- t(X_centred) %*% X_centred / (n_samples - 1)
cat("same as stats::cov:", isTRUE(all.equal(S, stats::cov(X))), "\n")

course$show_plot("covariance", function() {
  graphics::layout(matrix(1:2, nrow = 1), widths = c(1.4, 1))
  plots$heatmap(t(X_centred), row_labels = colnames(X), column_labels = NULL, zlim = c(-3.2, 3.2),
                main = "Centred table (turned, samples left to right)")
  plots$heatmap(S, zlim = c(-1.6, 1.6), annotate = TRUE, main = "Covariance: every pair at once")
}, width = 11, height = 4)

#' **What you see.** The diagonal holds the [variances](../../../docs/terms/variance.md). A and B share a positive
#' covariance, A and D a negative one, and C is close to 0 with all of them. The
#' matrix is a mirror image of itself, because the pair (A, B) is the same as
#' (B, A).
#'

#' ### Example 1: The centring matrix by hand
#'
#' **Goal.** Three samples have the values 2, 4 and 9. Multiply them by the
#' centring matrix. Then centre a second time.
#'

#+ example_1
C3 <- diag(3) - matrix(1, 3, 3) / 3
once <- C3 %*% c(2, 4, 9)
print(round(C3, 2))
cat("centred once: ", round(once, 6), "\n")
cat("centred twice:", round(C3 %*% once, 6), "\n")
cat("rank of C:", qr(C3)$rank, "\n")

#' **What you see.** The result is -3, -1, 4: each value minus the mean of 5.
#' Centring again changes nothing.
#'
#' **Why.** Row 1 of the matrix says "two thirds of value 1, minus one third of
#' each of the others", which is value 1 minus the mean. Centring is itself a
#' shadow: it removes the direction "all samples equal". What stays has only
#' $n - 1 = 2$ free directions, and that number is called the **rank**. It is the
#' reason why a variance is divided by $n - 1$. Section 8 returns to this.
#'

#' ## 4. Eigenvectors: the directions of the cloud
#'
#' A covariance matrix describes a cloud of points. In which direction is the
#' cloud longest? To find out, multiply arrows by $\mathbf S$. Most arrows come
#' out turned. A few special ones keep their direction and are only stretched:
#'
#' $$\mathbf S\,\mathbf v = \lambda\,\mathbf v$$
#'
#' Such a $\mathbf v$ is an **[eigenvector](../../../docs/terms/eigenvalue-and-singular-value.md)** of $\mathbf S$ and the stretch
#' $\lambda$ (lambda) its **eigenvalue**. For a covariance matrix the eigenvector
#' with the largest $\lambda$ is the longest direction of the cloud, and $\lambda$
#' is the variance along it.
#'

#+ eigenvectors
S2 <- rbind(c(1.5, 0.9), c(0.9, 1.0))
cloud <- MASS::mvrnorm(400, c(0, 0), S2)
parts <- eigen(S2)                                          # largest eigenvalue first

course$show_plot("eigenvectors", function() {
  graphics::par(mfrow = c(1, 2))
  turns <- seq(0, 2 * pi, length.out = 17)[-17]
  before <- rbind(cos(turns), sin(turns))                   # one arrow tip per column
  after <- S2 %*% before
  draw_axes <- function(reach) for (j in 1:2) {
    tip <- reach[j] * parts$vectors[, j]
    graphics::segments(-tip[1], -tip[2], tip[1], tip[2], col = plots$PALETTE[["red"]], lwd = 3)
  }
  graphics::plot(t(after), asp = 1, pch = 19, cex = 0.8, col = plots$PALETTE[["orange"]], xlim = c(-1.9, 1.9), ylim = c(-1.5, 1.5),
                 xlab = "gene 1", ylab = "gene 2", main = "Blue: arrow tips before, orange: after times S")
  graphics::segments(0, 0, after[1, ], after[2, ], col = plots$PALETTE[["light"]])
  graphics::segments(before[1, ], before[2, ], after[1, ], after[2, ], lty = 3, col = plots$PALETTE[["grey"]])
  graphics::points(t(before), pch = 19, cex = 0.8, col = plots$PALETTE[["blue"]])
  draw_axes(parts$values)                                   # the stretch
  graphics::plot(cloud, asp = 1, pch = 19, cex = 0.4, col = plots$PALETTE[["light"]], xlab = "gene 1", ylab = "gene 2",
                 main = "The red lines are the axes of the cloud")
  draw_axes(2 * sqrt(parts$values))                         # 2 SDs of the cloud
}, width = 10, height = 4.8)
longest <- parts$vectors[, 1]
cat("S times v:     ", round(S2 %*% longest, 3), "\n")
cat("lambda times v:", round(parts$values[1] * longest, 3), "\n")
cat(sprintf("eigenvalues %.2f and %.2f;  variance of the cloud along v: %.2f\n",
            parts$values[1], parts$values[2], stats::var(as.vector(cloud %*% longest))))

#' **What you see.** Left: the dotted lines join each arrow tip before and after.
#' The circle becomes an ellipse. Along the two red lines the tips move straight
#' outwards or inwards, everywhere else they also turn. Right: the same two
#' directions are the long and the short axis of the cloud. They stand at a right
#' angle, as they always do for a covariance matrix.
#'
#' `eigen` returns the eigenvalues from large to small and the eigenvectors as
#' columns.
#'

#' ### Many genes, few samples
#'
#' With 1,000 genes $\mathbf S$ has a million entries. If we have only 8 samples,
#' there is a shortcut. Multiply the table with itself the other way round
#' (eq. (16.4)):
#'
#' $$\mathbf K = \tilde{\mathbf X}\tilde{\mathbf X}^\top \quad (n\times n), \qquad \text{next to} \qquad (n-1)\,\mathbf S = \tilde{\mathbf X}^\top\tilde{\mathbf X} \quad (p\times p)$$
#'
#' $\mathbf K$ is the **Gram matrix**. It compares samples instead of genes and
#' has only 8 rows. The two matrices have the same non-zero eigenvalues.
#'

#+ gram
wide <- matrix(stats::rnorm(8 * 1000), 8)
wide <- scale(wide, center = TRUE, scale = FALSE)

seconds_genes <- system.time(
  from_genes <- eigen(t(wide) %*% wide, symmetric = TRUE, only.values = TRUE)$values)[["elapsed"]]       # 1000 x 1000
seconds_samples <- system.time(
  from_samples <- eigen(wide %*% t(wide), symmetric = TRUE, only.values = TRUE)$values)[["elapsed"]]     # 8 x 8

cat("7 largest, gene by gene:    ", round(from_genes[1:7], 1), "\n")
cat("7 largest, sample by sample:", round(from_samples[1:7], 1), "\n")
cat("eigenvalues of the gene matrix above 0:", sum(from_genes > 1e-6), "of", length(from_genes), "\n")
cat("the small matrix was faster:", seconds_samples < seconds_genes, "\n")

#' **What you see.** The same seven numbers. Eight centred samples have only seven
#' free directions, so the other 993 eigenvalues of the gene matrix are zero.
#'
#' This has a good and a bad side. Good: work with the small matrix and lose
#' nothing. Bad: in 993 directions the data claim that there is no variation at
#' all. That is not true of the genes, we just have too few samples to see it.
#' For this reason Schafer and Strimmer (2005) call the usual covariance estimate
#' ill-suited to data with few samples and many genes, and pull it towards a
#' simpler matrix ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)).
#'

#' ## 5. Rank: questions the data cannot answer
#'
#' The **rank** of a matrix is the number of columns that bring something new.
#' A column that can be built from the others does not count. The rank cannot be
#' larger than the number of rows or of columns (eq. (16.5)):
#'
#' $$\operatorname{rank}(\mathbf X) \le \min(n, p)$$
#'
#' This matters for the design of an experiment. Suppose all controls were
#' processed on Monday and all treated samples on Tuesday. The column "treated"
#' and the column "Tuesday" are then the same column. Compare this with a
#' design where each day has both kinds. In both we simulate a treatment effect of
#' 1 and a day effect of 1, and ask how well *every possible pair* of effects fits.
#'

#+ rank_valley
treated <- rep(c(0, 1), each = 8)
days <- list("treated = Tuesday" = treated, "both on each day" = rep(c(0, 1), 8))
effects <- seq(-2, 4, length.out = 121)

course$show_plot("rank_valley", function() {
  graphics::par(mfrow = c(1, 2))
  for (name in names(days)) {
    tuesday <- days[[name]]
    y <- 5 + 1 * treated + 1 * tuesday + stats::rnorm(16, 0, 0.5)
    design <- cbind(1, treated, tuesday)
    # residual sum of squares for every pair of effects, each with its best intercept
    rss <- outer(effects, effects, Vectorize(function(treatment_effect, day_effect) {
      left <- y - treatment_effect * treated - day_effect * tuesday
      sum((left - mean(left))^2)
    }))
    graphics::image(effects, effects, rss - min(rss), breaks = c(-1e-6, 0.5, 1, 2, 4, 8, 16, 32, 200),
                    col = rev(grDevices::hcl.colors(8, "viridis")), xlab = "treatment effect", ylab = "day effect",
                    main = sprintf("%s: rank %d of 3", name, qr(design)$rank))
    graphics::points(1, 1, pch = 19, cex = 1.4, col = plots$PALETTE[["red"]])
  }
}, width = 11, height = 4.8)

#' **What you see.** Yellow means "fits well", and the red dot is the truth. When
#' each day has both kinds, there is one best place, close to the truth. When
#' treatment and day are the same column, there is a long valley: 1 and 1 fit
#' exactly as well as 2 and 0, or 0 and 2, or 4 and -2. The data only know the
#' *sum*. We say the treatment effect is **not identifiable**.
#'
#' No statistical method can choose a point in the valley. Only a better design
#' can. Leek et al. (2010) describe how often this goes wrong in practice: batch
#' effects are widespread, and they are most harmful when they go together with
#' the outcome you study.
#'

#' ## 6. The SVD: a table as a sum of simple patterns
#'
#' The most useful tool of this module is the **[singular value
#' decomposition](../../../docs/terms/eigenvalue-and-singular-value.md)**, SVD for short. It splits *any* table into layers. Each
#' layer is simple: one pattern over the samples, times one weight per gene, times
#' a strength (eqs. (16.6)-(16.7)):
#'
#' $$\mathbf X = \mathbf U\mathbf D\mathbf V^\top = d_1\mathbf u_1\mathbf v_1^\top + d_2\mathbf u_2\mathbf v_2^\top + \dots$$
#'
#' | Symbol | What it is |
#' |---|---|
#' | $\mathbf u_j$, a column of $\mathbf U$ | pattern $j$ over the samples |
#' | $\mathbf v_j$, a column of $\mathbf V$ | the weight of each gene in pattern $j$ |
#' | $d_j$, on the diagonal of $\mathbf D$ | the **singular value**: the strength of layer $j$, largest first |
#'
#' All patterns have length 1 and stand at right angles to each other. The SVD and
#' section 4 are close relatives: the $\mathbf v_j$ are the eigenvectors of
#' $\mathbf X^\top\mathbf X$, and its eigenvalues are $d_j^2$.
#'
#' Alter et al. (2000) used the SVD on yeast genes measured through the cell
#' cycle, and got patterns that rise and fall with the cycle. We build a small
#' imitation, so that we know what is inside: 24 samples, one per hour, and 60
#' genes. Two patterns are hidden, a wave with a period of 12 hours and a slow
#' rise. Every gene follows them with its own random weights, plus noise.
#'

#+ low_rank
# Saved in the course library as biostat/decompose.R
# The best approximation of X by k layers (eq. (16.8)). Returns a list:
# approximation, and d (all singular values of X).
low_rank <- function(X, k) {
  parts <- svd(X)
  keep <- seq_len(k)
  list(approximation = parts$u[, keep, drop = FALSE] %*% diag(parts$d[keep], k) %*% t(parts$v[, keep, drop = FALSE]),
       d = parts$d)
}

#+ svd_layers
hours <- 0:23
wave <- cos(2 * pi * hours / 12)
rise <- (hours - mean(hours)) / stats::sd(hours)
table <- 1.5 * outer(wave, stats::rnorm(60)) + 0.6 * outer(rise, stats::rnorm(60)) + matrix(stats::rnorm(24 * 60, 0, 0.6), 24)
table <- scale(table, center = TRUE, scale = FALSE)

parts <- svd(table)
layer_1 <- parts$d[1] * outer(parts$u[, 1], parts$v[, 1])
layer_2 <- parts$d[2] * outer(parts$u[, 2], parts$v[, 2])
by_weight <- order(parts$v[, 1])                            # genes in the order of their first weight

course$show_plot("svd_layers", function() {
  graphics::par(mfrow = c(1, 4))
  colours <- grDevices::colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(60)
  pieces <- list("the table" = table, "= layer 1" = layer_1, "+ layer 2" = layer_2, "+ the rest" = table - layer_1 - layer_2)
  for (title in names(pieces)) {
    shown <- pmin(pmax(pieces[[title]][24:1, by_weight], -4), 4)
    graphics::image(1:60, 1:24, t(shown), zlim = c(-4, 4), col = colours, yaxt = "n", xlab = "gene (sorted)", ylab = "hour", main = title)
    graphics::axis(2, at = c(24, 14, 4), labels = c(0, 10, 20))
  }
}, width = 15, height = 4)

#' **What you see.** Layer 1 has two waves from top to bottom, and genes on the
#' left and right swing in opposite ways. Layer 2 changes slowly from the first
#' hour to the last. The rest looks like noise, without stripes. Added together,
#' the three parts give back the table exactly.
#'
#' Are these the patterns we put in? We draw them on top of each other. The sign
#' of a pattern is free, because $(-\mathbf u)(-\mathbf v)^\top$ is the same as
#' $\mathbf u\mathbf v^\top$, so we turn it to match.
#'

#+ svd_patterns
course$show_plot("svd_patterns", function() {
  graphics::par(mfrow = c(1, 3))
  truths <- list("the wave" = wave, "the slow rise" = rise)
  for (j in 1:2) {
    truth <- truths[[j]] / vector_length(truths[[j]])
    pattern <- parts$u[, j] * sign(sum(parts$u[, j] * truth))
    graphics::plot(hours, pattern, type = "o", pch = 19, col = plots$PALETTE[["blue"]], ylim = range(pattern, truth) * c(1, 1.5),
                   xlab = "hour", ylab = "pattern", main = sprintf("correlation with the truth %.3f", stats::cor(pattern, truth)))
    graphics::lines(hours, truth, lty = 2, lwd = 2)
    graphics::legend("topleft", bty = "n", lty = c(2, 1), pch = c(NA, 19), col = c("black", plots$PALETTE[["blue"]]),
                     legend = c(paste(names(truths)[j], "we put in"), sprintf("pattern %d of the SVD", j)))
  }
  graphics::barplot(parts$d[1:15], names.arg = 1:15, col = plots$PALETTE[c("red", "red", rep("grey", 13))], border = NA,
                    xlab = "layer", ylab = "singular value", main = "Two layers stand out")
}, width = 14, height = 4)

#' **What you see.** The SVD found both patterns without being told anything about
#' time. In the right panel two singular values stand out and the others form a
#' gentle slope, which is what noise looks like.
#'
#' One warning. The SVD must keep its patterns at right angles. Our wave and our
#' rise nearly are, so it finds them cleanly. If two real patterns overlap in
#' time, the SVD returns mixtures of them.
#'
#' ### Keeping the first few layers
#'
#' If we keep only the first $k$ layers we get a simpler table, $\mathbf X_k$.
#' Eckart and Young (1936) asked how to approximate a matrix by one of lower
#' rank with the smallest squared error. The answer is exactly this (eq.
#' (16.8)):
#'
#' $$\mathbf X_k = \sum_{j=1}^k d_j\mathbf u_j\mathbf v_j^\top, \qquad \|\mathbf X - \mathbf X_k\|_F^2 = \sum_{j>k} d_j^2$$
#'
#' where $\|\cdot\|_F^2$ means "square every entry and add them up". As a rival we
#' take the two genes with the largest variance and predict the whole table from
#' them.
#'

#+ eckart_young
best_two <- decompose$low_rank(table, 2)
two_genes <- table[, order(-apply(table, 2, stats::var))[1:2]]
from_two_genes <- two_genes %*% solve(t(two_genes) %*% two_genes, t(two_genes) %*% table)
course$show_table(data.frame(
  squared_error = c(sum((table - best_two$approximation)^2), sum(best_two$d[-(1:2)]^2), sum((table - from_two_genes)^2)),
  row.names = c("2 layers of the SVD", "sum of the other squared singular values", "predicted from the 2 most variable genes")), digits = 2)

#' **What you see.** The first two rows agree, as the formula says. Two real genes
#' do worse, although they are also "two patterns", because each gene carries its
#' own noise.
#'

#' ### Example 2: How much do two layers keep?
#'
#' **Goal.** From the singular values alone, compute the share of the table that
#' the first two layers hold.
#'

#+ example_2
cat(sprintf("share kept by 2 layers: %.3f\n", sum(parts$d[1:2]^2) / sum(parts$d^2)))

#' **What you see.** Two layers out of 24 hold most of the table.
#'
#' **Why.** The squared singular values add up to the sum of all squared entries,
#' so each $d_j^2$ is a share of the whole. In Module 17 this share is called the
#' "proportion of variance explained".
#'

#' ## 7. Shaky answers: when columns are almost the same
#'
#' In section 5 two columns were equal. More often they are *almost* equal, for
#' example two markers of the same cell type. The question can then be answered,
#' but badly. The **condition number** $\kappa$ (kappa) measures how badly
#' (eq. (16.10)):
#'
#' $$\kappa(\mathbf X) = \frac{d_1}{d_r}$$
#'
#' where $d_1$ is the largest and $d_r$ the smallest non-zero singular value of
#' $\mathbf X$. It is 1 when all columns have the same length and stand at right
#' angles, and grows without limit as two columns become equal.
#'
#' We repeat an experiment 300 times. The outcome is $x_1$ plus noise, so the true
#' coefficients are 1 and 0. In one version $x_2$ is unrelated to $x_1$, in the
#' other it is almost a copy.
#'

#+ shaky
# Condition number and coefficients of x1 and x2 over repeated experiments.
repeated_fits <- function(copy, n = 50, n_repeats = 300) {
  x1 <- stats::rnorm(n)
  x2 <- if (copy) x1 + stats::rnorm(n, 0, 0.1) else stats::rnorm(n)
  X <- cbind(intercept = 1, x1 = x1, x2 = x2)
  coefs <- t(replicate(n_repeats, models$linear_model(X, x1 + stats::rnorm(n, 0, 0.5))$coef))
  list(kappa = kappa(X, exact = TRUE), r = stats::cor(x1, x2), coefs = coefs[, 2:3])
}
fits <- list("x2 is almost a copy of x1" = repeated_fits(TRUE), "x2 is unrelated to x1" = repeated_fits(FALSE))

course$show_plot("shaky", function() {
  graphics::plot(fits[[1]]$coefs, pch = 19, cex = 0.5, col = plots$PALETTE[["orange"]], xlab = "coefficient of x1", ylab = "coefficient of x2",
                 main = "300 experiments: only the sum is known well")
  graphics::points(fits[[2]]$coefs, pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]])
  graphics::points(1, 0, pch = 4, cex = 1.8, lwd = 4)
  graphics::legend("topright", bty = "n", cex = 0.8, pch = c(19, 19, 4), col = c(plots$PALETTE[c("orange", "blue")], "black"),
                   legend = c(names(fits), "truth"))
}, width = 6, height = 5.2)
course$show_table(data.frame(
  correlation = sapply(fits, function(f) f$r),
  condition_number = sapply(fits, function(f) f$kappa),
  SD_of_coefficient_1 = sapply(fits, function(f) stats::sd(f$coefs[, 1])),
  SD_of_the_sum = sapply(fits, function(f) stats::sd(rowSums(f$coefs)))))

#' **What you see.** With the near-copy, one experiment may say that $x_1$ has an
#' effect of 2 and $x_2$ of -1, and the next one the opposite. The points lie on a
#' line where the *sum* is about 1. It is the valley of section 5, now
#' with a very gentle slope. The sum itself is known at least as well as in the
#' other version.
#'
#' So predictions survive and single coefficients do not. When does it start to
#' hurt? Dormann et al. (2013) compared many methods on simulated data and found
#' that a correlation of about 0.7 between predictors is where the trouble gets
#' serious.
#'

#' ### Example 3: Why software avoids $\mathbf X^\top\mathbf X$
#'
#' **Goal.** Take two columns that differ only in the seventh digit, and an
#' outcome that is exactly their sum. Solve for the coefficients in two ways:
#' with $(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$ (Module 11), and
#' with the SVD.
#'

#+ example_3
x1 <- stats::rnorm(50)
twins <- cbind(x1, x1 + 1e-7 * stats::rnorm(50))
total <- rowSums(twins)
cat(sprintf("condition number of X %.0e, of X'X about %.0e\n", kappa(twins, exact = TRUE), kappa(twins, exact = TRUE)^2))
cat("through X'X:    ", round(solve(t(twins) %*% twins, t(twins) %*% total, tol = 0), 4), "\n")    # tol = 0: do not refuse
cat("through the SVD:", round(MASS::ginv(twins, tol = 1e-12) %*% total, 4), "\n")

#' **What you see.** The SVD gives 1 and 1. The way through
#' $\mathbf X^\top\mathbf X$ does not.
#'
#' **Why.** Squaring the table squares the condition number:
#' $\kappa(\mathbf X^\top\mathbf X) = \kappa(\mathbf X)^2$. A computer stores about
#' 16 digits, and here the squared number uses up nearly all of them. Our class
#' from Module 11 is fine for learning and for well-behaved designs. For real work use the
#' standard software, which does not form $\mathbf X^\top\mathbf X$.
#'

#' ### What software does with an impossible design
#'
#' The function `MASS::ginv` in the example is the **pseudoinverse**
#' (eq. (16.9)):
#'
#' $$\mathbf X^+ = \mathbf V\mathbf D^{-1}\mathbf U^\top, \qquad \hat{\boldsymbol\beta} = \mathbf X^+\mathbf y$$
#'
#' where $\mathbf D^{-1}$ inverts only the singular values that are not zero. It
#' always gives an answer, even in the valley of section 5: the point of the valley
#' that is closest to zero. We give the impossible design to the pseudoinverse and
#' to a standard regression function.
#'

#+ pseudoinverse
monday_tuesday <- data.frame(y = 5 + 1 * treated + 1 * treated + stats::rnorm(16, 0, 0.5), treated = treated, tuesday = treated)
design <- cbind(1, treated, treated)
cat("pseudoinverse:", round(MASS::ginv(design) %*% monday_tuesday$y, 3), "\n")
cat("stats::lm:    ", round(stats::coef(stats::lm(y ~ treated + tuesday, monday_tuesday)), 3), "\n")

#' **What you see.** The pseudoinverse splits the difference between the days into
#' two equal halves, one for the treatment and one for the day. `lm` picks
#' another point: it gives the whole difference to the treatment and prints `NA`
#' for the day. Neither is a finding, each is a rule for picking one point in the
#' valley. The `NA` is the only sign, and in a pipeline that fits 20,000 genes it
#' is easy to miss: the treatment effect next to it looks perfectly normal.
#' (Python's `statsmodels` gives the two halves and prints a warning.) **Check the
#' rank yourself before you trust a coefficient.**
#'

#' ## 8. Degrees of freedom are ranks
#'
#' Module 11 estimated the noise with
#' $\hat\sigma^2 = \text{RSS}/(n-p)$, where RSS is the residual sum of squares. Why $n - p$ and not $n$? Now we can answer.
#'
#' The fitted values are a shadow, $\hat{\mathbf y} = \mathbf H\mathbf y$, with
#' $\mathbf H = \mathbf X(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top$. So the
#' residuals are $(\mathbf I - \mathbf H)\mathbf y$, a shadow too, on everything
#' the predictors do not reach. If $n$ samples give $n$ free directions and the
#' $p$ predictors use up $p$ of them, $n - p$ are left. That is the rank of
#' $\mathbf I - \mathbf H$. And each free direction adds one squared normal
#' value to the RSS (eq. (16.11)):
#'
#' $$\frac{\text{RSS}}{\sigma^2} = \frac{\mathbf y^\top(\mathbf I - \mathbf H)\,\mathbf y}{\sigma^2} \sim \chi^2_{\,n-p}$$
#'
#' where $\sigma^2$ is the true noise variance and $\chi^2_{n-p}$ the
#' [chi-square distribution](../../../docs/terms/chi-square-distribution.md), which describes the sum of $n - p$ squared standard
#' normal values. We test it with 20 samples and 3 columns, 20,000 times.
#'

#+ degrees_of_freedom
X3 <- cbind(1, matrix(stats::rnorm(40), 20))
H <- X3 %*% solve(t(X3) %*% X3) %*% t(X3)
leftover <- diag(20) - H
sigma <- 2
noise <- matrix(stats::rnorm(20000 * 20, 0, sigma), 20000)          # one experiment per row
rss <- rowSums((noise %*% leftover)^2) / sigma^2

course$show_plot("degrees_of_freedom", function() {
  grid <- seq(0, 45, length.out = 300)
  graphics::hist(rss, breaks = 70, freq = FALSE, border = "white", col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.5),
                 xlab = "RSS / sigma squared", main = "Three columns use up three directions")
  graphics::lines(grid, stats::dchisq(grid, 17), col = plots$PALETTE[["red"]], lwd = 2)
  graphics::lines(grid, stats::dchisq(grid, 20), lty = 2, lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, pch = c(15, NA, NA), lty = c(NA, 1, 2), lwd = 2,
                   col = c(plots$PALETTE[c("blue", "red")], "black"),
                   legend = c("20,000 simulated experiments", "chi-square with 17 degrees of freedom", "chi-square with 20"))
}, width = 7, height = 4)
cat(sprintf("rank of I - H: %d;  mean of RSS / sigma squared: %.2f\n", qr(leftover)$rank, mean(rss)))

#' **What you see.** The simulated values follow the curve for 17, not for 20.
#' Their mean is 17, so dividing the RSS by 17 gives the right variance on average.
#' **[Degrees of freedom](../../../docs/terms/degrees-of-freedom.md) count the directions that are still free.** (The true
#' means do not appear in the code because $\mathbf I - \mathbf H$ removes them.)
#'

#' ## 9. Which tool for which question?
#'
#' | Question | Tool |
#' |---|---|
#' | Do two genes move together? | the angle between centred arrows (correlation) |
#' | How much of $y$ do these predictors explain? | the shadow (projection) |
#' | In which direction do the samples vary most? | the eigenvectors of $\mathbf S$, or the SVD |
#' | Can this design answer my question? | the rank |
#' | Can it answer it *well*? | the condition number, the correlation between predictors |
#' | Which few patterns make up this table? | the SVD, first layers |
#'
#' ## What to take away
#'
#' 1. Correlation is the cosine of an angle. Regression is a shadow. $R^2$ is the
#'    shadow's share of the squared length.
#' 2. An eigenvector is a direction that a matrix only stretches. For a
#'    covariance matrix it is an axis of the cloud.
#' 3. With few samples, work with the small samples-by-samples matrix.
#' 4. If the rank is too low, the design cannot answer the question, even when
#'    the software prints a number.
#' 5. The SVD writes a table as a sum of simple layers. The first $k$ layers are
#'    the best possible approximation of rank $k$.
#' 6. Nearly equal columns give wild coefficients with a stable sum.
#' 7. Degrees of freedom are the rank of what is left.
#'
#' ## Sources
#'
#' - Alter O, Brown PO, Botstein D (2000). Singular value decomposition for genome-wide expression data processing and modeling. *PNAS* 97(18):10101-10106. [doi](https://doi.org/10.1073/pnas.97.18.10101)
#' - Dormann CF, et al. (2013). Collinearity: a review of methods to deal with it and a simulation study evaluating their performance. *Ecography* 36(1):27-46. [doi](https://doi.org/10.1111/j.1600-0587.2012.07348.x)
#' - Eckart C, Young G (1936). The approximation of one matrix by another of lower rank. *Psychometrika* 1(3):211-218. [doi](https://doi.org/10.1007/BF02288367)
#' - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
#' - Schafer J, Strimmer K (2005). A shrinkage approach to large-scale covariance matrix estimation and implications for functional genomics. *Statistical Applications in Genetics and Molecular Biology* 4(1):32. [doi](https://doi.org/10.2202/1544-6115.1175)
#'
#' **Next:** [Module 17 PCA](17_pca.nb.html).
#'
