#' ---
#' title: "Module 19 - Batch effects and unwanted variation"
#' output: html_notebook
#' ---
#'

#' # Module 19: Batch effects and unwanted variation
#'
#' **Curriculum link:** Topic 19, equations (19.1)-(19.6)
#' ([Topic 19](../../../docs/topics/topic-19-batch-effects-and-unwanted-variation.md))
#' **Assumes:** `11`, `16`, `17`.
#' **Reading order:** step 32 of 74, about 90 minutes.
#'
#' **Next:** [Case study C1 Audit a confounded, pseudoreplicated experiment](../case_studies/C1_design_audit.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 17 the second component of our table was not
#' biology. It was the day on which a sample was processed. Module 16 showed the
#' worst case: when all controls run on Monday and all treated samples on
#' Tuesday, no method can tell the treatment from the day.
#'
#' Most experiments lie between "no problem" and "hopeless". Samples are
#' processed in groups, called **batches**: another day, another chip, another
#' person. Each batch shifts the measurements a little. This is a **[batch
#' effect](../../../docs/terms/batch-effect.md)**. Leek et al. (2010) argue from published studies and their own
#' analyses that such effects are widespread. They warn that wrong conclusions
#' follow when the batch goes together with the outcome of interest.
#'
#' This module shows what a batch does to a test, which repairs work, and which
#' popular repair makes the p-values too small.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | what a batch does to a gene, eq. (19.1) | |
#' | seeing it: components against known variables | the `pca` function of Module 17 |
#' | when a design can be repaired, eq. (19.3) | rank and [VIF](../../../docs/terms/variance-inflation-factor.md) |
#' | the batch in the model, eq. (19.4) | one regression per gene, all at once |
#' | correcting the table for pictures, eq. (19.2) | a function built by hand |
#' | why testing a corrected table is a trap | counting false positives |
#' | batches nobody wrote down, eqs. (19.5)-(19.6) | the SVD again |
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

course$setup("19_batch_effects")
set.seed(19)

#' ## 1. What a batch does
#'
#' A batch can do two things to a gene: shift all its values, and make them more or
#' less noisy. For gene $g$, sample $j$ and batch $i$ (eq. (19.1)):
#'
#' $$Y_{ijg} = \alpha_g + x_j\,\beta_g + \gamma_{ig} + \delta_{ig}\,\varepsilon_{ijg}$$
#'
#' | Symbol | Meaning |
#' |---|---|
#' | $\alpha_g$ | the usual level of gene $g$ |
#' | $x_j$ | 1 if sample $j$ is treated, otherwise 0 |
#' | $\beta_g$ | the treatment effect, which we want to know |
#' | $\gamma_{ig}$ (gamma) | the shift that batch $i$ gives to gene $g$ |
#' | $\delta_{ig}$ (delta) | how much noisier batch $i$ makes gene $g$ |
#' | $\varepsilon_{ijg}$ | ordinary noise |
#'
#' The shift is different for every gene. That is why dividing by the
#' [library size](../../../docs/terms/library-size.md) (Module 20) does not remove it.
#'
#' We simulate 1,000 genes in 24 samples, three batches of eight. The treatment
#' raises the first 100 genes by 1 and does nothing to the other 900. The
#' experiment is not perfectly planned: batch 1 has 7 treated samples and 1 control,
#' batch 2 has 4 and 4, batch 3 has 1 and 7.
#'

#+ one_gene
n_genes <- 1000
n_samples <- 24
batch <- rep(1:3, each = 8)
treated <- c(rep(1, 7), 0, rep(1, 4), rep(0, 4), 1, rep(0, 7))
effect <- ifelse(seq_len(n_genes) <= 100, 1, 0)

level <- stats::rnorm(n_genes, 8, 2)
shift <- matrix(stats::rnorm(3 * n_genes), 3)                 # one shift per batch and gene
noisier <- matrix(stats::runif(3 * n_genes, 0.7, 1.4), 3)

# One experiment (eq. (19.1)): samples in rows, genes in columns.
measure <- function(treated) {
  noise <- matrix(stats::rnorm(n_samples * n_genes, 0, 0.5), n_samples)
  matrix(level, n_samples, n_genes, byrow = TRUE) + outer(treated, effect) + shift[batch, ] + noisier[batch, ] * noise
}

Y <- measure(treated)

fooled <- 100 + which.max(shift[1, 101:1000] - shift[3, 101:1000])    # an unchanged gene that batch 1 raises and batch 3 lowers
sample_colours <- plots$PALETTE[c("blue", "red")][treated + 1]
course$show_plot("one_gene", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(Y[, fooled], pch = 19, col = sample_colours, xlab = "sample, in the order of processing (red: treated)", ylab = "log expression",
                 main = "One gene that the treatment does not change")
  for (i in 1:3) graphics::segments(8 * i - 7.4, mean(Y[batch == i, fooled]), 8 * i + 0.4, mean(Y[batch == i, fooled]), lwd = 2)
  graphics::plot(jitter(treated, 0.3), Y[, fooled], pch = 19, col = sample_colours, xlim = c(-0.5, 1.5), xaxt = "n", xlab = "", ylab = "log expression",
                 main = "The same values, batch forgotten")
  graphics::axis(1, at = 0:1, labels = c("control", "treated"))
  for (t in 0:1) graphics::segments(t - 0.2, mean(Y[treated == t, fooled]), t + 0.2, mean(Y[treated == t, fooled]), lwd = 2)
}, width = 12, height = 4.2)

#' **What you see.** Left: the gene has three levels, one per batch (black lines).
#' Within a batch, red and blue are mixed. Right: we forget the batches and
#' compare treated with control. Now there is a clear difference, and it is false.
#' The gene is low in batch 3, and batch 3 holds seven controls but only one treated
#' sample. The batch is a **[confounder](../../../docs/terms/confounder.md)** (Module 32).
#'

#' ## 2. Look before you test
#'
#' One gene tells little. The [PCA](../../../docs/terms/principal-component-analysis.md) shows the whole table, and the $R^2$ table
#' of Module 17 gives names to the components.
#'

#+ look_first
# R squared of a one-way ANOVA: how much of `values` the groups explain.
share_explained <- function(values, groups) {
  fitted <- stats::ave(values, groups)
  sum((fitted - mean(values))^2) / sum((values - mean(values))^2)
}

# PC1 against PC2: shape shows the batch, colour the treatment.
batch_plot <- function(table, title, with_legend = FALSE) {
  result <- decompose$pca(table)
  graphics::plot(result$scores[, 1:2], pch = c(19, 15, 17)[batch], col = sample_colours, main = title,
                 xlab = sprintf("PC1 (%.0f%%)", 100 * result$share[1]), ylab = sprintf("PC2 (%.0f%%)", 100 * result$share[2]))
  if (with_legend) graphics::legend("top", bty = "n", pch = c(19, 15, 17), legend = paste("batch", 1:3))
}

raw <- decompose$pca(Y)
named <- rbind(batch = apply(raw$scores[, 1:4], 2, share_explained, groups = batch),
               treated = apply(raw$scores[, 1:4], 2, share_explained, groups = treated))
colnames(named) <- paste0("PC", 1:4)
course$show_plot("look_first", function() {
  graphics::par(mfrow = c(1, 2))
  batch_plot(Y, "Three clusters: the batches", with_legend = TRUE)
  plots$heatmap(named, colours = c("white", "#fc9272", "#cb181d"), zlim = c(0, 1), annotate = TRUE, main = "Share of each component explained")
}, width = 12, height = 4.4)

#' **What you see.** The samples form three clusters, and the clusters are the
#' batches (shapes). The table says the same in numbers: the batch explains nearly
#' all of PC1 and PC2. The treatment seems to explain a part of them too, but only
#' because it goes together with the batch. Its own pattern comes third, in PC3,
#' where a plot of the first two components would never show it.
#'

#' ## 3. Can this design be repaired?
#'
#' Count the samples in each combination of batch and treatment. Then check the
#' [design matrix](../../../docs/terms/design-matrix.md) with a column of ones, the treatment $\mathbf A$ and the batch
#' columns $\mathbf B$ (eq. (19.3)):
#'
#' $$\mathbf X = [\,\mathbf 1\ \ \mathbf A\ \ \mathbf B\,]$$
#'
#' If $\mathbf A$ can be built from the other columns, the rank is too low, and the
#' treatment effect cannot be found (Module 16). If it can *almost* be built, the
#' effect can be found, but less precisely. The price is the **[variance](../../../docs/terms/variance.md) inflation
#' factor** of Module 11: $\text{VIF} = 1/(1 - R^2)$, with $R^2$ from predicting the
#' treatment by the batch. The [standard error](../../../docs/terms/standard-error.md) grows by $\sqrt{\text{VIF}}$.
#'

#+ three_designs
# Columns: ones, treatment, batch 2, batch 3 (eq. (19.3)).
design_with_batch <- function(treated) cbind(1, treated, as.numeric(batch == 2), as.numeric(batch == 3))

balanced <- rep(c(0, 1), 12)
hopeless <- as.numeric(batch == 1)
designs <- list(balanced = balanced, ours = treated, hopeless = hopeless)
course$show_plot("three_designs", function() {
  graphics::par(mfrow = c(1, 3), mar = c(5, 5, 4, 2))
  for (name in names(designs)) {
    t <- designs[[name]]
    counts <- unclass(table(factor(t, 0:1, c("control", "treated")), paste("batch", batch)))
    rank <- qr(design_with_batch(t))$rank
    price <- if (rank == 4) sprintf("SE x %.2f", sqrt(1 / (1 - share_explained(t, batch)))) else "no answer"
    plots$heatmap(counts, colours = c("white", "#6baed6", "#2171b5"), zlim = c(0, 10), annotate = TRUE, number_format = "%.0f",
                  main = sprintf("%s: rank %d of 4, %s", name, rank, price))
  }
}, width = 14, height = 3.4)

#' **What you see.** In the balanced design the batch costs nothing. In ours the
#' standard error is about a quarter larger than it had to be. In the third design each batch
#' has only one kind of sample, and the rank is 3 of 4. The treatment is the
#' same thing as "batch 1". No software can repair this.
#'
#' This table takes one minute to make, before the experiment. Spread the
#' treatments evenly over the batches, and the rest of this module becomes easy.
#'

#' ### Example 1: The price of an uneven design
#'
#' **Goal.** In a study the batch predicts 80% of the treatment ($R^2 = 0.8$). How
#' much larger is the standard error? How many times more samples would make up
#' for it?
#'

#+ example_1
vif <- 1 / (1 - 0.8)
cat(sprintf("VIF %.1f;  standard error x %.2f;  samples needed x %.1f\n", vif, sqrt(vif), vif))

#' **What you see.** The standard error is 2.24 times larger, and five times as many
#' samples would be needed.
#'
#' **Why.** Only the part of the treatment that the batch does *not* predict can
#' teach us something. That is 20% here. The standard error falls with the square
#' root of the number of samples, so the factor for samples is the VIF itself.
#'

#' ## 4. For testing: put the batch into the model
#'
#' We know the batch, so we can let the regression compare treated and control
#' samples *within* batches. We add one column per batch (eq. (19.4)):
#'
#' $$\mathbb E[Y_g] = \beta_{0g} + \beta_{1g}\,\text{treated} + \sum_b \gamma_{bg}\,\mathbb 1\{\text{batch} = b\}$$
#'
#' where $\mathbb 1\{\cdot\}$ is 1 when the statement is true and 0 otherwise. The
#' design matrix is the same for all genes, so 1,000 regressions are a
#' single matrix calculation (Module 11).
#'

#+ fit_every_gene
# Saved in the course library as biostat/models.R
# The same linear model for every gene, all at once.
#   Y       samples x genes
#   X       design matrix, one row per sample
#   column  the coefficient to test
# Returns a data frame with one row per gene: estimate, se, t, p.
fit_every_gene <- function(Y, X, column = 2) {
  xtx_inverse <- solve(t(X) %*% X)
  coefs <- xtx_inverse %*% t(X) %*% Y                               # one column of coefficients per gene
  df <- nrow(X) - ncol(X)
  sigma2 <- colSums((Y - X %*% coefs)^2) / df
  se <- sqrt(sigma2 * xtx_inverse[column, column])
  t_value <- coefs[column, ] / se
  data.frame(estimate = coefs[column, ], se = se, t = t_value, p = 2 * stats::pt(abs(t_value), df, lower.tail = FALSE))
}

#+ batch_in_the_model
# Share of the unchanged genes, and of the changed genes, with p < 0.05.
scores_of_a_test <- function(p) {
  c(false_positives_should_be_0.05 = mean(p[-(1:100)] < 0.05), real_changes_found = mean(p[1:100] < 0.05))
}
design_without_batch <- function(treated) cbind(1, treated)

Y_balanced <- measure(balanced)
p_values <- list(
  "balanced design, batch ignored" = models$fit_every_gene(Y_balanced, design_without_batch(balanced))$p,
  "balanced design, batch in the model" = models$fit_every_gene(Y_balanced, design_with_batch(balanced))$p,
  "our design, batch ignored" = models$fit_every_gene(Y, design_without_batch(treated))$p,
  "our design, batch in the model" = models$fit_every_gene(Y, design_with_batch(treated))$p)
course$show_table(as.data.frame(t(sapply(p_values, scores_of_a_test))), digits = 2)

course$show_plot("batch_in_the_model", function() {
  graphics::par(mfrow = c(1, 4))
  for (name in names(p_values)) {
    graphics::hist(p_values[[name]][-(1:100)], breaks = 20, freq = FALSE, border = "white", ylim = c(0, 7), xlab = "p-value, unchanged genes",
                   col = plots$PALETTE[[if (grepl("in the model", name)) "blue" else "red"]], main = name)
    graphics::abline(h = 1, lty = 2)
  }
}, width = 15, height = 3.8)

#' **What you see.** Ignoring the batch does two different kinds of damage.
#'
#' - **Balanced design:** hardly any false positives, but many real changes are missed. The
#'   batch shifts go into the noise, so every standard error is too large. The
#'   [p-values](../../../docs/terms/p-value.md) pile up near 1.
#' - **Our uneven design:** a large share of the unchanged genes look changed, as
#'   the gene in section 1 did.
#'
#' With the batch in the model the p-values are flat again, and nearly all real
#' changes are found in both designs. When the batch is known, this is the repair
#' to use for testing.
#'

#' ## 5. For pictures: correct the table
#'
#' A PCA or a heatmap has no place for a batch column. For those we need a
#' corrected table. Fit the model of section 4, take out the batch shift, bring the
#' noise of every batch to the same size, and put everything else back (eq.
#' (19.2)):
#'
#' $$Y^*_{ijg} = \frac{\hat\sigma_g}{\hat\delta_{ig}}\big(Y_{ijg} - \hat\alpha_g - x_j\hat\beta_g - \hat\gamma_{ig}\big) + \hat\alpha_g + x_j\hat\beta_g$$
#'
#' The hats mark estimates. $\hat\sigma_g$ is the overall noise of gene $g$ and
#' $\hat\delta_{ig}$ its noise in batch $i$. The bracket is the [residual](../../../docs/terms/residual.md).
#'
#' This is the core of **ComBat** (Johnson et al. 2007). With few samples per batch the shifts and noise
#' levels of a single gene are poorly known. ComBat therefore pulls
#' them towards the average over all genes ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), Module 33). Our version
#' leaves this step out.
#'
#' Note the term $x_j\hat\beta_g$: the treatment is in the model. What if we forget
#' it?
#'

#+ remove_batch
# Saved in the course library as biostat/decompose.R
# A corrected samples x genes table (eq. (19.2), without ComBat's shrinkage).
#   batch  the batch of every sample
#   keep   columns to protect, such as the treatment. NULL protects nothing.
remove_batch <- function(Y, batch, keep = NULL) {
  batches <- unique(batch)
  wanted <- cbind(rep(1, nrow(Y)), keep)
  shifts <- sapply(batches[-1], function(b) as.numeric(batch == b))
  shifts <- base::scale(shifts, center = TRUE, scale = FALSE)       # centred, so that the overall mean stays in `wanted`
  X <- cbind(wanted, shifts)
  coefs <- solve(t(X) %*% X, t(X) %*% Y)
  residuals <- Y - X %*% coefs
  overall <- apply(residuals, 2, stats::sd)
  for (b in batches) {
    own <- apply(residuals[batch == b, , drop = FALSE], 2, stats::sd)
    residuals[batch == b, ] <- t(t(residuals[batch == b, , drop = FALSE]) * overall / own)
  }
  wanted %*% coefs[seq_len(ncol(wanted)), , drop = FALSE] + residuals
}

#+ corrected_pictures
protected <- decompose$remove_batch(Y, batch, keep = treated)
unprotected <- decompose$remove_batch(Y, batch)

course$show_plot("corrected_pictures", function() {
  graphics::par(mfrow = c(1, 3))
  batch_plot(Y, "before", with_legend = TRUE)
  batch_plot(protected, "corrected, treatment protected")
  batch_plot(unprotected, "corrected, treatment forgotten")
}, width = 15, height = 4.6)

# Treated minus control, averaged over the 100 changed genes (truth: 1).
mean_effect <- function(table) mean((colMeans(table[treated == 1, ]) - colMeans(table[treated == 0, ]))[1:100])

course$show_table(data.frame(mean_effect_of_the_100_changed_genes = c(mean_effect(protected), mean_effect(unprotected)),
                             row.names = c("treatment protected (truth 1)", "treatment forgotten (truth 1)")), digits = 2)

#' **What you see.** Before, the three batches are apart. After the correction
#' with the treatment protected, the batches (shapes) are mixed and the colours
#' separate. When we forget the treatment, a part of it is removed together with
#' the batch, because the two overlap: the effect shrinks from 1 to well below 1.
#'

#' ## 6. The trap: testing the corrected table
#'
#' The middle picture looks perfect. It is tempting to hand this clean table to
#' a simple [t-test](../../../docs/terms/t-test.md). Compare the false positives with those of section 4.
#'

#+ the_trap
p_model <- models$fit_every_gene(Y, design_with_batch(treated))$p
p_corrected <- models$fit_every_gene(protected, design_without_batch(treated))$p
balanced_corrected <- decompose$remove_batch(Y_balanced, batch, keep = balanced)
p_balanced <- models$fit_every_gene(balanced_corrected, design_without_batch(balanced))$p
course$show_table(as.data.frame(rbind("our design: batch in the model" = scores_of_a_test(p_model),
                                      "our design: test the corrected table" = scores_of_a_test(p_corrected),
                                      "balanced design: test the corrected table" = scores_of_a_test(p_balanced))), digits = 2)

course$show_plot("the_trap", function() {
  bins <- seq(0, 1, 0.05)
  heights <- sapply(list(p_model, p_corrected), function(p) graphics::hist(p[-(1:100)], breaks = bins, plot = FALSE)$density)
  graphics::matplot(bins, rbind(heights, heights[20, ]), type = "s", lty = 1, lwd = 2, col = plots$PALETTE[c("blue", "red")], ylim = c(0, max(heights)),
                    xlab = "p-value of the 900 unchanged genes", ylab = "density", main = "The corrected table forgets what the correction cost")
  graphics::abline(h = 1, lty = 2)
  graphics::legend("topright", bty = "n", lwd = 2, col = plots$PALETTE[c("blue", "red")], legend = c("batch in the model", "t-test on the corrected table"))
}, width = 7, height = 4.2)

#' **What you see.** In our uneven design the t-test on the corrected table gives far more
#' than 5% false positives. In the balanced design it stays close to 5%, a little
#' above, because the t-test does not know that the correction used up two degrees
#' of freedom.
#'
#' Why? The batch shifts were *estimated*, and in an uneven design they are hard
#' to tell from the treatment. That uncertainty is the VIF of section 3. The
#' corrected table does not carry it along. The t-test sees 24 clean samples and is
#' too sure.
#'
#' Nygaard et al. (2016) describe this trap: when the groups are spread unevenly over
#' the batches, protecting the group and then testing the corrected data gives
#' exaggerated confidence and false discoveries. **Correct the table
#' for pictures. Put the batch in the model for tests.**
#'

#' ## 7. When nobody wrote the batch down
#'
#' Sometimes the lab notes are lost. But a batch moves hundreds of genes
#' together, and such a joint movement can be found with the [SVD](../../../docs/terms/eigenvalue-and-singular-value.md). Where should
#' we look? There are three ideas.
#'
#' **In the residuals.** Fit only the treatment. What is left over contains
#' the batch. Take its strongest patterns over the samples (eq. (19.5)):
#'
#' $$\mathbf R = \mathbf Y - \hat{\mathbf Y}_{\text{treatment}} = \mathbf U\mathbf D\mathbf V^\top$$
#'
#' **In the genes that carry those patterns.** Use the residuals only to *choose*
#' genes: the ones in which the patterns are strongest. Then go back to the
#' original values of these genes and take *their* strongest patterns. This is
#' the idea of **surrogate variable analysis**, SVA (Leek and Storey 2007).
#'
#' **In control genes.** Take genes that the treatment surely does not touch.
#' Whatever moves them is unwanted (eq. (19.6)). With $\mathbf Y_{\text{ctl}}$ the
#' columns of these genes:
#'
#' $$\mathbf Y_{\text{ctl}} = \mathbf W\boldsymbol\alpha + \text{noise}, \qquad \hat{\mathbf W}\ \text{from the SVD of } \mathbf Y_{\text{ctl}}$$
#'
#' In each case the first two columns of $\mathbf U$ go into the model in place of
#' the batch. Two, because three batches differ in two ways. We take genes 901 to
#' 1,000 as the controls.
#'

#+ found_batches
# The first k patterns over the samples of a centred table.
strongest_patterns <- function(table, k = 2) svd(scale(table, center = TRUE, scale = FALSE))$u[, 1:k]

residuals_of_treatment <- function(Y, treated) {
  X <- design_without_batch(treated)
  Y - X %*% solve(t(X) %*% X, t(X) %*% Y)
}

# The idea of SVA: choose genes in the residuals, take patterns from the original values.
patterns_like_sva <- function(Y, treated, n_chosen = 200) {
  residuals <- residuals_of_treatment(Y, treated)
  strength <- colSums((t(strongest_patterns(residuals)) %*% residuals)^2)          # per gene
  strongest_patterns(Y[, order(-strength)[1:n_chosen]])
}

three_ideas <- function(Y, treated) {
  list("residuals" = strongest_patterns(residuals_of_treatment(Y, treated)), "chosen genes (SVA idea)" = patterns_like_sva(Y, treated),
       "control genes" = strongest_patterns(Y[, 901:1000]))
}

shown <- three_ideas(Y, treated)
course$show_plot("found_batches", function() {
  graphics::par(mfrow = c(1, 3))
  for (name in names(shown)) {
    graphics::matplot(1:n_samples, shown[[name]], type = "o", pch = 19, lty = 1, col = plots$PALETTE[c("blue", "orange")], ylim = c(-0.6, 0.6),
                      xlab = "sample (dotted lines: the lost batch borders)", ylab = "pattern", main = paste("patterns from the", name))
    graphics::abline(v = c(8.5, 16.5), lty = 3)
    graphics::legend("topright", bty = "n", pch = 19, col = plots$PALETTE[c("blue", "orange")], legend = c("pattern 1", "pattern 2"))
  }
}, width = 15, height = 4.2)

rows <- list()
experiments <- list(balanced = list(Y = Y_balanced, treated = balanced), our = list(Y = Y, treated = treated))
for (name in names(experiments)) {
  one <- experiments[[name]]
  unwanted <- c(list(nothing = NULL), three_ideas(one$Y, one$treated), list("the true batch" = design_with_batch(one$treated)[, 3:4]))
  for (what in names(unwanted)) {
    p <- models$fit_every_gene(one$Y, cbind(design_without_batch(one$treated), unwanted[[what]]))$p
    rows[[paste0(name, " design: ", what)]] <- scores_of_a_test(p[1:900])          # the control genes are not tested
  }
}
course$show_table(as.data.frame(do.call(rbind, rows)), digits = 2)

#' **What you see.** All three find patterns that jump at the lost borders. But the
#' table separates them.
#'
#' - **Balanced design:** all three work about as well as knowing the batch.
#' - **Our uneven design:** the patterns from the residuals *fail*. They are even
#'   worse than adding nothing. The reason is in the recipe. Residuals are what is
#'   left after the treatment, so these patterns stand at a right angle to it. They
#'   cannot take away the part of the batch that looks like the treatment. They
#'   only make the noise smaller, and the false effects look more certain.
#' - The other two go back to original values, so their patterns may overlap with
#'   the treatment. They bring the false positives back to about 5%.
#'
#' Leek and Storey (2007) give the same reason for building SVA the way they did.
#' (The real method also tests how many patterns there are and how many genes
#' carry each.) Control genes are the idea of Gagnon-Bartsch and Speed (2012). That
#' method stands or falls with the controls: if the treatment does change them, a
#' part of its effect is removed.
#'

#' ### Example 2: Did we find the batch?
#'
#' **Goal.** The lab notes turn up after all. How much of each found pattern does
#' the true batch explain?
#'

#+ example_2
for (name in names(shown)) {
  cat(sprintf("%-25s pattern 1: %.2f  pattern 2: %.2f\n", name, share_explained(shown[[name]][, 1], batch), share_explained(shown[[name]][, 2], batch)))
}

#' **What you see.** The patterns from the chosen genes and from the control genes
#' are almost completely the batch. The second pattern from the residuals is not.
#'
#' **Why.** There the treatment was taken out first, and with it a piece of the batch.
#' When you use found patterns, compare them with everything the lab did write
#' down: date, operator, position, quality measures.
#'

#' ## 8. What to do when
#'
#' | Situation | For testing | For pictures and [clustering](../../../docs/terms/clustering.md) |
#' |---|---|---|
#' | not measured yet | spread the treatments evenly over the batches | |
#' | batch known | batch in the model | corrected table, treatment protected |
#' | batch unknown, good control genes | patterns from the controls in the model | the same patterns |
#' | batch unknown, no controls | SVA; compare its variables with the lab notes | |
#' | batch and treatment are the same | no answer: say so and repeat the experiment | |
#'
#' ## What to take away
#'
#' 1. A batch shifts every gene by its own amount. Normalising the whole sample does
#'    not remove it.
#' 2. Plot the components and give them names before any test.
#' 3. Tabulate batch against treatment. If every batch holds only one kind of
#'    sample, the experiment cannot answer the question.
#' 4. Ignoring a batch hides real changes in a balanced design and invents changes in
#'    an uneven one.
#' 5. The batch goes into the model for tests. A corrected table is for pictures.
#' 6. A correction must know the treatment, or it removes a part of it.
#' 7. Hidden batches can be found. Patterns taken only from the residuals cannot
#'    repair an uneven design; SVA and control genes can.
#'
#' ## Sources
#'
#' - Gagnon-Bartsch JA, Speed TP (2012). Using control genes to correct for unwanted variation in microarray data. *Biostatistics* 13(3):539-552. [doi](https://doi.org/10.1093/biostatistics/kxr034)
#' - Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 8(1):118-127. [doi](https://doi.org/10.1093/biostatistics/kxj037)
#' - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
#' - Leek JT, Storey JD (2007). Capturing heterogeneity in gene expression studies by surrogate variable analysis. *PLoS Genetics* 3(9):1724-1735. [doi](https://doi.org/10.1371/journal.pgen.0030161)
#' - Nygaard V, Rodland EA, Hovig E (2016). Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses. *Biostatistics* 17(1):29-39. [doi](https://doi.org/10.1093/biostatistics/kxv027)
#'
#' **Next:** [Case study C1 Audit a confounded, pseudoreplicated experiment](../case_studies/C1_design_audit.nb.html).
#'
