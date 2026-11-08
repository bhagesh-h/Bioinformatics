#' ---
#' title: "Module 02 - Data structures and measurement scales"
#' output: html_notebook
#' ---
#'

#' # Module 02: Data structures and measurement scales
#'
#' **Curriculum link:** `stats.md` -> Topic 2, equations (2.1)-(2.7)
#' ([Topic 2](../../../stats.md#topic-2-data-structures-and-measurement-scales))
#' **Assumes:** `01`, `F3`.
#'
#' **Next:** [Module 03 Exploratory data analysis](03_exploratory_data_analysis.nb.html).
#'
#' ## Where we are
#'
#' Module 01 decided what to estimate and from which units. This module looks
#' at the data the experiment then produces. Two questions come first, before
#' any plot or test. How are the numbers laid out, and can a label end up
#' attached to the wrong sample? And what *kind* of numbers are they: counts,
#' fractions, intensities, shares? The kind decides the scale to work on and,
#' later, the model.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the assay triple (counts + sample table + feature table) and eq. (2.1) | an object that checks its own data, and `stop()` |
#' | wide and long tables | building a long table from a matrix; `merge` and `tapply` |
#' | support (the set of possible values) decides the model | an annotation strip for heatmaps |
#' | [log transform](../../../glossary.md#log-transform) with a pseudocount and its [variance](../../../glossary.md#variance), eqs. (2.2)-(2.3) | the delta method checked by simulation |
#' | [beta and M-values](../../../glossary.md#beta-value-and-m-value), eq. (2.4); arcsinh, eq. (2.5) | a `transforms` library file |
#' | [compositional](../../../glossary.md#compositional-data) closure, eqs. (2.6)-(2.7) | row sums and proportions |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
distributions <- course$library("distributions")   # course library
plots <- course$library("plots")

course$setup("02_data_structures_and_scales")
set.seed(11)

#' ## 1. The assay triple and the alignment contract
#'
#' Omics data come as three tables that belong together: the **assay**
#' $\mathbf Y$ (features x samples, for example genes x samples of read
#' counts), the **sample table** $\mathbf C$ (one row per sample: condition,
#' batch, donor) and the **feature table** $\mathbf R$ (one row per gene).
#' They must line up (eq. (2.1)):
#'
#' $$\text{colnames}(\mathbf{Y}) = \text{rownames}(\mathbf{C}), \qquad \text{rownames}(\mathbf{Y}) = \text{rownames}(\mathbf{R})$$
#'
#' where colnames and rownames are the column and row names. If someone sorts
#' the sample table without reordering the assay, every label attaches to the
#' wrong sample and the code still runs. First, the accident itself.
#'
#' | R | Meaning |
#' |---|---|
#' | `matrix(values, nrow = 6, dimnames = list(rows, cols))` | a matrix with row and column names |
#' | `identical(colnames(a), rownames(b))` | are the names identical and in the same order? |
#' | `table[order(table$batch), ]` | reorder the rows by a column |
#' | `table[names, ]` | the rows with these names, in this order |

#+ accident
genes <- paste0("GENE", 0:5)
samples <- paste0("S", 0:7)
counts <- matrix(stats::rpois(48, 50), nrow = 6, dimnames = list(genes, samples))
sample_table <- data.frame(condition = rep(c("ctrl", "trt"), each = 4),
                           batch = rep(c("b1", "b1", "b2", "b2"), 2), row.names = samples)

cat("contract holds:", identical(colnames(counts), rownames(sample_table)), "\n")
sorted_table <- sample_table[order(sample_table$batch), ]       # the classic spreadsheet accident
cat("after sorting the sample table by batch:", identical(colnames(counts), rownames(sorted_table)), "\n")
cat("label now in position 3:", sorted_table$condition[3],
    "  true label of S2:", sample_table["S2", "condition"], "\n")

#' **What you see.** After sorting, the check fails, and anything that pairs
#' columns with rows by *position* would analyse sample S2 with a wrong label.
#'
#' The safe habit is to keep the three tables in one object that checks the
#' contract every time it is made, and to select samples **by name**. That is
#' what Bioconductor's `SummarizedExperiment` does. Our `new_assay` is a
#' small version of it, and the bioinformatics modules use it.
#'
#' One new piece of R: `stop("...")` halts with an error message, the right
#' reaction when data break a rule, because a loud failure is better than a
#' silently wrong answer.

#+ assay_class
# Saved in the course library as biostat/assay.R
# An assay (features x samples matrix) with its sample and feature tables.
# The contract of eq. (2.1) is checked when the object is made: the assay's
# column names must equal the sample table's row names, and its row names the
# feature table's row names, in the same order.
new_assay <- function(values, samples, features = NULL) {
  if (is.null(features)) features <- data.frame(row.names = rownames(values))
  if (!identical(colnames(values), rownames(samples))) {
    stop("assay columns and sample table rows differ: match them by name first")
  }
  if (!identical(rownames(values), rownames(features))) {
    stop("assay rows and feature table rows differ: match them by name first")
  }
  assay <- list(values = values, samples = samples, features = features,
                n_samples = ncol(values), n_features = nrow(values))
  class(assay) <- "assay"
  assay
}

# A new assay with only these samples, in this order.
assay_select_samples <- function(assay, names) {
  new_assay(assay$values[, names, drop = FALSE], assay$samples[names, , drop = FALSE],
            assay$features)
}

# A new assay with only these features, in this order.
assay_select_features <- function(assay, names) {
  new_assay(assay$values[names, , drop = FALSE], assay$samples,
            assay$features[names, , drop = FALSE])
}

#' The constructor refuses the scrambled table and accepts it once it is
#' matched by name. `tryCatch(expression, error = function(e) ...)` catches
#' the error so we can print it instead of stopping the notebook;
#' `conditionMessage(e)` is its text. `drop = FALSE` keeps a one-column
#' selection as a table instead of turning it into a plain vector.

#+ use_assay
experiment <- new_assay(counts, sample_table)
cat("assay:", experiment$n_features, "features x", experiment$n_samples, "samples\n")

tryCatch(new_assay(counts, sorted_table),
         error = function(e) cat("refused:", conditionMessage(e), "\n"))

fixed <- new_assay(counts, sorted_table[colnames(counts), ])
cat("matched by name: accepted,", fixed$n_samples, "samples\n")
treated_names <- rownames(experiment$samples)[experiment$samples$condition == "trt"]
treated_only <- assay_select_samples(experiment, treated_names)
cat("treated samples only:", colnames(treated_only$values), "\n")

#' **What you see.** The scrambled table is refused with a clear message;
#' matched by name, it is accepted. Selecting the treated samples keeps the
#' assay and the sample table in step automatically.
#'
#' A heatmap of the assay is the usual first look at such data, with the
#' sample table drawn as coloured strips underneath, aligned sample by
#' sample. The strip is a small library function, used again under the
#' clustered heatmaps of Topics 18 and 20. Its x-axis leaves the same room on
#' the right as `plots$heatmap` does for its colour key, so the columns line
#' up.

#+ annotation_strip
# Saved in the course library as biostat/plots.R
# One row of coloured boxes, one per heatmap column, for a label such as
# condition or batch. Returns the colour used for each label.
annotation_strip <- function(labels, colours = NULL, name = "", key_space = 1.1) {
  levels <- unique(labels)
  if (is.null(colours)) colours <- c("#2166ac", "#b2182b", "#1b7837", "#e08214", "#762a83", "#636363")
  lookup <- stats::setNames(colours[(seq_along(levels) - 1) %% length(colours) + 1], levels)
  n <- length(labels)
  graphics::plot(NA, xlim = c(0.5, n + 0.5 + key_space), ylim = c(0, 1), axes = FALSE,
                 xlab = "", ylab = "", xaxs = "i")
  graphics::rect((1:n) - 0.5, 0, (1:n) + 0.5, 1, col = lookup[labels], border = NA)
  graphics::text(1:n, 0.5, labels, col = "white", cex = 0.7)
  graphics::mtext(name, side = 2, las = 1, line = 0.5, cex = 0.75)
  invisible(lookup)
}

#+ fig_assay_triple
course$show_plot("assay_triple", function() {
  graphics::layout(matrix(1:3, ncol = 1), heights = c(5, 1, 1))
  graphics::par(mar = c(0.5, 5.5, 2.6, 2), xaxs = "i")
  plots$heatmap(log2(experiment$values + 1), column_labels = NULL,
                colours = c("#440154", "#21908c", "#fde725"), key_label = "log2(count + 1)",
                main = "assay Y: genes x samples")
  graphics::par(mar = c(0.3, 5.5, 0.3, 2))
  annotation_strip(experiment$samples$condition, name = "condition")
  graphics::par(mar = c(2.5, 5.5, 0.3, 2))
  annotation_strip(experiment$samples$batch, colours = c("#999999", "#444444"), name = "batch")
  graphics::axis(1, at = 1:8, labels = samples, tick = FALSE, cex.axis = 0.8)
}, width = 7.5, height = 4.8)

#' **What you see.** The heatmap and the strips share the sample axis. That
#' alignment is exactly what eq. (2.1) guarantees and what `new_assay`
#' checks.
#'

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("2.1")

#' ## 2. Wide and long tables
#'
#' The assay is a **wide** table: one row per gene, one column per sample.
#' Many analyses and almost every plot want a **long** table instead: one row
#' per *measurement*, with columns saying which gene, which sample, and the
#' value, plus any sample information copied alongside. The SuperPlot of
#' Module 01 needed exactly that shape. Both hold the same numbers.
#'
#' A matrix is stored column by column, so `as.vector(matrix)` lists all
#' values of sample 1, then sample 2, and so on; `rep` builds the matching
#' gene and sample columns. `merge` then copies the sample table onto every
#' row of the matching sample, matching by name; `by.y = "row.names"` says the
#' sample names are the row names of the sample table. `tapply` turns long
#' back into wide.

#+ long_table
long_counts <- data.frame(gene = rep(rownames(counts), times = ncol(counts)),
                          sample = rep(colnames(counts), each = nrow(counts)),
                          count = as.vector(counts))
long_counts <- merge(long_counts, experiment$samples, by.x = "sample", by.y = "row.names")
cat(sprintf("wide: %d x %d   long: %d rows x %d columns\n", nrow(counts), ncol(counts),
            nrow(long_counts), ncol(long_counts)))
course$show_table(utils::head(long_counts))

back_to_wide <- tapply(long_counts$count, list(long_counts$gene, long_counts$sample), sum)
cat("tapply gives back the assay:", all(back_to_wide[genes, samples] == counts), "\n")

#' **What you see.** 6 genes x 8 samples become 48 rows. The long table
#' carries condition and batch on every row, so a plot or a model can use
#' them directly: here is one gene by condition, coloured by batch.

#+ fig_long_table
one_gene <- long_counts[long_counts$gene == "GENE0", ]
course$show_plot("long_table", function() {
  batch_colours <- c(b1 = plots$PALETTE[["blue"]], b2 = plots$PALETTE[["orange"]])
  x <- (one_gene$condition == "trt") + stats::runif(nrow(one_gene), -0.08, 0.08)
  graphics::plot(x, one_gene$count, pch = 19, cex = 1.3, col = batch_colours[one_gene$batch],
                 xaxt = "n", xlim = c(-0.4, 1.4), xlab = "", ylab = "count",
                 main = "GENE0 from the long table")
  graphics::axis(1, at = 0:1, labels = c("ctrl", "trt"))
  graphics::legend("topright", bty = "n", pch = 19, col = batch_colours, legend = names(batch_colours),
                   title = "batch", cex = 0.8)
}, width = 5, height = 3.4)

#' ## 3. Support decides the model
#'
#' With the layout settled, the next question is what kind of numbers fill
#' the table. The **support** is the set of values a variable can take, and
#' it points to the natural model:
#'
#' | Measurement | Support | Natural model |
#' |---|---|---|
#' | read counts | $0, 1, 2, \dots$ | [Poisson](../../../glossary.md#poisson-distribution) / [negative binomial](../../../glossary.md#negative-binomial-distribution) (F3) |
#' | methylated reads out of total | $0, \dots, N$ | [binomial](../../../glossary.md#binomial-distribution) / [beta-binomial](../../../glossary.md#beta-binomial-distribution) |
#' | log intensity | any real number | normal ([linear model](../../../glossary.md#linear-regression)) |
#' | proportion of a cell type | $(0, 1)$, summing to 1 | compositional (Topic 26) |
#' | time to event | $[0, \infty)$ with [censoring](../../../glossary.md#censoring) | survival (Topic 28) |
#'
#' The figure simulates one example of each. The counts come from the
#' library's negative binomial; the methylation fractions from a binomial
#' count out of a random total; the cell-type shares from a Dirichlet
#' distribution (random proportions that sum to 1, made by dividing gamma
#' draws by their total); the times from an exponential, cut short
#' (censored) when follow-up ends first.

#+ fig_supports
course$show_plot("supports", function() {
  graphics::par(mfrow = c(1, 5))
  read_counts <- distributions$negative_binomial_model(8, 0.5)$draw(2000)
  graphics::hist(read_counts[read_counts < 45], breaks = 0:45, col = plots$PALETTE[["blue"]],
                 border = "white", main = "counts: 0, 1, 2, ...", xlab = "", ylab = "")
  total_reads <- sample(5:39, 2000, replace = TRUE)
  methylated <- stats::rbinom(2000, total_reads, stats::rbeta(2000, 6, 4))
  graphics::hist(methylated / total_reads, breaks = 30, col = plots$PALETTE[["green"]],
                 border = "white", main = "methylated / total: 0 to 1", xlab = "", ylab = "")
  graphics::hist(distributions$normal_model(8, 1.5)$draw(2000), breaks = 40,
                 col = plots$PALETTE[["orange"]], border = "white",
                 main = "log intensity: any real", xlab = "", ylab = "")
  gamma_draws <- matrix(stats::rgamma(36, shape = rep(c(4, 3, 2), each = 12)), ncol = 3)
  shares <- gamma_draws / rowSums(gamma_draws)
  graphics::barplot(t(shares), col = plots$PALETTE[c("blue", "red", "green")], border = NA,
                    main = "proportions: sum to 1")
  event_time <- stats::rexp(400, 1 / 5)
  follow_up_ends <- stats::runif(400, 0, 8)
  observed_time <- pmin(event_time, follow_up_ends)
  had_event <- event_time <= follow_up_ends
  breaks <- seq(0, 8, length.out = 26)
  graphics::hist(observed_time, breaks = breaks, col = plots$PALETTE[["light"]], border = "white",
                 main = "time to event, censored", xlab = "", ylab = "")
  graphics::hist(observed_time[had_event], breaks = breaks, col = plots$PALETTE[["purple"]],
                 border = "white", add = TRUE)
  graphics::legend("topright", bty = "n", cex = 0.8, fill = c(plots$PALETTE[["purple"]],
                   plots$PALETTE[["light"]]), legend = c("event", "censored"))
}, width = 14, height = 3)

#' `pmin(a, b)` takes the smaller of `a` and `b` element by element.
#'
#' **What you see.** Each shape is fixed by its support: counts pile up at
#' small whole numbers with a long right tail; fractions live between 0 and
#' 1; log intensities are roughly bell-shaped; compositions always reach 1;
#' and censored times stop early. A transformation can move data to a scale
#' where a simpler model works, but it also changes what the numbers mean. The
#' rest of this module looks at the four transformations biology uses most.
#'
#' ## 4. Log with a pseudocount
#'
#' Counts vary multiplicatively (F3) and can be 0, where the logarithm is not
#' defined. The usual fix is to add a small **pseudocount** $c$ first (eqs.
#' (2.2)-(2.3)):
#'
#' $$y \mapsto \log_2(y + c), \qquad \operatorname{Var}\big[\log_2(Y + c)\big] \approx \frac{1}{(\ln 2)^2}\cdot\frac{\mu + \phi\mu^2}{(\mu + c)^2}$$
#'
#' where $\mu$ is the mean count and $\phi$ the NB
#' [dispersion](../../../glossary.md#dispersion). The approximation is the
#' **delta method** (Topic 5, eq. (5.9)): the variance of a transformed
#' variable is about (slope of the transform)$^2$ times the variance.
#'
#' The transformations of this module go into a `transforms` library file,
#' starting with this one and its delta-method variance.

#+ log_functions
# Saved in the course library as biostat/transforms.R
# log2(count + c): the log scale for counts that can be 0 (eq. (2.2)).
log2_pseudocount <- function(counts, pseudocount = 1) {
  log2(counts + pseudocount)
}

# Eq. (2.3): approximate variance of log2(Y + c) for NB counts.
log2_variance_delta <- function(mean, dispersion, pseudocount = 1) {
  (mean + dispersion * mean^2) / ((mean + pseudocount)^2 * log(2)^2)
}

#' We check eq. (2.3) on negative binomial counts with $\phi = 0.1$ at several
#' means, for $c = 1$ and $c = 0.1$.

#+ fig_log_variance
PHI <- 0.1
log_variance <- data.frame()
for (mean_count in c(1, 5, 20, 100, 1000)) {
  counts_at_mean <- distributions$negative_binomial_model(mean_count, PHI)$draw(200000)
  for (pseudocount in c(1, 0.1)) {
    transformed <- log2_pseudocount(counts_at_mean, pseudocount)
    log_variance <- rbind(log_variance, data.frame(
      mean_mu = mean_count, pseudocount = pseudocount,
      simulated_var = mean((transformed - mean(transformed))^2),
      eq_2.3 = log2_variance_delta(mean_count, PHI, pseudocount)))
  }
}
course$show_table(log_variance)

course$show_plot("log_variance", function() {
  graphics::plot(NA, xlim = c(1, 1000), ylim = c(0, max(log_variance$simulated_var)), log = "x",
                 xlab = "mean count", ylab = "variance of log2(y + c)",
                 main = "Low counts are noisy on the log scale; c controls how noisy")
  colours <- c("1" = plots$PALETTE[["blue"]], "0.1" = plots$PALETTE[["red"]])
  for (pseudocount in c(1, 0.1)) {
    part <- log_variance[log_variance$pseudocount == pseudocount, ]
    colour <- colours[[as.character(pseudocount)]]
    graphics::lines(part$mean_mu, part$simulated_var, type = "b", pch = 19, col = colour)
    graphics::lines(part$mean_mu, part$eq_2.3, type = "b", pch = 4, lty = 2, col = colour)
  }
  graphics::abline(h = PHI / log(2)^2, lty = 3)
  graphics::legend("topright", bty = "n", cex = 0.8, col = rep(colours, each = 2),
                   pch = c(19, 4, 19, 4), lty = c(1, 2, 1, 2),
                   legend = c("simulated, c = 1", "eq. (2.3), c = 1",
                              "simulated, c = 0.1", "eq. (2.3), c = 0.1"))
})

#' **What you see.** At high counts simulation and formula agree and settle
#' at the biological floor $\phi/(\ln 2)^2$ (dotted line). At low counts the
#' delta method breaks down (it assumes the transform is nearly straight over
#' the spread of the data), and the variance depends strongly on $c$: a small
#' $c$ spreads the zeros far below the ones. The choice of $c$ is a modelling
#' decision, which is one reason count models (Topic 20) are preferred for
#' testing.
#'

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("2.2", "2.3")

#' ## 5. Beta values and M-values
#'
#' Methylation data have the same problem in a different form. A methylation
#' beta value $\beta$ (the fraction of copies methylated at a CpG) is bounded
#' in $(0, 1)$, and its variance shrinks near 0 and 1. The M-value spreads the
#' ends (eq. (2.4)):
#'
#' $$M = \log_2\!\left(\frac{\beta}{1-\beta}\right), \qquad \beta = \frac{2^M}{1 + 2^M}$$
#'
#' where $\beta/(1-\beta)$ is the odds that a copy is methylated; the second
#' formula turns M back into beta.

#+ methylation_functions
# Saved in the course library as biostat/transforms.R
# Methylation beta value -> M-value, eq. (2.4).
beta_to_m <- function(beta) {
  log2(beta / (1 - beta))
}

# M-value -> beta value (the inverse of eq. (2.4)).
m_to_beta <- function(m_value) {
  2^m_value / (1 + 2^m_value)
}

#' We simulate 3,000 [CpGs](../../../glossary.md#cpg) in 6 samples with the
#' *same* noise on the M scale, convert to beta, and plot the SD across
#' samples against the mean on each scale.

#+ fig_beta_vs_m
cpg_level <- stats::runif(3000, -6, 6)
m_values <- cpg_level + matrix(stats::rnorm(3000 * 6, 0, 0.6), ncol = 6)
beta_values <- m_to_beta(m_values)

course$show_plot("beta_vs_m", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(rowMeans(beta_values), apply(beta_values, 1, stats::sd), pch = 19, cex = 0.3,
                 col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.4), xlab = "mean beta",
                 ylab = "SD across samples", main = "beta: spread depends on the mean")
  graphics::plot(rowMeans(m_values), apply(m_values, 1, stats::sd), pch = 19, cex = 0.3,
                 col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.4), xlab = "mean M",
                 ylab = "SD across samples", main = "M: roughly constant spread")
}, width = 11, height = 3.8)

#' `cpg_level + matrix(...)` adds each CpG's level to every value in its
#' row, because R recycles the shorter vector down the columns.
#'
#' **What you see.** On the beta scale the SD is a hump; on the M scale it is
#' flat. Linear models assume a constant variance, so **model on M, report on
#' beta** (Topic 23).
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("2.4")

#' ## 6. arcsinh for cytometry
#'
#' Cytometry intensities break the log in a third way: after compensation
#' they can be negative. The arcsinh is linear near 0 and logarithmic far out
#' (eq. (2.5)):
#'
#' $$y \mapsto \operatorname{arcsinh}\!\left(\frac{y}{c}\right) = \ln\!\left(\frac{y}{c} + \sqrt{\frac{y^2}{c^2} + 1}\right)$$
#'
#' where $c$ is the cofactor (5 for mass cytometry, 150 for flow).

#+ arcsinh_function
# Saved in the course library as biostat/transforms.R
# Cytometry transform, eq. (2.5): linear near 0, log-like far out.
arcsinh_transform <- function(intensity, cofactor = 5) {
  asinh(intensity / cofactor)
}

#' A negative population (centred on 0) and a positive one (around 800), raw
#' and transformed with two cofactors:

#+ fig_arcsinh
intensity <- c(stats::rnorm(3000, 0, 20), stats::rlnorm(3000, log(800), 0.5))
course$show_plot("arcsinh", function() {
  graphics::par(mfrow = c(1, 3))
  graphics::hist(intensity, breaks = 80, col = plots$PALETTE[["grey"]], border = "white",
                 main = "raw intensity", xlab = "", ylab = "")
  graphics::hist(arcsinh_transform(intensity, 5), breaks = 80, col = plots$PALETTE[["purple"]],
                 border = "white", main = "arcsinh(x / 5)", xlab = "", ylab = "")
  graphics::hist(arcsinh_transform(intensity, 150), breaks = 80, col = plots$PALETTE[["orange"]],
                 border = "white", main = "arcsinh(x / 150)", xlab = "", ylab = "")
}, width = 12, height = 3.4)

#' **What you see.** Raw, the negative population is squashed against 0.
#' After arcsinh the two populations separate; the cofactor sets how much of
#' the low-intensity noise is stretched out, which changes the gates you would
#' draw (Topic 22).
#'

#+ watch_4
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("2.5")

#' ## 7. Compositional closure
#'
#' The last kind of data is the most treacherous. Sequencing a microbiome or
#' counting cell types often tells you only *relative* abundance: each
#' sample's shares add to 1 (eqs. (2.6)-(2.7)):
#'
#' $$\sum_{d=1}^{D} x_d = 1, \qquad \sum_{d=1}^{D}\operatorname{Cov}(x_c, x_d) = 0 \ \text{ for every } c$$
#'
#' where $x_d$ is the share of part $d$ (a taxon, a cell type) and $D$ the
#' number of parts. Since $\operatorname{Cov}(x_c, x_c)$ is a positive
#' variance, the other [covariances](../../../glossary.md#covariance) of part
#' $c$ must sum to a negative number: negative
#' [correlations](../../../glossary.md#correlation) are manufactured by
#' arithmetic.

#+ closure_function
# Saved in the course library as biostat/transforms.R
# Divide each row by its total, so every row sums to 1 (eq. (2.6)).
close_composition <- function(counts) {
  counts / rowSums(counts)
}

#' Five cell types with *independent* absolute counts in 500 samples, as
#' counts and as shares. `stats::cor(matrix)` gives the correlations between
#' the columns, drawn with the library heatmap.

#+ fig_closure
type_means <- c(100, 80, 60, 40, 20)
absolute <- sapply(type_means, function(m) stats::rlnorm(500, log(m), 0.5))
shares <- close_composition(absolute)
type_names <- paste("type", 1:5)

course$show_plot("closure", function() {
  graphics::par(mfrow = c(1, 2), mar = c(5, 5, 2.6, 2.5))
  for (panel in list(list(absolute, "absolute counts"), list(shares, "shares (closed)"))) {
    correlations <- stats::cor(panel[[1]])
    dimnames(correlations) <- list(type_names, type_names)
    plots$heatmap(correlations, zlim = c(-1, 1), annotate = TRUE, key_label = "correlation",
                  main = panel[[2]])
  }
}, width = 10, height = 4.2)
cat("covariances of type 1 with every type (sum):", round(sum(stats::cov(shares)[1, ]), 6), "\n")

#' **What you see.** Independent counts give correlations near 0; the same
#' data as shares show negative correlations everywhere, and the covariances
#' of each part sum to 0 exactly. Correlation networks built on relative
#' abundances are therefore misleading (Topics 10 and 26).
#'
#' With the data laid out and on a sensible scale,
#' [Module 03](03_exploratory_data_analysis.nb.html) looks at them: the plots
#' and summaries to make before any test.
#'
#' # Problems
#'

#+ watch_5
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("2.6", "2.7")

#' ## Problem 1: Match by name, not by position
#'
#' The sample table below arrived sorted by batch.

#+ sorted_table
course$show_table(sorted_table)

#' **Your task.** Reorder `sorted_table` to match the columns of `counts`, and
#' build an assay from the two with `new_assay`.
#'
#' **Hint.** Select rows by the names in `colnames(counts)`.
#'
#' **What you should see.** The assay is accepted, and S2 is labelled ctrl
#' again.

#+ problem1
exercise({
  matched <- sorted_table[.___, ]
  rebuilt <- new_assay(counts, matched)
  cat("accepted; S2 is", rebuilt$samples["S2", "condition"], "\n")
})
## SOLUTION (uncomment to check)
# matched <- sorted_table[colnames(counts), ]
# rebuilt <- new_assay(counts, matched)
# cat("accepted; S2 is", rebuilt$samples["S2", "condition"], "\n")

#' **Explanation.** Indexing by names cannot be scrambled by sorting;
#' indexing by position can. The constructor makes the check impossible to
#' forget.
#'
#' ## Problem 2: What the pseudocount does to zeros
#'
#' **Your task.** For counts 0, 1, 2, 10, 100 compute `log2_pseudocount` with
#' $c = 1$ and $c = 0.01$, and the gap between the transformed 0 and 1.
#'
#' **What you should see.** With $c = 1$ the gap is 1; with $c = 0.01$ it is
#' about 6.7: a single read looks like a 100-fold change.

#+ problem2
exercise({
  small_counts <- c(0, 1, 2, 10, 100)
  with_one <- log2_pseudocount(small_counts, 1)
  with_tiny <- log2_pseudocount(small_counts, .___)
  course$show_table(data.frame(count = small_counts, c_1 = with_one, c_0.01 = with_tiny))
  cat("gap between 0 and 1:", with_one[2] - with_one[1], "vs",
      round(with_tiny[2] - with_tiny[.___], 2), "\n")
})
## SOLUTION (uncomment to check)
# small_counts <- c(0, 1, 2, 10, 100)
# with_one <- log2_pseudocount(small_counts, 1)
# with_tiny <- log2_pseudocount(small_counts, 0.01)
# course$show_table(data.frame(count = small_counts, c_1 = with_one, c_0.01 = with_tiny))
# cat("gap between 0 and 1:", with_one[2] - with_one[1], "vs",
#     round(with_tiny[2] - with_tiny[1], 2), "\n")

#' **Explanation.** With a tiny pseudocount, zeros become extreme
#' [outliers](../../../glossary.md#outlier) on the log scale and dominate
#' distances and [PCA](../../../glossary.md#principal-component-analysis)
#' (Topic 17). Report $c$, and check that conclusions survive changing it.
#'
#' ## What to take away
#'
#' 1. Keep assay, sample and feature tables aligned **by name** (eq. (2.1));
#'    an object that checks the contract makes mistakes loud.
#' 2. Wide tables suit matrices; long tables suit plots and models.
#' 3. The support of a measurement suggests its model.
#' 4. $\log_2(y + c)$: low counts stay noisy and $c$ matters (eq. (2.3)).
#' 5. Model methylation on M, report on beta; use arcsinh for cytometry.
#' 6. Shares that sum to 1 manufacture negative correlations (eq. (2.7)).
#'
#' **Next:** [Module 03](03_exploratory_data_analysis.nb.html).
