#' ---
#' title: "Module 03 - Exploratory data analysis and QC"
#' output: html_notebook
#' ---
#'

#' # Module 03: Exploratory data analysis and QC
#'
#' **Curriculum link:** Topic 3, equations (3.1)-(3.11)
#' ([Topic 3](../../../docs/topics/topic-3-exploratory-data-analysis.md))
#' **Assumes:** `02`, `F3`.
#' **Reading order:** step 11 of 74, about 135 minutes.
#'
#' **Next:** [Module 04 Probability models and sampling](04_probability_and_sampling.nb.html).
#'

#' ## Where we are
#'
#' Module 02 laid the data out and put them on a sensible scale. Before any
#' test, the next step is always to *look*: at the shape of each variable, at
#' [outliers](../../../docs/terms/outlier.md) and failed samples, at how the spread changes with the level, and
#' at the large patterns across samples. What we see here decides the
#' probability model of Module 04 and every analysis after it.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the empirical CDF and how far it can be from the truth, eqs. (3.1)-(3.2) | an ECDF plot with a confidence band |
#' | showing a whole distribution: kernel density, violin, raincloud, ridgeline | a `describe` library file and three plot functions |
#' | robust spread: the MAD and the single-cell QC rule, eqs. (3.3)-(3.5) | outlier flags as TRUE/FALSE vectors |
#' | the mean-variance plot as the assay's fingerprint, eq. (3.6) | per-row means and [variances](../../../docs/terms/variance.md); NB count simulation |
#' | why "test for normality first" fails, eq. (3.7) | `stats::shapiro.test` |
#' | the standard QC plots: [library size](../../../docs/terms/library-size.md), [correlation](../../../docs/terms/correlation.md) heatmap, [PCA](../../../docs/terms/principal-component-analysis.md) by batch | log-CPM and principal components with `svd` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
distributions <- course$library("distributions")   # course library
estimation <- course$library("estimation")
plots <- course$library("plots")

course$setup("03_exploratory_data_analysis")
set.seed(13)

#' ## 1. The empirical CDF, and how much a small sample can tell you
#'
#' The most complete summary of a sample is the sample itself, sorted. The
#' **empirical CDF** (ECDF) draws exactly that: for each value $t$, the
#' fraction of observations at or below it. It needs no bins and no choices.
#' How far can it be from the true CDF? The DKW inequality gives a bound (with
#' the best possible constant, Massart 1990) (eqs. (3.1)-(3.2)):
#'
#' $$\hat{F}_n(t) = \frac{1}{n}\sum_{i=1}^{n}\mathbb{1}\{y_i \le t\}, \qquad \Pr\Big(\sup_t |\hat{F}_n(t) - F(t)| > \epsilon\Big) \le 2e^{-2n\epsilon^2}$$
#'
#' where $\mathbb{1}\{y_i \le t\}$ is 1 if observation $i$ is at most $t$ and
#' 0 otherwise, $F$ the true CDF, $\sup_t$ the largest gap over all $t$, and
#' $\epsilon$ a tolerance. Setting the right side to 0.05 gives a 95% band of
#' half-width $\epsilon = \sqrt{\ln(2/0.05)/(2n)}$.
#'
#' A new library file, `describe.R`, collects the tools for describing data;
#' the ECDF is its first entry. The plot function draws the ECDF as steps
#' (`type = "s"`) with its band.

#+ ecdf_functions
# Saved in the course library as biostat/describe.R
# Sorted values and the fraction of observations at or below each (eq. (3.1)).
ecdf_values <- function(values) {
  sorted_values <- sort(values)
  list(values = sorted_values, fractions = seq_along(sorted_values) / length(sorted_values))
}

# Half-width of the DKW confidence band around an ECDF (eq. (3.2)).
dkw_half_width <- function(n, level = 0.95) {
  sqrt(log(2 / (1 - level)) / (2 * n))
}

#+ ecdf_plot
# Saved in the course library as biostat/plots.R
# Step plot of the ECDF, with its 95% DKW band if `band` is TRUE.
ecdf_plot <- function(values, col = "#2166ac", band = TRUE, main = "", xlab = "value",
                      add = FALSE) {
  steps <- describe$ecdf_values(values)
  if (!add) {
    graphics::plot(steps$values, steps$fractions, type = "n", ylim = c(0, 1), main = main,
                   xlab = xlab, ylab = "fraction <= value")
  }
  if (band) {
    half <- describe$dkw_half_width(length(values))
    graphics::polygon(c(steps$values, rev(steps$values)),
                      c(pmax(steps$fractions - half, 0), rev(pmin(steps$fractions + half, 1))),
                      col = grDevices::adjustcolor(col, 0.2), border = NA)
  }
  graphics::lines(steps$values, steps$fractions, type = "s", col = col, lwd = 1.5)
  invisible(NULL)
}

#' `ecdf_plot` calls `describe$ecdf_values`: a library file can use another
#' one. The library tool writes `# needs: describe` at the top of `plots.R`,
#' so `course$library("plots")` puts the describe box inside the plots box. In
#' this notebook we load `describe` ourselves before the first call.
#'
#' Two samples from a standard normal, of size 6 and 200, against the true
#' CDF:

#+ fig_ecdf
describe <- course$library("describe")

course$show_plot("ecdf_dkw", function() {
  graphics::par(mfrow = c(1, 2))
  for (n in c(6, 200)) {
    ecdf_plot(distributions$normal_model(0, 1)$draw(n), main = sprintf("n = %d", n), xlab = "y")
    t_grid <- seq(-3.5, 3.5, length.out = 200)
    graphics::lines(t_grid, stats::pnorm(t_grid), col = plots$PALETTE[["red"]])
    graphics::legend("bottomright", bty = "n", cex = 0.8, lwd = c(1.5, 8, 1),
                     col = c("#2166ac", grDevices::adjustcolor("#2166ac", 0.2), plots$PALETTE[["red"]]),
                     legend = c("ECDF (3.1)", sprintf("95%% band (+/- %.2f)", dkw_half_width(n)),
                                "true CDF"))
  }
}, width = 11, height = 3.8)
cat(sprintf("band half-width: n = 6: %.3f;  n = 200: %.3f\n", dkw_half_width(6), dkw_half_width(200)))

#' **What you see.** With 6 values the band is $\pm 0.55$: almost any
#' distribution is compatible, so "the data look non-normal" means little in
#' small samples. With 200 values the band is $\pm 0.10$.
#'

#' ## 2. Showing a whole distribution: density, violin, raincloud, ridgeline
#'
#' ECDFs are exact but hard to read at a glance. In 703 papers from top
#' physiology journals, most figures showed continuous data as bar or line
#' graphs (Weissgerber et al. 2015). A bar with an error bar hides almost
#' everything: the number of points, the shape, a second peak. Modern figures
#' show the shape itself. Most of those pictures rest on one tool, the
#' **kernel density estimate** (KDE): a smooth version of a [histogram](../../../docs/terms/histogram.md). Put a
#' small bell curve (the kernel $K$, here a standard normal) on every data
#' point and add them up (eq. (3.8)):
#'
#' $$\hat f(t) = \frac{1}{n h}\sum_{i=1}^{n} K\!\left(\frac{t - y_i}{h}\right), \qquad h = 0.9\,\min\!\left(s, \frac{\mathrm{IQR}}{1.34}\right) n^{-1/5}$$
#'
#' where $\hat f(t)$ is the estimated density at $t$, $y_i$ the $n$ data
#' points, $h$ the **bandwidth** (the width of each little bell), $s$ the
#' sample SD and IQR the [interquartile range](../../../docs/terms/range-and-interquartile-range.md)
#' (the spread of the middle half of the data). The second formula is
#' Silverman's rule of thumb for $h$ (R's `stats::bw.nrd0` computes the same
#' number): too small and the curve is spiky, too large and real peaks are
#' smoothed away. `stats::density` does all of this; we write it out once so
#' the formula has no secrets.

#+ kde_functions
# Saved in the course library as biostat/describe.R
# Silverman's rule of thumb for the KDE bandwidth h.
silverman_bandwidth <- function(values) {
  spread <- min(stats::sd(values), stats::IQR(values) / 1.34)
  0.9 * spread * length(values)^(-1 / 5)
}

# Kernel density estimate at the points of `grid`, with a normal kernel.
kernel_density <- function(values, grid, bandwidth = NULL) {
  h <- if (is.null(bandwidth)) silverman_bandwidth(values) else bandwidth
  distances <- outer(grid, values, "-") / h
  rowSums(stats::dnorm(distances)) / (length(values) * h)
}

#' `outer(grid, values, "-")` makes a table of every grid point minus every
#' data point (one row per grid point), so the whole sum is computed at once.
#'
#' Our test data: an expression marker in four groups of 60 cells. Group B
#' contains two kinds of cells (responders and non-responders), so it has two
#' peaks, yet the same mean as the control. Group C is skewed. The first
#' picture shows the KDE of group B with three bandwidths, over its
#' histogram.

#+ fig_kde
marker_groups <- list(
  "control" = distributions$normal_model(10, 1.2)$draw(60),
  "drug A" = distributions$normal_model(11.5, 1.2)$draw(60),
  "drug B" = c(distributions$normal_model(8, 0.7)$draw(30),
               distributions$normal_model(12, 0.7)$draw(30)),
  "drug C" = 8 + distributions$log_normal_model(1.8, 0.6)$draw(60))

group_b <- marker_groups[["drug B"]]
course$show_plot("kde_bandwidth", function() {
  grid <- seq(4, 16, length.out = 300)
  h_rule <- silverman_bandwidth(group_b)
  bandwidths <- c(0.15, h_rule, 2)
  colours <- plots$PALETTE[c("orange", "blue", "red")]
  graphics::hist(group_b, breaks = 20, freq = FALSE, col = plots$PALETTE[["light"]], border = "white",
                 xlim = c(4, 16), ylim = c(0, 0.45), xlab = "marker", ylab = "density",
                 main = "Kernel density of drug B: the bandwidth decides what you see")
  for (i in 1:3) graphics::lines(grid, kernel_density(group_b, grid, bandwidths[i]), col = colours[i], lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, lwd = 2, col = colours,
                   legend = c("h = 0.15 (too small)", sprintf("h = %.2f (Silverman)", h_rule),
                              "h = 2.0 (too large)"))
}, width = 7, height = 3.8)

#' **What you see.** A tiny bandwidth turns noise into peaks; a huge one
#' merges the two real groups into one hump. Silverman's rule keeps both
#' peaks. Always show the bandwidth, or at least the points.
#'
#' Now three plot functions built on the KDE, all for the library:
#'
#' - a **violin** is the KDE drawn sideways and mirrored, so groups sit side
#'   by side;
#' - a **raincloud** (Allen et al. 2019) is half a violin (the cloud), a box
#'   plot, and the raw points (the rain), so it shows shape, summary and data
#'   together;
#' - a **ridgeline** stacks the densities of many groups above each other,
#'   slightly overlapping; it suits many groups, such as cell types or time
#'   points.

#+ distribution_plot_functions
# Saved in the course library as biostat/plots.R
GROUP_COLOURS <- c("#2166ac", "#b2182b", "#1b7837", "#e08214", "#762a83", "#636363",
                   "#1b9e77", "#e7298a")

# Mirrored kernel density of each group, side by side, with the median.
#   groups  a named list: list(control = values, drug = values, ...)
violin <- function(groups, cols = GROUP_COLOURS, width = 0.4, main = "", ylab = "value") {
  graphics::plot(NA, xlim = c(0.5, length(groups) + 0.5), ylim = range(unlist(groups)),
                 xaxt = "n", xlab = "", ylab = ylab, main = main)
  graphics::axis(1, at = seq_along(groups), labels = names(groups), las = 2)
  for (i in seq_along(groups)) {
    values <- groups[[i]]
    grid <- seq(min(values), max(values), length.out = 200)
    half <- width * describe$kernel_density(values, grid)
    half <- half / max(half) * width
    graphics::polygon(c(i - half, rev(i + half)), c(grid, rev(grid)), border = NA,
                      col = grDevices::adjustcolor(cols[(i - 1) %% length(cols) + 1], 0.6))
    graphics::segments(i - 0.15, stats::median(values), i + 0.15, stats::median(values), lwd = 2)
  }
  invisible(NULL)
}

# Raincloud plot: half violin (cloud), box plot and jittered points (rain).
raincloud <- function(groups, cols = GROUP_COLOURS, main = "", ylab = "value") {
  graphics::plot(NA, xlim = c(0.4, length(groups) + 0.6), ylim = range(unlist(groups)),
                 xaxt = "n", xlab = "", ylab = ylab, main = main)
  graphics::axis(1, at = seq_along(groups), labels = names(groups), las = 2)
  for (i in seq_along(groups)) {
    values <- groups[[i]]
    colour <- cols[(i - 1) %% length(cols) + 1]
    grid <- seq(min(values), max(values), length.out = 200)
    density <- describe$kernel_density(values, grid)
    graphics::polygon(c(i, i + 0.4 * density / max(density), i), c(min(grid), grid, max(grid)),
                      border = NA, col = grDevices::adjustcolor(colour, 0.6))
    graphics::boxplot(values, at = i - 0.08, boxwex = 0.12, add = TRUE, axes = FALSE,
                      outline = FALSE, col = "white")
    graphics::points(i - 0.25 + stats::runif(length(values), -0.06, 0.06), values, pch = 19,
                     cex = 0.4, col = grDevices::adjustcolor(colour, 0.6))
  }
  invisible(NULL)
}

# Densities of many groups stacked above each other (a ridgeline plot).
ridgeline <- function(groups, cols = GROUP_COLOURS, overlap = 1.6, main = "", xlab = "value") {
  all_values <- unlist(groups)
  grid <- seq(min(all_values), max(all_values), length.out = 300)
  n <- length(groups)
  graphics::plot(NA, xlim = range(grid), ylim = c(0, n + overlap - 0.4), yaxt = "n",
                 xlab = xlab, ylab = "", main = main)
  graphics::axis(2, at = (n:1) - 1, labels = names(groups), las = 1, tick = FALSE)
  for (i in seq_len(n)) {                        # draw the top row first, so lower ones overlap it
    row <- n - i
    density <- describe$kernel_density(groups[[i]], grid)
    top <- row + overlap * density / max(density)
    graphics::polygon(c(grid, rev(grid)), c(top, rep(row, length(grid))), border = "black",
                      lwd = 0.6, col = grDevices::adjustcolor(cols[(i - 1) %% length(cols) + 1], 0.7))
  }
  invisible(NULL)
}

#' The same four groups drawn five ways. The first panel is the bar chart of
#' means with SE bars, for comparison; the others use the library.

#+ fig_distribution_plots
course$show_plot("distribution_plots", function() {
  graphics::par(mfrow = c(1, 5), mar = c(5.5, 4.5, 2.6, 0.8))
  means <- sapply(marker_groups, mean)
  errors <- sapply(marker_groups, function(v) estimation$describe_sample(v)$se)
  centres <- graphics::barplot(means, col = grDevices::adjustcolor(GROUP_COLOURS[1:4], 0.7),
                               ylim = c(0, 13), las = 2, main = "bar = mean, +/- SE")
  graphics::arrows(centres, means - errors, centres, means + errors, angle = 90, code = 3, length = 0.04)
  graphics::boxplot(marker_groups, las = 2, main = "box plot")
  violin(marker_groups, main = "violin")
  raincloud(marker_groups, main = "raincloud")
  graphics::par(mar = c(5.5, 5, 2.6, 0.8))
  ridgeline(marker_groups, main = "ridgeline", xlab = "marker")
}, width = 17, height = 3.9)

#' **What you see.** The bar chart says control and drug B are the same.
#' Every other panel shows that drug B splits the cells into two groups, one
#' lower and one higher than control, which is a different biological story.
#' The [box plot](../../../docs/terms/box-plot.md) shows that drug B is wider but not *why*; the violin,
#' raincloud and ridgeline show the two peaks, and the raincloud also shows
#' every point and how many there are. Use bars for counts, not for
#' distributions.
#'

#' ## 3. Robust spread and the single-cell QC rule
#'
#' Looking at distributions also means finding the values that do not belong:
#' damaged cells, failed libraries, typing errors. A threshold of "mean $\pm$
#' 3 SD" sounds natural, but the outliers themselves move the mean and inflate
#' the SD. The **median absolute deviation** (MAD) avoids that, and it is a
#' common rule in single-cell QC (Lun et al. 2016 remove cells more than 3
#' MADs below the median) (eqs. (3.3)-(3.5)):
#'
#' $$\mathrm{MAD} = \operatorname{median}_i |y_i - \operatorname{median}(y)|, \qquad \hat\sigma_{\mathrm{MAD}} = 1.4826 \times \mathrm{MAD}, \qquad \text{flag } i \text{ if } |y_i - \operatorname{median}(y)| > k\,\hat\sigma_{\mathrm{MAD}}$$
#'
#' where 1.4826 makes $\hat\sigma_{\mathrm{MAD}}$ equal to the SD for normal
#' data (the MAD of a [standard normal](../../../docs/terms/standard-normal-and-z-score.md)
#' is 0.6745 = 1/1.4826), and $k$ is 3 or 5. The MAD tolerates up to 50% bad
#' values; the SD tolerates none. (`stats::mad` computes $\hat\sigma_{\mathrm{MAD}}$
#' directly.)

#+ mad_functions
# Saved in the course library as biostat/describe.R
# Robust SD: 1.4826 x the median absolute deviation (eqs. (3.3)-(3.4)).
mad_sigma <- function(values) {
  1.4826 * stats::median(abs(values - stats::median(values)))
}

# TRUE for values more than k robust SDs from the median (eq. (3.5)).
mad_outliers <- function(values, k = 3) {
  abs(values - stats::median(values)) > k * mad_sigma(values)
}

#' The data: log total counts of 2,000 cells, of which 100 are damaged (far
#' fewer counts). We know which are damaged because we made them, so we can
#' score both rules.

#+ fig_mad
good_cells <- distributions$normal_model(9, 0.4)$draw(1900)
damaged_cells <- distributions$normal_model(6.5, 0.6)$draw(100)
log_counts <- c(good_cells, damaged_cells)
is_damaged <- c(rep(FALSE, 1900), rep(TRUE, 100))

flag_sd <- abs(log_counts - mean(log_counts)) > 3 * stats::sd(log_counts)
flag_mad <- mad_outliers(log_counts, k = 3)
course$show_table(data.frame(
  rule = c("mean +/- 3 SD", "median +/- 3 MAD"),
  damaged_caught_of_100 = c(sum(flag_sd & is_damaged), sum(flag_mad & is_damaged)),
  good_wrongly_flagged = c(sum(flag_sd & !is_damaged), sum(flag_mad & !is_damaged))))

course$show_plot("mad_qc", function() {
  plots$hist_with_lines(log_counts, breaks = 80, col = plots$PALETTE[["grey"]],
                        lines = c("mean - 3 SD" = mean(log_counts) - 3 * stats::sd(log_counts),
                                  "median - 3 MAD" = stats::median(log_counts) - 3 * mad_sigma(log_counts)),
                        main = "The damaged cells inflate the SD and hide themselves",
                        xlab = "log total counts per cell", ylab = "cells")
})

#' **What you see.** The damaged cells pull the mean down and inflate the SD,
#' so the SD threshold sits too low and misses many of them. The MAD threshold
#' stays anchored to the good cells and catches almost all.
#'

#' ### Example 1: Build the MAD rule yourself
#'
#' **Goal.** Using `log_counts` from Section 3, compute the MAD by its
#' definition (eq. (3.3)), rescale it (eq. (3.4)) and count the cells flagged
#' with $k = 5$. Compare with the library function `mad_sigma`.

#+ example_1
centre <- stats::median(log_counts)
mad <- stats::median(abs(log_counts - centre))
sigma_hat <- 1.4826 * mad
n_flagged <- sum(abs(log_counts - centre) > 5 * sigma_hat)
cat(sprintf("MAD = %.3f, sigma_hat = %.3f (library: %.3f), flagged with k = 5: %d\n",
            mad, sigma_hat, mad_sigma(log_counts), n_flagged))

#' **What you see.** $\hat\sigma_{\mathrm{MAD}} \approx 0.4$ (the SD of
#' the good cells), the same as `mad_sigma`, and roughly 90 cells flagged.
#'
#' **Why.** The median and MAD ignore the damaged tail, so the
#' threshold reflects the good cells. $k = 5$ is more lenient than 3; report
#' which you used.
#'

#' ## 4. The mean-variance plot is the assay's fingerprint
#'
#' One picture tells you which probability model an assay needs: for each
#' feature $g$, plot its sample variance $s_g^2$ against its mean
#' $\bar y_g$ (eq. (3.6)):
#'
#' $$s_g^2 \approx \bar{y}_g \Rightarrow \text{Poisson}; \qquad s_g^2 \approx \bar{y}_g + \phi \bar{y}_g^2 \Rightarrow \text{negative binomial}; \qquad s_g^2 \approx \text{const} \Rightarrow \text{normal}$$
#'
#' where $\phi$ is the
#' [NB](../../../docs/terms/negative-binomial-distribution.md)
#' [dispersion](../../../docs/terms/dispersion.md) (F3).
#'
#' To try it we need a whole matrix of counts, genes x samples, each gene with
#' its own mean. RNA-seq modules will need this again and again, so the
#' simulator goes into the library. `stats::rnbinom(n, size = 1/phi, mu =
#' means)` draws NB counts directly, one per mean; filling a matrix of the
#' same shape keeps genes in rows and samples in columns.

#+ nb_counts_function
# Saved in the course library as biostat/simulate.R
# NB counts with the given matrix of means and dispersion phi (one number, or
# one value per row = per gene), so Var = mean + phi * mean^2.
negative_binomial_counts <- function(means, dispersion) {
  means <- as.matrix(means)
  phi <- matrix(dispersion, nrow = nrow(means), ncol = ncol(means))   # recycled down the columns
  counts <- stats::rnbinom(length(means), size = 1 / phi, mu = means)
  matrix(counts, nrow = nrow(means), ncol = ncol(means), dimnames = dimnames(means))
}

#+ mean_variance_function
# Saved in the course library as biostat/plots.R
# Per-feature variance against mean on log-log axes, with the Poisson line
# (variance = mean) and the NB curve (mean + phi mean^2) if phi is given.
mean_variance_plot <- function(means, variances, dispersion = NULL, col = "#636363", main = "") {
  keep <- means > 0 & variances > 0
  graphics::plot(means[keep], variances[keep], log = "xy", pch = 19, cex = 0.3,
                 col = grDevices::adjustcolor(col, 0.5), xlab = "feature mean",
                 ylab = "feature variance", main = main)
  if (!is.null(dispersion)) {
    grid <- 10^seq(log10(min(means[keep])), log10(max(means[keep])), length.out = 50)
    graphics::lines(grid, grid, col = "#2166ac", lwd = 2)
    graphics::lines(grid, grid + dispersion * grid^2, col = "#b2182b", lwd = 2)
    graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2, col = c("#2166ac", "#b2182b"),
                     legend = c("Poisson: var = mean", sprintf("NB: var = mean + %g mean^2", dispersion)))
  }
  invisible(NULL)
}

#+ fig_mean_variance
gene_means <- exp(stats::runif(2000, log(0.5), log(3000)))
counts <- negative_binomial_counts(matrix(gene_means, nrow = 2000, ncol = 6), 0.15)
intensities <- matrix(stats::rnorm(2000 * 6, stats::runif(2000, 8, 16), 0.3), ncol = 6)

row_variances <- function(m) apply(m, 1, stats::var)
course$show_plot("mean_variance", function() {
  graphics::par(mfrow = c(1, 2))
  mean_variance_plot(rowMeans(counts), row_variances(counts), dispersion = 0.15,
                     main = "RNA-seq counts: NB")
  graphics::plot(rowMeans(intensities), row_variances(intensities), log = "y", pch = 19, cex = 0.3,
                 col = grDevices::adjustcolor(plots$PALETTE[["green"]], 0.5), xlab = "feature mean",
                 ylab = "feature variance", main = "log intensities: constant variance")
}, width = 11, height = 3.9)

#' **What you see.** Counts follow the NB curve (the variance grows like the
#' mean squared); log intensities scatter around a constant variance. This
#' plot tells you which [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) to use; edgeR and DESeq2 are built on this
#' curve (Robinson et al. 2010; Love et al. 2014; Topic 20).
#'

#' ### Example 2: Read the dispersion off the mean-variance plot
#'
#' **Goal.** From the simulated `counts` of Section 4, estimate $\phi$
#' for genes with mean above 100 by the moment formula
#' $\hat\phi = (s^2 - \bar y)/\bar y^2$, and take the median.

#+ example_2
gene_mean <- rowMeans(counts)
gene_variance <- row_variances(counts)
high <- gene_mean > 100
phi_hat <- stats::median((gene_variance[high] - gene_mean[high]) / gene_mean[high]^2)
cat(sprintf("median moment estimate of phi: %.3f (truth 0.15)\n", phi_hat))

#' **What you see.** About 0.15, the value used to simulate.
#'
#' **Why.** With 6 samples each gene's estimate is noisy (the median
#' is slightly below the truth because the distribution of $s^2$ is skewed),
#' which is why DESeq2 and edgeR borrow strength across genes (Topic 20).
#'

#' ## 5. Why "test for normality first, then choose the test" fails
#'
#' A common habit is to run a normality test and pick the analysis from its
#' verdict. Section 1 already hinted at the problem: small samples say little
#' about shape. The usual shape summaries are the sample
#' [skewness](../../../docs/terms/skewness.md) and excess kurtosis (eq. (3.7)):
#'
#' $$g_1 = \frac{m_3}{m_2^{3/2}}, \qquad g_2 = \frac{m_4}{m_2^{2}} - 3, \qquad m_k = \frac{1}{n}\sum_i (y_i - \bar y)^k$$
#'
#' where $m_k$ is the $k$-th central moment; under normality
#' $\operatorname{Var}(g_1) \approx 6/n$, so with small $n$ the skewness itself
#' is very noisy. We run the Shapiro-Wilk test (`stats::shapiro.test`) 2,000
#' times on clearly skewed [log-normal](../../../docs/terms/log-normal-distribution.md) samples of several sizes.

#+ fig_normality_pretest
sizes <- c(5, 10, 20, 50, 200)
skewed_model <- distributions$log_normal_model(1, 0.5)
rejected <- sapply(sizes, function(n) {
  mean(replicate(2000, stats::shapiro.test(skewed_model$draw(n))$p.value < 0.05))
})
pretest <- data.frame(n = sizes, se_of_skewness = sqrt(6 / sizes), shapiro_rejects = rejected)
course$show_table(pretest)

course$show_plot("normality_pretest", function() {
  graphics::plot(pretest$n, pretest$shapiro_rejects, type = "b", pch = 19, log = "x",
                 col = plots$PALETTE[["purple"]], ylim = c(0, 1), xlab = "sample size n",
                 ylab = "power to detect skew", main = "The normality test is blind exactly when n is small")
}, width = 6.5, height = 3.6)

#' **What you see.** With 5 or 10 values the test rarely notices clear skew,
#' which is when the [t-test](../../../docs/terms/t-test.md) would be most affected; with 200 it flags skew so
#' mild that the t-test does not care. Choose the method from knowledge of the
#' measurement (Section 4), not from a pretest.
#'
#' Rochon et al. (2012) studied the habit itself. With exponential data and
#' $n = 30$, a t-test run only after a passed normality test was wrong 11% to
#' 17% of the time instead of 5%; the t-test without the pretest was wrong
#' 4.7% of the time. Averaged over both branches (t-test or rank test), the
#' two-step routine stayed close to 5%. So the pretest gains nothing here, and
#' it distorts the test you end up reporting.
#'

#' ## 6. The standard QC battery
#'
#' The last look is at the samples as a whole. Before any test of a genomics
#' experiment, three plots catch most disasters: the **library size** of each
#' sample (total reads), the **sample-sample correlation** heatmap, and a
#' **PCA** of the samples, coloured by every variable in the sample table.
#'
#' Two more library helpers make them. `log_cpm` turns counts into log
#' [counts per million](../../../docs/terms/tpm-and-cpm.md) (each sample scaled to the same total, then $\log_2$
#' with a pseudocount; Topic 20 explains why). `principal_components` finds
#' the directions along which samples differ most, with the [singular value](../../../docs/terms/eigenvalue-and-singular-value.md)
#' decomposition (`svd`); Topic 17 explains PCA properly, and for now it is
#' enough that PC1 is the biggest pattern across samples.

#+ log_cpm_function
# Saved in the course library as biostat/transforms.R
# log2 counts per million: each sample (column) scaled to 1e6 total reads.
log_cpm <- function(counts, pseudocount = 1) {
  log2(sweep(counts, 2, colSums(counts), "/") * 1e6 + pseudocount)
}

#+ pca_function
# Saved in the course library as biostat/describe.R
# PCA of the COLUMNS of a features x samples matrix. Centres each feature
# (row), then uses the singular value decomposition. Returns a list:
# scores (one row per sample, n_components columns) and share (the fraction
# of the total variance each component explains).
principal_components <- function(matrix, n_components = 2) {
  centred <- matrix - rowMeans(matrix)
  decomposition <- svd(centred)
  scores <- decomposition$v[, 1:n_components, drop = FALSE] %*%
    diag(decomposition$d[1:n_components], n_components)
  share <- decomposition$d^2 / sum(decomposition$d^2)
  list(scores = scores, share = share[1:n_components])
}

#' `sweep(counts, 2, colSums(counts), "/")` divides each column (the `2`
#' means columns) by its own total; `%*%` is matrix multiplication.
#'
#' A 12-sample RNA-seq experiment in two batches, simulated with the
#' library's NB counter. One library failed (sample 4 got a tenth of the
#' reads), and the batch shifts every gene by a random amount.

#+ fig_qc_battery
N_SAMPLES <- 12
N_GENES <- 1000
batch <- rep(c(0, 1), each = 6)
gene_baseline <- exp(stats::rnorm(N_GENES, 3, 1.5))
library_factor <- stats::runif(N_SAMPLES, 0.8, 1.2) * 1e6 / sum(gene_baseline)
library_factor[5] <- library_factor[5] * 0.1                 # sample S4 (5th column): a failed library
batch_effect <- stats::rnorm(N_GENES, 0, 0.5)
expected <- outer(gene_baseline, library_factor) * exp(outer(batch_effect, batch))
sample_names <- paste0("S", 0:(N_SAMPLES - 1))
dimnames(expected) <- list(NULL, sample_names)
qc_counts <- negative_binomial_counts(expected, 0.1)

expression <- log_cpm(qc_counts)
pca <- principal_components(expression)
batch_colours <- ifelse(batch == 0, plots$PALETTE[["blue"]], plots$PALETTE[["orange"]])

course$show_plot("qc_battery", function() {
  graphics::layout(matrix(1:3, nrow = 1), widths = c(1, 1.2, 1))
  graphics::barplot(colSums(qc_counts) / 1e6, col = batch_colours, las = 2, cex.names = 0.7,
                    ylab = "million reads", main = "library size (S4 failed)")
  graphics::par(mar = c(4, 4, 2.6, 2.5))
  correlations <- stats::cor(expression)
  plots$heatmap(correlations, colours = c("#440154", "#21908c", "#fde725"),
                key_label = "correlation", main = "sample-sample correlation")
  graphics::par(mar = c(4.2, 4.2, 2.6, 1))
  graphics::plot(pca$scores[, 1], pca$scores[, 2], pch = 19, cex = 1.4, col = batch_colours,
                 xlab = sprintf("PC1 (%.0f%% of variance)", 100 * pca$share[1]),
                 ylab = sprintf("PC2 (%.0f%%)", 100 * pca$share[2]),
                 main = "PCA: blue = batch 1, orange = batch 2")
  graphics::text(pca$scores[, 1], pca$scores[, 2], sample_names, pos = 3, cex = 0.6)
}, width = 14, height = 4.2)

#' **What you see.** The failed library stands out in the bar chart and as a
#' darker row and column in the heatmap; in the PCA it sits apart, and the
#' two batches separate along a main axis, telling you batch is a large source
#' of variation (Topic 19). Run these plots before any test.
#'
#' [Module 04](04_probability_and_sampling.nb.html) takes what we saw here,
#' such as counts that vary more than a [Poisson](../../../docs/terms/poisson-distribution.md) allows, and builds probability
#' models for it.
#'

#' ## 7. Outlier and distribution tests in QC
#'
#' Methylation and expression papers often run formal tests during quality
#' control: a test for one outlying value, a test that two distributions
#' differ, and a screen for outlying samples. Each answers a narrow question,
#' and each can mislead when its assumptions fail.
#'
#' **Grubbs' test** (Grubbs 1969) asks whether the most extreme value of a
#' sample is too far from the rest for a [normal distribution](../../../docs/terms/normal-distribution.md) (eq. (3.9)):
#'
#' $$G = \frac{\max_i |x_i - \bar x|}{s}, \qquad G_{\text{crit}} = \frac{n - 1}{\sqrt n}\sqrt{\frac{t^2}{n - 2 + t^2}}, \quad t = t_{\alpha/(2n),\, n-2}$$
#'
#' where $\bar x$ and $s$ are the sample mean and SD, $n$ the sample size,
#' and $t_{\alpha/(2n), n-2}$ the upper $\alpha/(2n)$ point of a t
#' distribution with $n - 2$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). If $G > G_{\text{crit}}$ the
#' value is called an outlier; papers often remove it and repeat. The catch:
#' the test assumes the data are normal. On skewed data (Section 1) it flags
#' perfectly real values.

#+ grubbs
grubbs_test <- function(values, alpha = 0.05) {     # G, its critical value (eq. (3.9)), the extreme value's position
  n <- length(values)
  deviations <- abs(values - mean(values))
  t_value <- stats::qt(1 - alpha / (2 * n), n - 2)
  critical <- (n - 1) / sqrt(n) * sqrt(t_value^2 / (n - 2 + t_value^2))
  c(G = max(deviations) / stats::sd(values), critical = critical, worst = which.max(deviations))
}
flagged_by_repeated_grubbs <- function(values, alpha = 0.05) {
  removed <- 0
  while (length(values) > 3) {
    test <- grubbs_test(values, alpha)
    if (test[["G"]] <= test[["critical"]]) break
    values <- values[-test[["worst"]]]
    removed <- removed + 1
  }
  removed
}
normal_flags <- replicate(1000, flagged_by_repeated_grubbs(stats::rnorm(50)))
skewed_flags <- replicate(1000, flagged_by_repeated_grubbs(stats::rlnorm(50, 0, 0.8)))
cat(sprintf("repeated Grubbs on 50 clean values: normal data -> at least one 'outlier' in %.1f%% of samples;  skewed data -> %.1f%% (average %.1f removed)\n",
            100 * mean(normal_flags > 0), 100 * mean(skewed_flags > 0), mean(skewed_flags)))

#' **What you see.** On normal data Grubbs keeps its promise: it flags
#' something in about 5% of clean samples. On skewed data with no outliers at
#' all it flags values in most samples, about two from each. Check
#' the shape first, consider a transform (log), and report what removing
#' points does to the conclusions.
#'
#' The **Kolmogorov-Smirnov (KS) test** compares two whole distributions
#' through their ECDFs (Section 1) (eq. (3.10)):
#'
#' $$D = \sup_x \big|\hat F_1(x) - \hat F_2(x)\big|$$
#'
#' where $\hat F_1$ and $\hat F_2$ are the two ECDFs and $\sup$ is the largest
#' gap over all $x$. It reacts to any difference: centre, spread or shape.
#' We compare the failed library S4 with a good sample S0, first on raw log2
#' counts and then on log-CPM, which scales each sample to the same total:

#+ ks
raw <- log2(qc_counts + 1)
for (version in list(list("raw log2 counts", raw), list("log-CPM", expression))) {
  ks <- suppressWarnings(stats::ks.test(version[[2]][, 5], version[[2]][, 1]))
  cat(sprintf("KS, S4 vs S0 on %15s: D = %.3f, p = %.2g\n", version[[1]], ks$statistic, ks$p.value))
}

#' `suppressWarnings` hides R's note that tied values make the [p-value](../../../docs/terms/p-value.md)
#' approximate. **What you see.** On raw counts the failed library's
#' distribution is shifted far down (a tenth of the reads), and KS calls it
#' very different. On log-CPM the two distributions nearly coincide:
#' [normalisation](../../../docs/terms/normalisation.md) removed the library-size difference, which is what it is
#' for. So a KS test on normalised data is a check that normalisation worked;
#' a large $D$ there would point to a problem it cannot fix. With 1,000 genes
#' read $D$, the size of the gap, more than the p-value, and remember that
#' genes are not [independent observations](../../../docs/terms/independence-of-observations.md).
#'
#' **A PCA screen for outlying samples.** Measure how far each sample lies
#' from the centre of the PCA plot, in robust units per component (eq. (3.11)):
#'
#' $$z_i = \sqrt{\sum_{k=1}^{K}\left(\frac{u_{ik} - \operatorname{median}_j(u_{jk})}{\operatorname{MAD}_k}\right)^2}$$
#'
#' where $u_{ik}$ is sample $i$'s score on component $k$, $K$ the number of
#' components used and $\text{MAD}_k$ the robust SD of component $k$ (eq.
#' (3.4)). Samples with large $z_i$ are inspected, not removed blindly.

#+ pca_screen
robust <- sapply(1:2, function(k) (pca$scores[, k] - stats::median(pca$scores[, k])) / mad_sigma(pca$scores[, k]))
distance <- sqrt(rowSums(robust^2))
screen <- data.frame(sample = sample_names, robust_pca_distance = distance)
course$show_table(utils::head(screen[order(-screen$robust_pca_distance), ], 4), digits = 2)

#' **What you see.** S4, the failed library, has by far the largest distance.
#' The next samples are much closer to the centre. A sample that is far away
#' because of biology (a different subtype) would also be flagged, which is
#' why the screen points to samples to look at, not samples to drop.
#'

#' ## What to take away
#'
#' 1. With small $n$ the ECDF band is wide: shape tells you little.
#' 2. Show distributions, not bars: violins, rainclouds and ridgelines reveal
#'    shapes a mean hides; state the bandwidth of any density.
#' 3. Use the median and MAD for QC thresholds; the SD is dragged by the
#'    outliers. Grubbs-type tests assume normality and flag real values in
#'    skewed data; a robust PCA distance points to samples worth a look.
#' 4. The mean-variance plot identifies the likelihood.
#' 5. Do not pretest normality; choose methods from the measurement process.
#' 6. Always plot library sizes, correlations and PCA by every
#'    [covariate](../../../docs/terms/covariate.md).
#'
#' ## Sources
#'
#' - Allen M, et al. (2019). Raincloud plots: a multi-platform tool for robust data visualization. *Wellcome Open Research* 4:63. [doi](https://doi.org/10.12688/wellcomeopenres.15191.2)
#' - Grubbs FE (1969). Procedures for detecting outlying observations in samples. *Technometrics* 11(1):1-21. [doi](https://doi.org/10.1080/00401706.1969.10490657)
#' - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
#' - Lun ATL, McCarthy DJ, Marioni JC (2016). A step-by-step workflow for low-level analysis of single-cell RNA-seq data with Bioconductor. *F1000Research* 5:2122. [doi](https://doi.org/10.12688/f1000research.9501.2)
#' - Massart P (1990). The tight constant in the Dvoretzky-Kiefer-Wolfowitz inequality. *Annals of Probability* 18(3):1269-1283. [doi](https://doi.org/10.1214/aop/1176990746)
#' - Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. *Bioinformatics* 26(1):139-140. [doi](https://doi.org/10.1093/bioinformatics/btp616)
#' - Rochon J, Gondan M, Kieser M (2012). To test or not to test: preliminary assessment of normality when comparing two independent samples. *BMC Medical Research Methodology* 12:81. [doi](https://doi.org/10.1186/1471-2288-12-81)
#' - Weissgerber TL, Milic NM, Winham SJ, Garovic VD (2015). Beyond bar and line graphs: time for a new data presentation paradigm. *PLoS Biology* 13(4):e1002128. [doi](https://doi.org/10.1371/journal.pbio.1002128)
#'
#' **Next:** [Module 04](04_probability_and_sampling.nb.html).
