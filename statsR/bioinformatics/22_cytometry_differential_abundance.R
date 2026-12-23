#' ---
#' title: "Applied 22 - Flow and mass cytometry: counting cells and measuring their state"
#' output: html_notebook
#' ---
#'

#' # Applied 22: Flow and mass cytometry: counting cells and measuring their state
#'
#' **Curriculum link:** Topic 22, equations (22.1)-(22.4)
#' ([Topic 22](../../../docs/topics/topic-22-flow-mass-and-imaging-cytometry.md))
#' **Core modules used:** 01 (what is n?), 02 (arcsinh), 13 ([offset](../../../docs/terms/offset.md)), 18 ([clustering](../../../docs/terms/clustering.md)), 19 ([batch effects](../../../docs/terms/batch-effect.md)), 33 (shrinking [variances](../../../docs/terms/variance.md)).
#'
#' **Reading order:** step 50 of 72, about 75 minutes.
#' **Next:** [Applied 23 Methylation](23_methylation_epigenomics.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 21 we had hundreds of cells per sample and thousands of genes. We added up the cells of each sample, because the patients are the replicates.
#'
#' Cytometry turns the numbers around: many thousands of cells, but only some tens of proteins. The proteins are marked with antibodies, and the instrument reads one cell after the other. A flow cytometer reads fluorescent dyes. A mass cytometer (CyTOF) reads metals; the first
#' large study measured 34 parameters in each cell (Bendall et al. 2011).
#'
#' Our example copies a well-known experiment. Bodenmiller et al. (2012) measured blood cells of eight donors, resting and after stimulation. We ask two questions:
#'
#' 1. Are there **more cells** of some type after stimulation?
#' 2. Do the cells of some type **change their state**, for example switch on a signal?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a scale for numbers around and below zero, eq. (2.5) | `transforms$arcsinh_transform` |
#' | finding cell types | `cluster$k_means` |
#' | from cells to one number per sample, eq. (22.1) | counts and medians |
#' | how many cells are enough? eq. (22.4) | simulation |
#' | more cells of a type? eq. (22.2) | a count model with an offset |
#' | a changed state? eq. (22.3) | a [linear model](../../../docs/terms/linear-regression.md) with [shrunken](../../../docs/terms/shrinkage-and-empirical-bayes.md) variances |
#' | the day of measurement | a batch term in the design |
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
cluster <- course$library("cluster")
models <- course$library("models")
transforms <- course$library("transforms")

course$setup("22_cytometry_differential_abundance")
set.seed(22)

#' ## 1. The experiment
#'
#' We simulate 8 donors with 2 samples each, resting and stimulated, and about 3,000 cells per sample. There are 5 cell types. Five proteins tell us the **type** of a cell (CD3, CD4, CD8, CD19, CD14). Two proteins tell us its **state**: pS6 and pERK are proteins with a
#' phosphate group, a sign that a signal is switched on.
#'
#' We build in two real changes, both in B cells: the stimulation makes them 1.6 times as common, and it raises their pS6. Nothing else reacts.
#'
#' One more detail: the samples were measured on two days.
#'

#+ experiment
donors <- 8
samples <- 16
donor <- rep(1:donors, each = 2)                                                       # one entry per sample
stimulated <- rep(0:1, donors)
day_2 <- ifelse(donor <= 7, stimulated, 1 - stimulated)                                # who was measured on day 2
cell_types <- c("CD4 T", "CD8 T", "B", "NK", "monocytes")
type_markers <- c("CD3", "CD4", "CD8", "CD19", "CD14")
state_markers <- c("pS6", "pERK")
profile <- rbind(c(4, 4, 0.5, 0.5, 0.5), c(4, 0.5, 4, 0.5, 0.5), c(0.5, 0.5, 0.5, 4, 0.5), c(0.5, 0.5, 2, 0.5, 0.5), c(0.5, 2, 0.5, 0.5, 4))
B <- 3                                                                                 # the row of the B cells

share <- matrix(c(0.30, 0.20, 0.15, 0.10, 0.25), samples, 5, byrow = TRUE) * exp(matrix(stats::rnorm(donors * 5, 0, 0.2), donors))[donor, ]
share[stimulated == 1, B] <- 1.6 * share[stimulated == 1, B]
share <- share / rowSums(share)
state <- 1.5 + array(stats::rnorm(donors * 10, 0, 0.2), c(donors, 5, 2))[donor, , ] + array(stats::rnorm(samples * 10, 0, 0.1), c(samples, 5, 2))   # donor and sample shifts
state[stimulated == 1, B, 1] <- state[stimulated == 1, B, 1] + 1.0                     # pS6 in stimulated B cells
state[, , 2] <- state[, , 2] + 0.6 * day_2                                             # the detail with the days

sample_of <- rep(1:samples, stats::rpois(samples, 3000))                               # the sample of each cell
n_cells <- length(sample_of)
true_type <- unlist(lapply(1:samples, function(i) sample(1:5, sum(sample_of == i), replace = TRUE, prob = share[i, ])))
signal <- cbind(profile[true_type, ] + stats::rnorm(5 * n_cells, 0, 0.5),
                sapply(1:2, function(j) state[cbind(sample_of, true_type, j)] + stats::rnorm(n_cells, 0, 0.6)))
raw <- 5 * sinh(signal) + stats::rnorm(length(signal), 0, 2)                           # what the instrument reports

cat(sprintf("%d cells, %d donors\n", n_cells, donors))
cat(sprintf("readings from %.0f to %.0f; below zero: %.0f%%\n", min(raw), max(raw), 100 * mean(raw < 0)))

#' **What you see.** Almost 50,000 cells, but only eight donors. The readings run from below zero to several hundreds or more. Values below zero are no error: the software subtracts a background, and for cells without the protein the rest can be negative.
#'

#' ## 2. A scale that can handle zero
#'
#' On the raw scale a few high values hide everything else. The logarithm would help, but it does not exist for zero and below. Cytometry uses the **arcsinh** (eq. (2.5)):
#'
#' $$z = \operatorname{arcsinh}\!\left(\frac{x}{c}\right) = \ln\!\left(\frac{x}{c} + \sqrt{\left(\frac{x}{c}\right)^2 + 1}\right)$$
#'
#' where $x$ is the reading and $c$ the **cofactor**. Around zero, up to about $c$, the scale is almost linear. Far above $c$ it is like a logarithm. Common choices are $c = 5$ for mass cytometry and about 150 for flow cytometry.
#'

#' ### Example 1: Five readings by hand
#'
#' **Goal.** Transform the readings $-10$, 0, 5, 50 and 500 with $c = 5$.
#'

#+ example_1
for (x in c(-10, 0, 5, 50, 500)) cat(sprintf("reading %4d: %6.2f\n", as.integer(x), asinh(x / 5)))

#' **What you see.** $-1.44$, 0, 0.88, 3.00, 5.30.
#'
#' **Why.** From 50 to 500 is a factor of 10, and the scale goes up by 2.3, which is $\ln 10$. This is what a logarithm does. And $-10$ is no problem.
#'
#' What happens with another cofactor? We look at CD19, the protein that marks B cells.
#'

#+ arcsinh
course$show_plot("arcsinh", function() {
  graphics::par(mfrow = c(1, 3))
  graphics::hist(raw[, 4], breaks = 100, col = plots$PALETTE[["grey"]], border = NA, xlab = "CD19", ylab = "cells", main = "raw readings")
  graphics::hist(transforms$arcsinh_transform(raw[, 4], 5), breaks = 100, col = plots$PALETTE[["blue"]], border = NA, xlab = "CD19", ylab = "cells", main = "cofactor 5")
  graphics::hist(transforms$arcsinh_transform(raw[, 4], 0.1), breaks = 100, col = plots$PALETTE[["red"]], border = NA, xlab = "CD19", ylab = "cells", main = "cofactor 0.1")
}, width = 14, height = 4)

#' **What you see.** Left: one spike at zero and a long flat tail. Middle: two groups, cells without CD19 and B cells with CD19. Right: with a cofactor that is much too small, the noise around zero is stretched, and the cells *without* CD19 fall into two groups. One of
#' them is not real.
#'
#' So the scale is part of the analysis. Finak et al. (2010) compared transformations on flow cytometry data and found that the choice changes the result of automatic cell sorting. Look at the [histograms](../../../docs/terms/histogram.md) before you go on.
#'

#' ## 3. Find the cell types
#'
#' For a long time people drew borders by hand on plots of two proteins ("gating"). With many proteins this is slow and hard to repeat, so programs do it by clustering. Weber and Robinson (2016) compared such methods; several worked well, and FlowSOM was also extremely fast. We use
#' [k-means](../../../docs/terms/k-means-and-silhouette.md) from Module 18.
#'
#' **One rule:** cluster on the type proteins only. If we also used pS6, a B cell with high pS6 could land in another cluster than a B cell with low pS6. Then we could not ask how pS6 changes *in B cells*.
#'

#+ clusters
z <- transforms$arcsinh_transform(raw, 5)
clustering <- cluster$k_means(z[, 1:5], 5, n_starts = 10)
names_of <- apply(clustering$centres, 1, function(centre) which.min(colSums((t(profile) - centre)^2)))      # compare with the known profiles
found_type <- names_of[clustering$labels]
cat(sprintf("cells in the right group: %.1f%%\n", 100 * mean(found_type == true_type)))

medians <- t(sapply(1:5, function(k) apply(z[found_type == k, 1:5], 2, stats::median)))
dimnames(medians) <- list(cell_types, type_markers)
shown <- sample(n_cells, 4000)
type_colours <- plots$PALETTE[c("blue", "purple", "green", "orange", "red")]
course$show_plot("clusters", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4.5, 6, 3, 5))
  plots$heatmap(medians, colours = grDevices::hcl.colors(20, "viridis"), main = "What each cluster looks like", key_label = "median")
  graphics::par(mar = c(4.5, 4.5, 3, 1))
  graphics::plot(z[shown, 2], z[shown, 3], pch = 19, cex = 0.3, col = type_colours[found_type[shown]], xlab = "CD4 (arcsinh)", ylab = "CD8 (arcsinh)", main = "4,000 of the cells")
  graphics::legend("topright", bty = "n", pch = 19, col = type_colours, legend = cell_types)
}, width = 13, height = 4.8)

#' **What you see.** Left: this table is how clusters get their names. High CD3 and CD4 means CD4 T cell, high CD19 means B cell. Right: two of the five proteins already separate most groups.
#'
#' Our groups are clean. Real ones are not, and the number of clusters is a choice. Repeat the analysis with another number and report whether the result stays.
#'

#' ## 4. From cells to samples
#'
#' The donor is the replicate, not the cell. So we go from 48,000 cells to two small tables (eq. (22.1)):
#'
#' $$Y_{ci} = \text{number of cells of type } c \text{ in sample } i, \qquad \bar m_{cji} = \text{median of protein } j \text{ in these cells}$$
#'
#' The first table answers "more cells?", the second one "changed state?".
#'

#+ two_tables
counts <- t(sapply(1:5, function(k) tabulate(sample_of[found_type == k], samples)))
state_median <- array(NA_real_, c(5, 2, samples))
for (k in 1:5) for (j in 1:2) state_median[k, j, ] <- tapply(z[found_type == k, 5 + j], sample_of[found_type == k], stats::median)
dimnames(counts) <- list(cell_types, paste0("D", donor, ifelse(stimulated == 1, " stim", " rest")))
print(counts[, 1:6])

#' **What you see.** The first three donors. B cells go up from "rest" to "stim" in each of them.
#'

#' ### Example 2: How many cells are enough?
#'
#' **Goal.** Some cell types are rare. We count $Y$ cells of a type. How exact is this count?
#'
#' Counting alone gives a relative error of (eq. (22.4))
#'
#' $$\text{relative error} \approx \frac{1}{\sqrt{Y}}$$
#'
#' But the donors differ too. If the true share varies between donors by 20%, the relative error of one sample is $\sqrt{1/Y + 0.2^2}$. This is the same sum as in RNA-seq (Module 20): counting noise plus real variation.
#'

#+ rare_cells
for (cells_counted in c(25, 100, 400, 10000)) {
  cat(sprintf("%6d cells: counting error %.0f%%, with donors %.0f%%\n", as.integer(cells_counted), 100 / sqrt(cells_counted), 100 * sqrt(1 / cells_counted + 0.2^2)))
}

course$show_plot("rare_cells", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4.5, 4.5, 1, 1))
  breaks <- seq(0, 0.3, by = 0.005)
  few <- 100 * stats::rbinom(4000, 20000, 0.001) / 20000
  many <- 100 * stats::rbinom(4000, 500000, 0.001) / 500000
  graphics::hist(many, breaks, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6), border = NA, xlim = c(0, 0.2), xlab = "measured share of a rare type (%)", ylab = "simulated samples", main = "")
  graphics::hist(few, breaks, col = grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.6), border = NA, add = TRUE)
  graphics::abline(v = 0.1, lty = 2)
  graphics::legend("topleft", bty = "n", cex = 0.9, pch = c(15, 15, NA), lty = c(NA, NA, 2), col = c(plots$PALETTE[c("orange", "blue")], "black"), legend = c("20,000 cells measured", "500,000 cells measured", "truth"))
  grid <- exp(seq(log(5), log(10000), length.out = 100))
  graphics::plot(grid, 100 / sqrt(grid), type = "l", lwd = 2, log = "x", col = plots$PALETTE[["grey"]], ylim = c(0, 50), xlab = "cells counted of this type", ylab = "relative error of one sample (%)")
  graphics::lines(grid, 100 * sqrt(1 / grid + 0.2^2), lwd = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topright", bty = "n", lwd = 2, col = plots$PALETTE[c("grey", "red")], legend = c("counting error only", "counting error and donors"))
}, width = 13, height = 4.2)

#' **What you see.** Left: a cell type with a share of 0.1%. With 20,000 cells we count about 20 of them, and the result is anything between 0.05% and 0.15%. With 500,000 cells it is close to the truth. Right: beyond some hundreds of counted cells the red line is flat.
#' More cells no longer help, only more donors do.
#'
#' **Why it matters.** Fix the smallest number of cells you accept *before* you look at the results.
#'

#' ## 5. Are there more cells of some type?
#'
#' We model the counts with the total as offset (eq. (22.2)):
#'
#' $$\log \mathbb{E}[Y_{ci}] = \log(\text{all cells in sample } i) + \text{donor} + \beta_c\,\text{stimulated}$$
#'
#' $\beta_c$ is the change in the *share* of type $c$. The donor is in the model because each donor gave both samples. This is the count model of Modules 20 and 21. The program `diffcyt` (Weber et al. 2019) does the same kind of test: it makes many small clusters and
#' uses methods from RNA-seq for each of them.
#'

#+ abundance
design <- cbind(1, stimulated, sapply(2:donors, function(d) donor == d))
total <- colSums(counts)
abundance <- as.data.frame(t(sapply(1:5, function(k) {
  fit <- summary(stats::glm(counts[k, ] ~ design - 1, family = stats::quasipoisson, offset = log(total)))$coefficients[2, ]
  c(log2_change = fit[[1]] / log(2), error = fit[[2]] / log(2), p = fit[[4]])
})), row.names = cell_types)
abundance$p_adjusted <- stats::p.adjust(abundance$p, "BH")
course$show_table(abundance, digits = 3)

course$show_plot("abundance", function() {
  graphics::par(mfrow = c(1, 2))
  b_share <- matrix(100 * counts[B, ] / total, nrow = 2)                                 # resting, stimulated
  graphics::matplot(0:1, b_share, type = "b", pch = 19, lty = 1, col = plots$PALETTE[["green"]], xlim = c(-0.3, 1.3), xaxt = "n", xlab = "", ylab = "share of B cells (%)", main = "One line per donor")
  graphics::axis(1, at = 0:1, labels = c("resting", "stimulated"))
  half <- stats::qt(0.975, 7) * abundance$error
  graphics::plot(1:5, abundance$log2_change, pch = 19, col = plots$PALETTE[["purple"]], ylim = range(abundance$log2_change - half, abundance$log2_change + half), xaxt = "n", xlab = "", ylab = "log2 change of the share", main = "All types, with 95% intervals")
  graphics::segments(1:5, abundance$log2_change - half, 1:5, abundance$log2_change + half, lwd = 2, col = plots$PALETTE[["purple"]])
  graphics::axis(1, at = 1:5, labels = cell_types)
  graphics::abline(h = 0, lty = 2)
}, width = 13, height = 4.2)

#' **What you see.** The share of B cells goes up in every donor. The estimate is a bit below $\log_2 1.6 = 0.68$, and all other types go down a little.
#'
#' **Why.** We built in no loss of other cells. But the shares add up to 100%, so when B cells grow, the others must shrink (Module 21, section 6). With a counted volume of blood you could give numbers of cells instead of shares.
#'

#' ## 6. Do the cells change their state?
#'
#' Now the medians. For each cell type and each state protein we fit a linear model (eq. (22.3)):
#'
#' $$\bar m_{cji} = \text{donor} + \beta_{cj}\,\text{stimulated} + \varepsilon$$
#'
#' This gives $5 \times 2 = 10$ tests. Each one estimates its variance from only 7 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). As in Module 33 we let the tests share information (Smyth 2004): each variance is pulled towards the typical one (eq. (20.6)),
#'
#' $$\tilde s^2 = \frac{d_0 s_0^2 + d s^2}{d_0 + d}$$
#'
#' where $s^2$ is the variance of one test with $d = 7$ degrees of freedom, $s_0^2$ the median variance of all tests, and $d_0$ says how strongly we pull. We take $d_0 = 4$; the package `limma` estimates it from the data.
#'

#+ state
state_tests <- function(design) {
  Y <- cbind(t(state_median[, 1, ]), t(state_median[, 2, ]))                             # one column per test
  result <- models$fit_every_gene(Y, design)
  d <- samples - ncol(design)
  d0 <- 4
  result$se <- sqrt((d0 * stats::median(result$se^2) + d * result$se^2) / (d0 + d))
  result$p <- 2 * stats::pt(-abs(result$estimate / result$se), d0 + d)
  result$p_adjusted <- stats::p.adjust(result$p, "BH")
  result$half_width <- stats::qt(0.975, d0 + d) * result$se
  rownames(result) <- paste(rep(cell_types, 2), rep(state_markers, each = 5), sep = ", ")
  result
}

draw_changes <- function(tables, colours, labels, ylab, position = "topright") {
  limits <- range(sapply(tables, function(part) c(part$estimate - part$half_width, part$estimate + part$half_width)), 0)
  graphics::plot(NULL, xlim = c(0.7, 5.3), ylim = limits + c(0, 0.35 * diff(limits)), xaxt = "n", xlab = "", ylab = ylab)
  graphics::axis(1, at = 1:5, labels = cell_types)
  graphics::abline(h = 0, lty = 2)
  for (i in seq_along(tables)) {
    x <- 1:5 + 0.2 * (i - 1.5)
    graphics::segments(x, tables[[i]]$estimate - tables[[i]]$half_width, x, tables[[i]]$estimate + tables[[i]]$half_width, lwd = 2, col = colours[i])
    graphics::points(x, tables[[i]]$estimate, pch = 19, col = colours[i])
  }
  graphics::legend(position, bty = "n", pch = 19, col = colours, legend = labels)
}

without_day <- state_tests(design)
course$show_table(without_day[, c("estimate", "se", "p", "p_adjusted")], digits = 3)
course$show_plot("state", function() {
  draw_changes(list(without_day[1:5, ], without_day[6:10, ]), plots$PALETTE[c("blue", "orange")], state_markers, "change after stimulation (arcsinh)")
}, width = 8, height = 4.2)

#' **What you see.** pS6 goes up in B cells, as built in. But pERK goes up in **every** cell type, and we did not build in any reaction of pERK.
#'
#' When everything moves together, think of the instrument first.
#'

#' ### Example 3: How many tests?
#'
#' **Goal.** A real panel has 20 clusters, 15 state proteins and 3 comparisons. How many tests is this? What would [Bonferroni](../../../docs/terms/bonferroni-correction.md) ask for?
#'

#+ example_3
tests <- 20 * 15 * 3
cat(sprintf("%d tests, Bonferroni threshold %.6f\n", as.integer(tests), 0.05 / tests))

#' **What you see.** 900 tests, and a threshold of about 0.00006.
#'
#' **Why it matters.** Correct for all clusters, proteins and comparisons together, not for each protein alone. The usual choice is the [false discovery rate](../../../docs/terms/false-discovery-rate.md) over the whole table (Module 08).
#'

#' ## 7. The day of measurement
#'
#' The samples were measured on two days. Let us look at who was measured when.
#'

#+ days
print(table(ifelse(stimulated == 1, "stimulated", "resting"), ifelse(day_2 == 1, "day 2", "day 1")))

course$show_plot("days", function() {
  average <- colMeans(state_median[, 2, ])                                             # pERK, average of the five types
  graphics::plot(stimulated, average, type = "n", xlim = c(-0.3, 1.9), xaxt = "n", xlab = "", ylab = "pERK, mean of the medians")
  graphics::axis(1, at = 0:1, labels = c("resting", "stimulated"))
  graphics::segments(0, average[stimulated == 0], 1, average[stimulated == 1], col = plots$PALETTE[["light"]])
  graphics::points(stimulated, average, pch = 19, cex = 1.4, col = plots$PALETTE[c("blue", "red")][day_2 + 1])
  graphics::legend("right", bty = "n", pch = 19, col = plots$PALETTE[c("blue", "red")], legend = c("measured on day 1", "measured on day 2"))
}, width = 8, height = 4.2)

#' **What you see.** Seven of the eight stimulated samples were measured on day 2. In the one donor measured the other way round, pERK goes *down* after stimulation. So pERK follows the day, not the stimulation.
#'
#' Such shifts are common. Finck et al. (2013) followed one blood sample on a mass cytometer for a month. The median signal changed by up to 4.9-fold. After a correction with metal beads, which are measured together with the cells, it was 1.3-fold.
#'
#' We put the day into the model (Module 19).
#'

#+ day_in_model
with_day <- state_tests(cbind(design, day_2))
course$show_plot("day_in_model", function() {
  draw_changes(list(without_day[6:10, ], with_day[6:10, ]), plots$PALETTE[c("red", "blue")], c("without the day", "with the day in the model"), "change of pERK (arcsinh)")
}, width = 8.5, height = 4.2)
course$show_table(data.frame(p_adjusted_without_day = without_day$p_adjusted, p_adjusted_with_day = with_day$p_adjusted, row.names = rownames(with_day)), digits = 3)

#' **What you see.** The pERK changes are gone, and pS6 in B cells is still there. But the model could only do this because of one donor. If all stimulated samples had been measured on day 2, nobody could separate the two.
#'

#' ### Example 4: Plan the days
#'
#' **Goal.** Eight donors, two samples each, two days. In $k$ donors the stimulated sample is measured on day 2, in the others on day 1. How exact is the effect of the stimulation when the day is in the model?
#'
#' The error follows from the design alone, before any measurement: it is $\sigma\sqrt{[(X^\top X)^{-1}]_{22}}$, with the [design matrix](../../../docs/terms/design-matrix.md) $X$ and the noise $\sigma$ of one sample.
#'

#+ example_4
for (k in 4:8) {
  x <- cbind(design, ifelse(donor <= k, stimulated, 1 - stimulated))
  if (qr(x)$rank < ncol(x)) {
    cat(sprintf("%d and %d donors: not possible to estimate\n", k, 8L - k))
  } else {
    cat(sprintf("%d and %d donors: error %.2f sigma\n", k, 8L - k, sqrt(solve(crossprod(x))[2, 2])))
  }
}

#' **What you see.** The balanced plan (4 and 4) has the smallest error, 0.50. The plan with 7 and 1 has 0.76. With 8 and 0 there is no answer at all.
#'
#' **Why.** Only donors measured in different orders tell the day and the stimulation apart. An even better plan: measure both samples of a donor on the *same* day. Then the day cancels out in each donor.
#'
#' With more days than two, also measure the same reference sample every time. Schuyler et al. (2019) and Van Gassen et al. (2020, CytoNorm) use such shared samples to learn and remove the shift of each day.
#'

#' ## 8. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | raw readings | arcsinh with a cofactor for the instrument; look at the histograms |
#' | signals leak from one channel into another (spillover) | correct it before everything else. It is smaller in mass cytometry, but it is there (Chevrier et al. 2018) |
#' | cell types | cluster on type proteins only; check with another number of clusters |
#' | "are there more cells?" | counts per sample, count model with offset |
#' | "are the cells activated?" | medians per sample, linear model with shrunken variances |
#' | cells change gradually, without clear groups | a method without fixed clusters, for example Milo, which uses small overlapping neighbourhoods (Dann et al. 2022) |
#' | several days of measurement | both conditions on every day, a reference sample on every day, the day in the model |
#' | images instead of single cells in liquid | imaging mass cytometry measures tens of proteins in tissue (Giesen et al. 2014). Many cells of one patient are still one patient |
#'

#' ## What to take away
#'
#' 1. Donors are replicates. Cells are not, no matter how many.
#' 2. arcsinh works for values around zero. The cofactor can create or hide groups.
#' 3. Cluster on type proteins, test on state proteins.
#' 4. Two tables carry the whole analysis: counts and medians per sample.
#' 5. Rare cells need many measured cells: 100 counted cells give 10% counting error.
#' 6. If one protein changes in all cell types, check the day of measurement.
#'
#' ## Sources
#'
#' - Bendall SC, et al. (2011). Single-cell mass cytometry of differential immune and drug responses across a human hematopoietic continuum. *Science* 332(6030):687-696. [doi](https://doi.org/10.1126/science.1198704)
#' - Bodenmiller B, et al. (2012). Multiplexed mass cytometry profiling of cellular states perturbed by small-molecule regulators. *Nature Biotechnology* 30(9):858-867. [doi](https://doi.org/10.1038/nbt.2317)
#' - Chevrier S, et al. (2018). Compensation of signal spillover in suspension and imaging mass cytometry. *Cell Systems* 6(5):612-620. [doi](https://doi.org/10.1016/j.cels.2018.02.010)
#' - Dann E, Henderson NC, Teichmann SA, Morgan MD, Marioni JC (2022). Differential abundance testing on single-cell data using k-nearest neighbor graphs. *Nature Biotechnology* 40(2):245-253. [doi](https://doi.org/10.1038/s41587-021-01033-z)
#' - Finak G, Perez JM, Weng A, Gottardo R (2010). Optimizing transformations for automated, high throughput analysis of flow cytometry data. *BMC Bioinformatics* 11:546. [doi](https://doi.org/10.1186/1471-2105-11-546)
#' - Finck R, et al. (2013). Normalization of mass cytometry data with bead standards. *Cytometry Part A* 83(5):483-494. [doi](https://doi.org/10.1002/cyto.a.22271)
#' - Giesen C, et al. (2014). Highly multiplexed imaging of tumor tissues with subcellular resolution by mass cytometry. *Nature Methods* 11(4):417-422. [doi](https://doi.org/10.1038/nmeth.2869)
#' - Schuyler RP, et al. (2019). Minimizing batch effects in mass cytometry data. *Frontiers in Immunology* 10:2367. [doi](https://doi.org/10.3389/fimmu.2019.02367)
#' - Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:Article3. [doi](https://doi.org/10.2202/1544-6115.1027)
#' - Van Gassen S, Gaudilliere B, Angst MS, Saeys Y, Aghaeepour N (2020). CytoNorm: a normalization algorithm for cytometry data. *Cytometry Part A* 97(3):268-278. [doi](https://doi.org/10.1002/cyto.a.23904)
#' - Weber LM, Robinson MD (2016). Comparison of clustering methods for high-dimensional single-cell flow and mass cytometry data. *Cytometry Part A* 89(12):1084-1096. [doi](https://doi.org/10.1002/cyto.a.23030)
#' - Weber LM, Nowicka M, Soneson C, Robinson MD (2019). diffcyt: Differential discovery in high-dimensional cytometry via high-resolution clustering. *Communications Biology* 2:183. [doi](https://doi.org/10.1038/s42003-019-0415-5)
#'
#' **Next:** [Applied 23 Methylation](23_methylation_epigenomics.nb.html).
#'
