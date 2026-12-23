#' ---
#' title: "Applied 23 - DNA methylation: scales, cell mixtures and regions"
#' output: html_notebook
#' ---
#'

#' # Applied 23: DNA methylation: scales, cell mixtures and regions
#'
#' **Curriculum link:** Topic 23, equations (23.1)-(23.3)
#' ([Topic 23](../../../docs/topics/topic-23-dna-methylation-and-epigenomics.md))
#' **Core modules used:** 02 (beta and [M-values](../../../docs/terms/beta-value-and-m-value.md)), 08 (many tests), 12 (regression), 13 (counts), 32 ([confounders](../../../docs/terms/confounder.md) and [mediators](../../../docs/terms/mediator.md)).
#'
#' **Reading order:** step 51 of 72, about 75 minutes.
#' **Next:** [Module 58 Peaks: CUT&RUN, CUT&Tag and ChIP-seq](58_peaks_and_binding.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 22 the share of one cell type went up, and the shares of all others had to go down. Mixtures of cells come back here, and this time they are hidden inside every single number.
#'
#' DNA methylation is a small chemical mark on the letter C, mostly where a C is followed by a G (a **[CpG](../../../docs/terms/cpg.md)**). In one DNA molecule a CpG has the mark or not. In a blood sample with many cells we measure the **share** of molecules with the mark. Arrays measure this share
#' at more than 450,000 CpGs (Phipson et al. 2016).
#'
#' We compare 30 patients and 30 controls. The question is simple: at which CpGs do they differ? The answer needs care at every step.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a scale for shares, eq. (23.1) | `transforms$beta_to_m`, `transforms$m_to_beta` |
#' | a sample is a mixture of cell types, eq. (23.3) | [least squares](../../../docs/terms/least-squares.md) on reference profiles |
#' | the same test for each CpG, with and without cell shares | `models$fit_every_gene` |
#' | counts of methylated reads, eq. (23.2) | `lbeta` and `optim` |
#' | regions instead of single CpGs | [permutation](../../../docs/terms/permutation-test.md) |
#' | groups that differ in spread | a [t-test](../../../docs/terms/t-test.md) on distances from the median |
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
transforms <- course$library("transforms")

course$setup("23_methylation_epigenomics")
set.seed(23)

#' ## 1. Two scales for one number
#'
#' An array reports two signals for each CpG: $M_{\text{int}}$ from methylated and $U_{\text{int}}$ from unmethylated molecules. From these we get two numbers (eq. (23.1)):
#'
#' $$\beta = \frac{M_{\text{int}}}{M_{\text{int}} + U_{\text{int}} + \alpha}, \qquad M = \log_2\frac{\beta}{1-\beta}$$
#'
#' The **beta value** $\beta$ is the share of methylated molecules, between 0 and 1. The constant $\alpha$ (often 100) keeps weak signals stable. The **M-value** has no limits; $M=0$ means $\beta=0.5$.
#'
#' We simulate 3,000 CpGs in 20 samples. On the M scale, all of them have the same noise.
#'

#+ beta_and_m
m_values <- stats::rnorm(3000, 0, 2.5) + matrix(stats::rnorm(3000 * 20, 0, 0.4), 3000)
beta_values <- transforms$m_to_beta(m_values)

course$show_plot("beta_and_m", function() {
  graphics::par(mfrow = c(1, 2))
  for (part in list(list(beta_values, "beta value", "orange", 0.09), list(m_values, "M-value", "blue", 0.75))) {
    graphics::plot(rowMeans(part[[1]]), apply(part[[1]], 1, stats::sd), pch = 19, cex = 0.35, col = grDevices::adjustcolor(plots$PALETTE[[part[[3]]]], 0.5), ylim = c(0, part[[4]]), xlab = paste("mean", part[[2]], "of a CpG"), ylab = "standard deviation")
  }
}, width = 12, height = 4)

#' **What you see.** Left: an arch. Near 0 and 1 the values are squeezed, in the middle they have room. Right: the spread is the same everywhere.
#'
#' **Why it matters.** A [linear model](../../../docs/terms/linear-regression.md) assumes equal spread. Du et al. (2010) mixed samples with known methylation and compared both scales: tests on M-values worked much better for CpGs near 0 and 1. Their advice is the rule until today: **test on M-values, report beta values.**
#'

#' ### Example 1: Back to beta
#'
#' **Goal.** A CpG goes up by 1 on the M scale. What is this in beta, if we start at 0.5? And if we start at 0.9?
#'

#+ example_1
for (start in c(0.5, 0.9)) {
  after <- transforms$m_to_beta(transforms$beta_to_m(start) + 1)
  cat(sprintf("from %.1f to %.3f: change %+.3f\n", start, after, after - start))
}

#' **What you see.** $+0.167$ and $+0.047$.
#'
#' **Why.** The same step on the M scale is a small step in beta near the border. So always report the beta values of both groups, not only the change in M.
#'

#' ## 2. Blood is a mixture
#'
#' Blood contains several cell types, and each type has its own methylation. So the beta value of a blood sample is an average over the types. With only two types, neutrophils and lymphocytes:
#'
#' $$\beta_{\text{blood}} = w\,\beta_{\text{neutrophil}} + (1-w)\,\beta_{\text{lymphocyte}}$$
#'
#' where $w$ is the share of neutrophils. If the patients have more neutrophils, for example from an inflammation, then every CpG that differs between the two cell types will differ between patients and controls.
#'
#' We simulate 2,000 CpGs. 300 of them differ between the cell types. The disease itself changes 60 others.
#'

#+ mixture
people <- 60
cpgs <- 2000
patient <- rep(0:1, each = 30)
w <- pmin(pmax(stats::rnorm(people, 0.50 + 0.16 * patient, 0.08), 0.2), 0.9)            # share of neutrophils
kind <- rep(c("differs between cell types", "changed by the disease", "nothing"), c(300, 60, 1640))

base <- stats::rnorm(cpgs, 0, 2)
gap <- ifelse(kind == "differs between cell types", 1.5, 0)
neutrophil <- transforms$m_to_beta(base + gap)                                          # pure cell types
lymphocyte <- transforms$m_to_beta(base - gap)
mixture <- outer(w, neutrophil) + outer(1 - w, lymphocyte)
m_blood <- transforms$beta_to_m(mixture) + 0.8 * outer(patient, kind == "changed by the disease") + matrix(stats::rnorm(people * cpgs, 0, 0.4), people)
beta_blood <- transforms$m_to_beta(m_blood)

example <- which.min(abs(base[1:300]))                                                  # a CpG in the middle of the scale
colours <- plots$PALETTE[c("blue", "red")][patient + 1]
course$show_plot("mixture", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(patient + stats::runif(people, -0.12, 0.12), w, pch = 19, col = colours, xlim = c(-0.5, 1.5), xaxt = "n", xlab = "", ylab = "share of neutrophils")
  graphics::axis(1, at = 0:1, labels = c("controls", "patients"))
  graphics::plot(w, beta_blood[, example], pch = 19, col = colours, xlab = "share of neutrophils", ylab = "beta value of one CpG", main = "The disease does nothing to this CpG")
}, width = 12, height = 4.2)

#' **What you see.** Left: patients (red) have more neutrophils. Right: this CpG follows the share of neutrophils. The red points are higher because the *mixture* differs, not because any cell has changed.
#'
#' This is a real problem. Jaffe and Irizarry (2014) looked at five published blood studies of age. The mixture of cells changes with age, and it explained much of the variation in methylation.
#'

#' ## 3. Read the mixture from the data
#'
#' Usually nobody counted the cells. But the methylation itself tells us the mixture, if we know the profiles of pure cell types. Houseman et al. (2012) had this idea. For each sample we look for the shares $\mathbf{w}$ that explain it best (eq. (23.3)):
#'
#' $$\hat{\mathbf{w}} = \arg\min_{\mathbf{w}\ge 0,\ \sum_c w_c = 1}\ \lVert\mathbf{y} - \mathbf{R}\,\mathbf{w}\rVert^2$$
#'
#' where $\mathbf{y}$ holds the beta values of the sample, and $\mathbf{R}$ has one column per pure cell type. With two types this is only a regression line without intercept: $y - \beta_{\text{lymphocyte}} = w\,(\beta_{\text{neutrophil}} - \beta_{\text{lymphocyte}})$. Module 42 treats more
#' types.
#'

#+ estimated_shares
marker <- kind == "differs between cell types"                                          # known from pure cells
difference <- neutrophil[marker] - lymphocyte[marker]
w_estimated <- pmin(pmax(drop(sweep(beta_blood[, marker], 2, lymphocyte[marker]) %*% difference) / sum(difference^2), 0), 1)
cat(sprintf("largest error: %.3f\n", max(abs(w_estimated - w))))

course$show_plot("estimated_shares", function() {
  graphics::plot(w, w_estimated, pch = 19, col = colours, xlab = "true share of neutrophils", ylab = "share estimated from methylation")
  graphics::abline(0, 1, lty = 2)
}, width = 6.5, height = 4.6)

#' **What you see.** The estimates are close to the truth. In real life this depends on good profiles of pure cells, from the same tissue.
#'

#' ## 4. Test each CpG
#'
#' For each CpG we fit a linear model to the M-values, once without and once with the estimated share $\hat w$:
#'
#' $$M = b_0 + b_1\,\text{patient} + b_2\,\hat w + \varepsilon$$
#'

#+ with_and_without_shares
designs <- list("without cell shares" = cbind(1, patient), "with cell shares" = cbind(1, patient, w_estimated))
order <- c("changed by the disease", "differs between cell types", "nothing")
found <- t(sapply(designs, function(x) tapply(stats::p.adjust(models$fit_every_gene(m_blood, x)$p, "BH") < 0.05, kind, sum)[order]))
course$show_table(as.data.frame(found), digits = 0)

course$show_plot("with_and_without_shares", function() {
  graphics::par(mar = c(4.5, 10, 1, 1))
  graphics::barplot(t(found[2:1, ]), horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("green", "orange", "grey")], xlab = "CpGs found (adjusted p < 0.05)")
  graphics::legend("bottomright", bty = "n", fill = plots$PALETTE[c("green", "orange", "grey")], border = NA, legend = order)
}, width = 9, height = 3.4)

#' **What you see.** Without the shares, most of the "disease CpGs" are only marks of the neutrophils. With the shares, nearly all of these disappear, and nearly all of the 60 true ones stay.
#'
#' **Should you always do this?** Think first (Module 32):
#'
#' - The mixture differs for another reason, and you want changes *inside* cells: put the shares into the model.
#' - The disease changes the mixture, and this is a part of its effect: the shares are a mediator. With them in the model you see only the rest of the effect.
#' - The mixture itself is interesting: then the shares are your result.
#'
#' **How small must p be?** We tested 2,000 CpGs. The newer EPIC arrays have many more. Mansell et al. (2019) simulated studies without any effect and propose $p < 9\times10^{-8}$ for EPIC arrays.
#'

#' ## 5. Counting reads
#'
#' Sequencing gives counts: of $N$ reads at a CpG, $y$ are methylated. The simplest test adds up all reads of a group and compares two shares. This makes the old mistake again: reads are not people. Two people differ in their true share, no matter how many reads we have.
#'
#' The **[beta-binomial](../../../docs/terms/beta-binomial-distribution.md) model** has both parts (eq. (23.2)):
#'
#' $$y \sim \mathrm{Binomial}(N, \pi), \qquad \pi \sim \mathrm{Beta}(a, b), \qquad \operatorname{logit}\frac{a}{a+b} = b_0 + b_1\,\text{group}$$
#'
#' Each person has an own share $\pi$. The [variance](../../../docs/terms/variance.md) of $y$ is $N\pi_0(1-\pi_0)\,[1+(N-1)\rho]$, with the mean share $\pi_0 = a/(a+b)$ and $\rho = 1/(a+b+1)$. The number $\rho$ says how much people differ.
#'

#' ### Example 2: When do people matter more than reads?
#'
#' **Goal.** Let $\rho = 0.05$. By which factor is the variance larger than for a plain [binomial](../../../docs/terms/binomial-distribution.md), with 2 reads and with 200 reads?
#'

#+ example_2
for (reads in c(2, 200)) cat(sprintf("%d reads: factor %.2f\n", as.integer(reads), 1 + (reads - 1) * 0.05))

#' **What you see.** 1.05 and 10.95.
#'
#' **Why.** With 2 reads, the few reads are the problem, and the binomial is nearly right. With 200 reads, the differences between people dominate, and the binomial is wrong by a factor of 11.
#'
#' Now we compare three tests on 10 against 10 people. The number of reads per person varies from 2 to 200. We use 300 CpGs without a difference, and 300 CpGs in which the share differs by 0.2.
#'

#+ three_tests
group <- rep(0:1, each = 10)

beta_binomial_p <- function(y, N) {
  loss <- function(parameters, x) {
    k <- length(parameters)
    mean <- stats::plogis(drop(x %*% parameters[-k]))
    total <- exp(parameters[k])                                                          # total is a + b
    -sum(lchoose(N, y) + lbeta(y + mean * total, N - y + (1 - mean) * total) - lbeta(mean * total, (1 - mean) * total))
  }
  small <- stats::optim(c(0, 2), loss, x = matrix(1, 20, 1))$value
  big <- stats::optim(c(0, 0, 2), loss, x = cbind(1, group))$value
  stats::pchisq(max(0, 2 * (small - big)), 1, lower.tail = FALSE)                        # likelihood ratio test
}

three_tests <- function(change) {
  N <- round(exp(stats::runif(20, log(2), log(200))))
  middle <- stats::runif(1, 0.3, 0.7)
  mean <- middle + change * (group - 0.5)
  y <- stats::rbinom(20, N, stats::rbeta(20, 19 * mean, 19 * (1 - mean)))                # a + b = 19 gives rho = 0.05
  table <- rbind(tapply(y, group, sum), tapply(N - y, group, sum))
  c(stats::chisq.test(table, correct = FALSE)$p.value, stats::t.test((y / N)[group == 1], (y / N)[group == 0], var.equal = TRUE)$p.value, beta_binomial_p(y, N))
}

reads_table <- sapply(c("false alarms" = 0, "true changes found" = 0.2), function(change) rowMeans(replicate(300, three_tests(change)) < 0.05))
rownames(reads_table) <- c("all reads added up", "t-test on shares", "beta-binomial")
course$show_table(as.data.frame(reads_table), digits = 2)

course$show_plot("three_tests", function() {
  graphics::par(mar = c(4.5, 10, 1, 1))
  graphics::barplot(t(reads_table[3:1, ]), beside = TRUE, horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("red", "green")], xlim = c(0, 1.5), xlab = "share of CpGs with p < 0.05")
  graphics::abline(v = 0.05, lty = 2)
  graphics::legend("right", bty = "n", pch = c(15, 15, NA), lty = c(NA, NA, 2), col = c(plots$PALETTE[c("green", "red")], "black"), legend = c("true changes found", "false alarms", "5%"))
}, width = 8.5, height = 3.8)

#' **What you see.** Adding up all reads gives false alarms in about one of three CpGs without a difference. The t-test on one share per person is honest, but it finds fewer changes, because it trusts a person with 2 reads as much as a person with 200. The beta-binomial
#' finds many more. Its false alarms are near 9%, a bit too many: with 20 people the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio test is only an approximation (as in Module 21, few people need care).
#'
#' Programs for real data use this idea: Dolzhenko and Smith (2014) for beta-binomial regression, and Feng et al. (2014, DSS), who also share information between CpGs. This helps most with few replicates.
#'

#' ## 6. Neighbours belong together
#'
#' CpGs close to each other often change together. A whole region with a small change is easier to believe than one CpG with a big one. So we can average the t statistics of 7 neighbours. But neighbours are also alike when nothing happens. If we treat them as independent, we fool
#' ourselves again.
#'
#' The honest way: shuffle the group labels many times, and each time write down the largest average along the whole stretch. This keeps the likeness of the neighbours as it is. Jaffe et al. (2012) call the search "bump hunting".
#'

#+ regions
positions <- 200
half <- 20
label <- rep(0:1, each = half)
region <- 1:positions >= 91 & 1:positions <= 111

t_statistics <- function(labels, y) {                                                    # one row of labels per shuffle
  mean_difference <- (labels %*% y - (1 - labels) %*% y) / half
  rest <- matrix(colSums(sweep(y, 2, colMeans(y))^2), nrow(labels), ncol(y), byrow = TRUE) - half / 2 * mean_difference^2
  mean_difference / sqrt(rest / (2 * half - 2) * 2 / half)
}

average_of_7 <- function(t) {
  Reduce(`+`, lapply(0:6, function(shift) t[, (1:(positions - 6)) + shift, drop = FALSE])) / 7
}

one_stretch <- function(change) {
  y <- matrix(stats::rnorm(2 * half * positions), 2 * half)
  for (k in 2:positions) y[, k] <- 0.7 * y[, k - 1] + sqrt(1 - 0.49) * y[, k]            # each CpG is like its neighbour, correlation 0.7
  y <- 0.5 * y + change * outer(label, region)
  t <- t_statistics(t(label), y)
  shuffled <- t(replicate(200, sample(label)))
  limit <- stats::quantile(apply(abs(average_of_7(t_statistics(shuffled, y))), 1, max), 0.95)
  list(t = t[1, ], average = average_of_7(t)[1, ], limit = limit)
}

line_single <- stats::qt(1 - 0.025 / positions, 2 * half - 2)                             # Bonferroni for single CpGs
line_naive <- stats::qnorm(1 - 0.025 / positions) / sqrt(7)                               # as if 7 neighbours were independent
runs <- NULL
rows <- sapply(c("false alarms" = 0, "region found" = 0.4), function(change) {
  runs <<- replicate(300, one_stretch(change), simplify = FALSE)                         # keeps the last runs for the figure
  rowMeans(sapply(runs, function(run) c(max(abs(run$t)) > line_single, max(abs(run$average)) > line_naive, max(abs(run$average)) > run$limit)))
})
rownames(rows) <- c("single CpGs, Bonferroni", "average of 7, as if independent", "average of 7, shuffled labels")
course$show_table(as.data.frame(rows), digits = 2)

run <- Find(function(run) max(abs(run$t)) < line_single && max(abs(run$average)) > run$limit, runs)     # an example
course$show_plot("regions", function() {
  graphics::par(mfrow = c(2, 1), mar = c(2.5, 4.5, 1, 1))
  shade <- grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.2)
  graphics::plot(run$t, pch = 19, cex = 0.6, col = plots$PALETTE[["grey"]], ylim = c(-4, 6.5), xlab = "", ylab = "t of single CpGs")
  graphics::rect(91, -10, 111, 10, col = shade, border = NA)
  graphics::abline(h = line_single, lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topleft", bty = "n", pch = c(NA, 15), lty = c(2, NA), col = c(plots$PALETTE[["red"]], shade), legend = c("limit (Bonferroni)", "true region"))
  graphics::par(mar = c(4.5, 4.5, 0.5, 1))
  graphics::plot(4:(positions - 3), run$average, type = "l", lwd = 2, col = plots$PALETTE[["blue"]], xlim = c(1, positions), ylim = c(-3, 5), xlab = "CpG along the DNA", ylab = "average t of 7 CpGs")
  graphics::rect(91, -10, 111, 10, col = shade, border = NA)
  graphics::abline(h = run$limit, lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topleft", bty = "n", pch = c(NA, 15), lty = c(2, NA), col = c(plots$PALETTE[["red"]], shade), legend = c("limit (shuffled labels)", "true region"))
}, width = 11, height = 5.8)

#' **What you see.** The table: averages that treat neighbours as independent give a false alarm in most stretches without any change. With shuffled labels the false alarms are near 5%, and the region is found more often than with single CpGs.
#'
#' The figure shows a stretch in which only the average finds the region. No single CpG crosses its limit, but many neighbours point in the same direction.
#'

#' ## 7. The same average, but another spread
#'
#' Sometimes the mean stays, but one group becomes more variable. Phipson and Oshlack (2014, DiffVar) test this with a simple trick: take the distance of each value from the median of its group, and compare these distances (eq. (23.3a)).
#'

#' ### Example 3: Find the unsteady CpGs
#'
#' **Goal.** 1,000 CpGs, 30 controls and 30 patients. In the first 200 CpGs the values of the patients scatter twice as much, but the mean is the same. Which test sees it?
#'

#+ spread
wide <- 1:1000 <= 200
values <- matrix(stats::rnorm(people * 1000, 0, 0.4), people) * ifelse(outer(patient, wide) == 1, 2, 1)
distance <- values
for (g in 0:1) distance[patient == g, ] <- abs(sweep(values[patient == g, ], 2, apply(values[patient == g, ], 2, stats::median)))
welch <- function(y) apply(y, 2, function(v) stats::t.test(v[patient == 1], v[patient == 0])$p.value)
p_values <- list("test of the mean" = welch(values), "test of the spread" = welch(distance))
course$show_table(as.data.frame(t(sapply(p_values, function(p) c("200 CpGs with more spread" = mean(p[wide] < 0.05), "800 other CpGs" = mean(p[!wide] < 0.05))))), digits = 2)

course$show_plot("spread", function() {
  shown <- values[, c(1:4, 201:204)]
  x <- rep(1:8, each = people) + 0.3 * patient - 0.15 + stats::runif(8 * people, -0.05, 0.05)
  graphics::plot(x, shown, pch = 19, cex = 0.6, col = colours, xaxt = "n", xlab = "", ylab = "M-value")
  graphics::axis(1, at = 1:8, labels = c(paste("wide", 1:4), paste("other", 1:4)))
  graphics::legend("topright", bty = "n", pch = 19, col = plots$PALETTE[c("blue", "red")], legend = c("controls", "patients"))
}, width = 8, height = 4)

#' **What you see.** The test of the mean finds nothing beyond chance (5%). The test of the spread finds most of the 200 CpGs.
#'

#' ## 8. From CpGs to genes: count the chances
#'
#' Often the last step is: "which pathways do the hits belong to?" Here waits one more trap.
#'

#' ### Example 4: Genes with many probes
#'
#' **Goal.** Nothing is going on, and each CpG is "significant" by chance with probability 0.05. How likely is it that a gene has at least one such CpG, if the array has 1, 10 or 40 CpGs for this gene?
#'

#+ example_4
for (probes in c(1, 10, 40)) cat(sprintf("%2d CpGs: %.2f\n", as.integer(probes), 1 - 0.95^probes))

#' **What you see.** 0.05, 0.40 and 0.87.
#'
#' **Why it matters.** Genes with many CpGs on the array are "hit" almost always. Pathways with such genes look important in every study. Geeleher et al. (2013) showed this on real data: several of their [gene sets](../../../docs/terms/gene-set-and-enrichment.md) would also be found with [randomised](../../../docs/terms/randomisation.md) data. Use a method that corrects for the number of CpGs, such as
#' the gene set analysis in `missMethyl` (Phipson et al. 2016).
#'

#' ## 9. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | before any test | remove probes that failed, that bind to several places in the genome, or that lie on common DNA variants. On the 450K array 6% of the probes can bind elsewhere (Chen et al. 2013) |
#' | array data | linear model on M-values, report beta values |
#' | blood or another mixed tissue | estimate the cell shares; decide with a causal diagram if they belong in the model |
#' | bisulfite sequencing | beta-binomial model; never add up the reads of a group |
#' | small changes over many CpGs | regions, with shuffled labels |
#' | one group is more variable | test the distances from the median |
#' | pathways | correct for the number of CpGs per gene |
#' | a complete workflow in R | Maksimovic et al. (2016); Module 53 goes through a whole study |
#' | age from methylation | clocks (Horvath 2013), Module 54 |
#'

#' ## What to take away
#'
#' 1. Test on M-values, report beta values.
#' 2. Blood is a mixture. A changed mixture looks like changed methylation.
#' 3. The mixture can be estimated from the methylation itself.
#' 4. People are replicates. Reads are not.
#' 5. Neighbouring CpGs help each other, but they are not independent.
#' 6. Genes with many CpGs are hit by chance more often.
#'
#' ## Sources
#'
#' - Chen YA, et al. (2013). Discovery of cross-reactive probes and polymorphic CpGs in the Illumina Infinium HumanMethylation450 microarray. *Epigenetics* 8(2):203-209. [doi](https://doi.org/10.4161/epi.23470)
#' - Dolzhenko E, Smith AD (2014). Using beta-binomial regression for high-precision differential methylation analysis in multifactor whole-genome bisulfite sequencing experiments. *BMC Bioinformatics* 15:215. [doi](https://doi.org/10.1186/1471-2105-15-215)
#' - Du P, et al. (2010). Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis. *BMC Bioinformatics* 11:587. [doi](https://doi.org/10.1186/1471-2105-11-587)
#' - Feng H, Conneely KN, Wu H (2014). A Bayesian hierarchical model to detect differentially methylated loci from single nucleotide resolution sequencing data. *Nucleic Acids Research* 42(8):e69. [doi](https://doi.org/10.1093/nar/gku154)
#' - Geeleher P, et al. (2013). Gene-set analysis is severely biased when applied to genome-wide methylation data. *Bioinformatics* 29(15):1851-1857. [doi](https://doi.org/10.1093/bioinformatics/btt311)
#' - Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)
#' - Houseman EA, et al. (2012). DNA methylation arrays as surrogate measures of cell mixture distribution. *BMC Bioinformatics* 13:86. [doi](https://doi.org/10.1186/1471-2105-13-86)
#' - Jaffe AE, et al. (2012). Bump hunting to identify differentially methylated regions in epigenetic epidemiology studies. *International Journal of Epidemiology* 41(1):200-209. [doi](https://doi.org/10.1093/ije/dyr238)
#' - Jaffe AE, Irizarry RA (2014). Accounting for cellular heterogeneity is critical in epigenome-wide association studies. *Genome Biology* 15:R31. [doi](https://doi.org/10.1186/gb-2014-15-2-r31)
#' - Maksimovic J, Phipson B, Oshlack A (2016). A cross-package Bioconductor workflow for analysing methylation array data. *F1000Research* 5:1281. [doi](https://doi.org/10.12688/f1000research.8839.3)
#' - Mansell G, et al. (2019). Guidance for DNA methylation studies: statistical insights from the Illumina EPIC array. *BMC Genomics* 20:366. [doi](https://doi.org/10.1186/s12864-019-5761-7)
#' - Phipson B, Oshlack A (2014). DiffVar: a new method for detecting differential variability with application to methylation in cancer and aging. *Genome Biology* 15:465. [doi](https://doi.org/10.1186/s13059-014-0465-4)
#' - Phipson B, Maksimovic J, Oshlack A (2016). missMethyl: an R package for analyzing data from Illumina's HumanMethylation450 platform. *Bioinformatics* 32(2):286-288. [doi](https://doi.org/10.1093/bioinformatics/btv560)
#'
#' **Next:** [Module 58 Peaks: CUT&RUN, CUT&Tag and ChIP-seq](58_peaks_and_binding.nb.html).
#'
