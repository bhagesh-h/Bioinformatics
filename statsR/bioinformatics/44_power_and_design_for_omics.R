#' ---
#' title: "Applied 44 - Planning an omics experiment"
#' output: html_notebook
#' ---
#'

#' # Applied 44: Planning an omics experiment
#'
#' **Curriculum link:** Topic 44, equations (44.1)-(44.3)
#' ([Topic 44](../../../docs/topics/topic-44-power-and-design-for-omics-experiments.md))
#' **Core modules used:** 01 (what is a replicate), 09 ([power](../../../docs/terms/power.md)), 20 (RNA-seq), 21 (single cells).
#'
#' **Reading order:** step 71 of 74, about 60 minutes.
#' **Next:** [Applied 45 Longitudinal causal inference](45_longitudinal_causal.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 09 we learned how to find the number of samples. In Modules 20 and 21 we saw that donors matter more than reads or cells. That is a good first rule. Now we have a fixed amount of money, and we must decide everything at once: how many donors, how many cells per donor, how many reads per cell.
#'
#' **Why it matters.** Button et al. (2013) found that studies in neuroscience have a very low power on average. Such a study often finds nothing. And if it finds something, the effect is usually overestimated and hard to repeat (the winner's curse of Module 43).
#'
#' We will see that there is no best design. There is only a best design *for a question*.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the floor that cells cannot pass, eq. (44.1) | curves on a log scale |
#' | donors, cells and reads for a fixed budget, eq. (44.2) | search over all designs |
#' | will we see a rare cell type? eq. (44.3) | [binomial](../../../docs/terms/binomial-distribution.md) probabilities |
#' | how many of the changed genes will we find? | simulation of whole experiments |
#' | the trap of small pilot studies | an upper limit for the noise |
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
design <- course$library("design")                # course library
plots <- course$library("plots")
rnaseq <- course$library("rnaseq")

course$setup("44_power_and_design_for_omics")
set.seed(44)

#' ## 1. The floor
#'
#' We compare a gene between two groups of people. For each person (donor) we take the average over their cells (Module 21). With $n$ donors and $m$ cells per donor, the [variance](../../../docs/terms/variance.md) of the average of a group is (eq. (44.1)):
#'
#' $$\operatorname{Var}(\bar Y) = \frac{\sigma_d^2}{n} + \frac{\sigma_c^2}{n\,m}$$
#'
#' where $\sigma_d^2$ is the variance between donors and $\sigma_c^2$ the variance between cells of one donor. More cells make only the second part small. The first part is the **floor**: $\sigma_d^2/n$. Only more donors make it lower.
#'
#' How fast do we reach the floor? That depends on the gene. On the log scale, $\sigma_c^2 \approx 1/\lambda + \phi$, where $\lambda$ is the average count per cell and $\phi$ the [dispersion](../../../docs/terms/dispersion.md) (Module 13). A gene with few counts is very noisy in one cell.
#'

#+ the_floor
var_donor <- 0.06
dispersion <- 0.3
var_cell <- function(count) 1 / count + dispersion

cells <- exp(seq(0, log(10000), length.out = 100))
course$show_plot("the_floor", function() {
  graphics::par(mfrow = c(1, 2))
  settings <- list("a high gene: 5 counts per cell" = 5, "a low gene: 0.05 counts per cell" = 0.05)
  donors <- c(4, 8, 16)
  colours <- plots$PALETTE[c("red", "orange", "blue")]
  for (title in names(settings)) {
    curves <- sapply(donors, function(n) design$variance_of_grand_mean(n, cells, sqrt(var_donor), sqrt(var_cell(settings[[title]]))))
    graphics::matplot(cells, curves, log = "xy", type = "l", lty = 1, lwd = 2, col = colours, ylim = c(0.003, 6), xlab = "cells per donor", ylab = "variance of the average", main = title)
    graphics::abline(h = var_donor / donors, lty = 3, col = colours)
  }
  graphics::legend("topright", bty = "n", lwd = 2, col = colours, legend = paste(donors, "donors"))
}, width = 12, height = 4.4)
for (count in c(5, 0.05)) cat(sprintf("%g counts per cell: the part of the cells is only 10%% of the floor from %.0f cells on\n", count, var_cell(count) / var_donor * 10))

#' **What you see.** The dotted lines are the floors. The high gene is there after about 80 cells per donor. The low gene needs more than 3000. So "more cells do not help" is true for one gene and wrong for another.
#'
#' ### Example 1: The two parts by hand
#'
#' **Goal.** $\sigma_d^2 = 0.1$, $\sigma_c^2 = 10$, 8 donors, 100 cells each. How large are the two parts?
#'

#+ example_1
cat(sprintf("donors %.4f, cells %.4f\n", 0.1 / 8, 10 / (8 * 100)))

#' **What you see.** Both are 0.0125. With 1000 cells the second part would be ten times smaller, but the sum could never be below 0.0125.
#'

#' ## 2. The whole budget at once
#'
#' One experiment costs about (eq. (44.2))
#'
#' $$\text{cost} = n\,\big(c_d + m\,(c_c + r\,c_r)\big)$$
#'
#' where $n$ is the number of donors, $c_d$ the cost for one donor, $m$ the number of cells per donor, $c_c$ the cost to prepare one cell, $r$ the reads per cell, and $c_r$ the cost of one read. (With a fixed number of reads, $c_c + r\,c_r$ is just "the cost per cell" of Module 09.)
#'
#' More reads per cell show more of its molecules, but not without end: after a while we read the same molecules again. We use a simple curve: with $r$ reads we see the part $1 - e^{-r/10000}$ of the molecules.
#'
#' The prices below are invented: 1000 for a donor, 0.40 for a cell, 5 for a million reads. Use your own. We try all designs that cost 60,000 and compute the power for three questions.
#'

#+ all_designs
budget <- 60000
cost_donor <- 1000
cost_cell <- 0.4
cost_read <- 5e-6
change <- 0.3                                                                            # on the log scale: about 35% more
donors <- c(3, 5, 8, 12, 16, 20, 25)                                                     # in each of the two groups
reads <- c(500, 1000, 2000, 5000, 10000, 20000, 50000, 100000)

cells_for <- function(n, r) (budget / (2 * n) - cost_donor) / (cost_cell + r * cost_read)
# `count`: molecules of the gene in one cell; `share`: part of the cells that have the right type.
power_of <- function(n, r, count, share = 1) {
  useful <- cells_for(n, r) * share
  if (useful < 10) return(NA)                                                            # fewer than 10 cells per donor: no analysis
  noise <- var_donor + var_cell(count * (1 - exp(-r / 10000))) / useful
  design$power_two_groups(change / sqrt(noise), n)
}

questions <- list("a high gene" = c(5, 1), "a low gene" = c(0.05, 1), "a high gene in a rare cell type (1%)" = c(5, 0.01))
tables <- lapply(questions, function(setting) sapply(reads, function(r) sapply(donors, function(n) power_of(n, r, setting[1], setting[2]))))
best <- lapply(tables, function(table) which(table == max(table, na.rm = TRUE), arr.ind = TRUE)[1, ])
course$show_plot("all_designs", function() {
  graphics::par(mfrow = c(1, 3), mar = c(6, 4, 3, 1))
  for (name in names(tables)) {
    table <- tables[[name]]
    graphics::image(seq_along(reads), seq_along(donors), t(table), zlim = c(0, 1), col = grDevices::hcl.colors(50, "Blues", rev = TRUE), axes = FALSE, xlab = "", ylab = "donors per group", main = name)
    graphics::axis(1, seq_along(reads), format(reads, big.mark = ",", trim = TRUE), las = 2)
    graphics::axis(2, seq_along(donors), donors, las = 1)
    graphics::mtext("reads per cell", 1, 4.6, cex = 0.7)
    shown <- which(!is.na(table), arr.ind = TRUE)
    graphics::text(shown[, 2], shown[, 1], sprintf("%.2f", table[shown]), col = ifelse(table[shown] > 0.6, "white", "black"))
    graphics::rect(best[[name]][2] - 0.5, best[[name]][1] - 0.5, best[[name]][2] + 0.5, best[[name]][1] + 0.5, border = plots$PALETTE[["red"]], lwd = 3)
  }
}, width = 16, height = 5)
for (name in names(tables)) {
  n <- donors[best[[name]][1]]
  r <- reads[best[[name]][2]]
  cat(sprintf("%s: best with %d donors per group, %.0f cells per donor, %s reads per cell: power %.2f\n", name, n, cells_for(n, r), format(r, big.mark = ","), max(tables[[name]], na.rm = TRUE)))
}

#' **What you see.** The red box is the best design for each question. Empty fields have fewer than 10 useful cells per donor.
#'
#' - **High gene:** the power grows from bottom to top (donors) and is the same from left to right. Even 500 reads per cell are enough. Buy donors.
#' - **Low gene:** the best place is in the middle. With 25 donors, too little money is left for cells. With 500 reads we miss the gene in most cells. With 100,000 reads we pay for the same molecules again and again.
#' - **Rare cell type:** the same, and the power is lower in general. With 25 donors no design has enough of the rare cells.
#'
#' Around the best design the power hardly changes. So you do not need the exact optimum. You need to avoid the corners.
#'
#' Published work agrees on the direction. Schmid et al. (2021) compared many designs with their tool scPower: in general, few reads for many cells give more power than many reads for few cells. Zhang et al. (2020) derive that about one read per cell and gene is best for many purposes. Mandric et al. (2020) found the same for genetic studies: with the same budget, more people with few reads per cell have more power.
#'

#' ## 3. Will we see the rare cells at all?
#'
#' A cell type makes up the part $q$ of the tissue. We take $m$ cells. The chance to see at least one is (eq. (44.3))
#'
#' $$\Pr(\text{at least one}) = 1 - (1-q)^m$$
#'
#' because each cell is of another type with probability $1-q$. But one cell is not enough for an analysis. For at least 10 cells we use the binomial distribution. Davis et al. (2019) offer a calculator (SCOPIT) for several cell types at once.
#'

#+ rare_cells
cells <- unique(floor(exp(seq(log(10), log(30000), length.out = 200))))
course$show_plot("rare_cells", function() {
  graphics::par(mar = c(4, 4, 3, 17), xpd = TRUE)
  shares <- c(0.001, 0.005, 0.02)
  colours <- plots$PALETTE[c("red", "orange", "blue")]
  ten <- sapply(shares, function(q) stats::pbinom(9, cells, q, lower.tail = FALSE))
  graphics::matplot(cells, ten, log = "x", type = "l", lty = 1, lwd = 2, col = colours, ylim = c(0, 1), xlab = "cells per donor", ylab = "chance", main = "at least 1 cell (dotted), at least 10 cells (line)")
  graphics::matlines(cells, sapply(shares, function(q) 1 - (1 - q)^cells), lty = 3, lwd = 2, col = colours)
  needed <- cells[apply(ten >= 0.95, 2, which.max)]
  graphics::legend(40000, 0.7, bty = "n", lwd = 2, col = colours, legend = sprintf("%.1f%% of the cells: %s cells needed", 100 * shares, format(needed, big.mark = ",", trim = TRUE)))
}, width = 10.5, height = 4.6)

#' **What you see.** To see one cell is much easier than to see ten. For a type with 0.1% we need more than 15,000 cells from *each* donor.
#'
#' ### Example 2: One rare type
#'
#' **Goal.** A type makes up 0.2% of the cells. We take 1000 cells. What is the chance to see at least one, and at least ten?
#'

#+ example_2
cat(sprintf("at least one %.1f%%, at least ten %.3f%%\n", 100 * (1 - (1 - 0.002)^1000), 100 * stats::pbinom(9, 1000, 0.002, lower.tail = FALSE)))

#' **What you see.** 86.5% for one, but almost 0 for ten. We expect only $1000 \times 0.002 = 2$ cells. If the rare type is your question, sort the cells first to enrich it, or take many more.
#'

#' ## 4. How many genes will we find?
#'
#' Until now we looked at one gene. An omics study tests thousands, and corrects for that (Module 08). So "power" becomes: which part of the changed genes do we find? We simulate whole bulk RNA-seq experiments and use the analysis of Module 20.
#'

#+ genes_found
# One study with n donors per group: part of the changed genes found, for large and small changes, and part of false hits.
experiment <- function(n, genes = 1500) {
  log2_change <- ifelse(seq_len(genes) <= 450, sample(c(-1, 1), genes, replace = TRUE) * stats::runif(genes, 0.3, 2), 0)
  group <- rep(0:1, each = n)
  mean_count <- stats::rlnorm(genes, 5, 1) * 2^outer(log2_change, group)
  spread <- 0.15
  counts <- matrix(stats::rpois(length(mean_count), mean_count * stats::rgamma(length(mean_count), 1 / spread, 1 / spread)), genes)
  result <- rnaseq$differential_expression(counts, cbind(1, group))
  hit <- result$p_adjusted < 0.05
  size <- abs(log2_change)
  c("more than 2-fold" = mean(hit[size > 1]), smaller = mean(hit[size > 0 & size <= 1]), "false hits" = mean(size[hit] == 0))
}

numbers <- c(3, 6, 12, 24)
found <- t(sapply(numbers, function(n) rowMeans(replicate(5, experiment(n)))))
rownames(found) <- numbers
print(round(found, 2))

course$show_plot("genes_found", function() {
  colours <- plots$PALETTE[c("blue", "orange", "red")]
  graphics::matplot(numbers, found, type = "o", pch = 19, lty = 1, lwd = 2, col = colours, ylim = c(0, 1), xaxt = "n", xlab = "donors per group", ylab = "part of the genes")
  graphics::axis(1, numbers)
  graphics::legend("right", bty = "n", lwd = 2, col = colours, legend = colnames(found))
}, width = 7, height = 4.2)

#' **What you see.** With three donors per group we find about 60% of the large changes, but only about 10% of the smaller ones. With 12 we find nearly all large changes and more than half of the smaller ones. The false hits stay at about 5% everywhere, as promised by the correction. A small study is not wrong; it is blind.
#'
#' The real experiment of Schurch et al. (2016) with 48 replicates showed the same picture: with three replicates most tools found only 20% to 40% of the changed genes, but more than 85% of the genes with a change of more than fourfold. So a short list from a small study does not mean that few genes change. And two small studies of the same thing can give different lists, although nobody made a mistake.
#'

#' ## 5. The trap of the small pilot study
#'
#' Every plan needs the noise $\sigma_d$. Often it comes from a **pilot**: a few donors measured first. But a [standard deviation](../../../docs/terms/standard-deviation.md) from four donors is itself very uncertain. If it is too small by chance, the plan is too small.
#'
#' The true situation: a difference of 1 with $\sigma_d = 1$. For 80% power we need 17 donors per group. We let 1000 teams run a pilot, plan the study for 80% power, and look at the power that they really get.
#'

#+ pilot_trap
# Real power of studies that were planned with a pilot. `limit`: use an upper limit for the noise, not the estimate.
plans <- function(pilot, limit = NULL, teams = 1000) {
  free <- pilot - 1
  sd <- sqrt(stats::rchisq(teams, free) / free)
  if (!is.null(limit)) sd <- sd * sqrt(free / stats::qchisq(1 - limit, free))
  planned <- sapply(1 / sd, design$sample_size_two_groups)
  list(power = design$power_two_groups(1, planned), planned = planned)
}

real <- list("4 donors" = plans(4), "10 donors" = plans(10), "30 donors" = plans(30), "10 donors, upper limit" = plans(10, 0.8))
course$show_plot("pilot_trap", function() {
  boxes <- list(stats = sapply(real, function(r) stats::quantile(r$power, c(0.05, 0.25, 0.5, 0.75, 0.95))), n = rep(1000, 4), names = names(real))
  graphics::bxp(boxes, boxfill = plots$PALETTE[c("red", "orange", "blue", "green")], ylim = c(0, 1), xlab = "pilot study", ylab = "real power", main = "every team planned for 80%")
  graphics::abline(h = 0.8, lty = 2)
}, width = 8, height = 4.4)
for (name in names(real)) {
  r <- real[[name]]
  cat(sprintf("%s: power below 60%% in %.0f%% of the teams, at least 80%% in %.0f%%; typical plan %.0f donors per group\n", name, 100 * mean(r$power < 0.6), 100 * mean(r$power >= 0.8), stats::median(r$planned)))
}

#' **What you see.** All teams believed that they have 80%. After a pilot with 4 donors, about 4 of 10 teams really have less than 60%. With 30 donors the plans are much closer to the truth. But still only about half of the teams reach 80%, because half of all estimates are too small.
#'
#' The green box uses a safer rule (Browne 1995): do not plan with the estimated noise, but with an upper confidence limit for it. With an 80% limit, about 80% of the teams reach the power they wanted. The price is a larger study: typically 26 donors per group and not 17.
#'
#' Better ways: take the noise from large public data of the same tissue, or plan with an upper limit. Also do not take the *effect* from the pilot (Module 43). Ask instead: which effect would be large enough to matter?
#'
#' ### Example 3: Samples get lost
#'
#' **Goal.** We need 17 donors per group. About 15% of the samples fail the quality control. How many do we recruit?
#'

#+ example_3
print(ceiling(17 / (1 - 0.15)))

#' **What you see.** 20 per group. Divide by the part that survives; to add 15% (19.6) is not always enough.
#'
#' **The plan in the laboratory.** The best numbers do not help if all patients are measured on Monday and all controls on Tuesday (Modules 01 and 19). Put both groups in every batch, in random order, and write down who was measured when.
#'

#' ## 6. What to do when
#'
#' | The question | What to buy |
#' |---|---|
#' | a difference between groups, genes with many counts | donors |
#' | a difference in genes with few counts | donors, and enough cells |
#' | a difference inside a rare cell type | enough cells, or enrich the type first |
#' | is there a rare type at all? | cells |
#' | a list of genes from bulk RNA-seq | at least 6 donors per group, 12 or more for small changes (Schurch et al. 2016) |
#' | the noise is not known | public data, or a pilot with an upper limit |
#' | no formula fits | simulate your whole analysis, as in section 4 and Module 40 |
#'

#' ## What to take away
#'
#' 1. Say the question first. It decides the design.
#' 2. Cells help until the floor. The floor needs donors.
#' 3. Few reads for many cells are usually better than many reads for few cells.
#' 4. A small study finds only a part of the changed genes, mostly the large ones.
#' 5. A small pilot gives a bad estimate of the noise. Plan for that.
#'
#' ## Sources
#'
#' - Browne RH (1995). On the use of a pilot sample for sample size determination. *Statistics in Medicine* 14(17):1933-1940. [doi](https://doi.org/10.1002/sim.4780141709)
#' - Button KS, et al. (2013). Power failure: why small sample size undermines the reliability of neuroscience. *Nature Reviews Neuroscience* 14(5):365-376. [doi](https://doi.org/10.1038/nrn3475)
#' - Davis A, Gao R, Navin NE (2019). SCOPIT: sample size calculations for single-cell sequencing experiments. *BMC Bioinformatics* 20:566. [doi](https://doi.org/10.1186/s12859-019-3167-9)
#' - Mandric I, et al. (2020). Optimized design of single-cell RNA sequencing experiments for cell-type-specific eQTL analysis. *Nature Communications* 11:5504. [doi](https://doi.org/10.1038/s41467-020-19365-w)
#' - Schmid KT, et al. (2021). scPower accelerates and optimizes the design of multi-sample single cell transcriptomic studies. *Nature Communications* 12:6625. [doi](https://doi.org/10.1038/s41467-021-26779-7)
#' - Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
#' - Zhang MJ, Ntranos V, Tse D (2020). Determining sequencing depth in a single-cell RNA-seq experiment. *Nature Communications* 11:774. [doi](https://doi.org/10.1038/s41467-020-14482-y)
#'
#' **Next:** [Applied 45 Longitudinal causal inference](45_longitudinal_causal.nb.html).
#'
