#' ---
#' title: "Applied 21 - Single-cell RNA-seq: replicated inference"
#' output: html_notebook
#' ---
#'

#' # Applied 21: Single-cell RNA-seq: replicated inference
#'
#' **Curriculum link:** Topic 21, equations (21.1)-(21.4)
#' ([Topic 21](../../../docs/topics/topic-21-single-cell-rna-seq-replicated-inference.md))
#' **Core modules used:** 01 ([pseudoreplication](../../../docs/terms/pseudoreplication.md)), 14 ([mixed models](../../../docs/terms/mixed-model.md)), 18 (double dipping), 20 (bulk RNA-seq).
#'
#' **Reading order:** step 49 of 72, about 60 minutes.
#' **Next:** [Applied 22 Cytometry](22_cytometry_differential_abundance.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 01 started with a trap: ten cells from one mouse are not ten mice. Module 20 compared eight bulk samples, and each sample was one column of counts.
#'
#' In single-cell RNA-seq, one sample is not one column but hundreds of cells, each with its own counts. Kang et al. (2018) measured blood cells of eight lupus patients, with and without interferon-beta. This gives thousands of
#' cells, and a test on thousands of cells looks very strong. **But what is $n$?** It is still eight. We copy this design and see what happens if we forget it.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | why cells of one patient are alike | simulating patients, samples and cells |
#' | what a test on cells reports, eq. (1.8) | one test per gene |
#' | [pseudobulk](../../../docs/terms/pseudobulk.md), eq. (21.1) | adding up rows by sample |
#' | the mixed model, eq. (21.2) | one mixed model per gene |
#' | more cells or more patients? | [power](../../../docs/terms/power.md) by simulation |
#' | does a cell type become more common? eqs. (21.3)-(21.4) | a count model with an [offset](../../../docs/terms/offset.md) |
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
rnaseq <- course$library("rnaseq")

course$setup("21_single_cell_pseudobulk")
set.seed(21)

#' ## 1. The experiment
#'
#' There are 8 patients with 2 samples each: control and stimulated. We look at monocytes, one type of blood cell, and at 1,000 genes. The stimulation doubles the first 30 genes. It also doubles the *number* of monocytes; we come back to this in
#' section 6.
#'
#' Each patient has its own expression level for each gene, and each sample a small extra shift, for example from handling. All cells of a sample share both. This is why cells of one sample are alike.
#'

#+ one_gene
patients <- 8
genes <- 1000
patient <- rep(1:patients, each = 2)                                       # one entry per sample
stimulated <- rep(0:1, patients)
changed <- 1:genes <= 30

per_patient <- (400 * exp(stats::rnorm(patients, 0, 0.3)))[patient]
cell_types <- c("monocytes", "T cells", "B cells")
numbers <- cbind(stats::rpois(16, per_patient * 0.3 * (1 + stimulated)), stats::rpois(16, per_patient * 0.5), stats::rpois(16, per_patient * 0.2))
colnames(numbers) <- cell_types

patient_shift <- matrix(stats::rnorm(patients * genes, 0, 0.3), patients)
level <- matrix(stats::rnorm(genes, -1, 1.2), 16, genes, byrow = TRUE) + patient_shift[patient, ] + matrix(stats::rnorm(16 * genes, 0, 0.2), 16) + log(2) * outer(stimulated, changed)
sample_of <- rep(1:16, numbers[, 1])                                       # the sample of each monocyte
n_cells <- length(sample_of)
depth <- exp(stats::rnorm(n_cells, 0, 0.3))
cells <- matrix(stats::rpois(n_cells * genes, depth * exp(level[sample_of, ]) * stats::rgamma(n_cells * genes, 5, 5)), n_cells)
cat(sprintf("%d monocytes from %d patients, %d genes\n", n_cells, patients, genes))

logged <- log1p(cells / (rowSums(cells) / mean(rowSums(cells))))
typical <- which(!changed & colMeans(logged) > 1)[1]

course$show_plot("one_gene", function() {
  colours <- plots$PALETTE[c("blue", "red")][stimulated + 1]
  graphics::plot(sample_of + stats::runif(n_cells, -0.3, 0.3), logged[, typical], pch = 19, cex = 0.35, col = grDevices::adjustcolor(colours, 0.4)[sample_of], xaxt = "n", xlab = "", ylab = "log expression in one cell", main = "One gene that the stimulation does not change (black: mean of the sample)")
  graphics::axis(1, at = 1:16, labels = paste0("P", patient, "\n", ifelse(stimulated == 1, "stim", "ctrl")), padj = 0.5, cex.axis = 0.8)
  means <- tapply(logged[, typical], sample_of, mean)
  graphics::segments(1:16 - 0.38, means, 1:16 + 0.38, means, lwd = 3)
}, width = 10, height = 4.4)

#' **What you see.** Each point is one cell. The black lines, the sample means, go up and down from patient to patient. This gene does not react to the stimulation at all.
#'

#' ## 2. The wrong test: every cell counts
#'
#' We compare all stimulated cells with all control cells, gene by gene, with a [t-test](../../../docs/terms/t-test.md). We look only at the 970 genes that do *not* change. A correct test calls 5% of them significant at $p < 0.05$.
#'

#+ test_on_cells
in_stimulated <- stimulated[sample_of] == 1
p_cells <- apply(logged, 2, function(values) stats::t.test(values[in_stimulated], values[!in_stimulated])$p.value)
cat(sprintf("test on cells: %.0f%% of the unchanged genes are 'significant'\n", 100 * mean(p_cells[!changed] < 0.05)))

#' **What you see.** About 3 in 10 instead of 1 in 20.
#'
#' **Why.** The test sees more than 2,000 values and thinks that the means are known very exactly. But the shift of a sample is one single random event, and it moves hundreds of cells together. If $m$ cells per sample have the [correlation](../../../docs/terms/correlation.md) $\rho$ within a sample (the intraclass
#' correlation, Module 14), then the [test statistic](../../../docs/terms/test-statistic.md) is too large by about the factor $\sqrt{1+(m-1)\rho}$ (eq. (1.8)).
#'

#' ### Example 1: A tiny correlation, a big error
#'
#' **Goal.** 2,000 cells per patient, and a correlation of only 0.02 between cells of one patient. An honest t statistic would be 0.5. What does the test on cells report?
#'

#+ example_1
factor <- sqrt(1 + (2000 - 1) * 0.02)
cat(sprintf("factor %.1f, reported t %.1f\n", factor, 0.5 * factor))

#' **What you see.** 3.2, which looks "highly significant".
#'
#' **Why.** More cells do not fix this. They make it worse.
#'

#' ## 3. The simple cure: pseudobulk
#'
#' Add up the counts of all monocytes of one sample (eq. (21.1)):
#'
#' $$K^{\text{pb}}_{gi} = \sum_{k\,\in\,\text{cells of sample } i} K_{gk}$$
#'
#' where $K_{gk}$ is the count of gene $g$ in cell $k$. The result is a table with one column per sample, like in bulk RNA-seq. So we can use everything from Module 20, with the patient in the design.
#'

#+ cells_or_pseudobulk
pseudobulk <- t(rowsum(cells, sample_of))                                  # genes x samples
design <- cbind(1, stimulated, sapply(2:patients, function(p) patient == p))
keep <- rowSums(pseudobulk >= 10) >= 8
p_bulk <- rnaseq$differential_expression(pseudobulk[keep, ], design)$p
cat(sprintf("pseudobulk: %.0f%% of the unchanged genes are 'significant'\n", 100 * mean(p_bulk[!changed[keep]] < 0.05)))

course$show_plot("cells_or_pseudobulk", function() {
  graphics::par(mfrow = c(1, 2))
  groups <- list("test on cells" = p_cells[!changed], pseudobulk = p_bulk[!changed[keep]])
  for (i in 1:2) {
    graphics::hist(groups[[i]], seq(0, 1, by = 0.05), col = plots$PALETTE[[c("red", "blue")[i]]], border = "white", ylim = c(0, 350), xlab = "p-value of the unchanged genes", ylab = "genes", main = names(groups)[i])
    graphics::abline(h = length(groups[[i]]) / 20, lty = 2)
    graphics::legend("topright", bty = "n", lty = 2, legend = "expected without any effect")
  }
}, width = 12, height = 4.2)

#' **What you see.** The [p-values](../../../docs/terms/p-value.md) from the test on cells pile up near 0, although nothing happens in these genes. With pseudobulk they are about flat, as they should be.
#'
#' This is not a problem of our simulation. Squair et al. (2021) showed on real data that widely used methods can report hundreds of genes when there is no biological difference. What decides is whether a method takes the variation between replicates into account.
#'

#' ### Example 2: Pseudobulk by hand
#'
#' **Goal.** Five cells, two genes, two samples. Add up the counts per sample. Why the sum and not the mean?
#'

#+ example_2
table <- data.frame(sample = c("A", "A", "B", "B", "B"), gene_1 = c(1, 2, 0, 5, 1), gene_2 = c(4, 3, 1, 2, 0))
print(stats::aggregate(. ~ sample, data = table, FUN = sum))

#' **What you see.** A: 3 and 7. B: 6 and 3.
#'
#' **Why the sum?** It is still a count, so the count model fits. And it remembers how much data there was: a sum from 500 cells is large and precise, a sum from 5 cells is small and noisy. A mean hides this.
#'

#' ## 4. The other cure: a mixed model
#'
#' We can keep the single cells if the model knows about the samples. This is the [random intercept](../../../docs/terms/fixed-and-random-effects.md) of Module 14 (eq. (21.2)):
#'
#' $$\log \mathbb{E}[K_{gk}] = \log s_k + \text{patient} + \beta_g\,\text{stimulated} + u_{i(k)}, \qquad u_i \sim \mathcal{N}(0, \sigma_u^2)$$
#'
#' where $s_k$ is the [size factor](../../../docs/terms/size-factor.md) of cell $k$, $i(k)$ its sample, and $u_i$ the random shift of sample $i$. We fit the simpler version for log values, for the 30 changed genes and 200 others. The p-value needs a reference distribution: the [normal distribution](../../../docs/terms/normal-distribution.md), or the [t distribution](../../../docs/terms/t-distribution.md) with $8-1=7$ degrees
#' of freedom, because there are only eight patients. We use our function from Module 14. General programs sometimes fail for genes in which the samples hardly differ, so always look at their warnings.
#'

#+ four_tests
chosen <- which(keep & 1:genes <= 230)
fits <- lapply(chosen, function(g) models$random_intercept_model(design[sample_of, ], logged[, g], sample_of))     # Module 14; column 2 is the stimulation

p_all_bulk <- rep(NA_real_, genes)
p_all_bulk[keep] <- p_bulk
methods <- list("test on cells" = p_cells[chosen], "mixed model, normal" = sapply(fits, function(fit) fit$p_normal[[2]]),
                "mixed model, t with 7 df" = sapply(fits, function(fit) fit$p[[2]]), "pseudobulk" = p_all_bulk[chosen])
rates <- t(sapply(methods, function(p) c(changed_genes_found = mean(p[changed[chosen]] < 0.05), false_alarms = mean(p[!changed[chosen]] < 0.05))))
course$show_table(as.data.frame(rates), digits = 2)

course$show_plot("four_tests", function() {
  graphics::par(mar = c(4, 15, 1, 1))
  graphics::barplot(t(rates[4:1, 2:1]), beside = TRUE, horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("red", "green")], xlim = c(0, 1.8), xlab = "share of genes with p < 0.05")
  graphics::abline(v = 0.05, lty = 2)
  graphics::legend("right", bty = "n", pch = c(15, 15, NA), lty = c(NA, NA, 2), col = c(plots$PALETTE[c("green", "red")], "black"), legend = c("changed genes found", "false alarms", "5%"))
}, width = 8.5, height = 4)

#' **What you see.** The test on cells finds the changed genes and many others. The three honest methods find the changed genes too, with far fewer false alarms. (With 200 unchanged genes, a false alarm rate is only known to about 1.5 points.)
#'
#' The mixed model with the normal distribution gives more false alarms than with the t distribution. Luke (2017) found this in simulations: with few groups, use [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) from Satterthwaite or Kenward-Roger. In R, the package `lmerTest` gives them.
#'
#' **Which one should you take?** Junttila et al. (2022) compared 18 methods. Pseudobulk methods were the best overall, and both pseudobulk and mixed models were better than tests on cells. Zimmerman et al. (2021) preferred mixed models, because pseudobulk was too
#' careful in their study. Murphy and Skene (2022) repeated the comparison with a balanced measure and found pseudobulk better. For most studies pseudobulk is a safe and fast choice.
#'

#' ## 5. More cells or more patients?
#'
#' Sequencing more cells is easy. Finding more patients is hard. What does each one bring? We simulate whole experiments in which 10% of the genes change by a factor of 1.5, and count how many of these genes we find with pseudobulk.
#'

#+ cells_or_patients
share_found <- function(n_patients, n_cells) {
  person <- rep(1:n_patients, each = 2)
  treated <- rep(0:1, n_patients)
  effect <- ifelse(1:genes <= 100, log(1.5) * sample(c(-1, 1), genes, replace = TRUE), 0)
  shift <- matrix(stats::rnorm(genes * n_patients, 0, 0.3), genes)[, person] + matrix(stats::rnorm(2 * n_patients * genes, 0, 0.2), genes)
  mean <- exp(stats::rnorm(genes, -1, 1.2) + shift + outer(effect, treated))
  counts <- matrix(stats::rpois(length(mean), n_cells * mean), genes)
  kept <- rowSums(counts >= 10) >= n_patients
  x <- cbind(1, treated, sapply(2:n_patients, function(p) person == p))
  sum(rnaseq$differential_expression(counts[kept, ], x)$p_adjusted[(effect != 0)[kept]] < 0.05) / 100
}

cell_numbers <- c(10, 30, 100, 300, 1000)
found <- sapply(c("4 patients" = 4, "8 patients" = 8, "16 patients" = 16), function(n) sapply(cell_numbers, function(m) mean(replicate(8, share_found(n, m)))))
rownames(found) <- paste(cell_numbers, "cells per sample")
course$show_table(as.data.frame(found), digits = 2)

course$show_plot("cells_or_patients", function() {
  graphics::matplot(cell_numbers, found, type = "b", log = "x", pch = 19, lty = 1, col = plots$PALETTE[c("grey", "orange", "blue")], ylim = c(0, 1), xaxt = "n", xlab = "cells per sample", ylab = "share of the changed genes found")
  graphics::axis(1, at = cell_numbers)
  graphics::legend("topleft", bty = "n", pch = 19, lty = 1, col = plots$PALETTE[c("grey", "orange", "blue")], legend = colnames(found))
}, width = 8, height = 4.4)

#' **What you see.** More cells help a lot at the beginning: with 10 cells per sample we find almost nothing. Later each step brings less, because the differences between patients remain. More patients help everywhere. 16 patients with 100 cells per sample find
#' about as many genes as 8 patients with 1,000 cells per sample. That is one fifth of the cells.
#'

#' ## 6. Is a cell type more common?
#'
#' There are three different questions in such a study (eq. (21.3)):
#'
#' - **Marker genes:** which genes differ between monocytes and T cells?
#' - **Differential state:** which genes change *inside* monocytes after stimulation? This was the question so far.
#' - **Differential abundance:** are there more monocytes after stimulation?
#'
#' For the last question the data is one number per sample: the cells of this type, $Y_{i}$. We model it with the total number of cells as offset (eq. (21.4)):
#'
#' $$\log \mathbb{E}[Y_i] = \log(\text{all cells in sample } i) + \text{patient} + \beta\,\text{stimulated}$$
#'
#' So $\beta$ is a change in the *share* of the cell type. We compare this with the same model without the offset, which describes the *number* of cells.
#'

#+ abundance
total <- rowSums(numbers)
abundance <- do.call(rbind, lapply(cell_types, function(name) {
  fits <- list(share = stats::glm(numbers[, name] ~ design - 1, family = stats::quasipoisson, offset = log(total)),
               number = stats::glm(numbers[, name] ~ design - 1, family = stats::quasipoisson))
  data.frame(cell_type = name, measure = names(fits), log2_change = sapply(fits, function(f) stats::coef(f)[[2]]) / log(2), error = sapply(fits, function(f) sqrt(stats::vcov(f)[2, 2])) / log(2))
}))
course$show_table(data.frame(number = abundance$log2_change[abundance$measure == "number"], share = abundance$log2_change[abundance$measure == "share"], row.names = cell_types), digits = 2)

course$show_plot("abundance", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4, 6, 2, 1))
  averages <- rbind(stimulated = colMeans(numbers[stimulated == 1, ]), control = colMeans(numbers[stimulated == 0, ]))
  colours <- plots$PALETTE[c("orange", "blue", "green")]
  graphics::barplot(t(averages), horiz = TRUE, las = 1, border = NA, col = colours, ylim = c(0, 3.4), xlab = "cells per sample (average)")
  graphics::legend("topright", bty = "n", horiz = TRUE, cex = 0.85, fill = colours, border = NA, legend = cell_types)
  x <- rep(1:3, each = 2) + c(-0.1, 0.1)
  colours <- plots$PALETTE[c("purple", "grey")]
  graphics::plot(x, abundance$log2_change, pch = 19, col = colours, xlim = c(0.6, 3.4), ylim = c(-1, 1.6), xaxt = "n", xlab = "", ylab = "log2 change")
  graphics::segments(x, abundance$log2_change - 2 * abundance$error, x, abundance$log2_change + 2 * abundance$error, col = colours)
  graphics::axis(1, at = 1:3, labels = cell_types)
  graphics::abline(h = 0, lty = 2)
  graphics::legend("topright", bty = "n", pch = 19, col = colours, legend = c("change in share", "change in number"))
}, width = 13, height = 4.2)

#' **What you see.** The number of monocytes doubles, and the numbers of T and B cells stay about the same. But the *shares* of T and B cells go down. They must, because all shares together are 100%.
#'
#' A single-cell experiment usually measures only shares: the machine loads a fixed number of cells. Then the data cannot tell "more monocytes" from "fewer of all others". This is the problem of **[compositional data](../../../docs/terms/compositional-data.md)** (Module 26). Buettner et al. (2021) built a method for cell types that takes it into account (scCODA).
#'

#' ### Example 3: A share can fall without any loss
#'
#' **Goal.** A sample has 500 T cells, 200 B cells and 300 monocytes. The monocytes double. What happens to the share of the T cells?
#'

#+ example_3
cat(sprintf("before %.0f%%, after %.0f%%\n", 100 * 500 / (500 + 200 + 300), 100 * 500 / (500 + 200 + 600)))

#' **What you see.** From 50% to 38%.
#'
#' **Why.** Not one T cell was lost. Only the total became larger.
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | two conditions, several patients each | pseudobulk per cell type and sample, then DESeq2, edgeR or limma |
#' | the same patients in both conditions | put the patient into the design |
#' | some samples have very few cells of a type | leave these samples out by a rule that you fix before you see results; at least 10 cells is common |
#' | the question needs single cells (for example a value that differs from cell to cell) | mixed model with a random effect for the sample |
#' | only one patient per condition | no test between conditions is possible; describe the data and call it a pilot |
#' | p-values of marker genes for clusters | do not take them as evidence: the same data made the clusters, so the p-values are too small (Zhang et al. 2019; Module 18) |
#' | cell type abundance | count model with offset or a compositional method; say that you measure shares |
#' | planning | patients first, cells second |
#'

#' ## What to take away
#'
#' 1. Patients are replicates. Cells are not.
#' 2. A test on cells turns differences between patients into false discoveries.
#' 3. Pseudobulk: add up the counts per sample and cell type, then use the bulk methods.
#' 4. A mixed model also works. With few patients, use the t distribution.
#' 5. More cells help less and less. More patients always help.
#' 6. Shares of cell types cannot move alone.
#'
#' ## Sources
#'
#' - Buettner M, Ostner J, Mueller CL, Theis FJ, Schubert B (2021). scCODA is a Bayesian model for compositional single-cell data analysis. *Nature Communications* 12:6876. [doi](https://doi.org/10.1038/s41467-021-27150-6)
#' - Junttila S, Smolander J, Elo LL (2022). Benchmarking methods for detecting differential states between conditions from multi-subject single-cell RNA-seq data. *Briefings in Bioinformatics* 23(5):bbac286. [doi](https://doi.org/10.1093/bib/bbac286)
#' - Kang HM, et al. (2018). Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nature Biotechnology* 36(1):89-94. [doi](https://doi.org/10.1038/nbt.4042)
#' - Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
#' - Murphy AE, Skene NG (2022). A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. *Nature Communications* 13:7851. [doi](https://doi.org/10.1038/s41467-022-35519-4)
#' - Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
#' - Zhang JM, Kamath GM, Tse DN (2019). Valid post-clustering differential analysis for single-cell RNA-seq. *Cell Systems* 9(4):383-392. [doi](https://doi.org/10.1016/j.cels.2019.07.012)
#' - Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications* 12:738. [doi](https://doi.org/10.1038/s41467-021-21038-1)
#'
#' **Next:** [Applied 22 Cytometry](22_cytometry_differential_abundance.nb.html).
#'
