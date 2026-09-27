#' ---
#' title: "Applied 21 - Single-cell RNA-seq: replicated inference"
#' output: html_notebook
#' ---
#'

#' # Applied 21: Single-cell RNA-seq: replicated inference
#'
#' **Curriculum link:** `stats.md` -> Topic 21, equations (21.1)-(21.4)
#' ([Topic 21](../../../stats.md#topic-21-single-cell-rna-seq-replicated-inference))
#' **Core modules used:** 01 (pseudoreplication), 14 ([mixed models](../../../glossary.md#mixed-model)), 18 (double dipping), 20 (bulk RNA-seq)
#'
#' **Next:** [Applied 22 Cytometry](22_cytometry_differential_abundance.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | Kang et al. 2018 (GSE96583): 8 lupus donors, PBMCs, with and without interferon-beta |
#' | **Design** | Paired: each donor gives a control and a stimulated sample |
#' | **Unit of inference** | the **[donor](../../../glossary.md#donor)** (8), not the cell (thousands) |
#' | **Here** | Simulated with the same hierarchy: donor, sample, cell type, cell |
#'
#' **The biological question.** Which genes change with stimulation within
#' CD14 monocytes, and does the monocyte population itself expand?
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [pseudoreplication](../../../glossary.md#pseudoreplication) among cells, eq. (1.8) | simulating nested data: donor, sample, cell |
#' | [pseudobulk](../../../glossary.md#pseudobulk) aggregation, eq. (21.1) | summing counts by group |
#' | mixed model alternative, eq. (21.2) | `lme4::lmer` |
#' | DE vs DS vs DA, eq. (21.3); [compositional](../../../glossary.md#compositional-data) abundance, eq. (21.4) | [Poisson](../../../glossary.md#poisson-distribution) [GLM](../../../glossary.md#generalised-linear-model) with an [offset](../../../glossary.md#offset) |
#' | minimum cells per pseudobulk | subsampling |
#'
#' **Where this fits.** Single-cell data repeat the counts of Applied 20 but
#' add a hierarchy: many cells within each donor. This is the pseudoreplication
#' of Module 01 and the mixed models of Module 14 in their commonest modern
#' form.
#'
#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table`, and the fill-in tools `.___`, `exercise` and
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)
suppressPackageStartupMessages(library(lme4))

course_setup("21_single_cell_pseudobulk")
set.seed(21)

#' ## 1. Simulating donors, samples, cell types and cells
#'
#' Each cell's count for gene $g$ is Poisson around
#' $s_k \exp(\text{baseline}_{gc} + u_{g,\text{donor}} + v_{g,\text{sample}} + \beta_{gc}\cdot\text{stim})$
#' times a gamma cell-to-cell factor (which makes it [negative binomial](../../../glossary.md#negative-binomial-distribution)), where
#' $s_k$ is the cell's [size factor](../../../glossary.md#size-factor), $c$ its cell type, $u$ a donor effect (SD
#' 0.3), $v$ a sample effect (SD 0.2, a donor-by-condition deviation) and
#' $\beta_{gc}$ the stimulation effect: a doubling for 30 genes in CD14 monocytes
#' only. Stimulation also doubles the number of monocytes.
#'
#' **What this cell does.** Builds 16 samples (8 donors x 2 conditions), about
#' 7,000 cells and 300 genes. **Output:** a figure of cells per sample and type.

#+ simulate
nd <- 8; G <- 300; types <- c("CD14 mono", "T cell", "B cell")
samp_donor <- rep(1:nd, each = 2); samp_cond <- rep(0:1, nd)          # sample i: donor, condition
base <- matrix(rnorm(3 * G, -1, 1.2), 3)                               # log mean count per cell, per type and gene
u <- array(rnorm(nd * 3 * G, 0, 0.3), c(nd, 3, G)); v <- array(rnorm(16 * 3 * G, 0, 0.2), c(16, 3, G))
beta <- matrix(0, 3, G); beta[1, 1:30] <- log(2)                       # 30 genes double, in monocytes only
de <- 1:G <= 30
N_i <- round(400 * exp(rnorm(nd, 0, 0.3)))[samp_donor]
props <- c(0.3, 0.5, 0.2)
cells <- list()
for (i in 1:16) for (c in 1:3) {
  m <- rpois(1, N_i[i] * props[c] * (if (c == 1 && samp_cond[i] == 1) 2 else 1))
  s <- exp(rnorm(m, 0, 0.3))
  lam <- outer(s, exp(base[c, ] + u[samp_donor[i], c, ] + v[i, c, ] + beta[c, ] * samp_cond[i])) * matrix(rgamma(m * G, 5, 5), m)
  cells[[length(cells) + 1]] <- list(K = matrix(rpois(m * G, lam), m), s = s, i = rep(i, m), c = rep(c, m))
}
Kc <- do.call(rbind, lapply(cells, `[[`, "K")); sc <- unlist(lapply(cells, `[[`, "s"))
samp <- unlist(lapply(cells, `[[`, "i")); ctype <- unlist(lapply(cells, `[[`, "c"))
ncell <- table(factor(samp, 1:16), factor(ctype, 1:3))
show_plot("cells_per_sample", function() {
  barplot(t(ncell), col = COL[c("orange", "blue", "green")], names.arg = paste0("D", samp_donor, ifelse(samp_cond == 1, "S", "C")),
          ylab = "cells", main = sprintf("%d cells, but only %d donors (C control, S stimulated)", length(sc), nd), cex.names = 0.7)
  legend("topright", types, fill = COL[c("orange", "blue", "green")], bty = "n", cex = 0.8, ncol = 3)
}, width = 8, height = 3.8)

#' **What you see.** Thousands of cells, and monocytes (orange) roughly double
#' in stimulated samples. But there are only 8 donors: the replication that
#' matters for a claim about stimulation.
#'
#' ## 2. The naive per-cell test
#'
#' Cells from the same sample share $u$ and $v$, so they are not independent.
#' Treating $N$ cells as independent inflates the [test statistic](../../../glossary.md#test-statistic) by about
#' $\sqrt{1+(m-1)\rho}$ (eq. (1.8)), where $m$ is cells per sample and $\rho$ the
#' [intraclass correlation](../../../glossary.md#intraclass-correlation).
#'
#' **What this cell does.** For CD14 monocytes, log-normalises each cell
#' ($\log(1 + K/s)$) and runs a Welch [t-test](../../../glossary.md#t-test) per gene across all cells,
#' stimulated versus control, as if the cells were independent.
#' **Output:** the false positive rate among the 270 unchanged genes.

#+ naive
mono <- ctype == 1
Y <- log1p(Kc[mono, ] / sc[mono])
cond_cell <- samp_cond[samp[mono]]
p_naive <- apply(Y, 2, function(y) t.test(y[cond_cell == 1], y[cond_cell == 0])$p.value)
cat(sprintf("%d monocytes; false positive rate among unchanged genes: %.2f\n", sum(mono), mean(p_naive[!de] < 0.05)))

#' **What you see.** Far more than 5% of genes with no stimulation effect are
#' "significant": sample-to-sample variation is mistaken for a stimulation
#' effect because each sample contributes hundreds of correlated cells.
#'

#' **What this cell does.** Plots one unchanged gene in every monocyte, grouped
#' by sample (control samples blue, stimulated red), with each sample's mean as
#' a black bar. **Output:** a figure.

#+ fig_cells_within_samples
g_null <- 41                                                  # a gene with no stimulation effect
show_plot("cells_within_samples", function() {
  plot(NA, xlim = c(0.5, 16.5), ylim = range(Y[, g_null]), xlab = "sample (blue control, red stimulated)",
       ylab = "log-normalised expression", main = "Cells of one sample share that sample's level")
  for (i in 1:16) { v <- Y[samp[mono] == i, g_null]
    points(i + runif(length(v), -0.3, 0.3), v, pch = 19, cex = 0.2, col = adjustcolor(if (samp_cond[i] == 1) COL["red"] else COL["blue"], 0.3))
    segments(i - 0.35, mean(v), i + 0.35, mean(v), lwd = 2) }
}, width = 8, height = 3.8)

#' **What you see.** The sample means (bars) differ from sample to sample even
#' within one condition. A per-cell test treats hundreds of cells per sample as
#' independent evidence, so these sample-level shifts look like a stimulation
#' effect.
#'
#' ## 3. Pseudobulk: sum the counts per sample and cell type
#'
#' Eq. (21.1): $K^{\text{pb}}_{gci} = \sum_{k \in \text{cells}(c,i)} K_{gk}$,
#' the sum over all cells $k$ of type $c$ in sample $i$. The pseudobulk matrix
#' has one column per sample, and the bulk methods of Applied 20 apply with $n$ =
#' number of samples. Here, for brevity, we take log-CPM of the pseudobulk and a
#' paired t-test on the 8 within-donor differences (in practice use
#' DESeq2/edgeR/limma with donor in the design).
#'
#' **What this cell does.** Builds the monocyte pseudobulk (16 x 300), tests,
#' and compares the [p-value](../../../glossary.md#p-value) [histograms](../../../glossary.md#histogram) of unchanged genes. **Output:** a figure.

#+ pseudobulk
PB <- t(sapply(1:16, function(i) colSums(Kc[mono & samp == i, , drop = FALSE])))   # (21.1): 16 samples x G genes
logcpm <- log2((PB + 0.5) / (rowSums(PB) + 1) * 1e6)
dlt <- logcpm[samp_cond == 1, ] - logcpm[samp_cond == 0, ]                          # one difference per donor
p_pb <- apply(dlt, 2, function(d) t.test(d)$p.value)
show_plot("naive_vs_pseudobulk", function() {
  par(mfrow = c(1, 2))
  hist(p_naive[!de], breaks = seq(0, 1, 0.05), col = COL["red"], border = "white", xlab = "p-value (unchanged genes)", ylab = "genes",
       main = sprintf("per cell (N cells): %.0f%% of null genes p < 0.05", 100 * mean(p_naive[!de] < 0.05)), cex.main = 0.9)
  hist(p_pb[!de], breaks = seq(0, 1, 0.05), col = COL["blue"], border = "white", xlab = "p-value (unchanged genes)", ylab = "genes",
       main = sprintf("pseudobulk (8 donors): %.0f%% of null genes p < 0.05", 100 * mean(p_pb[!de] < 0.05)), cex.main = 0.9)
}, width = 10, height = 3.6)

#' **What you see.** Per-cell p-values of unchanged genes pile up near 0;
#' pseudobulk p-values are flat, as null p-values must be. Summing (not
#' averaging normalised values) keeps the count nature and lets samples with
#' more cells carry more information.
#'
#' ## 4. Three analyses, side by side
#'
#' The mixed-model alternative (eq. (21.2)) keeps the cells and models the
#' hierarchy: $\log\mathbb E[K_{gk}] = \log s_k + \mathbf x_{i(k)}^\top\boldsymbol\beta_g + u_{i(k)}$
#' with a [random intercept](../../../glossary.md#fixed-and-random-effects) $u_i \sim \mathcal N(0, \sigma_u^2)$ per sample $i(k)$
#' (the sample cell $k$ came from). For speed we fit its [Gaussian](../../../glossary.md#normal-distribution) version on the
#' log-normalised values: fixed effects for stimulation and donor, random
#' intercept for sample.
#'
#' **What this cell does.** Fits the mixed model for 20 changed and 30
#' unchanged genes and compares the false positive rate and [power](../../../glossary.md#power) of the three
#' approaches. **Output:** a figure.

#+ mixed
genes_sub <- c(1:20, 31:60)
cd <- data.frame(cond = cond_cell, donor = factor(samp_donor[samp[mono]]), sample = factor(samp[mono]))
p_mm <- sapply(genes_sub, function(g) {
  cd$y <- Y[, g]
  z <- coef(summary(lmer(y ~ cond + donor + (1 | sample), data = cd)))["cond", "t value"]
  2 * pnorm(-abs(z))                                   # Wald z; lmerTest would give Satterthwaite df
})
de_sub <- de[genes_sub]
rates <- data.frame(false_positive_rate = c(mean(p_naive[genes_sub][!de_sub] < 0.05), mean(p_mm[!de_sub] < 0.05), mean(p_pb[genes_sub][!de_sub] < 0.05)),
                    power = c(mean(p_naive[genes_sub][de_sub] < 0.05), mean(p_mm[de_sub] < 0.05), mean(p_pb[genes_sub][de_sub] < 0.05)),
                    row.names = c("per cell", "mixed model (21.2)", "pseudobulk (21.1)"))
show_plot("three_methods", function() {
  barplot(t(as.matrix(rates)), beside = TRUE, col = COL[c("red", "green")], ylim = c(0, 1.15), main = "Account for the sample, and the error rate is controlled")
  abline(h = 0.05, lty = 2)
  legend("topright", c("false positive rate (30 null genes)", "power (20 changed genes)"), fill = COL[c("red", "green")], bty = "n", cex = 0.8, ncol = 2)
}, width = 7, height = 3.8)
show_table(rates)

#' **What you see.** The per-cell test has high "power" only because it also
#' calls many null genes. The mixed model and pseudobulk both keep the false
#' positive rate near 5% and find most of the real changes. Pseudobulk is far
#' cheaper and easier to audit; the mixed model helps when cell numbers are very
#' unbalanced or cell-level [covariates](../../../glossary.md#covariate) matter.
#'
#' ## 5. Differential abundance is compositional
#'
#' Eq. (21.3) separates three questions: marker genes between clusters (DE),
#' changes within a cell type across conditions (DS, sections 2-4), and changes
#' in how common a cell type is (DA). Cell-type proportions sum to 1, so if
#' monocytes expand, the others must shrink as proportions. Model the counts
#' with the total as an offset (eq. (21.4)):
#'
#' $$Y_{ci} \sim \mathrm{NB}(\mu_{ci},\phi_c),\qquad \log\mu_{ci} = \log(\text{total cells}_i) + \mathbf x_i^\top\boldsymbol\beta_c$$
#'
#' where $Y_{ci}$ is the number of cells of type $c$ in sample $i$ and
#' $\boldsymbol\beta_c$ the [log fold changes](../../../glossary.md#fold-change-and-log-fold-change) in **proportion**. We fit a
#' quasi-Poisson GLM ([variance](../../../glossary.md#variance) proportional to the mean) with donor in the
#' design, with and without the offset.
#'
#' **What this cell does.** Plots the average composition per condition and the
#' estimated log2 fold changes, as proportions (with offset) and as absolute
#' counts (without). **Output:** a two-panel figure.

#+ abundance
tot <- rowSums(ncell)
cond_f <- samp_cond; donor_f <- factor(samp_donor)
est <- lapply(c(TRUE, FALSE), function(use_off) t(sapply(1:3, function(c) {
  y <- as.numeric(ncell[, c])
  f <- if (use_off) glm(y ~ cond_f + donor_f + offset(log(tot)), family = quasipoisson) else glm(y ~ cond_f + donor_f, family = quasipoisson)
  cs <- coef(summary(f))["cond_f", ]; c(cs[1], 1.96 * cs[2]) / log(2)
})))
names(est) <- c("proportion (offset, 21.4)", "absolute count (no offset)")
show_plot("abundance", function() {
  par(mfrow = c(1, 2))
  prop <- ncell / tot; mp <- rbind(control = colMeans(prop[samp_cond == 0, ]), stimulated = colMeans(prop[samp_cond == 1, ]))
  barplot(t(mp), horiz = TRUE, col = COL[c("orange", "blue", "green")], xlab = "average proportion of cells", las = 1, main = "Composition")
  legend("top", types, fill = COL[c("orange", "blue", "green")], bty = "n", cex = 0.7, ncol = 3, inset = -0.02)
  e1 <- est[[1]]; e2 <- est[[2]]
  plot(NA, xlim = c(0.5, 3.5), ylim = range(c(e1[, 1] - e1[, 2], e1[, 1] + e1[, 2], e2[, 1] - e2[, 2], e2[, 1] + e2[, 2])), xaxt = "n",
       xlab = "", ylab = "log2 fold change, stimulated vs control", main = "Only monocytes changed in number")
  axis(1, at = 1:3, labels = types); abline(h = 0)
  for (j in 1:2) { e <- est[[j]]; x0 <- 1:3 + (j - 1.5) * 0.25; cl <- COL[c("purple", "grey")][j]
    points(x0, e[, 1], pch = 19, col = cl); arrows(x0, e[, 1] - e[, 2], x0, e[, 1] + e[, 2], angle = 90, code = 3, length = 0.04, col = cl) }
  legend("topright", names(est), col = COL[c("purple", "grey")], pch = 19, bty = "n", cex = 0.75)
}, width = 11, height = 4)

#' **What you see.** As proportions (purple), monocytes go up and T and B cells
#' go down. As absolute counts (grey), only monocytes changed; T and B cells did
#' not. Proportions cannot tell "monocytes expanded" from "everything else
#' shrank": state which quantity you mean, and never report every population
#' with a significant proportion change as independently affected.
#'
#' ## 6. How many cells does a pseudobulk need?
#'
#' **What this cell does.** Takes the monocytes of one control sample,
#' subsamples $m$ cells 300 times for several $m$, and records the pseudobulk
#' log-CPM of a moderately expressed gene. **Output:** a figure of its SD
#' against $m$.

#+ mincells
i0 <- 1; cells0 <- which(mono & samp == i0); g_mid <- 30 + which.min(abs(base[1, 31:G] - 0.5))
ms <- c(3, 5, 10, 20, 50, 100)
sds <- sapply(ms, function(m_) sd(replicate(300, {
  pick <- sample(cells0, min(m_, length(cells0))); pbk <- colSums(Kc[pick, , drop = FALSE])
  log2((pbk[g_mid] + 0.5) / (sum(pbk) + 1) * 1e6) })))
show_plot("min_cells", function() {
  plot(ms, sds, type = "o", pch = 19, col = COL["blue"], log = "x", xaxt = "n", xlab = "cells in the pseudobulk", ylab = "SD of log2 CPM",
       main = "Few-cell pseudobulks are very noisy")
  axis(1, at = ms); abline(v = 10, lty = 2, col = COL["red"])
  legend("topright", "common rule: at least 10 cells", lty = 2, col = COL["red"], bty = "n", cex = 0.8)
}, width = 6, height = 3.8)

#' **What you see.** The noise falls steeply up to about 10-20 cells and slowly
#' after that. Drop (sample x cell type) combinations with too few cells,
#' using a rule fixed before looking at the results.
#'
#' # Problems
#'
#' ## Problem 1: How much does pseudoreplication inflate t?
#'
#' **Your task.** With $m = 2000$ cells per donor and intraclass correlation
#' $\rho = 0.02$, compute the inflation factor $\sqrt{1+(m-1)\rho}$ and what a
#' true $t = 0.5$ becomes.
#'
#' **What you should see.** 6.40; $t$ reported as 3.2.

#+ problem1
exercise({
  m1 <- 2000; rho1 <- 0.02
  infl <- sqrt(1 + (m1 - 1) * .___)
  cat(sprintf("inflation %.2f;  t = 0.5 becomes %.1f\n", infl, 0.5 * infl))
})
## SOLUTION (uncomment to check)
# m1 <- 2000; rho1 <- 0.02
# infl <- sqrt(1 + (m1 - 1) * rho1)
# cat(sprintf("inflation %.2f;  t = 0.5 becomes %.1f\n", infl, 0.5 * infl))

#' **Explanation.** A tiny [correlation](../../../glossary.md#correlation) among thousands of cells is enough to
#' turn noise into "significance".
#'
#' ## Problem 2: Build a pseudobulk by hand
#'
#' **Your task.** Five cells with counts for two genes belong to samples
#' A, A, B, B, B. Sum the counts per sample (eq. (21.1)).
#'
#' **What you should see.** A: (3, 7); B: (6, 3).

#+ problem2
cells_k <- rbind(c(1, 4), c(2, 3), c(0, 1), c(5, 2), c(1, 0)); lab_k <- c("A", "A", "B", "B", "B")
exercise({
  print(rowsum(cells_k, .___))
})
## SOLUTION (uncomment to check)
# print(rowsum(cells_k, lab_k))

#' **Explanation.** Each sample now has one count per gene, and the analysis
#' has as many observations as samples. `rowsum` does this for whole matrices.
#'
#' ## Problem 3: Proportions move even when counts do not
#'
#' **Your task.** A sample has 500 T cells, 200 B cells and 300 monocytes. After
#' stimulation monocytes double to 600 and nothing else changes. Compute the T
#' cell proportion before and after.
#'
#' **What you should see.** 0.500 before, 0.385 after.

#+ problem3
exercise({
  before <- c(500, 200, 300); after <- c(500, 200, .___)
  cat(sprintf("T cell proportion: before %.3f, after %.3f\n", before[1] / sum(before), after[1] / sum(after)))
})
## SOLUTION (uncomment to check)
# before <- c(500, 200, 300); after <- c(500, 200, 600)
# cat(sprintf("T cell proportion: before %.3f, after %.3f\n", before[1] / sum(before), after[1] / sum(after)))

#' **Explanation.** The T cell proportion dropped by almost a quarter although
#' not a single T cell was lost: closure (eq. (2.7)).
#'
#' ## What to take away
#'
#' 1. Donors are replicates; cells are measurements.
#' 2. Pseudobulk by summing counts per (sample x cell type); require a minimum
#'    number of cells; analyse with bulk tools.
#' 3. A mixed model is a valid, slower alternative.
#' 4. Separate DS from DA, and treat abundance compositionally.
#' 5. Marker-gene p-values between clusters found on the same data are not
#'    evidence of anything (Module 18).
#'
#' **Next:** [Applied 22](22_cytometry_differential_abundance.nb.html).
