#' ---
#' title: "Case study 2 - Real RNA-seq, from the count file to the results"
#' output: html_notebook
#' ---
#'

#' # Case study 2: Real RNA-seq, from the count file to the results
#'
#' **Curriculum link:** Topics 8, 17, 19, 20
#' ([Topic 20](../../../docs/topics/topic-20-bulk-rna-seq-differential-expression.md))
#' **Core modules used:** 08 (many tests), 13 (separation), 14 (pairs), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 20 (RNA-seq).
#'
#' **Reading order:** step 64 of 72, about 60 minutes.
#' **Next:** [Applied 41 Trajectory inference and pseudotime](../bioinformatics/41_trajectory_and_pseudotime.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 20 built an RNA-seq analysis step by step, with data that we made ourselves. We always knew the truth. Now we have a **real experiment**, and nobody tells us the truth.
#'
#' **The experiment.** Dexamethasone is a cortisone-like drug. Such drugs are used against asthma. Himes et al. (2014) took muscle cells from the airways of four donors. Half of the cells of each donor got the drug for 18 hours, the other half did not. Then they counted the RNA. So we have 8 samples: 4 donors, each with and without the drug.
#'
#' Without the truth, how do we know that our analysis is right? We will use four checks:
#'
#' 1. Do the samples look like what the sample sheet says?
#' 2. Do we find the genes that were found before?
#' 3. Do we find *nothing* if we destroy the signal on purpose?
#' 4. Does the standard program give the same answer?
#'

#' ## What you will learn
#'
#' | Step | R |
#' |---|---|
#' | read a count file and a sample sheet | `read.csv`, checking that both fit together |
#' | find wrong labels | genes of the Y chromosome, PCA |
#' | use the pairs | donors in the design |
#' | test your own analysis | swapping labels inside the pairs |
#' | compare with the standard | `DESeq2` |
#' | write it down | a results table and a text for the methods section |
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
rnaseq <- course$library("rnaseq")

course$setup("C2_rnaseq_end_to_end")

#' ## 1. Read the files and look at them
#'
#' There are two files. The **count file** has one row for each gene and one column for each sample. The **sample sheet** says what each sample is. (The data come from the Bioconductor package `airway`. We removed genes without a single count, to keep the file small.)
#'

#+ read
folder <- file.path(course_root, "data", "real")
table <- utils::read.csv(file.path(folder, "airway_counts.csv.gz"), row.names = "gene")
samples <- utils::read.csv(file.path(folder, "airway_samples.csv"))
symbol <- table$symbol                                                                   # the short name of each gene
table$symbol <- NULL
print(utils::head(table, 3))
print(samples, row.names = FALSE)
cat("same samples in the same order:", identical(names(table), samples$sample), "\n")

#' **What you see.** Whole numbers, and two files that fit together. Always check the order. If the columns and the sheet are in a different order, everything still runs, and every result is wrong.
#'
#' Now some simple numbers for each sample.
#'

#+ look
counts <- as.matrix(table)
drug <- samples$drug == "yes"
top_ten <- apply(counts, 2, function(x) sum(sort(x, decreasing = TRUE)[1:10]) / sum(x))
print(data.frame(samples, million_reads = round(colSums(counts) / 1e6, 2), genes_seen = colSums(counts > 0), share_of_top_10 = round(top_ten, 2)), row.names = FALSE)

#' **What you see.** 15 to 31 million reads per sample, a similar number of genes, and in no sample do a few genes take most of the reads. The samples have different sizes, so we will need [size factors](../../../docs/terms/size-factor.md). Nothing looks broken.
#'

#' ## 2. Is each sample what the sheet says?
#'
#' Labels are often wrong. Toker et al. (2016) compared the sex in the sample sheet with the genes that show it, in many public human datasets. In 46% of the datasets at least one sample did not fit.
#'
#' We can do the same test. *XIST* is active in cells with two X chromosomes, so usually in cells of women. *RPS4Y1*, *DDX3Y* and *KDM5D* lie on the Y chromosome, so only cells of men have them. The paper of Himes et al. says that all four donors are **men**.
#'

#+ sex_genes
sex_genes <- sapply(c("XIST", "RPS4Y1", "DDX3Y", "KDM5D"), function(name) colSums(counts[symbol == name, , drop = FALSE]))
print(data.frame(samples, sex_genes), row.names = FALSE)

#' **What you see.** Three donors fit: thousands of reads from the Y chromosome, and no *XIST*. **Donor N061011 does not fit.** Both samples have thousands of *XIST* reads and nearly nothing from the Y chromosome. This is the pattern of a woman.
#'
#' **Why?** We cannot know from the data. Perhaps the text of the paper is wrong for this donor, perhaps the cells are not the cells that people thought. In your own work, you would now ask the laboratory.
#'
#' **Can we go on?** Yes, for our question. Both samples of N061011 show the same pattern, so they can still be a pair, and we compare each donor only with the same donor. But we should not write "four men".
#'

#' ## 3. Remove genes without information, and make the samples comparable
#'
#' A gene with 3 reads in total cannot show anything. We keep genes with at least 10 reads in at least 4 samples, because each group has 4 samples. This rule does not look at who got the drug, so it is fair. Then we compute the size factors (Module 20): the typical ratio between a sample and the average sample.
#'

#+ keep
kept <- rowSums(counts >= 10) >= 4
names_kept <- symbol[kept]
total <- length(kept)
counts <- counts[kept, ]
size <- rnaseq$size_factors(counts)
cat(sprintf("%s of %s genes stay\n", format(sum(kept), big.mark = ","), format(total, big.mark = ",")))
print(data.frame(samples, size_factor = round(size, 2)), row.names = FALSE)

#' **What you see.** About half of the genes stay. The largest sample has a size factor of 1.4, the smallest 0.67. So a gene with the same activity has about twice as many reads in the largest sample.
#'
#' Now a map of the samples (PCA, Module 17), with the 500 genes that vary most.
#'

#+ map_of_samples
logs <- log2(t(t(counts) / size) + 1)
top <- order(-apply(logs, 1, stats::var))[1:500]
parts <- svd(scale(t(logs[top, ]), scale = FALSE))
scores <- parts$u %*% diag(parts$d)
part <- parts$d^2 / sum(parts$d^2)

course$show_plot("map_of_samples", function() {
  graphics::par(mar = c(4, 4, 1, 10))
  graphics::plot(scores[, 1:2], type = "n", xlim = c(-42, 36), xlab = sprintf("component 1 (%.0f%%)", 100 * part[1]), ylab = sprintf("component 2 (%.0f%%)", 100 * part[2]))
  for (donor in unique(samples$donor)) {
    rows <- samples$donor == donor
    graphics::lines(scores[rows, 1:2], col = plots$PALETTE[["light"]], lwd = 2)
    graphics::text(scores[which(rows)[1], 1], scores[which(rows)[1], 2], donor, pos = 2, offset = 0.8, cex = 0.8)     # the first sample of each pair is the one without the drug
  }
  graphics::points(scores[, 1:2], pch = 19, cex = 1.8, col = plots$PALETTE[ifelse(drug, "red", "blue")])
  graphics::legend("right", inset = c(-0.38, 0), xpd = TRUE, bty = "n", pch = 19, col = plots$PALETTE[c("blue", "red")], legend = c("without the drug", "with the drug"))
}, width = 8, height = 4.6)

#' **What you see.** Each line joins the two samples of one donor. All four lines go to the right and a little up, and they are nearly parallel. So the drug does something similar in every donor. The donors themselves lie at different heights: they differ from each other about as much as the drug changes them (30% and 33% of the variation).
#'
#' If a pair had been swapped, its line would go in the other direction. None does.
#'

#' ## 4. Test every gene, and use the pairs
#'
#' The model has the drug *and* the donor (Module 14). So the two samples of the same donor are compared with each other. To see what this is worth, we also run it without the donors.
#'

#+ p_values
donors <- stats::model.matrix(~ donor, samples)[, -1]
design <- function(treated) cbind(1, treated, donors)

result <- rnaseq$differential_expression(counts, design(drug))
no_pairs <- rnaseq$differential_expression(counts, design(drug)[, 1:2])
result$symbol <- names_kept
rownames(result) <- rownames(counts)

big <- function(x) format(x, big.mark = ",")
course$show_plot("p_values", function() {
  graphics::par(mfrow = c(1, 2))
  runs <- list("with the donors" = result, "without the donors" = no_pairs)
  for (title in names(runs)) graphics::hist(runs[[title]]$p, 40, border = "white", col = plots$PALETTE[["blue"]], ylim = c(0, 5000), xlab = "p-value", ylab = "genes", main = sprintf("%s: %s genes", title, big(sum(runs[[title]]$p_adjusted < 0.05))))
}, width = 12, height = 4)
found <- result$p_adjusted < 0.05
cat(sprintf("%s genes found at a false discovery rate of 5%%; %s of them change more than 2-fold\n", big(sum(found)), big(sum(found & abs(result$log2_change) > 1))))

#' **What you see.** Left: many small [p-values](../../../docs/terms/p-value.md) and a flat floor. That is how it should look if many genes react and the rest do not (Module 08). Right: with the same data but without the donors, fewer than half as many genes are found. The donors differ from each other, and without them in the model this difference counts as noise.
#'

#' ## 5. Check 1: the genes that were found before
#'
#' Himes et al. name seven genes that react to the drug: four that were well known (*DUSP1, KLF15, PER1, TSC22D3*) and three that were new (*C7, CCDC69, CRISPLD2*).
#'

#+ all_genes
known <- c("DUSP1", "KLF15", "PER1", "TSC22D3", "C7", "CCDC69", "CRISPLD2")
result$rank <- rank(result$p)
check <- result[result$symbol %in% known, c("symbol", "mean", "log2_change", "p_adjusted", "rank")]
check <- check[order(check$rank), ]
print(check, row.names = FALSE, digits = 3)

course$show_plot("all_genes", function() {
  graphics::par(mar = c(4, 4, 1, 11))
  graphics::plot(result$mean, result$log2_change, log = "x", pch = 19, cex = 0.3, col = plots$PALETTE[ifelse(found, "blue", "light")], xlab = "average count", ylab = "log2 change with the drug")
  by_mean <- check[order(check$mean), ]
  place <- exp(seq(log(100), log(100000), length.out = 7))
  graphics::segments(by_mean$mean, by_mean$log2_change, place, 9, col = plots$PALETTE[["grey"]], lwd = 0.7)
  graphics::points(by_mean$mean, by_mean$log2_change, pch = 19, cex = 1.2, col = plots$PALETTE[["red"]])
  graphics::text(place, 9, by_mean$symbol, pos = 3, offset = 0.2, cex = 0.7)
  graphics::abline(h = 0)
  graphics::legend("right", inset = c(-0.33, 0), xpd = TRUE, bty = "n", pch = 19, col = plots$PALETTE[c("light", "blue", "red")], legend = c("other genes", "found", "named in the paper"))
}, width = 9, height = 4.8)

#' **What you see.** All seven are found, all go up, and all are among the clearest results. This is a strong check.
#'
#' But the number of genes is different. The paper reports 316 genes at the same limit; we have more than ten times as many. It is the same experiment, but not the same analysis: the paper used the programs TopHat, Cufflinks and Cuffdiff, and we start from other counts and use another model. So "how many genes react?" has no single answer. The order of the genes and the size of the changes are much more stable than the number.
#'
#' Now look at the grey point at the very top. It has the largest change of all genes, and it is grey: *not found*. That is strange, so we look at it.
#'
#' ### Example 1: Look at the raw numbers of a gene
#'
#' **Goal.** Before you believe a gene, plot it. We take *CRISPLD2*, and the gene with the largest change that is *not* significant.
#'

#+ two_genes
unsure <- which(!found)[which.max(abs(result$log2_change[!found]))]
course$show_plot("two_genes", function() {
  graphics::par(mfrow = c(1, 2))
  for (gene in c(which(result$symbol == "CRISPLD2"), unsure)) {
    values <- matrix((counts[gene, ] / size)[order(samples$donor, drug)], 2)
    colours <- plots$PALETTE[c("green", "orange", "blue", "purple")]
    graphics::matplot(0:1, values, type = "o", pch = 19, lty = 1, lwd = 2, col = colours, xlim = c(-0.3, 1.3), ylim = c(0, max(values)), xaxt = "n", xlab = "", ylab = "count / size factor", main = sprintf("%s: %+.1f on the log2 scale, adjusted p = %.2g", result$symbol[gene], result$log2_change[gene], result$p_adjusted[gene]))
    graphics::axis(1, 0:1, c("without the drug", "with the drug"))
  }
  graphics::legend("topleft", bty = "n", lwd = 2, col = colours, legend = sort(unique(samples$donor)))
}, width = 11, height = 4.2)

#' **What you see.** Left: *CRISPLD2* goes up in every donor. Right: *ALOX15B* has **no read at all** without the drug, and about 90 to 230 with the drug, in every donor. This is as clear as it can be. And our method says p = 0.6. Our method is wrong here.
#'
#' **Why?** From zero to something is an infinite change. The estimate runs away (18 on the log2 scale is a factor of 300,000), and its [standard error](../../../docs/terms/standard-error.md) runs away too. The test divides one by the other, and gets a small number. This is **separation**, which we met in [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) (Module 13). Heinze and Schemper (2002) describe it there, and prefer [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio tests.
#'
#' ### Example 2: Repair the test for this gene
#'
#' **Goal.** Do not ask "how large is the change, compared with its error?". Ask "how much worse does the model fit *without* the drug?" ([likelihood ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md), Module 13):
#'
#' $$
#' G = 2\,(\ell_{\text{with drug}} - \ell_{\text{without drug}})
#' $$
#'
#' where $\ell$ is the log-likelihood of the fitted model. If the drug does nothing, $G$ follows a [chi-square distribution](../../../docs/terms/chi-square-distribution.md) with 1 degree of freedom.
#'

#+ repair
spread <- rnaseq$shrink_dispersions(counts, design(drug), size)$final[unsure]
log_likelihood <- function(columns) {
  beta <- rnaseq$fit_genes(counts[unsure, , drop = FALSE], columns, size, spread)$coefficients
  expected <- size * exp(pmin(pmax(as.vector(columns %*% t(beta)), -30), 30))
  sum(stats::dnbinom(counts[unsure, ], size = 1 / spread, mu = expected, log = TRUE))
}

G <- 2 * (log_likelihood(design(drug)) - log_likelihood(design(drug)[, -2]))
cat(sprintf("G = %.0f, p = %.1g\n", G, stats::pchisq(G, 1, lower.tail = FALSE)))
cat("genes with only zeros in one group:", sum(rowSums(counts[, drug]) == 0 | rowSums(counts[, !drug]) == 0), "\n")

#' **What you see.** Now the gene is one of the clearest. It is the only gene here with zeros in a whole group, so the rest of the table is fine. But we found the mistake only because we looked at the raw numbers of a strange result.
#'

#' ## 6. Check 2: destroy the signal
#'
#' If the analysis is honest, it must find nothing when there is nothing. We cannot switch off the drug, but we can swap the labels inside a pair: for one donor we call the treated sample "untreated" and the other way round. With four donors there are eight different ways (the other eight are mirror images). One is the truth.
#'

#+ swap
swaps <- expand.grid(FALSE, c(FALSE, TRUE), c(FALSE, TRUE), c(FALSE, TRUE))
control <- t(apply(swaps, 1, function(swap) {
  swapped <- swap[match(samples$donor, unique(samples$donor))]
  r <- rnaseq$differential_expression(counts, design(ifelse(swapped, !drug, drug)))
  c("pairs swapped" = min(sum(swap), 4 - sum(swap)), "genes found" = sum(r$p_adjusted < 0.05))          # 3 swapped = 1 swapped in the mirror
}))
print(control[order(control[, 1]), ])

#' **What you see.** With the true labels thousands of genes. With one wrong pair only a few dozen at most. With two wrong pairs, the drug is balanced between the groups, and we find nothing at all. This is what we want.
#'
#' It also shows how much *one* swapped pair costs: nearly everything. That is why we looked at the pairs first.
#'

#' ## 7. Check 3: the standard program
#'
#' We built our method to understand it. For a paper use a program that many people have tested, such as DESeq2 (Love et al. 2014). In Python there is PyDESeq2 (Muzellec et al. 2023). The design is written as a formula: donor and drug.
#'

#+ our_method_and_deseq2
sheet <- data.frame(donor = factor(samples$donor), drug = factor(samples$drug, levels = c("no", "yes")), row.names = samples$sample)
data <- suppressMessages(DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(counts, sheet, design = ~ donor + drug), quiet = TRUE))
standard <- DESeq2::results(data, contrast = c("drug", "yes", "no"), alpha = 0.05)
hit <- !is.na(standard$padj) & standard$padj < 0.05

course$show_plot("our_method_and_deseq2", function() {
  graphics::plot(standard$log2FoldChange, result$log2_change, pch = 19, cex = 0.3, col = plots$PALETTE[["blue"]], xlab = "log2 change, DESeq2", ylab = "log2 change, our method")
  graphics::abline(0, 1, lty = 2)
}, width = 5.4, height = 5.2)
cat(sprintf("found by us %s, by DESeq2 %s, by both %s; correlation of the changes %.3f\n", big(sum(found)), big(sum(hit)), big(sum(found & hit)), stats::cor(standard$log2FoldChange, result$log2_change)))
cat(sprintf("%s: log2 change %.1f, adjusted p %.1g with DESeq2\n", result$symbol[unsure], standard$log2FoldChange[unsure], standard$padj[unsure]))

#' **What you see.** The changes are nearly the same. The lists agree for most genes. The rest are genes near the limit, where a small difference decides between "found" and "not found". A gene with an adjusted p-value of 0.06 is not very different from one with 0.04.
#'
#' The point far above the line is *ALOX15B*. The standard program finds it without any repair. That is one more reason to use it for real work.
#'

#' ## 8. The result, and how to write it
#'
#' A results table has one row for each *tested* gene, not only for the found ones. Others need the full list, for example for [gene sets](../../../docs/terms/gene-set-and-enrichment.md) (Module 29).
#'

#+ final
final <- result[order(result$p), c("symbol", "mean", "log2_change", "error", "p", "p_adjusted")]
final$low <- final$log2_change - 1.96 * final$error
final$high <- final$log2_change + 1.96 * final$error
utils::write.csv(final, file.path(course_root, "results", "r", "C2_rnaseq_end_to_end", "airway_results.csv"))
print(utils::head(final, 10)[, c("symbol", "mean", "log2_change", "low", "high", "p_adjusted")], row.names = FALSE, digits = 3)

#' **What you see.** The ten clearest genes, each with a [confidence interval](../../../docs/terms/confidence-interval.md) for its change. A text for the methods and results section could be:
#'
#' > *RNA was measured in airway muscle cells of 4 donors, each with and without dexamethasone (8 samples). We tested the 16,139 genes with at least 10 reads in at least 4 samples. Counts were analysed with a [negative binomial](../../../docs/terms/negative-binomial-distribution.md) model with donor and treatment as factors, and p-values were adjusted with the method of Benjamini and Hochberg. At a [false discovery rate](../../../docs/terms/false-discovery-rate.md) of 5% we found 3,620 genes. *ALOX15B*, with no reads in untreated cells, was tested with a likelihood ratio test. The seven genes named by Himes et al. (2014) were all among them. The reads of donor N061011 show no Y chromosome, although the donors were described as men. With the treatment labels swapped in two of four pairs, no gene was found. The full table and the code are available at ...*
#'
#' Every number that a reader needs is there: how many *donors*, which genes were removed, which model, which correction, and which checks.
#'

#' ## What to take away
#'
#' 1. Check that the count file and the sample sheet fit together, and that each sample is what it should be. Even published data can have a surprise.
#' 2. Put the pairs into the model. Here this more than doubled the number of genes.
#' 3. Without the truth, use checks: known genes, swapped labels, a second program.
#' 4. The number of genes depends on the method. The changes themselves are more stable.
#' 5. Plot the raw numbers before you believe a gene, and also before you *reject* a strange one.
#'
#' **What we cannot know.** There are only four donors. The result tells us about cells in a dish after 18 hours, not about patients.
#'
#' ## Sources
#'
#' - Heinze G, Schemper M (2002). A solution to the problem of separation in logistic regression. *Statistics in Medicine* 21(16):2409-2419. [doi](https://doi.org/10.1002/sim.1047)
#' - Himes BE, et al. (2014). RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS One* 9(6):e99625. [doi](https://doi.org/10.1371/journal.pone.0099625)
#' - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
#' - Muzellec B, Telenczuk M, Cabeli V, Andreux M (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39(9):btad547. [doi](https://doi.org/10.1093/bioinformatics/btad547)
#' - Toker L, Feng M, Pavlidis P (2016). Whose sample is it anyway? Widespread misannotation of samples in transcriptomics studies. *F1000Research* 5:2103. [doi](https://doi.org/10.12688/f1000research.9471.2)
#'
#' **Next:** [Applied 41 Trajectory inference and pseudotime](../bioinformatics/41_trajectory_and_pseudotime.nb.html).
#'
