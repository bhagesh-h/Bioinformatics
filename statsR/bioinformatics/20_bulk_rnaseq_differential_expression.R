#' ---
#' title: "Applied 20 - Bulk RNA-seq differential expression"
#' output: html_notebook
#' ---
#'

#' # Applied 20: Bulk RNA-seq differential expression
#'
#' **Curriculum link:** Topic 20, equations (20.1)-(20.7a)
#' ([Topic 20](../../../docs/topics/topic-20-bulk-rna-seq-differential-expression.md))
#' **Core modules used:** 04 ([negative binomial](../../../docs/terms/negative-binomial-distribution.md)), 08 ([FDR](../../../docs/terms/false-discovery-rate.md)), 13 (count models), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 33 ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)).
#'
#' **Reading order:** step 48 of 72, about 90 minutes.
#' **Next:** [Applied 21 Single-cell pseudobulk](21_single_cell_pseudobulk.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** You know all the parts. Module 13 fitted counts with a negative binomial model. Module 33 made noisy estimates better by letting many genes help each other. Module 08 corrected thousands of
#' [p-values](../../../docs/terms/p-value.md). Now we put the parts together for the first time.
#'
#' Himes et al. (2014) took airway muscle cells from four people. From each person, one dish was treated with dexamethasone, an asthma drug, and one dish was not. **Which genes does the drug change?** Eight samples, thousands
#' of genes. We copy this design in a simulation, so we know the right answer and can check every step.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the count model with [size factors](../../../docs/terms/size-factor.md), eq. (20.1) | simulating a whole experiment |
#' | make samples comparable, eq. (20.2) | medians of ratios |
#' | remove genes without information | logical filters |
#' | noise per gene, and how genes help each other, eqs. (20.3) and (20.6) | the method of moments |
#' | test every gene | fitting thousands of models at once |
#' | what each mistake costs | repeating an experiment |
#' | how large is the change? eqs. (20.7)-(20.7a) | shrinkage and threshold tests |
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
simulate <- course$library("simulate")

course$setup("20_bulk_rnaseq_differential_expression")
set.seed(20)

#' ## 1. The experiment and its model
#'
#' The data is a table: one row per gene, one column per sample, and in each cell the number of reads. The model for the count $K_{gj}$ of gene $g$ in sample $j$ is (eq. (20.1))
#'
#' $$K_{gj} \sim \mathrm{NB}(\mu_{gj}, \phi_g), \qquad \log \mu_{gj} = \log s_j + \beta_{g,0} + \beta_{g,\text{drug}}\,\text{drug}_j + \beta_{g,\text{donor}(j)}$$
#'
#' - NB is the negative binomial distribution with mean $\mu_{gj}$ and [variance](../../../docs/terms/variance.md) $\mu_{gj} + \phi_g\,\mu_{gj}^2$.
#' - $s_j$ is the **size factor**: how deeply sample $j$ was sequenced.
#' - $\phi_g$ (phi) is the **[dispersion](../../../docs/terms/dispersion.md)**: how much the gene varies between equal samples.
#' - $\beta_{g,\text{drug}}$ is what we want: the [log fold change](../../../docs/terms/fold-change-and-log-fold-change.md) caused by the drug.
#'
#' We simulate 4,000 genes. The drug changes 400 of them. In addition, five very highly expressed genes go up 8-fold. They will cause trouble later.
#'

#+ experiment
# Counts (genes x samples) for untreated and treated samples of each donor, and the true log2 fold changes.
experiment <- function(donors = 4, depth = 1) {
  drug <- rep(0:1, donors)
  donor <- rep(seq_len(donors), each = 2)
  base <- exp(stats::rnorm(4000, 3.5, 1.8))
  base[1:5] <- 20000
  change <- numeric(4000)
  change[1:5] <- 3
  change[6:405] <- sample(c(-1, 1), 400, replace = TRUE) * stats::runif(400, 0.5, 2)
  size <- depth * exp(stats::runif(2 * donors, log(0.6), log(1.5)))
  dispersion <- (0.05 + 0.5 / base) * exp(stats::rnorm(4000, 0, 0.4))
  donor_effects <- matrix(exp(stats::rnorm(4000 * donors, 0, 0.4)), 4000)
  means <- t(t(base * donor_effects[, donor] * 2^outer(change, drug)) * size)
  list(counts = simulate$negative_binomial_counts(means, dispersion), change = change, drug = drug, donor = donor, size = size)
}

data <- experiment()
counts <- data$counts
change <- data$change
drug <- data$drug
donor <- data$donor
samples <- paste0("donor ", donor, ", ", ifelse(drug == 1, "drug", "none"))
shown <- c(1, 11, 101, 1001, 2001)
course$show_table(as.data.frame(matrix(counts[shown, ], 5, dimnames = list(paste("gene", shown - 1), samples)), check.names = FALSE))

#' ### Example 1: More reads or more donors?
#'
#' **Goal.** For a gene with the mean count $\mu$, the relative noise is $\sqrt{1/\mu + \phi}$. The first part comes from counting, the second from biology. Compute it for $\phi = 0.1$ and 10, 100 and 10,000 reads.
#'

#+ example_1
for (mean_count in c(10, 100, 10000)) cat(sprintf("%5.0f reads: relative noise %.2f\n", mean_count, sqrt(1 / mean_count + 0.1)))

#' **What you see.** 0.45, 0.33 and 0.32.
#'
#' **Why.** After about 100 reads the counting noise is gone. What remains is biology, and only more donors help against it.
#'

#' ## 2. Make the samples comparable
#'
#' A sample with twice as many reads has twice as high counts, for every gene. We must divide by the size factor. The simple idea is to use the total number of reads. But look at gene 0 in the table: it alone takes a large share of all
#' reads in the treated samples. The total then grows because of a few genes, and not because of the sequencing depth.
#'
#' DESeq2 (Love et al. 2014) uses the **median of ratios** (eq. (20.2)):
#'
#' $$s_j = \underset{g}{\mathrm{median}}\ \frac{K_{gj}}{\text{geometric mean of gene } g \text{ over all samples}}$$
#'
#' In words: each gene votes how deep the sample is, compared with an average sample. The median ignores the few genes with extreme votes. Genes with a zero count do not vote.
#'

#+ size_factors_function
# Saved in the course library as biostat/rnaseq.R
# Median-of-ratios size factor of each sample (eq. (20.2)); counts: genes x samples.
size_factors <- function(counts) {
  logs <- log(counts[rowSums(counts > 0) == ncol(counts), ])
  exp(apply(logs - rowMeans(logs), 2, stats::median))
}

#+ size_factors
rnaseq <- course$library("rnaseq")

relative <- function(size) size / exp(mean(log(size)))                     # geometric mean 1
size <- rnaseq$size_factors(counts)
total <- relative(colSums(counts))

course$show_plot("size_factors", function() {
  colours <- plots$PALETTE[c("grey", "blue", "orange")]
  graphics::barplot(rbind(relative(data$size), relative(size), total), beside = TRUE, col = colours, border = NA, names.arg = sub(", ", ",\n", samples), ylim = c(0, 2.3), ylab = "size factor")
  graphics::legend("topright", bty = "n", horiz = TRUE, fill = colours, border = NA, legend = c("truth", "median of ratios", "total reads"))
}, width = 10, height = 4.2)

#' **What you see.** The median of ratios is right. The total number of reads is too high for every treated sample and too low for every untreated one. If we divided by it, thousands of unchanged genes would seem to go down with the drug. Robinson and Oshlack (2010) showed
#' this problem, now called **composition [bias](../../../docs/terms/bias.md)**, and solved it in a similar way for edgeR.
#'
#' Both methods assume that most genes do not change. If this is wrong, the size factors are wrong too, and so are the results (Evans et al. 2018).
#'

#' ### Example 2: Size factors by hand
#'
#' **Goal.** Three genes have the counts (10, 20), (100, 200) and (30, 90) in two samples. How much deeper is sample 2?
#'

#+ example_2
table <- rbind(c(10, 20), c(100, 200), c(30, 90))
ratios <- table / exp(rowMeans(log(table)))
cat("votes of the genes:\n")
print(round(ratios, 2))
cat("size factors:", round(apply(ratios, 2, stats::median), 2), "\n")

#' **What you see.** 0.71 and 1.41, so sample 2 is twice as deep.
#'
#' **Why.** Two genes say "twice", one says "three times". The median follows the majority. The third gene is probably a real change.
#'

#' ## 3. Remove genes without information
#'
#' Many genes have almost no reads. They can never be significant, but each one makes the correction for [multiple testing](../../../docs/terms/multiple-testing.md) harder. We keep genes with at least 10 reads in at least 4 of the 8 samples. The rule does not look at the
#' drug. This is important: a filter that uses the group labels breaks the error control (Bourgon et al. 2010; Module 36).
#'

#+ filter
keep <- rowSums(counts >= 10) >= 4
cat(sprintf("kept %d of 4000 genes, with %d of the %d changed genes\n", sum(keep), sum(change[keep] != 0), sum(change != 0)))
all_counts <- counts                                                       # we need them once more in section 7
all_change <- change
counts <- counts[keep, ]
change <- change[keep]

#' ## 4. How noisy is each gene?
#'
#' The model has five coefficients: a baseline, the drug, and three donor differences. Eight samples minus five coefficients leave only three independent pieces of information about the noise of a gene. An estimate of $\phi_g$ from this is very rough. By luck, some noisy
#' genes look perfectly quiet. These genes would then get tiny p-values.
#'
#' The cure is the one from Module 33. There are thousands of genes, and genes with similar expression have similar dispersion. So we
#'
#' 1. estimate $\hat\phi_g$ for each gene alone,
#' 2. fit a smooth **trend** $a + b/\text{mean}$ through all genes,
#' 3. pull each gene towards the trend. With $d = 3$ pieces of information from the gene and a weight of $d_0 = 10$ for the trend (the idea of eqs. (20.3) and (20.6)):
#'
#' $$\tilde\phi_g = \frac{d_0\,\phi_{\text{trend}} + d\,\hat\phi_g}{d_0 + d}$$
#'
#' DESeq2 and edgeR do the same in a better way: they learn the weight $d_0$ from the data.
#'

#+ shrink_dispersions
# Saved in the course library as biostat/rnaseq.R
# Dispersion per gene: alone (method of moments), trend over the mean, and the weighted average of both.
shrink_dispersions <- function(counts, design, size, prior_weight = 10) {
  scaled <- t(t(counts) / size)
  mean <- rowMeans(scaled)
  free <- nrow(design) - ncol(design)
  hat <- design %*% solve(crossprod(design), t(design))
  residuals <- scaled - scaled %*% hat
  alone <- pmax((rowSums(residuals^2) / free - mean * mean(1 / size)) / mean^2, 0)
  line <- stats::coef(stats::lm(alone ~ I(1 / mean)))
  trend <- max(line[[1]], 0.001) + max(line[[2]], 0) / mean
  data.frame(mean, alone, trend, final = (prior_weight * trend + free * alone) / (prior_weight + free))
}

#+ dispersion
design <- cbind(baseline = 1, drug, donor_2 = donor == 2, donor_3 = donor == 3, donor_4 = donor == 4)
cat("one row per sample: baseline, drug, donor 2, donor 3, donor 4\n")
print(design)
noise <- rnaseq$shrink_dispersions(counts, design, size)
cat(sprintf("genes with an estimate of exactly 0: %.0f%%\n", 100 * mean(noise$alone == 0)))

course$show_plot("dispersion", function() {
  graphics::par(mar = c(4.5, 5.5, 1, 1))
  graphics::plot(noise$mean, pmax(noise$alone, 0.001), log = "xy", pch = 19, cex = 0.4, col = "grey65", xlab = "mean count", ylab = "")
  graphics::title(ylab = "dispersion", line = 4)
  graphics::points(noise$mean, noise$final, pch = 19, cex = 0.4, col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.5))
  sorted <- order(noise$mean)
  graphics::lines(noise$mean[sorted], noise$trend[sorted], lwd = 2, col = plots$PALETTE[["blue"]])
  graphics::legend("topright", bty = "n", cex = 0.85, pch = c(19, 19, NA), lty = c(NA, NA, 1), lwd = 2, col = c("grey65", plots$PALETTE[c("red", "blue")]), legend = c("each gene alone (0 drawn at 0.001)", "pulled towards the trend", "trend"))
}, width = 8, height = 4.8)

#' **What you see.** The grey points spread over a huge range, and many genes get an estimate of exactly 0: "this gene does not vary at all". That is luck, not biology. The red points are close to the trend.
#'

#' ## 5. Test every gene
#'
#' Now we fit the model of eq. (20.1) to each gene, with its size factors and its dispersion. The fit repeats a weighted regression until the values do not change any more (Module 13). Then we divide the drug coefficient by its [standard error](../../../docs/terms/standard-error.md) ([Wald test](../../../docs/terms/wald-and-likelihood-ratio-tests.md)) and correct the
#' p-values with [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md).
#'

#+ fit_genes
# Saved in the course library as biostat/rnaseq.R
# Negative binomial regression for every gene (eq. (20.1)): coefficients and standard errors, natural log scale.
fit_genes <- function(counts, design, size, dispersion, steps = 12) {
  k <- ncol(design)
  pairs <- expand.grid(a = seq_len(k), b = seq_len(k))
  products <- design[, pairs$a] * design[, pairs$b]                        # samples x k^2: all products of two columns
  beta <- matrix(0, nrow(counts), k)
  beta[, 1] <- log(rowMeans(t(t(counts) / size)) + 0.1)
  for (step in seq_len(steps)) {
    eta <- pmin(pmax(beta %*% t(design), -30), 30)
    mu <- t(t(exp(eta)) * size)
    weights <- mu / (1 + dispersion * mu)
    information <- weights %*% products
    target <- (weights * (eta + (counts - mu) / mu)) %*% design
    for (g in seq_len(nrow(counts))) beta[g, ] <- solve(matrix(information[g, ], k) + diag(1e-6, k), target[g, ])
  }
  errors <- t(apply(information, 1, function(values) sqrt(diag(solve(matrix(values, k) + diag(1e-6, k))))))
  list(coefficients = beta, errors = errors)
}

# The whole analysis: log2 fold change, standard error, p-value and BH-adjusted p-value of one design column.
differential_expression <- function(counts, design, column = 2, size = size_factors(counts), dispersion = shrink_dispersions(counts, design, size)$final) {
  fit <- fit_genes(counts, design, size, dispersion)
  p <- 2 * stats::pnorm(-abs(fit$coefficients[, column] / fit$errors[, column]))
  data.frame(mean = rowMeans(t(t(counts) / size)), log2_change = fit$coefficients[, column] / log(2), error = fit$errors[, column] / log(2), p, p_adjusted = stats::p.adjust(p, "BH"))
}

#+ ma_plot
result <- rnaseq$differential_expression(counts, design)
found <- result$p_adjusted < 0.05
cat(sprintf("genes found: %d, really changed: %d, false: %d\n", sum(found), sum(found & change != 0), sum(found & change == 0)))

course$show_plot("ma_plot", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(result$mean, result$log2_change, log = "x", pch = 19, cex = ifelse(found, 0.5, 0.35), col = ifelse(found, plots$PALETTE[["red"]], "grey75"), xlab = "mean count", ylab = "log2 fold change")
  graphics::abline(h = 0)
  graphics::legend("bottomright", bty = "n", pch = 19, col = c("grey75", plots$PALETTE[["red"]]), legend = c("not significant", "significant"))
  plots$pvalue_histogram(result$p, bins = 30, main = "p-values of all genes")
}, width = 13, height = 4.8)

#' **What you see.** The left figure is the **MA plot**: change against expression. The cloud lies around 0 at every expression level, which is what good size factors should give. Genes with few reads need a larger change to be significant.
#' The p-values on the right are flat, with a peak near 0. The flat part are the genes that do not change (Module 08).
#'

#' ## 6. What does each mistake cost?
#'
#' One experiment can be lucky. So we repeat the whole experiment 20 times and analyse each one in four ways: right, without shrinking the dispersions, with total reads as size factors, and without the donors in the model.
#'

#+ mistakes
analyse <- function(data) {
  keep <- rowSums(data$counts >= 10) >= 4
  counts <- data$counts[keep, ]
  change <- data$change[keep]
  paired <- cbind(1, data$drug, sapply(2:max(data$donor), function(d) data$donor == d))
  size <- rnaseq$size_factors(counts)
  results <- list("right" = rnaseq$differential_expression(counts, paired),
                  "each gene alone" = rnaseq$differential_expression(counts, paired, dispersion = rnaseq$shrink_dispersions(counts, paired, size)$alone),
                  "total reads" = rnaseq$differential_expression(counts, paired, size = relative(colSums(counts))),
                  "donors ignored" = rnaseq$differential_expression(counts, paired[, 1:2]))
  t(sapply(results, function(table) {
    found <- table$p_adjusted < 0.05
    c(changed_genes_found = sum(found & change != 0), false_genes = sum(found & change == 0), share_of_false_genes = sum(found & change == 0) / max(sum(found), 1))
  }))
}

average <- Reduce(`+`, lapply(1:20, function(i) analyse(experiment()))) / 20
course$show_table(as.data.frame(average), digits = 2)

scaled <- log2(t(t(counts) / size) + 1)
scores <- stats::prcomp(t(scaled))$x
course$show_plot("mistakes", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(scores[, 1:2], pch = c(19, 15, 18, 17)[donor], cex = 1.6, col = ifelse(drug == 1, plots$PALETTE[["red"]], plots$PALETTE[["blue"]]), xlab = "PC1", ylab = "PC2", main = "Samples (blue: none, red: drug)")
  graphics::legend("topright", bty = "n", cex = 0.85, pch = c(19, 15, 18, 17), legend = paste("donor", 1:4))
  graphics::par(mar = c(4, 8, 2, 1))
  graphics::barplot(t(average[4:1, 1:2]), horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("green", "red")], xlab = "genes found (average of 20 experiments)")
  graphics::legend("topright", bty = "n", fill = plots$PALETTE[c("green", "red")], border = NA, legend = c("really changed", "false"))
}, width = 13, height = 4.6)

#' **What you see.** The right analysis finds about 200 changed genes, and about 4% of its list is false, as promised. Each mistake has its own price:
#'
#' - **Each gene alone** (no shrinkage of the dispersions): a third of the list is false. These are the genes that looked quiet by luck.
#' - **Total reads:** more than 90% of the list is false. This is composition bias.
#' - **Donors ignored:** no false genes, but more than half of the real ones are lost. The left figure shows why. The two samples of one donor lie next to each other, so donors differ much more than drug and no drug. Without the donors in the
#'   model, this difference counts as noise.
#'

#' ## 7. How large is the change?
#'
#' "Significant" does not mean "large". There are two separate tools for the size of a change.
#'
#' **Shrinkage, for ranking.** Genes with few reads can show a large change by luck. If you sort by the raw change, they come to the top. To see this, we bring back most of the genes that we removed in section 3. Then we pull uncertain changes towards 0 (eq. (20.7); here in the simple form of Module 33):
#'
#' $$\hat\beta_{\text{shrunk}} = \hat\beta \cdot \frac{\tau^2}{\tau^2 + \mathrm{SE}^2}$$
#'
#' where SE is the standard error of $\hat\beta$ and $\tau^2$ the variance of the true changes, estimated from all genes. The simple form also shrinks real large changes. The method apeglm uses a prior with heavy tails, which removes the noise and leaves large changes
#' as they are (Zhu et al. 2019).
#'

#+ shrinkage
some_reads <- rowSums(all_counts > 0) >= 6                                 # a much weaker filter
weak <- rnaseq$differential_expression(all_counts[some_reads, ], design)
weak_change <- all_change[some_reads]
spread <- max(0, mean(weak$log2_change^2) - mean(weak$error^2))
weak$shrunk <- weak$log2_change * spread / (spread + weak$error^2)

course$show_plot("shrinkage", function() {
  graphics::par(mfrow = c(1, 2))
  for (column in c("log2_change", "shrunk")) {
    top <- order(-abs(weak[[column]]))[1:100]
    graphics::plot(weak$mean, weak[[column]], log = "x", pch = 19, cex = 0.35, col = "grey75", ylim = range(weak$log2_change), xlab = "mean count", ylab = "log2 fold change",
                   main = sprintf("%s: %.0f%% of the top 100 really changed", if (column == "shrunk") "shrunken" else "raw", 100 * mean(weak_change[top] != 0)))
    graphics::points(weak$mean[top], weak[[column]][top], pch = 19, cex = 0.7, col = plots$PALETTE[["red"]])
    graphics::abline(h = 0)
    graphics::legend("topright", bty = "n", pch = 19, col = plots$PALETTE[["red"]], legend = "100 largest changes")
  }
}, width = 13, height = 4.6)
cat(sprintf("standard deviation of the true changes, estimated: %.2f\n", sqrt(spread)))

#' **What you see.** On the left, about one in ten of the 100 largest changes is not real. These false ones have few reads. On the right, the uncertain changes on the left side of the cloud are pulled in, and all of the top 100 are real.
#'
#' The five genes on the far right show the weak point of the simple form. Their true change is 8-fold (3 on the log2 scale), they are measured well, and still they are pulled to about 2. So use shrunken values for ranking and figures, not for p-values, and
#' in real work take a method such as apeglm.
#'
#' **A test against a threshold, for claims.** You want to say "these genes change by more than 1.5-fold". Taking the significant genes and then keeping those with a large estimate does not test this claim. Instead, put the threshold into the [null hypothesis](../../../docs/terms/null-and-alternative-hypothesis.md) (eq. (20.7a)):
#'
#' $$H_0: |\beta_g| \le \tau \qquad \text{with } \tau = \log_2 1.5 = 0.585$$
#'
#' McCarthy and Smyth (2009) introduced this idea for expression data. In DESeq2 it is the option `lfcThreshold`, in limma the function `treat`.
#'

#' ### Example 3: Changed, or changed a lot?
#'
#' **Goal.** A gene has a log2 fold change of 0.9 with a standard error of 0.2. Test it against 0 and against a 1.5-fold change.
#'

#+ example_3
threshold <- log2(1.5)
cat(sprintf("against 0:        p = %.1e\n", 2 * stats::pnorm(-0.9 / 0.2)))
cat(sprintf("against 1.5-fold: p = %.3f\n", 2 * stats::pnorm(-(0.9 - threshold) / 0.2)))

#' **What you see.** 0.0000068 and 0.115.
#'
#' **Why.** The gene certainly changes. The estimate is 1.9-fold, but the data is also compatible with less than 1.5-fold.
#'

#' ## 8. More donors or more reads?
#'
#' Example 1 said that donors matter more. We check it with whole experiments: four donors, four donors with twice as many reads, and eight donors. The last two cost the same number of reads.
#'

#+ donors_or_reads
share_found <- function(n_donors, depth) {
  data <- experiment(n_donors, depth)
  kept <- rowSums(data$counts >= 10) >= n_donors
  x <- cbind(1, data$drug, sapply(2:n_donors, function(d) data$donor == d))
  hits <- rnaseq$differential_expression(data$counts[kept, ], x)$p_adjusted < 0.05
  sum(hits & data$change[kept] != 0) / sum(data$change != 0)
}

designs <- list("4 donors" = c(4, 1), "4 donors, double reads" = c(4, 2), "8 donors" = c(8, 1))
power <- sapply(designs, function(d) mean(replicate(10, share_found(d[1], d[2]))))
for (name in names(power)) cat(sprintf("%s: %.0f%% of the changed genes found\n", name, 100 * power[[name]]))

course$show_plot("donors_or_reads", function() {
  graphics::par(mar = c(4, 12, 1, 1))
  graphics::barplot(rev(power), horiz = TRUE, las = 1, border = NA, xlim = c(0, 1), col = plots$PALETTE[c("blue", "orange", "grey")], xlab = "share of the changed genes found")
}, width = 7, height = 3)

#' **What you see.** Twice as many reads help a little. Twice as many donors help more, for the same number of reads.
#'
#' Real data says the same. In a study of a human cell line, more than 10 million reads per sample gave little extra [power](../../../docs/terms/power.md), but each extra replicate helped (Liu et al. 2014). Schurch et al. (2016) sequenced 48 replicates per condition. With three replicates, most tools found only 20% to 40% of the genes that
#' the full data showed. They recommend at least six replicates, and at least twelve if small changes matter.
#'

#' ## 9. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | the software asks for counts | give raw counts, never [TPM](../../../docs/terms/tpm-and-cpm.md) or FPKM: the model needs the real number of reads |
#' | your own study | DESeq2, edgeR or limma-voom; the functions here are for learning |
#' | samples from the same donor, or batches | put donor or batch into the design |
#' | most genes change | the size factors are not safe; use [spike-ins](../../../docs/terms/spike-in-normalisation.md) or other controls (Evans et al. 2018) |
#' | a list for follow-up | rank by shrunken change |
#' | a claim about size | test against a threshold |
#' | dozens of patients per group | also try a rank test: Li et al. (2022) found false discovery rates above 20% for DESeq2 and edgeR in some large human datasets |
#' | extra money | more donors before more reads |
#'
#' In R, the whole analysis of this module with DESeq2 is: `dds <- DESeqDataSetFromMatrix(counts, samples, ~ donor + drug)`, `dds <- DESeq(dds)`, `results(dds)`.
#'

#' ## What to take away
#'
#' 1. Give raw counts to a count model. Depth goes into the size factor.
#' 2. The median of ratios is not fooled by a few huge genes. Total reads are.
#' 3. With few samples, a gene cannot tell its own noise. Let all genes help.
#' 4. Put donors into the design.
#' 5. Rank by shrunken changes. Test a claim about size against a threshold.
#' 6. Replicates are worth more than reads.
#'
#' ## Sources
#'
#' - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
#' - Evans C, Hardin J, Stoebel DM (2018). Selecting between-sample RNA-Seq normalization methods from the perspective of their assumptions. *Briefings in Bioinformatics* 19(5):776-792. [doi](https://doi.org/10.1093/bib/bbx008)
#' - Himes BE, et al. (2014). RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS One* 9(6):e99625. [doi](https://doi.org/10.1371/journal.pone.0099625)
#' - Li Y, Ge X, Peng F, Li W, Li JJ (2022). Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 23:79. [doi](https://doi.org/10.1186/s13059-022-02648-4)
#' - Liu Y, Zhou J, White KP (2014). RNA-seq differential expression studies: more sequence or more replication? *Bioinformatics* 30(3):301-304. [doi](https://doi.org/10.1093/bioinformatics/btt688)
#' - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
#' - McCarthy DJ, Smyth GK (2009). Testing significance relative to a fold-change threshold is a TREAT. *Bioinformatics* 25(6):765-771. [doi](https://doi.org/10.1093/bioinformatics/btp053)
#' - Robinson MD, Oshlack A (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11:R25. [doi](https://doi.org/10.1186/gb-2010-11-3-r25)
#' - Schurch NJ, et al. (2016). How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? *RNA* 22(6):839-851. [doi](https://doi.org/10.1261/rna.053959.115)
#' - Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084-2092. [doi](https://doi.org/10.1093/bioinformatics/bty895)
#'
#' **Next:** [Applied 21 Single-cell pseudobulk](21_single_cell_pseudobulk.nb.html).
#'
