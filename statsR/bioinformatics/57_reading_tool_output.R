#' ---
#' title: "Module 57 - Reading the output of real tools"
#' output: html_notebook
#' ---
#'

#' # Module 57: Reading the output of real tools
#'
#' **Curriculum link:** Topic 57, equations (57.1)-(57.4)
#' ([Topic 57](../../../docs/topics/topic-57-reading-the-output-of-real-tools.md))
#' **Assumes:** `13`, `20`, `24`, `33`.
#' **Reading order:** step 58 of 74, about 45 minutes.
#'
#' **Next:** [Applied 25 Proteomics](25_proteomics_missing_values.nb.html).
#'
#' ## Where we are
#'
#' This course builds each method by hand, so that you know what it does. In
#' your own work you will run a package: DESeq2 for RNA-seq counts (Love et
#' al. 2014; Muzellec et al. 2023 describe the Python version), limma for
#' log-expression (Ritchie et al. 2015), PLINK for [genotypes](../../../docs/terms/genotype.md). Their output
#' tables use their own column names, and reading them is a skill of its own.
#' This module runs our hand-built [estimator](../../../docs/terms/estimator.md) and the real tool on the **same
#' data**, and goes through the output column by column, so that every number
#' in a results table has a meaning you have seen before.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | DESeq2's columns: `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, eqs. (57.1)-(57.2) | `DESeq2::DESeq`, `DESeq2::results` |
#' | why the tool's [p-values](../../../docs/terms/p-value.md) and ours differ: [dispersion](../../../docs/terms/dispersion.md) [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), [Cook's distance](../../../docs/terms/leverage-and-cooks-distance.md), [independent filtering](../../../docs/terms/weighted-bh-and-independent-filtering.md) | |
#' | limma's columns: `logFC`, `AveExpr`, `t`, `P.Value`, `adj.P.Val`, `B`; the moderated t, eq. (57.3) | `limma::lmFit`, `limma::eBayes`, `limma::voom` |
#' | PLINK's association columns, eq. (57.4) | Module 13's `generalized_linear_model` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")
simulate <- course$library("simulate")
testing <- course$library("testing")
stopifnot(requireNamespace("DESeq2", quietly = TRUE),          # Bioconductor: DESeq2
          requireNamespace("limma", quietly = TRUE))           # Bioconductor: limma

course$setup("57_reading_tool_output")
set.seed(57)

#' `requireNamespace(..., quietly = TRUE)` loads a package without attaching
#' it or printing its long start-up messages, so every call below still
#' names its package (`DESeq2::results`); `stopifnot` stops with a clear
#' message if a package is missing.
#'
#' ## 1. The data
#'
#' 1,000 genes, 6 control and 6 treated samples, [negative-binomial](../../../docs/terms/negative-binomial-distribution.md) counts
#' (Module 13) with dispersion falling as expression rises, different
#' sequencing depths, and 100 genes changed by treatment ([log2 fold change](../../../docs/terms/fold-change-and-log-fold-change.md)
#' $\pm 1$).

#+ data
n_genes <- 1000
base_mean <- exp(stats::runif(n_genes, log(5), log(5000)))
dispersion <- 0.05 + 2 / base_mean                               # noisier at low counts
log2_fc <- numeric(n_genes)
de <- sample(n_genes, 100)
log2_fc[de] <- sample(c(-1, 1), 100, replace = TRUE)
treated <- rep(c(0, 1), each = 6)
depth <- stats::runif(12, 0.6, 1.6)
means <- outer(base_mean, depth) * 2^outer(log2_fc, treated)
counts <- simulate$negative_binomial_counts(means, dispersion)
storage.mode(counts) <- "integer"                               # DESeq2 wants whole-number counts
dimnames(counts) <- list(paste0("gene_", seq_len(n_genes)), paste0(ifelse(treated == 1, "T", "C"), rep(1:6, 2)))
cat(sprintf("counts: %d genes x %d samples; library sizes %s to %s\n", nrow(counts), ncol(counts),
            format(min(colSums(counts)), big.mark = ","), format(max(colSums(counts)), big.mark = ",")))

#' ## 2. DESeq2's table, column by column
#'
#' DESeq2 fits a negative-binomial [GLM](../../../docs/terms/generalised-linear-model.md) per gene (Module 13) with the sample's
#' [size factor](../../../docs/terms/size-factor.md) as an [offset](../../../docs/terms/offset.md) (Module 20):
#'
#' $$K_{gj} \sim \text{NB}(\mu_{gj}, \alpha_g), \qquad \log \mu_{gj} = \log s_j + \beta_{g0} + \beta_{g1}\,\text{treated}_j \tag{57.1}$$
#'
#' where $K_{gj}$ is the count of gene $g$ in sample $j$, $s_j$ the size
#' factor (median of ratios), and $\alpha_g$ the gene's dispersion, shrunk
#' toward a trend over all genes (Module 33; Love et al. 2014). Its results
#' table reports (eq. (57.2)):
#'
#' | column | meaning |
#' |---|---|
#' | `baseMean` | mean of the counts divided by size factors, over all samples |
#' | `log2FoldChange` | $\hat\beta_{g1} / \log 2$: the treatment effect on the log2 scale |
#' | `lfcSE` | its [standard error](../../../docs/terms/standard-error.md), from the GLM's information (eq. (13.5)), divided by $\log 2$ |
#' | `stat` | the Wald statistic, `log2FoldChange / lfcSE` |
#' | `pvalue` | $2\,P(Z > |\text{stat}|)$ |
#' | `padj` | [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md) adjusted p (Module 08), after independent filtering; `NA` for filtered or [outlier](../../../docs/terms/outlier.md) genes |
#'
#' We run DESeq2, then rebuild the same columns by hand: median-of-ratios
#' size factors, and our `generalized_linear_model` with the dispersion that
#' DESeq2 estimated (so that only the GLM is being compared).

#+ deseq2
condition <- factor(ifelse(treated == 1, "treated", "control"), levels = c("control", "treated"))
dds <- DESeq2::DESeqDataSetFromMatrix(counts, data.frame(condition = condition), design = ~condition)
dds <- DESeq2::DESeq(dds, quiet = TRUE)
table <- as.data.frame(DESeq2::results(dds))
course$show_table(utils::head(table, 5), digits = 4)

#+ fig_deseq2_columns
log_means <- rowMeans(log(counts))
keep <- is.finite(log_means)                               # genes with no zero count
size_factors <- exp(apply(log(counts[keep, ]) - log_means[keep], 2, stats::median))     # median of ratios
fitted_dispersion <- DESeq2::dispersions(dds)
X <- cbind(intercept = 1, treated = treated)
ours <- do.call(rbind, lapply(seq_len(n_genes), function(g) {
  fit <- models$generalized_linear_model(X, counts[g, ], dispersion = fitted_dispersion[g], offset = log(size_factors))
  data.frame(baseMean = mean(counts[g, ] / size_factors), log2FoldChange = fit$coef[2] / log(2),
             lfcSE = fit$se[[2]] / log(2), stat = fit$coef[2] / fit$se[[2]])
}))
ours$pvalue <- 2 * stats::pnorm(abs(ours$stat), lower.tail = FALSE)
cat(sprintf("size factors: ours vs DESeq2, largest difference %.2g\n", max(abs(size_factors - DESeq2::sizeFactors(dds)))))
for (column in c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue")) {
  both <- !is.na(table[[column]])
  cat(sprintf("%15s: correlation with DESeq2 %.5f, largest absolute difference %.3g\n", column,
              stats::cor(ours[[column]][both], table[[column]][both]), max(abs(ours[[column]][both] - table[[column]][both]))))
}
cat(sprintf("genes with padj = NA (filtered or outliers): %d;  padj < 0.05: %d (%d truly changed)\n",
            sum(is.na(table$padj)), sum(table$padj < 0.05, na.rm = TRUE),
            sum(table$padj < 0.05 & seq_len(n_genes) %in% de, na.rm = TRUE)))

course$show_plot("deseq2_columns", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(table$log2FoldChange, ours$log2FoldChange, pch = 19, cex = 0.3, col = plots$PALETTE[["blue"]],
                 xlab = "DESeq2 log2FoldChange", ylab = "our GLM, same dispersion", main = "The same model gives the same estimates")
  graphics::abline(0, 1, lty = 2)
  plots$volcano(ifelse(is.na(table$log2FoldChange), 0, table$log2FoldChange), ifelse(is.na(table$pvalue), 1, table$pvalue),
                !is.na(table$padj) & table$padj < 0.05, labels = rownames(table), n_labels = 5,
                main = "Volcano plot of the DESeq2 results", xlab = "log2FoldChange")
}, width = 11, height = 4)

#' `DESeq2::dispersions(dds)` holds the final (shrunk) dispersion of each gene
#' and `DESeq2::sizeFactors(dds)` the size factors. **What you see.** Our size
#' factors match. With the same dispersions, our GLM reproduces
#' `log2FoldChange`, `lfcSE`, `stat` and `pvalue` almost exactly (tiny
#' differences come from the stopping rules of the two fitting loops), so
#' every column is something you have built. Where results differ from a naive
#' analysis, it is because of three extra steps DESeq2 takes: **dispersion
#' shrinkage** toward the trend (which you would need to add to our moment
#' estimates), **Cook's distance** checks that set `pvalue` to NA for genes
#' dominated by one outlying sample, and **independent filtering**, which sets
#' `padj` to NA for genes with too low a mean count to ever reach
#' significance, so that BH is applied to fewer tests. Filtering on the mean
#' is allowed because the mean does not depend on which samples were treated
#' (Bourgon et al. 2010).
#'
#' ## 3. limma's table and the moderated t
#'
#' limma works on log-scale values (for counts, log-CPM with voom weights, Law
#' et al. 2014) and fits one [linear model](../../../docs/terms/linear-regression.md) per gene (Module 11). Its key step
#' is the **moderated t**: each gene's [residual](../../../docs/terms/residual.md) [variance](../../../docs/terms/variance.md) $s_g^2$ is shrunk
#' toward a common prior value $s_0^2$ (Module 33; Smyth 2004) (eq. (57.3)):
#'
#' $$\tilde s_g^2 = \frac{d_0 s_0^2 + d_g s_g^2}{d_0 + d_g}, \qquad \tilde t_g = \frac{\hat\beta_g}{\tilde s_g\sqrt{c_g}}$$
#'
#' where $d_g$ is the gene's residual [degrees of freedom](../../../docs/terms/degrees-of-freedom.md), $d_0$ the prior
#' degrees of freedom estimated from all genes, and $c_g$ the unscaled
#' variance of the coefficient ($[(\mathbf X^\top\mathbf X)^{-1}]_{11}$). The
#' moderated t has $d_0 + d_g$ degrees of freedom. limma's `topTable` reports:
#'
#' | column | meaning |
#' |---|---|
#' | `logFC` | $\hat\beta_g$, the difference in mean log2 expression |
#' | `AveExpr` | the gene's average log2 expression |
#' | `t` | the moderated t, $\tilde t_g$ |
#' | `P.Value` | from a [t distribution](../../../docs/terms/t-distribution.md) with $d_0 + d_g$ df |
#' | `adj.P.Val` | BH adjusted |
#' | `B` | log-odds that the gene is differentially expressed (an empirical Bayes quantity) |
#'
#' First we compute the moderated t by hand with limma's moment method (Smyth
#' 2004: digamma and trigamma functions) on unweighted log-CPM, and compare
#' with `limma::eBayes` on the same values. Then we run the full voom
#' pipeline, which adds precision weights for count data.

#+ limma
log_cpm <- log2(t((t(counts) + 0.5) / (colSums(counts) + 1)) * 1e6)
fit <- qr.solve(X, t(log_cpm))
d_g <- 12 - 2
s2 <- colSums((t(log_cpm) - X %*% fit)^2) / d_g
c_g <- solve(crossprod(X))[2, 2]
e <- log(s2) - digamma(d_g / 2) + log(d_g / 2)
excess <- stats::var(e) - trigamma(d_g / 2)
d0 <- stats::uniroot(function(d) trigamma(d / 2) - excess, c(1e-3, 1e4))$root
s0_2 <- exp(mean(e) + digamma(d0 / 2) - log(d0 / 2))
moderated_t <- fit[2, ] / sqrt((d0 * s0_2 + d_g * s2) / (d0 + d_g) * c_g)

limma_fit <- limma::eBayes(limma::lmFit(log_cpm, X))
cat(sprintf("by hand: d0 = %.2f, s0^2 = %.4f;  limma::eBayes: d0 = %.2f, s0^2 = %.4f\n",
            d0, s0_2, limma_fit$df.prior, limma_fit$s2.prior))
cat(sprintf("moderated t, largest difference between ours and limma's: %.2g\n", max(abs(moderated_t - limma_fit$t[, 2]))))

voom_fit <- limma::eBayes(limma::lmFit(limma::voom(counts, X), X))
top <- limma::topTable(voom_fit, coef = 2, number = Inf)
shown <- utils::head(top, 5)
shown$P.Value <- format(signif(shown$P.Value, 2))
shown$adj.P.Val <- format(signif(shown$adj.P.Val, 2))
course$show_table(shown, digits = 4)
cat(sprintf("voom + limma: %d genes at adj.P.Val < 0.05 (%d truly changed);  ordinary t on log-CPM: %d\n",
            sum(top$adj.P.Val < 0.05), sum(top$adj.P.Val < 0.05 & rownames(top) %in% rownames(counts)[de]),
            sum(testing$bh_adjust(2 * stats::pt(abs(fit[2, ] / sqrt(s2 * c_g)), d_g, lower.tail = FALSE)) < 0.05)))

#' `digamma` and `trigamma` are base R; `stats::uniroot` finds where a
#' function crosses zero. `limma::lmFit` fits all genes, `limma::eBayes`
#' adds the moderated statistics (its `df.prior` and `s2.prior` are $d_0$ and
#' $s_0^2$), and `limma::topTable` makes the results table. **What you see.**
#' Our $d_0$, $s_0^2$ and moderated t match limma's on the same values: the
#' moderated t is nothing more than eq. (57.3). With voom's precision
#' weights the table gains the `B` column, and the moderated analysis finds
#' more changed genes than ordinary [t-tests](../../../docs/terms/t-test.md), because borrowing variance
#' information steadies the 10-degree-of-freedom variance of each gene.
#'
#' ## 4. PLINK's association columns
#'
#' PLINK (Purcell et al. 2007) tests each variant with a regression of the
#' trait on the [allele](../../../docs/terms/allele.md) count (0, 1 or 2 copies of A1), with [covariates](../../../docs/terms/covariate.md):
#' logistic for case/control (`--logistic`), linear for a quantitative trait
#' (`--linear`). For a case/control trait each row reports (eq. (57.4)):
#'
#' | column | meaning |
#' |---|---|
#' | `CHR`, `SNP`, `BP` | chromosome, variant name, position |
#' | `A1` | the allele being counted (the effect allele) |
#' | `TEST` | `ADD`: the additive allele-count term (other rows are covariates) |
#' | `NMISS` | number of people with a genotype |
#' | `OR` | $e^{\hat\beta}$, the [odds ratio](../../../docs/terms/logistic-regression-and-odds-ratio.md) per copy of A1 (`BETA` for `--linear`) |
#' | `STAT` | the Wald z (or t), $\hat\beta / \text{SE}$ |
#' | `P` | its p-value |
#'
#' where $\hat\beta$ is the logistic regression coefficient of the allele
#' count. We build those columns for five variants with Module 13's GLM.

#+ plink
n_people <- 3000
case <- stats::rbinom(n_people, 1, 0.4)
variants <- data.frame(frequency = c(0.3, 0.2, 0.45, 0.1, 0.35), log_or = c(0, 0.25, 0, 0.4, -0.15))
plink <- do.call(rbind, lapply(seq_len(nrow(variants)), function(k) {
  f <- variants$frequency[k]
  p_case <- f * exp(variants$log_or[k]) / (1 - f + f * exp(variants$log_or[k]))
  genotype <- ifelse(case == 1, stats::rbinom(n_people, 2, p_case), stats::rbinom(n_people, 2, f))
  glm <- models$generalized_linear_model(cbind(intercept = 1, A1 = genotype), case, family = "binomial")
  z <- glm$coef[2] / glm$se[[2]]
  data.frame(CHR = 1, SNP = paste0("rs", 999 + k), BP = 1e6 + 5e4 * (k - 1), A1 = "A", TEST = "ADD", NMISS = n_people,
             OR = exp(glm$coef[2]), STAT = z, P = format(signif(2 * stats::pnorm(abs(z), lower.tail = FALSE), 2)))
}))
course$show_table(plink, digits = 4)

#' **What you see.** A PLINK-style table: one row per variant, with the odds
#' ratio per copy of the effect allele, its Wald statistic and p-value. Two
#' reading tips: check which allele is A1 before comparing ORs across studies
#' (a flipped allele turns OR into 1/OR), and in a [GWAS](../../../docs/terms/gwas.md) compare `P` with the
#' genome-wide threshold $5 \times 10^{-8}$ (Module 24; Pe'er et al. 2008),
#' not with 0.05.
#'
#' ## What to take away
#'
#' 1. DESeq2's columns are a negative-binomial GLM per gene: `log2FoldChange`
#'    is the coefficient on the log2 scale, `stat` its Wald z, `padj` BH after
#'    filtering.
#' 2. NA values in `pvalue` or `padj` are deliberate (outliers, low counts),
#'    not errors.
#' 3. limma's `t` is a moderated t that borrows variance information across
#'    genes; `B` is a log-odds of differential expression.
#' 4. PLINK's `OR`/`BETA` is per copy of A1; check A1 before comparing studies.
#'
#' ## Sources
#'
#' - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
#' - Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 15:R29. [doi](https://doi.org/10.1186/gb-2014-15-2-r29)
#' - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
#' - Muzellec B, et al. (2023). PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 39(9):btad547. [doi](https://doi.org/10.1093/bioinformatics/btad547)
#' - Pe'er I, Yelensky R, Altshuler D, Daly MJ (2008). Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genetic Epidemiology* 32(4):381-385. [doi](https://doi.org/10.1002/gepi.20303)
#' - Purcell S, et al. (2007). PLINK: a tool set for whole-genome association and population-based linkage analyses. *American Journal of Human Genetics* 81(3):559-575. [doi](https://doi.org/10.1086/519795)
#' - Ritchie ME, et al. (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 43(7):e47. [doi](https://doi.org/10.1093/nar/gkv007)
#' - Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:3. [doi](https://doi.org/10.2202/1544-6115.1027)
#'
#' **Next:** [Applied 25 Proteomics](25_proteomics_missing_values.nb.html).
