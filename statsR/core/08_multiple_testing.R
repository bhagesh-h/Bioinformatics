#' ---
#' title: "Module 08 - [Multiple testing](../../../docs/terms/multiple-testing.md) and selective inference"
#' output: html_notebook
#' ---
#'

#' # Module 08: Multiple testing and selective inference
#'
#' **Curriculum link:** Topic 8, equations (8.1)-(8.11a)
#' ([Topic 8](../../../docs/topics/topic-8-multiple-testing-and-selective-inference.md))
#' **Assumes:** `06`, `07`.
#' **Reading order:** step 16 of 74, about 90 minutes.
#'
#' **Next:** [Module 47 Paired, ordered and many-group tests](47_paired_and_categorical_tests.nb.html).
#'

#' ## Where we are
#'
#' Module 07 tested one gene. A genomics experiment tests 20,000. F5 showed
#' that with that many tests "at least one false positive" is certain; Module
#' 06 showed that a [p-value](../../../docs/terms/p-value.md) says nothing about how often a significant result
#' is real. Put together, a list of genes with $p < 0.05$ can be mostly
#' noise. This module measures that problem with a screen whose truth we
#' know, and controls it two ways: the family-wise error rate and the false
#' discovery rate. Along the way we meet the most common figure in genomics,
#' the **volcano plot**.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [FWER](../../../docs/terms/family-wise-error-rate.md) and [FDR](../../../docs/terms/false-discovery-rate.md), eqs. (8.1)-(8.2) | a gene-screen simulator for the library |
#' | [Bonferroni](../../../docs/terms/bonferroni-correction.md), Holm, [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md), BY, eqs. (8.3)-(8.8) | BH and Holm written from their formulas; `stats::p.adjust` to check |
#' | the volcano plot | a volcano plot function for the library |
#' | Storey's $\hat\pi_0$ and [q-values](../../../docs/terms/q-value.md), eqs. (8.9)-(8.10) | `order`, `cummin`, `cummax` |
#' | local fdr, eq. (8.11) | |
#' | [independent filtering](../../../docs/terms/weighted-bh-and-independent-filtering.md), eq. (8.11a) | |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library

course$setup("08_multiple_testing")
set.seed(8)

#' ## 1. A screen with known truth
#'
#' To judge a procedure we need to know which discoveries are real, and in
#' real data we never do. So we simulate a screen: 10,000 genes, 10% truly
#' changed (by 1.5 to 3 SD, up or down), each measured in 8 control and 8
#' treated samples and tested with a pooled [t-test](../../../docs/terms/t-test.md). The library function
#' returns one row per gene: whether it is truly changed, its true effect,
#' the observed difference in means and the p-value. Module 36 reuses it.
#'
#' Running `stats::t.test` 10,000 times is slow, so the function computes the
#' pooled t statistic for all genes at once from row means and [variances](../../../docs/terms/variance.md)
#' (eq. (7.2)), the same numbers `t.test(..., var.equal = TRUE)` would give.

#+ gene_screen_function
# Saved in the course library as biostat/simulate.R
# A simulated two-group screen with known truth. Each gene is Normal(0, 1) in
# controls and Normal(effect, 1) in treated samples; a fraction of genes has a
# non-zero effect, of random sign and size within effect_range. Each gene is
# tested with a pooled t-test. Returns a table: real, true_effect, difference
# (treated - control), p.
gene_screen <- function(n_genes, n_per_group, fraction_real, effect_range = c(1.5, 3)) {
  real <- stats::runif(n_genes) < fraction_real
  size <- stats::runif(n_genes, effect_range[1], effect_range[2])
  true_effect <- ifelse(real, sample(c(-1, 1), n_genes, replace = TRUE) * size, 0)
  control <- matrix(stats::rnorm(n_genes * n_per_group), nrow = n_genes)
  treated <- matrix(stats::rnorm(n_genes * n_per_group, true_effect), nrow = n_genes)
  row_variance <- function(m) rowSums((m - rowMeans(m))^2) / (ncol(m) - 1)
  difference <- rowMeans(treated) - rowMeans(control)
  pooled_sd <- sqrt((row_variance(treated) + row_variance(control)) / 2)
  t <- difference / (pooled_sd * sqrt(2 / n_per_group))
  data.frame(real = real, true_effect = true_effect, difference = difference,
             p = 2 * stats::pt(abs(t), 2 * n_per_group - 2, lower.tail = FALSE))
}

#+ fig_screen
screen <- gene_screen(10000, 8, 0.10)
p <- screen$p
real <- screen$real
G <- length(p)

course$show_plot("screen", function() {
  breaks <- seq(0, 1, length.out = 41)
  graphics::hist(p[!real], breaks = breaks, col = grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.8),
                 border = "white", xlab = "p-value", ylab = "genes",
                 main = sprintf("%s genes, %d truly changed; %d have p < 0.05",
                                format(G, big.mark = ","), sum(real), sum(p < 0.05)))
  graphics::hist(p[real], breaks = breaks, col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.7),
                 border = "white", add = TRUE)
  graphics::legend("topright", bty = "n", fill = c(plots$PALETTE[["grey"]], plots$PALETTE[["red"]]),
                   legend = c("null genes (flat)", "real effects (spike)"))
})

#' **What you see.** About 450 null genes have $p < 0.05$ by chance (5% of
#' 9,000), next to roughly twice as many real ones: "p < 0.05" alone gives a
#' list in which about a third is false.
#'

#' ## 2. Error rates and the procedures
#'
#' Two ways to define "too many false positives". With $V$ false rejections
#' and $R$ rejections in total (eqs. (8.1)-(8.2)):
#'
#' $$\mathrm{FWER} = \Pr(V \ge 1), \qquad \mathrm{FDR} = \mathbb{E}\!\left[\frac{V}{\max(R,1)}\right]$$
#'
#' The FWER is the chance of *any* false positive; the FDR is the expected
#' *share* of false positives on the list. Bonferroni controls the FWER by
#' rejecting $p_g \le \alpha/G$ (eq. (8.3)); Holm does the same more
#' efficiently, comparing the $j$-th smallest p-value with $\alpha/(G-j+1)$
#' (eq. (8.4)). Benjamini-Hochberg (BH; Benjamini and Hochberg 1995) controls
#' the FDR: find the largest $j$ with $p_{(j)} \le j\alpha/G$ and reject the
#' $j$ smallest (eqs. (8.5)-(8.7)):
#'
#' $$k = \max\Big\{ j : p_{(j)} \le \frac{j}{G}\alpha \Big\}, \qquad \tilde{p}_{(j)} = \min_{m \ge j}\min\Big( \frac{G}{m} p_{(m)},\ 1 \Big)$$
#'
#' where $p_{(j)}$ is the $j$-th smallest p-value and $\tilde p$ the
#' BH-adjusted p-value: reject a gene when $\tilde p \le \alpha$. BY divides
#' the BH line by $H_G = \sum_{m=1}^G 1/m$ (eq. (8.8)) to allow any dependence
#' between tests. BH itself is proven for independent tests and for a common
#' kind of positive dependence (Benjamini and Yekutieli 2001).
#'
#' The adjusted p-values are computed on the sorted p-values and put back in
#' the original order. `order(p)` gives the positions that sort `p`, and a
#' **running minimum** taken from the end, `rev(cummin(rev(x)))`, enforces the
#' "$\min_{m \ge j}$".

#+ adjust_functions
# Saved in the course library as biostat/testing.R
# Benjamini-Hochberg adjusted p-values (eq. (8.7)); reject where <= alpha.
bh_adjust <- function(pvalues) {
  m <- length(pvalues)
  sorting <- order(pvalues)
  scaled <- pvalues[sorting] * m / seq_len(m)
  adjusted <- numeric(m)
  adjusted[sorting] <- pmin(rev(cummin(rev(scaled))), 1)
  adjusted
}

# Holm step-down adjusted p-values (eq. (8.4)); controls the FWER.
holm_adjust <- function(pvalues) {
  m <- length(pvalues)
  sorting <- order(pvalues)
  scaled <- pvalues[sorting] * (m - seq_len(m) + 1)
  adjusted <- numeric(m)
  adjusted[sorting] <- pmin(cummax(scaled), 1)
  adjusted
}

#' Holm uses a running *maximum* from the start, because its thresholds get
#' looser as $j$ grows. We check both against `stats::p.adjust`, then apply
#' every procedure at 5% and count true and false discoveries.

#+ procedures
cat("BH matches p.adjust:  ", isTRUE(all.equal(bh_adjust(p), stats::p.adjust(p, "BH"))), "\n")
cat("Holm matches p.adjust:", isTRUE(all.equal(holm_adjust(p), stats::p.adjust(p, "holm"))), "\n")

rejections <- list("none (p < 0.05)" = p < 0.05,
                   "Bonferroni" = p <= 0.05 / G,
                   "Holm" = holm_adjust(p) <= 0.05,
                   "BH" = bh_adjust(p) <= 0.05,
                   "BY" = stats::p.adjust(p, "BY") <= 0.05)
procedures <- do.call(rbind, lapply(names(rejections), function(name) {
  rejected <- rejections[[name]]
  data.frame(procedure = name, rejections = sum(rejected), false_V = sum(rejected & !real),
             false_share = sum(rejected & !real) / max(sum(rejected), 1),
             power = sum(rejected & real) / sum(real))
}))
course$show_table(procedures)

#' The BH rule has a picture: sort the p-values, draw the line
#' $j\alpha/G$, and reject everything up to the last point under the line. It
#' returns in Module 36, so the plot goes into the library.

#+ bh_plot_function
# Saved in the course library as biostat/plots.R
# Sorted p-values against rank, with the BH line j * alpha / G. Returns k,
# the number of rejections.
bh_plot <- function(pvalues, alpha = 0.05, show_first = length(pvalues), ylim = NULL,
                    main = "BH rejects up to the last p-value under the line") {
  sorted_p <- sort(pvalues)
  m <- length(sorted_p)
  ranks <- seq_len(m)
  under <- which(sorted_p <= ranks * alpha / m)
  k <- if (length(under)) max(under) else 0
  shown <- seq_len(show_first)
  graphics::plot(ranks[shown], sorted_p[shown], pch = 19, cex = 0.3, col = "#2166ac", ylim = ylim,
                 xlab = "rank j", ylab = "p-value", main = main)
  graphics::lines(ranks[shown], ranks[shown] * alpha / m, col = "#b2182b", lwd = 2)
  graphics::abline(v = k, lty = 3)
  graphics::legend("topleft", bty = "n", cex = 0.8, pch = c(19, NA, NA), lty = c(NA, 1, 3),
                   col = c("#2166ac", "#b2182b", "black"),
                   legend = c("sorted p-values", sprintf("BH line j x %g / G", alpha), sprintf("k = %d rejected", k)))
  invisible(k)
}

#+ fig_bh
course$show_plot("bh", function() {
  bh_plot(p, show_first = 1500, ylim = c(0, 0.02))
})

#' **What you see.** No correction: hundreds of false positives. Bonferroni
#' and Holm: almost no false positives but low [power](../../../docs/terms/power.md), because they guard
#' against *any* error. BH: the false share stays below 5% while keeping far
#' more power. BY is safer and weaker. For discovery screens, control the FDR
#' (Goeman and Solari 2014 explain when to use which).
#'

#' ### Example 1: Bonferroni by hand
#'
#' **Goal.** Count the genes with $p \le 0.05/G$, and check against
#' `stats::p.adjust(p, "bonferroni")`.

#+ example_1
n_bonferroni <- sum(p <= 0.05 / G)
cat(sprintf("by hand: %d;  p.adjust: %d\n", n_bonferroni, sum(stats::p.adjust(p, "bonferroni") <= 0.05)))

#' **What you see.** The same count by hand and from R.
#'
#' **Why.** With 10,000 tests the threshold is $5 \times 10^{-6}$,
#' which 8 samples per group reach only for the largest effects.
#'

#' ## 3. The volcano plot
#'
#' A list of significant genes hides two things a reader needs: how big each
#' effect is, and how close each gene came to the threshold. The **volcano
#' plot** shows both (Cui and Churchill 2003). Each gene is a point: its
#' effect (here the difference in means; in RNA-seq the [log2 fold change](../../../docs/terms/fold-change-and-log-fold-change.md)) on
#' the x-axis, and $-\log_{10} p$ on the y-axis (Module 06), so small p-values
#' sit high. Significant genes with large effects fly out at the top left and
#' right, like ash from a volcano.
#'
#' Two details make a volcano honest. The significance line should come from
#' the multiple-testing procedure, not from $p = 0.05$: with BH, a gene is
#' significant when its adjusted p is at most $\alpha$, which corresponds to
#' the largest raw p-value on the BH list. And labelling a few top genes helps
#' the reader find them. The library function takes the effects, the
#' p-values, a TRUE/FALSE vector of which genes are significant, and optional
#' labels.

#+ volcano_function
# Saved in the course library as biostat/plots.R
# Volcano plot: effect against -log10 p.
#   significant       TRUE/FALSE per gene (e.g. BH-adjusted p <= 0.05)
#   effect_threshold  optional |effect| a significant gene must also exceed
#   labels            optional gene names; the n_labels most significant are labelled
# Down-regulated significant genes are drawn blue, up-regulated red.
volcano <- function(effects, pvalues, significant, effect_threshold = NULL, labels = NULL,
                    n_labels = 0, cols = c("#bdbdbd", "#2166ac", "#b2182b"),
                    main = "Volcano plot", xlab = "effect") {
  height <- -log10(pvalues)
  if (!is.null(effect_threshold)) significant <- significant & abs(effects) >= effect_threshold
  down <- significant & effects < 0
  up <- significant & effects > 0
  colour <- ifelse(up, cols[3], ifelse(down, cols[2], cols[1]))
  drawing_order <- order(significant)                # significant genes drawn last, on top
  graphics::plot(effects[drawing_order], height[drawing_order], pch = 19, cex = 0.35,
                 col = colour[drawing_order], xlab = xlab, ylab = "-log10 p", main = main)
  if (any(significant)) graphics::abline(h = min(height[significant]), lty = 2, lwd = 0.8)
  if (!is.null(effect_threshold)) graphics::abline(v = c(-1, 1) * effect_threshold, lty = 3)
  if (!is.null(labels) && n_labels > 0) {
    top <- order(-height)[seq_len(n_labels)]
    graphics::text(effects[top], height[top], labels[top], pos = 4, cex = 0.6)
  }
  graphics::legend("topleft", bty = "n", cex = 0.75, pch = 19, col = cols,
                   legend = c("not significant", sprintf("down (%d)", sum(down)), sprintf("up (%d)", sum(up))))
  invisible(NULL)
}

#' Two volcanoes of the same screen. Left: significance by BH, as a reader
#' would see it. Right: the same plot coloured by the truth we know, which a
#' reader never sees: red points are real discoveries, black points false
#' ones.

#+ fig_volcano
gene_names <- paste0("g", seq_len(G) - 1)
bh_significant <- bh_adjust(p) <= 0.05

course$show_plot("volcano", function() {
  graphics::par(mfrow = c(1, 2))
  volcano(screen$difference, p, bh_significant, labels = gene_names, n_labels = 5,
          main = "Volcano plot, BH 5%", xlab = "difference in means (treated - control)")
  height <- -log10(p)
  truth_colour <- ifelse(bh_significant & real, plots$PALETTE[["red"]],
                         ifelse(bh_significant & !real, "black", plots$PALETTE[["light"]]))
  drawing_order <- order(bh_significant)
  graphics::plot(screen$difference[drawing_order], height[drawing_order], pch = 19, cex = 0.35,
                 col = truth_colour[drawing_order], xlab = "difference in means (treated - control)",
                 ylab = "-log10 p",
                 main = sprintf("Coloured by truth: %d false discoveries (black)", sum(bh_significant & !real)))
  graphics::abline(h = min(height[bh_significant]), lty = 2, lwd = 0.8)
}, width = 12, height = 4.4)

#' **What you see.** Left: two arms of significant genes, down in blue and up
#' in red, above the dashed BH line; the line sits far above $p = 0.05$
#' ($-\log_{10} 0.05 = 1.3$). Right: the black false discoveries crowd just
#' above the line, with modest effects. The genes high up and far out are
#' almost all real. A volcano shows at a glance both the size of the effects
#' and how near the edge the weakest hits are.
#'

#' ## 4. Storey's $\hat\pi_0$ and q-values
#'
#' BH is slightly conservative: it controls the FDR at $\pi_0\alpha$, where
#' $\pi_0$ is the fraction of genes that are truly null (eq. (8.6)), and it
#' assumes the worst case $\pi_0 = 1$. If many genes change, we can estimate
#' $\pi_0$ from the flat part of the p-value [histogram](../../../docs/terms/histogram.md), where only nulls live,
#' and gain power (Storey and Tibshirani 2003) (eqs. (8.9)-(8.10)):
#'
#' $$\hat\pi_0(\lambda) = \frac{\#\{p_g > \lambda\}}{G(1-\lambda)}, \qquad \hat{q}(p_{(j)}) = \min_{t \ge p_{(j)}} \frac{\hat\pi_0 \, G \, t}{\#\{p_m \le t\}}$$
#'
#' where $\lambda \approx 0.5$ and $\hat q$ is the
#' [q-value](../../../docs/terms/q-value.md), the smallest FDR at which a gene
#' would be called. The q-value is $\hat\pi_0$ times the BH-adjusted p-value.

#+ storey_functions
# Saved in the course library as biostat/testing.R
# Storey's estimate of the fraction of true nulls (eq. (8.9)).
storey_pi0 <- function(pvalues, lam = 0.5) {
  min(1, mean(pvalues > lam) / (1 - lam))
}

# Storey q-values: pi0-hat times the BH-adjusted p-values (eq. (8.10)).
qvalues <- function(pvalues, lam = 0.5) {
  pmin(storey_pi0(pvalues, lam) * bh_adjust(pvalues), 1)
}

#+ fig_pi0
pi0 <- storey_pi0(p)
q <- qvalues(p)
cat(sprintf("estimated pi0 = %.3f (truth %.3f)\n", pi0, 1 - mean(real)))
cat(sprintf("BH rejections: %d;  q-value rejections: %d;  false share %.3f\n",
            sum(bh_adjust(p) <= 0.05), sum(q <= 0.05), mean(!real[q <= 0.05])))

course$show_plot("pi0", function() {
  plots$pvalue_histogram(p, main = "The flat floor is the true nulls")
  graphics::rect(0.5, 0, 1, pi0 * G / 20 * 1.5, col = grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.15),
                 border = NA)
  graphics::abline(h = pi0 * G / 20, col = plots$PALETTE[["red"]], lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, lwd = c(2, 1, NA), lty = c(1, 2, NA),
                   pch = c(NA, NA, 15), col = c(plots$PALETTE[["red"]], "black",
                                                grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.3)),
                   legend = c(sprintf("pi0-hat x G / 20 (pi0-hat = %.2f)", pi0), "all genes null",
                              "region used to estimate pi0"))
}, width = 6.5, height = 3.8)

#' **What you see.** $\hat\pi_0 \approx 0.9$: the red floor sits below the
#' dashed "all null" line of the library histogram. q-values reject a few
#' more genes while the false share stays near 5%. The gain is largest when
#' many genes truly change.
#'

#' ## 5. Local fdr: the gene at the threshold
#'
#' The FDR is an *average* over the list. The genes at the top of a volcano
#' are almost certainly real; those just above the line are not. The **local
#' fdr** is the probability that one particular gene is null (Efron et al.
#' 2001) (eq. (8.11)):
#'
#' $$\mathrm{fdr}(z) = \frac{\pi_0 f_0(z)}{f(z)}, \qquad f = \pi_0 f_0 + (1 - \pi_0) f_1$$
#'
#' where $z$ is the [test statistic](../../../docs/terms/test-statistic.md),
#' $f_0$ its density for null genes, $f_1$ for real ones and $f$ the mixture of
#' the two. Because we know the truth, we can measure it directly: split the
#' genes on the BH list into 8 groups by p-value and count the nulls in each.

#+ fig_local_fdr
on_list <- bh_adjust(p) <= 0.05
edges <- stats::quantile(p[on_list], seq(0, 1, length.out = 9))
group_of_gene <- cut(p[on_list], edges, include.lowest = TRUE, labels = FALSE)
group_p <- tapply(p[on_list], group_of_gene, stats::median)
group_null_share <- tapply(!real[on_list], group_of_gene, mean)

course$show_plot("local_fdr", function() {
  graphics::plot(group_p, group_null_share, type = "b", pch = 19, log = "x", col = plots$PALETTE[["red"]],
                 xlab = "p-value of genes on the BH list", ylab = "fraction null (local fdr)",
                 main = "Genes near the threshold are far more likely false")
  graphics::abline(h = mean(!real[on_list]), lty = 2)
  graphics::legend("topleft", bty = "n", lty = 2, legend = "average (the FDR)")
}, width = 6.5, height = 3.8)

#' `cut(x, edges, labels = FALSE)` gives each value the number of the
#' interval it falls in.
#'
#' **What you see.** The list's average false share is below 5%, but the
#' genes just inside the cut-off are null far more often. Rank by
#' [effect size](../../../docs/terms/effect-size.md) and confidence, not by
#' position on the list.
#'

#' ## 6. Independent filtering
#'
#' One more way to gain power: test fewer genes. Removing genes that cannot
#' be significant (for example, barely expressed ones) before BH shrinks the
#' family. It is valid only if the filter is independent of the p-value for
#' null genes (eq. (8.11a)):
#'
#' $$\Pr\big(p_g \le t \mid A_g > a,\ H_{0g}\big) = t \quad \text{for every } t$$
#'
#' where $A_g$ is the filter statistic (for example mean expression) and $a$
#' the cut-off.
#'
#' Each gene gets a mean expression. A gene that is barely expressed carries
#' no information even if its effect is real: too few reads to see anything,
#' so its p-value behaves like a null one. Those are the genes worth removing.
#' We filter out the lowest 40% by expression and compare BH before and
#' after. We also show the wrong way: filtering on the observed difference,
#' which uses the outcome.

#+ fig_filtering
expression <- stats::rlnorm(G, 2, 1)
barely_expressed <- expression < stats::quantile(expression, 0.4)
p_with_expression <- ifelse(real & barely_expressed, stats::runif(G), p)

filters <- list("no filter" = rep(TRUE, G),
                "filter on expression" = !barely_expressed,
                "filter on difference (wrong)" = abs(screen$difference) > stats::quantile(abs(screen$difference), 0.4))
filtering <- do.call(rbind, lapply(names(filters), function(name) {
  kept <- filters[[name]]
  rejected <- rep(FALSE, G)
  rejected[kept] <- bh_adjust(p_with_expression[kept]) <= 0.05
  data.frame(strategy = name, discoveries = sum(rejected),
             false_share = if (any(rejected)) mean(!real[rejected]) else 0,
             null_p_below_0.05_among_kept = mean(p_with_expression[kept & !real] < 0.05))
}))
course$show_table(filtering)

course$show_plot("filtering", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4.2, 13, 2.6, 1))
  colours <- c(plots$PALETTE[["grey"]], plots$PALETTE[["blue"]], plots$PALETTE[["red"]])
  graphics::barplot(rev(filtering$discoveries), names.arg = rev(filtering$strategy), horiz = TRUE,
                    las = 1, col = rev(colours), xlab = "discoveries")
  graphics::barplot(rev(filtering$false_share), names.arg = rev(filtering$strategy), horiz = TRUE,
                    las = 1, col = rev(colours), xlab = "share of discoveries that are false")
  graphics::abline(v = 0.05, lty = 2)
}, width = 11, height = 3.4)

#' **What you see.** Filtering on expression keeps the null p-values [uniform](../../../docs/terms/uniform-distribution.md)
#' (5% below 0.05) and adds discoveries. Filtering on the observed difference
#' keeps exactly the null genes that happened to have small p-values (far more
#' than 5% below 0.05), which breaks the FDR guarantee (Bourgon et al. 2010
#' show both the gain and the danger).
#'
#' [Module 09](09_power_and_sample_size.nb.html) asks the question that comes
#' before all of this: how many samples does a study need to find anything?
#'

#' ### Example 2: How big is the family?
#'
#' A study tests 20,000 genes in 8 cell types for 3
#' [contrasts](../../../docs/terms/contrast.md).
#'
#' **Goal.** Compute the number of hypotheses, the Bonferroni threshold,
#' and the BY penalty $H_G$ for that many tests.

#+ example_2
family_size <- 20000 * 8 * 3
harmonic <- sum(1 / seq_len(family_size))
cat(sprintf("hypotheses %s;  Bonferroni threshold %.2e;  H_G = %.2f (ln G + 0.5772 = %.2f)\n",
            format(family_size, big.mark = ","), 0.05 / family_size, harmonic, log(family_size) + 0.5772))

#' **What you see.** 480,000 tests, a threshold of about $10^{-7}$ and
#' $H_G \approx 13.6$.
#'
#' **Why.** Defining the family is a scientific choice: adjusting
#' within each cell type answers a different question from adjusting
#' globally. State which you did.
#'

#' ## What to take away
#'
#' 1. Without correction, a list of "p < 0.05" genes can be mostly false.
#' 2. FWER methods (Bonferroni, Holm) guard against any error; FDR methods
#'    (BH) control the false share and keep power.
#' 3. A volcano plot shows effect size and significance together; draw its
#'    line at the adjusted threshold.
#' 4. $\hat\pi_0$ and q-values recover power when many genes change.
#' 5. Genes near the threshold are much more likely false than the FDR
#'    suggests.
#' 6. Filter only on statistics independent of the null p-values.
#'
#' ## Sources
#'
#' - Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57(1):289-300. [doi](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
#' - Benjamini Y, Yekutieli D (2001). The control of the false discovery rate in multiple testing under dependency. *Annals of Statistics* 29(4):1165-1188. [doi](https://doi.org/10.1214/aos/1013699998)
#' - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
#' - Cui X, Churchill GA (2003). Statistical tests for differential expression in cDNA microarray experiments. *Genome Biology* 4:210. [doi](https://doi.org/10.1186/gb-2003-4-4-210)
#' - Efron B, Tibshirani R, Storey JD, Tusher V (2001). Empirical Bayes analysis of a microarray experiment. *Journal of the American Statistical Association* 96(456):1151-1160. [doi](https://doi.org/10.1198/016214501753382129)
#' - Goeman JJ, Solari A (2014). Multiple hypothesis testing in genomics. *Statistics in Medicine* 33(11):1946-1978. [doi](https://doi.org/10.1002/sim.6082)
#' - Storey JD, Tibshirani R (2003). Statistical significance for genomewide studies. *PNAS* 100(16):9440-9445. [doi](https://doi.org/10.1073/pnas.1530509100)
#'
#' **Next:** [Module 47 Paired, ordered and many-group tests](47_paired_and_categorical_tests.nb.html).
