#' ---
#' title: "Applied 29 - Functional enrichment and pathway statistics"
#' output: html_notebook
#' ---
#'

#' # Applied 29: Functional enrichment and pathway statistics
#'
#' **Curriculum link:** Topic 29, equations (29.1)-(29.7)
#' ([Topic 29](../../../docs/topics/topic-29-functional-enrichment-and-pathway-statistics.md))
#' **Core modules used:** 01 ([design effect](../../../docs/terms/design-effect.md)), 07 ([permutation](../../../docs/terms/permutation-test.md)), 08 (multiplicity), 20 (differential expression)
#'
#' **Reading order:** step 62 of 72, about 60 minutes.
#' **Next:** [Applied 30 Networks and multi-omics](30_networks_and_multiomics.nb.html).
#'

#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | MSigDB Hallmark or GO sets applied to an RNA-seq comparison |
#' | **Here** | 2,000 genes, 10 vs 10 samples, 20 [gene sets](../../../docs/terms/gene-set-and-enrichment.md) of 50 genes; 2 sets truly changed; 6 sets co-regulated but unchanged |
#'
#' **The single most important fact.** Genes in a pathway are correlated, so
#' they are not independent evidence. Tests that assume [independence](../../../docs/terms/independence-of-observations.md) find
#' "enriched" pathways in pure noise.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | over-representation analysis, eq. (29.1), and the universe | `phyper` |
#' | self-contained versus competitive nulls, eq. (29.2)-(29.3) | permuting samples versus genes |
#' | the inter-gene [correlation](../../../docs/terms/correlation.md) [VIF](../../../docs/terms/variance-inflation-factor.md), eq. (29.5) | simulation of a test's error rate |
#' | the GSEA running-sum enrichment score, eq. (29.4) | cumulative sums |
#' | the normalised score, the GSEA [FDR](../../../docs/terms/false-discovery-rate.md) and the leading edge, eqs. (29.6)-(29.7) | one set of permutations for all sets |
#' | detectability [bias](../../../docs/terms/bias.md) | [power](../../../docs/terms/power.md) by gene length |
#'
#' **Where this fits.** Differential expression (Applied 20) produces a gene
#' list; enrichment asks which pathways it points to. The key statistical issue
#' is the design effect of Module 01 again, now among correlated genes.
#'

#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table` and the checker
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "LICENSE")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("29_gene_set_enrichment")
set.seed(29)

#' ## 1. Expression with co-regulated gene sets
#'
#' **What this cell does.** Simulates 2,000 genes x 20 samples (10 per group).
#' Gene sets are blocks of 50 genes. Sets 1-2: 20 of their genes shift by 0.8 SD
#' in group 2 (real enrichment). Sets 3-8: genes share a common factor
#' (correlation about 0.3) but do not change (co-regulated nulls). Other sets:
#' independent, unchanged. Computes a t statistic per gene and each set's mean
#' inter-gene correlation. **Output:** a figure.

#+ simulate
G <- 2000; n <- 20; m <- 50; grp <- rep(0:1, each = 10); nsets <- 20
sets <- lapply(0:(nsets - 1), function(k) (k * m + 1):((k + 1) * m))
simulate <- function(shift = TRUE, rho = 0.3) {
  E <- matrix(rnorm(n * G), n)
  for (k in 3:8) E[, sets[[k]]] <- sqrt(rho) * rnorm(n) + sqrt(1 - rho) * E[, sets[[k]]]   # co-regulated sets
  if (shift) for (k in 1:2) E[grp == 1, sets[[k]][1:20]] <- E[grp == 1, sets[[k]][1:20]] + 0.8
  E
}
E <- simulate()
tstat <- apply(E, 2, function(v) t.test(v[grp == 1], v[grp == 0], var.equal = TRUE)$statistic)
mean_corr <- function(Eg) { C <- cor(Eg); mean(C[upper.tri(C)]) }
rbar <- sapply(sets, function(s) mean_corr(E[grp == 0, s]))              # within-group, so the shift does not count
kind <- c(rep("changed", 2), rep("co-regulated null", 6), rep("independent null", 12))
colmap <- c("changed" = COL[["red"]], "co-regulated null" = COL[["orange"]], "independent null" = COL[["grey"]])
show_plot("set_correlation", function() {
  barplot(rbar, names.arg = 1:nsets, col = colmap[kind], xlab = "gene set", ylab = "mean inter-gene correlation", main = "Some sets are co-regulated")
  legend("topright", names(colmap), fill = colmap, bty = "n", cex = 0.8)
}, width = 8, height = 3.6)

#' **What you see.** Sets 3-8 have a mean within-set correlation around 0.3;
#' the others are near 0. Correlation is estimated within one group so that the
#' real shift in sets 1-2 does not inflate it.
#'

#' ### Example 1: Redundant sets
#'
#' **Goal.** Two significant pathways have 50 and 40 genes and share 30.
#' Compute their Jaccard overlap $|A\cap B|/|A\cup B|$.

#+ example_1
a3 <- 50; b3 <- 40; both <- 30
cat(sprintf("Jaccard = %.2f\n", both / (a3 + b3 - both)))

#' **What you see.** 0.50: largely the same finding, reported twice.
#'
#' **Why.** Report leading-edge genes and collapse overlapping sets;
#' pathway names are not independent discoveries.
#'

#' ## 2. Over-representation analysis and the universe
#'
#' With $N$ genes in the universe, $K$ in the set, $n$ in the significant list
#' and $k$ in the overlap (eq. (29.1)):
#'
#' $$\Pr(X=k) = \frac{\binom{K}{k}\binom{N-K}{n-k}}{\binom{N}{n}},\qquad p = \Pr(X\ge k)$$
#'
#' The universe must be the genes that **could have been detected and tested**.
#' A larger $N$ lowers the expected overlap $nK/N$ and makes every overlap look
#' more surprising.
#'
#' **What this cell does.** Takes genes with $|t| > 2.1$ ($p < 0.05$) as the
#' list, and computes ORA [p-values](../../../docs/terms/p-value.md) with the correct universe (2,000 tested
#' genes) and with a genome-sized one (20,000). **Output:** a figure.

#+ ora
sig <- abs(tstat) > 2.1
ora_p <- function(N_univ) sapply(sets, function(s) phyper(sum(sig[s]) - 1, m, N_univ - m, sum(sig), lower.tail = FALSE))   # P(X >= k)
p_ok <- ora_p(G); p_big <- ora_p(20000)
show_plot("ora_universe", function() {
  barplot(rbind(-log10(p_ok), -log10(p_big)), beside = TRUE, names.arg = 1:nsets, col = rbind(colmap[kind], NA), xlab = "gene set",
          ylab = "-log10 ORA p", main = "A too-large universe makes everything look enriched")
  abline(h = -log10(0.05 / nsets), lty = 2, col = COL["blue"])
  legend("topright", c("universe = 2,000 tested genes", "universe = 20,000 genes", "Bonferroni over 20 sets"), fill = c("grey70", NA, NA),
         border = c("black", "black", NA), lty = c(NA, NA, 2), col = c(NA, NA, COL["blue"]), bty = "n", cex = 0.8)
}, width = 8, height = 3.8)

#' **What you see.** With the correct universe the two changed sets stand out.
#' With a 20,000-gene universe every set with a few significant genes looks
#' enriched, just from the arithmetic of (29.1).
#'

#' ### Example 2: A hypergeometric p-value
#'
#' **Goal.** $N = 100$ genes, a set of $K = 10$, a list of $n = 20$, and
#' an overlap of $k = 5$. Compute $p = \Pr(X \ge 5)$ (eq. (29.1)); what overlap
#' is expected by chance?

#+ example_2
N1 <- 100; K1 <- 10; n1 <- 20; k1 <- 5
cat(sprintf("expected overlap %.0f;  p = %.4f\n", n1 * K1 / N1, phyper(k1 - 1, K1, N1 - K1, n1, lower.tail = FALSE)))

#' **What you see.** Expected 2; $p = 0.0255$.
#'
#' **Why.** "sf(k - 1)" / "lower.tail = FALSE at k - 1" gives
#' $\Pr(X \ge k)$; forgetting the $-1$ gives $\Pr(X > k)$.
#'

#' ## 3. Correlation breaks the naive competitive test
#'
#' Two different nulls (eq. (29.2)-(29.3)):
#' $H_0^{\text{self}}$: no gene in the set is associated with the phenotype;
#' $H_0^{\text{comp}}$: genes in the set are no more associated than genes
#' outside it. A naive competitive test treats the set's $m$ statistics as
#' independent: $z = \sqrt m\,(\bar t_S - \bar t)/s_t$, with $\bar t_S$ the set's
#' mean $t$, $\bar t$ and $s_t$ the mean and SD over all genes. Correlation
#' inflates the [variance](../../../docs/terms/variance.md) of $\bar t_S$ by (eq. (29.5))
#'
#' $$\mathrm{VIF} = 1 + (m-1)\bar\rho$$
#'
#' where $\bar\rho$ is the mean inter-gene correlation; CAMERA divides by
#' $\sqrt{\mathrm{VIF}}$.
#'
#' **What this cell does.** 200 simulated studies with **no** real change. For
#' each, tests the 6 co-regulated sets and 12 independent sets with the naive
#' $z$ and the VIF-corrected $z$ (with $\bar\rho$ estimated within groups), and
#' records the false positive rate at 0.05. **Output:** a figure.

#+ vif
set_tests <- function(E_) {
  t_ <- apply(E_, 2, function(v) { a <- v[grp == 1]; b <- v[grp == 0]; (mean(a) - mean(b)) / sqrt((var(a) + var(b)) / 10) })
  mu_ <- mean(t_); sd_ <- sd(t_)
  t(sapply(sets, function(s) {
    z <- sqrt(m) * (mean(t_[s]) - mu_) / sd_
    r_ <- mean(sapply(0:1, function(g_) mean_corr(E_[grp == g_, s])))
    c(2 * pnorm(-abs(z)), 2 * pnorm(-abs(z) / sqrt(max(1, 1 + (m - 1) * r_))))
  }))
}
sims <- replicate(200, set_tests(simulate(shift = FALSE)))              # 20 x 2 x 200
fpr <- rbind("co-regulated sets" = apply(sims[3:8, , ] < 0.05, 2, mean),
             "independent sets" = apply(sims[9:20, , ] < 0.05, 2, mean))
show_plot("vif_correction", function() {
  barplot(t(fpr), beside = TRUE, col = COL[c("red", "blue")], ylab = "false positive rate (no real change)", main = "Co-regulated sets fool the naive test")
  abline(h = 0.05, lty = 2)
  legend("topright", c("naive competitive z", "VIF-corrected (29.5)"), fill = COL[c("red", "blue")], bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** For co-regulated sets the naive test rejects far more than
#' 5% of the time with nothing changed: their genes move together, so the set
#' mean varies much more than independence predicts. The VIF correction brings
#' the rate back towards 5%; for independent sets both are fine.
#'

#' ### Example 3: How much does correlation inflate the set statistic?
#'
#' **Goal.** A set of $m = 100$ genes has mean inter-gene correlation
#' 0.05. Compute the VIF (eq. (29.5)) and the inflation of the [test statistic](../../../docs/terms/test-statistic.md).

#+ example_3
m2 <- 100; rho2 <- 0.05
vif <- 1 + (m2 - 1) * rho2
cat(sprintf("VIF = %.2f;  z inflated %.2fx\n", vif, sqrt(vif)))

#' **What you see.** VIF 5.95; statistic inflated 2.44-fold.
#'
#' **Why.** A tiny average correlation matters because it multiplies
#' $m - 1$: the same design effect as in Module 01.
#'

#' ## 4. The GSEA running-sum enrichment score
#'
#' Rank all genes by $t$. Walk down the list; step up at each set member (by
#' $|r_j|^w/N_R$) and down at each non-member (by $1/(N - N_S)$). The
#' enrichment score is the largest excursion (eq. (29.4)):
#'
#' $$\mathrm{ES} = \max_i\Big|\sum_{g_j\in S, j\le i}\frac{|r_j|^w}{N_R} - \sum_{g_j\notin S, j\le i}\frac{1}{N - N_S}\Big|,\qquad N_R = \sum_{g_j\in S}|r_j|^w$$
#'
#' where $r_j$ is the statistic of the gene at rank $j$, $N$ the number of
#' genes, $N_S$ the set size and $w = 1$. Significance: permute sample labels.
#'
#' **What this cell does.** Draws the running sum for a changed set (1) and an
#' independent null set (15), with sample-permutation p-values (200
#' permutations). **Output:** a figure.

#+ gsea
running_sum <- function(t_, s, w = 1) {
  ord <- order(-t_); ins <- ord %in% s
  up <- ifelse(ins, abs(t_[ord])^w, 0); up <- up / sum(up); down <- ifelse(ins, 0, 1 / (length(t_) - length(s)))
  cumsum(up - down)
}
es <- function(t_, s) { rs <- running_sum(t_, s); rs[which.max(abs(rs))] }
fast_t <- function(E_, g) { a <- E_[g == 1, ]; b <- E_[g == 0, ]; (colMeans(a) - colMeans(b)) / sqrt((apply(a, 2, var) + apply(b, 2, var)) / 10) }
perm_p <- function(s, B = 200) {
  obs <- es(tstat, s); null <- replicate(B, es(fast_t(E, sample(grp)), s))
  (1 + sum(abs(null) >= abs(obs))) / (B + 1)
}
show_plot("gsea_running_sum", function() {
  par(mfrow = c(1, 2))
  for (k in c(1, 15)) {
    rs <- running_sum(tstat, sets[[k]]); pos <- which(order(-tstat) %in% sets[[k]])
    plot(rs, type = "l", col = if (k == 1) COL["red"] else COL["grey"], ylim = c(-0.5, 0.8), xlab = "gene rank (by t)", ylab = "running sum",
         main = sprintf("set %d: ES = %.2f, permutation p = %.3f", k, es(tstat, sets[[k]]), perm_p(sets[[k]])), cex.main = 0.9)
    segments(pos, -0.45, pos, -0.38, lwd = 0.5); abline(h = 0, lwd = 0.5)
  }
}, width = 11, height = 3.6)

#' **What you see.** For the changed set, members cluster at the top of the
#' ranking (ticks at the bottom) and the running sum climbs to a high peak; for
#' the null set the members are spread out and the sum wanders near 0. Sample
#' permutation keeps gene-gene correlation, so it gives a self-contained test
#' (29.2) that is valid for co-regulated sets.
#'

#' ### Example 4: The normalised score, the leading edge, and FDR below 0.25
#'
#' **Goal.** GSEA reports three more things per set. Compute them for all 20
#' sets from the same 100 label permutations.
#'
#' - The **[normalised enrichment score](../../../docs/terms/normalised-enrichment-score.md)** divides ES by the mean of the set's
#'   permutation ES values that have the same sign (eq. (29.6)), so sets with
#'   different sizes and correlation become comparable.
#' - The **FDR** compares each NES with the permutation NES of *all* sets
#'   (eq. (29.7)): the share of permutation NES at least as large, divided by
#'   the share of observed NES at least as large.
#' - The **leading edge** is the set's genes ranked before the peak of the
#'   running sum: the genes that drive the score.

#+ example_4
B <- 100
null_es <- t(replicate(B, { t_ <- fast_t(E, sample(grp)); sapply(sets, function(s) es(t_, s)) }))   # permutations x sets
observed <- sapply(sets, function(s) es(tstat, s))
pos_scale <- apply(null_es, 2, function(v) mean(v[v > 0]))
neg_scale <- apply(null_es, 2, function(v) -mean(v[v < 0]))
normalise <- function(v) ifelse(v >= 0, v / pos_scale, v / neg_scale)          # eq. (29.6)
nes <- normalise(observed)
null_nes <- t(apply(null_es, 1, normalise))
gsea_fdr <- function(x) {
  same <- if (x >= 0) null_nes[null_nes >= 0] else -null_nes[null_nes < 0]
  obs <- if (x >= 0) nes[nes >= 0] else -nes[nes < 0]
  min(1, mean(same >= abs(x)) / mean(obs >= abs(x)))
}
table <- data.frame(set = 1:nsets, kind = kind, ES = observed, NES = nes, FDR = sapply(nes, gsea_fdr))
show_table(head(table[order(-table$NES), ], 6), digits = 3)
ord <- order(-tstat)
rs <- running_sum(tstat, sets[[1]])
members <- which(ord %in% sets[[1]])                                       # ranks of set-1 genes
leading <- ord[members[members <= which.max(rs)]]
cat(sprintf("set 1 leading edge: %d of 50 genes, %d of them among the 20 that shifted\n",
            length(leading), sum(leading %in% sets[[1]][1:20])))

#' **What you see.** The two changed sets have the largest NES and an FDR
#' near 0. A co-regulated null set has a raw ES almost as large, but its NES
#' is much smaller: its permutation ES values are wide, because its genes
#' move together, and eq. (29.6) divides by them. The best null sets reach FDR
#' values between about 0.15 and 0.5, so one of them can pass the common
#' "FDR below 0.25" rule. The leading edge of set 1 holds about half of its
#' 50 genes, including most of the 20 that truly shifted.
#'
#' **Why.** Subramanian et al. (2005) suggested FDR below 25% because
#' sample permutation with few samples has little power; it marks sets worth
#' a closer look, and accepts that about one in four is a false lead. Report
#' it as exploratory, not as a 5% claim, and list the leading-edge genes so
#' readers can see what drives each set.


#' ## 5. Detectability bias
#'
#' **What this cell does.** Gives each gene a length; long genes have more
#' reads and so less noise. Changes are placed at random, independent of
#' length. Plots the fraction of truly changed genes detected by length decile,
#' and the ORA p-value of a set made of the 50 longest genes. **Output:** a
#' figure.

#+ detect
len_g <- rlnorm(G, 8, 0.8); sd_g <- 1 / sqrt(len_g / median(len_g))                  # longer gene, less noise
true_de <- runif(G) < 0.1
E5 <- sweep(matrix(rnorm(n * G), n), 2, sd_g, "*") + outer(grp, ifelse(true_de, 0.8, 0))
t5 <- fast_t(E5, grp); sig5 <- abs(t5) > 2.1
dec <- findInterval(len_g, quantile(len_g, seq(0.1, 0.9, 0.1)))
det <- sapply(0:9, function(d) mean(sig5[true_de & dec == d]))
longest <- order(-len_g)[1:50]
p_long <- phyper(sum(sig5[longest]) - 1, 50, G - 50, sum(sig5), lower.tail = FALSE)
show_plot("detectability", function() {
  plot(1:10, det, type = "o", pch = 19, col = COL["purple"], xlab = "gene length decile (short to long)", ylab = "fraction of true changes detected",
       main = sprintf("Long genes are easier to detect; 'longest 50' set ORA p = %.1e", p_long), cex.main = 0.85)
}, width = 6.5, height = 3.8)
cat(sprintf("true change rate: longest-50 set %.2f, all genes %.2f\n", mean(true_de[longest]), mean(true_de)))

#' **What you see.** Power rises steeply with gene length, so a set of long
#' genes collects more significant genes and can look "enriched" although its
#' true change rate is the same as everyone else's. Tools such as `goseq`
#' correct ORA for this.
#'

#' ## What to take away
#'
#' 1. The universe for ORA is the tested, detectable genes.
#' 2. Know which null you test: self-contained (permute samples) or competitive
#'    (permute genes, with a correlation correction such as CAMERA).
#' 3. Inter-gene correlation inflates naive set statistics by the VIF (29.5).
#' 4. Prefer rank-based methods over thresholded lists; correct for
#'    detectability; collapse redundant sets.
#'
#' **Next:** [Applied 30](30_networks_and_multiomics.nb.html).
