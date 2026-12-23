#' ---
#' title: "Applied 24 - Genome-wide association studies"
#' output: html_notebook
#' ---
#'

#' # Applied 24: Genome-wide association studies
#'
#' **Curriculum link:** Topic 24, equations (24.1)-(24.9)
#' ([Topic 24](../../../docs/topics/topic-24-genotypes-gwas-and-statistical-genetics.md))
#' **Core modules used:** 08 (many tests), 12 (regression), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 31 (honest prediction), 32 ([confounders](../../../docs/terms/confounder.md)).
#'
#' **Reading order:** step 53 of 74, about 90 minutes.
#' **Next:** [Module 53 An EWAS, start to finish](53_ewas_start_to_finish.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 23 patients and controls differed in their mixture of blood cells, and hundreds of [CpGs](../../../docs/terms/cpg.md) looked like disease CpGs. The trap was a hidden third variable. In genetics there is a hidden third variable too: **ancestry**.
#'
#' Here is a real case. Campbell et al. (2005) compared tall and short people of European origin in the USA. A variant in the lactase gene, which helps adults to digest milk, was strongly associated with height ($p < 10^{-6}$). But this variant is frequent in some parts of Europe and
#' rare in others, and height differs across Europe too. When people with the same origin were compared, most of the association was gone. The gene does not make people tall.
#'
#' A genome-wide association study (**[GWAS](../../../docs/terms/gwas.md)**) tests hundreds of thousands of variants or more. We simulate one, fall into this trap, and get out again.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [genotypes](../../../docs/terms/genotype.md) as numbers, and a check for errors, eq. (24.2) | [chi-square](../../../docs/terms/chi-square-distribution.md) by hand |
#' | one regression per variant, eq. (24.1) | matrix products |
#' | a threshold for a million tests, eq. (24.5); inflation, eq. (24.4) | QQ plot |
#' | correcting for ancestry | `decompose$pca` |
#' | why hits come in groups, eq. (24.6) | [correlation](../../../docs/terms/correlation.md) between variants |
#' | scores for persons, eq. (24.8) | training and new people |
#' | rare variants, eq. (24.7) | shuffling |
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
decompose <- course$library("decompose")

course$setup("24_gwas_association")
set.seed(24)

#' ## 1. Genotypes
#'
#' At most places in the genome all people have the same letter. At a **[SNP](../../../docs/terms/snp.md)** there are two versions ([alleles](../../../docs/terms/allele.md)), say A and G. Everybody has two copies of the genome, so a person has 0, 1 or 2 copies of G. This number is the **genotype**. If the frequency of G is $p$ and people mix freely,
#' we expect the Hardy-Weinberg shares:
#'
#' $$P(0) = (1-p)^2, \qquad P(1) = 2p(1-p), \qquad P(2) = p^2$$
#'

#' ### Example 1: How many people have two copies?
#'
#' **Goal.** 1,000 people, and G has the frequency 0.3. How many people have 0, 1 and 2 copies?
#'

#+ example_1
p <- 0.3
print(round(1000 * c((1 - p)^2, 2 * p * (1 - p), p^2)))

#' **What you see.** 490, 420 and 90.
#'
#' Now our study: 2,000 people, 1,000 from each of two ancestry groups, and 3,000 SNPs. The allele frequencies differ a little between the groups. SNPs that are close to each other are inherited together. So neighbours are correlated, which is called **[linkage disequilibrium](../../../docs/terms/linkage-disequilibrium.md)** (LD). We
#' simulate it in blocks of 10 SNPs.
#'

#+ ld_blocks
people <- 2000
snps <- 3000
block <- 10
ancestry <- rep(0:1, each = people / 2)
middle <- stats::runif(snps, 0.1, 0.9)
frequency <- pmin(pmax(rbind(middle, middle) + stats::rnorm(2 * snps, 0, 0.08), 0.03), 0.97)       # one row per group

one_copy <- function() {                                                                        # one copy of the genome for each person
  z <- matrix(stats::rnorm(people * snps), people)
  for (k in setdiff(1:snps, seq(1, snps, by = block))) {
    z[, k] <- 0.9 * z[, k - 1] + sqrt(1 - 0.81) * z[, k]                                        # like the neighbour in the same block
  }
  (stats::pnorm(z) < frequency[ancestry + 1, ]) + 0
}
genotype <- one_copy() + one_copy()                                                             # 0, 1 or 2

course$show_plot("ld_blocks", function() {
  plots$heatmap(stats::cor(genotype[, 1:40])^2, colours = c("#fff5f0", "#fb6a4a", "#67000d"), zlim = c(0, 1), main = "40 neighbouring SNPs", key_label = "r squared")
}, width = 6, height = 5)

#' **What you see.** Blocks along the diagonal. Inside a block, one SNP tells you a lot about its neighbours. This will matter in section 5.
#'

#' ### Example 2: LD by hand
#'
#' **Goal.** Allele A has frequency 0.6 and allele B, at a SNP nearby, 0.3. On 25% of all chromosomes both occur together. How strong is the LD (eq. (24.6))?
#'
#' $$D = p_{AB} - p_A\,p_B, \qquad r^2 = \frac{D^2}{p_A(1-p_A)\,p_B(1-p_B)}$$
#'

#+ example_2
p_a <- 0.6
p_b <- 0.3
p_ab <- 0.25
d <- p_ab - p_a * p_b
cat(sprintf("D = %.2f, r squared = %.3f\n", d, d^2 / (p_a * (1 - p_a) * p_b * (1 - p_b))))

#' **What you see.** $D = 0.07$: together more often than by chance, which would be $0.6\times0.3 = 0.18$. But $r^2 = 0.097$ is low. One SNP is a poor replacement for the other.
#'

#' ## 2. First clean the data
#'
#' The machine makes errors. A typical one: some people with genotype 1 are read as 0. Then there are too few 1s, and the Hardy-Weinberg shares do not fit. We test this with a chi-square statistic (eq. (24.2)):
#'
#' $$X^2 = \sum_{k=0}^{2} \frac{(O_k - E_k)^2}{E_k} \sim \chi^2_1$$
#'
#' where $O_k$ is the observed number of people with genotype $k$ and $E_k$ the expected number. We spoil 15 SNPs and see if the test finds them.
#'

#+ hardy_weinberg
spoiled <- sample(snps, 15)
for (j in spoiled) {
  ones <- which(genotype[, j] == 1)
  genotype[sample(ones, floor(0.3 * length(ones))), j] <- 0                                     # 30% of the 1s are read as 0
}

hardy_weinberg_p <- function(g) {
  observed <- sapply(0:2, function(k) colSums(g == k))
  p <- colMeans(g) / 2
  expected <- nrow(g) * cbind((1 - p)^2, 2 * p * (1 - p), p^2)
  stats::pchisq(rowSums((observed - expected)^2 / expected), 1, lower.tail = FALSE)
}

qq_plot <- function(p, title, marked = integer(0)) {
  order <- order(p)
  expected <- -log10((seq_along(p) - 0.5) / length(p))
  graphics::plot(expected, -log10(p[order]), pch = 19, cex = 0.5, col = plots$PALETTE[ifelse(order %in% marked, "red", "grey")], xlab = "expected -log10(p)", ylab = "observed -log10(p)", main = title)
  graphics::abline(0, 1, lty = 2)
}

one_group <- hardy_weinberg_p(genotype[ancestry == 0, ])
within <- pmin(one_group, hardy_weinberg_p(genotype[ancestry == 1, ]))
together <- hardy_weinberg_p(genotype)
course$show_plot("hardy_weinberg", function() {
  graphics::par(mfrow = c(1, 2))
  qq_plot(one_group, "one ancestry group", spoiled)
  qq_plot(together, "both groups together", spoiled)
}, width = 12, height = 4.4)

good <- within > 1e-6
cat(sprintf("removed %d SNPs, %d of them spoiled\n", sum(!good), sum(!good[spoiled])))
cat(sprintf("good SNPs with p < 0.01, one group: %.1f%%, together: %.1f%%\n", 100 * mean(one_group[-spoiled] < 0.01), 100 * mean(together[-spoiled] < 0.01)))

#' **What you see.** Left: the spoiled SNPs (red) stand out, and all others follow the diagonal. Right: with both groups together also good SNPs move away from the line.
#'
#' **Why.** Mix two groups with different allele frequencies, and there are fewer people with genotype 1 than expected, without any error. So test within one ancestry group. In a study of patients and controls, test in the controls, because a real effect can also change the shares in
#' patients. For real data use the exact test; the chi-square version gives too many false alarms for rare alleles (Wigginton et al. 2005). Anderson et al. (2010) describe the other checks: missing values, sex, relatives, sample swaps.
#'

#' ## 3. The first scan
#'
#' Now the trait, for example height in standard units. Three SNPs have a clear effect of 0.35 per copy, 60 others a tiny one. And there is one more difference, which has nothing to do with genes: the second group is 0.8 higher, for example because of a different diet.
#'
#' For each SNP we fit the additive model (eq. (24.1)):
#'
#' $$\mathbb{E}[y_i] = \beta_0 + \beta_g\, g_i + \mathbf{z}_i^\top\boldsymbol{\gamma}$$
#'
#' where $y_i$ is the trait of person $i$, $g_i$ the genotype, $\beta_g$ the effect per copy, and $\mathbf{z}_i$ other variables. In the first scan there are none.
#'
#' **Which threshold?** With a million tests, 5% false alarms would be 50,000 hits. Pe'er et al. (2008) estimated that the common variants in Europeans are worth about one million independent tests. [Bonferroni](../../../docs/terms/bonferroni-correction.md) gives (eq. (24.5)):
#'
#' $$\frac{0.05}{1{,}000{,}000} = 5\times10^{-8}$$
#'
#' They found about twice as many independent tests in African populations. So the threshold is not a law of nature.
#'

#+ first_scan
causal <- c(505, 1505, 2505)
tiny <- sample(setdiff(1:snps, unlist(lapply(causal, function(c) (c - 5):(c + 5)))), 60)
effect <- numeric(snps)
effect[causal] <- 0.35
effect[tiny] <- stats::rnorm(60, 0, 0.05)
trait <- drop(scale(genotype, scale = FALSE) %*% effect) + 0.8 * ancestry + stats::rnorm(people)

# One regression per SNP; z holds other variables. Works with the residuals after z (Module 12).
scan <- function(g, y, z = NULL) {
  columns <- cbind(rep(1, length(y)), z)
  q <- qr.Q(qr(columns))
  g <- g - q %*% crossprod(q, g)
  y <- drop(y - q %*% crossprod(q, y))
  size <- colSums(g^2)
  beta <- drop(crossprod(g, y)) / size
  df <- length(y) - ncol(columns) - 1
  t <- beta / sqrt((sum(y^2) - beta^2 * size) / df / size)
  data.frame(effect = beta, t = t, p = 2 * stats::pt(-abs(t), df))
}

position <- which(good)
block_of <- function(j) (j - 1) %/% block
near_causal <- block_of(position) %in% block_of(c(causal, tiny))                                # in the block of a SNP with an effect
g <- genotype[, good]

manhattan <- function(p, title) {
  graphics::plot(position, -log10(p), pch = 19, cex = 0.4, col = plots$PALETTE[c("blue", "grey")][(position %/% 500) %% 2 + 1], ylim = c(-1.5, max(-log10(p))), xlab = "position of the SNP (orange: the three clear effects)", ylab = "-log10(p)", main = title)
  graphics::abline(h = -log10(5e-8), lty = 2, col = plots$PALETTE[["red"]])
  graphics::points(causal, rep(-1, 3), pch = 17, cex = 1.3, col = plots$PALETTE[["orange"]])
}

report <- function(result, name) {
  hits <- result$p < 5e-8
  cat(sprintf("%s: %d hits, %d of them in blocks without any effect\n", name, sum(hits), sum(hits & !near_causal)))
  cat(sprintf("    lambda = %.2f\n", stats::median(result$t^2) / 0.4549))
}

first <- scan(g, trait)
report(first, "first scan")
course$show_plot("first_scan", function() {
  graphics::layout(matrix(1:2, 1), widths = c(2, 1))
  manhattan(first$p, "First scan")
  qq_plot(first$p, "QQ plot")
}, width = 14, height = 4.4)

#' **What you see.** Hits all over the genome. Most lie in blocks where no SNP has any effect. The QQ plot leaves the diagonal right at the beginning. With a few real effects, only the last points on the right should leave it.
#'
#' One number for this is the **genomic inflation factor** (eq. (24.4)), an idea of Devlin and Roeder (1999):
#'
#' $$\lambda = \frac{\text{median of the observed } t^2}{0.4549}$$
#'
#' 0.4549 is the median of the chi-square distribution with 1 degree of freedom, the value we expect if nothing happens. So $\lambda$ should be near 1.
#'

#' ## 4. Correct for ancestry
#'
#' Why does this happen? The second group is higher because of its diet. A SNP that is more frequent in the second group is then more frequent in tall people. Ancestry is a confounder (Module 32). But we usually do not know the diet, and people do not know their exact ancestry.
#'
#' The genotypes themselves know it. Price et al. (2006) computed the principal components of all SNPs (Module 17) and put the first ones into the model. Neighbouring SNPs say almost the same, so every third SNP is enough. We take 10 components.
#'

#+ second_scan
components <- decompose$pca(g[, seq(1, ncol(g), by = 3)], scale = TRUE)$scores[, 1:10]
second <- scan(g, trait, components)
report(second, "with 10 components")
report(scan(g, trait, ancestry), "with the true ancestry (known only in a simulation)")

course$show_plot("second_scan", function() {
  graphics::layout(matrix(1:3, 1), widths = c(1, 2, 1))
  graphics::plot(components[, 1:2], pch = 19, cex = 0.4, col = plots$PALETTE[c("blue", "red")][ancestry + 1], xlab = "PC1", ylab = "PC2", main = "Every point is a person")
  manhattan(second$p, "Second scan, with 10 components")
  qq_plot(second$p, "QQ plot")
}, width = 17, height = 4.8)

#' **What you see.** The first component separates the two groups, although nobody told the program about them. In the second scan the false towers are gone, and the three true ones are left. $\lambda$ falls to a value a little above 1.
#'
#' Is the rest still ancestry? No. With the true ancestry in the model $\lambda$ is about the same. The rest comes from the 60 tiny effects, which are real, and from chance, because our genome is so small. In large studies many small effects raise $\lambda$ without any error (Yang et al. 2011). LD score regression tells the two reasons apart
#' (Bulik-Sullivan et al. 2015; Module 43).
#'
#' Relatives in the study need more than components: a [mixed model](../../../docs/terms/mixed-model.md) in which related people have correlated [random effects](../../../docs/terms/fixed-and-random-effects.md) (eq. (24.3)).
#'

#' ### Example 3: Inflation by hand
#'
#' **Goal.** A study reports a median $t^2$ of 0.52. How large is $\lambda$?
#'

#+ example_3
cat(sprintf("lambda = %.2f\n", 0.52 / stats::qchisq(0.5, 1)))

#' **What you see.** 1.14. The authors should explain where this comes from.
#'

#' ## 5. Hits come in groups
#'
#' We look closely at one of the towers. Each point is a SNP. The colour shows the LD with the best SNP.
#'

#+ one_tower
window <- which(abs(position - 1505) <= 30)
best <- window[which.min(second$p[window])]
ld <- drop(stats::cor(g[, best], g[, window]))^2

course$show_plot("one_tower", function() {
  colours <- grDevices::hcl.colors(20, "viridis", rev = TRUE)
  graphics::plot(position[window], -log10(second$p[window]), pch = 19, cex = 1.3, col = colours[pmax(1, ceiling(20 * ld))], xlab = "position of the SNP", ylab = "-log10(p)")
  graphics::abline(v = 1505, lty = 3, lwd = 2, col = plots$PALETTE[["orange"]])
  graphics::abline(h = -log10(5e-8), lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topright", bty = "n", pch = c(19, 19, 19, NA), lty = c(NA, NA, NA, 3), lwd = 2, col = c(colours[c(20, 10, 1)], plots$PALETTE[["orange"]]), legend = c("r squared 1 with the best SNP", "r squared 0.5", "r squared 0", "the SNP with the effect"))
}, width = 9, height = 4.6)

clump <- function(p, limit = 5e-8, r2 = 0.1) {
  waiting <- order(p)[seq_len(sum(p < limit))]
  leads <- integer(0)
  while (length(waiting) > 0) {
    lead <- waiting[1]
    leads <- c(leads, lead)
    waiting <- waiting[drop(stats::cor(g[, lead], g[, waiting, drop = FALSE]))^2 <= r2]
  }
  leads
}
cat(sprintf("%d hits, %d independent signals at %s\n", sum(second$p < 5e-8), length(clump(second$p)), paste(sort(position[clump(second$p)]), collapse = ", ")))

#' **What you see.** Only one SNP has an effect, but its neighbours are significant too, because they travel with it. **Clumping** takes the best SNP, removes all SNPs in LD with it, and goes on with the next one. So many hits become a few signals. If one tower leaves two signals, test the second SNP again with the first one in the model.
#'
#' The best SNP is not always the true one. By chance a neighbour can win. [Fine-mapping](../../../docs/terms/fine-mapping-and-credible-set.md) asks which SNPs of a tower could be the cause (Schaid et al. 2018; Module 43).
#'

#' ## 6. A score for each person
#'
#' A **[polygenic score](../../../docs/terms/polygenic-score.md)** adds up the effects over many SNPs (eq. (24.8)):
#'
#' $$\text{score}_i = \sum_j \hat\beta_j\, g_{ij}$$
#'
#' where $\hat\beta_j$ is the estimated effect of SNP $j$. How well does it predict the trait? We take SNPs with $p < 10^{-4}$ and measure $R^2$ (the squared correlation with the trait, after the components). There are three ways to do it, and two are wrong. We repeat each one for 20 random splits of the people.
#'

#+ polygenic_score
q <- qr.Q(qr(cbind(1, components)))
g_clean <- g - q %*% crossprod(q, g)
trait_clean <- drop(trait - q %*% crossprod(q, trait))

score_r2 <- function(train, test) {
  result <- scan(g_clean[train, ], trait_clean[train])
  chosen <- result$p < 1e-4
  score <- g_clean[test, chosen, drop = FALSE] %*% result$effect[chosen]
  drop(stats::cor(score, trait_clean[test]))^2
}

rows <- replicate(20, {
  half <- sample(people) <= people / 2
  c(score_r2(half, half), score_r2(rep(TRUE, people), !half), score_r2(half, !half))
})
r2 <- data.frame(R_squared = rowMeans(rows), row.names = c("same people", "GWAS included the test people", "new people"))
course$show_table(r2, digits = 3)

course$show_plot("polygenic_score", function() {
  graphics::par(mar = c(4.5, 14, 1, 1))
  graphics::barplot(rev(r2$R_squared), names.arg = rev(rownames(r2)), horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("blue", "orange", "red")], xlab = "R squared of the score")
}, width = 8, height = 3.2)

#' **What you see.** The score looks best in the people it was made from. If the test people were a part of the GWAS, the result is too good as well. Only new people give the honest number. This is the [leakage](../../../docs/terms/data-leakage.md) of Module 31, and Wray et al. (2013) describe it as a common mistake with polygenic scores.
#'
#' A second limit: a score works best in people with the same ancestry as in the GWAS. Martin et al. (2019) report that the scores available at that time were several times more accurate in people of European ancestry than in others, because most studies were done there.
#'

#' ## 7. Rare variants
#'
#' Some variants are so rare that only a few people of 2,000 have them. One by one we have no chance to find their effect. So we test all rare variants of a gene together. There are two ideas:
#'
#' - **Burden test:** count the rare variants of each person and use this number in a regression. Good if all of them push in the same direction.
#' - **SKAT** (Wu et al. 2011): for each variant $j$ compute the score $S_j = \sum_i g_{ij}(y_i - \hat\mu_i)$, where $\hat\mu_i$ is the prediction without the gene. Then add up the squares (eq. (24.7)): $Q = \sum_j w_j S_j^2$, with weights $w_j$. Squares cannot cancel.
#'

#' ### Example 4: Which test for which gene?
#'
#' **Goal.** A gene has 10 rare variants with frequency 0.3%. In the first case all of them raise the trait. In the second case half of them raise it and half lower it. How often does each test find the gene? We get the [p-values](../../../docs/terms/p-value.md) by shuffling the trait, and take $w_j = 1$.
#'

#+ rare_variants
gene_tests <- function(effects, shuffles = 200) {
  rare <- matrix(stats::rbinom(people * 10, 2, 0.003), people)
  y <- drop(rare %*% effects) + stats::rnorm(people)
  shuffled <- cbind(y, replicate(shuffles, sample(y)))                                          # the first column is the real one
  scores <- crossprod(scale(rare, scale = FALSE), shuffled)                                     # one S for each variant and column
  statistics <- list(burden = colSums(scores)^2, SKAT = colSums(scores^2))
  sapply(statistics, function(value) mean(value >= value[1]))
}

signs <- list("no effect" = numeric(10), "all raise the trait" = rep(0.4, 10), "half raise, half lower" = rep(c(0.7, -0.7), each = 5))
rare_table <- t(sapply(signs, function(e) rowMeans(replicate(200, gene_tests(e)) < 0.05)))
course$show_table(as.data.frame(rare_table), digits = 2)

course$show_plot("rare_variants", function() {
  graphics::par(mar = c(4.5, 12.5, 1, 1))
  graphics::barplot(t(rare_table[3:1, 2:1]), beside = TRUE, horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("blue", "orange")], xlim = c(0, 1.3), xlab = "share of studies with p < 0.05")
  graphics::abline(v = 0.05, lty = 2)
  graphics::legend("topright", bty = "n", fill = plots$PALETTE[c("orange", "blue")], border = NA, legend = c("burden", "SKAT"))
}, width = 8, height = 3.8)

#' **What you see.** Without an effect both tests stay near 5%. If all variants raise the trait, the burden test is better. If the directions are mixed, the effects cancel in the burden test, and it sees almost nothing. SKAT still works.
#'

#' ## 8. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | raw genotypes | remove SNPs and people with many missing values, SNPs that fail Hardy-Weinberg within one group, sample swaps (Anderson et al. 2010; Marees et al. 2018 give a tutorial with scripts) |
#' | people from different places | components of the genotypes in the model; look at $\lambda$ and the QQ plot |
#' | relatives | mixed model |
#' | common variants | threshold $5\times10^{-8}$ |
#' | many hits in one place | clump, then fine-map before you name a gene |
#' | rare variants | tests per gene |
#' | a polygenic score | test it in new people, and report the ancestry of both groups |
#' | "does X cause Y?" | variants as natural experiments ([Mendelian randomisation](../../../docs/terms/instrumental-variable-and-mendelian-randomisation.md)), Module 56 |
#'

#' ### Example 5: From variants to a cause
#'
#' **Goal.** Three independent SNPs change the cholesterol level by 0.10, 0.20 and 0.15. The same SNPs change a disease score by 0.05, 0.09 and 0.08, each with [standard error](../../../docs/terms/standard-error.md) 0.02. How much does cholesterol change the score? The usual estimate weights the SNPs by their precision (eq. (24.9); Burgess et al. 2013):
#'
#' $$\hat\beta = \frac{\sum_j \hat\beta_{Xj}\,\hat\beta_{Yj}/\sigma_{Yj}^2}{\sum_j \hat\beta_{Xj}^2/\sigma_{Yj}^2}$$
#'

#+ example_5
on_x <- c(0.10, 0.20, 0.15)
on_y <- c(0.05, 0.09, 0.08)
cat(sprintf("estimate %.2f\n", sum(on_x * on_y / 0.02^2) / sum(on_x^2 / 0.02^2)))

#' **What you see.** About 0.48 per unit.
#'
#' **Why it can fail.** The estimate is right only if the SNPs act on the disease *through* cholesterol and in no other way. The data cannot prove this. Bowden et al. (2015) give a check (MR-Egger) that can discover some violations.
#'

#' ## What to take away
#'
#' 1. A genotype is a number: 0, 1 or 2.
#' 2. Check for errors first. Hardy-Weinberg within one ancestry group finds many of them.
#' 3. Ancestry is the great confounder. Principal components of the genotypes remove it.
#' 4. $5\times10^{-8}$ is Bonferroni for a million independent tests.
#' 5. A tower of hits is usually one signal. The best SNP need not be the cause.
#' 6. Test a score in new people.
#'
#' ## Sources
#'
#' - Anderson CA, et al. (2010). Data quality control in genetic case-control association studies. *Nature Protocols* 5(9):1564-1573. [doi](https://doi.org/10.1038/nprot.2010.116)
#' - Bowden J, Davey Smith G, Burgess S (2015). Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *International Journal of Epidemiology* 44(2):512-525. [doi](https://doi.org/10.1093/ije/dyv080)
#' - Bulik-Sullivan BK, et al. (2015). LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nature Genetics* 47(3):291-295. [doi](https://doi.org/10.1038/ng.3211)
#' - Burgess S, Butterworth A, Thompson SG (2013). Mendelian randomization analysis with multiple genetic variants using summarized data. *Genetic Epidemiology* 37(7):658-665. [doi](https://doi.org/10.1002/gepi.21758)
#' - Campbell CD, et al. (2005). Demonstrating stratification in a European American population. *Nature Genetics* 37(8):868-872. [doi](https://doi.org/10.1038/ng1607)
#' - Devlin B, Roeder K (1999). Genomic control for association studies. *Biometrics* 55(4):997-1004. [doi](https://doi.org/10.1111/j.0006-341X.1999.00997.x)
#' - Marees AT, et al. (2018). A tutorial on conducting genome-wide association studies: quality control and statistical analysis. *International Journal of Methods in Psychiatric Research* 27(2):e1608. [doi](https://doi.org/10.1002/mpr.1608)
#' - Martin AR, et al. (2019). Clinical use of current polygenic risk scores may exacerbate health disparities. *Nature Genetics* 51(4):584-591. [doi](https://doi.org/10.1038/s41588-019-0379-x)
#' - Pe'er I, Yelensky R, Altshuler D, Daly MJ (2008). Estimation of the multiple testing burden for genomewide association studies of nearly all common variants. *Genetic Epidemiology* 32(4):381-385. [doi](https://doi.org/10.1002/gepi.20303)
#' - Price AL, et al. (2006). Principal components analysis corrects for stratification in genome-wide association studies. *Nature Genetics* 38(8):904-909. [doi](https://doi.org/10.1038/ng1847)
#' - Schaid DJ, Chen W, Larson NB (2018). From genome-wide associations to candidate causal variants by statistical fine-mapping. *Nature Reviews Genetics* 19(8):491-504. [doi](https://doi.org/10.1038/s41576-018-0016-z)
#' - Wigginton JE, Cutler DJ, Abecasis GR (2005). A note on exact tests of Hardy-Weinberg equilibrium. *American Journal of Human Genetics* 76(5):887-893. [doi](https://doi.org/10.1086/429864)
#' - Wray NR, et al. (2013). Pitfalls of predicting complex traits from SNPs. *Nature Reviews Genetics* 14(7):507-515. [doi](https://doi.org/10.1038/nrg3457)
#' - Wu MC, et al. (2011). Rare-variant association testing for sequencing data with the sequence kernel association test. *American Journal of Human Genetics* 89(1):82-93. [doi](https://doi.org/10.1016/j.ajhg.2011.05.029)
#' - Yang J, et al. (2011). Genomic inflation factors under polygenic inheritance. *European Journal of Human Genetics* 19(7):807-812. [doi](https://doi.org/10.1038/ejhg.2011.39)
#'
#' **Next:** [Module 53 An EWAS, start to finish](53_ewas_start_to_finish.nb.html).
#'
