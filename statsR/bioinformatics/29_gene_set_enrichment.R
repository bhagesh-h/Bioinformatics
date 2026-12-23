#' ---
#' title: "Applied 29 - [Gene sets](../../../docs/terms/gene-set-and-enrichment.md): from a list of genes to a story"
#' output: html_notebook
#' ---
#'

#' # Applied 29: Gene sets: from a list of genes to a story
#'
#' **Curriculum link:** Topic 29, equations (29.1)-(29.7)
#' ([Topic 29](../../../docs/topics/topic-29-functional-enrichment-and-pathway-statistics.md))
#' **Core modules used:** 07 ([permutation tests](../../../docs/terms/permutation-test.md)), 08 (many tests), 01 ([design effect](../../../docs/terms/design-effect.md)), 11 (2 x 2 tables).
#'
#' **Reading order:** step 62 of 72, about 75 minutes.
#' **Next:** [Applied 30 Networks and multivariate integration](30_networks_and_multiomics.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 20 ended with a list of genes that differ. A list of 300 names is hard to read. So we ask: do these genes have something in common? People have collected **gene sets**: genes of one pathway, or genes with one function (the Gene Ontology, Ashburner et al. 2000).
#'
#' There is a second reason. Mootha et al. (2003) compared the muscles of people with and without diabetes. The differences of single genes were subtle. But the genes for burning sugar and fat with oxygen (oxidative phosphorylation) were *all together* a little lower. Only the set showed it.
#'
#' It is easy to do this wrong. Wijesooriya et al. (2022) read 186 papers with such an analysis. In 95% of those that used the simplest method (section 1), the comparison list was wrong or not described. 43% of the analyses did not correct for many tests.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | is the overlap larger than by chance? eq. (29.1) | `stats::phyper` |
#' | many small changes, eq. (29.3) | the average t value of a set |
#' | genes that move together, eq. (29.5) | the [variance inflation factor](../../../docs/terms/variance-inflation-factor.md) |
#' | two different questions, eqs. (29.2)-(29.3) | shuffling samples or genes |
#' | GSEA, eqs. (29.4), (29.6), (29.7) | a running sum |
#' | long genes and overlapping sets | two traps |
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

course$setup("29_gene_set_enrichment")
set.seed(29)

#' ## 1. Is the overlap larger than by chance?
#'
#' We simulate 2000 genes in 10 treated and 10 untreated samples. There are 20 gene sets with 50 genes each:
#'
#' - **Set 1:** all 50 genes rise, but only a little (0.5 SD).
#' - **Set 2:** 15 genes rise strongly (2.2 SD), the other 35 do nothing.
#' - **Sets 3 to 8:** nothing changes, but the genes of a set move together from sample to sample ([correlation](../../../docs/terms/correlation.md) 0.3), as genes of a pathway do.
#' - **Sets 9 to 20:** nothing changes, and the genes are independent.
#'
#' The other 1000 genes belong to no set. None of them changes.
#'

#+ experiment
number <- 2000
size <- 50
treated <- rep(0:1, each = 10)
member <- t(sapply(1:20, function(k) (seq_len(number) - 1) %/% size + 1 == k))           # sets x genes
kinds <- c("set 1: many small", "set 2: few strong", rep("moves together", 6), rep("independent", 12))

experiment <- function(change = TRUE, together = 0.3) {
  data <- matrix(stats::rnorm(20 * number), 20)
  for (k in 3:8) data[, member[k, ]] <- sqrt(together) * stats::rnorm(20) + sqrt(1 - together) * data[, member[k, ]]
  if (change) {
    data[11:20, 1:50] <- data[11:20, 1:50] + 0.5
    data[11:20, 51:65] <- data[11:20, 51:65] + 2.2
  }
  data
}

t_values <- function(data, group) {
  a <- data[group == 1, ]
  b <- data[group == 0, ]
  variance <- function(x) colSums(sweep(x, 2, colMeans(x))^2) / 9
  (colMeans(a) - colMeans(b)) / sqrt((variance(a) + variance(b)) / 10)
}

data <- experiment()
t <- t_values(data, treated)
on_list <- stats::p.adjust(2 * stats::pt(-abs(t), 18), "BH") < 0.05
cat(sum(on_list), "genes on the list:", sum(on_list[1:50]), "from set 1,", sum(on_list[51:100]), "from set 2,", sum(on_list[101:number]), "others\n")

#' The simplest method is the **over-representation** test. It asks: if I draw my list at random, how often do I get at least this overlap? (eq. (29.1))
#'
#' $$p = \Pr(X \ge k) = \sum_{x \ge k} \frac{\binom{K}{x}\binom{N-K}{n-x}}{\binom{N}{n}}$$
#'
#' where $N$ is the number of genes in the **universe**, $K$ the size of the set, $n$ the length of the list and $k$ the overlap. This is Fisher's exact test (Module 11).
#'

#+ overlap_test
# Saved in the course library as biostat/genesets.R
# Chance of at least this overlap between a list and a set (eq. (29.1)); both are TRUE/FALSE per gene.
overlap_test <- function(on_list, in_set, universe = length(on_list)) {
  stats::phyper(sum(on_list & in_set) - 1, sum(in_set), universe - sum(in_set), sum(on_list), lower.tail = FALSE)
}

#' ### Example 1: The overlap by hand
#'
#' **Goal.** 100 genes were tested. The list has 20 genes, the set has 10, and 5 genes are in both. What overlap do we expect by chance, and how surprising is 5?
#'

#+ example_1
first <- 1:100 <= 20
second <- 1:100 > 15 & 1:100 <= 25
cat(sprintf("expected %.0f, found %d, p = %.3f\n", 20 * 10 / 100, sum(first & second), overlap_test(first, second)))
cat(sprintf("the same with a universe of 1000 genes: expected %.1f, p = %.0e\n", 20 * 10 / 1000, overlap_test(first, second, 1000)))

#' **What you see.** We expect 2 genes, so 5 is a little surprising: $p = 0.025$. With a universe of 1000 genes the same overlap looks like a sensation.
#'
#' **Why.** The universe is the list of genes that *could* have come on the list. Genes that were never measured, or are not active in this tissue, could not. If we count them, every overlap looks large. This was the most common error in the survey of Wijesooriya et al.
#'

#+ universe
# How often each set gets p < 0.05 when the list is all genes with p < 0.05.
called <- function(change, universe, studies = 200, cut = 0.05) {
  rowMeans(replicate(studies, {
    chosen <- abs(t_values(experiment(change), treated)) > stats::qt(0.975, 18)
    apply(member, 1, function(m) overlap_test(chosen, m, universe) < cut)
  }))
}

rates <- sapply(c("universe 2000" = 2000, "universe 20000" = 20000), function(u) tapply(called(TRUE, u), kinds, mean))
course$show_table(as.data.frame(rates), digits = 2)

#' **What you see.** The table shows how often each kind of set is called, in 200 studies. With the right universe the sets without a change are rarely called: 1% if the genes are independent, about 8% if they move together. With a universe of 20,000 genes more than half of them are called, although nothing happens in them.
#'

#' ## 2. Do not cut: use all genes
#'
#' A list has a hard border: a gene with $q = 0.049$ counts fully, one with 0.051 not at all. Many small changes, as in set 1, get lost. Better: take the $t$ value of *every* gene, and compare the average in the set with the average outside:
#'
#' $$z = \frac{\bar t_S - \bar t_{\text{rest}}}{s\sqrt{1/m + 1/(N-m)}}$$
#'
#' where $\bar t_S$ is the average $t$ in the set, $\bar t_{\text{rest}}$ the average outside, $s$ the SD of all $t$ values, $m$ the size of the set and $N$ the number of genes.
#'
#' But there is a catch: this formula assumes that the genes are independent of each other. We will check how often it is wrong when nothing changes.
#'
#' If the genes of a set move together, their average is much less certain. The [variance](../../../docs/terms/variance.md) is larger by the **variance inflation factor** (eq. (29.5)), our design effect from Module 01:
#'
#' $$\mathrm{VIF} = 1 + (m-1)\bar\rho$$
#'
#' where $\bar\rho$ is the average correlation between two genes of the set. CAMERA (Wu and Smyth 2012) estimates it from the data and puts it in the formula: $1/m$ becomes $\mathrm{VIF}/m$.
#'

#' ### Example 2: A tiny correlation
#'
#' **Goal.** A set has 100 genes with an average correlation of only 0.05. How much too large is the simple $z$?
#'

#+ example_2
vif <- 1 + (100 - 1) * 0.05
cat(sprintf("VIF %.2f, so z is %.1f times too large\n", vif, sqrt(vif)))

#' **What you see.** The variance is 6 times larger, and $z$ is 2.4 times too large.
#'
#' **Why.** The small correlation is multiplied by the 99 other genes.
#'

#+ set_test
# Saved in the course library as biostat/genesets.R
# Is the average t value in the set different from the rest? data: samples x genes, group: 0/1.
# With correct = TRUE the correlation between the genes is taken into account (eq. (29.5)).
# Returns the difference, the VIF and p.
set_test <- function(data, group, in_set, correct = TRUE) {
  n1 <- sum(group == 1)
  n0 <- sum(group == 0)
  m <- sum(in_set)
  means <- rbind(colMeans(data[group == 0, , drop = FALSE]), colMeans(data[group == 1, , drop = FALSE]))
  rest <- data - means[group + 1, ]
  sd <- sqrt(colSums(rest^2) / (n1 + n0 - 2))
  t <- (means[2, ] - means[1, ]) / (sd * sqrt(1 / n1 + 1 / n0))
  sums <- drop(rest[, in_set, drop = FALSE] %*% (1 / sd[in_set]))
  vif <- if (correct) sum(sums^2) / ((n1 + n0 - 2) * m) else 1
  difference <- mean(t[in_set]) - mean(t[!in_set])
  z <- difference / (stats::sd(t) * sqrt(vif / m + 1 / sum(!in_set)))
  list(difference = difference, vif = vif, p = 2 * stats::pt(-abs(z), n1 + n0 - 2))
}

#+ genes_move_together
set_rates <- function(change, studies = 100) {
  counts <- replicate(studies, {
    d <- experiment(change)
    chosen <- stats::p.adjust(2 * stats::pt(-abs(t_values(d, treated)), 18), "BH") < 0.05
    t(apply(member, 1, function(m) c("list of genes" = overlap_test(chosen, m), "simple z" = set_test(d, treated, m, FALSE)$p, "corrected z" = set_test(d, treated, m)$p) < 0.05))
  })
  apply(apply(counts, 1:2, mean), 2, function(column) tapply(column, kinds, mean))
}

values <- rbind(set_rates(FALSE)[c("independent", "moves together"), ], set_rates(TRUE)[c("set 1: many small", "set 2: few strong"), ])

course$show_plot("genes_move_together", function() {
  colours <- plots$PALETTE[c("grey", "red", "blue")]
  graphics::par(mar = c(4, 4.5, 1, 1))
  graphics::barplot(t(values), beside = TRUE, border = NA, col = colours, ylim = c(0, 1), names.arg = c("independent\n(no change)", "moves together\n(no change)", "set 1: many\nsmall changes", "set 2: few\nstrong changes"), ylab = "studies with p < 0.05", mgp = c(3, 1.6, 0))
  graphics::abline(h = 0.05, lty = 2)
  graphics::legend("topleft", bty = "n", fill = colours, border = NA, legend = colnames(values))
}, width = 8, height = 4.2)
print(round(values, 2))

#' **What you see.** The strict list (adjusted p below 0.05) never finds set 1. The average $t$ value always does. But look at the genes that move together: nothing changes in them, and still the simple $z$ calls them in about 6 of 10 studies. With the correction this falls to about 5%, and the two real sets are still found every time.
#'
#' Goeman and Buhlmann (2007) warned about this early: tests that treat genes as independent units can be "wildly" wrong. The overlap test from section 1 has the same problem in a weaker form (1% against 8%).
#'

#' ## 3. Two different questions
#'
#' There are two [null hypotheses](../../../docs/terms/null-and-alternative-hypothesis.md), and people mix them up:
#'
#' - **Self-contained** (eq. (29.2)): *no gene in this set changes*. Test: shuffle the **samples**.
#' - **Competitive** (eq. (29.3)): *the genes in this set do not change more than other genes*. Test: compare with the **other genes**.
#'
#' Imagine a strong drug that changes nearly every second gene a little, up or down, in the whole cell. We test the 12 independent sets with both questions. Our measure is the average of $t^2$, because it counts changes in both directions.
#'

#+ two_questions
two_questions <- function() {
  effect <- stats::rnorm(number) * (stats::runif(number) < 0.4)                          # 40% of all genes change, in all sets alike
  d <- matrix(stats::rnorm(20 * number), 20) + outer(treated, effect)
  per_set <- function(score) colMeans(matrix(score, size))[9:20]
  score <- t_values(d, treated)^2
  real <- per_set(score)
  samples <- replicate(99, per_set(t_values(d, sample(treated))^2))
  genes <- replicate(99, per_set(sample(score)))
  sapply(list(samples = samples, genes = genes), function(null) mean((1 + rowSums(null >= real)) / 100 <= 0.05))
}

answers <- rowMeans(replicate(30, two_questions()))
cat(sprintf("sets called: shuffling samples %.2f, shuffling genes %.2f\n", answers[["samples"]], answers[["genes"]]))

#' **What you see.** Shuffling the samples calls every set. Shuffling the genes calls about 5%. Both are right! Every set contains genes that change, but no set is special.
#'
#' So before you read "pathway X is significant", ask: compared with what? For a story about one pathway you usually want the second question. But shuffling genes also destroys their correlation (section 2), so use a corrected test such as CAMERA. ROAST (Wu et al. 2010) answers the first question also with very few samples.
#'

#' ## 4. GSEA: walking down the list
#'
#' Gene Set Enrichment Analysis (Subramanian et al. 2005) is the best known method. Sort all genes by $t$ and walk from the top to the bottom. At each gene of the set go up, at each other gene go down. If the set sits at the top, the sum climbs high at the start. The highest point is the **enrichment score** (eq. (29.4)):
#'
#' $$\mathrm{ES} = \max_i \text{ (by size) of } \sum_{g_j \in S,\, j \le i} \frac{|r_j|}{N_R} - \sum_{g_j \notin S,\, j \le i}\frac{1}{N - N_S}, \qquad N_R = \sum_{g_j \in S}|r_j|$$
#'
#' where $r_j$ is the $t$ value of the gene $g_j$ at place $j$, $S$ the set, $N_S$ its size and $N$ the number of genes. The genes of the set before the highest point are the **leading edge**. They carry the signal.
#'

#+ running_sums_function
# Saved in the course library as biostat/genesets.R
# The GSEA running sum (eq. (29.4), w = 1) of each set (columns); member: sets x genes, TRUE/FALSE.
running_sums <- function(score, member) {
  order <- order(-score)
  inside <- t(member[, order, drop = FALSE])
  up <- inside * abs(score[order])
  steps <- sweep(up, 2, colSums(up), "/") - sweep(!inside, 2, colSums(!inside), "/")
  apply(steps, 2, cumsum)
}

# The largest distance from zero of each running sum, with its sign.
enrichment_scores <- function(score, member) {
  apply(running_sums(score, member), 2, function(s) s[which.max(abs(s))])
}

#+ running_sums
sums <- running_sums(t, member)
order <- order(-t)
course$show_plot("running_sums", function() {
  graphics::par(mfrow = c(1, 3))
  shown <- c("set 1: many small changes" = 1, "set 2: few strong changes" = 2, "set 13: no change" = 13)
  for (i in 1:3) {
    graphics::plot(sums[, shown[i]], type = "l", lwd = 2, col = plots$PALETTE[c("red", "orange", "grey")][i], ylim = c(-0.62, 1), main = names(shown)[i], xlab = "place in the sorted list", ylab = "running sum")
    places <- which(member[shown[i], order])
    graphics::segments(places, -0.62, places, -0.5, lwd = 0.6)
    graphics::abline(h = 0, lwd = 0.8)
  }
}, width = 14, height = 4.2)

edge <- order[seq_len(which.max(sums[, 2]))]
edge <- edge[member[2, edge]]
cat("set 2: the leading edge has", length(edge), "genes;", sum(edge <= 65), "of the 15 changed genes are in it\n")

#' **What you see.** The black lines show where the genes of the set are. In set 1 all are moved a bit to the left, and the curve makes a wide hill. In set 2 some genes sit at the very top, and the curve starts steeply. In set 13 the lines are spread evenly.
#'
#' How high must the hill be? Shuffle the **samples** many times and compute all scores again. Then:
#'
#' - The **normalised score** [NES](../../../docs/terms/normalised-enrichment-score.md) (eq. (29.6)) divides the ES by the average of the set's shuffled scores with the same sign. So sets of different size and correlation can be compared.
#' - The **[FDR](../../../docs/terms/false-discovery-rate.md)** (eq. (29.7)) compares, for a value $\nu$, the part of the shuffled NES above $\nu$ with the part of the real NES above $\nu$.
#'

#+ nes
real <- enrichment_scores(t, member)
shuffled <- t(replicate(500, enrichment_scores(t_values(data, sample(treated)), member)))
up <- apply(shuffled, 2, function(column) mean(column[column > 0]))
down <- apply(shuffled, 2, function(column) -mean(column[column < 0]))
nes <- ifelse(real > 0, real / up, real / down)
nes_shuffled <- ifelse(shuffled > 0, sweep(shuffled, 2, up, "/"), sweep(shuffled, 2, down, "/"))

gsea_fdr <- function(value) {
  side <- sign(value)
  chance <- (side * nes_shuffled)[side * nes_shuffled > 0]
  seen <- (side * nes)[side * nes > 0]
  min(1, mean(chance >= abs(value)) / mean(seen >= abs(value)))
}

table <- data.frame(kind = kinds, ES = real, typical_shuffled_ES = ifelse(real > 0, up, -down), NES = nes, FDR = sapply(nes, gsea_fdr), row.names = paste("set", 1:20))
course$show_table(utils::head(table[order(-abs(table$NES)), ], 6), digits = 2)
cat("typical shuffled ES:\n")
print(round(tapply(up, kinds, mean), 2))

#' **What you see.** Set 2 and set 1 have the highest NES and an FDR of 0. Behind them come sets without any change. Some of these have a high ES or even a low FDR by chance, so one analysis is not a proof.
#'
#' The last line shows why we need the NES. For independent genes a typical shuffled ES is 0.26. For genes that move together it is above 0.4: they go up or down the list as a group. So the same hill means less for them.
#'
#' The authors of GSEA suggest to look at all sets with an FDR below 25%. This is a rule for *finding ideas*: one in four of them may be false. Do not sell it as proof.
#'

#' ## 5. Two traps: long genes and relatives
#'
#' **Long genes.** In RNA-seq a long gene gets more reads, so its change is easier to see. A set with many long genes then looks "enriched" in almost every study. We give each gene a length, and let 10% of all genes change, at random.
#'

#+ long_genes
length_of <- exp(stats::rnorm(number, 0, 0.8))                                           # relative to a typical gene
longest <- rank(-length_of) <= 50
fifth <- findInterval(length_of, stats::quantile(length_of, c(0.2, 0.4, 0.6, 0.8))) + 1

length_study <- function() {
  effect <- 1.0 * (stats::runif(number) < 0.1)
  noise <- sweep(matrix(stats::rnorm(20 * number), 20), 2, sqrt(length_of), "/")         # more reads, less noise
  chosen <- abs(t_values(noise + outer(treated, effect), treated)) > stats::qt(0.975, 18)
  c(overlap_test(chosen, longest) < 0.05, sapply(1:5, function(f) mean(chosen[fifth == f & effect > 0])))
}

many <- rowMeans(replicate(200, length_study()))
cat("changed genes that are found, from the shortest to the longest fifth:", round(many[-1], 2), "\n")
cat(sprintf("the set of the 50 longest genes is called in %.0f%% of the studies\n", 100 * many[1]))

#' **What you see.** Of the changed genes we find 1 of 4 in the shortest fifth and more than 9 of 10 in the longest. The set of the longest genes has no more changes than any other set, but it is called in nearly 1 of 5 studies. GOseq (Young et al. 2010) corrects the overlap test for this. In their data of prostate cancer the results changed strongly.
#'
#' **Relatives.** Gene sets overlap, often heavily. Then one signal gives many "significant" sets.
#'

#' ### Example 3: One finding, seven names
#'
#' **Goal.** We build six relatives of set 2. Each contains some of its genes and other genes that do not change. Test all, then test them again without the leading edge of set 2.
#'

#+ example_3
relatives <- list("set 2" = member[2, ])
for (shared in c(15, 12, 10, 8, 6, 5)) {
  genes <- c(50 + seq_len(shared), sample(1001:2000, 50 - shared))                       # the first ones really change
  relatives[[paste("relative with", shared, "shared genes")]] <- seq_len(number) %in% genes
}

keep <- !(seq_len(number) %in% edge)
rows <- t(sapply(relatives, function(s) {
  c("Jaccard index" = sum(s & member[2, ]) / sum(s | member[2, ]), "p" = overlap_test(on_list, s), "p without the leading edge" = overlap_test(on_list[keep], s[keep]))
}))
course$show_table(as.data.frame(rows), digits = 4)

#' **What you see.** All seven sets have small [p-values](../../../docs/terms/p-value.md). Without the leading edge of set 2 nothing is left. So this was one finding with seven names.
#'
#' **Why.** All of them share the same few genes. The Jaccard index says how similar two sets are: shared genes divided by all genes in both. It can be small, here 0.05, and the sets still tell the same story.
#'
#' Useful helpers: the 50 "hallmark" sets (Liberzon et al. 2015), made to have few repetitions; REVIGO (Supek et al. 2011), which reduces long lists of terms; and maps of overlapping sets (Reimand et al. 2019). Always report the leading genes, not only the names.
#'

#' ## 6. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | you have a value for each gene | use all of them (CAMERA, GSEA), do not cut |
#' | you only have a list | overlap test; the universe is all genes that were tested |
#' | few samples (3 against 3) | CAMERA or ROAST; there are too few ways to shuffle |
#' | "compared with what?" | decide between self-contained and competitive before you start |
#' | RNA-seq and a list | correct for the length of the genes (GOseq) |
#' | many significant sets | adjust the p-values, look for shared leading genes |
#' | a table with gene names | do not open it in Excel with default settings: about one in five papers with such tables has gene names turned into dates or numbers (Ziemann et al. 2016) |
#'
#' Which program is best? Geistlinger et al. (2021) compared 10 methods on 75 datasets, and Nguyen et al. (2019) 13 methods. No method is perfect, and most are [biased](../../../docs/terms/bias.md) when nothing changes. So report the method, the version of the sets, and the universe.
#'

#' ## What to take away
#'
#' 1. The universe is what you tested, not the whole genome.
#' 2. Many small changes together can be a clear signal.
#' 3. Genes of a set move together. A test that forgets this finds things in noise.
#' 4. Self-contained and competitive tests answer different questions.
#' 5. Ten sets with the same leading genes are one finding.
#'
#' ## Sources
#'
#' - Ashburner M, et al. (2000). Gene ontology: tool for the unification of biology. *Nature Genetics* 25(1):25-29. [doi](https://doi.org/10.1038/75556)
#' - Geistlinger L, et al. (2021). Toward a gold standard for benchmarking gene set enrichment analysis. *Briefings in Bioinformatics* 22(1):545-556. [doi](https://doi.org/10.1093/bib/bbz158)
#' - Goeman JJ, Buhlmann P (2007). Analyzing gene expression data in terms of gene sets: methodological issues. *Bioinformatics* 23(8):980-987. [doi](https://doi.org/10.1093/bioinformatics/btm051)
#' - Liberzon A, et al. (2015). The Molecular Signatures Database hallmark gene set collection. *Cell Systems* 1(6):417-425. [doi](https://doi.org/10.1016/j.cels.2015.12.004)
#' - Mootha VK, et al. (2003). PGC-1alpha-responsive genes involved in oxidative phosphorylation are coordinately downregulated in human diabetes. *Nature Genetics* 34(3):267-273. [doi](https://doi.org/10.1038/ng1180)
#' - Nguyen TM, Shafi A, Nguyen T, Draghici S (2019). Identifying significantly impacted pathways: a comprehensive review and assessment. *Genome Biology* 20:203. [doi](https://doi.org/10.1186/s13059-019-1790-4)
#' - Reimand J, et al. (2019). Pathway enrichment analysis and visualization of omics data using g:Profiler, GSEA, Cytoscape and EnrichmentMap. *Nature Protocols* 14(2):482-517. [doi](https://doi.org/10.1038/s41596-018-0103-9)
#' - Subramanian A, et al. (2005). Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. *PNAS* 102(43):15545-15550. [doi](https://doi.org/10.1073/pnas.0506580102)
#' - Supek F, Bosnjak M, Skunca N, Smuc T (2011). REVIGO summarizes and visualizes long lists of gene ontology terms. *PLoS ONE* 6(7):e21800. [doi](https://doi.org/10.1371/journal.pone.0021800)
#' - Wijesooriya K, et al. (2022). Urgent need for consistent standards in functional enrichment analysis. *PLoS Computational Biology* 18(3):e1009935. [doi](https://doi.org/10.1371/journal.pcbi.1009935)
#' - Wu D, et al. (2010). ROAST: rotation gene set tests for complex microarray experiments. *Bioinformatics* 26(17):2176-2182. [doi](https://doi.org/10.1093/bioinformatics/btq401)
#' - Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Research* 40(17):e133. [doi](https://doi.org/10.1093/nar/gks461)
#' - Young MD, Wakefield MJ, Smyth GK, Oshlack A (2010). Gene ontology analysis for RNA-seq: accounting for selection bias. *Genome Biology* 11:R14. [doi](https://doi.org/10.1186/gb-2010-11-2-r14)
#' - Ziemann M, Eren Y, El-Osta A (2016). Gene name errors are widespread in the scientific literature. *Genome Biology* 17:177. [doi](https://doi.org/10.1186/s13059-016-1044-7)
#'
#' **Next:** [Applied 30 Networks and multivariate integration](30_networks_and_multiomics.nb.html).
#'
