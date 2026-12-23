#' ---
#' title: "Applied 26 - Microbiome: data that only knows shares"
#' output: html_notebook
#' ---
#'

#' # Applied 26: Microbiome: data that only knows shares
#'
#' **Curriculum link:** Topic 26, equations (26.1)-(26.6)
#' ([Topic 26](../../../docs/topics/topic-26-microbiome-and-compositional-data.md))
#' **Core modules used:** 02 (closing a composition), 07 ([permutation tests](../../../docs/terms/permutation-test.md)), 10 ([correlation](../../../docs/terms/correlation.md)), 18 (distances).
#'
#' **Reading order:** step 60 of 74, about 75 minutes.
#' **Next:** [Applied 60 From reads to species - OTUs, ASVs and what can go wrong](60_reads_to_species.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Modules 21 and 22 one cell type became more common, and the shares of all others went down although no cell was lost. There it was a side remark. In microbiome studies it is the main problem.
#'
#' We take a stool sample, sequence the bacterial DNA, and count the reads of each species. The machine gives us, say, 20,000 reads, no matter if the sample contained few or many bacteria. So the data only knows **shares**. Vandeputte et al. (2017) counted the bacterial cells as well: the number of
#' microbes differs up to tenfold between healthy people. The usual data does not show this at all.
#'
#' We compare 20 patients and 20 controls. Because it is a simulation, we know the true numbers of bacteria, and can see what the shares hide.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | reads as a random draw from shares, eq. (26.1) | `rmultinom` |
#' | ratios survive, shares do not: [clr](../../../docs/terms/centred-log-ratio.md), eq. (26.2) | `clr` |
#' | which species differ? eq. (26.4) | the same test on four scales |
#' | how diverse is a sample? eq. (26.5) | richness, Chao1, Shannon, rarefaction |
#' | do whole communities differ? eq. (26.6) | [PERMANOVA](../../../docs/terms/permanova.md) and a test of the spread |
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

course$setup("26_microbiome_compositional")
set.seed(26)

#' ## 1. What sequencing sees
#'
#' Let $A_{dj}$ be the true amount of species $d$ in sample $j$. Sequencing draws $N_j$ reads at random, and each species gets reads according to its share (eq. (26.1)):
#'
#' $$(Y_{1j}, \dots, Y_{Dj}) \sim \mathrm{Multinomial}\!\left(N_j,\ \frac{A_{1j}}{\sum_d A_{dj}}, \dots, \frac{A_{Dj}}{\sum_d A_{dj}}\right)$$
#'
#' where $Y_{dj}$ are the reads of species $d$ and $D$ is the number of species. The total amount $\sum_d A_{dj}$ cancels. It is lost.
#'
#' In our patients the most common species blooms 20-fold, and 10 other species become 3 times as common. The other 89 species do not change at all.
#'

#+ amount_and_share
samples <- 40
species <- 100
patient <- rep(0:1, each = 20)
level <- stats::rnorm(species, 4, 1.5)
level[1] <- 9                                                                            # the most common species
rise <- c(log(20), rep(log(3), 10), numeric(89))
changed <- rise > 0

one_study <- function() {
  amount <- exp(matrix(level, samples, species, byrow = TRUE) + stats::rnorm(samples * species, 0, 0.8) + outer(patient, rise))
  absent <- matrix(stats::runif(samples * species), samples) < matrix(ifelse(level < 3, 0.4, 0), samples, species, byrow = TRUE)
  amount[absent] <- 0                                                                    # rare species live only in some people
  depth <- sample(5000:50000, samples, replace = TRUE)                                    # reads per sample; amounts are in thousand cells
  list(amount = amount, counts = t(sapply(1:samples, function(j) stats::rmultinom(1, depth[j], amount[j, ]))))
}

study <- one_study()
amount <- study$amount
counts <- study$counts
share <- counts / rowSums(counts)
steady <- 11 + which.max(level[12:species])                                              # a common species that does not change

course$show_plot("amount_and_share", function() {
  graphics::par(mfrow = c(1, 3), cex = 0.9)
  colours <- plots$PALETTE[c("red", "orange", "blue")]
  parts <- cbind(amount[, 1], rowSums(amount[, 2:11]), rowSums(amount[, 12:species]))
  groups <- c("controls", "patients")
  averages <- sapply(0:1, function(g) colMeans(parts[patient == g, ])) / 1000
  graphics::barplot(averages, names.arg = groups, border = NA, col = colours, ylim = c(0, 1.45 * max(colSums(averages))), ylab = "true amount (million cells)")
  graphics::legend("topleft", bty = "n", fill = colours, border = NA, legend = c("species 1 (blooms)", "10 species that rise", "89 species without change"))
  graphics::barplot(sapply(0:1, function(g) colMeans((parts / rowSums(parts))[patient == g, ])), names.arg = groups, border = NA, col = colours, ylab = "share")
  x <- c(patient, 2.5 + patient) + stats::runif(80, -0.15, 0.15)
  relative <- c(amount[, steady] / stats::median(amount[patient == 0, steady]), share[, steady] / stats::median(share[patient == 0, steady]))
  graphics::plot(x, relative, log = "y", pch = 19, col = plots$PALETTE[c("blue", "red")][patient + 1], xaxt = "n", xlab = "true amount                share of the reads", ylab = "one steady species (median of the controls = 1)")
  graphics::axis(1, at = c(0, 1, 2.5, 3.5), labels = rep(groups, 2))
}, width = 15, height = 4.4)

#' **What you see.** Left: the blue part is the same in both groups. Middle: as a share, the blue part shrinks strongly, because species 1 takes most of the reads. Right: one of the 89 steady species. Its amount is the same, its share falls.
#'
#' From shares alone you cannot decide between "species 1 bloomed" and "everything else died". Both give the same data. So first ask: is my question about shares or about amounts? For amounts you need one more measurement, such as counting the cells.
#'

#' ## 2. Ratios survive
#'
#' One thing is not damaged. If species A has twice as many cells as species B, then it gets twice as many reads, whatever the others do. So we work with **ratios**. The centred log-ratio (**clr**, eq. (26.2)) compares each species with the average of all:
#'
#' $$\operatorname{clr}(x)_d = \log\frac{x_d}{g(x)}, \qquad g(x) = (x_1 x_2 \cdots x_D)^{1/D}$$
#'
#' where $g(x)$ is the geometric mean of the sample. Another way takes one species as the reference (alr, eq. (26.3)): $\log(x_d/x_D)$.
#'

#' ### Example 1: clr by hand
#'
#' **Goal.** A sample has the counts 10, 20, 40. A second sample from the same person was sequenced 5 times deeper: 50, 100, 200. Compute the clr of both.
#'

#+ example_1
for (x in list(c(10, 20, 40), c(50, 100, 200))) {
  cat(sprintf("geometric mean %.0f, clr %s\n", exp(mean(log(x))), paste(round(log(x) - mean(log(x)), 2), collapse = ", ")))
}

#' **What you see.** The same clr values, $-0.69$, 0 and 0.69, for both.
#'
#' **Why.** The depth multiplies all counts, and it cancels in the ratio.
#'
#' There is one problem: $\log 0$ does not exist, and these tables are full of zeros.
#'

#' ### Example 2: What does a zero mean?
#'
#' **Goal.** A species has a true share of 1 in 10,000. How likely is it that we see no read at all, with 5,000 reads and with 50,000 reads?
#'

#+ example_2
for (depth in c(5000, 50000)) cat(sprintf("%d reads: chance of a zero %.1f%%\n", as.integer(depth), 100 * (1 - 1e-4)^depth))

#' **What you see.** 61% and 0.7%.
#'
#' **Why it matters.** Many zeros only say "not enough reads". Silverman et al. (2020) compared models for zeros and found that simple count models are enough in most cases. For the clr we add a small number, here 0.5, to every count. Say which number you used, and try another one.
#'

#+ clr
# Saved in the course library as biostat/community.R
# Centred log-ratio of each row (eq. (26.2)); counts: samples x species.
clr <- function(counts, pseudocount = 0.5) {
  logs <- log(counts + pseudocount)
  logs - rowMeans(logs)
}

#' ## 3. Shares create friends
#'
#' Which bacteria live together? People compute correlations between all pairs of species. We look at the 40 most common species *without* a change. In truth they are independent of each other.
#'

#+ false_friends
common <- 11 + order(-level[12:species])[1:40]
tables <- list("true amounts" = log(amount + 1), "shares" = share, "clr" = clr(counts))
correlations <- lapply(tables, function(table) {
  r <- stats::cor(table[, common])
  r[upper.tri(r)]
})
print(round(sapply(correlations, mean), 2))

course$show_plot("false_friends", function() {
  colours <- plots$PALETTE[c("grey", "red", "blue")]
  heights <- sapply(correlations, function(r) graphics::hist(r, seq(-1, 1, by = 0.04), plot = FALSE)$counts)
  graphics::matplot(seq(-0.98, 0.98, by = 0.04), heights, type = "s", lty = 1, lwd = 2.5, col = colours, xlab = "correlation between two species", ylab = "pairs of species")
  graphics::abline(v = 0, lty = 2)
  graphics::legend("topleft", bty = "n", lwd = 2.5, col = colours, legend = names(tables))
}, width = 8.5, height = 4)

#' **What you see.** With shares nearly all pairs look like friends. They only shrink together when species 1 blooms. With the clr most of this is gone.
#'
#' Friedman and Alm (2012) estimated for real data from the human body that the usual correlation gives 3 false pairs for each true one. Their method SparCC, and SPIEC-EASI (Kurtz et al. 2015), work with ratios instead.
#'

#' ## 4. Which species differ?
#'
#' We test each species with a [t-test](../../../docs/terms/t-test.md), on four scales:
#'
#' 1. **shares**
#' 2. **clr**
#' 3. **corrected counts:** the idea of ANCOM-BC (Lin and Peddada 2020). In each sample all species are too low or too high by the same factor $d_j$, the sampling fraction (eq. (26.4)): $\ \mathbb{E}[\log Y_{dj}] = \log A_{dj} + \log d_j$. If most species do not change, the median over the species shows this factor, and we can remove it.
#' 4. **amounts:** shares times a measured total number of cells (here with 10% error).
#'
#' Again one study is not enough to judge a method, so we take the average of 20.
#'

#+ four_scales
rare <- level < 3

adjusted_p <- function(table) {
  p <- apply(table, 2, function(v) if (stats::sd(v) == 0) 1 else stats::t.test(v[patient == 1], v[patient == 0])$p.value)
  stats::p.adjust(p, "BH")
}

four_scales <- function() {
  study <- one_study()
  share <- study$counts / rowSums(study$counts)
  logs <- log(study$counts + 0.5)
  factor <- apply(sweep(logs, 2, colMeans(logs)), 1, stats::median)
  cells <- rowSums(study$amount) * exp(stats::rnorm(samples, 0, 0.1))
  tables <- list("shares" = share, "clr" = clr(study$counts), "corrected counts" = logs - factor, "amounts" = log(share * cells + 1))
  sapply(tables, function(table) {
    hits <- adjusted_p(table) < 0.05
    c("truly changed (of 11)" = sum(hits & changed), "false, rare species" = sum(hits & !changed & rare), "false, common species" = sum(hits & !changed & !rare))
  })
}

scales <- t(Reduce(`+`, replicate(20, four_scales(), simplify = FALSE)) / 20)
course$show_table(as.data.frame(scales), digits = 1)

course$show_plot("four_scales", function() {
  graphics::par(mar = c(4.5, 9, 1, 1))
  graphics::barplot(rbind(scales[4:1, 1], rowSums(scales[4:1, 2:3])), names.arg = rownames(scales)[4:1], xlim = c(0, 90), horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("green", "red")], xlab = "species called different (average of 20 studies)")
  graphics::legend("bottomright", bty = "n", fill = plots$PALETTE[c("green", "red")], border = NA, legend = c("truly changed", "false"))
}, width = 8.5, height = 3.4)

#' **What you see.** On shares, about 75 of the 89 steady species are called different. All of them "fall", only because species 1 rises. The two ratio scales remove most of these errors, but not all. With the measured amounts there is about one false species, and most true ones are found.
#'
#' **Why do the ratio scales still fail?** In the patients the other species get far fewer reads. The correction lifts them up again. But a zero is a zero: it was replaced by 0.5, and it is lifted as well. So rare species look too high, and with them in the average, common species look a little too low. This is why many people remove very rare
#' species first. Decide the limit before you look at the groups.
#'
#' **Real life is harder.** Nearing et al. (2022) ran 14 methods on 38 real datasets. The methods found drastically different sets of species. The authors recommend to use several methods and to trust what they agree on. For studies with more than two groups or repeated samples there is ANCOM-BC2 (Lin and Peddada 2024).
#'

#' ## 5. How diverse is a sample?
#'
#' There are several numbers for the diversity inside one sample (eq. (26.5)):
#'
#' - **richness:** the number of species that were seen, $S$
#' - **Chao1:** $S + \dfrac{f_1^2}{2 f_2}$, where $f_1$ species were seen exactly once and $f_2$ exactly twice. It adds a guess for the unseen species.
#' - **Shannon:** $H = -\sum_d p_d \ln p_d$, where $p_d$ is the share of species $d$. High if many species have similar shares.
#' - **Simpson:** $1 - \sum_d p_d^2$, the chance that two random reads come from different species.
#'

#' ### Example 3: Diversity by hand
#'
#' **Goal.** Sample one has three species with the shares 0.5, 0.25 and 0.25. Compute Shannon and Simpson. In sample two we saw 30 species, 8 of them once and 4 twice. Compute Chao1.
#'

#+ example_3
p <- c(0.5, 0.25, 0.25)
cat(sprintf("Shannon %.2f, Simpson %.3f\n", -sum(p * log(p)), 1 - sum(p^2)))
cat(sprintf("Chao1 %.0f\n", 30 + 8^2 / (2 * 4)))

#' **What you see.** 1.04, 0.625, and 38: we saw 30 species, and Chao1 expects about 8 more.
#'

#+ diversity
# Saved in the course library as biostat/community.R
# Richness, Chao1, Shannon and Simpson of one sample (eq. (26.5)).
diversity <- function(counts) {
  counts <- counts[counts > 0]
  p <- counts / sum(counts)
  once <- sum(counts == 1)
  twice <- sum(counts == 2)
  unseen <- if (twice > 0) once^2 / (2 * twice) else once * (once - 1) / 2
  c(richness = length(counts), chao1 = length(counts) + unseen, shannon = -sum(p * log(p)), simpson = 1 - sum(p^2))
}

# Draw `depth` reads of one sample at random, without putting them back.
rarefy <- function(counts, depth) {
  tabulate(sample(rep(seq_along(counts), counts), depth), length(counts))
}

#' All these numbers come from reads. What happens if one sample simply has more reads? We take one rich community with 300 species and draw fewer or more reads from it.
#'

#+ reads_and_diversity
long_tail <- exp(stats::rnorm(300, 0, 2))                                                # few common and many rare species
full <- drop(stats::rmultinom(1, 100000, long_tail))
depths <- c(100, 300, 1000, 3000, 10000, 30000, 100000)
curve <- as.data.frame(t(sapply(depths, function(n) rowMeans(replicate(10, diversity(rarefy(full, n)))))))

course$show_plot("reads_and_diversity", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::matplot(depths, curve[, c("richness", "chao1")], type = "b", pch = 19, lty = 1, log = "x", col = plots$PALETTE[c("blue", "orange")], ylim = c(0, 320), xlab = "reads", ylab = "species")
  graphics::abline(h = 300, lty = 2)
  graphics::legend("bottomright", bty = "n", pch = c(19, 19, NA), lty = c(1, 1, 2), col = c(plots$PALETTE[c("blue", "orange")], "black"), legend = c("richness", "Chao1", "truth: 300 species"))
  graphics::plot(depths, curve$shannon, type = "b", pch = 19, log = "x", col = plots$PALETTE[["green"]], ylim = c(0, 1.15 * max(curve$shannon)), xlab = "reads", ylab = "Shannon")
}, width = 12, height = 4)

#' **What you see.** The richness grows with every step. So a sample with more reads looks richer, with the same bacteria in it. Chao1 is closer to the truth, but with few reads it is still too low. Shannon becomes stable early, because it depends mostly on the common species.
#'
#' What does this do to a study? In the next cell both groups have the *same* kind of community, but the patients were sequenced 10 times deeper. We compare the groups directly, and after **rarefaction**: draw the same number of reads from each sample.
#'

#+ depth_study
depth_study <- function() {
  table <- t(sapply(patient, function(g) {
    reads <- drop(stats::rmultinom(1, c(3000, 30000)[g + 1], long_tail * exp(stats::rnorm(300, 0, 0.5))))
    raw <- diversity(reads)
    even <- diversity(rarefy(reads, 3000))
    c("richness" = raw[["richness"]], "Chao1" = raw[["chao1"]], "Shannon" = raw[["shannon"]], "richness after rarefaction" = even[["richness"]], "Shannon after rarefaction" = even[["shannon"]])
  }))
  apply(table, 2, function(v) stats::t.test(v[patient == 1], v[patient == 0], var.equal = TRUE)$p.value < 0.05)
}
cat("false alarms:\n")
print(as.matrix(round(rowMeans(replicate(100, depth_study())), 2)))

#' **What you see.** Richness and Chao1 give a false alarm in every study. Shannon is hardly affected at this depth. After rarefaction all false alarms are near 5%.
#'
#' **Is it allowed to throw reads away?** There was a long dispute. McMurdie and Holmes (2014) called rarefying "inadmissible", mainly for finding *species that differ*, where it costs [power](../../../docs/terms/power.md). Schloss (2024) compared methods for *diversity* and found that rarefaction was the only one that controls for uneven depth, also when
#' the depth differs between the groups. Willis (2019) prefers models that estimate the unseen species and their uncertainty. A practical rule: rarefy for diversity, not for testing single species.
#'

#' ## 6. Do whole communities differ?
#'
#' Now the distance between two samples. With ratios the natural one is the **Aitchison distance**: the ordinary distance between the clr values (eq. (18.5)). A [PCA](../../../docs/terms/principal-component-analysis.md) of the clr values then shows a map of the samples.
#'
#' **PERMANOVA** tests if groups differ, using only distances $d_{ij}$ (eq. (26.6)). It compares the distances inside the groups with all distances:
#'
#' $$F = \frac{(\mathrm{SS}_{\text{total}} - \mathrm{SS}_{\text{within}})/(a-1)}{\mathrm{SS}_{\text{within}}/(N-a)}, \qquad \mathrm{SS}_{\text{total}} = \frac{1}{N}\sum_{i<j} d_{ij}^2, \qquad \mathrm{SS}_{\text{within}} = \sum_{g}\frac{1}{n_g}\sum_{i<j \text{ in } g} d_{ij}^2$$
#'
#' where $N$ is the number of samples, $a$ the number of groups and $n_g$ the size of group $g$. The [p-value](../../../docs/terms/p-value.md) comes from shuffling the group labels.
#'

#+ permanova
# Saved in the course library as biostat/community.R
# PERMANOVA for groups 0, 1, ... from a matrix of squared distances (eq. (26.6)). Returns F, R squared and p.
permanova <- function(squared_distances, group, shuffles = 999) {
  n <- length(group)
  a <- max(group) + 1
  labels <- rbind(group, t(replicate(shuffles, sample(group))))                          # the first row is the real one
  within <- Reduce(`+`, lapply(seq_len(a) - 1, function(g) rowSums(((labels == g) %*% squared_distances) * (labels == g)) / (2 * sum(group == g))))
  total <- sum(squared_distances) / (2 * n)
  f <- ((total - within) / (a - 1)) / (within / (n - a))
  list(f = f[[1]], r2 = 1 - within[[1]] / total, p = mean(f >= f[[1]] * (1 - 1e-12)))
}

# Do the groups scatter differently? One-way ANOVA of the distances to the own centre.
spread_test <- function(points, group) {
  centres <- rowsum(points, group) / as.vector(table(group))
  distance <- sqrt(rowSums((points - centres[as.character(group), ])^2))
  stats::oneway.test(distance ~ group, var.equal = TRUE)$p.value
}

#+ map_of_samples
squared_distances <- function(points) as.matrix(stats::dist(points))^2

ratios <- clr(counts)
result <- permanova(squared_distances(ratios), patient)
cat(sprintf("PERMANOVA: F = %.1f, R squared = %.2f, p = %.3f\n", result$f, result$r2, result$p))
scores <- decompose$pca(ratios)$scores

course$show_plot("map_of_samples", function() {
  graphics::plot(scores[, 1:2], pch = 19, col = plots$PALETTE[c("blue", "red")][patient + 1], xlab = "PC1 of the clr values", ylab = "PC2")
  graphics::legend("topright", bty = "n", pch = 19, col = plots$PALETTE[c("blue", "red")], legend = c("controls", "patients"))
}, width = 6.5, height = 4.6)

#' **What you see.** The groups differ, and the test sees it. $R^2$ says which part of all variation belongs to the groups. Always report it. A small p-value with $R^2 = 0.02$ means: real, but tiny.
#'

#' ### Example 4: Different centre, or only different spread?
#'
#' **Goal.** Two groups have the *same* centre, but one scatters twice as much. Patients can be like this: each one is ill in an own way. What does PERMANOVA say? We try equal and unequal group sizes, 300 studies each.
#'

#+ example_4
spread_study <- function(n_wide, n_narrow) {
  group <- rep(0:1, c(n_wide, n_narrow))
  points <- matrix(stats::rnorm(length(group) * 30), length(group)) * ifelse(group == 0, 2, 1)
  c(PERMANOVA = permanova(squared_distances(points), group, shuffles = 199)$p < 0.05, spread_test = spread_test(points, group) < 0.05)
}

designs <- list("20 wide, 20 narrow" = c(20, 20), "10 wide, 30 narrow" = c(10, 30), "30 wide, 10 narrow" = c(30, 10))
spread <- t(sapply(designs, function(sizes) rowMeans(replicate(300, spread_study(sizes[1], sizes[2])))))
course$show_table(as.data.frame(spread), digits = 2)

#' **What you see.** The centre is the same, so PERMANOVA should give 5%. With equal groups it is close to that. If the *small* group is the wide one, 7 of 10 studies give a false alarm. If the *large* group is the wide one, there is no alarm at all, so the test would also miss real differences. The spread test sees the problem in every study.
#'
#' Alekseyenko (2016) describes the same: false alarms and lost power when the spread and the group sizes differ. He proposes a version of the test for this case. So plan equal groups, and always add a test of the spread. The usual one compares the distances to the centre of the own group (Anderson 2006).
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | a question about amounts | count the cells or measure the total DNA; shares are not enough |
#' | correlations between species | a method for ratios (SparCC, SPIEC-EASI), never shares |
#' | which species differ? | a method for compositions; compare at least two of them |
#' | diversity | same number of reads for all samples (rarefaction); report the depth |
#' | whole communities | Aitchison distance, PERMANOVA with $R^2$, and a test of the spread |
#' | many zeros | say how you treated them; repeat with another choice |
#' | comparing studies from different labs | careful: each protocol prefers some species (McLaren et al. 2019) |
#'

#' ## What to take away
#'
#' 1. Sequencing gives shares. The total is lost.
#' 2. If one species blooms, all other shares fall.
#' 3. Ratios survive. Use log-ratios before correlations, distances and tests.
#' 4. More reads look like more species.
#' 5. PERMANOVA can react to a different spread, above all with unequal groups.
#'
#' ## Sources
#'
#' - Alekseyenko AV (2016). Multivariate Welch t-test on distances. *Bioinformatics* 32(23):3552-3558. [doi](https://doi.org/10.1093/bioinformatics/btw524)
#' - Anderson MJ (2006). Distance-based tests for homogeneity of multivariate dispersions. *Biometrics* 62(1):245-253. [doi](https://doi.org/10.1111/j.1541-0420.2005.00440.x)
#' - Friedman J, Alm EJ (2012). Inferring correlation networks from genomic survey data. *PLoS Computational Biology* 8(9):e1002687. [doi](https://doi.org/10.1371/journal.pcbi.1002687)
#' - Kurtz ZD, et al. (2015). Sparse and compositionally robust inference of microbial ecological networks. *PLoS Computational Biology* 11(5):e1004226. [doi](https://doi.org/10.1371/journal.pcbi.1004226)
#' - Lin H, Peddada SD (2020). Analysis of compositions of microbiomes with bias correction. *Nature Communications* 11:3514. [doi](https://doi.org/10.1038/s41467-020-17041-7)
#' - Lin H, Peddada SD (2024). Multigroup analysis of compositions of microbiomes with covariate adjustments and repeated measures. *Nature Methods* 21(1):83-91. [doi](https://doi.org/10.1038/s41592-023-02092-7)
#' - McLaren MR, Willis AD, Callahan BJ (2019). Consistent and correctable bias in metagenomic sequencing experiments. *eLife* 8:e46923. [doi](https://doi.org/10.7554/eLife.46923)
#' - McMurdie PJ, Holmes S (2014). Waste not, want not: why rarefying microbiome data is inadmissible. *PLoS Computational Biology* 10(4):e1003531. [doi](https://doi.org/10.1371/journal.pcbi.1003531)
#' - Nearing JT, et al. (2022). Microbiome differential abundance methods produce different results across 38 datasets. *Nature Communications* 13:342. [doi](https://doi.org/10.1038/s41467-022-28034-z)
#' - Schloss PD (2024). Rarefaction is currently the best approach to control for uneven sequencing effort in amplicon sequence analyses. *mSphere* 9(2):e00354-23. [doi](https://doi.org/10.1128/msphere.00354-23)
#' - Silverman JD, Roche K, Mukherjee S, David LA (2020). Naught all zeros in sequence count data are the same. *Computational and Structural Biotechnology Journal* 18:2789-2798. [doi](https://doi.org/10.1016/j.csbj.2020.09.014)
#' - Vandeputte D, et al. (2017). Quantitative microbiome profiling links gut community variation to microbial load. *Nature* 551:507-511. [doi](https://doi.org/10.1038/nature24460)
#' - Willis AD (2019). Rarefaction, alpha diversity, and statistics. *Frontiers in Microbiology* 10:2407. [doi](https://doi.org/10.3389/fmicb.2019.02407)
#'
#' **Next:** [Applied 60 From reads to species - OTUs, ASVs and what can go wrong](60_reads_to_species.nb.html).
#'
