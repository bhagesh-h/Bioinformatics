#' ---
#' title: "Applied 26 - Microbiome and compositional data"
#' output: html_notebook
#' ---
#'

#' # Applied 26: Microbiome and compositional data
#'
#' **Curriculum link:** `stats.md` -> Topic 26, equations (26.1)-(26.6)
#' ([Topic 26](../../../stats.md#topic-26-microbiome-and-compositional-data))
#' **Core modules used:** 02 (closure), 10 (spurious [correlation](../../../glossary.md#correlation)), 18 (distances), 07 ([permutation tests](../../../glossary.md#permutation-test))
#'
#' **Next:** [Applied 27 Spatial omics](27_spatial_omics.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | a 16S case/control stool study, about 100 taxa |
#' | **Assay** | amplicon read counts: only **relative** abundance is observed |
#' | **Key threats** | closure, zeros, varying depth, dispersion versus location |
#' | **Here** | simulated from **known absolute abundances**, then turned into reads |
#'
#' **Why this module is different.** We simulate the absolute truth first, so
#' we can see exactly what sequencing (which only measures shares) hides.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | sequencing as a [multinomial](../../../glossary.md#multinomial-distribution) draw of shares, eq. (26.1) | `rmultinom` |
#' | [compositional](../../../glossary.md#compositional-data) closure and spurious correlation, eq. (2.7) | row-normalising a matrix |
#' | [clr](../../../glossary.md#centred-log-ratio) and alr log-ratios, eq. (26.2)-(26.3); zeros | geometric means, pseudocounts |
#' | bias-corrected differential abundance, eq. (26.4) | per-sample median centring |
#' | alpha diversity and rarefaction, eq. (26.5) | subsampling reads |
#' | [PERMANOVA](../../../glossary.md#permanova) and the dispersion trap, eq. (26.6) | distance matrices and permutations |
#'
#' **Where this fits.** Microbiome counts only tell us shares of a whole. The
#' closure problem met briefly in Applied 21-22 becomes the central issue here,
#' handled with log-ratios and distance-based tests.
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

course_setup("26_microbiome_compositional")
set.seed(26)

#' ## 1. Absolute truth, relative observation
#'
#' Sequencing draws $N_j$ reads from the **shares** of the absolute abundances
#' $\mathbf A_j$ (eq. (26.1)):
#'
#' $$\mathbf Y_j \sim \mathrm{Multinomial}\big(N_j,\ \mathbf A_j/\textstyle\sum_d A_{dj}\big)$$
#'
#' where $\mathbf Y_j$ are the read counts of the $D$ taxa in sample $j$ and
#' $N_j$ its sequencing depth. Only ratios of $\mathbf A_j$ survive.
#'
#' **What this cell does.** 40 samples (20 control, 20 case), 100 taxa. In
#' cases the dominant taxon blooms 20-fold and taxa 2-11 rise 3-fold; the other
#' 89 taxa do not change in absolute terms. Rare taxa are absent from some
#' samples (structural zeros). Depth varies from 5,000 to 50,000 reads. A qPCR
#' total-load measurement is also simulated. **Output:** a figure of relative
#' abundances.

#+ simulate
nS <- 40; D <- 100; grp <- rep(0:1, each = 20)
mu_d <- rnorm(D, 4, 1.5); mu_d[1] <- 9                                    # taxon 1 is dominant
eff <- numeric(D); eff[1] <- log(20); eff[2:11] <- log(3); changed <- eff != 0
A <- exp(matrix(mu_d, nS, D, byrow = TRUE) + matrix(rnorm(nS * D, 0, 0.8), nS) + outer(grp, eff))
A <- A * (matrix(runif(nS * D), nS) > matrix(ifelse(mu_d < 3, 0.4, 0), nS, D, byrow = TRUE))   # structural zeros
depth <- sample(5000:50000, nS)
Y <- t(sapply(1:nS, function(j) rmultinom(1, depth[j], A[j, ] / sum(A[j, ]))))
load <- rowSums(A) * exp(rnorm(nS, 0, 0.1))                               # qPCR total load (with error)
prop <- Y / rowSums(Y)
top <- order(-colMeans(prop))[1:8]
show_plot("composition", function() {
  M_ <- rbind(t(prop[, top]), other = 1 - rowSums(prop[, top]))
  par(mar = c(4.5, 4.5, 4, 1), xpd = TRUE)
  barplot(M_, col = c(hcl.colors(8, "Dark 3"), "lightgrey"), border = NA, space = 0.1, xlab = "sample (left 20 controls, right 20 cases)",
          ylab = "relative abundance")
  legend("top", inset = -0.2, c(paste("taxon", top), "other"), fill = c(hcl.colors(8, "Dark 3"), "lightgrey"), ncol = 9, bty = "n", cex = 0.7)
}, width = 9, height = 3.8)

#' **What you see.** In cases one taxon takes most of the reads, so every other
#' taxon's share shrinks, including the 89 that did not change at all.
#'
#' ## 2. What closure does to an unchanged taxon
#'
#' **What this cell does.** Compares one unchanged taxon between groups on the
#' absolute scale (truth) and as a relative abundance. **Output:** a two-panel
#' figure.

#+ closure
d0 <- order(-mu_d)[16]                                                    # a common, unchanged taxon
show_plot("closure", function() {
  par(mfrow = c(1, 2))
  boxplot(log10(A[, d0] + 1) ~ factor(grp, labels = c("control", "case")), xlab = "", ylab = "log10 absolute abundance",
          main = sprintf("Taxon %d: absolute (unchanged)", d0))
  boxplot(log10(prop[, d0] + 1e-5) ~ factor(grp, labels = c("control", "case")), xlab = "", ylab = "log10 relative abundance",
          main = "Relative: appears to fall")
}, width = 9, height = 3.6)

#' **What you see.** The absolute abundance is the same in both groups; the
#' relative abundance drops several-fold in cases. A test on proportions would
#' call it "depleted". Relative data cannot say whether taxon 1 bloomed or
#' everything else shrank.
#'
#' ## 3. Log-ratios, zeros, and spurious correlation
#'
#' The centred log-ratio (eq. (26.2)) and additive log-ratio (eq. (26.3)):
#'
#' $$\operatorname{clr}(\mathbf x) = \Big(\log\frac{x_1}{g(\mathbf x)},\dots,\log\frac{x_D}{g(\mathbf x)}\Big),\qquad \operatorname{alr}(\mathbf x) = \Big(\log\frac{x_1}{x_D},\dots,\log\frac{x_{D-1}}{x_D}\Big)$$
#'
#' where $\mathbf x$ are one sample's abundances of $D$ taxa and
#' $g(\mathbf x) = (x_1\cdots x_D)^{1/D}$ their geometric mean. Ratios do not
#' change under closure, so log-ratios are the natural scale. $\log 0$ is
#' undefined, so zeros need a pseudocount (here 0.5): report it and check that
#' results survive another choice.
#'
#' **What this cell does.** Computes pairwise correlations among 40 common
#' unchanged taxa across samples, on the absolute scale (truth), on relative
#' abundances, and on clr values. **Output:** a figure.

#+ clrcorr
clr <- function(M_, pc = 0.5) { L <- log(M_ + pc); L - rowMeans(L) }     # (26.2)
common <- setdiff(order(-mu_d)[1:50], which(changed))[1:40]
pair_corr <- function(M_) { C <- cor(M_[, common]); C[upper.tri(C)] }
cors <- list("absolute (truth)" = pair_corr(log(A + 1)), "relative abundance" = pair_corr(prop), "clr" = pair_corr(clr(Y)))
show_plot("spurious_correlation", function() {
  b <- seq(-1, 1, length.out = 41); cols <- adjustcolor(COL[c("grey", "red", "blue")], 0.55)
  h <- lapply(cors, function(v) hist(v, b, plot = FALSE)$counts)
  plot(NA, xlim = c(-1, 1), ylim = c(0, max(unlist(h))), xlab = "correlation between two unchanged taxa", ylab = "pairs", main = "Closure manufactures correlation")
  for (i in 1:3) rect(b[-41], 0, b[-1], h[[i]], col = cols[i], border = NA)
  legend("topleft", sprintf("%s: mean r = %.2f", names(cors), sapply(cors, mean)), fill = cols, bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** Truly independent taxa (grey) have correlations centred on
#' 0. As relative abundances they are strongly positively correlated: they all
#' shrink together when taxon 1 blooms. The clr removes most of this. Never build
#' a correlation network on relative abundances; use log-ratio based methods
#' (proportionality, SparCC, SPIEC-EASI).
#'
#' ## 4. Differential abundance against the known truth
#'
#' ANCOM-BC's idea (eq. (26.4)):
#' $\mathbb E[\log Y_{dj}] = \log A_{dj} + \log d_j$, where $d_j$ is sample $j$'s
#' unknown sampling fraction, shared by all its taxa. If most taxa do not change,
#' $\log d_j$ can be estimated as the sample's median (over taxa) deviation of
#' $\log Y_{dj}$ from each taxon's average, and removed. A spike-in or qPCR
#' total load instead measures the scaling directly.
#'
#' **What this cell does.** Tests every taxon (Welch [t-test](../../../glossary.md#t-test), [BH](../../../glossary.md#benjamini-hochberg) at 0.05) on four
#' scales: relative abundance; clr; bias-corrected log counts; and absolute
#' abundance estimated from the qPCR load. The truth is 11 changed taxa.
#' **Output:** a figure.

#+ da
test <- function(M_) {
  p_ <- apply(M_, 2, function(v) tryCatch(t.test(v[grp == 1], v[grp == 0])$p.value, error = function(e) 1))
  p.adjust(p_, "BH") < 0.05
}
Lc <- log(Y + 0.5)
logd <- apply(sweep(Lc, 2, colMeans(Lc)), 1, median)                     # (26.4): sample-specific bias
scales <- list("relative abundance" = prop, "clr" = clr(Y), "bias-corrected log counts" = Lc - logd,
               "absolute (qPCR anchor)" = log(prop * load + 1e-3))
res <- t(sapply(scales, function(v) { s <- test(v); c(true = sum(s & changed), false = sum(s & !changed)) }))
show_plot("differential_abundance", function() {
  par(mar = c(4.5, 12, 3, 1))
  barplot(t(res[4:1, ]), horiz = TRUE, las = 1, col = COL[c("green", "red")], xlab = "taxa called differentially abundant",
          main = "The scale decides the answer", cex.names = 0.8)
  legend("bottomright", c("true (11 taxa changed)", "false"), fill = COL[c("green", "red")], bty = "n", cex = 0.8)
}, width = 7, height = 3.6)
show_table(res)

#' **What you see.** Tests on relative abundance call dozens of unchanged taxa
#' "depleted". clr and [bias](../../../glossary.md#bias) correction remove most of that, because only a few
#' taxa changed; the absolute anchor answers the absolute question directly.
#' State whether your claim is about relative or absolute abundance.
#'
#' ## 5. Alpha diversity depends on depth
#'
#' Within-sample diversity (eq. (26.5)):
#'
#' $$H = -\sum_d p_d\ln p_d,\qquad D_{\text{Simpson}} = 1 - \sum_d p_d^2,\qquad \text{Chao1} = S_{\text{obs}} + \frac{f_1^2}{2f_2}$$
#'
#' where $p_d$ is taxon $d$'s share, $S_{\text{obs}}$ the number of taxa
#' observed, and $f_1, f_2$ the numbers of taxa seen exactly once and twice.
#'
#' **What this cell does.** Subsamples the reads of one sample to increasing
#' depths (rarefaction) and computes observed richness, Chao1 and Shannon.
#' **Output:** a two-panel figure.

#+ alpha
alpha <- function(counts) {
  c_ <- counts[counts > 0]; p_ <- c_ / sum(c_); f1 <- sum(c_ == 1); f2 <- sum(c_ == 2)
  c(length(c_), length(c_) + if (f2 > 0) f1^2 / (2 * f2) else f1 * (f1 - 1) / 2, -sum(p_ * log(p_)))
}
j0 <- which.max(depth); depths <- c(100, 200, 500, 1000, 2000, 5000, 10000, depth[j0])
reads <- rep(1:D, Y[j0, ])
curves <- t(sapply(depths, function(k) rowMeans(replicate(20, alpha(tabulate(sample(reads, k), D))))))
show_plot("rarefaction", function() {
  par(mfrow = c(1, 2))
  plot(depths, curves[, 2], log = "x", type = "o", pch = 15, col = COL["orange"], ylim = range(curves[, 1:2]), xlab = "reads (subsampled)",
       ylab = "number of taxa", main = "Richness keeps rising with depth")
  lines(depths, curves[, 1], type = "o", pch = 19, col = COL["blue"])
  legend("bottomright", c("observed richness", "Chao1"), col = COL[c("blue", "orange")], pch = c(19, 15), lty = 1, bty = "n", cex = 0.8)
  plot(depths, curves[, 3], log = "x", type = "o", pch = 19, col = COL["green"], xlab = "reads (subsampled)", ylab = "Shannon H",
       main = "Shannon stabilises early")
}, width = 10, height = 3.8)

#' **What you see.** Observed richness climbs with depth, so samples sequenced
#' more deeply look more diverse; Chao1 corrects part of this; Shannon
#' stabilises after a few thousand reads. Compare richness only at a common
#' depth (rarefying is defensible here, not for differential abundance).
#'
#' ## 6. PERMANOVA and the dispersion trap
#'
#' PERMANOVA (eq. (26.6)) tests group differences on a distance matrix:
#'
#' $$F = \frac{\mathrm{SS}_{\text{between}}/(a-1)}{\mathrm{SS}_{\text{within}}/(N-a)}$$
#'
#' with $\mathrm{SS}_{\text{total}} = \frac1N\sum_{i<j}d_{ij}^2$,
#' $\mathrm{SS}_{\text{within}} = \sum_g\frac1{n_g}\sum_{i<j\in g}d_{ij}^2$ and
#' $\mathrm{SS}_{\text{between}} = \mathrm{SS}_{\text{total}} - \mathrm{SS}_{\text{within}}$,
#' where $a$ is the number of groups, $N$ the number of samples, $n_g$ the size
#' of group $g$ and $d_{ij}$ the distance between samples $i$ and $j$; the [p-value](../../../glossary.md#p-value)
#' comes from permuting labels. It reacts to different **spread** as well as
#' different **centres**, so pair it with a dispersion test (PERMDISP: compare
#' distances to each group's centroid).
#'
#' **What this cell does.** Builds two groups with the **same** centre but
#' twice the spread (in clr space, Aitchison distance = Euclidean distance of
#' clr vectors, eq. (18.5)); runs PERMANOVA and PERMDISP with 999 permutations.
#' **Output:** a two-panel figure.

#+ permanova
g6 <- rep(0:1, each = 20)
Z6 <- matrix(rnorm(40 * 30), 40) * ifelse(g6 == 1, 2, 1)                  # same centre, different spread
Dm <- as.matrix(dist(Z6))
permanova_F <- function(Dm, g) {
  N_ <- length(g); sst <- sum(Dm[upper.tri(Dm)]^2) / N_
  ssw <- sum(sapply(0:1, function(k) { Dk <- Dm[g == k, g == k]; sum(Dk[upper.tri(Dk)]^2) / sum(g == k) }))
  (sst - ssw) / (ssw / (N_ - 2))
}
disp_F <- function(Z_, g) {
  dc <- sapply(seq_along(g), function(i) sqrt(sum((Z_[i, ] - colMeans(Z_[g == g[i], ]))^2)))
  list(F = summary(aov(dc ~ factor(g)))[[1]][1, "F value"], dc = dc)
}
F_obs <- permanova_F(Dm, g6); dd <- disp_F(Z6, g6)
perm <- replicate(999, sample(g6), simplify = FALSE)
p_perm <- (1 + sum(sapply(perm, function(q) permanova_F(Dm, q) >= F_obs))) / 1000
p_disp <- (1 + sum(sapply(perm, function(q) disp_F(Z6, q)$F >= dd$F))) / 1000
xy <- prcomp(Z6)$x[, 1:2]
show_plot("permanova_dispersion", function() {
  par(mfrow = c(1, 2))
  plot(xy, pch = 19, col = ifelse(g6 == 1, COL["red"], COL["blue"]), xlab = "PC1", ylab = "PC2", main = sprintf("PERMANOVA p = %.3f", p_perm))
  boxplot(dd$dc ~ factor(g6, labels = c("group A", "group B")), xlab = "", ylab = "distance to group centroid",
          main = sprintf("PERMDISP p = %.3f: a spread difference", p_disp))
}, width = 10, height = 4)

#' **What you see.** The groups share a centre (left), yet PERMANOVA can come
#' out significant because group B is more spread out, which PERMDISP confirms
#' (right). A significant PERMANOVA alone does not mean "the communities
#' differ in composition"; report both tests.
#'
#' # Problems
#'
#' ## Problem 1: clr by hand
#'
#' **Your task.** A sample has abundances 10, 20, 40. Compute the geometric
#' mean and the clr (eq. (26.2)).
#'
#' **What you should see.** $g = 20$; clr $= (-0.693, 0, 0.693)$.

#+ problem1
exercise({
  x1 <- c(10, 20, 40)
  g1 <- exp(mean(log(x1)))
  cat(sprintf("g = %.1f;  clr = ", g1), round(log(x1 / .___), 3), "\n")
})
## SOLUTION (uncomment to check)
# x1 <- c(10, 20, 40)
# g1 <- exp(mean(log(x1)))
# cat(sprintf("g = %.1f;  clr = ", g1), round(log(x1 / g1), 3), "\n")

#' **Explanation.** Multiplying every abundance by the same factor (a different
#' depth) leaves the clr unchanged: that is why it suits relative data.
#'
#' ## Problem 2: Shannon and Simpson
#'
#' **Your task.** Compute Shannon $H$ and Simpson's index for shares
#' $(0.5, 0.25, 0.25)$ (eq. (26.5)).
#'
#' **What you should see.** $H = 1.040$; Simpson $= 0.625$.

#+ problem2
exercise({
  p2 <- c(0.5, 0.25, 0.25)
  cat(sprintf("H = %.3f;  Simpson = %.3f\n", -sum(p2 * log(p2)), 1 - sum(p2^.___)))
})
## SOLUTION (uncomment to check)
# p2 <- c(0.5, 0.25, 0.25)
# cat(sprintf("H = %.3f;  Simpson = %.3f\n", -sum(p2 * log(p2)), 1 - sum(p2^2)))

#' **Explanation.** Simpson is the chance that two random reads come from
#' different taxa; Shannon weights rare taxa more.
#'
#' ## Problem 3: Chao1
#'
#' **Your task.** A sample shows 30 taxa, 8 of them seen once and 4 seen twice.
#' Compute Chao1.
#'
#' **What you should see.** 38.

#+ problem3
exercise({
  S_obs <- 30; f1 <- 8; f2 <- 4
  cat(sprintf("Chao1 = %.0f\n", S_obs + f1^2 / (2 * .___)))
})
## SOLUTION (uncomment to check)
# S_obs <- 30; f1 <- 8; f2 <- 4
# cat(sprintf("Chao1 = %.0f\n", S_obs + f1^2 / (2 * f2)))

#' **Explanation.** Many singletons relative to doubletons signal many taxa not
#' yet seen; Chao1 estimates that unseen part.
#'
#' ## What to take away
#'
#' 1. Sequencing measures shares; state whether a claim is relative or absolute.
#' 2. Use log-ratios (clr, alr, ilr) before distances, correlations or [PCA](../../../glossary.md#principal-component-analysis), and
#'    report how zeros were handled.
#' 3. Use bias-corrected differential abundance, or an absolute anchor.
#' 4. Rarefy only for diversity comparisons.
#' 5. Pair every PERMANOVA with a dispersion test.
#'
#' **Next:** [Applied 27](27_spatial_omics.nb.html).
