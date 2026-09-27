#' ---
#' title: "Applied 24 - [Genotypes](../../../glossary.md#genotype), [GWAS](../../../glossary.md#gwas), and statistical genetics"
#' output: html_notebook
#' ---
#'

#' # Applied 24: Genotypes, GWAS, and statistical genetics
#'
#' **Curriculum link:** `stats.md` -> Topic 24, equations (24.1)-(24.9)
#' ([Topic 24](../../../stats.md#topic-24-genotypes-gwas-and-statistical-genetics))
#' **Core modules used:** 08 (multiplicity), 11 (regression), 17 ([PCA](../../../glossary.md#principal-component-analysis)), 31 ([leakage](../../../glossary.md#data-leakage)), 32 (instruments)
#'
#' **Next:** [Applied 25 Proteomics](25_proteomics_missing_values.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | a two-ancestry GWAS of a quantitative trait (1000 Genomes-like LD) |
#' | **Assay** | [SNP](../../../glossary.md#snp) dosages $g \in \{0, 1, 2\}$ |
#' | **Key threats** | [population structure](../../../glossary.md#population-structure), [linkage disequilibrium](../../../glossary.md#linkage-disequilibrium), extreme multiplicity |
#' | **Here** | 2,000 people from 2 populations, 3,000 SNPs in LD blocks, known causal variants |
#'
#' **The central problem.** [Allele](../../../glossary.md#allele) frequencies differ between ancestries, and
#' so, for non-genetic reasons, can the trait. Every SNP whose frequency differs
#' between populations then "associates" with the trait.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the additive model, eq. (24.1) | scanning thousands of SNPs with matrix algebra |
#' | Hardy-Weinberg QC, eq. (24.2) | [chi-square](../../../glossary.md#chi-square-distribution) from genotype counts |
#' | genomic inflation $\lambda_{GC}$, eq. (24.4); the $5\times10^{-8}$ threshold, eq. (24.5) | Manhattan and Q-Q plots |
#' | ancestry PCs as [covariates](../../../glossary.md#covariate) (and the LMM, eq. (24.3)) | [SVD](../../../glossary.md#eigenvalue-and-singular-value) of the genotype matrix; residualising |
#' | LD and clumping, eq. (24.6) | [correlation](../../../glossary.md#correlation) between SNPs |
#' | [polygenic scores](../../../glossary.md#polygenic-score) and leakage, eq. (24.8); Mendelian [randomisation](../../../glossary.md#randomisation), eq. (24.9) | train/test splits |
#'
#' **Where this fits.** Genetics tests hundreds of thousands of variants (the
#' multiplicity of Module 08 at its extreme), and population structure
#' confounds everything unless PCA (Module 17) is used to adjust. Applied 43
#' continues with [fine-mapping](../../../glossary.md#fine-mapping-and-credible-set) and [heritability](../../../glossary.md#heritability).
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

course_setup("24_gwas_association")
set.seed(24)

#' ## 1. Genotypes with ancestry structure and LD
#'
#' **What this cell does.** Two populations of 1,000 people. Each SNP has an
#' ancestral allele frequency, shifted a little in each population. SNPs come in
#' 300 blocks of 10; within a block, neighbouring alleles are correlated (LD),
#' made by thresholding a correlated [Gaussian](../../../glossary.md#normal-distribution). Each person gets two haplotypes;
#' the genotype is the allele count. Then plots the LD ($r^2$) among the first
#' 30 SNPs. **Output:** a heatmap.

#+ genotypes
n_pop <- 1000; m <- 3000; blk <- 10
pop <- rep(0:1, each = n_pop); n <- 2 * n_pop
p_anc <- runif(m, 0.1, 0.9)
p_pop <- pmin(pmax(rbind(p_anc, p_anc) + matrix(rnorm(2 * m, 0, 0.08), 2), 0.02), 0.98)
haplotypes <- function() {
  z <- array(rnorm(n * blk * (m / blk)), c(n, blk, m / blk))
  for (k in 2:blk) z[, k, ] <- 0.9 * z[, k - 1, ] + sqrt(1 - 0.81) * z[, k, ]   # AR(1) within block
  (pnorm(matrix(z, n)) < p_pop[pop + 1, ]) * 1
}
Gt <- haplotypes() + haplotypes()                                    # n x m allele counts
r2 <- cor(Gt[, 1:30])^2
show_plot("ld_blocks", function() {
  image(1:30, 1:30, r2, col = hcl.colors(30, "Reds", rev = TRUE), zlim = c(0, 1), xlab = "SNP", ylab = "SNP",
        main = "LD comes in blocks (first 30 SNPs)")
}, width = 5, height = 4.4)

#' **What you see.** Red squares along the diagonal: SNPs in the same block are
#' correlated, SNPs in different blocks are not. This is why GWAS hits come in
#' groups.
#'
#' **What this cell does.** Builds a quantitative trait: 3 causal SNPs with
#' per-allele effect 0.25 SD, 60 more with small effects, **and** a
#' non-genetic difference of 0.5 SD between the populations (diet, environment,
#' recruitment). **Output:** none.

#+ trait
causal_big <- c(506, 1506, 2506); causal_small <- sample(setdiff(1:m, causal_big), 60)
beta_true <- numeric(m); beta_true[causal_big] <- 0.25; beta_true[causal_small] <- rnorm(60, 0, 0.08)
Gc <- scale(Gt, scale = FALSE)
y <- drop(Gc %*% beta_true) + 0.5 * pop + rnorm(n)

#' ## 2. Quality control: Hardy-Weinberg equilibrium
#'
#' With allele frequency $p$, a randomly mating population has genotype
#' proportions $p^2, 2p(1-p), (1-p)^2$. Eq. (24.2):
#'
#' $$X^2_{\mathrm{HWE}} = \sum_k\frac{(O_k-E_k)^2}{E_k}\sim\chi^2_1$$
#'
#' where $k$ runs over the three genotypes and $O_k, E_k$ are observed and
#' expected counts. Genotyping errors (for example heterozygotes called as
#' homozygotes) cause strong deviations.
#'
#' **What this cell does.** Adds a calling error to 15 SNPs (30% of
#' heterozygotes miscalled), then computes the HWE [p-value](../../../glossary.md#p-value) per SNP within
#' population 0 and in the pooled sample, and draws Q-Q plots. **Output:** a
#' two-panel figure.

#+ hwe
bad <- sample(m, 15)
for (j in bad) { het <- which(Gt[, j] == 1); flip <- sample(het, floor(0.3 * length(het))); Gt[flip, j] <- 0 }
hwe_p <- function(Gm) {
  O <- rbind(colSums(Gm == 0), colSums(Gm == 1), colSums(Gm == 2)); nn <- colSums(O)
  p_ <- (O[2, ] + 2 * O[3, ]) / (2 * nn); E <- rbind((1 - p_)^2, 2 * p_ * (1 - p_), p_^2) * rep(nn, each = 3)
  pchisq(colSums((O - E)^2 / E, na.rm = TRUE), 1, lower.tail = FALSE)
}
p_hwe0 <- hwe_p(Gt[pop == 0, ]); p_hwe_all <- hwe_p(Gt)
qq <- function(p, title, highlight = NULL) {
  o <- order(p); ex <- -log10((seq_along(p) - 0.5) / length(p)); ob <- -log10(p[o])
  plot(ex, ob, pch = 19, cex = 0.4, col = if (is.null(highlight)) COL["blue"] else ifelse(o %in% highlight, COL["red"], COL["grey"]),
       xlab = "expected -log10 p", ylab = "observed -log10 p", main = title)
  abline(0, 1, lty = 2)
}
show_plot("hwe", function() {
  par(mfrow = c(1, 2))
  qq(p_hwe0, "HWE within population 0 (red = bad calls)", bad); qq(p_hwe_all, "HWE in the pooled sample (red = bad calls)", bad)
}, width = 10, height = 4)
maf <- pmin(colMeans(Gt) / 2, 1 - colMeans(Gt) / 2)
keep <- p_hwe0 > 1e-6 & maf > 0.01
cat(sprintf("SNPs removed by QC: %d (of which bad calls: %d of 15)\n", sum(!keep), sum(which(!keep) %in% bad)))

#' **What you see.** Within one population the bad calls stand far above the
#' diagonal while everything else follows it: HWE flags genotyping errors. In
#' the pooled sample many good SNPs also deviate, because mixing two populations
#' with different frequencies creates a deficit of heterozygotes (the Wahlund
#' effect). Test HWE within ancestry groups (and in controls only for case/control
#' studies).
#'
#' ## 3. The naive scan and genomic inflation
#'
#' For each SNP fit the additive model (eq. (24.1)),
#' $\mathbb E[y_i\mid g_i] = \beta_0 + \beta_g g_i + \mathbf z_i^\top\boldsymbol\gamma$,
#' where $g_i$ is person $i$'s allele count, $\beta_g$ the per-allele effect and
#' $\mathbf z_i$ covariates (none yet). The genomic inflation factor (eq. (24.4))
#' compares the median [test statistic](../../../glossary.md#test-statistic) with its null value:
#' $\lambda_{GC} = \operatorname{median}(\chi^2_{\text{obs}})/0.4549$, where
#' 0.4549 is the median of $\chi^2_1$. The genome-wide threshold (eq. (24.5)) is
#' $5\times10^{-8} \approx 0.05/10^6$.
#'
#' **What this cell does.** Scans all QC-passing SNPs at once (correlation form
#' of simple regression), then draws a Manhattan plot and a Q-Q plot.
#' **Output:** a two-panel figure.

#+ naive
Gq <- Gt[, keep]; idx <- which(keep)
scan <- function(Gm, yv, n_cov = 0) {
  Gc_ <- scale(Gm, scale = FALSE); yc <- yv - mean(yv); sxy <- drop(crossprod(Gc_, yc)); sxx <- colSums(Gc_^2)
  r <- sxy / sqrt(sxx * sum(yc^2)); df <- length(yv) - 2 - n_cov; t_ <- r * sqrt(df / (1 - r^2))
  list(p = 2 * pt(-abs(t_), df), chi = t_^2, beta = sxy / sxx)
}
lam <- function(chi) median(chi) / 0.4549
nv <- scan(Gq, y)
manhattan <- function(p, title) {
  plot(idx, -log10(p), pch = 19, cex = 0.35, col = ifelse(((idx - 1) %/% 500) %% 2 == 0, COL["blue"], COL["grey"]),
       xlab = "SNP position", ylab = "-log10 p", main = title)
  abline(h = -log10(5e-8), lty = 2, col = COL["red"]); points(causal_big, rep(0.3, 3), pch = 17, col = COL["orange"], cex = 1.2)
  legend("topright", "big causal SNPs", pch = 17, col = COL["orange"], bty = "n", cex = 0.7)
}
show_plot("naive_scan", function() {
  layout(matrix(1:2, 1), widths = c(2, 1))
  manhattan(nv$p, sprintf("No ancestry adjustment: %d SNPs pass 5e-8", sum(nv$p < 5e-8)))
  qq(nv$p, sprintf("Q-Q plot, lambda_GC = %.2f", lam(nv$chi)))
}, width = 11, height = 4)

#' **What you see.** Hits everywhere, and the Q-Q plot lifts off the diagonal
#' from the start ($\lambda_{GC}$ far above 1): the signature of [confounding](../../../glossary.md#confounder) by
#' ancestry, not of biology.
#'
#' ## 4. Adjusting for ancestry with principal components
#'
#' The top principal components of the standardised genotype matrix (Module 17)
#' capture ancestry. Adding them as covariates in (24.1) removes the
#' confounding. (A linear [mixed model](../../../glossary.md#mixed-model) with a genetic relationship matrix,
#' eq. (24.3), handles structure and relatedness together; with many PCs the two
#' agree.) By the Frisch-Waugh theorem, adjusting for covariates equals
#' regressing both $y$ and each SNP on the covariates and scanning the
#' [residuals](../../../glossary.md#residual).
#'
#' **What this cell does.** Computes the top 10 PCs, plots PC1 against PC2,
#' rescans with the PCs as covariates. **Output:** a three-panel figure.

#+ pcs
Gs <- scale(Gq)
sv <- svd(Gs, nu = 10, nv = 0); PCs <- sv$u %*% diag(sv$d[1:10])
Z <- cbind(1, PCs)
resid <- function(A) A - Z %*% qr.solve(Z, A)
ad <- scan(resid(Gq), drop(resid(y)), n_cov = 10)
show_plot("pc_adjusted_scan", function() {
  layout(matrix(1:3, 1), widths = c(1, 2, 1))
  plot(PCs[, 1], PCs[, 2], pch = 19, cex = 0.3, col = ifelse(pop == 1, COL["red"], COL["blue"]), xlab = "PC1", ylab = "PC2",
       main = "PC1 separates the populations")
  manhattan(ad$p, sprintf("With 10 PCs: %d SNPs pass 5e-8", sum(ad$p < 5e-8)))
  qq(ad$p, sprintf("lambda_GC = %.2f", lam(ad$chi)))
}, width = 13, height = 4)

#' **What you see.** PC1 separates the two populations perfectly. After
#' adjustment the Manhattan plot is quiet except at the causal loci (orange
#' triangles), and $\lambda_{GC}$ is close to 1. The remaining hits come in
#' towers because of LD.
#'
#' ## 5. LD: hits come in blocks
#'
#' For alleles $A$ and $B$ at two SNPs (eq. (24.6)):
#'
#' $$D = p_{AB} - p_Ap_B,\qquad r^2 = \frac{D^2}{p_A(1-p_A)p_B(1-p_B)}$$
#'
#' where $p_A, p_B$ are allele frequencies and $p_{AB}$ the frequency of
#' chromosomes carrying both; $r^2$ is the squared correlation of the allele
#' indicators (approximated here by the correlation of genotype dosages).
#' **Clumping** keeps the most significant SNP and drops SNPs in LD with it
#' ($r^2 > 0.1$), repeatedly, to count roughly independent signals.
#'
#' **What this cell does.** Zooms on the middle causal locus, colours SNPs by
#' $r^2$ with the lead SNP, and clumps all genome-wide hits. **Output:** a
#' figure and a count.

#+ ldlocus
cand_win <- which(idx > 1451 & idx < 1561)
lead_col <- cand_win[which.min(ad$p[cand_win])]; lead_pos <- idx[lead_col]
win <- which(idx >= lead_pos - 40 & idx <= lead_pos + 40)
r2_lead <- as.numeric(cor(Gq[, lead_col], Gq[, win])^2)
show_plot("ld_locus", function() {
  pal <- hcl.colors(100, "Plasma")
  plot(idx[win], -log10(ad$p[win]), pch = 19, col = pal[pmax(1, ceiling(r2_lead * 100))], xlab = "SNP position", ylab = "-log10 p",
       main = "One causal variant, a tower of correlated hits")
  abline(v = 1506, lty = 3); abline(h = -log10(5e-8), lty = 2, col = COL["red"])
  legend("topright", c("r^2 = 0", "r^2 = 0.5", "r^2 = 1", "causal SNP"), col = c(pal[c(1, 50, 100)], "black"), pch = c(19, 19, 19, NA),
         lty = c(NA, NA, NA, 3), bty = "n", cex = 0.8)
}, width = 7, height = 4)
clump <- function(p, thr = 5e-8, r2max = 0.1) {
  cand <- order(p)[seq_len(sum(p < thr))]; leads <- c()
  while (length(cand)) { j <- cand[1]; leads <- c(leads, j); cand <- cand[-1]
    if (length(cand)) cand <- cand[as.numeric(cor(Gq[, j], Gq[, cand])^2) <= r2max] }
  leads
}
leads <- clump(ad$p)
cat(sprintf("%d genome-wide significant SNPs clump into %d loci at positions %s\n", sum(ad$p < 5e-8), length(leads), paste(sort(idx[leads]), collapse = ", ")))

#' **What you see.** The SNPs around the causal one are significant in
#' proportion to their LD with it; the lead SNP need not be the causal one.
#' Clumping reduces the tower to a single locus. Fine-mapping (Applied 43) then
#' asks which SNP in the block is causal.
#'
#' ## 6. Polygenic scores and the leakage trap
#'
#' A polygenic score (eq. (24.8)) is $\mathrm{PGS}_i = \sum_j \hat\beta_j g_{ij}$,
#' where $\hat\beta_j$ are GWAS effect estimates and $g_{ij}$ person $i$'s
#' dosages. Its predictive $R^2$ must be measured in people who were **not** in
#' the GWAS (Module 31).
#'
#' **What this cell does.** Splits the people in half; runs the PC-adjusted
#' GWAS in the discovery half; builds a score from SNPs with $p < 10^{-4}$;
#' measures $R^2$ in the discovery half itself, in the target half, and (a
#' common leak) in the target half when the GWAS used everyone. **Output:** a
#' figure.

#+ pgs
half <- sample(n) <= n / 2
Gr <- resid(Gq); yr <- drop(resid(y))
pgs_r2 <- function(train, test) {
  s_ <- scan(Gr[train, ], yr[train], n_cov = 10); sel <- s_$p < 1e-4
  cor(drop(Gr[test, sel, drop = FALSE] %*% s_$beta[sel]), yr[test])^2
}
r2s <- c("discovery half\n(same people)" = pgs_r2(half, half), "target half,\nGWAS on everyone" = pgs_r2(rep(TRUE, n), !half),
         "target half\n(independent)" = pgs_r2(half, !half))
show_plot("pgs_leakage", function() {
  barplot(r2s, col = COL[c("red", "orange", "blue")], ylab = "R^2 of the polygenic score", main = "Only the independent evaluation is honest",
          cex.names = 0.8, padj = 0.5)
}, width = 6.5, height = 3.8)

#' **What you see.** Evaluated on the people used to pick SNPs and estimate
#' weights, the score looks far better than it is; letting the target people
#' into the GWAS inflates it too. Only the independent half gives the honest
#' $R^2$. Scores trained in one ancestry also lose much of their $R^2$ in
#' another (portability).
#'
#' # Problems
#'
#' ## Problem 1: Genomic inflation
#'
#' **Your task.** A GWAS reports a median $\chi^2$ of 0.52. Compute
#' $\lambda_{GC}$ (eq. (24.4)).
#'
#' **What you should see.** 1.143: clear inflation (structure, or strong
#' polygenicity; LD score regression tells them apart).

#+ problem1
exercise({
  median_chi2 <- 0.52
  cat(sprintf("lambda_GC = %.3f\n", median_chi2 / .___))
})
## SOLUTION (uncomment to check)
# median_chi2 <- 0.52
# cat(sprintf("lambda_GC = %.3f\n", median_chi2 / 0.4549))

#' **Explanation.** 0.4549 is the median of $\chi^2_1$ (check:
#' `qchisq(0.5, 1)`).
#'
#' ## Problem 2: LD from haplotype frequencies
#'
#' **Your task.** $p_A = 0.6$, $p_B = 0.3$, and 25% of chromosomes carry both.
#' Compute $D$ and $r^2$ (eq. (24.6)).
#'
#' **What you should see.** $D = 0.07$, $r^2 = 0.097$.

#+ problem2
exercise({
  pA <- 0.6; pB <- 0.3; pAB <- 0.25
  D <- pAB - pA * .___
  cat(sprintf("D = %.3f;  r^2 = %.3f\n", D, D^2 / (pA * (1 - pA) * pB * (1 - pB))))
})
## SOLUTION (uncomment to check)
# pA <- 0.6; pB <- 0.3; pAB <- 0.25
# D <- pAB - pA * pB
# cat(sprintf("D = %.3f;  r^2 = %.3f\n", D, D^2 / (pA * (1 - pA) * pB * (1 - pB))))

#' **Explanation.** The pair co-occurs more than chance ($D > 0$) but $r^2$ is
#' small: one SNP is a poor proxy for the other.
#'
#' ## Problem 3: A Mendelian randomisation estimate
#'
#' **Your task.** Three independent SNPs have effects on the exposure
#' $\hat\beta_X = (0.10, 0.20, 0.15)$ and on the outcome
#' $\hat\beta_Y = (0.05, 0.09, 0.08)$, all with $\sigma_Y = 0.02$. Compute the
#' IVW estimate (eq. (24.9)).
#'
#' **What you should see.** 0.483.

#+ problem3
exercise({
  bX <- c(0.10, 0.20, 0.15); bY <- c(0.05, 0.09, 0.08); sY <- rep(0.02, 3)
  ivw <- sum(bX * bY / sY^2) / sum(.___^2 / sY^2)
  cat(sprintf("IVW estimate = %.3f\n", ivw))
})
## SOLUTION (uncomment to check)
# bX <- c(0.10, 0.20, 0.15); bY <- c(0.05, 0.09, 0.08); sY <- rep(0.02, 3)
# ivw <- sum(bX * bY / sY^2) / sum(bX^2 / sY^2)
# cat(sprintf("IVW estimate = %.3f\n", ivw))

#' **Explanation.** IVW is a weighted regression of $\hat\beta_Y$ on
#' $\hat\beta_X$ through the origin. It is valid only if the SNPs affect the
#' outcome solely through the exposure (exclusion restriction), which cannot be
#' tested; MR-Egger and weighted-median estimates are sensitivity analyses.
#'
#' ## What to take away
#'
#' 1. QC first: [MAF](../../../glossary.md#minor-allele-frequency), call rate, HWE within ancestry groups.
#' 2. Ancestry confounds GWAS; adjust with PCs or an LMM and check
#'    $\lambda_{GC}$ and the Q-Q plot.
#' 3. Use $5\times10^{-8}$; hits come in LD blocks: clump, then fine-map.
#' 4. Evaluate polygenic scores only in independent people, and report ancestry.
#' 5. [Mendelian randomisation](../../../glossary.md#instrumental-variable-and-mendelian-randomisation) rests on an untestable exclusion restriction.
#'
#' **Next:** [Applied 25](25_proteomics_missing_values.nb.html).
