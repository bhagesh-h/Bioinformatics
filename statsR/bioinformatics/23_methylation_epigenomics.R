#' ---
#' title: "Applied 23 - DNA methylation and epigenomics"
#' output: html_notebook
#' ---
#'

#' # Applied 23: DNA methylation and epigenomics
#'
#' **Curriculum link:** `stats.md` -> Topic 23, equations (23.1)-(23.3b)
#' ([Topic 23](../../../stats.md#topic-23-dna-methylation-and-epigenomics))
#' **Core modules used:** 02 (M-values), 11 ([linear models](../../../glossary.md#linear-regression)), 13 ([GLMs](../../../glossary.md#generalised-linear-model)), 32 ([confounder](../../../glossary.md#confounder) or [mediator](../../../glossary.md#mediator)), 33 (beta-binomial)
#'
#' **Next:** [Applied 24 GWAS](24_gwas_association.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | Illumina EPIC whole-blood case/control cohort; a bisulfite-sequencing counterpart |
#' | **Key confounder** | **Blood cell composition**, usually the largest signal |
#' | **Here** | Simulated: 60 people, 2,000 CpGs, 2 blood cell types, and a known truth |
#'
#' **The three decisions.** Which scale to model on (beta or M), what to do about
#' cell composition, and whether to test single [CpGs](../../../glossary.md#cpg) or regions.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [beta and M-values](../../../glossary.md#beta-value-and-m-value), eq. (23.1) | logit base 2 and its inverse |
#' | probe-wise linear models, with and without adjustment | vectorised [least squares](../../../glossary.md#least-squares) over many CpGs |
#' | reference-based [deconvolution](../../../glossary.md#deconvolution), eq. (23.3) | constrained least squares |
#' | [beta-binomial](../../../glossary.md#beta-binomial-distribution) models for bisulfite counts, eq. (23.2) | maximising a [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) with `optim` |
#' | regions versus positions | running means and label [permutation](../../../glossary.md#permutation-test) |
#'
#' **Where this fits.** Methylation brings bounded proportions (beta values)
#' and a dominant confounder, cell composition, whose causal role must be
#' decided (Module 32). It also uses deconvolution (Applied 42) and region-
#' level testing.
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

course_setup("23_methylation_epigenomics")
set.seed(23)
to_beta <- function(M) 2^M / (2^M + 1)              # inverse of (23.1)
to_M <- function(b) log2(b / (1 - b))               # (23.1)

#' ## 1. Beta values and M-values
#'
#' From methylated and unmethylated intensities (eq. (23.1)):
#'
#' $$\beta = \frac{M_{\text{int}}}{M_{\text{int}} + U_{\text{int}} + \alpha},\qquad M = \log_2\frac{\beta}{1-\beta}$$
#'
#' where $M_{\text{int}}$ and $U_{\text{int}}$ are the methylated and
#' unmethylated intensities, $\alpha$ (about 100) stabilises dim probes, $\beta$
#' is the fraction methylated and $M$ the M-value. $\beta$ is bounded by 0 and
#' 1, so its spread shrinks near the bounds.
#'
#' **What this cell does.** Simulates 3,000 CpGs x 20 samples with the same
#' noise on the M scale, then plots each CpG's SD against its mean on both
#' scales. **Output:** a two-panel figure.

#+ betam
Mmu <- rnorm(3000, 0, 2.5); Mx <- Mmu + matrix(rnorm(3000 * 20, 0, 0.4), 3000); Bx <- to_beta(Mx)
show_plot("beta_vs_m", function() {
  par(mfrow = c(1, 2))
  plot(rowMeans(Bx), apply(Bx, 1, sd), pch = 19, cex = 0.3, col = COL["orange"], xlab = "mean beta", ylab = "SD across samples",
       main = "Beta scale: spread depends on the mean")
  plot(rowMeans(Mx), apply(Mx, 1, sd), pch = 19, cex = 0.3, col = COL["blue"], ylim = c(0, 0.8), xlab = "mean M-value", ylab = "SD across samples",
       main = "M scale: roughly constant spread")
}, width = 10, height = 3.8)

#' **What you see.** On the beta scale an arch: CpGs near 0 or 1 barely vary,
#' mid-range CpGs vary a lot, which breaks the equal-variance assumption of a
#' linear model. On the M scale the spread is flat. **Model on M, report on
#' beta.**
#'
#' ## 2. A whole-blood cohort where cell composition confounds
#'
#' **What this cell does.** Simulates 60 people (30 cases) whose blood is a mix
#' of neutrophils (fraction $w$) and lymphocytes; cases have about 10 points more
#' neutrophils. 300 CpGs differ strongly between the two cell types; 60 other
#' CpGs are directly changed by disease (+0.8 on the M scale); the rest do
#' nothing. Each sample's beta is the mixture of the two cell-type profiles.
#' **Output:** a figure of $w$ by group.

#+ cohort
n <- 60; P <- 2000
case <- rep(0:1, each = 30)
w <- pmin(pmax(rnorm(n, 0.55 + 0.10 * case, 0.08), 0.2), 0.9)      # neutrophil fraction
Mb <- rnorm(P, 0, 2); dcell <- ifelse(1:P <= 300, 1.5, 0)
B_neu <- to_beta(Mb + dcell); B_lym <- to_beta(Mb - dcell)          # cell-type reference profiles
mix <- outer(w, B_neu) + outer(1 - w, B_lym)                        # 60 x 2000 betas
direct <- numeric(P); direct[301:360] <- 0.8
M <- to_M(mix) + outer(case, direct) + matrix(rnorm(n * P, 0, 0.4), n)
cls <- ifelse(1:P <= 300, "cell-type CpG", ifelse(direct > 0, "disease CpG", "null CpG"))
show_plot("composition", function() {
  boxplot(w ~ factor(case, labels = c("control", "case")), xlab = "", ylab = "neutrophil fraction w", main = "Cases have more neutrophils",
          col = COL[c("blue", "red")])
}, width = 5, height = 3.6)

#' **What you see.** Composition differs between groups, so every CpG that
#' differs between neutrophils and lymphocytes will also differ between cases
#' and controls, whether or not the disease touches it directly.
#'
#' ## 3. Reference-based deconvolution
#'
#' With a reference matrix $\mathbf R$ of sorted-cell methylation (one column per
#' cell type), eq. (23.3) estimates each sample's proportions:
#'
#' $$\hat{\mathbf w}_j = \arg\min_{\mathbf w\ge0,\ \sum_c w_c = 1}\big\|\mathbf y_j - \mathbf R\mathbf w\big\|_2^2$$
#'
#' where $\mathbf y_j$ is sample $j$'s beta profile over the reference CpGs. With
#' two cell types, $\mathbf w = (w, 1-w)$ and the solution has a closed form:
#' $\hat w = \langle \mathbf y - \mathbf r_2,\ \mathbf r_1 - \mathbf r_2\rangle / \|\mathbf r_1 - \mathbf r_2\|^2$,
#' clipped to $[0, 1]$ (a projection; more cell types need quadratic
#' programming).
#'
#' **What this cell does.** Estimates $w$ from the 300 cell-type CpGs using the
#' known reference profiles and compares with the truth. **Output:** a figure.

#+ deconv
ref <- 1:300; d_ref <- B_neu[ref] - B_lym[ref]
Bobs <- to_beta(M)
w_hat <- pmin(pmax(drop(sweep(Bobs[, ref], 2, B_lym[ref]) %*% d_ref) / sum(d_ref^2), 0), 1)   # (23.3), two cell types
show_plot("deconvolution", function() {
  plot(w, w_hat, pch = 19, col = ifelse(case == 1, COL["red"], COL["blue"]), xlab = "true neutrophil fraction", ylab = "estimated (23.3)",
       main = sprintf("Deconvolution: r = %.3f", cor(w, w_hat)))
  abline(0, 1, lty = 2)
}, width = 5, height = 4.2)

#' **What you see.** The estimates track the truth closely (red cases sit to
#' the right). With real data the reference comes from sorted cells (for
#' example the FlowSorted packages).
#'
#' ## 4. Probe-wise tests, with and without the composition
#'
#' **What this cell does.** For every CpG fits $M \sim \text{case}$ and
#' $M \sim \text{case} + \hat w$ by least squares (all CpGs at once), applies [BH](../../../glossary.md#benjamini-hochberg),
#' and counts discoveries by CpG class. **Output:** a figure.

#+ probewise
case_pvals <- function(Xd) {
  fit <- lm.fit(Xd, M); df_ <- n - ncol(Xd)
  s2 <- colSums(fit$residuals^2) / df_
  t_ <- fit$coefficients[2, ] / sqrt(s2 * solve(crossprod(Xd))[2, 2])
  2 * pt(-abs(t_), df_)
}
fits <- list("M ~ case" = case_pvals(cbind(1, case)), "M ~ case + w_hat" = case_pvals(cbind(1, case, w_hat)))
counts <- t(sapply(fits, function(p) tapply(p.adjust(p, "BH") < 0.05, cls, sum)))
show_plot("adjustment", function() {
  par(mar = c(4.5, 9, 3, 1))
  barplot(t(counts[2:1, ]), horiz = TRUE, las = 1, col = COL[c("orange", "green", "grey")], xlab = "CpGs with BH-adjusted p < 0.05",
          main = "Unadjusted, the cell-type CpGs swamp the list")
  legend("bottomright", colnames(counts), fill = COL[c("orange", "green", "grey")], bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)
show_table(counts)

#' **What you see.** Without adjustment most discoveries are cell-type CpGs
#' (orange): real differences between groups, but caused by composition. With
#' $\hat w$ in the model, the list is essentially the 60 disease CpGs. Whether
#' to adjust is a causal question (Module 32): if composition is a
#' **confounder**, adjust; if the disease acts **through** composition (a
#' mediator), adjusting removes part of the effect you want; and composition may
#' be the outcome of interest itself.
#'
#' ## 5. Bisulfite sequencing needs a beta-binomial
#'
#' Sequencing gives $y_{ij}$ methylated reads out of $N_{ij}$ at CpG $i$ in
#' sample $j$. Eq. (23.2):
#'
#' $$y_{ij}\mid\pi_{ij}\sim\mathrm{Bin}(N_{ij},\pi_{ij}),\quad \pi_{ij}\sim\mathrm{Beta}(a_{ij},b_{ij}),\quad \operatorname{logit}\mathbb E[\pi_{ij}] = \mathbf x_j^\top\boldsymbol\beta_i$$
#'
#' where $\pi_{ij}$ is the sample's true methylation fraction, varying between
#' people. Its [variance](../../../glossary.md#variance) $N\pi(1-\pi)[1+(N-1)\rho]$, with $\rho = 1/(a+b+1)$,
#' exceeds the [binomial](../../../glossary.md#binomial-distribution)'s: a plain binomial model treats a 200x CpG as 100 times
#' more certain than a 2x one and ignores biological variability.
#'
#' **What this cell does.** 300 CpGs with **no** group difference, 10 vs 10
#' samples, coverage from 2 to 200 reads, between-person variability
#' $\rho = 0.05$. Tests each CpG with a [likelihood ratio test](../../../glossary.md#wald-and-likelihood-ratio-tests) (Module 13) under
#' a binomial model (closed form) and a beta-binomial model (maximised
#' numerically). **Output:** a figure of the false positive rates.

#+ bisulfite
grp <- rep(0:1, each = 10); theta <- 1 / 0.05 - 1                   # a + b, so rho = 1 / (a + b + 1) = 0.05
bb_nll <- function(par, y, N, X_) {
  mu_ <- plogis(drop(X_ %*% par[-length(par)])); th <- exp(par[length(par)])
  a_ <- mu_ * th; b_ <- (1 - mu_) * th
  -sum(lchoose(N, y) + lbeta(y + a_, N - y + b_) - lbeta(a_, b_))
}
binom_ll <- function(y, N, groups) sum(sapply(unique(groups), function(g_) {
  p_ <- min(max(sum(y[groups == g_]) / sum(N[groups == g_]), 1e-9), 1 - 1e-9)
  sum(y[groups == g_] * log(p_) + (N - y)[groups == g_] * log(1 - p_)) }))
X1 <- cbind(1, grp); X0 <- matrix(1, 20, 1)
pv <- t(replicate(300, {
  N <- round(exp(runif(20, log(2), log(200))))
  mu0 <- runif(1, 0.2, 0.8); y <- rbinom(20, N, rbeta(20, mu0 * theta, (1 - mu0) * theta))
  p_b <- pchisq(2 * (binom_ll(y, N, grp) - binom_ll(y, N, rep(0, 20))), 1, lower.tail = FALSE)
  f1 <- optim(c(0, 0, 2), bb_nll, y = y, N = N, X_ = X1, control = list(maxit = 2000))
  f0 <- optim(c(0, 2), bb_nll, y = y, N = N, X_ = X0, control = list(maxit = 2000))
  c(p_b, pchisq(max(0, 2 * (f0$value - f1$value)), 1, lower.tail = FALSE))
}))
fpr <- c("binomial LRT" = mean(pv[, 1] < 0.05), "beta-binomial LRT (23.2)" = mean(pv[, 2] < 0.05))
show_plot("betabinomial", function() {
  par(mar = c(4.5, 12, 3, 1))
  barplot(rev(fpr), horiz = TRUE, las = 1, col = COL[c("blue", "red")], xlab = "false positive rate (300 null CpGs)",
          main = "Ignoring between-person variability inflates errors")
  abline(v = 0.05, lty = 2)
}, width = 6, height = 3.4)

#' **What you see.** The binomial model calls a large share of null CpGs
#' significant: it treats reads as the replicates and ignores that people
#' differ. The beta-binomial holds close to 5%. (DSS, methylKit with
#' [overdispersion](../../../glossary.md#overdispersion), and edgeR's methylation workflow all build this in.)
#'
#' ## 6. Regions beat single positions
#'
#' Neighbouring CpGs are correlated and often change together. Combining
#' adjacent statistics gains [power](../../../glossary.md#power), but the [correlation](../../../glossary.md#correlation) makes naive combination
#' anti-conservative, so significance is assessed by permuting sample labels.
#'
#' **What this cell does.** 200 CpGs along a region with correlated noise
#' (AR(1), correlation 0.7 between neighbours), 20 vs 20 samples, and a
#' differentially methylated region at CpGs 90-110 (+0.4 on the M scale).
#' Computes per-CpG t statistics, a running mean over 7 CpGs, and a permutation
#' threshold for the maximum running mean. **Output:** a two-panel figure.

#+ regions
nC <- 200; pos <- 1:nC; g6 <- rep(0:1, each = 20)
E6 <- matrix(0, 40, nC); E6[, 1] <- rnorm(40)
for (k in 2:nC) E6[, k] <- 0.7 * E6[, k - 1] + sqrt(1 - 0.49) * rnorm(40)
M6 <- 0.5 * E6 + outer(g6, ifelse(pos >= 91 & pos <= 111, 0.4, 0))
tstats <- function(labels) apply(M6, 2, function(v) t.test(v[labels == 1], v[labels == 0], var.equal = TRUE)$statistic)
smooth <- function(t_) as.numeric(stats::filter(t_, rep(1 / 7, 7), sides = 2))
t_obs <- tstats(g6); p_cpg <- 2 * pt(-abs(t_obs), 38)
null_max <- replicate(300, max(abs(smooth(tstats(sample(g6)))), na.rm = TRUE))
thr <- quantile(null_max, 0.95)
show_plot("regions", function() {
  par(mfrow = c(2, 1), mar = c(2, 4.5, 2, 1))
  plot(pos, -log10(p_cpg), pch = 19, cex = 0.5, col = COL["grey"], xlab = "", ylab = "-log10 p per CpG", main = "Single CpGs versus a smoothed region statistic")
  rect(91, -1, 111, 100, col = adjustcolor(COL["orange"], 0.15), border = NA); abline(h = -log10(0.05 / nC), lty = 2, col = COL["red"])
  legend("topleft", c("Bonferroni, single CpGs", "true region"), lty = c(2, NA), fill = c(NA, adjustcolor(COL["orange"], 0.3)), border = NA,
         col = c(COL["red"], NA), bty = "n", cex = 0.8)
  par(mar = c(4.5, 4.5, 1, 1))
  plot(pos, smooth(t_obs), type = "l", col = COL["blue"], xlab = "CpG position", ylab = "running mean of t (7 CpGs)", ylim = range(c(smooth(t_obs), thr, -thr), na.rm = TRUE))
  rect(91, -100, 111, 100, col = adjustcolor(COL["orange"], 0.15), border = NA); abline(h = c(thr, -thr), lty = 2, col = COL["red"])
  legend("topleft", "permutation 95% threshold", lty = 2, col = COL["red"], bty = "n", cex = 0.8)
}, width = 8, height = 5.2)

#' **What you see.** Top: few single CpGs pass a [Bonferroni](../../../glossary.md#bonferroni-correction) line. Bottom: the
#' smoothed statistic rises clearly above the permutation threshold across the
#' true region. The permutation keeps the neighbour correlation intact, so the
#' threshold is honest.
#'
#' # Problems
#'
#' ## Problem 1: Report an M-value effect as a beta difference
#'
#' **Your task.** A CpG gains 1 unit on the M scale. Convert to beta at a
#' baseline beta of 0.5 and of 0.9.
#'
#' **What you should see.** From 0.5 to 0.667 (+0.167); from 0.9 to 0.947
#' (+0.047).

#+ problem1
exercise({
  for (b0 in c(0.5, 0.9)) { b1 <- to_beta(to_M(b0) + .___)
    cat(sprintf("baseline %.1f: new beta %.3f (change %+.3f)\n", b0, b1, b1 - b0)) }
})
## SOLUTION (uncomment to check)
# for (b0 in c(0.5, 0.9)) { b1 <- to_beta(to_M(b0) + 1)
#   cat(sprintf("baseline %.1f: new beta %.3f (change %+.3f)\n", b0, b1, b1 - b0)) }

#' **Explanation.** The same M-scale effect is a bigger beta change near 0.5
#' than near the bounds: report beta values at the actual baseline.
#'
#' ## Problem 2: How much overdispersion?
#'
#' **Your task.** With $\rho = 0.05$, compute the beta-binomial variance
#' inflation $1 + (N-1)\rho$ at coverage 2 and 200.
#'
#' **What you should see.** 1.05 and 10.95.

#+ problem2
exercise({
  rho2 <- 0.05
  for (N2 in c(2, 200)) cat(sprintf("N = %d: variance inflation %.2f\n", N2, 1 + (N2 - 1) * .___))
})
## SOLUTION (uncomment to check)
# rho2 <- 0.05
# for (N2 in c(2, 200)) cat(sprintf("N = %d: variance inflation %.2f\n", N2, 1 + (N2 - 1) * rho2))

#' **Explanation.** High-coverage CpGs are the most overdispersed relative to
#' the binomial: deep sequencing cannot remove person-to-person variability.
#'
#' ## Problem 3: Probe-number bias in gene-set tests
#'
#' **Your task.** If each probe is "significant" at random with probability
#' 0.05, compute the chance that a gene with $k = 1, 10, 40$ probes has at least
#' one hit: $1 - 0.95^k$.
#'
#' **What you should see.** 0.05, 0.40, 0.87.

#+ problem3
exercise({
  for (k3 in c(1, 10, 40)) cat(sprintf("k = %d: P(at least one hit) = %.2f\n", k3, 1 - 0.95^.___))
})
## SOLUTION (uncomment to check)
# for (k3 in c(1, 10, 40)) cat(sprintf("k = %d: P(at least one hit) = %.2f\n", k3, 1 - 0.95^k3))

#' **Explanation.** Probe-rich genes are "hit" far more often by chance, so
#' pathways full of them look enriched in every study; `missMethyl::gometh`
#' corrects for this.
#'
#' ## What to take away
#'
#' 1. Model on M-values, report on beta.
#' 2. Cell composition dominates blood methylation: estimate it (23.3) and decide
#'    its causal role before adjusting.
#' 3. Bisulfite counts need a beta-binomial model, not a binomial.
#' 4. Region-level statistics with permutation thresholds beat single CpGs.
#' 5. Correct gene-set tests for probes per gene.
#'
#' **Next:** [Applied 24](24_gwas_association.nb.html).
