#' ---
#' title: "Applied 43 - [Fine-mapping](../../../glossary.md#fine-mapping-and-credible-set), [colocalisation](../../../glossary.md#colocalisation), and [heritability](../../../glossary.md#heritability)"
#' output: html_notebook
#' ---
#'

#' # Applied 43: Fine-mapping, colocalisation, and heritability
#'
#' **Curriculum link:** `stats.md` -> Topic 43, equations (43.1)-(43.8)
#' ([Topic 43](../../../stats.md#topic-43-fine-mapping-colocalisation-and-heritability))
#' **Core modules used:** 24 ([GWAS](../../../glossary.md#gwas)), 33 ([Bayes factors](../../../glossary.md#bayes-factor)), 32 (instruments), 08 (selection)
#'
#' **Next:** [Applied 44 Power and design for omics](44_power_and_design_for_omics.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | GWAS summary statistics at a locus, an eQTL study for colocalisation, genome-wide LD scores |
#' | **Here** | a 60-SNP locus with strong [LD](../../../glossary.md#linkage-disequilibrium) and one causal variant; a polygenic genome of 2,000 [SNPs](../../../glossary.md#snp); 30 MR instruments |
#'
#' **What Applied 24 left unfinished.** A GWAS hit is a region, not a variant;
#' a shared hit is not a shared cause; and a significant effect estimate is too
#' large.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | approximate Bayes factors, PIPs and credible sets, eq. (43.1)-(43.3) | vectorised per-SNP regression |
#' | colocalisation, eq. (43.4) | combining Bayes factors across traits |
#' | LD score regression, eq. (43.5)-(43.6) | regressing [chi-square](../../../glossary.md#chi-square-distribution) on LD scores |
#' | MR-Egger and weighted median, eq. (43.7) | weighted regression, weighted median |
#' | the winner's curse, eq. (43.8) | selection on significance |
#'
#' **Where this fits.** Applied 24 found associated loci. This module asks
#' which variant is causal (Bayes factors, Module 33), whether two traits share
#' it, how heritable a trait is, and why discovery [effect sizes](../../../glossary.md#effect-size) are inflated
#' (Module 08).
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

course_setup("43_advanced_statistical_genetics")
set.seed(43)

#' ## 1. A locus with LD and one causal variant
#'
#' **What this cell does.** Simulates 2,000 people at 60 neighbouring SNPs with
#' strong LD (correlated latent haplotypes), a trait caused only by SNP 30, and
#' runs the per-SNP regression. **Output:** a locus plot coloured by $r^2$ with
#' the causal SNP.

#+ locus
n <- 2000; P <- 60
genotypes <- function(n_, P_, rho) {
  hap <- function() { z <- matrix(0, n_, P_); z[, 1] <- rnorm(n_)
    for (k in 2:P_) z[, k] <- rho * z[, k - 1] + sqrt(1 - rho^2) * rnorm(n_)
    (z > 0.3) * 1 }
  hap() + hap()
}
Gm <- genotypes(n, P, 0.95)
causal <- 30
y1 <- 0.12 * (Gm[, causal] - mean(Gm[, causal])) + rnorm(n)
marginal <- function(Gx, y_) {
  Gc <- scale(Gx, scale = FALSE); yc <- y_ - mean(y_); sxx <- colSums(Gc^2)
  b <- drop(crossprod(Gc, yc)) / sxx; res <- yc - sweep(Gc, 2, b, "*")
  list(b = b, s = sqrt(colSums(res^2) / (length(y_) - 2) / sxx))
}
m1 <- marginal(Gm, y1); b1 <- m1$b; s1 <- m1$s; p1 <- 2 * pnorm(-abs(b1 / s1))
r2c <- cor(Gm)[causal, ]^2
show_plot("locus", function() {
  pal <- hcl.colors(100, "Plasma")
  plot(1:P, -log10(p1), pch = 19, col = pal[pmax(1, ceiling(r2c * 100))], xlab = "SNP position", ylab = "-log10 p",
       main = sprintf("Lead SNP: %d; causal SNP: %d", which.min(p1), causal))
  abline(v = causal, lty = 3)
  legend("topleft", c("r^2 = 0", "r^2 = 0.5", "r^2 = 1"), col = pal[c(1, 50, 100)], pch = 19, bty = "n", cex = 0.8)
}, width = 7, height = 3.8)

#' **What you see.** A tower of significant SNPs, coloured by their LD with
#' the causal one; the lead SNP may or may not be the causal SNP.
#'
#' ## 2. Fine-mapping: PIPs and a credible set
#'
#' For each SNP, the approximate Bayes factor (eq. (43.1)) under a prior
#' $\beta\sim\mathcal N(0, W)$ is
#'
#' $$\text{ABF} = \sqrt{\frac{s^2}{s^2+W}}\exp\!\Big(\frac{W}{s^2+W}\cdot\frac{\hat\beta^2}{2s^2}\Big)$$
#'
#' where $\hat\beta$ and $s$ are the SNP's estimate and [standard error](../../../glossary.md#standard-error) and $W$
#' the prior [variance](../../../glossary.md#variance) of true effects ($0.15^2$ here). Assuming exactly one
#' causal variant, the [posterior](../../../glossary.md#prior-and-posterior) inclusion probability (eq. (43.2)) is
#' $\text{PIP}_j = \text{ABF}_j/\sum_k \text{ABF}_k$, and the 95% credible set
#' (eq. (43.3)) is the smallest set of SNPs whose PIPs sum to at least 0.95.
#'
#' **What this cell does.** Computes ABFs (on the log scale to avoid overflow),
#' PIPs and the credible set. **Output:** a figure.

#+ pip
W <- 0.15^2
log_abf <- function(b, s) 0.5 * log(s^2 / (s^2 + W)) + W / (s^2 + W) * b^2 / (2 * s^2)    # (43.1)
la1 <- log_abf(b1, s1); pip <- exp(la1 - max(la1)); pip <- pip / sum(pip)                # (43.2)
ord <- order(-pip); cs <- ord[1:which(cumsum(pip[ord]) >= 0.95)[1]]                      # (43.3)
show_plot("pip", function() {
  barplot(pip, names.arg = 1:P, col = ifelse(1:P %in% cs, COL["red"], COL["grey"]), border = NA, xlab = "SNP position", ylab = "PIP",
          main = sprintf("95%% credible set: %d SNPs (red); contains the causal SNP: %s", length(cs), causal %in% cs), cex.names = 0.6)
}, width = 7, height = 3.6)

#' **What you see.** Probability is spread over the SNPs in tight LD with the
#' causal one; the credible set is the honest answer. Its 95% claim holds only
#' if there is exactly one causal variant (SuSiE and FINEMAP relax this).
#'
#' ## 3. Colocalisation
#'
#' Do two traits (say a disease and a gene's expression) share a causal
#' variant? Five hypotheses: neither ($H_0$), only trait 1 ($H_1$), only trait 2
#' ($H_2$), both with different variants ($H_3$), both with the same variant
#' ($H_4$). With per-SNP Bayes factors and prior probabilities $p_1$, $p_2$
#' (a SNP is causal for one trait) and $p_{12}$ (for both), eq. (43.4) gives
#' $\Pr(H_4\mid\text{data}) \propto p_{12}\sum_j \text{ABF}^{(1)}_j\text{ABF}^{(2)}_j$;
#' the others are $H_1 \propto p_1\sum_j\text{ABF}^{(1)}_j$,
#' $H_2 \propto p_2\sum_j\text{ABF}^{(2)}_j$,
#' $H_3 \propto p_1p_2\big(\sum_j\text{ABF}^{(1)}_j\sum_k\text{ABF}^{(2)}_k - \sum_j\text{ABF}^{(1)}_j\text{ABF}^{(2)}_j\big)$
#' and $H_0 \propto 1$.
#'
#' **What this cell does.** Simulates an expression trait caused (a) by the
#' same SNP 30 or (b) by SNP 45, and computes the five posteriors with
#' $p_1 = p_2 = 10^{-4}$, $p_{12} = 10^{-5}$. **Output:** a figure.

#+ coloc
coloc <- function(la_a, la_b, p1_ = 1e-4, p2_ = 1e-4, p12 = 1e-5) {
  m_ <- max(la_a, la_b); A <- exp(la_a - m_); B <- exp(la_b - m_); sc <- exp(-m_)       # rescaled to avoid overflow
  h <- c(sc * sc, p1_ * sum(A) * sc, p2_ * sum(B) * sc, p1_ * p2_ * (sum(A) * sum(B) - sum(A * B)), p12 * sum(A * B))
  h / sum(h)
}
post <- sapply(c(causal, 45), function(snp) {
  y2 <- 0.15 * (Gm[, snp] - mean(Gm[, snp])) + rnorm(n); m2 <- marginal(Gm, y2); coloc(la1, log_abf(m2$b, m2$s))
})
colnames(post) <- c("same causal SNP", "different SNP (45)")
show_plot("coloc", function() {
  barplot(t(post), beside = TRUE, names.arg = c("H0", "H1", "H2", "H3", "H4 (shared)"), col = COL[c("green", "orange")],
          ylab = "posterior probability", main = "Colocalisation (43.4)")
  legend("topleft", colnames(post), fill = COL[c("green", "orange")], bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)

#' **What you see.** With a shared causal SNP, $H_4$ dominates. With a
#' different SNP 15 positions away, weight moves to $H_3$ (distinct causal
#' variants), though in strong LD the two can be hard to separate: two
#' overlapping GWAS towers are not evidence of a shared cause.
#'
#' ## 4. Polygenicity or confounding? LD score regression
#'
#' Eq. (43.5)-(43.6):
#' $\mathbb E[\chi^2_j] = \frac{Nh^2}{M}\ell_j + 1 + Na$ and
#' $\hat h^2 = \frac{M}{N}\times\text{slope}$, where $\chi^2_j$ is SNP $j$'s
#' association statistic, $\ell_j = \sum_k r^2_{jk}$ its LD score (how much it
#' tags), $N$ the sample size, $M$ the number of SNPs, $h^2$ the SNP
#' heritability and $a$ [confounding](../../../glossary.md#confounder). Polygenic signal raises the slope;
#' confounding raises the intercept.
#'
#' **What this cell does.** Simulates 3,000 people and 2,000 SNPs in 100
#' blocks with different LD strengths, a trait with heritability 0.3 spread over
#' all SNPs, computes LD scores and $\chi^2$, and regresses one on the other.
#' **Output:** a figure.

#+ ldsc
N4 <- 3000; M4 <- 2000; blk <- 20
G4 <- do.call(cbind, lapply(1:(M4 / blk), function(b) genotypes(N4, blk, runif(1, 0, 0.95))))
G4s <- scale(G4)
beta4 <- rnorm(M4, 0, sqrt(0.3 / M4))
y4 <- drop(G4s %*% beta4) + rnorm(N4, 0, sqrt(0.7))
z4 <- drop(crossprod(G4s, y4 - mean(y4))) / sqrt(N4 * var(y4) * (N4 - 1) / N4); chi2 <- z4^2
ld <- unlist(lapply(1:(M4 / blk), function(b) colSums(cor(G4s[, ((b - 1) * blk + 1):(b * blk)])^2)))
cf <- coef(lm(chi2 ~ ld)); icpt <- cf[1]; slope <- cf[2]
bins <- findInterval(ld, quantile(ld, seq(0.05, 0.95, length.out = 19)))
show_plot("ldsc", function() {
  mx <- tapply(ld, bins, mean); my <- tapply(chi2, bins, mean)
  plot(mx, my, pch = 19, col = COL["blue"], xlab = "LD score", ylab = "mean chi-square",
       main = sprintf("h2 estimate = M/N x slope = %.2f (truth 0.3)", M4 / N4 * slope))
  abline(icpt, slope, col = COL["red"], lwd = 2)
  legend("topleft", c("mean chi-square per LD-score bin", sprintf("intercept %.2f, slope %.4f", icpt, slope)), col = COL[c("blue", "red")],
         pch = c(19, NA), lty = c(NA, 1), bty = "n", cex = 0.8)
}, width = 6.5, height = 4)

#' **What you see.** SNPs that tag more of their neighbours have larger
#' $\chi^2$: the slope. The intercept is near 1 (no confounding), and the slope
#' recovers a heritability near 0.3 (noisily, with only 2,000 SNPs). Genomic
#' inflation $\lambda_{GC}$ (Applied 24) would be above 1 here too; LDSC tells
#' polygenicity (slope) from confounding (intercept).
#'
#' ## 5. Mendelian randomisation with invalid instruments
#'
#' IVW (eq. (24.9)) assumes every instrument is valid. MR-Egger (eq. (43.7))
#' fits $\hat\beta_j = \beta_0 + \beta\hat\gamma_j + \epsilon_j$ (weighted by
#' $1/\sigma_j^2$), where $\hat\gamma_j$ is instrument $j$'s effect on the
#' exposure, $\hat\beta_j$ its effect on the outcome, $\beta$ the causal effect
#' and the intercept $\beta_0$ the average direct (pleiotropic) effect. The
#' weighted median of the ratios $\hat\beta_j/\hat\gamma_j$ is consistent if at
#' least half the weight comes from valid instruments.
#'
#' **What this cell does.** 30 instruments, true causal effect 0.3; 10 of them
#' also affect the outcome directly (positive pleiotropy). Compares IVW,
#' MR-Egger and the weighted median. **Output:** a figure.

#+ mr
J <- 30; gam <- runif(J, 0.05, 0.2); se_y <- rep(0.01, J)
pleio <- ifelse(1:J <= 10, runif(J, 0.02, 0.05), 0)
bY <- 0.3 * gam + pleio + rnorm(J, 0, se_y); gX <- gam + rnorm(J, 0, 0.005)
w_ <- 1 / se_y^2
ivw <- sum(w_ * gX * bY) / sum(w_ * gX^2)
egger <- coef(summary(lm(bY ~ gX, weights = w_)))
ratio <- bY / gX; wr <- gX^2 / se_y^2; o_ <- order(ratio); cw <- cumsum(wr[o_]) / sum(wr)
wmed <- ratio[o_][which(cw >= 0.5)[1]]
show_plot("mendelian_randomisation", function() {
  plot(gX, bY, pch = 19, col = ifelse(pleio > 0, COL["red"], COL["blue"]), xlim = c(0, 0.21), ylim = c(0, max(bY)),
       xlab = "instrument effect on exposure", ylab = "instrument effect on outcome", main = "Red instruments are pleiotropic")
  abline(0, 0.3, lty = 2); abline(0, ivw, col = COL["orange"]); abline(egger[1, 1], egger[2, 1], col = COL["green"]); abline(0, wmed, col = COL["purple"])
  legend("topleft", c("truth 0.30", sprintf("IVW %.2f", ivw), sprintf("MR-Egger %.2f (intercept p = %.1e)", egger[2, 1], egger[1, 4]),
                      sprintf("weighted median %.2f", wmed)), col = c("black", COL[c("orange", "green", "purple")]), lty = c(2, 1, 1, 1), bty = "n", cex = 0.7)
}, width = 6.5, height = 4.2)

#' **What you see.** IVW is pulled upward by the pleiotropic instruments.
#' MR-Egger's intercept flags the directional pleiotropy and its slope moves
#' towards the truth (with a wide interval); the weighted median, relying on the
#' valid majority, is closest. Report all of them and compare.
#'
#' ## 6. The winner's curse
#'
#' An effect estimated in the same data that declared it significant is
#' [biased](../../../glossary.md#bias) away from 0 (eq. (43.8)):
#'
#' $$\mathbb E[\hat\beta\mid|\hat\beta|>c] \approx \beta + s\frac{\phi(c/s - \beta/s)}{1-\Phi(c/s-\beta/s)}$$
#'
#' where $\beta$ is the true effect, $s$ the standard error, $c$ the
#' significance threshold on the effect scale and $\phi$, $\Phi$ the standard
#' normal density and cdf (the formula ignores the negligible lower tail).
#'
#' **What this cell does.** 100,000 replicate estimates of a true effect 0.05
#' with SE 0.02; keeps those passing $|z| > 3$ and compares their mean with the
#' truth and the formula. **Output:** a figure.

#+ winner
beta_t <- 0.05; se_ <- 0.02; c_ <- 3 * 0.02
est <- rnorm(1e5, beta_t, se_); sel <- abs(est) > c_
a_ <- c_ / se_ - beta_t / se_; formula <- beta_t + se_ * dnorm(a_) / pnorm(a_, lower.tail = FALSE)
show_plot("winners_curse", function() {
  b_ <- seq(-0.06, 0.16, length.out = 89)
  h0 <- hist(pmin(pmax(est[!sel], -0.059), 0.159), b_, plot = FALSE); h1 <- hist(pmin(pmax(est[sel], -0.059), 0.159), b_, plot = FALSE)
  plot(NA, xlim = c(-0.04, 0.14), ylim = c(0, max(h0$counts, h1$counts)), xlab = "estimated effect", ylab = "replicates",
       main = sprintf("Only %.0f%% pass, and they overestimate", 100 * mean(sel)))
  rect(b_[-89], 0, b_[-1], h0$counts, col = COL["grey"], border = NA); rect(b_[-89], 0, b_[-1], h1$counts, col = COL["red"], border = NA)
  abline(v = c(beta_t, mean(est[sel]), formula), lty = c(1, 2, 3))
  legend("topright", c("not significant", "significant (|z| > 3)", "truth 0.050", sprintf("mean if significant %.3f", mean(est[sel])),
                       sprintf("(43.8) %.3f", formula)), fill = c(COL[c("grey", "red")], NA, NA, NA), border = NA, lty = c(NA, NA, 1, 2, 3), bty = "n", cex = 0.7)
}, width = 6.5, height = 3.8)

#' **What you see.** Only the estimates that happened to come out large pass
#' the threshold; their average is well above the truth, as (43.8) predicts.
#' A replication powered on the discovery estimate will be underpowered.
#'
#' # Problems
#'
#' ## Problem 1: An approximate Bayes factor
#'
#' **Your task.** Compute the ABF (eq. (43.1)) for $\hat\beta = 0.1$,
#' $s = 0.02$, $W = 0.15^2$.
#'
#' **What you should see.** About $2.85\times10^4$.

#+ problem1
exercise({
  b_1 <- 0.1; s_1 <- 0.02
  cat(sprintf("ABF = %.3g\n", exp(log_abf(b_1, .___))))
})
## SOLUTION (uncomment to check)
# b_1 <- 0.1; s_1 <- 0.02
# cat(sprintf("ABF = %.3g\n", exp(log_abf(b_1, s_1))))

#' **Explanation.** $z = 5$ gives $e^{0.98\times12.5}$ from the exponential
#' term, discounted by $\sqrt{s^2/(s^2+W)} = 0.13$ for the vague alternative.
#'
#' ## Problem 2: Build a credible set
#'
#' **Your task.** PIPs sorted from largest are 0.5, 0.3, 0.1, 0.05, 0.05. How
#' many SNPs are in the 95% credible set (eq. (43.3))?
#'
#' **What you should see.** 4.

#+ problem2
exercise({
  pips <- c(0.5, 0.3, 0.1, 0.05, 0.05)
  cat("credible set size:", which(round(cumsum(pips), 10) >= .___)[1], "\n")
})
## SOLUTION (uncomment to check)
# pips <- c(0.5, 0.3, 0.1, 0.05, 0.05)
# cat("credible set size:", which(round(cumsum(pips), 10) >= 0.95)[1], "\n")

#' **Explanation.** Cumulative sums 0.5, 0.8, 0.9, 0.95: four SNPs reach 95%.
#' (The sums are rounded because floating-point addition can land a hair under 0.95.)
#'
#' ## Problem 3: Heritability from an LDSC slope
#'
#' **Your task.** $M = 10^6$ SNPs, $N = 10^5$ people, slope 0.03. Compute
#' $\hat h^2$ (eq. (43.6)).
#'
#' **What you should see.** 0.30.

#+ problem3
exercise({
  M_ <- 1e6; N_ <- 1e5; slope_ <- 0.03
  cat(sprintf("h2 = %.2f\n", M_ / .___ * slope_))
})
## SOLUTION (uncomment to check)
# M_ <- 1e6; N_ <- 1e5; slope_ <- 0.03
# cat(sprintf("h2 = %.2f\n", M_ / N_ * slope_))

#' **Explanation.** The slope is the per-LD-score increase in $\chi^2$, which
#' scales with $Nh^2/M$.
#'
#' ## What to take away
#'
#' 1. Report credible sets with PIPs, not a lead SNP; check the
#'    single-causal-variant assumption.
#' 2. Overlapping signals are not shared causes; colocalise.
#' 3. LDSC separates polygenicity (slope) from confounding (intercept).
#' 4. With possibly invalid instruments, compare IVW, MR-Egger and median
#'    [estimators](../../../glossary.md#estimator).
#' 5. Discovery effect sizes are inflated; shrink them before planning
#'    replication.
#'
#' **Next:** [Applied 44](44_power_and_design_for_omics.nb.html).
