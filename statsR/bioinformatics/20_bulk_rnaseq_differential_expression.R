#' ---
#' title: "Applied 20 - Bulk RNA-seq differential expression"
#' output: html_notebook
#' ---
#'

#' # Applied 20: Bulk RNA-seq differential expression
#'
#' **Curriculum link:** Topic 20, equations (20.1)-(20.7a)
#' ([Topic 20](../../../docs/topics/topic-20-bulk-rna-seq-differential-expression.md))
#' **Core modules used:** 04 ([negative binomial](../../../docs/terms/negative-binomial-distribution.md)), 08 ([FDR](../../../docs/terms/false-discovery-rate.md)), 13 ([GLM](../../../docs/terms/generalised-linear-model.md)), 19 (batch), 33 ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md))
#'
#' **Reading order:** step 48 of 72, about 75 minutes.
#' **Next:** [Applied 21 Single-cell pseudobulk](21_single_cell_pseudobulk.nb.html).
#'

#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | `airway` (Himes et al. 2014, GSE52778): 4 donors x (untreated, dexamethasone) |
#' | **Design** | Paired: each donor gives one untreated and one treated sample |
#' | **Assay** | Poly(A) RNA-seq, gene-level [read counts](../../../docs/terms/gene-expression-and-read-counts.md) |
#' | **Here** | Simulated with the same structure, so we know which genes truly change |
#'
#' **The biological question.** Which genes respond to dexamethasone in airway
#' smooth muscle cells, given that the four donors differ from each other?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the NB GLM with a [size-factor](../../../docs/terms/size-factor.md) [offset](../../../docs/terms/offset.md), eq. (20.1) | simulating counts with `rnbinom` |
#' | filtering on expression before testing | [counts per million](../../../docs/terms/tpm-and-cpm.md) |
#' | median-of-ratios [normalisation](../../../docs/terms/normalisation.md) and composition [bias](../../../docs/terms/bias.md), eq. (20.2) | geometric means, row-wise medians |
#' | [dispersion](../../../docs/terms/dispersion.md) estimation and shrinkage, eq. (20.3), (20.6) | method of moments per gene |
#' | fitting the GLM by IRLS and testing, eq. (20.1) | a hand-written IRLS loop, checked against `glm` |
#' | [log fold change](../../../docs/terms/fold-change-and-log-fold-change.md) shrinkage, eq. (20.7); threshold tests, eq. (20.7a) | normal-normal shrinkage (Module 33) |
#' | why the paired design matters | [PCA](../../../docs/terms/principal-component-analysis.md); comparing two designs |
#'
#' **Where this fits.** The core track built GLMs (13), shrinkage (33) and
#' [multiple testing](../../../docs/terms/multiple-testing.md) (08, 36) separately; bulk RNA-seq is where they meet. Later
#' applied modules reuse this pipeline in some form.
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

course_setup("20_bulk_rnaseq_differential_expression")
set.seed(20)

#' ## 1. Simulating an airway-like experiment
#'
#' The model (eq. (20.1)):
#'
#' $$K_{gj} \sim \mathrm{NB}(\mu_{gj}, \phi_g),\qquad \log\mu_{gj} = \log s_j + \mathbf x_j^\top\boldsymbol\beta_g$$
#'
#' where $K_{gj}$ is the count of gene $g$ in sample $j$, $\mu_{gj}$ its mean,
#' $\phi_g$ the gene's dispersion, so that
#' $\operatorname{Var}(K_{gj}) = \mu_{gj} + \phi_g\mu_{gj}^2$ (eq. (4.9)),
#' $s_j$ the sample's size factor (sequencing depth), $\mathbf x_j$ the
#' sample's row of the [design matrix](../../../docs/terms/design-matrix.md) (intercept, treatment, donor indicators) and
#' $\boldsymbol\beta_g$ the gene's coefficients.
#'
#' **What this cell does.** Simulates 4,000 genes x 8 samples (4 donors x 2
#' conditions): gene baselines from a [log-normal](../../../docs/terms/log-normal-distribution.md), donor effects, 400 genes
#' changed by dexamethasone ($|\log_2\mathrm{FC}|$ between 0.5 and 2), plus 5
#' very highly expressed genes that go up 8-fold (they will cause composition
#' bias), dispersions around a trend $0.05 + 0.5/\mu$, and unequal depths.
#' **Output:** a figure of [library sizes](../../../docs/terms/library-size.md) and count distributions.

#+ simulate
G <- 4000; donors <- 4
trt <- rep(0:1, donors); donor <- rep(1:donors, each = 2)
X <- cbind(1, trt, sapply(2:donors, function(d) as.numeric(donor == d)))          # 8 x 5 design
base <- exp(rnorm(G, 3.5, 1.8)); base[1:5] <- 20000                              # genes 1-5: very high
lfc2 <- numeric(G); de <- rep(FALSE, G)
de[6:405] <- TRUE; lfc2[6:405] <- sample(c(-1, 1), 400, replace = TRUE) * runif(400, 0.5, 2)
lfc2[1:5] <- 3; de[1:5] <- TRUE                                                  # 8-fold up
donor_eff <- matrix(rnorm(G * donors, 0, 0.4), G)
phi_true <- (0.05 + 0.5 / base) * exp(rnorm(G, 0, 0.4))
s_true <- c(0.6, 1.4, 0.9, 1.1, 1.3, 0.7, 1.0, 1.2)
mu <- sweep(base * exp(donor_eff[, donor] + log(2) * outer(lfc2, trt)), 2, s_true, "*")
K <- matrix(rnbinom(G * 8, size = 1 / phi_true, mu = mu), G)                     # NB(mean mu, dispersion phi)
lib <- colSums(K)
labs <- paste0("D", donor, ifelse(trt == 1, "T", "U"))
show_plot("libraries", function() {
  par(mfrow = c(1, 2))
  barplot(lib / 1e6, names.arg = labs, col = ifelse(trt == 0, COL["blue"], COL["red"]), ylab = "library size (millions)",
          main = "Library sizes (blue untreated, red treated)", cex.names = 0.8)
  plot(NA, xlim = c(0, 6), ylim = c(0, 600), xlab = "log10(count + 1)", ylab = "genes", main = "Counts per gene, one line per sample")
  for (j in 1:8) { h <- hist(log10(K[, j] + 1), breaks = seq(0, 6, length.out = 49), plot = FALSE)
    lines(h$mids, h$counts, col = ifelse(trt[j] == 0, COL["blue"], COL["red"])) }
}, width = 10, height = 3.8)

#' **What you see.** Depths differ between samples (and treated libraries are
#' inflated by the 5 very high genes). Most genes have modest counts and many
#' are near zero: the reason RNA-seq needs count models, not [t-tests](../../../docs/terms/t-test.md) on raw
#' values.
#'

#' ### Example 1: More reads or more donors?
#'
#' **Goal.** For NB counts the squared [coefficient of variation](../../../docs/terms/coefficient-of-variation.md) is
#' $\operatorname{Var}/\mu^2 = 1/\mu + \phi$. With $\phi = 0.1$, compute the CV
#' at $\mu = 10$, 100 and 10,000 reads.

#+ example_1
phi2 <- 0.1
for (m2 in c(10, 100, 10000)) cat(sprintf("mu = %5d: CV = %.3f\n", m2, sqrt(1 / m2 + phi2)))

#' **What you see.** 0.447, 0.332, 0.316: beyond about 100 reads the
#' biological term $\phi$ dominates.
#'
#' **Why.** Deeper sequencing only shrinks $1/\mu$; the biological
#' variability between donors ($\phi$) is reduced only by more donors.
#'

#' ## 2. Filtering low counts, before testing
#'
#' Genes with almost no reads cannot be significant but still count towards the
#' multiple-testing burden. Filtering on an outcome-independent criterion is
#' valid (Module 08, 36). Rule used here (like edgeR's `filterByExpr`): keep
#' genes with at least 5 counts per million (CPM) in at least 4 samples (the
#' size of the smallest group).
#'
#' **What this cell does.** Computes CPM $= K_{gj}/N_j \times 10^6$ ($N_j$ the
#' library size), applies the rule and plots the average log-CPM of kept and
#' removed genes. **Output:** a figure.

#+ filter
cpm <- sweep(K, 2, lib, "/") * 1e6
keep <- rowSums(cpm >= 5) >= 4
avg <- log2(rowMeans(cpm) + 0.5)
show_plot("filtering", function() {
  b <- seq(min(avg), max(avg), length.out = 60)
  hist(avg[!keep], b, col = COL["grey"], border = "white", ylim = c(0, max(hist(avg, b, plot = FALSE)$counts)),
       xlab = "average log2 CPM", ylab = "genes", main = "Filtering removes genes that carry no information")
  hist(avg[keep], b, col = COL["blue"], border = "white", add = TRUE)
  legend("topright", c(sprintf("removed (%d)", sum(!keep)), sprintf("kept (%d)", sum(keep))), fill = COL[c("grey", "blue")], bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)
Kf <- K[keep, ]; de_f <- de[keep]; lfc_f <- lfc2[keep]; base_f <- base[keep]
cat(sprintf("kept %d genes, %d of them truly changed (of %d)\n", sum(keep), sum(de_f), sum(de)))
cat(sprintf("median count per sample: changed genes removed %.0f, changed genes kept %.0f\n", median(K[de & !keep, ]), median(K[de & keep, ])))

#' **What you see.** The removed genes are those with average expression
#' around a few CPM or less. The filter has a price: almost one in five truly
#' changed genes is removed too. Those genes have only a handful of reads per
#' sample, too few to show a change. In return there are fewer tests to correct
#' for. Bourgon et al. (2010) showed that this trade can find more genes in
#' total, and that it is valid only if the filter does not use the group labels.
#'

#' ## 3. Normalisation: median-of-ratios size factors
#'
#' DESeq2's size factor for sample $j$ (eq. (20.2)):
#'
#' $$s_j = \operatorname{median}_{g}\left(\frac{K_{gj}}{\big(\prod_{v=1}^{n}K_{gv}\big)^{1/n}}\right)$$
#'
#' where the denominator is gene $g$'s geometric mean over the $n$ samples
#' (indexed by $v$), and the median runs over genes with no zero count. Dividing
#' by total counts instead would let a few huge genes decide the scaling.
#'
#' **What this cell does.** Computes median-of-ratios and total-count factors
#' and compares both with the true $s_j$ (all scaled to geometric mean 1).
#' **Output:** a figure.

#+ sizefactors
size_factors <- function(Kmat) {
  pos <- rowSums(Kmat > 0) == ncol(Kmat)
  logK <- log(Kmat[pos, ]); geo <- rowMeans(logK)                        # log geometric mean per gene
  exp(apply(logK - geo, 2, median))
}
gm1 <- function(s) s / exp(mean(log(s)))
s_mor <- gm1(size_factors(Kf)); s_tot <- gm1(colSums(Kf))
show_plot("size_factors", function() {
  barplot(rbind(gm1(s_true), s_mor, s_tot), beside = TRUE, names.arg = labs, col = COL[c("grey", "blue", "orange")], ylim = c(0, 2),
          ylab = "size factor (geometric mean 1)", main = "Total counts are distorted by the 5 huge genes in treated samples")
  legend("topleft", c("true", "median of ratios (20.2)", "total counts"), fill = COL[c("grey", "blue", "orange")], bty = "n", cex = 0.8, ncol = 3)
}, width = 7, height = 3.8)

#' **What you see.** Median-of-ratios recovers the true depths. Total counts
#' overstate every treated sample (odd bars): the 5 up-regulated giants take
#' reads from everything else, so without correction every other gene would look
#' down-regulated in treated samples. That is **composition bias**.
#'

#' ## 4. Dispersion: estimate per gene, then shrink
#'
#' With 8 samples and 5 coefficients, each gene has only $d = 3$ [residual](../../../docs/terms/residual.md) degrees
#' of freedom, so a per-gene dispersion is very noisy. DESeq2 fits a
#' mean-dispersion trend and shrinks each gene towards it (eq. (20.3)). Here we
#' use a simpler version of the same idea: a method-of-moments estimate per gene,
#' $\hat\phi_g = (v_g - m_g\,\overline{1/s})/m_g^2$ from the residual [variance](../../../docs/terms/variance.md)
#' $v_g$ and mean $m_g$ of the normalised counts $K_{gj}/s_j$, a trend
#' $\phi(\mu) = a + b/\mu$, and the weighted average of eq. (20.6),
#' $\tilde\phi_g = (d_0\,\phi^{\text{trend}}_g + d\,\hat\phi_g)/(d_0 + d)$ with
#' prior weight $d_0 = 10$.
#'
#' **What this cell does.** Computes the three dispersion estimates and plots
#' them against mean expression. **Output:** a figure.

#+ dispersion
dispersions <- function(Kmat, Xd, s, d0 = 10) {
  q <- sweep(Kmat, 2, s, "/"); m <- rowMeans(q); d <- nrow(Xd) - ncol(Xd)
  res <- q - q %*% t(Xd %*% MASS::ginv(Xd))                          # residuals of q on the design
  v <- rowSums(res^2) / d
  raw <- pmax((v - m * mean(1 / s)) / m^2, 0)                        # method of moments
  ab <- coef(lm(raw ~ I(1 / m)))
  trend <- max(ab[1], 1e-3) + max(ab[2], 0) / m
  list(raw = raw, trend = trend, shr = (d0 * trend + d * raw) / (d0 + d), m = m)
}
s_hat <- size_factors(Kf)
dsp <- dispersions(Kf, X, s_hat)
show_plot("dispersion", function() {
  o <- order(dsp$m)
  plot(dsp$m, pmax(dsp$raw, 1e-4), log = "xy", pch = 19, cex = 0.3, col = adjustcolor(COL["grey"], 0.5), ylim = c(1e-4, 10),
       xlab = "mean normalised count", ylab = "dispersion phi", main = "Few replicates: shrink dispersions towards the trend")
  points(dsp$m, dsp$shr, pch = 19, cex = 0.3, col = adjustcolor(COL["red"], 0.5)); lines(dsp$m[o], dsp$trend[o], col = COL["blue"], lwd = 2)
  legend("bottomleft", c("per gene (3 df)", "shrunken", "fitted trend a + b / mean"), col = COL[c("grey", "red", "blue")],
         pch = c(19, 19, NA), lty = c(NA, NA, 1), lwd = 2, bty = "n", cex = 0.8)
}, width = 6.5, height = 4.2)

#' **What you see.** Per-gene estimates (grey) scatter over orders of magnitude,
#' and many are exactly 0 (drawn at the floor). The shrunken values (red) hug the
#' trend (blue), which rises at low counts (extra technical noise) and flattens
#' at the biological dispersion of about 0.05 at high counts.
#'

#' ## 5. Fitting the NB GLM and testing
#'
#' For each gene, eq. (20.1) is fitted by **iteratively reweighted [least squares](../../../docs/terms/least-squares.md)
#' (IRLS)** with the dispersion fixed at $\tilde\phi_g$: repeat
#' $\boldsymbol\beta \leftarrow (\mathbf X^\top\mathbf W\mathbf X)^{-1}\mathbf X^\top\mathbf W\mathbf z$,
#' (plus a tiny ridge, $10^{-6}$, for numerical stability) with weights $w_j = \mu_j/(1+\phi\mu_j)$ and working response
#' $z_j = \eta_j - \log s_j + (K_j - \mu_j)/\mu_j$, where $\eta_j = \log\mu_j$.
#' The [standard errors](../../../docs/terms/standard-error.md) are the square roots of the diagonal of
#' $(\mathbf X^\top\mathbf W\mathbf X)^{-1}$; the Wald statistic for treatment
#' is $\hat\beta_{g,\text{trt}}/\mathrm{SE}$.
#'
#' **What this cell does.** Implements IRLS, checks it on one gene against the
#' standard GLM routine, fits all genes, applies [BH](../../../docs/terms/benjamini-hochberg.md), and scores the result
#' against the truth. **Output:** a check line and a table.

#+ glmfit
irls_nb <- function(Kmat, Xd, s, phi, iters = 30) {
  off <- log(s); p_ <- ncol(Xd)
  t(sapply(seq_len(nrow(Kmat)), function(g) {
    k <- Kmat[g, ]; b <- c(log(mean(k / s) + 0.1), rep(0, p_ - 1))
    for (it in 1:iters) {
      eta <- pmin(pmax(drop(Xd %*% b) + off, -30), 30); mu_ <- exp(eta)
      w <- mu_ / (1 + phi[g] * mu_); z <- eta - off + (k - mu_) / mu_
      b <- solve(crossprod(Xd, w * Xd) + diag(1e-6, p_), crossprod(Xd, w * z))   # tiny ridge for stability
    }
    mu_ <- exp(pmin(pmax(drop(Xd %*% b) + off, -30), 30)); w <- mu_ / (1 + phi[g] * mu_)
    c(beta = drop(b), se = sqrt(diag(solve(crossprod(Xd, w * Xd)))))
  }))
}
de_test <- function(Kmat, Xd, s, phi) {
  fit <- irls_nb(Kmat, Xd, s, phi); k <- ncol(Xd)
  b <- fit[, 2]; se <- fit[, k + 2]; p_ <- 2 * pnorm(-abs(b / se))
  data.frame(lfc = b / log(2), se = se / log(2), p = p_, padj = p.adjust(p_, "BH"))
}
res <- de_test(Kf, X, s_hat, dsp$shr)
g0 <- 11                                                                  # check one gene
ref <- glm(Kf[g0, ] ~ X - 1, family = MASS::negative.binomial(1 / dsp$shr[g0]), offset = log(s_hat))
cat(sprintf("gene %d: IRLS log2FC %.4f, glm %.4f\n", g0, res$lfc[g0], coef(ref)[2] / log(2)))
score <- function(r, truth) { sig <- r$padj < 0.05
  c(discoveries = sum(sig), true = sum(sig & truth), FDP = sum(sig & !truth) / max(1, sum(sig))) }
show_table(t(data.frame("paired NB GLM, median-of-ratios" = score(res, de_f), check.names = FALSE)))

#' **What this cell does.** Draws the MA plot (log2 fold change against mean
#' expression, significant genes in red, true changes circled) and the [p-value](../../../docs/terms/p-value.md)
#' [histogram](../../../docs/terms/histogram.md). **Output:** a two-panel figure.

#+ maplot
show_plot("ma_plot", function() {
  par(mfrow = c(1, 2)); sig <- res$padj < 0.05
  plot(dsp$m, pmin(pmax(res$lfc, -5), 5), log = "x", pch = 19, cex = 0.3, col = ifelse(sig, COL["red"], adjustcolor(COL["grey"], 0.5)),
       ylim = c(-5, 5), xlab = "mean normalised count", ylab = "log2 fold change", main = "MA plot")
  points(dsp$m[de_f], lfc_f[de_f], col = COL["blue"], cex = 0.5); abline(h = 0)
  legend("bottomright", c("not significant", "padj < 0.05", "true log2FC"), col = c(COL["grey"], COL["red"], COL["blue"]), pch = c(19, 19, 1), bty = "n", cex = 0.7)
  hist(res$p, breaks = 30, col = COL["blue"], border = "white", xlab = "p-value", ylab = "genes", main = "Spike at 0 (real changes) over a flat floor (nulls)")
}, width = 11, height = 4.2)

#' **What you see.** Significant genes (red) sit where the true changes
#' (circles) are; at low counts only large changes reach significance. The
#' p-value histogram has the healthy shape: a flat floor of nulls and a spike
#' near 0. The [FDP](../../../docs/terms/false-discovery-proportion.md) in the table is close to or below 0.05.
#'

#' ### Example 2: Testing against a threshold
#'
#' **Goal.** A gene has $\hat\beta = 0.9$ (log2 fold change) with SE 0.2.
#' Compare the p-value for $H_0: \beta = 0$ with the threshold test of
#' eq. (20.7a) for $\tau = \log_2 1.5 = 0.585$, using DESeq2's rule
#' $p = \min\{1,\ 2\Pr(Z > (|\hat\beta| - \tau)/\mathrm{SE})\}$.

#+ example_2
b3 <- 0.9; se3 <- 0.2; tau <- log2(1.5)
p_zero <- 2 * pnorm(-abs(b3) / se3)
p_thr <- min(1, 2 * pnorm(-(abs(b3) - tau) / se3))
cat(sprintf("p (beta = 0) = %.1e;  p (|beta| <= tau) = %.3f\n", p_zero, p_thr))

#' **What you see.** $p = 6.8\times10^{-6}$ against 0, but $p = 0.115$
#' against the threshold.
#'
#' **Why.** The gene is clearly changed, but not clearly changed by more
#' than 1.5-fold. Filtering a $\beta = 0$ list by $|\hat\beta| > \tau$ would
#' have reported it without any error control for that claim.
#'

#' ## 6. Shrink the fold change for ranking, not for testing
#'
#' At low counts the estimated log fold change is extremely noisy. Eq. (20.7)
#' takes the [posterior](../../../docs/terms/prior-and-posterior.md) mode under a prior $\pi(\beta)$:
#' $\hat\beta^{\text{shrunk}}_g = \arg\max_\beta[\ell_g(\beta) + \log\pi(\beta)]$,
#' where $\ell_g$ is the gene's log-likelihood. With a normal prior
#' $\mathcal N(0, \tau^2)$ and a normal approximation to the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) this is
#' the normal-normal result of Module 33 (eq. (33.3)):
#' $\hat\beta^{\text{shrunk}} = \hat\beta\,\tau^2/(\tau^2 + \mathrm{SE}^2)$. We
#' estimate $\tau^2$ from all genes by the method of moments,
#' $\hat\tau^2 = \max\{0, \overline{\hat\beta^2} - \overline{\mathrm{SE}^2}\}$.
#'
#' **What this cell does.** Shrinks the log2 fold changes, redraws the MA plot,
#' and compares how many of the top 100 genes are truly changed when ranked by
#' raw versus shrunken fold change. **Output:** a two-panel figure.

#+ shrinkage
tau2 <- max(0, mean(res$lfc^2) - mean(res$se^2))
res$lfc_shrunk <- res$lfc * tau2 / (tau2 + res$se^2)
top <- function(v) order(-abs(v))[1:100]
prec <- c("raw log2FC" = mean(de_f[top(res$lfc)]), "shrunken log2FC" = mean(de_f[top(res$lfc_shrunk)]))
show_plot("lfc_shrinkage", function() {
  layout(matrix(1:2, 1), widths = c(2, 1))
  plot(dsp$m, pmin(pmax(res$lfc, -6), 6), log = "x", pch = 19, cex = 0.3, col = adjustcolor(COL["grey"], 0.5),
       xlab = "mean normalised count", ylab = "log2 fold change", main = "Noisy low-count fold changes are pulled in")
  points(dsp$m, res$lfc_shrunk, pch = 19, cex = 0.3, col = adjustcolor(COL["blue"], 0.6))
  legend("topright", c("raw", "shrunken (20.7)"), col = COL[c("grey", "blue")], pch = 19, bty = "n", cex = 0.8)
  barplot(prec, col = COL[c("grey", "blue")], ylim = c(0, 1.05), ylab = "fraction truly changed in top 100", main = "Ranking", cex.names = 0.8)
}, width = 10, height = 4)

#' **What you see.** Raw fold changes fan out at low counts; shrinkage pulls
#' the uncertain ones towards 0 and leaves the precise ones alone. Ranking by
#' shrunken fold change puts more real changes at the top. Use shrunken values
#' for ranking and plots; keep the unshrunken [Wald test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) for p-values.
#'

#' ## 7. Why the paired design matters
#'
#' **What this cell does.** Plots the first two principal components of
#' log-normalised counts (Module 17), then refits the whole pipeline ignoring the
#' donors (design: intercept + treatment) and with total-count size factors, and
#' compares with the correct analysis. **Output:** a two-panel figure and a
#' table.

#+ design
L <- log2(sweep(Kf, 2, s_hat, "/") + 1)
pc <- prcomp(t(L)); ve <- pc$sdev^2 / sum(pc$sdev^2)
X_unp <- X[, 1:2]
cmp <- rbind("paired, median-of-ratios" = score(res, de_f),
             "unpaired (donor ignored)" = score(de_test(Kf, X_unp, s_hat, dispersions(Kf, X_unp, s_hat)$shr), de_f),
             "paired, total-count factors" = score(de_test(Kf, X, gm1(colSums(Kf)), dispersions(Kf, X, gm1(colSums(Kf)))$shr), de_f))
show_plot("design_comparison", function() {
  par(mfrow = c(1, 2))
  plot(pc$x[, 1:2], pch = c(19, 15, 18, 17)[donor], cex = 1.6, col = ifelse(trt == 1, COL["red"], COL["blue"]),
       xlab = sprintf("PC1 (%.0f%%)", 100 * ve[1]), ylab = sprintf("PC2 (%.0f%%)", 100 * ve[2]), main = "Colour = treatment, shape = donor")
  par(mar = c(4.5, 13, 3, 1))
  barplot(t(cbind(cmp[, "true"], cmp[, "discoveries"] - cmp[, "true"])), horiz = TRUE, names.arg = rownames(cmp), las = 1, cex.names = 0.75,
          col = COL[c("green", "red")], xlab = "genes at FDR 0.05", main = "Design and normalisation choices")
  legend("bottomright", c("true discoveries", "false discoveries"), fill = COL[c("green", "red")], bty = "n", cex = 0.75)
}, width = 11, height = 4.2)
show_table(cmp)

#' **What you see.** Samples from the same donor sit together in the PCA: donor
#' is a large source of variation. Ignoring it pushes that variation into the
#' residuals and costs many discoveries. Total-count normalisation produces a
#' wave of false "down-regulated" genes (composition bias), so its FDP is far
#' above 0.05.
#'
#' **Real data.** With network access, `airway` counts can be loaded
#' (Bioconductor `airway` in R, or the GEO series GSE52778); every function
#' above takes a genes x samples count matrix and a design matrix.
#'

#' ### Example 3: Size factors by hand
#'
#' **Goal.** Three genes in two samples have counts (10, 20), (100, 200)
#' and (30, 90). Compute each gene's geometric mean, the ratios, and the median
#' ratio per sample (eq. (20.2)).

#+ example_3
K1 <- rbind(c(10, 20), c(100, 200), c(30, 90))
geo <- exp(rowMeans(log(K1)))                      # geometric mean per gene
ratios <- K1 / geo
cat("size factors:", round(apply(ratios, 2, median), 3), "\n")

#' **What you see.** Size factors 0.707 and 1.414.
#'
#' **Why.** Two of three genes say sample 2 is sequenced twice as
#' deeply; the third gene (3-fold) is outvoted by the median, which is exactly
#' what makes (20.2) robust to genes that really change.
#'

#' ## What to take away
#'
#' 1. Model raw counts with an NB GLM and put depth in the offset (20.1).
#' 2. Filter low counts before testing; normalise with median-of-ratios (20.2),
#'    not total counts.
#' 3. Shrink dispersions towards a mean trend: few replicates cannot estimate them alone.
#' 4. Put the donor (pairing) in the design.
#' 5. Shrink fold changes for ranking; test against a threshold when the claim
#'    is about size.
#'
#' ## Sources
#'
#' - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
#'
#' **Next:** [Applied 21](21_single_cell_pseudobulk.nb.html).
