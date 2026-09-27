#' ---
#' title: "Exercise 2 - A differential expression analysis, end to end"
#' output: html_notebook
#' ---
#'

#' # Exercise 2: A differential expression analysis, end to end
#'
#' **Curriculum link:** `stats.md` -> Topics 8, 13, 20, 29
#' ([Topic 20](../../../stats.md#topic-20-bulk-rna-seq-differential-expression))
#' **Core modules used:** 08, 13, 20, 29
#'
#' **Next:** [E3 Prediction audit](E3_prediction_audit.nb.html).
#'
#' **Where this fits.** E2 runs a complete RNA-seq analysis, checking every
#' step, using Applied 20 and Modules 08, 13 and 29.
#'
#' ## The brief
#'
#' You are handed a raw count matrix: 12 samples (6 control, 6 treated), 4,000
#' genes. Build the analysis and, at every step, **check the step rather than
#' trusting it**.
#'
#' | Q | Step | The thing that goes wrong |
#' |---|---|---|
#' | 1 | [Normalisation](../../../glossary.md#normalisation) | a few huge genes distort every library (composition [bias](../../../glossary.md#bias)) |
#' | 2 | [Dispersion](../../../glossary.md#dispersion) | per-gene estimates are hopeless with 6 per group |
#' | 3 | Testing and [FDR](../../../glossary.md#false-discovery-rate) | how many calls, and how many are right |
#' | 4 | [Enrichment](../../../glossary.md#gene-set-and-enrichment) | the universe must be the tested genes |
#' | 5 | Negative control | does the pipeline return nothing on a null? |
#'
#' ## Setup: the data and the pipeline functions
#'
#' **What this cell does.** Simulates the counts (the truth is kept aside for
#' checking: 300 changed genes plus 5 very highly expressed genes that rise
#' 8-fold) and defines the pipeline pieces of Applied 20: [size factors](../../../glossary.md#size-factor),
#' filtering, dispersion estimates, an [NB](../../../glossary.md#negative-binomial-distribution) [GLM](../../../glossary.md#generalised-linear-model) fitted by IRLS, and [BH](../../../glossary.md#benjamini-hochberg).
#' **Output:** a summary line.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("E2_rnaseq_end_to_end")
set.seed(202)
G <- 4000; n <- 12; trt <- rep(0:1, each = 6)
base <- exp(rnorm(G, 3.5, 1.8)); base[1:5] <- 20000
lfc2 <- numeric(G); lfc2[6:305] <- sample(c(-1, 1), 300, replace = TRUE) * runif(300, 0.7, 2); lfc2[1:5] <- 3
truth <- lfc2 != 0
phi_t <- (0.05 + 0.5 / base) * exp(rnorm(G, 0, 0.4)); s_t <- runif(n, 0.6, 1.5)
mu <- sweep(base * 2^outer(lfc2, trt), 2, s_t, "*")
K <- matrix(rnbinom(G * n, size = 1 / phi_t, mu = mu), G)

median_of_ratios <- function(Km) { pos <- rowSums(Km > 0) == ncol(Km); L <- log(Km[pos, ]); exp(apply(L - rowMeans(L), 2, median)) }
filter_genes <- function(Km, min_cpm = 5, min_n = 6) rowSums(sweep(Km, 2, colSums(Km), "/") * 1e6 >= min_cpm) >= min_n
dispersion <- function(Km, X, s, d0 = 10) {
  q <- sweep(Km, 2, s, "/"); m <- rowMeans(q); d <- nrow(X) - ncol(X)
  res <- q - q %*% t(X %*% MASS::ginv(X)); v <- rowSums(res^2) / d
  raw <- pmax((v - m * mean(1 / s)) / m^2, 0); ab <- coef(lm(raw ~ I(1 / m)))
  list(raw = raw, trend = max(ab[1], 1e-3) + max(ab[2], 0) / m, m = m, d = d, d0 = d0)
}
nb_wald <- function(Km, X, s, phi, iters = 30) {
  off <- log(s)
  res <- t(sapply(seq_len(nrow(Km)), function(g) {
    k <- Km[g, ]; b <- c(log(mean(k / s) + 0.1), 0)
    for (it in 1:iters) { eta <- pmin(pmax(drop(X %*% b) + off, -30), 30); mu_ <- exp(eta); w <- mu_ / (1 + phi[g] * mu_)
      b <- solve(crossprod(X, w * X) + diag(1e-6, 2), crossprod(X, w * (eta - off + (k - mu_) / mu_))) }
    mu_ <- exp(pmin(pmax(drop(X %*% b) + off, -30), 30)); w <- mu_ / (1 + phi[g] * mu_)
    c(b[2], sqrt(solve(crossprod(X, w * X))[2, 2]))
  }))
  list(lfc = res[, 1] / log(2), p = 2 * pnorm(-abs(res[, 1] / res[, 2])))
}
X <- cbind(1, trt)
cat(sprintf("%d genes x %d samples; library sizes %s to %s\n", G, n, format(min(colSums(K)), big.mark = ","), format(max(colSums(K)), big.mark = ",")))

#' ## Q1: Normalisation
#'
#' **What this cell does.** Plots each sample's total-count factor and
#' median-of-ratios factor (eq. (20.2)) against the true depth, all scaled to
#' geometric mean 1. **Output:** a figure.

#+ q1plot
gm1 <- function(s) s / exp(mean(log(s)))
keep <- filter_genes(K); Kf <- K[keep, ]
show_plot("size_factors", function() {
  barplot(rbind(gm1(s_t), gm1(colSums(Kf)), gm1(median_of_ratios(Kf))), beside = TRUE, col = COL[c("grey", "orange", "blue")],
          names.arg = paste0(ifelse(trt == 1, "T", "C"), rep(1:6, 2)), ylab = "size factor", main = "Treated (T) libraries: total counts overstate depth")
  legend("topleft", c("true", "total counts", "median of ratios"), fill = COL[c("grey", "orange", "blue")], bty = "n", cex = 0.8, ncol = 3)
}, width = 7, height = 3.6)

#' **Your task.** Diagnose without the truth: what fraction of each library do
#' the 5 largest genes take? Compute it per sample.
#'
#' **What you should see.** A few percent in controls and a much larger share
#' in treated samples: composition has changed, so total counts are the wrong
#' scaling.

#+ q1
exercise({
  top5 <- order(-rowMeans(Kf))[1:5]
  share <- colSums(Kf[top5, ]) / colSums(.___)
  cat("share of library in top 5 genes:", round(share, 3), "\n")
})
## SOLUTION (uncomment to check)
# top5 <- order(-rowMeans(Kf))[1:5]
# share <- colSums(Kf[top5, ]) / colSums(Kf)
# cat("share of library in top 5 genes:", round(share, 3), "\n")

#' **Explanation.** Median-of-ratios is robust to a few genes that change
#' enormously; total counts are not, and would make every other gene look
#' down-regulated in treated samples.
#'
#' ## Q2: Dispersion
#'
#' **What this cell does.** Estimates per-gene dispersions by moments and the
#' mean trend, and plots them. **Output:** a figure.

#+ q2plot
s_hat <- median_of_ratios(Kf)
dsp <- dispersion(Kf, X, s_hat)
show_plot("dispersion", function() {
  o <- order(dsp$m)
  plot(dsp$m, pmax(dsp$raw, 1e-4), log = "xy", pch = 19, cex = 0.3, col = adjustcolor(COL["grey"], 0.5), ylim = c(1e-4, 10),
       xlab = "mean normalised count", ylab = "dispersion", main = "Per-gene dispersions scatter widely")
  lines(dsp$m[o], dsp$trend[o], col = COL["blue"], lwd = 2)
  legend("bottomleft", c(sprintf("per gene (%d df)", dsp$d), "trend"), col = COL[c("grey", "blue")], pch = c(19, NA), lty = c(NA, 1), bty = "n", cex = 0.8)
}, width = 6.5, height = 4)

#' **Your task.** Shrink each dispersion towards the trend with the weighted
#' average of eq. (20.6): $\tilde\phi = (d_0\,\phi^{\text{trend}} + d\,\hat\phi)/(d_0 + d)$.
#'
#' **What you should see.** [Shrunken](../../../glossary.md#shrinkage-and-empirical-bayes) values much closer to the trend; their
#' spread (SD of log values) is far smaller than the raw ones'.

#+ q2
exercise({
  phi_shr <- (dsp$d0 * dsp$trend + dsp$d * .___) / (dsp$d0 + dsp$d)
  cat(sprintf("SD of log10 dispersion: raw %.2f, shrunken %.2f\n", sd(log10(pmax(dsp$raw, 1e-4))), sd(log10(phi_shr))))
})
## SOLUTION (uncomment to check)
# phi_shr <- (dsp$d0 * dsp$trend + dsp$d * dsp$raw) / (dsp$d0 + dsp$d)
# cat(sprintf("SD of log10 dispersion: raw %.2f, shrunken %.2f\n", sd(log10(pmax(dsp$raw, 1e-4))), sd(log10(phi_shr))))

#' **Explanation.** With 10 [residual](../../../glossary.md#residual) [degrees of freedom](../../../glossary.md#degrees-of-freedom) a gene's dispersion is
#' very uncertain; borrowing strength from all genes stabilises it.
#'
#' ## Q3: Testing and FDR
#'
#' **What this cell does.** Fits the NB GLM per gene with the shrunken
#' dispersions (run Q2's solution first; if it is still blank, the trend is
#' used), applies BH and draws the [p-value](../../../glossary.md#p-value) [histogram](../../../glossary.md#histogram). **Output:** a figure.

#+ q3plot
phi_use <- if (exists("phi_shr")) phi_shr else dsp$trend
wt <- nb_wald(Kf, X, s_hat, phi_use); padj <- p.adjust(wt$p, "BH"); truth_f <- truth[keep]
show_plot("pvalues", function() {
  hist(wt$p, breaks = 30, col = COL["blue"], border = "white", xlab = "p-value", ylab = "genes", main = "A spike of real changes over a flat floor")
}, width = 6, height = 3.6)

#' **Your task.** Count the discoveries at FDR 0.05, the true ones among them,
#' and the [false discovery proportion](../../../glossary.md#false-discovery-proportion).
#'
#' **What you should see.** Around two hundred discoveries with an FDP near or
#' below 0.05.

#+ q3
exercise({
  sig <- padj < .___
  cat(sprintf("%d discoveries, %d true, FDP = %.3f\n", sum(sig), sum(sig & truth_f), sum(sig & !truth_f) / max(1, sum(sig))))
})
## SOLUTION (uncomment to check)
# sig <- padj < 0.05
# cat(sprintf("%d discoveries, %d true, FDP = %.3f\n", sum(sig), sum(sig & truth_f), sum(sig & !truth_f) / max(1, sum(sig))))

#' **Explanation.** BH controls the expected FDP; the realised FDP of one
#' experiment scatters around it (Module 36).
#'
#' ## Q4: Enrichment against the right universe
#'
#' **What this cell does.** Defines 10 gene sets of 50 tested genes; set 1 is
#' built from truly changed genes (half of it), the others at random.
#' **Output:** a table of overlaps.

#+ q4data
sig_q4 <- padj < 0.05; nf <- sum(keep)
de_pos <- which(truth_f); rest <- which(!truth_f)
sets <- c(list(c(sample(de_pos, 25), sample(rest, 25))), replicate(9, sample(nf, 50), simplify = FALSE))
overlap <- sapply(sets, function(s) sum(sig_q4[s]))
show_table(t(data.frame(significant_genes_in_set = overlap, row.names = paste("set", 1:10))))

#' **Your task.** Compute ORA p-values (eq. (29.1)) with the universe equal to
#' the number of **tested** genes.
#'
#' **What you should see.** Set 1 highly significant; the random sets not.

#+ q4
exercise({
  N_univ <- .___
  print(signif(phyper(overlap - 1, 50, N_univ - 50, sum(sig_q4), lower.tail = FALSE), 3))
})
## SOLUTION (uncomment to check)
# N_univ <- nf
# print(signif(phyper(overlap - 1, 50, N_univ - 50, sum(sig_q4), lower.tail = FALSE), 3))

#' **Explanation.** Using all 4,000 genes (including those filtered out) would
#' make every p-value smaller; real pathways are also correlated, which calls
#' for competitive tests with a [correlation](../../../glossary.md#correlation) correction (Applied 29).
#'
#' ## Q5: The negative control
#'
#' **Your task.** Shuffle the sample labels (keeping 6 per group), rerun the
#' dispersion and testing steps, and count discoveries. Repeat for 5 shuffles.
#'
#' **What you should see.** Almost always 0 (occasionally a handful when a
#' shuffle keeps much of the true grouping).

#+ q5
exercise({
  for (rep in 1:5) {
    lab <- sample(.___)
    Xp <- cbind(1, lab); dp <- dispersion(Kf, Xp, s_hat)
    pp <- nb_wald(Kf, Xp, s_hat, (dp$d0 * dp$trend + dp$d * dp$raw) / (dp$d0 + dp$d))$p
    cat(sprintf("shuffle %d: labels %s, discoveries %d\n", rep, paste(lab, collapse = ""), sum(p.adjust(pp, "BH") < 0.05)))
  }
})
## SOLUTION (uncomment to check)
# for (rep in 1:5) {
#   lab <- sample(trt)
#   Xp <- cbind(1, lab); dp <- dispersion(Kf, Xp, s_hat)
#   pp <- nb_wald(Kf, Xp, s_hat, (dp$d0 * dp$trend + dp$d * dp$raw) / (dp$d0 + dp$d))$p
#   cat(sprintf("shuffle %d: labels %s, discoveries %d\n", rep, paste(lab, collapse = ""), sum(p.adjust(pp, "BH") < 0.05)))
# }

#' **Explanation.** A pipeline that finds hundreds of genes after shuffling
#' has a bug or a leak. With 6 vs 6 some shuffles are close to the real
#' grouping; look at the labels printed next to any non-zero count.
#'
#' ## What to take away
#'
#' 1. Check normalisation against composition changes.
#' 2. Shrink dispersions; few replicates cannot estimate them alone.
#' 3. Report discoveries with the FDR used; the realised FDP varies.
#' 4. The ORA universe is the tested genes.
#' 5. Always run a shuffled-label negative control.
#'
#' **Next:** [E3](E3_prediction_audit.nb.html).
