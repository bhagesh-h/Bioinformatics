#' ---
#' title: "Applied 25 - Proteomics: missing values, batch structure, and inference"
#' output: html_notebook
#' ---
#'

#' # Applied 25: Proteomics: missing values, batch structure, and inference
#'
#' **Curriculum link:** Topic 25, equations (25.1)-(25.4)
#' ([Topic 25](../../../docs/topics/topic-25-proteomics-and-metabolomics.md))
#' **Core modules used:** 02 (log scale), 15 (missingness and [censoring](../../../docs/terms/censoring.md)), 19 (batch), 33 (moderation)
#'
#' **Reading order:** step 59 of 72, about 75 minutes.
#' **Next:** [Applied 26 Microbiome](26_microbiome_compositional.nb.html).
#'

#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | a TMT experiment: 3 plexes, each with 3 control and 3 treated channels |
#' | **Assay** | peptide intensities, summarised to proteins |
#' | **Key threats** | 20-50% missing values of mixed mechanism, plex effects, run-order drift |
#' | **Here** | 400 proteins x 4 peptides x 18 samples; 40 proteins change 2-fold; known truth |
#'
#' **The central decision.** Why is a value missing? If the peptide was too
#' faint to detect, the missing value is *low* (missing not at random, MNAR);
#' if it dropped out for technical reasons unrelated to abundance, it is MAR.
#' The two need different treatment.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [log transform](../../../docs/terms/log-transform.md) and median [normalisation](../../../docs/terms/normalisation.md), eq. (25.1)-(25.2) | NaN / NA-aware medians |
#' | diagnosing the missingness mechanism (Topic 15) | missing rate versus abundance |
#' | peptide-to-protein summarisation by median polish, eq. (25.3) | `medpolish` |
#' | imputation choices and their consequences | down-shifted random draws |
#' | moderated tests with the plex as a block, eq. (25.4) | [least squares](../../../docs/terms/least-squares.md) per protein |
#' | treating the detection limit as censoring, eq. (15.8) | a censored-normal [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) |
#'
#' **Where this fits.** Proteomics adds missing values whose mechanism depends
#' on abundance (the censoring of Module 15) and batch structure by plex
#' (Module 19) on top of the linear-model testing of Applied 20.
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

course_setup("25_proteomics_missing_values")
set.seed(25)

#' ## 1. Simulating a peptide-level TMT experiment
#'
#' On the log2 scale (eq. (25.1), $y = \log_2(\text{intensity})$), each peptide
#' value is: protein abundance + peptide ionisation [offset](../../../docs/terms/offset.md) (peptides of one
#' protein differ by orders of magnitude) + plex effect + condition effect +
#' sample loading + run-order drift + noise. A value goes missing with high
#' probability when it is below about $2^{19.5}$ (the detection limit: MNAR),
#' and with probability 0.05 at random (MAR).
#'
#' **What this cell does.** Simulates the data and draws the observed peptide
#' intensities per sample. **Output:** a figure.

#+ simulate
nP <- 400; nPep <- 4
plex <- rep(1:3, each = 6); cond <- rep(c(0, 1), 9); run <- 0:17   # conditions alternate in run order
mu <- rnorm(nP, 22, 2); de <- 1:nP <= 40; lfc <- ifelse(de, sample(c(-1, 1), nP, replace = TRUE), 0)
pep <- matrix(rnorm(nP * nPep, 0, 1.5), nP); plexeff <- matrix(rnorm(nP * 3, 0, 0.3), nP)
load <- rnorm(18, 0, 0.3) - 0.05 * run                                  # loading + run-order drift
Ytrue <- array(0, c(nP, nPep, 18))
for (j in 1:18) Ytrue[, , j] <- mu + pep + plexeff[, plex[j]] + lfc * cond[j] + load[j] + matrix(rnorm(nP * nPep, 0, 0.25), nP)
p_mnar <- plogis((19.5 - Ytrue) / 0.5)
miss <- array(runif(length(Ytrue)) < p_mnar | runif(length(Ytrue)) < 0.05, dim(Ytrue))
Yobs <- Ytrue; Yobs[miss] <- NA
cat(sprintf("missing peptide values: %.0f%%\n", 100 * mean(miss)))
show_plot("raw_intensities", function() {
  boxplot(lapply(1:18, function(j) as.numeric(Yobs[, , j])), col = COL[c("blue", "orange", "green")][plex], outline = FALSE,
          xlab = "sample (run order; colour = plex)", ylab = "log2 intensity", main = "Observed peptides: loading differences and downward drift")
}, width = 8, height = 3.8)

#' **What you see.** Sample medians wander (loading) and drift down with run
#' order. About one value in four is missing.
#'

#' ## 2. Diagnose the missingness mechanism
#'
#' **What this cell does.** Plots each protein's missing rate against its mean
#' observed intensity, and the distribution of all simulated values against the
#' observed ones. **Output:** a two-panel figure.

#+ missing
miss_rate <- apply(miss, 1, mean); mean_obs <- apply(Yobs, 1, mean, na.rm = TRUE)
show_plot("missingness", function() {
  par(mfrow = c(1, 2))
  plot(mean_obs, miss_rate, pch = 19, cex = 0.5, col = COL["blue"], xlab = "mean observed log2 intensity", ylab = "fraction missing",
       main = "Faint proteins are missing most")
  b <- seq(10, 32, length.out = 67)
  hist(pmin(pmax(Ytrue, 10.1), 31.9), b, col = adjustcolor(COL["grey"], 0.6), border = NA, xlab = "log2 intensity", ylab = "peptide values",
       main = "The missing values are the low ones (MNAR)")
  hist(pmin(pmax(Yobs[!is.na(Yobs)], 10.1), 31.9), b, col = adjustcolor(COL["blue"], 0.6), border = NA, add = TRUE)
  legend("topright", c("all values (simulation truth)", "observed"), fill = adjustcolor(COL[c("grey", "blue")], 0.6), bty = "n", cex = 0.8)
}, width = 10, height = 3.8)

#' **What you see.** The missing rate falls steeply with abundance, and the
#' observed distribution lacks the left tail of the full one: the signature of
#' left-censoring. Mean-imputation would pretend those values were average.
#'

#' ## 3. Median normalisation
#'
#' Eq. (25.2):
#'
#' $$y^*_{gj} = y_{gj} - \operatorname{median}_g(y_{gj}) + \operatorname{median}_j\operatorname{median}_g(y_{gj})$$
#'
#' where $y_{gj}$ is the log intensity of feature $g$ in sample $j$; each sample
#' is shifted so its median matches the median of all sample medians. A drift
#' that shifts every feature equally is removed too; feature-specific drift
#' needs a curve fitted to pooled QC injections.
#'
#' **What this cell does.** Normalises the peptide values and plots sample
#' medians against run order, before and after. **Output:** a figure.

#+ normalise
med <- apply(Yobs, 3, median, na.rm = TRUE)
Yn <- sweep(Yobs, 3, med - median(med))                                 # (25.2)
show_plot("normalisation", function() {
  plot(run, med, type = "o", pch = 19, col = COL["red"], ylim = range(c(med, median(med))), xlab = "run order",
       ylab = "sample median log2 intensity", main = "Loading and drift removed")
  lines(run, apply(Yn, 3, median, na.rm = TRUE), type = "o", pch = 15, col = COL["blue"])
  legend("topright", c("before", "after (25.2)"), col = COL[c("red", "blue")], pch = c(19, 15), lty = 1, bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)

#' **What you see.** Before, the medians fall with run order and jump between
#' samples; after, they are flat.
#'

#' ### Example 1: Median normalisation by hand
#'
#' **Goal.** Three samples have medians 22.0, 22.6 and 21.7. Using
#' eq. (25.2), how much is each shifted?

#+ example_1
meds <- c(22.0, 22.6, 21.7)
cat("shifts:", round(median(meds) - meds, 2), "\n")

#' **What you see.** 0.0, $-0.6$, $+0.3$.
#'
#' **Why.** Each sample moves to the common median; the scale is kept.
#'

#' ## 4. From peptides to proteins: median polish, not sums
#'
#' Eq. (25.3) models peptide $p$ of protein $i$ in sample $j$ as
#' $y_{pij} = \mu_i + \text{peptide}_p + \text{sample}_j + \varepsilon$; median
#' polish fits it robustly by alternately removing row (peptide) and column
#' (sample) medians, and the protein value in sample $j$ is
#' $\mu_i + \text{sample}_j$. Summing intensities instead lets a missing bright
#' peptide look like a drop in the protein.
#'
#' **What this cell does.** Summarises every protein both ways and plots the
#' estimated [log2 fold change](../../../docs/terms/fold-change-and-log-fold-change.md) (treated minus control) against the truth.
#' **Output:** a two-panel figure.

#+ summarise
Pmp <- t(sapply(1:nP, function(i) { mp <- suppressWarnings(medpolish(Yn[i, , ], na.rm = TRUE, trace.iter = FALSE)); mp$overall + mp$col }))   # 400 x 18
Psum <- t(sapply(1:nP, function(i) { s <- colSums(2^Yn[i, , ], na.rm = TRUE); ifelse(s > 0, log2(s), NA) }))
est_lfc <- function(P) rowMeans(P[, cond == 1], na.rm = TRUE) - rowMeans(P[, cond == 0], na.rm = TRUE)
show_plot("summarisation", function() {
  par(mfrow = c(1, 2))
  for (k in 1:2) { P <- list(Pmp, Psum)[[k]]; e <- est_lfc(P)
    plot(lfc + runif(nP, -0.08, 0.08), e, pch = 19, cex = 0.4, col = COL["blue"], xlab = "true log2 fold change (jittered)",
         ylab = "estimated log2 fold change", ylim = range(c(est_lfc(Pmp), est_lfc(Psum)), na.rm = TRUE),
         main = sprintf("%s: mean abs error %.3f", c("median polish (25.3)", "sum of intensities")[k], mean(abs(e - lfc), na.rm = TRUE)))
    abline(0, 1, lty = 2) }
}, width = 10, height = 4)

#' **What you see.** Median polish recovers the fold changes tightly around
#' $-1$, 0 and $+1$. Summing is noisier, with [outliers](../../../docs/terms/outlier.md) where a dominant
#' peptide went missing in some samples.
#'

#' ## 5. Imputation, then a moderated test with the plex as a block
#'
#' The test model (eq. (25.4)) is
#' $y_{gj} = \beta_{0g} + \beta_{1g}\,\text{condition}_j + \gamma_{g,\text{plex}(j)} + \varepsilon_{gj}$,
#' with $\beta_{1g}$ the condition effect and $\gamma_{g,\text{plex}(j)}$ the
#' plex shift; [variances](../../../docs/terms/variance.md) are moderated as in eq. (20.6).
#'
#' Five ways to handle protein-level missing values:
#' - **observed only**: test the available values (proteins with fewer than 2
#'   values per condition are dropped);
#' - **down-shift for all**: draw every missing value from a normal centred 1.8
#'   SD below the sample's mean, with 0.3 of its SD (the Perseus default: assumes
#'   MNAR everywhere);
#' - **protein mean for all**: assumes MAR everywhere;
#' - **mixed, protein mean**: down-shift for proteins missing mostly in one
#'   condition (MNAR); other gaps get the protein's mean over all samples (MAR);
#' - **mixed, condition mean**: the same, but other gaps get the protein's mean
#'   in **their own condition**.
#'
#' The last two follow the usual advice to match the method to the reason the
#' value is missing (Lazar et al. 2016). They differ in one detail.
#'
#' **What this cell does.** Runs all five and counts true and false
#' discoveries. **Output:** a figure and a table.

#+ impute
plex_f <- factor(plex)
moderated_test <- function(P) {
  fits <- lapply(1:nP, function(i) {
    o_ <- !is.na(P[i, ])
    if (sum(o_ & cond == 0) < 2 || sum(o_ & cond == 1) < 2 || sum(o_) < 5) return(c(NA, NA, NA, NA))
    X_ <- model.matrix(~ cond + plex_f)[o_, , drop = FALSE]; X_ <- X_[, colSums(abs(X_)) > 0, drop = FALSE]; f <- lm.fit(X_, P[i, o_]); df <- sum(o_) - ncol(X_)
    if (df < 1 || any(is.na(f$coefficients))) return(c(NA, NA, NA, NA))
    c(f$coefficients[2], sum(f$residuals^2) / df, df, solve(crossprod(X_))[2, 2])
  })
  M_ <- do.call(rbind, fits); d0 <- 4; s02 <- median(M_[, 2], na.rm = TRUE)
  t_ <- M_[, 1] / sqrt((d0 * s02 + M_[, 3] * M_[, 2]) / (d0 + M_[, 3]) * M_[, 4])        # (20.6)
  p.adjust(2 * pt(-abs(t_), M_[, 3] + d0), "BH")
}
impute <- function(P, how) {
  Q <- P; na <- is.na(Q)
  col_m <- colMeans(P, na.rm = TRUE); col_s <- apply(P, 2, sd, na.rm = TRUE)
  down <- matrix(rnorm(length(P), rep(col_m - 1.8 * col_s, each = nP), rep(0.3 * col_s, each = nP)), nP)
  if (how == "down-shift for all") Q[na] <- down[na]
  if (how == "protein mean for all") Q[na] <- matrix(rowMeans(P, na.rm = TRUE), nP, 18)[na]
  if (startsWith(how, "mixed")) {
    f0 <- rowMeans(is.na(P[, cond == 0])); f1 <- rowMeans(is.na(P[, cond == 1]))
    mnar <- abs(f0 - f1) >= 0.5                                          # missing mostly in one condition
    Q[na & mnar] <- down[na & mnar]
    for (k in 0:1) {
      cols <- which(cond == k); use <- if (how == "mixed, condition mean") cols else 1:18
      fill <- matrix(rowMeans(P[, use], na.rm = TRUE), nP, length(cols)); blk <- Q[, cols]
      blk[is.na(blk)] <- fill[is.na(blk)]; Q[, cols] <- blk
    }
  }
  Q
}
methods <- c("observed only", "down-shift for all", "protein mean for all", "mixed, protein mean", "mixed, condition mean")
res <- t(sapply(methods, function(mth) {
  q <- moderated_test(if (mth == "observed only") Pmp else impute(Pmp, mth)); sig <- !is.na(q) & q < 0.05
  c(true = sum(sig & de), false = sum(sig & !de), FDP = sum(sig & !de) / max(1, sum(sig)))
}))
show_plot("imputation", function() {
  par(mar = c(4.5, 11, 3, 1))
  barplot(t(res[5:1, 1:2]), horiz = TRUE, las = 1, col = COL[c("green", "red")], xlab = "proteins at FDR 0.05 (40 truly changed)",
          main = "Imputation choices change the result")
  legend("bottomright", c("true discoveries", "false discoveries"), fill = COL[c("green", "red")], bty = "n", cex = 0.8)
}, width = 7, height = 3.6)
show_table(res)

#' **What you see.** The methods disagree on how many proteins change and how
#' many of those calls are false. One dataset cannot say which method is best:
#' these counts move a lot from run to run. So we repeat.
#'
#' **What this cell does.** Simulates 20 new experiments, directly at the
#' protein level and with 10% of values missing at random so that gaps are
#' common. Runs the five methods on each and averages. **Output:** a figure and
#' a table.

#+ impute_repeats
# one simulated experiment: true, false and FDP for each method
one_experiment <- function() {
  change <- ifelse(de, sample(c(-1, 1), nP, replace = TRUE), 0)
  P <- rnorm(nP, 22, 2) + matrix(rnorm(nP * 3, 0, 0.3), nP)[, plex] + outer(change, cond) + matrix(rnorm(nP * 18, 0, 0.25), nP)
  P[runif(length(P)) < plogis((19.5 - P) / 0.5) | runif(length(P)) < 0.10] <- NA
  sapply(methods, function(mth) {
    q <- moderated_test(if (mth == "observed only") P else impute(P, mth)); found <- !is.na(q) & q < 0.05
    c(true = sum(found & de), false = sum(found & !de), FDP = sum(found & !de) / max(1, sum(found)))
  })
}
avg <- t(Reduce(`+`, replicate(20, one_experiment(), simplify = FALSE)) / 20)
show_plot("imputation_repeats", function() {
  par(mar = c(4.5, 11, 3, 1))
  barplot(rev(avg[, "FDP"]), horiz = TRUE, las = 1, col = COL[c("red", "blue", "blue", "blue", "blue")], xlab = "average false discovery proportion (promised at most 0.05)",
          main = "Filling gaps with the condition's own mean\ncreates false discoveries", cex.main = 1)
  abline(v = 0.05, lty = 2)
}, width = 7, height = 3.6)
show_table(avg)

#' **What you see.** Four of the five methods keep the false discovery
#' proportion below the promised 0.05. Down-shifting everything does so at a
#' high price: it misses most of the changed proteins, because it also puts very
#' low values into gaps that were only bad luck. Filling gaps with the mean of
#' their own condition goes badly wrong: about 3 in 10 of its discoveries are
#' false.
#'
#' **Why.** The condition mean uses the group label, the very thing we test.
#' Every filled value repeats its group's average, so the groups keep their
#' chance difference while the scatter around it shrinks. The test sees many
#' tidy values and becomes over-confident. This result is from our own
#' simulation. Published comparisons support the wider point: no imputation
#' method is best everywhere (Webb-Robertson et al. 2015), and a method should
#' be judged on its variance estimates and its [false discovery rate](../../../docs/terms/false-discovery-rate.md), not only on
#' how close the filled values are (Hediyeh-zadeh et al. 2023). Testing without
#' filling at all is also possible; MSqRob models the missing values with counts
#' instead (Goeminne et al. 2020).
#'
#' Report the number of imputed values behind every significant protein.
#'

#' ### Example 2: The down-shift assumption
#'
#' **Goal.** A sample's observed values have mean 23 and SD 2. What
#' distribution does the Perseus-style imputation draw from?

#+ example_2
m2 <- 23; s2_ <- 2
cat(sprintf("impute from N(%.1f, %.1f^2)\n", m2 - 1.8 * s2_, 0.3 * s2_))

#' **What you see.** Mean 19.4, SD 0.6.
#'
#' **Why.** 1.8 and 0.3 are conventions, not estimates: how far below
#' the limit the missing values sit cannot be learned from the observed data.
#' Check whether conclusions change when you vary them (Module 34).
#'

#' ### Example 3: A protein seen in 3 of 18 samples
#'
#' **Goal.** A protein is quantified in 3 of 9 control samples and 0 of 9
#' treated. Does it pass the rule "quantified in at least 70% of samples of at
#' least one condition"?

#+ example_3
seen <- c(control = 3, treated = 0); per_cond <- 9
best <- max(seen) / per_cond
cat(sprintf("best condition: %.0f%%;  passes: %s\n", 100 * best, best >= 0.7))

#' **What you see.** Best condition 33%: it fails.
#'
#' **Why.** A "significant" protein resting on three measurements is a
#' QC finding, not a biological one. Fix the evidence rule before testing and
#' report how many proteins it removed.
#'

#' ## 6. Treat the detection limit as censoring
#'
#' Instead of inventing values, a censored model (eq. (15.8)) uses what is
#' known: a value below the limit $L$ is somewhere below $L$. The likelihood is
#' $\prod_{\text{obs}} \frac{1}{\sigma}\phi\big(\frac{y_i-\mu}{\sigma}\big)\prod_{\text{cens}}\Phi\big(\frac{L-\mu}{\sigma}\big)$,
#' where $\phi$ and $\Phi$ are the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) density and cdf.
#'
#' **What this cell does.** 300 times, draws 10 values from
#' $\mathcal N(20, 1)$, censors those below 19.5, and estimates the mean by the
#' mean of observed values and by maximising the censored likelihood.
#' **Output:** a figure.

#+ censoring
cens_nll <- function(par, yo, n_cens, L) { m_ <- par[1]; s_ <- exp(par[2])
  -(sum(dnorm(yo, m_, s_, log = TRUE)) + n_cens * pnorm((L - m_) / s_, log.p = TRUE)) }
est <- t(replicate(300, {
  yv <- rnorm(10, 20, 1); obs <- yv[yv >= 19.5]
  if (length(obs) < 2) c(NA, NA) else c(mean(obs), optim(c(mean(obs), 0), cens_nll, yo = obs, n_cens = sum(yv < 19.5), L = 19.5)$par[1])
}))
est <- est[complete.cases(est), ]
show_plot("censoring", function() {
  b <- seq(17, 23, length.out = 81)
  hist(pmin(pmax(est[, 1], 17.01), 22.99), b, col = adjustcolor(COL["red"], 0.6), border = NA, xlim = c(18.5, 21.5), xlab = "estimated mean (truth 20)",
       ylab = "simulations", main = "Ignoring censoring biases the mean upward")
  hist(pmin(pmax(est[, 2], 17.01), 22.99), b, col = adjustcolor(COL["blue"], 0.6), border = NA, add = TRUE); abline(v = 20, lty = 2)
  legend("topright", sprintf(c("mean of observed: %.2f", "censored MLE: %.2f"), colMeans(est)), fill = adjustcolor(COL[c("red", "blue")], 0.6), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** Dropping the censored values pushes the mean up; the
#' censored likelihood centres on the truth (with more spread, because less is
#' known).
#'

#' ## What to take away
#'
#' 1. Log-transform, normalise, then summarise with a robust method, checking
#'    each step.
#' 2. Diagnose missingness against abundance; faint means MNAR.
#' 3. Imputation is a model; match it to the mechanism, never use the group
#'    label to fill a gap, and report how much was imputed.
#' 4. Put the plex (batch) in the design; balance conditions within plexes.
#' 5. Where possible, model the detection limit as censoring.
#'
#' ## Sources
#'
#' - Goeminne LJE, et al. (2020). MSqRob takes the missing hurdle: uniting intensity- and count-based proteomics. *Analytical Chemistry* 92(9):6278-6287. [doi](https://doi.org/10.1021/acs.analchem.9b04375)
#' - Hediyeh-zadeh S, Webb AI, Davis MJ (2023). MsImpute: estimation of missing peptide intensity data in label-free quantitative mass spectrometry. *Molecular & Cellular Proteomics* 22(8):100558. [doi](https://doi.org/10.1016/j.mcpro.2023.100558)
#' - Lazar C, et al. (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *Journal of Proteome Research* 15(4):1116-1125. [doi](https://doi.org/10.1021/acs.jproteome.5b00981)
#' - Webb-Robertson BJM, et al. (2015). Review, evaluation, and discussion of the challenges of missing value imputation for mass spectrometry-based label-free global proteomics. *Journal of Proteome Research* 14(5):1993-2001. [doi](https://doi.org/10.1021/pr501138h)
#'
#' **Next:** [Applied 26](26_microbiome_compositional.nb.html).
