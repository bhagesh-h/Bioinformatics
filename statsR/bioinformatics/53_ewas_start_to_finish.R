#' ---
#' title: "Module 53 - An epigenome-wide association study, start to finish"
#' output: html_notebook
#' ---
#'

#' # Module 53: An epigenome-wide association study, start to finish
#'
#' **Curriculum link:** `stats.md` -> Topic 53, equations (53.1)-(53.5)
#' ([Topic 53](../../../stats.md#topic-53-an-epigenome-wide-association-study-start-to-finish))
#' **Assumes:** `08`, `11`, `23`, `24`, `38`, `47`.
#' **Reading order:** step 53 of 70, about 60 minutes.
#'
#' **Next:** [Module 54 Aging clocks and mortality scores](54_aging_clocks.nb.html).
#'
#' ## Where we are
#'
#' Module 23 covered the units of methylation data (beta and M values) and
#' cell-type adjustment. Module 24 covered genomic inflation in [GWAS](../../../glossary.md#gwas), Module 38
#' [meta-analysis](../../../glossary.md#meta-analysis), and Module 47 the [sign test](../../../glossary.md#sign-test). Papers on clonal
#' haematopoiesis (CHIP) and methylation chain all of these together: one
#' regression per [CpG](../../../glossary.md#cpg), a check of inflation, replication in a second cohort,
#' a meta-analysis, and an [enrichment](../../../glossary.md#gene-set-and-enrichment) test. This module runs that chain once,
#' on simulated data where we know the truth, and stops at the two places
#' where it most often goes wrong: correcting inflation that is real signal,
#' and testing enrichment against the wrong background.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | one [linear model](../../../glossary.md#linear-regression) per CpG, all at once with matrices, eq. (53.1) | `qr.solve` on a whole matrix |
#' | genomic inflation $\lambda$, and why it can mislead in an [EWAS](../../../glossary.md#ewas), eq. (53.2) | |
#' | an empirical null from the centre of the z-values, eq. (53.3) | |
#' | replication by [FDR](../../../glossary.md#false-discovery-rate) and direction; inverse-variance meta-analysis, eq. (53.4) | |
#' | enrichment against a matched background, eq. (53.5) | [permutation](../../../glossary.md#permutation-test) within bins |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
testing <- course$library("testing")

course$setup("53_ewas_start_to_finish")
set.seed(53)

#' ## 1. The data: two cohorts, 3,000 CpGs
#'
#' Each person has an age, a sex, a processing batch, a neutrophil fraction
#' (blood cell mix), and CHIP status (carried more often when older).
#' Methylation, on the [M-value](../../../glossary.md#beta-value-and-m-value) scale, depends on age at many CpGs, on
#' neutrophil fraction at many CpGs, and on CHIP at 150 CpGs (5%). CHIP also
#' raises the neutrophil fraction, so cell mix is a [confounder](../../../glossary.md#confounder) (Topic 23).
#' Real CpGs also differ in their mean level; at intermediate levels (near
#' 50% methylated) a CpG has more room to move, and we let effects be larger
#' there.

#+ data
n_cpgs <- 3000
mean_level <- stats::runif(n_cpgs, -4, 4)                # M-value of each CpG; 0 means 50% methylated
room <- 1 - abs(mean_level) / 4                           # 1 at intermediate levels, 0 at the extremes
age_effect <- stats::rnorm(n_cpgs, 0, 0.02)
cell_effect <- stats::rnorm(n_cpgs, 0, 2)
chip_effect <- numeric(n_cpgs)
chip_targets <- sample(n_cpgs, 150)
chip_effect[chip_targets] <- sample(c(-1, 1), 150, replace = TRUE) * stats::runif(150, 0.3, 0.6) * 2 * room[chip_targets]^2

cohort <- function(n) {
  age <- stats::runif(n, 40, 85)
  chip <- as.numeric(stats::runif(n) < 0.03 + 0.003 * (age - 40))
  neutrophils <- pmin(pmax(0.55 + 0.08 * chip + stats::rnorm(n, 0, 0.06), 0.2), 0.9)
  sex <- stats::rbinom(n, 1, 0.5)
  batch <- sample(0:2, n, replace = TRUE)
  batch_shift <- matrix(stats::rnorm(n_cpgs * 3, 0, 0.15), n_cpgs)
  M <- mean_level + outer(age_effect, age - 60) + outer(cell_effect, neutrophils - 0.55) +
    outer(chip_effect, chip) + batch_shift[, batch + 1] + matrix(stats::rnorm(n_cpgs * n, 0, 0.5), n_cpgs)
  list(covariates = data.frame(chip, age, sex, batch, neutrophils), M = M)
}
discovery <- cohort(400)
replication <- cohort(300)
cat(sprintf("discovery: %d people, %.0f%% with CHIP;  replication: %d people, %.0f%% with CHIP\n",
            400, 100 * mean(discovery$covariates$chip), 300, 100 * mean(replication$covariates$chip)))

#' `mean_level + outer(...)` adds each CpG's level to every person's column,
#' because R recycles a vector down the columns of a matrix.
#'
#' ## 2. One regression per CpG, all at once
#'
#' For each CpG $j$ the model is a linear model (Module 11) (eq. (53.1)):
#'
#' $$M_{ij} = \beta_{0j} + \beta_{1j}\,\text{CHIP}_i + \boldsymbol\gamma_j^\top \mathbf c_i + \varepsilon_{ij}$$
#'
#' where $M_{ij}$ is the M-value of CpG $j$ in person $i$, $\beta_{1j}$ the
#' CHIP effect we test, and $\mathbf c_i$ the [covariates](../../../glossary.md#covariate) (age, age$^2$, sex,
#' batch, neutrophils). The [design matrix](../../../glossary.md#design-matrix) is the same for every CpG, so all
#' 3,000 fits are one matrix calculation: $\hat{\mathbf B} =
#' (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf M^\top$. We fit it twice,
#' with and without the neutrophil fraction.

#+ regression_functions
# Saved in the course library as biostat/epigenome.R
# Least squares of every row of Y (features x samples) on the same design X
# (eq. (53.1)). Returns the estimate, SE, t and p of one coefficient (column
# number `coefficient` of X) per feature.
per_feature_regression <- function(X, Y, coefficient = 2) {
  beta <- qr.solve(X, t(Y))                                    # p x features
  residuals <- t(Y) - X %*% beta
  df <- nrow(X) - ncol(X)
  sigma2 <- colSums(residuals^2) / df
  se <- sqrt(sigma2 * solve(crossprod(X))[coefficient, coefficient])
  t_value <- beta[coefficient, ] / se
  data.frame(estimate = beta[coefficient, ], se = se, t = t_value,
             p = 2 * stats::pt(abs(t_value), df, lower.tail = FALSE))
}

# Design matrix: intercept, CHIP, age, age^2, sex, batch dummies (and neutrophils).
ewas_design <- function(covariates, adjust_cells = TRUE) {
  age <- covariates$age - 60
  X <- cbind(1, covariates$chip, age, age^2, covariates$sex, covariates$batch == 1, covariates$batch == 2)
  if (adjust_cells) X <- cbind(X, covariates$neutrophils)
  X
}

#+ fit_all
adjusted <- per_feature_regression(ewas_design(discovery$covariates), discovery$M)
unadjusted <- per_feature_regression(ewas_design(discovery$covariates, FALSE), discovery$M)
is_target <- seq_len(n_cpgs) %in% chip_targets
for (fit in list(list("without cell adjustment", unadjusted), list("with cell adjustment", adjusted))) {
  hits <- testing$bh_adjust(fit[[2]]$p) < 0.05
  cat(sprintf("%24s: %d CpGs at FDR 5%%, of which %d are not CHIP targets\n", fit[[1]], sum(hits), sum(hits & !is_target)))
}

#' `qr.solve(X, t(Y))` solves all 3,000 [least-squares](../../../glossary.md#least-squares) problems at once, one
#' column of `t(Y)` per CpG; `crossprod(X)` is $\mathbf X^\top\mathbf X$.
#' **What you see.** Without the neutrophil fraction, many CpGs that respond
#' only to cell mix look like CHIP hits, because CHIP carriers have more
#' neutrophils. With it, the false hits mostly disappear.
#'
#' ## 3. Inflation: is it bias or signal?
#'
#' Module 24 measured inflation with $\lambda$ (eq. (53.2)):
#'
#' $$\lambda = \frac{\operatorname{median}(z_j^2)}{0.455}$$
#'
#' where $z_j$ is the z-value of CpG $j$ (here the t-value) and 0.455 the
#' median of a $\chi^2_1$ variable. In a GWAS most [SNPs](../../../glossary.md#snp) have no effect, so
#' $\lambda > 1$ signals [bias](../../../glossary.md#bias). In an EWAS of age, smoking or CHIP, *many* CpGs
#' truly change, which also pushes the median up. Dividing every $z^2$ by
#' $\lambda$ (genomic control) then removes real signal.
#'
#' A gentler tool estimates the null from the **centre** of the z-values,
#' where null CpGs should dominate (Efron's empirical null). Take the middle
#' half of the z-values, estimate their centre $\mu_0$ and spread
#' $\sigma_0$, and rescale (eq. (53.3)):
#'
#' $$z^*_j = \frac{z_j - \hat\mu_0}{\hat\sigma_0}$$
#'
#' Tools such as `bacon` do a more careful version of this. The question is
#' whether a correction helps, and the answer depends on *why* the z-values
#' are inflated. We compare two situations with $\lambda$ above 1: **bias**
#' (the model without cell adjustment) and **real widespread signal** (we add
#' a small true CHIP effect to 40% of CpGs, a pattern seen for age and
#' smoking).

#+ inflation_functions
# Saved in the course library as biostat/epigenome.R
# Genomic inflation factor (eq. (53.2)).
genomic_lambda <- function(z) stats::median(z^2) / stats::qchisq(0.5, 1)

# Centre and spread of the null from the middle half of the z-values
# (eq. (53.3)): median, and interquartile range / 1.349.
empirical_null <- function(z) {
  q <- stats::quantile(z, c(0.25, 0.5, 0.75), names = FALSE)
  c(centre = q[2], spread = (q[3] - q[1]) / 1.349)
}

#+ fig_qq_inflation
widespread_effect <- chip_effect + ifelse(stats::runif(n_cpgs) < 0.4, stats::rnorm(n_cpgs, 0, 0.08), 0)
M_widespread <- discovery$M + outer(widespread_effect - chip_effect, discovery$covariates$chip)
widespread <- per_feature_regression(ewas_design(discovery$covariates), M_widespread)
scenarios <- list("bias: cells not adjusted" = list(unadjusted, chip_effect),
                  "real widespread signal" = list(widespread, widespread_effect))
course$show_table(do.call(rbind, lapply(names(scenarios), function(label) {
  result <- scenarios[[label]][[1]]
  truth <- scenarios[[label]][[2]]
  null <- empirical_null(result$t)
  raw <- testing$bh_adjust(result$p) < 0.05
  corrected <- testing$bh_adjust(2 * stats::pnorm(abs((result$t - null[["centre"]]) / null[["spread"]]), lower.tail = FALSE)) < 0.05
  data.frame(situation = label, lambda = genomic_lambda(result$t), hits = sum(raw), false_hits = sum(raw & truth == 0),
             hits_after_correction = sum(corrected), false_after_correction = sum(corrected & truth == 0))
})), digits = 3)

course$show_plot("qq_inflation", function() {
  graphics::par(mfrow = c(1, 2))
  expected <- -log10((seq_len(n_cpgs) - 0.5) / n_cpgs)
  for (label in names(scenarios)) {
    result <- scenarios[[label]][[1]]
    graphics::plot(expected, -log10(sort(result$p)), pch = 19, cex = 0.3, col = plots$PALETTE[["blue"]],
                   xlab = "expected -log10 p", ylab = "observed -log10 p",
                   main = sprintf("%s: lambda = %.2f", label, genomic_lambda(result$t)))
    graphics::abline(0, 1, lty = 2)
  }
}, width = 11, height = 4)

#' **What you see.** Both QQ plots lift off the diagonal and both have
#' $\lambda$ above 1, but for opposite reasons. When the inflation is bias
#' (cell mix not adjusted), most hits are false, and the correction removes
#' many of them. When the inflation is real signal, the hits are true (CpGs
#' with any real CHIP effect count as true here), and the correction throws
#' true hits away. An inflated QQ plot and a $\lambda$ above 1 look the same
#' whatever their cause: **no correction can tell bias from widespread
#' signal on its own**. Remove bias by design (cell adjustment, batch,
#' matched samples), use $\lambda$ as a warning, and report results with and
#' without any correction.
#'
#' ## 4. Replication and meta-analysis
#'
#' Hits in the discovery cohort are checked in the replication cohort two
#' ways: is each one significant there (FDR over the replicated set), and do
#' the directions agree more than chance would allow (the sign test of
#' Module 47)? Finally the two cohorts are combined CpG by CpG with the
#' fixed-effect inverse-variance meta-analysis of Module 38 (eq. (53.4)):
#'
#' $$\hat\beta_{\text{meta}} = \frac{\sum_k w_k \hat\beta_k}{\sum_k w_k}, \quad w_k = \frac{1}{\text{SE}_k^2}, \quad \text{SE}_{\text{meta}} = \Big(\sum_k w_k\Big)^{-1/2}, \quad Q = \sum_k w_k\big(\hat\beta_k - \hat\beta_{\text{meta}}\big)^2$$
#'
#' where $k$ runs over cohorts, and Cochran's $Q$ (with $K - 1$ degrees of
#' freedom) checks whether the cohorts disagree more than noise allows.

#+ fig_replication
replicated_fit <- per_feature_regression(ewas_design(replication$covariates), replication$M)
discovered <- which(testing$bh_adjust(adjusted$p) < 0.05)
same_direction <- sign(adjusted$estimate[discovered]) == sign(replicated_fit$estimate[discovered])
replicated <- testing$bh_adjust(replicated_fit$p[discovered]) < 0.05 & same_direction
cat(sprintf("%d discovery hits; %d replicate (FDR 5%% and same direction); %d agree in direction, sign test p = %.2g\n",
            length(discovered), sum(replicated), sum(same_direction), testing$sign_test(sum(same_direction), length(discovered))))

weights <- 1 / rbind(adjusted$se, replicated_fit$se)^2
estimates <- rbind(adjusted$estimate, replicated_fit$estimate)
meta_estimate <- colSums(weights * estimates) / colSums(weights)
meta_se <- 1 / sqrt(colSums(weights))
meta_p <- 2 * stats::pnorm(abs(meta_estimate / meta_se), lower.tail = FALSE)
cochran_q <- colSums(weights * sweep(estimates, 2, meta_estimate)^2)
meta_hits <- testing$bh_adjust(meta_p) < 0.05
cat(sprintf("meta-analysis: %d CpGs at FDR 5%% (%d true targets);  Cochran's Q p < 0.05 at %.1f%% of CpGs (about 5%% expected)\n",
            sum(meta_hits), sum(meta_hits & is_target), 100 * mean(stats::pchisq(cochran_q, 1, lower.tail = FALSE) < 0.05)))

course$show_plot("replication", function() {
  graphics::plot(adjusted$estimate, replicated_fit$estimate, pch = 19, cex = 0.3, col = plots$PALETTE[["light"]],
                 xlab = "CHIP effect, discovery cohort", ylab = "CHIP effect, replication cohort",
                 main = "Discovery hits keep their direction in the second cohort")
  graphics::points(adjusted$estimate[discovered], replicated_fit$estimate[discovered], pch = 19, cex = 0.6,
                   col = plots$PALETTE[["red"]])
  graphics::abline(h = 0, v = 0, lwd = 0.6)
}, width = 6, height = 4.5)

#' **What you see.** Nearly every discovery hit has the same sign in the
#' replication cohort, and the sign test is overwhelming. Fewer pass FDR in
#' the smaller cohort: replication [power](../../../glossary.md#power) is lower, and the discovery effects
#' are inflated by selection (the winner's curse of Topic 43). The
#' meta-analysis finds more true targets than either cohort alone, and
#' Cochran's Q flags about the expected 5% of CpGs, as it should when the
#' cohorts share one true effect.
#'
#' ## 5. Enrichment: choose the background carefully
#'
#' Are CHIP hits enriched in enhancers? Suppose enhancer CpGs tend to sit at
#' intermediate methylation levels. Our hits also favour intermediate levels,
#' for a technical reason: those CpGs have room to move, so their effects are
#' bigger and easier to detect. A Fisher test of "hit" against "enhancer"
#' over all CpGs (Module 07) then reports enrichment even though CHIP targets
#' were chosen with no regard to enhancers. The fix is a **matched
#' background**: compare the hits with random sets of CpGs that have the
#' same distribution of methylation level (eFORGE and similar tools match on
#' probe properties in this way). Split the CpGs into bins of mean level,
#' and in each permutation draw, from each bin, as many random CpGs as there
#' are hits in that bin (eq. (53.5)):
#'
#' $$p = \frac{1 + \#\{b : E_b \ge E_{\text{obs}}\}}{1 + B}$$
#'
#' where $E_{\text{obs}}$ is the number of hits in enhancers, $E_b$ the number
#' for matched random set $b$, and $B$ the number of random sets.

#+ enrichment_function
# Saved in the course library as biostat/epigenome.R
# Enrichment of hits in an annotation against background sets matched on
# `matching_bins` (eq. (53.5)). Returns the observed count, the mean of the
# matched sets and the permutation p-value.
matched_enrichment <- function(is_hit, in_annotation, matching_bins, n_sets) {
  observed <- sum(is_hit & in_annotation)
  counts <- replicate(n_sets, {
    chosen <- unlist(lapply(unique(matching_bins), function(value) {
      pool <- which(matching_bins == value)
      pool[sample.int(length(pool), sum(is_hit[pool]))]
    }))
    sum(in_annotation[chosen])
  })
  c(observed = observed, matched_mean = mean(counts), p = (1 + sum(counts >= observed)) / (1 + n_sets))
}

#+ enrichment
in_enhancer <- stats::runif(n_cpgs) < ifelse(room > 0.6, 0.5, 0.05)   # enhancers favour intermediate levels
naive_p <- stats::fisher.test(table(meta_hits, in_enhancer))$p.value
level_bins <- cut(mean_level, stats::quantile(mean_level, seq(0, 1, 0.1)), include.lowest = TRUE)
matched <- matched_enrichment(meta_hits, in_enhancer, level_bins, 2000)
cat(sprintf("hits in enhancers: %d;  naive Fisher test p = %.2g\n", sum(meta_hits & in_enhancer), naive_p))
cat(sprintf("matched background: %.1f expected, permutation p = %.3f\n", matched[["matched_mean"]], matched[["p"]]))

#' `pool[sample.int(length(pool), k)]` draws $k$ CpGs from one bin without
#' replacement (safer than `sample(pool, k)`, which behaves differently when
#' `pool` has length 1). **What you see.** The naive test calls the
#' enrichment significant; against a background matched on methylation
#' level, the hits contain about as many enhancer CpGs as matched random sets
#' do. The enrichment was a property of which CpGs are detectable, not of
#' CHIP biology. The same logic lies behind GREAT for region sets (which
#' accounts for how much of the genome each gene's regulatory domain covers)
#' and the probe-number correction for gene sets in Module 23.
#'
#' ## What to take away
#'
#' 1. An EWAS is one linear model per CpG with the same design; adjust for
#'    age, sex, batch and cell mix, which can confound the exposure.
#' 2. $\lambda > 1$ in an EWAS can be bias or real signal, and no correction
#'    can tell which; remove bias by design and use corrections with care.
#' 3. Replicate by FDR and direction (sign test), then meta-analyse with
#'    inverse-variance weights and check heterogeneity with Q.
#' 4. Test enrichment against a background matched on whatever makes a CpG
#'    detectable (methylation level, probe density, CpG content).
#'
#' **Next:** [Module 54 Aging clocks and mortality scores](54_aging_clocks.nb.html).
