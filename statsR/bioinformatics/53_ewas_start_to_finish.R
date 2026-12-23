#' ---
#' title: "Module 53 - An epigenome-wide association study, start to finish"
#' output: html_notebook
#' ---
#'

#' # Module 53: An epigenome-wide association study, start to finish
#'
#' **Curriculum link:** Topic 53, equations (53.1)-(53.10)
#' ([Topic 53](../../../docs/topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md))
#' **Assumes:** `08`, `11`, `23`, `24`, `38`, `47`.
#' **Reading order:** step 54 of 74, about 120 minutes.
#'
#' **Next:** [Applied 28b Survival analysis with molecular biomarkers](28b_survival_biomarkers.nb.html).
#'
#' ## Where we are
#'
#' Module 23 covered the units of methylation data (beta and M values) and
#' cell-type adjustment. Module 24 covered genomic inflation in [GWAS](../../../docs/terms/gwas.md), Module
#' 38 [meta-analysis](../../../docs/terms/meta-analysis.md), and Module 47 the [sign test](../../../docs/terms/sign-test.md). Papers on clonal
#' haematopoiesis (CHIP) and methylation chain all of these together (Uddin et
#' al. 2022; Kirmani et al. 2025): one regression per [CpG](../../../docs/terms/cpg.md), a check of
#' inflation, replication in a second cohort, a meta-analysis, and an
#' [enrichment](../../../docs/terms/gene-set-and-enrichment.md) test. This module runs that chain once, on simulated data where
#' we know the truth, and stops at the two places where it most often goes
#' wrong: correcting inflation that is real signal, and testing enrichment
#' against the wrong background.
#'
#' CHIP means that one blood stem cell with a mutation in a leukaemia gene has
#' grown into a clone, in a person without blood cancer. It is rare below age
#' 40 and found in about 10% of people aged 70 to 79 (Jaiswal et al. 2014).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | one [linear model](../../../docs/terms/linear-regression.md) per CpG, all at once with matrices, eq. (53.1) | `qr.solve` on a whole matrix |
#' | genomic inflation $\lambda$, and why it can mislead in an [EWAS](../../../docs/terms/ewas.md), eq. (53.2) | |
#' | an empirical null from the centre of the z-values, eq. (53.3) | |
#' | replication by [FDR](../../../docs/terms/false-discovery-rate.md) and direction; inverse-variance meta-analysis, eq. (53.4) | |
#' | enrichment against a matched background, eq. (53.5) | [permutation](../../../docs/terms/permutation-test.md) within bins |
#' | detecting a clone from reads, and [misclassified](../../../docs/terms/misclassification.md) carriers, eqs. (53.6)-(53.7) | `stats::pbinom` |
#' | genomic control per cohort; cohorts that share people, eqs. (53.8)-(53.9) | |
#' | comparing two EWAS; [eQTM](../../../docs/terms/eqtm-and-mqtl.md) on [residuals](../../../docs/terms/residual.md), eq. (53.10) | a projection matrix with `MASS::ginv` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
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
#' (blood cell mix; in real studies it is estimated from the methylation data
#' themselves, Houseman et al. 2012), and CHIP status (about 10% carry it,
#' more often when older; in the two cohorts of Uddin et al. 2022 it was 5%
#' and 15%). Methylation, on the [M-value](../../../docs/terms/beta-value-and-m-value.md) scale, depends on age at many CpGs,
#' on neutrophil fraction at many CpGs, and on CHIP at 150 CpGs (5%). CHIP
#' also raises the neutrophil fraction, so cell mix is a [confounder](../../../docs/terms/confounder.md) (Topic
#' 23). Real CpGs also differ in their mean level; at intermediate levels
#' (near 50% methylated) a CpG has more room to move, and we let effects be
#' larger there.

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
#' CHIP effect we test, and $\mathbf c_i$ the [covariates](../../../docs/terms/covariate.md) (age, age$^2$, sex,
#' batch, neutrophils). The [design matrix](../../../docs/terms/design-matrix.md) is the same for every CpG, so all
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

#' `qr.solve(X, t(Y))` solves all 3,000 [least-squares](../../../docs/terms/least-squares.md) problems at once, one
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
#' median of a $\chi^2_1$ variable. In a GWAS most [SNPs](../../../docs/terms/snp.md) have no effect, so
#' $\lambda > 1$ signals [bias](../../../docs/terms/bias.md). In an EWAS of age, smoking or CHIP, *many* CpGs
#' truly change, which also pushes the median up. Van Iterson et al. (2017)
#' make the same point: $\lambda$ is not a valid measure of inflation when
#' many small effects are real, and in an EWAS that is the rule, not the
#' exception. Dividing every $z^2$ by $\lambda$ (genomic control, Devlin and
#' Roeder 1999) then removes real signal.
#'
#' A gentler tool estimates the null from the **centre** of the z-values,
#' where null CpGs should dominate (Efron's empirical null). Take the middle
#' half of the z-values, estimate their centre $\mu_0$ and spread
#' $\sigma_0$, and rescale (eq. (53.3)):
#'
#' $$z^*_j = \frac{z_j - \hat\mu_0}{\hat\sigma_0}$$
#'
#' The `bacon` package does a more careful version of this (van Iterson et al.
#' 2017). The question is whether a correction helps, and the answer depends
#' on *why* the z-values are inflated. We compare two situations with
#' $\lambda$ above 1: **bias** (the model without cell adjustment) and **real
#' widespread signal** (we add a small true CHIP effect to 40% of CpGs; the
#' 40% is our choice).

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
#' the smaller cohort: replication [power](../../../docs/terms/power.md) is lower, and the discovery effects
#' are inflated by selection (the winner's curse of Topic 43; Palmer and Pe'er
#' 2017 measured it in published GWAS). The meta-analysis finds more true
#' targets than either cohort alone, and Cochran's Q flags about the expected
#' 5% of CpGs, as it should when the cohorts share one true effect.
#'
#' Uddin et al. (2022) used the same two rules, FDR below 0.05 and the same
#' direction. In their second cohort 66% of the CpGs found for any CHIP and
#' 84% of those found for mutations in the gene DNMT3A replicated, but only
#' 13% of those for TET2. They put the low number down to the few people with
#' a TET2 mutation in that cohort: a failed replication can be a lack of
#' power.
#'
#' ## 5. Enrichment: choose the background carefully
#'
#' Are CHIP hits enriched in enhancers? Suppose enhancer CpGs tend to sit at
#' intermediate methylation levels. Our hits also favour intermediate levels,
#' for a technical reason: those CpGs have room to move, so their effects are
#' bigger and easier to detect. A Fisher test of "hit" against "enhancer" over
#' all CpGs (Module 07) then reports enrichment even though CHIP targets were
#' chosen with no regard to enhancers. The fix is a **matched background**:
#' compare the hits with random sets of CpGs that have the same distribution
#' of methylation level. (The eFORGE tool works this way: it compares the hits
#' with 1,000 random probe sets matched on their position in genes and CpG
#' islands; Breeze et al. 2016.) Split the CpGs into bins of mean level, and
#' in each permutation draw, from each bin, as many random CpGs as there are
#' hits in that bin (eq. (53.5)):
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
#' `pool` has length 1). **What you see.** The naive test calls the enrichment
#' significant; against a background matched on methylation level, the hits
#' contain about as many enhancer CpGs as matched random sets do. The
#' enrichment was a property of which CpGs are detectable, not of CHIP
#' biology. The same logic lies behind GREAT for region sets (which accounts
#' for how much of the genome each gene's regulatory domain covers, McLean et
#' al. 2010) and the probe-number correction for gene sets in Module 23.
#'
#' ## 6. Who counts as a carrier: clone size and misclassification
#'
#' CHIP is called from sequencing reads. A clone that makes up a fraction
#' $f$ of the reads at a site (the **[variant allele fraction](../../../docs/terms/variant-allele-fraction.md)**, VAF) gives a
#' number of mutant reads $A$ out of the $d$ reads covering the site (the
#' **depth**) that follows a [binomial distribution](../../../docs/terms/binomial-distribution.md) (Module 04). A caller that
#' needs at least $a$ mutant reads finds the clone with probability
#' (eq. (53.6)):
#'
#' $$P(\text{called} \mid f, d) = P(A \ge a) = 1 - \sum_{k=0}^{a-1} \binom{d}{k} f^k (1-f)^{d-k}$$
#'
#' where $f$ is the VAF, $d$ the depth and $a$ the smallest number of mutant
#' reads the caller accepts. At the 40x depth of whole-genome sequencing small
#' clones are often missed, so some true carriers are counted as controls.
#' (Kirmani et al. 2025 say that at this depth clones with a VAF above 10% are
#' found reliably and smaller ones are not.) If a share $m$ of the people
#' called controls are in fact carriers, the called controls have mean
#' $(1-m)\mu_0 + m\,\mu_{\text{missed}}$, and the difference we estimate is
#' (eq. (53.7)):
#'
#' $$\hat\Delta = \mu_{\text{called}} - \big[(1-m)\,\mu_0 + m\,\mu_{\text{missed}}\big] = (\mu_{\text{called}} - \mu_0) - m\,(\mu_{\text{missed}} - \mu_0)$$
#'
#' where $\mu_{\text{called}}$, $\mu_{\text{missed}}$ and $\mu_0$ are the mean
#' methylation of called carriers, missed carriers and true non-carriers. The
#' last term is the **misclassification** of carriers as controls, and it
#' always pulls the estimate toward zero. A second force pushes the other way:
#' a mutant clone changes methylation only in its own cells, so the shift in a
#' blood sample grows with the clone's share of the cells, and the carriers we
#' do call are the larger clones. Both CHIP papers therefore repeat the EWAS
#' with a stricter definition (VAF above 10%) as a sensitivity analysis.

#+ detection_function
# Saved in the course library as biostat/epigenome.R
# Chance that a clone with variant allele fraction `vaf` is called at
# sequencing `depth` when the caller needs `min_reads` mutant reads (eq. (53.6)).
detection_probability <- function(vaf, depth, min_reads = 3) {
  stats::pbinom(min_reads - 1, depth, vaf, lower.tail = FALSE)
}

#+ clone_detection
for (f in c(0.02, 0.05, 0.10)) {
  cat(sprintf("VAF %.0f%%: called with probability %.2f at 40x, %.2f at 150x\n",
              100 * f, detection_probability(f, 40), detection_probability(f, 150)))
}
# One CpG in 20,000 people. 15% carry a clone; its VAF is skewed toward small
# values. Methylation shifts in proportion to the share of mutant cells
# (2 x VAF for a heterozygous mutation), by 1.5 M-value units for a full clone.
n_people <- 20000
carrier <- stats::runif(n_people) < 0.15
vaf <- ifelse(carrier, pmin(pmax(stats::rlnorm(n_people, log(0.06), 0.8), 0.005), 0.45), 0)
methylation <- 1.5 * 2 * vaf + stats::rnorm(n_people, 0, 0.5)
called <- carrier & stats::rbinom(n_people, 40, vaf) >= 3 & vaf > 0.02
large <- called & vaf > 0.10
comparisons <- list(list("true carriers vs true non-carriers", carrier, !carrier),
                    list("called carriers (VAF > 2%, 40x) vs called controls", called, !called),
                    list("large clones (VAF > 10%) vs called controls", large, !called))
show_table(do.call(rbind, lapply(comparisons, function(x) data.frame(
  comparison = x[[1]], cases = sum(x[[2]]),
  difference = mean(methylation[x[[2]]]) - mean(methylation[x[[3]]])))))
m <- mean(carrier[!called])
mu_called <- mean(methylation[called]); mu_missed <- mean(methylation[carrier & !called])
mu_0 <- mean(methylation[!carrier])
cat(sprintf("means: called carriers %.3f, missed carriers %.3f, non-carriers %.3f;  m = %.3f\n",
            mu_called, mu_missed, mu_0, m))
cat(sprintf("eq. (53.7): %.3f  (the difference in the table: %.3f)\n",
            (mu_called - mu_0) - m * (mu_missed - mu_0), mean(methylation[called]) - mean(methylation[!called])))

course$show_plot("clone_detection", function() {
  graphics::par(mfrow = c(1, 2))
  vafs <- seq(0.005, 0.3, length.out = 200)
  graphics::plot(vafs, detection_probability(vafs, 40), type = "l", lwd = 2, col = plots$PALETTE[["red"]],
                 ylim = c(0, 1), xlab = "variant allele fraction (VAF)", ylab = "chance the clone is called",
                 main = "Small clones are missed at low depth")
  graphics::lines(vafs, detection_probability(vafs, 150), lwd = 2, col = plots$PALETTE[["blue"]])
  graphics::lines(vafs, detection_probability(vafs, 500), lwd = 2, col = plots$PALETTE[["green"]])
  graphics::abline(v = c(0.02, 0.10), lty = c(3, 2))
  graphics::legend("bottomright", c("depth 40x", "depth 150x", "depth 500x"), lwd = 2, bty = "n", cex = 0.8,
                   col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]], plots$PALETTE[["green"]]))
  breaks <- seq(0, 0.45, length.out = 61)
  graphics::hist(vaf[carrier], breaks = breaks, col = plots$PALETTE[["light"]], border = NA,
                 xlab = "variant allele fraction", ylab = "people", main = "Called carriers are the larger clones")
  graphics::hist(vaf[called], breaks = breaks, col = plots$PALETTE[["blue"]], border = NA, add = TRUE)
  graphics::legend("topright", c("all carriers", "called at 40x"), fill = c(plots$PALETTE[["light"]], plots$PALETTE[["blue"]]),
                   bty = "n", cex = 0.8)
}, width = 12, height = 4.2)

#' `stats::pbinom(a - 1, d, f, lower.tail = FALSE)` is $P(A \ge a)$. **What
#' you see.** At 40x a clone with VAF 2% is called about 5% of the time and
#' one with VAF 10% about 80% of the time; at 150x even 5% clones are found
#' almost always. In the simulated cohort fewer than half of the carriers are
#' called, and the missed ones sit among the controls (about 8% of the called
#' controls). Eq. (53.7) reproduces the estimated difference exactly: the
#' missed carriers subtract $m(\mu_{\text{missed}} - \mu_0)$, a small amount
#' because their clones are small. The estimate is still larger than the
#' difference between all true carriers and non-carriers, because calling
#' keeps the large clones, and the stricter VAF > 10% comparison is larger
#' again. A stronger effect under the stricter definition is what this model
#' predicts, so it supports, rather than contradicts, the main analysis; the
#' estimate always describes the carriers that sequencing can see. In real
#' data the two analyses were similar: Kirmani et al. (2025) found 78% of
#' their CpGs again with the stricter definition.
#'
#' ## 7. Pooling cohorts: genomic control and shared participants
#'
#' Two checks come before a meta-analysis. First, a cohort whose z-values are
#' inflated by [bias](../../../docs/terms/bias.md) would get too much weight. Kirmani et al. (2025) corrected
#' such cohorts before pooling. The usual correction uses the cohort's own
#' $\lambda$ (eq. (53.8)):
#'
#' $$z_{\text{GC}} = \frac{z}{\sqrt{\lambda}}, \qquad \text{SE}_{\text{GC}} = \text{SE}\,\sqrt{\lambda}$$
#'
#' which divides each $z^2$ by $\lambda$ and lowers that cohort's weight
#' $w = 1/\text{SE}^2$ by the factor $\lambda$. Section 3 showed the cost: if
#' the inflation is real signal, the correction removes signal too, which is
#' why that paper applied a correction only above a high value,
#' $\lambda > 1.5$.
#'
#' Second, the meta-analysis formula (eq. (53.4)) assumes the cohorts are
#' **independent**. Cohorts sometimes share participants: in Kirmani et al.
#' (2025) some people were in two of the four cohorts and were kept in both.
#' Then the two estimates are correlated, with correlation close to
#' $\rho = n_s / \sqrt{n_1 n_2}$ under the null, where $n_s$ is the number of
#' [shared people](../../../docs/terms/sample-overlap.md) and $n_1, n_2$ the cohort sizes (Lin and Sullivan 2009). The
#' [variance](../../../docs/terms/variance.md) of the pooled estimate is then (eq. (53.9)):
#'
#' $$\operatorname{Var}(\hat\beta_{\text{meta}}) = \frac{w_1^2 v_1 + w_2^2 v_2 + 2\,w_1 w_2\,\rho\,\sqrt{v_1 v_2}}{(w_1 + w_2)^2}$$
#'
#' where $v_k = \text{SE}_k^2$ and $w_k = 1/v_k$. The usual formula drops the
#' last term, so with shared people it reports a [standard error](../../../docs/terms/standard-error.md) that is too
#' small and too many hits. $\rho$ can also be estimated from the data, as the
#' correlation of the two cohorts' z-values over CpGs with no effect.

#+ overlap_function
# Saved in the course library as biostat/epigenome.R
# Fixed-effect meta-analysis of two correlated estimates (eq. (53.9)).
# Returns the pooled estimate and its standard error.
overlap_meta <- function(estimates, ses, rho) {
  v1 <- ses[[1]]^2; v2 <- ses[[2]]^2
  w1 <- 1 / v1; w2 <- 1 / v2
  list(estimate = (w1 * estimates[[1]] + w2 * estimates[[2]]) / (w1 + w2),
       se = sqrt((w1^2 * v1 + w2^2 * v2 + 2 * w1 * w2 * rho * sqrt(v1 * v2)) / (w1 + w2)^2))
}

#+ overlap
# 2,000 null CpGs measured in 1,600 people. Cohort A is people 1-1,000, cohort B
# people 601-1,600, so 400 people are in both.
n_null <- 2000; pool <- 1600
exposure <- as.numeric(stats::runif(pool) < 0.3)
M_null <- matrix(stats::rnorm(n_null * pool), n_null)
in_a <- seq_len(pool) <= 1000; in_b <- seq_len(pool) > 600
fit_a <- per_feature_regression(cbind(1, exposure[in_a]), M_null[, in_a])
fit_b <- per_feature_regression(cbind(1, exposure[in_b]), M_null[, in_b])
rho_formula <- 400 / sqrt(1000 * 1000)
rho_data <- stats::cor(fit_a$t, fit_b$t)
show_table(do.call(rbind, lapply(list(list("ignore the overlap (rho = 0)", 0), list("rho from n_s / sqrt(n1 n2)", rho_formula),
                                      list("rho from the null z-values", rho_data)), function(x) {
  pooled <- overlap_meta(list(fit_a$estimate, fit_b$estimate), list(fit_a$se, fit_b$se), x[[2]])
  p <- 2 * stats::pnorm(abs(pooled$estimate / pooled$se), lower.tail = FALSE)
  data.frame(analysis = x[[1]], rho = x[[2]], share_of_null_CpGs_with_p_below_0.05 = mean(p < 0.05))
})))

#' **What you see.** Every CpG here is null, so 5% of them should reach
#' $p < 0.05$. Ignoring the 400 shared people gives too many, because the
#' pooled standard error is too small. Using $\rho$ in eq. (53.9), from the
#' formula or from the correlation of the null z-values (both about 0.4),
#' brings the rate back to about 5%. When cohorts may overlap, find out how
#' many people they share, or estimate $\rho$ from the null CpGs.
#'
#' ## 8. Comparing two EWAS, and linking CpGs to expression
#'
#' **Do two exposures change the same CpGs?** Uddin et al. (2022) compared
#' their CHIP EWAS with an EWAS of age by the [correlation](../../../docs/terms/correlation.md) of the two sets of
#' z-values across all CpGs, and found none (-0.015). Among the CpGs that were
#' hits for CHIP it was 0.44, so say which CpGs a correlation was computed on.
#' A z-value is the effect divided by its standard error, and the standard
#' error depends on the sample size, so the correlation of z measures how
#' similar the two patterns of effects are, but only if nothing links the two
#' analyses. Two things can create a correlation on their own: shared people
#' (section 7) and a shared [confounder](../../../docs/terms/confounder.md). CHIP becomes more common with age, so
#' a CHIP model without age picks up the age pattern.
#'
#' **From a CpG to a gene.** An expression quantitative trait methylation
#' (**eQTM**) analysis regresses the expression of a nearby gene on the CpG's
#' methylation, adjusting for covariates. Kirmani et al. (2025) first removed
#' the covariates from both and then regressed residual on residual. The
#' [Frisch-Waugh-Lovell theorem](../../../docs/terms/frisch-waugh-lovell-theorem.md) says this gives exactly the same slope as the
#' full model (eq. (53.10)):
#'
#' $$\hat b = \frac{\tilde{\mathbf m}^\top \tilde{\mathbf e}}{\tilde{\mathbf m}^\top \tilde{\mathbf m}}, \qquad \tilde{\mathbf m} = (\mathbf I - \mathbf H_C)\,\mathbf m, \quad \tilde{\mathbf e} = (\mathbf I - \mathbf H_C)\,\mathbf e$$
#'
#' where $\mathbf m$ is the methylation of one CpG across people, $\mathbf e$
#' the gene's expression, $\mathbf C$ the covariate matrix and
#' $\mathbf H_C = \mathbf C(\mathbf C^\top\mathbf C)^{-1}\mathbf C^\top$ the
#' matrix that fits the covariates (Module 16). The slope is the same; the
#' standard error from the residual regression uses $n - 2$ degrees of
#' freedom instead of $n - p - 1$ (with $p$ the number of covariates), so it
#' is slightly too small unless corrected.

#+ signatures_and_eqtm
X_discovery <- ewas_design(discovery$covariates)
age_fit <- per_feature_regression(X_discovery[, c(1, 3, 2, 4:8)], discovery$M)      # age is now column 2
chip_no_age <- per_feature_regression(X_discovery[, -c(3, 4)], discovery$M)
cat(sprintf("correlation of z-values, CHIP EWAS vs age EWAS: CHIP model with age %.2f, CHIP model without age %.2f\n",
            stats::cor(adjusted$t, age_fit$t), stats::cor(chip_no_age$t, age_fit$t)))

cpg <- chip_targets[1]
covariate_matrix <- X_discovery[, -2]                       # intercept, age, age^2, sex, batch, neutrophils
methylation_cpg <- discovery$M[cpg, ]
expression <- 2 - 0.8 * methylation_cpg + 1.5 * discovery$covariates$neutrophils + 0.01 * discovery$covariates$age +
  stats::rnorm(400, 0, 0.5)
full <- stats::coef(stats::lm(expression ~ covariate_matrix - 1 + methylation_cpg))[["methylation_cpg"]]
fit_covariates <- covariate_matrix %*% MASS::ginv(covariate_matrix)
m_resid <- methylation_cpg - fit_covariates %*% methylation_cpg
e_resid <- expression - fit_covariates %*% expression
cat(sprintf("eQTM slope: full model %.4f;  residual on residual %.4f  (truth -0.8)\n",
            full, sum(m_resid * e_resid) / sum(m_resid^2)))

course$show_plot("signatures_and_eqtm", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(age_fit$t, chip_no_age$t, pch = 19, cex = 0.3, col = plots$PALETTE[["red"]],
                 xlab = "z-value, age EWAS", ylab = "z-value, CHIP EWAS",
                 main = "A shared confounder makes signatures look alike")
  graphics::points(age_fit$t, adjusted$t, pch = 19, cex = 0.3, col = plots$PALETTE[["blue"]])
  graphics::legend("topleft", c("CHIP model without age", "CHIP model with age"), pch = 19, bty = "n", cex = 0.8,
                   col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]]))
  graphics::plot(m_resid, e_resid, pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]],
                 xlab = "methylation, covariates removed", ylab = "expression, covariates removed",
                 main = "eQTM on residuals: same slope as the full model")
}, width = 12, height = 4.2)

#' `MASS::ginv(C)` gives $(\mathbf C^\top\mathbf C)^{-1}\mathbf C^\top$,
#' so `C %*% MASS::ginv(C)` is the matrix $\mathbf H_C$ that fits the covariates.
#' **What you see.** In this simulation the CHIP and age effects were drawn
#' independently, so the honest correlation of the two signatures is near
#' zero, and that is what the CHIP model with age gives. Drop age from the
#' CHIP model and the two signatures appear related, only because carriers
#' are older. On the right, the residual-on-residual slope equals the
#' full-model slope to every printed digit (eq. (53.10)), and both are close
#' to the true $-0.8$.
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
#' 5. Small clones are missed at low sequencing depth; missed carriers sit
#'    among the controls and pull the effect toward zero (eq. (53.7)). The
#'    estimate describes the clones sequencing can see, which are the large ones.
#' 6. Before pooling cohorts, check for inflation and for shared people;
#'    shared people need the correlation term of eq. (53.9).
#' 7. A correlation between two EWAS signatures can come from a shared
#'    confounder; residual-on-residual regression gives the full-model slope.
#'
#' ## Sources
#'
#' - Breeze CE, et al. (2016). eFORGE: a tool for identifying cell type-specific signal in epigenomic data. *Cell Reports* 17(8):2137-2150. [doi](https://doi.org/10.1016/j.celrep.2016.10.059)
#' - Devlin B, Roeder K (1999). Genomic control for association studies. *Biometrics* 55(4):997-1004. [doi](https://doi.org/10.1111/j.0006-341X.1999.00997.x)
#' - Houseman EA, et al. (2012). DNA methylation arrays as surrogate measures of cell mixture distribution. *BMC Bioinformatics* 13:86. [doi](https://doi.org/10.1186/1471-2105-13-86)
#' - Jaiswal S, et al. (2014). Age-related clonal hematopoiesis associated with adverse outcomes. *New England Journal of Medicine* 371(26):2488-2498. [doi](https://doi.org/10.1056/NEJMoa1408617)
#' - Kirmani S, et al. (2025). Epigenome-wide DNA methylation association study of CHIP provides insight into perturbed gene regulation. *Nature Communications* 16:4678. [doi](https://doi.org/10.1038/s41467-025-59333-w)
#' - Lin DY, Sullivan PF (2009). Meta-analysis of genome-wide association studies with overlapping subjects. *American Journal of Human Genetics* 85(6):862-872. [doi](https://doi.org/10.1016/j.ajhg.2009.11.001)
#' - McLean CY, et al. (2010). GREAT improves functional interpretation of cis-regulatory regions. *Nature Biotechnology* 28(5):495-501. [doi](https://doi.org/10.1038/nbt.1630)
#' - Palmer C, Pe'er I (2017). Statistical correction of the Winner's Curse explains replication variability in quantitative trait genome-wide association studies. *PLoS Genetics* 13(7):e1006916. [doi](https://doi.org/10.1371/journal.pgen.1006916)
#' - Uddin MDM, et al. (2022). Clonal hematopoiesis of indeterminate potential, DNA methylation, and risk for coronary artery disease. *Nature Communications* 13:5350. [doi](https://doi.org/10.1038/s41467-022-33093-3)
#' - van Iterson M, van Zwet EW, Heijmans BT (2017). Controlling bias and inflation in epigenome- and transcriptome-wide association studies using the empirical null distribution. *Genome Biology* 18:19. [doi](https://doi.org/10.1186/s13059-016-1131-9)
#'
#' **Next:** [Applied 28b Survival analysis with molecular biomarkers](28b_survival_biomarkers.nb.html).
