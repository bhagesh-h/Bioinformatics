#' ---
#' title: "Module 56 - Instruments, [mediation](../../../docs/terms/mediator.md) and [heritability](../../../docs/terms/heritability.md)"
#' output: html_notebook
#' ---
#'

#' # Module 56: Instruments, mediation and heritability
#'
#' **Curriculum link:** Topic 56, equations (56.1)-(56.6)
#' ([Topic 56](../../../docs/topics/topic-56-instruments-mediation-and-heritability.md))
#' **Assumes:** `05`, `10`, `14`, `32`, `43`.
#' **Reading order:** step 70 of 74, about 60 minutes.
#'
#' **Next:** [Module 44 Power and design for omics](44_power_and_design_for_omics.nb.html).
#'
#' ## Where we are
#'
#' Module 43 estimated causal effects with [Mendelian randomisation](../../../docs/terms/instrumental-variable-and-mendelian-randomisation.md) (MR) from
#' many genetic variants, and heritability from [GWAS](../../../docs/terms/gwas.md) summary statistics.
#' Methylation papers use three more tools that were missing. Uddin et al.
#' (2022) and Kirmani et al. (2025) asked whether methylation changes linked
#' to clonal haematopoiesis (CHIP) cause heart disease. Both used instruments,
#' and Uddin et al. also tested mediation:
#'
#' - **checks on the genetic instruments**: the [Wald ratio](../../../docs/terms/wald-ratio.md) for one variant,
#'   instrument strength, removing outlying variants, and the direction of the
#'   effect;
#' - **testing an indirect (mediated) effect**, for example "age changes
#'   methylation partly through clonal haematopoiesis", with the [Sobel test](../../../docs/terms/sobel-test.md)
#'   and the [bootstrap](../../../docs/terms/bootstrap.md);
#' - **heritability from families**, the older route, with a kinship matrix.
#'   Lu et al. (2019) used it to show that [age acceleration](../../../docs/terms/age-acceleration.md) by GrimAge is
#'   partly inherited ($h^2 = 0.30$).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the Wald ratio and its [standard error](../../../docs/terms/standard-error.md), eq. (56.1) | |
#' | instrument strength: the first-stage F statistic, eq. (56.2) | |
#' | removing outlying instruments; the Steiger direction test, eqs. (56.3)-(56.4) | |
#' | the Sobel test versus a bootstrap interval for an indirect effect, eq. (56.5) | |
#' | heritability from families with a kinship matrix, eq. (56.6) | a multivariate normal [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) per family |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")

course$setup("56_instruments_mediation_heritability")
set.seed(56)

#' ## 1. One variant: the Wald ratio
#'
#' A genetic variant $G$ raises methylation at a [CpG](../../../docs/terms/cpg.md) ($X$) by $\beta_X$ per
#' [allele](../../../docs/terms/allele.md), and (only through $X$) changes a disease marker $Y$ by
#' $\beta_Y = \theta\beta_X$, where $\theta$ is the causal effect of $X$ on
#' $Y$. The **Wald ratio** estimates $\theta$ from the two regressions on $G$
#' (eq. (56.1)):
#'
#' $$\hat\theta = \frac{\hat\beta_Y}{\hat\beta_X}, \qquad \text{SE}(\hat\theta) \approx \sqrt{\frac{\text{SE}_Y^2}{\hat\beta_X^2} + \frac{\hat\beta_Y^2\,\text{SE}_X^2}{\hat\beta_X^4}}$$
#'
#' where $\text{SE}_X$ and $\text{SE}_Y$ are the standard errors of the two
#' regression slopes; the SE comes from the delta method (Module 05). The
#' first term is often used alone; the second matters when $\hat\beta_X$ is
#' imprecise. A hidden [confounder](../../../docs/terms/confounder.md) $U$ affects both $X$ and $Y$; the ordinary
#' regression of $Y$ on $X$ is [biased](../../../docs/terms/bias.md) by it, but $G$ is not related to $U$:
#' people get their alleles at random from their parents (Lawlor et al. 2008).
#' Kirmani et al. (2025) used the Wald ratio for every CpG that had only one
#' usable variant.

#+ wald_ratio
simulate_mr <- function(n, instrument_strength, theta) {
  g <- stats::rbinom(n, 2, 0.3)
  u <- stats::rnorm(n)
  x <- instrument_strength * g + u + stats::rnorm(n)
  list(g = g, x = x, y = theta * x + 1.5 * u + stats::rnorm(n))
}
slope_and_se <- function(x, y) {                      # least-squares slope and SE (Module 11)
  fit <- models$linear_model(cbind(intercept = 1, slope = x), y)
  c(slope = fit$coef[2], se = fit$se[[2]])
}
data <- simulate_mr(20000, 0.5, 0.3)
bx <- slope_and_se(data$g, data$x)
by <- slope_and_se(data$g, data$y)
wald <- by[["slope"]] / bx[["slope"]]
wald_se <- sqrt(by[["se"]]^2 / bx[["slope"]]^2 + by[["slope"]]^2 * bx[["se"]]^2 / bx[["slope"]]^4)
cat(sprintf("true effect 0.30;  ordinary regression of Y on X: %.3f (confounded)\n", slope_and_se(data$x, data$y)[["slope"]]))
cat(sprintf("Wald ratio: %.3f (SE %.3f, first term only %.3f)\n", wald, wald_se, by[["se"]] / abs(bx[["slope"]])))

#' **What you see.** The ordinary regression is pulled far from 0.3 by the
#' confounder; the Wald ratio is close to it, with a wider standard error.
#'
#' ## 2. Weak instruments
#'
#' If the variant barely moves $X$, the ratio divides by a number close to 0
#' and becomes unstable; in one-sample MR it is also biased **toward the
#' confounded regression** (Burgess and Thompson 2011). When the two slopes
#' come from two separate samples, the bias is toward zero instead (Burgess et
#' al. 2016). Instrument strength is measured by the **first-stage F
#' statistic** (eq. (56.2)):
#'
#' $$F = \frac{\hat\beta_X^2}{\text{SE}_X^2}$$
#'
#' for one variant (the squared t-statistic of $G$ in the regression of $X$ on
#' $G$). The usual rule asks for $F > 10$. In one-sample data, $F = 10$ means
#' that about 10% of the confounding bias is left (Burgess et al. 2016), so 10
#' is a minimum, not a guarantee. We repeat the study 500 times at three
#' strengths.

#+ weak_instruments
course$show_table(do.call(rbind, lapply(c(0.03, 0.08, 0.5), function(strength) {
  runs <- replicate(500, {
    d <- simulate_mr(2000, strength, 0.3)
    fx <- slope_and_se(d$g, d$x)
    c(ratio = slope_and_se(d$g, d$y)[["slope"]] / fx[["slope"]], f = (fx[["slope"]] / fx[["se"]])^2)
  })
  data.frame(instrument_strength = strength, median_F = stats::median(runs["f", ]),
             median_wald_ratio = stats::median(runs["ratio", ]), iqr_of_ratios = stats::IQR(runs["ratio", ]))
})), digits = 3)

#' **What you see.** With a strong instrument ($F$ in the hundreds) the ratio
#' sits near 0.3 with a small spread. With weak ones ($F$ below 10) the ratios
#' scatter wildly and their middle drifts toward the confounded value. Report
#' $F$ for every instrument.
#'
#' ## 3. Many variants: outliers and direction
#'
#' With several independent variants, each gives its own Wald ratio $r_j$, and
#' the inverse-variance weighted (IVW) average of Module 43 combines them
#' (Burgess et al. 2013). A variant that also affects $Y$ by another route
#' (pleiotropy) gives a ratio far from the rest. The **HEIDI-outlier** step of
#' the GSMR method removes such variants, those with $P < 0.01$ in a test
#' against the rest (Zhu et al. 2018); a simple version tests each ratio
#' against the IVW estimate (eq. (56.3)):
#'
#' $$z_j = \frac{r_j - \hat\theta_{\text{IVW}}}{\text{SE}(r_j)}$$
#'
#' where $\text{SE}(r_j)$ is the Wald-ratio SE of variant $j$; variants with
#' $|z_j|$ above 3 are dropped and the estimate recomputed.
#'
#' Is the effect really from $X$ to $Y$, and not the reverse? The **Steiger
#' test** (Hemani et al. 2017) compares how much [variance](../../../docs/terms/variance.md) the variants explain
#' in each (eq. (56.4)):
#'
#' $$z_{\text{Steiger}} = \frac{\operatorname{atanh}(r_{GX}) - \operatorname{atanh}(r_{GY})}{\sqrt{1/(n_X - 3) + 1/(n_Y - 3)}}$$
#'
#' where $r_{GX}$ and $r_{GY}$ are the [correlations](../../../docs/terms/correlation.md) of the variant score with
#' $X$ and $Y$ and $n$ the sample sizes (the Fisher $z$ of Module 10). If $X$
#' causes $Y$, the variants should explain more of $X$ than of $Y$
#' ($z_{\text{Steiger}} > 0$). The test can point the wrong way when one of
#' the two traits is measured with much more error than the other, or when
#' variants are pleiotropic (Hemani et al. 2017).

#+ fig_mr_outliers
n <- 20000
genotypes <- matrix(stats::rbinom(n * 12, 2, 0.3), n)
effects_on_x <- stats::runif(12, 0.15, 0.3)
pleiotropy <- numeric(12)
pleiotropy[c(4, 9)] <- c(0.25, -0.2)                   # two variants also act on Y directly
u <- stats::rnorm(n)
x <- as.vector(genotypes %*% effects_on_x) + u + stats::rnorm(n)
y <- 0.3 * x + as.vector(genotypes %*% pleiotropy) + 1.5 * u + stats::rnorm(n)
summary_table <- do.call(rbind, lapply(1:12, function(j) {
  fx <- slope_and_se(genotypes[, j], x)
  fy <- slope_and_se(genotypes[, j], y)
  data.frame(bx = fx[["slope"]], sx = fx[["se"]], by = fy[["slope"]], sy = fy[["se"]])
}))
summary_table$ratio <- summary_table$by / summary_table$bx
summary_table$ratio_se <- summary_table$sy / abs(summary_table$bx)
ivw <- function(tab) {
  w <- 1 / tab$ratio_se^2
  c(estimate = sum(w * tab$ratio) / sum(w), se = 1 / sqrt(sum(w)))
}
all_ivw <- ivw(summary_table)
summary_table$z <- (summary_table$ratio - all_ivw[["estimate"]]) / summary_table$ratio_se
kept <- abs(summary_table$z) < 3
clean_ivw <- ivw(summary_table[kept, ])
cat(sprintf("IVW with all 12 variants: %.3f (SE %.3f);  after removing |z| >= 3 (%d removed: variants %s): %.3f (SE %.3f)\n",
            all_ivw[["estimate"]], all_ivw[["se"]], sum(!kept), paste(which(!kept), collapse = ", "),
            clean_ivw[["estimate"]], clean_ivw[["se"]]))
score <- as.vector(genotypes[, kept] %*% summary_table$bx[kept])
r_gx <- stats::cor(score, x)
r_gy <- stats::cor(score, y)
steiger <- (atanh(r_gx) - atanh(abs(r_gy))) / sqrt(2 / (n - 3))
cat(sprintf("Steiger: r(G,X) = %.3f, r(G,Y) = %.3f, z = %.1f  (positive: X -> Y is the right direction)\n", r_gx, r_gy, steiger))

course$show_plot("mr_outliers", function() {
  graphics::plot(summary_table$bx, summary_table$by, pch = 19, col = plots$PALETTE[["blue"]],
                 xlim = c(0, max(summary_table$bx) * 1.1), ylim = range(0, summary_table$by),
                 xlab = "effect of variant on X (methylation)", ylab = "effect of variant on Y",
                 main = "Each variant is a point; the causal effect is the slope")
  graphics::points(summary_table$bx[!kept], summary_table$by[!kept], cex = 2.5, col = plots$PALETTE[["red"]])
  graphics::abline(0, all_ivw[["estimate"]], lty = 2, col = plots$PALETTE[["orange"]])
  graphics::abline(0, clean_ivw[["estimate"]], col = plots$PALETTE[["green"]], lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lty = c(2, 1, NA), pch = c(NA, NA, 1),
                   col = c(plots$PALETTE[["orange"]], plots$PALETTE[["green"]], plots$PALETTE[["red"]]),
                   legend = c("IVW, all variants", "IVW, outliers removed", "removed as outliers"))
}, width = 6.5, height = 4.5)

#' **What you see.** Each variant's effects on $X$ and $Y$ fall near a line
#' through the origin whose slope is the causal effect. The two pleiotropic
#' variants sit off the line; removing them brings the IVW estimate back near
#' the true 0.3. The Steiger $z$ is large and positive: the variants explain
#' far more of $X$ than of $Y$, as they should if $X$ causes $Y$.
#'
#' ## 4. Mediation: the Sobel test and the bootstrap
#'
#' Does age change methylation partly *through* CHIP? With exposure $A$
#' (age), mediator $M$ (CHIP) and outcome $Y$ (methylation), fit
#' $M = a A + \dots$ and $Y = b M + c' A + \dots$. The indirect effect is
#' $ab$ (Module 32). The **Sobel test** treats $ab$ as approximately normal
#' (eq. (56.5)):
#'
#' $$z = \frac{\hat a\hat b}{\sqrt{\hat b^2\,\text{SE}_a^2 + \hat a^2\,\text{SE}_b^2}}$$
#'
#' where $\text{SE}_a$ and $\text{SE}_b$ are the SEs of the two coefficients.
#' A product of two normal estimates is not normal except in special cases
#' (MacKinnon et al. 2004). Here it is [skewed](../../../docs/terms/skewness.md), so the Sobel test is
#' conservative in small samples (our simulation below shows the shape); the
#' bootstrap (refit both models on resampled people, take the 2.5% and 97.5%
#' points of $\hat a\hat b$) does not need normality (Preacher and Hayes
#' 2004), and resampling gave more accurate intervals in simulations
#' (MacKinnon et al. 2004). We compare them in a study of 200 people.

#+ fig_sobel
indirect_effect <- function(a_data, m_data, y_data) {
  first <- models$linear_model(cbind(intercept = 1, a = a_data), m_data)
  second <- models$linear_model(cbind(intercept = 1, b = m_data, c = a_data), y_data)
  c(a = first$coef[2], se_a = first$se[[2]], b = second$coef[2], se_b = second$se[[2]])
}
n_small <- 200
exposure <- stats::rnorm(n_small)
mediator <- 0.35 * exposure + stats::rnorm(n_small)
outcome <- 0.35 * mediator + 0.2 * exposure + stats::rnorm(n_small)
fit <- indirect_effect(exposure, mediator, outcome)
ab <- fit[["a"]] * fit[["b"]]
sobel_z <- ab / sqrt(fit[["b"]]^2 * fit[["se_a"]]^2 + fit[["a"]]^2 * fit[["se_b"]]^2)
boot <- replicate(2000, {
  rows <- sample(n_small, replace = TRUE)
  f <- indirect_effect(exposure[rows], mediator[rows], outcome[rows])
  f[["a"]] * f[["b"]]
})
cat(sprintf("indirect effect ab = %.3f;  Sobel z = %.2f, p = %.2g\n", ab, sobel_z, 2 * stats::pnorm(abs(sobel_z), lower.tail = FALSE)))
cat(sprintf("bootstrap 95%% interval for ab: %.3f to %.3f\n", stats::quantile(boot, 0.025), stats::quantile(boot, 0.975)))

course$show_plot("sobel", function() {
  graphics::hist(boot, breaks = 50, freq = FALSE, col = plots$PALETTE[["light"]], border = "white",
                 xlab = "indirect effect a x b", main = "The product ab is skewed; Sobel assumes it is normal")
  grid <- seq(min(boot), max(boot), length.out = 200)
  graphics::lines(grid, stats::dnorm(grid, ab, abs(ab / sobel_z)), col = plots$PALETTE[["red"]], lwd = 2)
  graphics::abline(v = 0)
}, width = 6.5, height = 4)

#' **What you see.** The bootstrap distribution of $ab$ is skewed to the
#' right, and the Sobel normal curve (red) does not fit it well. The bootstrap
#' interval is the one to report.
#'
#' A real answer can be "no". Uddin et al. (2022) ran a Sobel test at 4,341
#' CpGs that change with age, with CHIP as the mediator. Only 174 had
#' $p < 0.05$, fewer than chance alone would give, and none passed an [FDR](../../../docs/terms/false-discovery-rate.md) of
#' 5%. One caution no test can fix: with cross-sectional data, "age causes
#' CHIP causes methylation" and other orderings can fit the same correlations;
#' the order must come from biology or from the timing of measurements, not
#' from the model. Maxwell and Cole (2007) show that cross-sectional estimates
#' of mediation can be far from the effects that unfold over time.
#'
#' ## 5. Heritability from families
#'
#' Relatives share genes in known proportions: a parent and child, or two
#' full siblings, share half their genome on average. The **kinship matrix**
#' $\boldsymbol\Phi$ records this (kinship 0.25 for these pairs, 0.5 on the
#' diagonal), and a variance-components model splits a trait's variance into a
#' genetic and an environmental part (eq. (56.6)):
#'
#' $$\mathbf y = \mathbf X\boldsymbol\beta + \mathbf g + \mathbf e, \qquad \operatorname{Cov}(\mathbf g) = 2\boldsymbol\Phi\,\sigma_g^2, \qquad \operatorname{Cov}(\mathbf e) = \mathbf I\sigma_e^2, \qquad h^2 = \frac{\sigma_g^2}{\sigma_g^2 + \sigma_e^2}$$
#'
#' where $\mathbf g$ is the genetic value, $\mathbf e$ the environment and
#' noise, and $h^2$ the (narrow-sense) heritability. Families are independent
#' of each other, so the likelihood is a product of one multivariate normal
#' per family. We simulate 400 families (two unrelated parents, two children)
#' with $h^2 = 0.4$ and fit $\sigma_g^2$, $\sigma_e^2$ by maximum likelihood.

#+ heritability
relationship <- 2 * matrix(c(0.5, 0, 0.25, 0.25,
                             0, 0.5, 0.25, 0.25,
                             0.25, 0.25, 0.5, 0.25,
                             0.25, 0.25, 0.25, 0.5), 4, byrow = TRUE)     # 2 Phi for mother, father, child 1, child 2
true_h2 <- 0.4
genetic <- matrix(stats::rnorm(400 * 4), 400) %*% chol(true_h2 * relationship)
trait <- 10 + genetic + matrix(stats::rnorm(400 * 4, 0, sqrt(1 - true_h2)), 400)

family_negative_loglik <- function(log_variances) {        # eq. (56.6), mean profiled out
  covariance <- exp(log_variances[1]) * relationship + exp(log_variances[2]) * diag(4)
  centred <- trait - mean(trait)
  inverse <- solve(covariance)
  log_det <- as.numeric(determinant(covariance)$modulus)
  0.5 * sum(rowSums((centred %*% inverse) * centred) + log_det + 4 * log(2 * pi))
}
fit_h2 <- stats::optim(log(c(0.5, 0.5)), family_negative_loglik)
variances <- exp(fit_h2$par)
cat(sprintf("heritability by maximum likelihood: %.3f (truth %.1f);  twice the sibling correlation: %.3f\n",
            variances[1] / sum(variances), true_h2, 2 * stats::cor(trait[, 3], trait[, 4])))

#' `matrix(...) %*% chol(Sigma)` turns independent normal values into rows
#' with [covariance](../../../docs/terms/covariance.md) $\Sigma$ (the Cholesky factor of Topic 16). The
#' log-likelihood of each family is the multivariate normal log density,
#' $-\tfrac12[\mathbf r^\top\Sigma^{-1}\mathbf r + \log|\Sigma| + 4\log 2\pi]$,
#' with `determinant(...)$modulus` giving $\log|\Sigma|$. **What you see.**
#' The likelihood uses every pair in each family and recovers $h^2$ near 0.4;
#' twice the sibling correlation is a rougher estimate from one pair type.
#' Both assume that relatives share no environment beyond chance; siblings who
#' grow up together do share one, which can inflate family-based heritability.
#' How much depends on the trait: for 12 diseases in the UK Biobank simple
#' family estimates were about 47% too high (Munoz et al. 2016), while across
#' 17,804 traits in twin studies the shared environment mostly played a small
#' part (Polderman et al. 2015). [SNP](../../../docs/terms/snp.md) heritability from unrelated people ([LD](../../../docs/terms/linkage-disequilibrium.md)
#' score regression, Module 43) avoids that but captures only effects tagged
#' by common variants: for height, common SNPs explained 45% of the variance
#' (Yang et al. 2010). The two estimates answer different questions.
#'
#' ## What to take away
#'
#' 1. For one variant, the causal estimate is the Wald ratio $\beta_Y/\beta_X$,
#'    with a delta-method SE.
#' 2. Check instrument strength ($F > 10$); weak instruments give unstable
#'    ratios biased toward the confounded estimate.
#' 3. Remove outlying (pleiotropic) variants and check the direction with the
#'    Steiger test.
#' 4. Test indirect effects with a bootstrap interval rather than the Sobel
#'    test, and get the causal order from design, not from the model.
#' 5. Family heritability uses a kinship matrix in a variance-components
#'    model; shared environment can inflate it.
#'
#' ## Sources
#'
#' - Burgess S, Butterworth A, Thompson SG (2013). Mendelian randomization analysis with multiple genetic variants using summarized data. *Genetic Epidemiology* 37(7):658-665. [doi](https://doi.org/10.1002/gepi.21758)
#' - Burgess S, Davies NM, Thompson SG (2016). Bias due to participant overlap in two-sample Mendelian randomization. *Genetic Epidemiology* 40(7):597-608. [doi](https://doi.org/10.1002/gepi.21998)
#' - Burgess S, Thompson SG (2011). Avoiding bias from weak instruments in Mendelian randomization studies. *International Journal of Epidemiology* 40(3):755-764. [doi](https://doi.org/10.1093/ije/dyr036)
#' - Hemani G, Tilling K, Davey Smith G (2017). Orienting the causal relationship between imprecisely measured traits using GWAS summary data. *PLoS Genetics* 13(11):e1007081. [doi](https://doi.org/10.1371/journal.pgen.1007081)
#' - Kirmani S, et al. (2025). Epigenome-wide DNA methylation association study of CHIP provides insight into perturbed gene regulation. *Nature Communications* 16:4678. [doi](https://doi.org/10.1038/s41467-025-59333-w)
#' - Lawlor DA, et al. (2008). Mendelian randomization: using genes as instruments for making causal inferences in epidemiology. *Statistics in Medicine* 27(8):1133-1163. [doi](https://doi.org/10.1002/sim.3034)
#' - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
#' - MacKinnon DP, Lockwood CM, Williams J (2004). Confidence limits for the indirect effect: distribution of the product and resampling methods. *Multivariate Behavioral Research* 39(1):99. [doi](https://doi.org/10.1207/s15327906mbr3901_4)
#' - Maxwell SE, Cole DA (2007). Bias in cross-sectional analyses of longitudinal mediation. *Psychological Methods* 12(1):23-44. [doi](https://doi.org/10.1037/1082-989X.12.1.23)
#' - Munoz M, et al. (2016). Evaluating the contribution of genetics and familial shared environment to common disease using the UK Biobank. *Nature Genetics* 48(9):980-983. [doi](https://doi.org/10.1038/ng.3618)
#' - Polderman TJC, et al. (2015). Meta-analysis of the heritability of human traits based on fifty years of twin studies. *Nature Genetics* 47(7):702-709. [doi](https://doi.org/10.1038/ng.3285)
#' - Preacher KJ, Hayes AF (2004). SPSS and SAS procedures for estimating indirect effects in simple mediation models. *Behavior Research Methods, Instruments, and Computers* 36(4):717-731. [doi](https://doi.org/10.3758/BF03206553)
#' - Uddin MDM, et al. (2022). Clonal hematopoiesis of indeterminate potential, DNA methylation, and risk for coronary artery disease. *Nature Communications* 13:5350. [doi](https://doi.org/10.1038/s41467-022-33093-3)
#' - Yang J, et al. (2010). Common SNPs explain a large proportion of the heritability for human height. *Nature Genetics* 42(7):565-569. [doi](https://doi.org/10.1038/ng.608)
#' - Zhu Z, et al. (2018). Causal associations between risk factors and common diseases inferred from GWAS summary data. *Nature Communications* 9:224. [doi](https://doi.org/10.1038/s41467-017-02317-2)
#'
#' **Next:** [Module 44 Power and design for omics](44_power_and_design_for_omics.nb.html).
