#' ---
#' title: "Module 15 - Missing data, censoring, and detection limits"
#' output: html_notebook
#' ---
#'

#' # Module 15: Missing data, censoring, and detection limits
#'
#' **Curriculum link:** Topic 15, equations (15.1)-(15.9)
#' ([Topic 15](../../../docs/topics/topic-15-missing-data-censoring-and-measurement-limits.md))
#' **Assumes:** `11`, `13`.
#' **Reading order:** step 27 of 72, about 45 minutes.
#'
#' **Next:** [Module 16 Matrix algebra](16_matrix_algebra.nb.html).
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | MCAR, MAR, MNAR and what complete-case analysis does under each, eqs. (15.1)-(15.3) | missing values (`NA`, `complete.cases`) |
#' | multiple imputation and Rubin's rules, eqs. (15.4)-(15.7) | a loop over imputed datasets |
#' | detection limits: [censoring](../../../docs/terms/censoring.md), not missingness, eq. (15.8) | maximising a [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) |
#' | inverse-probability weighting, eq. (15.9) | weighted means |
#'
#' **Where this fits.** The models so far assume complete data. Real data have
#' missing values and censored ones (below a detection limit, or still alive at
#' the end of follow-up). This module shows when that biases results and how to
#' handle it, preparing for survival analysis (28a) and proteomics (25).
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

course_setup("15_missing_data_and_censoring")
set.seed(15)

#' ## 1. The three mechanisms
#'
#' With data $\mathbf Y = (\mathbf Y_{\text{obs}}, \mathbf Y_{\text{mis}})$ and
#' missingness indicators $\mathbf M$ (eqs. (15.1)-(15.3)):
#'
#' $$\textbf{MCAR: } \Pr(\mathbf{M}\mid\mathbf{Y}) = \Pr(\mathbf{M}), \qquad \textbf{MAR: } \Pr(\mathbf{M}\mid\mathbf{Y}) = \Pr(\mathbf{M}\mid\mathbf{Y}_{\text{obs}}), \qquad \textbf{MNAR: } \Pr(\mathbf{M}\mid\mathbf{Y}) \text{ depends on } \mathbf{Y}_{\text{mis}}$$
#'
#' where $\mathbf Y_{\text{obs}}$ are observed and $\mathbf Y_{\text{mis}}$ missing
#' values. In words: missing by coin flip; missing because of something we see;
#' missing because of the missing value itself.
#'
#' **What this cell does.** 5,000 patients with age and a biomarker $y$ that rises
#' with age. It deletes 40% of $y$ by each mechanism and estimates the mean of $y$
#' and its slope on age from the complete cases. **Output:** a table and a figure.

#+ mechanisms
N <- 5000
age <- rnorm(N, 50, 10); y <- 10 + 0.1 * age + rnorm(N)
miss <- list(MCAR = runif(N) < 0.4, `MAR (older skip)` = runif(N) < plogis((age - 52.5) / 3),
             `MNAR (low y undetected)` = y < quantile(y, 0.4))
res <- data.frame(mechanism = "full data", mean_y = mean(y), slope_on_age = coef(lm(y ~ age))[2])
for (nm in names(miss)) { m <- miss[[nm]]; res <- rbind(res, data.frame(mechanism = nm, mean_y = mean(y[!m]), slope_on_age = coef(lm(y[!m] ~ age[!m]))[2])) }
show_table(res)
show_plot("mechanisms", function() {
  par(mfrow = c(1, 3))
  for (nm in names(miss)) { m <- miss[[nm]]
    plot(age[m], y[m], pch = 16, cex = 0.3, col = adjustcolor("grey50", 0.3), xlab = "age", ylab = "biomarker", main = nm)
    points(age[!m], y[!m], pch = 16, cex = 0.3, col = adjustcolor(COL["blue"], 0.4)) }
}, width = 13, height = 3.6)

#' **What you see.** MCAR: nothing [biased](../../../docs/terms/bias.md). MAR: the mean of $y$ is biased (older
#' people are missing) but the slope on age is fine, because the analysis
#' conditions on age. MNAR: both are biased, and the observed data alone cannot
#' tell you by how much.
#'

#' ## 2. Multiple imputation and Rubin's rules
#'
#' Create $M$ completed datasets, analyse each, combine (eqs. (15.4)-(15.7)):
#'
#' $$\bar{Q} = \frac{1}{M}\sum_{m} \hat{Q}_m, \quad \bar{U} = \frac{1}{M}\sum_m U_m, \quad B = \frac{1}{M-1}\sum_m (\hat{Q}_m - \bar{Q})^2, \quad T = \bar{U} + \Big(1 + \frac{1}{M}\Big)B$$
#'
#' where $\hat Q_m$ is the estimate and $U_m$ its squared SE in dataset $m$, $B$
#' the between-imputation [variance](../../../docs/terms/variance.md) and $T$ the total variance (SE $= \sqrt T$).
#'
#' **What this cell does.** Under the MAR scenario, imputes $y$ from a regression
#' on age with *parameter and [residual](../../../docs/terms/residual.md)* uncertainty (proper imputation), $M = 20$
#' times, estimates the mean of $y$ each time, and pools. Compares with
#' complete-case and with single imputation. **Output:** a table.

#+ mi
m_ <- miss[["MAR (older skip)"]]
impute_once <- function() {
  obs <- which(!m_); boot <- sample(obs, replace = TRUE)
  f <- lm(y[boot] ~ age[boot]); s <- sigma(f)
  yy <- y; yy[m_] <- coef(f)[1] + coef(f)[2] * age[m_] + rnorm(sum(m_), 0, s); yy
}
Q <- U <- numeric(20)
for (k in 1:20) { yy <- impute_once(); Q[k] <- mean(yy); U[k] <- var(yy) / N }
Qbar <- mean(Q); Ubar <- mean(U); B <- var(Q); T <- Ubar + (1 + 1 / 20) * B
f <- lm(y[!m_] ~ age[!m_]); single <- y; single[m_] <- coef(f)[1] + coef(f)[2] * age[m_]
show_table(data.frame(method = c("truth (full data)", "complete cases", "single imputation", "multiple imputation (M = 20)"),
                      mean_of_y = c(mean(y), mean(y[!m_]), mean(single), Qbar),
                      SE = c(sd(y) / sqrt(N), sd(y[!m_]) / sqrt(sum(!m_)), sd(single) / sqrt(N), sqrt(T))), digits = 4)
cat(sprintf("fraction of missing information: %.2f\n", (1 + 1 / 20) * B / T))

#' **What you see.** Complete cases are biased under MAR. Single imputation fixes
#' the bias but its SE is too small (it treats guesses as data). Multiple
#' imputation fixes the bias *and* widens the SE honestly through $B$.
#'

#' **What this cell does.** Plots the mean of $y$ from each of the 20
#' imputations (dots), their average, the complete-case mean and the truth.
#' **Output:** a figure.

#+ fig_imputations
show_plot("imputations", function() {
  plot(Q, runif(20, -0.1, 0.1), pch = 19, col = COL["blue"], ylim = c(-0.5, 0.5), yaxt = "n", ylab = "",
       xlim = range(c(Q, mean(y[!m_]), mean(y))), xlab = "estimated mean of y", main = "The spread of the imputations is the extra uncertainty (B)")
  abline(v = mean(Q), col = COL["blue"], lwd = 2); abline(v = mean(y[!m_]), col = COL["red"], lty = 2); abline(v = mean(y))
  legend("topleft", c("20 imputed data sets", "multiple imputation", "complete cases", "truth (full data)"), col = c(COL[c("blue", "blue", "red")], "black"),
         pch = c(19, NA, NA, NA), lty = c(NA, 1, 2, 1), bty = "n", cex = 0.7)
}, width = 7, height = 3.2)

#' **What you see.** The complete-case mean is biased because older people
#' skipped the measurement. The imputations centre near the truth, and their
#' spread is the between-imputation variance $B$ that Rubin's rules add to the
#' [standard error](../../../docs/terms/standard-error.md).
#'

#' ### Example 1: Rubin's total variance
#'
#' **Goal.** From `Ubar` and `B` of section 2, recompute $T$ and the pooled
#' [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) $\nu = (M-1)\big(1 + \bar U/((1 + 1/M)B)\big)^2$ (eq. (15.7)).

#+ example_1
M <- 20
T2 <- Ubar + (1 + 1 / M) * B
nu <- (M - 1) * (1 + Ubar / ((1 + 1 / M) * B))^2
cat(sprintf("T = %.3e (SE %.4f);  nu = %.0f\n", T2, sqrt(T2), nu))

#' **What you see.** The same total variance and SE as section 2, and the pooled degrees of freedom $\nu$ (large when the imputations agree).
#'
#' **Why.** A large $\nu$ means the imputations agree (little missing
#' information); a small $\nu$ means the missing values matter.
#'

#' ## 3. Detection limits are censoring, not missingness
#'
#' A value below the limit of detection $L$ is *known to be below $L$*. The
#' correct likelihood uses that (eq. (15.8)):
#'
#' $$L(\mu,\sigma) = \prod_{i:\,y_i > L}\frac{1}{\sigma}\phi\!\left(\frac{y_i-\mu}{\sigma}\right) \prod_{i:\,y_i \le L}\Phi\!\left(\frac{L-\mu}{\sigma}\right)$$
#'
#' where $\phi$ and $\Phi$ are the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) density and CDF: a detected
#' value contributes its density, an undetected one the probability of being
#' below $L$.
#'
#' **What this cell does.** Log concentrations from $\mathcal N(5, 2^2)$ with 35%
#' below $L$; estimates $\mu$ and $\sigma$ by (a) dropping undetected values,
#' (b) substituting $L/2$ on the original scale ($L - \log 2$ on the log scale),
#' (c) the censored likelihood. **Output:** a table and a figure.

#+ lod
yc <- rnorm(400, 5, 2); L <- quantile(yc, 0.35); det <- yc > L
negll <- function(par) -(sum(dnorm(yc[det], par[1], exp(par[2]), log = TRUE)) + sum(!det) * pnorm(L, par[1], exp(par[2]), log.p = TRUE))
fit <- optim(c(4, 0), negll); mu_c <- fit$par[1]; sd_c <- exp(fit$par[2])
sub <- ifelse(det, yc, L - log(2))
show_table(data.frame(method = c("drop undetected", "substitute L/2", "censored likelihood (15.8)", "truth"),
                      mu = c(mean(yc[det]), mean(sub), mu_c, 5), sigma = c(sd(yc[det]), sd(sub), sd_c, 2)), digits = 3)
show_plot("censored_likelihood", function() {
  hist(yc[det], breaks = 30, freq = FALSE, col = adjustcolor(COL["blue"], 0.7), border = NA, xlim = c(-2, 12),
       xlab = "log concentration", main = "The fit uses how many values fell below L, not what they were")
  curve(dnorm(x, mu_c, sd_c), add = TRUE, col = COL["red"], lwd = 2); abline(v = L, lty = 2)
})

#' **What you see.** Dropping the undetected values gives a mean that is too
#' high and an SD that is too small. Substituting $L/2$ gives a mean that is a
#' little too high and an SD that is clearly too small. The censored likelihood
#' comes closest to the true 5 and 2.
#'
#' Substitution is not always this bad, and that is the trap: whether it works
#' depends on the true spread, which you do not know in advance.
#'
#' **What this cell does.** Repeats the study 100 times for a true SD of 0.5, 1
#' and 2, always with 35% of values below $L$. Divides the estimated SD by the
#' true one. **Output:** a figure and a table.

#+ lod_repeats
# estimated SD / true SD for L/2 substitution and for the censored likelihood
sd_ratios <- function(true_sd) {
  v <- rnorm(400, 5, true_sd); lim <- quantile(v, 0.35); seen <- v > lim
  half <- ifelse(seen, v, lim - log(2))
  nll <- function(par) -(sum(dnorm(v[seen], par[1], exp(par[2]), log = TRUE)) + sum(!seen) * pnorm(lim, par[1], exp(par[2]), log.p = TRUE))
  c(sd(half), exp(optim(c(4, 0), nll)$par[2])) / true_sd
}
sd_grid <- c(0.5, 1, 2)
lod <- data.frame(t(sapply(sd_grid, function(s) rowMeans(replicate(100, sd_ratios(s))))), row.names = paste("true SD", sd_grid))
names(lod) <- c("substitute_half_L", "censored_likelihood")
show_plot("substitution_error", function() {
  matplot(1:3, lod, type = "o", pch = 19, lty = 1, col = COL[c("red", "blue")], xaxt = "n", xlab = "", ylab = "estimated SD / true SD",
          main = "Substitution is right only by luck")
  axis(1, at = 1:3, labels = row.names(lod)); abline(h = 1, lty = 2)
  legend("topright", c("substitute L/2", "censored likelihood"), col = COL[c("red", "blue")], pch = 19, lty = 1, bty = "n", cex = 0.8)
}, width = 6, height = 3.6)
show_table(lod)

#' **What you see.** The censored likelihood is right for every spread (ratio
#' 1). Substituting $L/2$ gives an SD about 24% too large when the true SD is
#' 0.5, about right when it is 1, and about 18% too small when it is 2. At SD 1
#' the errors happen to cancel. Lubin et al. (2004) reached the same advice by
#' simulation: half the detection limit can be biased unless only 5-10% of the
#' values are below it.
#'

#' ### Example 2: How much does substitution distort the SD?
#'
#' **Goal.** Recompute the substitution estimate with $L$ itself instead of
#' $L/2$, and compare the SD with the truth (2).

#+ example_2
sub_L <- ifelse(det, yc, L)
cat(sprintf("SD with L/2: %.3f;  SD with L: %.3f;  truth 2\n", sd(sub), sd(sub_L)))

#' **What you see.** Substituting $L$ shrinks the SD even more (all
#' undetected values collapse onto one point).
#'
#' **Why.** Here one substituted value stands in for values that are really
#' spread out. Use the censored likelihood (or a model built
#' for it, Topic 25).
#'

#' ## 4. Inverse-probability weighting
#'
#' Weight each observed unit by the inverse of its chance of being observed
#' (eq. (15.9)):
#'
#' $$\hat\theta_{\mathrm{IPW}} = \frac{\sum_i \mathbb{1}\{M_i=0\}\,h(Y_i)/\hat\pi_i}{\sum_i \mathbb{1}\{M_i=0\}/\hat\pi_i}$$
#'
#' where $\hat\pi_i$ is the estimated probability that unit $i$ is observed given
#' its [covariates](../../../docs/terms/covariate.md) and $h(Y) = Y$ for a mean.
#'
#' **What this cell does.** Under the MAR scenario, fits a logistic model for
#' "observed" on age and computes the weighted mean of $y$.

#+ ipw
obs <- as.integer(!m_)
pi_hat <- fitted(glm(obs ~ age, family = binomial))
w <- obs / pi_hat
cat(sprintf("complete-case mean %.3f;  IPW mean %.3f;  truth %.3f\n", mean(y[!m_]), sum(w * y) / sum(w), mean(y)))

#' **What you see.** Weighting the under-represented (older) observed patients up
#' removes most of the bias. Very small $\hat\pi_i$ make a few weights very
#' large; Seaman and White (2013) review how to check and limit them.
#'

#' **What this cell does.** Plots $y$ against age, with observed people drawn
#' in proportion to their weight $1/\hat\pi$ and missing people as open
#' circles. **Output:** a figure.

#+ fig_ipw
show_plot("ipw", function() {
  plot(age[m_], y[m_], col = COL["grey"], cex = 0.6, xlim = range(age), ylim = range(y), xlab = "age", ylab = "y",
       main = "Observed older people stand in for the missing ones")
  points(age[!m_], y[!m_], pch = 19, cex = 0.3 * sqrt(w[!m_]) * 2, col = adjustcolor(COL["blue"], 0.5))
  legend("topleft", c("observed (size = weight)", "missing (unknown in practice)"), col = COL[c("blue", "grey")], pch = c(19, 1), bty = "n", cex = 0.8)
}, width = 6.5, height = 4)

#' **What you see.** Missingness rises with age, so the observed older people
#' get large weights (big dots) and represent the older people who are missing;
#' the weighted mean then recovers the population mean.
#'

#' ## What to take away
#'
#' 1. Name the mechanism: MCAR, MAR or MNAR; MAR vs MNAR cannot be tested.
#' 2. Complete-case analysis is biased unless MCAR (or MAR on conditioned
#'    covariates).
#' 3. Multiple imputation with Rubin's rules gives honest SEs; single imputation
#'    does not.
#' 4. Values below a detection limit are censored: use the censored likelihood.
#' 5. IPW re-weights observed units by their chance of being observed.
#'
#' ## Sources
#'
#' - Lubin JH, et al. (2004). Epidemiologic evaluation of measurement data in the presence of detection limits. *Environmental Health Perspectives* 112(17):1691-1696. [doi](https://doi.org/10.1289/ehp.7199)
#' - Seaman SR, White IR (2013). Review of inverse probability weighting for dealing with missing data. *Statistical Methods in Medical Research* 22(3):278-295. [doi](https://doi.org/10.1177/0962280210395740)
#'
#' **Next:** [Module 16](16_matrix_algebra.nb.html).
