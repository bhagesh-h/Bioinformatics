#' ---
#' title: "Module 14 - Mixed, multilevel, and repeated-measures models"
#' output: html_notebook
#' ---
#'

#' # Module 14: Mixed, multilevel, and repeated-measures models
#'
#' **Curriculum link:** `stats.md` -> Topic 14, equations (14.1)-(14.8)
#' ([Topic 14](../../../stats.md#topic-14-mixed-multilevel-and-repeated-measures-models))
#' **Assumes:** `01`, `11`, `13`.
#'
#' **Next:** [Module 15 Missing data and censoring](15_missing_data_and_censoring.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the [mixed model](../../../glossary.md#mixed-model) and its [covariance](../../../glossary.md#covariance), eqs. (14.1)-(14.3) | `lme4::lmer(y ~ x + (1 | donor))` |
#' | three analyses of clustered data: wrong, crude, correct | |
#' | partial pooling ([shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes)) of cluster effects, eqs. (14.5)-(14.6) | |
#' | random slopes for repeated measures | `(time | subject)` |
#' | GEE and the sandwich, eq. (14.8) | `sandwich` by hand |
#'
#' **Where this fits.** Modules 11-13 assumed [independent observations](../../../glossary.md#independence-of-observations);
#' repeated measures, donors with many cells and batches break that. Mixed
#' models add [random effects](../../../glossary.md#fixed-and-random-effects), the formal fix for the [pseudoreplication](../../../glossary.md#pseudoreplication) of
#' Module 01. Module 15 deals with values that are missing or [censored](../../../glossary.md#censoring).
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
suppressPackageStartupMessages(library(lme4))

course_setup("14_mixed_models")
set.seed(14)

#' ## 1. The model
#'
#' (eqs. (14.1)-(14.3)):
#'
#' $$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \mathbf{Z}\mathbf{b} + \boldsymbol\varepsilon, \quad \mathbf{b}\sim\mathcal{N}(\mathbf{0},\mathbf{G}), \quad \operatorname{Var}(\mathbf{y}) = \mathbf{Z}\mathbf{G}\mathbf{Z}^\top + \mathbf{R}, \qquad \rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}$$
#'
#' where $\mathbf X\boldsymbol\beta$ are the fixed effects (the population
#' question), $\mathbf b$ the random effects (one per donor, [variance](../../../glossary.md#variance)
#' $\sigma_b^2$), $\mathbf Z$ says which donor each row belongs to, $\mathbf R =
#' \sigma_e^2\mathbf I$ the residual covariance and $\rho$ the [ICC](../../../glossary.md#intraclass-correlation). Rows from the
#' same donor share $b$, so they are correlated.
#'
#' **What this cell does.** Simulates 6 donors per condition x 30 cells, a true
#' condition effect of 0.5 and donor SD 0.6, then analyses it three ways: all
#' cells as independent (wrong), donor means (crude but valid), and a random
#' intercept model. **Output:** a table and a figure.

#+ mixed
n_d <- 12; m <- 30
donor <- rep(1:n_d, each = m); cond <- as.integer(donor > 6)
b <- rnorm(n_d, 0, 0.6)
d <- data.frame(donor = factor(donor), cond = cond, y = 0.5 * cond + b[donor] + rnorm(n_d * m))
naive <- lm(y ~ cond, d)
means <- aggregate(cbind(y, cond) ~ donor, d, mean)
crude <- lm(y ~ cond, means)
mixed <- lmer(y ~ cond + (1 | donor), d)
se_mixed <- sqrt(vcov(mixed)["cond", "cond"])
show_table(data.frame(analysis = c("cells as independent (wrong)", "donor means (t-test)", "random intercept"),
                      estimate = c(coef(naive)["cond"], coef(crude)["cond"], fixef(mixed)["cond"]),
                      SE = c(summary(naive)$coef["cond", 2], summary(crude)$coef["cond", 2], se_mixed),
                      p = c(summary(naive)$coef["cond", 4], summary(crude)$coef["cond", 4], 2 * pt(abs(fixef(mixed)["cond"] / se_mixed), 10, lower.tail = FALSE))), digits = 4)
vc <- as.data.frame(VarCorr(mixed)); sb2 <- vc$vcov[1]; se2 <- vc$vcov[2]
cat(sprintf("variance components: donor %.3f, residual %.3f, ICC %.3f\n", sb2, se2, sb2 / (sb2 + se2)))
show_plot("clustered_data", function() {
  stripchart(y ~ donor, d, vertical = TRUE, method = "jitter", pch = 16, cex = 0.4,
             col = adjustcolor(ifelse(1:n_d > 6, COL["red"], COL["blue"]), 0.4), xlab = "donor (blue = control, red = treated)",
             ylab = "cell value", main = "12 donors, 360 cells: the donors carry the information")
  mm <- tapply(d$y, d$donor, mean); segments(1:n_d - 0.3, mm, 1:n_d + 0.3, mm, lwd = 3)
})

#' **What you see.** All three estimate about 0.5, but the naive SE is far too
#' small (360 "independent" cells). The donor-means [t-test](../../../glossary.md#t-test) and the mixed model
#' agree on a realistic SE. (The R [p-value](../../../glossary.md#p-value) uses 10 [degrees of freedom](../../../glossary.md#degrees-of-freedom), the number
#' of donors minus 2; `lmerTest` or Kenward-Roger would give the same.)
#'
#' ## 2. Partial pooling
#'
#' The predicted donor effect is shrunk toward 0 (eqs. (14.5)-(14.6)):
#'
#' $$\hat{b}_j = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2/n_j}\;\big(\bar{y}_j - \mathbf{x}_j^\top\hat{\boldsymbol\beta}\big)$$
#'
#' where $n_j$ is the number of observations of donor $j$, and the fraction in
#' front (between 0 and 1) says how much of the raw deviation is kept.
#'
#' **What this cell does.** Gives donors very different numbers of cells (2 to
#' 80), fits the random-intercept model, and plots the raw donor deviations
#' against the shrunken ones. **Output:** a figure.

#+ pooling
nj <- c(2, 3, 5, 8, 12, 20, 40, 80, 2, 4, 30, 60)
don2 <- rep(1:12, nj); b2 <- rnorm(12, 0, 0.5)
d2 <- data.frame(donor = factor(don2), y = b2[don2] + rnorm(length(don2), 0, 1.5))
m2 <- lmer(y ~ 1 + (1 | donor), d2)
raw <- tapply(d2$y, d2$donor, mean) - fixef(m2)[1]; blup <- ranef(m2)$donor[, 1]
show_plot("partial_pooling", function() {
  plot(nj, raw, pch = 19, col = COL["red"], log = "x", ylim = range(c(raw, blup)), xlab = "cells from this donor",
       ylab = "donor deviation", main = "Donors with few cells are pulled hardest toward the mean")
  arrows(nj, raw, nj, blup, length = 0.06, col = "grey50"); points(nj, blup, pch = 19, col = COL["blue"]); abline(h = 0)
  legend("topright", c("raw donor mean - overall", "shrunken (BLUP)"), col = COL[c("red", "blue")], pch = 19, bty = "n")
})

#' **What you see.** Donors with 2 or 3 cells are shrunk strongly (their means are
#' mostly noise); donors with 60-80 cells keep their raw value. This is empirical
#' Bayes (Module 33) and the mechanism by which limma borrows strength across
#' genes.
#'
#' ## 3. Random slopes for repeated measures
#'
#' Each subject may have its own trajectory over time (Topic 28, eqs.
#' (28.1)-(28.2)): $y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i}) t_{ij} + \varepsilon_{ij}$,
#' where $b_{0i}$ and $b_{1i}$ are subject $i$'s deviations in intercept and slope.
#'
#' **What this cell does.** 20 subjects x 6 visits with random slopes; compares the
#' SE of the average slope from a random-intercept-only model and from a
#' random-slope model. **Output:** a table and a spaghetti plot.

#+ slopes
S <- 20; T <- 6
subj <- rep(1:S, each = T); time <- rep(0:(T - 1), S)
b0 <- rnorm(S); b1 <- rnorm(S, 0, 0.4)
dl <- data.frame(subj = factor(subj), time = time, y = 5 + b0[subj] + (0.3 + b1[subj]) * time + rnorm(S * T, 0, 0.5))
ri <- lmer(y ~ time + (1 | subj), dl); rs <- lmer(y ~ time + (time | subj), dl)
show_table(data.frame(model = c("random intercept", "random intercept + slope"),
                      slope = c(fixef(ri)["time"], fixef(rs)["time"]),
                      SE = c(sqrt(vcov(ri)["time", "time"]), sqrt(vcov(rs)["time", "time"]))), digits = 4)
show_plot("random_slopes", function() {
  plot(NA, xlim = c(0, T - 1), ylim = range(dl$y), xlab = "visit", ylab = "y", main = "Each subject has its own slope")
  for (s in 1:S) { q <- dl[dl$subj == s, ]; lines(q$time, q$y, col = adjustcolor("grey40", 0.6)) }
  abline(fixef(rs), col = COL["red"], lwd = 3)
})

#' **What you see.** Ignoring the random slopes makes the SE of the average slope
#' too small (the subjects' slopes genuinely vary). Include random slopes for
#' any effect that varies across subjects and is tested.
#'
#' ## 4. GEE and the sandwich estimator
#'
#' GEE models only the mean and uses the sandwich for SEs (eq. (14.8)):
#'
#' $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = \mathbf{A}^{-1}\Big(\sum_{j=1}^{J}\mathbf{D}_j^\top\mathbf{V}_j^{-1}\mathbf{e}_j\mathbf{e}_j^\top\mathbf{V}_j^{-1}\mathbf{D}_j\Big)\mathbf{A}^{-1}$$
#'
#' where $J$ is the number of clusters, $\mathbf e_j$ their [residuals](../../../glossary.md#residual), $\mathbf V_j$
#' the working covariance and $\mathbf D_j$ the derivatives of the mean. It is
#' robust to a wrong working covariance but needs **many clusters**.
#'
#' **What this cell does.** Estimates the false positive rate of GEE (exchangeable
#' working [correlation](../../../glossary.md#correlation)) with 6 and with 40 clusters under the null.

#+ gee
gee_fpr <- function(n_clusters, reps = 300) {
  mean(replicate(reps, {
    cl <- rep(1:n_clusters, each = 10); x <- cl %% 2
    y <- rnorm(n_clusters)[cl] + rnorm(length(cl))
    fit <- lm(y ~ x); X <- model.matrix(fit); e <- resid(fit)
    meat <- Reduce(`+`, lapply(split(seq_along(cl), cl), function(i) crossprod(X[i, , drop = FALSE], e[i]) %*% t(crossprod(X[i, , drop = FALSE], e[i]))))
    bread <- solve(crossprod(X)); V <- bread %*% meat %*% bread          # cluster sandwich, independence working model
    2 * pnorm(abs(coef(fit)[2] / sqrt(V[2, 2])), lower.tail = FALSE) < 0.05
  }))
}
show_table(data.frame(clusters = c(6, 40), sandwich_false_positive_rate = c(gee_fpr(6), gee_fpr(40))))

#' **What you see.** With 6 clusters the sandwich-based test rejects far more than
#' 5%; with 40 it is close. With few donors prefer a mixed model (or donor means).
#'

#' **What this cell does.** Draws the false positive rate of the cluster-robust
#' (sandwich) test with 6 and with 40 clusters. **Output:** a figure.

#+ fig_gee_clusters
gee_rates <- c(gee_fpr(6, 150), gee_fpr(40, 150))
show_plot("gee_clusters", function() {
  barplot(c("6 clusters" = gee_rates[1], "40 clusters" = gee_rates[2]), col = COL[c("red", "blue")], ylab = "false positive rate",
          main = "Sandwich SEs need many clusters (150 runs each)", ylim = c(0, max(gee_rates, 0.06) * 1.3)); abline(h = 0.05, lty = 2)
}, width = 5.5, height = 3.4)

#' **What you see.** With 6 clusters the robust [standard error](../../../glossary.md#standard-error) is itself too
#' uncertain and the test rejects well above 5%; with 40 clusters it is close
#' to 5%. (A fresh, smaller simulation than the table above, so the numbers
#' differ slightly.)
#'
#' # Problems
#'
#' ## Problem 1: The ICC from variance components
#'
#' **Your task.** From the section 1 fit, compute the ICC and the [design effect](../../../glossary.md#design-effect)
#' $1 + (m - 1)\rho$ with $m = 30$ cells per donor.
#'
#' **What you should see.** An ICC around 0.25 and a design effect around 8: the
#' naive SE was too small by about $\sqrt 8 \approx 2.9$.

#+ problem1
exercise({
  icc <- sb2 / (sb2 + .___)
  de <- 1 + (m - 1) * .___
  cat(sprintf("ICC %.3f; design effect %.1f; naive SE too small by %.2f; observed ratio %.2f\n", icc, de, sqrt(de),
              se_mixed / summary(naive)$coef["cond", 2]))
})
## SOLUTION (uncomment to check)
# icc <- sb2 / (sb2 + se2)
# de <- 1 + (m - 1) * icc
# cat(sprintf("ICC %.3f; design effect %.1f; naive SE too small by %.2f; observed ratio %.2f\n", icc, de, sqrt(de),
#             se_mixed / summary(naive)$coef["cond", 2]))

#' **Explanation.** The mixed model's SE and the design effect tell the same story
#' as Module 01.
#'
#' ## Problem 2: Shrinkage factor by hand
#'
#' **Your task.** With $\sigma_b^2 = 0.25$ and $\sigma_e^2 = 2.25$, compute the
#' shrinkage factor $\sigma_b^2/(\sigma_b^2 + \sigma_e^2/n_j)$ for $n_j$ = 2, 10, 80.
#'
#' **What you should see.** About 0.18, 0.53 and 0.90.

#+ problem2
exercise({
  for (nj_ in c(2, 10, 80)) cat(sprintf("n_j = %d: factor %.2f\n", nj_, 0.25 / (0.25 + 2.25 / .___)))
})
## SOLUTION (uncomment to check)
# for (nj_ in c(2, 10, 80)) cat(sprintf("n_j = %d: factor %.2f\n", nj_, 0.25 / (0.25 + 2.25 / nj_)))

#' **Explanation.** The factor is the reliability of a donor's mean: little data,
#' little trust.
#'
#' ## What to take away
#'
#' 1. Mixed models give valid SEs for clustered data; naive cell-level SEs do not.
#' 2. Donor means ([pseudobulk](../../../glossary.md#pseudobulk)) are a simple, valid alternative for balanced designs.
#' 3. Random effects are shrunk toward the mean in proportion to their noise.
#' 4. Add random slopes for effects that vary across subjects.
#' 5. GEE/sandwich needs many clusters.
#'
#' **Next:** [Module 15](15_missing_data_and_censoring.nb.html).
