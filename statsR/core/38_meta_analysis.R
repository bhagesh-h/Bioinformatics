#' ---
#' title: "Module 38 - [Meta-analysis](../../../glossary.md#meta-analysis) and evidence synthesis"
#' output: html_notebook
#' ---
#'

#' # Module 38: Meta-analysis and evidence synthesis
#'
#' **Curriculum link:** `stats.md` -> Topic 38, equations (38.1)-(38.7)
#' ([Topic 38](../../../stats.md#topic-38-meta-analysis-and-evidence-synthesis))
#' **Assumes:** `05`, `14`.
#'
#' **Next:** [Module 39 Conformal prediction](39_conformal_prediction.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | inverse-variance (fixed-effect) pooling, eq. (38.1) | weighted means |
#' | heterogeneity: $Q$, $I^2$, $\tau^2$, eq. (38.2)-(38.4) | writing a small function that returns several results |
#' | [random effects](../../../glossary.md#fixed-and-random-effects) and the [prediction interval](../../../glossary.md#prediction-interval), eq. (38.5)-(38.6) | drawing a forest plot |
#' | publication [bias](../../../glossary.md#bias): funnel plots and Egger's test | regression on precision |
#' | combining [p-values](../../../glossary.md#p-value) (Fisher), eq. (38.7) | the [chi-square distribution](../../../glossary.md#chi-square-distribution) |
#'
#' The story: several studies (or datasets) estimate the same effect. Pooling
#' them is more than averaging: precise studies should count more, and when the
#' studies disagree the question itself changes.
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

course_setup("38_meta_analysis")
set.seed(38)

#' ## 1. The meta-analysis toolkit in one function
#'
#' **Fixed effect** (eq. (38.1)): every study estimates the same $\theta$;
#'
#' $$w_i = 1/\sigma_i^2,\qquad \hat\theta_{\text{FE}} = \frac{\sum w_i\hat\theta_i}{\sum w_i},\qquad \operatorname{Var}(\hat\theta_{\text{FE}}) = \frac{1}{\sum w_i}$$
#'
#' where $\hat\theta_i$ is study $i$'s estimate, $\sigma_i$ its [standard error](../../../glossary.md#standard-error) and
#' $w_i$ its weight. **Heterogeneity** (eq. (38.2)-(38.4)):
#' $Q = \sum w_i(\hat\theta_i - \hat\theta_{\text{FE}})^2$, which is
#' $\chi^2_{k-1}$ if all studies share one $\theta$ ($k$ = number of studies);
#' $I^2 = \max\{0, (Q-(k-1))/Q\}$, the share of variation beyond chance; and the
#' DerSimonian-Laird between-study [variance](../../../glossary.md#variance)
#' $\hat\tau^2 = \max\{0, (Q-(k-1))/(\sum w_i - \sum w_i^2/\sum w_i)\}$.
#' **Random effects** (eq. (38.5)) re-weight with $w_i^* = 1/(\sigma_i^2 + \hat\tau^2)$,
#' and the **prediction interval** for a new study (eq. (38.6)) is
#' $\hat\theta_{\text{RE}} \pm t_{k-2}\sqrt{\hat\tau^2 + \operatorname{Var}(\hat\theta_{\text{RE}})}$.
#'
#' **What this cell does.** Implements all of the above in `meta(est, se)` and a
#' `forest` plotting function. **Inputs:** vectors of estimates and standard
#' errors. **Output:** a dictionary / list of results (no figure yet).

#+ metafun
meta <- function(est, se) {
  k <- length(est); w <- 1 / se^2
  fe <- sum(w * est) / sum(w); se_fe <- sqrt(1 / sum(w))                               # (38.1)
  Q <- sum(w * (est - fe)^2)                                                           # (38.2)
  I2 <- if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0                                    # (38.3)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))                         # (38.4)
  ws <- 1 / (se^2 + tau2)
  re <- sum(ws * est) / sum(ws); se_re <- sqrt(1 / sum(ws))                            # (38.5)
  half <- qt(0.975, k - 2) * sqrt(tau2 + se_re^2)                                      # (38.6)
  list(fe = fe, se_fe = se_fe, Q = Q, p_Q = pchisq(Q, k - 1, lower.tail = FALSE), I2 = I2, tau2 = tau2,
       re = re, se_re = se_re, pi_lo = re - half, pi_hi = re + half, w = w, ws = ws)
}
forest <- function(est, se, m, title) {
  k <- length(est); y <- k:1 + 3
  par(mar = c(4.5, 9, 3, 1))
  plot(NA, xlim = range(c(est - 2 * se, est + 2 * se, m$pi_lo, m$pi_hi, 0)), ylim = c(-0.5, k + 3.5), yaxt = "n",
       xlab = "effect (log fold change) with 95% CI", ylab = "", main = title)
  segments(est - 1.96 * se, y, est + 1.96 * se, y)
  points(est, y, pch = 15, cex = 0.8 + 2.5 * m$w / max(m$w), col = COL["blue"])
  sm_ <- list(c(m$fe, m$se_fe, 2), c(m$re, m$se_re, 1)); cols <- COL[c("orange", "red")]
  for (i in 1:2) { c0 <- sm_[[i]][1]; s0 <- sm_[[i]][2]; yy <- sm_[[i]][3]
    polygon(c(c0 - 1.96 * s0, c0, c0 + 1.96 * s0, c0), c(yy, yy + 0.3, yy, yy - 0.3), col = cols[i], border = NA) }
  segments(m$pi_lo, 0, m$pi_hi, 0, lwd = 4, col = COL["red"]); abline(v = 0, col = COL["grey"])
  axis(2, at = c(y, 2, 1, 0), labels = c(paste("study", 1:k), "fixed effect", "random effects", "prediction interval"), las = 1, cex.axis = 0.8)
}

#' ## 2. Consistent studies
#'
#' **What this cell does.** Simulates 8 studies of the same effect
#' ($\theta = 0.4$, no heterogeneity) with sample sizes from 20 to 200 per arm
#' (standard error $\sqrt{2/n}$); pools them and draws the forest plot.
#' **Output:** a forest plot and a table.

#+ homog
k <- 8; n_arm <- sample(20:200, k, replace = TRUE); se1 <- sqrt(2 / n_arm)
est1 <- rnorm(k, 0.4, se1)
m1 <- meta(est1, se1)
show_plot("forest_homogeneous", function() forest(est1, se1, m1, sprintf("Homogeneous: Q = %.1f (p = %.2f), I2 = %.0f%%", m1$Q, m1$p_Q, 100 * m1$I2)),
          width = 7, height = 4.6)
show_table(data.frame(n_per_arm = n_arm, estimate = est1, SE = se1, weight_share = m1$w / sum(m1$w)))

#' **What you see.** Larger studies have narrower intervals and bigger boxes
#' (more weight). $Q$ is close to its [expected value](../../../glossary.md#expected-value) $k - 1 = 7$, so $I^2$ is
#' near 0, fixed and random effects coincide, and the pooled interval is much
#' narrower than any single study's.
#'
#' ## 3. When the studies disagree
#'
#' **What this cell does.** Same design, but each study's true effect is drawn
#' from $\mathcal N(0.4, 0.3^2)$ (different populations, protocols or
#' platforms). **Output:** a forest plot.

#+ heterog
theta_i <- rnorm(k, 0.4, 0.3); est2 <- rnorm(k, theta_i, se1)
m2 <- meta(est2, se1)
show_plot("forest_heterogeneous", function() { m2w <- m2; m2w$w <- m2$ws
  forest(est2, se1, m2w, sprintf("Heterogeneous: I2 = %.0f%%, tau = %.2f", 100 * m2$I2, sqrt(m2$tau2))) }, width = 7, height = 4.6)
show_table(as.data.frame(m2[c("fe", "se_fe", "re", "se_re", "Q", "I2", "tau2", "pi_lo", "pi_hi")]))

#' **What you see.** Intervals no longer overlap well; $I^2$ is large. The
#' random-effects diamond is wider (it estimates the *mean* of a distribution of
#' effects), box sizes are more equal (random-effects weights), and the
#' prediction interval (red bar) is much wider still: it is where a new study's
#' true effect is expected to fall, possibly on the other side of 0.
#'
#' **What this cell does.** Shows how $Q$ behaves: 2,000 meta-analyses of 8
#' homogeneous studies, against the $\chi^2_7$ density, and 2,000 heterogeneous
#' ones. **Output:** a figure.

#+ qdist
Qh <- replicate(2000, meta(rnorm(k, 0.4, se1), se1)$Q)
Qt <- replicate(2000, meta(rnorm(k, rnorm(k, 0.4, 0.3), se1), se1)$Q)
show_plot("q_distribution", function() {
  b <- seq(0, max(60, Qt, Qh) + 1, by = 1)
  hist(Qh, b, freq = FALSE, col = adjustcolor(COL["blue"], 0.6), border = NA, xlim = c(0, 60), ylim = c(0, 0.12),
       xlab = "Cochran's Q", ylab = "density", main = sprintf("Power of Q with 8 studies: %.0f%%", 100 * mean(Qt > qchisq(0.95, k - 1))))
  hist(Qt, b, freq = FALSE, col = adjustcolor(COL["red"], 0.6), border = NA, add = TRUE)
  curve(dchisq(x, k - 1), add = TRUE, lwd = 2); abline(v = qchisq(0.95, k - 1), lty = 2, col = COL["grey"])
  legend("topright", c("homogeneous studies", "heterogeneous (tau = 0.3)", "chi-square, 7 df", "5% critical value"),
         fill = c(adjustcolor(COL[c("blue", "red")], 0.6), NA, NA), border = NA, lty = c(NA, NA, 1, 2),
         col = c(NA, NA, "black", COL["grey"]), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** Under homogeneity $Q$ follows the $\chi^2_7$ curve. With
#' real heterogeneity $Q$ shifts right, but with only 8 studies the test still
#' misses it a fair fraction of the time: a non-significant $Q$ is not evidence
#' of homogeneity. Report $\tau^2$, $I^2$ and the prediction interval instead.
#'
#' ## 4. Publication bias, and why random effects make it worse
#'
#' If small studies are published only when they find a large effect, the
#' literature is biased and the bias sits in the small studies. A **funnel
#' plot** (estimate against standard error) should be symmetric; **Egger's
#' test** regresses $\hat\theta_i/\sigma_i$ on $1/\sigma_i$ and tests whether the
#' intercept is 0.
#'
#' **What this cell does.** Simulates 80 studies of a small true effect (0.1);
#' significant ones are always published, others only with probability 0.2.
#' Draws the funnel plot of the published studies with both pooled estimates and
#' runs Egger's test. **Output:** a figure.

#+ funnel
n_all <- sample(10:399, 80, replace = TRUE); se_all <- sqrt(2 / n_all); est_all <- rnorm(80, 0.1, se_all)
pub <- (est_all / se_all > 1.96) | (runif(80) < 0.2)
ep <- est_all[pub]; sp <- se_all[pub]; m4 <- meta(ep, sp)
eg <- summary(lm(I(ep / sp) ~ I(1 / sp)))$coefficients
p_egger <- eg[1, 4]
show_plot("funnel", function() {
  plot(est_all, se_all, type = "n", ylim = rev(range(se_all)), xlab = "estimate", ylab = "standard error (small studies at the bottom)",
       main = sprintf("Funnel plot: Egger intercept p = %.3f", p_egger))
  points(est_all[!pub], se_all[!pub], col = COL["grey"]); points(ep, sp, pch = 19, col = COL["blue"])
  s_grid <- seq(0.001, max(se_all), length.out = 50)
  lines(0.1 - 1.96 * s_grid, s_grid, lty = 3); lines(0.1 + 1.96 * s_grid, s_grid, lty = 3)
  abline(v = 0.1); abline(v = m4$fe, lty = 2, col = COL["orange"]); abline(v = m4$re, lty = 2, col = COL["red"])
  legend("bottomright", c("unpublished", "published", "true effect 0.1", sprintf("fixed effect %.2f", m4$fe), sprintf("random effects %.2f", m4$re)),
         pch = c(1, 19, NA, NA, NA), lty = c(NA, NA, 1, 2, 2), col = c(COL["grey"], COL["blue"], "black", COL["orange"], COL["red"]), bty = "n", cex = 0.7)
}, width = 6.5, height = 4.4)

#' **What you see.** The published small studies (bottom) sit to the right: the
#' funnel is lopsided and Egger's intercept is significant. Both pooled
#' estimates exceed the truth, and the random-effects one more so, because it
#' gives the small biased studies more weight.
#'
#' ## 5. Combining p-values is a different question
#'
#' Fisher's method (eq. (38.7)) combines $k$ independent p-values:
#'
#' $$-2\sum_i \ln p_i \sim \chi^2_{2k}$$
#'
#' under the global null that **no** study has an effect, where $p_i$ is study
#' $i$'s p-value. It gives no [effect size](../../../glossary.md#effect-size), no direction and no interval.
#'
#' **What this cell does.** Five studies: one very strong, four null; and five
#' studies with moderate effects in opposite directions. Compares Fisher's
#' combined p with the fixed-effect meta-analysis. **Output:** a table.

#+ fisher
fisher <- function(p) pchisq(-2 * sum(log(p)), 2 * length(p), lower.tail = FALSE)
cases <- list("one strong study + four nulls" = c(0.8, 0.02, -0.05, 0.03, 0.0),
              "effects in opposite directions" = c(0.45, -0.45, 0.4, -0.4, 0.45))
tab <- do.call(rbind, lapply(names(cases), function(nm) {
  e <- cases[[nm]]; s <- rep(0.15, 5); mm <- meta(e, s)
  data.frame(scenario = nm, fisher_p = fisher(2 * pnorm(-abs(e / s))), FE_estimate = mm$fe,
             FE_p = 2 * pnorm(-abs(mm$fe / mm$se_fe)), I2 = mm$I2)
}))
show_table(tab)

#' **What you see.** Fisher's method is highly significant in both scenarios:
#' one strong study carries it, and it cannot tell that the effects in the
#' second scenario point in opposite directions. The meta-analysis shows the
#' direction and size, and $I^2$ flags the conflict. Use Fisher only when the
#' question really is "did anything happen anywhere".
#'

#' **What this cell does.** Draws the five study estimates with 95% intervals
#' for each scenario. **Output:** a two-panel figure.

#+ fig_fisher_scenarios
show_plot("fisher_scenarios", function() {
  par(mfrow = c(1, 2), mar = c(4.5, 5, 3, 1))
  for (nm in names(cases)) { e <- cases[[nm]]
    plot(e, 5:1, pch = 19, col = COL["blue"], xlim = c(-1, 1.2), yaxt = "n", ylab = "", xlab = "estimate (95% CI)", main = nm, cex.main = 0.85)
    arrows(e - 1.96 * 0.15, 5:1, e + 1.96 * 0.15, 5:1, angle = 90, code = 3, length = 0.04, col = COL["blue"])
    axis(2, 5:1, paste("study", 1:5), las = 1, cex.axis = 0.8); abline(v = 0) }
}, width = 10, height = 3.4)

#' **What you see.** Left: one study far from 0 and four at 0. Right: studies
#' that disagree in sign. Fisher's method calls both significant; only the
#' picture (and the meta-analysis with $I^2$) shows how different they are.
#'
#' # Problems
#'
#' ## Problem 1: Pool three studies by hand
#'
#' **Your task.** Estimates 0.2, 0.5, 0.3 with standard errors 0.1, 0.2, 0.1.
#' Compute the fixed-effect estimate and its SE (eq. (38.1)).
#'
#' **What you should see.** 0.278 with SE 0.067.

#+ problem1
exercise({
  e1 <- c(0.2, 0.5, 0.3); s1 <- c(0.1, 0.2, 0.1)
  w1 <- 1 / s1^.___
  fe1 <- sum(w1 * e1) / sum(w1)
  cat(sprintf("FE = %.3f, SE = %.3f\n", fe1, sqrt(1 / sum(w1))))
  check(fe1, meta(e1, s1)$fe, what = "FE estimate")
})
## SOLUTION (uncomment to check)
# e1 <- c(0.2, 0.5, 0.3); s1 <- c(0.1, 0.2, 0.1)
# w1 <- 1 / s1^2
# fe1 <- sum(w1 * e1) / sum(w1)
# cat(sprintf("FE = %.3f, SE = %.3f\n", fe1, sqrt(1 / sum(w1))))
# check(fe1, meta(e1, s1)$fe, what = "FE estimate")

#' **Explanation.** The imprecise study (SE 0.2) gets a quarter of the weight of
#' each precise one, so the pooled value sits near 0.25-0.3.
#'
#' ## Problem 2: I-squared from Q
#'
#' **Your task.** A meta-analysis of $k = 8$ studies has $Q = 20$. Compute $I^2$
#' (eq. (38.3)).
#'
#' **What you should see.** $I^2 = 0.65$.

#+ problem2
exercise({
  Q2 <- 20; k2 <- 8
  I2 <- max(0, (Q2 - (k2 - .___)) / Q2)
  cat(sprintf("I2 = %.2f\n", I2))
})
## SOLUTION (uncomment to check)
# Q2 <- 20; k2 <- 8
# I2 <- max(0, (Q2 - (k2 - 1)) / Q2)
# cat(sprintf("I2 = %.2f\n", I2))

#' **Explanation.** $Q$ would average $k - 1 = 7$ without heterogeneity; the
#' excess 13 out of 20 is attributed to real differences between studies.
#'
#' ## Problem 3: Fisher's combined p-value
#'
#' **Your task.** Combine $p = 0.04, 0.10, 0.20$ with eq. (38.7).
#'
#' **What you should see.** Statistic 14.26 on 6 df, combined $p = 0.027$.

#+ problem3
exercise({
  p3 <- c(0.04, 0.10, 0.20)
  X2 <- -2 * sum(log(.___))
  cat(sprintf("statistic %.2f on %d df;  combined p = %.3f\n", X2, 2 * length(p3), pchisq(X2, 2 * length(p3), lower.tail = FALSE)))
})
## SOLUTION (uncomment to check)
# p3 <- c(0.04, 0.10, 0.20)
# X2 <- -2 * sum(log(p3))
# cat(sprintf("statistic %.2f on %d df;  combined p = %.3f\n", X2, 2 * length(p3), pchisq(X2, 2 * length(p3), lower.tail = FALSE)))

#' **Explanation.** Three individually weak results combine into evidence that
#' *something* is non-null, but not what or how large.
#'
#' ## What to take away
#'
#' 1. Pool with inverse-variance weights; precise studies count more.
#' 2. Report $\tau^2$, $I^2$ and a prediction interval, not just the pooled point.
#' 3. Random effects change the question to "the mean of a distribution of
#'    effects" and up-weight small studies.
#' 4. Check funnel asymmetry before trusting any pooled estimate.
#' 5. Combining p-values answers only "did anything happen anywhere".
#'
#' **Next:** [Module 39](39_conformal_prediction.nb.html).
