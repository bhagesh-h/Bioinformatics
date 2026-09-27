#' ---
#' title: "Module 06 - Hypothesis tests and [p-values](../../../glossary.md#p-value)"
#' output: html_notebook
#' ---
#'

#' # Module 06: Hypothesis tests and p-values
#'
#' **Curriculum link:** `stats.md` -> Topic 6, equations (6.1)-(6.7)
#' ([Topic 6](../../../stats.md#topic-6-hypothesis-tests-and-p-values))
#' **Assumes:** `05`, `F5`.
#'
#' **Next:** [Module 07 t-tests, rank tests and permutation](07_ttests_ranks_permutation.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | p-values are [uniform](../../../glossary.md#uniform-distribution) under the null, eqs. (6.1)-(6.2) | |
#' | reading p-value [histograms](../../../glossary.md#histogram) | |
#' | false-positive risk (PPV), eqs. (6.3)-(6.4) | |
#' | Type S and Type M errors (the winner's curse), eq. (6.5) | |
#' | one- vs [two-sided](../../../glossary.md#one-sided-and-two-sided-tests), eq. (6.5a) | `alternative = "greater"` |
#' | combining p-values: Fisher and Stouffer, eqs. (6.6)-(6.7) | `pchisq`, `qnorm` |
#'
#' **Where this fits.** Estimates with [standard errors](../../../glossary.md#standard-error) (Module 05) lead
#' naturally to asking whether an effect could be zero: [test statistics](../../../glossary.md#test-statistic),
#' p-values, and errors of type I and II. Module 07 applies this to the
#' commonest comparison, two groups.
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

course_setup("06_hypothesis_tests_and_pvalues")
set.seed(6)

#' ## 1. p-values are uniform under the null
#'
#' (eqs. (6.1)-(6.2)):
#'
#' $$p = \Pr\big(T \ge t_{\text{obs}} \mid H_0 \text{ and all model assumptions}\big), \qquad p \mid H_0 \sim \mathrm{Uniform}(0,1)$$
#'
#' where $T$ is the test statistic and $t_{\text{obs}}$ its observed value. The
#' conditioning includes the **whole model** ([independence](../../../glossary.md#independence-of-observations), distribution): if any
#' assumption fails, the histogram of null p-values is no longer flat.
#'
#' **What this cell does.** Produces four sets of 5,000 p-values: (A) valid tests
#' of true nulls; (B) 20% real effects; (C) a test that ignores pairing
#' (conservative); (D) a test that ignores [clustering](../../../glossary.md#clustering) (anti-conservative). It plots
#' their histograms. **Output:** a four-panel figure.

#+ histograms
two_sample_p <- function(shift = 0, n = 10) t.test(rnorm(n, shift), rnorm(n), var.equal = TRUE)$p.value
pA <- replicate(5000, two_sample_p())
pB <- replicate(5000, two_sample_p(if (runif(1) < 0.2) 1.2 else 0))
pC <- replicate(5000, { base <- rnorm(10, 0, 2); t.test(base + rnorm(10, 0, 0.5), base + rnorm(10, 0, 0.5), var.equal = TRUE)$p.value })
pD <- replicate(5000, { x <- rep(rnorm(3), each = 20) + rnorm(60); y <- rep(rnorm(3), each = 20) + rnorm(60)
                        t.test(x, y, var.equal = TRUE)$p.value })
show_plot("four_histograms", function() {
  par(mfrow = c(1, 4))
  ps <- list(pA, pB, pC, pD); tt <- c("A: valid, all null", "B: 20% real effects", "C: pairing ignored", "D: clustering ignored")
  for (k in 1:4) { hist(ps[[k]], breaks = seq(0, 1, 0.05), col = COL["blue"], border = "white", main = tt[k], xlab = "p", ylim = c(0, 2500)); abline(h = 250, lty = 2) }
}, width = 14, height = 3.2)

#' **What you see.** A: flat. B: flat plus a spike near 0 (signal). C: too few
#' small p-values (the test is conservative, because pairing was ignored and the
#' [variance](../../../glossary.md#variance) overstated). D: too many small p-values everywhere (anti-conservative,
#' [pseudoreplication](../../../glossary.md#pseudoreplication)). The shape diagnoses the analysis.
#'
#' ## 2. False-positive risk
#'
#' $\alpha$ controls $P(\text{significant} \mid H_0)$, not the chance a significant
#' result is real. With a fraction $\pi$ of true hypotheses (eqs. (6.3)-(6.4)):
#'
#' $$\alpha = \Pr(\text{reject} \mid H_0), \quad \beta = \Pr(\text{fail to reject} \mid H_1), \qquad \mathrm{PPV} = \Pr(H_1 \mid \text{reject}) = \frac{(1-\beta)\pi}{(1-\beta)\pi + \alpha(1-\pi)}$$
#'
#' where PPV is the positive predictive value: the fraction of significant
#' results that are true.
#'
#' **What this cell does.** Plots the PPV against [power](../../../glossary.md#power) for three [priors](../../../glossary.md#prior-and-posterior) $\pi$.

#+ ppv
show_plot("ppv", function() {
  pw <- seq(0.05, 1, length.out = 100); pis <- c(0.01, 0.1, 0.5); cols <- COL[c("red", "orange", "blue")]
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "power 1 - beta", ylab = "PPV: significant results that are real",
       main = "At pi = 0.1 and power 0.5, half the 'discoveries' are false")
  for (k in 1:3) lines(pw, pw * pis[k] / (pw * pis[k] + 0.05 * (1 - pis[k])), col = cols[k], lwd = 2)
  abline(v = 0.5, lty = 3); legend("bottomright", paste("prior pi =", pis), col = cols, lwd = 2, bty = "n")
}, width = 7, height = 3.8)

#' **What you see.** With plausible priors and low power, significance is weak
#' evidence. Power (Module 09) and multiplicity (Module 08) are not bureaucracy.
#'
#' ## 3. Type S and Type M errors: the winner's curse
#'
#' (eq. (6.5)):
#'
#' $$\text{Type S} = \Pr\big(\operatorname{sign}(\hat\theta) \ne \operatorname{sign}(\theta) \mid |\hat\theta| > c\big), \qquad \text{Type M} = \frac{\mathbb{E}\big[|\hat\theta| \;\big|\; |\hat\theta| > c\big]}{|\theta|}$$
#'
#' where $\hat\theta$ is the estimate, $\theta$ the truth and $c = 1.96\,\mathrm{SE}$
#' the significance threshold.
#'
#' **What this cell does.** For true effects of 0.25 to 3 SE, simulates 50,000
#' estimates each and computes power, Type S and Type M among the significant
#' ones. **Output:** a table and a figure.

#+ typesm
tsm <- data.frame()
for (theta in c(0.25, 0.5, 1, 2, 3)) {
  est <- rnorm(50000, theta); sig <- abs(est) > 1.96
  tsm <- rbind(tsm, data.frame(true_effect = theta, power = mean(sig), type_S = mean(est[sig] < 0),
                               type_M = mean(abs(est[sig])) / theta))
}
show_table(tsm)
show_plot("type_m", function() {
  plot(tsm$power, tsm$type_M, type = "b", pch = 19, col = COL["red"], xlab = "power", ylab = "exaggeration (Type M)",
       main = "Low power: significant estimates are inflated"); abline(h = 1, lty = 2)
}, width = 6.5, height = 3.6)

#' **What you see.** At 7% power, significant estimates are about 7 times too
#' large and a quarter have the wrong sign. Published effects from small studies
#' shrink on replication for this reason alone.
#'
#' ## 4. One-sided vs two-sided
#'
#' (eq. (6.5a)):
#'
#' $$p_{\text{one-sided}} = \Pr_{H_0}(T \ge t_{\text{obs}}), \qquad p_{\text{two-sided}} = 2\min\{\Pr_{H_0}(T \ge t_{\text{obs}}),\ \Pr_{H_0}(T \le t_{\text{obs}})\}$$
#'
#' **What this cell does.** For an effect in the predicted direction and one in the
#' opposite direction, computes both p-values. **Output:** a table.

#+ sided
x <- rnorm(12, 0.8); y <- rnorm(12)
show_table(data.frame(comparison = c("x - y (predicted direction)", "y - x (opposite direction)"),
                      two_sided = c(t.test(x, y, var.equal = TRUE)$p.value, t.test(y, x, var.equal = TRUE)$p.value),
                      one_sided_greater = c(t.test(x, y, var.equal = TRUE, alternative = "greater")$p.value,
                                            t.test(y, x, var.equal = TRUE, alternative = "greater")$p.value)), digits = 4)

#' **What you see.** In the predicted direction the one-sided p is half the
#' two-sided one; in the opposite direction it is close to 1: a one-sided test
#' cannot detect the unexpected. Choose the side before seeing the data.
#'

#' **What this cell does.** Draws the null $t$ distribution (22 degrees of
#' freedom) with the observed $t$, shading the tail area that each p-value adds
#' up. **Output:** a two-panel figure.

#+ fig_one_two_sided
t_obs <- t.test(x, y, var.equal = TRUE)$statistic; tt_ <- seq(-5, 5, length.out = 400); dens <- dt(tt_, 22)
show_plot("one_two_sided", function() {
  par(mfrow = c(1, 2))
  for (two in c(FALSE, TRUE)) {
    plot(tt_, dens, type = "l", xlab = "t", ylab = "density under H0",
         main = if (two) sprintf("two-sided: p = %.4f", 2 * pt(-abs(t_obs), 22)) else sprintf("one-sided: p = %.4f", pt(t_obs, 22, lower.tail = FALSE)))
    sel <- tt_ >= abs(t_obs); polygon(c(tt_[sel], rev(tt_[sel])), c(dens[sel], rep(0, sum(sel))), col = COL["red"], border = NA)
    if (two) { sel <- tt_ <= -abs(t_obs); polygon(c(tt_[sel], rev(tt_[sel])), c(dens[sel], rep(0, sum(sel))), col = COL["red"], border = NA) }
    abline(v = t_obs, lty = 2, col = COL["blue"]) }
}, width = 10, height = 3.4)

#' **What you see.** The one-sided p-value is one red tail; the two-sided
#' p-value adds the mirror-image tail, so it is twice as large. A one-sided
#' test is only honest if the direction was fixed before seeing the data.
#'
#' ## 5. Combining independent p-values
#'
#' (eqs. (6.6)-(6.7)):
#'
#' $$X^2 = -2\sum_{k=1}^{K}\log p_k \sim \chi^2_{2K}, \qquad Z = \frac{\sum_k w_k \Phi^{-1}(1 - p_k)}{\sqrt{\sum_k w_k^2}}, \quad w_k \propto \sqrt{n_k}$$
#'
#' where $p_k$ is the one-sided p-value of study $k$, $K$ the number of studies,
#' $\Phi^{-1}$ the normal [quantile](../../../glossary.md#quantile) function and $n_k$ the study size.
#'
#' **What this cell does.** Combines five modest one-sided p-values both ways.

#+ combine
pk <- c(0.08, 0.12, 0.04, 0.20, 0.09); nk <- c(20, 30, 25, 15, 40)
X2 <- -2 * sum(log(pk)); p_fisher <- pchisq(X2, 2 * length(pk), lower.tail = FALSE)
w <- sqrt(nk); Z <- sum(w * qnorm(1 - pk)) / sqrt(sum(w^2)); p_stouffer <- pnorm(Z, lower.tail = FALSE)
cat(sprintf("Fisher:   X2 = %.2f on %d df, p = %.4f\n", X2, 2 * length(pk), p_fisher))
cat(sprintf("Stouffer: Z = %.2f, p = %.4f\n", Z, p_stouffer))

#' **What you see.** None of the five is significant alone; together they are.
#' Combined p-values test "no study has an effect"; they give no [effect size](../../../glossary.md#effect-size), and
#' a [meta-analysis](../../../glossary.md#meta-analysis) (Module 38) is usually the better tool.
#'

#' **What this cell does.** Plots each study's p-value and the two combined
#' p-values on a $-\log_{10}$ scale, with the 0.05 line. **Output:** a figure.

#+ fig_combine_p
show_plot("combine_p", function() {
  vals <- c(pk, p_fisher, p_stouffer)
  barplot(-log10(vals), names.arg = c(paste("study", 1:5), "Fisher", "Stouffer"), col = c(rep(COL["grey"], 5), COL[c("blue", "purple")]),
          ylab = "-log10 p", main = "Weak evidence from five studies adds up", cex.names = 0.8)
  abline(h = -log10(0.05), lty = 2, col = COL["red"])
}, width = 7, height = 3.4)

#' **What you see.** Only one study is below 0.05 on its own, but together they
#' are clearly significant. The combined tests say something is non-null
#' somewhere; they do not give an effect size.
#'
#' # Problems
#'
#' ## Problem 1: The false-positive risk by simulation
#'
#' **Your task.** Simulate 50,000 hypotheses, 10% true with effect 1 SE (power
#' about 17% at $\alpha = 0.05$ two-sided). Among significant ones, what fraction
#' are null? Compare with eq. (6.4).
#'
#' **What you should see.** About 0.73 null: most discoveries are false.

#+ problem1
exercise({
  true <- runif(50000) < .___
  est <- rnorm(50000, ifelse(true, 1, 0))
  sig <- abs(est) > .___
  power <- mean(sig[true])
  formula <- 1 - power * 0.1 / (power * 0.1 + 0.05 * 0.9)
  cat(sprintf("power %.3f;  null share among significant: simulated %.3f, eq. (6.4) %.3f\n", power, mean(!true[sig]), formula))
})
## SOLUTION (uncomment to check)
# true <- runif(50000) < 0.1
# est <- rnorm(50000, ifelse(true, 1, 0))
# sig <- abs(est) > 1.96
# power <- mean(sig[true])
# formula <- 1 - power * 0.1 / (power * 0.1 + 0.05 * 0.9)
# cat(sprintf("power %.3f;  null share among significant: simulated %.3f, eq. (6.4) %.3f\n", power, mean(!true[sig]), formula))

#' **Explanation.** The simulation and eq. (6.4) agree: with low power and a low
#' prior, $p < 0.05$ mostly flags noise.
#'
#' ## Problem 2: Diagnose a histogram
#'
#' Histogram D above came from ignoring clustering. **Your task.** Compute the
#' fraction of `pD` below 0.05 and the fraction above 0.5 (a valid null would give
#' 0.05 and 0.5).
#'
#' **What you should see.** Far more than 5% below 0.05 and less than 50% above 0.5.

#+ problem2
exercise({
  cat(sprintf("P(p < 0.05) = %.3f;  P(p > 0.5) = %.3f\n", mean(pD < .___), mean(pD > .___)))
})
## SOLUTION (uncomment to check)
# cat(sprintf("P(p < 0.05) = %.3f;  P(p > 0.5) = %.3f\n", mean(pD < 0.05), mean(pD > 0.5)))

#' **Explanation.** The whole histogram is tilted toward 0: a broken null, not
#' discovery. The fix is to test donors, not cells (Module 01).
#'
#' ## What to take away
#'
#' 1. Valid null p-values are uniform; the histogram diagnoses the analysis.
#' 2. $\alpha$ is not the false-positive risk; that depends on prior and power.
#' 3. Significant estimates from underpowered studies are exaggerated (Type M)
#'    and sometimes of the wrong sign (Type S).
#' 4. Sidedness is a design decision.
#' 5. Combined p-values test a global null only.
#'
#' **Next:** [Module 07](07_ttests_ranks_permutation.nb.html).
