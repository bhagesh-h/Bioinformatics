#' ---
#' title: "Module 06 - Hypothesis tests and p-values"
#' output: html_notebook
#' ---
#'

#' # Module 06: Hypothesis tests and p-values
#'
#' **Curriculum link:** `stats.md` -> Topic 6, equations (6.1)-(6.8)
#' ([Topic 6](../../../stats.md#topic-6-hypothesis-tests-and-p-values))
#' **Assumes:** `05`, `F5`.
#'
#' **Next:** [Module 07 t-tests, rank tests and permutation](07_ttests_ranks_permutation.nb.html).
#'
#' ## Where we are
#'
#' Module 05 showed that a [confidence interval](../../../glossary.md#confidence-interval) and a test are two views of
#' the same thing, and spent its time on the interval. This module looks at
#' the test. A [p-value](../../../glossary.md#p-value) answers one narrow
#' question, under a whole set of assumptions, and almost every misuse comes
#' from forgetting one of them. We check five things in turn: what a p-value
#' looks like when the assumptions hold and when they fail; how often a
#' "significant" result is real; how much significant estimates exaggerate;
#' what one-sided means; and how to pool weak evidence from several studies.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | p-values are [uniform](../../../glossary.md#uniform-distribution) under the null, eqs. (6.1)-(6.2); reading p-value [histograms](../../../glossary.md#histogram) | four broken and working analyses from library simulators |
#' | false-positive risk (PPV), eqs. (6.3)-(6.4) | reusing the F2 screening-test formula |
#' | Type S and Type M errors (the winner's curse), eq. (6.5) | a library function for both |
#' | one- vs [two-sided](../../../glossary.md#one-sided-and-two-sided-tests), eq. (6.5a) | `alternative = "greater"` |
#' | combining p-values: Fisher and Stouffer, eqs. (6.6)-(6.7); p as surprise (S-values) | `stats::pchisq`, `stats::qnorm` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
probability <- course$library("probability")
simulate <- course$library("simulate")
testing <- course$library("testing")

course$setup("06_hypothesis_tests_and_pvalues")
set.seed(6)

#' ## 1. p-values are uniform under the null, if every assumption holds
#'
#' A p-value is a probability computed under a model (eqs. (6.1)-(6.2)):
#'
#' $$p = \Pr\big(T \ge t_{\text{obs}} \mid H_0 \text{ and all model assumptions}\big), \qquad p \mid H_0 \sim \mathrm{Uniform}(0,1)$$
#'
#' where $T$ is the [test statistic](../../../glossary.md#test-statistic) and
#' $t_{\text{obs}}$ its observed value. The condition includes the **whole
#' model**: [independence](../../../glossary.md#independence-of-observations),
#' the distribution, the right unit. If any of it fails, null p-values are no
#' longer flat, and the histogram shows it (F3 Section 6).
#'
#' We make four sets of 5,000 p-values with library simulators we already
#' have:
#'
#' - A: valid [t-tests](../../../glossary.md#t-test), no effects (`simulate$two_group_pvalues`, F3);
#' - B: the same with real effects in 20% of tests;
#' - C: paired data (F4's `simulate$paired_measurements`) analysed as two
#'   independent groups;
#' - D: 3 donors x 20 cells per group analysed cell by cell
#'   (`simulate$clustered_sample` and `testing$naive_ttest`, Module 01).

#+ fig_four_histograms
p_valid <- simulate$two_group_pvalues(0, 10, 5000)
p_with_effects <- c(simulate$two_group_pvalues(0, 10, 4000), simulate$two_group_pvalues(1.2, 10, 1000))

p_pairing_ignored <- replicate(5000, {
  pair <- simulate$paired_measurements(10, sigma = 2, correlation = 0.94)
  stats::t.test(pair$before, pair$after, var.equal = TRUE)$p.value
})

p_clustering_ignored <- replicate(5000, {
  data <- simulate$clustered_sample(6, 20, 1, 1)
  testing$naive_ttest(data$values, ifelse(data$unit <= 3, "A", "B"))
})

course$show_plot("four_histograms", function() {
  graphics::par(mfrow = c(1, 4))
  sets <- list("A: valid, all null" = p_valid, "B: 20% real effects" = p_with_effects,
               "C: pairing ignored" = p_pairing_ignored, "D: clustering ignored" = p_clustering_ignored)
  for (name in names(sets)) plots$pvalue_histogram(sets[[name]], main = name, ylim = c(0, 1300))
}, width = 14, height = 3.2)

#' `replicate(5000, { ... })` runs the block in braces 5,000 times and keeps
#' the value of its last line each time.
#'
#' **What you see.** A: flat. B: flat plus a spike near 0 (signal). C: too few
#' small p-values; ignoring the pairing overstates the
#' [variance](../../../glossary.md#variance), so the test is conservative and
#' loses [power](../../../glossary.md#power). D: too many small p-values everywhere; the test is
#' anti-conservative ([pseudoreplication](../../../glossary.md#pseudoreplication)).
#' The shape of the histogram diagnoses the analysis.
#'

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("6.1", "6.2")

#' ## 2. False-positive risk
#'
#' Even a perfectly valid test answers only one question. $\alpha$ controls
#' $P(\text{significant} \mid H_0)$, not the chance that a significant result
#' is real. That second chance depends on how many of the hypotheses you test
#' are true, $\pi$, and on the power (eqs. (6.3)-(6.4)):
#'
#' $$\alpha = \Pr(\text{reject} \mid H_0), \quad \beta = \Pr(\text{fail to reject} \mid H_1), \qquad \mathrm{PPV} = \Pr(H_1 \mid \text{reject}) = \frac{(1-\beta)\pi}{(1-\beta)\pi + \alpha(1-\pi)}$$
#'
#' where PPV, the positive predictive value, is the fraction of significant
#' results that are true. This is the F2 screening test again: "has the
#' disease" is "the hypothesis is true" (prevalence $\pi$), "tests positive"
#' is "p < 0.05", the sensitivity is the power $1 - \beta$ and the [specificity](../../../glossary.md#sensitivity-and-specificity)
#' is $1 - \alpha$. So the library function from F2 draws the curves.

#+ fig_ppv
course$show_plot("ppv", function() {
  power_grid <- seq(0.05, 1, length.out = 100)
  priors <- c(0.01, 0.1, 0.5)
  colours <- plots$PALETTE[c("red", "orange", "blue")]
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "power 1 - beta",
                 ylab = "PPV: significant results that are real",
                 main = "At pi = 0.1 and power 0.5, half the 'discoveries' are false (alpha = 0.05)")
  for (i in 1:3) {
    ppv <- probability$positive_predictive_value(prevalence = priors[i], sensitivity = power_grid,
                                                 specificity = 1 - 0.05)
    graphics::lines(power_grid, ppv, col = colours[i], lwd = 2)
  }
  graphics::abline(v = 0.5, lty = 3, col = plots$PALETTE[["grey"]])
  graphics::legend("bottomright", bty = "n", lwd = 2, col = colours, legend = paste("prior pi =", priors))
}, width = 7, height = 3.8)

#' **What you see.** With plausible [priors](../../../glossary.md#prior-and-posterior) and low power, significance is weak
#' evidence. Power (Module 09) and multiplicity (Module 08) are not
#' bureaucracy.
#'

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("6.3", "6.4")

#' ## 3. Type S and Type M errors: the winner's curse
#'
#' Low power does a second kind of damage. Among the results that do reach
#' significance, the estimates are [biased](../../../glossary.md#bias). Two error rates describe it (eq.
#' (6.5)):
#'
#' $$\text{Type S} = \Pr\big(\operatorname{sign}(\hat\theta) \ne \operatorname{sign}(\theta) \mid |\hat\theta| > c\big), \qquad \text{Type M} = \frac{\mathbb{E}\big[|\hat\theta| \;\big|\; |\hat\theta| > c\big]}{|\theta|}$$
#'
#' where $\hat\theta$ is the estimate, $\theta$ the truth and
#' $c = 1.96\,\mathrm{SE}$ the significance threshold. Type S is the chance a
#' significant estimate has the wrong sign; Type M is how many times too large
#' significant estimates are on average.
#'
#' The library function simulates many estimates around a true effect (in SE
#' units) and keeps the significant ones.

#+ type_sm_function
# Saved in the course library as biostat/testing.R
# Power, Type S and Type M errors (eq. (6.5)) for a normal estimate with the
# given true effect and SE, tested two-sided at level alpha.
sign_and_magnitude_errors <- function(true_effect, se = 1, alpha = 0.05, n_simulations = 50000) {
  estimates <- stats::rnorm(n_simulations, true_effect, se)
  significant <- abs(estimates) > stats::qnorm(1 - alpha / 2) * se
  c(true_effect = true_effect,
    power = mean(significant),
    type_S = mean(sign(estimates[significant]) != sign(true_effect)),
    type_M = mean(abs(estimates[significant])) / abs(true_effect))
}

#+ fig_type_m
errors <- as.data.frame(t(sapply(c(0.25, 0.5, 1, 2, 3), sign_and_magnitude_errors)))
course$show_table(errors)

course$show_plot("type_m", function() {
  graphics::plot(errors$power, errors$type_M, type = "b", pch = 19, col = plots$PALETTE[["red"]],
                 xlab = "power", ylab = "exaggeration (Type M)",
                 main = "Low power: significant estimates are inflated")
  graphics::abline(h = 1, lty = 2)
}, width = 6.5, height = 3.8)

#' **What you see.** With a true effect of 0.25 SE the power is about 6%, and
#' the significant estimates are about 9 times too large, with a quarter of
#' them pointing the wrong way. Published effects from small studies shrink on
#' replication for this reason alone.
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("6.5")

#' ## 4. One-sided vs two-sided
#'
#' The p-values so far were two-sided: "extreme" meant far from 0 in either
#' direction. A one-sided test counts only one direction (eq. (6.5a)):
#'
#' $$p_{\text{one-sided}} = \Pr_{H_0}(T \ge t_{\text{obs}}), \qquad p_{\text{two-sided}} = 2\min\{\Pr_{H_0}(T \ge t_{\text{obs}}),\ \Pr_{H_0}(T \le t_{\text{obs}})\}$$
#'
#' We test one dataset both ways, in the predicted direction and in the
#' opposite one. `alternative = "greater"` asks for the one-sided test.

#+ sidedness
x <- stats::rnorm(12, 0.8)
y <- stats::rnorm(12, 0)
two_sided <- function(a, b) stats::t.test(a, b, var.equal = TRUE)$p.value
one_sided <- function(a, b) stats::t.test(a, b, var.equal = TRUE, alternative = "greater")$p.value
course$show_table(data.frame(
  comparison = c("x - y (predicted direction)", "y - x (opposite direction)"),
  two_sided_p = c(two_sided(x, y), two_sided(y, x)),
  one_sided_p_greater = c(one_sided(x, y), one_sided(y, x))), digits = 4)

#' In the picture, each p-value is a tail area of the null [t distribution](../../../glossary.md#t-distribution) (22
#' [degrees of freedom](../../../glossary.md#degrees-of-freedom)). `stats::pt(t, df, lower.tail = FALSE)` is the area to
#' the right of $t$.

#+ fig_one_two_sided
t_observed <- unname(stats::t.test(x, y, var.equal = TRUE)$statistic)
course$show_plot("one_two_sided", function() {
  graphics::par(mfrow = c(1, 2))
  t_grid <- seq(-5, 5, length.out = 400)
  density <- stats::dt(t_grid, 22)
  for (is_two_sided in c(FALSE, TRUE)) {
    p <- if (is_two_sided) 2 * stats::pt(abs(t_observed), 22, lower.tail = FALSE) else
      stats::pt(t_observed, 22, lower.tail = FALSE)
    graphics::plot(t_grid, density, type = "l", xlab = "t", ylab = "density under H0",
                   main = sprintf("%s-sided: p = %.4f", if (is_two_sided) "two" else "one", p))
    right <- t_grid >= abs(t_observed)
    graphics::polygon(c(t_grid[right], rev(t_grid[right])), c(density[right], rep(0, sum(right))),
                      col = plots$PALETTE[["red"]], border = NA)
    if (is_two_sided) {
      left <- t_grid <= -abs(t_observed)
      graphics::polygon(c(t_grid[left], rev(t_grid[left])), c(density[left], rep(0, sum(left))),
                        col = plots$PALETTE[["red"]], border = NA)
    }
    graphics::abline(v = t_observed, lty = 2, col = plots$PALETTE[["blue"]])
  }
}, width = 10, height = 3.4)

#' **What you see.** In the predicted direction the one-sided p is half the
#' two-sided one (one red tail instead of two); in the opposite direction it
#' is close to 1, so a one-sided test cannot detect the unexpected. Choose the
#' side before seeing the data.
#'

#+ watch_4
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("6.5a")

#' ## 5. Combining independent p-values, and p as surprise
#'
#' The last question: several small studies each give weak evidence. Is there
#' something there overall? Two classic recipes combine independent one-sided
#' p-values (eqs. (6.6)-(6.7)):
#'
#' $$X^2 = -2\sum_{k=1}^{K}\log p_k \sim \chi^2_{2K}, \qquad Z = \frac{\sum_k w_k \Phi^{-1}(1 - p_k)}{\sqrt{\sum_k w_k^2}}, \quad w_k \propto \sqrt{n_k}$$
#'
#' where $p_k$ is the one-sided p-value of study $k$, $K$ the number of
#' studies, $\chi^2_{2K}$ the [chi-squared distribution](../../../glossary.md#chi-square-distribution) with $2K$ degrees of
#' freedom, $\Phi^{-1}$ the normal [quantile](../../../glossary.md#quantile)
#' function and $n_k$ the study size. Fisher's method adds up $-\log p$;
#' Stouffer's turns each p back into a [z-score](../../../glossary.md#standard-normal-and-z-score) and adds those, weighted by
#' study size. Both go into the library; Topic 30 combines omics layers with
#' them.

#+ combination_functions
# Saved in the course library as biostat/testing.R
# Fisher's method (eq. (6.6)): returns c(statistic, p).
fisher_combination <- function(pvalues) {
  statistic <- -2 * sum(log(pvalues))
  c(statistic = statistic, p = stats::pchisq(statistic, 2 * length(pvalues), lower.tail = FALSE))
}

# Stouffer's weighted z method (eq. (6.7)): returns c(z, p).
stouffer_combination <- function(pvalues, weights = rep(1, length(pvalues))) {
  z <- sum(weights * stats::qnorm(1 - pvalues)) / sqrt(sum(weights^2))
  c(z = z, p = stats::pnorm(z, lower.tail = FALSE))
}

#' Five studies with modest one-sided p-values. To compare p-values of very
#' different sizes we plot $-\log_{10} p$, the scale of the Manhattan plots of
#' Topic 24: 1.3 is p = 0.05, 2 is p = 0.01, 3 is p = 0.001. A related
#' reading is the **S-value** (Greenland 2019), $s = -\log_2 p$ (eq. (6.8)): the number
#' of heads in a row from a fair coin that would be as surprising as the
#' result. $p = 0.05$ is about 4.3 coin flips, which helps keep a single
#' p-value in proportion.

#+ fig_combine
study_p <- c(0.08, 0.12, 0.04, 0.20, 0.09)
study_n <- c(20, 30, 25, 15, 40)
fisher <- fisher_combination(study_p)
stouffer <- stouffer_combination(study_p, weights = sqrt(study_n))
cat(sprintf("Fisher:   X2 = %.2f on %d df, p = %.4f\n", fisher[["statistic"]], 2 * length(study_p), fisher[["p"]]))
cat(sprintf("Stouffer: Z = %.2f, p = %.4f\n", stouffer[["z"]], stouffer[["p"]]))
all_p <- c(study_p, fisher[["p"]], stouffer[["p"]])
cat("S-values (bits of surprise):", round(-log2(all_p), 1), "\n")

course$show_plot("combine_p", function() {
  graphics::barplot(-log10(all_p), names.arg = c(paste("study", 1:5), "Fisher", "Stouffer"),
                    col = c(rep(plots$PALETTE[["light"]], 5), plots$PALETTE[["blue"]], plots$PALETTE[["purple"]]),
                    ylab = "-log10 p", main = "Weak evidence from five studies adds up", cex.names = 0.8)
  graphics::abline(h = -log10(0.05), lty = 2, col = plots$PALETTE[["red"]])
}, width = 7, height = 3.4)

#' **What you see.** Only one study is below 0.05 on its own, but together
#' they are clearly significant. Combined p-values test "no study has an
#' effect"; they give no [effect size](../../../glossary.md#effect-size), and
#' a [meta-analysis](../../../glossary.md#meta-analysis) (Module 38) is
#' usually the better tool.
#'
#' [Module 07](07_ttests_ranks_permutation.nb.html) applies all of this to the
#' commonest comparison in biology, two groups, and compares the tests you can
#' choose from.
#'
#' # Problems
#'

#+ watch_5
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("6.6", "6.7", "6.8")

#' ## Problem 1: The false-positive risk by simulation
#'
#' **Your task.** Simulate 50,000 hypotheses, 10% true with effect 1 SE (power
#' about 17% at $\alpha = 0.05$ two-sided). Among the significant ones, what
#' fraction are null? Compare with eq. (6.4) through
#' `probability$positive_predictive_value`.
#'
#' **What you should see.** About 0.73 null: most discoveries are false.

#+ problem1
exercise({
  is_true <- stats::runif(50000) < .___
  estimates <- stats::rnorm(50000, ifelse(is_true, 1, 0), 1)
  significant <- abs(estimates) > .___
  power <- mean(significant[is_true])
  formula <- 1 - probability$positive_predictive_value(0.1, power, 0.95)
  cat(sprintf("power %.3f;  null share among significant: simulated %.3f, eq. (6.4) %.3f\n",
              power, mean(!is_true[significant]), formula))
})
## SOLUTION (uncomment to check)
# is_true <- stats::runif(50000) < 0.1
# estimates <- stats::rnorm(50000, ifelse(is_true, 1, 0), 1)
# significant <- abs(estimates) > 1.96
# power <- mean(significant[is_true])
# formula <- 1 - probability$positive_predictive_value(0.1, power, 0.95)
# cat(sprintf("power %.3f;  null share among significant: simulated %.3f, eq. (6.4) %.3f\n",
#             power, mean(!is_true[significant]), formula))

#' **Explanation.** The simulation and eq. (6.4) agree: with low power and a
#' low prior, $p < 0.05$ mostly flags noise.
#'
#' ## Problem 2: Diagnose a histogram
#'
#' Histogram D came from ignoring [clustering](../../../glossary.md#clustering). **Your task.** Compute the
#' fraction of `p_clustering_ignored` below 0.05 and the fraction above 0.5 (a
#' valid null would give 0.05 and 0.5).
#'
#' **What you should see.** Far more than 5% below 0.05 and less than 50%
#' above 0.5.

#+ problem2
exercise({
  cat(sprintf("P(p < 0.05) = %.3f;  P(p > 0.5) = %.3f\n",
              mean(p_clustering_ignored < .___), mean(p_clustering_ignored > .___)))
})
## SOLUTION (uncomment to check)
# cat(sprintf("P(p < 0.05) = %.3f;  P(p > 0.5) = %.3f\n",
#             mean(p_clustering_ignored < 0.05), mean(p_clustering_ignored > 0.5)))

#' **Explanation.** The whole histogram is tilted towards 0: a broken null,
#' not a discovery. The fix is to test donors, not cells (Module 01).
#'
#' ## What to take away
#'
#' 1. Valid null p-values are uniform; the histogram diagnoses the analysis.
#' 2. $\alpha$ is not the false-positive risk; that depends on the prior and
#'    the power.
#' 3. Significant estimates from underpowered studies are exaggerated (Type
#'    M) and sometimes of the wrong sign (Type S).
#' 4. Sidedness is a design decision.
#' 5. Combined p-values test a global null only; read single p-values on a
#'    log scale, as bits of surprise.
#'
#' **Next:** [Module 07](07_ttests_ranks_permutation.nb.html).
