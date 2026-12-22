#' ---
#' title: "Case study 4 - Answer a causal question from observational data"
#' output: html_notebook
#' ---
#'

#' # Case study 4: Answer a causal question from observational data
#'
#' **Curriculum link:** Topics 11, 15, 32, 34
#' ([Topic 32](../../../docs/topics/topic-32-causal-inference-for-observational-bioinformatics.md))
#' **Core modules used:** 11, 32
#'
#' **Reading order:** step 41 of 72, about 30 minutes.
#' **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.nb.html).
#'
#' **Where this fits.** C4 answers a causal question from observational data
#' with the tools of Module 32, and ends by
#' asking how strong a hidden confounder would have to be.
#'
#' ## The brief
#'
#' A registry of 4,000 patients: some received drug A, the rest did not. Does
#' drug A raise the follow-up biomarker? For each patient you have baseline
#' `severity`, baseline `biomarker_0`, `age`, `treated`, a post-treatment
#' `toxicity` flag, and the outcome `biomarker_1`.
#'
#' The temptation is to regress the outcome on everything available. Which
#' variables to adjust for is a **causal** decision, and one of these variables
#' will make the answer worse.
#'
#' ## Setup: the data
#'
#' **What this cell does.** Simulates the registry. Sicker patients are more
#' likely to be treated and have worse outcomes ([confounding](../../../docs/terms/confounder.md) by indication);
#' toxicity is caused by the drug **and** by an unmeasured frailty that also
#' lowers the outcome (so toxicity is a [collider](../../../docs/terms/collider.md)). The true effect of the drug
#' is +1.0. Plots severity by treatment group. **Output:** a figure.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "LICENSE")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("C4_causal_question")
set.seed(404)
n <- 4000
severity <- rnorm(n); age <- rnorm(n, 60, 10); frailty <- rnorm(n)
biomarker_0 <- 5 - 0.8 * severity + rnorm(n)
treated <- rbinom(n, 1, plogis(-0.3 + 1.5 * severity + 0.02 * (age - 60)))
toxicity <- rbinom(n, 1, plogis(-1.5 + 1.5 * treated + 1.5 * frailty))
biomarker_1 <- biomarker_0 + 1.0 * treated - 1.5 * severity - 0.02 * (age - 60) - 1.0 * frailty + rnorm(n)
d <- data.frame(severity, age, biomarker_0, treated, toxicity, biomarker_1)
show_plot("severity_by_treatment", function() {
  b <- seq(-4.5, 4.5, length.out = 46)
  hist(pmin(pmax(severity[treated == 0], -4.4), 4.4), b, col = adjustcolor(COL["blue"], 0.6), border = NA, xlab = "baseline severity", ylab = "patients",
       main = "Sicker patients get the drug", ylim = c(0, 260))
  hist(pmin(pmax(severity[treated == 1], -4.4), 4.4), b, col = adjustcolor(COL["red"], 0.6), border = NA, add = TRUE)
  legend("topright", c("untreated", "treated"), fill = adjustcolor(COL[c("blue", "red")], 0.6), bty = "n", cex = 0.8)
}, width = 6, height = 3.6)

#' ## Step 1: The naive answer
#'
#' **Goal.** Compute the difference in mean outcome, treated minus
#' untreated.

#+ q1
naive <- mean(biomarker_1[treated == 1]) - mean(biomarker_1[treated == 0])
cat(sprintf("naive difference = %.2f\n", naive))

#' **What you see.** A negative number: the drug looks harmful, because
#' treated patients were sicker. The truth is +1.0.
#'
#' **Why.** Confounding by indication. With 4,000 patients the wrong
#' answer is precise: precision is not accuracy.
#'
#' ## Step 2: Adjust for the confounders (and only them)
#'
#' **What this cell does.** Fits the outcome regression with the baseline
#' confounders, and an IPTW estimate from a propensity model (Module 32).
#' **Output:** a table and the largest weight.

#+ q2data
reg <- coef(lm(biomarker_1 ~ severity + age + biomarker_0 + treated, d))["treated"]
e_hat <- fitted(glm(treated ~ severity + age + biomarker_0, binomial, d))
w <- treated / e_hat + (1 - treated) / (1 - e_hat)
iptw <- mean(w * (2 * treated - 1) * biomarker_1)
show_table(data.frame(estimate = c(reg, iptw), row.names = c("regression on baseline confounders", "IPTW (32.4)")))
cat(sprintf("largest weight %.0f; half of the patients have a weight below %.1f\n", max(w), median(w)))

#' **Goal.** Check balance: the standardised mean difference of severity
#' (Module 32, section 6) before and after weighting.

#+ q2
smd <- function(z, wt) {
  m1 <- weighted.mean(z[treated == 1], wt[treated == 1]); m0 <- weighted.mean(z[treated == 0], wt[treated == 0])
  v1 <- weighted.mean((z[treated == 1] - m1)^2, wt[treated == 1]); v0 <- weighted.mean((z[treated == 0] - m0)^2, wt[treated == 0])
  (m1 - m0) / sqrt((v1 + v0) / 2)
}
cat(sprintf("SMD of severity: before %.2f, after weighting %.2f\n", smd(severity, rep(1, n)), smd(severity, w)))

#' **What you see.** Large before (well above 0.1), much smaller after. Austin
#' and Stuart (2015) advise making this check every time; in the last year of
#' their review most studies did not report it.
#'
#' The regression is close to +1.0. The IPTW estimate can be further off,
#' because a few very sick patients stayed untreated by chance (or healthy ones
#' were treated) and their weights are huge.
#'
#' **What this cell does.** Repeats the whole study 100 times and draws both
#' estimates. **Output:** a figure.

#+ q2repeats
# regression and IPTW estimates from one new simulated registry
one_registry <- function() {
  sev <- rnorm(n); ag <- rnorm(n, 60, 10); b0 <- 5 - 0.8 * sev + rnorm(n)
  trt <- rbinom(n, 1, plogis(-0.3 + 1.5 * sev + 0.02 * (ag - 60)))
  b1 <- b0 + 1.0 * trt - 1.5 * sev - 0.02 * (ag - 60) - rnorm(n) + rnorm(n)
  e <- fitted(glm(trt ~ sev + ag + b0, binomial))
  c(regression = unname(coef(lm(b1 ~ sev + ag + b0 + trt))["trt"]), IPTW = mean((trt / e - (1 - trt) / (1 - e)) * b1))
}
rr <- t(replicate(100, one_registry()))
cat(sprintf("mean and SD over 100 repeats: regression %.2f (%.2f), IPTW %.2f (%.2f)\n", mean(rr[, 1]), sd(rr[, 1]), mean(rr[, 2]), sd(rr[, 2])))
show_plot("regression_vs_iptw", function() {
  par(mar = c(4.5, 6, 3, 1))
  stripchart(list(IPTW = rr[, 2], regression = rr[, 1]), method = "jitter", pch = 19, cex = 0.6, las = 1, col = adjustcolor(COL[c("orange", "blue")], 0.6),
             xlab = "estimated effect (truth 1.0), one dot per study", main = "Same target, different precision")
  abline(v = 1, lty = 2)
}, width = 6.5, height = 3.2)

#' **What you see.** Both [estimators](../../../docs/terms/estimator.md) centre on +1.0, because both rest on the
#' same assumption: all confounders are measured and correctly modelled. But
#' IPTW spreads several times wider. One IPTW estimate that misses 1.0 is
#' therefore no surprise.
#'
#' **Why.** A patient with weight 50 counts as 50 patients. Cole and Hernan
#' (2008) describe the trade: cutting off extreme weights makes the estimate
#' steadier but lets some confounding back in.
#'
#' ## Step 3: What adjusting for toxicity does
#'
#' **What this cell does.** Compares the estimates from four models, including
#' one that also adjusts for the post-treatment toxicity flag. **Output:** a
#' figure.

#+ q3plot
est <- c("naive" = mean(biomarker_1[treated == 1]) - mean(biomarker_1[treated == 0]), "baseline confounders" = unname(reg), "IPTW" = iptw,
         "confounders + toxicity" = unname(coef(lm(biomarker_1 ~ severity + age + biomarker_0 + treated + toxicity, d))["treated"]))
show_plot("estimates", function() {
  par(mar = c(4.5, 11, 3, 1))
  barplot(rev(est), horiz = TRUE, las = 1, col = rev(COL[c("red", "blue", "blue", "orange")]), xlab = "estimated effect of drug A (truth 1.0)",
          main = "Adjusting for a post-treatment collider biases the answer", cex.names = 0.8)
  abline(v = c(0, 1), lty = c(1, 2))
}, width = 6.5, height = 3.4)

#' **Goal.** How far from the truth is the model with toxicity, compared
#' with the baseline-confounder model?

#+ q3
cat(sprintf("bias with toxicity: %+.2f;  bias without: %+.2f\n", est[["confounders + toxicity"]] - 1, est[["baseline confounders"]] - 1))

#' **What you see.** The toxicity model is off by several tenths; the
#' baseline model by less than one tenth.
#'
#' **Why.** Toxicity is caused by the drug and by frailty, which also
#' lowers the outcome. Conditioning on toxicity makes treatment and frailty
#' associated among patients with the same toxicity status (a collider,
#' Module 32), so the drug's coefficient absorbs part of frailty's effect.
#' Never adjust for variables measured after treatment that the treatment
#' affects.
#'
#' ## Step 4: How robust is the answer to an unmeasured confounder?
#'
#' The [E-value](../../../docs/terms/e-value-sensitivity-analysis.md) (eq. (32.8)) is for risk ratios; for a continuous outcome a
#' common approximation converts the standardised effect $d$ (effect divided by
#' the outcome SD) to a risk ratio $\mathrm{RR} \approx e^{0.91 d}$ (VanderWeele and
#' Ding 2017).
#'
#' **Goal.** Compute $d$ for the baseline estimate, the approximate RR, and
#' the E-value $\mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR}-1)}$.

#+ q4
d_std <- est[["baseline confounders"]] / sd(biomarker_1)
RR <- exp(0.91 * d_std)
cat(sprintf("d = %.2f;  RR = %.2f;  E-value = %.2f\n", d_std, RR, RR + sqrt(RR * (RR - 1))))

#' **What you see.** $d$ is about 0.4, RR about 1.4 and the E-value about 2.2.
#' An unmeasured confounder would need a risk ratio of about 2.2 with both
#' treatment and outcome to explain the effect away.
#'
#' **Why.** Frailty here is unmeasured but does not confound the
#' treatment decision, so the baseline analysis is valid; in a real registry you
#' cannot know that, which is why the E-value is reported.
#'
#' ## Debrief
#'
#' 1. The naive comparison had the wrong sign (confounding by indication).
#' 2. Adjusting for baseline confounders recovered the true +1.0. Regression and
#'    IPTW are both right on average; IPTW is less precise when some weights are
#'    very large. Balance was checked by SMD.
#' 3. Adding a post-treatment variable (toxicity) [biased](../../../docs/terms/bias.md) the estimate.
#' 4. The conclusion depends on "no unmeasured confounding"; the E-value says
#'    how strong a violation would need to be.
#'
#' ## Sources
#'
#' - Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. *Statistics in Medicine* 34(28):3661-3679. [doi](https://doi.org/10.1002/sim.6607)
#' - Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. *American Journal of Epidemiology* 168(6):656-664. [doi](https://doi.org/10.1093/aje/kwn164)
#' - VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine* 167(4):268-274. [doi](https://doi.org/10.7326/M16-2607)
#'
#' **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.nb.html).
