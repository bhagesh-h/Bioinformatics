#' ---
#' title: "Exercise 4 - Answer a causal question from observational data"
#' output: html_notebook
#' ---
#'

#' # Exercise 4: Answer a causal question from observational data
#'
#' **Curriculum link:** `stats.md` -> Topics 11, 15, 32, 34
#' ([Topic 32](../../../stats.md#topic-32-causal-inference-for-observational-bioinformatics))
#' **Core modules used:** 11, 32, 34, 28b
#'
#' **Next:** back to the [curriculum overview](../../../README.md), or revisit any module.
#'
#' **Where this fits.** E4 answers a causal question from observational data
#' with the tools of Module 32, and ends the course.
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
#' likely to be treated and have worse outcomes ([confounding](../../../glossary.md#confounder) by indication);
#' toxicity is caused by the drug **and** by an unmeasured frailty that also
#' lowers the outcome (so toxicity is a [collider](../../../glossary.md#collider)). The true effect of the drug
#' is +1.0. Plots severity by treatment group. **Output:** a figure.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("E4_causal_question")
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

#' ## Q1: The naive answer
#'
#' **Your task.** Compute the difference in mean outcome, treated minus
#' untreated.
#'
#' **What you should see.** A negative number: the drug looks harmful, because
#' treated patients were sicker. The truth is +1.0.

#+ q1
exercise({
  naive <- mean(biomarker_1[treated == 1]) - mean(biomarker_1[treated == .___])
  cat(sprintf("naive difference = %.2f\n", naive))
})
## SOLUTION (uncomment to check)
# naive <- mean(biomarker_1[treated == 1]) - mean(biomarker_1[treated == 0])
# cat(sprintf("naive difference = %.2f\n", naive))

#' **Explanation.** Confounding by indication. With 4,000 patients the wrong
#' answer is precise: precision is not accuracy.
#'
#' ## Q2: Adjust for the confounders (and only them)
#'
#' **What this cell does.** Fits the outcome regression with the baseline
#' confounders, and an IPTW estimate from a propensity model (Module 32).
#' **Output:** a table.

#+ q2data
reg <- coef(lm(biomarker_1 ~ severity + age + biomarker_0 + treated, d))["treated"]
e_hat <- fitted(glm(treated ~ severity + age + biomarker_0, binomial, d))
w <- treated / e_hat + (1 - treated) / (1 - e_hat)
iptw <- mean(w * (2 * treated - 1) * biomarker_1)
show_table(data.frame(estimate = c(reg, iptw), row.names = c("regression on baseline confounders", "IPTW (32.4)")))

#' **Your task.** Check balance: the standardised mean difference of severity
#' (Module 32, section 4) before and after weighting.
#'
#' **What you should see.** Large before (well above 0.1), near 0 after.

#+ q2
exercise({
  smd <- function(z, wt) {
    m1 <- weighted.mean(z[treated == 1], wt[treated == 1]); m0 <- weighted.mean(z[treated == 0], wt[treated == 0])
    v1 <- weighted.mean((z[treated == 1] - m1)^2, wt[treated == 1]); v0 <- weighted.mean((z[treated == 0] - m0)^2, wt[treated == 0])
    (m1 - m0) / sqrt((v1 + v0) / 2)
  }
  cat(sprintf("SMD of severity: before %.2f, after weighting %.2f\n", smd(severity, rep(1, n)), smd(severity, .___)))
})
## SOLUTION (uncomment to check)
# smd <- function(z, wt) {
#   m1 <- weighted.mean(z[treated == 1], wt[treated == 1]); m0 <- weighted.mean(z[treated == 0], wt[treated == 0])
#   v1 <- weighted.mean((z[treated == 1] - m1)^2, wt[treated == 1]); v0 <- weighted.mean((z[treated == 0] - m0)^2, wt[treated == 0])
#   (m1 - m0) / sqrt((v1 + v0) / 2)
# }
# cat(sprintf("SMD of severity: before %.2f, after weighting %.2f\n", smd(severity, rep(1, n)), smd(severity, w)))

#' **Explanation.** Both [estimators](../../../glossary.md#estimator) are close to +1.0 because both rest on the
#' same assumption: all confounders are measured and correctly modelled.
#'
#' ## Q3: What adjusting for toxicity does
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

#' **Your task.** How far from the truth is the model with toxicity, compared
#' with the baseline-confounder model?
#'
#' **What you should see.** The toxicity model is off by several tenths; the
#' baseline model by a few hundredths.

#+ q3
exercise({
  cat(sprintf("bias with toxicity: %+.2f;  bias without: %+.2f\n", est[["confounders + toxicity"]] - 1, est[["baseline confounders"]] - .___))
})
## SOLUTION (uncomment to check)
# cat(sprintf("bias with toxicity: %+.2f;  bias without: %+.2f\n", est[["confounders + toxicity"]] - 1, est[["baseline confounders"]] - 1))

#' **Explanation.** Toxicity is caused by the drug and by frailty, which also
#' lowers the outcome. Conditioning on toxicity makes treatment and frailty
#' associated among patients with the same toxicity status (a collider,
#' Module 32), so the drug's coefficient absorbs part of frailty's effect.
#' Never adjust for variables measured after treatment that the treatment
#' affects.
#'
#' ## Q4: How robust is the answer to an unmeasured confounder?
#'
#' The [E-value](../../../glossary.md#e-value-sensitivity-analysis) (eq. (32.8)) is for risk ratios; for a continuous outcome a
#' common approximation converts the standardised effect $d$ (effect divided by
#' the outcome SD) to a risk ratio $\mathrm{RR} \approx e^{0.91 d}$.
#'
#' **Your task.** Compute $d$ for the baseline estimate, the approximate RR, and
#' the E-value $\mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR}-1)}$.
#'
#' **What you should see.** $d$ roughly 0.4-0.5, RR about 1.5, E-value about
#' 2.3: an unmeasured confounder would need risk ratios above about 2 with both
#' treatment and outcome to explain the effect away.

#+ q4
exercise({
  d_std <- est[["baseline confounders"]] / sd(biomarker_1)
  RR <- exp(0.91 * d_std)
  cat(sprintf("d = %.2f;  RR = %.2f;  E-value = %.2f\n", d_std, RR, RR + sqrt(RR * (RR - .___))))
})
## SOLUTION (uncomment to check)
# d_std <- est[["baseline confounders"]] / sd(biomarker_1)
# RR <- exp(0.91 * d_std)
# cat(sprintf("d = %.2f;  RR = %.2f;  E-value = %.2f\n", d_std, RR, RR + sqrt(RR * (RR - 1))))

#' **Explanation.** Frailty here is unmeasured but does not confound the
#' treatment decision, so the baseline analysis is valid; in a real registry you
#' cannot know that, which is why the E-value is reported.
#'
#' ## Debrief
#'
#' 1. The naive comparison had the wrong sign (confounding by indication).
#' 2. Adjusting for baseline confounders, by regression or IPTW, recovered the
#'    true +1.0, with balance checked by SMD.
#' 3. Adding a post-treatment variable (toxicity) [biased](../../../glossary.md#bias) the estimate.
#' 4. The conclusion depends on "no unmeasured confounding"; the E-value says
#'    how strong a violation would need to be.
#'
#' **Next:** back to the [curriculum overview](../../../README.md).
