#' ---
#' title: "Case study 4 - Answer a causal question from observational data"
#' output: html_notebook
#' ---
#'

#' # Case study 4: Answer a causal question from observational data
#'
#' **Curriculum link:** Topics 11, 15, 32, 34
#' ([Topic 32](../../../docs/topics/topic-32-causal-inference-for-observational-bioinformatics.md))
#' **Core modules used:** 11 (regression), 32 (causes), 34 (checks).
#'
#' **Reading order:** step 41 of 74, about 45 minutes.
#' **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In C3 we asked whether a model *predicts*. Now we ask whether a drug *works*. Module 32 gave us the tools: causal diagrams, adjustment, weights, the [E-value](../../../docs/terms/e-value-sensitivity-analysis.md). Here we use them all on one question, in the order in which you would use them in a real study.
#'
#' **Why care?** Observational studies suggested that women who take hormones after the menopause have *fewer* heart attacks. A large [randomised](../../../docs/terms/randomisation.md) trial then found *more*. Hernan et al. (2008) analysed the data of one of the observational studies again, but this time like a trial: they compared women who *started* the therapy with women who did not. Now the results were similar to the trial. So the plan of the analysis matters as much as the data.
#'
#' **The question.** A registry has 4,000 patients. Some got drug A, the others did not. **Does drug A raise the biomarker after three months?** For each patient we have:
#'
#' | Column | Measured |
#' |---|---|
#' | severity, age, biomarker at the start | *before* the treatment |
#' | treated or not | - |
#' | side effects | *after* the treatment |
#' | biomarker after three months | the outcome |
#'

#' ## What you will learn
#'
#' | Step | Tool |
#' |---|---|
#' | 1. Ask the question as if it were a trial | a short table |
#' | 2. Draw what causes what | causal diagram |
#' | 3. Compare the groups before the treatment | standardised difference |
#' | 4. Adjust, in more than one way | regression, weights |
#' | 5. Know what *not* to adjust for | side effects as a trap |
#' | 6. Ask what could still be wrong | E-value, a hidden cause |
#'

#' ## 0. Setup
#'

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
causal <- course$library("causal")
plots <- course$library("plots")

course$setup("C4_causal_question")
set.seed(4)

#' ## 1. The trial that we would like to do
#'
#' Before touching the data, describe the experiment that would answer the question (Module 32):
#'
#' | Part | The ideal trial | Our registry |
#' |---|---|---|
#' | Who | patients with the disease | the same |
#' | Treatment | a coin decides: drug A or not | **the doctor decides** |
#' | Start | the day of the coin toss | the day of the decision |
#' | Outcome | biomarker after three months | the same |
#'
#' Only one row is different, but it is the important one. Doctors do not toss coins. They give the drug to the patients who need it most.
#'
#' ## 2. Draw what causes what
#'
#' We write down what doctors and biologists tell us. Severity, age and the first biomarker value influence both the decision and the outcome. The drug can cause side effects. Patients who are **frail** also have more side effects, and a lower biomarker later. Frailty is not in the registry.
#'
#' In the drawings: $A$ is the drug, $Y$ the outcome, $S$ the severity (age and the first biomarker have the same arrows), $E$ the side effects, $F$ the frailty.
#'

#+ two_diagrams
course$show_plot("two_diagrams", function() {
  graphics::par(mfrow = c(1, 2))
  plots$causal_diagram(list(A = c(0, 0), Y = c(2, 0), S = c(1, 1)), list(c("S", "A"), c("S", "Y"), c("A", "Y")), highlight = "S", main = "before the treatment: adjust")
  plots$causal_diagram(list(A = c(0, 0), Y = c(2, 0), E = c(0.5, 1), F = c(1.8, 1)), list(c("A", "E"), c("F", "E"), c("F", "Y"), c("A", "Y")), highlight = "E", main = "after the treatment: do not adjust")
}, width = 11, height = 4)

#' **What you see.** Left: severity is a **[confounder](../../../docs/terms/confounder.md)**. It opens a second path between drug and outcome, and we must close it. Right: side effects are a **[collider](../../../docs/terms/collider.md)**. Two arrows end there. The path through it is closed, as long as we leave it alone.
#'
#' Now we make the registry. In our made-up world the drug really raises the biomarker by **1**. We will see which analysis finds this number.
#'

#+ registry
# One registry. The true effect of the drug is +1.
registry <- function(n = 4000, doctors_see_frailty = 0) {
  severity <- stats::rnorm(n)
  age <- stats::rnorm(n, 60, 10)
  frailty <- stats::rnorm(n)
  before <- 5 - 0.8 * severity + stats::rnorm(n)
  treated <- stats::rbinom(n, 1, stats::plogis(-0.3 + 1.2 * severity + 0.02 * (age - 60) + doctors_see_frailty * frailty))
  side_effects <- stats::rbinom(n, 1, stats::plogis(-1.5 + 1.5 * treated + 1.5 * frailty))
  after <- before + 1.0 * treated - 1.5 * severity - 0.02 * (age - 60) - 1.0 * frailty + stats::rnorm(n)
  data.frame(severity, age, before, treated, side_effects, after)
}

data <- registry()
print(cbind(round(stats::aggregate(. ~ treated, data, mean), 2), patients = as.vector(table(data$treated))), row.names = FALSE)

#' **What you see.** At the start, the treated patients were much sicker, and their biomarker was lower. After three months their biomarker is **still lower** than in the others. Someone who compares only the last column says: "The drug is harmful."
#'

#' ## 3. Are the groups comparable? Then adjust
#'
#' The **standardised difference** shows for each variable how far the two groups are apart, in [standard deviations](../../../docs/terms/standard-deviation.md). Values below about 0.1 are usually seen as small. We compute it before and after **weighting**. Weighting makes patients who got an unlikely treatment count more (Module 32), so that both groups look like the whole registry.
#'

#+ overlap_and_balance
baseline <- c("severity", "age", "before")
chance <- causal$propensity_scores(data$treated, data[baseline])
weights <- causal$treatment_weights(data$treated, chance)
balance <- data.frame(raw = sapply(baseline, function(v) causal$standardised_difference(data[[v]], data$treated)),
                      weighted = sapply(baseline, function(v) causal$standardised_difference(data[[v]], data$treated, weights)))
print(round(balance, 2))

course$show_plot("overlap_and_balance", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4, 7, 1, 1))
  breaks <- seq(0, 1, length.out = 41)
  graphics::hist(chance[data$treated == 0], breaks, border = NA, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6), xlab = "chance of getting the drug (propensity score)", ylab = "patients", main = "")
  graphics::hist(chance[data$treated == 1], breaks, border = NA, col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.6), add = TRUE)
  graphics::legend("topright", bty = "n", fill = plots$PALETTE[c("blue", "red")], border = NA, legend = c("not treated", "treated"))
  graphics::plot(balance$raw, 1:3, xlim = range(balance, -0.15), ylim = c(0.5, 3.8), type = "n", yaxt = "n", xlab = "standardised difference", ylab = "")
  graphics::rect(-0.1, 0, 0.1, 5, col = plots$PALETTE[["light"]], border = NA)
  graphics::points(balance$raw, 1:3, pch = 19, col = plots$PALETTE[["red"]])
  graphics::points(balance$weighted, 1:3, pch = 19, col = plots$PALETTE[["blue"]])
  graphics::axis(2, 1:3, c("severity", "age", "biomarker before"), las = 1)
  graphics::legend("topright", bty = "n", horiz = TRUE, pch = 19, col = plots$PALETTE[c("red", "blue")], legend = c("raw", "weighted"))
}, width = 12, height = 4.2)

#' **What you see.** Left: there are treated and untreated patients at nearly every chance. This **overlap** is needed: without it there is nobody to compare with. Right: raw, the severity differs by about one standard deviation. After weighting, all differences are close to zero.
#'
#' Austin and Stuart (2015) reviewed published studies with such weights. In the most recent year, most of them did not report this check. It costs one line.
#'
#' ## 4. Estimate the effect in more than one way
#'
#' The function `average_effects` (Module 32) gives the raw difference and three adjusted answers. **Standardisation** uses a model of the outcome. **Weighting** uses a model of the doctors' decision. **AIPW** uses both, and is right if at least one of the two models is right.
#'

#+ estimates
estimates <- causal$average_effects(data$after, data$treated, data[baseline], data[baseline])
print(round(estimates, 2))

#' **What you see.** The raw difference is negative, the three adjusted answers are positive and close to the truth, 1. The sign was wrong! With 4,000 patients the wrong answer is also very *precise*. A large sample does not help against confounding.
#'
#' ### Example 1: Which method is steadier?
#'
#' **Goal.** One registry gives one number for each method. We make 200 registries, to see how much the methods scatter.
#'

#+ four_methods
repeats <- t(replicate(200, { d <- registry(); causal$average_effects(d$after, d$treated, d[baseline], d[baseline]) }))
print(round(rbind(mean = colMeans(repeats), std = apply(repeats, 2, stats::sd)), 3))
course$show_plot("four_methods", function() {
  graphics::par(mar = c(4, 9, 1, 1))
  graphics::plot(NA, xlim = range(repeats, 1), ylim = c(4.5, 0.5), yaxt = "n", xlab = "estimated effect, one dot for each registry (dashed: truth)", ylab = "")
  for (row in 1:4) graphics::points(repeats[, row], row + stats::runif(200, -0.25, 0.25), pch = 19, cex = 0.5, col = plots$PALETTE[[c("red", "blue", "orange", "green")[row]]])
  graphics::abline(v = 1, lty = 2)
  graphics::axis(2, 1:4, colnames(repeats), las = 1)
}, width = 8, height = 3.8)

#' **What you see.** The raw difference is wrong in *every* registry. The three others are right on average. Weighting scatters most, because a few patients have large weights, and then much depends on them. Cole and Hernan (2008) describe the choice: cutting off large weights makes the result steadier, but lets some confounding back in.
#'

#' ## 5. The trap: adjust for everything
#'
#' The registry also has side effects. "More variables are safer," says a reviewer. We add them to the adjustment.
#'

#+ trap
drug_effect <- function(d, columns) causal$average_effects(d$after, d$treated, d[columns], d[columns])[["standardisation"]]

with_trap <- replicate(200, { d <- registry(); c(drug_effect(d, baseline), drug_effect(d, c(baseline, "side_effects"))) })
cat(sprintf("average of 200 registries: baseline only %.2f, with side effects %.2f\n", mean(with_trap[1, ]), mean(with_trap[2, ])))

#' **What you see.** With the side effects in the model, the drug looks clearly *better* than it is.
#'
#' **Why?** Look at patients **with** side effects. There are two reasons to have them: the drug, or being frail. Those without the drug must have another reason, so they are more often frail. The untreated patients in this group look bad because they are frail, and the drug looks good next to them. We opened a path that was closed.
#'
#' The rule: **do not adjust for what happens after the treatment** when you want the whole effect of the treatment.
#'

#' ## 6. What could still be wrong?
#'
#' We adjusted for all that we measured. But perhaps doctors also see something that is not in the registry. We cannot test this with the data. Two things help.
#'
#' **First, the E-value** (VanderWeele and Ding 2017): how strong must a hidden confounder be, to explain the *whole* effect? It works with risk ratios. For a continuous outcome they give an approximation: divide the effect by the SD of the outcome to get $d$, then
#'
#' $$
#' \text{RR} \approx e^{0.91\,d}, \qquad \text{E-value} = \text{RR} + \sqrt{\text{RR}\,(\text{RR} - 1)}
#' $$
#'
#' We compute it for the estimate and for the end of the 95% interval that is closer to zero, as they advise.
#'

#+ e_value
estimate <- estimates[["AIPW"]]
error <- stats::sd(repeats[, "AIPW"])
ends <- c("estimate" = estimate, "lower end of the interval" = estimate - 1.96 * error)
for (label in names(ends)) {
  d <- ends[[label]] / stats::sd(data$after)
  cat(sprintf("%s: effect %.2f, d = %.2f, RR = %.2f, E-value = %.1f\n", label, ends[[label]], d, exp(0.91 * d), causal$e_value(exp(0.91 * d))))
}

#' **What you see.** The E-value is about 2. A hidden cause would have to double both the chance of getting the drug and the risk of a bad outcome, *in addition* to severity, age and the first biomarker. Is there such a cause? That is a question for doctors, not for statistics.
#'
#' **Second, try it in a simulation.** Now the doctors see that a patient is frail, and give the drug to frail patients more often. The registry does not record frailty.
#'

#+ hidden
seen <- lapply(1:200, function(i) registry(doctors_see_frailty = 0.8))
hidden <- mean(sapply(seen, function(d) causal$average_effects(d$after, d$treated, d[baseline], d[baseline])[["AIPW"]]))
one <- seen[[1]]
w <- causal$treatment_weights(one$treated, causal$propensity_scores(one$treated, one[baseline]))
cat(sprintf("average estimate with a hidden confounder: %.2f (truth 1)\n", hidden))
cat("weighted standardised differences:\n")
print(round(sapply(baseline, function(v) abs(causal$standardised_difference(one[[v]], one$treated, w))), 2))

#' **What you see.** The estimate is now far too small, and **the balance table still looks fine**. It can only show variables that were measured. No check of the data warns us.
#'

#' ## 7. How to report it
#'
#' > *We compared patients who started drug A with patients who did not, in a registry of 4,000 patients. Before the analysis we chose severity, age and the biomarker at the start as confounders. After weighting, all standardised differences were below 0.1. The drug raised the biomarker by about 1 unit (AIPW). Three methods agreed. We did not adjust for side effects, because they come after the treatment. A hidden confounder would need a risk ratio of about 2 with both the treatment and the outcome to explain the result. Frailty was not recorded and could be such a cause.*
#'

#' ## What to take away
#'
#' 1. Write down the trial that you would like to do. Compare it with your data.
#' 2. Decide with a diagram what to adjust for, before you look at results.
#' 3. Adjust for causes of the treatment and the outcome. Do not adjust for what comes after the treatment.
#' 4. Check overlap and balance. Use more than one method.
#' 5. Say which hidden cause could destroy the result, and how strong it must be.
#'
#' ## Sources
#'
#' - Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. *Statistics in Medicine* 34(28):3661-3679. [doi](https://doi.org/10.1002/sim.6607)
#' - Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. *American Journal of Epidemiology* 168(6):656-664. [doi](https://doi.org/10.1093/aje/kwn164)
#' - Hernan MA, et al. (2008). Observational studies analyzed like randomized experiments: an application to postmenopausal hormone therapy and coronary heart disease. *Epidemiology* 19(6):766-779. [doi](https://doi.org/10.1097/EDE.0b013e3181875e61)
#' - VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine* 167(4):268-274. [doi](https://doi.org/10.7326/M16-2607)
#'
#' **Next:** [Module 36 Multiple testing beyond Benjamini-Hochberg](../core/36_modern_multiple_testing.nb.html).
#'
