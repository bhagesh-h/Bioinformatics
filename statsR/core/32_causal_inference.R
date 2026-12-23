#' ---
#' title: "Module 32 - Causal inference for observational bioinformatics"
#' output: html_notebook
#' ---
#'

#' # Module 32: Causal inference for observational bioinformatics
#'
#' **Curriculum link:** Topic 32, equations (32.1)-(32.8)
#' ([Topic 32](../../../docs/topics/topic-32-causal-inference-for-observational-bioinformatics.md))
#' **Assumes:** `01`, `11`, `13`.
#' **Reading order:** step 37 of 74, about 90 minutes.
#'
#' **Next:** [Module 33 Bayesian reasoning and shrinkage](33_bayesian_and_shrinkage.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 01 gave every patient two potential outcomes: one with the
#' treatment and one without. We see only one of them. When a coin decides who is treated,
#' the groups are alike and their difference is the effect. Module 31 was
#' about prediction. There it does not matter *why* a gene predicts the disease.
#'
#' Now it matters. **If we give this drug, will patients do better?** And nobody
#' threw a coin: doctors chose who gets the drug. A common reaction is to put every
#' variable we have into the regression, "to be safe". This module shows that some
#' variables repair the answer and others destroy it. The data cannot tell
#' you which is which. You need to think about causes first.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [confounder](../../../docs/terms/confounder.md), [mediator](../../../docs/terms/mediator.md), [collider](../../../docs/terms/collider.md) | the same regression with and without a third variable |
#' | choosing samples can create a [correlation](../../../docs/terms/correlation.md) | selecting rows with `TRUE` and `FALSE` |
#' | the average treatment effect by standardisation, eqs. (32.1)-(32.2a) | `stats::weighted.mean` |
#' | the [propensity score](../../../docs/terms/propensity-score.md) and weighting, eqs. (32.3)-(32.4) | `stats::glm(..., family = binomial())` |
#' | two chances to be right: AIPW, eq. (32.5) | a simulation |
#' | overlap and balance | standardised differences |
#' | direct and indirect effects, eqs. (32.6)-(32.7) | |
#' | how strong must a hidden cause be? the [E-value](../../../docs/terms/e-value-sensitivity-analysis.md), eq. (32.8) | |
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
plots <- course$library("plots")                  # course library

course$setup("32_causal_inference")
set.seed(32)

#' ## 1. One regression, three stories
#'
#' A drug $A$ may change the blood pressure $Y$. There is a third variable. Should it go into the
#' regression? That depends on where it stands. We draw an arrow from each cause to its
#' effect. Such a drawing is a **causal diagram** (Greenland et al. 1999).
#'
#' - **Confounder** $Z$, for example age. Older patients get the drug more often, and age
#'   raises blood pressure. $Z$ causes both.
#' - **Mediator** $M$, for example body weight. The drug lowers weight, and weight acts on blood
#'   pressure. $M$ is a part of *how* the drug works.
#' - **Collider** $C$, for example a visit to the clinic. People on the drug come for control visits, and people
#'   with high blood pressure come because of it. $C$ is an effect of both.
#'

#+ three_diagrams
course$show_plot("three_diagrams", function() {
  graphics::par(mfrow = c(1, 3))
  plots$causal_diagram(list(A = c(0, 0), Y = c(2, 0), Z = c(1, 1)), list(c("Z", "A"), c("Z", "Y"), c("A", "Y")), highlight = "Z", main = "confounder: Z causes both")
  plots$causal_diagram(list(A = c(0, 0), Y = c(2, 0), M = c(1, 1)), list(c("A", "M"), c("M", "Y"), c("A", "Y")), highlight = "M", main = "mediator: M lies on the way")
  plots$causal_diagram(list(A = c(0, 0), Y = c(2, 0), C = c(1, 1)), list(c("A", "C"), c("Y", "C"), c("A", "Y")), highlight = "C", main = "collider: C is an effect of both")
}, width = 13, height = 4)

#' We simulate 5,000 patients for each drawing. In all three, $A$ changes $Y$ directly by 1. In the second drawing another 1 goes
#' through $M$, so there the total effect is 2. We run the regression twice, without and with
#' the third variable.
#'

#+ three_regressions
n <- 5000

effect_of_a <- function(data, formula) stats::coef(stats::lm(formula, data))[["A"]]
noise <- function() stats::rnorm(n)

confounder <- data.frame(third = noise())
confounder$A <- confounder$third + noise()
confounder$Y <- 1 * confounder$A + 2 * confounder$third + noise()

mediator <- data.frame(A = noise())
mediator$third <- mediator$A + noise()
mediator$Y <- 1 * mediator$A + 1 * mediator$third + noise()

collider <- data.frame(A = noise())
collider$Y <- 1 * collider$A + noise()
collider$third <- collider$A + collider$Y + noise()

data_sets <- list(confounder = confounder, mediator = mediator, collider = collider)
course$show_table(data.frame(true_total_effect = c(1, 2, 1), without_the_third_variable = sapply(data_sets, effect_of_a, formula = Y ~ A),
                             with_it = sapply(data_sets, effect_of_a, formula = Y ~ A + third)), digits = 2)

#' **What you see.**
#'
#' - **Confounder.** Without it, the effect is doubled. With it, the answer is right.
#' - **Mediator.** Without it, we get the total effect. With it, we get only the direct part. That is the answer to
#'   another question. Schisterman et al. (2009) call this *overadjustment*.
#' - **Collider.** Without it, the answer is right. With it, the effect is gone.
#'
#' The computer runs the same command each time. Nothing in the output warns you. Only the drawing says which
#' column is right.
#'
#' One more trap. In the first regression the coefficient of $Z$ is *not* "the effect of age". It is only the part of the
#' effect of age that does not go through the drug. Westreich and Greenland (2013) call
#' it the "table 2 fallacy" to read every row of a regression table as an effect.
#'

#' ## 2. Choosing samples is adjusting too
#'
#' You can fall into the collider trap without any regression. A biopsy is sequenced
#' if the disease is severe (doctors want to know) or if the RNA is good (it works). In all
#' patients, severity and RNA quality have nothing to do with each other.
#'

#+ selection
severity <- stats::rnorm(2000)
rna_quality <- stats::rnorm(2000)
sequenced <- severity + rna_quality + stats::rnorm(2000, 0, 0.5) > 1.2

course$show_plot("selection", function() {
  graphics::plot(severity, rna_quality, pch = 19, cex = ifelse(sequenced, 0.6, 0.5), col = ifelse(sequenced, plots$PALETTE[["red"]], grDevices::adjustcolor("grey50", 0.35)),
                 xlab = "severity of the disease", ylab = "RNA quality",
                 main = sprintf("correlation: all %.2f, sequenced only %.2f", stats::cor(severity, rna_quality), stats::cor(severity[sequenced], rna_quality[sequenced])))
  graphics::legend("bottomleft", bty = "n", pch = 19, col = c("grey50", plots$PALETTE[["red"]]), legend = c("not sequenced", "sequenced"))
}, width = 6, height = 5)

#' **What you see.** In the red points, severe disease goes with bad RNA. In all points there is
#' no relation.
#'
#' **Why.** If a sequenced sample has bad RNA, there must be another reason why it was chosen: it is
#' severe.
#'
#' Griffith et al. (2020) discuss this for COVID-19. Many studies used people who were tested or in hospital. In UK
#' Biobank the tested people differed from the others in a range of traits. Risk
#' factors found in such a group can be produced by the selection.
#'

#' ### Example 1: Does smoking protect small babies?
#'
#' **Goal.** Among babies with a low birth weight, those of smoking mothers die *less* often than the others. In the US
#' in 1991 the ratio was 0.79, although smoking raises mortality overall (Hernandez-Diaz et al. 2006). Can this
#' happen if smoking never helps? We simulate a million births. Smoking and birth defects both cause a low
#' weight. Both raise the risk of death.
#'

#+ example_1
n_births <- 1e6
smokes <- stats::runif(n_births) < 0.2
defect <- stats::runif(n_births) < 0.02                                    # not caused by smoking
low_weight <- stats::runif(n_births) < 0.04 + 0.08 * smokes + 0.50 * defect
dies <- stats::runif(n_births) < 0.004 + 0.002 * smokes + 0.10 * defect    # smoking always adds risk

rows <- lapply(list("all babies" = rep(TRUE, n_births), "low birth weight only" = low_weight), function(group) {
  risk <- c(mean(dies[group & !smokes]), mean(dies[group & smokes]))
  data.frame(deaths_per_1000_no_smoking = 1000 * risk[1], smoking = 1000 * risk[2], risk_ratio = risk[2] / risk[1],
             with_a_defect_no_smoking = mean(defect[group & !smokes]), with_a_defect_smoking = mean(defect[group & smokes]))
})
course$show_table(do.call(rbind, rows), digits = 2)

#' **What you see.** Over all babies smoking raises the risk. Among small babies it seems to protect. The last two columns show
#' why: small babies of non-smokers have a defect much more often.
#'
#' **Why.** Birth weight is a collider of smoking and defects. A small baby of a non-smoker must be small for
#' another reason, and that reason is often worse. The authors show with causal diagrams that this alone can
#' produce the "paradox". Our numbers are invented, so they show the mechanism, not its size.
#'

#' ## 3. The effect we want, and how to get it by standardisation
#'
#' Suppose the drawing has only confounders. The target is the **average treatment effect** (eq. (32.1)):
#'
#' $$\mathrm{ATE} = \mathbb E[Y(1) - Y(0)]$$
#'
#' where $Y(1)$ and $Y(0)$ are the outcomes of the same patient with and without the drug. The simplest way to
#' get it: compare treated and untreated patients *of the same kind*, and then average over
#' all kinds of patients (eqs. (32.2)-(32.2a)):
#'
#' $$\mathbb E[Y(a)] = \sum_z \mathbb E[Y \mid A = a, Z = z]\,\Pr(Z = z)$$
#'
#' where $z$ runs over the kinds of patients, for example young and old. This is **standardisation**. Here it is
#' by hand. 1,000 patients, 600 young and 400 old. The outcome is a symptom score, so lower is better.
#'

#+ standardisation_by_hand
patients <- matrix(c(500, 100, 100, 300), 2, byrow = TRUE, dimnames = list(age = c("young", "old"), group = c("no drug", "drug")))
scores <- matrix(c(4, 3, 8, 7), 2, byrow = TRUE, dimnames = dimnames(patients))
cat("number of patients\n")
print(patients)
cat("mean score\n")
print(scores)

naive <- colSums(scores * patients) / colSums(patients)                    # each group with its own mix of ages
share_of_age <- rowSums(patients) / sum(patients)                          # the mix of ages of all patients
standardised <- colSums(scores * share_of_age)
cat(sprintf("\nnaive:         drug %.2f, no drug %.2f, difference %+.2f\n", naive[["drug"]], naive[["no drug"]], naive[["drug"]] - naive[["no drug"]]))
cat(sprintf("standardised:  drug %.2f, no drug %.2f, difference %+.2f\n", standardised[["drug"]], standardised[["no drug"]], standardised[["drug"]] - standardised[["no drug"]]))

#' **What you see.** The drug lowers the score by 1 in the young and by 1 in the old. The naive comparison
#' says that it makes patients *worse*, because three quarters of the treated are old. With the same mix of ages in
#' both groups the effect is -1, as it should be.
#'

#' ## 4. The other way: weights from the propensity score
#'
#' With ten confounders there are too many kinds of patients for a table. The **propensity score** puts them
#' into one number: the chance that this patient gets the drug (eq. (32.3)):
#'
#' $$e(\mathbf Z) = \Pr(A = 1 \mid \mathbf Z)$$
#'
#' Imagine five similar patients with $e = 0.2$. One of them gets the drug. This one has to stand for all
#' five, so it gets the weight 5. In general (eq. (32.4)):
#'
#' $$w_i = \frac{A_i}{\hat e_i} + \frac{1 - A_i}{1 - \hat e_i}$$
#'
#' Then we take the weighted mean of each group and subtract. (We divide by the
#' sum of the weights in each group, so the weights of a group always add up to 1. Some books divide by the number of
#' patients instead. In large samples the two are nearly the same.)
#'

#' ### Example 2: Weights by hand
#'
#' **Goal.** Six patients with known propensity. Find the weights and the effect.
#'

#+ example_2
six <- data.frame(A = c(1, 1, 1, 0, 0, 0), propensity = c(0.2, 0.5, 0.8, 0.2, 0.5, 0.8), Y = c(5, 4, 6, 1, 2, 3))
six$weight <- ifelse(six$A == 1, 1 / six$propensity, 1 / (1 - six$propensity))
print(six, row.names = FALSE)
means <- sapply(0:1, function(a) stats::weighted.mean(six$Y[six$A == a], six$weight[six$A == a]))
cat(sprintf("weighted means: drug %.2f, no drug %.2f, effect %.2f\n", means[2], means[1], means[2] - means[1]))

#' **What you see.** The treated patient with propensity 0.2 and the untreated one with 0.8 count five times.
#'
#' **Why.** They are the surprising ones. They tell us about patients who usually get the other choice.
#'
#' A third way uses both ideas. **AIPW** starts from a regression model for the outcome and repairs it
#' with the weighted [residuals](../../../docs/terms/residual.md) (eq. (32.5)):
#'
#' $$\frac 1n\sum_i\left[\hat m_1(\mathbf Z_i) - \hat m_0(\mathbf Z_i) + \frac{A_i(Y_i - \hat m_1(\mathbf Z_i))}{\hat e_i} - \frac{(1 - A_i)(Y_i - \hat m_0(\mathbf Z_i))}{1 - \hat e_i}\right]$$
#'
#' where $\hat m_1(\mathbf Z_i)$ and $\hat m_0(\mathbf Z_i)$ are the predicted outcomes of patient $i$ with and without the drug.
#'

#+ average_effects
# Saved in the course library as biostat/causal.R
# Chance of being treated, from a logistic regression on the confounders Z (one column each).
propensity_scores <- function(A, Z) {
  unname(stats::fitted(stats::glm(A ~ as.matrix(Z), family = stats::binomial())))
}

# One over the chance of the treatment that the patient really got.
treatment_weights <- function(A, propensity) ifelse(A == 1, 1 / propensity, 1 / (1 - propensity))

# The average treatment effect in four ways. The two models may use different confounder columns.
average_effects <- function(Y, A, Z_outcome, Z_propensity) {
  propensity <- propensity_scores(A, Z_propensity)
  w <- treatment_weights(A, propensity)
  X <- cbind(1, as.matrix(Z_outcome))
  predict_with <- function(group) as.vector(X %*% stats::lm.fit(X[group, , drop = FALSE], Y[group])$coefficients)
  m1 <- predict_with(A == 1)                                              # predicted outcome of everybody with the drug
  m0 <- predict_with(A == 0)                                              # and without
  c("naive difference" = mean(Y[A == 1]) - mean(Y[A == 0]),
    "standardisation" = mean(m1 - m0),
    "weighting" = stats::weighted.mean(Y[A == 1], w[A == 1]) - stats::weighted.mean(Y[A == 0], w[A == 0]),
    "AIPW" = mean(m1 - m0 + A * (Y - m1) / propensity - (1 - A) * (Y - m0) / (1 - propensity)))
}

#' Now 2,000 patients. Older patients and smokers get the drug more often, and they also have
#' higher scores. The drug itself adds 2 to every score.
#'

#+ two_thousand_patients
causal <- course$library("causal")

n <- 2000
patients <- data.frame(age = stats::rnorm(n, 50, 10), smoker = as.numeric(stats::runif(n) < 0.3))
chance <- stats::plogis(-0.5 + 0.08 * (patients$age - 50) + 1 * patients$smoker)
patients$A <- as.numeric(stats::runif(n) < chance)
patients$Y <- 2 * patients$A + 0.1 * (patients$age - 50) + 1.5 * patients$smoker + stats::rnorm(n)

Z <- patients[, c("age", "smoker")]
effects <- causal$average_effects(patients$Y, patients$A, Z, Z)
course$show_table(data.frame(estimate = effects, truth = 2), digits = 2)

#' **What you see.** The naive difference is far too large. The three adjusted estimates are
#' all close to 2.
#'

#' ## 5. What if a model is wrong?
#'
#' Standardisation needs a good model for the *outcome*. Weighting needs a good model for the
#' *treatment*. Real models are never perfect. What happens if we get the shape of an effect wrong?
#'
#' Let the middle-aged be the healthiest: both the outcome and the choice of drug depend on age in a curve. A
#' "right" model gets age and age squared. A "wrong" model gets a straight line only. We repeat the
#' study 300 times. The truth is again 2.
#'

#+ wrong_models
scenarios <- list("both models right" = c(TRUE, TRUE), "outcome model wrong" = c(FALSE, TRUE), "treatment model wrong" = c(TRUE, FALSE), "both wrong" = c(FALSE, FALSE))
methods <- c("standardisation", "weighting", "AIPW")
found <- replicate(300, {
  age <- stats::rnorm(1000)                                                # in standard deviations from the mean
  A <- as.numeric(stats::runif(1000) < stats::plogis(-0.5 + 0.5 * age + 0.4 * age^2))
  Y <- 2 * A + age + age^2 + stats::rnorm(1000)
  shapes <- list(wrong = cbind(age), right = cbind(age, age^2))
  sapply(scenarios, function(right) causal$average_effects(Y, A, shapes[[right[1] + 1]], shapes[[right[2] + 1]])[methods])
})                                                                         # methods x scenarios x studies
course$show_table(as.data.frame(t(apply(found, 1:2, mean))), digits = 2)

course$show_plot("wrong_models", function() {
  graphics::par(mfrow = c(1, 4))
  for (name in names(scenarios)) {
    graphics::boxplot(t(found[, name, ]), names = methods, outline = FALSE, border = "grey30", medcol = plots$PALETTE[["red"]], col = "white",
                      ylim = c(1.4, 3.3), ylab = "estimated effect (truth: 2)", main = name)
    graphics::abline(h = 2, lty = 2)
  }
}, width = 15, height = 4)

#' **What you see.** Standardisation fails when the outcome model is wrong. Weighting fails when the treatment
#' model is wrong. AIPW survives either error. This is called **doubly robust** (Funk et al. 2011). But look at the last panel: with
#' both models wrong it fails too. Two chances are not a guarantee.
#'

#' ## 6. Two checks: overlap and balance
#'
#' **Overlap.** Weighting compares similar patients. If all patients above 80 get the drug, no untreated
#' patient above 80 can be compared with them. Then some propensities are close to 0 or 1 and some weights are
#' huge.
#'
#' **Balance.** After weighting, the two groups should have the same mix of ages and smokers. We measure
#' the **standardised mean difference**:
#'
#' $$\mathrm{SMD} = \frac{\bar z_1 - \bar z_0}{\sqrt{(s_1^2 + s_0^2)/2}}$$
#'
#' where $\bar z_1$ and $\bar z_0$ are the (weighted) means of a confounder in the two groups, and $s_1^2$ and $s_0^2$ are their
#' [variances](../../../docs/terms/variance.md). There is no agreed limit. Some authors call a difference
#' below 0.1 negligible (reviewed by Austin and Stuart 2015), and we use that here. Do not use [p-values](../../../docs/terms/p-value.md) here:
#' in a large study every tiny difference is significant.
#'

#+ standardised_difference
# Saved in the course library as biostat/causal.R
# Difference of the two group means of a confounder, in standard deviations.
standardised_difference <- function(z, A, weights = rep(1, length(z))) {
  means <- sapply(0:1, function(a) stats::weighted.mean(z[A == a], weights[A == a]))
  variances <- sapply(0:1, function(a) stats::weighted.mean((z[A == a] - means[a + 1])^2, weights[A == a]))
  (means[2] - means[1]) / sqrt(mean(variances))
}

#+ overlap_and_balance
causal <- course$library("causal")

propensity <- causal$propensity_scores(patients$A, Z)
w <- causal$treatment_weights(patients$A, propensity)
balance <- data.frame(before = sapply(Z, causal$standardised_difference, A = patients$A),
                      after_weighting = sapply(Z, causal$standardised_difference, A = patients$A, weights = w))
course$show_table(balance, digits = 2)
cat(sprintf("largest weight %.1f\n", max(w)))

course$show_plot("overlap_and_balance", function() {
  graphics::par(mfrow = c(1, 2))
  bins <- seq(0, 1, length.out = 31)
  up <- graphics::hist(propensity[patients$A == 1], bins, plot = FALSE)$counts
  down <- graphics::hist(propensity[patients$A == 0], bins, plot = FALSE)$counts
  graphics::plot(NA, xlim = c(0, 1), ylim = c(-max(down) * 1.1, max(up) * 1.6), xlab = "propensity score", ylab = "patients", main = "Overlap")
  graphics::rect(bins[-31], 0, bins[-1], up, col = plots$PALETTE[["red"]], border = NA)
  graphics::rect(bins[-31], -down, bins[-1], 0, col = plots$PALETTE[["blue"]], border = NA)
  graphics::abline(h = 0)
  graphics::legend("topright", bty = "n", fill = plots$PALETTE[c("red", "blue")], border = NA, legend = c("got the drug", "did not (drawn downwards)"))
  graphics::plot(NA, xlim = range(0, balance) + c(-0.15, 0.1), ylim = c(0.4, 2.8), yaxt = "n", xlab = "standardised mean difference", ylab = "", main = "Balance (dashed: 0.1)")
  graphics::axis(2, at = 1:2, labels = rownames(balance))
  graphics::segments(balance$before, 1:2, balance$after_weighting, 1:2, col = "grey")
  graphics::points(balance$before, 1:2, pch = 19, cex = 1.5, col = plots$PALETTE[["red"]])
  graphics::points(balance$after_weighting, 1:2, pch = 15, cex = 1.5, col = plots$PALETTE[["blue"]])
  graphics::abline(v = c(-0.1, 0.1), lty = 2)
  graphics::legend("topright", bty = "n", pch = c(19, 15), col = plots$PALETTE[c("red", "blue")], legend = c("before", "after weighting"))
}, width = 12, height = 4.4)

#' **What you see.** Left: for almost every propensity there are patients on both sides. Right: the large
#' differences in age and smoking disappear after weighting.
#'
#' Balance can only be checked for what was *measured*. And the left picture shows overlap, nothing more. Austin (2009) points out that comparing the
#' distributions of the propensity score does not tell whether its model is right. Use the balance for that.
#'
#' If there is little overlap, do not trust any of the three methods. Ask a narrower question, about the patients for whom both
#' choices were really possible.
#'

#' ## 7. How much goes through the mediator?
#'
#' Sometimes the path itself is the question. A drug changes the outcome. How much of that goes through the
#' number of T cells? The total effect splits into two parts (eqs. (32.6)-(32.7)):
#'
#' $$\text{total} = \text{direct} + \text{indirect}$$
#'
#' In [linear models](../../../docs/terms/linear-regression.md) without [interaction](../../../docs/terms/interaction.md) the parts are easy. Let the drug change the mediator by $a$, and the mediator change the
#' outcome by $b$. Then the indirect part is $a \cdot b$. The direct part is the
#' coefficient of the drug when the mediator is in the model.
#'
#' There is a catch. A coin can decide who gets the drug, but no coin decides who has many T cells. Something else, say an
#' infection, may change both the T cells and the outcome. We simulate a *[randomised](../../../docs/terms/randomisation.md)* trial with and without such a hidden cause.
#' The truth is: direct 1, indirect 0.8 x 1.5 = 1.2.
#'

#+ mediation
n <- 20000
one_trial <- function(strength) {
  infection <- stats::rnorm(n)
  trial <- data.frame(A = sample(rep(0:1, each = n / 2)))                                     # randomised
  trial$M <- 0.8 * trial$A + strength * infection + stats::rnorm(n)
  trial$Y <- 1 * trial$A + 1.5 * trial$M + strength * infection + stats::rnorm(n)
  a <- stats::coef(stats::lm(M ~ A, trial))[["A"]]
  with_mediator <- stats::coef(stats::lm(Y ~ A + M, trial))
  data.frame(total = stats::coef(stats::lm(Y ~ A, trial))[["A"]], direct = with_mediator[["A"]], indirect_a_x_b = a * with_mediator[["M"]])
}
course$show_table(rbind("no hidden cause" = one_trial(0), "hidden cause of T cells and outcome" = one_trial(1), truth = c(2.2, 1, 1.2)), digits = 2)

#' **What you see.** The total effect is right both times, because the drug was randomised. With the hidden cause the
#' split is wrong: too much is given to the T cells, too little to the direct path.
#'
#' So a randomised trial does not make a mediation analysis safe. Richiardi et al. (2013) review this and
#' two more sources of error. Module 56 shows how to give such an estimate an interval.
#'

#' ## 8. What about causes that nobody measured?
#'
#' All methods of sections 3 to 6 assume that every confounder was measured. This cannot be tested. But we can ask: how strong would a hidden
#' confounder have to be to explain our result completely? The answer is the **E-value** (VanderWeele and Ding 2017). For a risk ratio
#' RR above 1 (eq. (32.8)):
#'
#' $$\text{E-value} = \mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR} - 1)}$$
#'
#' The hidden cause would need a risk ratio of at least this size with the treatment *and* with the outcome. For a risk ratio below 1, take 1/RR first.
#'

#+ e_value_function
# Saved in the course library as biostat/causal.R
# Strength (risk ratio) that a hidden confounder needs with both treatment and outcome to explain everything.
e_value <- function(risk_ratio) {
  risk_ratio <- pmax(risk_ratio, 1 / risk_ratio)                          # turn a protective effect round
  risk_ratio + sqrt(risk_ratio * (risk_ratio - 1))
}

#' ### Example 3: A weak and a strong finding
#'
#' **Goal.** Study 1 finds a risk ratio of 1.2, study 2 finds 3, and study 3 finds 0.5. Which is the easiest to explain
#' by a hidden confounder?
#'

#+ example_3
causal <- course$library("causal")

for (risk_ratio in c(1.2, 3, 0.5)) cat(sprintf("risk ratio %.1f: E-value %.2f\n", risk_ratio, causal$e_value(risk_ratio)))

#' **What you see.** For the first study a hidden cause with risk ratios of 1.69 is enough. For the second it
#' would need 5.45.
#'
#' **Why.** Many things (age, smoking, income) reach 1.7. Few reach 5.5. The third study gives 3.41, the same as a
#' risk ratio of 2 would. The E-value says how strong a hidden cause must be. It does not say whether there is one.
#'

#' ## 9. Think of the trial you would have liked to run
#'
#' Hernan and Robins (2016) recommend to describe first the randomised trial that would answer the question, and then to copy
#' it with the data you have. Who could take part? What exactly is the treatment, and against what? When does the
#' clock start? What is the outcome? A question that does not fit into such a plan is
#' often not clear enough for any analysis.
#'
#' | Situation | Do this |
#' |---|---|
#' | before any analysis | draw the causal diagram and write down the trial you copy |
#' | the variable causes treatment and outcome | adjust for it |
#' | the variable lies between treatment and outcome | leave it out for the total effect |
#' | the variable is an effect of treatment and outcome | never adjust, never select on it |
#' | your samples passed a filter | ask what decides who passes |
#' | many confounders | weighting or AIPW; check overlap and balance |
#' | the question is "through what?" | mediation, with the hidden-cause problem stated |
#' | confounders may be missing | say so, and give the E-value |
#' | [batch effects](../../../docs/terms/batch-effect.md) | they are confounders: put the batch into the drawing (Module 19) |
#'

#' ## What to take away
#'
#' 1. The causal drawing decides what to adjust for. The data and the p-values cannot.
#' 2. Confounders repair, mediators change the question, colliders do damage.
#' 3. Choosing samples is a form of adjusting.
#' 4. Standardisation and weighting answer the same question with different models. AIPW needs only one of them
#'    to be right.
#' 5. Check overlap and balance before you look at the effect.
#' 6. A randomised drug does not make its mediators randomised.
#' 7. No method repairs a confounder that nobody measured. Say how strong it would have to be.
#'
#' ## Sources
#'
#' - Austin PC (2009). Balance diagnostics for comparing the distribution of baseline covariates between treatment groups in propensity-score matched samples. *Statistics in Medicine* 28(25):3083-3107. [doi](https://doi.org/10.1002/sim.3697)
#' - Austin PC, Stuart EA (2015). Moving towards best practice when using inverse probability of treatment weighting (IPTW) using the propensity score to estimate causal treatment effects in observational studies. *Statistics in Medicine* 34(28):3661-3679. [doi](https://doi.org/10.1002/sim.6607)
#' - Funk MJ, et al. (2011). Doubly robust estimation of causal effects. *American Journal of Epidemiology* 173(7):761-767. [doi](https://doi.org/10.1093/aje/kwq439)
#' - Greenland S, Pearl J, Robins JM (1999). Causal diagrams for epidemiologic research. *Epidemiology* 10(1):37-48. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9888278/)
#' - Griffith GJ, et al. (2020). Collider bias undermines our understanding of COVID-19 disease risk and severity. *Nature Communications* 11:5749. [doi](https://doi.org/10.1038/s41467-020-19478-2)
#' - Hernan MA, Robins JM (2016). Using big data to emulate a target trial when a randomized trial is not available. *American Journal of Epidemiology* 183(8):758-764. [doi](https://doi.org/10.1093/aje/kwv254)
#' - Hernandez-Diaz S, Schisterman EF, Hernan MA (2006). The birth weight "paradox" uncovered? *American Journal of Epidemiology* 164(11):1115-1120. [doi](https://doi.org/10.1093/aje/kwj275)
#' - Richiardi L, Bellocco R, Zugna D (2013). Mediation analysis in epidemiology: methods, interpretation and bias. *International Journal of Epidemiology* 42(5):1511-1519. [doi](https://doi.org/10.1093/ije/dyt127)
#' - Schisterman EF, Cole SR, Platt RW (2009). Overadjustment bias and unnecessary adjustment in epidemiologic studies. *Epidemiology* 20(4):488-495. [doi](https://doi.org/10.1097/EDE.0b013e3181a819a1)
#' - VanderWeele TJ, Ding P (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine* 167(4):268-274. [doi](https://doi.org/10.7326/M16-2607)
#' - Westreich D, Greenland S (2013). The table 2 fallacy: presenting and interpreting confounder and modifier coefficients. *American Journal of Epidemiology* 177(4):292-298. [doi](https://doi.org/10.1093/aje/kws412)
#'
#' **Next:** [Module 33 Bayesian reasoning and shrinkage](33_bayesian_and_shrinkage.nb.html).
#'
