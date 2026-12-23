#' ---
#' title: "Case study 3 - Audit a biomarker classifier"
#' output: html_notebook
#' ---
#'

#' # Case study 3: Audit a biomarker classifier
#'
#' **Curriculum link:** Topics 18, 21, 31
#' ([Topic 31](../../../docs/topics/topic-31-statistical-learning-and-biomarker-prediction.md))
#' **Core modules used:** 14 (groups of similar patients), 31 (prediction).
#'
#' **Reading order:** step 40 of 74, about 30 minutes.
#' **Next:** [C4 A causal question](C4_causal_question.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 31 showed how to test a prediction: only with people whom the model has never seen. Module 34 gave us a check for a whole pipeline: it must find nothing when there is nothing. Now we use both on a claim that looks very good.
#'
#' **The claim.** A group writes:
#'
#' > *"We found a signature of 40 genes that predicts who will respond to the treatment. In 200 patients from 4 hospitals, the [cross-validated](../../../docs/terms/cross-validation.md) [AUC](../../../docs/terms/auc.md) is 0.85."*
#'
#' In the methods section we find four steps:
#'
#' 1. Measure 2,000 genes in all patients.
#' 2. Keep the 40 genes that differ most between responders and the others, **using all patients**.
#' 3. Make 10 random folds. Train on 9, test on 1, and so on.
#' 4. Report the AUC.
#'
#' **Why be careful?** Wong et al. (2021) tested a program that warns of sepsis, a dangerous reaction to an infection. It was in use at hundreds of hospitals. In their own hospital the AUC was only 0.63, and the program missed 67% of the patients with sepsis. A model must prove itself in new places.
#'

#' ## What you will learn
#'
#' | Question of the audit | Tool |
#' |---|---|
#' | Did the test patients help to build the model? | choose the genes inside the folds |
#' | Are the test patients really new? | leave out whole hospitals |
#' | Does the pipeline find something in nothing? | shuffle the outcome |
#' | Is it better than what the doctor knows already? | a simple model with stage and age |
#' | How do I report it? | a short audit |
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
prediction <- course$library("prediction")
plots <- course$library("plots")

course$setup("C3_prediction_audit")
set.seed(3)

#' ## 1. Repeat the claim
#'
#' We make data like those of the group. The hospitals differ: each measures the genes a little differently, and in some hospitals more patients respond. Whether a patient responds depends on the stage of the disease, the age and the hospital.
#'

#+ claim
# Patients from four hospitals: gene table X, response y, hospital, and stage and age.
make_study <- function(n = 200, genes = 2000) {
  hospital <- rep(1:4, length.out = n)
  stage <- sample(1:4, n, replace = TRUE)
  age <- stats::rnorm(n, 60, 10)
  shift <- matrix(stats::rnorm(4 * genes, 0, 0.5), 4)
  X <- matrix(stats::rnorm(n * genes), n) + shift[hospital, ]                               # each hospital shifts each gene a little
  score <- c(-1.5, -0.5, 0.5, 1.5)[hospital] + 0.9 * (stage - 2.5) + 0.05 * (age - 60)
  list(X = X, y = stats::rbinom(n, 1, stats::plogis(score)), hospital = hospital, clinical = cbind(stage, age))
}

study <- make_study()
print(data.frame(patients = tabulate(study$hospital), responders = as.vector(tapply(study$y, study$hospital, sum)), row.names = paste("hospital", LETTERS[1:4])))

random_folds <- function(n) sample(rep(1:10, length.out = n))
reported_pipeline <- function(X, y) {
  best <- prediction$rank_genes(X, y)                                                       # chosen with ALL patients
  prediction$cross_validated_auc(X, y, random_folds(length(y)), 40, genes_chosen_before = best)
}

cat(sprintf("\nthe pipeline of the group: AUC = %.2f\n", reported_pipeline(study$X, study$y)))

#' **What you see.** We get about the same AUC as the group. An AUC of 0.5 is guessing, 1 is perfect, so this looks very good.
#'
#' Did you notice something in the code? The response depends on the stage, the age and the hospital. **It does not depend on any gene.** The signature cannot know anything about the disease. So where does the AUC come from?
#'

#' ## 2. First leak: the genes were chosen with the test patients
#'
#' Among 2,000 genes, some differ between the two groups by chance. Step 2 collects exactly those, *in all patients*, also in those who are used for the test later. The test patients helped to choose the genes, so the test is not fair.
#'
#' The clearest proof is the check from Module 34. We **shuffle the response**. Now nothing can be predicted, and an honest pipeline must give 0.5.
#'

#+ shuffled_response
genes_inside <- function(X, y) prediction$cross_validated_auc(X, y, random_folds(length(y)), 40)      # chosen again in every fold

shuffled <- t(replicate(50, { wrong <- sample(study$y); c(reported_pipeline(study$X, wrong), genes_inside(study$X, wrong)) }))
course$show_plot("shuffled_response", function() {
  graphics::par(mar = c(4, 4, 1, 17))
  breaks <- seq(0.2, 1, 0.02)
  graphics::hist(shuffled[, 1], breaks, border = NA, col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.8), main = "", xlab = "AUC with a shuffled response (dashed: guessing)", ylab = "shuffles")
  graphics::hist(shuffled[, 2], breaks, border = NA, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.8), add = TRUE)
  graphics::abline(v = 0.5, lty = 2)
  graphics::legend(1.03, 7, xpd = TRUE, bty = "n", fill = plots$PALETTE[c("red", "blue")], border = NA, legend = c("genes chosen with all patients", "genes chosen inside the folds"))
}, width = 10, height = 3.8)
cat(sprintf("average AUC with a shuffled response: genes chosen with all patients %.2f, inside the folds %.2f\n", mean(shuffled[, 1]), mean(shuffled[, 2])))

#' **What you see.** Red: the pipeline of the group finds an AUC of more than 0.8 **in pure noise**. Blue: with the genes chosen inside each fold, the average is about 0.5, as it must be.
#'
#' This is an old and common mistake. Ambroise and McLachlan (2002) showed it with published cancer data. Kapoor and Narayanan (2023) collected reviews from 17 fields of science, and found leaks of different kinds in 294 papers.
#'
#' The rule: **everything that looks at the outcome belongs inside the fold.** Varma and Simon (2006) show the same for choosing the settings of a model.
#'

#' ## 3. Second leak: the test patients come from known hospitals
#'
#' Now we use the true response again, with the genes chosen inside the folds.
#'

#+ inside
cat(sprintf("genes chosen inside the folds: AUC = %.2f\n", genes_inside(study$X, study$y)))

#' **What you see.** Lower, but clearly better than guessing. And still no gene matters! This pipeline passed the shuffle check, so the check did not warn us of the second leak.
#'
#' **Why?** The model has learned to recognise the **hospital**. Each hospital leaves a trace in the genes, and in hospital D most patients respond. So "looks like hospital D" is a good guess for "will respond". With random folds, each test patient has colleagues from the same hospital in the training data. In a new hospital, this knowledge is worth nothing.
#'
#' The honest question is: how good is the model in a hospital that it has never seen? So we leave out **one whole hospital** at a time, train on the other three, and compute the AUC inside the hospital that was left out.
#'

#+ new_hospital
# Average AUC inside a hospital that was not used for training. score_for(train, test) gives the scores.
new_hospital <- function(score_for, y, hospital) {
  mean(sapply(unique(hospital), function(h) prediction$auc(score_for(hospital != h, hospital == h), y[hospital == h])))
}

signature <- function(X, y) function(train, test) {
  prediction$centroid_score(X[train, ], y[train], X[test, ], prediction$rank_genes(X[train, ], y[train])[1:40])
}

cat(sprintf("in a new hospital: AUC = %.2f\n", new_hospital(signature(study$X, study$y), study$y, study$hospital)))

#' **What you see.** Close to 0.5: guessing.
#'
#' ### Example 1: Is this only our one data set?
#'
#' **Goal.** 200 patients are few, and one AUC is uncertain. We make 30 new studies, and compute the three numbers in each.
#'

#+ each_fix
clinical_model <- function(clinical, y) function(train, test) {
  design <- cbind(1, clinical)
  as.vector(design[test, ] %*% stats::lm.fit(design[train, ], y[train])$coefficients)
}

many <- t(replicate(30, {
  s <- make_study()
  c(reported_pipeline(s$X, s$y), genes_inside(s$X, s$y), new_hospital(signature(s$X, s$y), s$y, s$hospital), new_hospital(clinical_model(s$clinical, s$y), s$y, s$hospital))
}))

course$show_plot("each_fix", function() {
  graphics::par(mar = c(4, 15, 1, 6))
  graphics::plot(NA, xlim = c(0.3, 1), ylim = c(4.4, 0.6), yaxt = "n", ylab = "", xlab = "AUC, one dot for each study (dashed: guessing)")
  for (row in 1:4) graphics::points(many[, row], row + stats::runif(30, -0.18, 0.18), pch = 19, cex = 0.7, col = plots$PALETTE[[c("red", "orange", "blue", "green")[row]]])
  graphics::abline(v = 0.5, lty = 2)
  graphics::axis(2, 1:4, c("as reported", "genes chosen inside the folds", "and tested in a new hospital", "only stage and age, new hospital"), las = 1)
  graphics::axis(4, 1:4, sprintf("mean %.2f", colMeans(many)), las = 1, tick = FALSE)
}, width = 9, height = 3.8)

#' **What you see.** Look at the first three rows. Each repair takes something away, and in the end nothing is left. A single study can still give 0.6 or 0.4 by chance. That is why a small test set proves little, in both directions.
#'

#' ## 4. Is it better than what the doctor knows already?
#'
#' The claim does not mention stage and age, but every doctor knows them. A signature is useful only if it adds something. So a **simple model with stage and age** belongs in every such paper. (We use a [linear model](../../../docs/terms/linear-regression.md) of the 0/1 response. For the *order* of the patients, which is all that the AUC needs, this is enough here.)
#'
#' **What you see** in the last row of the figure: stage and age alone reach an AUC of nearly 0.8 in a new hospital. The 40 genes, for which 2,000 were measured, reach 0.5.
#'

#' ## 5. How it should have been done
#'
#' | Step | As reported | Better |
#' |---|---|---|
#' | choose genes | with all patients | inside each training part |
#' | test | random folds | leave out whole hospitals, then a new study |
#' | compare | with guessing | with stage and age |
#' | check | none | shuffle the outcome: is the AUC 0.5? |
#' | report | one AUC | AUC with an interval, [calibration](../../../docs/terms/calibration.md), all steps |
#'
#' For the report there is a checklist: TRIPOD+AI (Collins et al. 2024) lists 27 items that a paper about a prediction model should contain.
#'
#' **The audit in a few sentences:**
#'
#' > *The AUC of 0.85 cannot be trusted. The genes were chosen with all patients, also with the test patients. With a shuffled response the same pipeline still gives more than 0.8. In addition, test and training patients come from the same hospitals, and the model partly recognises the hospital. After both repairs the signature is no better than guessing. Stage and age alone are clearly better. We advise to repeat the analysis with the genes chosen inside the folds and whole hospitals left out, and to test the final model in a new study.*
#'

#' ## What to take away
#'
#' 1. A very good AUC is a reason to look for a leak.
#' 2. Ask of each step: did it see the outcome of the test patients?
#' 3. Ask of the test patients: are they as new as the patients for whom the model is meant?
#' 4. Shuffle the outcome and run the *whole* pipeline. It must give 0.5. This finds the first kind of leak, but not the second.
#' 5. Compare with the simple things that are already known.
#'
#' ## Sources
#'
#' - Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of microarray gene-expression data. *PNAS* 99(10):6562-6566. [doi](https://doi.org/10.1073/pnas.102102699)
#' - Collins GS, et al. (2024). TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ* 385:e078378. [doi](https://doi.org/10.1136/bmj-2023-078378)
#' - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
#' - Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics* 7:91. [doi](https://doi.org/10.1186/1471-2105-7-91)
#' - Wong A, et al. (2021). External validation of a widely implemented proprietary sepsis prediction model in hospitalized patients. *JAMA Internal Medicine* 181(8):1065-1070. [doi](https://doi.org/10.1001/jamainternmed.2021.2626)
#'
#' **Next:** [C4 A causal question](C4_causal_question.nb.html).
#'
