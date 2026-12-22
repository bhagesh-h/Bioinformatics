#' ---
#' title: "Case study 3 - Audit a biomarker classifier"
#' output: html_notebook
#' ---
#'

#' # Case study 3: Audit a biomarker classifier
#'
#' **Curriculum link:** Topics 18, 21, 31
#' ([Topic 31](../../../docs/topics/topic-31-statistical-learning-and-biomarker-prediction.md))
#' **Core modules used:** 14, 18, 31
#'
#' **Reading order:** step 40 of 72, about 30 minutes.
#' **Next:** [C4 A causal question](C4_causal_question.nb.html).
#'
#' **Where this fits.** C3 audits a published-style prediction claim, using
#' Module 31. Patients from one hospital are alike, as cells from one donor are
#' in Module 14, and the split into folds must respect that.
#'
#' ## The brief
#'
#' A group reports a 40-gene signature that predicts treatment response with a
#' very high [cross-validated](../../../docs/terms/cross-validation.md) [AUC](../../../docs/terms/auc.md) in 200 patients from 4 hospitals. Their
#' pipeline, paraphrased:
#'
#' > 1. Standardise all 2,000 genes across the full cohort.
#' > 2. Keep the 40 genes most associated with response ([t-test](../../../docs/terms/t-test.md) on all patients).
#' > 3. Fit a classifier on those 40 genes.
#' > 4. Report 10-fold cross-validated AUC.
#'
#' Hidden in this: gene selection before splitting (the big leak), and random
#' folds that put patients from the same hospital in training and test, while
#' hospitals differ in both expression and response rate. Also missing: a
#' clinical baseline (stage and age) to beat.
#'
#' ## Setup: data and tools
#'
#' **What this cell does.** Simulates 200 patients from 4 sites. Response
#' depends on stage, age, site and weakly on 3 genes; each site shifts every
#' gene. Defines AUC, a nearest-centroid classifier with top-$k$ gene selection
#' (as in Module 31) and a cross-validation function that can select genes
#' inside or outside the folds. **Output:** a summary table.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "LICENSE")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("C3_prediction_audit")
set.seed(303)
n <- 200; P <- 2000
site <- sample(1:4, n, replace = TRUE); stage <- sample(1:3, n, replace = TRUE); age <- rnorm(n, 60, 10)
X <- matrix(rnorm(n * P), n) + matrix(rnorm(4 * P, 0, 0.5), 4)[site, ]
logit <- -2.2 + 0.7 * stage + 0.03 * (age - 60) + c(-0.8, -0.3, 0.3, 0.8)[site] + 0.4 * rowSums(X[, 1:3]) / sqrt(3)
y <- rbinom(n, 1, plogis(logit))
auc <- function(s, y_) { r <- rank(s); n1 <- sum(y_); (sum(r[y_ == 1]) - n1 * (n1 + 1) / 2) / (n1 * (length(y_) - n1)) }
col_var <- function(M) colSums(sweep(M, 2, colMeans(M))^2) / (nrow(M) - 1)
top_genes <- function(X_, y_, k) { a <- X_[y_ == 1, ]; b <- X_[y_ == 0, ]
  t_ <- (colMeans(a) - colMeans(b)) / sqrt(col_var(a) / nrow(a) + col_var(b) / nrow(b)); order(-abs(t_))[1:k] }
centroid_score <- function(Xtr, ytr, Xte, genes) {
  m1 <- colMeans(Xtr[ytr == 1, genes, drop = FALSE]); m0 <- colMeans(Xtr[ytr == 0, genes, drop = FALSE])
  drop(sweep(Xte[, genes, drop = FALSE], 2, (m1 + m0) / 2) %*% (m1 - m0))
}
cv_auc <- function(fold, select_inside = TRUE, k = 40) {
  s <- numeric(n); genes_all <- top_genes(X, y, k)
  for (f in unique(fold)) { te <- fold == f
    genes <- if (select_inside) top_genes(X[!te, ], y[!te], k) else genes_all
    s[te] <- centroid_score(X[!te, ], y[!te], X[te, , drop = FALSE], genes) }
  auc(s, y)
}
random_fold <- sample(rep(1:10, length.out = n))
show_table(rbind(patients = tabulate(site, 4), responders = tapply(y, factor(site, 1:4), sum)))

#' ## Step 1: Reproduce their number
#'
#' **Goal.** Run the reported pipeline: 10 random folds, with the 40 genes
#' selected once on **all** patients.

#+ q1
auc_reported <- cv_auc(random_fold, select_inside = FALSE)
cat(sprintf("reported pipeline: CV AUC = %.3f\n", auc_reported))

#' **What you see.** An impressive AUC, above 0.8.
#'
#' **Why.** The 40 genes were chosen because they separated responders
#' from non-responders in these very patients, including every test fold.
#' Ambroise and McLachlan (2002) showed this for published cancer signatures:
#' with the selection inside the cross-validation, error rates that had looked
#' like zero were not.
#'
#' ## Step 2: Fix the leaks one at a time
#'
#' **What this cell does.** Computes the CV AUC (averaged over 5 fold
#' assignments) for: the reported pipeline; selection inside the folds; and
#' selection inside folds with leave-one-site-out folds. **Output:** a figure.

#+ q2plot
avg <- function(fn, reps = 5) mean(replicate(reps, fn(sample(rep(1:10, length.out = n)))))
steps <- c("reported\n(select on all)" = avg(function(f) cv_auc(f, FALSE)), "select inside\nfolds" = avg(function(f) cv_auc(f, TRUE)),
           "select inside +\nleave-site-out" = cv_auc(site, TRUE))
show_plot("leak_steps", function() {
  mids <- barplot(steps, col = COL[c("red", "orange", "blue")], ylim = c(0, 1), ylab = "cross-validated AUC", main = "Each fix removes optimism", axisnames = FALSE)
  axis(1, at = mids, labels = names(steps), tick = FALSE, padj = 0.5)
  abline(h = 0.5, lty = 2)
}, width = 6.5, height = 3.8)

#' **Goal.** Compute how many AUC points each fix removed.

#+ q2
cat(sprintf("selection leak: %.3f;  site leak: %.3f\n", steps[1] - steps[2], steps[2] - steps[3]))

#' **What you see.** Each fix lowers the AUC, and after both it is near 0.5.
#' How the loss splits between the two leaks depends on the simulated patients:
#' the Python and R versions of this page draw different patients and split it
#' differently. So fix both leaks; do not guess which one matters.
#'
#' **Why.** Every step that looks at the outcome must be repeated inside
#' each fold (Varma and Simon 2006). Leaks like this are common: Kapoor and
#' Narayanan (2023) found them in 17 fields, affecting 294 papers. Site [leakage](../../../docs/terms/data-leakage.md) matters when hospitals differ in both the features and the
#' outcome: a model can then partly recognise the hospital.
#'
#' ## Step 3: The clinical baseline
#'
#' **What this cell does.** Fits a [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) on stage and age, with
#' leave-site-out folds, and compares its AUC with the honest gene AUC. The
#' [design matrix](../../../docs/terms/design-matrix.md) has an intercept and the two clinical variables. **Output:** two
#' AUCs.

#+ q3
s_clin <- numeric(n)
for (f in 1:4) { te <- site == f
  fit <- glm(y ~ stage + age, family = binomial, subset = !te); s_clin[te] <- predict(fit, data.frame(stage, age)[te, ]) }
auc_clin <- auc(s_clin, y)
cat(sprintf("clinical baseline AUC = %.3f;  honest gene AUC = %.3f\n", auc_clin, steps[3]))

#' **What you see.** The honest gene AUC is just below 0.5: in a new hospital
#' the signature is no better than a coin toss. Stage and age do slightly
#' better, but they are not far from 0.5 either.
#'
#' **Why.** A signature is useful only if it adds to what is already
#' known. This one adds nothing to two variables that are in every patient file.
#'
#' ## Step 4: How many samples are there per predictor?
#'
#' **Goal.** Events per variable (eq. (31.12a)): the smaller class
#' divided by the number of candidate predictors (all 2,000 genes were
#' candidates).

#+ q4
epv <- min(sum(y), n - sum(y)) / P
cat(sprintf("EPV = %.3f\n", epv))

#' **What you see.** Well below 1: there are far more candidate genes than
#' patients in the smaller class. With so many candidates, some genes separate
#' the groups by luck alone, and step 1 shows what choosing them does.
#'
#' **Why.** EPV counts candidates, not the survivors of selection;
#' selecting 40 from 2,000 uses up the [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) of all 2,000.
#'
#' ## The audit, in four sentences
#'
#' 1. The reported AUC comes from two leaks: genes selected on the test patients,
#'    and test patients from hospitals the model had already seen.
#' 2. With selection inside the folds and hospitals held out, the signature is
#'    no better than chance.
#' 3. It does not beat stage and age.
#' 4. An external cohort, a pre-specified pipeline and a clinical baseline are
#'    the minimum before any claim.
#'
#' ## Sources
#'
#' - Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of microarray gene-expression data. *PNAS* 99(10):6562-6566. [doi](https://doi.org/10.1073/pnas.102102699)
#' - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
#' - Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics* 7:91. [doi](https://doi.org/10.1186/1471-2105-7-91)
#'
#' **Next:** [C4](C4_causal_question.nb.html).
