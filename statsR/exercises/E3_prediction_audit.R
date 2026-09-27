#' ---
#' title: "Exercise 3 - Audit a biomarker classifier"
#' output: html_notebook
#' ---
#'

#' # Exercise 3: Audit a biomarker classifier
#'
#' **Curriculum link:** `stats.md` -> Topics 18, 21, 31
#' ([Topic 31](../../../stats.md#topic-31-statistical-learning-and-biomarker-prediction))
#' **Core modules used:** 18, 21, 31, 28b
#'
#' **Next:** [E4 A causal question](E4_causal_question.nb.html).
#'
#' **Where this fits.** E3 audits a published-style prediction claim, using
#' Module 31 and the donor and site logic of Applied 21.
#'
#' ## The brief
#'
#' A group reports a 40-gene signature that predicts treatment response with a
#' very high [cross-validated](../../../glossary.md#cross-validation) [AUC](../../../glossary.md#auc) in 200 patients from 4 hospitals. Their
#' pipeline, paraphrased:
#'
#' > 1. Standardise all 2,000 genes across the full cohort.
#' > 2. Keep the 40 genes most associated with response ([t-test](../../../glossary.md#t-test) on all patients).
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
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("E3_prediction_audit")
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

#' ## Q1: Reproduce their number
#'
#' **Your task.** Run the reported pipeline: 10 random folds, with the 40 genes
#' selected once on **all** patients.
#'
#' **What you should see.** An impressive AUC (around 0.9 or more).

#+ q1
exercise({
  auc_reported <- cv_auc(random_fold, select_inside = .___)
  cat(sprintf("reported pipeline: CV AUC = %.3f\n", auc_reported))
})
## SOLUTION (uncomment to check)
# auc_reported <- cv_auc(random_fold, select_inside = FALSE)
# cat(sprintf("reported pipeline: CV AUC = %.3f\n", auc_reported))

#' **Explanation.** The 40 genes were chosen because they separated responders
#' from non-responders in these very patients, including every test fold.
#'
#' ## Q2: Fix the leaks one at a time
#'
#' **What this cell does.** Computes the CV AUC (averaged over 5 fold
#' assignments) for: the reported pipeline; selection inside the folds; and
#' selection inside folds with leave-one-site-out folds. **Output:** a figure.

#+ q2plot
avg <- function(fn, reps = 5) mean(replicate(reps, fn(sample(rep(1:10, length.out = n)))))
steps <- c("reported\n(select on all)" = avg(function(f) cv_auc(f, FALSE)), "select inside\nfolds" = avg(function(f) cv_auc(f, TRUE)),
           "select inside +\nleave-site-out" = cv_auc(site, TRUE))
show_plot("leak_steps", function() {
  barplot(steps, col = COL[c("red", "orange", "blue")], ylim = c(0, 1), ylab = "cross-validated AUC", main = "Each fix removes optimism", padj = 0.5)
  abline(h = 0.5, lty = 2)
}, width = 6.5, height = 3.8)

#' **Your task.** Compute how many AUC points each fix removed.
#'
#' **What you should see.** Most of the optimism disappears when selection
#' moves inside the folds; leave-site-out removes a little more.

#+ q2
exercise({
  cat(sprintf("selection leak: %.3f;  site leak: %.3f\n", steps[1] - steps[2], steps[2] - .___))
})
## SOLUTION (uncomment to check)
# cat(sprintf("selection leak: %.3f;  site leak: %.3f\n", steps[1] - steps[2], steps[2] - steps[3]))

#' **Explanation.** Selection outside the loop is almost always the dominant
#' leak. Site [leakage](../../../glossary.md#data-leakage) matters when hospitals differ in both the features and the
#' outcome: a model can then partly recognise the hospital.
#'
#' ## Q3: The clinical baseline
#'
#' **What this cell does.** Nothing yet: you fit a [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio) on
#' stage and age, with leave-site-out folds.
#'
#' **Your task.** Complete the [design matrix](../../../glossary.md#design-matrix) with the two clinical variables.
#'
#' **What you should see.** A clinical AUC comparable to, or better than, the
#' honest gene AUC.

#+ q3
exercise({
  s_clin <- numeric(n)
  for (f in 1:4) { te <- site == f
    fit <- glm(y ~ stage + .___, family = binomial, subset = !te); s_clin[te] <- predict(fit, data.frame(stage, age)[te, ]) }
  auc_clin <- auc(s_clin, y)
  cat(sprintf("clinical baseline AUC = %.3f;  honest gene AUC = %.3f\n", auc_clin, steps[3]))
})
## SOLUTION (uncomment to check)
# s_clin <- numeric(n)
# for (f in 1:4) { te <- site == f
#   fit <- glm(y ~ stage + age, family = binomial, subset = !te); s_clin[te] <- predict(fit, data.frame(stage, age)[te, ]) }
# auc_clin <- auc(s_clin, y)
# cat(sprintf("clinical baseline AUC = %.3f;  honest gene AUC = %.3f\n", auc_clin, steps[3]))

#' **Explanation.** A signature is useful only if it adds to what is already
#' known. Here the honest gene AUC is modest and the clinical variables alone do
#' about as well or better.
#'
#' ## Q4: How many samples are there per predictor?
#'
#' **Your task.** Events per variable (eq. (31.12a)): the smaller class
#' divided by the number of candidate predictors (all 2,000 genes were
#' candidates).
#'
#' **What you should see.** Well below 1: a regime where discovering a reliable
#' 40-gene signature is not possible.

#+ q4
exercise({
  epv <- min(sum(y), n - sum(y)) / .___
  cat(sprintf("EPV = %.3f\n", epv))
})
## SOLUTION (uncomment to check)
# epv <- min(sum(y), n - sum(y)) / P
# cat(sprintf("EPV = %.3f\n", epv))

#' **Explanation.** EPV counts candidates, not the survivors of selection;
#' selecting 40 from 2,000 uses up the [degrees of freedom](../../../glossary.md#degrees-of-freedom) of all 2,000.
#'
#' ## The audit, in four sentences
#'
#' 1. The reported AUC comes mostly from selecting genes on the test patients.
#' 2. With selection inside the folds and hospitals held out, performance is
#'    modest.
#' 3. The signature does not clearly beat stage and age.
#' 4. An external cohort, a pre-specified pipeline and a clinical baseline are
#'    the minimum before any claim.
#'
#' **Next:** [E4](E4_causal_question.nb.html).
