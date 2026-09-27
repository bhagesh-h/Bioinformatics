#' ---
#' title: "Applied 46 - Model interpretation and pretrained models"
#' output: html_notebook
#' ---
#'

#' # Applied 46: Model interpretation and pretrained models
#'
#' **Curriculum link:** `stats.md` -> Topic 46, equations (46.1)-(46.3)
#' ([Topic 46](../../../stats.md#topic-46-model-interpretation-and-pretrained-models))
#' **Core modules used:** 19 (batch), 31 (validation), 39 (uncertainty), 21 (units)
#'
#' **Next:** the exercises, starting with [E1 Design audit](../exercises/E1_design_audit.nb.html).
#'
#' **The question.** The model predicts well. What is it using, and can the
#' explanation be believed?
#'
#' **The claim to keep in mind.** An explanation describes the **model**, not
#' the biology.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [permutation](../../../glossary.md#permutation-test) importance, eq. (46.1) | shuffling one column of the test set |
#' | correlated features split the credit; stability of rankings | [bootstrap](../../../glossary.md#bootstrap) refits |
#' | permutation leaves the data manifold | [scatter plots](../../../glossary.md#scatter-plot) |
#' | Shapley values and additivity, eq. (46.2)-(46.3) | enumerating feature subsets |
#' | explanations that are about batch | [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio); [AUC](../../../glossary.md#auc) on an external batch |
#'
#' **Where this fits.** The prediction story of Module 31 ends with
#' interpretation: what a model is using, why explanations can mislead, and how
#' to judge pretrained models. The exercises (E1-E4) then combine the whole
#' course.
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

course_setup("46_interpretation_and_foundation_models")
set.seed(46)

#' ## 1. Permutation importance, and what a copy does to it
#'
#' Eq. (46.1): $\text{PI}_j = \mathbb E[L(y,\hat f(x^{(j\text{-perm})}))] - \mathbb E[L(y,\hat f(x))]$,
#' where $\hat f$ is the fitted model, $L$ the loss (squared error here), $x$
#' the test features and $x^{(j\text{-perm})}$ the same with column $j$ shuffled.
#'
#' **What this cell does.** Five features; the outcome is
#' $2x_1 + x_3 + 0.5x_4 + \text{noise}$; $x_2$ is a near-copy of $x_1$
#' ($r = 0.95$). Fits a [linear model](../../../glossary.md#linear-regression) on 500 training samples, computes PI on 500
#' test samples (20 shuffles each), with and without the copy in the model.
#' **Output:** a two-panel figure.

#+ permimp
make <- function(n_, cause = TRUE) {
  X_ <- matrix(rnorm(n_ * 5), n_); z <- X_[, 1]
  X_[, 2] <- 0.95 * X_[, 1] + sqrt(1 - 0.95^2) * rnorm(n_)
  if (!cause) X_[, 1] <- 0.95 * z + sqrt(1 - 0.95^2) * rnorm(n_)          # both are proxies of a hidden driver z
  list(X = X_, y = 2 * z + X_[, 3] + 0.5 * X_[, 4] + rnorm(n_))
}
fit_lm <- function(X_, y_) qr.solve(cbind(1, X_), y_)
predict_lm <- function(b, X_) drop(cbind(1, X_) %*% b)
perm_importance <- function(b, X_, y_, reps = 20) {
  base <- mean((y_ - predict_lm(b, X_))^2)
  sapply(1:ncol(X_), function(j) mean(replicate(reps, { Xp <- X_; Xp[, j] <- sample(Xp[, j]); mean((y_ - predict_lm(b, Xp))^2) })) - base)   # (46.1)
}
tr <- make(500); te <- make(500)
pi_all <- perm_importance(fit_lm(tr$X, tr$y), te$X, te$y)
keep <- c(1, 3, 4, 5); pi_nocopy <- perm_importance(fit_lm(tr$X[, keep], tr$y), te$X[, keep], te$y)
show_plot("permutation_importance", function() {
  par(mfrow = c(1, 2)); yl <- c(0, max(pi_all, pi_nocopy))
  barplot(pi_all, names.arg = paste0("x", 1:5), col = COL[c("orange", "orange", "blue", "blue", "blue")], ylim = yl,
          ylab = "permutation importance (MSE increase)", main = "With the copy x2 in the model")
  barplot(pi_nocopy, names.arg = paste0("x", keep), col = COL[c("orange", "blue", "blue", "blue")], ylim = yl, main = "Without x2")
}, width = 10, height = 3.6)

#' **What you see.** Without the copy, $x_1$ is by far the most important
#' feature. With the copy, the model splits the coefficient between $x_1$ and
#' $x_2$ and each looks much less important, although the information is the
#' same. Interpret correlated features as a group.
#'
#' ## 2. Which of two correlated features comes top?
#'
#' **What this cell does.** 200 bootstrap refits, in two worlds: (a) $x_1$ is
#' the true cause and $x_2$ a copy; (b) neither is the cause, both are noisy
#' readouts of a hidden driver. Records how often $x_1$ beats $x_2$ in
#' importance. **Output:** a figure.

#+ stability
frac <- sapply(c(TRUE, FALSE), function(cause) {
  a <- make(500, cause); b <- make(500, cause)
  mean(replicate(200, { i <- sample(500, replace = TRUE); p_ <- perm_importance(fit_lm(a$X[i, ], a$y[i]), b$X, b$y, reps = 3); p_[1] > p_[2] }))
})
names(frac) <- c("x1 is the cause", "both are proxies")
show_plot("rank_stability", function() {
  barplot(frac, col = COL[c("blue", "grey")], ylim = c(0, 1.05), ylab = "fraction of refits where x1 ranks above x2",
          main = "Rank stability depends on the unseen truth"); abline(h = 0.5, lty = 2)
}, width = 5.5, height = 3.6)

#' **What you see.** When $x_1$ is the cause it usually ranks first; when both
#' are proxies the winner is close to a coin flip. "The top gene was X" is a
#' draw from this distribution: report how often each feature ranks in the top
#' across resamples.
#'
#' ## 3. Permutation leaves the data manifold
#'
#' **What this cell does.** Plots $x_1$ against $x_2$ in the test set before
#' and after shuffling $x_2$. **Output:** a figure.

#+ manifold
Xp <- te$X; Xp[, 2] <- sample(Xp[, 2])
show_plot("off_manifold", function() {
  par(mfrow = c(1, 2))
  plot(te$X[, 1], te$X[, 2], pch = 19, cex = 0.4, col = COL["blue"], xlab = "x1", ylab = "x2", main = "Real data: x1 and x2 agree")
  plot(Xp[, 1], Xp[, 2], pch = 19, cex = 0.4, col = COL["red"], xlab = "x1", ylab = "x2", main = "After shuffling x2: combinations never seen")
}, width = 9, height = 4)

#' **What you see.** Shuffling creates samples with high $x_1$ and low $x_2$,
#' which never occur. The importance reported is the model's behaviour in a
#' region with no data, where a flexible model can do anything.
#'
#' ## 4. Shapley values
#'
#' Eq. (46.2)-(46.3):
#'
#' $$\phi_j = \sum_{S\subseteq F\setminus\{j\}}\frac{|S|!\,(|F|-|S|-1)!}{|F|!}\big[v(S\cup\{j\}) - v(S)\big],\qquad \hat f(x) = \phi_0 + \sum_j\phi_j$$
#'
#' where $F$ is the set of features, $S$ a subset without $j$, $v(S)$ the model's
#' average prediction when the features in $S$ are fixed at this sample's values
#' and the rest are averaged over background data, and $\phi_0 = v(\emptyset)$.
#' The weight is the share of feature orderings in which exactly $S$ comes
#' before $j$.
#'
#' **What this cell does.** For a model with an [interaction](../../../glossary.md#interaction),
#' $\hat f(x) = x_1 + x_2 + 2x_1x_3$ (4 features, $x_4$ unused), computes exact
#' Shapley values for one sample by enumerating all subsets, and checks
#' additivity. **Output:** a figure.

#+ shapley
f_ <- function(X_) X_[, 1] + X_[, 2] + 2 * X_[, 1] * X_[, 3]
bg <- matrix(rnorm(300 * 4), 300); x0 <- c(1.5, -0.5, 1.0, 2.0)
v <- function(S) { Xb <- bg; if (length(S)) Xb[, S] <- matrix(x0[S], nrow(bg), length(S), byrow = TRUE); mean(f_(Xb)) }
phi <- sapply(1:4, function(j) {
  others <- setdiff(1:4, j); tot <- 0
  for (size in 0:3) {
    subs <- if (size == 0) list(integer(0)) else combn(others, size, simplify = FALSE)
    for (S in subs) tot <- tot + factorial(size) * factorial(4 - size - 1) / factorial(4) * (v(c(S, j)) - v(S))   # (46.2)
  }
  tot
})
phi0 <- v(integer(0))
show_plot("shapley", function() {
  barplot(phi, names.arg = paste0("x", 1:4), col = ifelse(phi < 0, COL["red"], COL["blue"]), ylab = "Shapley value",
          main = sprintf("phi0 %.2f + sum(phi) %.2f = %.2f;  f(x) = %.2f", phi0, sum(phi), phi0 + sum(phi), f_(matrix(x0, 1))), cex.main = 0.9)
  abline(h = 0)
}, width = 6, height = 3.6)

#' **What you see.** The values add up exactly to the prediction minus the
#' average prediction (46.3). The interaction $2x_1x_3$ is split between $x_1$
#' and $x_3$, and the unused $x_4$ gets 0. Shapley values explain the model's
#' arithmetic; they inherit every problem of correlated inputs.
#'
#' ## 5. An explanation can be entirely about batch
#'
#' **What this cell does.** 200 training samples: most cases were processed in
#' batch 2, and gene 10 responds only to batch. Genes 1-3 carry a weak real
#' disease signal. Fits a logistic regression, computes permutation importance
#' (increase in log-loss), then evaluates AUC on an external set where batch is
#' balanced across cases and controls. **Output:** a two-panel figure.

#+ batchexpl
expr <- function(n_, p_case_batch2, p_ctrl_batch2) {
  y_ <- rbinom(n_, 1, 0.5); b_ <- rbinom(n_, 1, ifelse(y_ == 1, p_case_batch2, p_ctrl_batch2))
  X_ <- matrix(rnorm(n_ * 10), n_); X_[, 1:3] <- X_[, 1:3] + 0.5 * y_; X_[, 10] <- X_[, 10] + 2.5 * b_
  list(X = X_, y = y_)
}
auc <- function(s, y_) { r <- rank(s); n1 <- sum(y_); (sum(r[y_ == 1]) - n1 * (n1 + 1) / 2) / (n1 * (length(y_) - n1)) }
trn <- expr(200, 0.9, 0.1); inn <- expr(1000, 0.9, 0.1); ext <- expr(1000, 0.5, 0.5)
lr <- glm(trn$y ~ trn$X, family = binomial); b_lr <- coef(lr)
prob <- function(X_) plogis(drop(cbind(1, X_) %*% b_lr))
logloss <- function(p_, y_) -mean(y_ * log(p_) + (1 - y_) * log(1 - p_))
base <- logloss(prob(inn$X), inn$y)
imp <- sapply(1:10, function(j) { Xp_ <- inn$X; Xp_[, j] <- sample(Xp_[, j]); logloss(prob(Xp_), inn$y) - base })
aucs <- c("same design\n(batch confounded)" = auc(prob(inn$X), inn$y), "external\n(batch balanced)" = auc(prob(ext$X), ext$y))
show_plot("batch_explanation", function() {
  par(mfrow = c(1, 2))
  barplot(imp, names.arg = paste0("g", 1:10), col = COL[c(rep("green", 3), rep("grey", 6), "red")], ylab = "importance (log-loss increase)",
          main = "Top feature: the batch gene (red)")
  barplot(aucs, col = COL[c("orange", "blue")], ylim = c(0, 1), ylab = "AUC", main = "Performance collapses when batch is balanced", padj = 0.5)
  abline(h = 0.5, lty = 2)
}, width = 10, height = 3.8)

#' **What you see.** The most important "biomarker" is the batch gene, and
#' the model's accuracy falls sharply on data where batch no longer tracks
#' disease. For pretrained ("foundation") models the same logic applies with
#' more force: check whether your test samples were in the pretraining data,
#' whether the [embedding](../../../glossary.md#embedding) separates batch or site, and whether the model beats a
#' simple baseline (a linear model on [pseudobulk](../../../glossary.md#pseudobulk)) on the same splits.
#'
#' # Problems
#'
#' ## Problem 1: A Shapley weight
#'
#' **Your task.** With $|F| = 4$ features, compute the weight
#' $|S|!(|F|-|S|-1)!/|F|!$ for a subset of size 1.
#'
#' **What you should see.** $2/24 = 0.0833$.

#+ problem1
exercise({
  F1 <- 4; S1 <- 1
  cat(sprintf("weight = %.4f\n", factorial(S1) * factorial(F1 - S1 - 1) / factorial(.___)))
})
## SOLUTION (uncomment to check)
# F1 <- 4; S1 <- 1
# cat(sprintf("weight = %.4f\n", factorial(S1) * factorial(F1 - S1 - 1) / factorial(F1)))

#' **Explanation.** Of the 24 orderings of 4 features, those where one specific
#' other feature precedes $j$ and the remaining two follow number $1!\times2! = 2$.
#'
#' ## Problem 2: Permutation importance from two losses
#'
#' **Your task.** Test [MSE](../../../glossary.md#mean-squared-error) is 1.0; after shuffling feature $j$ it averages 1.2.
#' What is $\text{PI}_j$ (eq. (46.1))?
#'
#' **What you should see.** 0.2.

#+ problem2
exercise({
  mse_base <- 1; mse_perm <- 1.2
  cat(sprintf("PI = %.1f\n", mse_perm - .___))
})
## SOLUTION (uncomment to check)
# mse_base <- 1; mse_perm <- 1.2
# cat(sprintf("PI = %.1f\n", mse_perm - mse_base))

#' **Explanation.** Importance is measured in the loss's units; always say which
#' loss and which data (test, not training).
#'
#' ## Problem 3: Shapley values of a linear model
#'
#' **Your task.** For a linear model with independent features, the Shapley
#' value is $\beta_j(x_j - \bar x_j)$. Compute it for $\beta = 2$, $x_j = 1.5$,
#' $\bar x_j = 0.5$.
#'
#' **What you should see.** 2.0.

#+ problem3
exercise({
  beta3 <- 2; xj <- 1.5; xbar <- 0.5
  cat(sprintf("phi_j = %.1f\n", beta3 * (xj - .___)))
})
## SOLUTION (uncomment to check)
# beta3 <- 2; xj <- 1.5; xbar <- 0.5
# cat(sprintf("phi_j = %.1f\n", beta3 * (xj - xbar)))

#' **Explanation.** Compare $x_2$ in section 4: $1\times(-0.5 - 0) = -0.5$,
#' exactly its Shapley value there.
#'
#' ## What to take away
#'
#' 1. Importance and Shapley values describe the model; state the method and
#'    the data they were computed on.
#' 2. Correlated features split credit; interpret groups and report ranking
#'    stability.
#' 3. Permutation evaluates the model off the data manifold.
#' 4. A top feature can be a batch proxy; validate on data where batch is
#'    balanced.
#' 5. Pretrained models must beat simple baselines on uncontaminated test data.
#'
#' **Next:** [E1 Design audit](../exercises/E1_design_audit.nb.html).
