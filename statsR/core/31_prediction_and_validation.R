#' ---
#' title: "Module 31 - Statistical learning and biomarker prediction"
#' output: html_notebook
#' ---
#'

#' # Module 31: Statistical learning and biomarker prediction
#'
#' **Curriculum link:** Topic 31, equations (31.1)-(31.12a)
#' ([Topic 31](../../../docs/topics/topic-31-statistical-learning-and-biomarker-prediction.md))
#' **Assumes:** `11`, `13`.
#' **Reading order:** step 35 of 74, about 120 minutes.
#'
#' **Next:** [Module 52 Trees, forests, embeddings and NMF](52_trees_embeddings_and_nmf.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Until now we asked questions like "is this gene different between
#' patients and controls?" and answered with an estimate and an interval. Module 17
#' ended with a warning: choose 20 genes with the help of the labels, and pure noise
#' seems to separate the groups.
#'
#' Now the question changes: **given the genes of the next person, is this person
#' ill?** This is prediction. A small [p-value](../../../docs/terms/p-value.md) is no answer to it. The only fair test
#' is a person whom the model has never seen. That sounds easy, but there are several
#' ways to break this rule without noticing. Most of this module is about them.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | error on old and on new data, eqs. (31.1)-(31.2) | `stats::poly` |
#' | [cross-validation](../../../docs/terms/cross-validation.md), eq. (31.3), and the [AUC](../../../docs/terms/auc.md), eq. (31.8) | a loop over folds |
#' | three leaks, and nested cross-validation, eq. (31.4) | keep every step inside the fold |
#' | ridge, [lasso](../../../docs/terms/lasso-and-ridge-regression.md) and elastic net, eqs. (31.5)-(31.7) | coordinate descent by hand |
#' | right order, wrong probabilities: [calibration](../../../docs/terms/calibration.md), eqs. (31.9)-(31.11) | `stats::glm` on logit(p) |
#' | is the model useful? net benefit, eq. (31.12) | |
#' | how many patients? eq. (31.12a) | |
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

course$setup("31_prediction_and_validation")
set.seed(31)

#' ## 1. Old data flatter the model
#'
#' Thirty points lie around a curve. We fit polynomials: a straight line (degree 1), a
#' parabola (degree 2) and so on. A higher degree can bend more. What we want to know
#' is the **risk**, the average error on *new* points (eq. (31.1)):
#'
#' $$R(\hat f) = \mathbb E\big[(Y - \hat f(X))^2\big]$$
#'
#' where $\hat f$ is the fitted curve and $(X, Y)$ a new point. We can measure it here,
#' because we can simulate 5,000 new points. In real life we cannot.
#'

#+ old_and_new
true_curve <- function(x) sin(2 * x)

old <- data.frame(x = stats::runif(30, 0, 3))
old$y <- true_curve(old$x) + stats::rnorm(30, 0, 0.4)
new <- data.frame(x = stats::runif(5000, min(old$x), max(old$x)))
new$y <- true_curve(new$x) + stats::rnorm(5000, 0, 0.4)

degrees <- 1:12
curves <- lapply(degrees, function(degree) stats::lm(y ~ stats::poly(x, degree), data = old))
error_old <- sapply(curves, function(fit) mean((old$y - stats::predict(fit, old))^2))
error_new <- sapply(curves, function(fit) mean((new$y - stats::predict(fit, new))^2))

course$show_plot("old_and_new", function() {
  graphics::par(mfrow = c(1, 4))
  grid <- data.frame(x = seq(min(old$x), max(old$x), length.out = 300))
  titles <- c("1" = "degree 1: too stiff", "4" = "degree 4", "12" = "degree 12: follows the noise")
  for (degree in c(1, 4, 12)) {
    graphics::plot(old$x, old$y, pch = 19, col = plots$PALETTE[["blue"]], ylim = c(-2, 2.2), xlab = "x", ylab = "y", main = titles[[as.character(degree)]])
    graphics::lines(grid$x, true_curve(grid$x), lty = 2)
    graphics::lines(grid$x, stats::predict(curves[[degree]], grid), col = plots$PALETTE[["red"]], lwd = 2)
    graphics::legend("topright", bty = "n", lty = c(2, 1), col = c("black", plots$PALETTE[["red"]]), legend = c("truth", "fitted"))
  }
  graphics::matplot(degrees, cbind(error_old, error_new), type = "o", pch = 19, lty = 1, lwd = 2, log = "y", col = plots$PALETTE[c("blue", "red")],
                    ylim = range(error_old, error_new) * c(1, 1.8), xlab = "degree", ylab = "average squared error")
  graphics::abline(h = 0.4^2, lty = 2)
  graphics::legend("topright", bty = "n", lty = c(1, 1, 2), pch = c(19, 19, NA), col = c(plots$PALETTE[c("blue", "red")], "black"),
                   legend = c("the 30 old points", "5,000 new points", "noise, cannot be predicted"))
}, width = 16, height = 4)

#' **What you see.** On the old points the error (blue) falls with every degree. On new
#' points (red) it falls first and then rises again. The curve of degree 12 runs
#' after single points. That is **[overfitting](../../../docs/terms/overfitting.md)**: it has learned the noise, and the
#' noise of new points is different.
#'
#' The error on new points has three parts (eq. (31.2)): noise that nobody can predict,
#' **[bias](../../../docs/terms/bias.md)** (the model is too stiff), and **[variance](../../../docs/terms/variance.md)** (the model would look different with 30 other points).
#' A flexible model has little bias and much variance.
#'

#' ## 2. Making "new" patients out of old ones: cross-validation
#'
#' We rarely have new patients. **Cross-validation** hides a part of the old ones. Cut
#' the patients into $K$ groups, called folds. Fit the model without fold 1 and
#' predict fold 1. Then do the same for fold 2, and so on. At the end every patient was predicted by a
#' model that had not seen them (eq. (31.3)):
#'
#' $$\widehat{\mathrm{CV}} = \frac 1K\sum_{k=1}^K\frac{1}{|F_k|}\sum_{i \in F_k} L\big(y_i, \hat f^{-k}(\mathbf x_i)\big)$$
#'
#' where $F_k$ is fold $k$, $|F_k|$ its number of patients, $\hat f^{-k}$ the model fitted
#' without fold $k$, $\mathbf x_i$ the genes of patient $i$, $y_i$ the true status, and $L$ the loss.
#'
#' To judge a score for "ill or not" we use the **AUC** (eq. (31.8)):
#'
#' $$\mathrm{AUC} = \Pr\big(s(\text{a random case}) > s(\text{a random control})\big)$$
#'
#' where $s$ is the score. 0.5 is a coin flip and 1 is perfect. It is the
#' "probability of superiority" of Module 07 under another name.
#'
#' Our model is simple on purpose. Rank the genes by a t-statistic and keep the best $k$. A
#' person gets a high score if these genes look more like the average case than the
#' average control.
#'

#+ prediction_functions
# Saved in the course library as biostat/prediction.R
# Chance that a random case (y = 1) scores higher than a random control (y = 0). A tie counts one half.
auc <- function(score, y) {
  n_cases <- as.numeric(sum(y == 1))                         # as.numeric: large counts would overflow an integer
  n_controls <- as.numeric(sum(y == 0))
  ranks <- rank(score)
  (sum(ranks[y == 1]) - n_cases * (n_cases + 1) / 2) / (n_cases * n_controls)
}

# A fold number for every sample, with cases and controls spread evenly.
stratified_folds <- function(y, n_folds) {
  fold <- integer(length(y))
  for (group in unique(y)) {
    members <- which(y == group)
    fold[members] <- sample(rep_len(seq_len(n_folds), length(members)))
  }
  fold
}

# Genes ordered by the size of Welch's t between cases and controls.
rank_genes <- function(X, y) {
  column_variance <- function(M) colSums(t(t(M) - colMeans(M))^2) / (nrow(M) - 1)
  cases <- X[y == 1, , drop = FALSE]
  controls <- X[y == 0, , drop = FALSE]
  se <- sqrt(column_variance(cases) / nrow(cases) + column_variance(controls) / nrow(controls))
  order(-abs((colMeans(cases) - colMeans(controls)) / se))
}

# High if a test sample is closer to the average case than to the average control in these genes.
centroid_score <- function(X_train, y_train, X_test, genes) {
  case <- colMeans(X_train[y_train == 1, genes, drop = FALSE])
  control <- colMeans(X_train[y_train == 0, genes, drop = FALSE])
  as.vector(t(t(X_test[, genes, drop = FALSE]) - (case + control) / 2) %*% (case - control))
}

# AUC of the centroid model. The genes are chosen inside each fold, unless they are given (a leak!).
cross_validated_auc <- function(X, y, fold, n_genes, genes_chosen_before = NULL) {
  score <- numeric(length(y))
  for (k in unique(fold)) {
    test <- fold == k
    genes <- if (is.null(genes_chosen_before)) rank_genes(X[!test, ], y[!test]) else genes_chosen_before
    score[test] <- centroid_score(X[!test, ], y[!test], X[test, , drop = FALSE], genes[seq_len(n_genes)])
  }
  auc(score, y)
}

#' ### Example 1: The AUC by counting pairs
#'
#' **Goal.** Four cases and five controls have a score. Compare every case with every
#' control. In how many pairs does the case score higher?
#'

#+ example_1
prediction <- course$library("prediction")

case_scores <- c(0.9, 0.8, 0.6, 0.4)
control_scores <- c(0.7, 0.5, 0.3, 0.2, 0.1)
wins <- outer(case_scores, control_scores, ">")              # a 4 x 5 table of TRUE and FALSE
dimnames(wins) <- list(case_scores, control_scores)
print(1 * wins)
cat(sprintf("%d of %d pairs: AUC = %.2f\n", sum(wins), length(wins), mean(wins)))
course$check(prediction$auc(c(case_scores, control_scores), rep(1:0, c(4, 5))), mean(wins), what = "our function")

#' **What you see.** In 17 of 20 pairs the case is higher, so the AUC is 0.85. The case with
#' 0.6 loses against one control, the case with 0.4 against two.
#'
#' **Why.** The function counts the same pairs with ranks, which is faster.
#'

#' ## 3. Leak number 1: choosing genes before splitting
#'
#' Sixty people, 2,000 genes, and **no gene has anything to do with the disease**. An
#' honest method must report an AUC of about 0.5. We compare two ways to do the
#' same cross-validation:
#'
#' - choose the best 20 genes with all 60 people, *then* cross-validate;
#' - choose the best 20 genes again inside every fold, without the hidden people.
#'

#+ leak_selection
# One dot per simulated study, and a line at the average.
strip_plot <- function(groups, colours, title) {
  position <- rep(seq_along(groups), lengths(groups))
  graphics::plot(jitter(position, 0.6), unlist(groups), pch = 19, col = grDevices::adjustcolor(plots$PALETTE[colours][position], 0.6), xlim = c(0.5, 2.5), ylim = c(0, 1.05),
                 xaxt = "n", xlab = "", ylab = "cross-validated AUC", main = title)
  graphics::axis(1, at = seq_along(groups), labels = names(groups), padj = 0.5)
  graphics::segments(seq_along(groups) - 0.25, sapply(groups, mean), seq_along(groups) + 0.25, sapply(groups, mean), lwd = 3)
  graphics::abline(h = 0.5, lty = 2)
}

n_people <- 60
n_genes <- 2000
ill <- rep(0:1, each = n_people / 2)
studies <- replicate(50, {
  X <- matrix(stats::rnorm(n_people * n_genes), n_people)    # pure noise
  fold <- prediction$stratified_folds(ill, 5)
  c(prediction$cross_validated_auc(X, ill, fold, 20, genes_chosen_before = prediction$rank_genes(X, ill)),
    prediction$cross_validated_auc(X, ill, fold, 20))
})
cat("average AUC on pure noise:", sprintf("%.2f", rowMeans(studies)), "\n")
course$show_plot("leak_selection", function() {
  strip_plot(list("genes chosen\nwith everybody" = studies[1, ], "genes chosen\nin each fold" = studies[2, ]), c("red", "blue"), "50 studies of pure noise")
}, width = 6, height = 4.4)

#' **What you see.** With the leak, noise gives an almost perfect AUC. Without the leak, the
#' average is close to 0.5.
#'
#' **Why.** Among 2,000 noise genes some separate *these* 60 people by luck. The hidden people
#' helped to choose them, so they are not new any more. Ambroise and McLachlan (2002) showed this error in
#' published gene-expression studies.
#'
#' Look also at the blue dots. A single honest study of 60 people can land far from 0.5. One AUC
#' from a small study is not much evidence.
#'

#' ## 4. Leak number 2: the same person on both sides
#'
#' We measure 40 cells from each of 12 donors, 6 of them ill. Every donor has their own
#' pattern, as people do. The disease changes nothing. If we split the *cells* at random, the
#' model sees cells of every donor in the training part.
#'

#+ leak_donor
n_donors <- 12
donor <- rep(1:n_donors, each = 40)
donor_ill <- rep(0:1, each = n_donors / 2)
cell_ill <- donor_ill[donor]
studies <- replicate(50, {
  own_pattern <- matrix(stats::rnorm(n_donors * 200, 0, 0.5), n_donors)
  X <- own_pattern[donor, ] + matrix(stats::rnorm(length(donor) * 200), length(donor))
  c(prediction$cross_validated_auc(X, cell_ill, prediction$stratified_folds(cell_ill, 3), 200),
    prediction$cross_validated_auc(X, cell_ill, prediction$stratified_folds(donor_ill, 3)[donor], 200))
})
cat("average AUC without any disease effect:", sprintf("%.2f", rowMeans(studies)), "\n")
course$show_plot("leak_donor", function() {
  strip_plot(list("cells split\nat random" = studies[1, ], "whole donors\nin one fold" = studies[2, ]), c("red", "blue"), "50 studies, 12 donors each")
}, width = 6, height = 4.4)

#' **What you see.** The random split reports a high AUC. The model recognises the *donor*, and
#' a donor's status is known from the other cells. With whole donors in one fold the
#' average is near 0.5. The dots are spread widely, because there are only
#' 12 donors, however many cells we count (Module 01).
#'
#' Saeb et al. (2017) compared the two ways of splitting for data from wearable sensors and reviewed published
#' studies. Splitting by record made the error look much too small. The rule: split by the unit for
#' which you want to predict. For a new patient, split by patient. For a new hospital, split by
#' hospital.
#'

#' ## 5. Leak number 3: tuning and reporting with the same folds
#'
#' How many genes should the model use: 2, 5, 10, 20, 50 or 100? It is natural to try all six and
#' keep the best. That is fine for *choosing*. But the best of six noisy numbers is
#' too good on average, so it must not be the number we *report*.
#'
#' **Nested cross-validation** (eq. (31.4)) uses two loops. The outer loop hides a fold. The
#' inner loop runs a full cross-validation on the rest to choose the number of
#' genes. Only then is the hidden fold predicted.
#'

#+ leak_tuning
# Outer folds for reporting; inside each, a second cross-validation to choose the number of genes.
nested_auc <- function(X, y, fold, choices) {
  score <- numeric(length(y))
  for (k in unique(fold)) {
    test <- fold == k
    X_train <- X[!test, ]
    y_train <- y[!test]
    inner_fold <- prediction$stratified_folds(y_train, 5)
    inner_auc <- sapply(choices, function(n) prediction$cross_validated_auc(X_train, y_train, inner_fold, n))
    best <- choices[which.max(inner_auc)]
    score[test] <- prediction$centroid_score(X_train, y_train, X[test, ], prediction$rank_genes(X_train, y_train)[1:best])
  }
  prediction$auc(score, y)
}

choices <- c(2, 5, 10, 20, 50, 100)
studies <- replicate(50, {
  X <- matrix(stats::rnorm(n_people * 500), n_people)        # pure noise again
  fold <- prediction$stratified_folds(ill, 5)
  c(max(sapply(choices, function(n) prediction$cross_validated_auc(X, ill, fold, n))), nested_auc(X, ill, fold, choices))
})
cat("average AUC on pure noise:", sprintf("%.2f", rowMeans(studies)), "\n")
course$show_plot("leak_tuning", function() {
  strip_plot(list("best of six,\nsame folds" = studies[1, ], "nested" = studies[2, ]), c("orange", "blue"), "50 studies of pure noise")
}, width = 6, height = 4.4)

#' **What you see.** The best of six is above 0.5 on average, although there is nothing to find. The nested
#' version is not. This leak is smaller than the first two, but it is easy to
#' overlook. Varma and Simon (2006) described it for gene-expression data and
#' recommend the nested loop. Vabalas et al. (2019) simulated both leaks and found the same order: choosing
#' features with all the data does much more harm than tuning.
#'
#' Leaks are common. Kapoor and Narayanan (2023) found them in 17 fields of science,
#' affecting 294 papers.
#'

#' ## 6. Many genes at once: ridge, lasso and elastic net
#'
#' With more genes than patients, [least squares](../../../docs/terms/least-squares.md) has no unique answer (Module 16). The way out
#' is to charge a price for large coefficients. For an outcome $\mathbf y$ (centred) and genes $\mathbf X$
#' (each with mean 0 and SD 1), minimise (eqs. (31.5)-(31.7))
#'
#' $$\frac{1}{2n}\|\mathbf y - \mathbf X\boldsymbol\beta\|^2 + \lambda\Big(\alpha\sum_j|\beta_j| + \frac{1-\alpha}{2}\sum_j\beta_j^2\Big)$$
#'
#' where $n$ is the number of patients, $\boldsymbol\beta$ holds the coefficients, and $\lambda \ge 0$ is the
#' price. $\alpha = 0$ is **ridge**, $\alpha = 1$ is the **lasso**, and
#' anything between is the **elastic net**.
#'
#' The minimum is found one coefficient at a time (**coordinate descent**). Hold all others
#' fixed, look at what is left to explain, and update $\beta_j$:
#'
#' $$\beta_j \leftarrow \frac{\mathcal S\big(\tfrac 1n\mathbf x_j^\top\mathbf r_j,\ \lambda\alpha\big)}{1 + \lambda(1 - \alpha)}, \qquad \mathcal S(z, g) = \operatorname{sign}(z)\max(|z| - g, 0)$$
#'
#' where $\mathbf r_j$ is the [residual](../../../docs/terms/residual.md) without gene $j$. The function $\mathcal S$ pulls $z$ towards 0 by
#' $g$ and stops at exactly 0. That is why the lasso drops genes. Friedman et al. (2010)
#' describe this algorithm for the package `glmnet`.
#'

#+ elastic_net
# Saved in the course library as biostat/prediction.R
# Every column with mean 0 and SD 1 (the SD divides by n, as in glmnet).
standardise <- function(X) {
  centred <- t(t(X) - colMeans(X))
  t(t(centred) / sqrt(colMeans(centred^2)))
}

# Penalised regression by coordinate descent. X standardised, y centred. alpha = 1: lasso, alpha = 0: ridge.
elastic_net <- function(X, y, lam, alpha = 1, n_rounds = 100) {
  n <- nrow(X)
  beta <- numeric(ncol(X))
  residual <- y
  for (round in seq_len(n_rounds)) {
    for (j in seq_along(beta)) {
      residual <- residual + X[, j] * beta[j]                             # take gene j out of the model
      z <- sum(X[, j] * residual) / n
      beta[j] <- sign(z) * max(abs(z) - lam * alpha, 0) / (1 + lam * (1 - alpha))
      residual <- residual - X[, j] * beta[j]                             # and put it back
    }
  }
  beta
}

#' We take 60 patients and 10 genes. Gene 1 has a real effect. Gene 2 is nearly a copy of gene 1
#' ([correlation](../../../docs/terms/correlation.md) 0.95) and has no effect of its own. The other eight are noise. We raise the
#' price $\lambda$ and watch the coefficients.
#'

#+ penalty_paths
prediction <- course$library("prediction")

n_patients <- 60

# 60 patients: standardised genes and the centred outcome.
one_study <- function() {
  gene_1 <- stats::rnorm(n_patients)
  gene_2 <- 0.95 * gene_1 + sqrt(1 - 0.95^2) * stats::rnorm(n_patients)
  outcome <- 0.7 * gene_1 + stats::rnorm(n_patients)
  list(X = prediction$standardise(cbind(gene_1, gene_2, matrix(stats::rnorm(n_patients * 8), n_patients))), y = outcome - mean(outcome))
}

study <- one_study()
prices <- 10^seq(-2, 1, length.out = 40)
paths <- lapply(c(ridge = 0, lasso = 1), function(alpha) t(sapply(prices, function(lam) prediction$elastic_net(study$X, study$y, lam, alpha))))
course$show_plot("penalty_paths", function() {
  graphics::par(mfrow = c(1, 2))
  titles <- c(ridge = "ridge: everything shrinks, nothing leaves", lasso = "lasso: coefficients become exactly 0")
  for (name in names(paths)) {
    graphics::matplot(prices, paths[[name]][, 10:1], type = "l", lty = 1, lwd = c(rep(1, 8), 3, 3), col = c(rep("grey60", 8), plots$PALETTE[c("orange", "red")]), log = "x",
                      ylim = range(unlist(paths)), xlab = "price lambda", ylab = "coefficient", main = titles[[name]])
    if (name == "ridge") graphics::legend("topright", bty = "n", lwd = c(3, 3, 1), col = c(plots$PALETTE[c("red", "orange")], "grey60"), legend = c("gene 1 (real)", "gene 2 (copy)", "noise genes"))
  }
}, width = 12, height = 4.4)

ridge_formula <- solve(t(study$X) %*% study$X / n_patients + 0.5 * diag(10), t(study$X) %*% study$y / n_patients)      # ridge also has a formula, eq. (31.5)
course$check(max(abs(prediction$elastic_net(study$X, study$y, 0.5, alpha = 0) - ridge_formula)), 0, tol = 1e-6, what = "largest difference between descent and formula")

#' **What you see.** Ridge makes all coefficients smaller, and gene 1 and its copy become
#' more and more alike. The lasso removes genes one after the other.
#'
#' A short list of genes is attractive. But is it *the* list? We repeat the whole study 200 times, each
#' time with 60 new patients, and count how often each gene is chosen.
#'

#+ unstable_choice
n_repeats <- 200
picks <- list(lasso = NULL, "elastic net" = NULL)            # studies x genes, TRUE if chosen
for (i in seq_len(n_repeats)) {
  study <- one_study()
  picks[["lasso"]] <- rbind(picks[["lasso"]], prediction$elastic_net(study$X, study$y, 0.2, alpha = 1) != 0)
  picks[["elastic net"]] <- rbind(picks[["elastic net"]], prediction$elastic_net(study$X, study$y, 0.2, alpha = 0.3) != 0)
}
course$show_table(as.data.frame(t(sapply(picks, function(chosen) {
  real <- chosen[, 1]
  copy <- chosen[, 2]
  c(only_the_real_gene = mean(real & !copy), only_the_copy = mean(!real & copy), both = mean(real & copy), noise_genes_per_study = mean(rowSums(chosen[, 3:10])))
}))), digits = 2)

course$show_plot("unstable_choice", function() {
  graphics::barplot(sapply(picks, colMeans) |> t(), beside = TRUE, border = NA, col = plots$PALETTE[c("blue", "orange")], names.arg = c("1 (real)", "2 (copy)", 3:10), ylim = c(0, 1.15),
                    xlab = "gene", ylab = "share of studies that choose it")
  graphics::legend("topright", bty = "n", fill = plots$PALETTE[c("blue", "orange")], border = NA, legend = names(picks))
}, width = 8, height = 4.2)

#' **What you see.** Many lasso studies choose the copy, which has no effect of its own, and some choose *only* the
#' copy. Noise genes get in too. The elastic net keeps the pair together in most studies, but
#' it also lets in more noise genes at the same price.
#'
#' In a real project you have one study. Then draw [bootstrap](../../../docs/terms/bootstrap.md) samples from it (Module 05), repeat the
#' choice, and report how often each gene is chosen.
#'
#' So a list of chosen genes is not a list of causes, and another study will give another list. This has happened. Ein-Dor
#' et al. (2005) found that a well-known breast cancer data set gives many different gene
#' lists that predict equally well, depending on which patients are used. Michiels et al. (2005) reanalysed the
#' seven largest microarray studies of cancer outcome. The lists were highly unstable, and in five of the
#' seven the prediction was no better than chance.
#'

#' ## 7. Right order, wrong probabilities: calibration
#'
#' A doctor does not need a rank. They need to know: is the risk of this patient 5% or 40%? If a model says
#' 40% to 100 patients, about 40 of them should get the disease. This is **calibration**.
#'
#' We simulate 3,000 patients whose true risk we know. Model A reports the true risk. Model B
#' puts the patients in *exactly the same order*, but exaggerates. We measure
#'
#' - the AUC, which only sees the order;
#' - the **Brier score** (eq. (31.9)), $\frac 1n\sum_i(\hat p_i - y_i)^2$, the average squared distance
#'   between the predicted risk $\hat p_i$ and what happened ($y_i$ = 0 or 1);
#' - the **calibration slope** $b$ (eq. (31.11)) from a [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) of the outcome on the predicted log-odds,
#'   $\operatorname{logit}\Pr(Y = 1) = a + b\,\operatorname{logit}(\hat p)$. A perfect model has $a = 0$ and
#'   $b = 1$. A slope below 1 means: too extreme.
#'

#+ calibration
logit <- stats::qlogis                                       # log(p / (1 - p))
expit <- stats::plogis                                       # the way back

n <- 3000
log_odds <- -1.5 + 1.2 * stats::rnorm(n)
true_risk <- expit(log_odds)
disease <- stats::rbinom(n, 1, true_risk)
models <- list("A: true risk" = true_risk, "B: exaggerates" = expit(2.5 * log_odds + 1))

rows <- lapply(models, function(risk) {
  fit <- stats::coef(stats::glm(disease ~ logit(risk), family = stats::binomial()))
  data.frame(AUC = prediction$auc(risk, disease), Brier_score = mean((risk - disease)^2), intercept_a = fit[[1]], slope_b = fit[[2]])
})
course$show_table(do.call(rbind, rows), digits = 3)

course$show_plot("calibration", function() {
  graphics::plot(0:1, 0:1, type = "l", lty = 2, xlab = "predicted risk (average of a tenth of the patients)", ylab = "share that got the disease")
  for (i in 1:2) {
    tenth <- ceiling(rank(models[[i]]) * 10 / n)                          # ten groups from low to high risk
    graphics::lines(tapply(models[[i]], tenth, mean), tapply(disease, tenth, mean), type = "o", pch = 19, lwd = 2, col = plots$PALETTE[[c("blue", "red")[i]]])
  }
  graphics::legend("topleft", bty = "n", lty = c(1, 1, 2), pch = c(19, 19, NA), col = c(plots$PALETTE[c("blue", "red")], "black"), legend = c(names(models), "perfect"))
}, width = 5.5, height = 5)

#' **What you see.** Both models have the same AUC. But when model B says "very
#' likely", far fewer patients get the disease. Its slope is close to $1/2.5 = 0.4$ and its Brier score is
#' worse.
#'
#' Van Calster et al. (2019) call calibration the Achilles heel of prediction, because it is checked far less
#' often than the AUC. They give a real example. Two models predict heart disease in British men, with nearly the same AUC (0.771 and
#' 0.776). One of them overestimates the risk. With the same limit of 20% it selects 206 of 1,000 men for treatment, the
#' other one 110. They also explain that an overfitted model gives risks that are too extreme, so its slope is below 1.
#'

#' ## 8. Is the model useful?
#'
#' Two more things decide this: how common the disease is, and what an error costs.
#'
#' **How common.** The AUC does not change with the number of healthy people, but the share of false
#' alarms does. Suppose the same test is used in a clinic, where 30% are ill, and in a screening
#' programme, where 1% are ill. The **positive predictive value** is the share of alarms that
#' are real (Module F2).
#'

#+ how_common
places <- c("clinic, 30% ill" = 0.30, "screening, 1% ill" = 0.01)
rows <- lapply(places, function(share_ill) {
  ill_here <- stats::runif(200000) < share_ill
  score <- stats::rnorm(200000, ifelse(ill_here, 1.8, 0))                 # the same test in both places
  alarm <- score > 1.3
  data.frame(AUC = prediction$auc(score, as.numeric(ill_here)), ill_people_found = mean(alarm[ill_here]), alarms_that_are_real = mean(ill_here[alarm]))
})
course$show_table(do.call(rbind, rows), digits = 2)

#' **What you see.** The AUC is the same, 0.90, and the test finds the same share of the ill. But in screening
#' more than nine of ten alarms are false. For rare outcomes look at the
#' alarms themselves. Saito and Rehmsmeier (2015) recommend the precision-recall plot, which shows this share, over the ROC
#' plot when one class is much rarer.
#'
#' **What an error costs.** Suppose patients are treated if their risk is at least $p_t$. Choosing
#' $p_t = 0.2$ says: I accept four needless treatments for one that was needed, because $0.8/0.2 = 4$. The
#' **net benefit** uses this exchange rate (eq. (31.12), Vickers and Elkin 2006):
#'
#' $$\mathrm{NB}(p_t) = \frac{\mathrm{TP}}{n} - \frac{\mathrm{FP}}{n}\cdot\frac{p_t}{1-p_t}$$
#'
#' where TP and FP are the numbers of treated patients with and without the disease, and $n$ is the number
#' of all patients. We compare the models with two simple rules: treat everybody, treat nobody.
#'

#+ net_benefit
# Saved in the course library as biostat/prediction.R
# Benefit of treating everybody with risk >= threshold, in true positives per patient.
net_benefit <- function(risk, y, threshold) {
  treated <- risk >= threshold
  mean(treated & y == 1) - mean(treated & y == 0) * threshold / (1 - threshold)
}

#+ decision_curve
prediction <- course$library("prediction")

thresholds <- seq(0.02, 0.6, 0.01)
benefit <- sapply(c(models, list(everybody = rep(1, n))), function(risk) sapply(thresholds, function(t) prediction$net_benefit(risk, disease, t)))
course$show_plot("decision_curve", function() {
  graphics::matplot(thresholds, benefit, type = "l", lty = c(1, 1, 2), lwd = 2, col = c(plots$PALETTE[c("blue", "red")], "grey50"), ylim = c(-0.05, mean(disease) + 0.02),
                    xlab = "treat from this risk on (threshold)", ylab = "net benefit")
  graphics::abline(h = 0)
  graphics::legend("topright", bty = "n", lty = c(1, 1, 2, 1), lwd = c(2, 2, 2, 1), col = c(plots$PALETTE[c("blue", "red")], "grey50", "black"),
                   legend = c(names(models), "treat everybody", "treat nobody"))
}, width = 7, height = 4.6)

#' **What you see.** The calibrated model A is at least as good as the simple rules at every threshold. Model B
#' has the same AUC and is worth less at most thresholds, because its "20%" is not 20%. At very low thresholds the
#' simple rule "treat everybody" is as good as any model.
#'

#' ### Example 2: Net benefit by hand
#'
#' **Goal.** Of 1,000 patients, 200 have the disease. A model flags 400 at $p_t = 0.2$: 150 of
#' them are ill and 250 are not. Is it better than treating everybody?
#'

#+ example_2
exchange_rate <- 0.2 / (1 - 0.2)
model <- 150 / 1000 - 250 / 1000 * exchange_rate
everybody <- 200 / 1000 - 800 / 1000 * exchange_rate
cat(sprintf("exchange rate %.2f;  net benefit: model %.4f, treat everybody %.4f\n", exchange_rate, model, everybody))

#' **What you see.** The model gives 0.0875, treating everybody gives 0.
#'
#' **Why.** 250 false alarms cost as much as $250 \times 0.25 = 62.5$ true ones. So the model is worth
#' $150 - 62.5 = 87.5$ correct treatments per 1,000 patients, without any needless one.
#'

#' ### Example 3: How many patients does it take?
#'
#' **Goal.** Twenty of 1,000 genes really differ, by half a [standard deviation](../../../docs/terms/standard-deviation.md). Train the 20-gene model of section 2 on
#' 40, 100, 300 and 1,000 people. Compare the AUC on the same people with the AUC on 2,000 new ones.
#'

#+ example_3
simulate_people <- function(n_people) {
  status <- rep(0:1, each = n_people / 2)
  X <- matrix(stats::rnorm(n_people * 1000), n_people)
  X[status == 1, 1:20] <- X[status == 1, 1:20] + 0.5
  list(X = X, status = status)
}

new <- simulate_people(2000)
rows <- lapply(c("40 people" = 40, "100 people" = 100, "300 people" = 300, "1000 people" = 1000), function(n_people) {
  rowMeans(replicate(20, {
    old <- simulate_people(n_people)
    best <- prediction$rank_genes(old$X, old$status)[1:20]
    c(AUC_same_people = prediction$auc(prediction$centroid_score(old$X, old$status, old$X, best), old$status),
      AUC_new_people = prediction$auc(prediction$centroid_score(old$X, old$status, new$X, best), new$status), real_genes_among_the_20 = sum(best <= 20))
  }))
})
course$show_table(as.data.frame(do.call(rbind, rows)), digits = 2)

#' **What you see.** With 40 people the model looks almost perfect on its own data and is poor on new people. Few of its genes are real. With more
#' people the two numbers approach each other from both sides.
#'
#' **Why.** Small studies choose genes by luck. The number of events per candidate variable (eq. (31.12a)) is here
#' 20 cases for 1,000 genes, so 0.02. An old rule asks for 10 or more. The rule is rough (Module 28a), but 0.02 is far from any
#' rule. Notice that the smallest study shows the *best* AUC on its own data. Vabalas et al. (2019) saw the same in published studies: the
#' smaller the sample, the higher the reported accuracy.
#'

#' ## 9. The last step: other people's patients
#'
#' Cross-validation answers: how well does this *way of building a model* work for patients like these? It does not answer how the model
#' will do in another hospital, with another machine and other patients. For this it must be tested
#' there, unchanged. This is **external validation**.
#'
#' Siontis et al. (2015) followed 127 new risk models. Only 1 in 4 was ever validated externally. When it was, the
#' AUC fell by 0.05 in the median. Expect such a drop when you read a paper that has no external validation.
#'
#' | Situation | Do this |
#' |---|---|
#' | you choose genes, fill in missing values, correct batches or scale | inside each fold, never before |
#' | several cells, visits or samples per person | keep a person in one fold |
#' | you tune anything | nested cross-validation, or a test set that is opened once |
#' | you want a short list of genes | report how often each gene is chosen in bootstrap samples |
#' | the model gives a risk | calibration plot and slope, not only the AUC |
#' | the outcome is rare | share of alarms that are real |
#' | the model should guide treatment | net benefit against "everybody" and "nobody" |
#' | the model should work elsewhere | test it there, unchanged |
#'

#' ## What to take away
#'
#' 1. The error on old data says nothing about new patients.
#' 2. Everything that looks at the data belongs inside the fold.
#' 3. Split by the unit for which you predict.
#' 4. The best of several scores is for choosing, not for reporting.
#' 5. A list of selected genes is one of many possible lists.
#' 6. The AUC sees only the order. Check the probabilities and the usefulness too.
#' 7. A model is proven in a place where it was not made.
#'
#' ## Sources
#'
#' - Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of microarray gene-expression data. *PNAS* 99(10):6562-6566. [doi](https://doi.org/10.1073/pnas.102102699)
#' - Ein-Dor L, et al. (2005). Outcome signature genes in breast cancer: is there a unique set? *Bioinformatics* 21(2):171-178. [doi](https://doi.org/10.1093/bioinformatics/bth469)
#' - Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software* 33(1):1-22. [PubMed](https://pubmed.ncbi.nlm.nih.gov/20808728/)
#' - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
#' - Michiels S, Koscielny S, Hill C (2005). Prediction of cancer outcome with microarrays: a multiple random validation strategy. *Lancet* 365:488-492. [doi](https://doi.org/10.1016/S0140-6736(05)17866-0)
#' - Saeb S, Lonini L, Jayaraman A, Mohr DC, Kording KP (2017). The need to approximate the use-case in clinical machine learning. *GigaScience* 6(5):1-9. [doi](https://doi.org/10.1093/gigascience/gix019)
#' - Saito T, Rehmsmeier M (2015). The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLoS One* 10(3):e0118432. [doi](https://doi.org/10.1371/journal.pone.0118432)
#' - Siontis GCM, et al. (2015). External validation of new risk prediction models is infrequent and reveals worse prognostic discrimination. *Journal of Clinical Epidemiology* 68(1):25-34. [doi](https://doi.org/10.1016/j.jclinepi.2014.09.007)
#' - Vabalas A, et al. (2019). Machine learning algorithm validation with a limited sample size. *PLoS One* 14(11):e0224365. [doi](https://doi.org/10.1371/journal.pone.0224365)
#' - Van Calster B, et al. (2019). Calibration: the Achilles heel of predictive analytics. *BMC Medicine* 17:230. [doi](https://doi.org/10.1186/s12916-019-1466-7)
#' - Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics* 7:91. [doi](https://doi.org/10.1186/1471-2105-7-91)
#' - Vickers AJ, Elkin EB (2006). Decision curve analysis: a novel method for evaluating prediction models. *Medical Decision Making* 26(6):565-574. [doi](https://doi.org/10.1177/0272989X06295361)
#'
#' **Next:** [Module 52 Trees, forests, embeddings and NMF](52_trees_embeddings_and_nmf.nb.html).
#'
