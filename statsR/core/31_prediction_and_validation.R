#' ---
#' title: "Module 31 - Statistical learning and biomarker prediction"
#' output: html_notebook
#' ---
#'

#' # Module 31: Statistical learning and biomarker prediction
#'
#' **Curriculum link:** `stats.md` -> Topic 31, equations (31.1)-(31.12a)
#' ([Topic 31](../../../stats.md#topic-31-statistical-learning-and-biomarker-prediction))
#' **Assumes:** `11`, `13`.
#'
#' **Next:** [Module 32 Causal inference](32_causal_inference.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | prediction risk and [overfitting](../../../glossary.md#overfitting), eq. (31.1)-(31.2) | polynomial fits, train vs test error |
#' | K-fold [cross-validation](../../../glossary.md#cross-validation), eq. (31.3) | writing a fold loop by hand |
#' | three kinds of [data leakage](../../../glossary.md#data-leakage) and nested CV, eq. (31.4) | keeping every fitted step inside the fold |
#' | ridge, [lasso](../../../glossary.md#lasso-and-ridge-regression) and elastic net, eq. (31.5)-(31.7) | closed-form ridge; coordinate descent with soft-thresholding |
#' | [AUC](../../../glossary.md#auc), Brier score, [calibration](../../../glossary.md#calibration) and net benefit, eq. (31.8)-(31.12) | ranks, [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio) on logit(p) |
#' | events per variable, eq. (31.12a) | |
#'
#' The story: a biomarker model is judged only by how it performs on samples it
#' has never seen. Every section below is a different way to fool yourself about
#' that number, followed by the honest version.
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

course_setup("31_prediction_and_validation")
set.seed(31)

#' ## 1. Risk, and why training error lies
#'
#' The quantity we care about is the **risk** (eq. (31.1)):
#'
#' $$R(\hat f) = \mathbb{E}_{(X,Y)\sim P}\big[L\big(Y,\hat f(X)\big)\big]$$
#'
#' where $\hat f$ is the fitted model, $(X, Y)$ a *new* sample from the same
#' population $P$, and $L$ a loss (here squared error). Its [expected value](../../../glossary.md#expected-value) at a
#' point splits into [bias](../../../glossary.md#bias)$^2$ + [variance](../../../glossary.md#variance) + irreducible noise (eq. (31.2)):
#' flexible models have low bias but high variance.
#'
#' **What this cell does.** Fits polynomials of degree 1 to 12 to 30 noisy points
#' from a sine curve, and computes the [mean squared error](../../../glossary.md#mean-squared-error) on the same 30 points
#' (training error) and on 2,000 fresh points (an estimate of the risk).
#' **Inputs:** degree. **Output:** a figure with both error curves.

#+ risk
f_true <- function(x) sin(2 * x)
x_tr <- runif(30, 0, 3); y_tr <- f_true(x_tr) + rnorm(30, 0, 0.4)
x_te <- runif(2000, 0, 3); y_te <- f_true(x_te) + rnorm(2000, 0, 0.4)
degrees <- 1:12
errs <- sapply(degrees, function(d) {
  fit <- lm(y_tr ~ poly(x_tr, d, raw = FALSE))                 # least squares polynomial
  pred_te <- predict(fit, newdata = data.frame(x_tr = x_te))
  c(train = mean(residuals(fit)^2), test = mean((y_te - pred_te)^2))
})
show_plot("train_vs_test", function() {
  matplot(degrees, t(errs), type = "o", pch = 19, lty = 1, log = "y", col = COL[c("blue", "red")],
          xlab = "polynomial degree (flexibility)", ylab = "mean squared error",
          main = "Training error always falls; test error does not")
  abline(h = 0.4^2, lty = 2, col = COL["grey"])
  legend("topright", c("training error (same 30 points)", "test error (new points) ~ risk (31.1)", "irreducible noise 0.16"),
         col = COL[c("blue", "red", "grey")], lty = c(1, 1, 2), bty = "n", cex = 0.8)
})

#' **What you see.** The blue curve keeps dropping as the model bends to fit the
#' noise; the red curve (the risk we care about) is lowest at a moderate degree
#' and rises again. Reporting training error is the first and simplest way to
#' overstate performance.
#'
#' ## 2. Cross-validation, and leak number 1: selecting features on all the data
#'
#' K-fold cross-validation (eq. (31.3)) estimates the risk without new data:
#'
#' $$\widehat{\mathrm{CV}} = \frac{1}{K}\sum_{k=1}^{K}\frac{1}{|F_k|}\sum_{i\in F_k} L\big(y_i, \hat f^{-k}(x_i)\big)$$
#'
#' where $F_k$ is fold $k$, $|F_k|$ its size and $\hat f^{-k}$ the model fitted
#' **without** fold $k$. The rule: *every* step that looks at the outcome
#' (feature selection, tuning, scaling fitted to data) must be inside
#' $\hat f^{-k}$.
#'
#' Our model is deliberately simple so the code stays readable: rank features by
#' Welch $t$, keep the top $k$, and score a sample by its projection on the
#' difference of the two class centroids (a "nearest-centroid" classifier). We
#' measure performance by the AUC (eq. (31.8)): the probability that a random
#' case scores higher than a random control; 0.5 is a coin flip.
#'
#' **What this cell does.** Defines `auc`, `fit_centroid`, `predict_k`, stratified
#' folds and `cv_auc`. **Inputs:** a samples x features matrix `X`, labels `y`
#' (0/1), a list of $k$ values, a fold label per sample, and optionally a
#' **fixed** feature order `sel` (used to simulate the leak). **Output:**
#' functions only.

#+ cvtools
auc <- function(s, y) {             # AUC (31.8) via ranks
  r <- rank(s); n1 <- sum(y == 1); n0 <- length(y) - n1
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
col_vars <- function(M) colSums(sweep(M, 2, colMeans(M))^2) / (nrow(M) - 1)
fit_centroid <- function(X, y, sel = NULL) {   # class means + feature order by |Welch t|
  a <- X[y == 1, , drop = FALSE]; b <- X[y == 0, , drop = FALSE]
  m1 <- colMeans(a); m0 <- colMeans(b)
  t <- (m1 - m0) / sqrt(col_vars(a) / nrow(a) + col_vars(b) / nrow(b))
  list(order = if (is.null(sel)) order(-abs(t)) else sel, m1 = m1, m0 = m0)
}
predict_k <- function(m, X, k) {    # (x - midpoint) . (m1 - m0) over the top k features
  j <- m$order[1:k]
  drop(sweep(X[, j, drop = FALSE], 2, (m$m1[j] + m$m0[j]) / 2) %*% (m$m1[j] - m$m0[j]))
}
strat_folds <- function(y, K) {     # fold label 1..K, balanced within each class
  f <- integer(length(y))
  for (c in unique(y)) { i <- which(y == c); f[i] <- sample(seq_along(i) %% K + 1) }
  f
}
cv_auc <- function(X, y, ks, fold, sel = NULL) {
  S <- matrix(NA, length(ks), length(y))
  for (f in unique(fold)) {
    te <- fold == f
    m <- fit_centroid(X[!te, , drop = FALSE], y[!te], sel)   # fitted WITHOUT fold f
    for (i in seq_along(ks)) S[i, te] <- predict_k(m, X[te, , drop = FALSE], ks[i])
  }
  apply(S, 1, auc, y = y)
}

#' **What this cell does.** Twenty times: generates **pure noise** (60 samples x
#' 2,000 features, labels unrelated to the data), then runs 5-fold CV of a
#' 20-feature model in two ways: (a) the 20 features chosen once on all 60
#' samples, before splitting (the leak); (b) the 20 features re-chosen inside
#' each training fold. **Output:** a figure with 20 AUCs per method.

#+ leak1
n <- 60; p <- 2000
y <- rep(0:1, each = n / 2)
res <- t(replicate(20, {
  X <- matrix(rnorm(n * p), n)                          # no signal at all
  fold <- strat_folds(y, 5)
  sel_all <- fit_centroid(X, y)$order                  # selection sees every label
  c(leak = cv_auc(X, y, 20, fold, sel_all), honest = cv_auc(X, y, 20, fold))
}))
strip <- function(groups, labels, cols, main) {
  plot(NA, xlim = c(0.5, length(groups) + 0.5), ylim = c(0.2, 1.05), xaxt = "n",
       xlab = "", ylab = "cross-validated AUC", main = main)
  axis(1, at = seq_along(groups), labels = labels, padj = 0.5)
  for (i in seq_along(groups)) {
    points(i + runif(length(groups[[i]]), -0.12, 0.12), groups[[i]], pch = 19, col = adjustcolor(COL[cols[i]], 0.7))
    segments(i - 0.25, mean(groups[[i]]), i + 0.25, lwd = 2)
  }
  abline(h = 0.5, lty = 2, col = COL["grey"])
}
show_plot("leak_selection", function() strip(list(res[, "leak"], res[, "honest"]),
  c("select on all data,\nthen CV (leak)", "select inside\neach fold"), c("red", "blue"),
  "Pure noise: the leak manufactures an AUC near 1"), width = 6, height = 4)
cat(sprintf("mean AUC with leak %.2f, honest %.2f\n", mean(res[, "leak"]), mean(res[, "honest"])))

#' **What you see.** With no signal at all, choosing features on all samples
#' gives cross-validated AUCs near 1; doing the selection inside each fold gives
#' AUCs scattered around 0.5, the truth. Among 2,000 noise features, some
#' separate these particular 60 labels by chance; the leak lets the test fold's
#' labels choose them.
#'
#' ## 3. Leak number 2: the same donor in training and test
#'
#' In single-cell or repeated-measure data the unit of prediction is the
#' **donor** (see [unit of replication](../../../glossary.md#unit-of-replication)).
#' If cells from one donor are in both training and test folds, the model can
#' recognise the donor instead of the disease.
#'
#' **What this cell does.** Simulates 12 donors (6 per class) x 40 cells x 200
#' features, where each donor has its own random [offset](../../../glossary.md#offset) on every feature and the
#' class has **no effect**. Compares 3-fold CV with cells split at random against
#' folds that keep each donor's cells together. Repeats 10 times. **Output:** a
#' figure.

#+ leak2
nd <- 6; cells <- 40; p3 <- 200
donor <- rep(1:(2 * nd), each = cells); y3 <- as.integer(donor > nd)
res3 <- t(replicate(10, {
  U <- matrix(rnorm(2 * nd * p3, 0, 0.5), 2 * nd)      # donor offsets; class does nothing
  X3 <- U[donor, ] + matrix(rnorm(length(donor) * p3), length(donor))
  dfold <- strat_folds(rep(0:1, each = nd), 3)         # a fold per donor, both classes per fold
  c(cell = cv_auc(X3, y3, p3, strat_folds(y3, 3)), donor = cv_auc(X3, y3, p3, dfold[donor]))
}))
show_plot("leak_donor", function() strip(list(res3[, "cell"], res3[, "donor"]),
  c("cells split at random", "donors kept together"), c("red", "blue"),
  "No disease effect: splitting donors across folds leaks"), width = 6, height = 4)

#' **What you see.** Random cell splits report a high AUC because each test cell
#' sits near its own donor's training cells; grouped folds return the truth
#' (about 0.5, with only 12 donors so it varies a lot). Split by the unit you will
#' predict for: donor, patient, batch or study.
#'
#' ## 4. Leak number 3: tuning and reporting on the same folds
#'
#' Choosing a setting (here $k$, the number of features) by CV and reporting the
#' best CV score is optimistic: the maximum of several noisy estimates is biased
#' upwards. **Nested CV** (eq. (31.4)) tunes inside each outer training set:
#'
#' $$\widehat{\mathrm{CV}}_{\text{nested}} = \frac{1}{K}\sum_{k=1}^{K} L\Big(y_{F_k},\ \hat f^{-k}_{\hat\lambda^{-k}}(x_{F_k})\Big)$$
#'
#' where $\hat\lambda^{-k}$ is the tuning value chosen by an **inner** CV that
#' uses only the data outside outer fold $F_k$.
#'
#' **What this cell does.** On 20 pure-noise data sets, compares "best of six $k$
#' values on the same folds" with nested CV (5 outer x 5 inner folds).
#' **Output:** a figure.

#+ nested
ks <- c(2, 5, 10, 20, 50, 100)
res4 <- t(replicate(20, {
  X <- matrix(rnorm(n * p), n); fold <- strat_folds(y, 5)
  naive <- max(cv_auc(X, y, ks, fold))                  # tune and report on the same folds
  s <- numeric(n)
  for (f in 1:5) {
    te <- fold == f; Xtr <- X[!te, ]; ytr <- y[!te]
    inner <- cv_auc(Xtr, ytr, ks, strat_folds(ytr, 5))  # inner CV sees training data only
    s[te] <- predict_k(fit_centroid(Xtr, ytr), X[te, , drop = FALSE], ks[which.max(inner)])
  }
  c(naive = naive, nested = auc(s, y))
}))
show_plot("nested_cv", function() strip(list(res4[, "naive"], res4[, "nested"]),
  c("best k, same folds", "nested CV"), c("orange", "blue"),
  "Reporting the best tuned score is optimistic"), width = 6, height = 4)

#' **What you see.** The best-of-six score sits above 0.5 on pure noise; nested
#' CV centres on 0.5. The bias grows with the number of settings you try.
#'
#' ## 5. Ridge, lasso and elastic net
#'
#' With many correlated features, [least squares](../../../glossary.md#least-squares) is unstable. Penalised regression
#' adds a cost for large coefficients. Ridge (eq. (31.5)) has a closed form:
#'
#' $$\hat{\boldsymbol\beta}_{\text{ridge}} = (\mathbf X^\top\mathbf X+\lambda\mathbf I)^{-1}\mathbf X^\top\mathbf y$$
#'
#' where $\mathbf X$ is the standardised $n\times p$ feature matrix, $\mathbf y$
#' the centred outcome, $\mathbf I$ the identity and $\lambda \ge 0$ the penalty.
#' The lasso (eq. (31.6)) minimises
#' $\|\mathbf y-\mathbf X\boldsymbol\beta\|^2 + \lambda\|\boldsymbol\beta\|_1$,
#' where $\|\boldsymbol\beta\|_1 = \sum_j|\beta_j|$; it sets some coefficients
#' exactly to zero. The elastic net (eq. (31.7)) mixes the two with weight
#' $\alpha$: $\lambda\big(\alpha\|\boldsymbol\beta\|_1 + \tfrac{1-\alpha}{2}\|\boldsymbol\beta\|_2^2\big)$.
#'
#' **What this cell does.** Builds 10 standardised features where $x_1$ carries
#' the signal and $x_2$ is a near copy of it ($r = 0.95$); draws the ridge
#' coefficient path over $\lambda$. **Output:** a figure.

#+ ridge
n5 <- 50
x1 <- rnorm(n5); x2 <- 0.95 * x1 + sqrt(1 - 0.95^2) * rnorm(n5)
X5 <- cbind(x1, x2, matrix(rnorm(n5 * 8), n5))
y5 <- 1.0 * x1 + rnorm(n5, 0, 1.5)
standardise <- function(M) scale(M) * sqrt(nrow(M) / (nrow(M) - 1))   # divide by the n (not n-1) SD
Xs <- standardise(X5); yc <- y5 - mean(y5)
lams <- 10^seq(-2, 3.5, length.out = 60)
B <- t(sapply(lams, function(lam) solve(crossprod(Xs) + lam * diag(10), crossprod(Xs, yc))))   # (31.5)
show_plot("ridge_path", function() {
  matplot(lams, B[, 3:10], type = "l", lty = 1, col = COL["grey"], log = "x", ylim = range(B),
          xlab = "ridge penalty lambda", ylab = "coefficient", main = "Ridge shrinks all coefficients smoothly towards 0")
  lines(lams, B[, 1], col = COL["red"], lwd = 2); lines(lams, B[, 2], col = COL["orange"], lwd = 2)
  abline(h = 0, lwd = 0.5)
  legend("topright", c("x1 (true signal)", "x2 (copy of x1, r = 0.95)"), col = COL[c("red", "orange")], lwd = 2, bty = "n", cex = 0.8)
})

#' **What you see.** As $\lambda$ grows every coefficient moves smoothly to 0;
#' none becomes exactly 0. Ridge keeps both $x_1$ and its copy.
#'
#' The lasso has no closed form. **Coordinate descent** updates one coefficient
#' at a time with the **soft-threshold** operator
#' $S(z, \gamma) = \operatorname{sign}(z)\max(|z|-\gamma, 0)$:
#' $\beta_j \leftarrow S\big(\tfrac1n\mathbf x_j^\top\mathbf r_j,\ \lambda\alpha\big)/\big(1+\lambda(1-\alpha)\big)$,
#' where $\mathbf r_j$ is the [residual](../../../glossary.md#residual) computed without feature $j$ (and features
#' have variance 1). This is what `glmnet` and scikit-learn do, with the loss
#' scaled by $1/(2n)$.
#'
#' **What this cell does.** Implements that update, then refits the lasso
#' ($\alpha = 1$) and an elastic net ($\alpha = 0.3$) on 200 [bootstrap](../../../glossary.md#bootstrap) resamples
#' and records how often each feature is selected (coefficient not 0).
#' **Output:** a bar chart of selection frequencies.

#+ lasso
soft <- function(z, g) sign(z) * pmax(abs(z) - g, 0)
enet_cd <- function(X, y, lam, alpha = 1, sweeps = 100) {
  n <- nrow(X); b <- numeric(ncol(X)); r <- y
  for (s in 1:sweeps) for (j in seq_along(b)) {
    r <- r + X[, j] * b[j]                               # residual without feature j
    b[j] <- soft(sum(X[, j] * r) / n, lam * alpha) / (1 + lam * (1 - alpha))
    r <- r - X[, j] * b[j]
  }
  b
}
freq <- matrix(0, 2, 10, dimnames = list(c("lasso", "elastic net"), paste0("x", 1:10)))
for (bt in 1:200) {
  i <- sample(n5, n5, replace = TRUE)                    # bootstrap resample
  Xb <- standardise(X5[i, ]); yb <- y5[i] - mean(y5[i])
  freq[1, ] <- freq[1, ] + (enet_cd(Xb, yb, 0.3, 1) != 0)
  freq[2, ] <- freq[2, ] + (enet_cd(Xb, yb, 0.3, 0.3) != 0)
}
freq <- freq / 200
show_plot("selection_stability", function() {
  barplot(freq, beside = TRUE, col = COL[c("blue", "green")], ylim = c(0, 1.15),
          ylab = "fraction of bootstraps selected", main = "Which of two near-identical features is kept is unstable")
  legend("topright", c("lasso (alpha = 1)", "elastic net (alpha = 0.3)"), fill = COL[c("blue", "green")], bty = "n", cex = 0.8, ncol = 2)
})
show_table(freq[, 1:2])

#' **What you see.** The lasso keeps $x_1$ in most resamples but often drops it
#' for (or keeps it alongside) its copy $x_2$, and occasionally picks noise
#' features; a "signature" of selected genes is therefore not a stable biological
#' finding. The elastic net keeps the correlated pair together more often. Report
#' selection frequencies, not a single selected list.
#'
#' ## 6. Discrimination is not calibration, and neither is usefulness
#'
#' Three different questions about a risk model $\hat p$:
#'
#' - **Discrimination**: does it rank cases above controls? AUC (eq. (31.8)),
#'   $\mathrm{AUC} = \Pr\big(\hat s(X_{\text{case}}) > \hat s(X_{\text{control}})\big)$.
#' - **Accuracy of the probabilities**: the Brier score (eq. (31.9)),
#'   $\frac1n\sum_i(\hat p_i - y_i)^2$, where $y_i \in \{0,1\}$; it decomposes
#'   into reliability - resolution + uncertainty (eq. (31.10)), the last being
#'   $\bar p(1-\bar p)$ with $\bar p$ the prevalence.
#' - **Calibration**: regress the outcome on the model's logit (eq. (31.11)),
#'   $\operatorname{logit}\Pr(Y=1) = a + b\cdot\operatorname{logit}(\hat p)$;
#'   a calibrated model has intercept $a = 0$ and slope $b = 1$; $b < 1$ means
#'   predictions are too extreme (overfitted).
#' - **Clinical usefulness**: net benefit at a treatment threshold $p_t$
#'   (eq. (31.12)), $\mathrm{NB}(p_t) = \frac{\mathrm{TP}}{n} - \frac{\mathrm{FP}}{n}\cdot\frac{p_t}{1-p_t}$,
#'   where TP and FP count true and false positives among the $n$ samples when
#'   everyone with $\hat p \ge p_t$ is treated.
#'
#' **What this cell does.** Simulates 3,000 patients with a true risk; model A
#' reports the true risk, model B reports an over-confident, shifted version of
#' the *same* ranking. Computes AUC, Brier, calibration $a$ and $b$ for both.
#' **Output:** a table.

#+ calib
n6 <- 3000
x6 <- rnorm(n6); lp <- -1.5 + 1.2 * x6
p_true <- plogis(lp); y6 <- rbinom(n6, 1, p_true)
models <- list("A (calibrated)" = p_true, "B (over-confident)" = plogis(2.5 * lp + 1.0))
tab <- do.call(rbind, lapply(names(models), function(nm) {
  ph <- models[[nm]]
  ab <- coef(glm(y6 ~ qlogis(ph), family = binomial))   # (31.11)
  data.frame(model = nm, AUC = auc(ph, y6), Brier = mean((ph - y6)^2), calib_a = ab[1], calib_b = ab[2], row.names = NULL)
}))
show_table(tab)
cat(sprintf("uncertainty term pbar(1 - pbar) = %.3f\n", mean(y6) * (1 - mean(y6))))

#' **What you see.** Both models have *identical* AUC (B is a monotone
#' transformation of A, so the ranking is the same), yet B has a worse Brier
#' score and a calibration slope near $1/2.5 = 0.4$: its probabilities are far
#' too extreme.
#'
#' **What this cell does.** Draws the calibration plot (observed event rate
#' against mean predicted risk, in 10 bins of predicted risk) and the decision
#' curve (net benefit against threshold) for both models, with "treat all"
#' ($\mathrm{NB} = \bar p - (1-\bar p)\frac{p_t}{1-p_t}$) and "treat none" (0).
#' **Output:** a two-panel figure.

#+ decision
net_benefit <- function(ph, y, pt) { treat <- ph >= pt; mean(treat & y == 1) - mean(treat & y == 0) * pt / (1 - pt) }   # (31.12)
pts <- seq(0.02, 0.6, length.out = 59); cols <- COL[c("blue", "red")]; pbar <- mean(y6)
show_plot("calibration_decision", function() {
  par(mfrow = c(1, 2))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "mean predicted risk (bin)", ylab = "observed event rate", main = "Calibration plot")
  abline(0, 1, lty = 2, col = COL["grey"])
  for (i in 1:2) {
    ph <- models[[i]]; g <- cut(ph, unique(quantile(ph, seq(0, 1, 0.1))), include.lowest = TRUE)
    lines(tapply(ph, g, mean), tapply(y6, g, mean), type = "o", pch = 19, col = cols[i])
  }
  legend("topleft", names(models), col = cols, lwd = 1, pch = 19, bty = "n", cex = 0.8)
  plot(NA, xlim = range(pts), ylim = c(-0.05, pbar + 0.02), xlab = "threshold probability p_t", ylab = "net benefit (31.12)", main = "Decision curve")
  for (i in 1:2) lines(pts, sapply(pts, net_benefit, ph = models[[i]], y = y6), col = cols[i], lwd = 2)
  lines(pts, pbar - (1 - pbar) * pts / (1 - pts), lty = 2, col = COL["grey"]); abline(h = 0)
  legend("topright", c(names(models), "treat all", "treat none"), col = c(cols, COL["grey"], "black"), lty = c(1, 1, 2, 1), bty = "n", cex = 0.8)
}, width = 10, height = 4.2)

#' **What you see.** Left: A follows the diagonal; B's points form an S around
#' it (too low at low risk, too high at high risk). Right: at most thresholds A
#' has the higher net benefit even though the AUCs are equal. Report all three:
#' discrimination, calibration and net benefit.
#'
#' # Problems
#'
#' ## Problem 1: AUC by counting pairs
#'
#' **Your task.** Eq. (31.8) says the AUC is the fraction of (case, control)
#' pairs in which the case scores higher. Compute it by comparing every case
#' score with every control score, and check it against the rank formula in
#' `auc`.
#'
#' **What you should see.** 17 of 20 pairs, AUC = 0.85 both ways.
#'
#' **Hint.** R: `outer(s_case, s_ctrl, ">")` builds the 4 x 5 table of comparisons.

#+ problem1
s_case <- c(0.9, 0.8, 0.6, 0.4); s_ctrl <- c(0.7, 0.5, 0.3, 0.2, 0.1)
exercise({
  wins <- outer(s_case, .___, ">")
  cat(sprintf("%d of %d pairs;  AUC = %.2f\n", sum(wins), length(wins), mean(wins)))
  check(auc(c(s_case, s_ctrl), c(rep(1, 4), rep(0, 5))), mean(wins), what = "rank-formula AUC")
})
## SOLUTION (uncomment to check)
# wins <- outer(s_case, s_ctrl, ">")
# cat(sprintf("%d of %d pairs;  AUC = %.2f\n", sum(wins), length(wins), mean(wins)))
# check(auc(c(s_case, s_ctrl), c(rep(1, 4), rep(0, 5))), mean(wins), what = "rank-formula AUC")

#' **Explanation.** The rank formula is the same count done efficiently (it is
#' the [Mann-Whitney](../../../glossary.md#mann-whitney-test) $U$ divided by $n_1 n_0$). Ties would count one half.
#'
#' ## Problem 2: Net benefit at one threshold
#'
#' **Your task.** Of $n = 1000$ patients, a model flags those with
#' $\hat p \ge 0.2$; among them 150 are true positives and 250 false positives.
#' The prevalence is 0.2. Compute the model's net benefit (eq. (31.12)) and that
#' of "treat all".
#'
#' **What you should see.** Model 0.0875; treat all 0.000.

#+ problem2
exercise({
  n_pat <- 1000; TP <- 150; FP <- 250; pt <- 0.2; prev <- 0.2
  odds <- pt / (1 - .___)
  nb_model <- TP / n_pat - FP / n_pat * odds
  nb_all <- prev - (1 - prev) * odds
  cat(sprintf("net benefit: model %.4f, treat all %.3f\n", nb_model, nb_all))
})
## SOLUTION (uncomment to check)
# n_pat <- 1000; TP <- 150; FP <- 250; pt <- 0.2; prev <- 0.2
# odds <- pt / (1 - pt)
# nb_model <- TP / n_pat - FP / n_pat * odds
# nb_all <- prev - (1 - prev) * odds
# cat(sprintf("net benefit: model %.4f, treat all %.3f\n", nb_model, nb_all))

#' **Explanation.** The factor $p_t/(1-p_t)$ is the exchange rate: choosing
#' $p_t = 0.2$ says one true positive is worth four false positives. The model
#' gives the benefit of 87.5 true positives per 1,000 with no false positives.
#'
#' ## Problem 3: Events per variable
#'
#' **Your task.** A study has 40 cases, 60 controls and 8 candidate predictors.
#' Compute EPV (eq. (31.12a)); then do the same for a transcriptome study with 30
#' cases, 30 controls and 20,000 genes.
#'
#' **What you should see.** 5.0 and 0.0015.

#+ problem3
exercise({
  epv <- function(cases, controls, predictors) min(cases, controls) / .___
  cat(sprintf("clinical model EPV = %.1f;  transcriptome EPV = %.4f\n", epv(40, 60, 8), epv(30, 30, 20000)))
})
## SOLUTION (uncomment to check)
# epv <- function(cases, controls, predictors) min(cases, controls) / predictors
# cat(sprintf("clinical model EPV = %.1f;  transcriptome EPV = %.4f\n", epv(40, 60, 8), epv(30, 30, 20000)))

#' **Explanation.** Even the clinical model is below the crude EPV $\ge 10$
#' heuristic; the transcriptome study is four orders of magnitude short, which
#' is why sections 2 to 4 found so much apparent signal in noise.
#'
#' ## What to take away
#'
#' 1. Training error is not performance; estimate risk on unseen samples.
#' 2. Every step that uses the data (selection, scaling, tuning) goes inside the
#'    CV loop; tune with nested CV.
#' 3. Split by the unit you will predict for (donor, patient, study).
#' 4. Lasso-selected feature lists are unstable; report selection frequencies.
#' 5. Report discrimination, calibration and net benefit, not AUC alone.
#'
#' **Next:** [Module 32](32_causal_inference.nb.html).
