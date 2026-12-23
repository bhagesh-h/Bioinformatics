#' ---
#' title: "Module 14 - Mixed, multilevel, and repeated-measures models"
#' output: html_notebook
#' ---
#'

#' # Module 14: Mixed, multilevel, and repeated-measures models
#'
#' **Curriculum link:** Topic 14, equations (14.1)-(14.8)
#' ([Topic 14](../../../docs/topics/topic-14-mixed-multilevel-and-repeated-measures-models.md))
#' **Assumes:** `01`, `11`, `13`.
#' **Reading order:** step 24 of 74, about 120 minutes.
#'
#' **Next:** [Module 49 Curves, qPCR and derived quantities](49_dose_response_and_qpcr.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 01 showed that 30 cells from one mouse are not 30
#' mice. Cells from the same mouse are alike, so they carry less information
#' than their number suggests. Module 11 gave us the [linear model](../../../docs/terms/linear-regression.md), which
#' assumes that every row of the data is independent of every other row.
#'
#' Those two facts do not fit together. If we give a linear model 360 cells
#' from 12 donors, it believes it has 360 independent facts. This module
#' repairs the model. We add one number per donor, the **donor effect**, and
#' let the model work out how large these effects are. The result is a
#' **[mixed model](../../../docs/terms/mixed-model.md)**. The same idea serves patients measured at several visits,
#' mice in litters and samples in hospitals.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | three analyses of the same clustered data, and which one lies | `tapply(value, donor, mean)` |
#' | the mixed model and the [covariance](../../../docs/terms/covariance.md) it implies, eqs. (14.1)-(14.3) | a covariance matrix drawn with `graphics::image` |
#' | how the model is fitted, eq. (14.4) | a function built by hand, then `lme4::lmer` |
#' | how far one small experiment can miss | repeating an experiment 2,000 times |
#' | partial pooling ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)), eqs. (14.5)-(14.6) | |
#' | random slopes for repeated measures | `(time | patient)` |
#' | the cluster sandwich, eq. (14.8), and when it fails | |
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
models <- course$library("models")
design <- course$library("design")
simulate <- course$library("simulate")
testing <- course$library("testing")

course$setup("14_mixed_models")
set.seed(14)

#' ## 1. One dataset, three analyses
#'
#' Twelve donors, six per condition, and 30 cells from each. The treatment
#' raises the marker by 0.5. Donors differ from each other with a
#' [standard deviation](../../../docs/terms/standard-deviation.md) of 0.6, and cells within a donor with a standard deviation
#' of 1. `simulate$clustered_sample` from Foundations 2 makes the donor levels
#' and the cells; we then add 0.5 to the treated donors.
#'

#+ clustered_data
n_donors <- 12
cells_per_donor <- 30
true_effect <- 0.5
sd_donor <- 0.6
sd_cell <- 1

sample_of_cells <- simulate$clustered_sample(n_donors, cells_per_donor, sd_donor, sd_cell)
donor <- sample_of_cells$unit
treated <- as.numeric(donor > 6)                  # donors 1-6 control, 7-12 treated
cells <- data.frame(donor = donor, treated = treated,
                    marker = sample_of_cells$values + true_effect * treated)
donor_means <- data.frame(treated = as.numeric(tapply(cells$treated, cells$donor, mean)),
                          marker = as.numeric(tapply(cells$marker, cells$donor, mean)))

course$show_plot("clustered_data", function() {
  colours <- ifelse(1:n_donors > 6, plots$PALETTE[["red"]], plots$PALETTE[["blue"]])
  graphics::plot(cells$donor + stats::runif(nrow(cells), -0.2, 0.2), cells$marker, pch = 19, cex = 0.4,
                 col = grDevices::adjustcolor(colours[cells$donor], 0.4), xaxt = "n",
                 xlab = "donor (blue: control, red: treated)", ylab = "marker",
                 main = "360 cells, but 12 donors (black bars: donor means)")
  graphics::axis(1, at = 1:n_donors)
  graphics::segments(1:n_donors - 0.35, donor_means$marker, 1:n_donors + 0.35, donor_means$marker, lwd = 3)
}, width = 9, height = 4)

#' **What you see.** The black bars move up and down from donor to donor,
#' even within one colour. That movement is the donor effect. It hits all 30
#' cells of a donor at once, so more cells per donor cannot average it away.
#'
#' Now two analyses we already know. The first treats all 360 cells as
#' independent. The second takes one mean per donor and compares 6 means with
#' 6 means. (The third, the mixed model, comes in section 3.)
#'

#+ two_analyses
naive <- testing$naive_ttest(cells$marker, cells$treated)
by_donor <- testing$unit_level_ttest(cells$marker, cells$donor, cells$treated)
X_cells <- cbind(intercept = 1, treated = cells$treated)
X_means <- cbind(intercept = 1, treated = donor_means$treated)
linear_cells <- models$linear_model(X_cells, cells$marker)
linear_means <- models$linear_model(X_means, donor_means$marker)
course$show_table(data.frame(
  estimate = c(linear_cells$coef[2], linear_means$coef[2]),
  standard_error = c(linear_cells$se[2], linear_means$se[2]),
  rows_used = c(360, 12),
  row.names = c("every cell is independent", "one mean per donor")))

#' **What you see.** Both analyses give the same estimate, because every donor
#' has the same number of cells. They disagree about its
#' [standard error](../../../docs/terms/standard-error.md): the cell-level one is several times smaller. It is
#' smaller because the model was told a falsehood, that it has 360 independent
#' rows. The second analysis is honest, and it is the
#' [pseudobulk](../../../docs/terms/pseudobulk.md) idea of single-cell work.
#'
#' Neither estimate has to be close to 0.5. With 12 donors, luck decides a
#' lot. Section 4 shows how much.
#'

#' ## 2. The model: one extra number per donor
#'
#' Write the marker of cell $i$ from donor $j$ as
#'
#' $$y_{ij} = \beta_0 + \beta_1 x_j + b_j + \varepsilon_{ij}, \qquad b_j \sim \mathcal{N}(0, \sigma_b^2), \quad \varepsilon_{ij} \sim \mathcal{N}(0, \sigma_e^2)$$
#'
#' where $x_j$ is 1 for a treated donor and 0 otherwise, $\beta_0$ is the
#' control mean, $\beta_1$ the treatment effect, $b_j$ the effect of donor $j$
#' and $\varepsilon_{ij}$ the noise of the single cell. $\sigma_b^2$ is the
#' [variance](../../../docs/terms/variance.md) between donors and $\sigma_e^2$ the variance between cells of one
#' donor.
#'
#' The two kinds of terms have names:
#'
#' - **[Fixed effects](../../../docs/terms/fixed-and-random-effects.md)**, $\beta_0$ and $\beta_1$: the questions we ask. We want
#'   their values.
#' - **Random effects**, $b_j$: these 12 donors are a sample from many possible
#'   donors. We mostly want to know how much donors vary, $\sigma_b^2$.
#'
#' A model with both is a *mixed* model. For all rows at once it reads
#' (eq. (14.1)) $\mathbf y = \mathbf X\boldsymbol\beta + \mathbf Z\mathbf b +
#' \boldsymbol\varepsilon$, where $\mathbf X$ is the
#' [design matrix](../../../docs/terms/design-matrix.md) of Module 11 and $\mathbf Z$ has one column per donor, with a
#' 1 in the rows of that donor.
#'
#' Two cells from the same donor share $b_j$. That makes them correlated. The
#' covariance of all rows is (eq. (14.2))
#'
#' $$\mathbf V = \sigma_b^2\,\mathbf Z\mathbf Z^\top + \sigma_e^2\,\mathbf I$$
#'
#' where $\mathbf I$ is the identity matrix. In words: the variance of one cell
#' is $\sigma_b^2 + \sigma_e^2$, the covariance of two cells is $\sigma_b^2$ if
#' they come from the same donor, and 0 if they do not. The
#' [correlation](../../../docs/terms/correlation.md) of two cells from one donor is therefore (eq. (14.3))
#'
#' $$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}$$
#'
#' the [intraclass correlation](../../../docs/terms/intraclass-correlation.md) (ICC) of Module 01. Let us draw both
#' assumptions, for 4 donors with 5 cells each.
#'

#+ covariance_blocks
small_donor <- rep(1:4, each = 5)
Z <- outer(small_donor, 1:4, "==") * 1                       # one column per donor
V_mixed <- sd_donor^2 * Z %*% t(Z) + sd_cell^2 * diag(20)
V_linear <- (sd_donor^2 + sd_cell^2) * diag(20)

course$show_plot("covariance_blocks", function() {
  graphics::par(mfrow = c(1, 2), pty = "s")
  blues <- grDevices::colorRampPalette(c("white", "#c6dbef", "#6baed6", "#08306b"))(60)
  draw <- function(V, main) {
    graphics::image(1:20, 1:20, V[, 20:1], zlim = c(0, 1.4), col = blues, xaxt = "n", yaxt = "n",
                    xlab = "", ylab = "", main = main, cex.main = 0.9)
    graphics::axis(1, at = seq(3, 18, 5), labels = paste("donor", 1:4), cex.axis = 0.8)
    graphics::axis(2, at = seq(18, 3, -5), labels = paste("donor", 1:4), cex.axis = 0.8)
  }
  draw(V_linear, "Linear model: every cell stands alone")
  draw(V_mixed, "Mixed model: donors form blocks")
}, width = 9.5, height = 4.8)
cat(sprintf("correlation of two cells from one donor: %.3f\n", design$intraclass_correlation(sd_donor, sd_cell)))

#' `outer(small_donor, 1:4, "==")` compares every cell with every donor number
#' and gives a table of TRUE and FALSE, which is $\mathbf Z$. **What you see.** Each row and each column is one cell. On the
#' left only the diagonal is filled: a cell varies with itself and with nothing
#' else. On the right each donor is a pale square: its cells vary together.
#' The whole difference between the two models is these squares.
#'

#' ## 3. Fitting the model by hand
#'
#' If we knew the two variances, the rest would be easy. We would weight the
#' rows by the inverse of $\mathbf V$, which is called
#' **generalised [least squares](../../../docs/terms/least-squares.md)** (eq. (14.4)):
#'
#' $$\hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf V^{-1}\mathbf X)^{-1}\mathbf X^\top\mathbf V^{-1}\mathbf y, \qquad \operatorname{Var}(\hat{\boldsymbol\beta}) = (\mathbf X^\top\mathbf V^{-1}\mathbf X)^{-1}$$
#'
#' With $\mathbf V = \sigma^2\mathbf I$ this is the least squares of Module 11.
#'
#' We do not know the variances, so we try values and keep the ones that make
#' the data most likely. Only the ratio $\lambda = \sigma_b^2/\sigma_e^2$ needs
#' a search; for each $\lambda$ the best $\sigma_e^2$ follows from a formula.
#' The score we maximise is the **restricted [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md)** (REML):
#'
#' $$\ell_R(\lambda) = -\tfrac{1}{2}\Big[(n - p)\log\hat\sigma_e^2(\lambda) + \textstyle\sum_j \log(1 + n_j\lambda) + \log\left|\mathbf X^\top\mathbf W\mathbf X\right|\Big] + \text{constant}$$
#'
#' where $n$ is the number of rows, $p$ the number of fixed effects, $n_j$ the
#' number of cells of donor $j$, $\mathbf W = \sigma_e^2\mathbf V^{-1}$ and
#' $\hat\sigma_e^2(\lambda)$ the weighted [residual](../../../docs/terms/residual.md) sum of squares divided by
#' $n - p$. "Restricted" means that it pays for the $p$ fixed effects. This is
#' the same repair as dividing by $n - 1$ instead of $n$ in a variance.
#'
#' One shortcut makes this fast. Multiplying by $\mathbf W$ only needs donor
#' means: subtract from every value the fraction $n_j\lambda/(1 + n_j\lambda)$
#' of its donor mean. No large matrix has to be inverted.
#'

#+ random_intercept_model
# Saved in the course library as biostat/models.R
# Mixed model with one random intercept per cluster, fitted by REML.
#   X        design matrix of the fixed effects, one row per observation
#   y        the outcome
#   cluster  the cluster (donor, patient, ...) of each row
#   df       degrees of freedom for the t distribution of the p-values; default:
#            number of clusters minus number of fixed effects, which suits
#            effects that are constant within a cluster
# Returns a list: coef, se, t, p (t distribution), p_normal, var_between,
# var_within, icc and cluster_effects (shrunken, eq. (14.6)).
random_intercept_model <- function(X, y, cluster, df = NULL) {
  cluster <- factor(cluster)
  index <- as.integer(cluster)
  sizes <- tabulate(index)
  n <- nrow(X)
  p <- ncol(X)

  # W times `columns`: take away part of each cluster mean
  weighted <- function(columns, ratio) {
    fraction <- sizes * ratio / (1 + sizes * ratio)
    columns - ((fraction / sizes) * rowsum(columns, index))[index, , drop = FALSE]
  }

  solve_for <- function(ratio) {
    WX <- weighted(X, ratio)
    information <- crossprod(X, WX)
    coef <- solve(information, crossprod(WX, y))
    residuals <- y - X %*% coef
    var_within <- sum(residuals * weighted(residuals, ratio)) / (n - p)
    score <- -0.5 * ((n - p) * log(var_within) + sum(log(1 + sizes * ratio)) +
                       as.numeric(determinant(information)$modulus))
    list(score = score, coef = coef[, 1], information = information,
         residuals = residuals[, 1], var_within = var_within)
  }

  # search the ratio on a log scale, then compare with "no cluster effect"
  best <- stats::optimise(function(log_ratio) solve_for(exp(log_ratio))$score, c(-12, 8), maximum = TRUE)
  ratio <- if (best$objective > solve_for(0)$score) exp(best$maximum) else 0
  fit <- solve_for(ratio)
  se <- sqrt(fit$var_within * diag(solve(fit$information)))
  t_value <- fit$coef / se
  if (is.null(df)) df <- length(sizes) - p
  raw <- rowsum(fit$residuals, index)[, 1] / sizes
  list(coef = fit$coef, se = se, t = t_value, df = df,
       p = 2 * stats::pt(abs(t_value), df, lower.tail = FALSE),
       p_normal = 2 * stats::pnorm(abs(t_value), lower.tail = FALSE),
       var_between = ratio * fit$var_within, var_within = fit$var_within, icc = ratio / (1 + ratio),
       cluster_effects = stats::setNames(sizes * ratio / (1 + sizes * ratio) * raw, levels(cluster)))
}

#' Three pieces are new. `as.integer(factor(cluster))` numbers the donors.
#' `rowsum(columns, index)` adds up the rows of each donor.
#' `stats::optimise` searches one number between two bounds.
#'
#' We now fit our 360 cells and check the answer against `lme4`.
#'

#+ fit_by_hand
ours <- models$random_intercept_model(X_cells, cells$marker, cells$donor)
reference <- lme4::lmer(marker ~ treated + (1 | donor), cells, REML = TRUE)
reference_se <- sqrt(as.matrix(stats::vcov(reference))["treated", "treated"])
course$check(unname(ours$coef[2]), unname(lme4::fixef(reference)["treated"]), tol = 1e-4, what = "the treatment effect")
course$check(unname(ours$se[2]), reference_se, tol = 1e-3, what = "its standard error")
cat(sprintf("variance between donors %.3f (true %.2f), within donors %.3f (true %.2f), ICC %.3f\n",
            ours$var_between, sd_donor^2, ours$var_within, sd_cell^2, ours$icc))

course$show_table(data.frame(
  estimate = c(linear_cells$coef[2], linear_means$coef[2], ours$coef[2]),
  standard_error = c(linear_cells$se[2], linear_means$se[2], ours$se[2]),
  p_value = sprintf("%.2g", c(naive, by_donor, ours$p[2])),
  row.names = c("every cell is independent", "one mean per donor", "mixed model")), digits = 4)

#' **What you see.** Our function and `lme4` agree. The mixed model used
#' all 360 cells, yet it reports the same standard error as the 12 donor means.
#' It found the donor differences in the data and allowed for them. For equal
#' numbers of cells per donor the two honest analyses always agree like this.
#'
#' **Which distribution for the [p-value](../../../docs/terms/p-value.md)?** The estimate divided by its
#' standard error is a $t$ value. We compare it with a
#' [$t$ distribution](../../../docs/terms/t-distribution.md) with 10 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md): 12 donors minus 2 fixed
#' effects. `lme4` prints the $t$ value and no p-value, and leaves this choice to
#' you. Taking the [normal distribution](../../../docs/terms/normal-distribution.md) would assume that the variances are
#' known exactly. With few donors they are not. Luke
#' (2017) compared the options by simulation: normal p-values fall below 0.05
#' too often in small samples, while the Kenward-Roger and Satterthwaite
#' degrees of freedom stay close to 5%. For our balanced design those methods
#' also give 10.
#'

#' ### Example 1: The design effect, from the fitted model
#'
#' **Goal.** Module 01 said that [clustering](../../../docs/terms/clustering.md) inflates the variance of a mean by
#' the [design effect](../../../docs/terms/design-effect.md) $1 + (m - 1)\rho$, with $m$ cells per donor. Compute it
#' from the fitted ICC. Its square root should be the ratio of the honest to
#' the naive standard error.
#'

#+ example_1
fitted_effect <- design$design_effect(cells_per_donor, ours$icc)
true_icc <- design$intraclass_correlation(sd_donor, sd_cell)
cat(sprintf("fitted ICC %.3f, design effect %.1f, square root %.2f\n", ours$icc, fitted_effect, sqrt(fitted_effect)))
cat(sprintf("standard errors: honest / naive = %.2f\n", ours$se[2] / linear_cells$se[2]))
cat(sprintf("true ICC %.3f, true design effect %.1f\n", true_icc, design$design_effect(cells_per_donor, true_icc)))

#' **What you see.** The two ratios nearly agree. The fitted ICC is not equal
#' to the true one, because 12 donors give only a rough idea of how much
#' donors vary.
#'
#' **Why.** The mixed model is the rule of Module 01, built into a model. It
#' also works when donors have different numbers of cells, where the simple
#' formula does not.
#'

#' ## 4. How far can one experiment miss?
#'
#' Our estimate came from one draw of 12 donors. The spread of such estimates
#' is known from eq. (1.5): the difference of two means of 6 donors has the
#' standard deviation
#'
#' $$\sqrt{\tfrac{2}{6}\left(\sigma_b^2 + \sigma_e^2/m\right)} = \sqrt{\tfrac{2}{6}\left(0.36 + 1/30\right)} = 0.36$$
#'
#' That is almost as large as the effect of 0.5. To see it, we repeat the whole
#' experiment 2,000 times. Then we repeat it with **no** treatment effect and
#' count how often each analysis still reports p < 0.05.
#'

#+ repeated_experiments
# Simulate one experiment. Returns the estimate and the p-value of each analysis.
one_experiment <- function(effect, donors_per_group = 6, per_donor = 30) {
  drawn <- simulate$clustered_sample(2 * donors_per_group, per_donor, sd_donor, sd_cell)
  x <- as.numeric(drawn$unit > donors_per_group)
  y <- drawn$values + effect * x
  mixed <- models$random_intercept_model(cbind(1, x), y, drawn$unit)
  c("estimate" = mixed$coef[[2]],
    "every cell is independent" = testing$naive_ttest(y, x),
    "mixed model, normal p" = mixed$p_normal[[2]],
    "mixed model, t with 10 df" = mixed$p[[2]],
    "one mean per donor" = testing$unit_level_ttest(y, drawn$unit, x))
}

estimates <- replicate(2000, one_experiment(0.5))["estimate", ]
no_effect <- t(replicate(2000, one_experiment(0)))
cat(sprintf("standard deviation of the 2,000 estimates: %.2f\n", stats::sd(estimates)))
cat(sprintf("middle 95%% of the estimates: %.2f to %.2f\n",
            stats::quantile(estimates, 0.025), stats::quantile(estimates, 0.975)))
false_positives <- colMeans(no_effect[, -1] < 0.05)
course$show_table(data.frame(false_positive_rate = false_positives))

course$show_plot("repeated_experiments", function() {
  graphics::layout(matrix(1:2, 1), widths = c(1, 1.15))
  graphics::hist(estimates, breaks = 50, col = plots$PALETTE[["blue"]], border = "white",
                 xlab = "estimated effect", ylab = "number of experiments", main = "The same experiment, 2,000 times")
  graphics::abline(v = 0.5, lty = 2, lwd = 2)
  graphics::abline(v = ours$coef[2], col = plots$PALETTE[["red"]], lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.75, lwd = 2, lty = c(2, 1),
                   col = c("black", plots$PALETTE[["red"]]), legend = c("true effect, 0.5", "our experiment"))
  graphics::par(mar = c(5, 11, 4, 1))
  graphics::barplot(rev(false_positives), horiz = TRUE, las = 1, cex.names = 0.8,
                    col = plots$PALETTE[c("green", "green", "orange", "red")],
                    xlab = "share of p < 0.05 when nothing happens",
                    main = "Only the donor-aware analyses keep to 5%", cex.main = 0.95)
  graphics::abline(v = 0.05, lty = 2)
}, width = 11.5, height = 4.2)

#' **What you see.** Left: the estimates centre on 0.5, but single experiments
#' run from below 0 to above 1. A small study can report an effect that is far
#' too large, or that points the wrong way. Gelman and Carlin (2014) call these
#' type M (magnitude) and type S (sign) errors.
#'
#' Right: treating cells as independent gives a "discovery" in about half of
#' the experiments in which nothing happened. The mixed model with normal
#' p-values is much better but still above 5%. The mixed model with the $t$
#' distribution and the donor means are both close to 5%.
#'
#' This mistake is common. Aarts et al. (2014) looked at 314 papers in leading
#' neuroscience journals and found nested data like ours in 53% of them. They also
#' showed that ignoring the nesting can push the false positive rate up to 80%.
#'

#' ## 5. Partial pooling: small donors borrow from the rest
#'
#' So far every donor had 30 cells. In real data one donor has 2 cells and
#' another 80. How should we estimate the level of the donor with 2 cells? Its
#' own mean is unbiased but very noisy. The mean of all donors is steady but
#' ignores that this donor may differ. The mixed model takes a weighted
#' compromise (eq. (14.6)):
#'
#' $$\hat b_j = \underbrace{\frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2/n_j}}_{\text{fraction kept}}\;\big(\bar y_j - \hat\mu_j\big)$$
#'
#' where $\hat b_j$ is the predicted effect of donor $j$, $n_j$ its number of
#' cells, $\bar y_j$ its raw mean and $\hat\mu_j$ the mean that the fixed
#' effects predict for it. The fraction is close to 1 when the donor has many
#' cells and close to 0 when it has few. Pulling a noisy value toward the
#' centre is called **shrinkage**.
#'

#+ partial_pooling
cell_counts <- c(2, 3, 5, 8, 12, 20, 40, 80, 2, 4, 30, 60)
unequal_donor <- rep(1:12, cell_counts)
true_level <- stats::rnorm(12, 0, 0.5)
y_unequal <- true_level[unequal_donor] + stats::rnorm(length(unequal_donor), 0, 1.5)
unequal_fit <- models$random_intercept_model(matrix(1, length(y_unequal), 1), y_unequal, unequal_donor)
overall <- unequal_fit$coef[1]
raw_level <- as.numeric(tapply(y_unequal, unequal_donor, mean)) - overall
shrunken <- unname(unequal_fit$cluster_effects)

course$show_plot("partial_pooling", function() {
  graphics::plot(cell_counts, raw_level, log = "x", type = "n", xaxt = "n",
                 xlab = "cells from this donor", ylab = "donor level minus overall mean",
                 main = "The fewer the cells, the stronger the pull toward the overall mean")
  graphics::axis(1, at = c(2, 5, 10, 20, 50, 80))
  graphics::abline(h = 0)
  moved <- abs(raw_level - shrunken) > 0.02           # arrows() warns about arrows of length zero
  graphics::arrows(cell_counts[moved], raw_level[moved], cell_counts[moved], shrunken[moved],
                   length = 0.07, col = plots$PALETTE[["grey"]])
  graphics::points(cell_counts, raw_level, pch = 19, col = plots$PALETTE[["red"]])
  graphics::points(cell_counts, shrunken, pch = 19, col = plots$PALETTE[["blue"]])
  graphics::legend("bottomright", bty = "n", cex = 0.8, pch = 19, col = plots$PALETTE[c("red", "blue")],
                   legend = c("raw donor mean", "after shrinkage"))
}, width = 8, height = 4.4)

#' **What you see.** Each arrow starts at the raw mean (red) and ends at the
#' shrunken value (blue). On the left, donors with few cells move far. On the
#' right, donors with many cells barely move.
#'
#' Laird and Ware (1982) introduced this family of models for repeated
#' measurements and described the estimates as a mix of empirical Bayes and
#' maximum likelihood. Module 33 builds on the same idea, and Applied 20 uses
#' it to steady the variances of thousands of genes.
#'
#' Is shrinkage really better? One dataset cannot tell, so we repeat it and
#' measure how far each estimate is from the true donor level.
#'

#+ pooling_errors
# Squared errors of three estimates of the donor levels, one row per donor.
pooling_errors <- function() {
  level <- stats::rnorm(12, 0, 0.5)
  y <- level[unequal_donor] + stats::rnorm(length(unequal_donor), 0, 1.5)
  fit <- models$random_intercept_model(matrix(1, length(y), 1), y, unequal_donor)
  own_mean <- as.numeric(rowsum(y, unequal_donor)) / cell_counts
  pooled <- fit$coef[1] + unname(fit$cluster_effects)
  cbind(own_mean = (own_mean - level)^2, overall_mean_for_all = (fit$coef[1] - level)^2,
        shrunken = (pooled - level)^2)
}

mean_squared <- Reduce(`+`, lapply(1:1000, function(i) pooling_errors())) / 1000
few <- cell_counts <= 5
course$show_table(rbind("donors with 2-5 cells" = sqrt(colMeans(mean_squared[few, ])),
                        "donors with 8-80 cells" = sqrt(colMeans(mean_squared[!few, ]))), digits = 2)

#' **What you see.** The numbers are typical errors, so smaller is better. For
#' donors with few cells, their own mean is the worst choice. For donors with
#' many cells, using the overall mean is the worst choice. The shrunken value
#' is the best in both rows, and nobody had to tell it which donors to distrust.
#'

#' ### Example 2: The fraction kept, by hand
#'
#' **Goal.** With $\sigma_b^2 = 0.25$ and $\sigma_e^2 = 2.25$ (the values used
#' above), compute the fraction kept for donors with 2, 10 and 80 cells.
#'

#+ example_2
for (n_j in c(2, 10, 80)) {
  cat(sprintf("%2d cells: %.2f of the raw deviation is kept\n", n_j, 0.25 / (0.25 + 2.25 / n_j)))
}

#' **What you see.** 0.18, 0.53 and 0.90.
#'
#' **Why.** A mean of 2 cells has noise variance $2.25/2 = 1.125$, more than
#' four times the variance between donors. Most of what makes that donor look
#' special is noise, so most of it is removed.
#'

#' ## 6. Repeated measures: when the slope differs too
#'
#' Now 20 patients, each measured at 6 visits. Patients start at different
#' levels, as donors did. They also *change* at different speeds. A model with
#' only a donor intercept allows for the first difference and not for the
#' second. We add a second random effect, one slope per patient:
#'
#' $$y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i})\,t_{ij} + \varepsilon_{ij}$$
#'
#' where $y_{ij}$ is the value of patient $i$ at visit $j$, $t_{ij}$ the time,
#' $\beta_1$ the average slope, and $b_{0i}$ and $b_{1i}$ how far patient $i$
#' is from the average intercept and slope. In `lme4` this is
#' `(time | patient)`.
#'
#' There is also a simple honest analysis, the counterpart of the donor means:
#' fit one line per patient, then analyse the 20 slopes as 20 independent
#' numbers. Matthews et al. (1990) recommend such **summary measures** for
#' repeated measurements in medical studies.
#'

#+ random_slopes
n_patients <- 20
visits <- 0:5

# One row per patient and visit; patients differ in level and in slope.
simulate_visits <- function(average_slope) {
  level <- stats::rnorm(n_patients, 5, 1)
  slope <- stats::rnorm(n_patients, average_slope, 0.4)
  patient <- rep(1:n_patients, each = 6)
  time <- rep(visits, n_patients)
  data.frame(patient = patient, time = time,
             y = level[patient] + slope[patient] * time + stats::rnorm(n_patients * 6, 0, 0.5))
}

long <- simulate_visits(0.3)
intercept_only <- models$random_intercept_model(cbind(1, long$time), long$y, long$patient, df = 99)
with_slopes <- lme4::lmer(y ~ time + (time | patient), long, REML = TRUE)

# The least-squares slope of each patient.
patient_slopes <- function(data) {
  centred <- visits - mean(visits)
  colSums(matrix(data$y, nrow = 6) * centred) / sum(centred^2)
}

slopes <- patient_slopes(long)
course$show_table(data.frame(
  average_slope = c(intercept_only$coef[2], lme4::fixef(with_slopes)["time"], mean(slopes)),
  standard_error = c(intercept_only$se[2], sqrt(as.matrix(stats::vcov(with_slopes))["time", "time"]),
                     stats::sd(slopes) / sqrt(n_patients)),
  row.names = c("random intercept only", "random intercept and slope", "one slope per patient, then their mean")), digits = 4)

course$show_plot("random_slopes", function() {
  graphics::plot(NA, xlim = c(0, 5), ylim = range(long$y), xlab = "visit", ylab = "y",
                 main = "20 patients: different levels and different slopes")
  for (one in split(long, long$patient)) graphics::lines(one$time, one$y, col = plots$PALETTE[["light"]])
  graphics::abline(lme4::fixef(with_slopes), col = plots$PALETTE[["red"]], lwd = 3)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 3, col = plots$PALETTE[["red"]], legend = "average line")
}, width = 7, height = 4.4)

#' **What you see.** The grey lines fan out: some patients rise, some fall. All
#' three analyses give the same average slope. The model with only a random
#' intercept reports a standard error about half as large as the other two. It
#' assumes that all patients share one slope, so it takes 120 values as strong
#' evidence about it. The other two know that there are only 20 slopes.
#'
#' What does this cost? We set the average slope to 0 and count false
#' positives, as in section 4.
#'

#+ slope_false_positives
# p-values for the average slope when its true value is 0.
slope_pvalues <- function() {
  data <- simulate_visits(0)
  c(models$random_intercept_model(cbind(1, data$time), data$y, data$patient, df = 99)$p[2],
    stats::t.test(patient_slopes(data))$p.value)
}

rates <- rowMeans(replicate(1000, slope_pvalues()) < 0.05)
cat(sprintf("false positive rate: random intercept only %.0f%%, one slope per patient %.0f%%\n",
            100 * rates[1], 100 * rates[2]))

#' **What you see.** With only a random intercept, the test reports a trend in
#' about 3 of 10 studies in which there is none. The summary measure keeps to 5%.
#'
#' **Rule.** If an effect can differ between patients and you test that effect,
#' give it a random slope. Barr et al. (2013) showed by simulation that mixed
#' models generalise best when they contain every random effect that the design
#' calls for, and that models with only random intercepts do worse.
#'

#' ## 7. The cluster sandwich needs many clusters
#'
#' There is another way to get honest standard errors. Fit the ordinary model,
#' then repair only its standard errors, by looking at how the residuals of
#' each cluster add up. Module 11 used this idea for unequal variances. For
#' clusters it reads (eq. (14.8), for a linear model with a simple working
#' covariance)
#'
#' $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = (\mathbf X^\top\mathbf X)^{-1}\Big(\sum_{j=1}^{J}\mathbf X_j^\top\mathbf e_j\mathbf e_j^\top\mathbf X_j\Big)(\mathbf X^\top\mathbf X)^{-1}$$
#'
#' where $J$ is the number of clusters, and $\mathbf X_j$ and $\mathbf e_j$ are
#' the rows of the design matrix and the residuals of cluster $j$. The two
#' outer terms are the bread and the sum is the meat, hence **sandwich**.
#' **Generalised estimating equations** (GEE) use it for counts and yes/no
#' outcomes too.
#'
#' It needs no assumption about how the cells of a donor are correlated. The
#' price: it learns the variance from $J$ clusters, so $J$ must be large.
#'

#+ cluster_sandwich
# Saved in the course library as biostat/models.R
# Standard errors that allow for correlation within clusters (eq. (14.8) with
# an independence working covariance).
cluster_sandwich <- function(X, residuals, cluster) {
  bread <- solve(crossprod(X))
  cluster_scores <- rowsum(X * as.numeric(residuals), cluster)      # one row per cluster: X_j' e_j
  sqrt(diag(bread %*% crossprod(cluster_scores) %*% bread))
}

#+ sandwich_clusters
# No true effect; p-values from the sandwich and from the mixed model with a t distribution.
few_cluster_pvalues <- function(n_clusters) {
  drawn <- simulate$clustered_sample(n_clusters, 10, 1, 1)
  X <- cbind(1, drawn$unit %% 2)
  coef <- solve(crossprod(X), crossprod(X, drawn$values))
  se <- models$cluster_sandwich(X, drawn$values - X %*% coef, drawn$unit)
  c(2 * stats::pnorm(abs(coef[2] / se[2]), lower.tail = FALSE),
    models$random_intercept_model(X, drawn$values, drawn$unit)$p[2])
}

cluster_numbers <- c(6, 10, 20, 40, 80)
rates <- t(sapply(cluster_numbers, function(J) rowMeans(replicate(2000, few_cluster_pvalues(J)) < 0.05)))
course$show_table(data.frame(clusters = cluster_numbers, sandwich = rates[, 1], mixed_model_t = rates[, 2]))

course$show_plot("sandwich_clusters", function() {
  graphics::plot(cluster_numbers, rates[, 1], type = "o", pch = 19, col = plots$PALETTE[["red"]],
                 ylim = c(0, max(rates)), xlab = "number of clusters", ylab = "false positive rate",
                 main = "The sandwich needs many clusters")
  graphics::lines(cluster_numbers, rates[, 2], type = "o", pch = 15, col = plots$PALETTE[["green"]])
  graphics::abline(h = 0.05, lty = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, pch = c(19, 15), lty = 1, col = plots$PALETTE[c("red", "green")],
                   legend = c("sandwich, normal p-values", "mixed model, t p-values"))
}, width = 7, height = 4)

#' **What you see.** With 6 clusters the sandwich raises a false alarm three to
#' four times as often as promised. The rate falls as clusters are added and is close to 5%
#' only with 80. The mixed model with a $t$ distribution is close to 5%
#' everywhere. Mancl and DeRouen (2001) saw the same with 10 to 40 subjects: the
#' robust test rejected up to 2 to 3 times too often. They proposed a
#' correction for it.
#'
#' An experiment with 6 mice is therefore no place for an uncorrected sandwich.
#' A survey with 200 families is.
#'

#' ## 8. Which analysis should I use?
#'
#' | Situation | Use |
#' |---|---|
#' | Each donor has one condition, similar numbers of cells | one mean per donor and a [t-test](../../../docs/terms/t-test.md) |
#' | Very different numbers of cells, or [covariates](../../../docs/terms/covariate.md) that vary within a donor | mixed model with $t$ p-values |
#' | Repeated visits, question about change over time | one slope per patient, or a mixed model with random slopes |
#' | Many clusters (80 or more), correlation of unknown shape | GEE with the sandwich |
#'
#' If two honest analyses are possible, start with the simpler one. The mixed
#' model earns its place when the data are unbalanced or the question is about
#' the variation itself.
#'

#' ## What to take away
#'
#' 1. Rows from one donor share that donor's effect, so they are correlated. A
#'    model that ignores this reports standard errors that are too small.
#' 2. A mixed model adds one random effect per donor and estimates how much
#'    donors vary. For equal numbers of cells it agrees with the donor means.
#' 3. With few donors take p-values from a $t$ distribution, not the normal.
#' 4. A correct analysis of 12 donors is still a rough answer.
#' 5. Shrinkage pulls noisy donor means toward the centre, and the pull is
#'    strongest where there is least data.
#' 6. If you test an effect that differs between patients, give it a random
#'    slope, or analyse one slope per patient.
#' 7. The cluster sandwich needs many clusters.
#'
#' ## Sources
#'
#' - Aarts E, et al. (2014). A solution to dependency: using multilevel analysis to accommodate nested data. *Nature Neuroscience* 17:491-496. [doi](https://doi.org/10.1038/nn.3648)
#' - Barr DJ, Levy R, Scheepers C, Tily HJ (2013). Random effects structure for confirmatory hypothesis testing: keep it maximal. *Journal of Memory and Language* 68(3):255-278. [doi](https://doi.org/10.1016/j.jml.2012.11.001)
#' - Gelman A, Carlin J (2014). Beyond power calculations: assessing Type S (sign) and Type M (magnitude) errors. *Perspectives on Psychological Science* 9(6):641-651. [doi](https://doi.org/10.1177/1745691614551642)
#' - Laird NM, Ware JH (1982). Random-effects models for longitudinal data. *Biometrics* 38(4):963-974. [PubMed](https://pubmed.ncbi.nlm.nih.gov/7168798/)
#' - Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
#' - Mancl LA, DeRouen TA (2001). A covariance estimator for GEE with improved small-sample properties. *Biometrics* 57(1):126-134. [doi](https://doi.org/10.1111/j.0006-341x.2001.00126.x)
#' - Matthews JN, Altman DG, Campbell MJ, Royston P (1990). Analysis of serial measurements in medical research. *BMJ* 300(6719):230-235. [doi](https://doi.org/10.1136/bmj.300.6719.230)
#'
#' **Next:** [Module 49 Curves, qPCR and derived quantities](49_dose_response_and_qpcr.nb.html).
#'
