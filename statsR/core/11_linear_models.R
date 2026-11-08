#' ---
#' title: "Module 11 - [Linear regression](../../../glossary.md#linear-regression) as the core framework"
#' output: html_notebook
#' ---
#'

#' # Module 11: Linear regression as the core framework
#'
#' **Curriculum link:** `stats.md` -> Topic 11, equations (11.1)-(11.13)
#' ([Topic 11](../../../stats.md#topic-11-linear-regression-as-the-core-framework))
#' **Assumes:** `F6`, `07`, `10`.
#'
#' **Next:** [Module 12 ANOVA and contrasts](12_anova_and_contrasts.nb.html).
#'
#' ## Where we are
#'
#' Module 10 measured how two variables move together. A [correlation](../../../glossary.md#correlation) is one
#' number; a **linear model** writes the relationship as an equation, can
#' hold other variables fixed while it looks at one, and says how sure it is
#' of every part. F6 fitted one straight line with one predictor. Real
#' experiments have several: a gene's expression depends on age *and* sex
#' *and* treatment *and* batch. This module fits them all at once with
#' matrices, and builds the tools to check the fit.
#'
#' Almost everything later is a linear model in disguise: the [t-test](../../../glossary.md#t-test)
#' (Module 07, eq. (7.5)), [ANOVA](../../../glossary.md#anova) (12), [GLMs](../../../glossary.md#generalised-linear-model) (13), [mixed models](../../../glossary.md#mixed-model) (14), batch
#' correction (19) and the RNA-seq pipelines (20). So the fitting code
#' becomes a function in the library, `models$linear_model`, that returns a
#' model object later modules reuse.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the model $\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon$ and [least squares](../../../glossary.md#least-squares) with matrices, eqs. (11.1)-(11.3) | `%*%`, `t()`, `solve()`; a function that returns a model object |
#' | [standard errors](../../../glossary.md#standard-error) and t tests, what one coefficient means, eqs. (11.4)-(11.5a) | a coefficient plot |
#' | nested F tests and $R^2$, eqs. (11.6)-(11.7) | |
#' | confidence versus [prediction intervals](../../../glossary.md#prediction-interval), eqs. (11.8)-(11.9) | |
#' | [leverage](../../../glossary.md#leverage-and-cooks-distance), Cook's distance and [VIF](../../../glossary.md#variance-inflation-factor), eqs. (11.10)-(11.12) | [residual](../../../glossary.md#residual) diagnostic plots |
#' | curves with a linear model: [splines](../../../glossary.md#spline), eq. (11.13) | `splines::bs` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
estimation <- course$library("estimation")

course$setup("11_linear_models")
set.seed(711)

#' ## 1. Many predictors at once: the model as matrices
#'
#' Sixty people: a gene's expression, their age and their sex. Expression
#' rises with age, and is higher in one sex at any age. One equation holds it
#' all (eq. (11.1)):
#'
#' $$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon, \qquad \mathbb{E}[\boldsymbol\varepsilon] = \mathbf{0}, \quad \operatorname{Var}(\boldsymbol\varepsilon) = \sigma^2\mathbf{I}$$
#'
#' where $\mathbf y$ lists the $n$ outcomes, $\mathbf X$ is the **design
#' matrix** with one row per person and one column per coefficient (a column
#' of 1s for the intercept, then age, then sex coded 0/1), $\boldsymbol\beta$
#' lists the $p$ coefficients, and $\boldsymbol\varepsilon$ the errors, with
#' mean 0 and the same [variance](../../../glossary.md#variance) $\sigma^2$ for everyone, independent of each
#' other ($\mathbf I$ is the identity matrix). Row $i$ reads
#' $y_i = \beta_0 + \beta_1\,\text{age}_i + \beta_2\,\text{sex}_i + \varepsilon_i$.
#'
#' Least squares picks the $\boldsymbol\beta$ with the smallest sum of
#' squared residuals (F6). With matrices the answer is one line (eqs.
#' (11.2)-(11.3)):
#'
#' $$\hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}, \qquad \hat{\mathbf y} = \mathbf{H}\mathbf y, \quad \mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top$$
#'
#' where $\mathbf X^\top$ is the transpose (rows and columns swapped),
#' $(\cdot)^{-1}$ the matrix inverse, and $\mathbf H$ the **hat matrix**: it
#' turns the outcomes into the fitted values ("puts the hat on $y$").
#' Geometrically, $\hat{\mathbf y}$ is the shadow of $\mathbf y$ on the space
#' the columns of $\mathbf X$ span (Topic 16).
#'
#' In R `%*%` multiplies matrices, `t()` transposes and `solve()` inverts. We
#' first build $\mathbf X$ and compute $\hat{\boldsymbol\beta}$ by hand.

#+ by_hand
n <- 60
people <- data.frame(age = stats::runif(n, 20, 70), sex = stats::rbinom(n, 1, 0.5))
people$expression <- 5 + 0.04 * people$age + 0.8 * people$sex + stats::rnorm(n, 0, 0.7)

X <- cbind(intercept = 1, age = people$age, sex = people$sex)
y <- people$expression
beta <- solve(t(X) %*% X) %*% t(X) %*% y
cat("X has", nrow(X), "rows and", ncol(X), "columns; first rows:\n")
print(round(X[1:3, ], 2))
cat("beta-hat (intercept, age, sex):", round(beta, 4), "\n")

#' **What you see.** $\mathbf X$ has 60 rows and 3 columns. The estimates are
#' close to the truth we built in (5, 0.04 and 0.8), but not equal to it:
#' the noise moves them a little.
#'
#' Everything else a linear model reports follows from the same few
#' matrices, so the library function returns a **model object** (a list, as
#' with the distributions of F3): the results are its elements, and a few
#' functions inside it answer questions about the fit. Section 2 explains the
#' standard errors and t values, section 4 the intervals, section 5 the
#' leverage.

#+ linear_model_function
# Saved in the course library as biostat/models.R
# A linear model y = X beta + error, fitted by least squares with matrices
# (eqs. (11.1)-(11.5)).
#   X      the n x p design matrix: a column of 1s, then one column per predictor
#   y      the n outcomes
#   names  one name per column of X
# Returns a list: coef, se, fitted, residuals, rss, df_residual, sigma,
# leverage (the diagonal of the hat matrix), and the functions table(),
# intervals(level), r_squared(), predict(x_new, interval, level) and
# cooks_distance().
linear_model <- function(X, y, names = colnames(X)) {
  xtx_inverse <- solve(t(X) %*% X)
  coef <- as.vector(xtx_inverse %*% t(X) %*% y)                 # eq. (11.2)
  fitted <- as.vector(X %*% coef)
  residuals <- y - fitted
  rss <- sum(residuals^2)
  df_residual <- nrow(X) - ncol(X)
  sigma <- sqrt(rss / df_residual)                              # eq. (11.4)
  se <- sigma * sqrt(diag(xtx_inverse))
  leverage <- rowSums((X %*% xtx_inverse) * X)                  # h_ii for every row (eq. (11.10))
  model <- list(X = X, y = y, names = names, n = nrow(X), p = ncol(X), coef = coef, se = se,
                fitted = fitted, residuals = residuals, rss = rss, df_residual = df_residual,
                sigma = sigma, leverage = leverage, xtx_inverse = xtx_inverse)
  model$table <- function() {                                   # eq. (11.5)
    t_value <- coef / se
    data.frame(estimate = coef, SE = se, t = t_value,
               p = 2 * stats::pt(abs(t_value), df_residual, lower.tail = FALSE), row.names = names)
  }
  model$intervals <- function(level = 0.95) {
    cutoff <- stats::qt(1 - (1 - level) / 2, df_residual)
    lapply(seq_along(coef), function(j)
      estimation$new_interval(coef[j], coef[j] - cutoff * se[j], coef[j] + cutoff * se[j], level))
  }
  model$r_squared <- function() 1 - rss / sum((y - mean(y))^2)  # eq. (11.7)
  model$predict <- function(x_new, interval = "confidence", level = 0.95) {   # eqs. (11.8)-(11.9)
    if (is.null(dim(x_new))) x_new <- matrix(x_new, nrow = 1)
    fit <- as.vector(x_new %*% coef)
    spread <- rowSums((x_new %*% xtx_inverse) * x_new)
    if (interval == "prediction") spread <- 1 + spread
    half <- stats::qt(1 - (1 - level) / 2, df_residual) * sigma * sqrt(spread)
    data.frame(fit = fit, low = fit - half, high = fit + half)
  }
  model$cooks_distance <- function() {                          # eqs. (11.10)-(11.11)
    standardised <- residuals / (sigma * sqrt(1 - leverage))
    standardised^2 / ncol(X) * leverage / (1 - leverage)
  }
  model
}

#' A few lines need a word. `as.vector` turns a one-column matrix into a
#' plain vector. `diag` takes the diagonal of a matrix. The leverage line
#' computes $\mathbf x_i^\top(\mathbf X^\top\mathbf X)^{-1}\mathbf x_i$ for
#' every row at once: multiply element by element, then add along each row
#' (`rowSums`). The functions inside the list can use `coef`, `se` and the
#' rest because they were made inside `linear_model` (F2). Now fit the model
#' and compare with `stats::lm`:

#+ fig_two_lines
model <- linear_model(X, y)
reference <- stats::lm(expression ~ age + sex, data = people)
comparison <- model$table()
comparison$lm_estimate <- stats::coef(reference)
comparison$lm_SE <- summary(reference)$coefficients[, "Std. Error"]
course$show_table(comparison, digits = 4)

course$show_plot("two_lines", function() {
  sex_colours <- c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]])
  graphics::plot(people$age, people$expression, pch = 19, cex = 0.7, col = sex_colours[people$sex + 1],
                 xlab = "age", ylab = "expression",
                 main = sprintf("Common slope %.3f per year; gap between the sexes %.2f", model$coef[2], model$coef[3]))
  for (sex in 0:1) graphics::abline(model$coef[1] + model$coef[3] * sex, model$coef[2], col = sex_colours[sex + 1], lwd = 2)
  graphics::legend("topleft", bty = "n", pch = 19, col = sex_colours, legend = c("sex = 0", "sex = 1"))
}, width = 6.5, height = 3.8)

#' **What you see.** Our function reproduces `lm` to every digit. The fitted
#' model is two parallel lines: the intercept places the blue line, the age
#' coefficient is their common slope, and the sex coefficient is the vertical
#' gap between them. That gap is the difference between the sexes **at the
#' same age** (eq. (11.5a)):
#'
#' $$\beta_j = \mathbb{E}\big[y \mid x_j = v + 1,\ \mathbf{x}_{-j}\big] - \mathbb{E}\big[y \mid x_j = v,\ \mathbf{x}_{-j}\big]$$
#'
#' where $\mathbf x_{-j}$ are all the other predictors, held at the same
#' values. If the two sexes had different ages, a simple difference of means
#' would mix the sex effect with the age effect; the model separates them.
#' That is what "adjusting for" a variable means.
#'

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("11.1", "11.2", "11.3", "11.5a")

#' ## 2. How sure are we of each coefficient?
#'
#' Each estimate would come out a little different in a new sample. Its
#' variance follows from the same matrices (eq. (11.4)):
#'
#' $$\operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1}, \qquad \hat\sigma^2 = \frac{\|\mathbf{y}-\hat{\mathbf{y}}\|^2}{n-p}$$
#'
#' where $\|\mathbf y - \hat{\mathbf y}\|^2$ is the residual sum of squares
#' and $n - p$ its [degrees of freedom](../../../glossary.md#degrees-of-freedom) (one is used up by every coefficient).
#' The standard errors are the square roots of the diagonal. Each
#' coefficient then gets a t statistic (eq. (11.5)):
#'
#' $$t_j = \frac{\hat\beta_j}{\widehat{\operatorname{SE}}(\hat\beta_j)} \ \sim\ t_{n-p} \quad\text{under } H_0:\beta_j = 0.$$
#'
#' A **coefficient plot** shows every estimate with its 95% interval: the
#' library's interval plot from F5, fed by the model's `intervals()`
#' function.

#+ fig_coefficient_plot
course$show_plot("coefficient_plot", function() {
  graphics::par(mar = c(4.2, 6, 2.6, 1))
  plots$interval_plot(model$intervals()[-1], labels = model$names[-1], reference = 0,
                      main = "Coefficients with 95% intervals (intercept left out)", xlab = "change in expression")
}, width = 6, height = 2.6)

#' **What you see.** Both intervals sit clearly away from 0. The age
#' interval is tiny because age is per *year* and spans 50 years; a
#' coefficient's size depends on its units, so compare t values or
#' standardised coefficients, not raw sizes, across predictors.
#'

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("11.4", "11.5")

#' ## 3. Is a bigger model better?
#'
#' Adding predictors always lowers the residual sum of squares, even when
#' they are pure noise. Two ways to judge whether they really help. The
#' **F test** compares a smaller model nested inside a bigger one (eq. (11.6)):
#'
#' $$F = \frac{(\mathrm{RSS}_0 - \mathrm{RSS}_1)/(p_1 - p_0)}{\mathrm{RSS}_1/(n-p_1)} \ \sim\ F_{p_1-p_0,\; n-p_1}$$
#'
#' where model 0 has $p_0$ coefficients and residual sum of squares
#' $\mathrm{RSS}_0$, and model 1 adds predictors to reach $p_1$: the drop in
#' RSS per added coefficient, over the noise per remaining degree of
#' freedom. $R^2$ is the share of the total variation the model explains, and
#' the adjusted version charges for every coefficient (eq. (11.7)):
#'
#' $$R^2 = 1 - \frac{\mathrm{RSS}}{\mathrm{TSS}}, \qquad R^2_{\text{adj}} = 1 - \frac{\mathrm{RSS}/(n-p)}{\mathrm{TSS}/(n-1)}$$
#'
#' where TSS is the total sum of squares around $\bar y$.

#+ nested_f_function
# Saved in the course library as biostat/models.R
# F test of a linear_model `small` nested inside a linear_model `big`
# (eq. (11.6)). Returns c(F, p).
nested_f_test <- function(small, big) {
  added <- big$p - small$p
  f <- ((small$rss - big$rss) / added) / (big$rss / big$df_residual)
  c(F = f, p = stats::pf(f, added, big$df_residual, lower.tail = FALSE))
}

#+ fig_r2_noise
noise <- base::matrix(stats::rnorm(n * 20), nrow = n)        # 20 predictors that are pure noise
tss <- sum((y - mean(y))^2)
r2 <- r2_adjusted <- numeric(21)
for (k in 0:20) {
  fit_k <- linear_model(cbind(X, noise[, seq_len(k)]), y, names = paste("column", 1:(3 + k)))
  r2[k + 1] <- fit_k$r_squared()
  r2_adjusted[k + 1] <- 1 - (fit_k$rss / fit_k$df_residual) / (tss / (n - 1))
}
course$show_plot("r2_noise", function() {
  graphics::plot(0:20, r2, type = "b", pch = 19, col = plots$PALETTE[["red"]], ylim = range(c(r2, r2_adjusted)),
                 xlab = "pure-noise predictors added", ylab = "share of variation explained",
                 main = "R^2 rises with every useless predictor")
  graphics::lines(0:20, r2_adjusted, type = "b", pch = 19, col = plots$PALETTE[["blue"]])
  graphics::legend("topleft", bty = "n", pch = 19, col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]]),
                   legend = c("R^2", "adjusted R^2"))
}, width = 6.5, height = 3.4)

with_noise <- linear_model(cbind(X, noise[, 1:10]), y, names = paste("column", 1:13))
f_test <- nested_f_test(model, with_noise)
cat(sprintf("F test, do 10 noise predictors help? F = %.2f, p = %.3f\n", f_test[["F"]], f_test[["p"]]))

#' **What you see.** $R^2$ climbs with every noise predictor; adjusted $R^2$
#' stays flat or falls. The F test finds no evidence that the 10 noise
#' predictors add anything. Neither number tells you how well the model
#' predicts new data; that needs [cross-validation](../../../glossary.md#cross-validation) (Topic 31).
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("11.6", "11.7")

#' ## 4. Where will the next sample land?
#'
#' Two different questions get two different intervals. *Where is the mean
#' line?* (eq. (11.8)) and *where will one new person fall?* (eq. (11.9)):
#'
#' $$\hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{\mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}, \qquad \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{1 + \mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0}$$
#'
#' where $\mathbf x_0$ is the new row of predictors and $\hat y_0 = \mathbf
#' x_0^\top\hat{\boldsymbol\beta}$ its prediction. The "1 +" adds one
#' person's own noise, which no amount of data removes. The model's
#' `predict` function computes both.

#+ fig_ci_vs_pi
age_model <- linear_model(cbind(intercept = 1, age = people$age), y)
grid <- seq(15, 75, length.out = 100)
grid_rows <- cbind(1, grid)
mean_band <- age_model$predict(grid_rows, interval = "confidence")
new_band <- age_model$predict(grid_rows, interval = "prediction")

course$show_plot("ci_vs_pi", function() {
  graphics::plot(people$age, people$expression, pch = 19, cex = 0.6, ylim = range(new_band[, c("low", "high")]),
                 xlab = "age", ylab = "expression", main = "The mean line is known well; one person is not")
  graphics::polygon(c(grid, rev(grid)), c(new_band$low, rev(new_band$high)), border = NA,
                    col = grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.2))
  graphics::polygon(c(grid, rev(grid)), c(mean_band$low, rev(mean_band$high)), border = NA,
                    col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.35))
  graphics::lines(grid, mean_band$fit, col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::points(people$age, people$expression, pch = 19, cex = 0.6)
  graphics::legend("topleft", bty = "n", cex = 0.8, fill = c(grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.2),
                                                            grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.35)),
                   legend = c("95% prediction interval (one new person)", "95% confidence interval (the mean line)"))
})

#' **What you see.** The confidence band is narrow and widens towards the
#' ends, where there are fewer people to pin the line down. The prediction
#' band is wide everywhere: with more data the confidence band would shrink
#' towards the line, but the prediction band would only shrink towards
#' $\pm 1.96\,\sigma$. For a statement about one new patient or sample, use
#' the prediction interval.
#'

#+ watch_4
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("11.8", "11.9")

#' ## 5. Points that pull, and predictors that compete
#'
#' Least squares lets every point pull on the line, and some pull much
#' harder. A point's **leverage** measures how unusual its predictors are;
#' its standardised residual how far it lies from the line (eq. (11.10)):
#'
#' $$h_{ii} = \mathbf{x}_i^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_i, \qquad r_i = \frac{e_i}{\hat\sigma\sqrt{1-h_{ii}}}$$
#'
#' where $h_{ii}$ is the $i$-th diagonal entry of the hat matrix and $e_i$
#' the residual. **Cook's distance** combines the two into one influence
#' number (eq. (11.11)):
#'
#' $$D_i = \frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}$$
#'
#' A point is influential only when it is both unusual in $x$ and off the
#' line. Predictors can also compete with each other: when one is nearly a
#' copy of another, the data cannot tell them apart and both standard errors
#' blow up by the **variance inflation factor** (eq. (11.12)):
#'
#' $$\mathrm{VIF}_j = \frac{1}{1 - R_j^2}$$
#'
#' where $R_j^2$ is the $R^2$ of predictor $j$ regressed on all the others.

#+ vif_function
# Saved in the course library as biostat/models.R
# VIF of each predictor (eq. (11.12)): 1 / (1 - R^2), where R^2 comes from
# regressing that column of X on all the others. Column 1 of X must be the
# intercept, which gets no VIF.
variance_inflation <- function(X, names = colnames(X)) {
  vif <- sapply(2:ncol(X), function(j) 1 / (1 - linear_model(X[, -j, drop = FALSE], X[, j])$r_squared()))
  stats::setNames(vif, names[-1])
}

#' `X[, -j]` drops column $j$; `drop = FALSE` keeps the result a matrix even
#' when only one column is left. One person aged 120 with a low value is
#' added to the age-only data, and the fit is redone:

#+ fig_influence_and_diagnostics
ages_plus <- c(people$age, 120)
y_plus <- c(y, 5)
pulled <- linear_model(cbind(intercept = 1, age = ages_plus), y_plus)
cooks <- pulled$cooks_distance()
cat(sprintf("new point: leverage %.2f (flag above 2p/n = %.2f), Cook's D %.2f (flag above 4/n = %.2f)\n",
            pulled$leverage[n + 1], 2 * 2 / (n + 1), cooks[n + 1], 4 / (n + 1)))
cat(sprintf("slope without the point %.4f, with it %.4f\n", age_model$coef[2], pulled$coef[2]))

course$show_plot("influence_and_diagnostics", function() {
  graphics::par(mfrow = c(1, 3))
  graphics::plot(ages_plus, y_plus, pch = 19, cex = 0.6 + 4 * cooks / max(cooks),
                 col = ifelse(cooks > 4 / (n + 1), plots$PALETTE[["red"]], plots$PALETTE[["blue"]]),
                 xlab = "age", ylab = "expression", main = "One far point drags the line")
  graphics::abline(age_model$coef[1], age_model$coef[2], lty = 2, col = plots$PALETTE[["grey"]], lwd = 2)
  graphics::abline(pulled$coef[1], pulled$coef[2], col = plots$PALETTE[["red"]], lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lty = c(2, 1, NA), lwd = 2, pch = c(NA, NA, 19),
                   col = c(plots$PALETTE[["grey"]], plots$PALETTE[["red"]], plots$PALETTE[["red"]]),
                   legend = c("without the point", "with it (dot size = Cook's distance)", "Cook's distance above 4/n"))
  graphics::plot(model$fitted, model$residuals, pch = 19, cex = 0.7, col = plots$PALETTE[["blue"]],
                 xlab = "fitted value", ylab = "residual", main = "Residuals vs fitted: no pattern, good")
  graphics::abline(h = 0)
  plots$qq_normal(model$residuals, main = "Residuals vs the normal: on the line, good")
}, width = 14, height = 3.8)

near_copy <- people$age + stats::rnorm(n, 0, 1)      # a second "age" measured with a little error
cat("VIF with a near-copy of age:\n")
print(round(variance_inflation(cbind(X, "age again" = near_copy)), 1))
cat("VIF without it:\n")
print(round(variance_inflation(X), 1))

#' **What you see.** The added person has enormous leverage and a large
#' residual, so a large Cook's distance, and drags the slope down. The two
#' right panels are the standard checks for the main model: residuals
#' scattered evenly around 0 with no curve or funnel, and residual [quantiles](../../../glossary.md#quantile)
#' on the line of the normal QQ plot (F3). Adding a near-copy of age makes
#' both age VIFs well above 100: each standard error grows by the square
#' root of that, more than 10-fold, because the data cannot tell the two
#' columns apart.
#' The VIFs without the copy are about 1.
#'

#+ watch_5
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("11.10", "11.11", "11.12")

#' ## 6. Curves with a linear model: splines
#'
#' A linear model is linear in the *coefficients*, not in $x$. Give it a set
#' of fixed curves of $x$ as its predictors and it can follow any smooth
#' shape (eq. (11.13)):
#'
#' $$\mathbb{E}[y \mid x] = \beta_0 + \sum_{k=1}^{K}\beta_k B_k(x)$$
#'
#' where $B_1, \dots, B_K$ are the **basis functions**: here B-splines, small
#' smooth bumps, each living on a stretch of the $x$ range between
#' neighbouring **knots**. Each coefficient scales one bump, and the fitted
#' curve is the sum of the scaled bumps. More knots, more flexibility.
#' `splines::bs` builds them (the `splines` package comes with R); the
#' library function fixes the knots once, so new $x$ values (a plotting grid)
#' get the same bumps.

#+ spline_function
# Saved in the course library as biostat/models.R
# Cubic B-spline basis functions B_k(x) (eq. (11.13)) with n_knots knots
# evenly spaced from lower to upper (x must lie in that range). Returns a
# matrix with one column per basis function; the columns add up to 1.
spline_basis <- function(x, lower, upper, n_knots = 5, degree = 3) {
  knots <- seq(lower, upper, length.out = n_knots)
  basis <- splines::bs(x, knots = knots[-c(1, n_knots)], Boundary.knots = c(lower, upper),
                       degree = degree, intercept = TRUE)
  matrix(as.numeric(basis), nrow = length(x))
}

#' `knots[-c(1, n_knots)]` drops the two end knots, which `bs` takes
#' separately as `Boundary.knots`; `matrix(as.numeric(...))` keeps only the
#' numbers. Because the basis columns always add up to 1, they already
#' contain the intercept, so the model uses all but the first next to the
#' column of 1s. The data: a dose-response curve that rises in an S-shape.

#+ fig_spline
dose <- stats::runif(120, 0, 10)
response <- 10 / (1 + exp(-(dose - 5))) + stats::rnorm(120, 0, 0.8)
basis <- spline_basis(dose, 0, 10)
spline_model <- linear_model(cbind(1, basis[, -1]), response, names = c("intercept", paste0("B", 2:ncol(basis))))
line_model <- linear_model(cbind(1, dose), response, names = c("intercept", "dose"))

doses <- seq(0, 10, length.out = 200)
grid_basis <- spline_basis(doses, 0, 10)
course$show_plot("spline", function() {
  graphics::layout(base::matrix(1:2, nrow = 2), heights = c(3, 2))
  graphics::par(mar = c(1, 4.2, 2.6, 1))
  graphics::plot(dose, response, pch = 19, cex = 0.5, col = plots$PALETTE[["grey"]], xaxt = "n", xlab = "",
                 ylab = "response", main = "Linear in the coefficients, curved in dose")
  graphics::abline(line_model$coef[1], line_model$coef[2], col = plots$PALETTE[["red"]], lwd = 2)
  graphics::lines(doses, cbind(1, grid_basis[, -1]) %*% spline_model$coef, col = plots$PALETTE[["blue"]], lwd = 3)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2, col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]]),
                   legend = c(sprintf("straight line (R^2 %.2f)", line_model$r_squared()),
                              sprintf("spline, %d basis functions (R^2 %.2f)", ncol(basis), spline_model$r_squared())))
  graphics::par(mar = c(4.2, 4.2, 2, 1))
  scaled <- sweep(grid_basis[, -1], 2, spline_model$coef[-1], "*")
  graphics::matplot(doses, scaled, type = "l", lty = 1, col = plots$PALETTE[["orange"]], xlab = "dose",
                    ylab = "coefficient x bump", main = "The spline is the intercept plus these scaled bumps")
  graphics::abline(h = 0)
}, width = 7, height = 6)

#' `sweep(matrix, 2, values, "*")` multiplies each column by its own value;
#' `graphics::matplot` draws every column as a line.
#'
#' **What you see.** The straight line misses the S-shape at both ends; the
#' spline follows it. Below, each orange curve is one basis function times
#' its coefficient: added together, plus the intercept, they make the blue
#' curve. It is still an ordinary linear model, so every tool above
#' (standard errors, F tests, prediction intervals) works on it unchanged.
#'

#+ watch_6
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("11.13")

#' ## Problems
#'
#' ## Problem 1: The hat matrix
#'
#' **Your task.** Build $\mathbf H = \mathbf X(\mathbf X^\top\mathbf
#' X)^{-1}\mathbf X^\top$ for the section 1 data. Check that $\mathbf H\mathbf
#' y$ equals the fitted values and that the leverages $h_{ii}$ (its diagonal)
#' add up to $p = 3$.
#'
#' **What you should see.** `TRUE`, and a sum of 3.000.

#+ problem_1
exercise({
  H <- X %*% solve(t(X) %*% X) %*% .___
  cat("Hy equals the fitted values:", isTRUE(all.equal(as.vector(H %*% y), model$fitted)), "\n")
  cat(sprintf("sum of the leverages: %.3f\n", sum(diag(.___))))
})
## SOLUTION (uncomment to check)
# H <- X %*% solve(t(X) %*% X) %*% t(X)
# cat("Hy equals the fitted values:", isTRUE(all.equal(as.vector(H %*% y), model$fitted)), "\n")
# cat(sprintf("sum of the leverages: %.3f\n", sum(diag(H))))

#' **Explanation.** $\mathbf H$ projects $\mathbf y$ onto the columns of
#' $\mathbf X$ (Topic 16). The trace (the sum of the diagonal) of a
#' projection is the number of dimensions it projects onto: $p$, the number
#' of coefficients. So the average leverage is $p/n$, which is why $2p/n$ is
#' the usual flag.
#'
#' ## Problem 2: Do prediction intervals cover new people?
#'
#' **Your task.** Simulate 1,000 new people aged 50 from the true model of
#' section 1 (sex at random). Count how often they fall inside the 95%
#' prediction interval of `age_model`, and inside the [confidence interval](../../../glossary.md#confidence-interval).
#'
#' **What you should see.** At least 95% inside the prediction interval, and
#' only about a quarter inside the confidence interval.

#+ problem_2
exercise({
  pi_50 <- age_model$predict(c(1, 50), interval = "prediction")
  ci_50 <- age_model$predict(c(1, 50), interval = .___)
  new_people <- 5 + 0.04 * 50 + 0.8 * stats::rbinom(1000, 1, 0.5) + stats::rnorm(1000, 0, 0.7)
  cat(sprintf("inside the prediction interval: %.3f\n", mean(new_people > pi_50$low & new_people < pi_50$high)))
  cat(sprintf("inside the confidence interval: %.3f\n", mean(new_people > ci_50$low & new_people < .___)))
})
## SOLUTION (uncomment to check)
# pi_50 <- age_model$predict(c(1, 50), interval = "prediction")
# ci_50 <- age_model$predict(c(1, 50), interval = "confidence")
# new_people <- 5 + 0.04 * 50 + 0.8 * stats::rbinom(1000, 1, 0.5) + stats::rnorm(1000, 0, 0.7)
# cat(sprintf("inside the prediction interval: %.3f\n", mean(new_people > pi_50$low & new_people < pi_50$high)))
# cat(sprintf("inside the confidence interval: %.3f\n", mean(new_people > ci_50$low & new_people < ci_50$high)))

#' **Explanation.** The confidence interval is about where the *mean* of
#' 50-year-olds lies, and covers individuals poorly. The age-only model
#' leaves sex out, so its residual SD absorbs the sex difference; the
#' prediction interval is correspondingly wider, and still covers at least 95%.
#'
#' ## Problem 3: Two measures of the same thing
#'
#' **Your task.** A lab records both body weight and lean mass, which track
#' each other closely. Make `lean = 0.8 * weight + noise` with noise SD 0.5,
#' put both in one [design matrix](../../../glossary.md#design-matrix), and compute their VIFs with
#' `variance_inflation`.
#'
#' **What you should see.** VIFs above 20 for both columns.

#+ problem_3
exercise({
  weight <- stats::rnorm(100, 25, 3)
  lean <- 0.8 * weight + stats::rnorm(100, 0, .___)
  print(round(variance_inflation(cbind(intercept = 1, weight = weight, lean = .___)), 1))
})
## SOLUTION (uncomment to check)
# weight <- stats::rnorm(100, 25, 3)
# lean <- 0.8 * weight + stats::rnorm(100, 0, 0.5)
# print(round(variance_inflation(cbind(intercept = 1, weight = weight, lean = lean)), 1))

#' **Explanation.** Lean mass is 0.8 times weight (SD 2.4) plus noise of SD
#' 0.5, so weight explains about 96% of its variance: $R^2 \approx 0.96$ and
#' $\mathrm{VIF} \approx 1/(1 - 0.96) \approx 24$ (above 5 is a warning,
#' above 10 serious). Put both in a model and neither coefficient is well
#' determined; use one, or a combination such as their ratio.
#'
#' ## What to take away
#'
#' 1. A linear model is $\mathbf y = \mathbf X\boldsymbol\beta + \boldsymbol\varepsilon$;
#'    least squares gives $\hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$,
#'    and every coefficient is an effect with the other predictors held fixed.
#' 2. Standard errors come from $\hat\sigma^2(\mathbf X^\top\mathbf X)^{-1}$; show them
#'    in a coefficient plot.
#' 3. $R^2$ always rises; compare nested models with the F test.
#' 4. Confidence intervals are for the mean line, prediction intervals for one
#'    new observation.
#' 5. Check residuals, leverage, Cook's distance and VIFs; splines give curves
#'    without leaving the linear model.
#'
#' **Next:** [Module 12 ANOVA and contrasts](12_anova_and_contrasts.nb.html).
