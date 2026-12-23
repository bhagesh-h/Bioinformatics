#' ---
#' title: "Foundations 6 - Connecting variables"
#' output: html_notebook
#' ---
#'

#' # Foundations 6: Connecting variables
#'
#' **Curriculum link:** Part 0, §0.9, equations (0.41)-(0.43)
#' ([0.9 How statistics connects variables](../../../docs/topics/basics-09-how-statistics-connects-variables.md))
#' **Assumes:** `F1`-`F5`.
#' **Reading order:** step 6 of 74, about 105 minutes.
#'
#' **Next:** [Foundations 7: A little more maths, and one gene](F7_maths_and_one_gene.nb.html).
#'

#' ## Where we are
#'
#' F1 to F5 looked at one variable at a time: a weight, a count, a difference
#' between two groups. Most questions in biology are about how one
#' [variable](../../../docs/terms/variable.md) depends on another. Does the drug
#' lower the marker? Does expression rise with age? Nearly every method in the
#' rest of the course is one equation (eq. (0.43)):
#'
#' $$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \cdots + \beta_p X_p + \varepsilon$$
#'
#' where $Y$ is the [outcome](../../../docs/terms/outcome.md), $X_1, \dots, X_p$
#' the [predictors](../../../docs/terms/predictor.md), $\beta_0$ the baseline
#' (the expected $Y$ when every $X$ is 0), $\beta_j$ the change in expected $Y$
#' per unit of $X_j$ with the other predictors held fixed, and $\varepsilon$
#' what the predictors do not explain. This notebook shows what "held fixed"
#' does, and which variables should and should not be put in.
#'
#' On the code side, we meet R's model-fitting function, `stats::lm`. Fitting
#' a [model](../../../docs/terms/model.md) returns an **object** with a class label, like the [distribution](../../../docs/terms/distribution.md)
#' objects of F3, and we first build the simplest fit ourselves so that `lm`
#' holds no mystery.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [linear regression](../../../docs/terms/linear-regression.md): slope, intercept, [residuals](../../../docs/terms/residual.md) | least squares by hand, then `stats::lm(y ~ x, data)` |
#' | a [t-test](../../../docs/terms/t-test.md) is a linear model | a model formula such as `y ~ group` |
#' | adjusting for a variable | a fitted model is an object: `stats::coef()`, `summary()` |
#' | [confounders](../../../docs/terms/confounder.md), [mediators](../../../docs/terms/mediator.md), [colliders](../../../docs/terms/collider.md), drawn as causal diagrams | a scatter-with-line function and a diagram function for the library |
#' | why [randomisation](../../../docs/terms/randomisation.md) beats any analysis | |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library

course$setup("F6_connecting_variables")
set.seed(5)

#' ## 1. Fitting a line
#'
#' Start with one predictor: mouse weight against age,
#' $y_i = \beta_0 + \beta_1 x_i + \varepsilon_i$. Which line fits best?
#' **[Least squares](../../../docs/terms/least-squares.md)** picks the
#' $\hat\beta_0, \hat\beta_1$ that make the sum of squared residuals
#' $\sum_i (y_i - \hat y_i)^2$ as small as possible, where
#' $\hat y_i = \hat\beta_0 + \hat\beta_1 x_i$ is the fitted value and
#' $y_i - \hat y_i$ the **residual** of point $i$: how far it sits above or
#' below the line. For one predictor the answer has a closed form:
#'
#' $$\hat\beta_1 = \frac{\sum_i (x_i - \bar x)(y_i - \bar y)}{\sum_i (x_i - \bar x)^2}, \qquad \hat\beta_0 = \bar y - \hat\beta_1 \bar x$$
#'
#' where $\bar x$ and $\bar y$ are the means. The slope is how $x$ and $y$
#' move together (their [covariance](../../../docs/terms/covariance.md)) divided
#' by how much $x$ moves on its own (its variance); the line always passes
#' through the point $(\bar x, \bar y)$.
#'
#' Two library functions. `least_squares_line` is the formula above, typed
#' out. `scatter_with_line` draws points, a fitted line and, if asked, the
#' residuals as short vertical lines; it will draw every [scatter plot](../../../docs/terms/scatter-plot.md) with a
#' line in the course.

#+ least_squares
# Saved in the course library as biostat/models.R
# Intercept and slope of the least-squares line y = b0 + b1 * x, as a list.
least_squares_line <- function(x, y) {
  slope <- sum((x - mean(x)) * (y - mean(y))) / sum((x - mean(x))^2)
  intercept <- mean(y) - slope * mean(x)
  list(intercept = intercept, slope = slope)
}

#+ scatter_function
# Saved in the course library as biostat/plots.R
# Points, the line intercept + slope * x, and (optionally) the residuals.
scatter_with_line <- function(x, y, intercept, slope, residuals = FALSE, col = "#2166ac",
                              line_label = NULL, main = "", xlab = "x", ylab = "y") {
  graphics::plot(x, y, type = "n", main = main, xlab = xlab, ylab = ylab)
  if (residuals) {
    graphics::segments(x, intercept + slope * x, x, y, col = "#e08214")
  }
  graphics::points(x, y, pch = 19, cex = 0.7, col = col)
  graphics::abline(a = intercept, b = slope, col = "#b2182b", lwd = 2)
  if (is.null(line_label)) line_label <- sprintf("%.2f + %.2f x", intercept, slope)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2, col = "#b2182b",
                   legend = line_label)
  invisible(NULL)
}

#' Sixty mice aged 4 to 20 weeks, with true intercept 14 g and true slope
#' 0.6 g per week. We fit the line by hand, then with `lm`.
#'
#' | R | Meaning |
#' |---|---|
#' | `stats::lm(weight ~ age, data = mice)` | fit weight explained by age by least squares, using the columns of `mice`; returns an object of class "lm" |
#' | `stats::coef(fit)` | the [estimates](../../../docs/terms/estimate.md) |
#' | `summary(fit)$coefficients` | estimates with their [standard errors](../../../docs/terms/standard-error.md), t and p-values |
#' | `stats::fitted(fit)` | the $\hat y_i$ |

#+ fig_regression
age <- stats::runif(60, 4, 20)
mice <- data.frame(age = age, weight = 14 + 0.6 * age + stats::rnorm(60, 0, 1.4))

by_hand <- least_squares_line(mice$age, mice$weight)
fit <- stats::lm(weight ~ age, data = mice)

cat("by hand:  intercept", round(by_hand$intercept, 4), " slope", round(by_hand$slope, 4), "\n")
cat("stats::lm:", round(stats::coef(fit), 4), "\n")
cat("the fit is an object of class", class(fit), "\n")
course$show_table(summary(fit)$coefficients, digits = 4)

course$show_plot("regression", function() {
  scatter_with_line(mice$age, mice$weight, by_hand$intercept, by_hand$slope, residuals = TRUE,
                    xlab = "age (weeks)", ylab = "weight (g)",
                    main = "Least squares: the line with the smallest sum of squared residuals")
})

#' **What you see.** The hand formula and `lm` give the same line, close to
#' the truth (14 and 0.6). `summary(fit)` adds a standard error and a
#' [p-value](../../../docs/terms/p-value.md) for each [coefficient](../../../docs/terms/coefficient.md), using the
#' ideas of F4 and F5. The slope reads "each extra week adds about 0.6 g on
#' average". The orange lines are the residuals that least squares keeps
#' small.
#'
#' Like the F3 distributions, the fit is an object with a class label, "lm".
#' Functions such as `stats::coef`, `stats::fitted` and `summary` look at
#' that label and do the right thing for a linear model; every model in the
#' course works this way.
#'

#' ## 2. A t-test is a linear model
#'
#' A straight line on a numeric predictor is one use of the model. The same
#' model compares groups. Code the group as $x = 0$ (control) or $x = 1$
#' (treated). Then $\beta_0$ is the control [mean](../../../docs/terms/mean.md)
#' and $\beta_1$ the difference between the groups, so testing $\beta_1 = 0$
#' *is* the two-sample t-test of F5. We check that claim directly.

#+ fig_ttest_lm
groups <- data.frame(treated = rep(c(0, 1), each = 10))
groups$y <- 10 + 2 * groups$treated + stats::rnorm(20, 0, 2)

treated_values <- groups$y[groups$treated == 1]
control_values <- groups$y[groups$treated == 0]
t_test <- stats::t.test(treated_values, control_values, var.equal = TRUE)
group_fit <- stats::lm(y ~ treated, data = groups)
group_coefficients <- summary(group_fit)$coefficients

course$show_table(data.frame(
  method = c("t-test", "linear model"),
  difference = c(mean(treated_values) - mean(control_values), group_coefficients["treated", "Estimate"]),
  t = c(unname(t_test$statistic), group_coefficients["treated", "t value"]),
  p = c(t_test$p.value, group_coefficients["treated", "Pr(>|t|)"])), digits = 4)

course$show_plot("ttest_lm_f6", function() {
  jittered <- groups$treated + stats::runif(20, -0.05, 0.05)
  scatter_with_line(jittered, groups$y, stats::coef(group_fit)[["(Intercept)"]],
                    stats::coef(group_fit)[["treated"]],
                    line_label = sprintf("intercept %.2f (control mean), slope %.2f",
                                         stats::coef(group_fit)[["(Intercept)"]],
                                         stats::coef(group_fit)[["treated"]]),
                    main = "The t-test is a regression on a 0/1 variable", xlab = "0 = control, 1 = treated")
}, width = 6, height = 3.8)

#' **What you see.** The difference, t and p are identical. The line joins the
#' two group means: its intercept is the control mean and its slope is the
#' difference. [ANOVA](../../../docs/terms/anova.md),
#' [covariate](../../../docs/terms/covariate.md) adjustment and limma are all
#' this same model with more columns (Topic 11).
#'

#' ## 3. What "adjusting for" does: confounding
#'
#' Once the model has two predictors, each coefficient means "the effect of
#' this one, holding the other fixed". That is what "adjusting for" a variable
#' means, and it matters most when a third variable drives both the exposure
#' and the outcome.
#'
#' Such a variable is a **confounder**. If you leave it out, its effect leaks
#' into the coefficient of the exposure $X$ (eq. (0.41)):
#'
#' $$\hat\beta_{X,\ \text{unadjusted}} \approx \beta_X + \beta_C\,\gamma$$
#'
#' where $\beta_X$ is the true effect of $X$, $\beta_C$ the effect of the
#' confounder $C$ on $Y$, and $\gamma$ the slope of $C$ on $X$ (how much $C$
#' changes per unit of $X$). The extra term is pure
#' [bias](../../../docs/terms/bias.md).
#'
#' The example: sicker patients get more drug and also have higher marker
#' values, and the drug itself does **nothing**. We fit the model without and
#' with severity. In a formula, `+` adds a predictor:
#' `marker ~ dose + severity`.

#+ fig_confounding
severity <- stats::rnorm(300)
dose <- severity + stats::rnorm(300, 0, 0.7)                 # sicker patients get more drug
marker <- 2 * severity + 0 * dose + stats::rnorm(300)        # the drug does nothing
patients <- data.frame(severity = severity, dose = dose, marker = marker)

unadjusted <- stats::lm(marker ~ dose, data = patients)
adjusted <- stats::lm(marker ~ dose + severity, data = patients)
course$show_table(data.frame(
  model = c("marker ~ dose", "marker ~ dose + severity"),
  dose_coefficient = c(stats::coef(unadjusted)[["dose"]], stats::coef(adjusted)[["dose"]]),
  p = c(summary(unadjusted)$coefficients["dose", "Pr(>|t|)"],
        summary(adjusted)$coefficients["dose", "Pr(>|t|)"])), digits = 4)

course$show_plot("confounding", function() {
  palette <- grDevices::colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(100)
  colour_index <- cut(severity, 100, labels = FALSE)
  graphics::plot(dose, marker, pch = 19, cex = 0.6, col = palette[colour_index],
                 xlab = "drug dose", ylab = "marker",
                 main = "A drug that does nothing looks effective")
  graphics::abline(unadjusted, lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = c(2, NA, NA), pch = c(NA, 19, 19),
                   col = c("black", "#2166ac", "#b2182b"),
                   legend = c(sprintf("ignoring severity: slope %.2f", stats::coef(unadjusted)[["dose"]]),
                              "low severity", "high severity"))
})

#' `grDevices::colorRampPalette` makes a function that blends colours, here
#' into 100 shades from blue to red; `cut(severity, 100, labels = FALSE)`
#' gives each patient the number of its shade.
#'
#' **What you see.** Ignoring severity, the drug "raises" the marker by about
#' 1.4 per unit of dose, with a tiny p-value. Adjusting for severity, the
#' coefficient drops to about 0. The colours show why: the high-dose patients
#' are the red, sick ones. "Adjusting" compares patients *at the same
#' severity*.
#'

#' ## 4. The four roles, and why "adjust for everything" is wrong
#'
#' Section 3 makes adjusting look like a safe habit. It is not. A third
#' variable $Z$ can play four roles, and the right decision depends on which.
#' The roles are easiest to see as **causal diagrams**: each variable is a
#' circle and each arrow says "this causes that".
#'
#' | Role of the third variable | Path | Adjust? |
#' |---|---|---|
#' | confounder $Z$ | $X \leftarrow Z \rightarrow Y$ | **yes**: removes bias |
#' | mediator $Z$ | $X \rightarrow Z \rightarrow Y$ | **no** (for the total effect): removes real signal |
#' | collider $Z$ | $X \rightarrow Z \leftarrow Y$ | **never**: creates bias |
#' | precision variable $Z$ | $Z \rightarrow Y$ only | yes: no bias, smaller SE |
#'
#' For a mediator, the total effect splits into a direct part and a part that
#' goes through the mediator (eq. (0.42)):
#'
#' $$\text{total effect} = \beta_X + \alpha_M\,\beta_M$$
#'
#' where $\beta_X$ is the direct effect, $\alpha_M$ the effect of $X$ on the
#' mediator and $\beta_M$ the effect of the mediator on $Y$.
#'
#' First, a library function that draws such a diagram. It takes a list of
#' node positions and a list of arrows; Topics 1, 32 and 45 use it again. To
#' stop arrows at the edge of the circles, each arrow is shortened by a fixed
#' amount at both ends.

#+ causal_diagram
# Saved in the course library as biostat/plots.R
# Draw a causal diagram (a DAG): circles for variables, arrows for causes.
#   positions  list(X = c(x, y), ...): where each variable sits
#   arrows     list(c("X", "Y"), ...): X causes Y
#   highlight  a variable to fill in orange (the one being discussed)
causal_diagram <- function(positions, arrows, highlight = NULL, main = "") {
  graphics::plot(NA, xlim = c(-0.5, 2.5), ylim = c(-0.6, 1.5), asp = 1, axes = FALSE,
                 xlab = "", ylab = "", main = main)
  gap <- 0.28                                      # how far each arrow stops from a centre
  for (arrow in arrows) {
    start <- positions[[arrow[1]]]
    end <- positions[[arrow[2]]]
    direction <- (end - start) / sqrt(sum((end - start)^2))
    from <- start + gap * direction
    to <- end - gap * direction
    graphics::arrows(from[1], from[2], to[1], to[2], length = 0.1, lwd = 1.5, col = "#333333")
  }
  for (name in names(positions)) {
    fill <- if (!is.null(highlight) && name == highlight) "#fdb863" else "white"
    graphics::points(positions[[name]][1], positions[[name]][2], pch = 21, cex = 5,
                     bg = fill, col = "#333333")
    graphics::text(positions[[name]][1], positions[[name]][2], name)
  }
  invisible(NULL)
}

#' Next, a simulator for the four roles. In each, $X$ has a total effect of 1
#' on $Y$ (0 in the collider case), and we fit $Y \sim X$ and $Y \sim X + Z$.
#' `if` / `else if` / `else` picks the lines to run for each role.

#+ roles
role_arrows <- list(confounder = list(c("Z", "X"), c("Z", "Y"), c("X", "Y")),
                    mediator = list(c("X", "Z"), c("Z", "Y"), c("X", "Y")),
                    collider = list(c("X", "Z"), c("Y", "Z")),
                    precision = list(c("Z", "Y"), c("X", "Y")))
role_positions <- list(X = c(0, 0), Y = c(2, 0), Z = c(1, 1))

# Data with a third variable Z in the given role, plus the true total effect.
simulate_third_variable <- function(role, n = 2000) {
  x <- stats::rnorm(n)
  if (role == "confounder") {
    z <- stats::rnorm(n)
    x <- x + z
    y <- 1 * x + 2 * z + stats::rnorm(n)
    truth <- 1
  } else if (role == "mediator") {
    z <- x + stats::rnorm(n)
    y <- 0.5 * x + 0.5 * z + stats::rnorm(n)
    truth <- 1
  } else if (role == "collider") {
    y <- stats::rnorm(n)
    z <- x + y + stats::rnorm(n, 0, 0.5)
    truth <- 0
  } else {                                   # precision variable
    z <- stats::rnorm(n)
    y <- 1 * x + 3 * z + stats::rnorm(n)
    truth <- 1
  }
  list(data = data.frame(x = x, y = y, z = z), truth = truth)
}

roles <- data.frame()
for (role in names(role_arrows)) {
  simulated <- simulate_third_variable(role)
  without_z <- summary(stats::lm(y ~ x, data = simulated$data))$coefficients
  with_z <- summary(stats::lm(y ~ x + z, data = simulated$data))$coefficients
  roles <- rbind(roles, data.frame(role = role, truth = simulated$truth,
                                   y_on_x = without_z["x", "Estimate"],
                                   y_on_x_and_z = with_z["x", "Estimate"],
                                   se_y_on_x = without_z["x", "Std. Error"],
                                   se_y_on_x_and_z = with_z["x", "Std. Error"]))
}
course$show_table(roles)

#+ fig_four_roles
course$show_plot("four_roles", function() {
  graphics::layout(matrix(c(1, 2, 3, 4, 5, 5, 5, 5), nrow = 2, byrow = TRUE),
                   heights = c(1, 1.3))
  for (role in names(role_arrows)) {
    graphics::par(mar = c(0.5, 0.5, 2, 0.5))
    causal_diagram(role_positions, role_arrows[[role]], highlight = "Z", main = role)
  }
  graphics::par(mar = c(4.2, 4.2, 2.6, 1))
  heights <- rbind(roles$y_on_x, roles$y_on_x_and_z)
  centres <- graphics::barplot(heights, beside = TRUE, names.arg = roles$role,
                               col = c(plots$PALETTE[["light"]], plots$PALETTE[["blue"]]),
                               ylim = c(-1, 2.3), ylab = "estimated effect of x",
                               main = "Adjusting helps for a confounder, hurts for a mediator or collider")
  graphics::segments(centres[1, ] - 0.5, roles$truth, centres[2, ] + 0.5, roles$truth,
                     col = plots$PALETTE[["red"]], lwd = 3)
  graphics::abline(h = 0)
  graphics::legend("topright", bty = "n", cex = 0.8, fill = c(plots$PALETTE[["light"]],
                   plots$PALETTE[["blue"]], NA), border = c(1, 1, NA), lwd = c(NA, NA, 3),
                   col = c(NA, NA, plots$PALETTE[["red"]]),
                   legend = c("y ~ x", "y ~ x + z", "truth"))
}, width = 12, height = 5.6)

#' `graphics::layout` divides the page into numbered panels: the four
#' diagrams in the top row and one wide bar chart (panel 5) underneath.
#'
#' **What you see.** Confounder: only the adjusted model is right. Mediator:
#' the adjusted model shows only the direct part (0.5) and hides half the
#' effect (overadjustment bias, Schisterman et al. 2009). Collider: $x$ has no
#' effect at all, but adjusting creates a strongly negative one. Precision
#' variable: both are right, and the adjusted SE is much smaller. Which
#' variables to adjust for is decided by the **causal diagram**, not by the
#' data (Greenland et al. 1999; Topic 32).
#'

#' ## 5. Why randomisation beats any analysis
#'
#' Section 4 assumed we had measured $Z$. What if the confounder is something
#' nobody measured? Then no amount of adjusting helps. The only fix is to
#' break the arrow from the confounder into the treatment. If the experimenter
#' assigns treatment at random (a coin flip), nothing, measured or not, can
#' cause both treatment and outcome.
#'
#' The function below runs one study either way. Treatment has a true effect
#' of 1. An unmeasured "frailty" raises the outcome and, in the observational
#' version, also makes treatment more likely.

#+ fig_randomisation
# Estimated treatment effect (difference in means) in one study.
one_study <- function(randomised, n = 100) {
  frailty <- stats::rnorm(n)                                     # never measured
  if (randomised) {
    treated <- stats::rbinom(n, 1, 0.5)                          # coin-flip assignment
  } else {
    treated <- as.numeric(frailty + stats::rnorm(n) > 0)         # frail patients treated more
  }
  outcome <- 1 * treated + 2 * frailty + stats::rnorm(n)
  mean(outcome[treated == 1]) - mean(outcome[treated == 0])
}

observational <- replicate(2000, one_study(FALSE))
randomised <- replicate(2000, one_study(TRUE))

course$show_plot("randomisation", function() {
  breaks <- seq(-1, 5, by = 0.1)
  graphics::hist(observational, breaks = breaks, border = "white",
                 col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.6),
                 ylim = c(0, 230), xlab = "estimated treatment effect", ylab = "studies",
                 main = "An unmeasured confounder biases every observational study")
  graphics::hist(randomised, breaks = breaks, add = TRUE, border = "white",
                 col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6))
  graphics::abline(v = 1, lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.85,
                   fill = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]], NA),
                   border = c(1, 1, NA), lwd = c(NA, NA, 2),
                   legend = c(sprintf("observational: mean %.2f", mean(observational)),
                              sprintf("randomised: mean %.2f", mean(randomised)), "truth = 1"))
})

#' `replicate(2000, expression)` runs the expression 2,000 times and collects
#' the answers, a short form of the loops in F1.
#'
#' **What you see.** The randomised studies centre on the truth; the
#' observational ones centre far away, and more data would only make them more
#' precisely wrong (F1, Example 1). No analysis can adjust for a confounder
#' nobody measured; randomisation removes it by design.
#'

#' ### Example 1: Correlation, slope and $R^2$ are different numbers
#'
#' Two datasets share a slope of 1 but differ in noise.

#+ fig_noise_levels
x <- stats::rnorm(200)
low_noise <- data.frame(x = x, y = x + stats::rnorm(200, 0, 0.3))
high_noise <- data.frame(x = x, y = x + stats::rnorm(200, 0, 2))

course$show_plot("noise_levels", function() {
  graphics::par(mfrow = c(1, 2))
  datasets <- list("low noise" = low_noise, "high noise" = high_noise)
  for (name in names(datasets)) {
    line <- least_squares_line(datasets[[name]]$x, datasets[[name]]$y)
    scatter_with_line(datasets[[name]]$x, datasets[[name]]$y, line$intercept, line$slope,
                      main = name)
  }
}, width = 10, height = 3.8)

#' **Goal.** For each dataset report the fitted slope, the [correlation](../../../docs/terms/correlation.md)
#' $r$ and $R^2$ (the fraction of the [variance](../../../docs/terms/variance.md)
#' of $y$ that the line explains).
#'
#' **Hints.** `stats::cor(x, y)` is the correlation; `summary(fit)$r.squared`
#' is $R^2$.

#+ example_1
result <- data.frame()
datasets <- list("low noise" = low_noise, "high noise" = high_noise)
for (name in names(datasets)) {
  data <- datasets[[name]]
  fitted_model <- stats::lm(y ~ x, data = data)
  result <- rbind(result, data.frame(data = name, slope = stats::coef(fitted_model)[["x"]],
                                     r = stats::cor(data$x, data$y),
                                     R2 = summary(fitted_model)$r.squared))
}
course$show_table(result)

#' **What you see.** Both slopes about 1; $r$ about 0.96 versus 0.45;
#' and $R^2 = r^2$.
#'
#' **Why.** The slope measures *how much* $y$ changes per unit of
#' $x$; $r$ and $R^2$ measure *how tightly* the points follow the line. A strong
#' effect can have a low $r$ (noisy data), and a tiny effect a high $r$.
#'

#' ### Example 2: Simpson's paradox
#'
#' Three batches. Within each batch $y$ *falls* with $x$, but the batches with
#' high $x$ also have high $y$.

#+ fig_simpson
parts <- list()
centres <- list(c(0, 0), c(3, 4), c(6, 8))
for (b in 1:3) {
  batch_x <- stats::rnorm(40, centres[[b]][1], 0.8)
  batch_y <- centres[[b]][2] - 0.8 * (batch_x - centres[[b]][1]) + stats::rnorm(40, 0, 0.5)
  parts[[b]] <- data.frame(x = batch_x, y = batch_y, batch = paste0("b", b - 1))
}
simpson <- do.call(rbind, parts)

course$show_plot("simpson", function() {
  batch_colours <- c(b0 = plots$PALETTE[["blue"]], b1 = plots$PALETTE[["orange"]],
                     b2 = plots$PALETTE[["green"]])
  graphics::plot(simpson$x, simpson$y, pch = 19, cex = 0.7, col = batch_colours[simpson$batch],
                 xlab = "x", ylab = "y", main = "Three batches")
  graphics::legend("topleft", bty = "n", pch = 19, col = batch_colours, legend = names(batch_colours))
})

#' **Goal.** Fit $y \sim x$ and $y \sim x + \text{batch}$ and compare the
#' $x$ coefficients. A text column such as `batch` can go straight into a
#' formula; `lm` turns it into one 0/1 column per batch (Topic 11).

#+ example_2
ignoring_batch <- stats::lm(y ~ x, data = simpson)
within_batch <- stats::lm(y ~ x + batch, data = simpson)
cat(sprintf("ignoring batch: slope %+.2f;  within batch: slope %+.2f\n",
            stats::coef(ignoring_batch)[["x"]], stats::coef(within_batch)[["x"]]))

#' **What you see.** About +1.2 without batch and about -0.8 with it.
#'
#' **Why.** The sign flips. Which answer is right depends on the question and
#' on whether batch is a confounder: if batch drives both $x$ and $y$, the
#' within-batch slope is the one to report (Topic 19). Kievit et al. (2013)
#' give a practical guide to spotting this.
#'

#' ### Example 3: Build a collider
#'
#' Two independent traits: $x$ (exposure) and $y$ (outcome). [Samples](../../../docs/terms/sample.md) are kept
#' only if $x + y$ is large, for example by a quality filter that depends on
#' both.
#'
#' **Goal.** Simulate 5,000 samples, keep those with $x + y > 1$, and
#' compare the correlation of $x$ and $y$ before and after selection.

#+ example_3
xs <- stats::rnorm(5000)
ys <- stats::rnorm(5000)
keep <- (xs + ys) > 1
cat(sprintf("all samples: r = %+.2f\n", stats::cor(xs, ys)))
cat(sprintf("kept samples: r = %+.2f  (%d kept)\n", stats::cor(xs[keep], ys[keep]), sum(keep)))

#' **What you see.** About 0 in all samples and clearly negative in the
#' kept ones.
#'
#' **Why.** Among the kept samples, a low $x$ must be made up for by a high
#' $y$ to pass the filter, so a negative association appears from nothing.
#' Selecting on (or adjusting for) a common effect creates bias (Cole et al.
#' 2010; Topic 32). It can happen without anyone noticing: the people tested
#' for COVID-19 in UK Biobank were a highly selected group, which can create
#' false associations between the things that led to a test (Griffith et al.
#' 2020).
#'

#' ## What to take away
#'
#' 1. Nearly every method is $Y = \beta_0 + \sum \beta_j X_j + \varepsilon$; a
#'    t-test is the one-predictor case.
#' 2. A coefficient is an effect **holding the other predictors fixed**.
#' 3. Adjust for **confounders**, not for **mediators** (total effect) and
#'    never for **colliders**; precision variables shrink the SE. Draw the
#'    causal diagram first.
#' 4. Slope, $r$ and $R^2$ answer different questions.
#' 5. **Randomisation** removes confounding by design.
#' 6. In R: `stats::lm` hands back an object with a class label, and functions
#'    such as `stats::coef` and `summary` read it, the same idea as our own
#'    objects.
#'
#' ## Sources
#'
#' - Cole SR, et al. (2010). Illustrating bias due to conditioning on a collider. *International Journal of Epidemiology* 39(2):417-420. [doi](https://doi.org/10.1093/ije/dyp334)
#' - Greenland S, Pearl J, Robins JM (1999). Causal diagrams for epidemiologic research. *Epidemiology* 10(1):37-48. [PubMed](https://pubmed.ncbi.nlm.nih.gov/9888278/)
#' - Griffith GJ, et al. (2020). Collider bias undermines our understanding of COVID-19 disease risk and severity. *Nature Communications* 11:5749. [doi](https://doi.org/10.1038/s41467-020-19478-2)
#' - Kievit RA, Frankenhuis WE, Waldorp LJ, Borsboom D (2013). Simpson's paradox in psychological science: a practical guide. *Frontiers in Psychology* 4:513. [doi](https://doi.org/10.3389/fpsyg.2013.00513)
#' - Schisterman EF, Cole SR, Platt RW (2009). Overadjustment bias and unnecessary adjustment in epidemiologic studies. *Epidemiology* 20(4):488-495. [doi](https://doi.org/10.1097/EDE.0b013e3181a819a1)
#'
#' You have finished the foundations: variables, [probability](../../../docs/terms/probability.md), distributions,
#' standard errors, intervals and p-values, and models. In code you have met
#' names and types, functions, objects, and packages, and you have a library
#' of your own. Continue with
#' [Module 00](../core/00_setup_and_environment.nb.html) and then Topic 1.
