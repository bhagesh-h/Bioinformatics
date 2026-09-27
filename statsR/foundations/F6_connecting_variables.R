#' ---
#' title: "Foundations 6 - Connecting [variables](../../../glossary.md#variable)"
#' output: html_notebook
#' ---
#'

#' # Foundations 6: Connecting variables
#'
#' **Curriculum link:** `stats.md` -> Part 0, §0.9, equations (0.41)-(0.43)
#' ([0.9 How statistics connects variables](../../../stats.md#09-how-statistics-connects-variables))
#' **Assumes:** `F1`-`F5`.
#'
#' **Next:** [Module 00 setup](../core/00_setup_and_environment.nb.html), then Topic 1.
#'
#' ## The last foundation
#'
#' Most questions in biology are about how one variable depends on another: does
#' the drug lower the marker, does expression rise with age? Nearly every method
#' in this course is one equation (eq. (0.43)):
#'
#' $$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \cdots + \beta_p X_p + \varepsilon$$
#'
#' where $Y$ is the [outcome](../../../glossary.md#outcome), $X_1, \dots, X_p$ the
#' [predictors](../../../glossary.md#predictor), $\beta_0$ the baseline (expected
#' $Y$ when every $X$ is 0), $\beta_j$ the change in expected $Y$ per unit of
#' $X_j$ with the others held fixed, and $\varepsilon$ what the predictors do not
#' explain. This module shows what "held fixed" does, and which variables should
#' and should not be put in.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [linear regression](../../../glossary.md#linear-regression): slope, intercept, [residuals](../../../glossary.md#residual) | fitting a [model](../../../glossary.md#model) (`lm(y ~ x, data)`) |
#' | a [t-test](../../../glossary.md#t-test) is a linear model | a formula like `y ~ group` |
#' | adjusting for a variable | reading [coefficients](../../../glossary.md#coefficient) (`coef(fit)`) |
#' | [confounders](../../../glossary.md#confounder), [mediators](../../../glossary.md#mediator), [colliders](../../../glossary.md#collider) | a [scatter plot](../../../glossary.md#scatter-plot) with a fitted line |
#' | why [randomisation](../../../glossary.md#randomisation) beats any analysis | |
#'
#' **Where this fits.** F1-F5 dealt with one variable at a time. Biology is
#' about relationships: does expression change with dose, does a gene predict
#' survival? This module introduces [correlation](../../../glossary.md#correlation), regression and the roles a
#' third variable can play (confounder, mediator, collider), which the core
#' track, starting at Module 00, develops in full.
#'
#' ## 0. Setup
#'
#' **New code.** R fits linear models with the built-in `lm()`; no package needed.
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

course_setup("F6_connecting_variables")
set.seed(5)

#' ## 1. Fitting a line
#'
#' With one predictor, $y_i = \beta_0 + \beta_1 x_i + \varepsilon_i$. **Least
#' squares** chooses $\hat\beta_0, \hat\beta_1$ to make the sum of squared
#' residuals $\sum_i (y_i - \hat y_i)^2$ as small as possible, where
#' $\hat y_i = \hat\beta_0 + \hat\beta_1 x_i$ is the fitted value and
#' $y_i - \hat y_i$ the **residual** of point $i$.
#'
#' **What this cell does.** Simulates 60 mice whose weight rises 0.6 g per week of
#' age (true $\beta_0 = 14$, $\beta_1 = 0.6$), fits the line and prints the
#' [estimates](../../../glossary.md#estimate) with their [standard errors](../../../glossary.md#standard-error), then draws the data, the line and the
#' residuals. **Output:** a table and a figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `smf.ols("weight ~ age", data=d).fit()` | `lm(weight ~ age, data = d)` | fit weight = b0 + b1 * age by [least squares](../../../glossary.md#least-squares) |
#' | `fit.params`, `fit.bse` | `coef(summary(fit))` | estimates and their standard errors |
#' | `fit.fittedvalues` | `fitted(fit)` | the $\hat y_i$ |

#+ fitline
d <- data.frame(age = runif(60, 4, 20))
d$weight <- 14 + 0.6 * d$age + rnorm(60, 0, 1.4)
fit <- lm(weight ~ age, data = d)
print(round(coef(summary(fit)), 4))
show_plot("regression", function() {
  plot(d$age, d$weight, pch = 19, col = COL["blue"], xlab = "age (weeks)", ylab = "weight (g)",
       main = "Least squares: the line with the smallest sum of squared residuals")
  segments(d$age, fitted(fit), d$age, d$weight, col = COL["orange"])
  abline(fit, col = COL["red"], lwd = 2)
  legend("topleft", c("mice", "residuals", sprintf("fitted: %.1f + %.2f x age", coef(fit)[1], coef(fit)[2])),
         col = c(COL["blue"], COL["orange"], COL["red"]), pch = c(19, NA, NA), lty = c(NA, 1, 1), bty = "n")
})

#' **What you see.** The estimates are close to the truth (14 and 0.6) and each
#' comes with an SE and a [p-value](../../../glossary.md#p-value). The slope reads "each extra week adds about 0.6
#' g on average". The orange lines are the residuals least squares makes small.
#'
#' ## 2. A t-test is a linear model
#'
#' Code the group as $x = 0$ (control) or $x = 1$ (treated). Then $\beta_0$ is the
#' control [mean](../../../glossary.md#mean) and $\beta_1$ the difference between groups, so testing
#' $\beta_1 = 0$ *is* the two-sample t-test.
#'
#' **What this cell does.** Two groups of 10; runs a t-test and a regression on a
#' 0/1 variable. **Output:** both results side by side.

#+ ttest_lm
g2 <- data.frame(treated = rep(0:1, each = 10))
g2$y <- 10 + 2 * g2$treated + rnorm(20, 0, 2)
tt <- t.test(y ~ treated, data = g2, var.equal = TRUE)
lm_fit <- lm(y ~ treated, data = g2)
show_table(data.frame(method = c("t-test", "linear model"),
                      difference = c(diff(tt$estimate), coef(lm_fit)["treated"]),
                      t = c(-tt$statistic, summary(lm_fit)$coef["treated", "t value"]),
                      p = c(tt$p.value, summary(lm_fit)$coef["treated", "Pr(>|t|)"])), digits = 4)

#' **What you see.** Identical difference, t and p. [ANOVA](../../../glossary.md#anova), [covariate](../../../glossary.md#covariate) adjustment
#' and limma are all this same model with more columns (Topic 11).
#'

#' **What this cell does.** Plots the 20 values against treatment (0 or 1) with
#' the fitted regression line through the two group means. **Output:** a
#' figure.

#+ fig_ttest_lm_f6
show_plot("ttest_lm_f6", function() {
  plot(g2$treated + runif(20, -0.05, 0.05), g2$y, pch = 19, col = COL["blue"], xaxt = "n", xlab = "", ylab = "y", main = "The t-test is a regression on a 0/1 variable")
  axis(1, 0:1, c("control (0)", "treated (1)")); cf <- coef(lm_fit); segments(0, cf[1], 1, cf[1] + cf[2], col = COL["red"], lwd = 2)
  legend("topleft", sprintf("intercept %.2f (control mean), slope %.2f", cf[1], cf[2]), col = COL["red"], lwd = 2, bty = "n", cex = 0.8)
}, width = 5.5, height = 3.8)

#' **What you see.** The intercept is the control mean and the slope is the
#' difference between the groups, so testing the slope is the same as the
#' t-test.
#'
#' ## 3. What "adjusting for" does: confounding
#'
#' A **confounder** $C$ causes both the exposure $X$ and the outcome $Y$. If you
#' leave it out, its effect leaks into the coefficient of $X$ (eq. (0.41)):
#'
#' $$\hat\beta_{X,\ \text{unadjusted}} \approx \beta_X + \beta_C\,\gamma$$
#'
#' where $\beta_X$ is the true effect of $X$, $\beta_C$ the effect of $C$ on $Y$,
#' and $\gamma$ the slope of $C$ on $X$ (how much $C$ changes per unit of $X$).
#' The extra term is pure [bias](../../../glossary.md#bias).
#'
#' **What this cell does.** Simulates 300 patients: sicker patients (severity)
#' get more drug and have higher marker values; the drug itself does **nothing**.
#' It fits the model without and with severity, and draws the data coloured by
#' severity. **Output:** a table and a figure.

#+ confounding
n <- 300
sev <- rnorm(n)
dose <- sev + rnorm(n, 0, 0.7)                 # sicker patients get more drug
marker <- 2 * sev + 0 * dose + rnorm(n)        # the drug does nothing
cd <- data.frame(sev, dose, marker)
unadj <- lm(marker ~ dose, cd); adj <- lm(marker ~ dose + sev, cd)
show_table(data.frame(model = c("marker ~ dose", "marker ~ dose + severity"),
                      dose_coefficient = c(coef(unadj)["dose"], coef(adj)["dose"]),
                      p = c(summary(unadj)$coef["dose", 4], summary(adj)$coef["dose", 4])), digits = 4)
show_plot("confounding", function() {
  pal <- colorRampPalette(c(COL["blue"], "grey90", COL["red"]))(50)
  plot(dose, marker, pch = 19, cex = 0.7, col = pal[cut(sev, 50)], xlab = "drug dose", ylab = "marker",
       main = "A drug that does nothing looks effective")
  abline(unadj, lwd = 2)
  legend("topleft", sprintf("ignoring severity: slope %.2f (colour = severity)", coef(unadj)["dose"]), lwd = 2, bty = "n")
})

#' **What you see.** Ignoring severity the drug "raises" the marker by about 1.4
#' per unit dose, with a tiny p-value. Adjusting for severity the coefficient drops
#' to about 0: the colours show why, since high-dose patients are the red, sick
#' ones. "Adjusting" compares patients *at the same severity*.
#'
#' ## 4. The four roles, and why "adjust for everything" is wrong
#'
#' | Role of the third variable | Path | Adjust? |
#' |---|---|---|
#' | confounder $C$ | $X \leftarrow C \rightarrow Y$ | **yes**: removes bias |
#' | mediator $M$ | $X \rightarrow M \rightarrow Y$ | **no** (for the total effect): removes real signal |
#' | collider $S$ | $X \rightarrow S \leftarrow Y$ | **never**: creates bias |
#' | precision variable $P$ | $P \rightarrow Y$ only | yes: no bias, smaller SE |
#'
#' For a mediator, the total effect splits into a direct part and a part through
#' the mediator (eq. (0.42)):
#'
#' $$\text{total effect} = \beta_X + \alpha_M\,\beta_M$$
#'
#' where $\beta_X$ is the direct effect, $\alpha_M$ the effect of $X$ on $M$ and
#' $\beta_M$ the effect of $M$ on $Y$.
#'
#' **What this cell does.** Simulates each structure with a true total effect of
#' $X$ on $Y$ of 1 (0 for the collider case) and fits $Y \sim X$ and
#' $Y \sim X + Z$. **Output:** a table and a bar chart of the estimates.

#+ roles
estimates <- function(structure, n = 2000) {
  x <- rnorm(n)
  if (structure == "confounder") { z <- rnorm(n); x <- x + z; y <- x + 2 * z + rnorm(n); truth <- 1 }
  else if (structure == "mediator") { z <- x + rnorm(n); y <- 0.5 * x + 0.5 * z + rnorm(n); truth <- 1 }
  else if (structure == "collider") { y <- rnorm(n); z <- x + y + rnorm(n, 0, 0.5); truth <- 0 }
  else { z <- rnorm(n); y <- x + 3 * z + rnorm(n); truth <- 1 }
  m0 <- summary(lm(y ~ x))$coef; m1 <- summary(lm(y ~ x + z))$coef
  data.frame(role = structure, truth = truth, y_on_x = m0["x", 1], y_on_x_z = m1["x", 1],
             SE_y_on_x = m0["x", 2], SE_y_on_x_z = m1["x", 2])
}
roles <- do.call(rbind, lapply(c("confounder", "mediator", "collider", "precision"), estimates))
show_table(roles)
show_plot("four_roles", function() {
  b <- barplot(t(as.matrix(roles[, c("y_on_x", "y_on_x_z")])), beside = TRUE, names.arg = roles$role,
               col = c("grey60", COL["blue"]), ylab = "estimated effect of x", ylim = c(-0.8, 3),
               main = "Adjusting helps for a confounder, hurts for a mediator or collider")
  segments(b[1, ] - 0.5, roles$truth, b[2, ] + 0.5, roles$truth, col = COL["red"], lwd = 3)
  legend("topright", c("y ~ x", "y ~ x + z", "truth"), fill = c("grey60", COL["blue"], NA), border = NA,
         col = c(NA, NA, COL["red"]), lwd = c(NA, NA, 3), bty = "n")
}, width = 8, height = 3.8)

#' **What you see.** Confounder: only the adjusted model is right. Mediator: the
#' adjusted model shows only the direct part (0.5), hiding half the effect.
#' Collider: $x$ has no effect, but adjusting creates a strongly negative one.
#' Precision variable: both are right, and the adjusted SE is much smaller. Which
#' variables to adjust for is decided by the **causal structure**, not by the
#' data (Topic 32).
#'
#' ## 5. Why randomisation beats any analysis
#'
#' If the experimenter assigns treatment at random, no variable, measured or not,
#' can cause both treatment and outcome, so there is nothing to adjust for.
#'
#' **What this cell does.** 2,000 simulated observational studies (treatment
#' depends on an *unmeasured* frailty) and 2,000 randomised ones, all with a true
#' effect of 1. **Output:** a [histogram](../../../glossary.md#histogram) of the estimates.

#+ randomisation
obs_est <- rand_est <- numeric(2000)
for (r in 1:2000) {
  frail <- rnorm(100)
  t_obs <- as.numeric(frail + rnorm(100) > 0)                 # frail patients get treated more
  t_rand <- rbinom(100, 1, 0.5)                               # coin-flip assignment
  y1 <- t_obs + 2 * frail + rnorm(100); y2 <- t_rand + 2 * frail + rnorm(100)
  obs_est[r] <- mean(y1[t_obs == 1]) - mean(y1[t_obs == 0])
  rand_est[r] <- mean(y2[t_rand == 1]) - mean(y2[t_rand == 0])
}
show_plot("randomisation", function() {
  br <- seq(min(c(obs_est, rand_est)), max(c(obs_est, rand_est)), length.out = 60)
  hist(obs_est, breaks = br, col = adjustcolor(COL["red"], 0.6), border = NA, xlab = "estimated treatment effect",
       ylab = "studies", main = "An unmeasured confounder biases every observational study")
  hist(rand_est, breaks = br, col = adjustcolor(COL["blue"], 0.6), border = NA, add = TRUE)
  abline(v = 1, lwd = 2)
  legend("topright", c(sprintf("observational: mean %.2f", mean(obs_est)),
                       sprintf("randomised: mean %.2f", mean(rand_est)), "truth = 1"),
         fill = c(adjustcolor(COL[c("red", "blue")], 0.6), NA), border = NA, lwd = c(NA, NA, 2), bty = "n")
})

#' **What you see.** The randomised studies centre on the truth; the
#' observational ones centre far away, and more data would only make them more
#' precisely wrong. No analysis can adjust for a confounder nobody measured;
#' randomisation removes it by design.
#'
#' # Problems
#'
#' ## Problem 1: Correlation, slope and $R^2$ are different numbers
#'
#' Two datasets share a slope of 1 but differ in noise:
#'
#' **What this cell does.** Builds two datasets with the same $x$ values and
#' the same slope ($y = x + \text{noise}$) but noise SD 0.3 and 2.0, and plots
#' them side by side. **Output:** a two-panel figure.

#+ problem1_setup
x1 <- rnorm(200)
low <- data.frame(x = x1, y = x1 + rnorm(200, 0, 0.3))
high <- data.frame(x = x1, y = x1 + rnorm(200, 0, 2))
show_plot("noise_levels", function() {
  par(mfrow = c(1, 2))
  plot(low$x, low$y, pch = 19, cex = 0.5, col = COL["blue"], main = "low noise", xlab = "x", ylab = "y", ylim = range(high$y))
  plot(high$x, high$y, pch = 19, cex = 0.5, col = COL["blue"], main = "high noise", xlab = "x", ylab = "y")
}, width = 10, height = 3.6)

#' **Your task.** For each dataset report the fitted slope, the correlation $r$
#' and $R^2$ (the fraction of the [variance](../../../glossary.md#variance) of $y$ explained).
#'
#' **Hints.** `cor(x, y)`; `summary(fit)$r.squared`.
#'
#' **What you should see.** Both slopes about 1; $r$ about 0.96 vs 0.45; $R^2 = r^2$.

#+ problem1
exercise({
  res <- data.frame()
  for (name in c("low noise", "high noise")) {
    dd <- if (name == "low noise") low else high
    f <- lm(y ~ x, dd)
    res <- rbind(res, data.frame(data = name, slope = coef(f)["x"], r = cor(dd$x, .___), R2 = .___))
  }
  show_table(res)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (name in c("low noise", "high noise")) {
#   dd <- if (name == "low noise") low else high
#   f <- lm(y ~ x, dd)
#   res <- rbind(res, data.frame(data = name, slope = coef(f)["x"], r = cor(dd$x, dd$y), R2 = summary(f)$r.squared))
# }
# show_table(res)

#' **Explanation.** The slope measures *how much* $y$ changes per unit $x$; $r$
#' and $R^2$ measure *how tightly* the points follow the line. A strong effect can
#' have a low $r$ (noisy data), and a tiny effect a high $r$.
#'
#' ## Problem 2: Simpson's paradox
#'
#' Three batches; within each batch $y$ *falls* with $x$, but the batches with
#' high $x$ also have high $y$.
#'
#' **What this cell does.** Simulates three batches whose centres rise together
#' while, inside each batch, $y$ falls with $x$ (slope $-0.8$), and plots them
#' coloured by batch. **Output:** a figure.

#+ problem2_setup
simp <- do.call(rbind, lapply(0:2, function(b) {
  cx <- c(0, 3, 6)[b + 1]; cy <- c(0, 4, 8)[b + 1]; xb <- rnorm(40, cx, 0.8)
  data.frame(x = xb, y = cy - 0.8 * (xb - cx) + rnorm(40, 0, 0.5), batch = paste0("b", b))
}))
show_plot("simpson", function() {
  plot(simp$x, simp$y, pch = 19, cex = 0.7, col = COL[as.integer(factor(simp$batch))], xlab = "x", ylab = "y",
       main = "Three batches")
  legend("topleft", levels(factor(simp$batch)), col = COL[1:3], pch = 19, bty = "n")
})

#' **Your task.** Fit $y \sim x$ and $y \sim x + \text{batch}$ and compare the
#' $x$ coefficients.
#'
#' **What you should see.** About +1.2 without batch and about -0.8 with it.

#+ problem2
exercise({
  f0 <- lm(y ~ x, simp)
  f1 <- lm(.___, simp)
  cat(sprintf("ignoring batch: slope %+.2f;  within batch: slope %+.2f\n", coef(f0)["x"], coef(f1)["x"]))
})
## SOLUTION (uncomment to check)
# f0 <- lm(y ~ x, simp)
# f1 <- lm(y ~ x + batch, simp)
# cat(sprintf("ignoring batch: slope %+.2f;  within batch: slope %+.2f\n", coef(f0)["x"], coef(f1)["x"]))

#' **Explanation.** The sign flips. Which answer is right depends on the question
#' and on whether batch is a confounder: if batch drives both $x$ and $y$, the
#' within-batch slope is the one to report (Topic 19).
#'
#' ## Problem 3: Build a collider
#'
#' Two independent traits: $x$ (exposure) and $y$ (outcome). [Samples](../../../glossary.md#sample) are kept
#' only if $x + y$ is large (for example, a quality filter that depends on both).
#'
#' **Your task.** Simulate 5,000 samples, keep those with $x + y > 1$, and compare
#' the correlation of $x$ and $y$ before and after selection.
#'
#' **What you should see.** About 0 in all samples and clearly negative in the
#' kept ones.

#+ problem3
exercise({
  xs <- rnorm(5000); ys <- rnorm(5000)
  keep <- (xs + ys) > .___
  cat(sprintf("all samples: r = %+.2f\n", cor(xs, ys)))
  cat(sprintf("kept samples: r = %+.2f  (%d kept)\n", cor(xs[keep], .___), sum(keep)))
})
## SOLUTION (uncomment to check)
# xs <- rnorm(5000); ys <- rnorm(5000)
# keep <- (xs + ys) > 1
# cat(sprintf("all samples: r = %+.2f\n", cor(xs, ys)))
# cat(sprintf("kept samples: r = %+.2f  (%d kept)\n", cor(xs[keep], ys[keep]), sum(keep)))

#' **Explanation.** Among kept samples, a low $x$ must be compensated by a high
#' $y$ to pass the filter, so a negative association appears from nothing.
#' Selecting on (or adjusting for) a common effect creates bias (Topic 32).
#'
#' ## What to take away
#'
#' 1. Nearly every method is $Y = \beta_0 + \sum \beta_j X_j + \varepsilon$; a
#'    t-test is the one-predictor case.
#' 2. A coefficient is an effect **holding the other predictors fixed**.
#' 3. Adjust for **confounders**, not for **mediators** (total effect) and never
#'    for **colliders**; precision variables shrink the SE.
#' 4. Slope, $r$ and $R^2$ answer different questions.
#' 5. **Randomisation** removes confounding by design.
#'
#' You have finished the foundations. Continue with
#' [Module 00](../core/00_setup_and_environment.nb.html) and then Topic 1.
