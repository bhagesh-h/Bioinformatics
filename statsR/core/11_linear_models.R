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
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [least squares](../../../glossary.md#least-squares) with matrices, the hat matrix and SEs, eqs. (11.1)-(11.5) | matrix algebra (`crossprod`, `solve`) |
#' | nested F tests and $R^2$, eqs. (11.6)-(11.7) | `anova` |
#' | confidence vs [prediction intervals](../../../glossary.md#prediction-interval), eqs. (11.8)-(11.9) | `predict(..., interval = )` |
#' | [leverage](../../../glossary.md#leverage-and-cooks-distance), Cook's distance, [VIF](../../../glossary.md#variance-inflation-factor), eqs. (11.10)-(11.12) | |
#' | [splines](../../../glossary.md#spline), eq. (11.13) | `splines::ns` |
#'
#' **Where this fits.** [Correlation](../../../glossary.md#correlation) (Module 10) measures association; a linear
#' model describes it with an equation, adjusts for other variables, and
#' underlies almost every later method: [ANOVA](../../../glossary.md#anova) (12), [GLMs](../../../glossary.md#generalised-linear-model) (13), [mixed models](../../../glossary.md#mixed-model)
#' (14) and the omics pipelines.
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

course_setup("11_linear_models")
set.seed(11)

#' ## 1. Least squares with matrices
#'
#' (eqs. (11.1)-(11.5)):
#'
#' $$\mathbf{y} = \mathbf{X}\boldsymbol\beta + \boldsymbol\varepsilon, \quad \hat{\boldsymbol\beta} = (\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{y}, \quad \mathbf{H} = \mathbf{X}(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{X}^\top, \quad \operatorname{Var}(\hat{\boldsymbol\beta}) = \sigma^2(\mathbf{X}^\top\mathbf{X})^{-1}, \quad \hat\sigma^2 = \frac{\mathrm{RSS}}{n-p}$$
#'
#' where $\mathbf y$ is the outcome vector, $\mathbf X$ the $n \times p$ design
#' matrix (a column of 1s and one column per predictor), $\boldsymbol\beta$ the
#' coefficients, $\mathbf H$ the hat matrix ($\hat{\mathbf y} = \mathbf{H}\mathbf{y}$),
#' RSS the [residual](../../../glossary.md#residual) sum of squares and $t_j = \hat\beta_j / \mathrm{SE}(\hat\beta_j)$
#' the t statistic.
#'
#' **What this cell does.** Simulates expression depending on age and sex, builds
#' $\mathbf X$, computes $\hat{\boldsymbol\beta}$, SEs and t by the formulas, and
#' compares with the library. **Output:** a table.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `X.T @ X` | `t(X) %*% X` or `crossprod(X)` | matrix product $\mathbf X^\top \mathbf X$ |
#' | `np.linalg.solve(A, b)` | `solve(A, b)` | solve $\mathbf A \mathbf x = \mathbf b$ (never invert when you can solve) |
#' | `np.column_stack([...])` | `cbind(...)` | put columns side by side |

#+ ols
n <- 60
d <- data.frame(age = runif(n, 20, 70), sex = rbinom(n, 1, 0.5))
d$expr <- 5 + 0.04 * d$age + 0.8 * d$sex + rnorm(n, 0, 0.7)
X <- cbind(1, d$age, d$sex); y <- d$expr
beta <- solve(crossprod(X), crossprod(X, y))
res <- y - X %*% beta; p <- ncol(X); sigma2 <- sum(res^2) / (n - p)
se <- sqrt(diag(sigma2 * solve(crossprod(X))))
fit <- lm(expr ~ age + sex, d)
show_table(data.frame(term = c("intercept", "age", "sex"), by_hand_beta = as.vector(beta), SE = se, t = as.vector(beta) / se,
                      library_beta = coef(fit), library_SE = summary(fit)$coef[, 2]), digits = 4)

#' **What you see.** The formulas reproduce the library exactly. The sex
#' coefficient is the difference between sexes *at the same age*.
#'

#' **What this cell does.** Plots expression against age coloured by sex, with
#' the fitted model drawn as two parallel lines (one per sex) from the
#' coefficients computed by hand. **Output:** a figure.

#+ fig_two_lines
show_plot("two_lines", function() {
  plot(d$age, d$expr, pch = 19, col = ifelse(d$sex == 1, COL["red"], COL["blue"]), xlab = "age", ylab = "expression",
       main = sprintf("slope per year %.3f; gap between sexes %.2f", beta[2], beta[3]))
  abline(beta[1], beta[2], col = COL["blue"]); abline(beta[1] + beta[3], beta[2], col = COL["red"])
  legend("topleft", c("sex = 0", "sex = 1"), col = COL[c("blue", "red")], pch = 19, bty = "n", cex = 0.8)
}, width = 6.5, height = 4)

#' **What you see.** Each coefficient is a piece of the picture: the intercept
#' places the blue line, the age coefficient is the common slope, and the sex
#' coefficient is the vertical gap between the lines.
#'
#' ## 2. Nested F test and $R^2$
#'
#' (eqs. (11.6)-(11.7)):
#'
#' $$F = \frac{(\mathrm{RSS}_0 - \mathrm{RSS}_1)/(p_1 - p_0)}{\mathrm{RSS}_1/(n-p_1)}, \qquad R^2 = 1 - \frac{\mathrm{RSS}}{\mathrm{TSS}}, \quad R^2_{\text{adj}} = 1 - \frac{\mathrm{RSS}/(n-p)}{\mathrm{TSS}/(n-1)}$$
#'
#' where model 0 is nested in model 1, $p$ counts coefficients and TSS is the
#' total sum of squares around $\bar y$.
#'
#' **What this cell does.** Adds 1 to 20 pure-noise predictors and tracks $R^2$ and
#' adjusted $R^2$; then F-tests whether 10 noise predictors add anything.
#' **Output:** a figure and an F test.

#+ ftest
dn <- d; r2 <- r2a <- numeric(21)
for (k in 0:20) {
  if (k > 0) dn[[paste0("noise", k)]] <- rnorm(n)
  f_ <- lm(as.formula(paste("expr ~", paste(c("age", "sex", if (k > 0) paste0("noise", 1:k)), collapse = " + "))), dn)
  r2[k + 1] <- summary(f_)$r.squared; r2a[k + 1] <- summary(f_)$adj.r.squared
}
show_plot("r2_noise", function() {
  plot(0:20, r2, type = "b", pch = 19, col = COL["red"], ylim = range(c(r2, r2a)), xlab = "pure-noise predictors added",
       ylab = "value", main = "R^2 always rises; it cannot select models")
  lines(0:20, r2a, type = "b", pch = 19, col = COL["blue"]); legend("right", c("R^2", "adjusted R^2"), col = COL[c("red", "blue")], lwd = 2, bty = "n")
}, width = 6.5, height = 3.6)
small <- lm(expr ~ age + sex, dn); big <- lm(as.formula(paste("expr ~ age + sex +", paste0("noise", 1:10, collapse = " + "))), dn)
print(anova(small, big))

#' **What you see.** $R^2$ climbs with every useless predictor; adjusted $R^2$
#' does not. The F test correctly finds no evidence for the 10 noise predictors.
#' Neither is a validation metric (Topic 31).
#'
#' ## 3. Confidence versus prediction intervals
#'
#' (eqs. (11.8)-(11.9)):
#'
#' $$\hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{\mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0} \ \text{(mean)}, \qquad \hat{y}_0 \pm t_{1-\alpha/2,n-p}\,\hat\sigma\sqrt{1 + \mathbf{x}_0^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_0} \ \text{(new observation)}$$
#'
#' where $\mathbf x_0$ is a new [covariate](../../../glossary.md#covariate) vector and $\hat y_0$ its prediction.
#'
#' **What this cell does.** Fits expression on age and draws both bands.

#+ cipi
f1 <- lm(expr ~ age, d)
grid <- data.frame(age = seq(15, 75, length.out = 100))
ci <- predict(f1, grid, interval = "confidence"); pi <- predict(f1, grid, interval = "prediction")
show_plot("ci_vs_pi", function() {
  plot(d$age, d$expr, pch = 19, cex = 0.7, xlab = "age", ylab = "expression", ylim = range(pi),
       main = "The PI never shrinks to zero; the CI does as n grows")
  polygon(c(grid$age, rev(grid$age)), c(pi[, 2], rev(pi[, 3])), col = adjustcolor(COL["orange"], 0.2), border = NA)
  polygon(c(grid$age, rev(grid$age)), c(ci[, 2], rev(ci[, 3])), col = adjustcolor(COL["blue"], 0.35), border = NA)
  lines(grid$age, ci[, 1], col = COL["blue"], lwd = 2)
  legend("topleft", c("95% prediction interval", "95% CI for the mean"), fill = c(adjustcolor(COL["orange"], 0.2), adjustcolor(COL["blue"], 0.35)), border = NA, bty = "n")
})

#' **What you see.** The CI (where the mean line is) is narrow; the PI (where a
#' new person will land) is wide, because of the "+1": individual noise that no
#' amount of data removes.
#'
#' ## 4. Leverage, influence and collinearity
#'
#' (eqs. (11.10)-(11.12)):
#'
#' $$h_{ii} = \mathbf{x}_i^\top(\mathbf{X}^\top\mathbf{X})^{-1}\mathbf{x}_i, \qquad D_i = \frac{r_i^2}{p}\cdot\frac{h_{ii}}{1-h_{ii}}, \qquad \mathrm{VIF}_j = \frac{1}{1 - R_j^2}$$
#'
#' where $h_{ii}$ is the leverage of point $i$ (how unusual its predictors are),
#' $r_i$ its standardised residual, $D_i$ Cook's distance (its influence), and
#' $R_j^2$ the $R^2$ of predictor $j$ regressed on the others.
#'
#' **What this cell does.** Adds one point far out in age with a low value,
#' computes leverage and Cook's D, and compares slopes with and without it; then
#' computes the VIF for two nearly collinear predictors. **Output:** a figure and
#' numbers.

#+ influence
d2 <- rbind(d, data.frame(age = 120, sex = 0, expr = 5))
f2 <- lm(expr ~ age, d2); h <- hatvalues(f2); D <- cooks.distance(f2)
cat(sprintf("new point: leverage %.2f (flag > %.2f), Cook's D %.2f (flag > %.2f)\n", h[nrow(d2)], 4 / nrow(d2), D[nrow(d2)], 4 / nrow(d2)))
cat(sprintf("slope without the point %.4f, with it %.4f\n", coef(f1)[2], coef(f2)[2]))
show_plot("influence", function() {
  plot(d2$age, d2$expr, pch = 19, cex = 0.6 + 3 * D / max(D), col = hcl.colors(100, "viridis")[ceiling(99 * D / max(D)) + 1],
       xlab = "age", ylab = "expression", main = "High leverage + large residual = influence")
  abline(f1, lty = 2, col = "grey40"); abline(f2, col = COL["red"], lwd = 2)
  legend("topleft", c("without", "with the point"), lty = c(2, 1), col = c("grey40", COL["red"]), bty = "n")
})
x1 <- rnorm(100); x2 <- x1 + rnorm(100, 0, 0.1)
r2_12 <- cor(x1, x2)^2
cat(sprintf("VIF of x1 given x2: %.1f  (SE inflated %.1fx)\n", 1 / (1 - r2_12), sqrt(1 / (1 - r2_12))))

#' **What you see.** One point with extreme age drags the slope; it has both high
#' leverage and a large residual, hence a large Cook's D. Two nearly identical
#' predictors have a VIF near 100: each coefficient's SE is 10 times larger than
#' with either alone.
#'
#' ## 5. Nonlinearity with splines
#'
#' A linear model is linear in the *coefficients*, so curves are fitted with basis
#' functions (eq. (11.13)):
#'
#' $$\mathbb{E}[y \mid x] = \beta_0 + \sum_{k=1}^{K}\beta_k B_k(x)$$
#'
#' where $B_1, \dots, B_K$ are fixed curves (a spline basis) and $K$ sets how
#' flexible the fit is.
#'
#' **What this cell does.** Fits a straight line and a natural spline with 5
#' [degrees of freedom](../../../glossary.md#degrees-of-freedom) to a dose-response curve. **Output:** a figure.

#+ spline
dr <- data.frame(dose = runif(120, 0, 10)); dr$resp <- 10 / (1 + exp(-(dr$dose - 5))) + rnorm(120, 0, 0.8)
lin <- lm(resp ~ dose, dr); spl <- lm(resp ~ splines::ns(dose, df = 5), dr)
gd <- data.frame(dose = seq(0, 10, length.out = 200))
show_plot("spline", function() {
  plot(dr$dose, dr$resp, pch = 16, cex = 0.6, col = "grey50", xlab = "dose", ylab = "response", main = "Linear in the coefficients, curved in dose")
  lines(gd$dose, predict(lin, gd), col = COL["red"], lwd = 2); lines(gd$dose, predict(spl, gd), col = COL["blue"], lwd = 2)
  legend("topleft", c(sprintf("straight line (R^2 %.2f)", summary(lin)$r.squared), sprintf("natural spline, 5 df (R^2 %.2f)", summary(spl)$r.squared)),
         col = COL[c("red", "blue")], lwd = 2, bty = "n")
})

#' **What you see.** The straight line misses the S-shape; the spline follows it
#' with 5 coefficients, and it is still an ordinary linear model.
#'
#' # Problems
#'
#' ## Problem 1: The hat matrix
#'
#' **Your task.** Compute $\mathbf H$ for the section 1 data and check that
#' $\mathbf{H}\mathbf{y}$ equals the fitted values and that the leverages
#' $h_{ii}$ sum to $p = 3$.
#'
#' **What you should see.** `TRUE`, and a sum of leverages of 3.000.

#+ problem1
exercise({
  H <- X %*% solve(crossprod(X)) %*% t(.___)
  cat("Hy equals fitted values:", isTRUE(all.equal(as.vector(H %*% y), unname(fitted(fit)))), "\n")
  cat(sprintf("sum of leverages: %.3f\n", sum(diag(.___))))
})
## SOLUTION (uncomment to check)
# H <- X %*% solve(crossprod(X)) %*% t(X)
# cat("Hy equals fitted values:", isTRUE(all.equal(as.vector(H %*% y), unname(fitted(fit)))), "\n")
# cat(sprintf("sum of leverages: %.3f\n", sum(diag(H))))

#' **Explanation.** $\mathbf H$ projects $\mathbf y$ onto the columns of
#' $\mathbf X$ (Topic 16); its trace is the number of coefficients.
#'
#' ## Problem 2: Prediction interval coverage
#'
#' **Your task.** Simulate a new person at age 50 from the true model 1,000 times
#' and count how often they fall inside the 95% PI of section 3's fit.
#'
#' **What you should see.** About 95% (the CI would cover far fewer).

#+ problem2
exercise({
  pr <- predict(f1, data.frame(age = 50), interval = "prediction"); cr <- predict(f1, data.frame(age = 50), interval = "confidence")
  new <- 5 + 0.04 * 50 + 0.8 * rbinom(1000, 1, 0.5) + rnorm(1000, 0, 0.7)
  cat(sprintf("inside PI: %.3f;  inside CI: %.3f\n", mean(new > pr[2] & new < pr[3]), mean(new > cr[2] & new < .___)))
})
## SOLUTION (uncomment to check)
# pr <- predict(f1, data.frame(age = 50), interval = "prediction"); cr <- predict(f1, data.frame(age = 50), interval = "confidence")
# new <- 5 + 0.04 * 50 + 0.8 * rbinom(1000, 1, 0.5) + rnorm(1000, 0, 0.7)
# cat(sprintf("inside PI: %.3f;  inside CI: %.3f\n", mean(new > pr[2] & new < pr[3]), mean(new > cr[2] & new < cr[3])))

#' **Explanation.** The CI is about the mean line and covers individuals poorly;
#' use the PI for statements about a new patient or sample. (The model here omits
#' sex, so its residual SD absorbs the sex effect.)
#'
#' ## What to take away
#'
#' 1. $\hat{\boldsymbol\beta} = (\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$;
#'    SEs from $\hat\sigma^2(\mathbf X^\top \mathbf X)^{-1}$.
#' 2. $R^2$ always rises; compare nested models with F.
#' 3. CI for the mean line, PI for a new observation.
#' 4. Check leverage, Cook's D and VIF.
#' 5. Splines make curves with a linear model.
#'
#' **Next:** [Module 12](12_anova_and_contrasts.nb.html).
