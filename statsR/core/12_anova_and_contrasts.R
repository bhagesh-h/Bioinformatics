#' ---
#' title: "Module 12 - [ANOVA](../../../glossary.md#anova), factorial designs, and contrasts"
#' output: html_notebook
#' ---
#'

#' # Module 12: ANOVA, factorial designs, and contrasts
#'
#' **Curriculum link:** `stats.md` -> Topic 12, equations (12.1)-(12.7)
#' ([Topic 12](../../../stats.md#topic-12-anova-factorial-designs-and-contrasts))
#' **Assumes:** `11`, `08`.
#'
#' **Next:** [Module 13 Generalised linear models](13_generalized_linear_models.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the sum-of-squares decomposition and the F test, eqs. (12.1)-(12.2) | `anova` |
#' | [contrasts](../../../glossary.md#contrast), eq. (12.3) | a weight vector times group means |
#' | coding schemes: treatment vs sum-to-zero | `contrasts = list(g = "contr.sum")` |
#' | factorial designs and [interaction](../../../glossary.md#interaction), eqs. (12.4)-(12.5b) | `a * b` |
#' | $\omega^2$ and Tukey's HSD, eqs. (12.6)-(12.7) | `TukeyHSD` |
#'
#' **Where this fits.** ANOVA and contrasts are [linear models](../../../glossary.md#linear-regression) (Module 11) with
#' categorical predictors: several groups, factorial designs and the specific
#' comparisons biologists want. Module 13 extends linear models to counts and
#' yes/no outcomes.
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

course_setup("12_anova_and_contrasts")
set.seed(12)

#' ## 1. The sum-of-squares decomposition and the F test
#'
#' With $k$ groups of size $n_j$ and $N = \sum n_j$ (eqs. (12.1)-(12.2)):
#'
#' $$\underbrace{\sum_{j}\sum_{i}(y_{ij}-\bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{total}}} = \underbrace{\sum_j n_j(\bar{y}_j - \bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{between}}} + \underbrace{\sum_j\sum_i (y_{ij}-\bar{y}_j)^2}_{\mathrm{SS}_{\text{within}}}, \qquad F = \frac{\mathrm{SS}_{\text{between}}/(k-1)}{\mathrm{SS}_{\text{within}}/(N-k)}$$
#'
#' where $y_{ij}$ is observation $i$ in group $j$, $\bar y_j$ the group mean and
#' $\bar y_{\cdot\cdot}$ the grand mean.
#'
#' **What this cell does.** Four doses with 6 mice each; computes the three sums
#' of squares by hand, the F statistic, and compares with the library ANOVA table.
#' **Output:** tables and a figure.

#+ anova
doses <- c("control", "low", "mid", "high"); mu <- c(10, 10.5, 11.5, 12)
d <- data.frame(dose = factor(rep(doses, each = 6), levels = doses), y = unlist(lapply(mu, function(m) rnorm(6, m, 1.2))))
gm <- mean(d$y); means <- ave(d$y, d$dose)
ss_b <- sum((means - gm)^2); ss_w <- sum((d$y - means)^2); ss_t <- sum((d$y - gm)^2)
F <- (ss_b / 3) / (ss_w / 20)
show_table(data.frame(SS = c("between", "within", "total", "between + within"), value = c(ss_b, ss_w, ss_t, ss_b + ss_w)))
cat(sprintf("F = %.3f, p = %.4f\n", F, pf(F, 3, 20, lower.tail = FALSE)))
print(anova(lm(y ~ dose, d)))
show_plot("anova", function() {
  stripchart(y ~ dose, d, vertical = TRUE, pch = 19, col = COL["blue"], method = "jitter", ylab = "response",
             main = "Between: red bars vs dashed line. Within: dots vs red bars")
  segments(1:4 - 0.3, tapply(d$y, d$dose, mean), 1:4 + 0.3, tapply(d$y, d$dose, mean), col = COL["red"], lwd = 3)
  abline(h = gm, lty = 2)
})

#' **What you see.** Between + within = total exactly, and the hand-made F matches
#' the table. The F test asks only "are the means all equal?"; the scientific
#' questions come next.
#'
#' ## 2. Contrasts
#'
#' (eq. (12.3)):
#'
#' $$L = \sum_{j} c_j \mu_j,\ \sum_j c_j = 0; \qquad \hat L = \sum_j c_j \bar y_j, \quad \widehat{\operatorname{Var}}(\hat L) = \hat\sigma^2\sum_j \frac{c_j^2}{n_j}$$
#'
#' where $c_j$ are weights chosen to ask one question and
#' $\hat\sigma^2 = \mathrm{SS}_{\text{within}}/(N - k)$; then
#' $t = \hat L / \mathrm{SE}(\hat L) \sim t_{N-k}$.
#'
#' **What this cell does.** Tests three contrasts: high vs control, any dose vs
#' control, and a linear trend. **Output:** a table.

#+ contrasts
gmeans <- tapply(d$y, d$dose, mean); s2 <- ss_w / 20
res <- data.frame()
for (cc in list(list("high vs control", c(-1, 0, 0, 1)), list("treated vs control", c(-1, 1/3, 1/3, 1/3)), list("linear trend", c(-3, -1, 1, 3)))) {
  w <- cc[[2]]; L <- sum(w * gmeans); se <- sqrt(s2 * sum(w^2) / 6); t <- L / se
  res <- rbind(res, data.frame(contrast = cc[[1]], L = L, SE = se, t = t, p = 2 * pt(abs(t), 20, lower.tail = FALSE)))
}
show_table(res)

#' **What you see.** Each contrast answers one precise question with its own
#' estimate and [p-value](../../../glossary.md#p-value). With ordered doses the trend contrast uses all groups and
#' is typically the most powerful single question.
#'

#' **What this cell does.** Plots the four group means with their standard
#' errors and, below, the weights of each contrast. **Output:** a two-panel
#' figure.

#+ fig_contrasts
show_plot("contrasts", function() {
  layout(matrix(1:2), heights = c(2, 1.4)); par(mar = c(1, 4.5, 2, 1))
  se_ <- sqrt(s2 / 6)
  plot(1:4, gmeans, pch = 19, col = COL["blue"], ylim = range(c(gmeans - 2 * se_, gmeans + 2 * se_)), xaxt = "n", xlab = "", ylab = "group mean")
  arrows(1:4, gmeans - se_, 1:4, gmeans + se_, angle = 90, code = 3, length = 0.05, col = COL["blue"])
  par(mar = c(4, 4.5, 1, 1))
  W <- rbind(c(-1, 0, 0, 1), c(-1, 1/3, 1/3, 1/3), c(-3, -1, 1, 3) / 3)
  barplot(W, beside = TRUE, col = COL[c("red", "orange", "purple")], names.arg = names(gmeans), ylab = "weight (scaled)")
  legend("topleft", c("high vs control", "treated vs control", "linear trend"), fill = COL[c("red", "orange", "purple")], bty = "n", cex = 0.7)
}, width = 6.5, height = 5)

#' **What you see.** A contrast is a weighted sum of the group means with
#' weights adding to zero: the weights say exactly which comparison is being
#' tested (one group against another, one against the average of three, or a
#' steady trend).
#'
#' ## 3. Coding schemes change meaning, not fit
#'
#' With treatment coding $\beta_0$ is the reference group's mean and $\beta_j$ the
#' difference from it; with sum-to-zero coding $\beta_0$ is the unweighted grand
#' mean and $\beta_j$ the deviation of group $j$ from it.
#'
#' **What this cell does.** Fits both codings and compares coefficients and
#' fitted values. **Output:** a table.

#+ coding
f_tr <- lm(y ~ dose, d); f_sum <- lm(y ~ dose, d, contrasts = list(dose = "contr.sum"))
cat("treatment coding:", round(coef(f_tr), 3), "\n")
cat("sum coding:      ", round(coef(f_sum), 3), "\n")
cat("same fitted values:", isTRUE(all.equal(fitted(f_tr), fitted(f_sum))), "\n")

#' **What you see.** Different coefficients, identical fits. Always say which
#' coding produced a reported coefficient.
#'

#' **What this cell does.** Plots the coefficients of the two codings side by
#' side, and the group means each model predicts. **Output:** a two-panel
#' figure.

#+ fig_coding
show_plot("coding", function() {
  par(mfrow = c(1, 2))
  barplot(rbind(coef(f_tr), coef(f_sum)), beside = TRUE, col = COL[c("blue", "orange")], names.arg = paste0("b", 0:3), ylab = "coefficient", main = "Different coefficients")
  legend("topright", c("treatment coding", "sum coding"), fill = COL[c("blue", "orange")], bty = "n", cex = 0.8)
  lv <- levels(factor(d$dose)); pt <- tapply(fitted(f_tr), d$dose, mean); ps <- tapply(fitted(f_sum), d$dose, mean)
  plot(1:4, pt, pch = 19, cex = 1.6, col = COL["blue"], xaxt = "n", xlab = "", ylab = "predicted group mean", main = "Identical fitted values")
  points(1:4, ps, pch = 4, cex = 1.6, lwd = 2, col = COL["orange"]); axis(1, 1:4, lv)
}, width = 10, height = 3.6)

#' **What you see.** The codings give different coefficients because they
#' answer different questions (difference from control versus difference from
#' the grand mean), yet predict exactly the same group means.
#'
#' ## 4. Factorial designs and interaction
#'
#' (eqs. (12.4)-(12.5)):
#'
#' $$\mathbb{E}[y_{ijk}] = \mu + \alpha_i + \beta_j + (\alpha\beta)_{ij}, \qquad (\alpha\beta) \text{ captures } \big(\mu_{11} - \mu_{12}\big) - \big(\mu_{21} - \mu_{22}\big)$$
#'
#' where $\alpha_i$ is the effect of level $i$ of factor A ([genotype](../../../glossary.md#genotype)), $\beta_j$
#' of level $j$ of factor B (drug), and $(\alpha\beta)_{ij}$ the interaction: how
#' much the drug effect differs between genotypes.
#'
#' **What this cell does.** Simulates a 2 x 2 design where the drug works only in
#' wild type, fits the model with interaction, and draws the interaction plot.

#+ interaction
fd <- expand.grid(rep = 1:8, treat = c("placebo", "drug"), genotype = c("WT", "KO"))
fd$y <- 10 + 2 * (fd$genotype == "WT" & fd$treat == "drug") + rnorm(nrow(fd))
fi <- lm(y ~ genotype * treat, fd)
print(anova(fi))
cm <- tapply(fd$y, list(fd$genotype, fd$treat), mean)
cat("difference of differences:", round((cm["WT", "drug"] - cm["WT", "placebo"]) - (cm["KO", "drug"] - cm["KO", "placebo"]), 3), "\n")
show_plot("interaction", function() {
  plot(1:2, cm["WT", c("placebo", "drug")], type = "b", pch = 19, lwd = 2, col = COL["blue"], ylim = range(cm), xaxt = "n",
       xlab = "", ylab = "mean response", main = "Non-parallel lines = interaction", xlim = c(0.8, 2.2))
  lines(1:2, cm["KO", c("placebo", "drug")], type = "b", pch = 19, lwd = 2, col = COL["red"])
  axis(1, 1:2, c("placebo", "drug")); legend("topleft", c("WT", "KO"), col = COL[c("blue", "red")], lwd = 2, bty = "n")
}, width = 6, height = 3.6)

#' **What you see.** The drug raises wild type by about 2 and knockouts by about
#' 0: a difference of differences of about 2, and a significant interaction. With
#' an interaction, the "main effect of drug" (about 1) is an average that
#' describes neither genotype: report the simple effects.
#'
#' ## 5. Effect size and all-pairs comparisons
#'
#' (eqs. (12.6)-(12.7)):
#'
#' $$\omega^2 = \frac{\mathrm{SS}_{\text{between}} - (k-1)\mathrm{MS}_{\text{within}}}{\mathrm{SS}_{\text{total}} + \mathrm{MS}_{\text{within}}}, \qquad \bar{y}_i - \bar{y}_j \pm \frac{q_{1-\alpha;\,k,\,N-k}}{\sqrt{2}}\,\hat\sigma\sqrt{\frac{1}{n_i}+\frac{1}{n_j}}$$
#'
#' where $\mathrm{MS}_{\text{within}} = \mathrm{SS}_{\text{within}}/(N-k)$, $\eta^2 =
#' \mathrm{SS}_{\text{between}}/\mathrm{SS}_{\text{total}}$ is the [biased](../../../glossary.md#bias) version,
#' and $q$ is the studentised range [quantile](../../../glossary.md#quantile) used by Tukey's HSD.
#'
#' **What this cell does.** Computes $\eta^2$ and $\omega^2$, and all six pairwise
#' comparisons with Tukey's HSD. **Output:** numbers and a table.

#+ tukey
ms_w <- ss_w / 20
cat(sprintf("eta^2 = %.3f;  omega^2 = %.3f\n", ss_b / ss_t, (ss_b - 3 * ms_w) / (ss_t + ms_w)))
print(TukeyHSD(aov(y ~ dose, d)))

#' **What you see.** $\omega^2 < \eta^2$ (the correction removes chance
#' between-group variation). Tukey's intervals are wider than unadjusted ones
#' because they cover all six comparisons at once.
#'

#' **What this cell does.** Draws Tukey's simultaneous 95% intervals for all
#' pairwise differences between doses. **Output:** a figure.

#+ fig_tukey
show_plot("tukey", function() {
  par(mar = c(4.5, 10, 3, 1)); plot(TukeyHSD(aov(y ~ dose, d)), las = 1, cex.axis = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** Intervals that cross 0 are pairs the data cannot tell
#' apart. The intervals are wider than six separate t-intervals because they
#' hold for all six comparisons at once.
#'
#' # Problems
#'
#' ## Problem 1: A contrast of your own
#'
#' **Your task.** Test "mid and high together vs control and low together" with
#' weights $(-1/2, -1/2, 1/2, 1/2)$.
#'
#' **What you should see.** A positive $\hat L$ (about 1.5) with a small p-value.

#+ problem1
exercise({
  w <- c(-0.5, -0.5, .___, 0.5)
  L <- sum(w * gmeans); se <- sqrt(s2 * sum(w^2) / .___)
  cat(sprintf("L = %.3f, SE = %.3f, p = %.4f\n", L, se, 2 * pt(abs(L / se), 20, lower.tail = FALSE)))
})
## SOLUTION (uncomment to check)
# w <- c(-0.5, -0.5, 0.5, 0.5)
# L <- sum(w * gmeans); se <- sqrt(s2 * sum(w^2) / 6)
# cat(sprintf("L = %.3f, SE = %.3f, p = %.4f\n", L, se, 2 * pt(abs(L / se), 20, lower.tail = FALSE)))

#' **Explanation.** The weights sum to 0 and define exactly one question; the SE
#' follows from eq. (12.3).
#'
#' ## Problem 2: F equals t squared
#'
#' **Your task.** With only the control and high groups, check that the ANOVA $F$
#' equals the square of the pooled t statistic.
#'
#' **What you should see.** $t^2$ and $F$ equal to every printed decimal.

#+ problem2
exercise({
  two <- droplevels(d[d$dose %in% c("control", .___), ])
  t <- t.test(y ~ dose, two, var.equal = TRUE)$statistic
  F2 <- anova(lm(y ~ dose, two))$`F value`[1]
  cat(sprintf("t^2 = %.4f;  F = %.4f\n", t^2, F2))
})
## SOLUTION (uncomment to check)
# two <- droplevels(d[d$dose %in% c("control", "high"), ])
# t <- t.test(y ~ dose, two, var.equal = TRUE)$statistic
# F2 <- anova(lm(y ~ dose, two))$`F value`[1]
# cat(sprintf("t^2 = %.4f;  F = %.4f\n", t^2, F2))

#' **Explanation.** With two groups ANOVA and the [t-test](../../../glossary.md#t-test) are the same linear
#' model.
#'
#' ## What to take away
#'
#' 1. Total SS = between + within; F compares their mean squares.
#' 2. Contrasts ask the scientific questions.
#' 3. Coding changes coefficient meanings, never the fit.
#' 4. Interaction = difference of differences; report simple effects when present.
#' 5. Use $\omega^2$ and Tukey (or Holm) for [effect size](../../../glossary.md#effect-size) and multiplicity.
#'
#' **Next:** [Module 13](13_generalized_linear_models.nb.html).
