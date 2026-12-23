#' ---
#' title: "Module 12 - ANOVA, factorial designs, and contrasts"
#' output: html_notebook
#' ---
#'

#' # Module 12: ANOVA, factorial designs, and contrasts
#'
#' **Curriculum link:** Topic 12, equations (12.1)-(12.8)
#' ([Topic 12](../../../docs/topics/topic-12-anova-factorial-designs-and-contrasts.md))
#' **Assumes:** `07`, `11`.
#' **Reading order:** step 21 of 74, about 120 minutes.
#'
#' **Next:** [Module 13 Generalised linear models](13_generalized_linear_models.nb.html).
#'

#' ## Where we are
#'
#' Module 11 fitted a [linear model](../../../docs/terms/linear-regression.md) with a continuous predictor (age) and a
#' yes/no one (sex). Most experiments in biology compare *several* groups:
#' four doses, three [genotypes](../../../docs/terms/genotype.md), five cell lines. A predictor with several
#' categories is a **factor**, and the classic analysis of a factor is
#' [ANOVA](../../../docs/terms/anova.md), the analysis of [variance](../../../docs/terms/variance.md). It is not a
#' new method: it is Module 11's `linear_model` with one 0/1 column per group.
#'
#' The overall ANOVA test only asks "are all the means equal?", which is
#' rarely the question. So this module moves quickly to the questions
#' biologists do ask: *does the high dose beat control? is there a trend
#' with dose? does the drug work differently in the knockout?* These are
#' [contrasts](../../../docs/terms/contrast.md) and [interactions](../../../docs/terms/interaction.md).
#' We finish with an **estimation plot**, the modern way to show group
#' comparisons: the data, and every difference with its uncertainty.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a factor as 0/1 columns; the sum-of-squares split and the F test, eqs. (12.1)-(12.2) | a function that builds the [design matrix](../../../docs/terms/design-matrix.md) for a factor |
#' | contrasts: one precise question about the group means, eq. (12.3) | a contrast function for any linear model |
#' | coding schemes: treatment, sum-to-zero, cell means | |
#' | factorial designs and interaction, eqs. (12.4)-(12.5b) | an interaction plot |
#' | [effect size](../../../docs/terms/effect-size.md) $\omega^2$ and Tukey's all-pairs intervals, eqs. (12.6)-(12.7) | `stats::qtukey`; an estimation plot |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")
estimation <- course$library("estimation")
describe <- course$library("describe")

course$setup("12_anova_and_contrasts")
set.seed(112)

#' ## 1. Several groups as a linear model
#'
#' Four doses of a drug, 8 mice each, and a measured response. To put a
#' factor into a linear model, give it 0/1 columns: one says "this mouse got
#' the low dose", the next "this mouse got the mid dose", and so on. With an
#' intercept, one level is left out as the **reference** (here control): the
#' intercept is then the control mean and every other coefficient is a
#' difference from control. This is **treatment coding**. Two other codings
#' answer other questions and are built by the same function; section 3
#' compares them.

#+ group_design_function
# Saved in the course library as biostat/models.R
# Design matrix for one factor (a predictor with categories).
#   groups  the group of each observation
#   levels  the order of the groups; the first is the reference
#   coding  "treatment": an intercept and a 0/1 column for every level but
#           the first; coefficients are differences from the reference.
#           "sum": an intercept (the unweighted grand mean) and +1/0/-1
#           columns; coefficients are each level's deviation from it.
#           "means": one 0/1 column per level and no intercept;
#           coefficients are the group means.
# Returns the matrix, with a name for each column.
group_design <- function(groups, levels = unique(groups), coding = "treatment") {
  indicator <- sapply(levels, function(level) as.numeric(groups == level))
  k <- length(levels)
  if (coding == "means") {
    colnames(indicator) <- paste("mean", levels)
    return(indicator)
  }
  if (coding == "treatment") {
    X <- cbind(1, indicator[, -1, drop = FALSE])
    colnames(X) <- c("intercept", paste(levels[-1], "-", levels[1]))
    return(X)
  }
  if (coding == "sum") {
    X <- cbind(1, indicator[, -k, drop = FALSE] - indicator[, k])
    colnames(X) <- c("grand mean", paste(levels[-k], "effect"))
    return(X)
  }
  stop("unknown coding ", coding)
}

#' `sapply(levels, function(level) ...)` makes one 0/1 column per level.
#' `indicator[, -k] - indicator[, k]` subtracts the last column from all the
#' others.

#+ first_fit
doses <- c("control", "low", "mid", "high")
true_means <- c(10, 10.4, 11.3, 12)
dose <- rep(doses, each = 8)
response <- stats::rnorm(32, rep(true_means, each = 8), 1)

X <- group_design(dose, doses)
model <- models$linear_model(X, response)
cat("first rows of X (one per mouse):\n")
print(X[c(1, 9, 17, 25), ])
course$show_table(model$table(), digits = 3)

#' **What you see.** A control mouse has 0 in every dose column; a low-dose
#' mouse has a 1 under "low - control", and so on. The intercept is the
#' control mean and each coefficient the gap between a dose and control,
#' with its own t test.
#'

#' ## 2. Splitting the variation: the F test
#'
#' Is there any difference among the four means at all? ANOVA answers by
#' splitting the variation. Every response's distance from the grand mean is
#' its group's distance from the grand mean plus its own distance from its
#' group mean, and the squared distances add up the same way (eqs.
#' (12.1)-(12.2)):
#'
#' $$\underbrace{\sum_{j}\sum_{i}(y_{ij}-\bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{total}}} = \underbrace{\sum_j n_j(\bar{y}_j - \bar{y}_{\cdot\cdot})^2}_{\mathrm{SS}_{\text{between}}} + \underbrace{\sum_j\sum_i (y_{ij}-\bar{y}_j)^2}_{\mathrm{SS}_{\text{within}}}, \qquad F = \frac{\mathrm{SS}_{\text{between}}/(k-1)}{\mathrm{SS}_{\text{within}}/(N-k)}$$
#'
#' where $y_{ij}$ is mouse $i$ in group $j$, $\bar y_j$ the mean of group $j$
#' with $n_j$ mice, $\bar y_{\cdot\cdot}$ the grand mean, $k$ the number of
#' groups and $N$ the number of mice. Each sum of squares divided by its
#' [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) is a **mean square**; $F$ compares the spread of the
#' group means with the noise inside groups. If all true means are equal it
#' follows the $F_{k-1,\,N-k}$ distribution. The effect size $\omega^2$
#' (eq. (12.6)) is the share of the total variance due to the groups:
#'
#' $$\omega^2 = \frac{\mathrm{SS}_{\text{between}} - (k-1)\mathrm{MS}_{\text{within}}} {\mathrm{SS}_{\text{total}} + \mathrm{MS}_{\text{within}}}$$
#'
#' where $\mathrm{MS}_{\text{within}} = \mathrm{SS}_{\text{within}}/(N-k)$.
#' The simpler
#' $\eta^2 = \mathrm{SS}_{\text{between}}/\mathrm{SS}_{\text{total}}$ is
#' [biased](../../../docs/terms/bias.md) upward, because group means differ a little even when the true means
#' do not; $\omega^2$ subtracts most of that chance part (Lakens 2013).

#+ anova_function
# Saved in the course library as biostat/models.R
# One-way ANOVA (eqs. (12.1)-(12.2), (12.6)): the sums of squares between and
# within groups, F, its p-value, eta^2 and omega^2. Returns a list.
one_way_anova <- function(values, groups) {
  group_mean <- stats::ave(values, groups)
  grand_mean <- mean(values)
  k <- length(unique(groups))
  n <- length(values)
  ss_between <- sum((group_mean - grand_mean)^2)
  ss_within <- sum((values - group_mean)^2)
  ss_total <- sum((values - grand_mean)^2)
  ms_within <- ss_within / (n - k)
  f <- (ss_between / (k - 1)) / ms_within
  list(ss_between = ss_between, ss_within = ss_within, ss_total = ss_total, df_between = k - 1,
       df_within = n - k, F = f, p = stats::pf(f, k - 1, n - k, lower.tail = FALSE),
       eta_squared = ss_between / ss_total,
       omega_squared = (ss_between - (k - 1) * ms_within) / (ss_total + ms_within))
}

#+ fig_anova
anova <- one_way_anova(response, dose)
cat(sprintf("SS between %.2f + SS within %.2f = %.2f;  SS total %.2f\n", anova$ss_between, anova$ss_within,
            anova$ss_between + anova$ss_within, anova$ss_total))
cat(sprintf("F = %.2f on %d and %d df, p = %.4f;  eta^2 = %.2f, omega^2 = %.2f\n", anova$F, anova$df_between,
            anova$df_within, anova$p, anova$eta_squared, anova$omega_squared))
intercept_only <- models$linear_model(base::matrix(1, nrow = 32), response, names = "intercept")
cat(sprintf("the same F as a nested model test (Module 11): %.2f\n", models$nested_f_test(intercept_only, model)[["F"]]))
print(stats::anova(stats::lm(response ~ factor(dose))))

course$show_plot("anova", function() {
  graphics::plot(NULL, xlim = c(0.5, 4.5), ylim = range(response), xaxt = "n", xlab = "", ylab = "response",
                 main = "Between: red bars around the dashed line. Within: dots around the red bars")
  for (j in 1:4) {
    values <- response[dose == doses[j]]
    graphics::points(j + stats::runif(8, -0.1, 0.1), values, pch = 19, col = plots$PALETTE[["blue"]])
    graphics::segments(j - 0.3, mean(values), j + 0.3, mean(values), col = plots$PALETTE[["red"]], lwd = 3)
  }
  graphics::abline(h = mean(response), lty = 2)
  graphics::axis(1, at = 1:4, labels = doses)
})

#' **What you see.** Between plus within equals total exactly. $F$ is well
#' above 1 with a small [p-value](../../../docs/terms/p-value.md): the four means are not all equal. The same
#' $F$ comes out of Module 11's nested model test (the intercept-only model
#' against the model with dose), and `stats::anova` agrees. Dose accounts for
#' a sizeable share of the variation ($\omega^2$ a little below $\eta^2$).
#'

#' ### Example 1: F equals t squared
#'
#' **Goal.** With only the control and high groups, check that the
#' ANOVA $F$ from `one_way_anova` equals the square of the pooled t
#' statistic.

#+ example_1
keep <- dose == "control" | dose == "high"
t_value <- stats::t.test(response[dose == "high"], response[dose == "control"], var.equal = TRUE)$statistic
cat(sprintf("t^2 = %.4f;  F = %.4f\n", t_value^2, one_way_anova(response[keep], dose[keep])$F))

#' **What you see.** $t^2$ and $F$ equal to every printed decimal.
#'
#' **Why.** With two groups the ANOVA and the pooled [t-test](../../../docs/terms/t-test.md) are the
#' same linear model (eq. (7.5)), so $F = t^2$ exactly (Appendix B, eq.
#' (B.6)).
#'

#' ## 3. One precise question: contrasts
#'
#' A significant $F$ says *some* means differ, not which or how (Schad et al.
#' 2020). A **contrast** asks one question as a weighted sum of the group
#' means, with weights that add up to 0 (eq. (12.3)):
#'
#' $$L = \sum_{j=1}^{k} c_j \mu_j, \quad \sum_j c_j = 0; \qquad \hat{L} = \sum_j c_j \bar{y}_j, \quad \widehat{\operatorname{Var}}(\hat L) = \hat\sigma^2\sum_j \frac{c_j^2}{n_j}$$
#'
#' where $c_j$ is the weight of group $j$ and $\hat\sigma^2 =
#' \mathrm{MS}_{\text{within}}$. "High against control" is $(-1, 0, 0, 1)$;
#' "any dose against control" is $(-1, \tfrac13, \tfrac13, \tfrac13)$; a
#' steady trend over four equally spaced doses is $(-3, -1, 1, 3)$. Then
#' $t = \hat L / \mathrm{SE}(\hat L)$ on $N - k$ degrees of freedom.
#'
#' With the **cell-means** coding the coefficients *are* the group means, so
#' a contrast is simply weights times coefficients, and its variance comes
#' from the model's $(\mathbf X^\top\mathbf X)^{-1}$ (Module 11). The library
#' function works for any linear model, not only this one.

#+ contrast_function
# Saved in the course library as biostat/models.R
# A contrast of the coefficients of a linear_model (eq. (12.3)):
# L = sum of weights x coefficients, with SE = sigma sqrt(c'(X'X)^-1 c), its t
# test and confidence interval. Returns a list.
model_contrast <- function(model, weights, level = 0.95) {
  estimate <- sum(weights * model$coef)
  se <- model$sigma * sqrt(as.numeric(t(weights) %*% model$xtx_inverse %*% weights))
  t_value <- estimate / se
  cutoff <- stats::qt(1 - (1 - level) / 2, model$df_residual)
  list(estimate = estimate, SE = se, t = t_value,
       p = 2 * stats::pt(abs(t_value), model$df_residual, lower.tail = FALSE),
       interval = estimation$new_interval(estimate, estimate - cutoff * se, estimate + cutoff * se, level))
}

#+ fig_contrasts
means_model <- models$linear_model(group_design(dose, doses, coding = "means"), response)
questions <- list("high vs control" = c(-1, 0, 0, 1),
                  "any dose vs control" = c(-1, 1 / 3, 1 / 3, 1 / 3),
                  "linear trend" = c(-3, -1, 1, 3))
contrast_table <- do.call(rbind, lapply(names(questions), function(question) {
  result <- model_contrast(means_model, questions[[question]])
  data.frame(question = question, weights = paste(round(questions[[question]], 2), collapse = " "),
             estimate = result$estimate, SE = result$SE, t = result$t, p = result$p)
}))
course$show_table(contrast_table, digits = 3)

course$show_plot("contrasts", function() {
  graphics::layout(base::matrix(1:2, nrow = 2), heights = c(2, 1.4))
  graphics::par(mar = c(1, 4.2, 2.6, 1))
  graphics::plot(1:4, means_model$coef, pch = 19, col = plots$PALETTE[["blue"]], xaxt = "n", xlab = "",
                 ylim = range(c(means_model$coef - means_model$se, means_model$coef + means_model$se)),
                 ylab = "group mean +/- SE", main = "Each contrast is a set of weights on the group means")
  graphics::arrows(1:4, means_model$coef - means_model$se, 1:4, means_model$coef + means_model$se,
                   angle = 90, code = 3, length = 0.05, col = plots$PALETTE[["blue"]])
  graphics::par(mar = c(4.2, 4.2, 0.5, 1))
  scaled <- sapply(questions, function(w) w / max(abs(w)))
  graphics::barplot(t(scaled), beside = TRUE, names.arg = doses, ylab = "weight (scaled)",
                    col = c(plots$PALETTE[["red"]], plots$PALETTE[["orange"]], plots$PALETTE[["purple"]]))
  graphics::abline(h = 0)
  graphics::legend("topleft", bty = "n", cex = 0.7, ncol = 3, fill = c(plots$PALETTE[["red"]], plots$PALETTE[["orange"]],
                   plots$PALETTE[["purple"]]), legend = names(questions))
}, width = 6.5, height = 5)

#' **What you see.** Each row answers one question with its own estimate,
#' [standard error](../../../docs/terms/standard-error.md) and p-value. The weights below show exactly what is being
#' compared: one group against another, one against the average of three, or
#' a steady rise. With ordered doses the trend contrast uses every group and
#' is usually the most powerful single question.
#'
#' **Coding schemes change the coefficients, not the fit.** The three
#' codings of `group_design` describe the same four group means in different
#' words:

#+ codings
fits <- lapply(c(treatment = "treatment", sum = "sum", means = "means"), function(coding)
  models$linear_model(group_design(dose, doses, coding = coding), response))
for (coding in names(fits)) {
  cat(sprintf("%9s coding: %s\n", coding,
              paste(sprintf("%s = %.2f", fits[[coding]]$names, fits[[coding]]$coef), collapse = ", ")))
}
cat("identical fitted values:", isTRUE(all.equal(fits$treatment$fitted, fits$sum$fitted)) &&
      isTRUE(all.equal(fits$sum$fitted, fits$means$fitted)), "\n")

#' **What you see.** Treatment coding reports differences from control, sum
#' coding reports deviations from the average of the four group means, and
#' cell-means coding reports the means themselves; all three predict exactly
#' the same thing for every mouse. Always say which coding produced a
#' reported coefficient.
#'

#' ### Example 2: A contrast of your own
#'
#' **Goal.** Test "mid and high together against control and low
#' together" with weights $(-\tfrac12, -\tfrac12, \tfrac12, \tfrac12)$ on the
#' cell-means model.

#+ example_2
result <- model_contrast(means_model, c(-0.5, -0.5, 0.5, 0.5))
cat(sprintf("L = %.3f, SE = %.3f, p = %.4f, %s\n", result$estimate, result$SE, result$p,
            estimation$interval_text(result$interval)))

#' **What you see.** A positive estimate between 1 and 2 with a
#' small p-value.
#'
#' **Why.** The weights add up to 0, so the contrast compares groups
#' rather than measuring a level, and they define exactly one question. Its
#' SE is $\hat\sigma\sqrt{\sum c_j^2/n_j} = \hat\sigma\sqrt{4 \times 0.25/8}$.
#'

#' ### Example 3: Which coding answers which question?
#'
#' **Goal.** From the sum-coded fit (`fits$sum`), recover the high
#' dose's deviation from the grand mean. Sum coding leaves out the last
#' level, whose deviation is minus the sum of the others.

#+ example_3
high_effect <- -sum(fits$sum$coef[-1])
cat(sprintf("from the sum coding: %.3f; from the means: %.3f\n", high_effect,
            means_model$coef[4] - mean(means_model$coef)))

#' **What you see.** The same number as the high group's mean minus
#' the average of the four group means.
#'
#' **Why.** Sum coding forces the four deviations to add up to 0, so
#' the one it does not report is fixed by the other three. Under sum coding a
#' "main effect" is a deviation from the average of the groups, not a
#' difference from control.
#'

#' ## 4. Two factors: factorial designs and interaction
#'
#' A knockout study crosses two factors: genotype (wild type, knockout) and
#' treatment (placebo, drug), 8 mice in each of the four combinations. The
#' model gives each factor an effect and adds an **interaction** term for
#' combinations that do not simply add up (eqs. (12.4)-(12.5)):
#'
#' $$\mathbb{E}[y_{ijk}] = \mu + \alpha_i + \beta_j + (\alpha\beta)_{ij}, \qquad (\alpha\beta)_{ij} \ \text{captures} \ \big(\mu_{11} - \mu_{12}\big) - \big(\mu_{21} - \mu_{22}\big)$$
#'
#' where $y_{ijk}$ is mouse $k$ with genotype $i$ and treatment $j$, $\mu$
#' the overall level, $\alpha_i$ the genotype effect, $\beta_j$ the drug
#' effect, and $\mu_{ij}$ the mean of each combination. The interaction is a
#' **difference of differences**: the drug effect in one genotype minus the
#' drug effect in the other. In the design matrix it is simply the product
#' of the knockout column and the drug column.
#'
#' Crossing the factors is also efficient (Collins et al. 2009): every mouse
#' informs both main effects, so each is estimated from all $N$ animals (eq.
#' (12.5a)), where testing one factor at a time would need twice as many for
#' the same precision:
#'
#' $$\operatorname{Var}\big(\hat\alpha_{\text{factorial}}\big) = \sigma^2\Big(\frac{1}{N/2} + \frac{1}{N/2}\Big) = \frac{4\sigma^2}{N}$$

#+ fig_interaction
genotype <- rep(c("WT", "KO"), each = 16)
treatment <- rep(rep(c("placebo", "drug"), each = 8), 2)
knockout <- as.numeric(genotype == "KO")
drug <- as.numeric(treatment == "drug")
outcome <- 10 + 2 * drug * (1 - knockout) + stats::rnorm(32)       # the drug works only in wild type

factorial <- models$linear_model(cbind(intercept = 1, KO = knockout, drug = drug, "KO x drug" = knockout * drug), outcome)
course$show_table(factorial$table(), digits = 3)

cell_means <- tapply(outcome, list(genotype, treatment), mean)[c("WT", "KO"), c("placebo", "drug")]
difference_of_differences <- (cell_means["KO", "drug"] - cell_means["KO", "placebo"]) -
  (cell_means["WT", "drug"] - cell_means["WT", "placebo"])
cat(sprintf("difference of differences from the cell means: %.3f\n", difference_of_differences))

course$show_plot("interaction", function() {
  graphics::plot(c(1, 2), cell_means["WT", ], type = "b", pch = 19, lwd = 2, col = plots$PALETTE[["blue"]],
                 xlim = c(0.8, 2.2), ylim = range(cell_means) + c(-0.3, 0.3), xaxt = "n", xlab = "",
                 ylab = "mean response", main = "Lines that are not parallel: an interaction")
  graphics::lines(c(1, 2), cell_means["KO", ], type = "b", pch = 19, lwd = 2, col = plots$PALETTE[["red"]])
  graphics::axis(1, at = 1:2, labels = c("placebo", "drug"))
  graphics::legend("topleft", bty = "n", lwd = 2, col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]]),
                   legend = c("WT", "KO"))
}, width = 6, height = 3.6)

#' `tapply(outcome, list(genotype, treatment), mean)` gives the mean of every
#' combination as a small table.
#'
#' **What you see.** The interaction coefficient equals the difference of
#' differences computed from the four cell means: the drug effect in
#' knockouts minus the drug effect in wild type, close to the $-2$ we built
#' in. In the **interaction plot** the wild-type line rises and the knockout
#' line stays nearly flat. When there is an interaction, an overall "drug
#' effect" averages two different stories and describes neither genotype;
#' report the drug effect within each genotype instead.
#'
#' **The order of terms matters when the design is unbalanced.** A
#' sequential sum of squares asks how much a term adds *after* the ones
#' before it (eq. (12.5b)):
#'
#' $$\mathrm{SS}(B \mid A) = \mathrm{RSS}(y \sim A) - \mathrm{RSS}(y \sim A + B)$$
#'
#' where $\mathrm{RSS}(y \sim A)$ is the [residual](../../../docs/terms/residual.md) sum of squares of the
#' model with factor A alone. In a balanced design, such as the one above,
#' it does not matter whether genotype or drug comes first. When the factors
#' are correlated (here most knockouts happened to get the drug), it does:

#+ sequential_ss
residual_ss <- function(columns) {
  models$linear_model(cbind(1, columns), y_unbalanced)$rss
}

knockout_u <- rep(c(0, 1), each = 20)
drug_u <- c(stats::runif(20) < 0.2, stats::runif(20) < 0.8) + 0    # knockouts mostly treated
y_unbalanced <- 10 + 1.5 * knockout_u + 1.0 * drug_u + stats::rnorm(40)
rss_none <- sum((y_unbalanced - mean(y_unbalanced))^2)
cat(sprintf("drug entered first:       SS(drug) = %.2f\n", rss_none - residual_ss(drug_u)))
cat(sprintf("drug after genotype:      SS(drug | genotype) = %.2f\n",
            residual_ss(knockout_u) - residual_ss(cbind(knockout_u, drug_u))))

#' **What you see.** Entered first, drug gets credit for part of the genotype
#' effect, because the two are tangled; after genotype it keeps only its own
#' part. Report the order used, or use tests that adjust every term for all
#' the others ("type II" or "type III" sums of squares).
#'
#' ### Example 4: A genetic interaction is an interaction on a chosen scale
#'
#' **Goal.** [Genetic interaction screens](../../../docs/terms/genetic-interaction-score.md) (for example the DNA-damage maps of
#' Guenole et al. 2013) measure the growth $W$ of single and double mutants
#' relative to wild type. Mutant $a$ grows at $W_a = 0.8$, mutant $b$ at
#' $W_b = 0.7$, the double mutant at $W_{ab} = 0.35$. Is that more than the two
#' defects combined?
#'
#' The answer depends on what "combined" means. Screens use the
#' **multiplicative** [expectation](../../../docs/terms/expected-value.md), so the interaction score is
#'
#' $$\varepsilon_{ab} = W_{ab} - W_a W_b$$
#'
#' where $\varepsilon_{ab} < 0$ (a sicker double mutant than expected) is a
#' negative or aggravating interaction. On the log scale the multiplicative
#' model is additive, $\log W_{ab} = \log W_a + \log W_b$ under no
#' interaction, so $\log W_{ab} - \log W_a - \log W_b$ is the interaction
#' coefficient of a linear model of $\log W$ (eq. (12.4)). A differential
#' screen repeats the measurement with a drug and compares the two scores
#' with $z = (\varepsilon_{\text{drug}} - \varepsilon_{\text{untreated}}) / \sqrt{\text{SE}_{\text{drug}}^2 + \text{SE}_{\text{untreated}}^2}$
#' (eq. (12.8)).

#+ example_4
W_a <- 0.8; W_b <- 0.7; W_ab <- 0.35
cat(sprintf("multiplicative expectation %.2f, epsilon = %.2f\n", W_a * W_b, W_ab - W_a * W_b))
cat(sprintf("additive expectation %.2f, difference = %.2f\n", W_a + W_b - 1, W_ab - (W_a + W_b - 1)))
cat(sprintf("log-scale interaction coefficient = %.2f\n", log(W_ab) - log(W_a) - log(W_b)))
eps_untreated <- -0.02; se_untreated <- 0.03; eps_drug <- -0.21; se_drug <- 0.04
z <- (eps_drug - eps_untreated) / sqrt(se_drug^2 + se_untreated^2)
cat(sprintf("differential interaction %.2f, z = %.1f, p = %.5f\n", eps_drug - eps_untreated, z,
            2 * stats::pnorm(abs(z), lower.tail = FALSE)))

#' **What you see.** The double mutant grows at 0.35 where 0.56 was
#' expected, $\varepsilon = -0.21$: an aggravating interaction. Under an
#' additive expectation ($W_a + W_b - 1 = 0.5$) the same data give $-0.15$,
#' and on the log scale the coefficient is $-0.47$. The differential score,
#' $-0.19$ with $z \approx -3.8$, says the interaction appears under the drug.
#'
#' **Why.** "Interaction" means "not what the reference model predicts", so
#' its size, and even its sign, depend on the scale of the reference model.
#' Say which scale the score is on before comparing scores across screens. The
#' choice matters in real data: Mani et al. (2008) compared four definitions
#' in yeast and found that they can lead to different conclusions.
#'

#' ## 5. All pairs at once: Tukey's intervals and an estimation plot
#'
#' Sometimes every pair of groups is of interest: six pairs among four
#' doses. Six separate 95% intervals would together miss more often than 5%
#' of the time (Module 08). Tukey's method widens each interval just enough
#' that all of them hold together with 95% confidence (eq. (12.7)):
#'
#' $$\bar{y}_i - \bar{y}_j \pm \frac{q_{1-\alpha;\,k,\,N-k}}{\sqrt{2}}\, \hat\sigma\sqrt{\frac{1}{n_i}+\frac{1}{n_j}}$$
#'
#' where $q_{1-\alpha;\,k,\,N-k}$ is the [quantile](../../../docs/terms/quantile.md) of the **studentized
#' range**, the distribution of the largest minus the smallest of $k$ group
#' means in units of their standard error; `stats::qtukey` gives it.

#+ tukey_function
# Saved in the course library as biostat/models.R
# Tukey's simultaneous intervals for every pairwise difference of group means
# (eq. (12.7)). Returns a named list of intervals.
tukey_intervals <- function(values, groups, level = 0.95) {
  levels <- unique(groups)
  k <- length(levels)
  n <- length(values)
  means <- sapply(levels, function(g) mean(values[groups == g]))
  counts <- sapply(levels, function(g) sum(groups == g))
  sigma <- sqrt(sum((values - stats::ave(values, groups))^2) / (n - k))
  q <- stats::qtukey(level, k, n - k)
  result <- list()
  for (i in 1:(k - 1)) {
    for (j in (i + 1):k) {
      difference <- means[[j]] - means[[i]]
      half <- q / sqrt(2) * sigma * sqrt(1 / counts[[i]] + 1 / counts[[j]])
      result[[paste(levels[j], "-", levels[i])]] <-
        estimation$new_interval(difference, difference - half, difference + half, level)
    }
  }
  result
}

#+ fig_tukey
pairs <- tukey_intervals(response, dose)
reference <- stats::TukeyHSD(stats::aov(response ~ factor(dose, levels = doses)))[[1]]
cat("TukeyHSD half-width:", round(unique(round((reference[, "upr"] - reference[, "lwr"]) / 2, 4)), 3), "\n")
cat("our half-width:     ", round(unique(round(sapply(pairs, function(iv) iv$width() / 2), 4)), 3), "\n")

course$show_plot("tukey", function() {
  graphics::par(mar = c(4.2, 8, 2.6, 1))
  plots$interval_plot(pairs, labels = names(pairs), reference = 0,
                      main = "All six differences, holding together with 95% confidence",
                      xlab = "difference in means")
}, width = 6.5, height = 3.6)

#' **What you see.** Our intervals have the same half-width as `TukeyHSD`
#' (all groups have 8 mice, so all six intervals are equally wide).
#' Intervals that cross 0 are pairs the data cannot tell apart. Each is wider
#' than a single t interval would be: the price of looking at all pairs at
#' once.
#'
#' A table of p-values hides the sizes of the differences. An **estimation
#' plot** (Ho et al. 2019) shows the data and the differences together: every
#' mouse on top, and below, each group's difference from control with its 95%
#' interval and the [bootstrap](../../../docs/terms/bootstrap.md) distribution it comes from (Module 05), drawn as
#' a half violin with the library's kernel density (Module 03).

#+ group_colours_alias
GROUP_COLOURS <- plots$GROUP_COLOURS    # the library's group colours, so the function below can use them by name

#+ estimation_plot_function
# Saved in the course library as biostat/plots.R
# A Cumming estimation plot, drawn as two panels (call it on its own figure).
# Top: every value, jittered, with each group's mean +/- SD. Bottom: each
# group's difference in means from the reference group, with its bootstrap
# distribution (a half violin) and 95% percentile interval.
#   groups     a named list of value vectors, in the order to draw
#   reference  the name of the group the others are compared with
estimation_plot <- function(groups, reference, n_resamples = 4000, cols = GROUP_COLOURS,
                            ylab = "value", main = "") {
  k <- length(groups)
  base <- groups[[reference]]
  graphics::layout(base::matrix(1:2, nrow = 2), heights = c(3, 2))
  graphics::par(mar = c(1, 4.5, 2.6, 1))
  graphics::plot(NULL, xlim = c(0.5, k + 0.5), ylim = range(unlist(groups)), xaxt = "n", xlab = "",
                 ylab = ylab, main = main)
  for (j in seq_len(k)) {
    values <- groups[[j]]
    graphics::points(j + stats::runif(length(values), -0.12, 0.12), values, pch = 19,
                     col = grDevices::adjustcolor(cols[(j - 1) %% length(cols) + 1], 0.8))
    graphics::arrows(j + 0.28, mean(values) - stats::sd(values), j + 0.28, mean(values) + stats::sd(values),
                     angle = 90, code = 3, length = 0.04, lwd = 2)
    graphics::points(j + 0.28, mean(values), pch = 19, cex = 1.3)
  }
  differences <- lapply(names(groups), function(name) {
    if (name == reference) return(NULL)
    values <- groups[[name]]
    replicate(n_resamples, mean(sample(values, replace = TRUE)) - mean(sample(base, replace = TRUE)))
  })
  span <- range(c(0, unlist(differences)))
  graphics::par(mar = c(4.2, 4.5, 0.5, 1))
  graphics::plot(NULL, xlim = c(0.5, k + 0.5), ylim = span, xaxt = "n", xlab = "",
                 ylab = paste("difference from", reference))
  graphics::abline(h = 0, lty = 2, col = "#636363")
  for (j in seq_len(k)) {
    boot <- differences[[j]]
    if (is.null(boot)) next
    grid <- seq(min(boot), max(boot), length.out = 200)
    density <- describe$kernel_density(boot, grid)
    graphics::polygon(c(j, j + 0.35 * density / max(density), j), c(grid[1], grid, grid[200]), border = NA,
                      col = grDevices::adjustcolor(cols[(j - 1) %% length(cols) + 1], 0.5))
    ends <- stats::quantile(boot, c(0.025, 0.975))
    graphics::segments(j, ends[1], j, ends[2], lwd = 3)
    graphics::points(j, mean(groups[[j]]) - mean(base), pch = 19, cex = 1.3)
  }
  graphics::axis(1, at = seq_len(k), labels = names(groups))
}

#' `graphics::polygon` fills the outline of the half violin: up the vertical
#' line at the group's position and back down along the scaled density. The
#' library's `GROUP_COLOURS` (Module 03) colour the groups, and
#' `describe$kernel_density` is the KDE of Module 03.

#+ fig_estimation_plot
course$show_plot("estimation_plot", function() {
  estimation_plot(split(response, factor(dose, levels = doses)), "control", ylab = "response",
                  main = "Every mouse, and every dose's difference from control")
}, width = 6.5, height = 6)

#' `split(response, factor(dose, levels = doses))` makes a list of the
#' responses of each dose, in dose order.
#'
#' **What you see.** The top panel shows that the groups overlap a lot even
#' where the means differ. The bottom panel answers the scientific question
#' directly: each dose's difference from control with its interval and the
#' whole bootstrap distribution behind it. A dose whose interval stays above
#' 0 is clearly higher than control; one whose interval covers 0 might not
#' differ at all.
#'

#' ## 6. "Significant in men, not in women" is not a difference
#'
#' A common sentence in papers: "the drug lowered the marker in men
#' ($p = 0.01$) but not in women ($p = 0.2$), so the effect is sex-specific".
#' That conclusion does not follow: the difference between "significant" and
#' "not significant" is not itself significant (Gelman and Stern 2006). The
#' error is common: of 157 neuroscience articles that made such a comparison,
#' 79 did it the wrong way (Nieuwenhuis et al. 2011). To ask whether the
#' effects differ, test the difference directly (eq. (12.8)):
#'
#' $$z = \frac{\hat\beta_{\text{men}} - \hat\beta_{\text{women}}}{\sqrt{\text{SE}_{\text{men}}^2 + \text{SE}_{\text{women}}^2}}$$
#'
#' where $\hat\beta$ is the drug effect estimated within each sex and SE its
#' standard error (from independent groups). In one model this is the
#' drug-by-sex **interaction** of Section 4.
#'
#' How often does the misleading sentence appear when the drug works equally
#' well in both sexes? We simulate 2,000 studies, 30 people per arm and sex,
#' with the same true effect (half an SD) for everyone.

#+ significant_in_one
effect_by_sex <- function(n_per_arm, effect) {     # within-sex effects and the test of eq. (12.8)
  by_sex <- lapply(c("men", "women"), function(sex) {
    control <- stats::rnorm(n_per_arm)
    treated <- stats::rnorm(n_per_arm, -effect)
    estimate <- mean(treated) - mean(control)
    se <- sqrt(stats::var(treated) / n_per_arm + stats::var(control) / n_per_arm)
    c(estimate = estimate, se = se, p = 2 * stats::pt(abs(estimate / se), 2 * n_per_arm - 2, lower.tail = FALSE))
  })
  z <- (by_sex[[1]][["estimate"]] - by_sex[[2]][["estimate"]]) / sqrt(by_sex[[1]][["se"]]^2 + by_sex[[2]][["se"]]^2)
  c(p_men = by_sex[[1]][["p"]], p_women = by_sex[[2]][["p"]], p_difference = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
}
studies <- t(replicate(2000, effect_by_sex(30, 0.5)))
cat(sprintf("same true effect in both sexes: significant in exactly one sex in %.0f%% of studies; the direct test of the difference is significant in %.1f%%\n",
            100 * mean((studies[, "p_men"] < 0.05) != (studies[, "p_women"] < 0.05)), 100 * mean(studies[, "p_difference"] < 0.05)))

#' **What you see.** With the same effect in both sexes, about half of all
#' studies find it "significant" in one sex and not the other, purely because
#' each subgroup has modest [power](../../../docs/terms/power.md). The direct test of the difference rejects
#' at about the promised 5%. Always test the interaction (or the difference
#' in effects) before claiming that an effect differs between groups.
#'

#' ## What to take away
#'
#' 1. ANOVA is a linear model with one 0/1 column per group; total SS =
#'    between + within, and $F$ compares their mean squares.
#' 2. A significant $F$ says little; contrasts ask the real questions, each
#'    with an estimate and an interval.
#' 3. Codings change the coefficients' meaning, not the fit: say which you used.
#' 4. An interaction is a difference of differences; with one, report effects
#'    within each level. In unbalanced designs the order of terms matters.
#' 5. For all pairs use Tukey's intervals, and show comparisons with an
#'    estimation plot rather than a table of p-values.
#' 6. "Significant in one group, not in the other" is not evidence of a
#'    difference; test the difference (the interaction) directly.
#'
#' ## Sources
#'
#' - Collins LM, Dziak JJ, Li R (2009). Design of experiments with multiple independent variables: a resource management perspective on complete and reduced factorial designs. *Psychological Methods* 14(3):202-224. [doi](https://doi.org/10.1037/a0015826)
#' - Gelman A, Stern H (2006). The difference between "significant" and "not significant" is not itself statistically significant. *The American Statistician* 60(4):328-331. [doi](https://doi.org/10.1198/000313006X152649)
#' - Guenole A, et al. (2013). Dissection of DNA damage responses using multiconditional genetic interaction maps. *Molecular Cell* 49(2):346-358. [doi](https://doi.org/10.1016/j.molcel.2012.11.023)
#' - Ho J, Tumkaya T, Aryal S, Choi H, Claridge-Chang A (2019). Moving beyond P values: data analysis with estimation graphics. *Nature Methods* 16(7):565-566. [doi](https://doi.org/10.1038/s41592-019-0470-3)
#' - Lakens D (2013). Calculating and reporting effect sizes to facilitate cumulative science: a practical primer for t-tests and ANOVAs. *Frontiers in Psychology* 4:863. [doi](https://doi.org/10.3389/fpsyg.2013.00863)
#' - Mani R, St Onge RP, Hartman JL, Giaever G, Roth FP (2008). Defining genetic interaction. *PNAS* 105(9):3461-3466. [doi](https://doi.org/10.1073/pnas.0712255105)
#' - Nieuwenhuis S, Forstmann BU, Wagenmakers EJ (2011). Erroneous analyses of interactions in neuroscience: a problem of significance. *Nature Neuroscience* 14(9):1105-1107. [doi](https://doi.org/10.1038/nn.2886)
#' - Schad DJ, Vasishth S, Hohenstein S, Kliegl R (2020). How to capitalize on a priori contrasts in linear (mixed) models: a tutorial. *Journal of Memory and Language* 110:104038. [doi](https://doi.org/10.1016/j.jml.2019.104038)
#'
#' **Next:** [Module 13 Generalised linear models](13_generalized_linear_models.nb.html).
