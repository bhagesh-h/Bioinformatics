#' ---
#' title: "Module 01 - Statistical thinking: units, estimands, and [pseudoreplication](../../../docs/terms/pseudoreplication.md)"
#' output: html_notebook
#' ---
#'

#' # Module 01: Statistical thinking: units, estimands, and pseudoreplication
#'
#' **Curriculum link:** Topic 1, equations (1.1)-(1.9)
#' ([Topic 1](../../../docs/topics/topic-1-statistical-thinking-for-biological-experiments.md))
#' **Assumes:** `00`, `F1`-`F6`.
#' **Reading order:** step 9 of 74, about 105 minutes.
#'
#' **Next:** [Module 02 Data structures and scales](02_data_structures_and_scales.nb.html).
#'

#' ## Where we are
#'
#' The foundations met the same warning three times: the SuperPlot of F1, the
#' welded coins of F2, the correlated measurements of F4. Measurements that
#' share a mouse, a donor or a flask are not independent, and treating them as
#' if they were makes results look far more certain than they are. This
#' module turns that warning into equations, measures the damage by
#' simulation, and then asks the question that comes before any analysis:
#' what exactly are we trying to estimate, and can this design estimate it at
#' all?
#'
#' Every later module assumes you know what $n$ is. This one shows that
#' getting it wrong turns a 5% false-positive rate into 60% or more. If you
#' take one module seriously, make it this one.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the two-level model $Y_{ij} = \mu + b_i + e_{ij}$ and eq. (1.5) | reusing `simulate$clustered_sample` from F2 |
#' | the floor $\sigma_b^2/n$ that more cells cannot beat, eq. (1.6) | a `design` library file: variance, design effect, effective $n$ |
#' | [ICC](../../../docs/terms/intraclass-correlation.md), [design effect](../../../docs/terms/design-effect.md), effective $n$, eqs. (1.7)-(1.9) | a SuperPlot function for the library |
#' | naive per-cell tests vs [pseudobulk](../../../docs/terms/pseudobulk.md) | a unit-level [t-test](../../../docs/terms/t-test.md) for the library |
#' | the [estimand](../../../docs/terms/estimand.md) and why [randomisation](../../../docs/terms/randomisation.md) identifies it, eqs. (1.1)-(1.3) | potential outcomes in a table |
#' | designs that cannot answer the question (confounded batch) | the rank of a matrix (`qr(x)$rank`) |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
simulate <- course$library("simulate")

course$setup("01_study_design_and_estimands")
set.seed(101)

#' ## 1. The two-level model behind almost every experiment
#'
#' Start with the structure that keeps causing trouble. Donor (mouse,
#' patient) $i$ has its own true level, and each measurement $j$ of it (a
#' cell, a read, a technical replicate) adds noise (eq. (1.4)):
#'
#' $$Y_{ij} = \mu + b_i + e_{ij}, \qquad b_i \sim (0, \sigma_b^2), \quad e_{ij} \sim (0, \sigma_e^2)$$
#'
#' where $\mu$ is the population mean, $b_i$ donor $i$'s deviation
#' (biological variation, SD $\sigma_b$), and $e_{ij}$ the measurement noise
#' (technical variation, SD $\sigma_e$); "$\sim (0, \sigma^2)$" means "random
#' with mean 0 and [variance](../../../docs/terms/variance.md) $\sigma^2$".
#'
#' This is exactly the model `simulate$clustered_sample` from F2 draws from:
#' `sd_between` is $\sigma_b$ and `sd_within` is $\sigma_e$. We put its output
#' in a table with one row per measurement and summarise each donor with
#' `stats::aggregate`.
#'
#' The SuperPlot of F1 is the right picture for these data, and it will be
#' needed again (Topics 14, 21, 22), so here it becomes a library function. It
#' takes the measurements, the unit each belongs to and, optionally, the group
#' of each unit.

#+ superplot_function
# Saved in the course library as biostat/plots.R
UNIT_COLOURS <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e",
                  "#e6ab02", "#a6761d", "#666666", "#1f78b4", "#b15928")

# SuperPlot (Lord et al. 2020): every measurement as a small dot coloured by
# its unit, and each unit's mean as a large outlined dot.
#   values  one number per measurement (e.g. per cell)
#   units   which unit (mouse, donor) each measurement belongs to
#   groups  optional: the group of each measurement; units sit side by side
#           within their group. Without groups each unit gets its own column.
superplot <- function(values, units, groups = NULL, point_cex = 0.4, main = "",
                      ylab = "value", xlab = "") {
  if (is.null(groups)) groups <- units
  group_names <- unique(groups)
  unit_names <- unique(units)
  graphics::plot(NA, xlim = c(0.5, length(group_names) + 0.5), ylim = range(values),
                 xaxt = "n", xlab = xlab, ylab = ylab, main = main)
  graphics::axis(1, at = seq_along(group_names), labels = group_names)
  for (u in seq_along(unit_names)) {
    in_unit <- units == unit_names[u]
    group_of_unit <- groups[in_unit][1]
    units_in_group <- unique(units[groups == group_of_unit])
    position <- match(group_of_unit, group_names)
    if (length(group_names) < length(unit_names)) {
      position <- position + (match(unit_names[u], units_in_group) - (length(units_in_group) + 1) / 2) * 0.12
    }
    colour <- UNIT_COLOURS[(u - 1) %% length(UNIT_COLOURS) + 1]
    jitter <- stats::runif(sum(in_unit), -0.05, 0.05)
    graphics::points(position + jitter, values[in_unit], pch = 19, cex = point_cex,
                     col = grDevices::adjustcolor(colour, 0.35))
    graphics::points(position, mean(values[in_unit]), pch = 21, cex = 2, bg = colour, col = "black")
  }
  invisible(NULL)
}

#+ fig_hierarchy
simulated <- simulate$clustered_sample(5, 200, sd_between = 1, sd_within = 1)
demo <- data.frame(donor = simulated$unit, value = simulated$values)
donor_summary <- stats::aggregate(value ~ donor, data = demo,
                                  FUN = function(v) c(count = length(v), mean = mean(v), sd = stats::sd(v)))
course$show_table(do.call(data.frame, donor_summary))

course$show_plot("hierarchy", function() {
  superplot(demo$value, demo$donor, main = "1,000 cells, but only 5 donors",
            ylab = "cell measurement", xlab = "donor")
})

#' `do.call(data.frame, ...)` turns the three summaries that `aggregate`
#' packed into one column into three ordinary columns.
#'
#' **What you see.** The donor means (large dots) differ far more than the
#' noise of 200 cells would allow. That spread is $\sigma_b$, and no number of
#' cells removes it.
#'

#' ## 2. The pseudoreplication equation and its floor
#'
#' How much does that donor-to-donor spread cost? The variance of the overall
#' mean of all $nm$ values is (eqs. (1.5)-(1.6))
#'
#' $$\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}, \qquad
#' \lim_{m\to\infty}\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n}$$
#'
#' where $\bar Y_{\cdot\cdot}$ is the mean over all donors and measurements,
#' $n$ the number of donors and $m$ the measurements per donor. More
#' measurements shrink only the second term. The naive formula, which treats
#' all $nm$ values as independent, is $(\sigma_b^2 + \sigma_e^2)/(nm)$.
#'
#' The formulas of this module are short, but they are used in Topics 9, 14,
#' 21 and 44, so they go into a new library file, `design.R`: tools for
#' planning a study before collecting data.

#+ design_variance
# Saved in the course library as biostat/design.R
# Eq. (1.5): variance of the mean of n_units x per_unit clustered values.
variance_of_grand_mean <- function(n_units, per_unit, sigma_between, sigma_within) {
  sigma_between^2 / n_units + sigma_within^2 / (n_units * per_unit)
}

# What you get by pretending all n_units x per_unit values are independent.
naive_variance_of_mean <- function(n_units, per_unit, sigma_between, sigma_within) {
  (sigma_between^2 + sigma_within^2) / (n_units * per_unit)
}

#' To check eq. (1.5) we simulate whole experiments: 4,000 per design, each
#' with $n$ donors and $m$ cells, and take the variance of their grand means.
#' The grand mean of one experiment is the mean of its donor effects plus the
#' mean of all its noise, so `simulated_variance` draws both as matrices with
#' one row per experiment.

#+ fig_variance_floor
# Variance of the grand mean over many simulated experiments.
simulated_variance <- function(n_units, per_unit, sigma_between = 1, sigma_within = 1,
                               n_experiments = 4000) {
  donor_effects <- matrix(stats::rnorm(n_experiments * n_units, 0, sigma_between), ncol = n_units)
  noise <- matrix(stats::rnorm(n_experiments * n_units * per_unit, 0, sigma_within),
                  ncol = n_units * per_unit)
  grand_means <- rowMeans(donor_effects) + rowMeans(noise)
  stats::var(grand_means)
}

designs <- data.frame(n = c(3, 3, 3, 3, 30, 30), m = c(1, 10, 100, 1000, 1, 100))
designs$eq_1.5 <- variance_of_grand_mean(designs$n, designs$m, 1, 1)
designs$simulated <- mapply(simulated_variance, designs$n, designs$m)
designs$naive <- naive_variance_of_mean(designs$n, designs$m, 1, 1)
designs$naive_too_small_by <- designs$eq_1.5 / designs$naive
course$show_table(designs, digits = 4)

course$show_plot("variance_floor", function() {
  cells_grid <- 10^seq(0, 4, length.out = 100)
  donor_counts <- c(3, 6, 12)
  colours <- plots$PALETTE[c("red", "orange", "blue")]
  graphics::plot(NA, xlim = c(1, 1e4), ylim = c(1e-5, 1), log = "xy",
                 xlab = "cells per donor m", ylab = "variance of the grand mean",
                 main = "Solid: truth, flattening at sigma_b^2/n (dashed); dotted: naive")
  for (i in 1:3) {
    graphics::lines(cells_grid, variance_of_grand_mean(donor_counts[i], cells_grid, 1, 1),
                    col = colours[i], lwd = 2)
    graphics::lines(cells_grid, naive_variance_of_mean(donor_counts[i], cells_grid, 1, 1),
                    col = colours[i], lty = 3, lwd = 1.5)
    graphics::abline(h = 1 / donor_counts[i], col = colours[i], lty = 2, lwd = 0.8)
  }
  graphics::legend("bottomleft", bty = "n", cex = 0.8, lwd = 2, col = colours,
                   legend = sprintf("n = %d donors, eq. (1.5)", donor_counts))
})

#' `mapply(f, a, b)` calls `f(a[1], b[1])`, `f(a[2], b[2])`, ... and collects
#' the answers: a loop over two vectors in step.
#'
#' **What you see.** The simulation tracks eq. (1.5), not the naive formula.
#' With 3 donors the true variance falls to $1/3$ and stops, however many
#' cells you add; the naive line keeps falling towards 0, which is the lie.
#' Only more donors lower the floor. (The functions accept a vector for
#' `per_unit`, so one call draws a whole curve.)
#'

#' ## 3. ICC, design effect, effective sample size
#'
#' Section 2 compared variances. Three summary numbers make the same point
#' without a simulation (eqs. (1.7)-(1.9)):
#'
#' $$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}, \qquad \mathrm{DE} = 1 + (m - 1)\rho, \qquad n_{\text{eff}} = \frac{nm}{1 + (m-1)\rho}$$
#'
#' where $\rho$ is the intraclass correlation (the share of the variance that
#' lies between donors), DE the design effect, the factor by which clustering
#' inflates the variance over the naive formula ($\sqrt{\mathrm{DE}}$ for the
#' SE), and $n_{\text{eff}}$ the number of independent values the $nm$
#' measurements are worth (Killip et al. 2004 explain all three with a worked
#' study). Three more `design` functions:

#+ design_effect
# Saved in the course library as biostat/design.R
# Eq. (1.7): the share of the variance that lies between units.
intraclass_correlation <- function(sigma_between, sigma_within) {
  sigma_between^2 / (sigma_between^2 + sigma_within^2)
}

# Eq. (1.8): how much clustering inflates the variance of a mean.
design_effect <- function(per_unit, rho) {
  1 + (per_unit - 1) * rho
}

# Eq. (1.9): how many independent values n_units x per_unit measurements are worth.
effective_sample_size <- function(n_units, per_unit, rho) {
  n_units * per_unit / design_effect(per_unit, rho)
}

#+ fig_effective_n
grid <- expand.grid(m = c(100, 500, 2000), rho = c(0.01, 0.05, 0.2))
grid$design_effect <- design_effect(grid$m, grid$rho)
grid$se_too_small_by <- sqrt(grid$design_effect)
grid$n_eff_n3 <- effective_sample_size(3, grid$m, grid$rho)
grid$rows_n_m <- 3 * grid$m
course$show_table(grid[, c("rho", "m", "design_effect", "se_too_small_by", "n_eff_n3", "rows_n_m")],
                  digits = 2)

course$show_plot("effective_n", function() {
  cells_grid <- 10^seq(0, 3.5, length.out = 60)
  rhos <- c(0.01, 0.05, 0.2)
  colours <- plots$PALETTE[c("green", "orange", "red")]
  graphics::plot(cells_grid, 3 * cells_grid, type = "l", lty = 3, col = plots$PALETTE[["grey"]],
                 log = "xy", xlab = "cells per donor m", ylab = "sample size",
                 main = "With 3 donors, n_eff can never exceed 3 / rho")
  for (i in 1:3) {
    graphics::lines(cells_grid, effective_sample_size(3, cells_grid, rhos[i]), col = colours[i], lwd = 2)
    graphics::abline(h = 3 / rhos[i], col = colours[i], lty = 2, lwd = 0.6)
  }
  graphics::legend("topleft", bty = "n", cex = 0.75, lwd = c(1, 2, 2, 2), lty = c(3, 1, 1, 1),
                   col = c(plots$PALETTE[["grey"]], colours),
                   legend = c("rows n x m (what the naive test counts)", sprintf("n_eff, rho = %g", rhos)))
}, width = 6.5, height = 4)

#' `expand.grid` makes every combination of the values it is given, one row
#' each.
#'
#' **What you see.** With 500 cells per donor and a modest $\rho = 0.05$ the
#' naive SE is 5 times too small, and 1,500 rows are worth about 58
#' independent values. With $\rho = 0.2$ they are worth 15: essentially the 3
#' donors. In the figure the dotted line is what a per-cell analysis believes
#' it has; the coloured curves flatten at $n/\rho$ (dashed). Past a few dozen
#' cells per donor, more cells add almost nothing.
#'

#' ## 4. The consequence: false positives from per-cell tests
#'
#' A [standard error](../../../docs/terms/standard-error.md) that is 5 times too small does not stay inside a table.
#' It goes into a t statistic and a [p-value](../../../docs/terms/p-value.md). Two library test functions make
#' the comparison: `naive_ttest` uses every measurement as if it were
#' independent; `unit_level_ttest` first averages the measurements of each
#' unit (this average is called a
#' **[pseudobulk](../../../docs/terms/pseudobulk.md)** in single-cell work,
#' Topic 21) and then compares the unit means.

#+ unit_tests
# Saved in the course library as biostat/testing.R
# Welch t-test treating every value as independent (the WRONG test for
# clustered data, kept here to show the damage). Returns the p-value.
naive_ttest <- function(values, groups) {
  group_names <- unique(groups)
  stats::t.test(values[groups == group_names[1]], values[groups == group_names[2]])$p.value
}

# Average the values of each unit, then Welch t-test on the unit means. This
# is the pseudobulk test: n is the number of units, not of values. Returns
# the p-value.
unit_level_ttest <- function(values, units, groups) {
  unit_means <- tapply(values, units, mean)
  unit_groups <- tapply(groups, units, function(g) g[1])
  group_names <- unique(groups)
  stats::t.test(unit_means[unit_groups == group_names[1]],
                unit_means[unit_groups == group_names[2]])$p.value
}

#' `tapply(values, units, mean)` splits `values` by unit and applies `mean`
#' to each piece: one mean per unit.
#'
#' Now many studies with **no real effect**: 4 donors per group, all drawn
#' from the same distribution. Each study is tested both ways, and we count
#' how often each says $p < 0.05$.

#+ fig_false_positives
# Share of null studies with p < 0.05, for the naive and the unit-level test.
false_positive_rates <- function(sigma_between, sigma_within, per_unit, units_per_group = 4,
                                 n_studies = 1500) {
  naive_hits <- 0
  unit_hits <- 0
  for (s in 1:n_studies) {
    study <- simulate$clustered_sample(2 * units_per_group, per_unit, sigma_between, sigma_within)
    group <- ifelse(study$unit <= units_per_group, "A", "B")
    naive_hits <- naive_hits + (naive_ttest(study$values, group) < 0.05)
    unit_hits <- unit_hits + (unit_level_ttest(study$values, study$unit, group) < 0.05)
  }
  c(naive = naive_hits / n_studies, unit = unit_hits / n_studies)
}

settings <- data.frame(sigma_b = c(0.5, 1, 1), m = c(200, 200, 1000))
false_positives <- data.frame()
for (i in 1:3) {
  rates <- false_positive_rates(settings$sigma_b[i], 1, settings$m[i])
  false_positives <- rbind(false_positives, data.frame(
    setting = sprintf("sigma_b=%g, m=%d", settings$sigma_b[i], settings$m[i]),
    rho = intraclass_correlation(settings$sigma_b[i], 1),
    per_cell_test = rates[["naive"]], donor_level_test = rates[["unit"]]))
}
course$show_table(false_positives)

course$show_plot("false_positives", function() {
  graphics::barplot(t(as.matrix(false_positives[, c("per_cell_test", "donor_level_test")])),
                    beside = TRUE, names.arg = false_positives$setting,
                    col = c(plots$PALETTE[["red"]], plots$PALETTE[["green"]]), ylim = c(0, 1),
                    ylab = "false positive rate", main = "No real effect in any study")
  graphics::abline(h = 0.05, lty = 2)
  graphics::legend("topleft", bty = "n", fill = c(plots$PALETTE[["red"]], plots$PALETTE[["green"]]),
                   legend = c("per-cell test", "donor-level test"))
}, width = 7, height = 3.6)

#' **What you see.** The donor-level test keeps its 5%. The per-cell test
#' rejects in most null studies: it is not "slightly liberal", it is broken.
#' This is pseudoreplication (Hurlbert 1984), and Aarts et al. (2014) report
#' false-positive rates of up to 80% from it. This is the mechanism behind the
#' false discoveries of naive single-cell differential expression (Squair et
#' al. 2021; Zimmerman et al. 2021; Topic 21).
#'

#' ### Example 1: How many cells, how many donors?
#'
#' Section 2 showed the variance floor. Suppose you can afford 1,200 cells in
#' total.
#'
#' **Goal.** For the designs 3 x 400, 6 x 200, 12 x 100 and 24 x 50
#' (donors x cells), compute eq. (1.5) with $\sigma_b = \sigma_e = 1$ using
#' `variance_of_grand_mean`, and the SE.

#+ example_1
donors <- c(3, 6, 12, 24)
cells <- c(400, 200, 100, 50)
variances <- variance_of_grand_mean(donors, cells, 1, 1)
course$show_table(data.frame(donors = donors, cells_per_donor = cells,
                             var_of_mean = variances, SE = sqrt(variances)))

#' **What you see.** The same 1,200 cells give an SE of 0.58 with 3
#' donors and 0.21 with 24.
#'
#' **Why.** The between-donor term dominates, so spreading the same
#' cells across more donors is almost always better (Topic 9, eq. (9.7), and
#' Topic 44).
#'

#' ## 5. Estimands and randomisation
#'
#' Getting $n$ right protects the standard error. A second decision protects
#' the estimate itself: being clear about *what* you are estimating. An
#' **estimand** is the quantity the study is meant to estimate, written down
#' before any data exist (Lundberg et al. 2021).
#'
#' For a treatment, the natural estimand is causal, and it is defined through
#' **potential outcomes**. Each unit has two: $Y_i(1)$, its outcome if
#' treated, and $Y_i(0)$, its outcome if not. We only ever see one of them
#' (Holland 1986) (eqs. (1.1)-(1.3)):
#'
#' $$Y_i = A_i Y_i(1) + (1 - A_i) Y_i(0), \qquad \tau = \mathbb{E}[Y(1) - Y(0)] = \mathbb{E}[Y \mid A=1] - \mathbb{E}[Y \mid A=0] \ \text{(if randomised)}$$
#'
#' where $A_i$ is 1 if unit $i$ is treated, and $\tau$ ("tau") is the average
#' treatment effect. The second equality, a plain difference in means, holds
#' only when treatment is assigned at random.
#'
#' A simulation can do what no experiment can: give every patient *both*
#' potential outcomes. Here the true effect is 2, and a severity score raises
#' the outcome. We then assign treatment two ways: by coin flip, and
#' observationally (sicker patients more likely to be treated, through the
#' logistic function $1/(1 + e^{-1.5 \times \text{severity}})$, which is
#' `stats::plogis`). Each column of the table is one quantity for all
#' patients.

#+ potential_outcomes
# Patients with a severity and BOTH potential outcomes y0 and y1 = y0 + effect.
potential_outcomes <- function(n, effect) {
  severity <- stats::rnorm(n)
  y0 <- 10 + 3 * severity + stats::rnorm(n)
  data.frame(severity = severity, y0 = y0, y1 = y0 + effect)
}

# Eq. (1.1): we see y1 for the treated and y0 for the others.
observed_outcome <- function(patients, treated) {
  ifelse(treated == 1, patients$y1, patients$y0)
}

patients <- potential_outcomes(20000, effect = 2)
patients$A_random <- stats::rbinom(nrow(patients), 1, 0.5)
patients$A_observed <- stats::rbinom(nrow(patients), 1, stats::plogis(1.5 * patients$severity))
patients$Y_random <- observed_outcome(patients, patients$A_random)
patients$Y_observed <- observed_outcome(patients, patients$A_observed)
course$show_table(utils::head(patients))

#' Three estimates of $\tau$: the randomised difference in means, the crude
#' observational difference, and the observational difference adjusted for
#' severity with `stats::lm` (the treatment coefficient at fixed severity, as
#' in F6).

#+ fig_estimands
difference_in_means <- function(outcome, treated) {
  mean(outcome[treated == 1]) - mean(outcome[treated == 0])
}

adjusted_fit <- stats::lm(Y_observed ~ A_observed + severity, data = patients)
estimates <- data.frame(
  design = c("randomised", "observational, crude", "observational, adjusted"),
  estimate = c(difference_in_means(patients$Y_random, patients$A_random),
               difference_in_means(patients$Y_observed, patients$A_observed),
               stats::coef(adjusted_fit)[["A_observed"]]))
course$show_table(estimates)

course$show_plot("estimands", function() {
  graphics::layout(matrix(1:2, nrow = 1), widths = c(1, 2))
  graphics::par(mar = c(0.5, 0.5, 2, 0.5))
  plots$causal_diagram(list(A = c(0, 0), Y = c(2, 0), S = c(1, 1)),
                       list(c("S", "A"), c("S", "Y"), c("A", "Y")), highlight = "S",
                       main = "observational: severity S confounds")
  graphics::par(mar = c(4.2, 11, 2.6, 1))
  graphics::barplot(rev(estimates$estimate), names.arg = rev(estimates$design), horiz = TRUE,
                    las = 1, col = rev(c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]],
                                         plots$PALETTE[["green"]])),
                    xlab = "estimated treatment effect (truth = 2)",
                    main = "Randomisation identifies the estimand")
  graphics::abline(v = 2, lwd = 2)
}, width = 11, height = 3.4)

#' **What you see.** The randomised difference recovers 2. The crude
#' observational difference is badly [biased](../../../docs/terms/bias.md),
#' because the treated group is sicker: the causal diagram (from F6) has an
#' arrow from severity into treatment. Adjusting for the measured
#' [confounder](../../../docs/terms/confounder.md) recovers the truth; an
#' unmeasured one could not be adjusted for (F6, Topic 32).
#'

#' ## 6. Designs that cannot answer the question
#'
#' Randomisation fixes confounding by people's choices. A lab can create the
#' same problem with its own schedule. If every control sample is processed
#' in batch 1 and every treated sample in batch 2, the
#' [design matrix](../../../docs/terms/design-matrix.md) (one row per sample,
#' one column per term of the model) has two identical columns, and the
#' condition effect cannot be separated from the [batch effect](../../../docs/terms/batch-effect.md) by any
#' analysis.
#'
#' The **rank** of a matrix is the number of its columns that are not
#' combinations of the others; a model can estimate as many terms as the
#' rank. In R, `qr(matrix)$rank` computes it. `design_rank` builds the matrix
#' [intercept, condition, batch] and returns it with its rank, and the library
#' heatmap from Module 00 draws it.

#+ design_rank
# Saved in the course library as biostat/design.R
# Design matrix [intercept, condition, batch] and its rank. Full rank is 3;
# rank 2 means condition and batch cannot be told apart.
design_rank <- function(condition, batch) {
  matrix <- cbind(intercept = 1, condition = condition, batch = batch)
  list(matrix = matrix, rank = qr(matrix)$rank)
}

#+ fig_design_matrices
layouts <- list(confounded = list(condition = c(0, 0, 0, 1, 1, 1), batch = c(0, 0, 0, 1, 1, 1)),
                balanced = list(condition = c(0, 0, 0, 1, 1, 1), batch = c(0, 1, 0, 1, 0, 1)))
for (name in names(layouts)) {
  result <- design_rank(layouts[[name]]$condition, layouts[[name]]$batch)
  cat(sprintf("%-11s batch %s  rank %d of 3\n", name, paste(layouts[[name]]$batch, collapse = " "),
              result$rank))
}

course$show_plot("design_matrices", function() {
  graphics::par(mfrow = c(1, 2), mar = c(5.5, 5.5, 2.6, 2))
  for (name in names(layouts)) {
    result <- design_rank(layouts[[name]]$condition, layouts[[name]]$batch)
    plots$heatmap(result$matrix, row_labels = paste("sample", 1:6),
                  colours = c("#f7fbff", "#2171b5"), zlim = c(0, 1.3), annotate = TRUE,
                  number_format = "%.0f", main = sprintf("%s: rank %d of 3", name, result$rank))
  }
}, width = 10, height = 3.8)

#' **What you see.** In the confounded design the condition and batch columns
#' are identical, so the matrix has only two independent columns: rank 2 of 3.
#' Crossing condition with batch restores full rank. Check this *before*
#' collecting data (Leek et al. 2010; Topic 19).
#'
#' [Module 02](02_data_structures_and_scales.nb.html) moves from the design to
#' the data it produces: what kind of numbers they are, and what that means
#' for the analysis.
#'

#' ### Example 2: Aggregate before testing
#'
#' Here is one null dataset of 4 versus 4 donors with 300 cells each, drawn
#' with the library SuperPlot. There is no group difference at all.

#+ fig_problem2
cells_data <- simulate$clustered_sample(8, 300, 1, 1)
cell_values <- cells_data$values
cell_donor <- cells_data$unit
cell_group <- ifelse(cell_donor <= 4, "group A", "group B")

course$show_plot("problem2_cells", function() {
  superplot(cell_values, cell_donor, cell_group, point_cex = 0.25,
            main = "No true group difference", ylab = "cell value")
}, width = 7, height = 3.6)

#' **Goal.** Compute the per-cell p-value with `naive_ttest` and the
#' donor-level p-value with `unit_level_ttest`.

#+ example_2
p_cell <- naive_ttest(cell_values, cell_group)
p_donor <- unit_level_ttest(cell_values, cell_donor, cell_group)
cat(sprintf("per-cell p = %.2e;  donor-level p = %.3f\n", p_cell, p_donor))

#' **What you see.** The per-cell p-value is usually tiny; the
#' donor-level one is usually unremarkable.
#'
#' **Why.** The donors differ by chance; the per-cell test mistakes
#' that for a group effect because it thinks it has 2,400 independent values.
#' The donor-level test knows it has 8.
#'

#' ## What to take away
#'
#' 1. $n$ is the number of **independent units**; measurements within a unit
#'    are sub-samples.
#' 2. $\operatorname{Var}(\bar Y) = \sigma_b^2/n + \sigma_e^2/(nm)$: more
#'    measurements cannot beat the donor floor.
#' 3. The design effect $1 + (m - 1)\rho$ says how badly naive SEs lie.
#' 4. Test at the level of the unit (pseudobulk), or model it (Topic 14).
#' 5. Write the estimand down first. Randomisation identifies the causal
#'    estimand; confounded designs cannot be rescued by analysis.
#'
#' ## Sources
#'
#' - Aarts E, et al. (2014). A solution to dependency: using multilevel analysis to accommodate nested data. *Nature Neuroscience* 17:491-496. [doi](https://doi.org/10.1038/nn.3648)
#' - Holland PW (1986). Statistics and causal inference. *Journal of the American Statistical Association* 81(396):945-960. [doi](https://doi.org/10.1080/01621459.1986.10478354)
#' - Hurlbert SH (1984). Pseudoreplication and the design of ecological field experiments. *Ecological Monographs* 54(2):187-211. [doi](https://doi.org/10.2307/1942661)
#' - Killip S, Mahfoud Z, Pearce K (2004). What is an intracluster correlation coefficient? Crucial concepts for primary care researchers. *Annals of Family Medicine* 2(3):204-208. [doi](https://doi.org/10.1370/afm.141)
#' - Leek JT, et al. (2010). Tackling the widespread and critical impact of batch effects in high-throughput data. *Nature Reviews Genetics* 11:733-739. [doi](https://doi.org/10.1038/nrg2825)
#' - Lundberg I, Johnson R, Stewart BM (2021). What is your estimand? Defining the target quantity connects statistical evidence to theory. *American Sociological Review* 86(3):532-565. [doi](https://doi.org/10.1177/00031224211004187)
#' - Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
#' - Zimmerman KD, Espeland MA, Langefeld CD (2021). A practical solution to pseudoreplication bias in single-cell studies. *Nature Communications* 12:738. [doi](https://doi.org/10.1038/s41467-021-21038-1)
#'
#' **Next:** [Module 02](02_data_structures_and_scales.nb.html).
