#' ---
#' title: "Module 01 - Statistical thinking: units, estimands, and [pseudoreplication](../../../glossary.md#pseudoreplication)"
#' output: html_notebook
#' ---
#'

#' # Module 01: Statistical thinking: units, estimands, and pseudoreplication
#'
#' **Curriculum link:** `stats.md` -> Topic 1, equations (1.1)-(1.9)
#' ([Topic 1](../../../stats.md#topic-1-statistical-thinking-for-biological-experiments))
#' **Assumes:** `00`, `F1`-`F6`.
#'
#' **Next:** [Module 02 Data structures and scales](02_data_structures_and_scales.nb.html).
#'
#' ## Why this module exists
#'
#' Every other module assumes you know what $n$ is. This one shows by simulation
#' that getting it wrong turns a 5% false-positive rate into 60% or more. If you
#' take one module seriously, make it this one.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the two-level model $Y_{ij} = \mu + b_i + e_{ij}$ and eq. (1.5) | writing a simulation function |
#' | the floor $\sigma_b^2/n$ that more cells cannot beat, eq. (1.6) | summarising by group (`aggregate`/`tapply`) |
#' | [ICC](../../../glossary.md#intraclass-correlation), [design effect](../../../glossary.md#design-effect), effective $n$, eqs. (1.7)-(1.9) | |
#' | naive per-cell tests vs [pseudobulk](../../../glossary.md#pseudobulk) | |
#' | the [estimand](../../../glossary.md#estimand) and why [randomisation](../../../glossary.md#randomisation) identifies it, eqs. (1.1)-(1.3) | |
#' | designs that cannot answer the question (confounded batch) | matrix rank |
#'
#' **Where this fits.** Before any analysis, the design decides what can be
#' learned: the [unit of replication](../../../glossary.md#unit-of-replication), the estimand, randomisation and
#' pseudoreplication. Modules 02-19 are about analysis; this module explains
#' why some designs cannot be rescued by any analysis.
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

course_setup("01_study_design_and_estimands")
set.seed(101)

#' ## 1. The two-level model behind almost every experiment
#'
#' Donor (mouse, patient) $i$ has its own true level, and each measurement $j$ of
#' it (a cell, a read, a technical replicate) adds noise (eq. (1.4)):
#'
#' $$Y_{ij} = \mu + b_i + e_{ij}, \qquad b_i \sim (0, \sigma_b^2), \quad e_{ij} \sim (0, \sigma_e^2)$$
#'
#' where $\mu$ is the population mean, $b_i$ donor $i$'s deviation (biological
#' variation, SD $\sigma_b$), and $e_{ij}$ the measurement noise (technical
#' variation, SD $\sigma_e$); "$\sim (0, \sigma^2)$" means "random with mean 0 and
#' [variance](../../../glossary.md#variance) $\sigma^2$".
#'
#' **What this cell does.** Defines a function that simulates $n$ donors x $m$
#' measurements, runs it for 5 donors x 200 cells, and summarises each donor.
#' **Output:** a per-donor table and a figure of all 1,000 cells.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `donor[:, None] + noise` | `rep(donor, each = m) + noise` | add each donor's level to all its cells |
#' | `df.groupby("donor")["value"].agg(["count", "mean", "std"])` | `aggregate(value ~ donor, df, function(v) c(n = length(v), mean = mean(v), sd = sd(v)))` | summarise each donor |

#+ hierarchy
simulate_hierarchy <- function(n_donors, m, sigma_b, sigma_e, mu = 0) {
  # eq. (1.4): n donors x m measurements, in long form (one row per measurement)
  b <- rnorm(n_donors, 0, sigma_b)                              # b_i
  data.frame(donor = rep(1:n_donors, each = m), value = mu + rep(b, each = m) + rnorm(n_donors * m, 0, sigma_e))
}
demo <- simulate_hierarchy(5, 200, sigma_b = 1, sigma_e = 1)
print(aggregate(value ~ donor, demo, function(v) round(c(n = length(v), mean = mean(v), sd = sd(v)), 3)))
show_plot("hierarchy", function() {
  stripchart(value ~ donor, demo, vertical = TRUE, method = "jitter", pch = 16, cex = 0.4,
             col = adjustcolor(COL[1:5], 0.4), xlab = "donor", ylab = "cell measurement",
             main = "1,000 cells, but only 5 donors (black = donor mean)")
  m_ <- tapply(demo$value, demo$donor, mean)
  segments(1:5 - 0.3, m_, 1:5 + 0.3, m_, lwd = 3)
})

#' **What you see.** The donor means differ far more than 200 cells' noise would
#' allow: that spread is $\sigma_b$, and no number of cells removes it.
#'
#' ## 2. The pseudoreplication equation and its floor
#'
#' The variance of the overall mean of $nm$ values is (eqs. (1.5)-(1.6))
#'
#' $$\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n} + \frac{\sigma_e^2}{nm}, \qquad
#' \lim_{m\to\infty}\operatorname{Var}(\bar{Y}_{\cdot\cdot}) = \frac{\sigma_b^2}{n}$$
#'
#' where $\bar Y_{\cdot\cdot}$ is the mean over all donors and measurements, $n$
#' the number of donors and $m$ measurements per donor. More measurements shrink
#' only the second term. The naive formula, which treats all $nm$ values as
#' independent, is $(\sigma_b^2 + \sigma_e^2)/(nm)$.
#'
#' **What this cell does.** Repeats whole experiments 4,000 times for several
#' $(n, m)$, takes the variance of their grand means, and compares it with eq.
#' (1.5) and the naive formula. **Output:** a table and a figure.

#+ floor
var_grand_mean <- function(n, m, sb = 1, se = 1, n_sim = 4000) {
  var(replicate(n_sim, mean(rep(rnorm(n, 0, sb), each = m) + rnorm(n * m, 0, se))))
}
res <- data.frame()
for (nm in list(c(3, 1), c(3, 10), c(3, 100), c(3, 1000), c(30, 1), c(30, 100))) {
  n <- nm[1]; m <- nm[2]; theory <- 1 / n + 1 / (n * m); naive <- 2 / (n * m)
  res <- rbind(res, data.frame(donors_n = n, cells_m = m, eq_1.5 = theory, simulated = var_grand_mean(n, m),
                               naive = naive, naive_too_small_by = theory / naive))
}
show_table(res, digits = 4)
show_plot("variance_floor", function() {
  mm <- 10^seq(0, 4, length.out = 100); ns <- c(3, 6, 12); cols <- COL[c("red", "orange", "blue")]
  plot(NA, xlim = range(mm), ylim = c(1e-4, 1), log = "xy", xlab = "cells per donor m",
       ylab = "variance of the grand mean", main = "Solid: truth (floors dashed); dotted: naive formula")
  for (k in 1:3) {
    lines(mm, 1 / ns[k] + 1 / (ns[k] * mm), col = cols[k], lwd = 2)
    lines(mm, 2 / (ns[k] * mm), col = cols[k], lty = 3); abline(h = 1 / ns[k], col = cols[k], lty = 2)
  }
  legend("bottomleft", paste("n =", ns, "donors"), col = cols, lwd = 2, bty = "n")
})

#' **What you see.** The simulation tracks eq. (1.5), not the naive formula. With
#' 3 donors the true variance falls to $1/3$ and stops, however many cells; the
#' naive line keeps falling toward 0, which is the lie. Only more donors lower the
#' floor.
#'
#' ## 3. ICC, design effect, effective sample size
#'
#' (eqs. (1.7)-(1.9)):
#'
#' $$\rho = \frac{\sigma_b^2}{\sigma_b^2 + \sigma_e^2}, \qquad \mathrm{DE} = 1 + (m - 1)\rho, \qquad n_{\text{eff}} = \frac{nm}{1 + (m-1)\rho}$$
#'
#' where $\rho$ is the intraclass correlation (share of variance between donors),
#' DE the factor by which clustering inflates the variance over the naive formula
#' ($\sqrt{\mathrm{DE}}$ for the SE), and $n_{\text{eff}}$ the number of
#' independent values the $nm$ measurements are worth.
#'
#' **What this cell does.** Tabulates DE and $n_{\text{eff}}$ for 3 donors at
#' several $\rho$ and $m$. **Output:** a table.

#+ design_effect
res <- expand.grid(cells_m = c(100, 500, 2000), rho = c(0.01, 0.05, 0.2))
res$design_effect <- 1 + (res$cells_m - 1) * res$rho
res$SE_too_small_by <- sqrt(res$design_effect)
res$n_eff_n3 <- 3 * res$cells_m / res$design_effect
res$rows <- 3 * res$cells_m
show_table(res[, c("rho", "cells_m", "design_effect", "SE_too_small_by", "n_eff_n3", "rows")], digits = 2)

#' **What you see.** With 500 cells per donor and a modest $\rho = 0.05$ the naive
#' SE is 5 times too small, and 1,500 rows are worth about 58 independent values.
#' With $\rho = 0.2$ they are worth 15: essentially the 3 donors.
#'

#' **What this cell does.** Plots the effective sample size $n_{\text{eff}} =
#' nm/\mathrm{DE}$ (3 donors) against the number of cells per donor $m$ for
#' three intraclass correlations, next to the raw number of rows $nm$.
#' **Output:** a figure.

#+ fig_effective_n
m_grid <- 10^seq(0, 3.5, length.out = 60)
show_plot("effective_n", function() {
  plot(m_grid, 3 * m_grid, type = "l", lty = 3, col = COL["grey"], log = "xy", xlab = "cells per donor m", ylab = "sample size",
       main = "With 3 donors, n_eff can never exceed 3 / rho")
  rhos <- c(0.01, 0.05, 0.2); cols <- COL[c("green", "orange", "red")]
  for (i in 1:3) { lines(m_grid, 3 * m_grid / (1 + (m_grid - 1) * rhos[i]), col = cols[i], lwd = 2); abline(h = 3 / rhos[i], lty = 2, col = cols[i]) }
  legend("topleft", c("rows n x m (what the naive test counts)", paste("n_eff, rho =", rhos)), col = c(COL["grey"], cols), lty = c(3, 1, 1, 1), lwd = c(1, 2, 2, 2), bty = "n", cex = 0.7)
}, width = 6.5, height = 4)

#' **What you see.** The dotted line is what a per-cell analysis believes it
#' has. The coloured curves flatten at $n/\rho$ (dashed): past a few dozen
#' cells per donor, more cells add almost nothing.
#'
#' ## 4. The consequence: false positives from per-cell tests
#'
#' **What this cell does.** Simulates studies with **no real effect** (4 donors
#' per group, both groups from the same distribution) and tests each two ways:
#' (a) all cells as if independent, (b) one mean per donor
#' ([pseudobulk](../../../glossary.md#pseudobulk)). It counts how often each says
#' $p < 0.05$. **Output:** a table and a bar chart.

#+ fpr
false_positive_rates <- function(sb, se, m, n_per_group = 4, n_sim = 1500) {
  hits <- replicate(n_sim, {
    b <- rnorm(2 * n_per_group, 0, sb)
    cells <- matrix(rep(b, m) + rnorm(2 * n_per_group * m, 0, se), ncol = m)
    g1 <- 1:n_per_group; g2 <- (n_per_group + 1):(2 * n_per_group)
    c(t.test(as.vector(cells[g1, ]), as.vector(cells[g2, ]))$p.value < 0.05,
      t.test(rowMeans(cells[g1, ]), rowMeans(cells[g2, ]))$p.value < 0.05)
  })
  rowMeans(hits)
}
fpr <- data.frame()
for (s in list(c(0.5, 1, 200), c(1, 1, 200), c(1, 1, 1000))) {
  r <- false_positive_rates(s[1], s[2], s[3])
  fpr <- rbind(fpr, data.frame(setting = sprintf("sigma_b=%.1f, m=%d", s[1], s[3]), rho = s[1]^2 / (s[1]^2 + s[2]^2),
                               per_cell = r[1], donor_level = r[2]))
}
show_table(fpr)
show_plot("false_positives", function() {
  barplot(t(as.matrix(fpr[, c("per_cell", "donor_level")])), beside = TRUE, names.arg = fpr$setting,
          col = COL[c("red", "green")], ylab = "false positive rate", main = "No real effect in any study")
  abline(h = 0.05, lty = 2)
  legend("topleft", c("per-cell test", "donor-level test"), fill = COL[c("red", "green")], bty = "n")
}, width = 10, height = 3.6)

#' **What you see.** The donor-level test keeps its 5%. The per-cell test rejects
#' in most null studies: it is not "slightly liberal", it is broken. This is the
#' mechanism behind the false discoveries of naive single-cell differential
#' expression (Topic 21).
#'
#' ## 5. Estimands and randomisation
#'
#' We only see one [potential outcome](../../../stats.md#topic-1-statistical-thinking-for-biological-experiments)
#' per unit; the causal estimand is the average treatment effect, identified by a
#' simple difference only under randomisation (eqs. (1.1)-(1.3)):
#'
#' $$Y_i = A_i Y_i(1) + (1 - A_i) Y_i(0), \qquad \tau = \mathbb{E}[Y(1) - Y(0)] = \mathbb{E}[Y \mid A=1] - \mathbb{E}[Y \mid A=0] \ \text{(if randomised)}$$
#'
#' where $A_i$ is 1 if unit $i$ is treated, $Y_i(1)$ and $Y_i(0)$ its outcomes
#' with and without treatment, and $\tau$ ("tau") the average treatment effect.
#'
#' **What this cell does.** Builds 20,000 patients whose *both* potential outcomes
#' we know (true effect 2), with a severity that raises the outcome. It estimates
#' the effect from (a) a randomised design, (b) an observational one where sicker
#' patients get treated more, and (c) the observational one adjusted for
#' severity. **Output:** a table and a bar chart.

#+ estimands
N <- 20000
severity <- rnorm(N)
y0 <- 10 + 3 * severity + rnorm(N); y1 <- y0 + 2                        # true effect 2
a_rand <- rbinom(N, 1, 0.5)
a_obs <- rbinom(N, 1, plogis(1.5 * severity))                            # sicker -> treated
y_rand <- ifelse(a_rand == 1, y1, y0); y_obs <- ifelse(a_obs == 1, y1, y0)  # eq. (1.1)
est <- data.frame(design = c("randomised", "observational, crude", "observational, adjusted"),
                  estimate = c(mean(y_rand[a_rand == 1]) - mean(y_rand[a_rand == 0]),
                               mean(y_obs[a_obs == 1]) - mean(y_obs[a_obs == 0]),
                               coef(lm(y_obs ~ a_obs + severity))["a_obs"]))
show_table(est)
show_plot("estimands", function() {
  par(mar = c(4, 12, 2.6, 1))
  barplot(est$estimate, names.arg = est$design, horiz = TRUE, las = 1, col = COL[c("blue", "red", "green")],
          xlab = "estimated treatment effect (truth = 2)", main = "Randomisation identifies the estimand")
  abline(v = 2, lwd = 2)
}, width = 7, height = 3)

#' **What you see.** The randomised difference recovers 2; the observational
#' difference is badly [biased](../../../glossary.md#bias), because the treated group is sicker; adjusting for
#' the (here, measured) [confounder](../../../glossary.md#confounder) recovers it. Unmeasured confounders cannot be
#' adjusted for (F6, Topic 32).
#'
#' ## 6. Designs that cannot answer the question
#'
#' If every control sample is in batch 1 and every treated sample in batch 2, the
#' design matrix has two identical columns and the condition effect is not
#' [identifiable](../../../glossary.md#design-matrix): no analysis can separate it
#' from batch. The **rank** of a matrix is the number of columns that are not
#' combinations of others.
#'
#' **What this cell does.** Builds the design matrix
#' [intercept, condition, batch] for a confounded and a balanced layout and checks
#' its rank. **Output:** the two layouts and their ranks.

#+ rank
for (name in c("confounded", "balanced")) {
  cond <- c(0, 0, 0, 1, 1, 1)
  batch <- if (name == "confounded") cond else c(0, 1, 0, 1, 0, 1)
  Xd <- cbind(1, cond, batch)
  cat(sprintf("%-11s condition %s  batch %s  rank %d of 3\n", name, paste(cond, collapse = ""),
              paste(batch, collapse = ""), qr(Xd)$rank))
}

#' **What you see.** The confounded design has rank 2 of 3: the batch column
#' equals the condition column. Check this *before* collecting data (Topic 19).
#'

#' **What this cell does.** Draws the two design matrices (columns: intercept,
#' condition, batch) as coloured grids. **Output:** a two-panel figure.

#+ fig_design_matrices
show_plot("design_matrices", function() {
  par(mfrow = c(1, 2), mar = c(4, 5, 3, 1))
  for (nm in c("confounded", "balanced")) {
    batch <- if (nm == "confounded") c(0, 0, 0, 1, 1, 1) else c(0, 1, 0, 1, 0, 1)
    Xd <- cbind(1, c(0, 0, 0, 1, 1, 1), batch)
    image(1:3, 1:6, t(Xd[6:1, ]), col = hcl.colors(10, "Blues", rev = TRUE), zlim = c(0, 1.3), axes = FALSE, xlab = "", ylab = "",
          main = sprintf("%s: rank %d of 3", nm, qr(Xd)$rank))
    text(rep(1:3, each = 6), rep(6:1, 3), as.vector(Xd), col = ifelse(as.vector(Xd) == 1, "white", "black")); axis(1, 1:3, c("intercept", "condition", "batch"), cex.axis = 0.8)
    axis(2, 6:1, paste("sample", 1:6), las = 1, cex.axis = 0.7) }
}, width = 7, height = 3.6)

#' **What you see.** In the confounded design the condition and batch columns
#' are identical, so the matrix has only two independent columns and no method
#' can separate the two effects. Crossing them restores full rank.
#'
#' # Problems
#'
#' ## Problem 1: How many cells, how many donors?
#'
#' The figure in section 2 showed the variance floor. Suppose you can afford 1,200
#' cells in total.
#'
#' **Your task.** For designs 3 x 400, 6 x 200, 12 x 100 and 24 x 50 (donors x
#' cells), compute eq. (1.5) with $\sigma_b = \sigma_e = 1$ and the SE.
#'
#' **Hint.** $\operatorname{Var} = \sigma_b^2/n + \sigma_e^2/(nm)$.
#'
#' **What you should see.** The same 1,200 cells give an SE of 0.58 with 3 donors
#' and 0.21 with 24.

#+ problem1
exercise({
  res <- data.frame()
  for (d in list(c(3, 400), c(6, 200), c(12, 100), c(24, 50))) {
    n <- d[1]; m <- d[2]
    v <- 1 / .___ + 1 / (n * .___)
    res <- rbind(res, data.frame(donors = n, cells_per_donor = m, Var_of_mean = v, SE = sqrt(v)))
  }
  show_table(res)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (d in list(c(3, 400), c(6, 200), c(12, 100), c(24, 50))) {
#   n <- d[1]; m <- d[2]
#   v <- 1 / n + 1 / (n * m)
#   res <- rbind(res, data.frame(donors = n, cells_per_donor = m, Var_of_mean = v, SE = sqrt(v)))
# }
# show_table(res)

#' **Explanation.** The between-donor term dominates, so spreading the same cells
#' across more donors is almost always better (Topic 9, eq. (9.7), and Topic 44).
#'
#' ## Problem 2: Aggregate before testing
#'
#' Here is one null dataset of 4 vs 4 donors with 300 cells each, as a picture:
#'
#' **What this cell does.** Simulates 8 donors (4 per group) with 300 cells
#' each. Every donor gets its own random [offset](../../../glossary.md#offset), shared by all its cells, plus
#' cell-to-cell noise; there is no group difference at all. Plots every cell by
#' donor. **Output:** a figure.

#+ problem2_setup
b <- rnorm(8); cells <- matrix(rep(b, 300) + rnorm(8 * 300), ncol = 300)
group <- rep(0:1, each = 4)
show_plot("problem2_cells", function() {
  matplot(t(jitter(matrix(1:8, 300, 8, byrow = TRUE), amount = 0.3)), cells, pch = 16, cex = 0.3,
          col = adjustcolor(COL[c("blue", "red")][group + 1], 0.3), xlab = "donor (blue = A, red = B)",
          ylab = "cell value", main = "No true group difference")
}, width = 7, height = 3.2)

#' **Your task.** Compute the per-cell [t-test](../../../glossary.md#t-test) [p-value](../../../glossary.md#p-value) and the donor-level (mean
#' per donor) p-value.
#'
#' **Hints.** Cells of group A: `as.vector(cells[group == 0, ])`;
#' donor means: `rowMeans(cells)`.
#'
#' **What you should see.** The per-cell p-value is usually tiny; the donor-level
#' one is usually unremarkable.

#+ problem2
exercise({
  p_cell <- t.test(as.vector(cells[group == 0, ]), as.vector(cells[group == 1, ]))$p.value
  donor_means <- .___
  p_donor <- t.test(donor_means[group == 0], donor_means[.___])$p.value
  cat(sprintf("per-cell p = %.2e;  donor-level p = %.3f\n", p_cell, p_donor))
})
## SOLUTION (uncomment to check)
# p_cell <- t.test(as.vector(cells[group == 0, ]), as.vector(cells[group == 1, ]))$p.value
# donor_means <- rowMeans(cells)
# p_donor <- t.test(donor_means[group == 0], donor_means[group == 1])$p.value
# cat(sprintf("per-cell p = %.2e;  donor-level p = %.3f\n", p_cell, p_donor))

#' **Explanation.** The donors differ by chance; the per-cell test mistakes that
#' for a group effect because it thinks it has 2,400 independent values. The donor
#' test knows it has 8.
#'
#' ## What to take away
#'
#' 1. $n$ is the number of **independent units**; measurements within a unit are
#'    sub-samples.
#' 2. $\operatorname{Var}(\bar Y) = \sigma_b^2/n + \sigma_e^2/(nm)$: more
#'    measurements cannot beat the donor floor.
#' 3. The design effect $1 + (m - 1)\rho$ says how badly naive SEs lie.
#' 4. Test at the level of the unit (pseudobulk), or model it (Topic 14).
#' 5. Randomisation identifies the causal estimand; confounded designs cannot be
#'    rescued by analysis.
#'
#' **Next:** [Module 02](02_data_structures_and_scales.nb.html).
