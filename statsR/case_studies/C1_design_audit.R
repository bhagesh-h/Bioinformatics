#' ---
#' title: "Case study 1 - Audit a confounded, [pseudoreplicated](../../../docs/terms/pseudoreplication.md) experiment"
#' output: html_notebook
#' ---
#'

#' # Case study 1: Audit a confounded, pseudoreplicated experiment
#'
#' **Curriculum link:** Topics 1, 7, 9, 14, 19
#' ([Topic 1](../../../docs/topics/topic-1-statistical-thinking-for-biological-experiments.md))
#' **Core modules used:** 01, 07, 09, 14, 19
#'
#' **Reading order:** step 33 of 72, about 30 minutes.
#' **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.nb.html).
#'
#' **Where this fits.** The four case studies apply the whole course to realistic
#' briefs. C1 audits a design, using Modules 01, 07, 09, 14 and 19.
#'
#' ## The brief
#'
#' A collaborator sends this result and asks you to "just check the stats":
#'
#' > *"We measured marker X by imaging in primary hepatocytes. Control n = 60
#' > cells, treated n = 60 cells, [t-test](../../../docs/terms/t-test.md) p < 0.0001. Highly significant."*
#'
#' On asking, you learn:
#'
#' - the 60 control cells came from **3 control mice**, 20 cells each;
#' - the 60 treated cells came from **3 treated mice**, 20 cells each;
#' - all control mice were imaged on **Monday**, all treated mice on **Tuesday**.
#'
#' The audit has four steps. Each shows a figure or a table, then one short
#' calculation, then what the result means.
#'
#' ## Setup and the data
#'
#' **What this cell does.** Loads the helpers and simulates the experiment:
#' mouse-to-mouse SD 0.6, cell-to-cell SD 1.0, a Tuesday imaging shift of 0.8
#' and a true treatment effect of 0.3 (unknown to the collaborator). Plots every
#' cell by mouse. **Output:** a figure.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "LICENSE")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)
suppressPackageStartupMessages(library(lme4))

course_setup("C1_design_audit")
set.seed(101)
mice <- 6; cells <- 20
arm <- rep(c(0, 0, 0, 1, 1, 1), each = cells); mouse <- rep(1:mice, each = cells)
day <- arm                                                                 # treated == Tuesday: fully confounded
mouse_eff <- rnorm(mice, 0, 0.6)
y <- 10 + 0.3 * arm + 0.8 * day + mouse_eff[mouse] + rnorm(mice * cells, 0, 1)
df <- data.frame(y, arm, mouse = factor(mouse), day)
show_plot("cells_by_mouse", function() {
  plot(mouse + runif(length(y), -0.15, 0.15), y, pch = 19, cex = 0.5, col = adjustcolor(ifelse(arm == 1, COL["red"], COL["blue"]), 0.6),
       xaxt = "n", xlab = "", ylab = "marker X", main = "120 cells, but 6 mice (bars = mouse means)")
  mm <- tapply(y, mouse, mean); segments(1:mice - 0.3, mm, 1:mice + 0.3, mm, lwd = 2)
  axis(1, at = 1:mice, labels = paste0("mouse ", 1:mice, "\n", ifelse(1:mice > 3, "treated, Tue", "control, Mon")), cex.axis = 0.7, padj = 0.5)
}, width = 7, height = 3.8)

#' **What you see.** Cells from one mouse cluster around that mouse's mean,
#' and mouse means differ even within an arm. The treated mice are higher, but
#' they were also imaged on a different day.
#'
#' ## Step 1: How much of that p-value is real?
#'
#' The cells within a mouse are correlated. With [intraclass correlation](../../../docs/terms/intraclass-correlation.md) $\rho$
#' (eq. (1.7)) and $m$ cells per mouse, the [design effect](../../../docs/terms/design-effect.md) is
#' $\mathrm{DE} = 1 + (m-1)\rho$ (eq. (1.8)) and the effective sample size is
#' $N/\mathrm{DE}$.
#'
#' **What this cell does.** Runs the collaborator's cell-level t-test, then
#' estimates $\rho$ from a random-intercept model fitted within arms.
#' **Output:** a table (the naive test and the [variance](../../../docs/terms/variance.md) components).

#+ q1data
t_naive <- t.test(y[arm == 1], y[arm == 0], var.equal = TRUE)
fit0 <- lmer(y ~ factor(arm) + (1 | mouse), df, REML = TRUE)
vc <- as.data.frame(VarCorr(fit0)); var_mouse <- vc$vcov[1]; var_cell <- vc$vcov[2]
show_table(data.frame(naive_t = t_naive$statistic, naive_p = sprintf("%.1e", t_naive$p.value), mouse_variance = var_mouse, cell_variance = var_cell, row.names = NULL))

#' **Goal.** Compute $\rho = \sigma^2_{\text{mouse}}/(\sigma^2_{\text{mouse}} + \sigma^2_{\text{cell}})$,
#' the design effect and the effective number of [independent observations](../../../docs/terms/independence-of-observations.md).

#+ q1
rho <- var_mouse / (var_mouse + var_cell)
deff <- 1 + (cells - 1) * rho
cat(sprintf("rho = %.2f;  design effect = %.1f;  effective N = %.0f\n", rho, deff, 120 / deff))

#' **What you see.** The estimated $\rho$ is between 0.1 and 0.2, the design
#' effect about 3-5, and the effective $N$ a few dozen, far from 120. These are
#' rough numbers, because the mouse variance comes from only six mice. The
#' simulation used $\rho = 0.6^2/(0.6^2 + 1) = 0.26$, which gives a design effect
#' of 6.0 and an effective $N$ of 20. Nesting of this kind is common: Aarts et al.
#' (2014) found it in 53% of 314 neuroscience papers.
#'
#' **Why.** The t statistic is inflated by about $\sqrt{\mathrm{DE}}$.
#' The naive [p-value](../../../docs/terms/p-value.md) treats 20 measurements of one mouse as 20 independent facts
#' about the treatment.
#'
#' ## Step 2: Analyse it at the level of the mouse
#'
#' **What this cell does.** Plots the six mouse means, the [experimental units](../../../docs/terms/unit-of-replication.md).
#' **Output:** a figure.

#+ q2plot
mm <- aggregate(y ~ mouse + arm, df, mean)
show_plot("mouse_means", function() {
  plot(mm$arm + runif(6, -0.05, 0.05), mm$y, pch = 19, cex = 1.5, col = ifelse(mm$arm == 1, COL["red"], COL["blue"]), xlim = c(-0.5, 1.5),
       xaxt = "n", xlab = "", ylab = "mouse mean of marker X", main = "n = 3 per arm")
  axis(1, at = 0:1, labels = c("control (Mon)", "treated (Tue)"))
}, width = 4.5, height = 3.8)

#' **Goal.** Run a two-sample t-test on the mouse means (3 vs 3).

#+ q2
t_mouse <- t.test(mm$y[mm$arm == 1], mm$y[mm$arm == 0], var.equal = TRUE)
cat(sprintf("difference %.2f;  t = %.2f;  p = %.4f\n", diff(rev(t_mouse$estimate)), t_mouse$statistic, t_mouse$p.value))

#' **What you see.** The same difference in means as the naive test,
#' but a p-value many orders of magnitude larger, on 4 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md).
#'
#' **Why.** With a balanced design and a [random intercept](../../../docs/terms/fixed-and-random-effects.md), the mixed
#' model gives the same estimate; with only 6 clusters its [Wald test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) is
#' anti-conservative (Luke 2017), while the t-test on means correctly uses 4 degrees of
#' freedom (Module 14).
#'
#' ## Step 3: Can the treatment effect be separated from the imaging day?
#'
#' **What this cell does.** Builds the mouse-level [design matrix](../../../docs/terms/design-matrix.md) with
#' intercept, treatment and day. **Output:** the matrix.

#+ q3data
Xd <- cbind(intercept = 1, treated = mm$arm, Tuesday = mm$arm)            # day equals arm for every mouse
show_table(Xd, digits = 0)

#' **Goal.** Compute the rank of this matrix (eq. (19.3)). How many of the
#' three effects can be estimated?

#+ q3
cat(sprintf("rank %d of %d columns\n", qr(Xd)$rank, ncol(Xd)))

#' **What you see.** Rank 2 of 3: treatment and day are aliased. The
#' difference between arms is (treatment effect + day effect), and nothing in
#' these data can split it.
#'
#' **Why.** Here the true treatment effect is 0.3 and the day shift
#' 0.8, so the day matters more than the drug. [Confounding](../../../docs/terms/confounder.md) by design has
#' no analytical remedy (Module 19); the experiment has to be repeated with
#' both arms imaged on each day.
#'
#' ## Step 4: What would a proper experiment need?
#'
#' A mouse mean has variance $\sigma^2_m + \sigma^2_c/m$ (the spread between mice
#' plus the cell noise averaged over $m$ cells). For a two-sample comparison of mouse means, the number of mice per
#' arm for [power](../../../docs/terms/power.md) $1-\beta$ at level $\alpha$ is about
#' $n = 2(z_{1-\alpha/2} + z_{1-\beta})^2\sigma^2/\delta^2$ (eq. (9.2)), with
#' $\sigma^2$ that variance and $\delta$ the effect to detect.
#'
#' **What this cell does.** Plots the required mice per arm against cells per
#' mouse for $\delta = 0.5$, using the variance components estimated in step 1.
#' **Output:** a figure.

#+ q4plot
m_grid <- c(1, 2, 5, 10, 20, 50, 100, 500)
need <- 2 * (qnorm(0.975) + qnorm(0.8))^2 * (var_mouse + var_cell / m_grid) / 0.5^2
show_plot("mice_needed", function() {
  plot(m_grid, need, type = "o", pch = 19, col = COL["blue"], log = "x", ylim = c(0, max(need)), xlab = "cells imaged per mouse",
       ylab = "mice per arm for 80% power", main = "Imaging more cells cannot replace mice")
  abline(h = 2 * 7.849 * var_mouse / 0.25, lty = 3, col = COL["grey"])
  legend("topright", "floor: infinite cells", lty = 3, col = COL["grey"], bty = "n", cex = 0.8)
}, width = 6, height = 3.8)

#' **Goal.** Compute the mice per arm needed with 20 cells per mouse.

#+ q4
sigma2 <- var_mouse + var_cell / 20
n_mice <- 2 * (qnorm(0.975) + qnorm(0.8))^2 * sigma2 / 0.5^2
cat(sprintf("mice per arm: %.0f\n", ceiling(n_mice)))

#' **What you see.** Somewhere between about 10 and 25 mice per arm, far more
#' than 3. The answer is rough for the same reason as before: the mouse variance
#' comes from six mice. With the true variance, $0.6^2 + 1/20 = 0.41$, the formula
#' gives 26. A pilot this small gives only a rough guide to the sample size.
#'
#' **Why.** Beyond 20 cells per mouse almost nothing is gained: the
#' floor is set by mouse-to-mouse variation.
#'
#' ## The audit, in four sentences
#'
#' 1. The unit of [randomisation](../../../docs/terms/randomisation.md) is the mouse, so $n = 3$ per arm, not 60.
#' 2. At the mouse level the evidence is far weaker than the reported
#'    $p < 0.0001$.
#' 3. Treatment is completely confounded with imaging day; no analysis can
#'    separate them.
#' 4. A valid repeat needs both arms on every imaging day and many more mice,
#'    not more cells.
#'
#' ## Sources
#'
#' - Aarts E, et al. (2014). A solution to dependency: using multilevel analysis to accommodate nested data. *Nature Neuroscience* 17:491-496. [doi](https://doi.org/10.1038/nn.3648)
#' - Luke SG (2017). Evaluating significance in linear mixed-effects models in R. *Behavior Research Methods* 49:1494-1502. [doi](https://doi.org/10.3758/s13428-016-0809-y)
#'
#' **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.nb.html).
