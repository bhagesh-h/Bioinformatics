#' ---
#' title: "Applied 44 - Power and design for omics experiments"
#' output: html_notebook
#' ---
#'

#' # Applied 44: Power and design for omics experiments
#'
#' **Curriculum link:** `stats.md` -> Topic 44, equations (44.1)-(44.3)
#' ([Topic 44](../../../stats.md#topic-44-power-and-design-for-omics-experiments))
#' **Core modules used:** 01 ([design effect](../../../glossary.md#design-effect)), 09 (power), 21 (pseudobulk), 40 (simulation)
#'
#' **Next:** [Applied 45 Longitudinal causal inference](45_longitudinal_causal.nb.html).
#'
#' **The question.** Given a fixed budget, how many donors, how many cells per
#' donor, and how deep? The answer depends on the [estimand](../../../glossary.md#estimand).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the [variance](../../../glossary.md#variance) of a [pseudobulk](../../../glossary.md#pseudobulk) mean, eq. (44.1) | evaluating a formula on a grid |
#' | simulated [power](../../../glossary.md#power) over donors x cells | vectorised simulation; heatmaps |
#' | cost and the budget line, eq. (44.2) | optimising along a constraint |
#' | observing a rare cell type, eq. (44.3) | [binomial](../../../glossary.md#binomial-distribution) probabilities |
#'
#' **Where this fits.** Having analysed many assays, we return to design
#' (Modules 01 and 09): how to spend a fixed budget on donors, cells and depth
#' for the question you actually care about.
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

course_setup("44_power_and_design_for_omics")
set.seed(44)

#' ## 1. Where the floor is
#'
#' With $n$ donors, $m$ cells per donor, donor-to-donor variance $\sigma_d^2$
#' and per-cell noise $\sigma_c^2$ (eq. (44.1)):
#'
#' $$\operatorname{Var}(\bar Y) = \frac{\sigma_d^2}{n} + \frac{\sigma_c^2}{nm}$$
#'
#' Cells shrink only the second term; the floor $\sigma_d^2/n$ moves only with
#' donors. How many cells it takes to reach the floor depends on $\sigma_c^2$,
#' which is large for lowly expressed genes (a cell's count is a tiny, noisy
#' sample). On the log scale, $\sigma_c^2 \approx 1/\lambda + \phi$ for a gene
#' with $\lambda$ counts per cell and [dispersion](../../../glossary.md#dispersion) $\phi$.
#'
#' **What this cell does.** Plots eq. (44.1) against cells per donor for a
#' highly expressed gene ($\lambda = 5$) and a lowly expressed one
#' ($\lambda = 0.1$), with $\sigma_d^2 = 0.06$, $\phi = 0.3$ and 4, 8 or 16
#' donors. **Output:** a two-panel figure.

#+ floor
sd2 <- 0.06; phi <- 0.3
sc2 <- function(lam) 1 / lam + phi
var_mean <- function(n_, m_, lam) sd2 / n_ + sc2(lam) / (n_ * m_)        # (44.1)
m_grid <- 10^seq(0, 4, length.out = 60)
show_plot("variance_floor", function() {
  par(mfrow = c(1, 2)); cols <- COL[c("red", "orange", "blue")]; ns <- c(4, 8, 16)
  for (lam in c(5, 0.1)) {
    plot(NA, xlim = range(m_grid), ylim = c(sd2 / 16 * 0.8, var_mean(4, 1, 0.1)), log = "xy", xlab = "cells per donor m", ylab = "Var of the group mean (44.1)",
         main = sprintf("%s expressed gene (%s counts/cell)", if (lam > 1) "highly" else "lowly", lam), cex.main = 0.9)
    for (i in 1:3) { lines(m_grid, var_mean(ns[i], m_grid, lam), col = cols[i], lwd = 2); abline(h = sd2 / ns[i], lty = 3, col = cols[i]) }
    legend("topright", paste(ns, "donors"), col = cols, lwd = 2, bty = "n", cex = 0.8)
  }
}, width = 10, height = 4)

#' **What you see.** For the highly expressed gene, curves hit their floor
#' (dotted) after a few dozen cells: beyond that only donors help. For the
#' lowly expressed gene the floor is reached only after hundreds or thousands
#' of cells, so cells still buy precision.
#'
#' ## 2. Simulated power over donors x cells
#'
#' **What this cell does.** Simulates two conditions with $n$ donors each and
#' a true [log fold change](../../../glossary.md#fold-change-and-log-fold-change) of 0.3; each donor's pseudobulk mean has variance
#' $\sigma_d^2 + \sigma_c^2/m$; tests with a two-sample [t-test](../../../glossary.md#t-test); repeats 2,000
#' times per design. **Output:** power heatmaps for the two genes.

#+ powergrid
ns <- c(3, 4, 6, 8, 12, 16); ms <- c(10, 30, 100, 300, 1000, 3000)
power <- function(n_, m_, lam, delta = 0.3, B = 2000) {
  sd_ <- sqrt(sd2 + sc2(lam) / m_)
  a <- matrix(rnorm(B * n_, 0, sd_), B); b <- matrix(rnorm(B * n_, delta, sd_), B)
  sp <- sqrt((apply(a, 1, var) + apply(b, 1, var)) / 2); t_ <- (rowMeans(b) - rowMeans(a)) / (sp * sqrt(2 / n_))
  mean(2 * pt(-abs(t_), 2 * n_ - 2) < 0.05)
}
pw <- lapply(c(5, 0.1), function(lam) outer(ns, ms, Vectorize(function(n_, m_) power(n_, m_, lam))))
show_plot("power_grid", function() {
  par(mfrow = c(1, 2))
  for (k in 1:2) { P_ <- pw[[k]]
    image(1:6, 1:6, t(P_), col = hcl.colors(20, "Blues", rev = TRUE), zlim = c(0, 1), axes = FALSE, xlab = "cells per donor", ylab = "donors per group",
          main = sprintf("%s expression (%s counts/cell)", c("high", "low")[k], c(5, 0.1)[k]))
    axis(1, 1:6, ms); axis(2, 1:6, ns, las = 1)
    text(rep(1:6, each = 6), rep(1:6, 6), sprintf("%.2f", P_), cex = 0.7, col = ifelse(P_ > 0.6, "white", "black")) }
}, width = 11, height = 4)

#' **What you see.** For the highly expressed gene, power rises going up
#' (donors) and barely changes going right (cells). For the lowly expressed
#' gene, going right also helps a lot. "Donors, not cells" is a good default
#' but not a rule.
#'
#' ## 3. Cost: moving along the budget line
#'
#' Eq. (44.2): $\text{cost} = n(c_d + m\,c_c)$, where $c_d$ is the cost per
#' donor (recruitment, sample prep, library) and $c_c$ the cost per cell
#' (including its reads). For a fixed budget each choice of donors fixes the
#' affordable cells per donor.
#'
#' **What this cell does.** With a budget of 60,000, $c_d = 1{,}500$ and
#' $c_c = 1$ (both groups together), computes the cells per donor affordable
#' for each total number of donors and the power for both genes. **Output:** a
#' figure.

#+ budget
budget <- 60000; cd <- 1500; cc <- 1
n_tot <- seq(6, 38, 2); m_aff <- (budget / n_tot - cd) / cc                  # (44.2) solved for m
ok <- m_aff >= 10
curves <- sapply(c(5, 0.1), function(lam) mapply(function(k, m_) power(k %/% 2, m_, lam), n_tot[ok], m_aff[ok]))
show_plot("budget", function() {
  par(mar = c(4.5, 4.5, 4.5, 1))
  matplot(n_tot[ok], curves, type = "o", pch = 19, lty = 1, col = COL[c("blue", "red")], xlab = "total donors (both groups)", ylab = "power", ylim = c(0, 1))
  axis(3, at = n_tot[ok][seq(1, sum(ok), 3)], labels = round(m_aff[ok][seq(1, sum(ok), 3)])); mtext("cells per donor affordable", 3, line = 2.5)
  legend("bottom", c("5 counts/cell", "0.1 counts/cell"), col = COL[c("blue", "red")], pch = 19, lty = 1, bty = "n", cex = 0.8)
}, width = 6.5, height = 4)

#' **What you see.** The best split differs between the two genes: the highly
#' expressed gene wants as many donors as the budget allows, while the lowly
#' expressed one peaks earlier because each donor then needs more cells. Choose
#' the primary estimand before the budget meeting.
#'
#' ## 4. Will a rare cell type be seen at all?
#'
#' For a cell type at frequency $q$, the chance it appears among $m$ cells
#' (eq. (44.3)) is $1 - (1-q)^m$; for analysis you usually need at least, say,
#' 10 cells, a binomial tail probability.
#'
#' **What this cell does.** Plots the probability of capturing at least 1 and
#' at least 10 cells of a type at frequencies 0.1%, 0.5% and 1%. **Output:** a
#' figure.

#+ rare
mm <- 10^seq(1, 4.5, length.out = 80); qs <- c(0.001, 0.005, 0.01); cols <- COL[c("red", "orange", "blue")]
show_plot("rare_cell_type", function() {
  plot(NA, xlim = range(mm), ylim = c(0, 1), log = "x", xlab = "cells sequenced per sample", ylab = "probability",
       main = "Finding rare cell types needs cells, not donors")
  for (i in 1:3) { lines(mm, 1 - (1 - qs[i])^mm, col = cols[i], lwd = 2)                                  # (44.3)
    lines(mm, pbinom(9, round(mm), qs[i], lower.tail = FALSE), col = cols[i], lwd = 2, lty = 2) }
  legend("topleft", c(sprintf("q = %s: at least 1 cell (44.3)", qs), sprintf("q = %s: at least 10 cells", qs)), col = rep(cols, 2),
         lty = rep(1:2, each = 3), bty = "n", cex = 0.7)
}, width = 6.5, height = 4)

#' **What you see.** A 0.1% population needs about 3,000 cells for a 95%
#' chance of one cell and far more for ten. Rare-type discovery is governed by
#' cells per sample, the opposite of the DE question.
#'
#' # Problems
#'
#' ## Problem 1: Evaluate eq. (44.1)
#'
#' **Your task.** $\sigma_d^2 = 0.1$, $\sigma_c^2 = 10$, $n = 8$, $m = 100$.
#' Compute both terms and the total.
#'
#' **What you should see.** 0.0125 + 0.0125 = 0.025.

#+ problem1
exercise({
  s_d2 <- 0.1; s_c2 <- 10; n1 <- 8; m1 <- 100
  t1 <- s_d2 / n1; t2 <- s_c2 / (n1 * .___)
  cat(sprintf("%.4f + %.4f = %.4f\n", t1, t2, t1 + t2))
})
## SOLUTION (uncomment to check)
# s_d2 <- 0.1; s_c2 <- 10; n1 <- 8; m1 <- 100
# t1 <- s_d2 / n1; t2 <- s_c2 / (n1 * m1)
# cat(sprintf("%.4f + %.4f = %.4f\n", t1, t2, t1 + t2))

#' **Explanation.** At $m = 100$ the cell term still equals the donor term;
#' more cells would still help this (noisy) gene.
#'
#' ## Problem 2: The cost of a design
#'
#' **Your task.** 10 donors at 1,000 each, 2,000 cells per donor at 0.5 per
#' cell. Compute the cost (eq. (44.2)).
#'
#' **What you should see.** 20,000.

#+ problem2
exercise({
  n2 <- 10; c_d <- 1000; m2 <- 2000; c_c <- 0.5
  cat(sprintf("cost = %s\n", format(n2 * (c_d + m2 * .___), big.mark = ",")))
})
## SOLUTION (uncomment to check)
# n2 <- 10; c_d <- 1000; m2 <- 2000; c_c <- 0.5
# cat(sprintf("cost = %s\n", format(n2 * (c_d + m2 * c_c), big.mark = ",")))

#' **Explanation.** Half the budget goes to donors and half to cells; moving
#' money between them changes power differently for different questions.
#'
#' ## Problem 3: A rare population
#'
#' **Your task.** A cell type makes up 0.2% of cells. What is the chance of
#' seeing at least one in 1,000 cells (eq. (44.3))?
#'
#' **What you should see.** 0.865.

#+ problem3
exercise({
  q3 <- 0.002; m3 <- 1000
  cat(sprintf("P(observed) = %.3f\n", 1 - (1 - q3)^.___))
})
## SOLUTION (uncomment to check)
# q3 <- 0.002; m3 <- 1000
# cat(sprintf("P(observed) = %.3f\n", 1 - (1 - q3)^m3))

#' **Explanation.** Even at 1,000 cells there is a 13% chance of missing the
#' population entirely, and seeing enough cells to analyse needs many more.
#'
#' ## What to take away
#'
#' 1. Name the estimand first: DE, rare-type discovery and low-expression
#'    genes want different designs.
#' 2. Eq. (44.1): donors set the floor; cells matter until the floor is reached,
#'    which takes longer for lowly expressed genes.
#' 3. Optimise along the budget line, by simulation of the planned analysis.
#' 4. Check (44.3) before counting on a rare population.
#'
#' **Next:** [Applied 45](45_longitudinal_causal.nb.html).
