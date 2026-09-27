#' ---
#' title: "Module 09 - Power, sample size, and design"
#' output: html_notebook
#' ---
#'

#' # Module 09: Power, sample size, and design
#'
#' **Curriculum link:** `stats.md` -> Topic 9, equations (9.1)-(9.10)
#' ([Topic 9](../../../stats.md#topic-9-power-sample-size-and-design-optimisation))
#' **Assumes:** `06`, `07`, `08`, `01`.
#'
#' **Next:** [Module 10 Correlation and dependence](10_correlation_and_dependence.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [power](../../../glossary.md#power) and sample size by formula, eqs. (9.1)-(9.4) | `qnorm`, `power.t.test` |
#' | why "observed power" is useless | |
#' | pairing gains and [clustering](../../../glossary.md#clustering) losses, eqs. (9.5)-(9.6) | |
#' | donors versus cells, eq. (9.7); depth versus replicates, eqs. (9.8)-(9.9) | |
#' | power by simulation, eq. (9.10) | a simulation loop |
#'
#' **Where this fits.** Tests (Modules 06-08) can only find effects the design
#' has power for. This module computes power and sample size, including
#' clustered and count data, closing the testing arc. Module 10 turns from
#' differences between groups to associations between variables.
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

course_setup("09_power_and_sample_size")
set.seed(9)

#' ## 1. Power and sample size by formula
#'
#' For a difference $\delta$ with SD $\sigma$ and $n$ per group (eqs.
#' (9.1)-(9.4)):
#'
#' $$1 - \beta \approx \Phi\!\left( \frac{\delta}{\sigma\sqrt{2/n}} - z_{1-\alpha/2} \right), \qquad n = \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2}{d^{2}} \approx \frac{16}{d^2}, \quad d = \frac{\delta}{\sigma}$$
#'
#' where $\Phi$ is the normal CDF, $z_q$ the normal $q$ [quantile](../../../glossary.md#quantile), $1 - \beta$ the
#' power, $d$ Cohen's [effect size](../../../glossary.md#effect-size), and 16 the value of $2(1.96 + 0.84)^2$ for 80%
#' power at $\alpha = 0.05$. The exact version uses the non-central [t distribution](../../../glossary.md#t-distribution)
#' with non-centrality $\lambda = d\sqrt{n/2}$.
#'
#' **What this cell does.** Computes power curves against $n$ for $d$ = 0.5, 0.8
#' and 1.2, by the normal formula and the exact non-central t, and prints the $n$
#' for 80% power. **Output:** a table and a figure.

#+ powercurves
ns <- 3:60; ds <- c(0.5, 0.8, 1.2)
res <- data.frame()
for (d in ds) res <- rbind(res, data.frame(d = d, rule_16 = 16 / d^2, formula_9.2 = 2 * (1.96 + 0.8416)^2 / d^2,
                                           exact_n = ceiling(power.t.test(delta = d, power = 0.8)$n)))
show_table(res)
show_plot("power_curves", function() {
  cols <- COL[c("red", "orange", "blue")]
  plot(NA, xlim = range(ns), ylim = c(0, 1), xlab = "n per group", ylab = "power", main = "Power curves (dotted: normal approximation)")
  for (k in 1:3) {
    lines(ns, sapply(ns, function(n) power.t.test(n = n, delta = ds[k])$power), col = cols[k], lwd = 2)
    lines(ns, pnorm(ds[k] / sqrt(2 / ns) - qnorm(0.975)), col = cols[k], lty = 3)
  }
  abline(h = 0.8, lty = 2); legend("bottomright", paste("d =", ds), col = cols, lwd = 2, bty = "n")
})

#' **What you see.** A "large" effect ($d = 0.8$) needs about 26 per group for 80%
#' power; $d = 0.5$ needs about 64. The normal formula underestimates $n$ by 1-2
#' at small sizes. Typical biology ($n = 3$-6) only detects very large effects.
#'
#' ## 2. "Observed power" adds nothing
#'
#' Power computed from the observed effect is a fixed function of the [p-value](../../../glossary.md#p-value).
#' **What this cell does.** Computes observed power for p-values from 0.001 to
#' 0.5 and plots it. **Output:** a figure.

#+ obspower
show_plot("observed_power", function() {
  pv <- seq(0.001, 0.5, length.out = 100); z <- qnorm(1 - pv / 2)
  plot(pv, pnorm(z - 1.96) + pnorm(-z - 1.96), type = "l", lwd = 2, col = COL["purple"], xlab = "p-value",
       ylab = "'observed power'", main = "p = 0.05 always gives observed power 0.5"); abline(v = 0.05, lty = 3)
}, width = 6.5, height = 3.5)

#' **What you see.** A one-to-one curve: observed power restates the p-value. Plan
#' power before the experiment, from a scientifically meaningful effect.
#'
#' ## 3. Pairing gains, clustering losses
#'
#' (eqs. (9.5)-(9.6)):
#'
#' $$n_{\text{pairs}} = \frac{\big(z_{1-\alpha/2}+z_{1-\beta}\big)^2 \cdot 2(1-r)\sigma^2}{\delta^2}, \qquad n_{\text{clustered}} = n_{\text{indep}} \times \big[1 + (m-1)\rho\big]$$
#'
#' where $r$ is the within-pair [correlation](../../../glossary.md#correlation), $m$ the cluster size and $\rho$ the
#' [ICC](../../../glossary.md#intraclass-correlation).
#'
#' **What this cell does.** Tabulates the sample size for $d = 0.8$ under pairing
#' (several $r$) and clustering (several $m$, $\rho = 0.05$).

#+ designs
base <- 2 * (1.96 + 0.8416)^2 / 0.8^2
show_table(data.frame(design = c(paste0("paired, r = ", c(0, 0.5, 0.8)), paste0("clustered, m = ", c(1, 10, 50), ", rho = 0.05")),
                      units_needed = c(base * (1 - c(0, 0.5, 0.8)), base * (1 + (c(1, 10, 50) - 1) * 0.05))), digits = 1)

#' **What you see.** Pairing with $r = 0.8$ needs a fifth of the subjects;
#' clusters of 50 with $\rho = 0.05$ need 3.45 times as many measurements as
#' independent sampling.
#'

#' **What this cell does.** Draws the number of units needed for 80% power
#' under each design in the table. **Output:** a figure.

#+ fig_design_units
show_plot("design_units", function() {
  labs <- c(paste0("paired, r = ", c(0, 0.5, 0.8)), paste0("clustered, m = ", c(1, 10, 50)))
  need <- c(base * (1 - c(0, 0.5, 0.8)), base * (1 + (c(1, 10, 50) - 1) * 0.05))
  par(mar = c(4.5, 10, 3, 1))
  barplot(rev(need), names.arg = rev(labs), horiz = TRUE, las = 1, col = rev(c(rep(COL["green"], 3), rep(COL["orange"], 3))),
          xlab = "units needed for 80% power", main = "Pairing saves units; clustering costs them", cex.names = 0.8)
  abline(v = base, lty = 2)
}, width = 7, height = 3.6)

#' **What you see.** A pairing correlation of 0.8 cuts the required units to a
#' fifth; 50 correlated measurements per unit with $\rho = 0.05$ multiply them
#' by 3.45.
#'
#' ## 4. More donors or more cells?
#'
#' With cost $n(c_{\text{donor}} + m\,c_{\text{cell}})$, the [variance](../../../glossary.md#variance)
#' $\sigma_b^2/n + \sigma_e^2/(nm)$ is smallest at (eq. (9.7))
#'
#' $$m^{*} = \sqrt{\frac{\sigma_e^2}{\sigma_b^2}\cdot\frac{c_{\text{donor}}}{c_{\text{cell}}}}$$
#'
#' where $c_{\text{donor}}$ and $c_{\text{cell}}$ are the costs of one donor and one
#' cell.
#'
#' **What this cell does.** For a budget of 50,000 units, donor cost 1,000 and
#' cell cost 2, $\sigma_b^2 = 0.2$, $\sigma_e^2 = 4$, computes the variance for
#' every $m$ and marks $m^*$. **Output:** a figure.

#+ optimum
budget <- 50000; cd <- 1000; cc <- 2; sb2 <- 0.2; se2 <- 4
m <- 1:1000; n_d <- budget / (cd + m * cc); v <- sb2 / n_d + se2 / (n_d * m)
m_star <- sqrt(se2 / sb2 * cd / cc)
show_plot("donors_vs_cells", function() {
  plot(m, v, type = "l", lwd = 2, col = COL["blue"], log = "x", xlab = "cells per donor m (budget fixed)",
       ylab = "variance of the estimate", main = sprintf("Fixed budget: the optimum is %.0f cells x %.0f donors", m_star, budget / (cd + m_star * cc)))
  abline(v = m_star, col = COL["red"], lty = 2)
})

#' **What you see.** A flat-bottomed curve: about 100 cells per donor is optimal
#' here, and going to 1,000 cells per donor wastes most of the budget.
#'
#' ## 5. Depth versus replicates in RNA-seq
#'
#' (eqs. (9.8)-(9.9)):
#'
#' $$\operatorname{Var}(\hat\lambda) \approx \frac{2}{n}\left(\frac{1}{\mu} + \phi\right), \qquad n \approx \frac{2\big(z_{1-\alpha/2} + z_{1-\beta}\big)^2 \left(\tfrac{1}{\mu} + \phi\right)}{\lambda^2}$$
#'
#' where $\lambda$ is the [log fold change](../../../glossary.md#fold-change-and-log-fold-change), $\mu$ the mean count (set by sequencing
#' depth) and $\phi$ the [dispersion](../../../glossary.md#dispersion).
#'
#' **What this cell does.** Plots power against depth for several $n$
#' (1.5-fold change, $\phi = 0.1$). **Output:** a figure.

#+ depth
show_plot("depth_vs_replicates", function() {
  mu <- 10^seq(-0.5, 3, length.out = 200); lam <- log(1.5); ns <- c(3, 5, 10, 20); cols <- COL[c("red", "orange", "blue", "green")]
  plot(NA, xlim = range(mu), ylim = c(0, 1), log = "x", xlab = "mean count (depth)", ylab = "power",
       main = "Depth helps only until 1/mu is small next to phi")
  for (k in 1:4) lines(mu, pnorm(lam / sqrt(2 / ns[k] * (1 / mu + 0.1)) - 1.96), col = cols[k], lwd = 2)
  legend("topleft", paste("n =", ns), col = cols, lwd = 2, bty = "n")
})

#' **What you see.** Each curve plateaus: beyond about 50 reads per gene, more
#' depth buys nothing and only more replicates raise the ceiling.
#'
#' ## 6. Power by simulation
#'
#' (eq. (9.10)):
#'
#' $$\widehat{\text{power}} = \frac{1}{B}\sum_{b=1}^{B}\mathbb{1}\{\text{analysis of simulated dataset } b \text{ rejects}\}$$
#'
#' where $B$ is the number of simulated datasets. This works for any design and
#' analysis, including clustered ones where formulas fail.
#'
#' **What this cell does.** Simulates 4 vs 4 donors x 50 cells ($\rho = 0.2$,
#' true shift 1 SD of donor means) analysed by [pseudobulk](../../../glossary.md#pseudobulk) [t-test](../../../glossary.md#t-test), for $B = 1000$.

#+ simpower
sim_power <- function(n_donors, m, shift, rho = 0.2, B = 1000) {
  mean(replicate(B, {
    b <- rnorm(2 * n_donors, 0, sqrt(rho)) + rep(c(0, shift), each = n_donors)
    mm <- b + rowMeans(matrix(rnorm(2 * n_donors * m, 0, sqrt(1 - rho)), ncol = m))
    t.test(mm[1:n_donors], mm[(n_donors + 1):(2 * n_donors)], var.equal = TRUE)$p.value < 0.05 }))
}
show_table(data.frame(donors_per_group = c(3, 4, 6, 10), power = sapply(c(3, 4, 6, 10), function(n) sim_power(n, 50, 0.5))))

#' **What you see.** With a shift of 0.5 (about 1 SD of donor means) you need
#' about 10 donors per group for 80% power, however many cells.
#'

#' **What this cell does.** Plots the simulated power against the number of
#' donors per group (50 cells each). **Output:** a figure.

#+ fig_sim_power
ns_ <- c(3, 4, 6, 10); pw_ <- sapply(ns_, function(n) sim_power(n, 50, 0.5))
show_plot("sim_power", function() {
  plot(ns_, pw_, type = "o", pch = 19, col = COL["blue"], ylim = c(0, 1), xlab = "donors per group", ylab = "power", main = "Power grows with donors, not cells")
  abline(h = 0.8, lty = 2); legend("topleft", "80% target", lty = 2, bty = "n", cex = 0.8)
}, width = 6, height = 3.6)

#' **What you see.** Each point is 1,000 simulated experiments analysed exactly
#' as planned (a t-test on donor means). Simulation handles designs that no
#' formula covers.
#'
#' # Problems
#'
#' ## Problem 1: The 16/d^2 rule
#'
#' **Your task.** Use the rule to find $n$ per group for $d = 1$ and $d = 2$, then
#' check the exact power at that $n$ with `power_exact` / `power.t.test`.
#'
#' **What you should see.** 16 and 4 per group, with exact power a little below
#' 80% (the rule is slightly optimistic at small $n$).

#+ problem1
exercise({
  for (d in c(1, 2)) {
    n <- ceiling(16 / d^.___)
    cat(sprintf("d = %.0f: n = %d per group, exact power %.3f\n", d, n, power.t.test(n = .___, delta = d)$power))
  }
})
## SOLUTION (uncomment to check)
# for (d in c(1, 2)) {
#   n <- ceiling(16 / d^2)
#   cat(sprintf("d = %.0f: n = %d per group, exact power %.3f\n", d, n, power.t.test(n = n, delta = d)$power))
# }

#' **Explanation.** The rule uses the [normal distribution](../../../glossary.md#normal-distribution); with few samples the
#' t distribution's heavier tails cost a little power, so add one or two.
#'
#' ## Problem 2: Simulated power versus cells
#'
#' **Your task.** With 4 donors per group, compute simulated power for 10, 50 and
#' 500 cells per donor.
#'
#' **What you should see.** Power barely changes with cells: the donor variance
#' dominates.

#+ problem2
exercise({
  show_table(data.frame(cells_per_donor = c(10, 50, 500), power = sapply(c(10, 50, .___), function(m) sim_power(4, m, 0.5, B = 500))))
})
## SOLUTION (uncomment to check)
# show_table(data.frame(cells_per_donor = c(10, 50, 500), power = sapply(c(10, 50, 500), function(m) sim_power(4, m, 0.5, B = 500))))

#' **Explanation.** As eq. (1.5) predicts, more cells shrink only the within-donor
#' term.
#'
#' ## What to take away
#'
#' 1. $n \approx 16/d^2$ per group for 80% power; small studies see only huge effects.
#' 2. Observed power restates the p-value.
#' 3. Pairing divides the needed $n$ by $1/(1-r)$; clustering multiplies it by
#'    the [design effect](../../../glossary.md#design-effect).
#' 4. Optimise cells per donor with eq. (9.7); depth plateaus, replicates do not.
#' 5. Simulate power for anything non-standard.
#'
#' **Next:** [Module 10](10_correlation_and_dependence.nb.html).
