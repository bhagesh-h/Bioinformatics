#' ---
#' title: "Applied 45 - Longitudinal and time-varying causal inference"
#' output: html_notebook
#' ---
#'

#' # Applied 45: Longitudinal and time-varying causal inference
#'
#' **Curriculum link:** `stats.md` -> Topic 45, equations (45.1)-(45.4)
#' ([Topic 45](../../../stats.md#topic-45-longitudinal-and-time-varying-causal-inference))
#' **Core modules used:** 14 (repeated measures), 28a (survival), 32 (IPTW), 28b ([immortal time](../../../glossary.md#selection-bias-and-immortal-time))
#'
#' **Next:** [Applied 46 Model interpretation](46_interpretation_and_foundation_models.nb.html).
#'
#' **The question.** Treatment is given in two rounds. A biomarker measured
#' between them is changed by the first treatment and drives the decision about
#' the second. What is the effect of treatment on the outcome?
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | time-varying [confounding](../../../glossary.md#confounder), eq. (45.1) | simulating a treatment history |
#' | why regression with or without the biomarker fails | two regressions, two different biases |
#' | marginal structural models with stabilised weights, eq. (45.2)-(45.3) | logistic models for treatment; weighted [least squares](../../../glossary.md#least-squares) |
#' | weight diagnostics and positivity | effective sample size; truncation |
#' | multi-state transition intensities, eq. (45.4) | (described) |
#'
#' **Where this fits.** Module 32's causal tools assumed a single treatment
#' decision. Here treatment and confounders change over time (Module 28a),
#' which needs the g-methods of this module.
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

course_setup("45_longitudinal_causal")
set.seed(45)

#' ## 1. The structure that breaks ordinary adjustment
#'
#' Eq. (45.1): $A_0 \to L_1 \to A_1 \to Y$, $L_1 \to Y$, $A_0 \to Y$, where
#' $A_0$ and $A_1$ are the two treatments, $L_1$ the biomarker in between and
#' $Y$ the outcome. $L_1$ is a **[mediator](../../../glossary.md#mediator)** of $A_0$'s effect and a
#' **confounder** of $A_1$'s effect at the same time.
#'
#' **What this cell does.** Draws the diagram, then simulates 5,000 patients:
#' $A_0$ random; $L_1 = 0.8A_0 + \text{noise}$; $A_1$ more likely when $L_1$ is
#' high; $Y = 0.2A_0 + 1.0A_1 + 1.0L_1 + \text{noise}$. Each treatment's total
#' effect on $Y$ is therefore 1.0 ($0.2 + 0.8\times1.0$ for $A_0$).
#' **Output:** a figure.

#+ simulate
pos <- list(A0 = c(0, 0), L1 = c(1, 1), A1 = c(2, 0), Y = c(3, 1))
edges <- list(c("A0", "L1"), c("L1", "A1"), c("A1", "Y"), c("L1", "Y"), c("A0", "A1"), c("A0", "Y"))
show_plot("dag", function() {
  par(mar = c(0, 0, 2, 0))
  plot(NA, xlim = c(-0.4, 3.4), ylim = c(-0.9, 1.5), axes = FALSE, xlab = "", ylab = "", main = "L1 is both mediator (of A0) and confounder (of A1)", asp = 1)
  for (e in edges) { p0 <- pos[[e[1]]]; p1 <- pos[[e[2]]]; u <- (p1 - p0) / sqrt(sum((p1 - p0)^2)) * 0.2
    if (identical(e, c("A0", "Y"))) { xs <- seq(0, 3, length.out = 50); lines(xs, -0.45 * sin(pi * xs / 3) + xs / 3, lwd = 1.4); arrows(2.9, 0.95, 3, 1, length = 0.08) }
    else arrows(p0[1] + u[1], p0[2] + u[2], p1[1] - u[1], p1[2] - u[2], length = 0.08, lwd = 1.4) }
  for (k in names(pos)) { symbols(pos[[k]][1], pos[[k]][2], circles = 0.17, inches = FALSE, add = TRUE, bg = "white",
                                  fg = if (k == "L1") COL["orange"] else COL["blue"]); text(pos[[k]][1], pos[[k]][2], k, cex = 1.1) }
}, width = 6.5, height = 3)
n <- 5000
simulate <- function(n_, conf = 1, u_strength = 0) {
  A0 <- rbinom(n_, 1, 0.5); L1 <- 0.8 * A0 + rnorm(n_); U <- rnorm(n_)
  A1 <- rbinom(n_, 1, plogis(-0.4 + conf * L1 + u_strength * U))
  Y <- 0.2 * A0 + 1.0 * A1 + 1.0 * L1 + u_strength * U + rnorm(n_)
  data.frame(A0, L1, A1, Y)
}
d <- simulate(n)

#' ## 2. Why no single regression works
#'
#' **What this cell does.** Fits $Y \sim A_0 + A_1$ and
#' $Y \sim A_0 + A_1 + L_1$ and compares both coefficients with the truth
#' (1.0 each). **Output:** a table.

#+ regressions
fits <- rbind("Y ~ A0 + A1 (ignore L1)" = coef(lm(Y ~ A0 + A1, d))[2:3], "Y ~ A0 + A1 + L1 (adjust)" = coef(lm(Y ~ A0 + A1 + L1, d))[2:3])
colnames(fits) <- c("effect of A0 (truth 1.0)", "effect of A1 (truth 1.0)")
show_table(fits)

#' **What you see.** Ignoring $L_1$ overstates $A_1$ (patients with high $L_1$
#' get $A_1$ and have high $Y$ anyway) and also distorts $A_0$. Adjusting for
#' $L_1$ fixes $A_1$ but blocks the part of $A_0$'s effect that runs through
#' $L_1$, leaving only its direct 0.2. Both answers are wrong, in different
#' directions.
#'

#' **What this cell does.** Draws the two regression estimates of each
#' treatment effect next to the truth (1.0). **Output:** a figure.

#+ fig_two_regressions
show_plot("two_regressions", function() {
  barplot(fits, beside = TRUE, col = COL[c("orange", "purple")], names.arg = c("effect of A0", "effect of A1"), ylab = "estimate",
          main = "Each regression gets one effect wrong", ylim = c(0, max(fits, 1.2) * 1.1))
  abline(h = 1, lty = 2)
  legend("topright", c(rownames(fits), "truth"), fill = c(COL[c("orange", "purple")], NA), border = c("black", "black", NA), lty = c(NA, NA, 2), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.4)

#' **What you see.** Ignoring $L_1$ biases the effect of $A_1$ upwards;
#' adjusting for $L_1$ cuts the effect of $A_0$ down to its direct part (0.2).
#' No single regression gets both right.
#'
#' ## 3. A marginal structural model fitted by weighting
#'
#' The MSM (eq. (45.2)) models the counterfactual mean under a treatment
#' history $\bar a = (a_0, a_1)$: $\mathbb E[Y^{\bar a}] = \beta_0 + \beta_1\operatorname{cum}(\bar a)$,
#' where $\operatorname{cum}(\bar a) = a_0 + a_1$. It is fitted by weighting
#' each patient with the stabilised weight (eq. (45.3))
#'
#' $$SW_i = \prod_{t=0}^{T}\frac{\Pr(A_t = a_{it}\mid\bar A_{t-1})}{\Pr(A_t = a_{it}\mid\bar A_{t-1},\bar L_t)}$$
#'
#' where $a_{it}$ is the treatment patient $i$ actually received at time $t$,
#' $\bar A_{t-1}$ the earlier treatments and $\bar L_t$ the confounder history.
#' Here $A_0$ is [randomised](../../../glossary.md#randomisation), so only the $t = 1$ factor matters. The weighting
#' removes the $L_1 \to A_1$ arrow without conditioning on $L_1$.
#'
#' **What this cell does.** Fits the two logistic models for $A_1$, forms the
#' weights, fits weighted least squares of $Y$ on $A_0$ and $A_1$, and compares
#' all three approaches. **Output:** a figure.

#+ msm
sw_weights <- function(dd) {
  num <- fitted(glm(A1 ~ A0, binomial, dd)); den <- fitted(glm(A1 ~ A0 + L1, binomial, dd))
  ifelse(dd$A1 == 1, num / den, (1 - num) / (1 - den))                        # (45.3), t = 1 factor
}
msm <- function(dd) { w <- sw_weights(dd); list(est = coef(lm(Y ~ A0 + A1, dd, weights = w))[2:3], w = w) }
m_ <- msm(d); w <- m_$w
tab <- rbind(fits, "MSM with stabilised weights" = m_$est)
show_plot("msm", function() {
  par(mar = c(4.5, 13, 3, 1)); yy <- 3:1
  plot(tab[, 1], yy + 0.1, pch = 19, col = COL["blue"], xlim = range(c(tab, 1)), ylim = c(0.5, 3.5), yaxt = "n", ylab = "",
       xlab = "estimated effect (truth 1.0 for both)", main = "Only the weighted MSM recovers both effects")
  points(tab[, 2], yy - 0.1, pch = 15, col = COL["red"]); axis(2, at = yy, labels = rownames(tab), las = 1, cex.axis = 0.8); abline(v = 1, lty = 2)
  legend("topright", c("effect of A0", "effect of A1"), pch = c(19, 15), col = COL[c("blue", "red")], bty = "n", cex = 0.8)
}, width = 7, height = 3.6)

#' **What you see.** The MSM estimates both effects near 1.0: weighting built a
#' pseudo-population in which $L_1$ no longer predicts $A_1$, so $A_1$ is
#' unconfounded while $L_1$'s role as a mediator of $A_0$ is untouched.
#'
#' ## 4. The weights are the weak point
#'
#' Weights multiply over time and explode when some patients were very unlikely
#' to receive the treatment they got (near-violations of **positivity**). The
#' effective sample size $(\sum w_i)^2/\sum w_i^2$ shows how much information
#' survives.
#'
#' **What this cell does.** Increases how strongly $L_1$ drives $A_1$ and, 200
#' times each, fits the MSM with and without truncating weights at their 1st and
#' 99th percentiles; plots the spread of the $A_1$ estimate and the effective
#' sample size. **Output:** a two-panel figure.

#+ weights
confs <- c(0.5, 1, 2, 3, 4)
res <- t(sapply(confs, function(c_) {
  r <- replicate(200, { dd <- simulate(1000, conf = c_); w_ <- sw_weights(dd); q <- quantile(w_, c(0.01, 0.99)); wt <- pmin(pmax(w_, q[1]), q[2])
    c(coef(lm(Y ~ A0 + A1, dd, weights = w_))[3], coef(lm(Y ~ A0 + A1, dd, weights = wt))[3], sum(w_)^2 / sum(w_^2)) })
  c(sd(r[1, ]), mean(r[1, ]) - 1, sd(r[2, ]), mean(r[2, ]) - 1, mean(r[3, ]))
}))
show_plot("weights", function() {
  par(mfrow = c(1, 2))
  plot(confs, res[, 1], type = "o", pch = 19, col = COL["red"], ylim = range(c(0, res[, 1], abs(res[, 4]))), xlab = "strength of L1 -> A1",
       ylab = "A1 estimate (n = 1,000)", main = "Stronger confounding, unstable weights")
  lines(confs, res[, 3], type = "o", pch = 15, col = COL["blue"]); lines(confs, abs(res[, 4]), type = "o", pch = 15, lty = 3, col = COL["blue"])
  legend("topleft", c("SD, raw weights", "SD, truncated 1%/99%", "|bias|, truncated"), col = COL[c("red", "blue", "blue")], pch = c(19, 15, 15),
         lty = c(1, 1, 3), bty = "n", cex = 0.8)
  plot(confs, res[, 5], type = "o", pch = 19, col = COL["purple"], xlab = "strength of L1 -> A1", ylab = "effective sample size (of 1,000)",
       main = "Information lost to weighting")
}, width = 10, height = 3.8)

#' **What you see.** As $L_1$ determines $A_1$ more strongly, some patients get
#' huge weights, the effective sample size collapses and the estimate becomes
#' unstable. Truncation reduces the [variance](../../../glossary.md#variance) but introduces [bias](../../../glossary.md#bias). Always report
#' the weight distribution and any truncation rule.
#'
#' ## 5. Multi-state models
#'
#' When patients move between states (healthy, relapse, death), the
#' transition intensity (eq. (45.4)) is
#' $\lambda_{gh}(t) = \lim_{\Delta\to0}\Pr(X_{t+\Delta} = h\mid X_t = g)/\Delta$,
#' the [hazard](../../../glossary.md#hazard-and-hazard-ratio) of moving from state $g$ to state $h$, with $X_t$ the state at
#' time $t$. [Competing risks](../../../glossary.md#competing-risks) (Topic 28) is the special case without recovery;
#' the Aalen-Johansen [estimator](../../../glossary.md#estimator) generalises [Kaplan-Meier](../../../glossary.md#kaplan-meier-curve). A [covariate](../../../glossary.md#covariate) that
#' changes state after baseline must enter as time-dependent (Applied 28b):
#' the same immortal-time logic applies.
#'

#' **What this cell does.** Draws a three-state model (healthy, relapse, death)
#' with the transition intensities $\lambda_{gh}$ on the arrows. **Output:** a
#' diagram.

#+ fig_multistate
show_plot("multistate", function() {
  par(mar = c(0, 0, 2, 0))
  plot(NA, xlim = c(-0.6, 2.6), ylim = c(-0.4, 1.4), axes = FALSE, xlab = "", ylab = "", main = "Multi-state model: a hazard for each arrow")
  bx <- list(healthy = c(0, 1), relapse = c(2, 1), death = c(1, 0))
  lab_xy <- list(c(1, 1.12), c(0.2, 0.45), c(1.8, 0.45))
  edges <- list(c("healthy", "relapse", "lambda_HR"), c("healthy", "death", "lambda_HD"), c("relapse", "death", "lambda_RD"))
  for (k in 1:3) { e <- edges[[k]]
    p0 <- bx[[e[1]]]; p1 <- bx[[e[2]]]; u <- (p1 - p0) / sqrt(sum((p1 - p0)^2)) * 0.35
    arrows(p0[1] + u[1], p0[2] + u[2], p1[1] - u[1], p1[2] - u[2], length = 0.1, lwd = 1.5)
    text(lab_xy[[k]][1], lab_xy[[k]][2], e[3], col = COL["red"], cex = 0.8) }
  for (k in names(bx)) { rect(bx[[k]][1] - 0.3, bx[[k]][2] - 0.12, bx[[k]][1] + 0.3, bx[[k]][2] + 0.12, col = "white", border = COL["blue"]); text(bx[[k]][1], bx[[k]][2], k) }
}, width = 6.5, height = 3.2)

#' **What you see.** Each arrow has its own hazard. Competing risks is the
#' special case with no way back and death blocking relapse; the Aalen-Johansen
#' estimator turns the hazards into probabilities of being in each state over
#' time.
#'
#' # Problems
#'
#' ## Problem 1: A stabilised weight by hand
#'
#' **Your task.** Given its $A_0$, a patient had probability 0.5 of receiving
#' $A_1$ without considering $L_1$, and 0.8 given its $L_1$. Compute its weight
#' if it received $A_1$, and if it did not (eq. (45.3)).
#'
#' **What you should see.** 0.625 and 2.5.

#+ problem1
exercise({
  p_num <- 0.5; p_den <- 0.8
  cat(sprintf("treated: SW = %.3f;  untreated: SW = %.2f\n", p_num / p_den, (1 - p_num) / (1 - .___)))
})
## SOLUTION (uncomment to check)
# p_num <- 0.5; p_den <- 0.8
# cat(sprintf("treated: SW = %.3f;  untreated: SW = %.2f\n", p_num / p_den, (1 - p_num) / (1 - p_den)))

#' **Explanation.** Untreated patients with a high $L_1$ are rare, so each
#' stands in for 2.5 similar patients.
#'
#' ## Problem 2: The total effect of the first treatment
#'
#' **Your task.** In the simulation $A_0$ affects $Y$ directly by 0.2 and
#' through $L_1$ by $0.8\times1.0$. Compute the total effect, and explain the
#' adjusted-regression estimate of section 2.
#'
#' **What you should see.** 1.0; adjusting for $L_1$ keeps only the direct 0.2.

#+ problem2
exercise({
  direct <- 0.2; a0_to_l1 <- 0.8; l1_to_y <- 1.0
  cat(sprintf("total effect of A0 = %.1f\n", direct + a0_to_l1 * .___))
})
## SOLUTION (uncomment to check)
# direct <- 0.2; a0_to_l1 <- 0.8; l1_to_y <- 1.0
# cat(sprintf("total effect of A0 = %.1f\n", direct + a0_to_l1 * l1_to_y))

#' **Explanation.** This is the product-of-coefficients decomposition of
#' Module 32 applied to the first treatment.
#'
#' ## Problem 3: Effective sample size
#'
#' **Your task.** Four patients have weights 1, 1, 1, 5. Compute
#' $(\sum w)^2/\sum w^2$.
#'
#' **What you should see.** 2.29: four patients carry the information of about
#' two.

#+ problem3
exercise({
  w3 <- c(1, 1, 1, 5)
  cat(sprintf("ESS = %.2f\n", sum(w3)^2 / sum(w3^.___)))
})
## SOLUTION (uncomment to check)
# w3 <- c(1, 1, 1, 5)
# cat(sprintf("ESS = %.2f\n", sum(w3)^2 / sum(w3^2)))

#' **Explanation.** One heavily weighted patient dominates; report the ESS with
#' any weighted analysis.
#'
#' ## What to take away
#'
#' 1. A covariate that is affected by earlier treatment and drives later
#'    treatment makes ordinary adjustment fail either way.
#' 2. Marginal structural models fitted by stabilised weights solve this
#'    structural problem (not unmeasured confounding).
#' 3. Report the weight distribution, effective sample size and truncation.
#' 4. Variables that change after baseline enter as time-dependent.
#'
#' **Next:** [Applied 46](46_interpretation_and_foundation_models.nb.html).
