#' ---
#' title: "Module 32 - Causal inference for observational bioinformatics"
#' output: html_notebook
#' ---
#'

#' # Module 32: Causal inference for observational bioinformatics
#'
#' **Curriculum link:** `stats.md` -> Topic 32, equations (32.1)-(32.8)
#' ([Topic 32](../../../stats.md#topic-32-causal-inference-for-observational-bioinformatics))
#' **Assumes:** `01`, `11`, `13`.
#'
#' **Next:** [Module 33 Bayesian reasoning and shrinkage](33_bayesian_and_shrinkage.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [confounder](../../../glossary.md#confounder), [mediator](../../../glossary.md#mediator), [collider](../../../glossary.md#collider): when to adjust | simulating from a causal diagram; regression with and without a [covariate](../../../glossary.md#covariate) |
#' | selection on a collider | boolean filtering of a data frame |
#' | ATE and ATT, eq. (32.1); standardisation, eq. (32.2)-(32.2a) | predicting under a counterfactual treatment |
#' | [propensity score](../../../glossary.md#propensity-score), IPTW and AIPW, eq. (32.3)-(32.5) | [logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio); weighted means |
#' | overlap and balance diagnostics | mirrored [histograms](../../../glossary.md#histogram); standardised mean differences |
#' | mediation, eq. (32.6)-(32.7); [E-value](../../../glossary.md#e-value-sensitivity-analysis), eq. (32.8) | products of coefficients |
#'
#' The story: in observational data, "treated" and "untreated" samples differ in
#' more than the treatment. Which variables to adjust for is decided by the causal
#' structure, not by the data or by [p-values](../../../glossary.md#p-value).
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

course_setup("32_causal_inference")
set.seed(32)

#' ## 1. Three elementary structures
#'
#' A causal diagram (DAG) draws an arrow from cause to effect. With exposure $A$,
#' outcome $Y$ and a third variable:
#'
#' - **confounder** $Z$: $A \leftarrow Z \rightarrow Y$. Adjust for it.
#' - **mediator** $M$: $A \rightarrow M \rightarrow Y$. Do not adjust if you want the total effect.
#' - **collider** $C$: $A \rightarrow C \leftarrow Y$. Never adjust (or select) on it.
#'
#' **What this cell does.** Draws the three diagrams. **Output:** a figure.

#+ dags
dag <- function(title, pos, edges) {
  plot(NA, xlim = c(-0.3, 1.3), ylim = c(-0.4, 1.3), axes = FALSE, xlab = "", ylab = "", main = title, asp = 1)
  for (e in edges) {
    p0 <- pos[[e[1]]]; p1 <- pos[[e[2]]]; u <- (p1 - p0) / sqrt(sum((p1 - p0)^2)) * 0.17
    arrows(p0[1] + u[1], p0[2] + u[2], p1[1] - u[1], p1[2] - u[2], length = 0.1, lwd = 1.5)
  }
  for (k in names(pos)) {
    symbols(pos[[k]][1], pos[[k]][2], circles = 0.13, inches = FALSE, add = TRUE, bg = "white",
            fg = if (k %in% c("A", "Y")) COL["blue"] else COL["orange"])
    text(pos[[k]][1], pos[[k]][2], k, cex = 1.3)
  }
}
show_plot("dags", function() {
  par(mfrow = c(1, 3))
  dag("Confounder: adjust", list(A = c(0, 0), Y = c(1, 0), Z = c(0.5, 0.9)), list(c("Z", "A"), c("Z", "Y"), c("A", "Y")))
  dag("Mediator: do not adjust\n(for the total effect)", list(A = c(0, 0), Y = c(1, 0), M = c(0.5, 0.9)), list(c("A", "M"), c("M", "Y"), c("A", "Y")))
  dag("Collider: never adjust", list(A = c(0, 0), Y = c(1, 0), C = c(0.5, 0.9)), list(c("A", "C"), c("Y", "C"), c("A", "Y")))
}, width = 10, height = 3.4)

#' **What this cell does.** Simulates 5,000 samples from each diagram with a
#' direct effect of $A$ on $Y$ of 1 (the mediator adds an indirect effect of 1,
#' so its total effect is 2). Fits $Y \sim A$ and $Y \sim A + \text{third}$ and
#' plots the coefficient of $A$. **Output:** a table and a figure.

#+ adjust
N <- 5000; e <- function() rnorm(N)
Z <- e(); A <- Z + e(); Y <- 1 * A + 2 * Z + e()              # confounder
r_conf <- c(1, coef(lm(Y ~ A))["A"], coef(lm(Y ~ A + Z))["A"])
A <- e(); M <- A + e(); Y <- 1 * A + 1 * M + e()              # mediator: total effect 2
r_med <- c(2, coef(lm(Y ~ A))["A"], coef(lm(Y ~ A + M))["A"])
A <- e(); Y <- 1 * A + e(); C <- A + Y + e()                  # collider
r_col <- c(1, coef(lm(Y ~ A))["A"], coef(lm(Y ~ A + C))["A"])
tab <- rbind("confounder Z" = r_conf, "mediator M" = r_med, "collider C" = r_col)
colnames(tab) <- c("true total effect", "Y ~ A", "Y ~ A + third")
show_table(tab)
show_plot("adjust_or_not", function() {
  par(mar = c(4.5, 8, 3, 1))
  plot(NA, xlim = range(tab), ylim = c(3.5, 0.5), yaxt = "n", ylab = "", xlab = "estimated effect of A (bar = truth)",
       main = "Adjusting helps, hurts or changes the question")
  axis(2, at = 1:3, labels = rownames(tab), las = 1)
  points(tab[, 1], 1:3, pch = "|", cex = 2.5)
  points(tab[, 2], 1:3 - 0.12, pch = 19, col = COL["blue"]); points(tab[, 3], 1:3 + 0.12, pch = 15, col = COL["red"])
  legend("bottomright", c("Y ~ A", "Y ~ A + third"), pch = c(19, 15), col = COL[c("blue", "red")], bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)

#' **What you see.** Confounder: unadjusted is [biased](../../../glossary.md#bias) (about 2), adjusted is 1.
#' Mediator: unadjusted gives the total effect 2; adjusting gives the direct
#' effect 1, a different question. Collider: unadjusted is right (1); adjusting
#' for $C$ creates bias (here it wipes out the effect: about 0). The same regression
#' command gives the right or wrong answer depending on the diagram.
#'
#' ## 2. Selecting samples on a collider
#'
#' Selection is conditioning. If samples enter a study (or pass QC) because of
#' two causes, those causes become associated among the selected.
#'
#' **What this cell does.** Two independent traits, "disease severity" and "RNA
#' quality", both raise the chance a biopsy is sequenced (their sum above a
#' threshold). Plots all samples and the selected ones, with [correlations](../../../glossary.md#correlation).
#' **Output:** a figure.

#+ selection
sev <- rnorm(2000); qual <- rnorm(2000)
keep <- sev + qual + rnorm(2000, 0, 0.5) > 1.2
show_plot("collider_selection", function() {
  plot(sev[!keep], qual[!keep], pch = 19, cex = 0.4, col = adjustcolor(COL["grey"], 0.4), xlim = range(sev), ylim = range(qual),
       xlab = "disease severity", ylab = "RNA quality", main = "Selection creates a correlation that is not there")
  points(sev[keep], qual[keep], pch = 19, cex = 0.5, col = COL["red"])
  legend("bottomleft", c(sprintf("not sequenced (r = %.2f overall)", cor(sev, qual)), sprintf("sequenced (r = %.2f)", cor(sev[keep], qual[keep]))),
         pch = 19, col = COL[c("grey", "red")], bty = "n", cex = 0.8)
}, width = 5.5, height = 4.4)

#' **What you see.** Overall the traits are unrelated; among sequenced samples
#' they are negatively correlated, so "severe cases have worse RNA" would be a
#' selection artefact.
#'
#' ## 3. Estimating an average treatment effect
#'
#' With potential outcomes $Y(1)$, $Y(0)$ (eq. (1.1)), the [estimands](../../../glossary.md#estimand) are
#' (eq. (32.1)) $\mathrm{ATE} = \mathbb E[Y(1)-Y(0)]$ over everyone and
#' $\mathrm{ATT} = \mathbb E[Y(1)-Y(0)\mid A=1]$ over the treated. Given the
#' confounders $\mathbf Z$, three [estimators](../../../glossary.md#estimator):
#'
#' **Standardisation (g-formula, eq. (32.2a)).**
#' $\mathbb E[Y(a)] = \sum_{\mathbf z}\mathbb E[Y\mid A=a,\mathbf Z=\mathbf z]\Pr(\mathbf Z=\mathbf z)$:
#' fit an outcome model, predict every sample under $a = 1$ and under $a = 0$,
#' average the difference.
#'
#' **IPTW (eq. (32.3)-(32.4)).** The propensity score is
#' $e(\mathbf Z) = \Pr(A=1\mid\mathbf Z)$. Weight each sample by
#' $w_i = A_i/\hat e_i + (1-A_i)/(1-\hat e_i)$ and compute
#' $\widehat{\mathrm{ATE}} = \frac1n\sum_i w_i(2A_i-1)Y_i$, where $A_i \in \{0,1\}$
#' and $\hat e_i$ is the fitted propensity.
#'
#' **AIPW (eq. (32.5)).** Adds the IPTW-weighted [residuals](../../../glossary.md#residual) to the standardisation
#' estimate, with $\hat m_a(\mathbf Z)$ the outcome model's prediction under
#' treatment $a$; it is consistent if *either* model is right.
#'
#' **What this cell does.** Simulates 2,000 patients where older patients and
#' smokers are more often treated and also have worse outcomes; the true ATE is
#' 2. Fits the propensity model (logistic regression) and the outcome model
#' ([linear regression](../../../glossary.md#linear-regression)); computes the naive difference and the three estimators.
#' **Output:** a table and a figure.

#+ ate
n <- 2000
age <- rnorm(n, 50, 10); smoke <- rbinom(n, 1, 0.3)
A <- rbinom(n, 1, plogis(-0.5 + 0.08 * (age - 50) + 1.0 * smoke))
Y <- 2 * A + 0.1 * (age - 50) + 1.5 * smoke + rnorm(n)                 # true ATE = 2
e_hat <- fitted(glm(A ~ age + smoke, family = binomial))                # (32.3)
out <- lm(Y ~ age + smoke + A)                                          # outcome model
m1 <- predict(out, data.frame(age, smoke, A = 1)); m0 <- predict(out, data.frame(age, smoke, A = 0))
w <- A / e_hat + (1 - A) / (1 - e_hat)
est <- c("naive difference" = mean(Y[A == 1]) - mean(Y[A == 0]),
         "standardisation (32.2a)" = mean(m1 - m0),
         "IPTW (32.4)" = mean(w * (2 * A - 1) * Y),
         "AIPW (32.5)" = mean(m1 - m0 + A * (Y - m1) / e_hat - (1 - A) * (Y - m0) / (1 - e_hat)))
show_table(data.frame(estimate = est))
show_plot("ate_estimates", function() {
  par(mar = c(4.5, 11, 3, 1))
  barplot(rev(est), horiz = TRUE, las = 1, col = rev(COL[c("red", "blue", "blue", "blue")]),
          xlab = "estimated ATE (dashed = truth 2)", main = "Adjusting for the confounders recovers the effect")
  abline(v = 2, lty = 2)
}, width = 6.5, height = 3.2)

#' **What you see.** The naive difference is inflated because treated patients
#' are older and smoke more; all three adjusted estimators are close to 2. They
#' agree here because both models are correctly specified; AIPW's advantage shows
#' when one of them is wrong.
#'
#' ## 4. Overlap and balance
#'
#' IPTW needs **positivity**: every kind of patient could have received either
#' treatment. Check it by plotting the propensity distributions by arm. Check
#' **balance** with the standardised mean difference of each covariate,
#' $\mathrm{SMD} = (\bar z_1 - \bar z_0)/\sqrt{(s_1^2 + s_0^2)/2}$, where
#' $\bar z_a$ and $s_a^2$ are the (weighted) mean and [variance](../../../glossary.md#variance) in arm $a$; aim for
#' $|\mathrm{SMD}| < 0.1$. Do not use p-values for balance; they depend on $n$.
#'
#' **What this cell does.** Mirrored histograms of $\hat e$ by arm, and SMDs
#' before and after weighting (a "Love plot"). **Output:** a two-panel figure.

#+ balance
smd <- function(z, A, w = rep(1, length(z))) {
  mu <- c(weighted.mean(z[A == 1], w[A == 1]), weighted.mean(z[A == 0], w[A == 0]))
  v <- c(weighted.mean((z[A == 1] - mu[1])^2, w[A == 1]), weighted.mean((z[A == 0] - mu[2])^2, w[A == 0]))
  (mu[1] - mu[2]) / sqrt(sum(v) / 2)
}
bal <- data.frame(before = c(smd(age, A), smd(smoke, A)), after_IPTW = c(smd(age, A, w), smd(smoke, A, w)), row.names = c("age", "smoke"))
show_plot("overlap_balance", function() {
  par(mfrow = c(1, 2))
  br <- seq(0, 1, length.out = 31)
  h1 <- hist(e_hat[A == 1], br, plot = FALSE); h0 <- hist(e_hat[A == 0], br, plot = FALSE)
  plot(NA, xlim = c(0, 1), ylim = c(-max(h0$counts), max(h1$counts)), xlab = "estimated propensity score", ylab = "count",
       main = "Overlap: both arms span the same range")
  rect(br[-31], 0, br[-1], h1$counts, col = COL["red"], border = "white")
  rect(br[-31], 0, br[-1], -h0$counts, col = COL["blue"], border = "white")
  legend("topright", c("treated", "control (drawn downwards)"), fill = COL[c("red", "blue")], bty = "n", cex = 0.8)
  plot(NA, xlim = range(c(unlist(bal), -0.15, 0.15)), ylim = c(0.4, 2.6), yaxt = "n", ylab = "",
       xlab = "standardised mean difference", main = "Balance (Love plot)")
  axis(2, at = 1:2, labels = rownames(bal), las = 1)
  segments(bal$before, 1:2, bal$after_IPTW, 1:2, col = COL["grey"])
  points(bal$before, 1:2, pch = 19, col = COL["red"]); points(bal$after_IPTW, 1:2, pch = 15, col = COL["blue"])
  abline(v = c(-0.1, 0.1), lty = 2, col = COL["grey"])
  legend("topright", c("before", "after IPTW"), pch = c(19, 15), col = COL[c("red", "blue")], bty = "n", cex = 0.8)
}, width = 10, height = 4)
show_table(bal)

#' **What you see.** The arms overlap (no propensities piled at 0 or 1), and
#' weighting shrinks both SMDs from well above 0.1 to about 0. If one arm had
#' propensities near 0 or 1, weights would explode; restrict to the region of
#' common support rather than extrapolate.
#'
#' ## 5. Mediation: splitting a total effect
#'
#' The total effect splits into a natural direct and indirect effect
#' (eq. (32.6)-(32.7)): $\mathrm{TE} = \mathrm{NDE} + \mathrm{NIE}$, with
#' $\mathrm{NIE} = \mathbb E[Y(1, M(1))] - \mathbb E[Y(1, M(0))]$, where
#' $Y(a, m)$ is the outcome under exposure $a$ with the mediator set to $m$, and
#' $M(a)$ is the mediator value under exposure $a$. In linear models without
#' [interaction](../../../glossary.md#interaction), with $M = \alpha_0 + a A$ and $Y = \beta_0 + c' A + b M$, this
#' gives $\mathrm{NIE} = a\,b$ and $\mathrm{NDE} = c'$ (the "product of
#' coefficients").
#'
#' **What this cell does.** Simulates methylation exposure $A$ acting on
#' expression $Y$ directly ($c' = 1$) and through cell composition $M$ ($a = 0.8$,
#' $b = 1.5$, so NIE = 1.2, TE = 2.2); estimates each piece by two regressions.
#' **Output:** a stacked bar figure.

#+ mediation
A5 <- rbinom(n, 1, 0.5); M5 <- 0.8 * A5 + rnorm(n); Y5 <- 1.0 * A5 + 1.5 * M5 + rnorm(n)
a_hat <- coef(lm(M5 ~ A5))["A5"]
cb <- coef(lm(Y5 ~ A5 + M5)); c_hat <- cb["A5"]; b_hat <- cb["M5"]
te_hat <- coef(lm(Y5 ~ A5))["A5"]
show_plot("mediation", function() {
  barplot(cbind(truth = c(1, 1.2), estimated = c(c_hat, a_hat * b_hat)), col = COL[c("blue", "orange")], ylim = c(0, 3.2),
          ylab = "effect on Y", main = "TE = NDE + NIE (32.6)", xlim = c(0, 2.6), width = 0.9)
  abline(h = te_hat, lty = 2)
  legend("topleft", c("NDE (direct)", "NIE (through M)", sprintf("TE from Y ~ A = %.2f", te_hat)),
         fill = c(COL[c("blue", "orange")], NA), border = c("black", "black", NA), lty = c(NA, NA, 2), bty = "n", cex = 0.8)
}, width = 5.5, height = 3.8)
cat(sprintf("a = %.2f, b = %.2f, NIE = ab = %.2f, NDE = %.2f, sum = %.2f\n", a_hat, b_hat, a_hat * b_hat, c_hat, a_hat * b_hat + c_hat))

#' **What you see.** The two pieces stack up to the total effect from $Y \sim A$.
#' This decomposition is causal only if there is no unmeasured confounding of
#' $A$-$Y$, $A$-$M$ **and** $M$-$Y$, a strong assumption in omics.
#'
#' ## 6. Sensitivity to unmeasured confounding: the E-value
#'
#' The E-value (eq. (32.8)) is the minimum risk ratio that an unmeasured
#' confounder would need with both exposure and outcome to explain away an
#' observed risk ratio $\mathrm{RR} > 1$:
#'
#' $$\text{E-value} = \mathrm{RR} + \sqrt{\mathrm{RR}(\mathrm{RR}-1)}$$
#'
#' For a protective $\mathrm{RR} < 1$, use $1/\mathrm{RR}$ first.
#'
#' **What this cell does.** Plots the E-value against the observed RR.
#' **Output:** a figure.

#+ evalue
rr <- seq(1, 5, length.out = 200); ev <- rr + sqrt(rr * (rr - 1))
show_plot("evalue", function() {
  plot(rr, ev, type = "l", lwd = 2, col = COL["purple"], xlab = "observed risk ratio", ylab = "E-value (32.8)",
       main = "A confounder must be stronger than the effect itself")
  lines(rr, rr, lty = 3, col = COL["grey"]); points(2, 2 + sqrt(2), pch = 19, col = COL["red"])
  arrows(2.5, 2.5, 2.05, 3.35, length = 0.08); text(2.55, 2.4, "RR 2 -> E-value 3.41", adj = 0, cex = 0.85)
  legend("topleft", "E-value = RR", lty = 3, col = COL["grey"], bty = "n", cex = 0.8)
}, width = 5.5, height = 3.8)

#' **What you see.** The E-value always exceeds the RR: explaining away an
#' RR of 2 needs a confounder associated with both exposure and outcome by a
#' risk ratio of at least 3.41.
#'
#' # Problems
#'
#' ## Problem 1: E-values
#'
#' **Your task.** Compute the E-value for an observed RR of 2 and for a
#' protective RR of 0.5.
#'
#' **What you should see.** Both 3.41.

#+ problem1
exercise({
  e_value <- function(RR) {
    if (RR < 1) RR <- 1 / RR                     # protective effects: invert first
    RR + sqrt(RR * (.___ - 1))
  }
  cat(sprintf("E-value(2) = %.2f;  E-value(0.5) = %.2f\n", e_value(2), e_value(0.5)))
})
## SOLUTION (uncomment to check)
# e_value <- function(RR) {
#   if (RR < 1) RR <- 1 / RR                     # protective effects: invert first
#   RR + sqrt(RR * (RR - 1))
# }
# cat(sprintf("E-value(2) = %.2f;  E-value(0.5) = %.2f\n", e_value(2), e_value(0.5)))

#' **Explanation.** A halving of risk is as hard to explain away as a doubling.
#'
#' ## Problem 2: IPTW by hand
#'
#' **Your task.** Six patients with treatment $A$, fitted propensity $\hat e$ and
#' outcome $Y$ are below. Compute the weights $w_i$ and the IPTW estimate
#' (eq. (32.4)).
#'
#' **What you should see.** Weights 5, 2, 2, 5, 1.25, 1.25 and ATE = 3.375.

#+ problem2
A6 <- c(1, 1, 0, 0, 1, 0); e6 <- c(0.2, 0.5, 0.5, 0.8, 0.8, 0.2); Y6 <- c(5, 4, 2, 3, 6, 1)
exercise({
  w6 <- A6 / e6 + (1 - A6) / (1 - .___)
  cat("weights:", w6, "\n")
  check(mean(w6 * (2 * A6 - 1) * Y6), 3.375, what = "IPTW ATE")
})
## SOLUTION (uncomment to check)
# w6 <- A6 / e6 + (1 - A6) / (1 - e6)
# cat("weights:", w6, "\n")
# check(mean(w6 * (2 * A6 - 1) * Y6), 3.375, what = "IPTW ATE")

#' **Explanation.** A treated patient with $\hat e = 0.2$ is unusual for its
#' covariates, so it stands in for five similar patients; a control with
#' $\hat e = 0.8$ likewise counts five times.
#'
#' ## Problem 3: Is age balanced?
#'
#' **Your task.** Using the section 3 data, compute the unweighted SMD of age by
#' hand from the two group means and variances, and compare with `smd(age, A)`.
#'
#' **What you should see.** The same number (about 0.75): age is badly imbalanced
#' before weighting.

#+ problem3
exercise({
  m_t <- mean(age[A == 1]); m_c <- mean(age[A == 0])
  v_t <- mean((age[A == 1] - m_t)^2); v_c <- mean((age[A == 0] - m_c)^2)   # divisor n, as in smd()
  my_smd <- (m_t - m_c) / sqrt((v_t + .___) / 2)
  check(my_smd, smd(age, A), what = "SMD of age")
})
## SOLUTION (uncomment to check)
# m_t <- mean(age[A == 1]); m_c <- mean(age[A == 0])
# v_t <- mean((age[A == 1] - m_t)^2); v_c <- mean((age[A == 0] - m_c)^2)   # divisor n, as in smd()
# my_smd <- (m_t - m_c) / sqrt((v_t + v_c) / 2)
# check(my_smd, smd(age, A), what = "SMD of age")

#' **Explanation.** An SMD of 0.75 means the treated are three quarters of a
#' [standard deviation](../../../glossary.md#standard-deviation) older on average: far above the 0.1 target. The SMD, unlike a
#' p-value, does not change with the sample size.
#'
#' ## What to take away
#'
#' 1. Draw the causal diagram first; it decides what to adjust for.
#' 2. Adjust for confounders; not for mediators (if you want the total effect);
#'    never for colliders, and beware of selecting samples on one.
#' 3. Standardisation, IPTW and AIPW estimate the same ATE under different
#'    modelling assumptions; AIPW is doubly robust.
#' 4. Check overlap and balance (SMD < 0.1), not p-values.
#' 5. Report an E-value for sensitivity to unmeasured confounding.
#'
#' **Next:** [Module 33](33_bayesian_and_shrinkage.nb.html).
