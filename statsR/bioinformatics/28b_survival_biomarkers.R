#' ---
#' title: "Applied 28b - Survival analysis with molecular biomarkers"
#' output: html_notebook
#' ---
#'

#' # Applied 28b: Survival analysis with molecular biomarkers
#'
#' **Curriculum link:** `stats.md` -> Topic 28, equations (28.6)-(28.12)
#' ([Topic 28](../../../stats.md#topic-28-time-course-longitudinal-and-survival-data))
#' **Core modules used:** 28a (survival), 31 (validation), 32 ([bias](../../../glossary.md#bias)), 08 (multiplicity)
#'
#' **Next:** [Applied 29 Gene set enrichment](29_gene_set_enrichment.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | a TCGA-style cohort: tumour expression plus overall survival |
#' | **Assay** | gene expression (standardised log2 [CPM](../../../glossary.md#tpm-and-cpm)) + time to death with [censoring](../../../glossary.md#censoring) |
#' | **Key threats** | optimal cut-point bias, [overfitting](../../../glossary.md#overfitting), [immortal time](../../../glossary.md#selection-bias-and-immortal-time) |
#' | **Here** | 300 patients, 200 genes, one truly prognostic gene (HR 1.6 per SD) |
#'
#' **The question.** Which genes predict survival, and how well does a score
#' built from them predict for new patients?
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [Kaplan-Meier](../../../glossary.md#kaplan-meier-curve) with an at-risk table, eq. (28.6)-(28.7) | `survival::survfit` |
#' | gene-wise Cox screening, eq. (28.9)-(28.10) | `coxph` in a loop |
#' | the optimal cut-point trap | scanning [log-rank tests](../../../glossary.md#log-rank-test) |
#' | RMST, eq. (28.12); proportional [hazards](../../../glossary.md#hazard-and-hazard-ratio) check, eq. (28.11) | area under a step function |
#' | building and validating a risk score (C-index) | train/test split |
#' | immortal time bias and landmark analysis | time-dependent classification |
#'
#' **Where this fits.** The survival machinery of Module 28a meets high-
#' dimensional biomarkers: screening many genes, building and validating risk
#' scores (Module 31), and avoiding biases specific to time-to-event data.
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
suppressPackageStartupMessages(library(survival))

course_setup("28b_survival_biomarkers")
set.seed(282)

#' ## 1. A molecular survival cohort
#'
#' Proportional hazards (eq. (28.9)): $h_i(t) = h_0(t)\exp(\mathbf x_i^\top\boldsymbol\beta)$,
#' where $h_0$ is the baseline hazard and $\mathbf x_i$ patient $i$'s
#' [covariates](../../../glossary.md#covariate). We simulate exponential survival with gene 1 raising the hazard
#' by $\exp(0.47) = 1.6$ per SD, plus [uniform](../../../glossary.md#uniform-distribution) censoring.
#'
#' **What this cell does.** Simulates the cohort and draws Kaplan-Meier curves
#' (eq. (28.6), $\hat S(t) = \prod_{t_i\le t}(1 - d_i/n_i)$, with $d_i$ deaths
#' and $n_i$ at risk at time $t_i$) for thirds of gene 1, with the number at
#' risk below. **Output:** a figure.

#+ simulate
n <- 300; G <- 200
X <- matrix(rnorm(n * G), n)
T_event <- rexp(n, 0.15 * exp(0.47 * X[, 1])); C <- runif(n, 2, 10)
time <- pmin(T_event, C); event <- as.integer(T_event <= C)
cat(sprintf("%d deaths among %d patients\n", sum(event), n))
tert <- cut(X[, 1], quantile(X[, 1], c(0, 1 / 3, 2 / 3, 1)), labels = c("low", "middle", "high"), include.lowest = TRUE)
show_plot("km_gene1", function() {
  par(mar = c(8, 4.5, 3, 1)); cols <- COL[c("blue", "grey", "red")]
  plot(survfit(Surv(time, event) ~ tert), col = cols, lwd = 2, xlab = "", ylab = "survival probability", main = "Kaplan-Meier by thirds of gene 1 (time in years)")
  legend("topright", paste("gene 1", levels(tert)), col = cols, lwd = 2, bty = "n", cex = 0.8)
  ticks <- c(0, 2, 4, 6, 8); mtext("at risk:", side = 1, line = 3, adj = -0.08, cex = 0.7)
  for (k in 1:3) mtext(sapply(ticks, function(t_) sum(time[tert == levels(tert)[k]] >= t_)), side = 1, line = 3 + k, at = ticks, col = cols[k], cex = 0.7)
}, width = 7, height = 4.6)

#' **What you see.** Patients with high gene 1 die sooner. The at-risk numbers
#' show how quickly information thins out at later times: the right-hand end of
#' a KM curve rests on few patients.
#'
#' ## 2. Gene-wise Cox screening
#'
#' For each gene fit a Cox model (eq. (28.9)); $\hat\beta$ maximises the partial
#' [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) (eq. (28.10)), which compares each patient who dies with those
#' still at risk at that time. $\exp(\hat\beta)$ is the hazard ratio per SD.
#'
#' **What this cell does.** Fits 200 one-gene Cox models, applies [BH](../../../glossary.md#benjamini-hochberg), and plots
#' log hazard ratio against $-\log_{10} p$. **Output:** a figure.

#+ coxscreen
cox <- t(sapply(1:G, function(g) coef(summary(coxph(Surv(time, event) ~ X[, g])))[1, c(1, 5)]))
padj <- p.adjust(cox[, 2], "BH")
show_plot("cox_screen", function() {
  plot(cox[-1, 1], -log10(cox[-1, 2]), pch = 19, cex = 0.6, col = COL["grey"], xlim = range(cox[, 1]), ylim = c(0, max(-log10(cox[, 2]))),
       xlab = "log hazard ratio per SD", ylab = "-log10 p", main = sprintf("%d gene(s) at FDR 0.05", sum(padj < 0.05)))
  points(cox[1, 1], -log10(cox[1, 2]), pch = 19, cex = 1.5, col = COL["red"]); abline(h = -log10(0.05 / G), lty = 2, col = COL["blue"])
  legend("topleft", c("null genes", "gene 1 (true HR 1.6)", "Bonferroni 0.05"), col = c(COL["grey"], COL["red"], COL["blue"]),
         pch = c(19, 19, NA), lty = c(NA, NA, 2), bty = "n", cex = 0.8)
}, width = 6, height = 4.2)

#' **What you see.** Gene 1 stands far above the rest; the null genes form a
#' symmetric cloud near 0 with a few nominal [p-values](../../../glossary.md#p-value) below 0.05, as expected
#' among 199 null tests.
#'
#' ## 3. The optimal cut-point trap
#'
#' **What this cell does.** For each of 199 **null** genes, splits patients
#' into high and low at every 5th percentile from the 20th to the 80th, runs a
#' log-rank test at each, and keeps the smallest p-value (the "optimal"
#' cut-point). **Output:** a [histogram](../../../glossary.md#histogram) of those minimum p-values.

#+ cutpoint
cuts <- seq(20, 80, 5)
min_p <- function(x) min(sapply(cuts, function(c_) { hi <- x > quantile(x, c_ / 100)
  sd_ <- survdiff(Surv(time, event) ~ hi); pchisq(sd_$chisq, 1, lower.tail = FALSE) }))
minp <- sapply(2:G, function(g) min_p(X[, g]))
show_plot("cutpoint_trap", function() {
  hist(minp, breaks = seq(0, 1, 0.05), col = COL["red"], border = "white", xlab = "smallest log-rank p over 13 cut-points (null genes)", ylab = "genes",
       main = sprintf("%.0f%% of null genes 'significant' at 0.05", 100 * mean(minp < 0.05)))
  abline(h = (G - 1) / 20, lty = 2)
}, width = 6.5, height = 3.8)

#' **What you see.** Instead of a flat histogram, the minimum p-values pile up
#' near 0: several times the nominal 5% of null genes look prognostic. Keep the
#' biomarker continuous, or fix the cut-point in advance and validate it
#' elsewhere.
#'
#' ## 4. RMST and the proportional hazards check
#'
#' The restricted mean survival time (eq. (28.12)),
#' $\mathrm{RMST}(\tau) = \int_0^\tau S(t)\,dt$, is the average survival time up
#' to a horizon $\tau$: the area under the KM curve. It needs no proportional
#' hazards assumption and is in years, which patients understand. The PH
#' assumption itself is checked with scaled Schoenfeld [residuals](../../../glossary.md#residual) (eq. (28.11)).
#'
#' **What this cell does.** Splits at the median of gene 1 (pre-specified),
#' computes RMST to 8 years in each group from the KM step function, and runs
#' the PH test. **Output:** a figure and test results.

#+ rmst
km_steps <- function(t_, e_) { f <- survfit(Surv(t_, e_) ~ 1); list(t = c(0, f$time), s = c(1, f$surv)) }
rmst <- function(t_, e_, tau) { k <- km_steps(t_, e_); tt <- c(k$t[k$t < tau], tau); sum(diff(tt) * k$s[seq_len(length(tt) - 1)]) }
hi <- X[, 1] > median(X[, 1]); tau <- 8
r_hi <- rmst(time[hi], event[hi], tau); r_lo <- rmst(time[!hi], event[!hi], tau)
show_plot("rmst", function() {
  plot(NA, xlim = c(0, tau), ylim = c(0, 1), xlab = "years", ylab = "survival probability",
       main = sprintf("RMST difference to %d years: %.2f years", tau, r_lo - r_hi))
  for (g in list(list(!hi, "blue"), list(hi, "red"))) {
    k <- km_steps(time[g[[1]]], event[g[[1]]]); keep <- k$t <= tau; tt <- c(k$t[keep], tau); ss <- k$s[keep]
    xs <- rep(tt, each = 2)[-c(1, 2 * length(tt))]; ys <- rep(ss, each = 2)
    polygon(c(xs, rev(xs)), c(ys, rep(0, length(ys))), col = adjustcolor(COL[g[[2]]], 0.12), border = NA)
    lines(xs, ys, col = COL[g[[2]]], lwd = 2)
  }
  legend("topright", sprintf("gene 1 %s: RMST %.2f y", c("low", "high"), c(r_lo, r_hi)), col = COL[c("blue", "red")], lwd = 2, bty = "n", cex = 0.8)
}, width = 6.5, height = 4.2)
cat(sprintf("PH test for gene 1 (Schoenfeld residuals): p = %.3f\n", cox.zph(coxph(Surv(time, event) ~ X[, 1]))$table[1, "p"]))

#' **What you see.** Patients with low gene 1 live on average about a year
#' longer within the first 8 years (the gap between shaded areas). The PH test
#' is not significant, as expected: the simulation has proportional hazards.
#'
#' ## 5. Building and validating a risk score
#'
#' **What this cell does.** Splits patients into training (200) and test
#' (100). Selects the 10 genes with the smallest Cox p-values, fits a
#' multivariable Cox model, and computes the C-index (the probability that of
#' two patients the one who dies first has the higher risk score; 0.5 is a
#' coin flip): (a) in the training set, (b) in the test set when genes were
#' selected on everyone (leak), (c) in the test set with selection on training
#' data only. **Output:** a figure.

#+ riskscore
train <- sample(n) <= 200
risk_score <- function(sel_rows, fit_rows, eval_rows) {
  ps <- sapply(1:G, function(g) coef(summary(coxph(Surv(time[sel_rows], event[sel_rows]) ~ X[sel_rows, g])))[1, 5]); top10 <- order(ps)[1:10]
  Xt <- X[, top10]; f <- coxph(Surv(time[fit_rows], event[fit_rows]) ~ Xt[fit_rows, ])
  risk <- drop(Xt[eval_rows, ] %*% coef(f))
  concordance(Surv(time[eval_rows], event[eval_rows]) ~ risk, reverse = TRUE)$concordance
}
cidx <- c("training data\n(same patients)" = risk_score(train, train, train),
          "test, genes chosen\non everyone (leak)" = risk_score(rep(TRUE, n), train, !train),
          "test, honest" = risk_score(train, train, !train))
show_plot("cindex", function() {
  barplot(cidx, col = COL[c("red", "orange", "blue")], ylim = c(0, 0.9), ylab = "C-index", main = "Only the honest split tells you what to expect",
          cex.names = 0.8, padj = 0.5)
  abline(h = 0.5, lty = 2)
}, width = 6.5, height = 3.8)

#' **What you see.** The training C-index is flattering because nine of the ten
#' genes were chosen for fitting noise; the honest test C-index is lower and
#' reflects mostly gene 1. Selecting genes on all patients before splitting
#' leaks too (Module 31).
#'
#' ## 6. Immortal time bias
#'
#' **What this cell does.** Simulates 400 patients whose survival does **not**
#' depend on treatment response. Response happens at a random time; a patient
#' who dies first can never become a "responder". Compares (a) responders versus
#' non-responders from time 0, and (b) a landmark analysis at 1 year: only
#' patients alive at 1 year, classified by response by then, followed from 1
#' year. **Output:** a two-panel figure.

#+ immortal
n6 <- 400
Td <- rexp(n6, 0.2); Tr <- rexp(n6, 0.5); Cc <- rep(10, n6)
t6 <- pmin(Td, Cc); e6 <- as.integer(Td <= Cc)
resp <- Tr < t6                                                          # responded before death/censoring
land <- t6 > 1; resp_l <- (Tr < 1)[land]                                # landmark at 1 year
show_plot("immortal_time", function() {
  par(mfrow = c(1, 2)); cols <- COL[c("grey", "green")]
  p1 <- pchisq(survdiff(Surv(t6, e6) ~ resp)$chisq, 1, lower.tail = FALSE)
  plot(survfit(Surv(t6, e6) ~ resp), col = cols, lwd = 2, xlab = "years from start of follow-up", ylab = "survival probability",
       main = sprintf("From time 0: responders look protected\nlog-rank p = %.2g", p1), cex.main = 0.9)
  legend("topright", c("non-responders", "responders"), col = cols, lwd = 2, bty = "n", cex = 0.8)
  tl <- t6[land] - 1; el <- e6[land]
  p2 <- pchisq(survdiff(Surv(tl, el) ~ resp_l)$chisq, 1, lower.tail = FALSE)
  plot(survfit(Surv(tl, el) ~ resp_l), col = cols, lwd = 2, xlab = "years from start of follow-up", ylab = "survival probability",
       main = sprintf("Landmark at 1 year: no difference\nlog-rank p = %.2g", p2), cex.main = 0.9)
}, width = 11, height = 4)

#' **What you see.** From time 0, responders survive far longer, yet response
#' does nothing here: responders simply had to live long enough to respond.
#' From a landmark, with status fixed at the landmark, the curves overlap.
#' Time-dependent covariates are the other correct approach.
#'
#' # Problems
#'
#' ## Problem 1: Events, not patients
#'
#' **Your task.** Schoenfeld's formula gives the number of **events** needed to
#' detect a hazard ratio HR with a 1:1 split:
#' $d = (z_{1-\alpha/2} + z_{1-\beta})^2 / (p(1-p)(\log \mathrm{HR})^2)$ with
#' $p = 0.5$. Compute $d$ for HR = 1.5, $\alpha = 0.05$, [power](../../../glossary.md#power) 0.8.
#'
#' **What you should see.** About 191 events.

#+ problem1
exercise({
  za <- qnorm(0.975); zb <- qnorm(0.8); HR <- 1.5
  d_needed <- (za + zb)^2 / (0.25 * log(.___)^2)
  cat(sprintf("events needed: %.0f\n", d_needed))
})
## SOLUTION (uncomment to check)
# za <- qnorm(0.975); zb <- qnorm(0.8); HR <- 1.5
# d_needed <- (za + zb)^2 / (0.25 * log(HR)^2)
# cat(sprintf("events needed: %.0f\n", d_needed))

#' **Explanation.** Power depends on events. A cohort of 1,000 patients with 50
#' deaths is a small study.
#'
#' ## Problem 2: RMST by hand
#'
#' **Your task.** A survival curve is 1 on [0, 1), 0.8 on [1, 3) and 0.5 on
#' [3, 5). Compute RMST(5) (eq. (28.12)).
#'
#' **What you should see.** 3.6 years.

#+ problem2
exercise({
  widths <- c(1, 2, 2); heights <- c(1, 0.8, .___)
  cat(sprintf("RMST(5) = %.1f years\n", sum(widths * heights)))
})
## SOLUTION (uncomment to check)
# widths <- c(1, 2, 2); heights <- c(1, 0.8, 0.5)
# cat(sprintf("RMST(5) = %.1f years\n", sum(widths * heights)))

#' **Explanation.** RMST is the area under the step function: width x height,
#' summed.
#'
#' ## Problem 3: Hazard ratios per SD
#'
#' **Your task.** A Cox coefficient is 0.47 per SD of expression. Compute the
#' HR per SD and per 2 SD.
#'
#' **What you should see.** 1.60 and 2.56.

#+ problem3
exercise({
  b3 <- 0.47
  cat(sprintf("HR per SD = %.2f;  per 2 SD = %.2f\n", exp(b3), exp(.___ * b3)))
})
## SOLUTION (uncomment to check)
# b3 <- 0.47
# cat(sprintf("HR per SD = %.2f;  per 2 SD = %.2f\n", exp(b3), exp(2 * b3)))

#' **Explanation.** Effects multiply on the hazard scale: two SD is $1.6^2$.
#'
#' ## What to take away
#'
#' 1. Show KM curves with at-risk numbers; power depends on events.
#' 2. Screen genes with continuous Cox models and control [FDR](../../../glossary.md#false-discovery-rate).
#' 3. Never report an "optimal" cut-point p-value.
#' 4. Report RMST alongside hazard ratios and check proportional hazards.
#' 5. Validate risk scores on patients not used to build them.
#' 6. Avoid immortal time bias with landmarks or time-dependent covariates.
#'
#' **Next:** [Applied 29](29_gene_set_enrichment.nb.html).
