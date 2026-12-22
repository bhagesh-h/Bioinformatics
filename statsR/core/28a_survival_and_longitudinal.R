#' ---
#' title: "Module 28a - Longitudinal data and survival analysis"
#' output: html_notebook
#' ---
#'

#' # Module 28a: Longitudinal data and survival analysis
#'
#' **Curriculum link:** Topic 28, equations (28.1)-(28.13)
#' ([Topic 28](../../../docs/topics/topic-28-time-course-longitudinal-and-survival-data.md))
#' **Assumes:** `14`, `13`.
#' **Reading order:** step 34 of 72, about 45 minutes.
#'
#' **Next:** [Module 31 Prediction and validation](31_prediction_and_validation.nb.html).
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | repeated measures: the treatment x time [interaction](../../../docs/terms/interaction.md), eqs. (28.1)-(28.2) | [mixed models](../../../docs/terms/mixed-model.md) with random slopes |
#' | between- vs within-person effects, eq. (28.3) | person means |
#' | survival function, [hazard](../../../docs/terms/hazard-and-hazard-ratio.md), [censoring](../../../docs/terms/censoring.md), eqs. (28.4)-(28.5) | |
#' | [Kaplan-Meier](../../../docs/terms/kaplan-meier-curve.md) and Greenwood's [variance](../../../docs/terms/variance.md) by hand, eqs. (28.6)-(28.7) | `survival::survfit` |
#' | [log-rank test](../../../docs/terms/log-rank-test.md) and Cox regression, eqs. (28.8)-(28.10) | `coxph` |
#' | RMST, eq. (28.12) | |
#'
#' **Where this fits.** Many outcomes unfold over time: repeated measurements
#' on the same people, and times until an event. This module combines mixed
#' models (14) and censoring (15) into longitudinal and survival analysis, used
#' again in Applied 28b and 45.
#'

#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table` and the checker
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "LICENSE")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)
suppressPackageStartupMessages({ library(lme4); library(survival) })

course_setup("28a_survival_and_longitudinal")
set.seed(28)

#' # Part A: longitudinal data
#'

#' ## 1. The estimand is the treatment x time interaction
#'
#' With a [random intercept](../../../docs/terms/fixed-and-random-effects.md) and slope per subject (eqs. (28.1)-(28.2)):
#'
#' $$y_{ij} = \beta_0 + b_{0i} + (\beta_1 + b_{1i})t_{ij} + \mathbf{x}_i^\top\boldsymbol\gamma + \varepsilon_{ij}, \qquad (b_{0i}, b_{1i}) \sim \mathcal{N}\big(\mathbf 0, \boldsymbol\Sigma_\tau\big)$$
#'
#' where $y_{ij}$ is subject $i$ at visit $j$, $t_{ij}$ the time, $b_{0i}, b_{1i}$
#' subject deviations with [covariance](../../../docs/terms/covariance.md) matrix $\boldsymbol\Sigma_\tau$ (variances
#' $\tau_0^2, \tau_1^2$). "Do the groups diverge over time?" is the
#' treatment x time coefficient, not the treatment main effect.
#'
#' **What this cell does.** 30 subjects (15 treated), 5 visits; treated subjects
#' decline more slowly (slope difference 0.4). Fits the mixed model and plots the
#' trajectories. **Output:** coefficients and a figure.

#+ longit
S <- 30; T <- 5
subj <- rep(1:S, each = T); time <- rep(0:(T - 1), S); trt <- as.integer(subj > 15)
b0 <- rnorm(S); b1 <- rnorm(S, 0, 0.3)
lo <- data.frame(subj = factor(subj), time = time, trt = trt)
lo$y <- 10 + b0[subj] + (-0.5 + 0.4 * trt + b1[subj]) * time + rnorm(S * T, 0, 0.5)
fm <- lmer(y ~ trt * time + (time | subj), lo)
print(round(summary(fm)$coefficients[c("trt", "time", "trt:time"), 1:2], 4))
show_plot("trajectories", function() {
  plot(NA, xlim = c(0, T - 1), ylim = range(lo$y), xlab = "visit", ylab = "y", main = "The groups diverge: that is the interaction")
  for (s in 1:S) { q <- lo[lo$subj == s, ]; lines(q$time, q$y, col = adjustcolor(if (s > 15) COL["red"] else COL["blue"], 0.35)) }
  for (g in 0:1) lines(0:(T - 1), tapply(lo$y[lo$trt == g], lo$time[lo$trt == g], mean), lwd = 3, col = COL[c("blue", "red")][g + 1])
  legend("bottomleft", c("control", "treated"), col = COL[c("blue", "red")], lwd = 3, bty = "n")
})

#' **What you see.** The interaction is the difference in slopes. The true value is
#' 0.4 per visit, and the estimate lies within one or two SEs of it. The treatment
#' main effect is the difference at baseline. Its true value is 0, and the
#' estimate is small next to its SE.
#'

#' ## 2. Between- versus within-person effects
#'
#' (eq. (28.3)): $y_{ij} = \beta_B\,\bar{t}_i + \beta_W\,(t_{ij}-\bar{t}_i) + \dots$,
#' where $\bar t_i$ is person $i$'s average of a time-varying [covariate](../../../docs/terms/covariate.md) (such as
#' age) and $\beta_W$ the within-person effect.
#'
#' **What this cell does.** A covariate whose within-person effect is -1 but whose
#' between-person association is +2; fits the pooled slope and the decomposed
#' model.

#+ betweenwithin
base <- rnorm(40, 0, 2)
bw <- do.call(rbind, lapply(1:40, function(i) { xi <- base[i] + rnorm(6, 0, 0.5); data.frame(id = i, x = xi, y = 2 * base[i] - (xi - base[i]) + rnorm(6, 0, 0.3)) }))
bw$xbar <- ave(bw$x, bw$id); bw$xdev <- bw$x - bw$xbar
cat(sprintf("pooled slope: %+.2f\n", coef(lm(y ~ x, bw))["x"]))
f2 <- lm(y ~ xbar + xdev, bw)
cat(sprintf("between-person beta_B: %+.2f;  within-person beta_W: %+.2f\n", coef(f2)["xbar"], coef(f2)["xdev"]))

#' **What you see.** The pooled slope is a blend dominated by the between-person
#' association (+2); the within-person effect (-1), usually the biological
#' question, has the opposite sign.
#'
#' # Part B: survival
#'

#' **What this cell does.** Plots 8 of the 40 people, each in its own colour
#' with its own within-person line, plus the line through the person means
#' (between-person). **Output:** a figure.

#+ fig_between_within
show_plot("between_within", function() {
  pm <- aggregate(cbind(x, y) ~ id, bw, mean); cols <- hcl.colors(8, "Dark 3")
  plot(bw$x[bw$id <= 8], bw$y[bw$id <= 8], type = "n", xlab = "x", ylab = "y", main = "Within each person y falls; across people it rises")
  for (i in 1:8) { dd_ <- bw[bw$id == i, ]; points(dd_$x, dd_$y, pch = 19, cex = 0.6, col = cols[i])
    cf <- coef(lm(y ~ x, dd_)); xr <- range(dd_$x); segments(xr[1], cf[1] + cf[2] * xr[1], xr[2], cf[1] + cf[2] * xr[2], col = cols[i], lwd = 1.5) }
  abline(lm(y ~ x, pm), lty = 2, lwd = 2)
  legend("topleft", "between people", lty = 2, lwd = 2, bty = "n", cex = 0.8)
}, width = 6.5, height = 4.2)

#' **What you see.** The short coloured lines slope down (a within-person
#' effect of $-1$) while the dashed line across people slopes up (+2). A pooled
#' regression mixes the two; separating person means from deviations recovers
#' both.
#'

#' ## 3. Survival, hazard, censoring
#'
#' (eqs. (28.4)-(28.5)):
#'
#' $$S(t) = \Pr(T>t), \qquad h(t) = \lim_{\Delta\to0}\frac{\Pr(t\le T<t+\Delta \mid T\ge t)}{\Delta}, \qquad S(t) = \exp\big(-H(t)\big), \ H(t) = \int_0^t h(u)\,du$$
#'
#' where $T$ is the event time, $S$ the survival function, $h$ the hazard (event
#' rate among those still at risk) and $H$ the cumulative hazard. With
#' right-censoring we see $\tilde T = \min(T, C)$ and $\delta = 1$ if the event was
#' observed.
#'
#' **What this cell does.** Simulates 200 patients with exponential event times
#' (median 5 years) and [uniform](../../../docs/terms/uniform-distribution.md) censoring, and compares three wrong estimates of
#' the 5-year survival with the Kaplan-Meier estimate. **Output:** a table.

#+ censor
Tev <- rexp(200, log(2) / 5); Ccen <- runif(200, 0, 10)
obs_t <- pmin(Tev, Ccen); event <- as.integer(Tev <= Ccen)
km <- survfit(Surv(obs_t, event) ~ 1)
show_table(data.frame(method = c("truth exp(-ln2)", "drop censored", "treat censoring as events", "ignore censoring (count survivors)", "Kaplan-Meier"),
                      S5 = c(0.5, mean(obs_t[event == 1] > 5), mean(obs_t > 5), 1 - mean(obs_t <= 5 & event == 1), summary(km, times = 5)$surv)))

#' **What you see.** Each shortcut is [biased](../../../docs/terms/bias.md); Kaplan-Meier is close to the true
#' 0.5.
#'

#' **What this cell does.** Draws the Kaplan-Meier curve and the true survival
#' curve $S(t) = e^{-\ln 2\, t/5}$, and marks each method's estimate of $S(5)$.
#' **Output:** a figure.

#+ fig_censor_methods
show_plot("censor_methods", function() {
  plot(km, col = COL["blue"], xlab = "years", ylab = "survival probability", main = "Only Kaplan-Meier tracks the truth")
  curve(exp(-log(2) * x / 5), 0, 10, add = TRUE, lty = 2)
  vals <- c(mean(obs_t[event == 1] > 5), mean(obs_t > 5), 1 - mean(obs_t <= 5 & event == 1)); cols <- COL[c("red", "orange", "purple")]
  points(rep(5, 3), vals, pch = 19, cex = 1.5, col = cols)
  legend("topright", c("Kaplan-Meier", "truth", sprintf("%s: %.2f", c("drop censored", "censoring = event", "ignore censoring"), vals)),
         col = c(COL["blue"], "black", cols), lty = c(1, 2, NA, NA, NA), pch = c(NA, NA, 19, 19, 19), bty = "n", cex = 0.7)
}, width = 6.5, height = 4.2)

#' **What you see.** The Kaplan-Meier curve follows the true curve; the three
#' naive estimates of survival at 5 years land far from 0.5 in both directions,
#' because each mishandles the people whose follow-up ended early.
#'

#' ## 4. Kaplan-Meier and Greenwood by hand
#'
#' (eqs. (28.6)-(28.7)):
#'
#' $$\hat{S}(t) = \prod_{t_{(i)}\le t}\left(1 - \frac{d_i}{n_i}\right), \qquad \widehat{\operatorname{Var}}\big(\hat{S}(t)\big) = \hat{S}(t)^2 \sum_{t_{(i)}\le t}\frac{d_i}{n_i(n_i-d_i)}$$
#'
#' where $t_{(i)}$ are the distinct event times, $d_i$ the events and $n_i$ the
#' number at risk at each.
#'
#' **What this cell does.** Implements both formulas, checks them against the
#' library, and plots the curve with a 95% band. **Output:** a check and a figure.

#+ kmhand
km_by_hand <- function(t, e) {
  times <- sort(unique(t[e == 1])); S <- 1; v <- 0; out <- NULL
  for (u in times) { n_i <- sum(t >= u); d_i <- sum(t == u & e == 1)
    S <- S * (1 - d_i / n_i); v <- v + if (n_i > d_i) d_i / (n_i * (n_i - d_i)) else 0
    out <- rbind(out, data.frame(time = u, S = S, SE = S * sqrt(v))) }
  out
}
kmh <- km_by_hand(obs_t, event)
cat("matches survfit:", isTRUE(all.equal(kmh$S, summary(km, times = kmh$time)$surv)), "\n")
show_plot("kaplan_meier", function() {
  plot(km, conf.int = TRUE, mark.time = TRUE, col = COL["blue"], xlab = "years", ylab = "S(t)", main = "Kaplan-Meier with Greenwood 95% band")
  curve(exp(-log(2) / 5 * x), add = TRUE, col = COL["red"], lty = 2, lwd = 2)
})

#' **What you see.** The hand-made estimate equals the library's; the band widens
#' in the right tail where few patients remain at risk.
#'

#' ## 5. Log-rank test and Cox regression
#'
#' (eqs. (28.8)-(28.10)):
#'
#' $$Z = \frac{\sum_i (d_{1i} - E_{1i})}{\sqrt{\sum_i V_i}}, \quad E_{1i} = d_i\frac{n_{1i}}{n_i}; \qquad h_i(t) = h_0(t)\exp\big(\mathbf{x}_i^\top\boldsymbol\beta\big)$$
#'
#' where $d_{1i}$ are group-1 events at time $i$, $E_{1i}$ their [expectation](../../../docs/terms/expected-value.md) under
#' $H_0$, $V_i$ the [hypergeometric](../../../docs/terms/hypergeometric-distribution.md) variance, $h_0$ an unspecified baseline hazard
#' and $e^{\beta}$ the hazard ratio.
#'
#' **What this cell does.** Two groups with hazard ratio 0.5; runs the log-rank
#' test and a Cox model, and plots both KM curves.

#+ cox
grp <- rep(0:1, each = 100)
T2 <- rexp(200, log(2) / 5 * ifelse(grp == 1, 0.5, 1)); C2 <- runif(200, 0, 12)
t2 <- pmin(T2, C2); e2 <- as.integer(T2 <= C2)
lr <- survdiff(Surv(t2, e2) ~ grp); cx <- coxph(Surv(t2, e2) ~ grp)
cat(sprintf("log-rank p = %.4g;  Cox HR = %.2f (95%% CI %.2f-%.2f)\n", pchisq(lr$chisq, 1, lower.tail = FALSE),
            exp(coef(cx)), exp(confint(cx))[1], exp(confint(cx))[2]))
show_plot("two_groups", function() {
  plot(survfit(Surv(t2, e2) ~ grp), col = COL[c("red", "blue")], lwd = 2, xlab = "years", ylab = "S(t)",
       main = "Hazard ratio 0.5: treated patients have events at half the rate")
  legend("topright", c("control", "treated"), col = COL[c("red", "blue")], lwd = 2, bty = "n")
})

#' **What you see.** The curves separate and the log-rank p is small. The Cox
#' hazard ratio is not exactly 0.5, but its 95% interval contains 0.5: about 80
#' events cannot pin it down better (Example 2 shows how much it moves). A hazard ratio compares instantaneous event rates
#' among those still at risk; it is not a ratio of survival times.
#'

#' ### Example 1: Restricted mean survival time
#'
#' The RMST up to $\tau$ is the area under the survival curve (eq. (28.12)):
#' $\mathrm{RMST}(\tau) = \int_0^\tau S(t)\,dt$.
#'
#' **Goal.** Compute RMST(5) from `kmh` of section 4 by summing rectangles
#' under the step function, and compare with the exact value for the exponential,
#' $(1 - e^{-5\lambda})/\lambda$ with $\lambda = \ln 2 / 5$.

#+ example_1
keep <- kmh$time <= 5
tt <- c(0, kmh$time[keep], 5); ss <- c(1, kmh$S[keep])
rmst <- sum(diff(tt) * ss)
lam_ <- log(2) / 5
cat(sprintf("KM RMST(5) = %.3f;  exact %.3f\n", rmst, (1 - exp(-5 * lam_)) / lam_))

#' **What you see.** The estimate is close to the exact value of 3.61 years. With
#' 200 patients it cannot match exactly.
#'
#' **Why.** RMST is the average event-free time within the first 5 years:
#' interpretable in years and valid without proportional hazards.
#'

#' ### Example 2: A hazard ratio from rates
#'
#' **Goal.** For exponential data the hazard is constant: events / total
#' follow-up time. Estimate it in each group of section 5 and take the ratio.
#' Then repeat the study 1,000 times, with 100 and with 500 patients per group,
#' to see how far one study can be from the true 0.5.

#+ example_2
rate <- sapply(0:1, function(g) sum(e2[grp == g]) / sum(t2[grp == g]))
cat(sprintf("rates %.3f %.3f;  ratio %.2f\n", rate[1], rate[2], rate[2] / rate[1]))

# rate ratio and number of events of one simulated study
one_study <- function(n_group) {
  g <- rep(0:1, each = n_group)
  event_t <- rexp(2 * n_group, log(2) / 5 * ifelse(g == 1, 0.5, 1)); cens_t <- runif(2 * n_group, 0, 12)
  follow <- pmin(event_t, cens_t); ev <- event_t <= cens_t
  c(ratio = sum(ev[g == 1]) / sum(follow[g == 1]) / (sum(ev[g == 0]) / sum(follow[g == 0])), events = sum(ev))
}
studies <- lapply(c(100, 500), function(n_group) t(replicate(1000, one_study(n_group))))
for (k in 1:2) { r <- studies[[k]][, "ratio"]; ev <- mean(studies[[k]][, "events"])
  cat(sprintf("%d per group: about %.0f events; middle 95%% of the ratios %.2f to %.2f;  SD of log ratio %.3f, 2/sqrt(events) %.3f\n",
              c(100, 500)[k], ev, quantile(r, 0.025), quantile(r, 0.975), sd(log(r)), 2 / sqrt(ev))) }
show_plot("hazard_ratio_spread", function() {
  b <- seq(0.1, 1.5, length.out = 100); cut_r <- function(k) pmin(studies[[k]][, "ratio"], 1.49)
  hist(cut_r(2), b, col = adjustcolor(COL["blue"], 0.6), border = NA, xlim = c(0.2, 1), xlab = "estimated hazard ratio (truth 0.5)", ylab = "studies",
       main = "Few events, wide spread")
  hist(cut_r(1), b, col = adjustcolor(COL["orange"], 0.6), border = NA, add = TRUE); abline(v = 0.5, lty = 2)
  legend("topright", c("100 per group", "500 per group"), fill = adjustcolor(COL[c("orange", "blue")], 0.6), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.6)

#' **What you see.** The ratio of rates is close to the Cox estimate of
#' section 5. Across 1,000 studies with 100 patients per group (about 83 events), the
#' ratio runs from about 0.3 to 0.75. With 500 per group (about 420 events) it
#' runs from about 0.4 to 0.6.
#'
#' **Why.** The precision depends on the number of **events**, not of patients.
#' With two equal groups the SE of the log hazard ratio is about
#' $2/\sqrt{d}$, where $d$ is the total number of events; this is the idea behind
#' the sample-size formula of Schoenfeld (1983). Censored patients contribute their follow-up time to the
#' denominator, which is exactly what naive "proportion with an event" ignores.
#'

#' ## What to take away
#'
#' 1. For repeated measures the question is the treatment x time interaction.
#' 2. Separate between- and within-person effects.
#' 3. Censoring must be modelled: use Kaplan-Meier, never drop or ignore it.
#' 4. Log-rank compares curves; Cox gives hazard ratios.
#' 5. RMST is an interpretable alternative when hazards are not proportional.
#'
#' ## Sources
#'
#' - Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. *Biometrics* 39(2):499-503. [PubMed](https://pubmed.ncbi.nlm.nih.gov/6354290/)
#'
#' **Next:** [Module 31](31_prediction_and_validation.nb.html).
