#' ---
#' title: "Applied 45 - Treatments that change over time"
#' output: html_notebook
#' ---
#'

#' # Applied 45: Treatments that change over time
#'
#' **Curriculum link:** Topic 45, equations (45.1)-(45.4)
#' ([Topic 45](../../../docs/topics/topic-45-longitudinal-and-time-varying-causal-inference.md))
#' **Core modules used:** 14 (repeated measures), 28a (survival), 28b ([immortal time](../../../docs/terms/selection-bias-and-immortal-time.md)), 32 (cause and effect).
#'
#' **Reading order:** step 72 of 74, about 75 minutes.
#' **Next:** [Applied 46 Model interpretation](46_interpretation_and_foundation_models.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 32 a doctor decided *once* who gets a drug. We corrected for the reasons of the doctor, with weights or with a regression. In real life the doctor decides again at every visit, and looks at how the patient did since the last one.
#'
#' **A real case.** Zidovudine was an early drug against HIV. Hernan et al. (2000) looked at men who took it or not. The simple comparison said that the drug makes death 3.6 times as frequent. With a correction for the state of the patients at the start, it was still 2.3 times. But sicker men got the drug more often, and the drug changed how sick they were. With the method of this module the answer was 0.7: the drug *protects*.
#'
#' So a normal regression did not only miss the effect. It turned it round.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a marker that is [confounder](../../../docs/terms/confounder.md) and [mediator](../../../docs/terms/mediator.md) at once, eq. (45.1) | simulating two visits |
#' | why no single regression works | four answers next to each other |
#' | weights over time, eqs. (45.2)-(45.3) | logistic and weighted regression |
#' | when weights get too large | effective sample size, truncation |
#' | several states: healthy, relapse, death, eq. (45.4) | multiplying small matrices |
#'

#' ## 0. Setup
#'

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
causal <- course$library("causal")                # course library
plots <- course$library("plots")

course$setup("45_longitudinal_causal")
set.seed(45)

#' ## 1. Two visits
#'
#' At visit 0 a coin decides who gets the drug ($A_0$). Later we measure a blood marker ($L_1$); high is good. At visit 1 the doctor gives the drug ($A_1$) mainly to patients with a *low* marker. At the end we measure the health $Y$; high is good. The arrows are (eq. (45.1)):
#'
#' $$A_0 \to L_1 \to A_1 \to Y, \qquad L_1 \to Y, \qquad A_0 \to Y$$
#'
#' There is also something that nobody measured, $U$, for example the general fitness. It changes the marker and the health.
#'

#+ two_visits
places <- rbind(A0 = c(0, 0), L1 = c(1.2, 1), A1 = c(2.4, 0), Y = c(3.6, 1), U = c(2.4, 2))
course$show_plot("two_visits", function() {
  graphics::par(mar = c(0, 0, 0, 0))
  graphics::plot(places, type = "n", axes = FALSE, xlab = "", ylab = "", xlim = c(-0.4, 4), ylim = c(-1.1, 2.4))
  arrow <- function(start, end, colour = "black") {
    from <- places[start, ]
    to <- places[end, ]
    gap <- 0.2 * (to - from) / sqrt(sum((to - from)^2))
    graphics::arrows(from[1] + gap[1], from[2] + gap[2], to[1] - gap[1], to[2] - gap[2], length = 0.12, lwd = 2, col = colour)
  }
  arrow("A0", "L1")
  arrow("L1", "A1")
  arrow("A1", "Y")
  arrow("L1", "Y")
  arrow("U", "L1", plots$PALETTE[["grey"]])
  arrow("U", "Y", plots$PALETTE[["grey"]])
  bend <- stats::spline(c(0.2, 1.8, 3.3, 3.6), c(-0.15, -0.8, 0.1, 0.8), n = 50)
  graphics::lines(bend, lwd = 2)
  graphics::arrows(bend$x[48], bend$y[48], bend$x[50], bend$y[50], length = 0.12, lwd = 2)
  graphics::points(places, pch = 21, cex = 6, lwd = 2, bg = "white", col = plots$PALETTE[c("blue", "orange", "blue", "blue", "grey")])
  graphics::text(places, rownames(places), cex = 1.2)
}, width = 7, height = 3.8)

#' **What you see.** The marker $L_1$ (orange) has two jobs:
#'
#' - It is a **confounder** for $A_1$: it decides who gets the second dose, and it changes $Y$. So we must adjust for it.
#' - It is a **mediator** for $A_0$: a part of the effect of the first dose goes through it. So we must *not* adjust for it.
#'
#' In our simulation both doses have a true effect of 1.0. The second acts directly. The first acts by 0.2 directly and by 0.8 through the marker.
#'

#+ two_regressions
two_visits <- function(n) {
  fitness <- stats::rnorm(n)
  a0 <- stats::rbinom(n, 1, 0.5)
  marker <- 0.8 * a0 + 0.7 * fitness + stats::rnorm(n, 0, 0.7)
  a1 <- stats::rbinom(n, 1, stats::plogis(-1.2 * marker))
  health <- 0.2 * a0 + 1.0 * a1 + 1.0 * marker + 0.7 * fitness + stats::rnorm(n)
  data.frame(a0, marker, a1, health)
}

# Slopes of a (weighted) regression of y on the columns.
fit <- function(y, ..., weights = rep(1, length(y))) unname(stats::lm.wfit(cbind(1, ...), y, weights)$coefficients[-1])

d <- two_visits(20000)
answers <- rbind("ignore the marker" = fit(d$health, d$a0, d$a1), "adjust for the marker" = fit(d$health, d$a0, d$a1, d$marker)[1:2])
colnames(answers) <- c("first dose", "second dose")
print(round(answers, 2))

#' **What you see.** Both regressions are wrong:
#'
#' - Without the marker, the *second* dose looks harmful, because the weak patients got it. The first dose comes out too small.
#' - With the marker, the second dose is right (1.0). But now the *first* dose looks harmful, although it helps.
#'
#' **Why harmful, and not just 0.2?** Take two patients with the same marker, one with the first dose and one without. The one without the dose reached this marker alone, so this patient is probably fitter. We compare treated patients with fitter ones. The marker is a **[collider](../../../docs/terms/collider.md)** of the dose and the fitness (Module 32).
#'

#' ## 2. Two ways out
#'
#' **Way 1: weights.** We want a world where the marker does not decide who gets the second dose. Each patient gets a weight (eq. (45.3)):
#'
#' $$SW_i = \prod_{t} \frac{\Pr(A_t = a_{it} \mid \text{earlier doses})}{\Pr(A_t = a_{it} \mid \text{earlier doses, markers})}$$
#'
#' where $a_{it}$ is the dose that patient $i$ really got at visit $t$. A patient who got a dose that was unlikely for this marker counts more. In the weighted data the marker does not predict the dose any more. Then a simple regression without the marker is enough. This is a **marginal structural model** (eq. (45.2), Robins et al. 2000):
#'
#' $$\mathbb E[Y^{\bar a}] = \beta_0 + \beta_1\,(a_0 + a_1)$$
#'
#' where $Y^{\bar a}$ is the health that we would see if everybody got the doses $\bar a = (a_0, a_1)$. Below we give each dose its own $\beta$.
#'
#' **Way 2: the g-formula.** Follow the arrows. First ask how the dose changes the marker, then how the marker changes the health, and put both together.
#'

#+ four_answers
stabilised_weights <- function(dose, earlier, everything) {
  top <- causal$propensity_scores(dose, earlier)
  bottom <- causal$propensity_scores(dose, everything)
  ifelse(dose == 1, top / bottom, (1 - top) / (1 - bottom))
}

weights <- stabilised_weights(d$a1, cbind(d$a0), cbind(d$a0, d$marker))
parts <- fit(d$health, d$a0, d$a1, d$marker)
answers <- rbind(answers, weights = fit(d$health, d$a0, d$a1, weights = weights), "g-formula" = c(parts[1] + fit(d$marker, d$a0) * parts[3], parts[2]))
print(round(answers, 2))

course$show_plot("four_answers", function() {
  graphics::par(mar = c(4, 11, 1, 9), xpd = FALSE)
  graphics::plot(answers[, 1], 4:1 + 0.08, pch = 19, cex = 1.6, col = plots$PALETTE[["blue"]], xlim = range(answers, 1.1), ylim = c(0.6, 4.4), yaxt = "n", xlab = "estimated effect", ylab = "")
  graphics::points(answers[, 2], 4:1 - 0.08, pch = 19, cex = 1.6, col = plots$PALETTE[["orange"]])
  graphics::axis(2, 4:1, rownames(answers), las = 1)
  graphics::abline(v = 1, lty = 2)
  graphics::legend("right", inset = c(-0.35, 0), xpd = TRUE, bty = "n", pch = c(19, 19, NA), lty = c(NA, NA, 2), col = c(plots$PALETTE[c("blue", "orange")], "black"), legend = c(colnames(answers), "truth"))
}, width = 8, height = 3.4)

#' **What you see.** Both new ways find 1.0 for both doses. They use different models: the weights need a model for the *doctor* (who gets the drug?), the g-formula a model for the *patient* (how do marker and health develop?). If they disagree, one of the models is wrong. Daniel et al. (2013) explain both step by step, and a third one.
#'
#' ### Example 1: A weight by hand
#'
#' **Goal.** In general half of the patients get the second dose. For the low marker of one patient, 80% get it. What is the weight if this patient got the dose, and if not?
#'

#+ example_1
cat(sprintf("with the dose %.3f, without %.1f\n", 0.5 / 0.8, 0.5 / 0.2))

#' **What you see.** 0.625 and 2.5. Patients with a low marker and *without* the dose are rare. Each of them speaks for 2.5 people.
#'

#' ## 3. Many visits
#'
#' Now six visits. At each one the doctor looks at the marker. Each dose lifts the marker by 0.2, and the lift stays. So the truth is 0.2 per dose. We repeat a study with 1000 patients 200 times.
#'

#+ many_visits
# `strength`: how much the marker decides about the dose. Returns the effect per dose in several ways, and the weights.
study <- function(strength, n = 1000, visits = 6) {
  marker <- stats::rnorm(n, 0, 0.5)
  before <- numeric(n)
  rows <- list()
  for (visit in seq_len(visits)) {
    dose <- stats::rbinom(n, 1, stats::plogis(-strength * marker))
    rows[[visit]] <- cbind(dose, before, visit, marker)
    marker <- marker + 0.2 * dose + stats::rnorm(n, 0, 0.3)
    before <- dose
  }
  health <- marker + stats::rnorm(n, 0, 0.5)
  long <- do.call(rbind, rows)                                                           # one row for each patient and visit
  weights <- apply(matrix(stabilised_weights(long[, 1], long[, 2:3], long[, 2:4]), n), 1, prod)
  doses <- rowSums(sapply(rows, function(row) row[, "dose"]))
  limits <- stats::quantile(weights, c(0.01, 0.99))
  cut <- pmin(pmax(weights, limits[1]), limits[2])
  c("simple comparison" = fit(health, doses), "adjust for the first marker" = fit(health, doses, rows[[1]][, "marker"])[1], "adjust for the last marker" = fit(health, doses, rows[[visits]][, "marker"])[1],
    weights = fit(health, doses, weights = weights), "weights, truncated" = fit(health, doses, weights = cut), "effective patients" = sum(weights)^2 / sum(weights^2), "largest weight" = max(weights))
}

strengths <- c(0.5, 1, 2)
results <- lapply(strengths, function(s) t(replicate(200, study(s))))
print(round(cbind(mean = colMeans(results[[2]]), std = apply(results[[2]], 2, stats::sd))[1:4, ], 2))

#' **What you see.** The truth is 0.2 per dose.
#'
#' - The simple comparison says that the drug is harmful.
#' - After a correction for the first marker, it seems to have no effect. The doctor used the later markers too.
#' - After a correction for the last marker, the effect is also almost gone. This marker already contains what the drug did.
#' - The weights give about 0.19, nearly the truth. The price: this estimate varies most from study to study.
#'
#' It is the same pattern as in the study of zidovudine: harmful, less harmful, and only with weights the right direction.
#'

#' ## 4. When the weights get too large
#'
#' Weights are multiplied over the visits. If the marker nearly decides the dose, some patients get a huge weight, and the result hangs on a few people. A simple number shows this, the **effective sample size**:
#'
#' $$n_{\text{eff}} = \frac{(\sum_i w_i)^2}{\sum_i w_i^2}$$
#'
#' where $w_i$ is the weight of patient $i$. A common repair is to **truncate**: weights above the 99th percentile are set to this value, and the same at the lower end.
#'

#+ large_weights
course$show_plot("large_weights", function() {
  graphics::par(mfrow = c(1, 2))
  boxes <- unlist(lapply(results, function(r) list(r[, "weights"], r[, "weights, truncated"])), recursive = FALSE)
  graphics::boxplot(boxes, at = c(1, 1.8, 3, 3.8, 5, 5.8), outline = FALSE, col = plots$PALETTE[c("red", "blue")], xaxt = "n", xlab = "how much the marker decides", ylab = "effect per dose")
  graphics::axis(1, c(1.4, 3.4, 5.4), strengths)
  graphics::abline(h = 0.2, lty = 2)
  graphics::legend("bottomleft", bty = "n", fill = plots$PALETTE[c("red", "blue")], legend = c("weights", "weights, truncated"))
  graphics::barplot(sapply(results, function(r) mean(r[, "effective patients"])), names.arg = strengths, border = NA, col = plots$PALETTE[["purple"]], xlab = "how much the marker decides", ylab = "effective patients (of 1000)")
}, width = 12, height = 4.4)
summary_table <- sapply(results, colMeans)[4:7, ]
colnames(summary_table) <- strengths
print(round(summary_table, 2))

#' **What you see.** If the marker decides only a little (0.5), the weights work well, and the 1000 patients are worth about 800. If it nearly decides alone (2), they are worth only about 140, the largest weight is around 100, and the estimate is only half of the truth. Almost nobody with a high marker gets the drug, so the data do not contain the answer. More patients help only slowly.
#'
#' Truncation makes the boxes smaller, but it moves them away from the truth: a part of the confounding comes back.
#'
#' Cole and Hernan (2008) describe truncation as this kind of trade: more precise, but with a little more [bias](../../../docs/terms/bias.md). They ask to check the weights always: their average should be near 1, and the largest should not be extreme. The method also needs that everybody has a real chance to get *and* not to get the drug (**positivity**), and that all reasons of the doctor were measured. The $U$ in our figure was harmless only because the doctor did not know it.
#'
#' ### Example 2: Effective sample size by hand
#'
#' **Goal.** Four patients have the weights 1, 1, 1 and 5. How many patients is this worth?
#'

#+ example_2
w <- c(1, 1, 1, 5)
cat(sprintf("%.1f\n", sum(w)^2 / sum(w^2)))

#' **What you see.** 2.3. One patient dominates.
#'

#' ## 5. More than two states
#'
#' In survival analysis (Module 28a) a patient moves once, from alive to dead. Often there is a state between: healthy, **relapse**, death. Each arrow has its own [hazard](../../../docs/terms/hazard-and-hazard-ratio.md) (eq. (45.4)):
#'
#' $$\lambda_{gh}(t) = \lim_{\Delta\to 0}\frac{\Pr(X_{t+\Delta} = h \mid X_t = g)}{\Delta}$$
#'
#' where $X_t$ is the state at time $t$, and $g$ and $h$ are two states. In words: how fast do the patients who are now in $g$ move to $h$?
#'
#' We simulate 3000 patients. Healthy patients relapse at a rate of 0.3 per year and die at 0.1. After a relapse they die at 0.3, so three times as fast. We observe each patient for 2 to 8 years.
#'

#+ rates
n <- 3000
to_relapse <- stats::rexp(n, 0.3)
to_death <- stats::rexp(n, 0.1)
end <- stats::runif(n, 2, 8)
leave <- pmin(to_relapse, to_death, end)                                                 # the healthy time is over
relapsed <- to_relapse == leave
died_healthy <- to_death == leave
death_later <- leave + stats::rexp(n, 0.3)
last <- ifelse(relapsed, pmin(death_later, end), leave)
died_after <- relapsed & death_later <= end

rates <- c("healthy to relapse" = sum(relapsed) / sum(leave), "healthy to death" = sum(died_healthy) / sum(leave), "relapse to death" = sum(died_after) / sum((last - leave)[relapsed]))
print(as.matrix(round(rates, 2)))
wrong <- (sum(died_after) / sum(last[relapsed])) / (sum(died_healthy) / sum(last[!relapsed]))
cat(sprintf("death after a relapse is %.1f times as fast; if we compare 'ever relapsed' with 'never': %.1f times\n", rates[3] / rates[2], wrong))

#' **What you see.** The rate of an arrow is the number of moves divided by the years that the patients spent in the starting state. All three come out right.
#'
#' The last number is a mistake that is easy to make. A patient who relapses in year 4 was *healthy* for 4 years. If we count these years to the relapse group, it looks much safer than it is. In that time these patients could not die, because then they would never have relapsed: **immortal time** (Module 28b; Suissa 2008).
#'
#' ### Example 3: A rate by hand
#'
#' **Goal.** 40 patients relapsed. Together we followed them for 60 years after the relapse, and 18 died. How fast do they die?
#'

#+ example_3
cat(sprintf("%.2f per year\n", 18 / 60))

#' **What you see.** 0.30 per year. Note that 18 of 40 (45%) would be a wrong answer: it does not say in how much time.
#'
#' For the patient the important question is: where will I be after five years? We go through all moves in the order of time. At each one we multiply the current shares with a small matrix that moves a part of the patients. This is the **Aalen-Johansen** method. With only one arrow it is the [Kaplan-Meier curve](../../../docs/terms/kaplan-meier-curve.md) (Module 28a). Putter et al. (2007) give a tutorial.
#'

#+ three_states
moves <- rbind(cbind(time = leave[relapsed], start = 1, target = 2), cbind(leave[died_healthy], 1, 3), cbind(last[died_after], 2, 3))
moves <- moves[order(moves[, "time"]), ]
shares <- matrix(0, nrow(moves) + 1, 3, dimnames = list(NULL, c("healthy", "relapse", "dead")))
shares[1, 1] <- 1                                                                        # all start healthy
for (row in seq_len(nrow(moves))) {
  now <- moves[row, "time"]
  start <- moves[row, "start"]
  at_risk <- if (start == 1) sum(leave >= now) else sum(relapsed & leave < now & last >= now)
  step <- diag(3)
  step[start, start] <- 1 - 1 / at_risk
  step[start, moves[row, "target"]] <- 1 / at_risk
  shares[row + 1, ] <- shares[row, ] %*% step
}

time <- c(0, moves[, "time"])
course$show_plot("three_states", function() {
  graphics::par(mar = c(4, 4, 1, 8))
  graphics::plot(NULL, xlim = c(0, 7), ylim = c(0, 1), xaxs = "i", yaxs = "i", xlab = "years", ylab = "part of the patients")
  top <- shares[, 1] + shares[, 2]
  graphics::polygon(c(time, rev(time)), c(rep(1, length(time)), rev(top)), border = NA, col = plots$PALETTE[["grey"]])
  graphics::polygon(c(time, rev(time)), c(top, rev(shares[, 1])), border = NA, col = plots$PALETTE[["orange"]])
  graphics::polygon(c(time, rev(time)), c(shares[, 1], rep(0, length(time))), border = NA, col = plots$PALETTE[["green"]])
  healthy <- exp(-0.4 * time)
  graphics::lines(time, healthy, lty = 2, lwd = 2)
  graphics::lines(time, healthy + 3 * (exp(-0.3 * time) - exp(-0.4 * time)), lty = 2, lwd = 2)
  graphics::legend("right", inset = c(-0.22, 0), xpd = TRUE, bty = "n", fill = c(plots$PALETTE[c("green", "orange", "grey")], NA), border = NA, lty = c(NA, NA, NA, 2), legend = c("healthy", "relapse", "dead", "truth"))
}, width = 8, height = 4.4)
after_five <- shares[sum(time < 5), ]
cat(sprintf("after five years: %s\n", paste(sprintf("%s %.0f%%", names(after_five), 100 * after_five), collapse = ", ")))

#' **What you see.** The coloured areas follow the dashed lines, which are the truth. Read a vertical line at five years: it shows how many patients are in each state, also if many were not observed that long.
#'

#' ## 6. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | one treatment decision | Module 32 |
#' | treatment changes, and a marker reacts to it and decides about the next dose | weights or the g-formula, not a normal regression |
#' | very large weights | show their distribution, truncate with a rule that you state, or ask a smaller question |
#' | patients drop out for a reason | weights for dropping out work in the same way, if the reason was measured. If not, they fail too: Geng et al. (2012) had to trace the lost patients of an HIV clinic to get the right answer |
#' | "patients who later ..." | the group starts when the event happens, not before |
#' | relapse, recovery, second treatment | several states, a rate for each arrow |
#' | any question about treatment from old records | write down the trial that you would like to run, then copy it (Hernan and Robins 2016) |
#'

#' ## What to take away
#'
#' 1. A marker can be confounder and mediator at the same time. Then no single regression is right.
#' 2. Weights remove the reasons of the doctor and leave the effect of the drug alone.
#' 3. Look at the weights before you look at the result.
#' 4. The method helps only against reasons that were measured.
#' 5. Count the time in the state in which it was spent.
#'
#' ## Sources
#'
#' - Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. *American Journal of Epidemiology* 168(6):656-664. [doi](https://doi.org/10.1093/aje/kwn164)
#' - Daniel RM, Cousens SN, De Stavola BL, Kenward MG, Sterne JAC (2013). Methods for dealing with time-dependent confounding. *Statistics in Medicine* 32(9):1584-1618. [doi](https://doi.org/10.1002/sim.5686)
#' - Geng EH, et al. (2012). A causal framework for understanding the effect of losses to follow-up on epidemiologic analyses in clinic-based cohorts: the case of HIV-infected patients on antiretroviral therapy in Africa. *American Journal of Epidemiology* 175(10):1080-1087. [doi](https://doi.org/10.1093/aje/kwr444)
#' - Hernan MA, Brumback B, Robins JM (2000). Marginal structural models to estimate the causal effect of zidovudine on the survival of HIV-positive men. *Epidemiology* 11(5):561-570. [doi](https://doi.org/10.1097/00001648-200009000-00012)
#' - Hernan MA, Robins JM (2016). Using big data to emulate a target trial when a randomized trial is not available. *American Journal of Epidemiology* 183(8):758-764. [doi](https://doi.org/10.1093/aje/kwv254)
#' - Putter H, Fiocco M, Geskus RB (2007). Tutorial in biostatistics: competing risks and multi-state models. *Statistics in Medicine* 26(11):2389-2430. [doi](https://doi.org/10.1002/sim.2712)
#' - Robins JM, Hernan MA, Brumback B (2000). Marginal structural models and causal inference in epidemiology. *Epidemiology* 11(5):550-560. [doi](https://doi.org/10.1097/00001648-200009000-00011)
#' - Suissa S (2008). Immortal time bias in pharmaco-epidemiology. *American Journal of Epidemiology* 167(4):492-499. [doi](https://doi.org/10.1093/aje/kwm324)
#'
#' **Next:** [Applied 46 Model interpretation](46_interpretation_and_foundation_models.nb.html).
#'
