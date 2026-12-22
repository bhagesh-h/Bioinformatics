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
#' **Reading order:** step 34 of 72, about 150 minutes.
#'
#' **Next:** [Module 31 Prediction and validation](31_prediction_and_validation.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 14 each patient was measured several times, and a
#' [mixed model](../../../docs/terms/mixed-model.md) gave every patient their own line. In Module 15 some values were
#' only known to be "below the limit". This module needs both ideas.
#'
#' Time enters biology in two ways. We can follow a **value** over time: blood
#' pressure at five visits. Or we can wait for an **event**: relapse, death, a
#' machine that fails. Part A is short and finishes the first story. Part B is about
#' the second. Its difficulty is that the study ends before every
#' event has happened.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | do two groups drift apart? eqs. (28.1)-(28.2) | `lme4::lmer(y ~ treated * time + (time \| patient))` |
#' | differences between people are not changes within a person, eq. (28.3) | `stats::ave()` |
#' | unfinished waiting times: [censoring](../../../docs/terms/censoring.md) | |
#' | the [Kaplan-Meier curve](../../../docs/terms/kaplan-meier-curve.md), built by hand, eqs. (28.4)-(28.7) | a `for` loop, then `survival::survfit` |
#' | comparing two curves: the [log-rank test](../../../docs/terms/log-rank-test.md), eq. (28.8) | |
#' | the Cox model and the [hazard ratio](../../../docs/terms/hazard-and-hazard-ratio.md), eqs. (28.9)-(28.10) | `survival::coxph` |
#' | when one hazard ratio is not enough, eqs. (28.11)-(28.12) | |
#' | two kinds of event: [competing risks](../../../docs/terms/competing-risks.md), eq. (28.13) | |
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
plots <- course$library("plots")                  # course library

course$setup("28a_survival_and_longitudinal")
set.seed(28)

#' # Part A: a value that changes over time
#'
#' ## 1. Do the two groups drift apart?
#'
#' Thirty patients lose lung function. Half of them get a drug that should slow
#' the loss. Each patient is measured at five yearly visits. The model gives every
#' patient their own start and their own slope (eqs. (28.1)-(28.2)):
#'
#' $$y_{ij} = \beta_0 + b_{0i} + \gamma A_i + (\beta_1 + \delta A_i + b_{1i})\,t_{ij} + \varepsilon_{ij}, \qquad (b_{0i}, b_{1i}) \sim \mathcal N(\mathbf 0, \boldsymbol\Sigma)$$
#'
#' where $y_{ij}$ is the value of patient $i$ at visit $j$, $t_{ij}$ the time in
#' years, and $A_i$ is 1 for treated patients and 0 for the others. $\beta_0$ and $\beta_1$ are
#' the average start and slope of the untreated. $b_{0i}$ and $b_{1i}$ are how far patient $i$
#' is from the average, with [covariance](../../../docs/terms/covariance.md) matrix $\boldsymbol\Sigma$, and
#' $\varepsilon_{ij}$ is the noise of one measurement.
#'
#' Two numbers describe the drug. $\gamma$ is the difference at time 0. It should be
#' zero, because nobody has taken the drug yet. $\delta$ is the difference in **slope**: how much less a treated
#' patient loses each year. That is the question. It is the *[interaction](../../../docs/terms/interaction.md)* of
#' treatment and time (Module 12). In the simulation $\delta = 0.4$.
#'

#+ drift_apart
n_patients <- 30
n_visits <- 5
visits <- data.frame(patient = rep(1:n_patients, each = n_visits), time = rep(0:(n_visits - 1), n_patients))
visits$treated <- as.numeric(visits$patient > 15)
own_start <- stats::rnorm(n_patients, 0, 1)[visits$patient]
own_slope <- stats::rnorm(n_patients, 0, 0.3)[visits$patient]
visits$y <- 10 + own_start + (-0.8 + 0.4 * visits$treated + own_slope) * visits$time + stats::rnorm(nrow(visits), 0, 0.5)

fit <- lme4::lmer(y ~ treated * time + (time | patient), visits)
rows <- c("treated", "time", "treated:time")
course$show_table(data.frame(estimate = lme4::fixef(fit)[rows], standard_error = sqrt(diag(as.matrix(stats::vcov(fit))))[match(rows, names(lme4::fixef(fit)))],
                             truth = c(0, -0.8, 0.4), row.names = rows), digits = 2)

course$show_plot("drift_apart", function() {
  graphics::plot(range(visits$time), range(visits$y), type = "n", xlab = "years since the start", ylab = "lung function",
                 main = "Thin: one patient. Thick: the average of the group")
  for (treated in 0:1) {
    colour <- plots$PALETTE[[c("blue", "red")[treated + 1]]]
    group <- visits[visits$treated == treated, ]
    for (one in split(group, group$patient)) graphics::lines(one$time, one$y, col = grDevices::adjustcolor(colour, 0.25))
    graphics::lines(0:4, tapply(group$y, group$time, mean), col = colour, lwd = 5)
  }
  graphics::legend("bottomleft", bty = "n", lwd = 5, col = plots$PALETTE[c("blue", "red")], legend = c("control", "treated"))
}, width = 7, height = 4.6)

#' **What you see.** The thick lines start close together and then drift apart.
#' The row `treated:time` (the interaction) is this growing gap, per year. Its estimate is within
#' two [standard errors](../../../docs/terms/standard-error.md) of 0.4. The row `treated` is the gap at the start, and it is
#' small compared with its standard error.
#'
#' A common mistake is to read `treated` as "the effect of the treatment". In this
#' model it is only the difference at time 0.
#'

#' ## 2. People who differ, and a person who changes
#'
#' Forty people count their steps and rate their tiredness on six days. Active
#' people are less tired in general. But on a day with more steps than usual,
#' the same person is *more* tired. So the question "do steps make you tired?" has two
#' answers, with opposite signs. We separate them by splitting the steps into two
#' parts (eq. (28.3)):
#'
#' $$y_{ij} = \beta_0 + \beta_B\,\bar x_i + \beta_W\,(x_{ij} - \bar x_i) + \varepsilon_{ij}$$
#'
#' where $x_{ij}$ is the number of steps (in thousands) of person $i$ on day $j$,
#' $\bar x_i$ the average of this person, $\beta_B$ the effect *between* people
#' and $\beta_W$ the effect *within* a person.
#'

#+ between_within
n_people <- 40
usual <- stats::rnorm(n_people, 8, 2)                        # thousand steps on a usual day
days <- data.frame(person = rep(1:n_people, each = 6))
extra <- stats::rnorm(nrow(days), 0, 0.7)
days$steps <- usual[days$person] + extra
days$tired <- 50 - 2 * usual[days$person] + 1 * extra + stats::rnorm(nrow(days), 0, 0.4)

days$mean_steps <- stats::ave(days$steps, days$person)       # the person's average, on each of their rows
days$deviation <- days$steps - days$mean_steps
pooled <- stats::lm(tired ~ steps, days)
separate <- stats::lm(tired ~ mean_steps + deviation, days)
course$show_table(data.frame(estimate = c(stats::coef(pooled)["steps"], stats::coef(separate)[c("mean_steps", "deviation")]),
                             truth = c("(a mixture)", "-2", "1"), row.names = c("all days in one regression", "between people", "within a person")), digits = 2)

course$show_plot("between_within", function() {
  nine <- days[days$person <= 9, ]
  colours <- grDevices::palette.colors(9, "Set 1")
  graphics::plot(nine$steps, nine$tired, pch = 19, cex = 0.7, col = colours[nine$person], xlab = "steps (thousands)", ylab = "tiredness", main = "Nine people, six days each")
  for (person in 1:9) {
    one <- nine[nine$person == person, ]
    ends <- range(one$steps)
    graphics::lines(ends, stats::predict(stats::lm(tired ~ steps, one), data.frame(steps = ends)), col = colours[person], lwd = 2)
  }
  graphics::abline(stats::coef(separate)[1:2], lty = 2, lwd = 2)
  graphics::legend("topright", bty = "n", lty = 2, lwd = 2, legend = "between people")
}, width = 7, height = 4.6)

#' **What you see.** Each short coloured line goes up: more steps, more tired. The
#' dashed line through the people goes down. One regression on all days reports
#' a mixture that lies near the between-people value and hides the other one.
#'
#' (The regression ignores that six days come from one person. That is fine for the
#' two estimates, but not for their standard errors: use a mixed model for those.)
#'
#' Curran and Bauer (2011) review this problem and note that studies often have the
#' data to separate the two effects but do not do it. It matters for
#' biomarkers of ageing: comparing young with old people is a "between"
#' question, and following people while they age is a "within" question.
#'

#' # Part B: waiting for an event
#'
#' ## 3. Stories without an end
#'
#' Two hundred patients enter a study after an operation. We want to know how long
#' they stay free of relapse. Some relapse while we watch. Others are
#' still well when the study ends, or move to another city. For them we know only
#' that the relapse did **not** happen up to the last contact. This is
#' **right-censoring**.
#'
#' Each patient $i$ gives two numbers:
#'
#' $$\tilde T_i = \min(T_i, C_i), \qquad \delta_i = \begin{cases}1 & \text{if } T_i \le C_i \text{ (relapse seen)}\\ 0 & \text{otherwise (censored)}\end{cases}$$
#'
#' where $T_i$ is the time to relapse, $C_i$ the time at which we lose sight of the
#' patient, and $\tilde T_i$ the time we write down.
#'
#' In the simulation half of the patients relapse within 5 years. So the truth
#' for "still well after 5 years" is 0.5. What do three quick calculations give?
#'

#+ unfinished_stories
n <- 200
relapse_time <- stats::rexp(n, log(2) / 5)                   # half of them within 5 years
last_contact <- stats::runif(n, 0, 10)
time <- pmin(relapse_time, last_contact)
seen <- relapse_time <= last_contact                         # TRUE: relapse seen; FALSE: censored

shortcuts <- c("use only patients with a relapse" = mean(time[seen] > 5),
               "treat the last contact as a relapse" = mean(time > 5),
               "count everybody without a seen relapse as well" = 1 - mean(time <= 5 & seen))
course$show_table(data.frame(still_well_after_5_years = shortcuts, truth = 0.5), digits = 2)

course$show_plot("unfinished_stories", function() {
  first <- order(time[1:14])
  graphics::plot(range(0, time[first]), c(1, 14), type = "n", yaxt = "n", xlab = "years since the operation", ylab = "14 of the 200 patients",
                 main = "Some stories end with an event, others just stop")
  graphics::segments(0, 1:14, time[first], 1:14, col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::points(time[first], 1:14, pch = ifelse(seen[first], 4, 21), col = ifelse(seen[first], plots$PALETTE[["red"]], "black"), bg = "white", cex = 1.3, lwd = 2)
  graphics::legend("bottomright", bty = "n", pch = c(4, 21), col = c(plots$PALETTE[["red"]], "black"), pt.lwd = 2,
                   legend = c("relapse", "censored: still well when last seen"))
}, width = 8, height = 4.6)

#' **What you see.** All three shortcuts are far from 0.5. The first keeps only
#' the patients who relapsed soon enough to be seen. The second turns every lost
#' patient into a relapse. The third makes a lost patient well for ever.
#'
#' We need a method that uses a censored patient for as long as we watched them, and
#' not a day longer.
#'

#' ## 4. The Kaplan-Meier curve
#'
#' The trick is to go through time step by step. To be well after 5 years, a
#' patient must get past every single relapse date before that. At each date we ask only the
#' patients who are **still being watched**: what share of them gets past it?
#' Then we multiply the shares (eqs. (28.4) and (28.6)):
#'
#' $$S(t) = \Pr(T > t), \qquad \hat S(t) = \prod_{t_k \le t}\left(1 - \frac{d_k}{n_k}\right)$$
#'
#' where $S(t)$ is the **survival function**, the chance to be event-free at
#' time $t$. The $t_k$ are the times at which an event was seen, $d_k$ is the number of
#' events at $t_k$, and $n_k$ the number of patients **at risk**: neither relapsed
#' nor lost before $t_k$. The sign $\prod$ means "multiply all of these".
#'
#' Eight patients are enough to do it by hand. A plus sign means censored:
#' 1, 2+, 3, 3, 4+, 6, 7+, 8+.
#'

#+ by_hand
small_time <- c(1, 2, 3, 3, 4, 6, 7, 8)
small_seen <- c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE)

surviving <- 1
rows <- data.frame()
for (t in unique(small_time[small_seen])) {
  at_risk <- sum(small_time >= t)
  events <- sum(small_time == t & small_seen)
  surviving <- surviving * (1 - events / at_risk)
  rows <- rbind(rows, data.frame(time = t, at_risk = at_risk, events = events, share_that_gets_past = 1 - events / at_risk, S = surviving))
}
course$show_table(rows, digits = 3)

#' **What you see.** At time 1 all eight are at risk and one relapses. At time 3 only six are
#' left: one has relapsed, and the patient "2+" is gone. This patient helped at time 1 and is not
#' counted afterwards. The curve goes down only when an event is seen.
#'
#' How sure are we? **Greenwood's formula** gives the [variance](../../../docs/terms/variance.md) (eq. (28.7)):
#'
#' $$\widehat{\operatorname{Var}}\big(\hat S(t)\big) = \hat S(t)^2\sum_{t_k \le t}\frac{d_k}{n_k(n_k - d_k)}$$
#'
#' Few patients at risk (small $n_k$) make the terms large. The interval
#' $\hat S \pm 1.96\,\mathrm{SE}$ can leave the range from 0 to 1. So we compute it for
#' $\log(-\log \hat S)$, which has no limits, and transform back:
#'
#' $$\hat S(t)^{\exp(\pm 1.96\,s)}, \qquad s = \frac{\mathrm{SE}(\hat S(t))}{\hat S(t)\,|\log \hat S(t)|}$$
#'

#+ kaplan_meier_function
# Saved in the course library as biostat/survival.R
# The Kaplan-Meier curve with Greenwood's standard error and 95% limits.
#   time  the time of the event or of the last contact
#   seen  TRUE if the event was seen
# Returns one row per time with an event: time, at_risk, events, survival, se, lower, upper.
kaplan_meier <- function(time, seen) {
  seen <- as.logical(seen)
  event_times <- sort(unique(time[seen]))
  at_risk <- sapply(event_times, function(t) sum(time >= t))
  events <- sapply(event_times, function(t) sum(time[seen] == t))
  survival <- cumprod(1 - events / at_risk)
  se <- survival * sqrt(cumsum(events / (at_risk * (at_risk - events))))
  spread <- exp(1.96 * se / (survival * abs(log(survival))))
  data.frame(time = event_times, at_risk = at_risk, events = events, survival = survival, se = se,
             lower = survival^spread, upper = survival^(1 / spread))
}

# Read a Kaplan-Meier curve at the times t.
survival_at <- function(curve, t) {
  c(1, curve$survival)[findInterval(t, curve$time) + 1]
}

#' Now the 200 patients of section 3, with the package `survival` as a check.
#' Under the plot we write how many patients are still at risk.
#'

#+ kaplan_meier
survival <- course$library("survival")

curve <- survival$kaplan_meier(time, seen)
reference <- survival::survfit(survival::Surv(time, seen) ~ 1, conf.type = "log-log")
course$check(survival$survival_at(curve, 5), summary(reference, times = 5)$surv, what = "S(5)")
course$check(max(abs(curve$lower - summary(reference)$lower)), 0, tol = 1e-3, what = "the largest difference in the lower limits")
cat(sprintf("still well after 5 years: %.2f (truth 0.50)\n", survival$survival_at(curve, 5)))

# A Kaplan-Meier curve as a step line that starts at 1 and ends at `until`.
draw_curve <- function(curve, until, colour, limits = TRUE) {
  last <- curve[nrow(curve), ]
  x <- c(curve$time, until)
  if (limits) {
    corners <- rep(x, each = 2)[-1]                           # the corners of a band with steps
    lower <- rep(c(curve$lower, last$lower), each = 2)[-(2 * length(x))]
    upper <- rep(c(curve$upper, last$upper), each = 2)[-(2 * length(x))]
    graphics::polygon(c(corners, rev(corners)), c(lower, rev(upper)), border = NA, col = grDevices::adjustcolor(colour, 0.15))
  }
  graphics::lines(c(0, x), c(1, curve$survival, last$survival), type = "s", col = colour, lwd = 2)
}

course$show_plot("kaplan_meier", function() {
  graphics::par(mar = c(7, 6, 2, 2))
  graphics::plot(c(0, 10), c(0, 1), type = "n", xlab = "years since the operation", ylab = "share still well, S(t)")
  draw_curve(curve, max(time), plots$PALETTE[["blue"]])
  graphics::points(time[!seen], survival$survival_at(curve, time[!seen]), pch = "|", cex = 0.7)
  graphics::curve(0.5^(x / 5), add = TRUE, col = plots$PALETTE[["red"]], lty = 2, lwd = 2)
  graphics::mtext(sapply(seq(0, 10, 2), function(t) sum(time >= t)), side = 1, line = 5, at = seq(0, 10, 2))
  graphics::mtext("at risk:", side = 1, line = 5, at = -1.2)
  graphics::legend("topright", bty = "n", lwd = c(2, NA, 2), lty = c(1, NA, 2), pch = c(NA, "|", NA), col = c(plots$PALETTE[["blue"]], "black", plots$PALETTE[["red"]]),
                   legend = c("Kaplan-Meier, 95% limits", "censored", "truth"))
}, width = 7.5, height = 5)

#' **What you see.** The curve follows the truth, although a large part of the
#' patients is censored. On the right the band gets wide. Only a few patients are
#' left there, and one relapse more or less would move the curve a lot. After the
#' last relapse the curve stays flat. That does not mean that nobody relapses any
#' more, only that nobody was watched long enough to see it.
#'
#' Do not trust the right end of such a curve by its look. Pocock et al. (2002)
#' found many published survival plots that mislead. They recommend to show the extent of follow-up
#' and the uncertainty, and to be careful about the shape of the curve.
#'

#' ## 5. The assumption: losing sight must not depend on the risk
#'
#' Kaplan-Meier lets the watched patients speak for the lost ones. That is right if
#' the lost patients would have done as well as the others. Leung et al. (1997) point out that in most
#' observational studies the reason for censoring is unknown, so this has to be
#' assumed.
#'
#' What if patients stop coming *because* they feel worse? We simulate 5,000 patients,
#' so that chance plays no role. Half of them are frail and
#' relapse four times as fast. In the first study patients leave at random. In the
#' second, the frail patients leave much earlier than the others.
#'

#+ leaving_for_a_reason
n <- 5000
frail <- stats::runif(n) < 0.5
relapse_time <- stats::rexp(n, ifelse(frail, 0.4, 0.1))
leave <- list("leaving at random" = stats::rexp(n, 0.25), "the frail leave early" = stats::rexp(n, ifelse(frail, 0.6, 0.05)))

cat(sprintf("still well after 5 years: truth %.2f\n", 0.5 * exp(-2) + 0.5 * exp(-0.5)))
found <- lapply(leave, function(left) survival$kaplan_meier(pmin(relapse_time, left), relapse_time <= left))
for (name in names(leave)) {
  cat(sprintf("  %s: Kaplan-Meier %.2f, censored %.0f%%\n", name, survival$survival_at(found[[name]], 5), 100 * mean(relapse_time > leave[[name]])))
}
course$show_plot("leaving_for_a_reason", function() {
  graphics::curve(0.5 * exp(-0.4 * x) + 0.5 * exp(-0.1 * x), 0, 8, ylim = c(0, 1), lty = 2, lwd = 2, xlab = "years", ylab = "share still well")
  for (i in 1:2) draw_curve(found[[i]][found[[i]]$time <= 8, ], 8, plots$PALETTE[[c("blue", "red")[i]]], limits = FALSE)
  graphics::legend("topright", bty = "n", lwd = 2, lty = c(2, 1, 1), col = c("black", plots$PALETTE[c("blue", "red")]), legend = c("truth", names(leave)))
}, width = 7, height = 4.6)

#' **What you see.** In both studies about half of the patients are censored.
#' With random leaving the curve is right. When the frail leave
#' early, the curve is too high: the healthy ones remain and speak for all.
#' Nothing in the data shows the error. You have to ask *why* patients left.
#'

#' ## 6. Two curves: the log-rank test
#'
#' Now a trial: 200 patients get a new drug, 200 do not. The drug halves the rate
#' of relapse. Are two curves different by more than chance?
#'
#' We go again from event to event. Suppose the drug does nothing. When a relapse
#' happens and 40 of the 100 patients at risk are treated, the chance that it hits
#' a treated patient is 40/100. So we expect 0.4 relapses among the treated. We add up what we expect and what
#' we see (eq. (28.8)):
#'
#' $$Z = \frac{\sum_k (d_{1k} - E_{1k})}{\sqrt{\sum_k V_k}}, \qquad E_{1k} = d_k\frac{n_{1k}}{n_k}, \qquad V_k = \frac{d_k (n_k - d_k)\, n_{1k}\, n_{0k}}{n_k^2 (n_k - 1)}$$
#'
#' where, at event time $t_k$, $d_{1k}$ is the number of events among the treated and $E_{1k}$ the
#' number expected. $n_{1k}$ and $n_{0k}$ are the treated and untreated patients at
#' risk, $n_k = n_{1k} + n_{0k}$, and $V_k$ is the variance (from the [hypergeometric](../../../docs/terms/hypergeometric-distribution.md) distribution, the same
#' one as in Fisher's test, Module 07). If the drug does nothing, $Z$ is close to a standard
#' normal variable.
#'

#+ log_rank_function
# Saved in the course library as biostat/survival.R
# Log-rank test of group 1 against group 0. Returns observed, expected, z and p for group 1.
log_rank <- function(time, seen, group) {
  seen <- as.logical(seen)
  observed <- expected <- variance <- 0
  for (t in unique(time[seen])) {
    n_all <- sum(time >= t)
    n_1 <- sum(time >= t & group == 1)
    d_all <- sum(time == t & seen)
    observed <- observed + sum(time == t & seen & group == 1)
    expected <- expected + d_all * n_1 / n_all
    if (n_all > 1) variance <- variance + d_all * (n_all - d_all) * n_1 * (n_all - n_1) / (n_all^2 * (n_all - 1))
  }
  z <- (observed - expected) / sqrt(variance)
  list(observed = observed, expected = expected, z = z, p = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
}

#+ two_curves
survival <- course$library("survival")

drug <- rep(0:1, each = 200)
relapse_time <- stats::rexp(400, log(2) / 5 * ifelse(drug == 1, 0.5, 1))
last_contact <- stats::runif(400, 0, 12)
time <- pmin(relapse_time, last_contact)
seen <- relapse_time <= last_contact

test <- survival$log_rank(time, seen, drug)
reference <- survival::survdiff(survival::Surv(time, seen) ~ drug)
course$check(test$p, stats::pchisq(reference$chisq, 1, lower.tail = FALSE), what = "the log-rank p-value")
cat(sprintf("relapses among the treated: seen %.0f, expected without an effect %.1f;  z = %.2f, p = %.1g\n", test$observed, test$expected, test$z, test$p))

course$show_plot("two_curves", function() {
  graphics::plot(c(0, 12), c(0, 1), type = "n", xlab = "years", ylab = "share still well")
  for (g in 0:1) draw_curve(survival$kaplan_meier(time[drug == g], seen[drug == g]), max(time[drug == g]), plots$PALETTE[[c("red", "blue")[g + 1]]])
  graphics::legend("topright", bty = "n", lwd = 2, col = plots$PALETTE[c("red", "blue")], legend = c("control", "drug"))
}, width = 7, height = 4.6)

#' **What you see.** The treated patients have clearly fewer relapses than we
#' would expect if the drug did nothing, and the [p-value](../../../docs/terms/p-value.md) is small. The test uses the whole curves, not one chosen
#' year.
#'

#' ## 7. How large is the effect? The Cox model
#'
#' A p-value does not say how much the drug helps. For this we need the **hazard**:
#' the rate of events at time $t$ among those who are still event-free (eqs. (28.4)-(28.5)):
#'
#' $$h(t) = \lim_{\Delta \to 0}\frac{\Pr(t \le T < t + \Delta \mid T \ge t)}{\Delta}, \qquad S(t) = \exp\left(-\int_0^t h(u)\,du\right)$$
#'
#' where $\Delta$ is a short piece of time. A hazard of 0.14 per year means: of 100 patients who are well
#' today, about 1.2 relapse in the next month. The **Cox model** says that the drug multiplies the
#' hazard by a constant (eq. (28.9)):
#'
#' $$h(t \mid A) = h_0(t)\,e^{\beta A}$$
#'
#' where $A$ is 1 with the drug and 0 without, $h_0(t)$ is the hazard without the
#' drug, and $e^\beta$ is the **hazard ratio**.
#'
#' Cox's idea was to estimate $\beta$ without knowing $h_0(t)$ at all. Again we look at
#' one relapse at a time and ask: *given* that somebody relapses now, how likely is it that it is
#' this patient? (eq. (28.10))
#'
#' $$L(\beta) = \prod_{\text{relapses } i}\frac{e^{\beta A_i}}{\sum_{j \text{ at risk}} e^{\beta A_j}}$$
#'
#' The unknown $h_0(t)$ is in the numerator and in the denominator, and
#' cancels. We compute $\log L$ for many hazard ratios and take the best.
#'

#+ partial_likelihood
log_partial_likelihood <- function(beta) {
  weight <- exp(beta * drug)
  sum(sapply(which(seen), function(i) beta * drug[i] - log(sum(weight[time >= time[i]]))))
}

ratios <- exp(seq(log(0.2), log(1.5), length.out = 400))
heights <- sapply(log(ratios), log_partial_likelihood)
best <- ratios[which.max(heights)]
inside <- ratios[heights > max(heights) - 1.92]              # Module 04: these hazard ratios fit almost as well

cox <- survival::coxph(survival::Surv(time, seen) ~ drug)
limits <- exp(stats::confint(cox))
cat(sprintf("by hand: hazard ratio %.2f, 95%% interval %.2f to %.2f\n", best, min(inside), max(inside)))
cat(sprintf("coxph:   hazard ratio %.2f, 95%% interval %.2f to %.2f\n", exp(stats::coef(cox)), limits[1], limits[2]))

course$show_plot("partial_likelihood", function() {
  graphics::plot(ratios, heights, type = "l", lwd = 2, col = plots$PALETTE[["blue"]], xlab = "hazard ratio", ylab = "log partial likelihood")
  graphics::rect(min(inside), min(heights) - 5, max(inside), max(heights) + 5, border = NA, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.12))
  graphics::abline(v = best, col = plots$PALETTE[["red"]], lwd = 2)
  graphics::abline(v = 1, lty = 2)
  graphics::legend("topright", bty = "n", lwd = c(2, 8, 1), lty = c(1, 1, 2), col = c(plots$PALETTE[["red"]], grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.2), "black"),
                   legend = c(sprintf("best: %.2f", best), "95% interval", "no effect"))
}, width = 6.5, height = 4.4)

#' **What you see.** The curve has one top, and the package finds the same place. The true
#' value 0.5 lies inside the interval, which is wide.
#'
#' A hazard ratio of 0.5 means: at every moment, a treated patient who is still well has
#' half the *rate* of relapse. It does **not** mean twice as many years, and not half as
#' many relapses in the end.
#'

#' ### Example 1: Why events count, not patients
#'
#' **Goal.** See how far a hazard ratio from one study can be from the truth, and
#' what decides this. If the hazard is constant, it is simply events divided by
#' years of watching. So we can simulate thousands of studies quickly.
#'

#+ example_1
# Hazard ratio (from events per year of watching) and number of events.
one_study <- function(n_per_group, study_years) {
  group <- rep(0:1, each = n_per_group)
  relapse <- stats::rexp(2 * n_per_group, log(2) / 5 * ifelse(group == 1, 0.5, 1))
  watched <- pmin(relapse, study_years)
  event <- relapse <= study_years
  rate <- sapply(0:1, function(g) sum(event[group == g]) / sum(watched[group == g]))
  c(ratio = rate[2] / rate[1], events = sum(event))
}

settings <- list("100 per group, 6 years" = c(100, 6), "500 per group, 1 year" = c(500, 1), "500 per group, 6 years" = c(500, 6))
rows <- lapply(settings, function(setting) {
  studies <- replicate(1000, one_study(setting[1], setting[2]))
  data.frame(events = mean(studies["events", ]), from_95 = stats::quantile(studies["ratio", ], 0.025), to_95 = stats::quantile(studies["ratio", ], 0.975),
             SD_of_log_ratio = stats::sd(log(studies["ratio", ])), two_over_sqrt_events = 2 / sqrt(mean(studies["events", ])))
})
course$show_table(do.call(rbind, rows), digits = 2)

#' **What you see.** The first two studies have about the same number of
#' events and are about equally unsure, although the second has five times as many
#' patients. The third study has many more events and is much more precise.
#'
#' **Why.** Only an event tells us which group was hit. With two groups of equal size
#' the standard error of the log hazard ratio is about $2/\sqrt d$, where $d$ is
#' the number of events (Schoenfeld 1983). To make a trial more precise, include
#' more patients *or* watch longer.
#'
#' You may also hear "at least 10 events for every variable in the model".
#' Vittinghoff and McCulloch (2007) tested this rule by simulation and found it
#' often too strict. Treat it as a warning, not a law.
#'

#' ## 8. When one hazard ratio is not enough
#'
#' The Cox model assumes that the hazard ratio is the same on every day (**proportional
#' hazards**). Some treatments need time to work. Xu et al. (2017) describe this for
#' cancer vaccines: the curves run together at first and separate later. A log-rank
#' test that ignores this loses [power](../../../docs/terms/power.md).
#'
#' We simulate a drug that does nothing for two years and then cuts the hazard to 0.4 of
#' its value. The same trial is analysed after 2, 4, 6 and 10 years. We
#' also compute the average time without relapse up to year $\tau$, the **restricted mean survival time** (eq. (28.12)):
#'
#' $$\mathrm{RMST}(\tau) = \int_0^\tau S(t)\,dt$$
#'
#' This is the area under the survival curve up to a chosen time $\tau$. It
#' needs no assumption about hazards, and it is measured in years.
#'

#+ restricted_mean_function
# Saved in the course library as biostat/survival.R
# Average event-free time up to `horizon`: the area under the Kaplan-Meier curve.
restricted_mean <- function(time, seen, horizon) {
  curve <- kaplan_meier(time, seen)
  curve <- curve[curve$time < horizon, ]
  sum(diff(c(0, curve$time, horizon)) * c(1, curve$survival))
}

#+ late_effect
survival <- course$library("survival")

n <- 2000
drug <- rep(0:1, each = n / 2)
relapse_time <- stats::rexp(n, 0.2)                                            # without the drug: 0.2 per year
late <- drug == 1 & relapse_time > 2
relapse_time[late] <- 2 + (relapse_time[late] - 2) / 0.4                       # after year 2 the clock runs slower

rows <- lapply(c(2, 4, 6, 10), function(years) {
  time <- pmin(relapse_time, years)
  seen <- relapse_time <= years
  means <- sapply(0:1, function(g) survival$restricted_mean(time[drug == g], seen[drug == g], years))
  data.frame(hazard_ratio = exp(stats::coef(survival::coxph(survival::Surv(time, seen) ~ drug))), years_gained_RMST = means[2] - means[1],
             row.names = sprintf("study of %d years", years))
})
course$show_table(do.call(rbind, rows), digits = 2)

course$show_plot("late_effect", function() {
  time <- pmin(relapse_time, 10)
  grid <- seq(0, 10, length.out = 300)
  shares <- sapply(0:1, function(g) survival$survival_at(survival$kaplan_meier(time[drug == g], relapse_time[drug == g] <= 10), grid))
  graphics::matplot(grid, shares, type = "n", ylim = c(0, 1), xlab = "years", ylab = "share still well")
  graphics::polygon(c(grid, rev(grid)), c(shares[, 1], rev(shares[, 2])), border = NA, col = "grey85")
  graphics::matlines(grid, shares, lty = 1, lwd = 2, col = plots$PALETTE[c("red", "blue")])
  graphics::abline(v = 2, lty = 3)
  graphics::text(2.1, 0.05, "the drug starts to work", adj = 0)
  graphics::legend("topright", bty = "n", lwd = c(2, 2, 8), col = c(plots$PALETTE[c("red", "blue")], "grey85"), legend = c("control", "drug", "years gained, up to year 10"))
}, width = 7, height = 4.6)

#' **What you see.** One drug, the same patients, four different hazard
#' ratios. The study of two years finds nothing. Later the hazard ratio falls, because more
#' and more of the "working" years enter the average. No row shows the values we
#' put in, which were 1 and then 0.4.
#'
#' This happens in real trials. Hernan (2010) discusses the Women's Health
#' Initiative. The hazard ratio of heart disease with hormone therapy was reported as 1.24. But
#' it was 1.81 in the first year and 0.70 after the fifth.
#'
#' What to do?
#'
#' - Always show the survival curves.
#' - Give a difference that can be read on them: the share without an event at a chosen
#'   time, or the years gained up to $\tau$. Royston and Parmar (2013) and Uno et al. (2014)
#'   recommend such measures when the hazard ratio is not constant.
#' - Choose $\tau$ before you see the data, and report it.
#'
#' There are tests for proportional hazards (eq. (28.11), used in Module 28b). Stensrud and
#' Hernan (2020) argue against relying on them: the ratio is hardly ever
#' exactly constant, so a large p-value mostly means that the study was too small to
#' see it.
#'

#' ### Example 2: A harmful drug that seems to protect later
#'
#' **Goal.** In that trial the hazard ratio fell below 1 after five years. Did the
#' therapy become protective? Suppose 1 in 5 women is susceptible, with a hazard of 0.3 per
#' year. The others have 0.005. The therapy multiplies *every* woman's hazard by 1.8, on
#' every day. Which hazard ratio does the study see in each year?
#'

#+ example_2
# Share of women without the disease at time t (no chance involved).
share_well <- function(t, factor) 0.2 * exp(-0.3 * factor * t) + 0.8 * exp(-0.005 * factor * t)

# Share that falls ill during the year, among those who were well when it began.
risk_in_year <- function(year, factor) 1 - share_well(year, factor) / share_well(year - 1, factor)

years <- 1:10
seen_ratio <- log(1 - risk_in_year(years, 1.8)) / log(1 - risk_in_year(years, 1))      # average hazards of the year
cat("hazard ratio seen in years 1 to 10:", format(round(seen_ratio, 2), nsmall = 2), "\n")
cat(sprintf("well after 10 years: %.3f with therapy, %.3f without\n", share_well(10, 1.8), share_well(10, 1)))

course$show_plot("built_in_selection", function() {
  graphics::plot(years, seen_ratio, type = "o", pch = 19, lwd = 2, col = plots$PALETTE[["blue"]], ylim = c(0.8, 1.85), xlab = "year of the study", ylab = "hazard ratio in this year")
  graphics::abline(h = 1.8, col = plots$PALETTE[["red"]], lwd = 2)
  graphics::abline(h = 1, lty = 2)
  graphics::legend("right", bty = "n", lwd = 2, pch = c(19, NA), col = plots$PALETTE[c("blue", "red")], legend = c("what the study sees", "what happens to every woman"))
}, width = 6.5, height = 4.2)

#' **What you see.** The hazard ratio starts at 1.65, falls, and is below 1 from year 5 to
#' year 9. Yet the therapy harms every woman on every day, and at year 10 fewer treated women are well.
#'
#' **Why.** The therapy makes the susceptible women ill sooner. After some
#' years few of them are left in the therapy group, and more are left in the other one. The groups were
#' equal at the start, but those who are *still well* are no longer equal. (In year 10
#' the ratio rises again: by then few susceptible women are left in either group.) Hernan (2010) calls
#' this the built-in [selection bias](../../../docs/terms/selection-bias-and-immortal-time.md) of the hazard ratio. We chose the numbers here, so
#' this shows that it *can* explain the trial, not that it does.
#'

#' ## 9. Two kinds of event: competing risks
#'
#' Older patients can die of something else before they relapse. After that a relapse is
#' impossible. This is a **competing risk**. It is tempting to treat
#' these deaths as censored and to report $1 - \hat S$ as the chance of relapse. But a
#' censored patient is one who *could still* relapse. The dead cannot.
#'
#' The correct quantity is the **cumulative incidence** (eq. (28.13)):
#'
#' $$\mathrm{CIF}(t) = \sum_{t_k \le t}\hat S_{\text{any}}(t_{k-1})\,\frac{r_k}{n_k}$$
#'
#' where $\hat S_{\text{any}}(t_{k-1})$ is the share of patients who had *neither* event before $t_k$, $r_k$
#' is the number of relapses at $t_k$, and $n_k$ the number at risk. In words: to relapse now, you must
#' first have got here alive and well.
#'

#+ cumulative_incidence_function
# Saved in the course library as biostat/survival.R
# Chance of an event of type `which_kind` over time, when other types can prevent it.
#   kind  0 for censored, 1, 2, ... for the type of event
cumulative_incidence <- function(time, kind, which_kind = 1) {
  any_event <- kaplan_meier(time, kind > 0)
  free_before <- c(1, any_event$survival[-nrow(any_event)])
  of_this_type <- sapply(any_event$time, function(t) sum(time == t & kind == which_kind))
  data.frame(time = any_event$time, incidence = cumsum(free_before * of_this_type / any_event$at_risk))
}

#+ competing_risks
survival <- course$library("survival")

n <- 2000
relapse_time <- stats::rexp(n, 0.10)
death_time <- stats::rexp(n, 0.15)
last_contact <- stats::runif(n, 2, 14)
time <- pmin(relapse_time, death_time, last_contact)
kind <- ifelse(time == last_contact, 0, ifelse(time == relapse_time, 1, 2))          # 0 censored, 1 relapse, 2 death

as_censored <- survival$kaplan_meier(time, kind == 1)
incidence <- survival$cumulative_incidence(time, kind)
truth <- mean(relapse_time <= 10 & relapse_time < death_time)                        # everybody watched to the end
course$show_table(data.frame(chance_of_a_relapse_within_10_years = c(truth, 1 - survival$survival_at(as_censored, 10),
                                                                    max(incidence$incidence[incidence$time <= 10])),
                             row.names = c("what happened to the 2,000", "1 - Kaplan-Meier, deaths as censored", "cumulative incidence")), digits = 2)

course$show_plot("competing_risks", function() {
  graphics::plot(as_censored$time, 1 - as_censored$survival, type = "s", lwd = 2, col = plots$PALETTE[["red"]], xlim = c(0, 12), ylim = c(0, 0.8),
                 xlab = "years", ylab = "chance of a relapse")
  graphics::lines(incidence$time, incidence$incidence, type = "s", lwd = 2, col = plots$PALETTE[["blue"]])
  graphics::points(10, truth, pch = 19, cex = 1.4)
  graphics::legend("topleft", bty = "n", lwd = c(2, 2, NA), pch = c(NA, NA, 19), col = c(plots$PALETTE[c("red", "blue")], "black"),
                   legend = c("1 - Kaplan-Meier", "cumulative incidence", "what really happened"))
}, width = 7, height = 4.6)

#' **What you see.** Kaplan-Meier promises far more relapses than there are. It answers
#' "how many would relapse if nobody could die?", which describes no real patient. The cumulative incidence matches what
#' happened.
#'
#' Austin et al. (2016) state this as a rule: use the cumulative incidence function
#' to estimate the chance of an event when there are competing risks. The error does not go
#' away when the two kinds of event are independent, as they are here.
#'

#' ## 10. What to do when
#'
#' | Question or situation | Use |
#' |---|---|
#' | Do groups change differently over time? | mixed model with random slopes; read treatment x time |
#' | A predictor that varies between and within people | the person's mean and the deviation from it, both in the model |
#' | What share is event-free at 5 years? | Kaplan-Meier with limits and numbers at risk |
#' | Are two curves different? | log-rank test |
#' | How large is the effect, with [covariates](../../../docs/terms/covariate.md)? | Cox model, with the interval, and the curves beside it |
#' | The effect comes late, or the curves cross | difference at a chosen time, or RMST |
#' | Another event makes yours impossible | cumulative incidence |
#' | Patients left because they were worse | no method above repairs this; find out why they left |
#' | Groups defined by something that happens *later* ("responders") | immortal time [bias](../../../docs/terms/bias.md), Module 28b |
#'

#' ## What to take away
#'
#' 1. In a study over time the treatment effect is the difference in *change*.
#' 2. A difference between people is not a change within a person.
#' 3. A censored patient counts for as long as they were watched. Do not drop
#'    them, and do not count them as an event.
#' 4. Kaplan-Meier assumes that leaving has nothing to do with the risk.
#' 5. The number of events decides how precise a survival study is.
#' 6. A hazard ratio is an average over the years of the study. Show the curves too.
#' 7. If another event can come first, use the cumulative incidence.
#'
#' ## Sources
#'
#' - Austin PC, Lee DS, Fine JP (2016). Introduction to the analysis of survival data in the presence of competing risks. *Circulation* 133(6):601-609. [doi](https://doi.org/10.1161/CIRCULATIONAHA.115.017719)
#' - Curran PJ, Bauer DJ (2011). The disaggregation of within-person and between-person effects in longitudinal models of change. *Annual Review of Psychology* 62:583-619. [doi](https://doi.org/10.1146/annurev.psych.093008.100356)
#' - Hernan MA (2010). The hazards of hazard ratios. *Epidemiology* 21(1):13-15. [doi](https://doi.org/10.1097/EDE.0b013e3181c1ea43)
#' - Leung KM, Elashoff RM, Afifi AA (1997). Censoring issues in survival analysis. *Annual Review of Public Health* 18:83-104. [doi](https://doi.org/10.1146/annurev.publhealth.18.1.83)
#' - Pocock SJ, Clayton TC, Altman DG (2002). Survival plots of time-to-event outcomes in clinical trials: good practice and pitfalls. *Lancet* 359:1686-1689. [doi](https://doi.org/10.1016/S0140-6736(02)08594-X)
#' - Royston P, Parmar MKB (2013). Restricted mean survival time: an alternative to the hazard ratio for the design and analysis of randomized trials with a time-to-event outcome. *BMC Medical Research Methodology* 13:152. [doi](https://doi.org/10.1186/1471-2288-13-152)
#' - Schoenfeld DA (1983). Sample-size formula for the proportional-hazards regression model. *Biometrics* 39(2):499-503. [PubMed](https://pubmed.ncbi.nlm.nih.gov/6354290/)
#' - Stensrud MJ, Hernan MA (2020). Why test for proportional hazards? *JAMA* 323(14):1401-1402. [doi](https://doi.org/10.1001/jama.2020.1267)
#' - Uno H, et al. (2014). Moving beyond the hazard ratio in quantifying the between-group difference in survival analysis. *Journal of Clinical Oncology* 32(22):2380-2385. [doi](https://doi.org/10.1200/JCO.2014.55.2208)
#' - Vittinghoff E, McCulloch CE (2007). Relaxing the rule of ten events per variable in logistic and Cox regression. *American Journal of Epidemiology* 165(6):710-718. [doi](https://doi.org/10.1093/aje/kwk052)
#' - Xu Z, Zhen B, Park Y, Zhu B (2017). Designing therapeutic cancer vaccine trials with delayed treatment effect. *Statistics in Medicine* 36(4):592-605. [doi](https://doi.org/10.1002/sim.7157)
#'
#' **Next:** [Module 31 Prediction and validation](31_prediction_and_validation.nb.html).
#'
