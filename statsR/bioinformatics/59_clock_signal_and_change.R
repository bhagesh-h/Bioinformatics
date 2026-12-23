#' ---
#' title: "Module 59 - Where clock signal comes from, and clocks measured over time"
#' output: html_notebook
#' ---
#'

#' # Module 59: Where clock signal comes from, and clocks measured over time
#'
#' **Curriculum link:** Topic 59, equations (59.1)-(59.7)
#' ([Topic 59](../../../docs/topics/topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md))
#' **Assumes:** `14`, `31`, `53`, `54`.
#' **Reading order:** step 57 of 74, about 105 minutes.
#'
#' **Next:** [Module 57 Reading real tool output](57_reading_tool_output.nb.html).

#' ## Where we are
#'
#' Module 54 built a clock. This module asks what a clock measures and how
#' to use one well. The questions come from recent papers:
#'
#' - Can a clock be built from **pure chance**? Meyer and Schumacher (2024)
#'   built accurate clocks from simulated random changes. We see why.
#' - Why do clocks **bend** at old ages, and why can a whole tissue be
#'   predicted too old? A simple model of methylation as a two-state switch
#'   (Okada 2024; Grosser and Metzler 2020) explains both.
#' - Methylation also becomes more **variable** with age. Variably methylated
#'   positions ([VMPs](../../../docs/terms/variably-methylated-position.md)) need a test for a change in [variance](../../../docs/terms/variance.md), not in mean
#'   (Jacques et al. 2026; Phipson and Oshlack 2014 give a test for comparing
#'   groups).
#' - With **repeated** clock measurements, which time variable goes in the
#'   model, and how well can a person's own pace be measured (Grossbach et al.
#'   2024)?
#' - Clocks from **single cells** average groups of cells into "[pseudocells](../../../docs/terms/pseudocell.md)"
#'   (Li et al. 2025). Then the split into training and test must be by
#'   [donor](../../../docs/terms/donor.md).

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a clock from accumulated random change, eq. (59.1) | `glmnet::cv.glmnet` |
#' | the two-state switch: saturation and tissue rates, eq. (59.2) | |
#' | relative age across species, eq. (59.3) | |
#' | a test for variance changing with age ([Breusch-Pagan](../../../docs/terms/breusch-pagan-test.md)), eq. (59.4); methylation [entropy](../../../docs/terms/entropy.md), eq. (59.5) | `stats::lm.fit` twice |
#' | repeated clocks: the time variable, and the reliability of a personal pace, eq. (59.6) | `lme4::lmer` |
#' | pseudocells and donor-level splits, eq. (59.7) | |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
testing <- course$library("testing")

course$setup("59_clock_signal_and_change")
set.seed(59)

#' ## 1. A clock from pure chance
#'
#' Start every person from the same **ground state**: 1,000 features with
#' values drawn once between 0 and 1, like methylation levels at birth. Each
#' year, add a small random change to every feature, independently, and keep
#' the value between 0 and 1 (eq. (59.1)):
#'
#' $$x_j(k) = \min\big(1, \max\big(0,\ x_j(k-1) + \varepsilon_{jk}\big)\big), \qquad \varepsilon_{jk} \sim N(0, \sigma^2), \quad x_j(0) = g_j$$
#'
#' where $x_j(k)$ is feature $j$ after $k$ years, $g_j$ its ground state and
#' $\sigma = 0.05$ (the value Meyer and Schumacher used). Nothing here is
#' programmed: no feature has a direction. Can an [elastic net](../../../docs/terms/lasso-and-ridge-regression.md) still
#' predict age?
#'
#' We simulate 600 people aged 1 to 100, train on 400 and test on 200. As a
#' check, we repeat it **without** the limits at 0 and 1.

#+ clock_from_noise
random_change <- function(ground, ages, sigma, bounded = TRUE) {
  # Each person starts at `ground` and takes one random step per year of age
  # (eq. (59.1)); with `bounded`, values are kept in [0, 1].
  X <- matrix(ground, length(ages), length(ground), byrow = TRUE)
  for (year in seq_len(max(ages))) {
    alive <- ages >= year
    X[alive, ] <- X[alive, ] + stats::rnorm(sum(alive) * length(ground), 0, sigma)
    if (bounded) X <- pmin(pmax(X, 0), 1)
  }
  X
}

ground <- stats::runif(1000)
ages <- sample(1:100, 600, replace = TRUE)
train <- seq_len(600) <= 400
fits <- list()
rows <- list()
for (bounded in c(TRUE, FALSE)) {
  X <- random_change(ground, ages, 0.05, bounded)
  cv <- glmnet::cv.glmnet(X[train, ], ages[train], alpha = 0.5, nfolds = 5)
  predicted <- as.vector(stats::predict(cv, X[!train, ], s = "lambda.min"))
  fits[[as.character(bounded)]] <- list(X = X, predicted = predicted)
  rows[[length(rows) + 1]] <- data.frame(values_kept_in_0_1 = bounded,
    features_kept = sum(as.vector(stats::coef(cv, s = "lambda.min"))[-1] != 0),
    test_r = if (stats::sd(predicted) > 0) stats::cor(predicted, ages[!train]) else NA,   # NA: constant prediction
    median_absolute_error_years = stats::median(abs(predicted - ages[!train])))
}
course$show_table(do.call(rbind, rows), digits = 3)

#+ fig_clock_from_noise
X <- fits[["TRUE"]]$X
predicted <- fits[["TRUE"]]$predicted
course$show_plot("clock_from_noise", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(ages[!train], predicted, pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]],
                 xlab = "age (years of random change)", ylab = "predicted age", main = "A clock from random noise")
  graphics::abline(0, 1, lty = 2, col = plots$PALETTE[["grey"]])
  bands <- list(c(0, 0.1), c(0.45, 0.55), c(0.9, 1))
  colours <- c(plots$PALETTE[["red"]], plots$PALETTE[["grey"]], plots$PALETTE[["blue"]])
  present <- sort(unique(ages))
  graphics::plot(NA, xlim = c(1, 100), ylim = c(0, 1), xlab = "age", ylab = "mean feature value",
                 main = "The limits turn spreading into drift")
  for (k in seq_along(bands)) {
    features <- ground >= bands[[k]][1] & ground <= bands[[k]][2]
    means <- sapply(present, function(a) mean(X[ages == a, features, drop = FALSE]))
    graphics::lines(present, means, col = colours[k], lwd = 1.5)
  }
  graphics::legend("bottomright", bty = "n", cex = 0.7, lwd = 1.5, col = colours,
                   legend = c("start between 0 and 0.1", "start between 0.45 and 0.55", "start between 0.9 and 1"))
}, width = 9, height = 4)

#' **What you see.** With the limits, the clock predicts age well from pure
#' noise. Without them, it cannot: the elastic net keeps almost no features
#' and predicts about the mean age for everyone. A random walk has the same
#' mean at every age, and a linear clock can only use changes in the mean.
#' Meyer and Schumacher (2024) report the same: no clock without the limits,
#' an accurate one with them. The right panel shows the mechanism. Features
#' that start near 0 or 1 cannot spread past the limit, so their mean moves
#' inward year by year; features starting in the middle spread both ways and
#' their mean stays put. Real methylation is bounded the same way, and young
#' methylomes sit near 0 and 1 at most [CpGs](../../../docs/terms/cpg.md).
#'
#' So an accurate clock does not show that aging follows a programme; any
#' accumulation of random change from a shared starting point produces one.
#' Meyer and Schumacher also found that their noise-based clock responded to
#' smoking and reprogramming, so a clock's response to an intervention can
#' mean the intervention changed the amount of accumulated noise.

#' ## 2. A CpG as a two-state switch: why clocks bend
#'
#' A CpG on one DNA copy is methylated or not. Let it gain methylation at
#' rate $a$ per year and lose it at rate $b$. The share $m(t)$ of methylated
#' copies in a tissue then follows $dm/dt = a(1 - m) - bm$, whose solution
#' is (eq. (59.2)):
#'
#' $$m(t) = \pi + (m_0 - \pi)\,e^{-(a + b)t}, \qquad \pi = \frac{a}{a + b}$$
#'
#' where $m_0$ is the level at birth and $\pi$ the level it settles at. The
#' change is nearly linear while $(a + b)t$ is small and then **saturates**.
#' A linear clock trained on adults aged 20 to 60 therefore expects more
#' change after 60 than happens, and predicts old people too young.
#'
#' The rates also differ between tissues: a tissue that divides more often
#' loses methylation faster (passive demethylation, Okada 2024). A clock
#' applied to a tissue whose rates are higher than in its training tissue
#' predicts the people in it too old, as a group.
#'
#' We simulate 200 CpGs with $a + b$ between 0.01 and 0.04 per year, settling
#' levels near 0.1 or 0.9, people whose own rate varies by about 10%, and
#' measurement noise.

#+ fig_clock_bends
n_cpg <- 200
speed <- stats::runif(n_cpg, 0.01, 0.04)                          # a + b
settle <- ifelse(stats::runif(n_cpg) < 0.5, 0.1, 0.9)             # pi
start <- ifelse(settle < 0.5, stats::runif(n_cpg, 0.6, 0.9), stats::runif(n_cpg, 0.1, 0.4))

switch_methylation <- function(age, person_rate, tissue_rate) {
  # Eq. (59.2) per CpG and person, plus measurement noise (SD 0.02).
  t <- age * person_rate
  m <- sweep(exp(-outer(t, speed * tissue_rate)), 2, start - settle, "*")
  m <- sweep(m, 2, settle, "+")
  m + matrix(stats::rnorm(length(m), 0, 0.02), nrow(m))
}

age_train <- stats::runif(500, 20, 60)
age_test <- stats::runif(500, 20, 95)
person <- function(n) stats::rlnorm(n, 0, 0.1)
B_train <- switch_methylation(age_train, person(500), 1.0)
B_test <- switch_methylation(age_test, person(500), 1.0)
B_tissue <- switch_methylation(age_test, person(500), 1.3)
switch_clock <- glmnet::cv.glmnet(B_train, age_train, alpha = 0.5, nfolds = 5)
pred_test <- as.vector(stats::predict(switch_clock, B_test, s = "lambda.min"))
pred_tissue <- as.vector(stats::predict(switch_clock, B_tissue, s = "lambda.min"))
band <- cut(age_test, c(20, 40, 60, 80, 95))
course$show_table(data.frame(age_band = levels(band),
                             same_tissue = as.vector(tapply(pred_test - age_test, band, mean)),
                             tissue_with_30pc_faster_rates = as.vector(tapply(pred_tissue - age_test, band, mean))),
                  digits = 2)

course$show_plot("clock_bends", function() {
  graphics::plot(age_test, pred_test, pch = 19, cex = 0.4, col = plots$PALETTE[["blue"]],
                 ylim = range(c(pred_test, pred_tissue, 20, 95)), xlab = "age", ylab = "predicted age",
                 main = "Saturation bends the clock after the training range (to 60)")
  graphics::points(age_test, pred_tissue, pch = 19, cex = 0.4, col = grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.6))
  graphics::abline(0, 1, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::abline(v = 60, lty = 3, col = plots$PALETTE[["light"]])
  graphics::legend("topleft", bty = "n", cex = 0.8, pch = 19, col = c(plots$PALETTE[["blue"]], plots$PALETTE[["orange"]]),
                   legend = c("same tissue", "tissue with faster rates"))
}, width = 7, height = 4)

#' **What you see.** The table gives the mean error (predicted minus true
#' age) in each age band. Inside the training range (20 to 60) it is close
#' to zero. After 60 the CpGs saturate, change less per year than the clock
#' expects, and the old are predicted too young, more so the older they are.
#' In the faster tissue the young and middle-aged are predicted about 9 years
#' too old; at older ages saturation pulls the other way. Neither error is
#' about the person: both come from the shape of eq. (59.2) and from where
#' the clock was trained.
#'
#' Horvath's log-linear age transform (Module 54, eq. (54.2)) handles the
#' fast change in childhood. Clocks across mammals go further and measure age
#' **relative to the species' lifespan** (Lu et al. 2023, eq. (59.3)):
#'
#' $$\text{RelativeAge} = \frac{\text{Age} + G}{L + G}, \qquad \text{loglogAge} = -\log\big(-\log(\text{RelativeAge})\big)$$
#'
#' where $G$ is the gestation time and $L$ the maximum lifespan of the species
#' (both in years). RelativeAge lies between 0 and 1; the double log maps it
#' to the whole real line, so a [linear model](../../../docs/terms/linear-regression.md) can predict it.

#+ relative_age
species <- list(human = c(gestation = 0.77, lifespan = 122.5), mouse = c(gestation = 0.05, lifespan = 4.0))
# Age relative to the species' lifespan (eq. (59.3)).
relative_age <- function(age, gestation, lifespan) (age + gestation) / (lifespan + gestation)
r_mouse <- relative_age(2.0, species$mouse[["gestation"]], species$mouse[["lifespan"]])
human_age <- r_mouse * (species$human[["lifespan"]] + species$human[["gestation"]]) - species$human[["gestation"]]
cat(sprintf("a 2-year-old mouse: relative age %.3f, loglogAge %.3f\n", r_mouse, -log(-log(r_mouse))))
cat(sprintf("a human at the same relative age is %.1f years old\n", human_age))

#' **What you see.** A 2-year-old mouse has lived about half of its maximum
#' lifespan, the same relative age as a human of about 62. One clock can then
#' be trained on many species at once.

#' ## 3. Variance that grows with age
#'
#' Some CpGs change their **mean** with age (differentially methylated
#' positions, DMPs). Others keep their mean but become **more variable**
#' between people (variably methylated positions, VMPs), which is what the
#' random change of section 1 produces. A regression of methylation on age
#' finds the first kind and misses the second.
#'
#' The **Breusch-Pagan test** asks whether the spread of the [residuals](../../../docs/terms/residual.md)
#' depends on age. Fit the usual regression, then regress the squared
#' residuals on age (eq. (59.4)):
#'
#' $$e_i^2 = \gamma_0 + \gamma_1\,\text{age}_i + u_i, \qquad \text{LM} = n R^2_{e^2} \sim \chi^2_1 \text{ under } H_0\!: \gamma_1 = 0$$
#'
#' where $e_i$ is person $i$'s residual from the first regression and
#' $R^2_{e^2}$ the $R^2$ of the second. This version (Koenker's) does not
#' assume normal errors. Jacques et al. (2026) looked for VMPs this way in 17
#' tissues and found few, mostly different ones in each tissue.
#'
#' A summary per person is the **Shannon entropy** of the methylome (Hannum
#' et al. 2013, eq. (59.5)):
#'
#' $$H_i = \frac{1}{N}\sum_{j=1}^N \Big[-\beta_{ij}\log_2\beta_{ij} - (1 - \beta_{ij})\log_2(1 - \beta_{ij})\Big]$$
#'
#' where $\beta_{ij}$ is the methylation level of CpG $j$ in person $i$ and $N$
#' the number of CpGs. It is 0 when every CpG is fully methylated or
#' unmethylated and 1 when every CpG is at 0.5: it measures how far the
#' methylome has drifted from the clear on/off states.

#+ variance_functions
# Saved in the course library as biostat/clocks.R
# Koenker's Breusch-Pagan test of whether the residual variance of the
# regression of y on x changes with x (eq. (59.4)). Returns LM and p.
breusch_pagan <- function(y, x) {
  residuals <- stats::lm.fit(cbind(1, x), y)$residuals
  e2 <- residuals^2
  r2 <- 1 - sum(stats::lm.fit(cbind(1, x), e2)$residuals^2) / sum((e2 - mean(e2))^2)
  lm <- length(y) * r2
  c(LM = lm, p = stats::pchisq(lm, 1, lower.tail = FALSE))
}

# Shannon entropy per sample (rows) over CpGs (columns), eq. (59.5).
methylation_entropy <- function(beta) {
  b <- pmin(pmax(beta, 1e-6), 1 - 1e-6)
  rowMeans(-b * log2(b) - (1 - b) * log2(1 - b))
}

#+ vmp
n_people <- 400
age <- stats::runif(n_people, 20, 90)
kinds <- rep(c("null", "mean changes (DMP)", "variance grows (VMP)", "both"), c(1700, 100, 100, 100))
slope <- ifelse(kinds %in% c("mean changes (DMP)", "both"), sample(c(-1, 1), length(kinds), replace = TRUE) * 0.002, 0)
sd_growth <- ifelse(kinds %in% c("variance grows (VMP)", "both"), 0.0012, 0)
sds <- 0.03 + outer(age - 20, sd_growth)
beta <- 0.5 + outer(age - 55, slope) + matrix(stats::rnorm(n_people * length(kinds)), n_people) * sds

p_mean <- apply(beta, 2, function(y) summary(stats::lm(y ~ age))$coefficients[2, 4])
p_var <- apply(beta, 2, function(y) breusch_pagan(y, age)[["p"]])
hit_mean <- testing$bh_adjust(p_mean) < 0.05
hit_var <- testing$bh_adjust(p_var) < 0.05
course$show_table(data.frame(kind = unique(kinds),
                             found_by_the_mean_test = as.vector(tapply(hit_mean, kinds, mean)[unique(kinds)]),
                             found_by_breusch_pagan = as.vector(tapply(hit_var, kinds, mean)[unique(kinds)])),
                  digits = 2)
j <- which(kinds == "variance grows (VMP)")[1]

#+ fig_variance_and_entropy
on_off_start <- stats::rbeta(1000, 0.2, 0.2)                     # most CpGs near 0 or 1, as in young blood
entropy <- methylation_entropy(random_change(on_off_start, ages, 0.02))
course$show_plot("variance_and_entropy", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(age, beta[, j], pch = 19, cex = 0.4, col = plots$PALETTE[["purple"]], xlab = "age",
                 ylab = "methylation (beta)", main = "A VMP: same mean, wider spread")
  graphics::plot(ages, entropy, pch = 19, cex = 0.4, col = plots$PALETTE[["green"]], xlab = "age",
                 ylab = "entropy H, eq. (59.5)", main = sprintf("Entropy rises with drift (r = %.2f)", stats::cor(ages, entropy)))
}, width = 9, height = 4)

#' **What you see.** The mean test finds the DMPs and the CpGs that change
#' both ways, and misses the pure VMPs; Breusch-Pagan finds the VMPs and the
#' "both" CpGs and not the pure DMPs. Each test answers its own question, so
#' an aging study that wants both kinds runs both. (`lmtest::bptest`, with
#' its default `studentize = TRUE`, computes the same LM.) On the right, 1,000 CpGs start mostly near 0 or 1 and
#' take the random steps of eq. (59.1) with $\sigma = 0.02$: entropy rises with
#' age because the CpGs drift away from the clear on and off states. (With the
#' [uniform](../../../docs/terms/uniform-distribution.md) start of section 1, values pile up at the limits instead and
#' entropy falls with age: entropy depends on where CpGs start, not only on
#' how much they changed.)

#' ## 4. A clock measured more than once
#'
#' Longitudinal studies measure epigenetic age (EA) at several visits.
#' A [mixed model](../../../docs/terms/mixed-model.md) (Module 14) handles the repeated measures, but the
#' **time variable** matters. Two choices are common: chronological age at
#' each visit, or years since the first visit. Grossbach et al. (2024)
#' compared the options by simulation and found the most accurate effects
#' with chronological age as the time variable, in a mixed model or GEE.
#'
#' One reason is plain [confounding](../../../docs/terms/confounder.md). EA rises with age. If the exposed
#' group was older at the first visit, "years since baseline" does not hold
#' that difference, and the age gap is read as an effect of the exposure.
#' Using age at each visit removes it. Analysing [age acceleration](../../../docs/terms/age-acceleration.md) (EAA, the
#' residual of EA on age, Module 54) is the other common choice; we will see
#' that it needs care when the exposure is related to age.
#'
#' A second question is how well a person's **own pace** (their slope of EA
#' on time) can be measured. With visits at times $t_1, \dots, t_K$ and clock
#' noise of variance $\sigma_e^2$, a person's fitted slope has variance
#' $\sigma_e^2 / \sum_k (t_k - \bar t)^2$. If true paces vary with variance
#' $\sigma_u^2$, the **reliability** of the fitted pace is (eq. (59.6)):
#'
#' $$R = \frac{\sigma_u^2}{\sigma_u^2 + \sigma_e^2 / \sum_k (t_k - \bar t)^2}$$
#'
#' the share of the fitted paces' variance that is real (Module 37), and the
#' [correlation](../../../docs/terms/correlation.md) between fitted and true paces is $\sqrt R$.
#'
#' We simulate 1,500 people aged 40 to 70 at the first visit, visits at 0, 5
#' and 10 years, and an exposure that raises EA by 2 years. Exposed people
#' are older at the first visit. Clock noise has SD 2 years and true paces
#' vary with SD 0.2 years per year.

#+ visits
n <- 1500
baseline <- stats::runif(n, 40, 70)
exposed <- as.numeric(stats::runif(n) < 1 / (1 + exp(-(baseline - 55) / 8)))
person_level <- stats::rnorm(n, 0, 3)
person_pace <- stats::rnorm(n, 0, 0.2)

visits <- function(times) {
  # Long table of EA at each visit (true exposure effect 2 years).
  do.call(rbind, lapply(times, function(t) {
    age_now <- baseline + t
    data.frame(id = seq_len(n), years = t, age = age_now, exposed = exposed,
               EA = age_now + person_level + person_pace * t + 2 * exposed + stats::rnorm(n, 0, 2))
  }))
}

long <- visits(c(0, 5, 10))
long$EAA <- stats::residuals(stats::lm(EA ~ age, data = long))
cat(sprintf("mean age at the first visit: exposed %.1f, unexposed %.1f\n",
            mean(baseline[exposed == 1]), mean(baseline[exposed == 0])))
formulas <- list("EA ~ exposed + age (chronological age)" = EA ~ exposed + age + (1 | id),
                 "EA ~ exposed + years (time since baseline)" = EA ~ exposed + years + (1 | id),
                 "EAA ~ exposed (age acceleration)" = EAA ~ exposed + (1 | id))
course$show_table(do.call(rbind, lapply(names(formulas), function(label) {
  fit <- lme4::lmer(formulas[[label]], data = long)
  data.frame(model_random_intercept_per_person = label, exposure_effect = lme4::fixef(fit)[["exposed"]],
             SE = sqrt(diag(as.matrix(stats::vcov(fit))))[2])
})), digits = 2)

#+ pace_function
# Saved in the course library as biostat/clocks.R
# Reliability of a person's fitted slope (eq. (59.6)).
pace_reliability <- function(times, var_pace, var_noise) {
  var_pace / (var_pace + var_noise / sum((times - mean(times))^2))
}

#+ reliability
designs <- list("3 visits over 10 years" = c(0, 5, 10), "6 visits over 10 years" = c(0, 2, 4, 6, 8, 10),
                "3 visits over 20 years" = c(0, 10, 20))
course$show_table(do.call(rbind, lapply(names(designs), function(label) {
  times <- designs[[label]]
  d <- visits(times)
  tc <- times - mean(times)
  ea <- matrix(d$EA, nrow = length(times), byrow = TRUE)              # visits x people
  fitted_pace <- as.vector(tc %*% sweep(ea, 2, colMeans(ea))) / sum(tc^2)   # each person's least-squares slope
  data.frame(design = label, sum_sq_centred_times = sum(tc^2),
             reliability_eq_59_6 = pace_reliability(times, 0.2^2, 2^2),
             simulated_corr_squared = stats::cor(fitted_pace, 1 + person_pace)^2)
})), digits = 2)

#' **What you see.** Exposed people are about 8 years older at the first
#' visit. With chronological age in the model, the exposure effect is close to
#' the true 2 years. With years since baseline, it absorbs the age gap and is
#' several times too large. EAA as the outcome gives too *small* an effect:
#' the regression of EA on age that defines EAA sees that older people are
#' more often exposed and gives part of the exposure effect to the age slope.
#' (Grossbach et al. 2024 found that EA or EAA made little difference in their
#' simulations; in ours the exposure is tied to age, and then it does.)
#' Residualising only the outcome is not enough (the [Frisch-Waugh-Lovell](../../../docs/terms/frisch-waugh-lovell-theorem.md) rule
#' of Module 53, eq. (53.10), residualises the exposure too). Put age and the
#' exposure in the same model.
#'
#' In the second table, three visits over 10 years give a pace reliability
#' of only about 0.3: most of the spread of fitted paces is clock noise. Six
#' visits in the same 10 years help a little; the same three visits spread
#' over 20 years help much more, because $\sum (t_k - \bar t)^2$ grows with
#' the square of the follow-up time. The simulated values are close to eq.
#' (59.6). With 1,500 people a squared correlation varies by about 0.02 from one
#' simulation to the next, and the three designs share the same people, so
#' their errors go in the same direction.
#' Claims about who "ages faster" need long follow-up or a less noisy clock.

#' ## 5. Clocks from single cells: pseudocells and donor splits
#'
#' Single-cell RNA-seq counts are sparse: most genes have 0 reads in most
#' cells. Li et al. (2025) built immune-cell clocks from **pseudocells**: for
#' each donor and cell type, draw 15 cells at random, average each gene, and
#' repeat 100 times. Averaging $c$ cells divides the cell-to-cell variance by
#' $c$, but not the donor's own deviation (eq. (59.7)):
#'
#' $$\operatorname{Var}(\bar y_{\text{pseudocell}}) = \sigma^2_{\text{donor}} + \frac{\sigma^2_{\text{cell}}}{c}$$
#'
#' where $\sigma^2_{\text{donor}}$ is the variance between donors at the same
#' age and $\sigma^2_{\text{cell}}$ the variance between cells of one donor.
#' The 100 pseudocells of one donor share that donor's deviation, so they are
#' not independent samples ([pseudoreplication](../../../docs/terms/pseudoreplication.md), Module 07). If pseudocells
#' of the same donor fall on both sides of a random train/test split, the
#' clock is tested on donors it has already seen (Module 31, leak number 2).
#'
#' We simulate 80 donors aged 20 to 80, 300 cells each, 400 genes of which 30
#' change with age, build 100 pseudocells per donor, and compare a random
#' split of pseudocells with a split by donor. Accuracy is judged per donor,
#' from the mean prediction over the donor's test pseudocells.

#+ fig_pseudocell_split
n_donors <- 80
n_cells <- 300
n_genes <- 400
donor_age <- stats::runif(n_donors, 20, 80)
age_effect <- c(sample(c(-1, 1), 30, replace = TRUE) * stats::runif(30, 0.01, 0.02), rep(0, n_genes - 30))
baseline_log <- stats::rnorm(n_genes, -1, 0.5)
donor_shift <- matrix(stats::rnorm(n_donors * n_genes, 0, 0.5), n_donors)   # each donor's own deviation
pseudo <- matrix(0, n_donors * 100, n_genes)
pseudo_donor <- rep(seq_len(n_donors), each = 100)
for (d in seq_len(n_donors)) {
  log_mean <- baseline_log + age_effect * (donor_age[d] - 50) + donor_shift[d, ]
  cells <- log1p(matrix(stats::rpois(n_cells * n_genes, rep(exp(log_mean), each = n_cells)), n_cells))
  for (k in seq_len(100)) {
    pseudo[(d - 1) * 100 + k, ] <- colMeans(cells[sample(n_cells, 15), ])
  }
}
y <- donor_age[pseudo_donor]
test_donors <- sample(n_donors, 24)
splits <- list("random split of pseudocells" = stats::runif(length(y)) < 0.3,
               "split by donor" = pseudo_donor %in% test_donors)
predictions <- list()
rows <- list()
for (name in names(splits)) {
  is_test <- splits[[name]]
  model <- glmnet::cv.glmnet(pseudo[!is_test, ], y[!is_test], alpha = 0.5, nfolds = 5)
  pred <- as.vector(stats::predict(model, pseudo[is_test, ], s = "lambda.min"))
  by_donor <- tapply(pred, pseudo_donor[is_test], mean)
  truth <- donor_age[as.integer(names(by_donor))]
  predictions[[name]] <- list(truth = truth, pred = as.vector(by_donor))
  rows[[length(rows) + 1]] <- data.frame(split = name, test_donors = length(by_donor),
    donors_also_in_training = length(intersect(as.integer(names(by_donor)), unique(pseudo_donor[!is_test]))),
    median_absolute_error_years = stats::median(abs(as.vector(by_donor) - truth)),
    r = stats::cor(as.vector(by_donor), truth))
}
course$show_table(do.call(rbind, rows), digits = 2)

course$show_plot("pseudocell_split", function() {
  colours <- c(plots$PALETTE[["orange"]], plots$PALETTE[["blue"]])
  graphics::plot(NA, xlim = c(20, 80), ylim = range(c(20, 80, unlist(lapply(predictions, `[[`, "pred")))),
                 xlab = "donor age", ylab = "mean predicted age of the donor",
                 main = "Pseudocells of known donors flatter the clock")
  for (k in seq_along(predictions)) {
    graphics::points(predictions[[k]]$truth, predictions[[k]]$pred, pch = 19, cex = 0.6, col = colours[k])
  }
  graphics::abline(0, 1, lty = 2, col = plots$PALETTE[["grey"]])
  graphics::legend("topleft", bty = "n", cex = 0.8, pch = 19, col = colours, legend = names(predictions))
}, width = 6.5, height = 4)

#' **What you see.** With a random split, every test donor also has
#' pseudocells in training, and the clock has learned each donor's own
#' deviation as part of "age": the error is small. Split by donor, the
#' error is several times larger, and that is the honest number for a new
#' person. The
#' donor deviation $\sigma^2_{\text{donor}}$ of eq. (59.7) is the floor that
#' no amount of averaging over cells removes.

#' ## What to take away
#'
#' 1. Random change from a shared starting point, kept between 0 and 1, is
#'    enough to make an accurate clock (eq. (59.1)). Accuracy does not show
#'    a programme.
#' 2. Methylation saturates (eq. (59.2)), so a clock bends outside its
#'    training ages, and a tissue with faster rates is predicted too old as a
#'    whole. Across species, use age relative to lifespan (eq. (59.3)).
#' 3. Test for changes in variance (Breusch-Pagan, eq. (59.4)) as well as in
#'    mean; entropy (eq. (59.5)) summarises drift per person.
#' 4. With repeated clocks, use chronological age as the time variable, in the
#'    same model as the exposure, and check the reliability of personal paces
#'    (eq. (59.6)) before ranking people by them.
#' 5. Pseudocells of one donor are not independent (eq. (59.7)): split by
#'    donor.
#'
#' ## Sources
#'
#' - Grossbach A, et al. (2024). Maximizing insights from longitudinal epigenetic age data: simulations, applications, and practical guidance. *Clinical Epigenetics* 16:187. [doi](https://doi.org/10.1186/s13148-024-01784-x)
#' - Grosser K, Metzler D (2020). Modeling methylation dynamics with simultaneous changes in CpG islands. *BMC Bioinformatics* 21:115. [doi](https://doi.org/10.1186/s12859-020-3438-5)
#' - Hannum G, et al. (2013). Genome-wide methylation profiles reveal quantitative views of human aging rates. *Molecular Cell* 49(2):359-367. [doi](https://doi.org/10.1016/j.molcel.2012.10.016)
#' - Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)
#' - Jacques M, et al. (2026). Meta-analysis of DNA methylation aging signatures in 17 human tissues. *Nature Aging* 6(7):1501-1515. [doi](https://doi.org/10.1038/s43587-026-01164-5)
#' - Li W, et al. (2025). Single-cell immune aging clocks reveal inter-individual heterogeneity during infection and vaccination. *Nature Aging* 5(4):607-621. [doi](https://doi.org/10.1038/s43587-025-00819-z)
#' - Lu AT, et al. (2023). Universal DNA methylation age across mammalian tissues. *Nature Aging* 3(9):1144-1166. [doi](https://doi.org/10.1038/s43587-023-00462-6)
#' - Meyer DH, Schumacher B (2024). Aging clocks based on accumulating stochastic variation. *Nature Aging* 4(6):871-885. [doi](https://doi.org/10.1038/s43587-024-00619-x)
#' - Okada D (2024). Application of a mathematical model to clarify the statistical characteristics of a pan-tissue DNA methylation clock. *GeroScience* 46(2):2001-2015. [doi](https://doi.org/10.1007/s11357-023-00949-5)
#' - Phipson B, Oshlack A (2014). DiffVar: a new method for detecting differential variability with application to methylation in cancer and aging. *Genome Biology* 15:465. [doi](https://doi.org/10.1186/s13059-014-0465-4)
#'
#' **Next:** [Module 57 Reading real tool output](57_reading_tool_output.nb.html).
