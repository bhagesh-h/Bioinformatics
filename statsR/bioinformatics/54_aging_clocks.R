#' ---
#' title: "Module 54 - Aging clocks and mortality scores"
#' output: html_notebook
#' ---
#'

#' # Module 54: Aging clocks and mortality scores
#'
#' **Curriculum link:** Topic 54, equations (54.1)-(54.8)
#' ([Topic 54](../../../docs/topics/topic-54-aging-clocks-and-mortality-scores.md))
#' **Assumes:** `10`, `28a`, `28b`, `31`, `37`, `53`.
#' **Reading order:** step 56 of 74, about 75 minutes.
#'
#' **Next:** [Module 59 Where clock signal comes from](59_clock_signal_and_change.nb.html).
#'
#' ## Where we are
#'
#' An **aging clock** predicts age from methylation. The first clocks (Hannum
#' et al. 2013; Horvath 2013) were trained on chronological age; later ones
#' (PhenoAge, Levine et al. 2018; GrimAge, Lu et al. 2019) were trained on a
#' *mortality* score, so that "older than your years" means "at higher risk of
#' dying". Building one uses the penalised regression of Module 31 and the
#' survival models of Modules 28a and 28b. This module builds a clock from
#' start to finish and checks it the way a reader of a clock paper should,
#' because each step has a trap:
#'
#' - the penalty is chosen by [cross-validation](../../../docs/terms/cross-validation.md), often with the **one-SE rule**;
#' - predictions **shrink toward the training mean**, so "[age acceleration](../../../docs/terms/age-acceleration.md)"
#'   must be defined with care;
#' - accuracy (the [correlation](../../../docs/terms/correlation.md) $r$) depends on how wide the age range is;
#' - a mortality clock needs a **parametric survival model** (Gompertz) to turn
#'   risk into "years";
#' - survival models on related people need **cluster-robust** [standard errors](../../../docs/terms/standard-error.md).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | an elastic-net clock and the one-SE rule for the penalty, eq. (54.1) | `glmnet::cv.glmnet` |
#' | Horvath's log-linear age transform for young ages, eq. (54.2) | |
#' | age acceleration as [residual](../../../docs/terms/residual.md), difference or ratio; why predictions shrink, eq. (54.3) | |
#' | validation: $r$, median absolute error, [calibration](../../../docs/terms/calibration.md) slope; range restriction, eq. (54.4) | |
#' | the Gompertz [hazard](../../../docs/terms/hazard-and-hazard-ratio.md), 10-year risk, and "phenotypic age", eqs. (54.5)-(54.6) | [maximum likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) with `stats::optim` |
#' | rescaling a score into years, eq. (54.7) | |
#' | penalised Cox, time-dependent [AUC](../../../docs/terms/auc.md), cluster-robust SEs, eq. (54.8) | `glmnet(family = "cox")`, `survival::coxph(..., cluster = )` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")

course$setup("54_aging_clocks")
set.seed(54)

#' ## 1. Building a clock: elastic net and the one-SE rule
#'
#' 800 adults aged 20 to 90, 300 [CpGs](../../../docs/terms/cpg.md). Forty CpGs drift with age (some up,
#' some down); the rest are noise. We hold out a test set of 300 people before
#' doing anything else, so that every choice is made on the training set alone
#' (Module 31). In real data with relatives, the split must be by family, as
#' Lu et al. (2019) did for GrimAge, so that no family is on both sides.
#'
#' The [elastic net](../../../docs/terms/lasso-and-ridge-regression.md) (Module 31) minimises the squared error plus a penalty
#' that mixes the lasso and ridge penalties, with strength $\lambda$. We fit
#' it along a grid of $\lambda$ values and estimate the prediction error of
#' each by 10-fold cross-validation. The value with the smallest
#' cross-validated error, $\lambda_{\min}$, tends to keep too many CpGs. The
#' **one-SE rule** picks the largest (simplest) $\lambda$ whose error is
#' within one standard error of that minimum (eq. (54.1)):
#'
#' $$\lambda_{1\text{SE}} = \max\big\{\lambda : \overline{\text{CV}}(\lambda) \le \overline{\text{CV}}(\lambda_{\min}) + \text{SE}(\lambda_{\min})\big\}$$
#'
#' where $\overline{\text{CV}}(\lambda)$ is the mean error over the folds and
#' $\text{SE}(\lambda_{\min})$ the standard error of that mean (the SD of the
#' fold errors divided by $\sqrt{K}$, with $K$ folds). Levine et al. (2018)
#' chose the penalty for the blood markers of PhenoAge in much this way, to
#' keep the list short. `glmnet::cv.glmnet` does all of this and reports both
#' choices as `lambda.min` and `lambda.1se`.

#+ fig_one_se_rule
n_people <- 800
n_cpgs <- 300
age <- stats::runif(n_people, 20, 90)
slopes <- numeric(n_cpgs)
slopes[1:40] <- sample(c(-1, 1), 40, replace = TRUE) * stats::runif(40, 0.01, 0.03)
methylation <- 0.5 + outer(age - 55, slopes) + matrix(stats::rnorm(n_people * n_cpgs, 0, 0.6), n_people)
test <- seq_len(n_people) %in% sample(n_people, 300)
cv <- glmnet::cv.glmnet(methylation[!test, ], age[!test], alpha = 0.5, nfolds = 10)
for (choice in c("lambda.min", "lambda.1se")) {
  coefficients <- as.vector(stats::coef(cv, s = choice))[-1]
  kept <- which(coefficients != 0)
  cat(sprintf("%s: lambda = %.4f, %d CpGs kept, %d of them truly age-related\n",
              choice, cv[[choice]], length(kept), sum(kept <= 40)))
}

course$show_plot("one_se_rule", function() {
  graphics::plot(log10(cv$lambda), cv$cvm, pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]],
                 ylim = range(cv$cvlo, cv$cvup), xlab = "log10 lambda (stronger penalty to the right)",
                 ylab = "10-fold CV mean squared error (years^2)", main = "The one-SE rule takes a simpler clock at little cost")
  graphics::arrows(log10(cv$lambda), cv$cvlo, log10(cv$lambda), cv$cvup, angle = 90, code = 3, length = 0.02,
                   col = plots$PALETTE[["blue"]])
  graphics::abline(v = log10(c(cv$lambda.min, cv$lambda.1se)), lty = 2,
                   col = c(plots$PALETTE[["red"]], plots$PALETTE[["orange"]]))
  graphics::legend("topleft", bty = "n", cex = 0.8, lty = 2, legend = c("lambda.min", "lambda.1se"),
                   col = c(plots$PALETTE[["red"]], plots$PALETTE[["orange"]]))
}, width = 7, height = 4)

#' The objective of `glmnet` (Friedman et al. 2010) is
#' $\frac{1}{2n}\lVert\mathbf y - \mathbf X\boldsymbol\beta\rVert^2 + \lambda\big[\alpha\lVert\boldsymbol\beta\rVert_1 + \tfrac{1-\alpha}{2}\lVert\boldsymbol\beta\rVert_2^2\big]$;
#' `alpha = 0.5` mixes lasso and ridge equally, and
#' `stats::coef(cv, s = "lambda.1se")` gives the coefficients at the chosen
#' penalty (the first is the intercept). **What you see.** The error curve is
#' flat near its minimum. The one-SE choice sits to the right, with a stronger
#' penalty and fewer CpGs, and keeps almost only true age CpGs; its error is
#' within the noise of the minimum.
#'
#' The short list has a price. A stronger penalty pulls predictions further
#' toward the mean. In a [simulation study](../../../docs/terms/monte-carlo-simulation.md) of clinical prediction models with
#' few predictors, the one-SE rule often gave badly calibrated predictions,
#' and the plain minimum did better (Dunias et al. 2024). Use the rule when a
#' short list matters, and always check the calibration slope (section 2).
#'
#' **Young ages.** Methylation changes fast in childhood and slowly in adults.
#' Horvath's clock (2013) therefore predicts a transformed age that is
#' logarithmic below 20 and linear above (eq. (54.2)):
#'
#' $$F(\text{age}) = \begin{cases} \log(\text{age} + 1) - \log(21) & \text{age} \le 20 \\ (\text{age} - 20)/21 & \text{age} > 20 \end{cases}$$
#'
#' and converts predictions back with the inverse of $F$. Our cohort is all
#' adults, where $F$ is a straight line, so we predict age directly.

#+ horvath
horvath_transform <- function(age) ifelse(age <= 20, log(age + 1) - log(21), (age - 20) / 21)
cat("F(age) at ages 0, 5, 20, 40, 80:", round(horvath_transform(c(0, 5, 20, 40, 80)), 3), "\n")

#' **What you see.** Ages 0 to 20 are spread over about three units of $F$,
#' and each later year adds only 1/21: the transform stretches childhood,
#' where methylation moves fast.
#'
#' ## 2. Validating the clock, and defining age acceleration
#'
#' On the held-out 300 people we report three numbers: the correlation $r$
#' between predicted and actual age, the median absolute error in years, and
#' the **calibration slope**, the slope of predicted on actual age. A
#' penalised model pulls its predictions toward the training mean, so the
#' slope is below 1: the young are predicted too old and the old too young.
#'
#' That matters for **age acceleration**. Three definitions appear in papers
#' (eq. (54.3)):
#'
#' $$\text{difference} = \widehat{\text{age}} - \text{age}, \qquad \text{ratio (AMAR)} = \frac{\widehat{\text{age}}}{\text{age}}, \qquad \text{residual} = \widehat{\text{age}} - (a + b\cdot\text{age})$$
#'
#' where $\widehat{\text{age}}$ is the clock's prediction and
#' $a + b\cdot\text{age}$ the fitted line of predicted on actual age in the
#' study. Because of the [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), the difference is negatively correlated
#' with age by construction, and the ratio (the "apparent methylomic aging
#' rate" of Hannum et al. 2013) is both correlated with age and unstable at
#' young ages. The residual is uncorrelated with age by construction. It is
#' the usual marker of a person's biological age (Bell et al. 2019), and the
#' age acceleration of GrimAge is defined this way (Lu et al. 2019).

#+ fig_acceleration
predicted <- as.vector(stats::predict(cv, methylation[test, ], s = "lambda.1se"))
actual <- age[test]
line <- stats::coef(stats::lm(predicted ~ actual))
acceleration <- list(difference = predicted - actual, "ratio (AMAR)" = predicted / actual,
                     residual = predicted - (line[1] + line[2] * actual))
cat(sprintf("test set: r = %.3f, median absolute error %.2f years, calibration slope %.3f\n",
            stats::cor(predicted, actual), stats::median(abs(predicted - actual)), line[2]))
course$show_table(data.frame(definition = names(acceleration),
                             correlation_with_age = vapply(acceleration, stats::cor, numeric(1), y = actual),
                             row.names = NULL), digits = 3)

course$show_plot("acceleration", function() {
  graphics::par(mfrow = c(1, 3))
  for (name in names(acceleration)) {
    graphics::plot(actual, acceleration[[name]], pch = 19, cex = 0.4, col = plots$PALETTE[["blue"]],
                   xlab = "chronological age", ylab = "age acceleration",
                   main = sprintf("%s: r with age = %.2f", name, stats::cor(acceleration[[name]], actual)))
  }
}, width = 12, height = 3.6)

#' **What you see.** The clock is accurate (high $r$, an error of a few
#' years) but its calibration slope is below 1. As a result the difference
#' drifts down with age: young people look "accelerated" and old people
#' "decelerated", for no biological reason. The ratio drifts as well. The
#' residual has no trend with age, so a study that relates acceleration to
#' disease will not just be rediscovering age.
#'
#' ## 3. Accuracy depends on the age range
#'
#' A clock's correlation with age looks better in a cohort aged 20 to 90 than
#' in one aged 60 to 70, even with the same error per person. Restricting the
#' range of $x$ shrinks the correlation (eq. (54.4)):
#'
#' $$r_{\text{restricted}} = \frac{r\,u}{\sqrt{1 - r^2 + r^2 u^2}}, \qquad u = \frac{\text{SD}_{\text{restricted}}(\text{age})}{\text{SD}_{\text{full}}(\text{age})}$$
#'
#' where $r$ is the correlation in the full range. Horvath (2013) saw this in
#' real data: across his data sets, those with a wider spread of ages had a
#' higher $r$. Compare clocks by their error in years, not by $r$ from cohorts
#' of different spread.

#+ range_restriction
narrow <- actual >= 60 & actual <= 70
r_full <- stats::cor(predicted, actual)
u <- stats::sd(actual[narrow]) / stats::sd(actual)
cat(sprintf("r in ages 20-90: %.3f;  in ages 60-70: %.3f (formula: %.3f);  median absolute error in 60-70: %.2f years\n",
            r_full, stats::cor(predicted[narrow], actual[narrow]), r_full * u / sqrt(1 - r_full^2 + r_full^2 * u^2),
            stats::median(abs(predicted - actual)[narrow])))

#' **What you see.** The same clock has a much lower $r$ in the narrow age
#' band, of the size the formula predicts (the band holds only about 40
#' people, so its $r$ is itself noisy), while its error in years barely
#' changes.
#'
#' ## 4. A mortality clock: Gompertz hazards and "phenotypic age"
#'
#' Over much of adult life, death rates rise exponentially with age; at very
#' old ages other patterns appear (Kirkwood 2015). The **Gompertz** model with
#' [covariates](../../../docs/terms/covariate.md) says (eq. (54.5)):
#'
#' $$h(t \mid \mathbf x) = \exp(\mathbf x^\top\boldsymbol\beta)\,\exp(\gamma t), \qquad P(\text{death within } t \text{ years}) = 1 - \exp\!\Big[-e^{\mathbf x^\top\boldsymbol\beta}\,\frac{e^{\gamma t} - 1}{\gamma}\Big]$$
#'
#' where $h$ is the hazard $t$ years after baseline, $\mathbf x$ includes an
#' intercept, age at baseline and the biomarkers, and $\gamma$ is how fast the
#' hazard grows during follow-up. It is a proportional-hazards model like Cox
#' (Module 28a) but with the baseline hazard written out, which is what lets
#' us compute a risk for any person. (The other common parametric choice is
#' the **Weibull** model,
#' $h(t \mid \mathbf x) = e^{\mathbf x^\top\boldsymbol\beta}\,k\,t^{k-1}$,
#' whose hazard grows as a [power](../../../docs/terms/power.md) of time rather than exponentially.) PhenoAge
#' then asks: at what age would an average person have this risk? With
#' $\eta = \mathbf x^\top\hat{\boldsymbol\beta}$ and $\hat\beta_{\text{age}}$
#' the age coefficient, the **phenotypic age** is (eq. (54.6)):
#'
#' $$\text{PhenoAge} = \text{age} + \frac{\eta - \bar\eta(\text{age})}{\hat\beta_{\text{age}}}$$
#'
#' where $\bar\eta(\text{age})$ is the linear predictor of a person of that age
#' with average biomarkers. A person whose biomarkers add risk equal to 5
#' years of age has a PhenoAge 5 years above their age.
#'
#' We simulate 5,000 adults followed for up to 10 years with a Gompertz
#' hazard that depends on age, CRP (an inflammation marker) and albumin, fit
#' the model by maximum likelihood (Module 04), and compute phenotypic ages.

#+ gompertz_functions
# Saved in the course library as biostat/clocks.R
# Negative log-likelihood of a Gompertz proportional-hazards model (eq. (54.5));
# parameters = (beta..., log gamma), log h = X beta + gamma t.
gompertz_negative_loglik <- function(parameters, X, time, event) {
  beta <- parameters[-length(parameters)]
  gamma <- exp(parameters[length(parameters)])
  eta <- as.vector(X %*% beta)
  -sum(event * (eta + gamma * time) - exp(eta) * (exp(gamma * time) - 1) / gamma)
}

# Maximum-likelihood Gompertz fit; returns beta, gamma and the SEs of beta.
fit_gompertz <- function(X, time, event) {
  start <- c(log(sum(event) / sum(time)), numeric(ncol(X) - 1), log(0.01))   # a slow growth to start
  fit <- stats::optim(start, gompertz_negative_loglik, X = X, time = time, event = event, method = "BFGS",
                      control = list(reltol = 1e-12, maxit = 1000))
  hessian <- models$numerical_hessian(function(v) gompertz_negative_loglik(v, X, time, event), fit$par)
  se <- sqrt(diag(solve(hessian)))
  list(beta = fit$par[-length(fit$par)], gamma = exp(fit$par[length(fit$par)]), se = se[-length(se)])
}

# Probability of death within `years` (eq. (54.5)).
gompertz_risk <- function(eta, gamma, years) 1 - exp(-exp(eta) * (exp(gamma * years) - 1) / gamma)

#' The standard errors come from the inverse of the numerical Hessian of
#' Module 48 (the curvature of the log-likelihood). We work with
#' $\log\gamma$ inside the optimiser so that $\gamma$ stays positive.

#+ fig_phenotypic_age
n <- 5000
baseline_age <- stats::runif(n, 40, 80)
crp <- stats::rlnorm(n, 0.5, 0.8)
albumin <- stats::rnorm(n, 4.3, 0.35)
X_mort <- cbind(intercept = 1, age = baseline_age - 60, log_crp = log(crp), albumin = albumin - 4.3)
true_beta <- c(-5, 0.09, 0.25, -0.6)
true_gamma <- 0.05
# Draw times by inverting the Gompertz survival function at a uniform random number.
death_time <- log(1 - true_gamma * log(stats::runif(n)) / exp(as.vector(X_mort %*% true_beta))) / true_gamma
time <- pmin(death_time, 10)
event <- as.numeric(death_time <= 10)
gompertz <- fit_gompertz(X_mort, time, event)
course$show_table(data.frame(estimate = gompertz$beta, SE = gompertz$se, truth = true_beta, row.names = colnames(X_mort)), digits = 3)
cat(sprintf("gamma = %.4f (truth %.2f);  deaths within 10 years: %.1f%%\n", gompertz$gamma, true_gamma, 100 * mean(event)))

eta <- as.vector(X_mort %*% gompertz$beta)
average_eta <- gompertz$beta[1] + gompertz$beta[2] * (baseline_age - 60) + gompertz$beta[3] * mean(log(crp)) +
  gompertz$beta[4] * mean(albumin - 4.3)
pheno_age <- baseline_age + (eta - average_eta) / gompertz$beta[2]
risk <- gompertz_risk(eta, gompertz$gamma, 10)

course$show_plot("phenotypic_age", function() {
  graphics::par(mfrow = c(1, 2))
  shade <- grDevices::colorRampPalette(c(plots$PALETTE[["blue"]], "grey90", plots$PALETTE[["red"]]))(50)
  graphics::plot(baseline_age, pheno_age, pch = 19, cex = 0.3, col = shade[cut(log(crp), 50)],
                 xlab = "chronological age", ylab = "phenotypic age", main = "Phenotypic age: red = high CRP")
  graphics::abline(0, 1, lty = 2)
  graphics::plot(pheno_age, risk, pch = 19, cex = 0.3, col = plots$PALETTE[["blue"]],
                 xlab = "phenotypic age", ylab = "10-year risk of death", main = "One phenotypic age, one risk")
}, width = 11, height = 4)

#' **What you see.** The Gompertz estimates are close to the true values,
#' within about two standard errors (with many more people they match
#' closely; here sampling noise remains). People with high CRP sit above the
#' diagonal: their biomarkers carry the risk of someone several years older.
#' Everyone with the same phenotypic age has the same 10-year risk, which is
#' what makes the "years" scale meaningful.
#'
#' **Turning a score into years.** GrimAge works differently (Lu et al. 2019):
#' it builds a mortality score $s$ and then rescales it to have the mean and
#' SD of age in the training data (eq. (54.7)):
#'
#' $$\text{score in years} = \bar a + \frac{s_a}{s_s}\,(s - \bar s)$$
#'
#' where $\bar a$ and $s_a$ are the mean and SD of age and $\bar s$, $s_s$
#' those of the score. It is a change of units only; it adds no information,
#' and an acceleration should again be taken as the residual on age.
#'
#' ## 5. Penalised Cox, time-dependent AUC, and related people
#'
#' The first step of PhenoAge selected nine of 42 blood markers, plus age,
#' with a **penalised Cox model**: the Cox partial log-likelihood minus a
#' lasso penalty $\lambda\sum|\beta_k|$. We do the same with 20 candidate
#' markers, of which only CRP and albumin matter.
#'
#' A survival model's accuracy at a fixed horizon $t$ is measured by the
#' **time-dependent AUC** (cumulative cases, dynamic controls; Heagerty et al.
#' 2000) (eq. (54.8)):
#'
#' $$\text{AUC}(t) = P\big(\eta_i > \eta_j \mid T_i \le t,\ T_j > t\big)$$
#'
#' where $\eta$ is the risk score, $i$ a person who died by time $t$ and $j$
#' one still alive at $t$. It is the AUC of Module 31 for the outcome "died
#' by $t$". (With [censoring](../../../docs/terms/censoring.md) before $t$, weights for the chance of being
#' censored are needed; here everyone is followed to 10 years.) Harrell's
#' C-index (Module 28b) averages a similar comparison over all times.
#'
#' Finally, GrimAge's cohort contained families. Relatives share genes and
#' homes, so their outcomes are correlated, and the ordinary Cox standard
#' errors are too small. **Cluster-robust** (sandwich) standard errors (Module
#' 05; Lin 1994 for the Cox model) treat each family as the unit. They matter
#' most for a predictor that is shared within families, as CRP partly is here.

#+ penalised_cox
candidates <- cbind(log_crp = log(crp), albumin = albumin - 4.3, matrix(stats::rnorm(n * 18), n,
                    dimnames = list(NULL, paste0("marker_", 1:18))), age = baseline_age - 60)
lasso_cox <- glmnet::cv.glmnet(candidates, survival::Surv(time, event), family = "cox", nfolds = 5)
chosen <- as.matrix(stats::coef(lasso_cox, s = "lambda.min"))
cat("markers kept by the lasso Cox model (lambda.min, |coefficient| > 0.02):", rownames(chosen)[abs(chosen[, 1]) > 0.02], "\n")

time_dependent_auc <- function(score, time, event, horizon) {    # eq. (54.8), no censoring weights
  cases <- score[time <= horizon & event == 1]
  controls <- score[time > horizon]
  mean(outer(cases, controls, ">")) + 0.5 * mean(outer(cases, controls, "=="))
}
for (scores in list(list("age alone", baseline_age), list("Gompertz linear predictor", eta))) {
  cat(sprintf("time-dependent AUC at 5 and 9 years, %s: %.3f, %.3f\n", scores[[1]],
              time_dependent_auc(scores[[2]], time, event, 5), time_dependent_auc(scores[[2]], time, event, 9)))
}

# Families of 4: CRP partly shared within a family, plus a hidden family-level risk.
family <- rep(seq_len(n / 4), each = 4)
family_crp <- stats::rnorm(n / 4, 0.5, 0.7)[family] + stats::rnorm(n, 0, 0.4)
frailty <- stats::rnorm(n / 4, 0, 0.8)[family]
X_family <- cbind(1, baseline_age - 60, family_crp, albumin - 4.3)
family_death <- log(1 - true_gamma * log(stats::runif(n)) / exp(as.vector(X_family %*% true_beta) + frailty)) / true_gamma
family_data <- data.frame(log_crp = family_crp, age = baseline_age - 60, family = family,
                          time = pmin(family_death, 10), event = as.numeric(family_death <= 10))
naive <- survival::coxph(survival::Surv(time, event) ~ log_crp + age, data = family_data)
robust <- survival::coxph(survival::Surv(time, event) ~ log_crp + age, data = family_data, cluster = family)
cat(sprintf("log CRP: hazard ratio %.2f;  naive SE %.4f, cluster-robust SE %.4f\n", exp(stats::coef(naive)[["log_crp"]]),
            sqrt(diag(naive$var))[1], sqrt(diag(robust$var))[1]))

#' `glmnet(family = "cox")` takes a survival outcome made by
#' `survival::Surv(time, event)`; `cluster = family` asks `coxph` for
#' standard errors that treat each family as one unit (its `$var` then holds
#' the robust [variances](../../../docs/terms/variance.md)). **What you see.** The lasso keeps age, CRP and
#' albumin and shrinks the noise markers (here with `lambda.min`; the
#' stricter `lambda.1se` keeps only age, because the markers' effects are
#' small next to age's). A penalty tuned for prediction can let a few small
#' noise effects through; Module 31's [bootstrap](../../../docs/terms/bootstrap.md) selection frequencies show
#' which choices are stable. The score with the biomarkers has a slightly higher
#' time-dependent AUC than age alone: age carries most of the risk, which is
#' typical, so report how much a marker adds over age, not its AUC alone. In
#' families, the cluster-robust SE is larger than the naive one: the naive
#' model counted correlated relatives as independent evidence.
#'
#' ## What to take away
#'
#' 1. Build a clock on a training set only (split by family when there are
#'    relatives); choose the penalty by cross-validation. The one-SE rule
#'    gives a shorter list of CpGs, but can make calibration worse.
#' 2. Clock predictions shrink toward the mean (calibration slope below 1);
#'    define age acceleration as the residual on age, not the difference or
#'    the ratio.
#' 3. Report errors in years; $r$ depends on the age range of the cohort.
#' 4. Mortality clocks use a [Gompertz model](../../../docs/terms/gompertz-model.md) to turn risk into years of
#'    "phenotypic age"; rescaling a score to years changes only its units.
#' 5. Use penalised Cox for selection, time-dependent AUC for accuracy at a
#'    horizon, and cluster-robust SEs for related people.
#'
#' ## Sources
#'
#' - Bell CG, et al. (2019). DNA methylation aging clocks: challenges and recommendations. *Genome Biology* 20:249. [doi](https://doi.org/10.1186/s13059-019-1824-y)
#' - Dunias ZS, et al. (2024). A comparison of hyperparameter tuning procedures for clinical prediction models: a simulation study. *Statistics in Medicine* 43(6):1119-1134. [doi](https://doi.org/10.1002/sim.9932)
#' - Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software* 33(1):1-22. [doi](https://doi.org/10.18637/jss.v033.i01)
#' - Hannum G, et al. (2013). Genome-wide methylation profiles reveal quantitative views of human aging rates. *Molecular Cell* 49(2):359-367. [doi](https://doi.org/10.1016/j.molcel.2012.10.016)
#' - Heagerty PJ, Lumley T, Pepe MS (2000). Time-dependent ROC curves for censored survival data and a diagnostic marker. *Biometrics* 56(2):337-344. [doi](https://doi.org/10.1111/j.0006-341X.2000.00337.x)
#' - Horvath S (2013). DNA methylation age of human tissues and cell types. *Genome Biology* 14:R115. [doi](https://doi.org/10.1186/gb-2013-14-10-r115)
#' - Kirkwood TBL (2015). Deciphering death: a commentary on Gompertz (1825). *Philosophical Transactions of the Royal Society B* 370(1666):20140379. [doi](https://doi.org/10.1098/rstb.2014.0379)
#' - Levine ME, et al. (2018). An epigenetic biomarker of aging for lifespan and healthspan. *Aging* 10(4):573-591. [doi](https://doi.org/10.18632/aging.101414)
#' - Lin DY (1994). Cox regression analysis of multivariate failure time data: the marginal approach. *Statistics in Medicine* 13(21):2233-2247. [doi](https://doi.org/10.1002/sim.4780132105)
#' - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
#'
#' **Next:** [Module 59 Where clock signal comes from](59_clock_signal_and_change.nb.html).
