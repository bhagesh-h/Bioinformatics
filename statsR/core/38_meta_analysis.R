#' ---
#' title: "Module 38 - [Meta-analysis](../../../docs/terms/meta-analysis.md) and evidence synthesis"
#' output: html_notebook
#' ---
#'

#' # Module 38: Meta-analysis and evidence synthesis
#'
#' **Curriculum link:** Topic 38, equations (38.1)-(38.7)
#' ([Topic 38](../../../docs/topics/topic-38-meta-analysis-and-evidence-synthesis.md))
#' **Assumes:** `05`, `14`.
#' **Reading order:** step 44 of 74, about 75 minutes.
#'
#' **Next:** [Module 55 Statistics for intervention studies](55_intervention_studies.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 14 many cells came from a few donors. Donors differ, so we gave each donor its own value and asked how much these values vary.
#'
#' Now go one level up. Eight research groups tested the same drug. Each group reports one effect and one [standard error](../../../docs/terms/standard-error.md). Four report "significant", four do
#' not. **Does the drug work?** Counting votes gives 4 to 4. That is the wrong way to add up evidence. This module shows a better way, and also
#' where it goes wrong: when the studies disagree, and when some studies are missing.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | combine studies by their precision, eq. (38.1) | weighted means |
#' | do the studies agree? $Q$, $I^2$ and $\tau^2$, eqs. (38.2)-(38.4) | a forest plot |
#' | the mean effect and its interval, eqs. (38.5)-(38.5a) | testing two intervals by simulation |
#' | what the next study may show, eq. (38.6) | a function that returns many results |
#' | missing studies: funnel plot and Egger's test | regression |
#' | combining [p-values](../../../docs/terms/p-value.md), eq. (38.7) | using a library function |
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
testing <- course$library("testing")

course$setup("38_meta_analysis")
set.seed(38)

#' ## 1. Precise studies count more
#'
#' Here are the eight studies. The effect is the difference between drug and control in [standard deviations](../../../docs/terms/standard-deviation.md). With $n$ patients per arm its
#' standard error is $\sqrt{2/n}$ (Module 05).
#'

#+ studies
patients <- c(15, 25, 30, 40, 60, 80, 120, 200)                            # per arm
effects <- c(0.61, 0.21, 0.55, 0.38, 0.30, 0.47, 0.36, 0.41)
errors <- sqrt(2 / patients)
course$show_table(data.frame(patients_per_arm = patients, effect = effects, standard_error = errors, significant = abs(effects / errors) > 1.96, row.names = paste("study", 1:8)), digits = 2)

#' Assume that all studies estimate the same effect $\theta$ (theta). A study with a small standard error is close to $\theta$, so it should count more. The best
#' weight is one divided by the squared standard error (eq. (38.1)):
#'
#' $$w_i = \frac{1}{\sigma_i^2}, \qquad \hat\theta = \frac{\sum_i w_i\,\hat\theta_i}{\sum_i w_i}, \qquad \mathrm{SE}(\hat\theta) = \frac{1}{\sqrt{\sum_i w_i}}$$
#'
#' where $\hat\theta_i$ is the effect in study $i$, $\sigma_i$ its standard error and $w_i$ its weight. This is called the **fixed-effect** estimate.
#'

#+ forest
weights <- 1 / errors^2
pooled <- sum(weights * effects) / sum(weights)
pooled_error <- 1 / sqrt(sum(weights))
cat(sprintf("weighted mean %.2f, standard error %.3f, 95%% interval %.2f to %.2f\n", pooled, pooled_error, pooled - 1.96 * pooled_error, pooled + 1.96 * pooled_error))
cat(sprintf("simple mean   %.2f, standard error %.3f\n", mean(effects), sqrt(sum(errors^2)) / 8))

# Studies as squares with 95% intervals, then summary rows: a list of label = c(centre, low, high).
forest <- function(effects, errors, summaries, colours, title, xlim = c(-0.7, 1.7)) {
  k <- length(effects)
  rows <- seq_len(k + length(summaries))
  graphics::plot(NA, xlim = xlim, ylim = rev(range(rows)), yaxt = "n", xlab = "effect with 95% interval", ylab = "", main = title)
  graphics::axis(2, at = rows, labels = c(paste("study", seq_len(k)), names(summaries)), las = 1)
  graphics::abline(v = 0, lty = 2, col = "grey50")
  graphics::segments(effects - 1.96 * errors, seq_len(k), effects + 1.96 * errors, seq_len(k))
  graphics::points(effects, seq_len(k), pch = 15, cex = 0.6 + 1.9 * min(errors) / errors, col = plots$PALETTE[["blue"]])
  for (i in seq_along(summaries)) {
    graphics::segments(summaries[[i]][2], k + i, summaries[[i]][3], k + i, lwd = 5, col = plots$PALETTE[[colours[i]]])
    graphics::points(summaries[[i]][1], k + i, pch = 18, cex = 1.4)
  }
}
course$show_plot("forest", function() {
  graphics::par(mar = c(4, 10, 2, 1))
  forest(effects, errors, list("weighted mean" = pooled + c(0, -1.96, 1.96) * pooled_error), "red", "Eight studies of one drug")
}, width = 7.5, height = 4.6)

#' **What you see.** This is a **forest plot**. Large studies have short lines and big squares. All eight squares are on the right of 0, also those of the four studies
#' that are "not significant". Together the studies give an effect of 0.40 and an interval far away from 0. The simple mean has a larger standard error, because it lets the
#' small studies speak as loudly as the large ones.
#'
#' **Why was the vote wrong?** A small study often misses a real effect (Module 09). "Not significant" is then a statement about the size of the study, not about the
#' drug.
#'

#' ### Example 1: Pool three studies by hand
#'
#' **Goal.** The effects are 0.2, 0.5 and 0.3, the standard errors 0.1, 0.2 and 0.1. What is the weighted mean?
#'

#+ example_1
w <- 1 / c(0.1, 0.2, 0.1)^2
cat(sprintf("weights %s, weighted mean %.3f\n", paste(round(w), collapse = " "), sum(w * c(0.2, 0.5, 0.3)) / sum(w)))

#' **What you see.** The weights are 100, 25 and 100, the mean is 0.278.
#'
#' **Why.** A standard error that is twice as large gives a weight that is four times smaller. So the 0.5 hardly pulls the mean up.
#'

#' ## 2. Do the studies agree?
#'
#' Now a second drug. Also eight studies, with the same numbers of patients. But the effects go from -0.10 to 0.95. Is this only chance? **Cochran's $Q$** adds up the squared distances from the weighted mean,
#' each in units of its standard error (eq. (38.2)):
#'
#' $$Q = \sum_i w_i\,(\hat\theta_i - \hat\theta)^2$$
#'
#' If all $k$ studies have the same true effect, $Q$ follows a [chi-square distribution](../../../docs/terms/chi-square-distribution.md) with $k-1$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md), and its average is $k-1$. What is above this average comes from real differences. We
#' express it in two ways (eqs. (38.3)-(38.4)):
#'
#' $$I^2 = \max\left(0,\ \frac{Q-(k-1)}{Q}\right), \qquad \hat\tau^2 = \max\left(0,\ \frac{Q-(k-1)}{\sum w_i - \sum w_i^2/\sum w_i}\right)$$
#'
#' - $I^2$ is a *share*: how much of the variation between the estimates is real, and not chance (Higgins and Thompson 2002).
#' - $\hat\tau$ (tau) is an *amount*: the standard deviation of the true effects, in the units of the effect.
#'
#' The formula for $\hat\tau^2$ is by DerSimonian and Laird. The function below also computes the results that we need in sections 3 and 4.
#'

#+ pool_studies
# Saved in the course library as biostat/synthesis.R
# Meta-analysis from one effect and one standard error per study (eqs. (38.1)-(38.6)).
pool_studies <- function(effects, errors) {
  k <- length(effects)
  w <- 1 / errors^2
  fixed <- sum(w * effects) / sum(w)
  Q <- sum(w * (effects - fixed)^2)
  tau2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  w_random <- 1 / (errors^2 + tau2)
  mean <- sum(w_random * effects) / sum(w_random)
  error_classic <- 1 / sqrt(sum(w_random))
  stretch <- sqrt(max(1, sum(w_random * (effects - mean)^2) / (k - 1)))
  half <- stats::qt(0.975, k - 1) * stretch * error_classic
  half_new <- if (k > 2) stats::qt(0.975, k - 2) * sqrt(tau2 + error_classic^2) else Inf
  c(fixed = fixed, error_fixed = 1 / sqrt(sum(w)), Q = Q, p_Q = stats::pchisq(Q, k - 1, lower.tail = FALSE),
    I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0, tau = sqrt(tau2),
    mean = mean, error_classic = error_classic, low = mean - half, high = mean + half,
    new_low = mean - half_new, new_high = mean + half_new)
}

#+ agreement
synthesis <- course$library("synthesis")

effects_2 <- c(0.95, -0.10, 0.70, 0.05, 0.62, 0.15, 0.75, 0.35)
first <- synthesis$pool_studies(effects, errors)
second <- synthesis$pool_studies(effects_2, errors)
course$show_table(data.frame(drug_1 = first, drug_2 = second)[c("fixed", "Q", "p_Q", "I2", "tau"), ], digits = 3)

#' **What you see.** For drug 1, $Q$ is below 7, the value that we expect from chance ($k-1=7$). For drug 2 it is far above. About two thirds of the variation is real, and the true
#' effects differ with a standard deviation of about 0.25.
#'
#' Do not use the p-value of $Q$ to decide if the studies agree. With few studies it misses real differences, and Higgins and Thompson (2002) advise to report $I^2$ or a similar
#' measure in place of the test.
#'

#' ### Example 2: A share is not an amount
#'
#' **Goal.** In two reviews the true effects differ by the same small amount, $\tau = 0.1$. The first review has small studies (standard error 0.2), the second has large ones
#' (standard error 0.05). What is $I^2$? When all standard errors are equal, it is about $\tau^2/(\tau^2+\sigma^2)$.
#'

#+ example_2
for (error in c("small studies" = 0.2, "large studies" = 0.05)) {
  cat(sprintf("%s: I2 = %.0f%%\n", if (error == 0.2) "small studies" else "large studies", 100 * 0.1^2 / (0.1^2 + error^2)))
}

#' **What you see.** 20% and 80%, although the studies differ by the same amount.
#'
#' **Why.** In large studies there is little chance variation, so the same real difference is a larger share. Report $\hat\tau$ next to $I^2$.
#'

#' ## 3. The mean of many true effects
#'
#' If the studies differ, there is no single "effect of drug 2". The **random-effects** model says: each study has its own true effect, and these effects have a
#' mean $\theta$ and a standard deviation $\tau$. We now estimate this mean (eq. (38.5)):
#'
#' $$w_i^* = \frac{1}{\sigma_i^2+\hat\tau^2}, \qquad \hat\theta_{\text{RE}} = \frac{\sum_i w_i^*\,\hat\theta_i}{\sum_i w_i^*}$$
#'
#' The new weights $w_i^*$ are more equal, because even a very large study tells us only about its own true effect.
#'
#' How certain is this mean? The classic answer is $\hat\theta_{\text{RE}} \pm 1.96/\sqrt{\sum w_i^*}$. It treats $\hat\tau$ as known. But with five studies $\hat\tau$ is a rough guess. The **Hartung-Knapp** interval
#' uses the spread that we see between the studies, and a [t distribution](../../../docs/terms/t-distribution.md) (eq. (38.5a)):
#'
#' $$\hat\theta_{\text{RE}} \pm t_{k-1}\sqrt{\frac{H}{\sum_i w_i^*}}, \qquad H = \max\left(1,\ \frac{\sum_i w_i^*(\hat\theta_i-\hat\theta_{\text{RE}})^2}{k-1}\right)$$
#'
#' where $t_{k-1}$ is the 97.5% [quantile](../../../docs/terms/quantile.md) of the t distribution with $k-1$ degrees of freedom. $H$ makes the interval longer when the studies lie far apart. The original method has no "at least 1" in it. This
#' small change is recommended when there are few studies of unequal size (Roever et al. 2015). We test both intervals. We make 2,000 reviews with a true mean of 0.4 and $\tau = 0.3$, and count how often each interval
#' contains 0.4.
#'

#+ coverage
one_review <- function(k) {
  se <- sqrt(2 / sample(patients, k, replace = TRUE))
  result <- synthesis$pool_studies(stats::rnorm(k, stats::rnorm(k, 0.4, 0.3), se), se)
  c(classic = abs(result[["mean"]] - 0.4) < 1.96 * result[["error_classic"]], hartung_knapp = result[["low"]] < 0.4 && 0.4 < result[["high"]])
}

numbers <- c(3, 5, 10, 20)
coverage <- t(sapply(numbers, function(k) rowMeans(replicate(2000, one_review(k)))))
rownames(coverage) <- paste(numbers, "studies")
course$show_table(as.data.frame(coverage), digits = 3)

course$show_plot("coverage", function() {
  graphics::matplot(numbers, coverage, type = "b", pch = 19, lty = 1, col = plots$PALETTE[c("red", "blue")], ylim = c(0.75, 1), xaxt = "n", xlab = "studies in the review", ylab = "intervals with the true mean")
  graphics::axis(1, at = numbers)
  graphics::abline(h = 0.95, lty = 2)
  graphics::legend("bottomright", bty = "n", lty = c(1, 1, 2), pch = c(19, 19, NA), col = c(plots$PALETTE[c("red", "blue")], "black"), legend = c("classic", "Hartung-Knapp", "promised: 95%"))
}, width = 7, height = 4.2)

#' **What you see.** With few studies the classic interval is too short: it misses the truth much more often than in 5% of the reviews. The Hartung-Knapp interval keeps its promise.
#'
#' IntHout et al. (2014) tested the original Hartung-Knapp method in a larger simulation, with a promise of 5% false alarms. The classic method could have more than 30%, Hartung-Knapp at most twice the promised number. In 689 real reviews, 25.1% of the significant results of the
#' classic method were not significant with Hartung-Knapp. They also warn: with five or fewer studies of very unequal size, be careful even with Hartung-Knapp.
#'

#' ## 4. What will the next study show?
#'
#' The interval of section 3 is about the *mean* of the true effects. A doctor in a new hospital asks something else: what will the drug do *here*? The **[prediction interval](../../../docs/terms/prediction-interval.md)** adds the
#' differences between studies (eq. (38.6)):
#'
#' $$\hat\theta_{\text{RE}} \pm t_{k-2}\sqrt{\hat\tau^2 + \frac{1}{\sum_i w_i^*}}$$
#'
#' where $t_{k-2}$ is the 97.5% quantile of the t distribution with $k-2$ degrees of freedom.
#'

#+ two_drugs
summary_rows <- function(result) {
  list("fixed effect" = result[["fixed"]] + c(0, -1.96, 1.96) * result[["error_fixed"]],
       "mean of the effects" = unname(result[c("mean", "low", "high")]), "a new study" = unname(result[c("mean", "new_low", "new_high")]))
}
course$show_plot("two_drugs", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4, 10, 2, 1))
  forest(effects, errors, summary_rows(first), c("red", "orange", "green"), "Drug 1: the studies agree")
  forest(effects_2, errors, summary_rows(second), c("red", "orange", "green"), "Drug 2: the studies disagree")
}, width = 13, height = 5)
course$show_table(data.frame(drug_1 = first, drug_2 = second)[c("mean", "low", "high", "new_low", "new_high"), ], digits = 2)

#' **What you see.** For drug 1 the three summaries are similar. For drug 2 the mean effect is clearly above 0, but the green bar goes below 0. So the drug works on average, and in a new
#' hospital it may still do nothing or harm.
#'
#' This is common. IntHout et al. (2016) looked at 479 reviews with a significant mean and with $I^2$ above 0. In 72.4% the prediction interval included no effect or an
#' effect in the opposite direction.
#'

#' ### Example 3: Same patients, more studies
#'
#' **Goal.** You can collect 120 patients per arm. Is it better to do one large study, or six small ones in different hospitals? The true effects differ with $\tau = 0.3$. With $k$ equal studies the
#' standard error of the mean is $\sqrt{(\tau^2 + \sigma^2)/k}$.
#'

#+ example_3
for (k in c(1, 2, 6)) cat(sprintf("%d studies of %d per arm: standard error %.2f\n", k, 120 / k, sqrt((0.3^2 + 2 / (120 / k)) / k)))

#' **What you see.** 0.33 for one study and 0.18 for six, with the same number of patients.
#'
#' **Why.** More patients in one hospital do not tell you how hospitals differ. Sweeney et al. (2017) saw this in real gene expression data: a meta-analysis became more accurate with more datasets, also when the total number
#' of samples was taken into account.
#'

#' ## 5. The studies you do not see
#'
#' A meta-analysis can only use what was published. Turner et al. (2008) compared the published trials of 12 antidepressants with the files of the US drug agency (FDA), which had all 74 registered trials. In the journals, 94% of the
#' trials looked positive. In the files, 51% were. The effect in the journals was 32% larger.
#'
#' We copy this situation. The true effect is 0.2. A significant positive study is always published, any other study only in 1 of 10 cases. This is close to
#' the real numbers: of 36 trials without a clear positive result, only 3 were published as such.
#'

#+ funnel
literature <- function(number, selection = TRUE) {
  se <- sqrt(2 / exp(stats::runif(number, log(10), log(200))))              # many small studies, few large ones
  found <- stats::rnorm(number, 0.2, se)
  published <- if (selection) found / se > 1.96 | stats::runif(number) < 0.1 else rep(TRUE, number)
  data.frame(found, se, published)
}

example <- literature(100)
seen <- example[example$published, ]
hidden <- example[!example$published, ]
course$show_plot("funnel", function() {
  graphics::plot(hidden$found, hidden$se, col = "grey50", xlim = range(example$found), ylim = c(0.47, 0), xlab = "effect", ylab = "standard error (small studies at the bottom)")
  graphics::points(seen$found, seen$se, pch = 19, col = plots$PALETTE[["blue"]])
  graphics::abline(a = -0.2 / 1.96, b = 1 / 1.96, lty = 3)
  graphics::abline(a = 0.2 / 1.96, b = -1 / 1.96, lty = 3)
  graphics::abline(v = 0.2, lty = 2)
  graphics::abline(v = synthesis$pool_studies(seen$found, seen$se)[["mean"]], lwd = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topright", bty = "n", cex = 0.85, pch = c(1, 19, NA, NA), lty = c(NA, NA, 2, 1), col = c("grey50", plots$PALETTE[["blue"]], "black", plots$PALETTE[["red"]]), legend = c("never published", "published", "true effect 0.2", "mean of the published"))
}, width = 7.5, height = 5)

#' **What you see.** This is a **funnel plot**. All studies together fill the dotted funnel evenly on both sides. The published ones do not: most are on the right, and few are in the lower left. Small studies without
#' a clear effect are missing. So the mean of the published studies is too large.
#'
#' **Egger's test** (Egger et al. 1997) turns this picture into a number. It fits a line to $\hat\theta_i/\sigma_i$ against $1/\sigma_i$. Without small-study [bias](../../../docs/terms/bias.md) this line goes through 0, so we test its intercept. How well does this
#' work? We repeat the literature 1,000 times.
#'

#+ egger
egger_p <- function(effects, errors) {
  summary(stats::lm(I(effects / errors) ~ I(1 / errors)))$coefficients[1, 4]
}

check_literature <- function(number, selection) {
  seen <- subset(literature(number, selection), published)
  if (nrow(seen) < 4) return(c(NA, NA, NA))
  result <- synthesis$pool_studies(seen$found, seen$se)
  c(result[["fixed"]], result[["mean"]], egger_p(seen$found, seen$se) < 0.05)
}

settings <- list(list(20, FALSE), list(20, TRUE), list(100, FALSE), list(100, TRUE))
checked <- t(sapply(settings, function(s) rowMeans(replicate(1000, check_literature(s[[1]], s[[2]])), na.rm = TRUE)))
dimnames(checked) <- list(sapply(settings, function(s) paste(s[[1]], "studies done,", if (s[[2]]) "selected" else "all published")), c("fixed_effect", "random_effects", "eggers_test_alarms"))
course$show_table(as.data.frame(checked), digits = 2)

#' **What you see.** With selection the mean is about 0.32, and the truth is 0.20. Fixed or [random effects](../../../docs/terms/fixed-and-random-effects.md): no difference. Five times more studies: no difference either, only more certainty
#' about the wrong value. Egger's test raises the alarm in about 4 of 10 large literatures, and in fewer than 2 of 10 small ones. So a silent test does not show that nothing is missing. Egger et al. (1997) say this
#' too: with few and small trials the test cannot detect much.
#'
#' A lopsided funnel can also have another reason, for example that small studies treated sicker patients. The real cure is to register studies before they start and to search for the unpublished ones.
#'

#' ## 6. Combining p-values answers another question
#'
#' Sometimes you have only p-values. **Fisher's method** combines them (eq. (38.7), Module 06):
#'
#' $$-2\sum_i \ln p_i \ \sim\ \chi^2_{2k} \quad \text{if no study has an effect}$$
#'
#' A small result says: *at least one* study has an effect. Look at two very different sets of five studies.
#'

#+ fisher
sets <- list("one strong study" = c(0.80, 0.02, -0.05, 0.03, 0.00), "opposite directions" = c(0.45, -0.45, 0.40, -0.40, 0.45))
five_errors <- rep(0.15, 5)
results <- lapply(sets, synthesis$pool_studies, errors = five_errors)
course$show_plot("fisher", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4, 10, 2, 1))
  for (name in names(sets)) {
    forest(sets[[name]], five_errors, list("mean of the effects" = unname(results[[name]][c("mean", "low", "high")])), "orange", name, xlim = c(-0.8, 1.2))
  }
}, width = 12, height = 4)
fisher_p <- sapply(sets, function(values) testing$fisher_combination(2 * stats::pnorm(-abs(values / five_errors)))[["p"]])
print(data.frame(fisher_p = sprintf("%.1g", fisher_p), mean_effect = sprintf("%.2f", sapply(results, `[[`, "mean")),
                 interval = sapply(results, function(r) sprintf("%.2f to %.2f", r[["low"]], r[["high"]])), I2 = sprintf("%.0f%%", 100 * sapply(results, `[[`, "I2"))))

#' **What you see.** Fisher's p-value is tiny both times. In the first set one study does all the work. In the second set the effects point in opposite directions, and [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md) p-values cannot see that. The
#' meta-analysis shows it: the intervals include 0, and $I^2$ is large.
#'
#' Use Fisher's method only if the question is "did anything happen anywhere?".
#'

#' ### Example 4: Three weak p-values
#'
#' **Goal.** Combine 0.04, 0.10 and 0.20.
#'

#+ example_4
combined <- testing$fisher_combination(c(0.04, 0.10, 0.20))
cat(sprintf("statistic %.2f with 6 degrees of freedom, p = %.3f\n", combined[["statistic"]], combined[["p"]]))

#' **What you see.** 0.027.
#'
#' **Why.** Three small p-values together are rare if nothing happens. But we do not learn how large the effect is.
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | several studies of the same question | pool effects and standard errors; never count significant studies |
#' | reporting the differences between studies | $\hat\tau$ and $I^2$, not only the p-value of $Q$ |
#' | fewer than about 20 studies | Hartung-Knapp interval |
#' | the result will be used in a new place | prediction interval |
#' | continuous outcomes, final analysis | a package with REML or Paule-Mandel for $\tau$; a review of [simulation studies](../../../docs/terms/monte-carlo-simulation.md) found them better than DerSimonian-Laird (Veroniki et al. 2016) |
#' | you suspect missing studies | funnel plot, trial registers; do not trust a silent Egger test |
#' | only p-values are available | Fisher's method, and say what it does not tell |
#' | gene expression | prefer more datasets over larger ones |
#'

#' ## What to take away
#'
#' 1. Weight each study by its precision. Do not count votes.
#' 2. $I^2$ is a share, $\hat\tau$ is an amount. Report both.
#' 3. If the studies differ, the pooled number is the mean of many effects, not "the effect".
#' 4. With few studies the classic interval is too short. Use Hartung-Knapp.
#' 5. The prediction interval tells what a new study may show.
#' 6. A meta-analysis of a selected literature is precise and wrong.
#'
#' ## Sources
#'
#' - Egger M, Davey Smith G, Schneider M, Minder C (1997). Bias in meta-analysis detected by a simple, graphical test. *BMJ* 315(7109):629-634. [doi](https://doi.org/10.1136/bmj.315.7109.629)
#' - Higgins JP, Thompson SG (2002). Quantifying heterogeneity in a meta-analysis. *Statistics in Medicine* 21(11):1539-1558. [doi](https://doi.org/10.1002/sim.1186)
#' - IntHout J, Ioannidis JP, Borm GF (2014). The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. *BMC Medical Research Methodology* 14:25. [doi](https://doi.org/10.1186/1471-2288-14-25)
#' - IntHout J, Ioannidis JP, Rovers MM, Goeman JJ (2016). Plea for routinely presenting prediction intervals in meta-analysis. *BMJ Open* 6(7):e010247. [doi](https://doi.org/10.1136/bmjopen-2015-010247)
#' - Roever C, Knapp G, Friede T (2015). Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. *BMC Medical Research Methodology* 15:99. [doi](https://doi.org/10.1186/s12874-015-0091-1)
#' - Sweeney TE, et al. (2017). Methods to increase reproducibility in differential gene expression via meta-analysis. *Nucleic Acids Research* 45(1):e1. [doi](https://doi.org/10.1093/nar/gkw797)
#' - Turner EH, et al. (2008). Selective publication of antidepressant trials and its influence on apparent efficacy. *New England Journal of Medicine* 358(3):252-260. [doi](https://doi.org/10.1056/NEJMsa065779)
#' - Veroniki AA, et al. (2016). Methods to estimate the between-study variance and its uncertainty in meta-analysis. *Research Synthesis Methods* 7(1):55-79. [doi](https://doi.org/10.1002/jrsm.1164)
#'
#' **Next:** [Module 55 Statistics for intervention studies](55_intervention_studies.nb.html).
#'
