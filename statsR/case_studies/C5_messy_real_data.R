#' ---
#' title: "Case study 5 - Real data, real problems"
#' output: html_notebook
#' ---
#'

#' # Case study 5: Real data, real problems
#'
#' **Curriculum link:** Topics 2, 3, 13, 15, 31, 50 combined
#' **Assumes:** `02`, `03`, `13`, `15`, `31`, `50`.
#' **Reading order:** step 74 of 74, about 45 minutes.
#'
#' **Next:** this is the last case study. Return to the [course map](https://bhagesh-h.github.io/Bioinformatics/).
#'
#' ## Where we are
#'
#' Every module simulated its data, so that we always knew the truth. Real
#' data are messier in ways no simulation fully predicts: values are missing,
#' the same person appears twice, scores are recorded on odd scales, and
#' measurements taken in a row are not independent. This case study works
#' through two small, real, public datasets that ship with R (and are saved
#' in `data/real/` so Python can read them too):
#'
#' - **Wisconsin breast biopsies** (`MASS::biopsy`): 699 fine-needle biopsies,
#'   nine cell features scored 1 to 10 by a pathologist, and the diagnosis
#'   (benign or malignant). Original source: Wolberg and Mangasarian (1990).
#' - **New York air quality** (`datasets::airquality`): daily ozone, sunlight,
#'   wind and temperature for May to September 1973.
#'
#' Each step finds one real problem, measures what it does, and fixes it with
#' a tool from an earlier module.
#'
#' ## Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")
testing <- course$library("testing")

course$setup("C5_messy_real_data")
set.seed(5)
biopsy <- utils::read.csv(file.path(course_root, "data", "real", "biopsy.csv"), colClasses = c(ID = "character"))
air <- utils::read.csv(file.path(course_root, "data", "real", "airquality.csv"))
features <- paste0("V", 1:9)
cat(sprintf("biopsy: %d rows, %d distinct patient IDs, %d missing values (all in V6)\n",
            nrow(biopsy), length(unique(biopsy$ID)), sum(is.na(biopsy[, features]))))
print(table(biopsy$class))

#' The same tables are also available directly in R as `MASS::biopsy` and
#' `datasets::airquality`; reading the CSV files keeps the two languages on
#' exactly the same data.
#'
#' ## Step 1: What is the unit? Repeated patient IDs
#'
#' There are 699 rows but fewer distinct IDs: some patients were biopsied more
#' than once. Rows from the same patient are not independent (the unit of
#' Foundations 1; Lazic et al. 2018). For a model of "is this biopsy
#' malignant", we keep one row per patient (the first), and count how much
#' that changes the sample size.

#+ repeats
repeats <- table(biopsy$ID)
cat(sprintf("IDs seen more than once: %d (the most often: %d times)\n", sum(repeats > 1), max(repeats)))
patients <- biopsy[!duplicated(biopsy$ID), ]
cat(sprintf("one row per patient: %d rows\n", nrow(patients)))

#' **What you see.** Several dozen IDs repeat, some many times. The analysis
#' below uses one row per patient. (Some repeated IDs may be different
#' patients sharing an ID by mistake; with real data you would ask the data
#' owner.)
#'
#' ## Step 2: Missing values: who is missing?
#'
#' Feature V6 ("bare nuclei") is missing for some biopsies. Dropping them is
#' safe only if missingness is unrelated to the outcome (missing completely
#' at random, Module 15). We check whether the diagnosis differs between
#' biopsies with and without V6, with the [chi-squared](../../../docs/terms/chi-square-distribution.md) test of Module 07.

#+ missing
missing_table <- table(missing = is.na(patients$V6), class = patients$class)
print(missing_table)
chi <- testing$chi_square_2x2(unclass(missing_table))
cat(sprintf("is missingness related to the diagnosis? chi-squared p = %.3f (malignant among missing: %.0f%%, among observed: %.0f%%)\n",
            chi$p, 100 * missing_table["TRUE", "malignant"] / sum(missing_table["TRUE", ]),
            100 * missing_table["FALSE", "malignant"] / sum(missing_table["FALSE", ])))
cat(sprintf("Fisher's exact test (safer with small counts): p = %.3f\n", stats::fisher.test(missing_table)$p.value))

#' **What you see.** Biopsies with missing V6 are mostly benign, more so than
#' the rest. The chi-squared p is near 0.05, but one cell has an expected
#' count below 5, so Fisher's exact test (Module 07) is the safer check, and
#' it gives a similar answer: missingness may well be related to the
#' diagnosis. Dropping these biopsies would slightly change the case mix. Here
#' they are few, so we compare two simple choices in Step 4: drop them, or
#' fill V6 with the median of the observed values (a single imputation, which
#' understates uncertainty; Module 15 describes multiple imputation, and
#' Sterne et al. 2009 explain how to report it).
#'
#' ## Step 3: Scores on a 1-to-10 scale
#'
#' The features are ordinal scores, not measurements (Module 02). Most sit at
#' 1, with a long tail. Treating them as numbers in a [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md)
#' assumes each step on the scale adds the same log-odds; that is a modelling
#' choice to state, not a fact. A quick check: the malignant share at each
#' score of one feature.

#+ fig_scores
share <- tapply(patients$class == "malignant", patients$V1, mean)
course$show_plot("scores", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::barplot(share, col = plots$PALETTE[["blue"]], border = NA, xlab = "V1 (clump thickness score)",
                    ylab = "share malignant", main = "The malignant share rises with the score")
  graphics::hist(patients$V1, breaks = seq(0.5, 10.5, 1), col = plots$PALETTE[["light"]], border = "white",
                 xlab = "V1 score", ylab = "patients", main = "Scores pile up at the low end")
}, width = 11, height = 4)

#' `tapply(values, groups, mean)` computes the malignant share within each
#' score. **What you see.** The share of malignant biopsies rises steadily
#' with the score, roughly as a straight line on the log-odds scale would, so
#' using the score as a number is reasonable here.
#'
#' ## Step 4: A classifier, honestly validated
#'
#' A logistic regression (Module 13) on all nine scores, judged by
#' [cross-validated](../../../docs/terms/cross-validation.md) [AUC](../../../docs/terms/auc.md) (Module 31), under the two missing-value choices.

#+ classifier
auc <- function(scores, labels) {
  cases <- scores[labels == 1]
  controls <- scores[labels == 0]
  mean(outer(cases, controls, ">")) + 0.5 * mean(outer(cases, controls, "=="))
}
cross_validated_auc <- function(data, n_folds) {
  X <- cbind(intercept = 1, as.matrix(data[, features]))
  y <- as.numeric(data$class == "malignant")
  folds <- split(sample(length(y)), rep(seq_len(n_folds), length.out = length(y)))
  predictions <- numeric(length(y))
  for (held_out in folds) {
    fit <- models$generalized_linear_model(X[-held_out, ], y[-held_out], family = "binomial")
    predictions[held_out] <- X[held_out, ] %*% fit$coef
  }
  auc(predictions, y)
}
dropped <- patients[!is.na(patients$V6), ]
filled <- patients
filled$V6[is.na(filled$V6)] <- stats::median(patients$V6, na.rm = TRUE)
cat(sprintf("cross-validated AUC: dropping missing rows %.3f (n = %d); median-filled %.3f (n = %d)\n",
            cross_validated_auc(dropped, 10), nrow(dropped), cross_validated_auc(filled, 10), nrow(filled)))

#' **What you see.** The scores separate benign from malignant biopsies very
#' well, and the missing-value choice barely matters here because so few
#' values are missing. With real data, always report how missing values were
#' handled and check that the conclusion does not hinge on it.
#'
#' ## Step 5: Air quality: skew, missing days and time
#'
#' The second dataset measures ozone daily. Three real problems appear at once:
#' ozone is right-skewed (Module 03), about a quarter of days are missing
#' (Module 15), and consecutive days are alike (Module 50). We model log ozone
#' from temperature and wind on the days with complete data, then look at the
#' [residuals](../../../docs/terms/residual.md) in time order.

#+ fig_air_quality
complete <- air[stats::complete.cases(air[, c("Ozone", "Temp", "Wind")]), ]
skewness <- function(v) mean((v - mean(v))^3) / mean((v - mean(v))^2)^1.5
cat(sprintf("%d of %d days miss ozone; skewness of ozone %.2f, of log ozone %.2f\n",
            sum(is.na(air$Ozone)), nrow(air), skewness(complete$Ozone), skewness(log(complete$Ozone))))
fit <- models$linear_model(cbind(intercept = 1, temperature = complete$Temp, wind = complete$Wind), log(complete$Ozone))
course$show_table(fit$table(), digits = 4)
residuals <- fit$residuals
lag1 <- stats::cor(residuals[-length(residuals)], residuals[-1])
log_ozone <- log(complete$Ozone)
cat(sprintf("lag-1 autocorrelation of log ozone itself: %.2f\n", stats::cor(log_ozone[-length(log_ozone)], log_ozone[-1])))
cat(sprintf("lag-1 autocorrelation of residuals (between consecutive available days): %.2f;  %d days worth about %.0f independent ones (eq. (50.2))\n",
            lag1, length(residuals), length(residuals) * (1 - lag1) / (1 + lag1)))

course$show_plot("air_quality", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::hist(complete$Ozone, breaks = 25, col = plots$PALETTE[["light"]], border = "white",
                 xlab = "ozone (ppb)", main = "Ozone is right-skewed")
  graphics::plot(residuals, type = "o", pch = 19, cex = 0.4, col = plots$PALETTE[["blue"]],
                 xlab = "day (complete days, in order)", ylab = "residual of log ozone", main = "Residuals in time order")
  graphics::abline(h = 0)
}, width = 11, height = 4)

#' **What you see.** Log ozone is much less [skewed](../../../docs/terms/skewness.md) than ozone. Warmer, calmer
#' days have more ozone. That agrees with later studies: in 74 areas of the
#' eastern US, temperature was one of the two most important weather variables
#' for daily ozone (Davis et al. 2011), and low wind speed went with high
#' ozone in London, Paris and Rome (Bi et al. 2022). Once temperature and wind
#' are in the model, the residuals are only weakly autocorrelated, so the
#' effective number of days is close to the count and the table's
#' [standard errors](../../../docs/terms/standard-error.md) are nearly right. That had to be checked, not assumed:
#' ozone itself is strongly autocorrelated, and a model without temperature
#' would leave runs in its residuals. (Missing days also break the sequence,
#' so "consecutive" rows are not always consecutive days.)
#'
#' ## What to take away
#'
#' 1. Count units before rows: repeated IDs are repeated measurements.
#' 2. Ask who is missing, not just how many; check whether missingness
#'    relates to the outcome.
#' 3. Ordinal scores used as numbers are an assumption; check it against the
#'    outcome.
#' 4. Validate classifiers on held-out data, and check that the conclusion
#'    survives other reasonable choices for missing values.
#' 5. Transform skewed outcomes, and check residuals in time order for
#'    [autocorrelation](../../../docs/terms/autocorrelation.md).
#'
#' ## Sources
#'
#' - Bi Z, Ye Z, He C, Li Y (2022). Analysis of the meteorological factors affecting the short-term increase in O3 concentrations in nine global cities during COVID-19. *Atmospheric Pollution Research* 13(9):101523. [doi](https://doi.org/10.1016/j.apr.2022.101523)
#' - Davis J, Cox W, Reff A, Dolwick P (2011). A comparison of CMAQ-based and observation-based statistical models relating ozone to meteorological parameters. *Atmospheric Environment* 45(20):3481-3487. [doi](https://doi.org/10.1016/j.atmosenv.2010.12.060)
#' - Lazic SE, Clarke-Williams CJ, Munafo MR (2018). What exactly is 'N' in cell culture and animal experiments? *PLoS Biology* 16(4):e2005282. [doi](https://doi.org/10.1371/journal.pbio.2005282)
#' - Sterne JAC, et al. (2009). Multiple imputation for missing data in epidemiological and clinical research: potential and pitfalls. *BMJ* 338:b2393. [doi](https://doi.org/10.1136/bmj.b2393)
#' - Wolberg WH, Mangasarian OL (1990). Multisurface method of pattern separation for medical diagnosis applied to breast cytology. *PNAS* 87(23):9193-9196. [doi](https://doi.org/10.1073/pnas.87.23.9193)
#'
#' **Next:** this is the last case study. Return to the [course map](https://bhagesh-h.github.io/Bioinformatics/).
