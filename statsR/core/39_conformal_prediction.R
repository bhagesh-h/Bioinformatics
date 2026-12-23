#' ---
#' title: "Module 39 - [Conformal prediction](../../../docs/terms/conformal-prediction.md) and distribution-free uncertainty"
#' output: html_notebook
#' ---
#'

#' # Module 39: Conformal prediction and distribution-free uncertainty
#'
#' **Curriculum link:** Topic 39, equations (39.1)-(39.6)
#' ([Topic 39](../../../docs/topics/topic-39-conformal-prediction-and-distribution-free-uncertainty.md))
#' **Assumes:** `31`.
#' **Reading order:** step 46 of 72, about 90 minutes.
#'
#' **Next:** [Module 40 Designing a simulation study](40_simulation_and_benchmarking.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 31 trained models that predict and measured how good they are *on average*. Module 11 put an interval around a prediction. But that interval was right
#' only if the model was right: a straight line, and the same noise everywhere.
#'
#' A doctor has one patient and one prediction, for example 5.2. **How far can the truth be from 5.2?** We want an answer that holds even if the model is wrong. This sounds impossible.
#' It needs only one simple idea: look at how wrong the model was for other patients that it had never seen.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | an interval around any model, eqs. (39.1)-(39.3) | sorting the errors |
#' | why the rank is $(n+1)(1-\alpha)$ | repeated calibration in a loop |
#' | what the promise does not say | coverage in groups |
#' | intervals that follow the noise, eq. (39.4) | [quantiles](../../../docs/terms/quantile.md) of the nearest neighbours |
#' | sets of possible labels, eq. (39.5) | tables of TRUE and FALSE |
#' | new patients that differ from the old ones, eqs. (39.5a)-(39.6) | weighted quantiles |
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

course$setup("39_conformal_prediction")
set.seed(39)

#' ## 1. A wrong model with an honest interval
#'
#' We predict the response $y$ of a patient from a marker $x$. The true relation is a curve, and the noise grows with $x$. We fit a straight line. This model is wrong, and we do it on purpose.
#'
#' **Split conformal prediction** needs three steps:
#'
#' 1. Train the model $\hat f$ on one group of patients.
#' 2. Take a second group of $n$ patients, the **calibration set**. For each one compute how wrong the model is (eq. (39.1)). This number is the **score**:
#'
#' $$s_i = |y_i - \hat f(x_i)|$$
#'
#' 3. Sort the scores and take the one with this rank (eq. (39.2)):
#'
#' $$\hat q = \text{the } \lceil (n+1)(1-\alpha) \rceil\text{-th smallest score}$$
#'
#' where $1-\alpha$ is the coverage that we want, here 0.9, and $\lceil\ \rceil$ means "round up". The interval for a new patient is $\hat f(x) \pm \hat q$.
#'

#+ conformal_threshold
# Saved in the course library as biostat/prediction.R
# The ceil((n + 1)(1 - alpha))-th smallest score (eq. (39.2)); infinite if there are too few scores.
conformal_threshold <- function(scores, alpha = 0.1) {
  rank <- ceiling(round((length(scores) + 1) * (1 - alpha), 9))
  if (rank > length(scores)) Inf else sort(scores)[rank]
}

#+ wrong_model
prediction <- course$library("prediction")

new_patients <- function(n) {
  x <- stats::runif(n, 0, 3)
  data.frame(x, y = 2 * sin(2 * x) + x + stats::rnorm(n, 0, 0.2 + 0.4 * x))
}

training <- new_patients(3000)
calibration <- new_patients(1000)
new <- new_patients(3000)

line <- stats::coef(stats::lm(y ~ x, data = training))
predict_y <- function(x) line[[1]] + line[[2]] * x
q <- prediction$conformal_threshold(abs(calibration$y - predict_y(calibration$x)))
inside <- abs(new$y - predict_y(new$x)) <= q
cat(sprintf("threshold %.2f, new patients inside the interval: %.1f%%\n", q, 100 * mean(inside)))

grid <- seq(0, 3, length.out = 100)
course$show_plot("wrong_model", function() {
  graphics::plot(new$x, new$y, pch = 19, cex = 0.35, col = ifelse(inside, "grey60", plots$PALETTE[["red"]]), ylim = c(-3, 6.5), xlab = "marker x", ylab = "response y")
  graphics::polygon(c(grid, rev(grid)), c(predict_y(grid) - q, rev(predict_y(grid) + q)), border = NA, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.2))
  graphics::lines(grid, predict_y(grid), lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.85, pch = c(19, 19, NA, 15), lty = c(NA, NA, 1, NA), col = c("grey60", plots$PALETTE[["red"]], "black", grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.3)), legend = c("inside", "outside", "the model", "90% interval"))
}, width = 7.5, height = 4.8)

#' **What you see.** The line misses the curve. Still, about 90% of the new patients are inside the interval.
#'
#' **Why does this work?** A new patient comes from the same population as the calibration patients. So the new score can take any rank among the old ones, and each rank is equally likely. In 9 of 10 cases it is not among the
#' largest 10%. We used nothing about the model or the shape of the data. This gives the promise (eq. (39.3))
#'
#' $$\Pr(\text{new } y \text{ is inside the interval}) \ge 1-\alpha$$
#'
#' for any model and any distribution, also with few patients (Lei et al. 2018). The price of a bad model is a wide interval, not a false one.
#'

#' ### Example 1: An interval by hand
#'
#' **Goal.** Nine calibration errors are 0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5 and 0.8. The model predicts 5. What is the 80% interval?
#'

#+ example_1
threshold <- prediction$conformal_threshold(c(0.2, 1.1, 0.4, 0.9, 0.3, 1.6, 0.7, 0.5, 0.8), alpha = 0.2)
cat(sprintf("threshold %.1f, interval %.1f to %.1f\n", threshold, 5 - threshold, 5 + threshold))

#' **What you see.** 3.9 to 6.1.
#'
#' **Why.** The rank is $(9+1) \times 0.8 = 8$. The eighth of the nine sorted errors is 1.1.
#'

#' ### Example 2: How many calibration patients do I need?
#'
#' **Goal.** Find the smallest $n$ for a 90%, a 95% and a 99% interval. The rank must not be larger than $n$.
#'

#+ example_2
for (alpha in c(0.10, 0.05, 0.01)) {
  enough <- sapply(1:1000, function(n) is.finite(prediction$conformal_threshold(seq_len(n), alpha)))
  cat(sprintf("%.0f%% interval: at least %d patients\n", 100 * (1 - alpha), which(enough)[1]))
}

#' **What you see.** 9, 19 and 99.
#'
#' **Why.** With 8 patients the new one is the most extreme of nine in 1 of 9 cases. This is more than 10%, so no finite interval can promise 90%. The function then returns infinity, which is the honest answer.
#'

#' ## 2. Why n + 1 and not n?
#'
#' It is tempting to take simply the 90% quantile of the scores. We compare the two rules for small calibration sets. Each is repeated 2,000 times.
#'

#+ small_calibration_sets
average_coverage <- function(n) {
  rowMeans(replicate(2000, {
    patients <- new_patients(n)
    scores <- abs(patients$y - predict_y(patients$x))
    patients <- new_patients(100)
    errors <- abs(patients$y - predict_y(patients$x))
    c("rank (n+1)(1-alpha)" = mean(errors <= prediction$conformal_threshold(scores)), "plain 90% quantile" = mean(errors <= stats::quantile(scores, 0.9)))
  }))
}

sizes <- c(10, 20, 50, 100)
coverage <- t(sapply(sizes, average_coverage))
rownames(coverage) <- paste(sizes, "patients")
course$show_table(coverage, digits = 3)

course$show_plot("small_calibration_sets", function() {
  graphics::matplot(1:4, coverage, type = "b", pch = 19, lty = 1, col = plots$PALETTE[c("blue", "red")], ylim = c(0.75, 0.96), xaxt = "n", xlab = "calibration patients", ylab = "new patients inside")
  graphics::axis(1, at = 1:4, labels = sizes)
  graphics::abline(h = 0.9, lty = 2)
  graphics::legend("bottomright", bty = "n", lty = c(1, 1, 2), pch = c(19, 19, NA), col = c(plots$PALETTE[c("blue", "red")], "black"), legend = c(colnames(coverage), "promised: 90%"))
}, width = 7, height = 4.2)

#' **What you see.** The plain quantile covers too little. With 10 patients it reaches only 83%. The rank with $n+1$ keeps the promise at every size, because it counts the new patient too.
#'

#' ## 3. What the promise does not say
#'
#' The promise is about the *average* patient. Look again at the red points in the first figure: they are not spread evenly. We count the coverage in six groups of $x$.
#'

#+ coverage_by_group
edges <- seq(0, 3, length.out = 7)
labels <- sprintf("%.1f-%.1f", edges[-7], edges[-1])
group <- cut(new$x, edges, labels = labels, include.lowest = TRUE)
by_group <- tapply(inside, group, mean)

course$show_plot("coverage_by_group", function() {
  graphics::barplot(by_group, col = plots$PALETTE[["blue"]], border = NA, ylim = c(0, 1.2), xlab = "marker x", ylab = "new patients inside")
  graphics::abline(h = 0.9, lty = 2)
  graphics::legend("topright", bty = "n", lty = 2, legend = "promised on average: 90%")
}, width = 7, height = 4)
cat("coverage by group:", round(by_group, 2), "\n")

#' **What you see.** Where the noise is small, about 95% are inside. In the two groups with the most noise it is only about 80%. For a patient in such a group, the "90% interval" is not a 90% interval.
#'
#' Can a better method promise 90% for every single patient? No. Barber et al. (2021) write that such an exact promise is impossible without assumptions about the data. But we can come closer.
#'

#' ## 4. Intervals that follow the noise
#'
#' The interval in section 1 has the same width everywhere. Instead, we let the model predict two values: a low one that 5% of similar patients are below, and a high one that 5% are above. Then we calibrate this
#' band. The score says how far a patient is outside the band. It is negative for a patient inside (eq. (39.4)):
#'
#' $$s_i = \max\big(\hat q_{\text{low}}(x_i) - y_i,\ \ y_i - \hat q_{\text{high}}(x_i)\big)$$
#'
#' where $\hat q_{\text{low}}$ and $\hat q_{\text{high}}$ are the two predicted quantiles. The band is moved outwards on both sides by the threshold of eq. (39.2). This is **conformalised quantile regression** (CQR; Romano et al. 2019).
#' Our simple model takes the quantiles of the 100 training patients with the most similar $x$.
#'

#+ following_the_noise
# 5% and 95% quantile of y among the 100 training patients nearest to each x.
band <- function(x) {
  limits <- vapply(x, function(value) stats::quantile(training$y[order(abs(training$x - value))[1:100]], c(0.05, 0.95)), numeric(2))
  data.frame(low = limits[1, ], high = limits[2, ])
}

limits <- band(calibration$x)
shift <- prediction$conformal_threshold(pmax(limits$low - calibration$y, calibration$y - limits$high))
limits <- band(new$x)
inside_cqr <- new$y >= limits$low - shift & new$y <= limits$high + shift
by_group_cqr <- tapply(inside_cqr, group, mean)
cat(sprintf("new patients inside: %.1f%%\n", 100 * mean(inside_cqr)))
cat("coverage by group:", round(by_group_cqr, 2), "\n")
cat(sprintf("average width: same width %.2f, following the noise %.2f\n", 2 * q, mean(limits$high - limits$low + 2 * shift)))

course$show_plot("following_the_noise", function() {
  graphics::par(mfrow = c(1, 2))
  sorted <- order(new$x)
  graphics::plot(new$x, new$y, pch = 19, cex = 0.35, col = ifelse(inside_cqr, "grey60", plots$PALETTE[["red"]]), ylim = c(-3, 6.5), xlab = "marker x", ylab = "response y")
  graphics::polygon(c(new$x[sorted], rev(new$x[sorted])), c((limits$low - shift)[sorted], rev((limits$high + shift)[sorted])), border = NA, col = grDevices::adjustcolor(plots$PALETTE[["green"]], 0.25))
  graphics::legend("topleft", bty = "n", cex = 0.85, pch = c(19, 19, 15), col = c("grey60", plots$PALETTE[["red"]], grDevices::adjustcolor(plots$PALETTE[["green"]], 0.35)), legend = c("inside", "outside", "90% interval"))
  graphics::barplot(rbind(by_group, by_group_cqr), beside = TRUE, col = plots$PALETTE[c("blue", "green")], border = NA, ylim = c(0, 1.25), xlab = "marker x", ylab = "new patients inside")
  graphics::abline(h = 0.9, lty = 2)
  graphics::legend("topright", bty = "n", cex = 0.85, horiz = TRUE, fill = plots$PALETTE[c("blue", "green")], border = NA, legend = c("same width", "following the noise"))
}, width = 13, height = 4.8)

#' **What you see.** The band is narrow where patients are similar and wide where they differ. The coverage is now near 90% in every group, and the intervals are shorter on average. Romano et al. (2019) also found
#' shorter intervals on real datasets.
#'

#' ## 5. Labels instead of numbers
#'
#' A classifier gives each cell a probability for each cell type. We want a *set* of labels that contains the true one with 90% probability. The score of a calibration cell is one minus the probability of its true type. The set for a new cell is
#' (eq. (39.5))
#'
#' $$\hat C(x) = \{\,y:\ 1-\hat\pi_y(x) \le \hat q\,\}$$
#'
#' where $\hat\pi_y(x)$ is the predicted probability of type $y$. In words: all labels that are not too surprising.
#'

#+ prediction_sets
types <- c("T cell", "NK cell", "B cell")
centres <- rbind(c(0, 0), c(1.5, 0), c(0.75, 1.3))

new_cells <- function(n) {
  label <- sample(3, n, replace = TRUE)
  list(x = centres[label, ] + matrix(stats::rnorm(2 * n, 0, 0.6), n), label = label)
}

cells_training <- new_cells(600)
means <- t(sapply(1:3, function(type) colMeans(cells_training$x[cells_training$label == type, ])))

distances <- function(x) sapply(1:3, function(type) sqrt((x[, 1] - means[type, 1])^2 + (x[, 2] - means[type, 2])^2))

probabilities <- function(x) {
  likelihood <- exp(-distances(x)^2 / (2 * 0.6^2))
  likelihood / rowSums(likelihood)
}

cells_calibration <- new_cells(1000)
cells_new <- new_cells(2000)
q_label <- prediction$conformal_threshold(1 - probabilities(cells_calibration$x)[cbind(1:1000, cells_calibration$label)])
sets <- 1 - probabilities(cells_new$x) <= q_label                          # one row per cell, one column per type
size <- rowSums(sets)
cat(sprintf("a label enters the set if its probability is at least %.2f\n", 1 - q_label))
cat(sprintf("the true type is in the set for %.1f%% of the cells\n", 100 * mean(sets[cbind(1:2000, cells_new$label)])))
cat("cells by number of labels:", paste0(names(table(size)), ": ", round(100 * table(size) / 2000), "%", collapse = ", "), "\n")

course$show_plot("prediction_sets", function() {
  colours <- plots$PALETTE[c("light", "orange", "red")]
  graphics::plot(cells_new$x, pch = 19, cex = 0.5, col = colours[size], xlab = "marker 1", ylab = "marker 2")
  graphics::text(centres, types, font = 2)
  shown <- sort(unique(size))
  graphics::legend("topright", bty = "n", pch = 19, col = colours[shown], legend = paste(shown, ifelse(shown > 1, "labels", "label")))
}, width = 6.8, height = 5.2)

#' **What you see.** Most cells get one label. Cells between two types get two, and a few in the middle get all three. "T cell or NK cell" is an honest answer. A single label would hide the doubt.
#'

#' ### Example 3: Which labels enter the set?
#'
#' **Goal.** A cell has the probabilities 0.6 (T cell), 0.3 (NK cell) and 0.1 (B cell). The threshold is 0.75.
#'

#+ example_3
chances <- c("T cell" = 0.6, "NK cell" = 0.3, "B cell" = 0.1)
print(names(chances)[1 - chances <= 0.75])

#' **What you see.** T cell and NK cell.
#'
#' **Why.** A label needs a probability of at least $1 - 0.75 = 0.25$.
#'

#' ### A cell type that the model has never seen
#'
#' Many people think that an unknown kind of cell gets an empty set or a large one. We test it. We add 500 macrophages, which were not in the training data. They lie far to the right. We also try a second score: the distance
#' to the nearest known type.
#'

#+ unknown_type
macrophages <- cbind(stats::rnorm(500, 4, 0.6), stats::rnorm(500, 0.2, 0.6))
sets_unknown <- 1 - probabilities(macrophages) <= q_label
cat(sprintf("macrophages with exactly one label: %.0f%%, called NK cell: %.0f%%\n", 100 * mean(rowSums(sets_unknown) == 1), 100 * mean(sets_unknown[, 2])))

nearest <- function(x) apply(distances(x), 1, min)
q_distance <- prediction$conformal_threshold(nearest(cells_calibration$x), alpha = 0.01)
cat(sprintf("too far from every known type: %.1f%% of the known cells, %.0f%% of the macrophages\n", 100 * mean(nearest(cells_new$x) > q_distance), 100 * mean(nearest(macrophages) > q_distance)))

course$show_plot("unknown_type", function() {
  colours <- grDevices::adjustcolor(plots$PALETTE[c("blue", "red")], 0.6)
  bins <- seq(0, 6, by = 0.1)
  graphics::hist(nearest(cells_new$x), bins, freq = FALSE, col = colours[1], border = NA, xlim = c(0, 5), xlab = "distance to the nearest known type", main = "")
  graphics::hist(nearest(macrophages), bins, freq = FALSE, col = colours[2], border = NA, add = TRUE)
  graphics::abline(v = q_distance, lty = 2)
  graphics::legend("topright", bty = "n", pch = c(15, 15, NA), lty = c(NA, NA, 2), col = c(colours, "black"), legend = c("known types", "macrophages", "99% of the known cells are below"))
}, width = 8, height = 4.2)

#' **What you see.** Almost every macrophage gets one label with full confidence: "NK cell". This is wrong.
#'
#' **Why.** The probabilities only compare the known types with each other. "NK cell" is far away, but the other two are even farther. A small set means "one known type is much more likely than the others". It does not mean "I know this
#' cell". The distance score asks the right question, and marks the macrophages as unknown.
#'

#' ## 6. When the new patients are different
#'
#' Everything above needs one condition: calibration patients and new patients are like draws from the same bag, in any order (eq. (39.5a)). This is called **exchangeability**. Now the model moves to a hospital with sicker patients, who have
#' higher values of $x$.
#'
#' If we know how the two groups differ, we can repair the interval. Each calibration patient gets a weight $w(x)$: how much more often such a patient appears in the new hospital than in the old one. The threshold becomes a weighted quantile
#' (eq. (39.6); Tibshirani et al. 2019):
#'
#' $$\hat q(x) = \text{the smallest } s \text{ with } \sum_{i:\,s_i \le s} w(x_i) \ \ge\ (1-\alpha)\Big(\sum_{i=1}^{n} w(x_i) + w(x)\Big)$$
#'
#' where $x$ is the new patient. With all weights equal to 1 this is eq. (39.2) again. In our example the density in the new hospital grows with $x^3$, so $w(x) = 4(x/3)^3$.
#'

#+ new_hospital
weighted_threshold <- function(scores, weights, new_weights, alpha = 0.1) {
  sorted <- order(scores)
  total <- cumsum(weights[sorted])
  position <- findInterval((1 - alpha) * (total[length(total)] + new_weights), total, left.open = TRUE) + 1
  c(scores[sorted], Inf)[position]
}

weight <- function(x) 4 * (x / 3)^3
rows <- t(replicate(300, {
  patients <- new_patients(500)
  scores <- abs(patients$y - predict_y(patients$x))
  x_sick <- 3 * stats::rbeta(500, 4, 1)
  y_sick <- 2 * sin(2 * x_sick) + x_sick + stats::rnorm(500, 0, 0.2 + 0.4 * x_sick)
  same <- new_patients(500)
  plain <- prediction$conformal_threshold(scores)
  c("same hospital" = mean(abs(same$y - predict_y(same$x)) <= plain), "new hospital" = mean(abs(y_sick - predict_y(x_sick)) <= plain),
    "new hospital, weighted" = mean(abs(y_sick - predict_y(x_sick)) <= weighted_threshold(scores, weight(patients$x), weight(x_sick))))
}))
for (name in colnames(rows)) cat(sprintf("%s: %.1f%%\n", name, 100 * mean(rows[, name])))

course$show_plot("new_hospital", function() {
  graphics::boxplot(rows, outline = FALSE, medcol = plots$PALETTE[["red"]], col = "white", ylab = "new patients inside")
  graphics::abline(h = 0.9, lty = 2)
}, width = 7, height = 4.2)

#' **What you see.** In the new hospital the promise is broken. The weights bring it back.
#'
#' This works only if the *relation* between $x$ and $y$ is the same in both hospitals, and if we know the weights. They can be estimated from many new patients without outcomes. If the relation itself has changed, only new calibration patients from the
#' new hospital help.
#'
#' The same condition matters for groups. If one patient gives 500 cells, these cells are not 500 independent draws. Calibrate with whole patients (Modules 01 and 31).
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | a prediction for one patient is used for a decision | give an interval or a set, not only one value |
#' | the noise differs between patients | quantile model plus calibration (CQR) |
#' | a subgroup is important | report the coverage in this subgroup; calibrate it separately if it is large enough |
#' | fewer than 20 calibration patients | do not promise 95% |
#' | cells or samples from the same patients | split by patient |
#' | new hospital, platform or batch | new calibration patients from there, or weights |
#' | unknown cell types are possible | use a distance score next to the label set |
#'
#' In medicine this is still young. Vazquez and Facelli (2022) found only 14 papers with clinical uses, most of them made without practising doctors.
#'

#' ## What to take away
#'
#' 1. Errors on patients that the model has not seen give an honest interval around any model.
#' 2. Take the rank $(n+1)(1-\alpha)$, rounded up.
#' 3. The promise is for the average patient, not for each group.
#' 4. A quantile model makes the interval wide where it must be wide.
#' 5. A set with several labels shows doubt between known types. It does not recognise unknown types.
#' 6. A new population breaks the promise.
#'
#' ## Sources
#'
#' - Barber RF, Candes EJ, Ramdas A, Tibshirani RJ (2021). The limits of distribution-free conditional predictive inference. *Information and Inference* 10(2):455-482. [doi](https://doi.org/10.1093/imaiai/iaaa017)
#' - Lei J, G'Sell M, Rinaldo A, Tibshirani RJ, Wasserman L (2018). Distribution-free predictive inference for regression. *Journal of the American Statistical Association* 113(523):1094-1111. [doi](https://doi.org/10.1080/01621459.2017.1307116)
#' - Romano Y, Patterson E, Candes EJ (2019). Conformalized quantile regression. *Advances in Neural Information Processing Systems* 32. [doi](https://doi.org/10.48550/arXiv.1905.03222)
#' - Tibshirani RJ, Barber RF, Candes EJ, Ramdas A (2019). Conformal prediction under covariate shift. *Advances in Neural Information Processing Systems* 32. [doi](https://doi.org/10.48550/arXiv.1904.06019)
#' - Vazquez J, Facelli JC (2022). Conformal prediction in clinical medical sciences. *Journal of Healthcare Informatics Research* 6(3):241-252. [doi](https://doi.org/10.1007/s41666-021-00113-8)
#'
#' To read more: Angelopoulos AN, Bates S (2021). A gentle introduction to conformal prediction and distribution-free uncertainty quantification. [doi](https://doi.org/10.48550/arXiv.2107.07511)
#'
#' **Next:** [Module 40 Designing a simulation study](40_simulation_and_benchmarking.nb.html).
#'
