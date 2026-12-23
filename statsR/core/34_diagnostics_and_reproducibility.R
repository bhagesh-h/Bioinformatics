#' ---
#' title: "Module 34 - Diagnostics, sensitivity analysis, and reproducibility"
#' output: html_notebook
#' ---
#'

#' # Module 34: Diagnostics, sensitivity analysis, and reproducibility
#'
#' **Curriculum link:** Topics 34-35, equations (34.1)-(34.3)
#' ([Topic 34](../../../docs/topics/topic-34-model-diagnostics-and-sensitivity-analysis.md),
#' [Topic 35](../../../docs/topics/topic-35-reproducible-statistical-workflows.md))
#' **Assumes:** `11`, `13`.
#' **Reading order:** step 39 of 74, about 90 minutes.
#'
#' **Next:** [Case study C3 Audit a biomarker classifier](../case_studies/C3_prediction_audit.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** We can now fit many models: linear (Module 11), for counts (Module 13), mixed, Cox, causal, Bayesian. In
#' each of those modules there was a small check at the end. Module 33 let the fitted model make new data and compared them with
#' the real ones.
#'
#' Here the checks are the main topic. A program always returns numbers, also when the model is wrong, one sample is broken, or the labels are mixed
#' up. **How do we find out whether a result deserves belief?** We ask five questions:
#'
#' 1. Does the model fit the data?
#' 2. Does one sample make the result?
#' 3. Would another reasonable analysis say the same?
#' 4. Does the pipeline find nothing when there is nothing?
#' 5. Does the code do what we think it does?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [residuals](../../../docs/terms/residual.md) that work for counts, eq. (34.1) | distribution functions, a Q-Q plot |
#' | influence: leave one sample out, eq. (34.2) | refitting in a loop |
#' | the multiverse of analyses, eq. (34.3) | `base::expand.grid` |
#' | negative control with shuffled labels | `base::sample` |
#' | does a 95% interval cover 95%? | a simulation with its own error |
#' | catching mixed-up samples | `base::stopifnot` |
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
simulate <- course$library("simulate")
testing <- course$library("testing")

course$setup("34_diagnostics_and_reproducibility")
set.seed(34)

#' ## 1. Does the model fit? Residuals for counts
#'
#' In a [linear model](../../../docs/terms/linear-regression.md) we look at the residuals: measured minus fitted. For small counts this picture is useless. The counts
#' are 0, 1, 2, ..., so the points fall on stripes, even when the model is right.
#'
#' The **[randomised quantile residual](../../../docs/terms/randomised-quantile-residual.md)** repairs this (eq. (34.1)). It asks: *how surprising is this count for the
#' model?*
#'
#' $$r_i = \Phi^{-1}(u_i), \qquad u_i \sim \mathrm{Uniform}\big(F(y_i - 1),\; F(y_i)\big)$$
#'
#' where $y_i$ is the count, $F(y)$ is the chance of a count up to $y$ in the fitted model, $u_i$ is a random number between
#' the two, and $\Phi^{-1}$ turns it into a value of the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) distribution. The random number fills the gaps between the
#' stripes. If the model is right, these residuals follow a standard [normal distribution](../../../docs/terms/normal-distribution.md).
#'

#+ quantile_residuals_function
# Saved in the course library as biostat/checks.R
# Randomised quantile residuals, eq. (34.1). chance_up_to(y): fitted chance of a count of y or less.
quantile_residuals <- function(counts, chance_up_to) {
  stats::qnorm(stats::runif(length(counts), chance_up_to(counts - 1), chance_up_to(counts)))
}

#' We simulate two genes in 300 cells. Both depend on a variable $x$ in the same way. The first follows a [Poisson](../../../docs/terms/poisson-distribution.md) distribution, the
#' second has extra variation ([negative binomial](../../../docs/terms/negative-binomial-distribution.md)). We fit a Poisson model to both.
#'

#+ quantile_residuals
checks <- course$library("checks")

x <- stats::runif(300, -1, 1.5)
mean_count <- exp(0.5 + 0.8 * x)
genes <- list("gene 1 (Poisson)" = stats::rpois(300, mean_count), "gene 2 (extra variation)" = simulate$negative_binomial_counts(mean_count, 0.5))
fits <- lapply(genes, function(counts) stats::fitted(stats::glm(counts ~ x, family = stats::poisson())))
residuals <- Map(function(counts, fitted) checks$quantile_residuals(counts, function(y) stats::ppois(y, fitted)), genes, fits)
for (name in names(genes)) cat(sprintf("%s: standard deviation of the quantile residuals %.2f (should be 1)\n", name, stats::sd(residuals[[name]])))

course$show_plot("quantile_residuals", function() {
  graphics::par(mfrow = c(1, 4))
  for (name in names(genes)) {
    graphics::plot(fits[[name]], genes[[name]] - fits[[name]], pch = 19, cex = 0.5, col = "grey50", xlab = "fitted mean", ylab = "count - fitted mean", main = paste0(name, "\nordinary residuals"))
  }
  for (name in names(genes)) {
    graphics::plot(stats::qnorm(((1:300) - 0.5) / 300), sort(residuals[[name]]), pch = 19, cex = 0.5, col = plots$PALETTE[[if (name == names(genes)[1]) "blue" else "red"]],
                   xlab = "expected if the model is right", ylab = "quantile residual", main = paste0(name, "\nquantile residuals"))
    graphics::abline(0, 1, lty = 2)
  }
}, width = 16, height = 4.2)

#' **What you see.** The two pictures on the left show stripes and are hard to judge. On the right the answer is clear. Gene 1 follows the line. Gene 2
#' leaves it at both ends: its counts are more extreme than the Poisson model allows. Its [standard errors](../../../docs/terms/standard-error.md) would be too small.
#'
#' Feng et al. (2020) compared residuals for count models in simulations. The [quantile](../../../docs/terms/quantile.md) residuals did better than the others at finding
#' extra variation, wrong curves and too many zeros.
#'

#' ## 2. Does one sample make the result?
#'
#' We leave out one sample, fit again, and see how much the answer moves. Then we put it back and leave out the next one. For
#' a regression coefficient this change is called **dfbeta** (eq. (34.2)):
#'
#' $$\mathrm{dfbeta}_i = \hat\beta - \hat\beta^{(-i)}$$
#'
#' where $\hat\beta$ is the estimate from all samples and $\hat\beta^{(-i)}$ the estimate without sample $i$. The same trick
#' works for every number that a pipeline returns.
#'

#+ leave_one_out_function
# Saved in the course library as biostat/checks.R
# Change of a result when each sample is left out. estimate(keep): the result from the samples in keep.
leave_one_out <- function(estimate, n) {
  everyone <- seq_len(n)
  sapply(everyone, function(i) estimate(everyone) - estimate(everyone[-i]))
}

#' 20 samples in which a gene has nothing to do with age, and one sample from a very old donor with a very
#' high value.
#'

#+ leave_one_out
checks <- course$library("checks")

age <- c(stats::runif(20, 20, 60), 85)
ordinary <- stats::rnorm(20, 5, 1)
ordinary <- 5 + stats::residuals(stats::lm(ordinary ~ age[1:20]))          # take out the chance trend: the slope is exactly 0
expression <- c(ordinary, 11)

slope <- function(keep) stats::coef(stats::lm(expression[keep] ~ age[keep]))[[2]]

change <- checks$leave_one_out(slope, 21)
for (last in c(21, 20)) {
  fit <- summary(stats::lm(expression[1:last] ~ age[1:last]))$coefficients
  cat(sprintf("%s: slope %.3f per year, p = %.3f\n", if (last == 21) "all 21 samples" else "without sample 21", round(fit[2, 1], 6) + 0, fit[2, 4]))
}

course$show_plot("leave_one_out", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(age, expression, pch = 19, col = c(rep(plots$PALETTE[["blue"]], 20), plots$PALETTE[["red"]]), cex = c(rep(1, 20), 1.6))
  graphics::abline(stats::lm(expression ~ age), col = plots$PALETTE[["red"]])
  graphics::abline(stats::lm(expression[1:20] ~ age[1:20]), col = plots$PALETTE[["blue"]])
  graphics::legend("topleft", bty = "n", pch = c(19, NA, NA), lty = c(NA, 1, 1), col = plots$PALETTE[c("red", "red", "blue")], legend = c("sample 21", "with sample 21", "without"))
  graphics::barplot(change, names.arg = 1:21, border = NA, col = c(rep("grey60", 20), plots$PALETTE[["red"]]), xlab = "sample left out", ylab = "dfbeta of the slope")
}, width = 12, height = 4.4)

#' **What you see.** The "age effect" is one sample. Do not delete it silently. Find out why it is different, and report the result
#' with and without it.
#'

#' ### Example 1: Large studies are not safe
#'
#' **Goal.** 1,000 patients, 500 per group, and a clear result with p near 0.01. How many patients must we remove until
#' p is above 0.05? We remove those who help the result most.
#'

#+ example_1
group <- rep(0:1, each = 500)
noise <- stats::rnorm(1000)
noise <- noise - stats::ave(noise, group)
outcome <- noise + 0.163 * group                                           # the difference is exactly 0.163

p_value <- function(keep) stats::t.test(outcome[keep & group == 1], outcome[keep & group == 0], var.equal = TRUE)$p.value
keep <- rep(TRUE, 1000)
removed <- 0
cat(sprintf("all patients: p = %.3f\n", p_value(keep)))
while (p_value(keep) < 0.05) {
  helpful <- ifelse(group == 1, outcome, -outcome)                         # high in group 1, low in group 0
  keep[which.max(ifelse(keep, helpful, -Inf))] <- FALSE
  removed <- removed + 1
}
cat(sprintf("p is above 0.05 after removing %d patients (%.1f%%)\n", as.integer(removed), removed / 10))

#' **What you see.** A handful of patients, less than 1%, is enough.
#'
#' **Why.** The effect is small compared with the noise, so its whole support comes from a few unusual patients. Nothing is wrong
#' with the data. Broderick et al. (2023) studied this in general. The results of several influential economics papers could be
#' overturned by removing less than 1% of the sample, and the standard error did not warn of it.
#'

#' ## 3. Would another reasonable analysis say the same?
#'
#' Every analysis contains choices: log or not, which [outlier](../../../docs/terms/outlier.md) rule, which [covariates](../../../docs/terms/covariate.md). Botvinik-Nezer et al. (2020) gave the same
#' brain images and the same nine hypotheses to 70 teams. No two teams chose the same workflow, and the answers differed
#' considerably.
#'
#' So do not run one analysis. Run *all* reasonable ones (Steegen et al. 2016). Their number is (eq. (34.3))
#'
#' $$S = \prod_c (\text{options in choice } c)$$
#'
#' where $c$ runs over the choices. Sorted by the size of the effect they form the **specification curve** (Simonsohn et al.
#' 2020).
#'
#' Our example: a drug raises a biomarker in 100 patients. Three values in the control group are 15 times too high, because somebody used the wrong unit. The analyst
#' does not know it. There are $2 \times 3 \times 2 = 12$ analyses. We divide each effect by the residual [standard deviation](../../../docs/terms/standard-deviation.md), so that they
#' can be compared.
#'

#+ specification_curve
n <- 100
drug <- rep(0:1, each = n / 2)
patient_age <- stats::rnorm(n, 55, 10)
biomarker <- exp(1 + 0.5 * drug + 0.02 * (patient_age - 55) + stats::rnorm(n, 0, 0.5))
biomarker[1:3] <- biomarker[1:3] * 15                                      # the wrong unit

curve <- expand.grid(age = c("no", "yes"), limit = c(Inf, 3, 2), scale = c("raw", "log"), stringsAsFactors = FALSE)
curve$outliers <- ifelse(is.infinite(curve$limit), "keep all", paste("drop beyond", curve$limit, "sd"))
for (row in seq_len(nrow(curve))) {
  value <- if (curve$scale[row] == "log") log(biomarker) else biomarker
  keep <- abs(value - mean(value)) / stats::sd(value) <= curve$limit[row]
  fit <- stats::lm(if (curve$age[row] == "yes") value ~ drug + patient_age else value ~ drug, subset = keep)
  curve[row, c("effect", "low", "high")] <- c(stats::coef(fit)[["drug"]], stats::confint(fit)["drug", ]) / summary(fit)$sigma
}
curve <- curve[order(curve$effect), ]
curve$clear <- curve$low > 0
counted <- stats::aggregate(cbind(interval_above_0 = clear, analyses = 1) ~ outliers + scale, curve, sum)
print(counted, row.names = FALSE)

course$show_plot("specification_curve", function() {
  graphics::layout(matrix(1:2), heights = c(2, 1.4))
  graphics::par(mar = c(1, 11, 2, 1))
  colours <- ifelse(curve$clear, plots$PALETTE[["blue"]], "grey50")
  graphics::plot(1:12, curve$effect, pch = 19, col = colours, ylim = range(0, curve$low, curve$high), xaxt = "n", xlab = "", ylab = "effect in standard deviations")
  graphics::segments(1:12, curve$low, 1:12, curve$high, col = colours, lwd = 2)
  graphics::abline(h = 0, lty = 2)
  graphics::par(mar = c(4, 11, 0, 1))
  used <- list("scale: log" = curve$scale == "log", "outliers: keep all" = curve$outliers == "keep all", "outliers: drop beyond 3 sd" = curve$limit == 3, "outliers: drop beyond 2 sd" = curve$limit == 2, "age: yes" = curve$age == "yes")
  graphics::plot(NA, xlim = c(1, 12), ylim = c(5.5, 0.5), yaxt = "n", xlab = "analysis, sorted by effect", ylab = "")
  graphics::axis(2, at = 1:5, labels = names(used), las = 1, tick = FALSE)
  for (row in 1:5) graphics::points(which(used[[row]]), rep(row, sum(used[[row]])), pch = 19)
}, width = 9, height = 6.4)

#' **What you see.** Each column is one complete analysis. The black dots tell its choices. The same patients give "no clear effect" (grey) and "clear effect"
#' (blue). With the raw values and all patients kept, three wrong numbers hide the drug. On the log scale with outliers removed, it is
#' clearly there.
#'
#' A reader who sees one analysis cannot know this. If the answer hangs on one choice, look at that choice. Here a simple plot of the
#' data would show the three values. And decide the outlier rule *before* you see the result.
#'

#' ### Example 2: How many analyses?
#'
#' **Goal.** Two normalisations, three filters, two sets of covariates, two transformations and two tests. How many analyses are
#' possible?
#'

#+ example_2
cat(sprintf("S = 2 x 3 x 2 x 2 x 2 = %d\n", as.integer(prod(2, 3, 2, 2, 2))))

#' **What you see.** 48.
#'
#' **Why.** Choices multiply. Somebody who tries them and reports the best one will nearly always find something.
#'

#' ## 4. Does the pipeline find nothing when there is nothing?
#'
#' In the laboratory you run a sample without template. If it gives a band, something is wrong. Data analysis has the same
#' control. **Shuffle the group labels and run the whole pipeline again.** Now no gene has a reason to
#' differ. Whatever is found is false.
#'
#' We test two pipelines on 2,000 genes with six samples per group. 100 genes are really changed. The counts have extra
#' variation, as biological replicates do. Pipeline A uses a Poisson test, which ignores the extra variation. Pipeline B uses a [t-test](../../../docs/terms/t-test.md) on log counts.
#'

#+ shuffled_labels
n_genes <- 2000
labels <- rep(0:1, each = 6)
gene_mean <- stats::runif(n_genes, 20, 200)
fold_change <- ifelse(seq_len(n_genes) <= 100, 4, 1)
true_means <- outer(gene_mean, rep(1, 12))
true_means[, labels == 1] <- true_means[, labels == 1] * fold_change
counts <- matrix(simulate$negative_binomial_counts(as.vector(true_means), 0.2), n_genes)

pipeline_a <- function(counts, labels) {                                   # Poisson: the variance is the mean
  first <- rowSums(counts[, labels == 0])
  second <- rowSums(counts[, labels == 1])
  2 * stats::pnorm(abs(second - first) / sqrt(first + second), lower.tail = FALSE)
}

pipeline_b <- function(counts, labels) {                                   # t-test on log counts
  logs <- log2(counts + 1)
  apply(logs, 1, function(gene) stats::t.test(gene[labels == 1], gene[labels == 0], var.equal = TRUE)$p.value)
}

number_found <- function(pvalues) sum(testing$bh_adjust(pvalues) < 0.05)

pipelines <- list("A: Poisson test" = pipeline_a, "B: t-test on logs" = pipeline_b)
shuffled <- lapply(1:20, function(i) sample(labels))
course$show_table(do.call(rbind, lapply(pipelines, function(pipeline) {
  data.frame(genes_found_real_labels = number_found(pipeline(counts, labels)),
             genes_found_shuffled_labels_median_of_20 = stats::median(sapply(shuffled, function(new_labels) number_found(pipeline(counts, new_labels)))))
})), digits = 0)

course$show_plot("shuffled_labels", function() {
  graphics::par(mfrow = c(1, 2))
  for (name in names(pipelines)) {
    graphics::hist(pipelines[[name]](counts, shuffled[[1]]), 20, col = "grey60", border = "white", xlab = "p-value", ylab = "genes", main = paste0(name, ", shuffled labels"))
    graphics::abline(h = n_genes / 20, lty = 2)
  }
}, width = 11, height = 4.2)

#' **What you see.** With the real labels pipeline A finds far more genes. That looks like success. But it finds about as many
#' when the labels are shuffled, so nearly all are false. Pipeline B finds most of the 100 changed genes, and nothing after
#' shuffling. Its [p-values](../../../docs/terms/p-value.md) are flat, as they should be without any effect.
#'
#' This is not only a problem of toy pipelines. Li et al. (2022) shuffled labels in large human RNA-seq data sets. With a target of
#' 5% false discoveries, DESeq2 and edgeR sometimes had more than 20%. So run this control on *your* data.
#'
#' You can do the opposite too, a **positive control**: does the pipeline find what must be there, such as genes of the Y
#' chromosome between men and women? In observational studies a negative control can also be an outcome that the
#' exposure cannot change (Lipsitch et al. 2010). If it seems to change, there is [confounding](../../../docs/terms/confounder.md).
#'

#' ## 5. Does the 95% interval keep its promise?
#'
#' In a simulation we know the truth, so we can count how often an interval contains it. This share is the **coverage**. A
#' simulation has its own error. With $B$ repeats and a coverage $c$, its standard error is
#'
#' $$\mathrm{SE} = \sqrt{\frac{c\,(1 - c)}{B}}$$
#'
#' Always report it (Morris et al. 2019). We test three intervals for a mean.
#'

#+ coverage
coverage <- function(draw, true_mean, critical_value, n, repeats = 10000) {
  samples <- matrix(draw(repeats * n), repeats)
  means <- rowMeans(samples)
  standard_error <- sqrt(rowSums((samples - means)^2) / (n - 1) / n)
  mean(abs(means - true_mean) <= critical_value(n) * standard_error)
}

from_z <- function(n) 1.96
from_t <- function(n) stats::qt(0.975, n - 1)

sizes <- c(5, 10, 30, 100)
covered <- data.frame("1.96, normal data" = sapply(sizes, function(n) coverage(stats::rnorm, 0, from_z, n)),
                      "t, normal data" = sapply(sizes, function(n) coverage(stats::rnorm, 0, from_t, n)),
                      "t, skewed data" = sapply(sizes, function(n) coverage(stats::rlnorm, exp(0.5), from_t, n)),
                      row.names = paste("n =", sizes), check.names = FALSE)
course$show_table(covered, digits = 3)

course$show_plot("coverage", function() {
  colours <- plots$PALETTE[c("orange", "blue", "red")]
  graphics::matplot(1:4, covered, type = "o", pch = 19, lty = 1, col = colours, xaxt = "n", xlab = "", ylab = "coverage", ylim = c(0.8, 0.97))
  graphics::axis(1, at = 1:4, labels = rownames(covered))
  for (column in 1:3) {
    error <- 1.96 * sqrt(covered[[column]] * (1 - covered[[column]]) / 10000)
    graphics::arrows(1:4, covered[[column]] - error, 1:4, covered[[column]] + error, angle = 90, code = 3, length = 0.04, col = colours[column])
  }
  graphics::abline(h = 0.95, lty = 2)
  graphics::legend("bottomright", bty = "n", pch = 19, lty = 1, col = colours, legend = names(covered))
}, width = 7.5, height = 4.4)

#' **What you see.** For normal data the t interval stays close to 95% at every size. With 1.96 instead of the t value, small samples get intervals that are
#' too short. With [skewed](../../../docs/terms/skewness.md) data even the t interval misses too often, even at 100.
#'

#' ### Example 3: Is 93% a problem?
#'
#' **Goal.** A simulation with 2,000 repeats gives a coverage of 0.93. Is the interval bad, or is this only the error of the
#' simulation?
#'

#+ example_3
standard_error <- sqrt(0.95 * 0.05 / 2000)
cat(sprintf("standard error %.4f; 0.93 is %.1f standard errors below 0.95\n", standard_error, (0.95 - 0.93) / standard_error))

#' **What you see.** It is 4.1 standard errors away.
#'
#' **Why.** The error of the simulation alone rarely gives more than 2. So the interval really covers too little. With only
#' 100 repeats we could not have said this.
#'

#' ## 6. Does the code do what we think?
#'
#' The worst mistakes give no error message. Here is a common one. The counts are in one file and the sample table in another, in a *different
#' order*. We use the data and pipeline B of section 4.
#'

#+ mixed_up_samples
sample_names <- sprintf("S%02d", 1:12)
count_table <- counts
colnames(count_table) <- sample_names
sample_table <- data.frame(group = labels, row.names = sample_names)[c(1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6, 12), , drop = FALSE]   # sorted in another way
cat("order in the count table: ", colnames(count_table), "\n")
cat("order in the sample table:", rownames(sample_table), "\n")

wrong <- number_found(pipeline_b(count_table, sample_table$group))
matched <- sample_table[colnames(count_table), , drop = FALSE]             # look up each sample by its name
stopifnot(identical(rownames(matched), colnames(count_table)))             # stop here if this is ever not true
right <- number_found(pipeline_b(count_table, matched$group))
cat(sprintf("\ngenes found, tables used as they are: %d\ngenes found, matched by name:           %d\n", wrong, right))

#' **What you see.** Without matching, the code runs without complaint, and the changed genes are gone. You would conclude that the treatment does nothing. The line with
#' `stopifnot` costs one second and stops the program if the names do not agree.
#'
#' Files can also change silently. Excel turns some gene names into dates. Abeysooriya et al. (2021) found such errors
#' in 30.9% of the papers that published gene lists as Excel files.
#'

#' ### Example 4: Testing your own function
#'
#' **Goal.** You wrote a t statistic by hand. How can you trust it? Test things that *must* be true.
#'

#+ example_4
my_t <- function(a, b) {
  pooled <- ((length(a) - 1) * stats::var(a) + (length(b) - 1) * stats::var(b)) / (length(a) + length(b) - 2)
  (mean(a) - mean(b)) / sqrt(pooled * (1 / length(a) + 1 / length(b)))
}
draw_with_seed <- function(seed) {
  set.seed(seed)
  stats::rnorm(5)
}
same <- function(x, y) isTRUE(all.equal(x, y))

a <- stats::rnorm(8, 1, 1)
b <- stats::rnorm(11, 0, 2)
tests <- c("same answer as a trusted program" = same(my_t(a, b), stats::t.test(a, b, var.equal = TRUE)$statistic[["t"]]),
           "adding 100 to everything changes nothing" = same(my_t(a + 100, b + 100), my_t(a, b)),
           "swapping the groups changes the sign" = same(my_t(b, a), -my_t(a, b)),
           "identical groups give 0" = same(my_t(a, a), 0),
           "same seed, same numbers" = identical(draw_with_seed(1), draw_with_seed(1)))
for (name in names(tests)) cat(if (tests[[name]]) "PASS" else "FAIL", " ", name, "\n")

#' **What you see.** All five pass.
#'
#' **Why.** One comparison can be right by luck. Properties that must hold for any data catch many kinds of errors.
#'
#' The last step is that *others* can run your code. Trisovic et al. (2022) ran more than 9,000 published R files in a clean
#' environment. 74% stopped with an error. After automatic cleaning it was still 56%. What helps: a fixed seed, relative paths,
#' a list of package versions, and a container such as the Docker image of this course (Module 00).
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | you fitted a model to counts | Q-Q plot of the quantile residuals |
#' | few samples | leave each one out and compare the results |
#' | you made choices (you always do) | run all reasonable combinations and show the curve |
#' | any gene-wise pipeline | shuffle the labels about 20 times |
#' | a new method or an unusual setting | simulate data with a known answer, report the error of the simulation |
#' | two tables meet | match by name and `stopifnot` |
#' | before you publish | run everything once in a clean container |
#'

#' ## What to take away
#'
#' 1. A program returns numbers for a wrong model too. Look at residuals that work for your type of data.
#' 2. One sample can make a result. In large studies less than 1% of the samples can decide.
#' 3. One analysis is one of many. Show how much the answer depends on the choices.
#' 4. Shuffled labels must give no discoveries. This finds broken pipelines quickly.
#' 5. "95%" is a claim. You can check it by simulation.
#' 6. The most dangerous errors are silent. Match samples by name and test your functions.
#'
#' ## Sources
#'
#' - Abeysooriya M, Soria M, Kasu MS, Ziemann M (2021). Gene name errors: lessons not learned. *PLoS Computational Biology* 17(7):e1008984. [doi](https://doi.org/10.1371/journal.pcbi.1008984)
#' - Botvinik-Nezer R, et al. (2020). Variability in the analysis of a single neuroimaging dataset by many teams. *Nature* 582:84-88. [doi](https://doi.org/10.1038/s41586-020-2314-9)
#' - Broderick T, Giordano R, Meager R (2023). An automatic finite-sample robustness metric: when can dropping a little data make a big difference? arXiv:2011.14999. [doi](https://doi.org/10.48550/arXiv.2011.14999)
#' - Feng C, Li L, Sadeghpour A (2020). A comparison of residual diagnosis tools for diagnosing regression models for count data. *BMC Medical Research Methodology* 20:175. [doi](https://doi.org/10.1186/s12874-020-01055-2)
#' - Li Y, Ge X, Peng F, Li W, Li JJ (2022). Exaggerated false positives by popular differential expression methods when analyzing human population samples. *Genome Biology* 23:79. [doi](https://doi.org/10.1186/s13059-022-02648-4)
#' - Lipsitch M, Tchetgen Tchetgen E, Cohen T (2010). Negative controls: a tool for detecting confounding and bias in observational studies. *Epidemiology* 21(3):383-388. [doi](https://doi.org/10.1097/EDE.0b013e3181d61eeb)
#' - Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38(11):2074-2102. [doi](https://doi.org/10.1002/sim.8086)
#' - Simonsohn U, Simmons JP, Nelson LD (2020). Specification curve analysis. *Nature Human Behaviour* 4:1208-1214. [doi](https://doi.org/10.1038/s41562-020-0912-z)
#' - Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W (2016). Increasing transparency through a multiverse analysis. *Perspectives on Psychological Science* 11(5):702-712. [doi](https://doi.org/10.1177/1745691616658637)
#' - Trisovic A, Lau MK, Pasquier T, Crosas M (2022). A large-scale study on research code quality and execution. *Scientific Data* 9:60. [doi](https://doi.org/10.1038/s41597-022-01143-6)
#'
#' **Next:** [Case study C3 Audit a biomarker classifier](../case_studies/C3_prediction_audit.nb.html).
#'
