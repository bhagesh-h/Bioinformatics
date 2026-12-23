#' ---
#' title: "Module 40 - Designing a [simulation study](../../../docs/terms/monte-carlo-simulation.md)"
#' output: html_notebook
#' ---
#'

#' # Module 40: Designing a simulation study
#'
#' **Curriculum link:** Topic 40, equations (40.1)-(40.4a)
#' ([Topic 40](../../../docs/topics/topic-40-designing-a-simulation-study.md))
#' **Assumes:** `05`, `07`, `09`.
#' **Reading order:** step 47 of 72, about 60 minutes.
#'
#' **Next:** [Module 20 Bulk RNA-seq](../bioinformatics/20_bulk_rnaseq_differential_expression.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In almost every module we did the same trick. We invented data, so we knew the truth. Then we ran a method many times and counted how often it was right. This is how we
#' learned that a test with pseudoreplicates lies (Module 01) and that a classic [meta-analysis](../../../docs/terms/meta-analysis.md) interval is too short (Module 38).
#'
#' In real work you need this trick yourself: to choose between two tools, or to check a tool that nobody has checked for your design. But a simulation is also an experiment. **It can be too small, unfair,
#' or answer the wrong question.** This module shows how to do it well.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | plan the study before the code: ADEMP | a table |
#' | [bias](../../../docs/terms/bias.md), spread and total error, eqs. (40.1)-(40.2) | many datasets as rows of one matrix |
#' | the error of the simulation itself, eqs. (40.3)-(40.4) | running averages |
#' | same data for all methods, eq. (40.4a) | paired comparisons |
#' | cases in which a method fails | a table of scenarios |
#' | why new methods always seem to win | choosing the best of many variants |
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

course$setup("40_simulation_and_benchmarking")
set.seed(40)

#' ## 1. Plan first: ADEMP
#'
#' Morris et al. (2019) read 100 articles from one statistics journal that contained at least one simulation study, and they write that such studies are often poorly designed and reported. They suggest five points to write down *before* any code. Here is the plan for our main example.
#'
#' | Letter | Meaning | Our study |
#' |---|---|---|
#' | **A** | aims | Which [t-test](../../../docs/terms/t-test.md) is safe when the groups differ in size and in spread? |
#' | **D** | data-generating mechanisms | two normal groups; we vary sizes and [standard deviations](../../../docs/terms/standard-deviation.md) |
#' | **E** | [estimand](../../../docs/terms/estimand.md): the true value that we look for | the difference between the two means |
#' | **M** | methods | Student's t-test and Welch's t-test (Module 07) |
#' | **P** | performance measures | how often the test rejects when there is no difference (promised: 5%) |
#'
#' Without the E you cannot say if a result is right. Without the P you will choose the measure that looks best afterwards.
#'

#' ## 2. Three numbers for an estimator
#'
#' Before the tests, a smaller question. To estimate a [variance](../../../docs/terms/variance.md) we divide the sum of squares by $n-1$. Why not by $n$, or by $n+1$? We simulate 50,000 datasets with $n = 10$ values and a true variance of 1.
#'
#' For the estimates $\hat\theta_1, \dots, \hat\theta_{n_{\text{sim}}}$ of the true value $\theta$ we compute (eqs. (40.1)-(40.2))
#'
#' $$\text{Bias} = \bar{\hat\theta} - \theta, \qquad \text{EmpSE} = \text{standard deviation of the } \hat\theta_j, \qquad \text{MSE} = \frac{1}{n_{\text{sim}}}\sum_j(\hat\theta_j-\theta)^2 \approx \text{Bias}^2 + \text{EmpSE}^2$$
#'
#' where $n_{\text{sim}}$ is the number of simulated datasets and $\bar{\hat\theta}$ the average estimate. **Bias**: wrong on average? **EmpSE** (empirical [standard error](../../../docs/terms/standard-error.md)): how much does it vary? **[MSE](../../../docs/terms/mean-squared-error.md)** (mean squared error): both together.
#'

#+ three_estimators
datasets <- matrix(stats::rnorm(50000 * 10), ncol = 10)                    # one dataset per row
squares <- rowSums((datasets - rowMeans(datasets))^2)
estimates <- list("divide by n - 1" = squares / 9, "divide by n" = squares / 10, "divide by n + 1" = squares / 11)
course$show_table(as.data.frame(t(sapply(estimates, function(e) c(bias = mean(e) - 1, EmpSE = stats::sd(e), MSE = mean((e - 1)^2))))), digits = 3)

course$show_plot("three_estimators", function() {
  colours <- plots$PALETTE[c("blue", "orange", "red")]
  graphics::plot(NA, xlim = c(0, 3.5), ylim = c(0, 1.15), xlab = "estimated variance (dashed: average)", ylab = "density")
  for (i in 1:3) {
    graphics::lines(stats::density(estimates[[i]]), lwd = 2, col = colours[i])
    graphics::abline(v = mean(estimates[[i]]), lty = 2, col = colours[i])
  }
  graphics::abline(v = 1)
  graphics::legend("topright", bty = "n", lwd = c(2, 2, 2, 1), col = c(colours, "black"), legend = c(names(estimates), "truth"))
}, width = 7.5, height = 4.2)

#' **What you see.** Dividing by $n-1$ is right on average. Dividing by $n+1$ is too small on average, but it varies less, and its total error is the smallest.
#'
#' **So which is best?** It depends on the measure. This is why the P in ADEMP must be fixed before you look. For one variance in a report we want no bias. For thousands of genes, methods that accept a little bias to vary less are often better
#' ([shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md), Module 33).
#'

#' ## 3. A simulation has its own error
#'
#' Now the t-tests. The small group has 10 patients and a standard deviation of 2. The large group has 30 patients and a standard deviation of 1. There is no difference between the means, so every
#' rejection is a false alarm.
#'
#' The share of rejections $\hat p$ comes from a limited number of datasets, so it has a standard error. This is the **Monte Carlo standard error** (eq. (40.3)):
#'
#' $$\text{MCSE}(\hat p) = \sqrt{\frac{\hat p(1-\hat p)}{n_{\text{sim}}}}$$
#'

#+ running_rate
row_variances <- function(x) rowSums((x - rowMeans(x))^2) / (ncol(x) - 1)

# Student and Welch p-values for n_sim datasets with two groups.
p_values <- function(n_1, n_2, sd_1, sd_2, n_sim, difference = 0) {
  group_1 <- matrix(stats::rnorm(n_sim * n_1, difference, sd_1), n_sim)
  group_2 <- matrix(stats::rnorm(n_sim * n_2, 0, sd_2), n_sim)
  gap <- rowMeans(group_1) - rowMeans(group_2)
  v_1 <- row_variances(group_1)
  v_2 <- row_variances(group_2)
  pooled <- ((n_1 - 1) * v_1 + (n_2 - 1) * v_2) / (n_1 + n_2 - 2)
  e_1 <- v_1 / n_1
  e_2 <- v_2 / n_2
  df_welch <- (e_1 + e_2)^2 / (e_1^2 / (n_1 - 1) + e_2^2 / (n_2 - 1))
  data.frame(Student = 2 * stats::pt(-abs(gap / sqrt(pooled * (1 / n_1 + 1 / n_2))), n_1 + n_2 - 2),
             Welch = 2 * stats::pt(-abs(gap / sqrt(e_1 + e_2)), df_welch))
}

mcse <- function(p, n_sim) sqrt(p * (1 - p) / n_sim)

results <- p_values(10, 30, 2, 1, n_sim = 5000)
for (name in names(results)) {
  rate <- mean(results[[name]] < 0.05)
  cat(sprintf("%s: %.1f%% false alarms, MCSE %.2f%%\n", name, 100 * rate, 100 * mcse(rate, 5000)))
}

course$show_plot("running_rate", function() {
  runs <- 20:5000
  graphics::plot(NA, log = "x", xlim = c(20, 5000), ylim = c(0, 0.3), xlab = "simulated datasets so far", ylab = "false alarms so far")
  graphics::polygon(c(runs, rev(runs)), c(pmax(0, 0.05 - 2 * mcse(0.05, runs)), rev(0.05 + 2 * mcse(0.05, runs))), border = NA, col = "grey85")
  graphics::lines(runs, (cumsum(results$Student < 0.05) / 1:5000)[runs], col = plots$PALETTE[["red"]], lwd = 2)
  graphics::lines(runs, (cumsum(results$Welch < 0.05) / 1:5000)[runs], col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::legend("topright", bty = "n", lwd = c(8, 2, 2), col = c("grey85", plots$PALETTE[c("red", "blue")]), legend = c("5%, plus or minus 2 MCSE", "Student", "Welch"))
}, width = 7.5, height = 4.4)

#' **What you see.** Student's test gives about three times as many false alarms as promised. Welch's test is close to 5%. On the left side of the figure the lines jump around: with fewer than 100 datasets you can read almost
#' anything from them.
#'

#' ### Example 1: Is "4%" different from "5%"?
#'
#' **Goal.** A paper says: "Our method had 4% false alarms in 100 simulated datasets, so it is stricter than promised." Check this.
#'

#+ example_1
error <- mcse(0.04, 100)
cat(sprintf("MCSE %.3f, 95%% interval %.3f to %.3f\n", error, 0.04 - 1.96 * error, 0.04 + 1.96 * error))

#' **What you see.** From almost 0 to 8%.
#'
#' **Why.** 4% of 100 are four datasets. One more or less is only luck. The paper has shown nothing.
#'

#' ### Example 2: How many datasets do I need?
#'
#' **Goal.** We want to know a rate near 5% with an MCSE of half a percent. Solve eq. (40.3) for the number of datasets (eq. (40.4)): $n_{\text{sim}} = \hat p(1-\hat p)/\text{MCSE}^2$.
#'

#+ example_2
for (target in c(0.01, 0.005, 0.0025)) cat(sprintf("MCSE %.2f%%: %.0f datasets\n", 100 * target, 0.05 * 0.95 / target^2))

#' **What you see.** 475, 1900 and 7600.
#'
#' **Why.** Half the error costs four times the work, as with patients.
#'

#' ## 4. Give all methods the same data
#'
#' We want the *difference* between two methods. If each method gets its own datasets, one may have easier ones. If both get the same datasets, this luck is the same for both and cancels (eq. (40.4a)):
#'
#' $$\mathrm{Var}(\hat p_A - \hat p_B) = \mathrm{Var}(\hat p_A) + \mathrm{Var}(\hat p_B) - 2\,\mathrm{Cov}(\hat p_A, \hat p_B)$$
#'
#' where $\hat p_A$ and $\hat p_B$ are the results of the two methods and Cov is their [covariance](../../../docs/terms/covariance.md) (Module 10). We compare the [power](../../../docs/terms/power.md) of the two tests: two groups of 20 patients, equal spread, a true difference of 0.8. We repeat the whole simulation study 500 times, with
#' 200 datasets each.
#'

#+ same_data
power_difference <- function(shared) {
  first <- p_values(20, 20, 1, 1, 200, difference = 0.8)
  second <- if (shared) first else p_values(20, 20, 1, 1, 200, difference = 0.8)
  mean(first$Student < 0.05) - mean(second$Welch < 0.05)
}

own <- replicate(500, power_difference(FALSE))
same <- replicate(500, power_difference(TRUE))
cat(sprintf("own datasets:  average difference %+.3f, standard deviation %.3f\n", mean(own), stats::sd(own)))
cat(sprintf("same datasets: average difference %+.3f, standard deviation %.3f\n", mean(same), stats::sd(same)))

course$show_plot("same_data", function() {
  graphics::par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
  bins <- seq(-0.2025, 0.2025, by = 0.005)
  graphics::hist(own, bins, col = plots$PALETTE[["orange"]], border = NA, xlim = c(-0.16, 0.16), xlab = "", ylab = "studies", main = "each method has its own datasets")
  graphics::abline(v = 0, lty = 2)
  graphics::hist(same, bins, col = plots$PALETTE[["blue"]], border = NA, xlim = c(-0.16, 0.16), xlab = "power of Student minus power of Welch", ylab = "studies", main = "both methods have the same datasets")
  graphics::abline(v = 0, lty = 2)
}, width = 7.5, height = 5.4)

#' **What you see.** The two tests have almost the same power here. With separate datasets, a single study can still report a difference of 5 or even 10 points, in either direction. With the same datasets this cannot happen.
#'
#' Sharing the data costs nothing, and it makes the comparison many times more precise.
#'

#' ## 5. Include a case that hurts
#'
#' If all methods pass every test, the test was too easy. We compare the two t-tests in four situations.
#'

#+ scenarios
scenarios <- list("equal sizes, equal spread" = c(20, 20, 1, 1), "equal sizes, unequal spread" = c(20, 20, 2, 1),
                  "small group varies more" = c(10, 30, 2, 1), "small group varies less" = c(10, 30, 1, 2))
rates <- t(sapply(scenarios, function(s) colMeans(p_values(s[1], s[2], s[3], s[4], n_sim = 5000) < 0.05)))
course$show_table(as.data.frame(rates), digits = 3)

course$show_plot("scenarios", function() {
  graphics::par(mar = c(4, 14, 1, 1))
  graphics::plot(NA, xlim = c(0, 0.25), ylim = c(4.4, 0.6), yaxt = "n", xlab = "false alarms, with 95% Monte Carlo interval", ylab = "")
  graphics::axis(2, at = 1:4, labels = rownames(rates), las = 1)
  graphics::abline(v = 0.05, lty = 2)
  for (i in 1:2) {
    colour <- plots$PALETTE[[c("red", "blue")[i]]]
    y <- 1:4 + 0.2 * i - 0.3
    half <- 1.96 * mcse(rates[, i], 5000)
    graphics::segments(rates[, i] - half, y, rates[, i] + half, y, col = colour, lwd = 2)
    graphics::points(rates[, i], y, pch = 19, col = colour)
  }
  graphics::legend("topright", bty = "n", pch = c(19, 19, NA), lty = c(1, 1, 2), col = c(plots$PALETTE[c("red", "blue")], "black"), legend = c("Student", "Welch", "promised: 5%"))
}, width = 8, height = 4)

#' **What you see.** With equal group sizes the two tests look the same. A study with only these two cases would say: "It does not matter which test you use." The other two cases show the truth. Student's test has too many
#' false alarms when the small group varies more, and far too few when it varies less. Too few is not a gift: such a test also misses real effects.
#'
#' Always include a case with no effect, a case that is like your real data, and a case in which you expect trouble.
#'

#' ## 6. Why does the new method always win?
#'
#' Most papers that present a new method say that it performs better than the existing ones (Buchka et al. 2021). Is progress that fast? Let us build a world without any progress. An old method and ten variants of a new method are all equally good: 70% accuracy. On each dataset the accuracy
#' varies by chance, with a standard deviation of 5 points.
#'
#' The authors test the ten variants on five datasets and publish the best one. Then somebody else compares this variant with the old method on five new datasets.
#'

#+ new_method_wins
average_accuracy <- function() mean(stats::rnorm(5, 70, 5))                # one method on five datasets
own_test <- replicate(3000, max(replicate(10, average_accuracy())) - average_accuracy())     # the paper: best variant minus old method
new_test <- replicate(3000, average_accuracy() - average_accuracy())                         # the same variant on new datasets
cat(sprintf("in the paper: average gain %+.1f points, the new method wins in %.0f%% of the cases\n", mean(own_test), 100 * mean(own_test > 0)))
cat(sprintf("on new datasets: average gain %+.1f points, the new method wins in %.0f%% of the cases\n", mean(new_test), 100 * mean(new_test > 0)))

course$show_plot("new_method_wins", function() {
  colours <- grDevices::adjustcolor(plots$PALETTE[c("red", "blue")], 0.6)
  bins <- seq(-20, 20, by = 0.4)
  graphics::hist(own_test, bins, col = colours[1], border = NA, xlim = c(-12, 14), xlab = "accuracy: new method minus old method (points)", ylab = "papers", main = "")
  graphics::hist(new_test, bins, col = colours[2], border = NA, add = TRUE)
  graphics::abline(v = 0, lty = 2)
  graphics::legend("topright", bty = "n", fill = colours, border = NA, legend = c("in the paper", "on new datasets"))
}, width = 7.5, height = 4.2)

#' **What you see.** In the papers the new method wins about 9 times out of 10. On new datasets it wins half of the time, as it should, because it is not better.
#'
#' Nobody cheated here. Choosing the best variant after seeing the results is enough. It is the same mistake as choosing genes before [cross-validation](../../../docs/terms/cross-validation.md) (Module 31). Buchka et al. call this *optimistic bias* and give more sources: the choice of datasets, the choice of competitors, and more care for the own
#' method. They show it with [normalization](../../../docs/terms/normalisation.md) methods for DNA methylation arrays.
#'
#' The cure is a **neutral comparison**. Boulesteix et al. (2013) give three conditions: the article is about the comparison and not about a new method; the authors are reasonably neutral; methods, datasets and measures are chosen in a rational way. Weber et al. (2019) give a
#' full guide for benchmarks in computational biology.
#'

#' ### Example 3: Read a benchmark figure
#'
#' **Goal.** A tool paper reports an accuracy of 74% for the new tool and 72% for the old one, both on the same 5 datasets. The differences per dataset are 5, -3, 4, 1 and 3 points. Is the new tool better?
#'

#+ example_3
differences <- c(5, -3, 4, 1, 3)
interval <- stats::t.test(differences)$conf.int
cat(sprintf("mean difference %.0f points, 95%% interval %.1f to %.1f\n", mean(differences), interval[1], interval[2]))

#' **What you see.** From -1.9 to 5.9 points.
#'
#' **Why.** The number of *datasets* counts here, and it is five. That each dataset has thousands of cells does not help (Module 01). And we do not know how many variants were tried.
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | before the code | write down ADEMP |
#' | reporting any simulated rate | add the MCSE |
#' | choosing the number of datasets | about 2,000 for a 5% rate; use eq. (40.4) |
#' | comparing methods | same datasets for all |
#' | choosing scenarios | no effect, realistic, and one that hurts |
#' | two methods with different numbers of false alarms | do not compare their power before this is equal |
#' | you made one of the methods | say so; fix the variant before the final comparison; use new datasets |
#' | sharing the study | publish the code and the random seed |
#'

#' ## What to take away
#'
#' 1. A simulation is an experiment. Plan it with ADEMP.
#' 2. Bias, spread and MSE can choose different winners. Decide first what matters.
#' 3. Every simulated number has an error. 100 datasets are too few for a 5% rate.
#' 4. The same data for all methods makes the comparison fair and precise.
#' 5. A test that everybody passes tells nothing.
#' 6. The best of many variants looks good even if none is better.
#'
#' ## Sources
#'
#' - Boulesteix AL, Lauer S, Eugster MJ (2013). A plea for neutral comparison studies in computational sciences. *PLoS One* 8(4):e61562. [doi](https://doi.org/10.1371/journal.pone.0061562)
#' - Buchka S, Hapfelmeier A, Gardner PP, Wilson R, Boulesteix AL (2021). On the optimistic performance evaluation of newly introduced bioinformatic methods. *Genome Biology* 22:152. [doi](https://doi.org/10.1186/s13059-021-02365-4)
#' - Morris TP, White IR, Crowther MJ (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine* 38(11):2074-2102. [doi](https://doi.org/10.1002/sim.8086)
#' - Weber LM, et al. (2019). Essential guidelines for computational method benchmarking. *Genome Biology* 20:125. [doi](https://doi.org/10.1186/s13059-019-1738-8)
#'
#' **Next:** [Module 20 Bulk RNA-seq](../bioinformatics/20_bulk_rnaseq_differential_expression.nb.html).
#'
