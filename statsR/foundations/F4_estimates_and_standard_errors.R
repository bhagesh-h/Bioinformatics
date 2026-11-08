#' ---
#' title: "Foundations 4 - Estimates, standard errors, and the central limit theorem"
#' output: html_notebook
#' ---
#'

#' # Foundations 4: Estimates, standard errors, and the central limit theorem
#'
#' **Curriculum link:** `stats.md` -> Part 0, §0.6, equations (0.27)-(0.33)
#' ([0.6 Estimates, standard errors](../../../stats.md#06-estimates-standard-errors-and-why-averaging-works))
#' **Assumes:** `F1`-`F3`.
#'
#' **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.nb.html).
#'
#' ## Where we are
#'
#' F1 showed that a sample [mean](../../../glossary.md#mean) changes from experiment to experiment. F2
#' gave the rule behind it, $\sigma/\sqrt{n}$. F3 named the shapes data come
#' in. Now we can ask the question every result in a paper should answer:
#' **how much should you trust this number?** If you ran the whole experiment
#' again, how different would the answer be? That spread is the
#' **[standard error](../../../glossary.md#standard-error)**. The surprise of
#' this notebook is that you can estimate it from the one
#' [sample](../../../glossary.md#sample) you have.
#'
#' On the code side, the last three notebooks quietly built a small library
#' of our own functions and objects. This notebook opens it up: how R loads
#' code from a file, what a **package** is, and how to add to the library.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [estimator](../../../glossary.md#estimator) vs [estimate](../../../glossary.md#estimate) | `source()`, packages, `::`, and environments |
#' | the [sampling distribution](../../../glossary.md#sampling-distribution) and the SE | looking inside the library: `ls()`, `args()` |
#' | SD vs SE vs 95% CI, and what an error bar shows | adding a child constructor to the library |
#' | the [central limit theorem](../../../glossary.md#central-limit-theorem) | many experiments at once with a matrix |
#' | [bootstrap](../../../glossary.md#bootstrap) SEs for [statistics](../../../glossary.md#statistic) with no formula | passing a function as an argument |

#' ## 0. Setup
#'
#' The usual lines. This time the chunk loads four parts of the course
#' library; Section 1 explains what `course$library` does.

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
distributions <- course$library("distributions")   # course library (Section 1)
plots <- course$library("plots")
simulate <- course$library("simulate")

course$setup("F4_estimates_and_standard_errors")
set.seed(3)

#' ## 1. The course library: files, packages and environments
#'
#' Before the statistics, a look at the tools we have been building.
#'
#' **Running a file.** `source("file.R")` runs every line of an R file, as if
#' you had typed it. The first chunk of every notebook uses it to run
#' `statsR/course.R`, which makes the `course` helpers. The folder search
#' before it (walking up from the current folder until it finds `stats.md`)
#' is only there so the notebook works wherever you open it.
#'
#' **Packages.** A package is a bundle of R functions that someone wrote,
#' tested and installed on your computer. `stats`, `graphics` and `utils` come
#' with R; others, such as `survival` or `ggplot2`, are installed into the
#' course's Docker image. `package::function` reaches one function in an
#' installed package without loading the rest, and it shows the reader where
#' the function lives. (`library(package)` would make all its functions
#' callable without the prefix; this course avoids it, so you can always tell
#' where a name comes from.)
#'
#' **Environments.** Our own library is not an installed package; it is a
#' folder of R files, `statsR/biostat/`. `course$library("plots")` reads
#' `statsR/biostat/plots.R` into a fresh **environment**, a named box of R
#' objects, and returns that box. We store it as `plots`, and then
#' `plots$hist_with_lines` takes one function out of the box, just as
#' `stats::sd` takes one function out of the stats package. Two boxes can hold
#' functions with the same name without any clash.
#'
#' Let us look inside.

#+ library_tour
print(list.files(file.path(course_root, "statsR", "biostat")))
cat("\nwhat the plots box holds:\n")
print(ls(plots))
cat("\nthe arguments of plots$hist_with_lines:\n")
print(args(plots$hist_with_lines))

#' **What you see.** One file per topic; `ls()` lists what an environment
#' holds and `args()` shows a function's arguments with their defaults.
#'
#' **Where the library files come from.** Each function is written and
#' explained in the notebook where it first matters. A chunk whose first line
#' says `# Saved in the course library as biostat/<file>.R` holds only
#' definitions, and the course tool `tools/build_library.py` copies every
#' such chunk into that file. You never edit the library by hand: change the
#' notebook and rebuild. The top of each library file names the notebook and
#' section each function came from.
#'
#' One rule keeps the library honest. A library environment can see base R
#' and its own contents, and every other function is written with its package
#' name (`stats::sd`). That is why library code never says plain `sd()`: the
#' course tool `tools/check_library.R` checks it.
#'
#' **Adding to the library.** The central limit theorem in Section 6 needs
#' two shapes that F3 did not cover: the flat
#' [uniform](../../../glossary.md#uniform-distribution) and the skewed
#' exponential (waiting times, such as time to the next cell division). They
#' become two new child constructors built on the library's
#' `new_distribution`. The exponential with rate $\lambda$ has mean
#' $1/\lambda$, [variance](../../../glossary.md#variance) $1/\lambda^2$ and density $\lambda e^{-\lambda y}$; the
#' uniform on $[a, b]$ has mean $(a + b)/2$ and variance $(b - a)^2/12$.
#'
#' Inside the library file, `new_distribution` is defined a few lines above
#' the new constructors. In this notebook it lives in the `distributions`
#' box, so one line gives it its short name here, and the definitions below
#' read exactly as they will in the library file.

#+ parent_name
new_distribution <- distributions$new_distribution

#+ new_children
# Saved in the course library as biostat/distributions.R
# Every value between low and high equally likely (eq. (0.23)).
uniform_model <- function(low, high) {
  new_distribution(
    name = sprintf("Uniform(low = %g, high = %g)", low, high),
    mean = (low + high) / 2, variance = (high - low)^2 / 12, discrete = FALSE,
    draw = function(n) stats::runif(n, low, high),
    formula = function(values) stats::dunif(values, low, high))
}

# Waiting times between independent events at `rate` per unit time.
exponential_model <- function(rate) {
  new_distribution(
    name = sprintf("Exponential(rate = %g)", rate),
    mean = 1 / rate, variance = 1 / rate^2, discrete = FALSE,
    draw = function(n) stats::rexp(n, rate),
    formula = function(values) stats::dexp(values, rate))
}

#+ waiting
waiting <- exponential_model(rate = 0.5)
cat(waiting$name, " mean", waiting$mean, " SD", waiting$sd, "\n")
course$show_table(distributions$compare_with_simulation(waiting))

#' **What you see.** The new object works at once with the shared function
#' written in F3, `compare_with_simulation`, because it carries the same
#' "[distribution](../../../glossary.md#distribution)" label and the same parts as every other distribution.
#'
#' ## 2. Estimator vs estimate
#'
#' Now the statistics. In every notebook so far we computed a sample mean and
#' compared it with the truth. Two words keep that comparison precise. An
#' **estimator** is a recipe ("take the average of the sample"). An
#' **estimate** is the number the recipe produced this time. Properties such
#' as "unbiased" or "has standard error $\sigma/\sqrt n$" belong to the
#' **recipe**: they describe how it behaves across all the experiments you
#' might have run.
#'
#' Our running example: a measurement with true mean $\mu = 20$ and SD
#' $\sigma = 4$, and an experiment that measures 12 mice. With the library,
#' the [population](../../../glossary.md#population) is one object.

#+ one_estimate
population <- distributions$normal_model(20, 4)
N <- 12

one_sample <- population$draw(N)
cat("estimator: take the average of the sample\n")
cat(sprintf("estimate : %.3f   (this sample)\n", mean(one_sample)))
cat(sprintf("truth mu : %.3f   (unknown in real life)\n", population$mean))

course$show_plot("one_estimate", function() {
  graphics::plot(one_sample, rep(0, N), pch = 19, yaxt = "n", ylab = "", xlab = "value",
                 col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6),
                 main = "The estimator is the rule; the estimate is its result")
  graphics::abline(v = mean(one_sample), col = plots$PALETTE[["red"]], lwd = 2)
  graphics::abline(v = population$mean, lty = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = c(2, 1), lty = c(1, 2),
                   col = c(plots$PALETTE[["red"]], "black"),
                   legend = c(sprintf("estimate (sample mean) %.2f", mean(one_sample)),
                              sprintf("truth mu %.2f", population$mean)))
}, width = 7, height = 2.4)

#' **What you see.** The red line (this sample's estimate) sits near, but not
#' on, the dashed truth. A different sample would put it somewhere else.
#' Where can it land?
#'
#' ## 3. The sampling distribution; its spread is the standard error
#'
#' Repeat the experiment many times and the estimates form a distribution,
#' the **sampling distribution**. Its SD is the standard error. For a mean of
#' $n$ independent values it follows from the variance rules of F2 (eqs.
#' (0.27)-(0.28)):
#'
#' $$\operatorname{Var}(\bar Y) = \frac{1}{n^2}\big(\sigma^2 + \dots + \sigma^2\big) = \frac{\sigma^2}{n}, \qquad \mathrm{SE}(\bar y) = \frac{\sigma}{\sqrt{n}}$$
#'
#' where $\bar Y$ is the sample mean as a random quantity, $\sigma$ the SD of
#' one observation and $n$ the sample size.
#'
#' To repeat an experiment 50,000 times quickly, we draw all the values at
#' once into a **matrix**: one row per experiment, one column per mouse. The
#' library function below does that for any distribution object; `rowMeans`
#' then gives one mean per row.

#+ many_samples
# Saved in the course library as biostat/simulate.R
# Draw n values from `distribution`, n_experiments times. Returns a matrix
# with one row per experiment and n columns, so rowMeans(result) gives one
# estimate per experiment.
many_samples <- function(distribution, n, n_experiments) {
  matrix(distribution$draw(n * n_experiments), nrow = n_experiments, ncol = n)
}

#+ fig_sampling_distribution
experiments <- many_samples(population, N, 50000)
estimates <- rowMeans(experiments)
true_se <- population$sd / sqrt(N)

course$show_table(data.frame(
  quantity = c("centre of the 50,000 estimates", "SD of the estimates",
               "sigma / sqrt(n)  (0.28)",
               "fraction within 1 SE of mu", "fraction within 2 SE of mu"),
  value = c(mean(estimates), stats::sd(estimates), true_se,
            mean(abs(estimates - 20) < true_se), mean(abs(estimates - 20) < 2 * true_se))),
  digits = 4)

course$show_plot("sampling_distribution", function() {
  plots$hist_with_lines(estimates, breaks = 80,
                        lines = c("truth mu" = 20, "mu - 1 SE" = 20 - true_se,
                                  "mu + 1 SE" = 20 + true_se),
                        main = "The sampling distribution of the mean",
                        xlab = "sample mean of one experiment (n = 12)", ylab = "experiments")
})

#' **What you see.** The estimates centre on 20 (no
#' [bias](../../../glossary.md#bias)) and their SD equals
#' $4/\sqrt{12} = 1.155$. About 68% land within 1 SE and 95% within 2 SE of
#' the truth. **The spread of this [histogram](../../../glossary.md#histogram) is the standard error.**
#' Everything else in this notebook is about estimating it without repeating
#' the experiment.
#'

#+ watch_sampling
# Watch the sampling distribution build up, one experiment at a time.
course$show_animation("sampling_distribution")

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.27", "0.28")

#' ## 4. SD, SE and confidence interval: three different error bars
#'
#' The SE and the SD are easy to confuse, and papers confuse them all the
#' time. The **SD** describes how much individual observations vary. The
#' **SE** describes how precisely you know the mean. Their estimates from one
#' sample are (eqs. (0.12)-(0.13) and (0.29)):
#'
#' $$s = \sqrt{\frac{1}{n - 1}\sum_{i=1}^{n}(y_i - \bar y)^2}, \qquad \widehat{\mathrm{SE}}(\bar y) = \frac{s}{\sqrt n}$$
#'
#' where $y_i$ are the $n$ observations and $\bar y$ their mean (Problem 1
#' explains the $n - 1$). A 95% [confidence interval](../../../glossary.md#confidence-interval) (F5) reaches about
#' $t_{0.975,\,n-1} \times \widehat{\mathrm{SE}}$ either side of the mean,
#' where $t_{0.975,\,n-1}$ is the t cut-off of F3 (2.26 for $n = 10$).
#'
#' Two functions for the library. `describe_sample` computes all three
#' numbers for one group. `mean_with_error_bars` draws groups as raw points
#' plus a mean and an error bar, whichever kind you ask for. Showing the raw
#' points next to the bar is the modern advice (Weissgerber et al. 2015): a
#' bar alone hides how much data there is and what shape it has.

#+ describe_sample
# Saved in the course library as biostat/estimation.R
# n, mean, SD, SE and the half-width of a t confidence interval, as a list.
describe_sample <- function(values, level = 0.95) {
  n <- length(values)
  sd <- stats::sd(values)
  se <- sd / sqrt(n)
  t_cutoff <- stats::qt(1 - (1 - level) / 2, n - 1)
  list(n = n, mean = mean(values), sd = sd, se = se, ci_half_width = t_cutoff * se)
}

#+ mean_with_error_bars
# Saved in the course library as biostat/plots.R
# Raw points for each group, plus its mean and an error bar.
#   groups  a named list: list(control = values, treated = values)
#   error   "sd", "se" or "ci" (95% t interval): what the bar shows
mean_with_error_bars <- function(groups, error = "se", cols = NULL, main = NULL,
                                 ylim = NULL, ylab = "measurement") {
  if (is.null(cols)) cols <- c("#2166ac", "#b2182b", "#1b7837", "#e08214", "#762a83")
  key <- c(sd = "sd", se = "se", ci = "ci_half_width")[[error]]
  if (is.null(main)) main <- c(sd = "mean +/- SD", se = "mean +/- SE", ci = "mean +/- 95% CI")[[error]]
  if (is.null(ylim)) ylim <- range(unlist(groups))
  graphics::plot(NA, xlim = c(0.5, length(groups) + 0.6), ylim = ylim, xaxt = "n",
                 xlab = "", ylab = ylab, main = main)
  graphics::axis(1, at = seq_along(groups), labels = names(groups))
  for (i in seq_along(groups)) {
    values <- groups[[i]]
    summary <- estimation$describe_sample(values)
    colour <- cols[(i - 1) %% length(cols) + 1]
    jitter <- seq(-0.12, 0.12, length.out = length(values))
    graphics::points(i + jitter, values, pch = 19, col = grDevices::adjustcolor(colour, 0.35))
    graphics::arrows(i + 0.3, summary$mean - summary[[key]], i + 0.3, summary$mean + summary[[key]],
                     angle = 90, code = 3, length = 0.06, col = colour, lwd = 2)
    graphics::points(i + 0.3, summary$mean, pch = 15, cex = 1.4, col = colour)
    graphics::text(i + 0.38, summary$mean, sprintf("+/- %.1f", summary[[key]]), pos = 4, cex = 0.75)
  }
  invisible(NULL)
}

#' `mean_with_error_bars` belongs in `plots`, but it calls `describe_sample`,
#' which lives in `estimation`. A library file can use another one: the
#' library tool writes `# needs: estimation` at the top of `plots.R`, and
#' `course$library` puts the estimation box inside the plots box. In this
#' notebook we load it ourselves before the first call.
#'
#' One small experiment, 10 control and 10 treated mice, drawn three ways:

#+ fig_error_bars
estimation <- course$library("estimation")

groups <- list(control = distributions$normal_model(22, 5)$draw(10),
               treated = distributions$normal_model(25, 3)$draw(10))
summary_table <- do.call(rbind, lapply(groups, function(values) {
  as.data.frame(estimation$describe_sample(values))
}))
course$show_table(summary_table)

course$show_plot("error_bars", function() {
  graphics::par(mfrow = c(1, 3), oma = c(0, 0, 2, 0))
  ylim <- range(unlist(groups)) + c(-2, 2)
  for (kind in c("sd", "se", "ci")) mean_with_error_bars(groups, error = kind, ylim = ylim)
  graphics::mtext("The same data, three different error bars", outer = TRUE, font = 2)
}, width = 13, height = 4)

#' `lapply(groups, f)` applies `f` to each group and returns a list of
#' results; `do.call(rbind, list)` stacks them into one table, one row per
#' group.
#'
#' **What you see.** The same two groups look different depending on the
#' bar. SD bars show how much individual mice vary; they are long because mice
#' differ a lot. SE bars are $\sqrt{10} \approx 3.2$ times shorter, because
#' they describe the precision of the *mean*, which is why they make
#' differences look more convincing. The 95% CI bars are about 2.26 SE on each
#' side and answer "how precisely do we know each mean?". A caption must say
#' which bar is shown, or the figure cannot be read.
#'
#' The SD and the SE also behave differently as the sample grows. The loop
#' below runs 4,000 experiments at each $n$ and records the average SD of the
#' data and the spread of the means. `apply(matrix, 1, f)` applies `f` to
#' each row (the `1` means rows).

#+ fig_sd_vs_se
sizes <- c(5, 20, 100, 500)
sd_versus_se <- data.frame()
for (n in sizes) {
  matrix_n <- many_samples(population, n, 4000)
  sd_versus_se <- rbind(sd_versus_se, data.frame(
    n = n,
    average_sd_of_data = mean(apply(matrix_n, 1, stats::sd)),
    se_of_mean = stats::sd(rowMeans(matrix_n)),
    sigma_over_sqrt_n = population$sd / sqrt(n)))
}
course$show_table(sd_versus_se)

course$show_plot("sd_vs_se", function() {
  graphics::plot(sd_versus_se$n, sd_versus_se$average_sd_of_data, type = "b", log = "x",
                 pch = 19, col = plots$PALETTE[["orange"]], ylim = c(0, 4.5),
                 xlab = "n", ylab = "value", main = "SD stays at sigma = 4; SE shrinks as 1/sqrt(n)")
  graphics::lines(sd_versus_se$n, sd_versus_se$se_of_mean, type = "b", pch = 19,
                  col = plots$PALETTE[["blue"]])
  graphics::legend("right", bty = "n", lwd = 1, pch = 19,
                   col = c(plots$PALETTE[["orange"]], plots$PALETTE[["blue"]]),
                   legend = c("SD of the data", "SE of the mean"))
}, width = 6.5, height = 3.8)

#' **What you see.** The SD does not move: it estimates $\sigma = 4$, a fact
#' about mice that no amount of data changes. The SE shrinks with $\sqrt n$
#' because it describes your knowledge of the mean. Use the SD to
#' **describe** data and the SE (or a CI) to say how **precisely** you know
#' something.
#'

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.12", "0.13", "0.29")

#' ## 5. Estimating the SE from one sample
#'
#' Section 3 found the SE by running 50,000 experiments, which no lab can do.
#' The formula $s/\sqrt{n}$ needs only one. Does it work? Six separate
#' experiments, each with its own estimate:

#+ fig_se_estimates
se_table <- data.frame()
for (experiment in 1:6) {
  summary <- estimation$describe_sample(population$draw(N))
  se_table <- rbind(se_table, data.frame(experiment = experiment, mean = summary$mean,
                                         s = summary$sd, estimated_se = summary$se,
                                         true_se = true_se))
}
course$show_table(se_table)

course$show_plot("se_estimates", function() {
  graphics::plot(se_table$experiment, se_table$estimated_se, pch = 19, cex = 1.6,
                 col = plots$PALETTE[["blue"]], ylim = c(0, true_se * 1.8),
                 xlab = "experiment", ylab = "SE", main = "One sample is enough to estimate the SE")
  graphics::abline(h = true_se, col = plots$PALETTE[["red"]], lty = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, pch = c(19, NA), lty = c(NA, 2),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]]),
                   legend = c("s / sqrt(n) from one experiment", "true SE"))
}, width = 6, height = 3.4)

#' **What you see.** Each experiment's estimated SE lands close to 1.155
#' without repeating anything. The variation *within* one sample tells you how
#' much the estimate would vary *between* samples. This works because the
#' variances of independent values add (F2). If the values are not
#' independent, $s/\sqrt n$ estimates the wrong thing (Problem 2).
#'
#' ## 6. The central limit theorem
#'
#' Every sampling distribution so far has been a bell, even in F2 where the
#' data were skewed. That is not luck. Whatever the shape of the data, the
#' mean of $n$ independent values becomes normal as $n$ grows (eqs.
#' (0.30)-(0.31)):
#'
#' $$\bar{Y}_n \longrightarrow \mu, \qquad \frac{\bar{Y} - \mu}{\sigma / \sqrt{n}} \ \xrightarrow{\ d\ }\ \mathcal{N}(0, 1)$$
#'
#' where the first is the [law of large numbers](../../../glossary.md#law-of-large-numbers)
#' (the mean settles on $\mu$) and the second the central limit theorem (CLT;
#' $\xrightarrow{d}$ means "its distribution approaches"). The
#' **[skewness](../../../glossary.md#skewness)**
#' $g = \frac{1}{n}\sum (y_i - \bar y)^3 / \hat\sigma^3$ measures asymmetry (0
#' for a symmetric shape), where $\hat\sigma$ divides by $n$. F3 wrote it as a
#' small function; it now goes into the library.
#'
#' We test the theorem on four very different sources, all distribution
#' objects: flat, skewed, coin flips (a [binomial](../../../glossary.md#binomial-distribution) with one trial), and very
#' skewed. For each, `skewness_of_averages` averages $k$ values 30,000 times
#' and returns the skewness of those averages.

#+ skewness_function
# Saved in the course library as biostat/estimation.R
# Average cubed distance from the mean over the SD cubed (0 = symmetric).
skewness <- function(values) {
  distance <- values - mean(values)
  mean(distance^3) / mean(distance^2)^1.5
}

#+ clt_table
# Skewness of the means of k draws, over n_experiments experiments.
skewness_of_averages <- function(distribution, k, n_experiments = 30000) {
  averages <- rowMeans(many_samples(distribution, k, n_experiments))
  skewness(averages)
}

sources <- list("uniform (flat)" = uniform_model(0, 1),
                "exponential (skewed)" = exponential_model(1),
                "coin flips (0/1)" = distributions$binomial_model(1, 0.5),
                "log-normal (very skewed)" = distributions$log_normal_model(1, 1.5))
ks <- c(1, 2, 5, 30, 200)
clt_table <- sapply(sources, function(model) {
  sapply(ks, function(k) skewness_of_averages(model, k))
})
rownames(clt_table) <- paste("n =", ks)
course$show_table(clt_table, digits = 2)

#' Two `sapply` calls inside each other build the whole table: the outer one
#' runs over the four sources (columns), the inner one over the values of $k$
#' (rows).
#'
#' Now the picture for the exponential source: averages of 1, 2 and 30
#' values, each rescaled to mean 0 and SD 1 so they share an axis, against the
#' [standard normal](../../../glossary.md#standard-normal-and-z-score) curve from the library.

#+ fig_clt
course$show_plot("clt", function() {
  z_grid <- seq(-4, 4, length.out = 200)
  breaks <- seq(-4, 30, by = 0.1)
  clt_colours <- plots$PALETTE[c("red", "orange", "blue")]
  graphics::plot(z_grid, distributions$normal_model(0, 1)$formula(z_grid), type = "l", lty = 2,
                 lwd = 1.5, ylim = c(0, 0.9), xlab = "standardised average", ylab = "density",
                 main = "Averages of a skewed (exponential) variable become normal")
  k_values <- c(1, 2, 30)
  for (i in 1:3) {
    averages <- rowMeans(many_samples(exponential_model(1), k_values[i], 40000))
    standardised <- (averages - mean(averages)) / stats::sd(averages)
    graphics::hist(standardised[standardised > -4], breaks = breaks, freq = FALSE, add = TRUE,
                   border = NA, col = grDevices::adjustcolor(clt_colours[i], 0.4))
  }
  graphics::legend("topright", bty = "n", fill = c(clt_colours, NA), border = c(1, 1, 1, NA),
                   lty = c(NA, NA, NA, 2), legend = c(sprintf("average of %d", k_values), "normal curve"))
})

#' **What you see.** Every column heads towards 0 as $n$ grows (the very
#' skewed column jumps about, because one enormous draw can dominate a whole
#' average): flat, skewed and 0/1 data all give bell-shaped averages. That is why methods built
#' on the normal work far more often than the data look normal. They need the
#' *estimate* to be normal, not the data. But the
#' [log-normal](../../../glossary.md#log-normal-distribution) column is still
#' skewed at $n = 30$: "$n = 30$ is enough" is folklore.
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.30", "0.31")

#' ## 7. Precision is expensive
#'
#' The CLT tells us the shape of the sampling distribution; $\sigma/\sqrt{n}$
#' tells us its width. The square root has a price. Halving the SE needs four
#' times the data.

#+ fig_se_cost
sizes <- c(10, 40, 160, 640)
course$show_table(data.frame(n = sizes, se = 4 / sqrt(sizes)))

course$show_plot("se_cost", function() {
  n_grid <- seq(5, 700, length.out = 200)
  graphics::plot(n_grid, 4 / sqrt(n_grid), type = "l", col = plots$PALETTE[["blue"]], lwd = 2,
                 xlab = "sample size n", ylab = "SE of the mean",
                 main = "Each halving of the SE costs 4 times the samples")
  graphics::points(sizes, 4 / sqrt(sizes), pch = 19, col = plots$PALETTE[["red"]])
  graphics::text(sizes, 4 / sqrt(sizes), paste("n =", sizes), pos = 4, cex = 0.75)
}, width = 6.5, height = 3.6)

#' **What you see.** The curve falls steeply at first and then flattens: going
#' from 10 to 40 samples halves the SE, but so does going from 160 to 640.
#' **Better design beats more data**: pairing, blocking or a better assay
#' shrink $\sigma$ itself instead of fighting the square root (Topic 9).
#'
#' F5 turns the SE into the two tools every paper uses: the confidence
#' interval and the [p-value](../../../glossary.md#p-value).
#'
#' # Problems
#'
#' ## Problem 1: Why divide by $n - 1$?
#'
#' The sample variance divides by $n - 1$, not $n$. The reason: the distances
#' are measured from $\bar y$, which is computed from the same data and so
#' sits closer to the data than the true $\mu$ does.
#'
#' **Your task.** For each $n$, simulate 100,000 samples from
#' $\mathcal{N}(20, 4^2)$ (true variance 16) and average the variance computed
#' both ways.
#'
#' **Hints.** For a matrix `m`, the sum of squared distances of each row from
#' its own mean is `rowSums((m - rowMeans(m))^2)`. Divide it by `n` for one
#' version and by `n - 1` for the other.
#'
#' **What you should see.** Dividing by $n$ is too small by the factor
#' $(n-1)/n$ (8 instead of 16 at $n = 2$); dividing by $n - 1$ is right at
#' every $n$.

#+ problem1
exercise({
  result <- data.frame()
  for (n in c(2, 3, 5, 10, 50)) {
    m <- many_samples(population, n, 100000)
    sum_of_squares <- rowSums((m - rowMeans(m))^2)
    result <- rbind(result, data.frame(n = n,
                                       divide_by_n = mean(sum_of_squares / .___),
                                       divide_by_n_minus_1 = mean(sum_of_squares / .___),
                                       truth = 16))
  }
  course$show_table(result)
})
## SOLUTION (uncomment to check)
# result <- data.frame()
# for (n in c(2, 3, 5, 10, 50)) {
#   m <- many_samples(population, n, 100000)
#   sum_of_squares <- rowSums((m - rowMeans(m))^2)
#   result <- rbind(result, data.frame(n = n,
#                                      divide_by_n = mean(sum_of_squares / n),
#                                      divide_by_n_minus_1 = mean(sum_of_squares / (n - 1)),
#                                      truth = 16))
# }
# course$show_table(result)

#' **Explanation.** Measuring distances from $\bar y$ uses up one piece of
#' information (one [degree of freedom](../../../glossary.md#degrees-of-freedom)),
#' so the sum of squares is on average $(n - 1)\sigma^2$, not $n\sigma^2$. The
#' bias matters most in exactly the small samples biology uses.
#'
#' ## Problem 2: Does $s/\sqrt{n}$ survive correlated observations?
#'
#' Section 5 relied on independence. The library's
#' `simulate$clustered_sample` (F2) makes data without it.
#'
#' **Your task.** 50 measurements come as 5 [units](../../../glossary.md#unit) x 10 sub-samples. Vary the
#' [intraclass correlation](../../../glossary.md#intraclass-correlation)
#' $\rho$ and compare the true SE of the mean with $s/\sqrt{50}$ and with eq.
#' (0.33), $\sqrt{\sigma^2 [1 + (m-1)\rho] / (nm)}$.
#'
#' **Hints.** With total variance 1, the between-unit SD is $\sqrt\rho$ and
#' the within-unit SD is $\sqrt{1 - \rho}$.
#'
#' **What you should see.** At $\rho = 0$ all three agree; at $\rho = 0.6$ the
#' naive value is about 2.5 times too small.

#+ problem2
exercise({
  result <- data.frame()
  for (rho in c(0, 0.1, 0.3, 0.6)) {
    means <- numeric(4000)
    naive <- numeric(4000)
    for (r in 1:4000) {
      values <- simulate$clustered_sample(5, 10, sqrt(rho), sqrt(.___))$values
      means[r] <- mean(values)
      naive[r] <- stats::sd(values) / sqrt(50)
    }
    result <- rbind(result, data.frame(rho = rho, true_se = stats::sd(means),
                                       naive_se = mean(naive),
                                       eq_0.33 = sqrt((1 + (10 - 1) * .___) / 50)))
  }
  course$show_table(result)
})
## SOLUTION (uncomment to check)
# result <- data.frame()
# for (rho in c(0, 0.1, 0.3, 0.6)) {
#   means <- numeric(4000)
#   naive <- numeric(4000)
#   for (r in 1:4000) {
#     values <- simulate$clustered_sample(5, 10, sqrt(rho), sqrt(1 - rho))$values
#     means[r] <- mean(values)
#     naive[r] <- stats::sd(values) / sqrt(50)
#   }
#   result <- rbind(result, data.frame(rho = rho, true_se = stats::sd(means),
#                                      naive_se = mean(naive),
#                                      eq_0.33 = sqrt((1 + (10 - 1) * rho) / 50)))
# }
# course$show_table(result)

#' **Explanation.** $s/\sqrt{n}$ assumes 50 independent values; with 5 units
#' the data carry far less information. Eq. (0.33) gets it right because it
#' includes the [design effect](../../../glossary.md#design-effect)
#' $1 + (m - 1)\rho$.
#'

#' ## Problem 3: A standard error with no formula: the bootstrap
#'
#' $s/\sqrt n$ is the SE of a *mean*. The
#' [median](../../../glossary.md#median) has no simple formula. The
#' **bootstrap** estimates any SE by resampling your own data *with
#' replacement* many times and taking the SD of the statistic across the
#' resamples.
#'
#' The function below takes the statistic as an argument. In R a function is
#' a value like any other, so you can pass `mean` or `stats::median` in
#' (without brackets: you pass the function, not its result). It goes into the
#' library because Topic 5 and many later modules use it.

#+ bootstrap_function
# Saved in the course library as biostat/estimation.R
# Bootstrap standard error of `statistic` (a function such as stats::median).
# Draws n_resamples resamples of `values` with replacement, applies the
# statistic to each, and returns the SD of the results. Resample the
# independent units (mice, donors), never sub-samples such as cells.
bootstrap_se <- function(values, statistic, n_resamples = 4000) {
  results <- numeric(n_resamples)
  for (b in 1:n_resamples) {
    resample <- sample(values, length(values), replace = TRUE)
    results[b] <- statistic(resample)
  }
  stats::sd(results)
}

#' Here is the one skewed sample we have.

#+ fig_bootstrap_data
skewed_population <- distributions$log_normal_model(median = exp(3), sigma_log = 0.8)
data <- skewed_population$draw(60)

course$show_plot("bootstrap_data", function() {
  plots$hist_with_lines(data, breaks = 20, col = plots$PALETTE[["purple"]],
                        lines = stats::setNames(stats::median(data),
                                                sprintf("median %.1f", stats::median(data))),
                        main = "One sample of 60 skewed values", xlab = "value")
}, width = 7, height = 3.4)

#' **Your task.** Apply `bootstrap_se` to the mean and the median, and compare
#' with the true SEs (from repeating the whole experiment, which only a
#' simulation can do).
#'
#' **Hint.** Pass the function itself: `bootstrap_se(data, stats::median)`.
#'
#' **What you should see.** For the mean, the bootstrap SE is close to
#' $s/\sqrt{60}$ and to the truth; for the median, the bootstrap is close to
#' the truth although no formula exists.

#+ problem3
exercise({
  repeats <- many_samples(skewed_population, 60, 4000)
  truth_mean <- stats::sd(rowMeans(repeats))
  truth_median <- stats::sd(apply(repeats, 1, stats::median))
  course$show_table(data.frame(
    statistic = c("mean", "median"),
    formula_se = c(stats::sd(data) / sqrt(60), NA),
    bootstrap_se = c(bootstrap_se(data, mean), bootstrap_se(data, .___)),
    true_se = c(truth_mean, .___)))
})
## SOLUTION (uncomment to check)
# repeats <- many_samples(skewed_population, 60, 4000)
# truth_mean <- stats::sd(rowMeans(repeats))
# truth_median <- stats::sd(apply(repeats, 1, stats::median))
# course$show_table(data.frame(
#   statistic = c("mean", "median"),
#   formula_se = c(stats::sd(data) / sqrt(60), NA),
#   bootstrap_se = c(bootstrap_se(data, mean), bootstrap_se(data, stats::median)),
#   true_se = c(truth_mean, truth_median)))

#' **Explanation.** Resampling the data mimics drawing new samples from the
#' population, because the sample is our best picture of the population. It
#' works for any statistic, but it inherits every flaw of the sample: resample
#' the **independent units** ([donors](../../../glossary.md#donor), not
#' cells), or the bootstrap repeats the
#' [pseudoreplication](../../../glossary.md#pseudoreplication) error (Topic 5).
#'
#' ## What to take away
#'
#' 1. Properties belong to the **estimator** (the recipe), not the estimate.
#' 2. The **standard error** is the spread of an estimate across repeat
#'    experiments, and one sample estimates it as $s/\sqrt n$.
#' 3. **SD describes data; SE (and CI) describe your knowledge.** Show the raw
#'    points, and say which bar you drew.
#' 4. The **CLT** makes averages normal, but not instantly.
#' 5. Precision costs $n$ squared; better design beats more samples.
#' 6. All of it rests on **[independence](../../../glossary.md#independence-of-observations)**.
#' 7. In R: `source()` runs a file; `package::function` reaches into an
#'    installed package; `course$library()` loads one of our files into an
#'    environment, and `box$function` takes a function out of it.
#'
#' **Next:** [F5 Confidence intervals and p-values](F5_confidence_intervals_and_pvalues.nb.html).
