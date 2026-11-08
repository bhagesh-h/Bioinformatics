#' ---
#' title: "Module 00 - Setup, environment check, and house rules"
#' output: html_notebook
#' ---
#'

#' # Module 00: Setup, environment check, and house rules
#'
#' **Curriculum link:** `stats.md` -> Topic 35 (Reproducible statistical workflows)
#' **Assumes:** the foundations `F1`-`F6`.
#'
#' **Next:** [Module 01 Study design and estimands](01_study_design_and_estimands.nb.html).
#'
#' ## Where we are
#'
#' The foundations built the ideas one at a time, with small simulations and
#' base R. The core track that starts here uses more packages: MASS for
#' [negative binomial](../../../glossary.md#negative-binomial-distribution) models, survival for survival data, mgcv for smooth
#' curves. Before relying on them, this notebook checks that every one is
#' installed and working, and sets three house rules that every later
#' notebook follows: record the software that produced a result, control the
#' random numbers, and keep figures in a known place.
#'
#' **Run this first.** If it ends with `ALL CHECKS PASSED`, every other module
#' will run.
#'
#' ## What you will learn
#'
#' | Idea | R |
#' |---|---|
#' | recording the environment that produced a result | `utils::packageVersion`, a library function `package_versions` |
#' | reproducible random numbers: seeds and independent streams | `set.seed`, `parallel::nextRNGStream` |
#' | reading a matrix of numbers at a glance | a heatmap function for the library |
#' | a smoke test of every package and of the course library | a small function that records PASS or FAIL |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library

results_folder <- course$setup("00_setup_and_environment")

#' ## 1. Record the environment
#'
#' A result is only as reproducible as the software that made it. Default
#' settings for [multiple testing](../../../glossary.md#multiple-testing), optimisers and random-number algorithms have
#' all changed between package versions, so the same script can give a
#' different answer next year. The first habit is to record what produced
#' each result.
#'
#' `package_versions` looks up the installed version of each package and
#' marks the missing ones. It goes into a library file for reproducibility
#' tools, which Topic 34 extends. `requireNamespace(p, quietly = TRUE)` is
#' TRUE if package `p` is installed.

#+ package_versions
# Saved in the course library as biostat/reproducibility.R
# A table with the installed version of each package ("MISSING" if absent).
package_versions <- function(packages) {
  versions <- sapply(packages, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "MISSING"
  })
  data.frame(package = packages, version = unname(versions))
}

#+ environment
REQUIRED <- c("MASS", "survival", "mgcv", "nnet", "rpart", "lme4", "knitr", "rmarkdown")
versions <- package_versions(REQUIRED)
missing <- versions$package[versions$version == "MISSING"]

cat(R.version.string, "on", R.version$platform, "\n")
course$show_table(versions)

#' **What you see.** One row per package with its version. Keep this table
#' with any result you report. `env/r-packages.R` (R) and
#' `env/requirements.txt` (Python) rebuild the same environment, and the
#' Docker images pin it.
#'
#' ## 2. Reproducible random numbers
#'
#' Every simulation in the course uses random numbers, and every notebook so
#' far started with `set.seed(...)`. Here is why. Computers make
#' **pseudo-random** numbers: a fixed sequence that looks random, started from
#' a **seed**. The same seed gives the same sequence. R has one random-number
#' stream per session, and `set.seed(seed)` fixes where it starts. Anything
#' that draws random numbers moves the stream along, so set the seed again
#' right before any result you will report.

#+ seeds
set.seed(20260919)
first <- stats::rnorm(5)
set.seed(20260919)
second <- stats::rnorm(5)
cat("first draw :", round(first, 4), "\n")
cat("second draw:", round(second, 4), "\n")
cat("identical  :", identical(first, second), "\n")

#' **What you see.** The same five numbers twice.
#'
#' ### Independent streams for parallel work
#'
#' A large simulation is often split over several workers. If they share a
#' stream, their "independent" repeats can overlap. R's "L'Ecuyer-CMRG"
#' generator can jump ahead to streams that are guaranteed not to overlap:
#' `parallel::nextRNGStream(seed)` gives the starting point of the next one.
#' (`.Random.seed` is the hidden variable where R keeps the current state of
#' its generator; setting it switches stream.)
#'
#' To check that the four streams are unrelated we compute the
#' [correlation](../../../glossary.md#correlation) between every pair: a
#' 4 x 4 **matrix** of numbers. A matrix is easiest to read as a **heatmap**:
#' one coloured square per number, with a colour scale. Correlations,
#' distances between samples and expression tables are all matrices, so the
#' heatmap goes into the library. `graphics::image` draws the squares; the
#' colour key is drawn by hand to the right of them, so the function fits in
#' one panel of a larger figure.

#+ heatmap_function
# Saved in the course library as biostat/plots.R
# Draw a matrix as coloured squares (row 1 at the top), with a colour key.
#   colours    the colour scale, low to high (blue-white-red suits values
#              around 0)
#   zlim       the values at the two ends of the colour scale
#   annotate   TRUE writes each value on its square, using number_format
heatmap <- function(matrix, row_labels = rownames(matrix), column_labels = colnames(matrix),
                    colours = c("#2166ac", "#f7f7f7", "#b2182b"), zlim = NULL,
                    annotate = FALSE, number_format = "%.2f", main = "", key_label = "") {
  n_row <- nrow(matrix)
  n_col <- ncol(matrix)
  if (is.null(zlim)) zlim <- range(matrix, na.rm = TRUE)
  palette <- grDevices::colorRampPalette(colours)(100)
  graphics::image(1:n_col, 1:n_row, t(matrix[n_row:1, , drop = FALSE]), zlim = zlim,
                  col = palette, axes = FALSE, xlab = "", ylab = "", main = main,
                  xlim = c(0.5, n_col + 1.6))
  if (!is.null(column_labels)) graphics::axis(1, at = 1:n_col, labels = column_labels, las = 2,
                                              cex.axis = 0.75, tick = FALSE)
  if (!is.null(row_labels)) graphics::axis(2, at = n_row:1, labels = row_labels, las = 1,
                                           cex.axis = 0.75, tick = FALSE)
  if (annotate) {
    graphics::text(rep(1:n_col, each = n_row), rep(n_row:1, times = n_col),
                   sprintf(number_format, matrix), cex = 0.75)
  }
  key_steps <- seq(0.5, n_row + 0.5, length.out = 101)       # the colour key
  graphics::rect(n_col + 0.9, key_steps[-101], n_col + 1.2, key_steps[-1],
                 col = palette, border = NA)
  graphics::text(n_col + 1.25, c(0.5, n_row + 0.5), sprintf("%.2g", zlim), pos = 4,
                 cex = 0.7, xpd = TRUE)
  graphics::text(n_col + 1.8, (n_row + 1) / 2, key_label, srt = 90, cex = 0.7, xpd = TRUE)
  invisible(NULL)
}

#+ fig_streams
RNGkind("L'Ecuyer-CMRG")
set.seed(12345)
stream_seeds <- list(.Random.seed)
for (k in 2:4) stream_seeds[[k]] <- parallel::nextRNGStream(stream_seeds[[k - 1]])
streams <- sapply(stream_seeds, function(seed) {
  assign(".Random.seed", seed, envir = globalenv())
  stats::rnorm(2000)
})
RNGkind("default")
correlations <- stats::cor(streams)
worker_names <- paste("worker", 1:4)
dimnames(correlations) <- list(worker_names, worker_names)

course$show_plot("streams", function() {
  graphics::par(mar = c(5.5, 5.5, 2.6, 2))
  heatmap(correlations, zlim = c(-1, 1), annotate = TRUE, key_label = "correlation",
          main = "Correlation between 4 worker streams")
}, width = 5.2, height = 4.4)

#' **What you see.** 1 on the diagonal (each stream with itself) and about 0
#' everywhere else: the streams are independent.
#'
#' ## 3. Where output goes
#'
#' Every notebook saves its figures to `results/r/<module name>/` at the top
#' of the course folder (or under `$STATS_OUT` if that is set) and, in a
#' notebook, also shows them under the chunk that drew them. `course$setup`
#' made the folder and returned it.

#+ output_folder
cat("this module's results folder:", results_folder, "\n")

#' ## 4. Smoke test: every package, and the course library
#'
#' A **smoke test** runs each tool once on a tiny input, to check that it
#' works at all before you rely on it. Each check below exercises a function a
#' later module uses, plus one function from every file of the course library.
#' `record` adds one PASS or FAIL row per check; `<<-` lets it change the
#' `checks` table that lives outside the function.

#+ smoke
set.seed(7)
library_files <- c("distributions", "estimation", "models", "probability",
                   "sampling", "simulate", "testing")
for (name in library_files) assign(name, course$library(name))

checks <- data.frame()
# Add one row to the smoke-test table.
record <- function(name, passed) {
  checks <<- rbind(checks, data.frame(check = name, status = if (isTRUE(passed)) "PASS" else "FAIL"))
}

x <- stats::rnorm(30)
y <- stats::rnorm(30, 0.5, 1.5)
record("Welch t-test", is.finite(stats::t.test(x, y)$p.value))
two_groups <- data.frame(y = c(x, y), g = rep(c("a", "b"), each = 30))
record("lm t equals pooled t-test (eq. 7.5)",
       isTRUE(all.equal(abs(summary(stats::lm(y ~ g, data = two_groups))$coefficients["gb", "t value"]),
                        abs(unname(stats::t.test(x, y, var.equal = TRUE)$statistic)))))
record("Benjamini-Hochberg adjustment", all(stats::p.adjust(stats::runif(100), "BH") <= 1))
poisson_fit <- stats::glm(stats::rpois(40, 20) ~ 1, family = stats::poisson(),
                          offset = log(stats::runif(40, 0.8, 1.2)))
record("Poisson GLM with offset", poisson_fit$converged)
record("MASS negative binomial GLM",
       inherits(MASS::glm.nb(stats::rnbinom(60, mu = 20, size = 5) ~ 1), "negbin"))
record("survival Kaplan-Meier",
       length(survival::survfit(survival::Surv(stats::rexp(50, 0.1), stats::rbinom(50, 1, 0.7)) ~ 1)$time) > 1)
record("mgcv smooth fits",
       inherits(mgcv::gam(y ~ s(x), data = data.frame(x = stats::runif(100), y = stats::rnorm(100))), "gam"))
record("lme4 mixed model fits",
       inherits(lme4::lmer(y ~ 1 + (1 | g), data = data.frame(y = stats::rnorm(40), g = rep(1:8, 5))),
                "merMod"))

record("library: distributions", abs(distributions$normal_model(0, 1)$sd - 1) < 1e-12)
record("library: estimation", estimation$t_interval(stats::rnorm(20))$width() > 0)
record("library: models", abs(models$least_squares_line(0:2, c(1, 3, 5))$slope - 2) < 1e-12)
record("library: probability", abs(probability$positive_predictive_value(0.5, 1, 1) - 1) < 1e-12)
record("library: sampling", length(sampling$sampling_distribution(1:100, 5, 10)) == 10)
record("library: simulate", length(simulate$clustered_sample(3, 4, 1, 1)$values) == 12)
record("library: testing", testing$permutation_test(1:3, 4:6, 200)$p_value <= 1)

course$show_plot("smoke_test", function() {
  plots$hist_with_lines(stats::rnorm(200), lines = c(zero = 0), main = "plotting works")
}, width = 4, height = 2.8)
record("figure saved", file.exists(file.path(results_folder, "smoke_test.png")))

course$show_table(checks)

#' `for (name in library_files) assign(name, course$library(name))` loads
#' each library file under its own name in one loop: `assign("x", value)` is
#' `x <- value` with the name given as text.
#'
#' **What you see.** Every row should read PASS. The last line sums it up:

#+ verdict
if (length(missing) > 0 || any(checks$status == "FAIL")) {
  cat("SOME CHECKS FAILED. Rebuild the image: docker build -f docker/Dockerfile.r -t learn-stats-r:1.0 .\n")
} else {
  cat("ALL CHECKS PASSED - the environment is ready for the whole course.\n")
}

#' With the tools checked, [Module 01](01_study_design_and_estimands.nb.html)
#' goes back to the start of any study: deciding exactly what you want to
#' estimate, before collecting a single number.
#'
#' # Problems
#'
#' ## Problem 1: Does the seed really fix the answer?
#'
#' A simulation result depends on the seed only through noise. Here is the
#' mean of 1,000 standard-normal draws for one seed:

#+ seed_one
set.seed(1)
cat(sprintf("seed 1: mean = %+.4f\n", mean(stats::rnorm(1000))))

#' **Your task.** Compute the same mean for seeds 1 to 20, confirm that seed 1
#' gives the value above, and plot the 20 means.
#'
#' **Hint.** Call `set.seed(seed)` inside the loop, just before drawing.
#'
#' **What you should see.** Seed 1 reproduces the value exactly; the 20 means
#' scatter around 0 with SD about $1/\sqrt{1000} = 0.03$. The *conclusion*
#' ("the mean is about 0") does not depend on the seed.

#+ problem1
exercise({
  means <- numeric(20)
  for (seed in 1:20) {
    set.seed(.___)
    means[seed] <- mean(stats::rnorm(1000))
  }
  cat(sprintf("seed 1 again: %+.4f;  SD of the 20 means: %.4f\n", means[1], stats::sd(means)))
  course$show_plot("problem1_seeds", function() {
    graphics::plot(1:20, means, pch = 19, col = plots$PALETTE[["blue"]], xlab = "seed",
                   ylab = "mean of 1000 draws", main = "Different seeds, same conclusion")
    graphics::abline(h = 0)
  }, width = 6, height = 3.4)
})
## SOLUTION (uncomment to check)
# means <- numeric(20)
# for (seed in 1:20) {
#   set.seed(seed)
#   means[seed] <- mean(stats::rnorm(1000))
# }
# cat(sprintf("seed 1 again: %+.4f;  SD of the 20 means: %.4f\n", means[1], stats::sd(means)))
# course$show_plot("problem1_seeds", function() {
#   graphics::plot(1:20, means, pch = 19, col = plots$PALETTE[["blue"]], xlab = "seed",
#                  ylab = "mean of 1000 draws", main = "Different seeds, same conclusion")
#   graphics::abline(h = 0)
# }, width = 6, height = 3.4)

#' **Explanation.** A seed fixes the numbers, not the truth. If a conclusion
#' changes when you change the seed, the simulation was too small: that is the
#' [Monte Carlo](../../../glossary.md#monte-carlo-simulation) error of Topic
#' 40.
#'
#' ## What to take away
#'
#' 1. Record package versions with every result (Topic 35).
#' 2. Set a seed before results you report; use independent streams in
#'    parallel work.
#' 3. Figures are shown inline and saved under `results/r/<module>/`.
#' 4. A heatmap shows a whole matrix at once; it is now `plots$heatmap`.
#'
#' **Next:** [Module 01](01_study_design_and_estimands.nb.html).
