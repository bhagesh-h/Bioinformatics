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
#' **Run this first.** It checks that every package the course uses is present and
#' that random numbers are reproducible. If it ends with `ALL CHECKS PASSED`, every
#' other module will run.
#'
#' ## What you will learn
#'
#' | Idea | R |
#' |---|---|
#' | recording the environment that produced a result | `packageVersion` |
#' | reproducible random numbers: seeds and independent streams | `set.seed`, `RNGkind` |
#' | where figures and results go | `results/r/<module>/` |
#' | a smoke test of every library later modules use | |
#'
#' **Where this fits.** The foundations track (F1-F6) introduced the ideas; the
#' core track makes them rigorous, one topic per module. This module checks the
#' software and sets the house rules (seeds, saved figures, notebooks) that
#' every later module relies on.
#'
#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table`, and the fill-in tools `.___`, `exercise` and
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("00_setup_and_environment")

#' ## 1. Record the environment
#'
#' Results can change across package versions (default multiple-testing methods,
#' optimiser settings and random-number algorithms have all changed historically),
#' so an analysis should first record **what produced it**.
#'
#' **What this cell does.** Prints the language version, the platform, and the
#' version of every package the course uses; it lists any that are missing.
#' **Output:** a table of versions.

#+ environment
required <- c("MASS", "survival", "mgcv", "nnet", "rpart", "knitr", "rmarkdown")
installed <- rownames(installed.packages())
missing <- setdiff(required, installed)
cat(R.version.string, "on", R.version$platform, "\n")
show_table(data.frame(package = required,
                      version = sapply(required, function(p) if (p %in% installed) as.character(packageVersion(p)) else "MISSING")))

#' **What you see.** One row per package with its version. Keep this table with
#' any result you report; `requirements.txt` / `environment.yml` (Python) and
#' `requirements_R.txt` (R) at the top of the repository rebuild the environment.
#'
#' ## 2. Reproducible random numbers
#'
#' Simulations use pseudo-random numbers: a deterministic sequence that looks
#' random, started from a **seed**. The same seed gives the same sequence.
#'
#' R has one random-number stream per session; `set.seed(seed)` fixes where it starts. Anything that draws random numbers moves the stream along, so seed again right before any result you will report.
#'
#' **What this cell does.** Draws 5 numbers, re-creates the same seed and draws
#' again, and checks they are identical. **Output:** two rows of numbers and
#' TRUE/FALSE.

#+ seeds
set.seed(20260919); a <- rnorm(5)
set.seed(20260919); b <- rnorm(5)
cat("first draw :", round(a, 4), "\n")
cat("second draw:", round(b, 4), "\n")
cat("identical  :", identical(a, b), "\n")

#' ### Independent streams for parallel work
#'
#' If a simulation runs on several workers, they must not share a stream or their
#' "independent" replicates overlap. **What this cell does.** Creates four
#' independent streams and draws 2,000 numbers from each; the plot shows the
#' [correlation](../../../glossary.md#correlation) between every pair of streams (it should be near 0).

#+ streams
RNGkind("L'Ecuyer-CMRG"); set.seed(12345)
seeds <- list(.Random.seed)
for (k in 2:4) seeds[[k]] <- parallel::nextRNGStream(seeds[[k - 1]])
streams <- sapply(seeds, function(s) { assign(".Random.seed", s, envir = .GlobalEnv); rnorm(2000) })
RNGkind("default")
corr <- cor(streams)
print(round(corr, 2))
show_plot("streams", function() {
  image(1:4, 1:4, corr, zlim = c(-1, 1), col = colorRampPalette(c(COL["blue"], "white", COL["red"]))(50),
        xlab = "stream", ylab = "stream", main = "Correlation between 4 worker streams")
  text(rep(1:4, 4), rep(1:4, each = 4), sprintf("%.2f", corr))
}, width = 4.8, height = 4)

#' **What you see.** 1 on the diagonal (each stream with itself) and about 0
#' elsewhere: the streams are independent.
#'
#' ## 3. Where output goes
#'
#' Every module saves its figures to `results/r/<module name>/` at the
#' top of the repository (or under `$STATS_OUT` if that variable is set) and, in a
#' notebook, also shows them under the cell that drew them.
#'
#' **What this cell does.** Prints the folder where this module's figures are
#' saved, which the setup step created. **Output:** one path.

cat("this module's results folder:", OUT, "\n")

#' ## 4. Smoke test of every library
#'
#' Each check exercises the specific function later modules rely on.
#' **What this cell does.** Runs eight small checks and records PASS/FAIL.
#' **Output:** a table of checks.

#+ smoke
set.seed(7)
results <- data.frame()
record <- function(name, ok) results <<- rbind(results, data.frame(check = name, status = ifelse(ok, "PASS", "FAIL")))
x <- rnorm(30); y <- rnorm(30, 0.5, 1.5)
record("Welch t-test", is.finite(t.test(x, y)$p.value))
df <- data.frame(y = c(x, y), g = rep(c("a", "b"), each = 30))
fit <- lm(y ~ g, df)
record("lm t equals pooled t-test (eq. 7.5)",
       isTRUE(all.equal(abs(summary(fit)$coef["gb", "t value"]), abs(unname(t.test(x, y, var.equal = TRUE)$statistic)))))
record("Benjamini-Hochberg adjustment", all(p.adjust(runif(100), "BH") <= 1))
glm_fit <- glm(rpois(40, 20) ~ 1, family = poisson, offset = log(runif(40, 0.8, 1.2)))
record("Poisson GLM with offset", glm_fit$converged)
record("MASS negative binomial GLM", inherits(MASS::glm.nb(rnbinom(60, mu = 20, size = 5) ~ 1), "negbin"))
record("survival Kaplan-Meier", length(survival::survfit(survival::Surv(rexp(50, 0.1), rbinom(50, 1, 0.7)) ~ 1)$time) > 1)
record("mgcv smooth fits", inherits(mgcv::gam(y ~ s(x), data = data.frame(x = runif(100), y = rnorm(100))), "gam"))
show_plot("smoke_test", function() plot(0:1, 0:1, type = "l", main = "plotting works"), width = 4, height = 2.6)
record("figure saved", file.exists(file.path(OUT, "smoke_test.png")))
checks <- results
show_table(checks)

#' **What you see.** Every row should read PASS.
#'
#' **What this cell does.** Summarises the check table above: if any package is
#' missing or failed it prints how to rebuild the image, otherwise it confirms
#' the environment is ready. **Input:** the check table. **Output:** one line.

if (length(missing) || any(checks$status == "FAIL")) {
  cat("SOME CHECKS FAILED. Rebuild the image: docker build -f docker/Dockerfile.R -t learn-stats-r:1.0 .\n")
} else cat("ALL CHECKS PASSED - the environment is ready for the whole course.\n")

#' # Problems
#'
#' ## Problem 1: Does the seed really fix the answer?
#'
#' A simulation result depends on the seed only through noise. Here is the mean
#' of 1,000 standard-normal draws for one seed:
#'
#' **What this cell does.** Creates a random number generator with seed 1,
#' draws 1,000 values from a [standard normal](../../../glossary.md#standard-normal-and-z-score) distribution and prints their
#' mean. Run it twice: the same seed gives exactly the same numbers.
#' **Output:** one line.

set.seed(1); cat(sprintf("seed 1: mean = %+.4f\n", mean(rnorm(1000))))

#' **Your task.** Compute the same mean for seeds 1 to 20, confirm that seed 1
#' gives the value above, and plot the 20 means.
#'
#' **Hint.** Re-create the generator (`set.seed(s)`)
#' inside the loop.
#'
#' **What you should see.** Seed 1 reproduces the value exactly; the 20 means
#' scatter around 0 with SD about $1/\sqrt{1000} = 0.03$: the *conclusion* ("the
#' mean is about 0") does not depend on the seed.

#+ problem1
exercise({
  means <- sapply(1:20, function(s) { set.seed(.___); mean(rnorm(1000)) })
  cat(sprintf("seed 1 again: %+.4f;  SD of the 20 means: %.4f\n", means[1], sd(means)))
  show_plot("problem1_seeds", function() {
    plot(1:20, means, pch = 19, col = COL["blue"], xlab = "seed", ylab = "mean of 1000 draws",
         main = "Different seeds, same conclusion"); abline(h = 0)
  }, width = 6, height = 3.2)
})
## SOLUTION (uncomment to check)
# means <- sapply(1:20, function(s) { set.seed(s); mean(rnorm(1000)) })
# cat(sprintf("seed 1 again: %+.4f;  SD of the 20 means: %.4f\n", means[1], sd(means)))
# show_plot("problem1_seeds", function() {
#   plot(1:20, means, pch = 19, col = COL["blue"], xlab = "seed", ylab = "mean of 1000 draws",
#        main = "Different seeds, same conclusion"); abline(h = 0)
# }, width = 6, height = 3.2)

#' **Explanation.** A seed fixes the numbers, not the truth. If a conclusion
#' changes when you change the seed, the simulation was too small, which is the
#' [Monte Carlo](../../../glossary.md#monte-carlo-simulation) error of Topic 40.
#'
#' ## What to take away
#'
#' 1. Record package versions with every result (Topic 35).
#' 2. Seed right before results you report; use independent streams in parallel.
#' 3. Figures are shown inline and saved under `results/r/<module>/`.
#'
#' **Next:** [Module 01](01_study_design_and_estimands.nb.html).
