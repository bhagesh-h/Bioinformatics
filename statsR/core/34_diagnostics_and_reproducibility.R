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
#' **Reading order:** step 39 of 72, about 60 minutes.
#'
#' **Next:** [Case study C3 Audit a biomarker classifier](../case_studies/C3_prediction_audit.nb.html).
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [randomised](../../../docs/terms/randomisation.md) [quantile](../../../docs/terms/quantile.md) [residuals](../../../docs/terms/residual.md) for counts, eq. (34.1) | cdf and quantile functions; Q-Q plots |
#' | influence: dfbeta and leave-one-out, eq. (34.2) | refitting in a loop |
#' | multiverse / specification curve, eq. (34.3) | looping over every combination of choices |
#' | negative controls with permuted labels | shuffling labels |
#' | checking interval coverage by simulation | [Monte Carlo](../../../docs/terms/monte-carlo-simulation.md) error |
#' | tests for statistical code, and seeds | assertions; `set.seed` |
#'
#' The story: a fitted model always returns numbers. This module is about
#' checking whether those numbers deserve belief: does the model fit, does one
#' sample drive the result, would a different defensible analysis agree, and does
#' the code find nothing when there is nothing?
#'

#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table` and the checker
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "LICENSE")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("34_diagnostics_and_reproducibility")
set.seed(34)

#' ## 1. Residuals that work for counts
#'
#' Raw residuals of counts fall on bands and are hard to judge. The randomised
#' [quantile residual](../../../docs/terms/randomised-quantile-residual.md) (eq. (34.1)) maps each count onto the normal scale:
#'
#' $$r_i = \Phi^{-1}(u_i),\qquad u_i \sim \mathrm{Uniform}\big(F(y_i - 1;\hat\theta),\ F(y_i;\hat\theta)\big)$$
#'
#' where $y_i$ is the observed count, $F(\cdot;\hat\theta)$ the fitted model's
#' cumulative distribution function, $u_i$ a [uniform](../../../docs/terms/uniform-distribution.md) draw across the probability
#' step at $y_i$, and $\Phi^{-1}$ the [standard normal](../../../docs/terms/standard-normal-and-z-score.md) quantile function. If the
#' model is right, the $r_i$ are exactly $\mathcal N(0, 1)$.
#'
#' **What this cell does.** Simulates 300 counts with $\log\mu = 0.5 + 0.8x$,
#' once [Poisson](../../../docs/terms/poisson-distribution.md) and once [negative binomial](../../../docs/terms/negative-binomial-distribution.md) ([overdispersed](../../../docs/terms/overdispersion.md), size 2); fits a
#' Poisson [GLM](../../../docs/terms/generalised-linear-model.md) to both; plots raw residuals and Q-Q plots of the randomised
#' quantile residuals. **Output:** a three-panel figure.

#+ rqr
nq <- 300; xq <- runif(nq, -1, 1.5); mu <- exp(0.5 + 0.8 * xq)
y_pois <- rpois(nq, mu)
y_nb <- rnbinom(nq, size = 2, mu = mu)                         # mean mu, size 2
rqr_poisson <- function(y, mu_hat) qnorm(runif(length(y), ppois(y - 1, mu_hat), ppois(y, mu_hat)))   # (34.1)
f_p <- glm(y_pois ~ xq, family = poisson); f_nb <- glm(y_nb ~ xq, family = poisson)
show_plot("quantile_residuals", function() {
  par(mfrow = c(1, 3))
  plot(fitted(f_p), y_pois - fitted(f_p), pch = 19, cex = 0.4, col = COL["grey"], xlab = "fitted mean", ylab = "raw residual y - mu",
       main = "Raw residuals: bands")
  for (k in 1:2) {
    r <- rqr_poisson(list(y_pois, y_nb)[[k]], fitted(list(f_p, f_nb)[[k]]))
    qqnorm(r, pch = 19, cex = 0.4, col = COL[c("blue", "red")[k]], main = paste("Poisson fit to", c("Poisson data", "NB data")[k]),
           xlab = "normal quantile", ylab = "quantile residual")
    abline(0, 1, lty = 2)
  }
}, width = 11, height = 3.8)

#' **What you see.** Left: raw residuals form stripes (one per count value) and
#' say little. Middle: with the right model the quantile residuals lie on the
#' diagonal. Right: fitted to overdispersed data, the Poisson model's residuals
#' fan out at both ends: the tails are much heavier than the model allows, so its
#' [standard errors](../../../docs/terms/standard-error.md) and [p-values](../../../docs/terms/p-value.md) are too small.
#'

#' ## 2. Influence: does one sample drive the result?
#'
#' For coefficient $k$ and observation $i$ (eq. (34.2)):
#'
#' $$\mathrm{dfbeta}_{ik} = \hat\beta_k - \hat\beta_k^{(-i)}$$
#'
#' where $\hat\beta_k$ is fitted on all data and $\hat\beta_k^{(-i)}$ without
#' observation $i$. For an omics pipeline the same idea is leave-one-sample-out
#' (or leave-one-batch-out): rerun everything without each sample.
#'
#' **What this cell does.** 20 samples where expression barely depends on age,
#' plus one extreme sample; fits the slope with and without each sample and plots
#' dfbeta. **Output:** a two-panel figure.

#+ dfbeta
xa <- c(runif(20, 20, 60), 85); ya <- c(5 + rnorm(20), 11)
slope <- function(x, y) coef(lm(y ~ x))[2]
b_all <- slope(xa, ya)
dfb <- sapply(seq_along(xa), function(i) b_all - slope(xa[-i], ya[-i]))   # (34.2)
show_plot("dfbeta", function() {
  par(mfrow = c(1, 2))
  plot(xa, ya, pch = 19, col = COL[c(rep("blue", 20), "red")], cex = c(rep(1, 20), 1.6), xlab = "age", ylab = "expression",
       main = "One sample makes a trend")
  abline(lm(ya ~ xa), col = COL["red"]); abline(lm(ya[1:20] ~ xa[1:20]), col = COL["blue"], lty = 2)
  legend("topleft", c(sprintf("all samples: slope %.3f", b_all), sprintf("without 21: slope %.3f", slope(xa[1:20], ya[1:20]))),
         col = COL[c("red", "blue")], lty = c(1, 2), bty = "n", cex = 0.8)
  barplot(dfb, names.arg = 1:21, col = COL[c(rep("grey", 20), "red")], xlab = "sample left out", ylab = "dfbeta for the slope",
          main = "dfbeta (34.2) flags it")
}, width = 10, height = 4)

#' **What you see.** The "age effect" exists only because of sample 21; its
#' dfbeta dwarfs the others. Report the result with and without it, and find out
#' why that sample is different; do not silently delete it.
#'

#' ### Example 1: dfbeta for one sample
#'
#' **Goal.** Recompute the dfbeta of sample 21 in section 2 by refitting the
#' slope without it.

#+ example_1
b_without <- slope(xa[1:20], ya[1:20])
my_dfb <- b_all - b_without
check(unname(my_dfb), unname(dfb[21]), what = "dfbeta of sample 21")

#' **What you see.** The same value as the red bar.
#'
#' **Why.** A dfbeta comparable to the slope itself means that one sample
#' creates the result.
#'

#' ## 3. Multiverse: would a different defensible analysis agree?
#'
#' List every defensible choice, fit all combinations (eq. (34.3)):
#'
#' $$\big\{\hat\theta_s, \mathrm{CI}_s\big\}_{s=1}^{S},\qquad S = \prod_c(\text{options in choice } c)$$
#'
#' where $s$ indexes the specifications, $\hat\theta_s$ and $\mathrm{CI}_s$ are
#' the estimate and interval from specification $s$, and $c$ runs over the
#' choices. Plot them sorted: a **specification curve**.
#'
#' **What this cell does.** A treatment effect on a [skewed](../../../docs/terms/skewness.md) biomarker (100
#' patients). Three control patients have values 15 times too high, as a unit or
#' dilution mistake would give. The analyst does not know this and has three choices: transform (raw, log), [outlier](../../../docs/terms/outlier.md) rule (none, drop
#' $|z| > 3$, drop $|z| > 2$) and age adjustment (no, yes), so $S = 2\times3\times2 = 12$.
#' Each effect is divided by the residual SD so that raw and log scales are
#' comparable. **Output:** a specification curve with the choices marked below,
#' and a table of how often each choice gives an interval above 0.

#+ multiverse
n3 <- 100; trt <- rep(0:1, each = 50); age3 <- rnorm(n3, 55, 10)
bio <- exp(1 + 0.5 * trt + 0.02 * (age3 - 55) + rnorm(n3, 0, 0.5))
bio[1:3] <- bio[1:3] * 15                                        # three control values with a unit mistake
grid <- expand.grid(transform = c("raw", "log"), cut = c(Inf, 3, 2), adj = c(FALSE, TRUE), stringsAsFactors = FALSE)
spec <- do.call(rbind, lapply(seq_len(nrow(grid)), function(s) {
  g <- grid[s, ]; yv <- if (g$transform == "log") log(bio) else bio
  keep <- abs((yv - mean(yv)) / sd(yv)) <= g$cut
  f <- if (g$adj) lm(yv ~ trt + age3, subset = keep) else lm(yv ~ trt, subset = keep)
  sdr <- sigma(f); ci <- confint(f)["trt", ]
  data.frame(transform = g$transform, outliers = if (is.infinite(g$cut)) "none" else paste0("|z|>", g$cut),
             age = if (g$adj) "yes" else "no", effect = coef(f)["trt"] / sdr, lo = ci[1] / sdr, hi = ci[2] / sdr)
}))
spec <- spec[order(spec$effect), ]; rownames(spec) <- NULL
labels <- list(c("transform", "log"), c("outliers", "none"), c("outliers", "|z|>3"), c("outliers", "|z|>2"), c("age", "yes"))
show_plot("specification_curve", function() {
  layout(matrix(1:2), heights = c(2, 1.3)); par(mar = c(1, 9, 3, 1))
  S <- nrow(spec)
  plot(1:S, spec$effect, pch = 19, col = COL["blue"], ylim = range(c(spec$lo, spec$hi, 0)), xaxt = "n", xlab = "",
       ylab = "effect / residual SD\n(95% CI)", main = sprintf("Specification curve: S = %d analyses", S))
  arrows(1:S, spec$lo, 1:S, spec$hi, angle = 90, code = 3, length = 0.02, col = COL["blue"]); abline(h = 0)
  par(mar = c(4, 9, 0.5, 1))
  plot(NA, xlim = c(1, S), ylim = c(length(labels) + 0.5, 0.5), yaxt = "n", xlab = "specification (sorted by effect)", ylab = "")
  axis(2, at = seq_along(labels), labels = sapply(labels, paste, collapse = ": "), las = 1, cex.axis = 0.8)
  for (j in seq_along(labels)) { on <- spec[[labels[[j]][1]]] == labels[[j]][2]
    points(which(on), rep(j, sum(on)), pch = 19); points(which(!on), rep(j, sum(!on)), pch = 19, cex = 0.4, col = COL["grey"]) }
}, width = 8, height = 5.8)
cat(sprintf("%d of %d specifications have a CI above 0\n", sum(spec$lo > 0), nrow(spec)))
spec$above <- spec$lo > 0
counts <- aggregate(above ~ transform + outliers, spec, function(a) c(sum(a), length(a)))
show_table(data.frame(transform = counts$transform, outliers = counts$outliers, CI_above_0 = counts$above[, 1], analyses = counts$above[, 2]))

#' **What you see.** Each column is one complete analysis; the dots below say
#' which choices it used. The same patients give both answers. On the raw scale
#' with no outlier rule, the interval includes 0: three wrong values hide the
#' effect. On the log scale with the outliers removed, it lies above 0.
#'
#' A reader who sees only one of these analyses cannot know that. Steegen et al.
#' (2016) advise running all reasonable analyses and showing how the answer
#' changes; Simonsohn et al. (2020) turned this into the sorted curve above. If
#' the answer depends on one choice, look at that choice: here, plotting the
#' data would show the three wrong values. Fix the outlier rule before you see
#' the result.
#'

#' ### Example 2: How big is the multiverse?
#'
#' **Goal.** Two normalisations, three filters, two [covariate](../../../docs/terms/covariate.md) sets, two
#' transforms and two tests. Compute $S$ (eq. (34.3)).

#+ example_2
options <- c(2, 3, 2, 2, 2)
check(prod(options), 48, what = "S")

#' **What you see.** $S = 48$.
#'
#' **Why.** Choices multiply. Even a modest list gives dozens of
#' analyses; picking the one that "works" after the fact is p-hacking.
#'

#' ## 4. Negative control: does the pipeline find nothing in noise?
#'
#' Shuffle the sample labels and rerun the whole pipeline. Any "discoveries" now
#' are false by construction; a correct pipeline makes about $\alpha$ of them in
#' error-rate terms, and its p-values are uniform.
#'
#' **What this cell does.** 2,000 genes, 6 vs 6 samples, 100 genes truly
#' changed; runs gene-wise [t-tests](../../../docs/terms/t-test.md) + [BH](../../../docs/terms/benjamini-hochberg.md) with the real labels and with shuffled
#' labels. **Output:** p-value [histograms](../../../docs/terms/histogram.md) and discovery counts.

#+ negcontrol
Gq <- 2000; lab <- rep(0:1, each = 6)
E <- matrix(rnorm(Gq * 12), Gq); E[1:100, lab == 1] <- E[1:100, lab == 1] + 2
pipeline <- function(labels) {
  p <- apply(E, 1, function(e) t.test(e[labels == 1], e[labels == 0], var.equal = TRUE)$p.value)
  list(p = p, d = sum(p.adjust(p, "BH") <= 0.05))
}
real <- pipeline(lab); shuf <- pipeline(sample(lab))
show_plot("negative_control", function() {
  par(mfrow = c(1, 2))
  hist(real$p, breaks = 20, col = COL["blue"], border = "white", xlab = "p-value", ylab = "genes", main = sprintf("real labels: %d discoveries", real$d))
  hist(shuf$p, breaks = 20, col = COL["grey"], border = "white", xlab = "p-value", ylab = "genes", main = sprintf("shuffled labels: %d discoveries", shuf$d))
}, width = 10, height = 3.6)

#' **What you see.** Real labels: a spike of small p-values over a flat
#' background. Shuffled labels: a flat histogram and (almost always) zero
#' discoveries. A pipeline that "finds" things after shuffling has a leak or a
#' bug. (A shuffle can by chance keep some true group structure, so run several.)
#'

#' ## 5. Do your 95% intervals cover 95%?
#'
#' Coverage is checked by simulation: generate data with a known mean many times,
#' build the interval, count how often it contains the truth. The Monte Carlo
#' standard error of an estimated coverage $\hat c$ from $B$ simulations is
#' $\sqrt{\hat c(1-\hat c)/B}$.
#'
#' **What this cell does.** For $n = 5, 10, 30$ compares three intervals for a
#' mean: the $z$ interval ($\bar x \pm 1.96\,s/\sqrt n$) and the $t$ interval on
#' normal data, and the $t$ interval on skewed ([log-normal](../../../docs/terms/log-normal-distribution.md)) data; 4,000
#' simulations each. **Output:** a figure with coverage and Monte Carlo error
#' bars.

#+ coverage
B <- 4000
coverage <- function(n_, gen, true_mean, crit) {
  x <- matrix(gen(B * n_), B); m <- rowMeans(x); se <- apply(x, 1, sd) / sqrt(n_)
  mean(abs(m - true_mean) <= crit(n_) * se)
}
cases <- list("z interval, normal data" = list(function(k) rnorm(k), 0, function(n_) 1.96),
              "t interval, normal data" = list(function(k) rnorm(k), 0, function(n_) qt(0.975, n_ - 1)),
              "t interval, log-normal data" = list(function(k) rlnorm(k), exp(0.5), function(n_) qt(0.975, n_ - 1)))
ns <- c(5, 10, 30)
cov <- sapply(cases, function(v) sapply(ns, function(n_) coverage(n_, v[[1]], v[[2]], v[[3]])))
rownames(cov) <- paste("n =", ns)
show_plot("coverage", function() {
  cols <- COL[c("orange", "blue", "red")]
  plot(NA, xlim = c(0.6, 3.4), ylim = c(min(cov) - 0.02, 0.97), xaxt = "n", xlab = "", ylab = "coverage", main = "Nominal 95% is not always 95%")
  axis(1, at = 1:3, labels = rownames(cov)); abline(h = 0.95, lty = 2)
  for (j in 1:3) { x0 <- 1:3 + (j - 2) * 0.2; c0 <- cov[, j]; mc <- 1.96 * sqrt(c0 * (1 - c0) / B)
    points(x0, c0, pch = 19, col = cols[j]); arrows(x0, c0 - mc, x0, c0 + mc, angle = 90, code = 3, length = 0.03, col = cols[j]) }
  legend("bottomright", colnames(cov), col = cols, pch = 19, bty = "n", cex = 0.8)
}, width = 7, height = 4)
show_table(cov)

#' **What you see.** The $z$ interval undercovers at small $n$ (it ignores the
#' uncertainty in $s$); the $t$ interval is right for normal data; with skewed
#' data even the $t$ interval undercovers until $n$ is large. The error bars
#' show the simulation's own uncertainty.
#'

#' ### Example 3: Is 93% coverage a real problem?
#'
#' **Goal.** A simulation with $B = 2000$ runs gives coverage 0.93 for a
#' nominal 95% interval. Compute the Monte Carlo SE at 0.95 and how many SEs
#' below 0.95 the result is.

#+ example_3
B3 <- 2000; c_hat <- 0.93
mcse <- sqrt(0.95 * (1 - 0.95) / B3)
cat(sprintf("MC SE = %.4f;  (0.95 - 0.93) / SE = %.1f\n", mcse, (0.95 - c_hat) / mcse))

#' **What you see.** SE 0.0049; about 4.1 SEs below, so the undercoverage
#' is real.
#'
#' **Why.** Always report the Monte Carlo error of a simulation result;
#' without it you cannot tell a real defect from simulation noise (Topic 40).
#'

#' ## 6. Tests for statistical code, and seeds
#'
#' Analysis code deserves tests like any other software. Useful properties:
#' agreement with a trusted implementation; invariance (shifting both groups
#' does not change $t$); symmetry (swapping groups flips the sign); a known
#' answer on constructed data; and reproducibility with a fixed seed.
#'
#' **What this cell does.** Writes a two-sample $t$ statistic by hand and checks
#' five properties on random inputs. **Output:** five PASS lines.

#+ codetests
my_t <- function(a, b) {
  sp2 <- ((length(a) - 1) * var(a) + (length(b) - 1) * var(b)) / (length(a) + length(b) - 2)
  (mean(a) - mean(b)) / sqrt(sp2 * (1 / length(a) + 1 / length(b)))
}
a <- rnorm(8, 1, 1); b <- rnorm(11, 0, 2)
tests <- c("matches t.test" = isTRUE(all.equal(my_t(a, b), unname(t.test(a, b, var.equal = TRUE)$statistic))),
           "shift invariant" = isTRUE(all.equal(my_t(a + 100, b + 100), my_t(a, b))),
           "swap flips sign" = isTRUE(all.equal(my_t(b, a), -my_t(a, b))),
           "known answer" = my_t(c(1, 2, 3), c(1, 2, 3)) == 0,
           "same seed, same data" = { set.seed(1); u <- rnorm(5); set.seed(1); identical(u, rnorm(5)) })
for (nm in names(tests)) cat(if (tests[[nm]]) "PASS" else "FAIL", "", nm, "\n")

#' **What you see.** All five pass. In a real project these live in a test file
#' that runs automatically (this repository's `tools/run_python_tests.sh` and
#' `tools/run_r_tests.sh`), and the seed, package versions and container image
#' are recorded with the results (Topic 35).
#'

#' ## What to take away
#'
#' 1. Use randomised quantile residuals to check count models.
#' 2. Check influence (dfbeta, leave-one-sample-out) and report it.
#' 3. Show a specification curve over defensible analysis choices.
#' 4. Run negative controls with shuffled labels.
#' 5. Verify coverage and error rates by simulation, with Monte Carlo error.
#' 6. Test your statistical code and fix your seeds and environment.
#'
#' ## Sources
#'
#' - Simonsohn U, Simmons JP, Nelson LD (2020). Specification curve analysis. *Nature Human Behaviour* 4:1208-1214. [doi](https://doi.org/10.1038/s41562-020-0912-z)
#' - Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W (2016). Increasing transparency through a multiverse analysis. *Perspectives on Psychological Science* 11(5):702-712. [doi](https://doi.org/10.1177/1745691616658637)
#'
#' **Next:** [Case study C3 Audit a biomarker classifier](../case_studies/C3_prediction_audit.nb.html).
