#' ---
#' title: "Foundations 3 - Distributions"
#' output: html_notebook
#' ---
#'

#' # Foundations 3: Distributions
#'
#' **Curriculum link:** `stats.md` -> Part 0, §0.5, equations (0.17)-(0.26)
#' ([0.5 Distributions](../../../stats.md#05-distributions))
#' **Assumes:** `F1`, `F2`.
#'
#' **Next:** [F4 Estimates and standard errors](F4_estimates_and_standard_errors.nb.html).
#'
#' ## Where we are
#'
#' In F2 we simulated mouse weights, coin flips and test results, and each
#' time we drew a [histogram](../../../glossary.md#histogram) to see which values came up and how often. The
#' histograms had recognisable shapes: a bell for weights, a skewed hump for
#' expression. Those shapes have formulas. A formula for "which values, and
#' how often" is a **[distribution](../../../glossary.md#distribution)**.
#'
#' Distributions matter because each one belongs to a **mechanism**. Averages
#' of many small effects give a bell. Counting rare [events](../../../glossary.md#event) gives a Poisson.
#' Counting reads from [samples](../../../glossary.md#sample) that genuinely differ gives a negative
#' binomial. Name the mechanism and you usually name the right method.
#'
#' On the code side, a distribution is several things that belong together:
#' its settings (the [mean](../../../glossary.md#mean), the spread), a way to draw random values, its
#' formula, its mean and [variance](../../../glossary.md#variance). Keeping things that belong together in one
#' object, with a label that says what kind of object it is, is what a
#' **class** is for. That is the new piece of R in this notebook.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | probabilities (pmf) and densities (pdf), eq. (0.17) | an object: a list of values and functions with a `class` label |
#' | [normal](../../../glossary.md#normal-distribution), [binomial](../../../glossary.md#binomial-distribution), [Poisson](../../../glossary.md#poisson-distribution), [negative binomial](../../../glossary.md#negative-binomial-distribution), [log-normal](../../../glossary.md#log-normal-distribution) | one parent constructor and several child constructors |
#' | [uniform](../../../glossary.md#uniform-distribution) [p-values](../../../glossary.md#p-value): the flat-histogram check | `stats::dbinom`, `stats::pnorm`, `stats::qt`: R's d/p/q/r functions |
#' | the [t distribution](../../../glossary.md#t-distribution) of a [test statistic](../../../glossary.md#test-statistic) | a p-value histogram function for the library |
#' | skew, the [log transform](../../../glossary.md#log-transform), and the QQ plot | a QQ plot function for the library |

#' ## 0. Setup
#'
#' The usual lines, plus one new one. `course$library("plots")` loads the
#' plots part of the course library, which F2 started. It returns an object
#' we call `plots`; `plots$hist_with_lines` is the histogram function from F2
#' Section 2, now loaded instead of written again, and `plots$PALETTE` the
#' course colours. F4 explains how the library works.

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "stats.md")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")          # course library: plots$hist_with_lines, plots$PALETTE

course$setup("F3_distributions")
set.seed(2)

#' ## 1. What a distribution is
#'
#' A distribution answers one question: *which values does this
#' [variable](../../../glossary.md#variable) take, and how often?* There are
#' two kinds, matching the two kinds of number in F1.
#'
#' - For a **count** (0, 1, 2, ...) the distribution lists a [probability](../../../glossary.md#probability) for
#'   each value. This is the **probability mass function** (pmf), $p(y)$.
#' - For a **measurement** (any value in a range) the probability of hitting
#'   one exact value is zero, so the distribution is a curve, the
#'   **probability density function** (pdf), $f(y)$. Probability is the
#'   *area* under it.
#'
#' In formulas (eq. (0.17)):
#'
#' $$p(y) = P(Y = y) \quad\text{(pmf)}, \qquad P(a \le Y \le b) = \int_a^b f(y)\,dy \quad\text{(pdf)}$$
#'
#' where $Y$ is the [random variable](../../../glossary.md#random-variable),
#' $y$ one of its values, $f$ the density, and $\int_a^b f(y)\,dy$ the area
#' under $f$ between $a$ and $b$.
#'
#' R names its distribution tools with one letter in front of the
#' distribution's name: `d` for the pmf or pdf (`stats::dnorm`), `p` for the
#' cumulative probability $P(Y \le y)$ (`stats::pnorm`), `q` for the
#' [quantile](../../../glossary.md#quantile), its inverse (`stats::qnorm`), and `r` for random draws
#' (`stats::rnorm`).
#'
#' Every distribution in this notebook can do the same four things: draw
#' random values, evaluate its formula, report its mean and report its
#' variance. That shared list is the reason for the objects below.
#'

#+ watch_1
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.17")

#' ## 2. An object: keeping a formula and its tools together
#'
#' An **object** bundles data (here: the [parameters](../../../glossary.md#parameter), such as $\mu$ and
#' $\sigma$) with the functions that use that data (draw values, evaluate the
#' formula). R has several ways to make objects. This course uses the
#' simplest one:
#'
#' - an object is a **list** that holds both values and functions, so
#'   `model$mean` is a number and `model$draw(5)` calls a function;
#' - `class(model) <- "distribution"` sticks a label on it, and
#'   `inherits(model, "distribution")` checks the label.
#'
#' A function made *inside* another function remembers the values around it.
#' In `normal_model(mu, sigma)` below, the inner function `draw` uses `mu` and
#' `sigma`, and keeps using them after `normal_model` has finished. That is
#' how each object carries its own settings.
#'
#' One **parent constructor**, `new_distribution`, builds every distribution
#' object the same way and adds what they all share (the SD). Each **child
#' constructor** (`normal_model`, `binomial_model`, ...) only says what is
#' special about it and hands that to the parent. Functions that should work
#' for every distribution, such as `compare_with_simulation`, take any object
#' with the "distribution" label. In other languages this is called
#' **inheritance**; the Python version of this notebook does the same with
#' Python's `class` keyword.
#'
#' The first child is the normal distribution. Its formula is eq. (0.18):
#'
#' $$f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(y - \mu)^2}{2\sigma^2}\right), \qquad E[Y] = \mu, \quad \operatorname{Var}(Y) = \sigma^2$$
#'
#' where $f(y)$ is the height of the curve at $y$, $\exp(\cdot)$ is
#' $e^{(\cdot)}$, and $\pi \approx 3.1416$. We write
#' $Y \sim \mathcal{N}(\mu, \sigma^2)$, "Y is normally distributed". The
#' `formula` function below is that equation typed out.

#+ distribution_class
# Saved in the course library as biostat/distributions.R
# The parent constructor: every distribution object is built here.
#   name      text used in titles, e.g. "Normal(mu = 100, sigma = 15)"
#   mean, variance   numbers from the distribution's formulas
#   discrete  TRUE for counts, FALSE for measurements
#   draw      function(n): n random values
#   formula   function(values): P(Y = k) for counts, f(y) for measurements
new_distribution <- function(name, mean, variance, discrete, draw, formula) {
  model <- list(name = name, mean = mean, variance = variance, sd = sqrt(variance),
                discrete = discrete, draw = draw, formula = formula)
  class(model) <- "distribution"
  model
}

# A table: the formula's mean and variance next to those of n random draws.
compare_with_simulation <- function(model, n = 200000) {
  stopifnot(inherits(model, "distribution"))
  draws <- model$draw(n)
  data.frame(quantity = c("mean", "variance"),
             formula = c(model$mean, model$variance),
             simulated = c(mean(draws), mean((draws - mean(draws))^2)))
}

# Draw n random values and show them against the formula. Counts: bars of the
# simulated proportions and dots for P(Y = k). Measurements: a density
# histogram and a line for f(y). `values` are where the formula is evaluated.
plot_model <- function(model, n = 200000, values = NULL, col = "#2166ac", xlab = "y") {
  stopifnot(inherits(model, "distribution"))
  draws <- model$draw(n)
  if (is.null(values)) values <- seq(min(draws), max(draws), length.out = 300)
  heights <- model$formula(values)
  if (model$discrete) {
    proportions <- sapply(values, function(k) mean(draws == k))
    graphics::plot(values, proportions, type = "h", lwd = 6,
                   col = grDevices::adjustcolor(col, 0.6),
                   ylim = c(0, max(proportions, heights) * 1.1),
                   main = model$name, xlab = xlab, ylab = "probability")
    graphics::points(values, heights, pch = 19, cex = 0.6, col = "#b2182b")
  } else {
    graphics::hist(draws, breaks = 80, freq = FALSE, border = "white",
                   col = grDevices::adjustcolor(col, 0.5),
                   ylim = c(0, max(heights) * 1.1), main = model$name,
                   xlab = xlab, ylab = "density")
    graphics::lines(values, heights, col = "#b2182b", lwd = 2)
  }
  graphics::legend("topright", bty = "n", cex = 0.8, legend = c("simulated", "formula"),
                   col = c(col, "#b2182b"), lwd = c(6, 2))
  invisible(NULL)
}

# The normal (bell-shaped) distribution with mean mu and SD sigma.
normal_model <- function(mu, sigma) {
  new_distribution(
    name = sprintf("Normal(mu = %g, sigma = %g)", mu, sigma),
    mean = mu, variance = sigma^2, discrete = FALSE,
    draw = function(n) stats::rnorm(n, mu, sigma),
    formula = function(values) {
      distance <- (values - mu) / sigma
      exp(-distance^2 / 2) / (sigma * sqrt(2 * pi))
    })
}

#' Making an object is a function call. Here is IQ, the classic normal
#' variable: mean 100, SD 15.

#+ iq
iq <- normal_model(100, 15)

cat(iq$name, "\n")
cat("class label:", class(iq), "\n")
cat("mean:", iq$mean, " variance:", iq$variance, " SD:", iq$sd, "\n")
cat("five random values:", round(iq$draw(5), 1), "\n")
cat("height of the curve at 100 and at 130:", round(iq$formula(c(100, 130)), 5), "\n")
course$show_table(compare_with_simulation(iq))

#' **What you see.** `iq$sd` exists even though `normal_model` never set it:
#' the parent constructor added it. The simulated mean and variance match the
#' formulas.
#'
#' The famous 68-95-99.7 rule says what share of a normal variable lies
#' within 1, 2 and 3 SDs of the mean. The exact areas come from the
#' **cumulative distribution function** (cdf), $P(Y \le y)$, which is
#' `stats::pnorm`. The area within $k$ SDs is
#' $P(Y \le \mu + k\sigma) - P(Y \le \mu - k\sigma)$.

#+ fig_normal
draws <- iq$draw(200000)
course$show_table(data.frame(
  within = c("1 SD", "2 SD", "3 SD"),
  theory = sapply(1:3, function(k) stats::pnorm(k) - stats::pnorm(-k)),
  simulated = sapply(1:3, function(k) mean(abs(draws - 100) < k * 15))), digits = 4)

course$show_plot("normal", function() {
  plot_model(iq, values = seq(40, 160, length.out = 300))
})

#' **What you see.** The histogram of draws follows the formula's curve, and
#' the 68-95-99.7 rule holds. The normal is everywhere in data analysis, not
#' because measurements are bell-shaped (mostly they are not) but because
#' **averages** are, whatever the raw data look like. That is the central
#' limit theorem, F4's main result.
#'

#+ watch_2
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.18")

#' ## 3. Binomial: how many successes out of $n$ tries
#'
#' The normal describes measurements. The next three distributions describe
#' counts, starting with the simplest kind: out of $n$ independent yes/no
#' trials, each a "yes" with probability $\pi$, how many say yes? This is the
#' F2 coin flip done $n$ times and added up (eq. (0.19)):
#'
#' $$P(Y = k) = \binom{n}{k}\pi^{k}(1 - \pi)^{n - k}, \qquad E[Y] = n\pi, \quad \operatorname{Var}(Y) = n\pi(1 - \pi)$$
#'
#' where $k$ is the number of successes, $\pi$ the success probability (here
#' not 3.14), and $\binom{n}{k} = \frac{n!}{k!(n-k)!}$ the number of ways to
#' choose which $k$ of the trials succeed. Example: responders among 50
#' patients.
#'
#' The second child constructor. This time R evaluates the formula for us:
#' `stats::dbinom(k, n, p)`.

#+ binomial_class
# Saved in the course library as biostat/distributions.R
# Number of successes in `size` independent trials, each with probability p.
binomial_model <- function(size, p) {
  new_distribution(
    name = sprintf("Binomial(n = %g, p = %g)", size, p),
    mean = size * p, variance = size * p * (1 - p), discrete = TRUE,
    draw = function(n) stats::rbinom(n, size, p),
    formula = function(values) stats::dbinom(values, size, p))
}

#+ fig_binomial
responders <- binomial_model(50, 0.3)
course$show_table(compare_with_simulation(responders))

course$show_plot("binomial", function() {
  graphics::par(mfrow = c(1, 2))
  plot_model(responders, values = 0:30, col = plots$PALETTE[["green"]],
             xlab = "responders out of 50")
  p_grid <- seq(0, 1, by = 0.01)
  variances <- sapply(p_grid, function(p) binomial_model(50, p)$variance)
  graphics::plot(p_grid, variances, type = "l", lwd = 2, col = plots$PALETTE[["blue"]],
                 xlab = "success probability pi", ylab = "variance n pi (1 - pi)",
                 main = "Proportions near 0 or 1 vary least")
}, width = 11, height = 3.8)

#' **What you see.** Simulation and formula agree. The right panel makes 101
#' binomial objects, one per $\pi$, and asks each for its variance. The
#' variance peaks at $\pi = 0.5$ and falls to 0 at the extremes: a proportion
#' near 0 or 1 varies less than one near a half. That is why proportions get
#' their own [model](../../../glossary.md#model)
#' ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio),
#' Topic 13) rather than a [t-test](../../../glossary.md#t-test).
#'

#+ watch_3
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.19")

#' ## 4. Poisson: counting events at a constant rate
#'
#' The binomial needs a fixed number of trials. Many biological counts have
#' no such ceiling: reads from a gene, mutations per megabase, cells in a
#' field of view. When events happen independently at a constant average
#' rate, the count follows a Poisson distribution (eq. (0.20)):
#'
#' $$P(Y = k) = \frac{e^{-\lambda}\lambda^{k}}{k!}, \qquad E[Y] = \operatorname{Var}(Y) = \lambda$$
#'
#' where $\lambda$ ("lambda") is the average number of events per window and
#' $k! = k(k-1)\cdots 1$.

#+ poisson_class
# Saved in the course library as biostat/distributions.R
# Counts of independent events at an average rate lambda per window.
poisson_model <- function(lambda) {
  new_distribution(
    name = sprintf("Poisson(lambda = %g)", lambda),
    mean = lambda, variance = lambda, discrete = TRUE,
    draw = function(n) stats::rpois(n, lambda),
    formula = function(values) stats::dpois(values, lambda))
}

#' A loop over three rates builds three Poisson objects. For each we compare
#' the simulated variance with the mean, and draw the formula.

#+ fig_poisson
rates <- c(2, 10, 40)
colours <- plots$PALETTE[c("blue", "orange", "red")]
result <- data.frame()
for (lambda in rates) {
  model <- poisson_model(lambda)
  draws <- model$draw(200000)
  result <- rbind(result, data.frame(distribution = model$name, mean = mean(draws),
                                     variance = stats::var(draws),
                                     variance_over_mean = stats::var(draws) / mean(draws)))
}
course$show_table(result)

course$show_plot("poisson", function() {
  counts <- 0:69
  graphics::plot(NA, xlim = c(0, 69), ylim = c(0, 0.28), xlab = "count k",
                 ylab = "P(Y = k)", main = "Poisson: the spread grows with the mean")
  for (i in 1:3) {
    graphics::lines(counts, poisson_model(rates[i])$formula(counts), type = "o",
                    pch = 19, cex = 0.5, col = colours[i])
  }
  graphics::legend("topright", bty = "n", col = colours, lwd = 1, pch = 19,
                   legend = sprintf("Poisson(lambda = %g)", rates))
})

#' **What you see.** Variance divided by mean is 1 at every $\lambda$. That is
#' the Poisson's signature, and its weakness: once you know the mean, the
#' spread is fixed. As $\lambda$ grows the shape turns symmetric and
#' bell-like.
#'

#+ watch_4
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.20")

#' ## 5. Negative binomial: counts in the real world
#'
#' The Poisson's fixed spread is exactly what fails with biological counts.
#' Mice, patients and cultures genuinely differ, so each sample has its own
#' rate, and the counts vary **more** than a Poisson allows. The extra spread
#' is [overdispersion](../../../glossary.md#overdispersion). The negative
#' binomial (NB) absorbs it with one extra number, the
#' [dispersion](../../../glossary.md#dispersion) $\phi$ (eqs. (0.21)-(0.22)):
#'
#' $$P(Y = k) = \frac{\Gamma(k + r)}{\Gamma(r)\,k!}\left(\frac{r}{r + \mu}\right)^{r}\left(\frac{\mu}{r + \mu}\right)^{k}, \quad r = \frac{1}{\phi}, \qquad \operatorname{Var}(Y) = \mu + \phi\mu^{2}$$
#'
#' where $\mu$ is the mean, $\phi \ge 0$ the dispersion ($\phi = 0$ gives
#' back the Poisson), $r$ the equivalent "size" parameter and $\Gamma$ the
#' gamma function ($\Gamma(r) = (r-1)!$ for whole $r$). The variance has two
#' parts: $\mu$ is counting noise, $\phi\mu^2$ is real variation between
#' samples.
#'
#' The `draw` function below builds NB counts the way nature does, in two
#' steps. First each sample gets its own rate from a
#' [gamma distribution](../../../glossary.md#gamma-distribution) with mean
#' $\mu$ and variance $\phi\mu^2$; then a Poisson count is drawn at that rate.
#' The formula comes from `stats::dnbinom(k, size = r, mu = mu)`, R's name for
#' $r$ being `size`. The object hides that detail: the rest of the course only
#' ever says `negative_binomial_model(mu, phi)`.

#+ nb_class
# Saved in the course library as biostat/distributions.R
# Overdispersed counts: mean mu, variance mu + phi * mu^2 (eq. (0.22)).
negative_binomial_model <- function(mu, phi) {
  new_distribution(
    name = sprintf("NegativeBinomial(mu = %g, phi = %g)", mu, phi),
    mean = mu, variance = mu + phi * mu^2, discrete = TRUE,
    draw = function(n) {
      if (phi == 0) return(stats::rpois(n, mu))
      rate <- stats::rgamma(n, shape = 1 / phi, scale = mu * phi)   # each sample's own rate
      stats::rpois(n, rate)                                        # then counting noise
    },
    formula = function(values) {
      if (phi == 0) return(stats::dpois(values, mu))
      stats::dnbinom(values, size = 1 / phi, mu = mu)
    })
}

#+ fig_negative_binomial
result <- data.frame()
for (phi in c(0, 0.05, 0.2, 0.5)) {
  model <- negative_binomial_model(100, phi)
  draws <- model$draw(200000)
  result <- rbind(result, data.frame(distribution = model$name,
                                     simulated_variance = stats::var(draws),
                                     mu_plus_phi_mu2 = model$variance))
}
course$show_table(result, digits = 1)

course$show_plot("negative_binomial", function() {
  read_counts <- 0:319
  graphics::plot(read_counts, poisson_model(100)$formula(read_counts), type = "l", lwd = 2,
                 col = plots$PALETTE[["grey"]], xlab = "read count", ylab = "probability",
                 main = "Same mean (100), very different spread")
  nb_colours <- plots$PALETTE[c("orange", "red")]
  phis <- c(0.05, 0.3)
  for (i in 1:2) {
    graphics::lines(read_counts, negative_binomial_model(100, phis[i])$formula(read_counts),
                    lwd = 2, col = nb_colours[i])
  }
  graphics::legend("topright", bty = "n", lwd = 2,
                   col = c(plots$PALETTE[["grey"]], nb_colours),
                   legend = c("Poisson(lambda = 100)", sprintf("NB, phi = %g", phis)))
})

#' **What you see.** Every model has mean 100, but with $\phi = 0.2$ the
#' variance is $100 + 0.2 \times 100^2 = 2{,}100$, 21 times the Poisson's.
#' Analysing such data with a Poisson model understates the variance 21-fold,
#' and every p-value inherits the error (Problem 1). This is why RNA-seq tools
#' such as DESeq2 and edgeR are built on the NB (Topic 20).
#'

#+ watch_5
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.21", "0.22")

#' ## 6. Uniform: the p-value check
#'
#' The distributions so far describe things we measure. The next two describe
#' numbers we *compute* from data, starting with the p-value. The
#' [uniform](../../../glossary.md#uniform-distribution) distribution on an
#' interval $[a, b]$ makes every value equally likely (eq. (0.23)):
#'
#' $$f(y) = \frac{1}{b - a} \quad\text{for } a \le y \le b$$
#'
#' where $a$ and $b$ are the ends of the interval. Its key use: when there is
#' no real effect and the test is valid, **p-values are uniform on [0, 1]**,
#' so 5% fall below 0.05, 10% below 0.10, and so on. (F5 explains what a
#' p-value is; here we only look at how a pile of them is spread.)
#'
#' Two functions make this easy to check and will be used throughout the
#' course. `two_group_pvalues` runs many small experiments: each one compares
#' two groups of `n_per_group` values with a t-test,
#' `stats::t.test(a, b, var.equal = TRUE)$p.value`. `pvalue_histogram` draws
#' the p-values with the flat line expected when there is no effect.

#+ simulate_pvalues
# Saved in the course library as biostat/simulate.R
# p-values of n_tests two-sample t-tests, each comparing two groups of
# n_per_group Normal values whose means differ by `effect`.
two_group_pvalues <- function(effect, n_per_group, n_tests, sd = 1) {
  pvalues <- numeric(n_tests)
  for (i in 1:n_tests) {
    group_a <- stats::rnorm(n_per_group, effect, sd)
    group_b <- stats::rnorm(n_per_group, 0, sd)
    pvalues[i] <- stats::t.test(group_a, group_b, var.equal = TRUE)$p.value
  }
  pvalues
}

#+ pvalue_histogram
# Saved in the course library as biostat/plots.R
# Histogram of p-values with the flat line expected if no effect is real.
# Flat: no effects. Flat plus a spike near 0: some real effects. A slope or a
# hump: the test is miscalibrated (see Foundations 3, Problem 3).
pvalue_histogram <- function(pvalues, bins = 20, col = "#2166ac", main = "", ylim = NULL) {
  graphics::hist(pvalues, breaks = seq(0, 1, length.out = bins + 1), col = col,
                 border = "white", main = main, xlab = "p-value", ylab = "tests",
                 ylim = ylim)
  graphics::abline(h = length(pvalues) / bins, lty = 2)
  invisible(NULL)
}

#+ fig_uniform
null_p <- two_group_pvalues(effect = 0, n_per_group = 10, n_tests = 20000)
real_p <- two_group_pvalues(effect = 0.9, n_per_group = 10, n_tests = 20000)

thresholds <- c(0.05, 0.10, 0.50)
course$show_table(data.frame(
  threshold = thresholds,
  fraction_below_no_effect = sapply(thresholds, function(t) mean(null_p < t)),
  fraction_below_real_effect = sapply(thresholds, function(t) mean(real_p < t))))

course$show_plot("uniform_pvalues", function() {
  graphics::par(mfrow = c(1, 2))
  top <- max(graphics::hist(real_p, breaks = seq(0, 1, 0.05), plot = FALSE)$counts)
  pvalue_histogram(null_p, col = plots$PALETTE[["grey"]], main = "No effect: flat (uniform)",
                   ylim = c(0, top))
  pvalue_histogram(real_p, col = plots$PALETTE[["red"]], main = "Real effect: spike near 0",
                   ylim = c(0, top))
}, width = 11, height = 3.8)

#' **What you see.** With no effect every bar sits near the dashed line
#' (1,000 tests per bin), and 5% of p-values are below 0.05, as they should
#' be. With a real effect the histogram piles up near 0. Plotting the
#' histogram of all your p-values is the cheapest check in genomics: if it is
#' not "flat plus a spike", something is wrong (Problem 3, Topic 8).
#'

#+ watch_6
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.23")

#' ## 7. The t distribution: when sigma must be estimated
#'
#' The t-tests above turned each experiment into a number, the
#' [test statistic](../../../glossary.md#test-statistic) $T$, before turning
#' it into a p-value. $T$ has its own distribution (eq. (0.24)):
#'
#' $$T = \frac{\bar{y} - \mu}{s / \sqrt{n}} \ \sim\ t_{n - 1}$$
#'
#' where $\bar y$ is the sample mean, $s$ the sample SD (F4), $n$ the sample
#' size, and $t_{n-1}$ the t distribution with $n - 1$
#' [degrees of freedom](../../../glossary.md#degrees-of-freedom). It is the
#' normal's heavier-tailed cousin: using the estimate $s$ instead of the true
#' $\sigma$ adds doubt, and the doubt shows up as fatter tails.
#'
#' `stats::pt(2, df, lower.tail = FALSE)` is $P(T > 2)$, and
#' `stats::qt(0.975, df)` is the value below which 97.5% of the distribution
#' lies.

#+ fig_t
dfs <- c(2, 5, 10, 30, 1000)
course$show_table(data.frame(
  df = dfs,
  p_abs_t_above_2 = 2 * stats::pt(2, dfs, lower.tail = FALSE),
  p_abs_z_above_2 = 2 * stats::pnorm(2, lower.tail = FALSE),
  cutoff_97.5 = stats::qt(0.975, dfs)), digits = 4)

course$show_plot("t_distribution", function() {
  t_grid <- seq(-5, 5, length.out = 400)
  graphics::plot(t_grid, normal_model(0, 1)$formula(t_grid), type = "l", lwd = 2,
                 xlab = "t", ylab = "density", main = "Few degrees of freedom: fatter tails")
  t_colours <- plots$PALETTE[c("red", "orange", "blue")]
  t_dfs <- c(2, 5, 30)
  for (i in 1:3) {
    graphics::lines(t_grid, stats::dt(t_grid, t_dfs[i]), lwd = 2, col = t_colours[i])
  }
  graphics::legend("topright", bty = "n", lwd = 2, col = c("black", t_colours),
                   legend = c("normal", sprintf("t, df = %d", t_dfs)))
})

#' **What you see.** With 2 df, $|t| > 2$ happens 18% of the time instead of
#' 4.6%, and the 95% cut-off is 4.30 instead of 1.96. Small studies therefore
#' get wider intervals automatically. By df = 30 the difference is small,
#' which is where the "n = 30" folklore comes from.
#'

#+ watch_7
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.24")

#' ## 8. Skew, and why biology uses logs
#'
#' Back to measured values. F2 Problem 3 showed that skewed data break the
#' 68-95 rule. Expression and concentrations are skewed because they vary
#' **multiplicatively**: a treatment doubles expression, it does not add 40
#' units. The logarithm turns multiplication into addition (eqs.
#' (0.25)-(0.26)):
#'
#' $$y' = \log_2(y + c), \qquad \text{median}(Y) = e^{\mu}, \quad E[Y] = e^{\mu + \sigma^2/2} \ \text{ if } \log Y \sim \mathcal{N}(\mu, \sigma^2)$$
#'
#' where $c$ is a small pseudocount added before logging counts that can be
#' 0, and the second pair says that for a
#' [log-normal](../../../glossary.md#log-normal-distribution) variable the
#' mean is larger than the [median](../../../glossary.md#median) by the
#' factor $e^{\sigma^2/2}$.
#'
#' The log-normal constructor reuses `normal_model`: a log-normal value is
#' $e^{x}$ for a normal value $x$, so `draw` asks a normal object for
#' values and exponentiates them. One object using another is common, and it
#' means the normal formula is written in one place only.

#+ lognormal_class
# Saved in the course library as biostat/distributions.R
# A variable whose natural log is Normal(log(median), sigma_log).
log_normal_model <- function(median, sigma_log) {
  log_scale <- normal_model(log(median), sigma_log)
  mean_value <- median * exp(sigma_log^2 / 2)
  new_distribution(
    name = sprintf("LogNormal(median = %g, sigma_log = %g)", median, sigma_log),
    mean = mean_value, variance = (exp(sigma_log^2) - 1) * mean_value^2, discrete = FALSE,
    draw = function(n) exp(log_scale$draw(n)),
    formula = function(values) log_scale$formula(log(values)) / values)
}

#+ fig_log_transform
expression_model <- log_normal_model(median = 50, sigma_log = 1.1)
expression <- expression_model$draw(200000)
log2_expression <- log2(expression)

course$show_table(data.frame(
  scale = c("raw", "log2"),
  mean = c(mean(expression), mean(log2_expression)),
  median = c(stats::median(expression), stats::median(log2_expression)),
  fraction_below_the_mean = c(mean(expression < mean(expression)),
                              mean(log2_expression < mean(log2_expression)))))
cat(sprintf("formula: mean / median = exp(sigma^2 / 2) = %.2f\n", expression_model$mean / 50))

course$show_plot("log_transform", function() {
  graphics::par(mfrow = c(1, 2))
  plots$hist_with_lines(expression[expression < 600], breaks = 80,
                        col = plots$PALETTE[["purple"]],
                        lines = c(mean = mean(expression), median = stats::median(expression)),
                        main = "Raw expression: skewed", xlab = "expression")
  plots$hist_with_lines(log2_expression, breaks = 80, col = plots$PALETTE[["green"]],
                        lines = c(mean = mean(log2_expression),
                                  median = stats::median(log2_expression)),
                        main = "log2(expression): symmetric", xlab = "log2 expression")
}, width = 11, height = 3.8)

#' **What you see.** On the raw scale the mean is about 1.8 times the median
#' ($e^{1.1^2/2}$) and most values lie below it, so "mean +/- SD" would
#' mislead. After $\log_2$ the mean and median coincide and the shape is
#' symmetric. This is why expression is analysed as
#' [log2 fold change](../../../glossary.md#fold-change-and-log-fold-change).
#'

#+ watch_8
# Watch the equations of this section move (videos in animations/rendered/equations/).
course$show_equations("0.25", "0.26")

#' ## 9. Checking a shape: the QQ plot
#'
#' We have now met several shapes. Given real data, how do you check which
#' one fits? Histograms are rough with small samples. A **QQ plot**
#' (quantile-quantile plot) is sharper. Sort your $n$ values; the $i$-th
#' smallest should sit near the point below which a fraction $(i - 0.5)/n$ of
#' the reference distribution lies. Plot your sorted values against those
#' reference points. If the shape fits, the points follow a straight line;
#' curves show how it fails.
#'
#' The function compares data with a normal shape: `stats::qnorm(p)` gives
#' the point below which a fraction `p` of a [standard normal](../../../glossary.md#standard-normal-and-z-score) lies (the
#' **quantile** function, the inverse of the cdf). The reference line goes
#' through the mean with slope equal to the SD. QQ plots return in Topic 3 and
#' in the [GWAS](../../../glossary.md#gwas) module, where they check a whole genome of p-values.

#+ qq_function
# Saved in the course library as biostat/plots.R
# QQ plot of `values` against a normal distribution.
#   x: where the i-th smallest value would sit if the data were normal
#   y: the i-th smallest value. Points on the line: the normal shape fits.
qq_normal <- function(values, col = "#2166ac", main = "Normal QQ plot") {
  values <- sort(values)
  n <- length(values)
  expected <- stats::qnorm(((1:n) - 0.5) / n)
  graphics::plot(expected, values, pch = 19, cex = 0.6,
                 col = grDevices::adjustcolor(col, 0.7),
                 xlab = "normal quantiles", ylab = "sorted data", main = main)
  graphics::abline(a = mean(values), b = stats::sd(values), col = "#b2182b", lwd = 1.5)
  invisible(NULL)
}

#+ fig_qq
small_normal <- normal_model(24, 2)$draw(60)
small_skewed <- log_normal_model(50, 1.1)$draw(60)

course$show_plot("qq_plots", function() {
  graphics::par(mfrow = c(1, 3))
  qq_normal(small_normal, main = "60 normal weights")
  qq_normal(small_skewed, col = plots$PALETTE[["purple"]], main = "60 raw expression values")
  qq_normal(log2(small_skewed), col = plots$PALETTE[["green"]], main = "the same 60, log2")
}, width = 12, height = 3.8)

#' **What you see.** The normal sample lies on its line. The raw expression
#' values bend upwards at the right: the largest values are much larger than
#' a normal shape allows, the signature of right skew. After $\log_2$ they are
#' back on the line. One picture tells you the scale on which to analyse.
#'
#' # Problems
#'
#' ## Problem 1: How wrong is a Poisson test on NB counts?
#'
#' Section 5 showed that overdispersed counts vary far more than a Poisson
#' model allows. What does that do to a test?
#'
#' **Your task.** Two groups of 6 samples have the *same* true mean (100).
#' Test them with a test that assumes Poisson variance, and count how often it
#' says "significant" at 0.05, for several dispersions.
#'
#' **Hints.** `negative_binomial_model(100, phi)$draw(6)` draws one group. The
#' function `poisson_test` below is written for you: it assumes the SE of a
#' difference of means is $\sqrt{\bar a/6 + \bar b/6}$, which is only true when
#' variance equals mean.
#'
#' **What you should see.** About 5% at $\phi = 0$, and far more as $\phi$
#' grows, even though the groups are identical.

#+ problem1
# p-value for a difference in means ASSUMING Poisson variance (variance = mean).
poisson_test <- function(a, b) {
  se <- sqrt(mean(a) / length(a) + mean(b) / length(b))
  z <- abs(mean(a) - mean(b)) / max(se, 1e-9)
  2 * stats::pnorm(z, lower.tail = FALSE)
}

exercise({
  result <- data.frame()
  for (phi in c(0, 0.05, 0.2, 0.5)) {
    model <- negative_binomial_model(100, .___)
    false_positives <- 0
    for (r in 1:2000) {
      a <- model$draw(6)
      b <- model$draw(6)
      false_positives <- false_positives + (poisson_test(a, b) < .___)
    }
    result <- rbind(result, data.frame(dispersion_phi = phi,
                                       false_positive_rate = false_positives / 2000))
  }
  course$show_table(result)
})
## SOLUTION (uncomment to check)
# result <- data.frame()
# for (phi in c(0, 0.05, 0.2, 0.5)) {
#   model <- negative_binomial_model(100, phi)
#   false_positives <- 0
#   for (r in 1:2000) {
#     a <- model$draw(6)
#     b <- model$draw(6)
#     false_positives <- false_positives + (poisson_test(a, b) < 0.05)
#   }
#   result <- rbind(result, data.frame(dispersion_phi = phi,
#                                      false_positive_rate = false_positives / 2000))
# }
# course$show_table(result)

#' **Explanation.** The groups are identical in every row, so every
#' "significant" result is false. With Poisson data the test is right (about
#' 5%). With even modest overdispersion it divides by an SE that is far too
#' small, and the false-positive rate climbs past 50%. This is why DESeq2 and
#' edgeR spend most of their effort estimating the dispersion.
#'
#' ## Problem 2: How fast do averages become normal?
#'
#' Here is a brutally skewed source: a log-normal with $\sigma = 1.8$ on the
#' log scale. Most values are tiny and a few are enormous.
#'
#' Base R has no skewness function, so we write one: the average cubed
#' distance from the mean, divided by the SD cubed. It is 0 for a symmetric
#' shape and positive when the right tail is long.

#+ fig_clt_source
# Skewness: average cubed distance from the mean over the SD cubed.
skewness <- function(values) {
  distance <- values - mean(values)
  mean(distance^3) / mean(distance^2)^1.5
}

source_model <- log_normal_model(median = 1, sigma_log = 1.8)
source_draws <- source_model$draw(100000)

course$show_plot("clt_source", function() {
  plots$hist_with_lines(source_draws[source_draws < 30], breaks = 100,
                        col = plots$PALETTE[["purple"]],
                        main = sprintf("The source: skewness %.0f", skewness(source_draws)),
                        xlab = "value")
}, width = 7, height = 3.2)

#' **Your task.** For each $n$, average $n$ draws 40,000 times and record the
#' [skewness](../../../glossary.md#skewness) of the averages and the fraction
#' within 2 SD of their mean (a normal gives 0.954).
#'
#' **Hints.** `matrix(source_model$draw(40000 * n), ncol = n)` arranges the
#' draws as 40,000 rows of `n`; `rowMeans` averages each row.
#'
#' **What you should see.** Skewness falls towards 0 and the coverage climbs
#' towards 0.954, but slowly: $n = 50$ is still visibly off.

#+ problem2
exercise({
  result <- data.frame()
  for (n in c(1, 2, 5, 15, 50, 200)) {
    draws <- matrix(source_model$draw(40000 * n), ncol = .___)
    averages <- rowMeans(draws)
    z <- (averages - mean(averages)) / stats::sd(averages)
    result <- rbind(result, data.frame(n_averaged = n, skewness = .___,
                                       p_within_2_sd = mean(abs(z) < 2)))
  }
  course$show_table(result)
})
## SOLUTION (uncomment to check)
# result <- data.frame()
# for (n in c(1, 2, 5, 15, 50, 200)) {
#   draws <- matrix(source_model$draw(40000 * n), ncol = n)
#   averages <- rowMeans(draws)
#   z <- (averages - mean(averages)) / stats::sd(averages)
#   result <- rbind(result, data.frame(n_averaged = n, skewness = skewness(averages),
#                                      p_within_2_sd = mean(abs(z) < 2)))
# }
# course$show_table(result)

#' **Explanation.** The [central limit theorem](../../../glossary.md#central-limit-theorem) works: skewness falls steadily.
#' But "$n = 30$ is enough" is folklore, not a theorem: the nastier the
#' source, the larger $n$ must be (Topic 4, eq. (4.6)). When in doubt, use a
#' method that does not rely on the approximation, such as a
#' [permutation test](../../../glossary.md#permutation-test) or the
#' [bootstrap](../../../glossary.md#bootstrap) (Topics 5 and 7).
#'
#' ## Problem 3: Reading p-value histograms
#'
#' Three analyses each produced 10,000 p-values. A has no real effects. B has
#' 20% real effects. C uses a broken test, one that assumes the SD of its
#' [statistic](../../../glossary.md#statistic) is 1 when it is really 1.3. Look first, using the library
#' function from Section 6.

#+ fig_three_histograms
p_a <- stats::runif(10000)
z_b <- c(stats::rnorm(8000, 0, 1), stats::rnorm(2000, 3, 1))
p_b <- 2 * stats::pnorm(abs(z_b), lower.tail = FALSE)
p_c <- 2 * stats::pnorm(abs(stats::rnorm(10000, 0, 1.3)), lower.tail = FALSE)

course$show_plot("three_histograms", function() {
  graphics::par(mfrow = c(1, 3))
  all_p <- list(A = p_a, B = p_b, C = p_c)
  for (name in names(all_p)) {
    pvalue_histogram(all_p[[name]], main = paste("analysis", name), ylim = c(0, 2700))
  }
}, width = 12, height = 3.4)

#' **Your task.** For each analysis compute the fraction of p-values below
#' 0.05 and an [estimate](../../../glossary.md#estimate) of the fraction of
#' true nulls, $\hat\pi_0 = \#\{p > 0.5\} / (0.5 \times 10{,}000)$, the height
#' of the flat part (Topic 8, eq. (8.9)).
#'
#' **What you should see.** A: about 5% below 0.05 and $\hat\pi_0 \approx 1$.
#' B: about 20% extra discoveries and $\hat\pi_0 \approx 0.8$. C: too many
#' small p-values *and* too few near 1: a slope, not "flat plus a spike".

#+ problem3
exercise({
  all_p <- list(A = p_a, B = p_b, C = p_c)
  result <- data.frame()
  for (name in names(all_p)) {
    pvalues <- all_p[[name]]
    result <- rbind(result, data.frame(analysis = name,
                                       fraction_below_0.05 = mean(pvalues < .___),
                                       pi0_estimate = mean(pvalues > 0.5) / .___))
  }
  course$show_table(result)
})
## SOLUTION (uncomment to check)
# all_p <- list(A = p_a, B = p_b, C = p_c)
# result <- data.frame()
# for (name in names(all_p)) {
#   pvalues <- all_p[[name]]
#   result <- rbind(result, data.frame(analysis = name,
#                                      fraction_below_0.05 = mean(pvalues < 0.05),
#                                      pi0_estimate = mean(pvalues > 0.5) / 0.5))
# }
# course$show_table(result)

#' **Explanation.** A is all null: flat. B has real signal: a spike on a flat
#' floor whose height gives $\hat\pi_0 \approx 0.8$. C looks like "lots of
#' discoveries", but the whole histogram slopes: the test's idea of "no
#' effect" is wrong (its SE is too small, as in Problem 1 or in
#' [pseudoreplication](../../../glossary.md#pseudoreplication)). The shape,
#' not the number of small p-values, tells these apart.
#'
#' ## What to take away
#'
#' 1. A distribution says **which values and how often**; each shape belongs
#'    to a mechanism.
#' 2. **Normal**: averages. **Binomial**: successes out of $n$. **Poisson**:
#'    counts with variance = mean. **Negative binomial**: real counts,
#'    variance $\mu + \phi\mu^2$. **Log-normal**: multiplicative, skewed
#'    measurements.
#' 3. Under a true null, valid **p-values are uniform**: always look at the
#'    histogram.
#' 4. The **t distribution** widens intervals when $\sigma$ is estimated from
#'    few data.
#' 5. Skewed, multiplicative quantities belong on the **log scale**; a QQ plot
#'    shows which scale fits.
#' 6. In R: an object is a list of values and functions with a class label; a
#'    parent constructor builds what all objects share, and child constructors
#'    add what is special. The distribution constructors are now in the course
#'    library as `distributions`.
#'
#' **Next:** [F4 Estimates and standard errors](F4_estimates_and_standard_errors.nb.html)
#' uses these distributions to say how precise an estimate is, and shows how
#' the course library is put together.
