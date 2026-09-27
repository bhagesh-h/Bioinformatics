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
#' ## What a distribution is
#'
#' A **[distribution](../../../glossary.md#distribution)** answers: *which values
#' does this [variable](../../../glossary.md#variable) take, and how often?* The [mean](../../../glossary.md#mean) and SD summarise it; the
#' distribution is the whole picture. Each distribution below corresponds to a
#' **mechanism**, and naming the mechanism usually names the right method.
#'
#' For a count, the distribution is a list of probabilities, one per value (a
#' **pmf**); for a measurement it is a curve whose *area* between two values is
#' the [probability](../../../glossary.md#probability) (a **pdf**) (eq. (0.17)):
#'
#' $$p(y) = P(Y = y) \quad\text{(pmf)}, \qquad P(a \le Y \le b) = \int_a^b f(y)\,dy \quad\text{(pdf)}$$
#'
#' where $Y$ is the [random variable](../../../glossary.md#random-variable), $y$ one of its values, $f$ the density, and
#' $\int_a^b f(y)\,dy$ the area under $f$ between $a$ and $b$.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [normal](../../../glossary.md#normal-distribution), [binomial](../../../glossary.md#binomial-distribution), [Poisson](../../../glossary.md#poisson-distribution), [negative binomial](../../../glossary.md#negative-binomial-distribution) | random draws: `rnorm`, `rbinom`, `rpois` |
#' | [uniform](../../../glossary.md#uniform-distribution) [p-values](../../../glossary.md#p-value): the flat-histogram diagnostic | exact probabilities: `dnorm`, `dpois` |
#' | the [t distribution](../../../glossary.md#t-distribution) of a [test statistic](../../../glossary.md#test-statistic) | tail areas: `pt(..., lower.tail = FALSE)` |
#' | skew and the [log transform](../../../glossary.md#log-transform) | overlaying a curve on a [histogram](../../../glossary.md#histogram) |
#'
#' **Where this fits.** F2 gave the rules for single [events](../../../glossary.md#event) and averages. Real
#' measurements vary according to a distribution: normal for many continuous
#' traits, Poisson and negative binomial for counts. The [central limit theorem](../../../glossary.md#central-limit-theorem)
#' here explains why [sample](../../../glossary.md#sample) means behave normally, which F4 uses to build
#' [standard errors](../../../glossary.md#standard-error).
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

course_setup("F3_distributions")
set.seed(2)

#' ## 1. The normal distribution: what averages look like
#'
#' Symmetric, centred on $\mu$, with spread $\sigma$ (eq. (0.18)):
#'
#' $$f(y) = \frac{1}{\sigma\sqrt{2\pi}}\exp\!\left(-\frac{(y - \mu)^2}{2\sigma^2}\right), \qquad E[Y] = \mu, \quad \operatorname{Var}(Y) = \sigma^2$$
#'
#' where $f(y)$ is the height of the curve at $y$, $\exp(\cdot)$ is $e^{(\cdot)}$,
#' and $\pi \approx 3.1416$. We write $Y \sim \mathcal{N}(\mu, \sigma^2)$, "$Y$ is
#' normally distributed".
#'
#' **What this cell does.** Draws 200,000 values from $\mathcal{N}(100, 15^2)$,
#' checks the 68-95-99.7 rule against theory, and draws the histogram with the
#' formula's curve on top.
#' **Output:** a table and a figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `st.norm.pdf(g, 100, 15)` | `dnorm(g, 100, 15)` | the height of the normal curve at the values `g` |
#' | `st.norm.cdf(k) - st.norm.cdf(-k)` | `pnorm(k) - pnorm(-k)` | theoretical area within $k$ SDs |
#' | `ax.hist(x, density=True)` | `hist(x, freq = FALSE)` | a histogram scaled to area 1, so a pdf can be drawn on it |

#+ normal
MU <- 100; SIGMA <- 15
x <- rnorm(200000, MU, SIGMA)
show_table(data.frame(within = c("1 sigma", "2 sigma", "3 sigma"),
                      theory = sapply(1:3, function(k) pnorm(k) - pnorm(-k)),
                      observed = sapply(1:3, function(k) mean(abs(x - MU) < k * SIGMA))), digits = 4)
show_plot("normal", function() {
  hist(x, breaks = 80, freq = FALSE, col = adjustcolor(COL["blue"], 0.5), border = NA,
       main = "Normal(mu = 100, sigma = 15)", xlab = "y", ylab = "density")
  curve(dnorm(x, MU, SIGMA), add = TRUE, col = COL["red"], lwd = 2)
  legend("topright", c("200,000 draws", "formula (0.18)"), fill = c(adjustcolor(COL["blue"], 0.5), NA),
         border = NA, col = c(NA, COL["red"]), lwd = c(NA, 2), bty = "n")
})

#' **What you see.** The histogram follows the formula's curve, and the 68-95-99.7
#' rule holds. The normal is everywhere in [statistics](../../../glossary.md#statistic) not because measurements are
#' bell-shaped (mostly they are not) but because **averages** are, whatever the
#' raw data look like: the central limit theorem (F4).
#'
#' ## 2. Binomial: how many successes out of $n$ tries
#'
#' The number of "yes" results $Y$ in $n$ independent yes/no trials, each with
#' probability $\pi$ (eq. (0.19)):
#'
#' $$P(Y = k) = \binom{n}{k}\pi^{k}(1 - \pi)^{n - k}, \qquad E[Y] = n\pi, \quad \operatorname{Var}(Y) = n\pi(1 - \pi)$$
#'
#' where $k$ is the number of successes, $\pi$ the success probability (here not
#' 3.14), and $\binom{n}{k} = \frac{n!}{k!(n-k)!}$ the number of ways to choose
#' which $k$ trials succeed. Example: responders among 50 patients.
#'
#' **What this cell does.** Draws 200,000 binomial counts with $n = 50$,
#' $\pi = 0.3$, compares mean and [variance](../../../glossary.md#variance) with the formulas, and shows how the
#' variance $n\pi(1-\pi)$ depends on $\pi$.
#' **Output:** a table and a two-panel figure.

#+ binomial
n_trials <- 50; p_success <- 0.30
b <- rbinom(200000, n_trials, p_success)
show_table(data.frame(quantity = c("mean  n*pi", "variance  n*pi*(1-pi)"),
                      formula = c(n_trials * p_success, n_trials * p_success * (1 - p_success)),
                      simulated = c(mean(b), var(b))))
show_plot("binomial", function() {
  par(mfrow = c(1, 2))
  k <- 0:30
  barplot(tabulate(b + 1, 51)[k + 1] / length(b), names.arg = k, col = adjustcolor(COL["green"], 0.7),
          border = NA, xlab = "responders out of 50", ylab = "probability",
          main = "Binomial(n = 50, pi = 0.3)")
  points((k + 0.5) * 1.2, dbinom(k, n_trials, p_success), pch = 19, col = COL["red"], cex = 0.7)
  pp <- seq(0, 1, 0.01)
  plot(pp, n_trials * pp * (1 - pp), type = "l", lwd = 2, col = COL["blue"],
       xlab = "success probability pi", ylab = "variance n pi (1 - pi)",
       main = "Proportions near 0 or 1 vary least")
}, width = 11, height = 3.6)

#' **What you see.** Simulation and formula agree. The variance peaks at
#' $\pi = 0.5$ and falls to 0 at the extremes: a proportion near 0 or 1 is less
#' variable than one near a half, which is why proportions get their own [model](../../../glossary.md#model)
#' ([logistic regression](../../../glossary.md#logistic-regression-and-odds-ratio), Topic 13) rather than a [t-test](../../../glossary.md#t-test).
#'
#' ## 3. Poisson: counting events at a constant rate
#'
#' Events that happen independently at a constant rate (reads from a gene in
#' repeated sequencing of one library, mutations per megabase) (eq. (0.20)):
#'
#' $$P(Y = k) = \frac{e^{-\lambda}\lambda^{k}}{k!}, \qquad E[Y] = \operatorname{Var}(Y) = \lambda$$
#'
#' where $\lambda$ ("lambda") is the average number of events per window and
#' $k! = k(k-1)\cdots 1$.
#'
#' **What this cell does.** For $\lambda$ = 2, 10 and 100 it draws 200,000 counts,
#' prints mean, variance and their ratio, and plots the three shapes.
#' **Output:** a table and a figure.

#+ poisson
res <- data.frame()
for (lam in c(2, 10, 40)) {
  po <- rpois(200000, lam)
  res <- rbind(res, data.frame(lambda = lam, mean = mean(po), variance = var(po),
                               variance_over_mean = var(po) / mean(po)))
}
show_table(res)
show_plot("poisson", function() {
  kk <- 0:69
  plot(kk, dpois(kk, 2), type = "b", pch = 19, cex = 0.5, col = COL["blue"], ylim = c(0, 0.28),
       xlab = "count k", ylab = "P(Y = k)", main = "Poisson: the spread grows with the mean")
  lines(kk, dpois(kk, 10), type = "b", pch = 19, cex = 0.5, col = COL["orange"])
  lines(kk, dpois(kk, 40), type = "b", pch = 19, cex = 0.5, col = COL["red"])
  legend("topright", paste("lambda =", c(2, 10, 40)), col = COL[c("blue", "orange", "red")],
         lwd = 2, bty = "n")
})

#' **What you see.** Variance / mean is 1 at every $\lambda$: that is the
#' Poisson's signature and its weakness, because telling you the mean also fixes
#' the spread. As $\lambda$ grows the shape becomes symmetric and bell-like.
#'
#' ## 4. Negative binomial: counts in the real world
#'
#' Real biological counts are almost always **more** variable than Poisson,
#' because mice, patients and cultures genuinely differ: each sample has its own
#' rate $\Lambda$. The extra spread is
#' [overdispersion](../../../glossary.md#overdispersion), and the negative
#' binomial (NB) absorbs it with one extra number, the
#' [dispersion](../../../glossary.md#dispersion) $\phi$ (eqs. (0.21)-(0.22)):
#'
#' $$P(Y = k) = \frac{\Gamma(k + r)}{\Gamma(r)\,k!}\left(\frac{r}{r + \mu}\right)^{r}\left(\frac{\mu}{r + \mu}\right)^{k}, \quad r = \frac{1}{\phi}, \qquad \operatorname{Var}(Y) = \mu + \phi\mu^{2}$$
#'
#' where $\mu$ is the mean, $\phi \ge 0$ the dispersion ($\phi = 0$ gives back the
#' Poisson), $r$ the equivalent "size" [parameter](../../../glossary.md#parameter) and $\Gamma$ the gamma function
#' ($\Gamma(r) = (r-1)!$ for whole $r$). The variance has two parts: $\mu$ is
#' counting noise, $\phi\mu^2$ is biological variation between samples.
#'
#' **What this cell does.** Builds NB counts the way nature does: first a random
#' rate per sample from a [gamma distribution](../../../glossary.md#gamma-distribution) with mean 100 and variance
#' $\phi \cdot 100^2$, then a Poisson count from that rate. It compares the
#' simulated variance with $\mu + \phi\mu^2$ and plots the pmfs.
#' **Output:** a table and a figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `rng.gamma(1/phi, mu*phi, n)` | `rgamma(n, shape = 1/phi, scale = mu*phi)` | `n` random rates with mean `mu` and variance `phi*mu^2` |
#' | `rng.poisson(rate)` | `rpois(n, rate)` | one Poisson count for each rate |
#' | `st.nbinom.pmf(k, 1/phi, 1/(1+phi*mu))` | `dnbinom(k, size = 1/phi, mu = mu)` | the NB formula (Python's second argument is $r/(r+\mu)$) |

#+ negbin
MEAN <- 100
res <- data.frame(model = "Poisson", phi = 0, simulated_variance = var(rpois(200000, MEAN)),
                  formula = MEAN)
for (phi in c(0.05, 0.2, 0.5)) {
  rate <- rgamma(200000, shape = 1 / phi, scale = MEAN * phi)   # step 1: each sample's own rate
  nb <- rpois(200000, rate)                                     # step 2: counting noise
  res <- rbind(res, data.frame(model = "negative binomial", phi = phi,
                               simulated_variance = var(nb), formula = MEAN + phi * MEAN^2))
}
show_table(res, digits = 1)
show_plot("negative_binomial", function() {
  g <- 0:319
  plot(g, dpois(g, MEAN), type = "l", lwd = 2, col = "grey40", xlab = "read count",
       ylab = "probability", main = "Same mean (100), very different spread")
  lines(g, dnbinom(g, size = 1 / 0.05, mu = MEAN), lwd = 2, col = COL["orange"])
  lines(g, dnbinom(g, size = 1 / 0.3, mu = MEAN), lwd = 2, col = COL["red"])
  legend("topright", c("Poisson", "NB, phi = 0.05", "NB, phi = 0.3"),
         col = c("grey40", COL[c("orange", "red")]), lwd = 2, bty = "n")
})

#' **What you see.** All models have mean 100, but with $\phi = 0.2$ the variance
#' is $100 + 0.2 \times 100^2 = 2{,}100$, 21 times the Poisson's. Analysing such
#' data with a Poisson model understates the variance 21-fold, and every p-value
#' inherits the error. This is why RNA-seq uses DESeq2 or edgeR (Topic 20).
#'
#' ## 5. Uniform: the p-value diagnostic
#'
#' On an interval $[a, b]$ every value is equally likely (eq. (0.23)):
#'
#' $$f(y) = \frac{1}{b - a} \quad\text{for } a \le y \le b$$
#'
#' where $a$ and $b$ are the ends of the interval. Its key use: when the null
#' hypothesis is true and the test is valid, **p-values are uniform on [0, 1]**,
#' so 5% fall below 0.05, 10% below 0.10, and so on.
#'
#' **What this cell does.** Runs 20,000 two-sample t-tests (10 vs 10) on data with
#' no real difference, and another 20,000 with a real difference of 0.9 SD, then
#' plots both p-value histograms.
#' **Output:** a table and a figure.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `st.ttest_ind(a, b).pvalue` | `t.test(a, b, var.equal = TRUE)$p.value` | p-value of a two-sample t-test |

#+ uniform
null_p <- replicate(20000, t.test(rnorm(10), rnorm(10), var.equal = TRUE)$p.value)
real_p <- replicate(20000, t.test(rnorm(10, 0.9), rnorm(10), var.equal = TRUE)$p.value)
show_table(data.frame(threshold = c(0.05, 0.10, 0.50),
                      below_no_effect = sapply(c(0.05, 0.1, 0.5), function(t) mean(null_p < t)),
                      below_real_effect = sapply(c(0.05, 0.1, 0.5), function(t) mean(real_p < t))))
show_plot("uniform_pvalues", function() {
  par(mfrow = c(1, 2))
  hist(null_p, breaks = seq(0, 1, 0.05), col = "grey60", border = "white", ylim = c(0, 9000),
       main = "No effect: flat (uniform)", xlab = "p-value", ylab = "tests (of 20,000)")
  abline(h = 1000, lty = 2)
  hist(real_p, breaks = seq(0, 1, 0.05), col = COL["red"], border = "white", ylim = c(0, 9000),
       main = "Real effect: spike near 0", xlab = "p-value", ylab = "")
  abline(h = 1000, lty = 2)
}, width = 11, height = 3.6)

#' **What you see.** Under no effect every bar sits near the dashed line (1,000
#' tests per bin of width 0.05), and 5% of p-values are below 0.05, as they
#' should be. With a real effect the histogram piles up near 0. Plotting the
#' histogram of all your p-values is the cheapest diagnostic in genomics: if it
#' is not flat plus a spike, something is wrong (Topic 8).
#'
#' ## 6. The t distribution: when sigma must be estimated
#'
#' The t, [chi-squared](../../../glossary.md#chi-square-distribution) and [F distributions](../../../glossary.md#f-distribution) describe numbers you **compute**, not
#' things you measure. The one you meet most (eq. (0.24)):
#'
#' $$T = \frac{\bar{y} - \mu}{s / \sqrt{n}} \ \sim\ t_{n - 1}$$
#'
#' where $\bar y$ is the sample mean, $s$ the sample SD (F4), $n$ the sample size,
#' and $t_{n-1}$ the t distribution with $n - 1$
#' [degrees of freedom](../../../glossary.md#degrees-of-freedom). It is the normal's
#' heavier-tailed cousin: using $s$ instead of the true $\sigma$ adds doubt.
#'
#' **What this cell does.** Computes $P(|T| > 2)$ for several degrees of freedom
#' next to the normal value, and plots the densities.
#' **Output:** a table and a figure.

#+ tdist
dfs <- c(2, 5, 10, 30, 1000)
show_table(data.frame(df = dfs, P_abs_t_gt_2 = 2 * pt(2, dfs, lower.tail = FALSE),
                      P_abs_z_gt_2 = 2 * pnorm(2, lower.tail = FALSE),
                      cutoff_97.5 = qt(0.975, dfs)), digits = 4)
show_plot("t_distribution", function() {
  curve(dnorm(x), -5, 5, lwd = 2, xlab = "t", ylab = "density", main = "Few degrees of freedom: fatter tails")
  curve(dt(x, 2), add = TRUE, lwd = 2, col = COL["red"])
  curve(dt(x, 5), add = TRUE, lwd = 2, col = COL["orange"])
  curve(dt(x, 30), add = TRUE, lwd = 2, col = COL["blue"])
  legend("topright", c("normal", "t, df = 2", "t, df = 5", "t, df = 30"),
         col = c("black", COL[c("red", "orange", "blue")]), lwd = 2, bty = "n")
})

#' **What you see.** With 2 df, $|t| > 2$ happens 18% of the time instead of 4.6%,
#' and the 95% cut-off is 4.30 instead of 1.96. Small studies therefore get wider
#' intervals automatically. By df = 30 the difference is small (the origin of the
#' "n = 30" folklore).
#'
#' ## 7. Skew, and why biology uses logs
#'
#' Expression and concentrations vary **multiplicatively** (a treatment doubles
#' expression; it does not add 40 units), which makes them right-skewed. The log
#' turns multiplication into addition (eqs. (0.25)-(0.26)):
#'
#' $$y' = \log_2(y + c), \qquad \text{median}(Y) = e^{\mu}, \quad E[Y] = e^{\mu + \sigma^2/2} \ \text{ if } \log Y \sim \mathcal{N}(\mu, \sigma^2)$$
#'
#' where $c$ is a small pseudocount added before logging counts that can be 0,
#' and the second pair says that for a
#' [log-normal](../../../glossary.md#log-normal-distribution) variable the mean is
#' larger than the [median](../../../glossary.md#median) by the factor $e^{\sigma^2/2}$.
#'
#' **What this cell does.** Draws 200,000 log-normal "expression" values (median
#' 50), compares mean and median before and after $\log_2$, and plots both.
#' **Output:** a table and a two-panel figure.

#+ logs
expr <- rlnorm(200000, log(50), 1.1)
le <- log2(expr)
show_table(data.frame(scale = c("raw", "log2"), mean = c(mean(expr), mean(le)),
                      median = c(median(expr), median(le)),
                      below_mean = c(mean(expr < mean(expr)), mean(le < mean(le)))))
show_plot("log_transform", function() {
  par(mfrow = c(1, 2))
  hist(expr[expr < 600], breaks = 80, col = COL["purple"], border = NA,
       main = "Raw expression: skewed", xlab = "expression", ylab = "count")
  abline(v = mean(expr), col = COL["red"], lwd = 2); abline(v = median(expr), col = COL["orange"], lwd = 2, lty = 2)
  legend("topright", c("mean", "median"), col = COL[c("red", "orange")], lty = c(1, 2), lwd = 2, bty = "n")
  hist(le, breaks = 80, col = COL["green"], border = NA, main = "log2(expression): symmetric",
       xlab = "log2 expression", ylab = "count")
  abline(v = mean(le), col = COL["red"], lwd = 2); abline(v = median(le), col = COL["orange"], lwd = 2, lty = 2)
}, width = 11, height = 3.6)

#' **What you see.** Raw: the mean is about 1.8 times the median ($e^{1.1^2/2}$)
#' and most values lie below it, so "mean +/- SD" would mislead. After $\log_2$ the
#' mean and median coincide and the shape is symmetric. This is why expression is
#' analysed as [log2 fold change](../../../glossary.md#fold-change-and-log-fold-change).
#'
#' # Problems
#'
#' ## Problem 1: How wrong is a Poisson test on NB counts?
#'
#' Section 4 showed that overdispersed counts have far more variance than a
#' Poisson model allows. What does that do to a test?
#'
#' **Your task.** Two groups of 6 samples with the *same* true mean (100). Test
#' them with a test that assumes Poisson variance, and count how often it says
#' "significant" at 0.05 for several dispersions.
#'
#' **Hints.** NB counts for one group are
#' `rpois(6, rgamma(6, shape = 1/phi, scale = 100*phi))`.
#' The Poisson SE of a difference of means is $\sqrt{\bar a/6 + \bar b/6}$.
#'
#' **What you should see.** About 5% at $\phi = 0$, and far more as $\phi$ grows,
#' even though the groups are identical.

#+ problem1
poisson_test <- function(a, b) {
  # p-value for a difference in means ASSUMING Poisson variance (variance = mean)
  se <- sqrt(mean(a) / length(a) + mean(b) / length(b))
  2 * pnorm(abs(mean(a) - mean(b)) / max(se, 1e-9), lower.tail = FALSE)
}
exercise({
  res <- data.frame()
  for (phi in c(0, 0.05, 0.2, 0.5)) {
    hits <- 0
    for (r in 1:2000) {
      if (phi == 0) { a <- rpois(6, 100); b <- rpois(6, 100) } else {
        a <- rpois(6, rgamma(6, shape = 1 / phi, scale = 100 * phi))
        b <- rpois(6, rgamma(6, shape = 1 / phi, scale = .___))
      }
      hits <- hits + (poisson_test(a, b) < .___)
    }
    res <- rbind(res, data.frame(phi = phi, false_positive_rate = hits / 2000))
  }
  show_table(res)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (phi in c(0, 0.05, 0.2, 0.5)) {
#   hits <- 0
#   for (r in 1:2000) {
#     if (phi == 0) { a <- rpois(6, 100); b <- rpois(6, 100) } else {
#       a <- rpois(6, rgamma(6, shape = 1 / phi, scale = 100 * phi))
#       b <- rpois(6, rgamma(6, shape = 1 / phi, scale = 100 * phi))
#     }
#     hits <- hits + (poisson_test(a, b) < 0.05)
#   }
#   res <- rbind(res, data.frame(phi = phi, false_positive_rate = hits / 2000))
# }
# show_table(res)

#' **Explanation.** The groups are identical in every row, so every "significant"
#' result is false. With Poisson data the test is right (about 5%); with even
#' modest overdispersion it divides by an SE that is far too small, and the false
#' positive rate climbs past 50%. This is why DESeq2 and edgeR spend most of their
#' effort estimating the dispersion.
#'
#' ## Problem 2: How fast do averages become normal?
#'
#' A brutally skewed source (log-normal with $\sigma = 1.8$): most values tiny, a
#' few enormous.
#'
#' **What this cell does.** Draws 100,000 values from a very skewed log-normal
#' distribution (the [population](../../../glossary.md#population) the next cells average over) and shows its
#' histogram with its skewness. **Output:** a figure.

#+ problem2_setup
src <- rlnorm(100000, 0, 1.8)
skew <- function(v) mean((v - mean(v))^3) / sd(v)^3      # skewness: 0 = symmetric
show_plot("clt_source", function() {
  hist(src[src < 30], breaks = 100, col = COL["purple"], border = NA,
       main = sprintf("The source: skewness %.0f", skew(src)), xlab = "value", ylab = "count")
}, width = 7, height = 3.2)

#' **Your task.** For each $n$, average $n$ draws 40,000 times and record the
#' [skewness](../../../glossary.md#skewness) of the averages and the fraction
#' within 2 SD of their mean (a normal gives 0.954).
#'
#' **Hints.** 40,000 averages of $n$ values:
#' `rowMeans(matrix(rlnorm(40000 * n, 0, 1.8), ncol = n))`.
#' Skewness: `skew(m)`.
#'
#' **What you should see.** Skewness falls toward 0 and the coverage climbs
#' toward 0.954, but slowly: $n = 50$ is still visibly off.

#+ problem2
exercise({
  res <- data.frame()
  for (n in c(1, 2, 5, 15, 50, 200)) {
    m <- rowMeans(matrix(rlnorm(40000 * n, 0, 1.8), ncol = .___))
    z <- (m - mean(m)) / sd(m)
    res <- rbind(res, data.frame(n_averaged = n, skewness = .___, P_within_2SD = mean(abs(z) < 2)))
  }
  show_table(res)
})
## SOLUTION (uncomment to check)
# res <- data.frame()
# for (n in c(1, 2, 5, 15, 50, 200)) {
#   m <- rowMeans(matrix(rlnorm(40000 * n, 0, 1.8), ncol = n))
#   z <- (m - mean(m)) / sd(m)
#   res <- rbind(res, data.frame(n_averaged = n, skewness = skew(m), P_within_2SD = mean(abs(z) < 2)))
# }
# show_table(res)

#' **Explanation.** The central limit theorem works: skewness falls steadily. But
#' "$n = 30$ is enough" is folklore, not a theorem: the nastier the source, the
#' larger $n$ must be (Topic 4, eq. (4.6)). When in doubt use a method that does
#' not rely on the approximation, such as a [permutation test](../../../glossary.md#permutation-test) or [bootstrap](../../../glossary.md#bootstrap)
#' (Topics 5 and 7).
#'
#' ## Problem 3: Reading p-value histograms
#'
#' Three analyses each produced 10,000 p-values. One has no real effects, one has
#' 20% real effects, and one uses a broken test. Look first:
#'
#' **What this cell does.** Generates p-values from three analyses of 10,000
#' tests each: A with every [null hypothesis](../../../glossary.md#null-and-alternative-hypothesis) true; B with 20% real effects; C
#' with a test that assumes the null SD is 1 when it is really 1.3. Plots their
#' histograms against the flat line expected for true nulls (500 per bin).
#' **Output:** a three-panel figure.

#+ problem3_setup
pA <- runif(10000)
pB <- 2 * pnorm(abs(c(rnorm(8000), rnorm(2000, 3))), lower.tail = FALSE)
pC <- 2 * pnorm(abs(rnorm(10000, 0, 1.3)), lower.tail = FALSE)   # the null SD is really 1.3, not 1
show_plot("three_histograms", function() {
  par(mfrow = c(1, 3))
  for (k in 1:3) {
    p <- list(pA, pB, pC)[[k]]
    hist(p, breaks = seq(0, 1, 0.05), col = COL["blue"], border = "white", ylim = c(0, 2500),
         main = paste("analysis", LETTERS[k]), xlab = "p-value", ylab = "count")
    abline(h = 500, lty = 2)
  }
}, width = 12, height = 3.2)

#' **Your task.** For each analysis compute the fraction of p-values below 0.05
#' and an [estimate](../../../glossary.md#estimate) of the fraction of true nulls,
#' $\hat\pi_0 = \#\{p > 0.5\} / (0.5 \times 10{,}000)$ (the height of the flat
#' part; Topic 8, eq. (8.9)).
#'
#' **What you should see.** A: about 5% below 0.05 and $\hat\pi_0 \approx 1$. B:
#' about 20% extra discoveries and $\hat\pi_0 \approx 0.8$. C: too many small
#' p-values *and* a deficit near 1: a hill, not flat plus a spike.

#+ problem3
exercise({
  ps <- list(A = pA, B = pB, C = pC)
  show_table(data.frame(analysis = names(ps),
                        below_0.05 = sapply(ps, function(p) mean(p < .___)),
                        pi0_estimate = sapply(ps, function(p) mean(p > 0.5) / .___)))
})
## SOLUTION (uncomment to check)
# ps <- list(A = pA, B = pB, C = pC)
# show_table(data.frame(analysis = names(ps),
#                       below_0.05 = sapply(ps, function(p) mean(p < 0.05)),
#                       pi0_estimate = sapply(ps, function(p) mean(p > 0.5) / 0.5)))

#' **Explanation.** A is all null: flat. B has real signal: a spike on a flat
#' floor whose height gives $\hat\pi_0 \approx 0.8$. C looks like "lots of
#' discoveries" but the whole histogram slopes: the test's null distribution is
#' wrong (its SE is too small, as in problem 1 or in [pseudoreplication](../../../glossary.md#pseudoreplication)). The
#' shape, not the number of small p-values, tells these apart.
#'
#' ## What to take away
#'
#' 1. A distribution is **which values and how often**; each shape has a
#'    mechanism.
#' 2. **Normal**: averages. **Binomial**: successes out of $n$. **Poisson**:
#'    counts with variance = mean. **Negative binomial**: real counts, variance
#'    $\mu + \phi\mu^2$.
#' 3. Under a true null, valid **p-values are uniform**: check the histogram.
#' 4. The **t distribution** widens intervals when $\sigma$ is estimated from few
#'    data.
#' 5. Multiplicative, skewed quantities belong on the **log scale**.
#'
#' **Next:** [F4 Estimates and standard errors](F4_estimates_and_standard_errors.nb.html).
