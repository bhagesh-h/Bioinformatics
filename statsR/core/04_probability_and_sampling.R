#' ---
#' title: "Module 04 - Probability models and [sampling distributions](../../../glossary.md#sampling-distribution)"
#' output: html_notebook
#' ---
#'

#' # Module 04: Probability models and sampling distributions
#'
#' **Curriculum link:** `stats.md` -> Topic 4, equations (4.1)-(4.12)
#' ([Topic 4](../../../stats.md#topic-4-probability-models-and-sampling-distributions))
#' **Assumes:** `F2`-`F4`, `03`.
#'
#' **Next:** [Module 05 Estimation and intervals](05_estimation_and_intervals.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [variance](../../../glossary.md#variance) algebra and why pairing works, eqs. (4.1)-(4.3) | correlated random numbers |
#' | the law of total variance, eq. (4.4) | group means and variances |
#' | how fast the [CLT](../../../glossary.md#central-limit-theorem) works, eqs. (4.5)-(4.6) | |
#' | [NB](../../../glossary.md#negative-binomial-distribution) as a gamma-Poisson mixture, eqs. (4.7)-(4.9) | `rgamma`, `rpois` |
#' | [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood), score, Fisher information, eqs. (4.10)-(4.11) | maximising a function numerically |
#' | the +1 in [permutation](../../../glossary.md#permutation-test) [p-values](../../../glossary.md#p-value), eq. (4.12) | |
#'
#' **Where this fits.** Exploratory plots (Module 03) showed [skewed](../../../glossary.md#skewness) values and
#' counts whose variance grows with the mean. This module gives the probability
#' models behind them ([binomial](../../../glossary.md#binomial-distribution), [Poisson](../../../glossary.md#poisson-distribution), negative binomial, normal) and the
#' idea of sampling, the bridge to estimation in Module 05.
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

course_setup("04_probability_and_sampling")
set.seed(4)

#' ## 1. Variance algebra: why pairing works
#'
#' (eqs. (4.1)-(4.3)):
#'
#' $$\operatorname{Var}(aX + bY) = a^2\operatorname{Var}(X) + b^2\operatorname{Var}(Y) + 2ab\operatorname{Cov}(X,Y), \qquad \operatorname{Var}(Y_{\text{post}} - Y_{\text{pre}}) = 2\sigma^2(1 - r)$$
#'
#' where $a, b$ are constants, and in the second formula each mouse is measured
#' before and after with SD $\sigma$ each time and [correlation](../../../glossary.md#correlation) $r$ between its two
#' measurements. Taking $a = 1$, $b = -1$ gives the variance of a difference.
#'
#' **What this cell does.** Simulates 100,000 mice measured twice with $\sigma = 2$
#' and a within-mouse correlation $r$ (by giving each mouse a stable level plus
#' noise), and compares the variance of the difference with $2\sigma^2(1-r)$ for
#' several $r$. **Output:** a table and a figure.

#+ pairing
pairing <- data.frame()
for (r in c(0, 0.3, 0.6, 0.9)) {
  level <- rnorm(100000, 0, sqrt(r) * 2)                        # shared mouse level
  pre <- level + rnorm(100000, 0, sqrt(1 - r) * 2); post <- level + rnorm(100000, 0, sqrt(1 - r) * 2)
  pairing <- rbind(pairing, data.frame(r = r, observed_corr = cor(pre, post), var_diff = var(post - pre),
                                       formula = 2 * 4 * (1 - r)))
}
show_table(pairing)
show_plot("pairing", function() {
  plot(pairing$r, pairing$var_diff, pch = 19, cex = 1.5, col = COL["red"], xlim = c(0, 1), ylim = c(0, 9),
       xlab = "within-mouse correlation r", ylab = "variance of the difference", main = "Pairing removes the shared mouse level")
  curve(8 * (1 - x), add = TRUE, col = COL["blue"], lwd = 2); abline(h = 8, lty = 2, col = "grey40")
  legend("bottomleft", c("simulated", "2 sigma^2 (1 - r)", "two independent groups"), col = c(COL["red"], COL["blue"], "grey40"),
         pch = c(19, NA, NA), lty = c(NA, 1, 2), bty = "n")
}, width = 6.5, height = 3.6)

#' **What you see.** At $r = 0.9$ the difference has one fifth the variance of a
#' comparison between independent groups: pairing cancels the part of the
#' variation each mouse carries into both measurements.
#'
#' ## 2. The law of total variance
#'
#' (eq. (4.4)):
#'
#' $$\operatorname{Var}(Y) = \underbrace{\mathbb{E}\big[\operatorname{Var}(Y \mid Z)\big]}_{\text{within-group}} + \underbrace{\operatorname{Var}\big(\mathbb{E}[Y \mid Z]\big)}_{\text{between-group}}$$
#'
#' where $Z$ is a grouping (donor), $\operatorname{Var}(Y \mid Z)$ the variance
#' inside one group and $\mathbb{E}[Y \mid Z]$ the group mean.
#'
#' **What this cell does.** 50 donors x 400 cells with between-donor SD 1.5 and
#' within SD 1; it computes both parts and their sum. **Output:** a table and a
#' figure of the donor means and spreads.

#+ totalvar
don <- rnorm(50, 0, 1.5)
cells <- don + matrix(rnorm(50 * 400), nrow = 50)
within <- mean(apply(cells, 1, var)); between <- var(rowMeans(cells))
show_table(data.frame(part = c("within-donor E[Var(Y|Z)]", "between-donor Var(E[Y|Z])", "sum", "total Var(Y)"),
                      value = c(within, between, within + between, var(as.vector(cells)))))
show_plot("total_variance", function() {
  o <- order(rowMeans(cells)); m <- rowMeans(cells)[o]; s <- apply(cells, 1, sd)[o]
  plot(1:50, m, pch = 19, col = COL["blue"], ylim = range(c(m - s, m + s)), xlab = "donor (sorted by mean)",
       ylab = "cell values: mean +/- SD", main = "Between-donor spread (dots) + within-donor spread (bars)")
  arrows(1:50, m - s, 1:50, m + s, angle = 90, code = 3, length = 0.02, col = adjustcolor(COL["blue"], 0.6))
})

#' **What you see.** Within about 1, between about 2.25, sum about 3.25 = total.
#' Every variance component in a [mixed model](../../../glossary.md#mixed-model) (Topic 14) and the NB variance below
#' is this identity.
#'
#' ## 3. How fast does the CLT work?
#'
#' (eqs. (4.5)-(4.6)):
#'
#' $$\sqrt{n}\,\frac{\bar{Y}_n - \mu}{\sigma} \stackrel{d}{\to} \mathcal{N}(0,1), \qquad \sup_t \Big|\Pr\Big(\tfrac{\sqrt n(\bar Y_n - \mu)}{\sigma} \le t\Big) - \Phi(t)\Big| \le \frac{C\,\mathbb{E}|Y - \mu|^3}{\sigma^3\sqrt{n}}$$
#'
#' where $\Phi$ is the [standard normal](../../../glossary.md#standard-normal-and-z-score) CDF and $C < 0.4748$ (Berry-Esseen): the
#' error shrinks like $1/\sqrt n$ and grows with skew.
#'
#' **What this cell does.** For a mildly and a strongly skewed source it measures
#' the largest gap between the CDF of standardised means and $\Phi$ for several
#' $n$, and plots it. **Output:** a figure.

#+ berry
show_plot("berry_esseen", function() {
  ns <- c(2, 5, 10, 30, 100)
  gap <- function(m) { z <- sort((m - mean(m)) / sd(m)); max(abs((1:length(z)) / length(z) - pnorm(z))) }
  g1 <- sapply(ns, function(n) gap(rowMeans(matrix(rexp(20000 * n), ncol = n))))
  g2 <- sapply(ns, function(n) gap(rowMeans(matrix(rlnorm(20000 * n), ncol = n))))
  plot(ns, g1, type = "b", pch = 19, col = COL["blue"], log = "xy", ylim = range(c(g1, g2)),
       xlab = "n averaged", ylab = "largest CDF gap to normal", main = "Skewed sources need a larger n")
  lines(ns, g2, type = "b", pch = 19, col = COL["red"])
  legend("topright", c("exponential (skew 2)", "log-normal (skew 6)"), col = COL[c("blue", "red")], lwd = 2, bty = "n")
}, width = 6.5, height = 3.6)

#' **What you see.** Both gaps shrink roughly like $1/\sqrt n$ (a straight line
#' on log-log axes), but the [log-normal](../../../glossary.md#log-normal-distribution) line sits well above: low-count genes and
#' rare taxa need more data before normal approximations hold.
#'
#' ## 4. The negative binomial as a gamma-Poisson mixture
#'
#' (eqs. (4.7)-(4.9)):
#'
#' $$\Pr(Y = y) = \frac{\lambda^y e^{-\lambda}}{y!}, \qquad Y \mid \Lambda \sim \text{Poisson}(\Lambda),\ \Lambda \sim \text{Gamma}(1/\phi,\ \mu\phi) \ \Rightarrow\ \mathbb{E}[Y] = \mu,\ \operatorname{Var}(Y) = \mu + \phi\mu^2$$
#'
#' where $\lambda$ is a Poisson rate, $\Lambda$ each sample's own random rate with
#' mean $\mu$ and variance $\phi\mu^2$, and $\phi$ the [dispersion](../../../glossary.md#dispersion). The law of total
#' variance gives the result in one line:
#' $\operatorname{Var}(Y) = \mathbb{E}[\Lambda] + \operatorname{Var}(\Lambda) = \mu + \phi\mu^2$.
#'
#' **What this cell does.** Simulates the mixture and compares its [histogram](../../../glossary.md#histogram) with
#' the NB formula and with a Poisson of the same mean. **Output:** a figure.

#+ gammapois
mu_ <- 20; phi_ <- 0.3
lam <- rgamma(200000, shape = 1 / phi_, scale = mu_ * phi_)
y <- rpois(200000, lam)
show_plot("gamma_poisson", function() {
  k <- 0:79
  barplot(tabulate(y + 1, 200)[k + 1] / length(y), names.arg = k, col = "grey75", border = NA, space = 0,
          xlab = "count", ylab = "probability",
          main = sprintf("variance: simulated %.0f, formula %.0f, Poisson %d", var(y), mu_ + phi_ * mu_^2, mu_))
  lines(k + 0.5, dnbinom(k, size = 1 / phi_, mu = mu_), col = COL["red"], lwd = 2)
  lines(k + 0.5, dpois(k, mu_), col = COL["blue"], lwd = 2, lty = 2)
  legend("topright", c("gamma-Poisson simulation", "NB formula (4.8)", "Poisson, same mean"),
         fill = c("grey75", NA, NA), border = NA, col = c(NA, COL[c("red", "blue")]), lty = c(NA, 1, 2), lwd = 2, bty = "n")
})

#' **What you see.** The simulation matches the NB formula exactly, and is far
#' wider than a Poisson of the same mean, with many more zeros.
#'
#' ## 5. Likelihood and Fisher information give the standard error
#'
#' (eqs. (4.10)-(4.11)):
#'
#' $$U(\theta) = \frac{\partial \ell}{\partial\theta}, \qquad \mathcal{I}(\theta) = -\mathbb{E}\!\left[\frac{\partial^2 \ell}{\partial\theta^2}\right], \qquad \widehat{\operatorname{Var}}(\hat\theta) \approx \mathcal{I}(\hat\theta)^{-1}$$
#'
#' where $\ell(\theta)$ is the log-likelihood (log of the probability of the data
#' as a function of the parameter $\theta$), $U$ its slope (zero at the maximum,
#' the MLE $\hat\theta$), and $\mathcal I$ its curvature. For a Poisson mean,
#' $\hat\lambda = \bar y$ and $\mathcal I(\lambda) = n/\lambda$.
#'
#' **What this cell does.** For 30 Poisson counts it evaluates $\ell(\lambda)$ on a
#' grid, finds the maximum numerically, and compares $1/\sqrt{\mathcal I}$ with
#' the SD of $\hat\lambda$ over 5,000 repeat experiments. **Output:** a table and
#' a plot of the log-likelihood.
#'
#' **New code.** `optimize(f, c(a, b), maximum = TRUE)` finds the maximum of `f` between `a` and `b`.

#+ likelihood
yp <- rpois(30, 4)
loglik <- function(lam) sum(dpois(yp, lam, log = TRUE))
mle <- optimize(loglik, c(0.1, 20), maximum = TRUE)$maximum
se_info <- sqrt(mle / length(yp)); se_sim <- sd(replicate(5000, mean(rpois(30, 4))))
show_table(data.frame(quantity = c("MLE (numerical)", "sample mean", "SE from Fisher information", "SD over 5000 repeats"),
                      value = c(mle, mean(yp), se_info, se_sim)), digits = 4)
show_plot("likelihood", function() {
  grid <- seq(2, 7, length.out = 200)
  plot(grid, sapply(grid, loglik), type = "l", lwd = 2, col = COL["blue"], xlab = "lambda", ylab = "log-likelihood",
       main = "A sharper peak means more information and a smaller SE")
  rect(mle - 1.96 * se_info, -1e6, mle + 1.96 * se_info, 1e6, col = adjustcolor(COL["red"], 0.1), border = NA)
  abline(v = mle, col = COL["red"], lty = 2)
}, width = 6.5, height = 3.6)

#' **What you see.** The numerical maximum equals $\bar y$, and the
#' information-based SE matches the spread over repeat experiments. Every [GLM](../../../glossary.md#generalised-linear-model)
#' [standard error](../../../glossary.md#standard-error) in this course comes from this curvature (Topic 13).
#'
#' ## 6. Permutation p-values and the +1
#'
#' (eq. (4.12)):
#'
#' $$\hat{p} = \frac{1 + \sum_{b=1}^{B}\mathbb{1}\{T(\pi_b(\mathbf{y})) \ge T_{\text{obs}}\}}{B + 1}$$
#'
#' where $B$ is the number of random permutations $\pi_b$ of the labels, $T$ the
#' [test statistic](../../../glossary.md#test-statistic) and $T_{\text{obs}}$ its observed value. The +1 counts the
#' observed arrangement itself as one of the permutations; without it $\hat p$
#' can be 0, which is impossible for a valid p-value.
#'
#' **What this cell does.** Under the null, computes permutation p-values with
#' and without the +1 ($B = 99$) for 2,000 datasets, and checks $P(p \le 0.05)$.

#+ plusone
with_1 <- without <- 0
for (r in 1:2000) {
  a_ <- rnorm(8); b_ <- rnorm(8); pool <- c(a_, b_); obs <- abs(mean(b_) - mean(a_))
  cnt <- sum(replicate(99, { q <- sample(pool); abs(mean(q[9:16]) - mean(q[1:8])) >= obs }))
  with_1 <- with_1 + ((1 + cnt) / 100 <= 0.05); without <- without + (cnt / 99 <= 0.05)
}
show_table(data.frame(formula = c("(1 + count) / (B + 1)", "count / B"),
                      P_p_le_0.05_under_null = c(with_1, without) / 2000))

#' **What you see.** With the +1 the error rate is at or below 5%; without it,
#' slightly above: the naive formula is anti-conservative.
#'

#' **What this cell does.** Draws the false positive rate of each formula under
#' the null, with the 5% target. **Output:** a figure.

#+ fig_plus_one
show_plot("plus_one", function() {
  barplot(c("(1 + count) / (B + 1)" = with_1, "count / B" = without) / 2000, col = COL[c("blue", "red")], ylab = "P(p <= 0.05) with no effect",
          main = "The +1 keeps the test valid", ylim = c(0, max(with_1, without) / 2000 * 1.3)); abline(h = 0.05, lty = 2)
}, width = 5.5, height = 3.4)

#' **What you see.** Without the +1 the permutation p-value can be exactly 0
#' and rejects more often than 5% when nothing is going on; with it the rate
#' stays at or below 0.05.
#'
#' # Problems
#'
#' ## Problem 1: How much does pairing buy?
#'
#' **Your task.** With $\sigma = 2$ and $n = 10$ mice, compute the SE of the
#' treatment effect for two independent groups of 10 ($\sqrt{2\sigma^2/10}$) and
#' for 10 paired mice ($\sqrt{2\sigma^2(1-r)/10}$) at $r = 0.7$.
#'
#' **What you should see.** 0.89 vs 0.49: pairing needs about 30% of the mice for
#' the same precision (Topic 9, eq. (9.5)).

#+ problem1
exercise({
  sigma <- 2; n <- 10; r <- 0.7
  se_indep <- sqrt(2 * sigma^2 / n)
  se_paired <- sqrt(2 * sigma^2 * (1 - .___) / .___)
  cat(sprintf("independent groups: SE %.2f;  paired: SE %.2f;  ratio of variances %.2f\n", se_indep, se_paired, (se_paired / se_indep)^2))
})
## SOLUTION (uncomment to check)
# sigma <- 2; n <- 10; r <- 0.7
# se_indep <- sqrt(2 * sigma^2 / n)
# se_paired <- sqrt(2 * sigma^2 * (1 - r) / n)
# cat(sprintf("independent groups: SE %.2f;  paired: SE %.2f;  ratio of variances %.2f\n", se_indep, se_paired, (se_paired / se_indep)^2))

#' **Explanation.** The variance ratio is $1 - r = 0.3$. The same logic is why
#' blocking by donor or batch is so powerful.
#'
#' ## Problem 2: Fisher information for a proportion
#'
#' For a binomial proportion $\hat\pi = k/n$, $\mathcal I(\pi) = n / [\pi(1-\pi)]$.
#'
#' **Your task.** For $n = 50$ and $\pi = 0.2$, compute the information SE and
#' compare with the SD of $\hat\pi$ over 20,000 simulated experiments.
#'
#' **What you should see.** Both about 0.057.

#+ problem2
exercise({
  n <- 50; p <- 0.2
  se_info <- sqrt(p * (1 - p) / .___)
  se_sim <- sd(rbinom(20000, n, p) / .___)
  cat(sprintf("information SE %.4f;  simulated SD %.4f\n", se_info, se_sim))
})
## SOLUTION (uncomment to check)
# n <- 50; p <- 0.2
# se_info <- sqrt(p * (1 - p) / n)
# se_sim <- sd(rbinom(20000, n, p) / n)
# cat(sprintf("information SE %.4f;  simulated SD %.4f\n", se_info, se_sim))

#' **Explanation.** $1/\sqrt{\mathcal I}$ is the SE the logistic-regression and
#' Wald machinery uses (Topic 13).
#'
#' ## What to take away
#'
#' 1. $\operatorname{Var}(\text{difference}) = 2\sigma^2(1 - r)$: pairing and
#'    blocking cancel shared variation.
#' 2. Total variance = within + between (eq. (4.4)): the backbone of mixed
#'    models and the NB.
#' 3. The CLT's error shrinks like $1/\sqrt n$ and grows with skew.
#' 4. NB = Poisson with a gamma-distributed rate: $\mu + \phi\mu^2$.
#' 5. The curvature of the log-likelihood gives the SE.
#' 6. Permutation p-values need the +1.
#'
#' **Next:** [Module 05](05_estimation_and_intervals.nb.html).
