#' ---
#' title: "Module 33 - Bayesian reasoning and hierarchical shrinkage"
#' output: html_notebook
#' ---
#'

#' # Module 33: Bayesian reasoning and hierarchical shrinkage
#'
#' **Curriculum link:** `stats.md` -> Topic 33, equations (33.1)-(33.7a)
#' ([Topic 33](../../../stats.md#topic-33-bayesian-reasoning-and-hierarchical-shrinkage))
#' **Assumes:** `05`, `14`.
#'
#' **Next:** [Module 34 Diagnostics and reproducibility](34_diagnostics_and_reproducibility.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [Bayes' theorem](../../../glossary.md#bayes-theorem) for parameters: prior x [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood), eq. (33.1) | evaluating densities on a grid |
#' | conjugate updates: [beta-binomial](../../../glossary.md#beta-binomial-distribution) and normal-normal, eq. (33.2)-(33.3) | `dbeta`, `qbeta` |
#' | [shrinkage](../../../glossary.md#shrinkage-and-empirical-bayes): James-Stein, eq. (33.5); a moderated [t-test](../../../glossary.md#t-test), eq. (20.6) | vectorised gene-wise statistics |
#' | [posterior](../../../glossary.md#prior-and-posterior) predictive checks, eq. (33.6) | simulating replicated data |
#' | [MCMC](../../../glossary.md#markov-chain-monte-carlo-mcmc) and $\hat R$, eq. (33.7a) | writing a Metropolis sampler |
#' | [Bayes factors](../../../glossary.md#bayes-factor) and their prior sensitivity, eq. (33.7) | |
#'
#' The story: a Bayesian analysis turns a prior belief and the data into a
#' posterior belief. With thousands of genes, the "prior" can be estimated from
#' the genes themselves, and pulling noisy estimates towards it (shrinkage) is
#' provably better.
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

course_setup("33_bayesian_and_shrinkage")
set.seed(33)

#' ## 1. Prior x likelihood = posterior
#'
#' Bayes' theorem for a parameter $\theta$ and data $y$ (eq. (33.1)):
#'
#' $$p(\theta\mid y) = \frac{p(y\mid\theta)\,p(\theta)}{p(y)} \ \propto\ L(\theta;y)\,p(\theta)$$
#'
#' where $p(\theta)$ is the **prior** (belief before the data), $L(\theta; y)$
#' the likelihood, $p(\theta\mid y)$ the **posterior** and $p(y)$ a constant.
#' For a proportion with a beta prior and [binomial](../../../glossary.md#binomial-distribution) data (eq. (33.2)):
#'
#' $$\theta\sim\mathrm{Beta}(a,b),\ y\sim\mathrm{Bin}(n,\theta) \Rightarrow \theta\mid y \sim \mathrm{Beta}(a+y,\ b+n-y)$$
#'
#' where $n$ is the number of trials and $y$ the successes: the prior counts as
#' $a + b$ pseudo-observations.
#'
#' **What this cell does.** A [CpG](../../../glossary.md#cpg) has $y = 14$ methylated reads out of $n = 20$.
#' Compares a flat prior Beta(1, 1) with an informative Beta(20, 20) (40
#' pseudo-reads centred on 0.5): draws prior, likelihood and posterior, and
#' prints the 95% **[credible interval](../../../glossary.md#credible-interval)** (the central 95% of the posterior).
#' **Output:** a figure and two intervals.

#+ conjugate
y <- 14; n <- 20
theta <- seq(0.001, 0.999, length.out = 500)
show_plot("prior_posterior", function() {
  par(mfrow = c(1, 2))
  for (ab in list(c(1, 1), c(20, 20))) {
    a <- ab[1]; b <- ab[2]
    lik <- dbinom(y, n, theta); lik <- lik / sum(lik * diff(theta)[1])   # scaled to area 1 for display
    post <- dbeta(theta, a + y, b + n - y); ci <- qbeta(c(0.025, 0.975), a + y, b + n - y)
    plot(theta, post, type = "n", ylim = c(0, 6.5), xlab = "methylation proportion theta", ylab = "density",
         main = sprintf("95%% credible interval %.2f to %.2f", ci[1], ci[2]))
    rect(ci[1], 0, ci[2], 6.5, col = adjustcolor(COL["blue"], 0.1), border = NA)
    lines(theta, dbeta(theta, a, b), lty = 2, col = COL["grey"]); lines(theta, lik, col = COL["orange"])
    lines(theta, post, lwd = 2, col = COL["blue"])
    legend("topleft", c(sprintf("prior Beta(%d, %d)", a, b), "likelihood (scaled)", sprintf("posterior Beta(%d, %d)", a + y, b + n - y)),
           col = COL[c("grey", "orange", "blue")], lty = c(2, 1, 1), bty = "n", cex = 0.75)
  }
}, width = 10, height = 3.8)

#' **What you see.** With a flat prior the posterior follows the likelihood
#' (peak near 14/20 = 0.7). The informative prior pulls it towards 0.5 and
#' narrows it: 40 pseudo-reads outweigh 20 real ones. The credible interval is a
#' direct probability statement: "given the data and prior, $\theta$ is in this
#' range with probability 0.95".
#'
#' ## 2. Normal-normal: the shrinkage weight
#'
#' With $y\mid\theta\sim\mathcal N(\theta,\sigma^2)$ and prior
#' $\theta\sim\mathcal N(\mu_0,\tau^2)$ (eq. (33.3)):
#'
#' $$\theta\mid y \sim \mathcal{N}\big(\lambda y + (1-\lambda)\mu_0,\ \lambda\sigma^2\big),\qquad \lambda = \frac{\tau^2}{\tau^2+\sigma^2}$$
#'
#' where $\sigma^2$ is the noise [variance](../../../glossary.md#variance), $\mu_0$ and $\tau^2$ the prior mean and
#' variance, and $\lambda$ the weight on the data.
#'
#' **What this cell does.** For an observation $y = 2$ and prior
#' $\mathcal N(0, 1)$, plots the posterior mean for noise variances from tiny to
#' huge. **Output:** a figure.

#+ normalnormal
sig2 <- 10^seq(-2, 2, length.out = 100); lam <- 1 / (1 + sig2)   # tau^2 = 1
show_plot("shrinkage_weight", function() {
  plot(sig2, lam * 2, type = "l", lwd = 2, col = COL["blue"], log = "x", ylim = c(0, 2.1),
       xlab = "noise variance sigma^2 (prior variance tau^2 = 1)", ylab = "estimate of theta", main = "Noisy data are pulled towards the prior")
  abline(h = 2, lty = 2, col = COL["orange"]); abline(h = 0, lty = 2, col = COL["grey"])
  legend("right", c("posterior mean = lambda y + (1 - lambda) mu0", "observation y = 2", "prior mean mu0 = 0"),
         col = COL[c("blue", "orange", "grey")], lty = c(1, 2, 2), bty = "n", cex = 0.75)
}, width = 6, height = 3.8)

#' **What you see.** Precise data ($\sigma^2 \ll \tau^2$) keep their value; noisy
#' data are pulled almost all the way to the prior mean.
#'
#' ## 3. James-Stein: shrinkage beats the raw estimates
#'
#' For $G \ge 3$ means observed once each with noise $\sigma^2$, the James-Stein
#' [estimator](../../../glossary.md#estimator) (eq. (33.5))
#'
#' $$\hat\theta^{\mathrm{JS}} = \left(1 - \frac{(G-2)\sigma^2}{\|\mathbf y\|^2}\right)\mathbf y$$
#'
#' where $\mathbf y$ is the vector of observations and
#' $\|\mathbf y\|^2 = \sum_g y_g^2$, has lower total squared error than
#' $\mathbf y$ itself, whatever the true means are.
#'
#' **What this cell does.** Simulates $G = 50$ true effects and one noisy
#' observation of each ($\sigma = 1$); shows raw and shrunken estimates against
#' the truth, then repeats 500 times to compare total squared errors.
#' **Output:** a two-panel figure.

#+ jamesstein
G <- 50
js <- function(y, s2 = 1) (1 - (length(y) - 2) * s2 / sum(y^2)) * y
th <- rnorm(G); yobs <- th + rnorm(G)
sse <- t(replicate(500, { t0 <- rnorm(G); yy <- t0 + rnorm(G); c(raw = sum((yy - t0)^2), js = sum((js(yy) - t0)^2)) }))
show_plot("james_stein", function() {
  par(mfrow = c(1, 2))
  plot(th, yobs, pch = 19, col = COL["red"], cex = 0.8, xlab = "true theta", ylab = "estimate", main = "Extreme raw values are pulled in")
  segments(th, yobs, th, js(yobs), col = COL["grey"]); points(th, js(yobs), pch = 19, col = COL["blue"], cex = 0.8)
  abline(0, 1, lty = 2); legend("topleft", c("raw y", "James-Stein"), pch = 19, col = COL[c("red", "blue")], bty = "n", cex = 0.8)
  br <- pretty(range(sse), 30)
  hist(sse[, "raw"], br, col = adjustcolor(COL["red"], 0.6), border = "white", xlab = "total squared error over 50 means",
       ylab = "simulations", main = "Shrinkage wins on average")
  hist(sse[, "js"], br, col = adjustcolor(COL["blue"], 0.6), border = "white", add = TRUE)
  legend("topright", c(sprintf("raw, mean %.1f", mean(sse[, "raw"])), sprintf("James-Stein, mean %.1f", mean(sse[, "js"]))),
         fill = adjustcolor(COL[c("red", "blue")], 0.6), bty = "n", cex = 0.8)
}, width = 10, height = 4)

#' **What you see.** Left: the raw estimates scatter far from the diagonal at the
#' extremes; shrinking pulls them back. Right: the total error drops from about
#' 50 to about 25. Individual genes can get worse, but the ensemble improves.
#'
#' ## 4. Empirical Bayes in practice: moderated variances
#'
#' With 3 replicates per group each gene's variance $s_g^2$ has only $d_g = 4$
#' [degrees of freedom](../../../glossary.md#degrees-of-freedom) and is very noisy; genes with tiny $s_g^2$ by chance get
#' huge $t$. The moderated variance (eq. (20.6)) shrinks it towards a common
#' value:
#'
#' $$\tilde s_g^2 = \frac{d_0 s_0^2 + d_g s_g^2}{d_0 + d_g}$$
#'
#' where $s_0^2$ is the prior (typical) variance and $d_0$ the prior's weight in
#' degrees of freedom; $\tilde t_g$ then uses $\tilde s_g$ and has $d_0 + d_g$
#' degrees of freedom. limma estimates $(d_0, s_0^2)$ from all genes; to keep the
#' code short we fix $d_0 = 4$ and take $s_0^2$ as the median $s_g^2$.
#'
#' **What this cell does.** Simulates 2,000 genes (10% truly changed) with
#' gene-specific true variances; computes ordinary and moderated $t$; plots raw
#' against moderated variances, and how many truly changed genes are among the
#' top $k$ ranked by each statistic. **Output:** a two-panel figure.

#+ moderated
Gn <- 2000; r_ <- 3
sd_true <- sqrt(4 * 0.25 / rchisq(Gn, 4))                      # scaled inverse chi-square variances
de <- 1:Gn <= 200
g1 <- matrix(rnorm(Gn * r_, 0, sd_true), Gn); g2 <- matrix(rnorm(Gn * r_, ifelse(de, 1.5, 0), sd_true), Gn)
dif <- rowMeans(g2) - rowMeans(g1)
s2 <- (apply(g1, 1, var) + apply(g2, 1, var)) / 2              # pooled variance, d_g = 4
d0 <- 4; s02 <- median(s2)
s2_mod <- (d0 * s02 + 4 * s2) / (d0 + 4)                        # (20.6)
t_ord <- dif / sqrt(s2 * 2 / r_); t_mod <- dif / sqrt(s2_mod * 2 / r_)
ks_ <- seq(10, 400, 10)
hits <- function(t) sapply(ks_, function(k) sum(de[order(-abs(t))[1:k]]))
show_plot("moderated_t", function() {
  par(mfrow = c(1, 2))
  plot(s2, s2_mod, log = "xy", pch = 19, cex = 0.3, col = ifelse(de, COL["red"], COL["grey"]),
       xlab = "raw variance s_g^2", ylab = "moderated variance", main = "Small variances are pulled up")
  abline(0, 1, lty = 2)
  plot(ks_, hits(t_ord), type = "l", col = COL["orange"], lwd = 2, ylim = c(0, 200), xlab = "top k genes",
       ylab = "truly changed genes in top k", main = "Moderation ranks better")
  lines(ks_, hits(t_mod), col = COL["blue"], lwd = 2); lines(ks_, pmin(ks_, 200), lty = 3, col = COL["grey"])
  legend("bottomright", c("ordinary t", "moderated t", "perfect ranking"), col = COL[c("orange", "blue", "grey")], lty = c(1, 1, 3), bty = "n", cex = 0.8)
}, width = 10, height = 4)

#' **What you see.** Left: points above the diagonal at the far left are genes
#' whose variance was underestimated by chance; moderation lifts them. Right:
#' more truly changed genes (red) appear among the top-ranked genes with the
#' moderated $t$, the reason limma and DESeq2 shrink.
#'
#' ## 5. Posterior predictive check
#'
#' Simulate replicated data $\mathbf y^{\text{rep}}$ from the fitted model and
#' compare a statistic $T$ with its observed value (eq. (33.6)):
#'
#' $$p_{\text{post}} = \Pr\big(T(\mathbf y^{\text{rep}}) \ge T(\mathbf y) \mid \mathbf y\big)$$
#'
#' Values near 0 or 1 mean the model cannot reproduce that feature of the data.
#'
#' **What this cell does.** Generates 100 counts where 40% are structural zeros
#' (a gene off in some cells) and the rest [Poisson](../../../glossary.md#poisson-distribution)(3); fits a Poisson model with
#' a Gamma(1, 0.1) prior on the rate $\mu$ (posterior Gamma$(1 + \sum y,\ 0.1 + n)$,
#' shape and rate); simulates 2,000 replicated data sets and compares the
#' fraction of zeros. **Output:** a figure and $p_{\text{post}}$.

#+ ppc
yc <- ifelse(runif(100) < 0.4, 0, rpois(100, 3))
mu_post <- rgamma(2000, shape = 1 + sum(yc), rate = 0.1 + length(yc))
T_rep <- sapply(mu_post, function(m) mean(rpois(length(yc), m) == 0))
T_obs <- mean(yc == 0)
show_plot("ppc_zeros", function() {
  hist(T_rep, 25, xlim = range(c(T_rep, T_obs)), col = adjustcolor(COL["blue"], 0.7), border = "white",
       xlab = "fraction of zeros, T(y)", ylab = "replicates",
       main = sprintf("Posterior predictive p = %.3f: the model fails", mean(T_rep >= T_obs)))
  abline(v = T_obs, col = COL["red"], lwd = 2)
  legend("top", c("replicated data (Poisson model)", sprintf("observed %.2f", T_obs)), fill = c(adjustcolor(COL["blue"], 0.7), NA),
         border = c("black", NA), col = c(NA, COL["red"]), lwd = c(NA, 2), bty = "n", cex = 0.8)
}, width = 6, height = 3.8)

#' **What you see.** The Poisson model never produces as many zeros as observed
#' ($p_{\text{post}} \approx 0$): it needs a [zero-inflation](../../../glossary.md#zero-inflation) or mixture component
#' (Topic 42). The check tells you *which* feature of the data the model misses.
#'
#' ## 6. MCMC: sampling a posterior, and checking it converged
#'
#' When there is no formula for the posterior we draw samples from it. The
#' **Metropolis** algorithm proposes a random step and accepts it with
#' probability $\min\{1,\ p(\theta'\mid y)/p(\theta\mid y)\}$. Run several chains
#' from different starts; compare within- and between-chain spread (eq. (33.7a)):
#'
#' $$W = \frac1m\sum_{c=1}^m s_c^2,\quad B = \frac{n}{m-1}\sum_{c=1}^m(\bar\theta_c-\bar\theta)^2,\quad \hat R = \sqrt{\frac{\frac{n-1}{n}W + \frac1n B}{W}}$$
#'
#' where $m$ is the number of chains, $n$ the draws per chain, $s_c^2$ and
#' $\bar\theta_c$ the variance and mean of chain $c$, and $\bar\theta$ the overall
#' mean. $\hat R$ near 1 (below 1.01) means the chains agree.
#'
#' **What this cell does.** Samples the section 1 posterior Beta(15, 7) (on the
#' logit scale, where proposals cannot leave (0, 1)) with 4 chains from spread-out
#' starts, once with a tiny step (0.02) and once with a sensible step (0.8); plots
#' the traces with $\hat R$. **Output:** a two-panel figure.

#+ mcmc
log_post <- function(phi) { th_ <- plogis(phi); 15 * log(th_) + 7 * log(1 - th_) }   # logit(theta), theta ~ Beta(15, 7)
metropolis <- function(step, start, iters = 1000) {
  phi <- start; lp <- log_post(start); out <- numeric(iters)
  for (t in 1:iters) {
    prop <- phi + rnorm(1, 0, step); lq <- log_post(prop)
    if (log(runif(1)) < lq - lp) { phi <- prop; lp <- lq }    # accept with probability min(1, ratio)
    out[t] <- phi
  }
  plogis(out)
}
rhat <- function(ch) {                   # ch: chains x draws, eq. (33.7a)
  m <- nrow(ch); n_ <- ncol(ch)
  W <- mean(apply(ch, 1, var)); B <- n_ * var(rowMeans(ch))
  sqrt(((n_ - 1) / n_ * W + B / n_) / W)
}
starts <- c(-4, -1, 2, 5)
runs <- lapply(c(0.02, 0.8), function(step) t(sapply(starts, function(s) metropolis(step, s))))
show_plot("mcmc_traces", function() {
  par(mfrow = c(1, 2))
  for (i in 1:2) {
    matplot(t(runs[[i]]), type = "l", lty = 1, col = COL[c("blue", "red", "green", "orange")], ylim = c(0, 1),
            xlab = "iteration", ylab = "theta", main = sprintf("step %.2f: R-hat = %.2f", c(0.02, 0.8)[i], rhat(runs[[i]])))
    abline(h = 15 / 22, lty = 2)
  }
}, width = 10, height = 4)

#' **What you see.** With the tiny step the chains crawl from their starting
#' points and never meet; $\hat R$ is far above 1. With a sensible step they mix
#' around the true posterior mean 15/22 = 0.68 within a few iterations and
#' $\hat R \approx 1$. Always report $\hat R$, effective sample size and trace
#' plots.
#'
#' ## 7. Bayes factors depend on the prior
#'
#' The Bayes factor (eq. (33.7)) is $\mathrm{BF}_{10} = p(y\mid H_1)/p(y\mid H_0)$,
#' where each $p(y\mid H)$ averages the likelihood over that hypothesis's prior.
#' For a mean with $H_0: \mu = 0$ and $H_1: \mu\sim\mathcal N(0,\tau^2)$, the
#' sample mean $\bar y$ is $\mathcal N(0, \sigma^2/n)$ under $H_0$ and
#' $\mathcal N(0, \sigma^2/n + \tau^2)$ under $H_1$.
#'
#' **What this cell does.** Takes $n = 50$, $\sigma = 1$ and $\bar y$ giving
#' $z = 2.5$ ([two-sided](../../../glossary.md#one-sided-and-two-sided-tests) $p = 0.012$) and plots $\mathrm{BF}_{10}$ against the
#' prior scale $\tau$. **Output:** a figure.

#+ lindley
n7 <- 50; sig <- 1; ybar <- 2.5 * sig / sqrt(n7)
taus <- 10^seq(-2, 3, length.out = 200)
bf <- dnorm(ybar, 0, sqrt(sig^2 / n7 + taus^2)) / dnorm(ybar, 0, sig / sqrt(n7))
show_plot("lindley", function() {
  plot(taus, bf, type = "l", lwd = 2, col = COL["purple"], log = "xy", xlab = "prior scale tau under H1", ylab = "BF10",
       main = "Same data (p = 0.012): the verdict depends on tau")
  abline(h = 1, lty = 2, col = COL["grey"])
  mtext("above 1: favours H1", side = 3, line = -1.5, adj = 0.02, cex = 0.7); mtext("below 1: favours H0", side = 1, line = -1.5, adj = 0.8, cex = 0.7)
}, width = 6, height = 3.8)

#' **What you see.** A prior scale near the observed effect gives the largest
#' Bayes factor for $H_1$, only about 5.5 even though $p = 0.012$; a very diffuse prior gives a Bayes factor well below 1,
#' favouring $H_0$, for the same data (Lindley's paradox). Report the
#' sensitivity of any Bayes factor to the prior scale.
#'
#' # Problems
#'
#' ## Problem 1: A conjugate update
#'
#' **Your task.** Prior Beta(2, 2); 7 methylated reads out of 10. Write the
#' posterior parameters from eq. (33.2) and its mean $a'/(a'+b')$.
#'
#' **What you should see.** Beta(9, 5), mean 0.643.

#+ problem1
exercise({
  a0 <- 2; b0 <- 2; y1 <- 7; n1 <- 10
  a_post <- a0 + y1; b_post <- b0 + .___ - y1
  check(a_post / (a_post + b_post), 9 / 14, what = "posterior mean")
})
## SOLUTION (uncomment to check)
# a0 <- 2; b0 <- 2; y1 <- 7; n1 <- 10
# a_post <- a0 + y1; b_post <- b0 + n1 - y1
# check(a_post / (a_post + b_post), 9 / 14, what = "posterior mean")

#' **Explanation.** The posterior mean 0.643 lies between the prior mean 0.5
#' and the data 0.7, closer to the data because 10 reads outweigh 4 pseudo-reads.
#'
#' ## Problem 2: The shrinkage weight
#'
#' **Your task.** A gene's [log fold change](../../../glossary.md#fold-change-and-log-fold-change) is $y = 2$ with noise variance
#' $\sigma^2 = 0.25$; the prior across genes is $\mathcal N(0, 1)$. Compute
#' $\lambda$ and the posterior mean (eq. (33.3)).
#'
#' **What you should see.** $\lambda = 0.8$, posterior mean 1.6.

#+ problem2
exercise({
  y2 <- 2; s2_2 <- 0.25; mu0 <- 0; tau2 <- 1
  lam2 <- tau2 / (tau2 + .___)
  check(lam2 * y2 + (1 - lam2) * mu0, 1.6, what = "posterior mean")
})
## SOLUTION (uncomment to check)
# y2 <- 2; s2_2 <- 0.25; mu0 <- 0; tau2 <- 1
# lam2 <- tau2 / (tau2 + s2_2)
# check(lam2 * y2 + (1 - lam2) * mu0, 1.6, what = "posterior mean")

#' **Explanation.** The estimate keeps 80% of its distance from the prior mean;
#' with $\sigma^2 = 4$ it would keep only 20%.
#'
#' ## Problem 3: R-hat by hand
#'
#' **Your task.** For the well-mixed chains of section 6, compute $W$, $B$ and
#' $\hat R$ from eq. (33.7a) and compare with `rhat`.
#'
#' **What you should see.** A value close to 1, identical to the function.

#+ problem3
exercise({
  ch <- runs[[2]]; m <- nrow(ch); nd_ <- ncol(ch)
  W <- mean(apply(ch, 1, var))
  B <- nd_ / (m - 1) * sum((rowMeans(ch) - mean(ch))^2)
  R <- sqrt(((nd_ - 1) / nd_ * W + B / .___) / W)
  check(R, rhat(ch), what = "R-hat")
})
## SOLUTION (uncomment to check)
# ch <- runs[[2]]; m <- nrow(ch); nd_ <- ncol(ch)
# W <- mean(apply(ch, 1, var))
# B <- nd_ / (m - 1) * sum((rowMeans(ch) - mean(ch))^2)
# R <- sqrt(((nd_ - 1) / nd_ * W + B / nd_) / W)
# check(R, rhat(ch), what = "R-hat")

#' **Explanation.** When the chains agree, $B/n$ is small compared with $W$ and
#' $\hat R \to 1$. Modern software reports a rank-normalised split-$\hat R$,
#' which also catches chains that drift within themselves.
#'
#' ## What to take away
#'
#' 1. Posterior $\propto$ likelihood x prior; conjugate cases show the prior as
#'    pseudo-data.
#' 2. Shrinkage towards a common value lowers total error (James-Stein), which is
#'    why moderated statistics work so well with few replicates.
#' 3. Check a Bayesian model by simulating from it (posterior predictive checks).
#' 4. Report $\hat R$, effective sample size and trace plots for MCMC.
#' 5. Bayes factors depend on the prior scale; report their sensitivity.
#'
#' **Next:** [Module 34](34_diagnostics_and_reproducibility.nb.html).
