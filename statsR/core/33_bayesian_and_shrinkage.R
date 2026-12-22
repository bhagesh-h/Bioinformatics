#' ---
#' title: "Module 33 - Bayesian reasoning and hierarchical [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md)"
#' output: html_notebook
#' ---
#'

#' # Module 33: Bayesian reasoning and hierarchical shrinkage
#'
#' **Curriculum link:** Topic 33, equations (33.1)-(33.7a)
#' ([Topic 33](../../../docs/topics/topic-33-bayesian-reasoning-and-hierarchical-shrinkage.md))
#' **Assumes:** `05`, `14`.
#' **Reading order:** step 38 of 72, about 105 minutes.
#'
#' **Next:** [Module 34 Diagnostics and reproducibility](34_diagnostics_and_reproducibility.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 14 a clinic with three patients did not keep its own extreme average. The [mixed model](../../../docs/terms/mixed-model.md) moved
#' it towards the average of all clinics. Module 05 showed why this can pay: a little [bias](../../../docs/terms/bias.md) may remove a lot
#' of [variance](../../../docs/terms/variance.md).
#'
#' Genes are in the same situation. We have three samples per group, so each gene alone tells us little. But we
#' have 20,000 genes. **How can one gene learn from all the others?** The language for this is Bayesian: what did we believe
#' before, what do the data say, and what do we believe now? The first two sections explain that
#' language with one [CpG](../../../docs/terms/cpg.md). Then the genes come in.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | prior, [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) and [posterior](../../../docs/terms/prior-and-posterior.md), eqs. (33.1)-(33.2) | multiplying columns of a table, `stats::dbeta` |
#' | [credible interval](../../../docs/terms/credible-interval.md) and [confidence interval](../../../docs/terms/confidence-interval.md) | simulating a million CpGs |
#' | shrinkage of a noisy value, eq. (33.3) | |
#' | learning the prior from all genes, eqs. (33.4)-(33.5) | working on whole vectors |
#' | shrinking variances: the moderated [t-test](../../../docs/terms/t-test.md), eq. (20.6) | |
#' | does the model make data like mine? eq. (33.6) | simulating from a fitted model |
#' | sampling from a posterior, and the check R-hat, eq. (33.7a) | writing a Metropolis sampler |
#' | why [Bayes factors](../../../docs/terms/bayes-factor.md) depend on the prior, eq. (33.7) | |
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

course$setup("33_bayesian_and_shrinkage")
set.seed(33)

#' ## 1. Before, data, after
#'
#' At one CpG, 17 of 20 reads are methylated. What is the true methylation level $\theta$ (theta)?
#' Suppose we know this region: most CpGs here are about half methylated.
#'
#' We write down some possible levels. For each we need two numbers. The **prior**: how believable is this level before we see the
#' reads? The **likelihood**: how probable are 17 of 20 reads if this level is true? We multiply them and
#' divide by the sum. The result is the **posterior**: how believable is each level now?
#'

#+ bayes_table
levels_tried <- seq(0.1, 0.9, by = 0.1)
prior <- c(1, 2, 4, 8, 10, 8, 4, 2, 1) / 40                                # our belief: around one half
likelihood <- stats::dbinom(17, 20, levels_tried)
product <- prior * likelihood
course$show_table(data.frame(level = levels_tried, prior = prior, likelihood = likelihood, prior_x_likelihood = product, posterior = product / sum(product)), digits = 3)

#' **What you see.** The likelihood alone is largest at 0.8 and 0.9. The prior says that such levels are rare here. The
#' posterior is a compromise, with its peak at 0.8 and a good share at 0.7.
#'
#' This is **[Bayes' theorem](../../../docs/terms/bayes-theorem.md)** for a parameter (eq. (33.1)):
#'
#' $$p(\theta \mid y) = \frac{p(y \mid \theta)\,p(\theta)}{p(y)}$$
#'
#' where $p(\theta)$ is the prior, $p(y \mid \theta)$ the likelihood of the data $y$, $p(\theta \mid y)$ the posterior, and
#' $p(y)$ the sum that we divided by.
#'
#' A level can be any number between 0 and 1, not only nine. For proportions there is a handy family of priors, the **beta
#' distribution**. With it the multiplication becomes an addition (eq. (33.2)):
#'
#' $$\theta \sim \mathrm{Beta}(a, b) \quad\Rightarrow\quad \theta \mid y \sim \mathrm{Beta}(a + y,\; b + n - y)$$
#'
#' where $n$ is the number of reads and $y$ the number of methylated ones. The prior works like $a + b$ reads that we have seen
#' before, $a$ of them methylated.
#'

#+ prior_posterior
y <- 17
n <- 20
grid <- seq(0.001, 0.999, length.out = 500)

course$show_plot("prior_posterior", function() {
  graphics::par(mfrow = c(1, 2))
  choices <- list("we know nothing: Beta(1, 1)" = c(1, 1), "around one half: Beta(20, 20)" = c(20, 20))
  for (name in names(choices)) {
    a <- choices[[name]][1]
    b <- choices[[name]][2]
    likelihood <- stats::dbinom(y, n, grid)
    limits <- stats::qbeta(c(0.025, 0.975), a + y, b + n - y)
    graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 6.6), xlab = "methylation level", ylab = "density",
                   main = sprintf("%s\n95%% of the posterior: %.2f to %.2f", name, limits[1], limits[2]))
    graphics::rect(limits[1], -1, limits[2], 7, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.12), border = NA)
    graphics::lines(grid, stats::dbeta(grid, a, b), col = "grey50", lty = 2)
    graphics::lines(grid, likelihood / (sum(likelihood) * (grid[2] - grid[1])), col = plots$PALETTE[["orange"]])
    graphics::lines(grid, stats::dbeta(grid, a + y, b + n - y), col = plots$PALETTE[["blue"]], lwd = 2.5)
    graphics::legend("topleft", bty = "n", lty = c(2, 1, 1), lwd = c(1, 1, 2.5), col = c("grey50", plots$PALETTE[c("orange", "blue")]),
                     legend = c("prior", "likelihood (scaled)", "posterior"))
  }
}, width = 12, height = 4.4)

#' **What you see.** Left: without prior knowledge the posterior copies the likelihood. Right: the prior counts like 40 reads, twice
#' as many as we measured. It pulls the answer from 0.85 down to about 0.6.
#'

#' ### Example 1: More reads
#'
#' **Goal.** Another CpG in the same region has 170 methylated reads of 200. Find the posterior mean of
#' both CpGs. The mean of Beta$(a, b)$ is $a/(a + b)$.
#'

#+ example_1
for (data in list(c(17, 20), c(170, 200))) {
  a <- 20 + data[1]
  b <- 20 + data[2] - data[1]
  cat(sprintf("%d of %d: posterior Beta(%d, %d), mean %.3f, observed %.3f\n", data[1], data[2], a, b, a / (a + b), data[1] / data[2]))
}

#' **What you see.** With 200 reads the posterior mean is 0.79, close to the observed 0.85.
#'
#' **Why.** The prior is still worth 40 reads. Against 200 real reads it has little to say. With enough data, people with
#' different priors come to the same answer.
#'

#' ## 2. What does "95%" mean?
#'
#' The shaded range above is a **credible interval**: given the prior and the data, the true level lies inside with probability 95%. Many
#' people read a *confidence* interval in this way. But a confidence interval promises something else: if we repeat the
#' study many times, 95% of the intervals contain the truth. For the one interval in your hand it promises nothing
#' (Morey et al. 2016).
#'
#' To see the difference, we simulate a million CpGs in our region. The true levels follow the prior Beta(20, 20), and each CpG has 20 reads.
#' Then we pick those where exactly 17 reads are methylated.
#'

#+ two_intervals
true_level <- stats::rbeta(1e6, 20, 20)
methylated <- stats::rbinom(1e6, 20, true_level)

confidence_interval <- function(y, n) {                                    # the "exact" interval of Clopper and Pearson
  list(low = stats::qbeta(0.025, y, n - y + 1), high = stats::qbeta(0.975, y + 1, n - y))
}

limits <- lapply(confidence_interval(0:20, 20), function(limit) limit[methylated + 1])
inside <- true_level > limits$low & true_level < limits$high
ours <- methylated == 17
credible <- stats::qbeta(c(0.025, 0.975), 20 + 17, 20 + 3)
confidence <- unlist(confidence_interval(17, 20))
cat(sprintf("confidence intervals that contain the truth, all CpGs:        %.1f%%\n", 100 * mean(inside)))
cat(sprintf("confidence intervals that contain the truth, 17 of 20 reads:  %.1f%%   (%.2f to %.2f)\n", 100 * mean(inside[ours]), confidence[1], confidence[2]))
cat(sprintf("credible intervals that contain the truth, 17 of 20 reads:    %.1f%%   (%.2f to %.2f)\n",
            100 * mean(true_level[ours] > credible[1] & true_level[ours] < credible[2]), credible[1], credible[2]))

course$show_plot("two_intervals", function() {
  graphics::hist(true_level[ours], 50, freq = FALSE, col = "lightgrey", border = NA, xlim = c(0.2, 1), ylim = c(0, 9.5), xlab = "true methylation level", ylab = "density", main = "")
  graphics::lines(grid, stats::dbeta(grid, 37, 23), col = plots$PALETTE[["blue"]], lwd = 2.5)
  graphics::segments(confidence[1], 0.5, confidence[2], 0.5, col = plots$PALETTE[["red"]], lwd = 5)
  graphics::segments(credible[1], 1, credible[2], 1, col = plots$PALETTE[["blue"]], lwd = 5)
  graphics::legend("topright", bty = "n", cex = 0.85, lwd = c(8, 2.5, 5, 5), col = c("lightgrey", plots$PALETTE[c("blue", "red", "blue")]),
                   legend = c("true levels of the CpGs with 17 of 20", "posterior Beta(37, 23)", "95% confidence interval (lower bar)", "95% credible interval (upper bar)"))
}, width = 7.5, height = 4.4)

#' **What you see.** Over all CpGs the confidence interval keeps its promise. But among the CpGs that show 17 of 20, only about half of the intervals contain the
#' truth. The grey bars are the true levels, and the posterior curve fits them.
#'
#' **Why.** 17 of 20 is an unusual result here. Most of the CpGs that show it have a level near 0.6 and had a lucky draw. The
#' confidence interval does not know the region. The credible interval does.
#'
#' There is a price. This works because our prior was *right*. With a wrong prior the 95% are wrong too. So where can we
#' get a good prior? In genomics there is a very good source, as section 4 shows.
#'

#' ## 3. How far should we move a noisy value?
#'
#' From now on we look at [log fold changes](../../../docs/terms/fold-change-and-log-fold-change.md). For gene $g$ we measured $y_g$ with [standard error](../../../docs/terms/standard-error.md) $\sigma_g$. The true value is
#' $\theta_g$. Suppose the true values of all genes follow a [normal distribution](../../../docs/terms/normal-distribution.md) with mean $\mu_0$ and [standard deviation](../../../docs/terms/standard-deviation.md) $\tau$ (tau). That is the
#' prior. Then the posterior is also normal (eq. (33.3)):
#'
#' $$\theta_g \mid y_g \sim \mathcal N\big(\lambda_g\, y_g + (1 - \lambda_g)\,\mu_0,\;\; \lambda_g\,\sigma_g^2\big), \qquad \lambda_g = \frac{\tau^2}{\tau^2 + \sigma_g^2}$$
#'
#' where $\lambda_g$ (lambda) is the share of the measured value that we keep. This pulling is called **shrinkage**. It is the
#' formula by which Module 14 pulled the clinics, eq. (14.6).
#'

#+ shrink_function
# Saved in the course library as biostat/bayes.R
# Posterior mean and standard deviation of true values with a normal prior, eq. (33.3).
shrink <- function(y, standard_error, prior_mean, prior_sd) {
  keep <- prior_sd^2 / (prior_sd^2 + standard_error^2)
  list(mean = keep * y + (1 - keep) * prior_mean, sd = sqrt(keep) * standard_error)
}

#' ### Example 2: Same fold change, different noise
#'
#' **Goal.** Gene A and gene B both show a log2 fold change of 2. The standard error is 0.5 for A and 2 for B. True
#' values are usually within 1 of zero: $\mu_0 = 0$, $\tau = 1$.
#'

#+ example_2
bayes <- course$library("bayes")

for (gene in c("A", "B")) {
  standard_error <- c(A = 0.5, B = 2)[[gene]]
  posterior <- bayes$shrink(2, standard_error, prior_mean = 0, prior_sd = 1)
  cat(sprintf("gene %s: keep %.0f%%, posterior mean %.2f, standard deviation %.2f\n", gene, 100 / (1 + standard_error^2), posterior$mean, posterior$sd))
}

#' **What you see.** A keeps 80% of its value, B only 20%.
#'
#' **Why.** B is so noisy that a 2 is easily produced by a gene that hardly changes. For A this
#' is unlikely.
#'

#' ## 4. All genes together tell us the prior
#'
#' Where do $\mu_0$ and $\tau$ come from? From the genes. This is called **empirical Bayes**. The model has two levels (eq. (33.4)):
#' the true values $\theta_g$ vary between genes, and each measurement varies around its true value. So the spread
#' of the measurements has two parts:
#'
#' $$\operatorname{Var}(y) \approx \tau^2 + \text{average of } \sigma_g^2$$
#'
#' We know the left side and the standard errors. The rest is $\tau^2$.
#'

#+ prior_from_genes
# Saved in the course library as biostat/bayes.R
# Mean and standard deviation of the true values, estimated from all genes.
prior_from_genes <- function(y, standard_error) {
  list(mean = mean(y), sd = sqrt(max(stats::var(y) - mean(standard_error^2), 0)))
}

#+ genes_shrunk
bayes <- course$library("bayes")

n_genes <- 5000
truth <- stats::rnorm(n_genes, 0, 0.8)
standard_error <- stats::runif(n_genes, 0.2, 1.5)
measured <- truth + stats::rnorm(n_genes, 0, standard_error)

prior <- bayes$prior_from_genes(measured, standard_error)
posterior <- bayes$shrink(measured, standard_error, prior$mean, prior$sd)
largest <- order(-abs(measured))[1:50]
cat(sprintf("prior learned from the genes: mean %.2f, sd %.2f (truth: 0 and 0.8)\n\n", prior$mean, prior$sd))
estimates <- list(measured = measured, shrunk = posterior$mean)
course$show_table(data.frame(average_squared_error_all_genes = sapply(estimates, function(values) mean((values - truth)^2)),
                             average_size_50_largest_measured = sapply(estimates, function(values) mean(abs(values[largest]))),
                             true_size_of_these_50 = mean(abs(truth[largest]))), digits = 2)

course$show_plot("genes_shrunk", function() {
  graphics::par(mfrow = c(1, 2))
  colours <- grDevices::hcl.colors(100, "viridis", rev = TRUE)[ceiling(100 * (standard_error - 0.2) / 1.3)]
  for (name in names(estimates)) {
    graphics::plot(truth, estimates[[name]], pch = 19, cex = 0.35, col = colours, ylim = range(measured), xlab = "true log2 fold change", ylab = "estimate", main = name)
    graphics::abline(0, 1, lty = 2)
    graphics::legend("topleft", bty = "n", pch = 19, col = grDevices::hcl.colors(100, "viridis", rev = TRUE)[c(1, 50, 100)], legend = c("standard error 0.2", "0.85", "1.5"))
  }
}, width = 11, height = 5)

#' **What you see.** The prior is found almost exactly. Shrinking cuts the error to less than half. The 50 largest measured values are about three
#' times as large as the truth. After shrinking, their size is about right. In the figure the noisy genes (dark) move
#' most. The few genes with a really large change are now estimated too small. We come back to them below.
#'
#' Is this only true because our genes follow a normal distribution? No. For three or more values, each measured once with the same noise
#' $\sigma$, the **James-Stein** [estimator](../../../docs/terms/estimator.md) (eq. (33.5))
#'
#' $$\hat{\boldsymbol\theta} = \left(1 - \frac{(G - 2)\,\sigma^2}{\sum_g y_g^2}\right)\mathbf y$$
#'
#' has a smaller expected total error than the measured values $\mathbf y$, *whatever* the $G$ true values are. The gain is greatest when the
#' true values are near the point to which we shrink (Srinath and Venkataramanan 2018). We try three sets of 50 true values.
#'

#+ james_stein
james_stein <- function(y) (1 - (length(y) - 2) / sum(y^2)) * y            # noise standard deviation 1

rows <- lapply(list("all near 0" = stats::rnorm(50, 0, 0.5), "spread out" = stats::rnorm(50, 0, 3), "all near 10" = stats::rnorm(50, 10, 0.5)), function(values) {
  errors <- replicate(20000, {
    draw <- values + stats::rnorm(50)
    c(sum((draw - values)^2), sum((james_stein(draw) - values)^2))
  })
  data.frame(error_of_the_measured_values = mean(errors[1, ]), error_of_james_stein = mean(errors[2, ]))
})
course$show_table(do.call(rbind, rows), digits = 1)

#' **What you see.** James-Stein is better each time. Near 0 the gain is large. Near 10 it is
#' tiny: we shrink towards 0, and that is the wrong place.
#'
#' "Better in total" does not mean better for every gene. A gene that is *really* unusual is pulled in like all the others. A gene with a true
#' change of 5 and a standard error of 1 would keep only about 40% here. With RNA-seq counts, priors with heavier tails
#' pull such genes less. That is the idea of apeglm (Zhu et al. 2019), which DESeq2 can use.
#'

#' ### Example 3: Which direction?
#'
#' **Goal.** Often we only need to know whether a gene goes up or down. The posterior gives the chance that the sign is wrong. Stephens (2017) calls it the **local false sign rate**.
#' For a normal posterior it is the part of the curve on the other side of zero. Is it honest? We sort the 5,000 genes by this number and count the wrong
#' signs.
#'

#+ example_3
chance_wrong <- stats::pnorm(-abs(posterior$mean) / posterior$sd)
wrong <- sign(posterior$mean) != sign(truth)
groups <- cut(chance_wrong, c(0, 0.01, 0.05, 0.10, 0.25, 0.50))
course$show_table(data.frame(genes = as.vector(table(groups)), claimed_chance = as.vector(tapply(chance_wrong, groups, mean)),
                             really_wrong = as.vector(tapply(wrong, groups, mean)), row.names = levels(groups)), digits = 3)

#' **What you see.** In each row the claimed and the real share of wrong signs are about the same.
#'
#' **Why.** The prior was learned from these very genes, so the model describes them well. A [p-value](../../../docs/terms/p-value.md) cannot be read
#' like this. It is not the chance that a gene is wrong.
#'

#' ## 5. Shrinking the variances: the moderated t-test
#'
#' The t-test divides by the standard deviation of the gene. With three samples per group that number is itself very noisy. Some
#' genes have a tiny standard deviation by luck, and their t-value explodes. limma shrinks the *variance* of each gene towards a common
#' value (Smyth 2004, eq. (20.6)):
#'
#' $$\tilde s_g^2 = \frac{d_0\, s_0^2 + d_g\, s_g^2}{d_0 + d_g}$$
#'
#' where $s_g^2$ is the variance of gene $g$ with $d_g$ [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) (here 4), $s_0^2$ the common value, and $d_0$ says how many degrees of freedom the
#' common value is worth. limma estimates $s_0^2$ and $d_0$ from all genes. We simulate the data, so we know them: $s_0^2 = 0.25$ and
#' $d_0 = 4$.
#'
#' 100 of 2,000 genes are changed by 1. We make a list of the top 100 genes in three ways and count how many
#' belong there. We repeat the experiment 50 times.
#'

#+ moderated
one_experiment <- function() {
  changed <- seq_len(2000) <= 100
  sd <- sqrt(4 * 0.25 / stats::rchisq(2000, 4))                            # each gene has its own true sd
  control <- matrix(stats::rnorm(6000, 0, sd), 2000)
  treated <- matrix(stats::rnorm(6000, 1 * changed, sd), 2000)
  row_variance <- function(x) rowSums((x - rowMeans(x))^2) / 2
  difference <- rowMeans(treated) - rowMeans(control)
  variance <- (row_variance(control) + row_variance(treated)) / 2
  moderated <- (4 * 0.25 + 4 * variance) / (4 + 4)
  scores <- list("difference only" = difference, "ordinary t" = difference / sqrt(variance * 2 / 3), "moderated t" = difference / sqrt(moderated * 2 / 3))
  list(found = sapply(scores, function(score) sum(changed[order(-abs(score))[1:100]])), variance = variance, moderated = moderated)
}

experiments <- lapply(1:50, function(i) one_experiment())
found <- t(sapply(experiments, function(experiment) experiment$found))
course$show_table(data.frame("changed_genes_in_the_top_100_average" = colMeans(found)), digits = 1)

course$show_plot("moderated", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(experiments[[1]]$variance, experiments[[1]]$moderated, log = "xy", pch = 19, cex = 0.35, col = plots$PALETTE[["blue"]], xlab = "variance of the gene", ylab = "moderated variance")
  graphics::abline(0, 1, lty = 2)
  graphics::abline(h = 0.25, col = plots$PALETTE[["red"]])
  graphics::legend("topleft", bty = "n", lty = 1, col = plots$PALETTE[["red"]], legend = "common value 0.25")
  graphics::boxplot(found, medcol = plots$PALETTE[["red"]], col = "white", ylab = "changed genes in the top 100")
}, width = 11, height = 4.6)

#' **What you see.** Left: very small variances are pulled up, large ones down. Right: the moderated t
#' finds the most changed genes. The difference alone ignores the noise. The ordinary t believes each noise estimate
#' too much. DESeq2 uses the same idea for the [dispersion](../../../docs/terms/dispersion.md) of RNA-seq counts and for the
#' fold changes (Love et al. 2014).
#'

#' ## 6. Would my model make data like mine?
#'
#' A posterior is only as good as its model. A simple check: let the fitted model produce new data sets, and
#' compare them with the real one. Choose a feature $T$ that matters to you, and compute (eq. (33.6))
#'
#' $$p_{\text{post}} = \Pr\big(T(\mathbf y^{\text{new}}) \ge T(\mathbf y) \mid \mathbf y\big)$$
#'
#' where $\mathbf y$ are the real data and $\mathbf y^{\text{new}}$ data from the fitted model. A value near 0 or 1 says that the model does not
#' know this feature. This is a **posterior predictive check** (see Gabry et al. 2019 for many good plots of this kind).
#'
#' Our example is the count of one gene in 100 cells. In 40% of the cells the gene is switched off. We fit a [Poisson](../../../docs/terms/poisson-distribution.md) model, which knows
#' nothing of this. The feature is the share of zeros.
#'

#+ predictive_check
counts <- ifelse(stats::runif(100) < 0.4, 0, stats::rpois(100, 3))
rates <- stats::rgamma(4000, 1 + sum(counts), 0.1 + 100)                   # posterior of the Poisson rate, prior Gamma(1, 0.1)
zeros_in_new_data <- sapply(rates, function(rate) mean(stats::rpois(100, rate) == 0))
zeros <- mean(counts == 0)

course$show_plot("predictive_check", function() {
  graphics::hist(zeros_in_new_data, seq(-0.005, 0.605, by = 0.01), col = plots$PALETTE[["blue"]], border = NA, ylim = c(0, 560), xlab = "share of zeros", ylab = "data sets",
                 main = sprintf("posterior predictive p = %.3f", mean(zeros_in_new_data >= zeros)))
  graphics::segments(zeros, 0, zeros, 430, col = plots$PALETTE[["red"]], lwd = 2.5)
  graphics::legend("topright", bty = "n", lwd = c(8, 2.5), col = plots$PALETTE[c("blue", "red")], legend = c("4,000 new data sets from the model", "the real data"))
}, width = 7.5, height = 4.2)

#' **What you see.** The model never makes as many zeros as we observed. It does not only say "bad fit". It shows
#' *what* is missing: a group of cells in which the gene is off (Module 42).
#'

#' ## 7. When there is no formula: sampling
#'
#' For most models nobody can write down the posterior. But we can *walk* through it. The **Metropolis** algorithm works
#' like this:
#'
#' 1. Stand at some value. Propose a random step.
#' 2. If the new place is more believable, go there. If it is less believable, go there only sometimes:
#'    with probability (new posterior)/(old posterior).
#' 3. Write down where you are. Repeat.
#'
#' The written values are draws from the posterior. We only need the ratio, so the difficult sum $p(y)$ is never needed. The method is called
#' **[MCMC](../../../docs/terms/markov-chain-monte-carlo-mcmc.md)**, Markov chain [Monte Carlo](../../../docs/terms/monte-carlo-simulation.md).
#'
#' How do we know that the walk has seen the whole posterior? We start several walks (chains) at different places and see if
#' they agree. **R-hat** compares the spread between chains with the spread inside them (eq. (33.7a)):
#'
#' $$W = \frac 1m \sum_c s_c^2, \qquad B = \frac{n}{m-1}\sum_c(\bar\theta_c - \bar\theta)^2, \qquad \hat R = \sqrt{\frac{\frac{n-1}{n}W + \frac 1n B}{W}}$$
#'
#' where $m$ is the number of chains, $n$ the number of draws in each, $\bar\theta_c$ and $s_c^2$ the mean and variance of chain
#' $c$, and $\bar\theta$ the mean of all draws. If the chains agree, $\hat R$ is close to 1.
#'

#+ mcmc_functions
# Saved in the course library as biostat/bayes.R
# A random walk through a posterior. log_posterior: its logarithm, up to a constant.
metropolis <- function(log_posterior, start, step, draws) {
  here <- start
  height <- log_posterior(start)
  visited <- numeric(draws)
  for (i in seq_len(draws)) {
    proposal <- here + stats::rnorm(1, 0, step)
    new_height <- log_posterior(proposal)
    if (log(stats::runif(1)) < new_height - height) {                     # always go up, sometimes go down
      here <- proposal
      height <- new_height
    }
    visited[i] <- here
  }
  visited
}

# Do the chains agree? One row per chain. Close to 1: yes.
r_hat <- function(chains) {
  n <- ncol(chains)
  within <- mean(apply(chains, 1, stats::var))
  between <- n * stats::var(rowMeans(chains))
  sqrt(((n - 1) / n * within + between / n) / within)
}

#' We test it on the CpG of section 1, where we know the answer: Beta(37, 23). The walk uses the log-odds $\phi$ (phi) of the level, so that it
#' cannot leave the range from 0 to 1.
#'

#+ chains
bayes <- course$library("bayes")

log_posterior <- function(phi) 37 * phi - 60 * log1p(exp(phi))             # Beta(37, 23), written for the log-odds

steps <- c(0.02, 0.5)
walks <- lapply(steps, function(step) stats::plogis(t(sapply(c(-3, -1, 2, 4), function(start) bayes$metropolis(log_posterior, start, step, 2000)))))
draws <- as.vector(walks[[2]][, 201:2000])                                 # leave out the way from the start
course$show_plot("chains", function() {
  graphics::par(mfrow = c(1, 3))
  for (i in 1:2) {
    graphics::matplot(t(walks[[i]]), type = "l", lty = 1, lwd = 0.7, col = plots$PALETTE[c("blue", "orange", "green", "red")], ylim = c(0, 1), xlab = "draw", ylab = "methylation level",
                      main = sprintf("step %s: R-hat = %.2f", steps[i], bayes$r_hat(walks[[i]])))
    graphics::abline(h = 37 / 60, lty = 2)
  }
  graphics::hist(draws, 40, freq = FALSE, col = "lightgrey", border = NA, xlim = c(0.35, 0.9), ylim = c(0, 9.5), xlab = "methylation level", main = "")
  graphics::lines(grid, stats::dbeta(grid, 37, 23), col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::legend("topright", bty = "n", lwd = c(8, 2), col = c("lightgrey", plots$PALETTE[["blue"]]), legend = c("draws, step 0.5", "exact posterior"))
}, width = 14, height = 4.2)
cat(sprintf("mean of the draws %.3f, exact %.3f; 95%% interval %.2f to %.2f, exact %.2f to %.2f\n", mean(draws), 37 / 60, stats::quantile(draws, 0.025), stats::quantile(draws, 0.975), credible[1], credible[2]))

#' **What you see.** Left: tiny steps. The chains crawl, need more than 1,000 draws to meet, and R-hat is far from
#' 1. Middle: good steps. All chains soon walk in the same band. Right: the draws follow the exact posterior.
#'

#' ### Example 4: R-hat can be fooled
#'
#' **Goal.** Three chains explore the posterior well. The fourth is stuck in the middle and hardly moves. Does R-hat
#' notice?
#'

#+ example_4
chains <- matrix(stats::rnorm(8000, 0, c(1, 1, 1, 0.05)), 4)
cat("standard deviation of each chain:", round(apply(chains, 1, stats::sd), 2), "\n")
cat(sprintf("R-hat = %.3f\n", bayes$r_hat(chains)))

#' **What you see.** R-hat is 1.00, although one chain is useless.
#'
#' **Why.** Eq. (33.7a) compares only the *means* of the chains, and these agree. Vehtari et al. (2021) describe this
#' flaw and give a better version that uses ranks. They advise to use the draws only if it is below 1.01, to run at least
#' four chains, and to ask for an effective sample size above 400. The effective sample size says how many independent draws the
#' walk is worth. Use this version, and look at the chains too.
#'

#' ## 8. Bayes factors depend on the prior
#'
#' A **Bayes factor** compares two hypotheses (eq. (33.7)):
#'
#' $$\mathrm{BF}_{10} = \frac{p(y \mid H_1)}{p(y \mid H_0)}$$
#'
#' A value of 5 means that the data are five times more probable under $H_1$ than under $H_0$. The catch is in $p(y \mid H_1)$. "There is an effect" does not say how
#' large. So we must average over a prior for its size, say a normal distribution with mean 0 and standard deviation $\tau$.
#'
#' We take one result: 50 patients, noise standard deviation 1, and a mean that is 2.5 standard errors from zero. The [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md) p-value is 0.012. We
#' compute the Bayes factor for many choices of $\tau$.
#'

#+ bayes_factor
standard_error_mean <- 1 / sqrt(50)
observed_mean <- 2.5 * standard_error_mean
tau <- 10^seq(-2, 3, length.out = 200)

bayes_factor <- function(tau) stats::dnorm(observed_mean, 0, sqrt(standard_error_mean^2 + tau^2)) / stats::dnorm(observed_mean, 0, standard_error_mean)

course$show_plot("bayes_factor", function() {
  graphics::plot(tau, bayes_factor(tau), type = "l", log = "xy", lwd = 2.5, col = plots$PALETTE[["purple"]],
                 xlab = "prior standard deviation of the effect under H1 (tau)", ylab = "Bayes factor for H1")
  graphics::abline(h = 1, lty = 2)
  graphics::text(0.012, 0.6, "below the line: for H0", adj = 0)
}, width = 7, height = 4.4)
cat(sprintf("largest Bayes factor %.1f at tau = %.2f; at tau = 100 it is %.3f\n", max(bayes_factor(tau)), tau[which.max(bayes_factor(tau))], bayes_factor(100)))

#' **What you see.** The same data speak for an effect or against it. The prior decides. A very wide prior says "the effect may be 100", and the data do
#' not look like that at all. So $H_0$ wins. This is the **Jeffreys-Lindley paradox**. Cousins (2017) reviews the long debate about it.
#'
#' A posterior *interval* for the effect hardly changes when $\tau$ grows from 10 to 1,000. The Bayes factor changes by a factor of about 100. If you report one, show it for
#' several priors.
#'

#' ## 9. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | thousands of genes, few samples | empirical Bayes: limma, DESeq2 |
#' | you need a ranking by [effect size](../../../docs/terms/effect-size.md) | shrunken fold changes, not the measured ones |
#' | you care about up or down | the local false sign rate |
#' | one parameter with real prior knowledge | write the prior down and show the result with another prior too |
#' | "there is a 95% chance that ..." | only with a credible interval, and name the prior |
#' | any fitted Bayesian model | simulate from it and compare with your data |
#' | MCMC | several chains, the rank-based R-hat, and a look at the chains |
#' | a Bayes factor | show it for several priors |
#'

#' ## What to take away
#'
#' 1. Posterior = prior x likelihood, divided by the sum. The prior works like data seen before.
#' 2. A credible interval says where the truth is, given the prior. A confidence interval makes a promise about many
#'    studies.
#' 3. Noisy values should move more than precise ones.
#' 4. With thousands of genes the prior can be learned from the data. The total error falls, but a truly unusual gene is
#'    pulled in too.
#' 5. The largest measured effects are too large. Shrinkage corrects this.
#' 6. Check the model by letting it make data, and check the chains before you read the result.
#'
#' ## Sources
#'
#' - Cousins RD (2017). The Jeffreys-Lindley paradox and discovery criteria in high energy physics. *Synthese* 194:395-432. [doi](https://doi.org/10.1007/s11229-014-0525-z)
#' - Gabry J, Simpson D, Vehtari A, Betancourt M, Gelman A (2019). Visualization in Bayesian workflow. *Journal of the Royal Statistical Society A* 182(2):389-402. [doi](https://doi.org/10.1111/rssa.12378)
#' - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
#' - Morey RD, Hoekstra R, Rouder JN, Lee MD, Wagenmakers EJ (2016). The fallacy of placing confidence in confidence intervals. *Psychonomic Bulletin & Review* 23(1):103-123. [doi](https://doi.org/10.3758/s13423-015-0947-8)
#' - Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:Article3. [doi](https://doi.org/10.2202/1544-6115.1027)
#' - Srinath KP, Venkataramanan R (2018). Cluster-seeking James-Stein estimators. *IEEE Transactions on Information Theory* 64(2):853-874. [doi](https://doi.org/10.1109/TIT.2017.2783543)
#' - Stephens M (2017). False discovery rates: a new deal. *Biostatistics* 18(2):275-294. [doi](https://doi.org/10.1093/biostatistics/kxw041)
#' - Vehtari A, Gelman A, Simpson D, Carpenter B, Buerkner PC (2021). Rank-normalization, folding, and localization: an improved R-hat for assessing convergence of MCMC. *Bayesian Analysis* 16(2):667-718. [doi](https://doi.org/10.1214/20-BA1221)
#' - Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics* 35(12):2084-2092. [doi](https://doi.org/10.1093/bioinformatics/bty895)
#'
#' **Next:** [Module 34 Diagnostics and reproducibility](34_diagnostics_and_reproducibility.nb.html).
#'
