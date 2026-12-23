#' ---
#' title: "Module 50 - Time, rhythms and hidden states"
#' output: html_notebook
#' ---
#'

#' # Module 50: Time, rhythms and hidden states
#'
#' **Curriculum link:** Topic 50, equations (50.1)-(50.5)
#' ([Topic 50](../../../docs/topics/topic-50-time-rhythms-and-hidden-states.md))
#' **Assumes:** `04`, `11`, `14`.
#' **Reading order:** step 26 of 74, about 60 minutes.
#'
#' **Next:** [Module 15 Missing data and censoring](15_missing_data_and_censoring.nb.html).
#'

#' ## Where we are
#'
#' Module 14 handled repeated measurements by giving each subject its own
#' level. When measurements are taken **in order**, along time or along a
#' chromosome, neighbours are also alike: today's value predicts tomorrow's,
#' and a probe's copy number predicts the next probe's. This module covers
#' three tools for ordered data:
#'
#' - **[autocorrelation](../../../docs/terms/autocorrelation.md)**, and why it makes ordinary [standard errors](../../../docs/terms/standard-error.md) too small;
#' - **cosinor regression**, a [linear model](../../../docs/terms/linear-regression.md) that finds daily rhythms;
#' - **Markov chains** and **[hidden Markov models](../../../docs/terms/hidden-markov-model.md)**, which find stretches of
#'   a genome with gained or lost copies.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | autocorrelation and the effective sample size, eqs. (50.1)-(50.2) | |
#' | cosinor regression: amplitude and peak time from a linear model, eq. (50.3) | `atan2` |
#' | Markov chains and their long-run distribution, eq. (50.4) | `eigen` |
#' | hidden Markov models and Viterbi decoding for copy number, eq. (50.5) | working in log probabilities |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")

course$setup("50_time_series_and_hidden_states")
set.seed(502)

#' ## 1. Neighbours are alike: autocorrelation
#'
#' A biosensor records a marker every hour. Each reading is the last one,
#' pulled back a little toward the mean, plus new noise: an **AR(1)**
#' process, $y_t = \rho\, y_{t-1} + \varepsilon_t$. The **autocorrelation**
#' at lag $k$ is the [correlation](../../../docs/terms/correlation.md) between readings $k$ steps apart
#' (eq. (50.1)):
#'
#' $$r_k = \frac{\sum_{t=1}^{n-k} (y_t - \bar y)(y_{t+k} - \bar y)}{\sum_{t=1}^{n} (y_t - \bar y)^2}$$
#'
#' where $n$ is the length of the series. For an AR(1) series $r_k \approx
#' \rho^k$. Correlated readings repeat information, so $n$ readings are worth
#' fewer independent ones. For the mean of an AR(1) series the **effective
#' sample size** is (eq. (50.2)):
#'
#' $$n_{\text{eff}} = n\,\frac{1 - \rho}{1 + \rho}$$
#'
#' With $\rho = 0.7$, 100 hourly readings carry the information of about 18
#' independent ones. A t-interval that uses $n = 100$ is far too narrow. (In
#' short real series $\rho$ itself is estimated too low, so correct it for
#' [bias](../../../docs/terms/bias.md) first; Bence 1995.)

#+ ar1_functions
# Saved in the course library as biostat/timeseries.R
# An AR(1) series y_t = rho y_(t-1) + noise, started from its long-run distribution.
ar1_series <- function(n, rho, sd = 1) {
  y <- numeric(n)
  y[1] <- stats::rnorm(1, 0, sd / sqrt(1 - rho^2))
  for (t in 2:n) y[t] <- rho * y[t - 1] + stats::rnorm(1, 0, sd)
  y
}

# Sample autocorrelations r_1 ... r_max_lag (eq. (50.1)).
autocorrelation <- function(y, max_lag) {
  centred <- y - mean(y)
  vapply(seq_len(max_lag), function(k) sum(centred[seq_len(length(y) - k)] * centred[-seq_len(k)]) / sum(centred^2),
         numeric(1))
}

#+ fig_autocorrelation
series <- ar1_series(100, 0.7)
r <- autocorrelation(series, 15)
coverage <- rowMeans(replicate(2000, {
  y <- ar1_series(100, 0.7)
  vapply(c(100, 100 * 0.3 / 1.7), function(n_used) {
    abs(mean(y)) <= stats::qt(0.975, n_used - 1) * stats::sd(y) / sqrt(n_used)
  }, logical(1))
}))
course$show_table(data.frame(interval = c("naive t-interval (n = 100)", "using n_eff"), coverage = coverage))

course$show_plot("autocorrelation", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(series, type = "l", col = plots$PALETTE[["blue"]], xlab = "hour", ylab = "marker",
                 main = "An AR(1) series (rho = 0.7) wanders in runs")
  graphics::barplot(r, names.arg = 1:15, col = plots$PALETTE[["blue"]], border = NA, ylim = range(0, r, 1),
                    xlab = "lag k (hours)", ylab = "autocorrelation", main = "Autocorrelation falls off like 0.7^k")
  graphics::lines(seq(0.7, by = 1.2, length.out = 15), 0.7^(1:15), type = "o", lty = 2, col = plots$PALETTE[["red"]])
}, width = 11, height = 4)

#' `centred[-seq_len(k)]` drops the first $k$ values, so the two vectors in
#' the sum are the series and the series shifted by $k$. **What you see.**
#' The series wanders in long runs rather than jumping about. Its
#' autocorrelation falls off like $0.7^k$ (red). The naive 95% interval for
#' the mean covers the truth far less than 95% of the time; using
#' $n_{\text{eff}}$ brings it back near 95%. The same applies to any
#' repeated measurement in time or space (Topic 27 treats space).
#'

#' ### Example 1: How many independent readings?
#'
#' **Goal.** A marker is read every 10 minutes for 8 hours (48 readings) and
#' the lag-1 autocorrelation is 0.9. What is the effective sample size for the
#' mean?

#+ example_1
n <- 48
rho <- 0.9
cat(sprintf("n_eff = %.1f\n", n * (1 - rho) / (1 + rho)))

#' **What you see.** About 2.5 effective readings out of 48.
#'
#' **Why.** At $\rho = 0.9$ consecutive readings are nearly copies; sampling
#' more often adds little. Spreading readings further apart, or measuring
#' more subjects, adds information.
#'

#' ## 2. Daily rhythms: cosinor regression
#'
#' Clock genes rise and fall over 24 hours. A **cosinor** model fits a cosine
#' wave, and the trick is that it is an ordinary linear model (Cornelissen
#' 2014) (eq. (50.3)):
#'
#' $$y_t = M + \beta_1 \cos\!\left(\frac{2\pi t}{24}\right) + \beta_2 \sin\!\left(\frac{2\pi t}{24}\right) + \varepsilon_t, \qquad A = \sqrt{\beta_1^2 + \beta_2^2}, \qquad \phi = \tfrac{24}{2\pi}\operatorname{atan2}(\beta_2, \beta_1)$$
#'
#' where $t$ is the time in hours, $M$ the mean level (the MESOR), $A$ the
#' **amplitude** (half the peak-to-trough difference) and $\phi$ the
#' **acrophase**, the hour of the peak. The cosine and sine columns are just
#' two more columns of the [design matrix](../../../docs/terms/design-matrix.md), so Module 11's `linear_model` fits
#' it, and an F test against the flat model asks "is there a rhythm at all?".

#+ cosinor_function
# Saved in the course library as biostat/timeseries.R
# Cosinor fit (eq. (50.3)) with Module 11's linear_model. Returns the mesor,
# amplitude, peak hour, the F-test p-value against a flat line, and the fit.
cosinor <- function(hours, y, period = 24) {
  angle <- 2 * pi * hours / period
  X <- cbind(mesor = 1, cos = cos(angle), sin = sin(angle))
  fit <- models$linear_model(X, y)
  flat <- models$linear_model(X[, 1, drop = FALSE], y)
  b1 <- fit$coef[2]
  b2 <- fit$coef[3]
  list(mesor = fit$coef[1], amplitude = sqrt(b1^2 + b2^2), peak_hour = (period / (2 * pi) * atan2(b2, b1)) %% period,
       p = models$nested_f_test(flat, fit)[["p"]], fit = fit)
}

#' `atan2(b, a)` is the angle of the point $(a, b)$, with the right quadrant;
#' `%%` is the remainder, which wraps the peak hour into 0 to 24. Twelve time
#' points over two days, two mice each:

#+ fig_cosinor
hours <- rep(seq(0, 44, by = 4), each = 2)                # every 4 h for 2 days, 2 mice per time
clock_gene <- 6 + 1.5 * cos(2 * pi * (hours - 8) / 24) + stats::rnorm(length(hours), 0, 0.6)
flat_gene <- 6 + stats::rnorm(length(hours), 0, 0.6)
rhythm <- cosinor(hours, clock_gene)
no_rhythm <- cosinor(hours, flat_gene)
for (gene in list(list("clock gene", rhythm), list("flat gene", no_rhythm))) {
  cat(sprintf("%10s: amplitude %.2f, peak at %.1f h, p = %.2g\n", gene[[1]], gene[[2]]$amplitude,
              gene[[2]]$peak_hour, gene[[2]]$p))
}

course$show_plot("cosinor", function() {
  grid <- seq(0, 48, length.out = 300)
  graphics::plot(hours, clock_gene, pch = 19, cex = 0.6, col = plots$PALETTE[["grey"]],
                 xlab = "hours since lights on", ylab = "expression (log2)",
                 main = "Cosinor fit: dashed lines mark the fitted peak")
  graphics::lines(grid, cbind(1, cos(2 * pi * grid / 24), sin(2 * pi * grid / 24)) %*% rhythm$fit$coef,
                  col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::abline(v = rhythm$peak_hour + c(0, 24), lty = 2, col = plots$PALETTE[["orange"]])
}, width = 7, height = 4)

#' **What you see.** For the clock gene the fit recovers an amplitude near 1.5
#' and a peak near hour 8, with a tiny [p-value](../../../docs/terms/p-value.md); for the flat gene the
#' amplitude is small and the test finds no rhythm. The sampling times must
#' separate the two columns: sampling only at, say, hours 0 and 12 would leave
#' the peak time undetermined. For genome-wide studies the guidelines ask for
#' more than we used here: a sample every 2 hours over two full cycles (Hughes
#' et al. 2017).
#'

#' ## 3. Markov chains
#'
#' A **Markov chain** moves between states, and the chance of the next state
#' depends only on the current one. The chances sit in a **transition
#' matrix** $\mathbf P$, where $P_{ij}$ is the probability of moving from
#' state $i$ to state $j$; each row adds up to 1. After many steps the chain
#' settles into a **long-run (stationary) distribution** $\boldsymbol\pi$ that
#' one more step does not change (eq. (50.4)):
#'
#' $$\boldsymbol\pi^\top \mathbf P = \boldsymbol\pi^\top, \qquad \sum_i \pi_i = 1$$
#'
#' where $\pi_i$ is the long-run share of time in state $i$. So
#' $\boldsymbol\pi$ is the eigenvector of $\mathbf P^\top$ with [eigenvalue](../../../docs/terms/eigenvalue-and-singular-value.md) 1
#' (Topic 16). Example: copy-number states along a tumour genome, where long
#' stretches stay in one state.

#+ markov_chain
states <- c("loss", "normal", "gain")
P <- matrix(c(0.98, 0.02, 0.00,
              0.005, 0.99, 0.005,
              0.00, 0.02, 0.98), nrow = 3, byrow = TRUE, dimnames = list(states, states))
decomposition <- eigen(t(P))
stationary <- Re(decomposition$vectors[, which.min(abs(decomposition$values - 1))])
stationary <- stationary / sum(stationary)
cat("long-run share of each state:", paste(states, round(stationary, 3), collapse = ", "), "\n")
cat("average stretch length in each state:", paste(states, round(1 / (1 - diag(P))), collapse = ", "), "\n")

#' `eigen` returns eigenvalues and eigenvectors; we take the vector whose
#' eigenvalue is 1 and scale it to add up to 1. **What you see.** The chain
#' spends about two thirds of the genome in "normal". A state that is kept
#' with probability $p$ lasts on average $1/(1 - p)$ steps: 50 probes for a
#' gain or loss, 100 for normal.
#'

#' ## 4. Hidden states: an HMM for copy number
#'
#' We never see the copy-number state directly. Each probe gives a noisy log2
#' ratio whose mean depends on the hidden state: about -1 for a loss, 0 for
#' normal, 0.58 for a gain (one extra copy, $\log_2 3/2$). This is a **hidden
#' Markov model** (Rabiner 1989): a Markov chain of hidden states, and a
#' distribution of each observation given its state. The **Viterbi algorithm**
#' finds the single most likely path of states. It walks along the probes,
#' keeping for each state the best log probability of any path that ends there
#' (eq. (50.5)):
#'
#' $$V_t(j) = \log f(y_t \mid j) + \max_i \big[V_{t-1}(i) + \log P_{ij}\big]$$
#'
#' where $f(y_t \mid j)$ is the probability density of observation $t$ in
#' state $j$ and $V_t(j)$ the best log probability of a path ending in state
#' $j$ at probe $t$. Remembering which $i$ gave each maximum lets us trace the
#' best path back from the end. We add logs rather than multiply
#' probabilities, because a product of thousands of small numbers would
#' round to zero.

#+ hmm_functions
# Saved in the course library as biostat/timeseries.R
# A path of n states (numbered from 1) from a Markov chain.
simulate_markov_chain <- function(transition, start, n) {
  path <- integer(n)
  path[1] <- start
  for (t in 2:n) path[t] <- sample(ncol(transition), 1, prob = transition[path[t - 1], ])
  path
}

# Most likely hidden state path of a Gaussian HMM (eq. (50.5)).
viterbi <- function(y, transition, means, sd, start_probabilities) {
  log_emission <- outer(y, means, function(value, mean) stats::dnorm(value, mean, sd, log = TRUE))   # probes x states
  log_transition <- log(pmax(transition, 1e-300))
  n <- length(y)
  k <- length(means)
  best <- log(start_probabilities) + log_emission[1, ]
  came_from <- matrix(0L, n, k)
  for (t in 2:n) {
    candidates <- best + log_transition              # from state i (rows) to state j (columns)
    came_from[t, ] <- apply(candidates, 2, which.max)
    best <- candidates[cbind(came_from[t, ], seq_len(k))] + log_emission[t, ]
  }
  path <- integer(n)
  path[n] <- which.max(best)
  for (t in n:2) path[t - 1] <- came_from[t, path[t]]
  path
}

#' `best + log_transition` adds the best score of each previous state (one
#' per row, recycled down the columns) to the log probability of each move;
#' `apply(candidates, 2, which.max)` picks the best previous state for each
#' current one.

#+ fig_hmm_segments
true_states <- simulate_markov_chain(P, 2, 1500)
means <- c(-1, 0, 0.58)
log_ratio <- means[true_states] + stats::rnorm(1500, 0, 0.35)
decoded <- viterbi(log_ratio, P, means, 0.35, stationary)
naive <- apply(abs(outer(log_ratio, means, "-")), 1, which.min)      # nearest mean, probe by probe
cat(sprintf("probes assigned the right state: Viterbi %.1f%%, each probe on its own %.1f%%\n",
            100 * mean(decoded == true_states), 100 * mean(naive == true_states)))

course$show_plot("hmm_segments", function() {
  graphics::plot(log_ratio, pch = 19, cex = 0.2, col = plots$PALETTE[["light"]],
                 xlab = "probe position along the chromosome", ylab = "log2 copy ratio",
                 main = "A hidden Markov model recovers the segments")
  graphics::lines(means[true_states], col = "black")
  graphics::lines(means[decoded], col = plots$PALETTE[["red"]], lty = 2, lwd = 1.5)
  graphics::legend("topright", bty = "n", cex = 0.8, lty = c(1, 2), col = c("black", plots$PALETTE[["red"]]),
                   legend = c("true state", "Viterbi path"), horiz = TRUE)
}, width = 11, height = 4)

#' **What you see.** Each probe alone is noisy: calling it by its nearest mean
#' gets many wrong. The HMM uses the fact that states come in long stretches,
#' and its path follows the true segments closely. This is the idea behind
#' copy-number callers such as QuantiSNP (Colella et al. 2007) and PennCNV
#' (Wang et al. 2007). Here the transition matrix, means and noise were known;
#' real tools estimate them from the data (with the [EM algorithm](../../../docs/terms/mixture-model-and-em.md) of Module
#' 51).
#'

#' ## What to take away
#'
#' 1. Ordered data are autocorrelated; standard errors that assume
#'    [independence](../../../docs/terms/independence-of-observations.md) are too small. Use $n_{\text{eff}}$ or a model for the
#'    correlation (Topic 14).
#' 2. A cosinor is a linear model with a cosine and a sine column; it gives
#'    amplitude, peak time and a test for rhythm.
#' 3. A Markov chain is described by its transition matrix; its long-run
#'    distribution is the eigenvector with eigenvalue 1.
#' 4. A hidden Markov model segments noisy ordered data, such as copy number,
#'    by borrowing strength from neighbours; Viterbi finds the best path.
#'
#' ## Sources
#'
#' - Bence JR (1995). Analysis of short time series: correcting for autocorrelation. *Ecology* 76(2):628-639. [doi](https://doi.org/10.2307/1941218)
#' - Colella S, et al. (2007). QuantiSNP: an objective Bayes hidden-Markov model to detect and accurately map copy number variation using SNP genotyping data. *Nucleic Acids Research* 35(6):2013-2025. [doi](https://doi.org/10.1093/nar/gkm076)
#' - Cornelissen G (2014). Cosinor-based rhythmometry. *Theoretical Biology and Medical Modelling* 11:16. [doi](https://doi.org/10.1186/1742-4682-11-16)
#' - Hughes ME, et al. (2017). Guidelines for genome-scale analysis of biological rhythms. *Journal of Biological Rhythms* 32(5):380-393. [doi](https://doi.org/10.1177/0748730417728663)
#' - Rabiner LR (1989). A tutorial on hidden Markov models and selected applications in speech recognition. *Proceedings of the IEEE* 77(2):257-286. [doi](https://doi.org/10.1109/5.18626)
#' - Wang K, et al. (2007). PennCNV: an integrated hidden Markov model designed for high-resolution copy number variation detection in whole-genome SNP genotyping data. *Genome Research* 17(11):1665-1674. [doi](https://doi.org/10.1101/gr.6861907)
#'
#' **Next:** [Module 15 Missing data and censoring](15_missing_data_and_censoring.nb.html).
