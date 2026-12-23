#' ---
#' title: "Module 13 - Generalised [linear models](../../../docs/terms/linear-regression.md)"
#' output: html_notebook
#' ---
#'

#' # Module 13: Generalised linear models
#'
#' **Curriculum link:** Topic 13, equations (13.1)-(13.12)
#' ([Topic 13](../../../docs/topics/topic-13-generalised-linear-models.md))
#' **Assumes:** `F3`, `04`, `11`, `12`.
#' **Reading order:** step 22 of 74, about 105 minutes.
#'
#' **Next:** [Module 48 Choosing a model, and ordered outcomes](48_model_selection_and_ordinal.nb.html).
#'

#' ## Where we are
#'
#' Modules 11 and 12 fitted linear models, and those assume that every
#' observation has normal noise of the same size. Two of the most common
#' kinds of data in biology break that. **Counts** (sequencing reads,
#' colonies, cells of a type) cannot be negative, and their noise grows with
#' their mean (F3, Module 04). **Yes/no outcomes** (responded, died,
#' mutated) live between 0 and 1. A straight line fitted to either can
#' predict impossible values and gets the [standard errors](../../../docs/terms/standard-error.md) wrong.
#'
#' [Generalised linear models](../../../docs/terms/generalised-linear-model.md) keep the linear predictor of
#' Module 11 and change two things: a **family** that says how the noise
#' depends on the mean, and a **link** that maps the straight line onto the
#' allowed range. They are fitted by a short loop of the weighted least
#' squares we already have. The negative binomial GLM built here is the
#' engine of RNA-seq analysis (Module 20).
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | family, [link function](../../../docs/terms/link-function.md) and [variance](../../../docs/terms/variance.md) function, eqs. (13.1)-(13.2) | functions stored in a list; functions without a name |
#' | fitting by iteratively reweighted [least squares](../../../docs/terms/least-squares.md), eqs. (13.3)-(13.5) | a model object that runs the loop and keeps every step |
#' | [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md), odds ratios and separation, eqs. (13.6)-(13.7) | |
#' | [offsets](../../../docs/terms/offset.md) for rates, eq. (13.8) | |
#' | [overdispersion](../../../docs/terms/overdispersion.md), the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) and extra zeros, eqs. (13.9)-(13.10) | a rate-ratio forest plot |
#' | Wald, likelihood-ratio and score tests; the [deviance](../../../docs/terms/deviance.md), eqs. (13.11)-(13.12) | |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
estimation <- course$library("estimation")
simulate <- course$library("simulate")

course$setup("13_generalized_linear_models")
set.seed(113)

#' ## 1. Three parts: family, linear predictor, link
#'
#' A GLM has three parts. The **linear predictor** is Module 11's
#' $\eta_i = \mathbf x_i^\top\boldsymbol\beta$. The **link** $g$ ties it to
#' the mean: $g(\mu_i) = \eta_i$, for counts usually the log (so
#' $\mu_i = e^{\eta_i}$ is always positive), for yes/no the logit. The
#' **family** is a distribution from the exponential family (eqs.
#' (13.1)-(13.2)):
#'
#' $$f(y;\theta,\varphi) = \exp\!\left\{\frac{y\theta - b(\theta)}{a(\varphi)} + c(y,\varphi)\right\}, \qquad \mathbb{E}[Y] = b'(\theta) = \mu, \quad \operatorname{Var}(Y) = b''(\theta)\,a(\varphi) = V(\mu)\,a(\varphi)$$
#'
#' where $\theta$ is the natural parameter, $\varphi$ the
#' [dispersion](../../../docs/terms/dispersion.md), $b$ a function fixed by the
#' family, and $V(\mu)$ the **variance function**: how the variance depends
#' on the mean. The normal, [Poisson](../../../docs/terms/poisson-distribution.md), [binomial](../../../docs/terms/binomial-distribution.md) and negative binomial
#' distributions all have this form; what matters in practice is $V$:
#' constant for the normal, $\mu$ for the Poisson, $\mu + \phi\mu^2$ for the
#' negative binomial, $\mu(1 - \mu)$ for the binomial. Choosing a family is
#' choosing this curve, and the mean-variance plot of Module 03 shows which
#' one the data follow.

#+ fig_variance_functions
gene_means <- matrix(rep(10^seq(0, 3, length.out = 400), 12), nrow = 400)
genes <- simulate$negative_binomial_counts(gene_means, 0.2)
course$show_plot("variance_functions", function() {
  graphics::par(mfrow = c(1, 2))
  mu <- seq(0.01, 10, length.out = 300)
  graphics::plot(mu, mu + 0.2 * mu^2, type = "l", lwd = 2, col = plots$PALETTE[["red"]],
                 xlab = "mean", ylab = "variance", main = "Each count family is a mean-variance curve")
  graphics::lines(mu, mu, lwd = 2, col = plots$PALETTE[["blue"]])
  graphics::lines(mu, rep(2, length(mu)), lwd = 2, col = plots$PALETTE[["grey"]])
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2,
                   col = c(plots$PALETTE[["grey"]], plots$PALETTE[["blue"]], plots$PALETTE[["red"]]),
                   legend = c("normal: constant", "Poisson: mu", "negative binomial: mu + 0.2 mu^2"))
  plots$mean_variance_plot(rowMeans(genes), apply(genes, 1, stats::var), dispersion = 0.2,
                           main = "400 genes x 12 samples: NB counts")
}, width = 11, height = 4)

#' **What you see.** Left, the three variance functions for counts (the
#' binomial's $\mu(1-\mu)$ lives on 0 to 1 and peaks at $\mu = 0.5$). Right,
#' the mean-variance plot of simulated RNA-seq counts (with the library's
#' `negative_binomial_counts` from Module 03): at low counts the variance
#' follows the Poisson line, at high counts it bends up along the negative
#' binomial curve. A normal model, with its flat line, fits neither.
#'

#' ## 2. Fitting a GLM: a loop of weighted least squares
#'
#' There is no one-line formula for a GLM's coefficients, but Module 11's
#' least squares gets there in a few steps. Each step makes a straight-line
#' approximation around the current fit: a **working response** $z_i$ and a
#' **working weight** $w_i$, and solves a weighted least squares (eqs.
#' (13.3)-(13.4)):
#'
#' $$z_i = \eta_i + (y_i - \mu_i)\,g'(\mu_i), \qquad w_i = \frac{1}{g'(\mu_i)^2 V(\mu_i)}, \qquad \boldsymbol\beta^{(t+1)} = (\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}\mathbf{X}^\top\mathbf{W}\mathbf{z}$$
#'
#' where $\eta_i = \mathbf x_i^\top\boldsymbol\beta$ and
#' $\mu_i = g^{-1}(\eta_i)$ come from the current coefficients, $g'$ is the
#' slope of the link, $\mathbf W$ the diagonal matrix of the weights,
#' $\mathbf z$ the vector of working responses and $t$ the step. Values with a
#' large variance get small weights. This is **iteratively reweighted least
#' squares** (IRLS; Nelder and Wedderburn 1972). At convergence the standard
#' errors come from the same matrix as in Module 11 (eq. (13.5)):
#'
#' $$\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}) = a(\varphi)(\mathbf{X}^\top\mathbf{W}\mathbf{X})^{-1}$$
#'
#' with $a(\varphi) = 1$ for the Poisson, binomial and (with its $\phi$
#' inside $V$) negative binomial.
#'
#' The link of each family comes as three small functions: the link $g$,
#' its inverse $g^{-1}$ and its slope $g'$, plus a first guess at the means
#' to start the loop from. We store them in a list, so
#' `FAMILIES$poisson$inverse` *is* the function `exp`, to be called like any
#' other. `function(mu) 1 / mu` is a function without a name: it takes `mu`
#' and returns $1/\mu$. The model object then runs the loop, keeps every
#' step in `history`, and reports what Module 11's `linear_model` reports,
#' plus the log-likelihood and the deviance (section 6).

#+ glm_function
# Saved in the course library as biostat/models.R
# The pieces of each family: link g, its inverse, its slope g', and a first
# guess at the means taken from the data.
FAMILIES <- list(
  poisson = list(link = log,
                 inverse = exp,
                 derivative = function(mu) 1 / mu,                       # slope of log(mu)
                 start = function(y) y + 0.1),
  binomial = list(link = stats::qlogis,                                  # log(mu / (1 - mu))
                  inverse = function(eta) pmin(pmax(stats::plogis(eta), 1e-10), 1 - 1e-10),
                  derivative = function(mu) 1 / (mu * (1 - mu)),         # slope of the logit
                  start = function(y) (y + 0.5) / 2)
)

# A GLM fitted by iteratively reweighted least squares (eqs. (13.3)-(13.5)).
#   family      "poisson" (log link; variance mu + dispersion * mu^2, so a
#               dispersion phi > 0 gives the negative binomial) or "binomial"
#               (logit link, y = 0 or 1)
#   dispersion  phi of the negative binomial, known (0 for the Poisson)
#   offset      log exposure added to the linear predictor (eq. (13.8))
# Returns a list: coef, se, fitted (the means), history (the coefficients
# after every step, one row each), pearson_dispersion, loglik, deviance, and
# the functions table() and ratio_intervals().
generalized_linear_model <- function(X, y, names = colnames(X), family = "poisson",
                                     dispersion = 0, offset = NULL, max_steps = 25) {
  n <- nrow(X)
  p <- ncol(X)
  if (is.null(offset)) offset <- rep(0, n)
  parts <- FAMILIES[[family]]
  variance <- function(mu) if (family == "binomial") mu * (1 - mu) else mu + dispersion * mu^2   # eq. (13.2)
  log_likelihood <- function(mu) {
    if (family == "binomial") return(sum(stats::dbinom(y, 1, mu, log = TRUE)))
    if (dispersion == 0) return(sum(stats::dpois(y, mu, log = TRUE)))
    sum(stats::dnbinom(y, size = 1 / dispersion, mu = mu, log = TRUE))
  }
  mu <- parts$start(y)                       # start from the data, as stats::glm does
  eta <- parts$link(mu)
  coef <- rep(NA, p)
  history <- NULL
  for (step in seq_len(max_steps)) {
    slope <- parts$derivative(mu)
    z <- eta - offset + (y - mu) * slope                                 # eq. (13.3)
    w <- 1 / (slope^2 * variance(mu))
    new <- as.vector(solve(t(X) %*% (w * X), t(X) %*% (w * z)))          # eq. (13.4)
    history <- rbind(history, new, deparse.level = 0)
    converged <- !anyNA(coef) && max(abs(new - coef)) < 1e-10
    coef <- new
    eta <- offset + as.vector(X %*% coef)
    mu <- parts$inverse(eta)
    if (converged) break
  }
  weights <- 1 / (parts$derivative(mu)^2 * variance(mu))
  covariance <- solve(t(X) %*% (weights * X))                            # eq. (13.5)
  se <- sqrt(diag(covariance))
  loglik <- log_likelihood(mu)
  model <- list(X = X, y = y, names = names, family = family, dispersion = dispersion, n = n, p = p,
                coef = coef, se = se, fitted = mu, history = history, covariance = covariance,
                pearson_dispersion = sum((y - mu)^2 / variance(mu)) / (n - p),            # eq. (13.9)
                loglik = loglik,
                deviance = 2 * (log_likelihood(pmax(y, 1e-12)) - loglik))                 # eq. (13.12)
  model$table <- function() {                                            # Wald tests, eq. (13.11)
    z_value <- coef / se
    data.frame(estimate = coef, SE = se, z = z_value,
               p = 2 * stats::pnorm(abs(z_value), lower.tail = FALSE), row.names = names)
  }
  # exp(coefficient) with its interval: rate ratios for the log link, odds
  # ratios for the logit link.
  model$ratio_intervals <- function(level = 0.95) {
    cutoff <- stats::qnorm(1 - (1 - level) / 2)
    lapply(seq_along(coef), function(j)
      estimation$new_interval(exp(coef[j]), exp(coef[j] - cutoff * se[j]), exp(coef[j] + cutoff * se[j]), level))
  }
  model
}

#' The loop starts from a guess at the means taken from the data
#' ($y + 0.1$ for counts, halfway between $y$ and 0.5 for yes/no), because
#' starting from all-zero coefficients can send the first step far off. A
#' few lines need a word. `stats::plogis` is the inverse logit
#' $1/(1 + e^{-\eta})$ and `stats::qlogis` the logit; `pmin` and `pmax` keep
#' the probabilities a hair away from 0 and 1 so the weights stay finite.
#' `w * X` multiplies row $i$ of `X` by $w_i$, so `t(X) %*% (w * X)` is
#' $\mathbf X^\top\mathbf W\mathbf X$ without building the $n \times n$
#' matrix $\mathbf W$. `stats::dpois(y, mu, log = TRUE)` gives the log of
#' each Poisson probability, and their sum is the log-likelihood. The
#' deviance compares the model with a "saturated" one that fits every
#' observation exactly ($\mu_i = y_i$); section 6 explains it.
#' A Poisson regression of counts on a dose, checked against `stats::glm`:

#+ fig_irls_path
n <- 200
dose <- stats::runif(n, 0, 2)
counts <- stats::rpois(n, exp(0.5 + 0.8 * dose))
X <- cbind(intercept = 1, dose = dose)
poisson_fit <- generalized_linear_model(X, counts)
reference <- stats::glm(counts ~ dose, family = stats::poisson())
comparison <- poisson_fit$table()
comparison$glm_estimate <- stats::coef(reference)
comparison$glm_SE <- summary(reference)$coefficients[, "Std. Error"]
course$show_table(comparison, digits = 5)

course$show_plot("irls_path", function() {
  steps <- seq_len(nrow(poisson_fit$history))
  graphics::plot(steps, poisson_fit$history[, 1], type = "o", pch = 19, col = plots$PALETTE[["blue"]],
                 ylim = range(poisson_fit$history, 0.5, 0.8), xlab = "IRLS step", ylab = "coefficient",
                 main = "Each weighted least-squares step moves most of the way (dotted: truth)")
  graphics::lines(steps, poisson_fit$history[, 2], type = "o", pch = 15, col = plots$PALETTE[["red"]])
  graphics::abline(h = c(0.5, 0.8), lty = 3, col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]]))
  graphics::legend("right", bty = "n", cex = 0.8, pch = c(19, 15),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]]), legend = c("intercept", "dose"))
}, width = 7, height = 3.8)

#' **What you see.** Our loop reproduces `stats::glm` to five decimals, and
#' its standard errors come from $(\mathbf X^\top\mathbf W\mathbf X)^{-1}$
#' exactly as in Module 11. From the data-based start, the first step
#' already lands close, and after three or four steps the coefficients stop
#' changing (the last steps only confirm it). They settle near, not on, the
#' true values because of sampling noise. On the log scale a dose
#' coefficient of 0.8 means that one more unit of dose multiplies the
#' expected count by $e^{0.8} \approx 2.2$.
#'

#' ### Example 1: Pearson dispersion by hand
#'
#' **Goal.** For `poisson_fit` of section 2, compute $\hat\varphi$ by
#' eq. (13.9) and compare with the model's `pearson_dispersion`.

#+ example_1
mu_hat <- poisson_fit$fitted
phi_hat <- sum((counts - mu_hat)^2 / mu_hat) / (n - 2)
cat(sprintf("by hand %.3f;  the model %.3f\n", phi_hat, poisson_fit$pearson_dispersion))

#' **What you see.** The same number twice, close to 1: those counts
#' really are Poisson.
#'
#' **Why.** For the Poisson $V(\mu) = \mu$, and the model has 2
#' coefficients. A value far above 1 would call for the negative binomial.
#'

#' ## 3. Yes/no outcomes: logistic regression
#'
#' For a yes/no outcome the mean is a probability $\pi_i$, and the logit
#' link maps it onto the whole line (eq. (13.6)):
#'
#' $$\log\frac{\pi_i}{1-\pi_i} = \mathbf{x}_i^\top\boldsymbol\beta \iff \pi_i = \frac{1}{1 + e^{-\mathbf{x}_i^\top\boldsymbol\beta}}$$
#'
#' where $\pi_i/(1 - \pi_i)$ are the **odds**. A straight line on the
#' log-odds scale becomes an S-curve on the probability scale, which never
#' leaves 0 to 1. Each coefficient is a change in log-odds, so
#' $e^{\beta_j}$ is an **odds ratio**: how many times the odds are
#' multiplied for one more unit of $x_j$. Five hundred patients, a marker,
#' and whether each responded to treatment:

#+ fig_logistic
marker <- stats::rnorm(500)
responded <- stats::rbinom(500, 1, stats::plogis(-0.5 + 1.2 * marker))
X_logit <- cbind(intercept = 1, marker = marker)
logistic <- generalized_linear_model(X_logit, responded, family = "binomial")
odds_ratio <- logistic$ratio_intervals()[[2]]
cat("odds ratio per unit of marker:", estimation$interval_text(odds_ratio), "\n")

course$show_plot("logistic", function() {
  graphics::plot(marker, responded + stats::runif(500, -0.03, 0.03), pch = 19, cex = 0.4,
                 col = grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.5),
                 xlab = "marker", ylab = "probability of responding",
                 main = "Logistic fit: probabilities stay between 0 and 1")
  grid <- seq(-3, 3, length.out = 200)
  graphics::lines(grid, FAMILIES$binomial$inverse(logistic$coef[1] + logistic$coef[2] * grid),
                  col = plots$PALETTE[["blue"]], lwd = 2)
})

#' **What you see.** Each grey dot is a patient (responders at 1,
#' non-responders at 0, jittered); the S-curve is the fitted probability. The
#' odds ratio is about 3.4 per unit of marker (the true value is
#' $e^{1.2} = 3.32$): each unit multiplies the *odds* of responding by 3.4,
#' not the probability. Odds ratios and risk ratios agree only when the
#' outcome is rare (Example 2; Zhang and Yu 1998). Odds ratios have a second
#' surprise: adding a [covariate](../../../docs/terms/covariate.md) changes them even when that covariate is
#' unrelated to the marker (they are "non-collapsible"), so a shift in an odds
#' ratio is not by itself a sign of [confounding](../../../docs/terms/confounder.md) (Greenland et al. 1999; Norton
#' and Dowd 2018).
#'
#' **When a predictor separates the outcomes perfectly**, for instance every
#' patient with a marker above 0 responded and none below, the [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md)
#' keeps rising as the coefficient grows: there is no finite estimate. Our
#' loop shows it, as the coefficient climbs at every step:

#+ separation
separated <- as.numeric(marker > 0)
runaway <- generalized_linear_model(X_logit, separated, family = "binomial", max_steps = 12)
cat("marker coefficient after each step:", round(runaway$history[, 2], 1), "\n")
cat(sprintf("its standard error: %.3g\n", runaway$se[2]))

#' **What you see.** The coefficient grows by about half with every step and
#' never settles; its "standard error" is meaningless. (`stats::glm` warns
#' "fitted probabilities numerically 0 or 1 occurred" in this situation.)
#' Firth's penalised likelihood (eq. (13.7)) fixes this by adding a term
#' that pulls the estimate back to a finite value:
#'
#' $$\ell^{*}(\boldsymbol\beta) = \ell(\boldsymbol\beta) + \tfrac12\log\big|\mathcal{I}(\boldsymbol\beta)\big|$$
#'
#' where $\ell$ is the log-likelihood and $\mathcal I$ the Fisher information
#' (Topic 4). Separation is common with small samples and strong markers;
#' Firth regression (package `logistf`) is the usual remedy (Firth 1993;
#' Heinze and Schemper 2002).
#'

#' ### Example 2: Odds ratio versus risk ratio
#'
#' **Goal.** At a baseline risk of 40%, compute the risk after
#' multiplying the odds by 2, and the resulting risk ratio.

#+ example_2
p0 <- 0.4
odds0 <- p0 / (1 - p0)
odds1 <- odds0 * 2
p1 <- odds1 / (1 + odds1)
cat(sprintf("new risk %.3f;  risk ratio %.2f\n", p1, p1 / p0))

#' **What you see.** A new risk of 0.571 and a risk ratio of 1.43: an
#' odds ratio of 2 is not a doubling of risk.
#'
#' **Why.** Odds and probabilities agree only for rare outcomes: at
#' a baseline risk of 1%, doubling the odds gives a risk of 1.98%, almost a
#' doubling. At 40% it is far from one.
#'

#' ## 4. Counts per exposure: offsets
#'
#' A count depends on how hard you looked: reads on sequencing depth, events
#' on follow-up time. To compare **rates**, add the log of the exposure
#' $t_i$ to the linear predictor with its coefficient fixed at 1 (eq. (13.8)):
#'
#' $$\log\mathbb{E}[Y_i] = \log t_i + \mathbf{x}_i^\top\boldsymbol\beta$$
#'
#' so that $\log(\mathbb{E}[Y_i]/t_i) = \mathbf x_i^\top\boldsymbol\beta$: the
#' coefficients act on the rate. Two groups with the *same* rate, but group B
#' sequenced about twice as deeply:

#+ fig_offset
group_b <- rep(c(0, 1), each = 50)
depth <- ifelse(group_b == 1, 2, 1) * stats::runif(100, 0.8, 1.2)
reads <- stats::rpois(100, 20 * depth)
X_groups <- cbind(intercept = 1, "B vs A" = group_b)
without_offset <- generalized_linear_model(X_groups, reads)
with_offset <- generalized_linear_model(X_groups, reads, offset = log(depth))
for (fit_name in c("without_offset", "with_offset")) {
  fit <- get(fit_name)
  cat(sprintf("%15s: rate ratio B/A %s, p = %.2g\n", fit_name,
              estimation$interval_text(fit$ratio_intervals()[[2]]), fit$table()$p[2]))
}

course$show_plot("offset", function() {
  graphics::plot(depth, reads, pch = 19, cex = 0.7,
                 col = ifelse(group_b == 1, plots$PALETTE[["red"]], plots$PALETTE[["blue"]]),
                 xlab = "sequencing depth", ylab = "count", main = "B has more reads, not a higher rate")
  graphics::abline(0, 20, lty = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, pch = c(19, 19, NA), lty = c(NA, NA, 2),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]], "black"),
                   legend = c("group A", "group B", "the same rate for both groups"))
}, width = 7, height = 4)

#' **What you see.** Without the offset B looks almost twice as high, with a tiny
#' [p-value](../../../docs/terms/p-value.md), purely from sequencing depth. With the offset the rate ratio is
#' about 1. Both groups lie on the same line of counts against depth. Never
#' divide counts by depth yourself before a count model: the offset keeps
#' the counting noise right. (`get(fit_name)` fetches the object whose name
#' is in `fit_name`.)
#'

#' ## 5. Overdispersion and the negative binomial
#'
#' Real biological counts vary more than the Poisson allows, because
#' samples differ (F3). The Pearson statistic measures by how much
#' (eq. (13.9)):
#'
#' $$\hat\varphi = \frac{1}{n-p}\sum_{i=1}^{n}\frac{(y_i-\hat\mu_i)^2}{V(\hat\mu_i)}$$
#'
#' where $\hat\mu_i$ is the fitted mean and $V$ the family's variance
#' function: about 1 if the family is right. Five hundred small experiments
#' with **no** group effect, two groups of 10 samples, counts with
#' negative-binomial noise ($\phi = 0.5$): how often does each model find a
#' "significant" difference?

#+ fig_overdispersion
X_null <- cbind(intercept = 1, group = rep(c(0, 1), each = 10))
null_runs <- t(vapply(1:500, function(run) {
  y_null <- as.vector(simulate$negative_binomial_counts(matrix(100, nrow = 20, ncol = 1), 0.5))
  poisson_null <- generalized_linear_model(X_null, y_null)
  nb_null <- generalized_linear_model(X_null, y_null, dispersion = 0.5)
  z_quasi <- poisson_null$coef[2] / (poisson_null$se[2] * sqrt(poisson_null$pearson_dispersion))
  c(dispersion = poisson_null$pearson_dispersion,
    poisson = poisson_null$table()$p[2] < 0.05,
    quasi = 2 * stats::pnorm(abs(z_quasi), lower.tail = FALSE) < 0.05,
    nb = nb_null$table()$p[2] < 0.05)
}, c(dispersion = 0, poisson = 0, quasi = 0, nb = 0)))
course$show_table(data.frame(model = c("Poisson", "quasi-Poisson", "negative binomial"),
                             false_positive_rate = colMeans(null_runs[, c("poisson", "quasi", "nb")]),
                             row.names = NULL))

course$show_plot("overdispersion", function() {
  graphics::hist(null_runs[, "dispersion"], breaks = 40, col = plots$PALETTE[["orange"]], border = "white",
                 xlim = range(0, null_runs[, "dispersion"]), xlab = "Pearson dispersion of the Poisson fit",
                 ylab = "simulated experiments", main = "Counts vary far more than the Poisson allows")
  graphics::abline(v = 1, lty = 2, lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, lty = 2, lwd = 2,
                   legend = "expected if the Poisson were right")
}, width = 7, height = 3.8)

#' **What you see.** The Pearson dispersion of the Poisson fit is about 50,
#' not 1: with a mean of 100, $\phi = 0.5$ adds $0.5 \times 100^2 = 5{,}000$
#' to a Poisson variance of 100. The Poisson model therefore understates every
#' variance about fiftyfold, its standard errors about $\sqrt{50} \approx 7$
#' times, and calls most null experiments significant. Two repairs work.
#' **Quasi-Poisson** keeps the Poisson fit and multiplies every standard error
#' by $\sqrt{\hat\varphi}$. The **negative binomial**, with the right $\phi$,
#' is a real likelihood whose variance grows like the data's. Both hold the
#' false positive rate near 5%. In practice $\phi$ is estimated from the data,
#' gene by gene with [shrinkage](../../../docs/terms/shrinkage-and-empirical-bayes.md) (Love et al. 2014; Module 20); `MASS::glm.nb`
#' estimates one $\phi$ for a single response.
#'
#' Some count data also have *more zeros* than even the negative binomial
#' expects, because a separate process switches some samples off. A
#' [zero-inflated](../../../docs/terms/zero-inflation.md) model mixes a spike of extra zeros (share $\pi$) with the
#' count distribution (eq. (13.10)):
#'
#' $$\Pr(Y=0) = \pi + (1-\pi)f(0;\mu), \qquad \Pr(Y=y) = (1-\pi)f(y;\mu),\ y>0$$
#'
#' where $f$ is the Poisson or negative binomial. For [UMI](../../../docs/terms/umi.md) single-cell data the
#' negative binomial alone usually explains the zeros (Townes et al. 2019;
#' Topic 42), so check before reaching for it.
#'

#' ## 6. Testing a term, and the deviance
#'
#' Is the marker of section 3 related to the response at all? Three
#' standard tests answer the same question, $H_0: \boldsymbol\beta_S = \mathbf 0$,
#' by looking at the log-likelihood curve in three places (eq. (13.11)):
#'
#' $$\text{Wald: } \hat{\boldsymbol\beta}_S^\top\widehat{\operatorname{Var}}(\hat{\boldsymbol\beta}_S)^{-1}\hat{\boldsymbol\beta}_S, \quad \text{LRT: } 2\big(\ell_1 - \ell_0\big), \quad \text{Score: } U(\boldsymbol\beta_0)^\top\mathcal{I}^{-1}U(\boldsymbol\beta_0)$$
#'
#' where $S$ is the set of coefficients tested, $\ell_1$ and $\ell_0$ the
#' maximised log-likelihoods with and without them, $U$ the score (the slope
#' of the log-likelihood) and $\mathcal I$ the information (Module 04), both
#' at the null fit $\boldsymbol\beta_0$. **Wald** asks how far the estimate
#' is from 0 in standard errors, the **[likelihood-ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md)** (LRT) how much
#' higher the log-likelihood climbs, and the **score** test how steep the
#' log-likelihood is at the null. All three are about $\chi^2$ with $|S|$
#' [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) when the null is true. For logistic regression the
#' score is $\mathbf X^\top(\mathbf y - \boldsymbol\mu_0)$ and the information
#' $\mathbf X^\top\mathbf W_0\mathbf X$, with the weights $\mu_0(1 - \mu_0)$ of
#' the null fit. The **deviance** measures how far a model falls short of a
#' perfect fit (eq. (13.12)):
#'
#' $$D = 2\big(\ell_{\text{saturated}} - \ell_{\text{model}}\big)$$
#'
#' where the saturated model has one parameter per observation and fits
#' every $y_i$ exactly. It plays the role of the [residual](../../../docs/terms/residual.md) sum of squares, and
#' the drop in deviance between nested models is the LRT.

#+ fig_ratio_forest
intercept_only <- generalized_linear_model(matrix(1, nrow = 500, ncol = 1), responded,
                                           names = "intercept", family = "binomial")
wald <- (logistic$coef[2] / logistic$se[2])^2
lrt <- 2 * (logistic$loglik - intercept_only$loglik)
mu0 <- intercept_only$fitted
score <- t(X_logit) %*% (responded - mu0)
information <- t(X_logit) %*% ((mu0 * (1 - mu0)) * X_logit)
score_test <- as.numeric(t(score) %*% solve(information, score))
cat(sprintf("Wald %.2f, LRT %.2f, score %.2f (chi-square, 1 df each)\n", wald, lrt, score_test))
cat(sprintf("deviance: intercept only %.1f, with marker %.1f; drop = %.2f = the LRT\n",
            intercept_only$deviance, logistic$deviance, intercept_only$deviance - logistic$deviance))

course$show_plot("ratio_forest", function() {
  graphics::par(mar = c(4.5, 15, 3, 1))
  plots$interval_plot(list(poisson_fit$ratio_intervals()[[2]], without_offset$ratio_intervals()[[2]],
                           with_offset$ratio_intervals()[[2]], logistic$ratio_intervals()[[2]]),
                      labels = c("dose (rate ratio)", "B vs A, no offset (rate ratio)",
                                 "B vs A, offset (rate ratio)", "marker (odds ratio)"),
                      reference = 1, log = "x", xlab = "ratio (1 = no effect)",
                      main = "Ratios with 95% intervals, on a log scale")
}, width = 7, height = 3.2)

#' **What you see.** All three tests reject the null overwhelmingly, but their
#' sizes differ: the Wald statistic is the smallest and the LRT the largest.
#' For a strong effect like this one (odds ratio 3.3) the Wald test
#' understates the evidence, because the standard error grows with the effect;
#' near separation it can lose [power](../../../docs/terms/power.md) entirely (the Hauck-Donner effect; Hauck
#' and Donner 1977). For small effects the three nearly coincide; when they
#' disagree, trust the LRT. The drop in deviance from adding the marker is
#' exactly the LRT statistic. The forest plot gathers the module's ratios: on
#' a log scale an effect and its inverse (2 and 0.5) sit the same distance
#' from 1, which is why ratios are always plotted that way. The offset model's
#' interval sits on 1, the others well away from it.
#'

#' ### Example 3: Does the offset matter for a real difference?
#'
#' **Goal.** Make group B's true rate 1.5 times A's (`20 * 1.5` per unit
#' depth), keep B's deeper sequencing, and fit the model with the offset.

#+ example_3
rate <- ifelse(group_b == 1, 20 * 1.5, 20)
reads_real <- stats::rpois(100, rate * depth)
fit_real <- generalized_linear_model(X_groups, reads_real, offset = log(depth))
cat("rate ratio B/A:", estimation$interval_text(fit_real$ratio_intervals()[[2]]), "\n")

#' **What you see.** A rate ratio near the true 1.5 (sampling noise
#' moves it a little), with an interval that excludes 1.
#'
#' **Why.** With the offset the model compares counts per unit of
#' depth, so it recovers the true 1.5. Without it, it would report about 3
#' (1.5 for the rate times 2 for the depth).
#'

#' ## What to take away
#'
#' 1. A GLM = a family (a variance function) + a linear predictor + a link.
#' 2. It is fitted by repeated weighted least squares (IRLS).
#' 3. In logistic regression $e^\beta$ is an odds ratio, not a risk ratio;
#'    perfect separation needs Firth's penalty.
#' 4. Use an offset for exposure (depth, time); never divide counts yourself.
#' 5. Check overdispersion; biological counts need the negative binomial.
#' 6. Prefer the likelihood-ratio test; the deviance is the GLM's residual
#'    sum of squares.
#'
#' ## Sources
#'
#' - Firth D (1993). Bias reduction of maximum likelihood estimates. *Biometrika* 80(1):27-38. [doi](https://doi.org/10.1093/biomet/80.1.27)
#' - Greenland S, Pearl J, Robins JM (1999). Confounding and collapsibility in causal inference. *Statistical Science* 14(1):29-46. [doi](https://doi.org/10.1214/ss/1009211805)
#' - Hauck WW, Donner A (1977). Wald's test as applied to hypotheses in logit analysis. *Journal of the American Statistical Association* 72(360a):851-853. [doi](https://doi.org/10.1080/01621459.1977.10479969)
#' - Heinze G, Schemper M (2002). A solution to the problem of separation in logistic regression. *Statistics in Medicine* 21(16):2409-2419. [doi](https://doi.org/10.1002/sim.1047)
#' - Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550. [doi](https://doi.org/10.1186/s13059-014-0550-8)
#' - Nelder JA, Wedderburn RWM (1972). Generalized linear models. *Journal of the Royal Statistical Society A* 135(3):370-384. [doi](https://doi.org/10.2307/2344614)
#' - Norton EC, Dowd BE (2018). Log odds and the interpretation of logit models. *Health Services Research* 53(2):859-878. [doi](https://doi.org/10.1111/1475-6773.12712)
#' - Townes FW, Hicks SC, Aryee MJ, Irizarry RA (2019). Feature selection and dimension reduction for single-cell RNA-Seq based on a multinomial model. *Genome Biology* 20:295. [doi](https://doi.org/10.1186/s13059-019-1861-6)
#' - Zhang J, Yu KF (1998). What's the relative risk? A method of correcting the odds ratio in cohort studies of common outcomes. *JAMA* 280(19):1690-1691. [doi](https://doi.org/10.1001/jama.280.19.1690)
#'
#' **Next:** [Module 48 Choosing a model, and ordered outcomes](48_model_selection_and_ordinal.nb.html).
