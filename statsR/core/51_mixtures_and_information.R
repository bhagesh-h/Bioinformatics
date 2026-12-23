#' ---
#' title: "Module 51 - Mixtures, the [EM algorithm](../../../docs/terms/mixture-model-and-em.md), and information"
#' output: html_notebook
#' ---
#'

#' # Module 51: Mixtures, the EM algorithm, and information
#'
#' **Curriculum link:** Topic 51, equations (51.1)-(51.6)
#' ([Topic 51](../../../docs/topics/topic-51-mixtures-the-em-algorithm-and-information.md))
#' **Assumes:** `04`, `10`, `48`.
#' **Reading order:** step 31 of 74, about 60 minutes.
#'
#' **Next:** [Module 19 Batch effects](19_batch_effects.nb.html).
#'

#' ## Where we are
#'
#' Some measurements come from two or more hidden groups mixed together: a
#' surface marker that is "off" in some cells and "on" in others, a
#' methylation site that is unmethylated on one [allele](../../../docs/terms/allele.md) and methylated on the
#' other. The [histogram](../../../docs/terms/histogram.md) has two humps, and we want to know the groups without
#' being told who belongs where. A **mixture model** describes this, and the
#' **EM algorithm** fits it by alternating two easy steps. The same EM idea
#' fits the [hidden Markov models](../../../docs/terms/hidden-markov-model.md) of Module 50.
#'
#' The second half of the module measures **information**: how uncertain a
#' distribution is ([entropy](../../../docs/terms/entropy.md)), how different two distributions are (KL
#' divergence), and how much one variable tells you about another (mutual
#' information), which catches relationships that [correlation](../../../docs/terms/correlation.md) misses.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [Gaussian](../../../docs/terms/normal-distribution.md) mixture models, eq. (51.1) | |
#' | the EM algorithm: responsibilities and weighted updates, eq. (51.2) | `sweep`, `colSums` |
#' | label switching; choosing the number of groups with [BIC](../../../docs/terms/aic-and-bic.md) | |
#' | entropy, and the methylation entropy used in clock papers, eqs. (51.3)-(51.4) | |
#' | [KL divergence](../../../docs/terms/kullback-leibler-divergence.md) as an expected log ratio, eq. (51.5) | |
#' | [mutual information](../../../docs/terms/mutual-information.md) for non-linear association, eq. (51.6) | `table` of binned values |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library

course$setup("51_mixtures_and_information")
set.seed(51)

#' ## 1. Two hidden groups: a Gaussian mixture
#'
#' A flow cytometry marker (on the arcsinh scale, Topic 22) is measured in
#' 2,000 cells. About 30% of cells express it. A **Gaussian mixture** says
#' each value comes from component $k$ with probability $\pi_k$, and within
#' that component it is normal (eq. (51.1)):
#'
#' $$f(y) = \sum_{k=1}^{K} \pi_k\, \phi(y;\, \mu_k, \sigma_k^2)$$
#'
#' where $K$ is the number of components, $\pi_k$ the mixing proportions
#' (they add up to 1), and $\phi(y; \mu, \sigma^2)$ the normal density with
#' mean $\mu$ and [variance](../../../docs/terms/variance.md) $\sigma^2$.

#+ data
is_positive <- stats::runif(2000) < 0.3
marker <- ifelse(is_positive, stats::rnorm(2000, 3, 0.6), stats::rnorm(2000, 1, 0.5))

#' ## 2. Fitting it: the EM algorithm
#'
#' If we knew which cell belonged to which group, fitting would be easy: a
#' mean and an SD per group. If we knew the parameters, we could work out each
#' cell's chance of belonging to each group. **EM** (expectation-maximisation;
#' Dempster et al. 1977) alternates the two (eq. (51.2)):
#'
#' $$\text{E-step: } \gamma_{ik} = \frac{\pi_k\,\phi(y_i; \mu_k, \sigma_k^2)}{\sum_{l}\pi_l\,\phi(y_i; \mu_l, \sigma_l^2)}, \qquad \text{M-step: } \pi_k = \frac{1}{n}\sum_i \gamma_{ik},\quad \mu_k = \frac{\sum_i \gamma_{ik} y_i}{\sum_i \gamma_{ik}},\quad \sigma_k^2 = \frac{\sum_i \gamma_{ik}(y_i - \mu_k)^2}{\sum_i \gamma_{ik}}$$
#'
#' where $\gamma_{ik}$, the **responsibility**, is the probability that cell
#' $i$ belongs to component $k$ given the current parameters, and $n$ the
#' number of cells. The M-step is a weighted mean and variance, each cell
#' counted by its responsibility. Each round can only raise the
#' log-likelihood, so EM climbs steadily to a maximum (perhaps a local one:
#' try a few starting points).

#+ em_function
# Saved in the course library as biostat/mixtures.R
# Fit a 1-D Gaussian mixture by EM (eqs. (51.1)-(51.2)). Returns weights,
# means, sds (sorted by mean), the responsibilities, the log-likelihood after
# each step, and the number of parameters.
gaussian_mixture_em <- function(y, n_components, max_steps = 500, tolerance = 1e-8) {
  means <- sample(y, n_components)                        # start: random data points
  sds <- rep(stats::sd(y), n_components)
  weights <- rep(1 / n_components, n_components)
  history <- numeric(0)
  for (step in seq_len(max_steps)) {
    density <- sapply(seq_len(n_components), function(k) weights[k] * stats::dnorm(y, means[k], sds[k]))
    total <- rowSums(density)
    history <- c(history, sum(log(total)))
    responsibility <- density / total                     # E-step (each row divided by its total)
    size <- colSums(responsibility)                       # M-step
    weights <- size / length(y)
    means <- colSums(responsibility * y) / size
    sds <- sqrt(colSums(responsibility * outer(y, means, "-")^2) / size)
    if (step > 1 && history[step] - history[step - 1] < tolerance) break
  }
  order <- order(means)                     # fix the labels: component 1 has the lowest mean
  list(weights = weights[order], means = means[order], sds = sds[order],
       responsibility = responsibility[, order, drop = FALSE], loglik = history,
       n_parameters = 3 * n_components - 1)
}

#' `sapply` builds the cells-by-components table of weighted densities.
#' `density / total` divides each row by its own total, because R recycles the
#' vector `total` down the columns. The last lines sort the components by
#' their means. Without that, a refit could call the "on" group component 1
#' one time and component 2 the next: **label switching**. The labels carry no
#' meaning of their own. (Sorting is enough here; for Bayesian mixtures it can
#' fail, Stephens 2000.) R's base installation has no mixture fitter, so we
#' compare with the truth used to simulate.

#+ fig_mixture_em
mixture <- gaussian_mixture_em(marker, 2)
course$show_table(data.frame(EM = c(mixture$weights, mixture$means, mixture$sds), truth = c(0.7, 0.3, 1, 3, 0.5, 0.6),
                             row.names = c("weight off", "weight on", "mean off", "mean on", "SD off", "SD on")), digits = 3)
called_on <- mixture$responsibility[, 2] > 0.5
cat(sprintf("cells called 'on': %.1f%%;  agreement with the true group: %.1f%%\n",
            100 * mean(called_on), 100 * mean(called_on == is_positive)))

course$show_plot("mixture_em", function() {
  graphics::par(mfrow = c(1, 2))
  grid <- seq(min(marker), max(marker), length.out = 300)
  graphics::hist(marker, breaks = 60, freq = FALSE, col = plots$PALETTE[["light"]], border = "white",
                 xlab = "marker (arcsinh)", main = "Two Gaussian components fitted by EM")
  for (k in 1:2) graphics::lines(grid, mixture$weights[k] * stats::dnorm(grid, mixture$means[k], mixture$sds[k]),
                                 col = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]])[k], lwd = 2)
  graphics::plot(mixture$loglik, type = "o", pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]],
                 xlab = "EM step", ylab = "log-likelihood", main = "Each EM step raises the log-likelihood")
}, width = 11, height = 4)

#' **What you see.** EM recovers the true proportions, means and SDs closely.
#' Calling a cell "on" when its responsibility passes 0.5 matches the true
#' groups for most cells; the rest sit in the overlap, where no rule can be
#' sure. The responsibility says how sure we are, which a hard gate does not.
#' Lo et al. (2008) gate real flow cytometry data with a mixture model fitted
#' by EM. The log-likelihood rises at every step and flattens out.
#'
#' **How many components?** The log-likelihood always rises with more
#' components, so use BIC (Module 48), with $3K - 1$ parameters:

#+ bic
bic <- vapply(1:4, function(k) {
  fit <- if (k == 1) list(loglik = sum(stats::dnorm(marker, mean(marker), sqrt(mean((marker - mean(marker))^2)), log = TRUE)))
         else gaussian_mixture_em(marker, k)
  -2 * utils::tail(fit$loglik, 1) + (3 * k - 1) * log(length(marker))
}, numeric(1))
cat("BIC by number of components:", paste(1:4, round(bic, 1), sep = ": ", collapse = ", "), "\n")

#' With one component the fit is simply the normal distribution with the
#' sample mean and SD. **What you see.** BIC is lowest at 2 components, the
#' true number.
#'

#' ### Example 1: One cell's responsibility by hand
#'
#' **Goal.** Using the fitted mixture, compute by eq. (51.2) the probability
#' that a cell with marker value 2.0 is "on".

#+ example_1
weighted <- mixture$weights * stats::dnorm(2, mixture$means, mixture$sds)
cat(sprintf("P(on | marker = 2.0) = %.3f\n", weighted[2] / sum(weighted)))

#' **What you see.** A probability well away from 0 and 1.
#'
#' **Why.** A value of 2.0 sits between the two humps, so either group could
#' have produced it; the responsibility weighs each group's height there by
#' how common the group is.
#'

#' ## 3. Entropy: how uncertain is a distribution?
#'
#' **Entropy** measures how unpredictable a variable is (eq. (51.3)):
#'
#' $$H(X) = -\sum_x p(x) \log_2 p(x)$$
#'
#' where $p(x)$ is the probability of outcome $x$; the unit is bits when the
#' log is base 2. A coin that always lands heads has $H = 0$; a fair coin has
#' $H = 1$ bit, the most for two outcomes.
#'
#' Methylation clock papers summarise a whole methylome by its **normalised
#' Shannon entropy** (Hannum et al. 2013) (eq. (51.4)). Each [CpG](../../../docs/terms/cpg.md) $j$ has a
#' methylation level $\beta_j$ between 0 and 1, read as the chance that a copy
#' is methylated:
#'
#' $$H_{\text{methylome}} = \frac{1}{N}\sum_{j=1}^{N} \Big[-\beta_j \log_2 \beta_j - (1 - \beta_j)\log_2(1 - \beta_j)\Big]$$
#'
#' where $N$ is the number of CpGs. Each term is between 0 (fully methylated
#' or unmethylated: certain) and 1 (half methylated: most uncertain). With
#' age, sites drift toward intermediate values, and entropy rises. The link is
#' clear but weak: Hannum et al. (2013) found a correlation of 0.21 between
#' entropy and age in blood. (Jenkinson et al. 2017 compute entropy from
#' sequencing reads.)

#+ entropy_functions
# Saved in the course library as biostat/mixtures.R
# Shannon entropy in bits (eq. (51.3)); zero probabilities contribute 0.
entropy <- function(probabilities) {
  p <- probabilities[probabilities > 0]
  -sum(p * log2(p)) + 0         # + 0 turns -0 into 0
}

# Normalised Shannon entropy of a set of methylation levels (eq. (51.4)).
methylome_entropy <- function(beta) {
  beta <- pmin(pmax(beta, 1e-12), 1 - 1e-12)
  mean(-beta * log2(beta) - (1 - beta) * log2(1 - beta))
}

#+ entropy
cat(sprintf("entropy: certain coin %.2f bits, fair coin %.2f, fair four-sided die %.2f\n",
            entropy(c(1, 0)), entropy(c(0.5, 0.5)), entropy(rep(0.25, 4))))
young <- stats::rbeta(5000, 0.5, 0.5)                 # most sites near 0 or 1
old <- 0.85 * young + 0.15 * stats::rbeta(5000, 2, 2)  # older: sites drift toward the middle
cat(sprintf("methylome entropy: young %.3f, old %.3f\n", methylome_entropy(young), methylome_entropy(old)))

#' **What you see.** One fair four-sided die carries 2 bits, two coins' worth.
#' The "old" methylome, whose sites have drifted toward the middle, has a
#' higher entropy: it carries less definite information per site.
#'

#' ## 4. KL divergence: how different are two distributions?
#'
#' The **Kullback-Leibler divergence** from $q$ to $p$ is the average of
#' $\log p(x)/q(x)$ when $x$ comes from $p$ (eq. (51.5)):
#'
#' $$D_{\text{KL}}(p \,\|\, q) = \sum_x p(x) \log\frac{p(x)}{q(x)} \;\ge\; 0$$
#'
#' where $p$ and $q$ are two distributions over the same outcomes. It is 0
#' only when they are equal, and it is not symmetric. It is the expected
#' log-likelihood ratio: how much evidence per observation, on average, data
#' from $p$ give against $q$. That makes it the natural link to [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md):
#' maximising a likelihood is the same as minimising the KL divergence from
#' the data's distribution to the model.

#+ kl
p <- c(0.5, 0.3, 0.2)
q <- c(0.4, 0.4, 0.2)
cat(sprintf("KL(p || q) = %.4f nats, KL(q || p) = %.4f nats: not symmetric\n", sum(p * log(p / q)), sum(q * log(q / p))))

#' **What you see.** Two small, unequal numbers: swapping $p$ and $q$ changes
#' the answer. With natural logs the unit is the nat; divide by $\log 2$ for
#' bits.
#'

#' ## 5. Mutual information: association that correlation misses
#'
#' **Mutual information** is the KL divergence between the joint
#' distribution of $X$ and $Y$ and what it would be if they were independent
#' (eq. (51.6)):
#'
#' $$I(X; Y) = \sum_{x, y} p(x, y) \log_2\frac{p(x, y)}{p(x)\,p(y)}$$
#'
#' where $p(x, y)$ is the joint probability and $p(x)$, $p(y)$ the marginal
#' ones. It is zero only for independence, and it detects any kind of
#' dependence, not just straight lines. For continuous data we estimate it
#' by binning both variables (a 2-D histogram); the estimate is [biased](../../../docs/terms/bias.md)
#' upwards, so we compare it with values from shuffled data, which show what
#' "no association" gives.

#+ mi_function
# Saved in the course library as biostat/mixtures.R
# Binned estimate of the mutual information in bits (eq. (51.6)).
mutual_information <- function(x, y, n_bins = 10) {
  joint <- table(cut(x, n_bins), cut(y, n_bins))
  joint <- joint / sum(joint)
  independent <- outer(rowSums(joint), colSums(joint))
  keep <- joint > 0
  sum(joint[keep] * log2(joint[keep] / independent[keep]))
}

#+ fig_mutual_information
x <- stats::runif(500, -2, 2)
pairs <- list("straight line" = 0.8 * x + stats::rnorm(500, 0, 0.6), "U shape" = x^2 + stats::rnorm(500, 0, 0.6),
              "no relation" = stats::rnorm(500))
results <- do.call(rbind, lapply(names(pairs), function(name) {
  y <- pairs[[name]]
  observed <- mutual_information(x, y)
  shuffled <- replicate(200, mutual_information(x, sample(y)))
  data.frame(relationship = name, pearson_r = stats::cor(x, y), mutual_information = observed,
             permutation_p = (1 + sum(shuffled >= observed)) / 201)
}))
course$show_table(results, digits = 3)

course$show_plot("mutual_information", function() {
  graphics::par(mfrow = c(1, 3))
  for (k in seq_along(pairs)) {
    graphics::plot(x, pairs[[k]], pch = 19, cex = 0.4, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.5),
                   xlab = "x", ylab = "y", main = sprintf("%s: r = %.2f, MI = %.2f", names(pairs)[k],
                                                          results$pearson_r[k], results$mutual_information[k]))
  }
}, width = 12, height = 3.6)

#' `cut(x, 10)` puts each value into one of 10 equal-width bins, and `table`
#' counts the pairs of bins. **What you see.** For the straight line both
#' measures see the association. For the U shape the correlation is near 0,
#' yet the mutual information is large and the [permutation test](../../../docs/terms/permutation-test.md) is clear: $y$
#' depends strongly on $x$, just not linearly. With no relation, the mutual
#' information is small and no larger than in shuffled data. Some gene network
#' tools use mutual information for this reason (Steuer et al. 2002; ARACNE,
#' Margolin et al. 2006). It is not always worth it: in a comparison on eight
#' expression data sets, a robust correlation did as well or better, because
#' most gene pairs that vary together do so along a rising or falling line
#' (Song et al. 2012).
#'

#' ## What to take away
#'
#' 1. A mixture model explains a many-humped distribution as hidden groups;
#'    EM fits it by alternating responsibilities and weighted means.
#' 2. Component labels are arbitrary (label switching); sort them by a
#'    parameter. Choose the number of components with BIC.
#' 3. Entropy measures uncertainty; methylome entropy rises as sites drift
#'    toward 50%.
#' 4. KL divergence is the expected log-likelihood ratio between two
#'    distributions; it is not symmetric.
#' 5. Mutual information detects any dependence, including shapes that
#'    correlation misses; judge it against shuffled data.
#'
#' ## Sources
#'
#' - Dempster AP, Laird NM, Rubin DB (1977). Maximum likelihood from incomplete data via the EM algorithm. *Journal of the Royal Statistical Society B* 39(1):1-22. [doi](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)
#' - Hannum G, et al. (2013). Genome-wide methylation profiles reveal quantitative views of human aging rates. *Molecular Cell* 49(2):359-367. [doi](https://doi.org/10.1016/j.molcel.2012.10.016)
#' - Jenkinson G, Pujadas E, Goutsias J, Feinberg AP (2017). Potential energy landscapes identify the information-theoretic nature of the epigenome. *Nature Genetics* 49(5):719-729. [doi](https://doi.org/10.1038/ng.3811)
#' - Lo K, Brinkman RR, Gottardo R (2008). Automated gating of flow cytometry data via robust model-based clustering. *Cytometry Part A* 73(4):321-332. [doi](https://doi.org/10.1002/cyto.a.20531)
#' - Margolin AA, et al. (2006). ARACNE: an algorithm for the reconstruction of gene regulatory networks in a mammalian cellular context. *BMC Bioinformatics* 7(Suppl 1):S7. [doi](https://doi.org/10.1186/1471-2105-7-S1-S7)
#' - Song L, Langfelder P, Horvath S (2012). Comparison of co-expression measures: mutual information, correlation, and model based indices. *BMC Bioinformatics* 13:328. [doi](https://doi.org/10.1186/1471-2105-13-328)
#' - Stephens M (2000). Dealing with label switching in mixture models. *Journal of the Royal Statistical Society B* 62(4):795-809. [doi](https://doi.org/10.1111/1467-9868.00265)
#' - Steuer R, Kurths J, Daub CO, Weise J, Selbig J (2002). The mutual information: detecting and evaluating dependencies between variables. *Bioinformatics* 18(Suppl 2):S231-S240. [doi](https://doi.org/10.1093/bioinformatics/18.suppl_2.S231)
#'
#' **Next:** [Module 19 Batch effects](19_batch_effects.nb.html).
