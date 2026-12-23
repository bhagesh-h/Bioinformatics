#' ---
#' title: "Module 07 - t-tests, rank tests, and permutation tests"
#' output: html_notebook
#' ---
#'

#' # Module 07: t-tests, rank tests, and permutation tests
#'
#' **Curriculum link:** Topic 7, equations (7.1)-(7.10)
#' ([Topic 7](../../../docs/topics/topic-7-t-tests-rank-tests-and-permutation-tests.md))
#' **Assumes:** `06`.
#' **Reading order:** step 15 of 74, about 90 minutes.
#'
#' **Next:** [Module 08 Multiple testing and selective inference](08_multiple_testing.nb.html).
#'

#' ## Where we are
#'
#' Module 06 set out what any test can and cannot tell you. This module opens
#' the toolbox for the most common question in biology: do two groups
#' differ? There are several tools, and they test slightly different things.
#' We write each one from its formula, check it against R's own function, and
#' see when each keeps its promised 5% error rate. Then we stretch the toolbox
#' to more than two groups and to yes/no outcomes. Omics runs thousands of
#' these tests at once, which is the problem of Module 08.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | paired, pooled and Welch [t-tests](../../../docs/terms/t-test.md) from their formulas, eqs. (7.1)-(7.4) | a test function that returns a list |
#' | why Welch is the safe default; a t-test is a [linear model](../../../docs/terms/linear-regression.md), eq. (7.5) | `stats::t.test` (Welch is its default) |
#' | what [Mann-Whitney](../../../docs/terms/mann-whitney-test.md) tests: $P(Y_1 > Y_2)$, eqs. (7.6)-(7.7) | `rank`, `stats::wilcox.test` |
#' | exact sign-flip [permutation](../../../docs/terms/permutation-test.md) for pairs, eq. (7.7a) | every sign pattern with `expand.grid` |
#' | more than two groups: Kruskal-Wallis, eq. (7.8) | `stats::kruskal.test` |
#' | yes/no outcomes: [chi-squared](../../../docs/terms/chi-square-distribution.md) and Fisher's exact test, eqs. (7.9)-(7.10) | the [hypergeometric distribution](../../../docs/terms/hypergeometric-distribution.md), `stats::dhyper` |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
distributions <- course$library("distributions")   # course library
plots <- course$library("plots")
simulate <- course$library("simulate")

course$setup("07_ttests_ranks_permutation")
set.seed(7)

#' ## 1. The three t-tests from their formulas
#'
#' All three t-tests divide a difference by its [standard error](../../../docs/terms/standard-error.md); they differ
#' in how the SE is computed. Paired (7.1), pooled (7.2) and Welch
#' (7.3)-(7.4):
#'
#' $$t = \frac{\bar{d}}{s_d/\sqrt{n}}, \qquad t = \frac{\bar{y}_1 - \bar{y}_2}{s_p\sqrt{1/n_1 + 1/n_2}}, \qquad t_W = \frac{\bar{y}_1 - \bar{y}_2}{\sqrt{s_1^2/n_1 + s_2^2/n_2}}, \quad \nu = \frac{\left(s_1^2/n_1 + s_2^2/n_2\right)^{2}}{\frac{(s_1^2/n_1)^2}{n_1-1} + \frac{(s_2^2/n_2)^2}{n_2-1}}$$
#'
#' where $\bar d$, $s_d$ are the mean and SD of $n$ paired differences, $s_p$
#' the pooled SD (Module 05), $s_1^2, s_2^2$ the group
#' [variances](../../../docs/terms/variance.md) and $\nu$ Welch's degrees of
#' freedom, which need not be a whole number. The paired test uses the
#' differences within each pair, so the shared level of each pair cancels
#' (Module 04, Section 1).
#'
#' Welch's test, written out, goes into the library.

#+ welch_function
# Saved in the course library as biostat/testing.R
# Welch's two-sample t-test (eqs. (7.3)-(7.4)): t, degrees of freedom, two-sided p.
welch_ttest <- function(group_1, group_2) {
  v_1 <- stats::var(group_1) / length(group_1)
  v_2 <- stats::var(group_2) / length(group_2)
  t <- (mean(group_1) - mean(group_2)) / sqrt(v_1 + v_2)
  df <- (v_1 + v_2)^2 / (v_1^2 / (length(group_1) - 1) + v_2^2 / (length(group_2) - 1))
  list(t = t, df = df, p = 2 * stats::pt(abs(t), df, lower.tail = FALSE))
}

#' Two checks. Our Welch test against `stats::t.test` (which is Welch's test
#' unless you ask for `var.equal = TRUE`), on groups of 8 and 20 with
#' different SDs. And the paired test on before/after data from Module 04's
#' simulator (`paired = TRUE`), against a one-sample test of the differences.

#+ t_tests
group_a <- distributions$normal_model(1, 1)$draw(8)
group_b <- distributions$normal_model(0, 2)$draw(20)
ours <- welch_ttest(group_a, group_b)
r_welch <- stats::t.test(group_a, group_b)
pair <- simulate$paired_measurements(10, sigma = 2, correlation = 0.9, mean_before = 10, effect = 0.8)
differences <- pair$after - pair$before
r_paired <- stats::t.test(pair$after, pair$before, paired = TRUE)
r_one_sample <- stats::t.test(differences, mu = 0)

course$show_table(data.frame(
  test = c("Welch by hand", "Welch in R", "paired (paired = TRUE)", "one-sample t on differences"),
  t = c(ours$t, r_welch$statistic, r_paired$statistic, r_one_sample$statistic),
  p = c(ours$p, r_welch$p.value, r_paired$p.value, r_one_sample$p.value)), digits = 5)
cat(sprintf("Welch df = %.2f (not a whole number)\n", ours$df))

#' **What you see.** The hand-written test matches R exactly, and the paired
#' test *is* the one-sample test on the differences.
#'
#' ### Why Welch should be the default
#'
#' The pooled test assumes the two groups have the same SD. When they do not,
#' and the group sizes differ, it breaks. With $n_1 = 5$, $n_2 = 20$ and no
#' true difference, we vary the SD of the small group and record how often
#' each test says $p < 0.05$.

#+ fig_welch_calibration
sd_ratios <- c(1, 1.5, 2, 3, 4)
false_positive <- sapply(sd_ratios, function(ratio) {
  rejections <- replicate(4000, {
    small <- stats::rnorm(5, 0, ratio)
    large <- stats::rnorm(20, 0, 1)
    c(pooled = stats::t.test(small, large, var.equal = TRUE)$p.value < 0.05,
      welch = stats::t.test(small, large)$p.value < 0.05,
      mann_whitney = stats::wilcox.test(small, large)$p.value < 0.05)
  })
  rowMeans(rejections)
})

course$show_plot("welch_calibration", function() {
  colours <- plots$PALETTE[c("red", "blue", "orange")]
  graphics::matplot(sd_ratios, t(false_positive), type = "b", pch = 19, lty = 1, col = colours,
                    xlab = "SD of the small group / SD of the large group", ylab = "false positive rate",
                    main = "Unequal spread and unequal n: only Welch holds 5%")
  graphics::abline(h = 0.05, lty = 2)
  graphics::legend("topleft", bty = "n", pch = 19, col = colours, legend = c("pooled t", "Welch", "Mann-Whitney"))
}, width = 7, height = 3.8)

#' **What you see.** When the small group is the noisier one, the pooled
#' t-test and Mann-Whitney reject far more than 5%; Welch stays at 5%. Welch
#' costs almost nothing when the variances are equal, so use it by default
#' (Ruxton 2006; Delacre et al. 2017; R already does).
#'

#' ## 2. A t-test is a linear model
#'
#' F6 showed that a regression on a 0/1 group code reproduces the pooled
#' t-test (eq. (7.5)):
#'
#' $$y_i = \beta_0 + \beta_1 x_i + \varepsilon_i, \qquad \hat\beta_1 = \bar{y}_2 - \bar{y}_1$$
#'
#' where $x_i$ is 1 for group 2 and 0 for group 1. It is worth one more
#' check, because everything from Topic 11 onwards
#' ([ANOVA](../../../docs/terms/anova.md), [covariates](../../../docs/terms/covariate.md),
#' limma) extends this one model.

#+ t_as_lm
two_groups <- data.frame(x = rep(c(0, 1), each = 12))
two_groups$y <- 5 + 1 * two_groups$x + stats::rnorm(24, 0, 1.5)
fit <- summary(stats::lm(y ~ x, data = two_groups))$coefficients
pooled <- stats::t.test(two_groups$y[two_groups$x == 1], two_groups$y[two_groups$x == 0], var.equal = TRUE)
course$show_table(data.frame(method = c("regression slope", "pooled t-test"),
                             t = c(fit["x", "t value"], unname(pooled$statistic)),
                             p = c(fit["x", "Pr(>|t|)"], pooled$p.value)), digits = 6)

#' **What you see.** Identical to machine precision.
#'

#' ## 3. What Mann-Whitney actually tests
#'
#' The t-tests compare means. The rank test most people reach for when data
#' look [skewed](../../../docs/terms/skewness.md), Mann-Whitney (also called the Wilcoxon rank-sum test, R's
#' `stats::wilcox.test`), is often described as comparing medians. It does not
#' (Divine et al. 2018; Fay and Proschan 2010 list what it does compare). Rank
#' all $N = n_1 + n_2$ values together, and let $R_1$ be the sum of group 1's
#' ranks (eqs. (7.6)-(7.7)):
#'
#' $$U_1 = R_1 - \frac{n_1(n_1+1)}{2}, \qquad \frac{U_1}{n_1 n_2} = \widehat{\Pr}(Y_1 > Y_2) + \tfrac{1}{2}\widehat{\Pr}(Y_1 = Y_2) = \widehat{\mathrm{AUC}}$$
#'
#' where $U_1$ counts the pairs (one value from each group) in which the
#' group-1 value is larger. So it tests $P(Y_1 > Y_2) = 0.5$, which is a
#' median test only if the two shapes are identical. The quantity
#' $P(Y_1 > Y_2)$ is the area under the ROC curve of Topic 31, so the library
#' function computes it straight from the definition, comparing every pair.

#+ superiority_function
# Saved in the course library as biostat/testing.R
# P(Y1 > Y2) + 0.5 P(Y1 = Y2) over all pairs: Mann-Whitney's U / (n1 n2),
# also the AUC (eq. (7.7)).
probability_of_superiority <- function(group_1, group_2) {
  greater <- outer(group_1, group_2, ">")
  ties <- outer(group_1, group_2, "==")
  mean(greater) + 0.5 * mean(ties)
}

#' Two groups with the **same median** (0) but different shapes: one
#' symmetric, one skewed right with a long tail ($n = 200$ each). The skewed
#' group is an exponential shifted so its median is exactly 0. R's `W`
#' statistic is $U_1$.

#+ fig_mann_whitney
symmetric <- distributions$normal_model(0, 1)$draw(200)
skewed <- distributions$exponential_model(1)$draw(200) - log(2)       # median exactly 0
mann_whitney <- stats::wilcox.test(symmetric, skewed)

course$show_table(data.frame(
  quantity = c("median group 1", "median group 2", "P(Y1 > Y2), by pairs", "W / (n1 n2), from R",
               "Mann-Whitney p"),
  value = c(stats::median(symmetric), stats::median(skewed), probability_of_superiority(symmetric, skewed),
            unname(mann_whitney$statistic) / (200 * 200), mann_whitney$p.value)), digits = 4)

course$show_plot("mann_whitney", function() {
  plots$raincloud(list("group 1 (normal)" = symmetric, "group 2 (skewed)" = skewed),
                  main = "Same medians, different shapes")
  graphics::abline(h = 0)
})

#' **What you see.** The medians agree (the black line), yet $P(Y_1 > Y_2)$
#' is not 0.5 and the [p-value](../../../docs/terms/p-value.md) may be small: Mann-Whitney detected a
#' difference in *distribution*, not in medians. Report it as a probability
#' of superiority (an [AUC](../../../docs/terms/auc.md)), not as "the medians
#' differ". The raincloud from Module 03 shows why.
#'

#' ## 4. Exact permutation for paired data
#'
#' F5's permutation test shuffled group labels. With paired data the labels
#' cannot be shuffled freely, because each pair belongs together. Under $H_0$
#' each paired difference is equally likely to be positive or negative, so
#' flipping signs gives the null distribution (eq. (7.7a)):
#'
#' $$p = \frac{\#\big\{\mathbf{s} \in \{-1,+1\}^n : \big|\sum_i s_i d_i\big| \ge \big|\sum_i d_i\big|\big\}}{2^n}$$
#'
#' where $d_i$ are the $n$ differences and $\mathbf s$ a choice of sign for
#' each. With few pairs we can list *every* sign pattern, so the test is
#' exact. `expand.grid(rep(list(c(-1, 1)), n))` lists all $2^n$ patterns,
#' one per row, and `signs %*% d` multiplies each pattern by the differences
#' and adds them up.

#+ sign_flip_function
# Saved in the course library as biostat/testing.R
# Exact two-sided sign-flip permutation test for paired differences (eq.
# (7.7a)). Enumerates all 2^n sign patterns, so keep n below about 20.
# Returns a list: the p-value and the null distribution of the signed sums.
sign_flip_test <- function(differences) {
  signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(differences))))
  null_sums <- as.vector(signs %*% differences)
  p_value <- mean(abs(null_sums) >= abs(sum(differences)) - 1e-12)
  list(p_value = p_value, null_sums = null_sums)
}

#+ fig_sign_flip
eight_differences <- differences[1:8]
exact <- sign_flip_test(eight_differences)
cat(sprintf("exact sign-flip p = %.4f;  paired t-test p = %.4f\n", exact$p_value,
            stats::t.test(eight_differences)$p.value))

course$show_plot("sign_flip", function() {
  plots$hist_with_lines(exact$null_sums, breaks = 40, col = plots$PALETTE[["grey"]],
                        lines = c("observed sum" = sum(eight_differences),
                                  "mirror image" = -sum(eight_differences)),
                        main = "All 256 sign patterns: the exact null distribution",
                        xlab = "sum of signed differences", ylab = "sign patterns")
}, width = 7, height = 3.4)

#' **What you see.** Both p-values point the same way, but the exact one is
#' coarser: with 8 pairs it can never fall below $2/256 \approx 0.008$,
#' because there are only 256 sign patterns. The t-test assumes the
#' differences are normal; the sign-flip test assumes only that each sign is
#' equally likely under $H_0$. (The observed pattern is one of the $2^n$, so
#' the +1 of Module 04 is built in.) Permutation is exact only when the
#' permuted units are exchangeable under $H_0$ (Winkler et al. 2014): never
#' shuffle cells across donors.
#'

#' ## 5. More than two groups: Kruskal-Wallis
#'
#' Experiments often have three or more groups: several doses, several cell
#' lines. ANOVA (Topic 12) extends the t-test; **Kruskal-Wallis** (Kruskal and
#' Wallis 1952) extends the rank test. Rank all $N$ values together; if the
#' groups do not differ, each group's average rank should be near the overall
#' average $(N+1)/2$ (eq. (7.8)):
#'
#' $$H = \frac{12}{N(N+1)}\sum_{j=1}^{k}\frac{R_j^2}{n_j} - 3(N+1) \ \sim\ \chi^2_{k-1} \text{ under } H_0$$
#'
#' where $k$ is the number of groups, $n_j$ the size and $R_j$ the rank sum of
#' group $j$, and $\chi^2_{k-1}$ the chi-squared distribution with $k - 1$
#' degrees of freedom (the approximation holds for groups of about 5 or more;
#' `stats::kruskal.test` also corrects for ties). Like Mann-Whitney, it
#' detects groups that tend to give larger values, not differences in medians
#' as such.

#+ kruskal_function
# Saved in the course library as biostat/testing.R
# Kruskal-Wallis H and its chi-squared p-value (eq. (7.8), no tie correction).
#   groups  a list of vectors, one per group
kruskal_wallis <- function(groups) {
  sizes <- lengths(groups)
  ranks <- rank(unlist(groups))
  n_total <- length(ranks)
  group_index <- rep(seq_along(groups), sizes)
  rank_sums <- tapply(ranks, group_index, sum)
  h <- 12 / (n_total * (n_total + 1)) * sum(rank_sums^2 / sizes) - 3 * (n_total + 1)
  c(H = h, p = stats::pchisq(h, length(groups) - 1, lower.tail = FALSE))
}

#' `rank` gives each value its rank (ties share the average rank) and
#' `lengths` the size of every element of a list.
#'
#' Three doses of a drug on a skewed marker, 12 animals each, with the effect
#' rising with dose:

#+ fig_kruskal
doses <- list(low = 10 * distributions$log_normal_model(1.0, 0.5)$draw(12),
              medium = 10 * distributions$log_normal_model(1.4, 0.5)$draw(12),
              high = 10 * distributions$log_normal_model(2.0, 0.5)$draw(12))
ours_kw <- kruskal_wallis(doses)
r_kw <- stats::kruskal.test(doses)
cat(sprintf("Kruskal-Wallis by hand: H = %.3f, p = %.5f\n", ours_kw[["H"]], ours_kw[["p"]]))
cat(sprintf("stats::kruskal.test:    H = %.3f, p = %.5f\n", unname(r_kw$statistic), r_kw$p.value))

course$show_plot("kruskal_wallis", function() {
  plots$raincloud(doses, main = sprintf("Three doses: Kruskal-Wallis p = %.1e", ours_kw[["p"]]),
                  ylab = "marker")
}, width = 6.5, height = 3.8)

#' **What you see.** Our formula and R agree (without ties the tie correction
#' changes nothing). A significant H says that at least one group tends to
#' differ; which ones need follow-up comparisons, with the multiplicity care of
#' Module 08 and the [contrasts](../../../docs/terms/contrast.md) of Topic 12.
#'

#' ## 6. Yes/no outcomes: chi-squared and Fisher's exact test
#'
#' So far the outcome was a measurement. Often it is yes or no: responded or
#' not, mutated or not, a gene in a pathway or not. Two groups then give a
#' $2 \times 2$ table of counts, with cells $a, b$ in the first row and $c, d$
#' in the second, and $n = a + b + c + d$. Two tests are standard.
#'
#' The **chi-squared test** compares each observed count $O$ with the count
#' $E$ expected if the rows and columns were unrelated (eq. (7.9)):
#'
#' $$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \quad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_1 \text{ under } H_0$$
#'
#' It is an approximation. The usual advice is that every $E$ should be 5 or
#' more, but the 5 was chosen arbitrarily. Campbell (2007) compared seven
#' tests and recommends a small change, $X^2 (n - 1)/n$ (the "N-1" test), when
#' every $E$ is at least 1, and Fisher's test below that.
#'
#' **Fisher's exact test** needs no approximation. Fix the row and column
#' totals; then the top-left count follows the
#' [hypergeometric distribution](../../../docs/terms/hypergeometric-distribution.md),
#' the distribution of the number of marked balls when you draw without
#' replacement (eq. (7.10)):
#'
#' $$P(a) = \frac{\binom{a+b}{a}\binom{c+d}{c}}{\binom{n}{a+c}}, \qquad p = \sum_{\text{tables with } P \le P(a_{\text{obs}})} P(a)$$
#'
#' where $\binom{n}{k}$ counts the ways to choose $k$ of $n$. The [two-sided](../../../docs/terms/one-sided-and-two-sided-tests.md) p
#' adds the probabilities of every table at least as unlikely as the one
#' observed. The same distribution drives gene-set [enrichment](../../../docs/terms/gene-set-and-enrichment.md) (Topic 29),
#' which is why both tests go into the library. `stats::dhyper(x, m, n, k)` is
#' the hypergeometric probability of `x` marked balls in a draw of `k`, from
#' `m` marked and `n` unmarked balls.

#+ table_tests
# Saved in the course library as biostat/testing.R
# Chi-squared test of a 2 x 2 table (eq. (7.9), no continuity correction).
# Returns a list: X^2, the p-value and the table of expected counts.
chi_square_2x2 <- function(table) {
  expected <- outer(rowSums(table), colSums(table)) / sum(table)
  statistic <- sum((table - expected)^2 / expected)
  list(statistic = statistic, p = stats::pchisq(statistic, 1, lower.tail = FALSE), expected = expected)
}

# Fisher's exact test of a 2 x 2 table [[a, b], [c, d]] (eq. (7.10)). Fixes
# the row and column totals; the top-left count is hypergeometric. The
# two-sided p-value adds every possible table no more likely than the observed
# one. Returns a list: p, the possible top-left counts and their probabilities.
fisher_exact_2x2 <- function(table) {
  a <- table[1, 1]
  row_1 <- sum(table[1, ])
  column_1 <- sum(table[, 1])
  n <- sum(table)
  possible <- max(0, column_1 - (n - row_1)):min(row_1, column_1)
  probabilities <- stats::dhyper(possible, row_1, n - row_1, column_1)
  observed <- stats::dhyper(a, row_1, n - row_1, column_1)
  list(p = min(1, sum(probabilities[probabilities <= observed * (1 + 1e-7)])),
       possible = possible, probabilities = probabilities)
}

#' A small study: 7 of 10 treated mice respond, 2 of 10 controls. Our two
#' tests, R's (`stats::chisq.test`, `stats::fisher.test`), and a picture of
#' the hypergeometric distribution behind Fisher's test.

#+ fig_fisher_exact
response_table <- matrix(c(7, 3,       # treated: responded, did not
                           2, 8),      # control: responded, did not
                         nrow = 2, byrow = TRUE)
chi <- chi_square_2x2(response_table)
fisher <- fisher_exact_2x2(response_table)

course$show_table(data.frame(
  test = c("chi-squared by hand", "chi-squared, R (no correction)", "Fisher by hand", "Fisher, R"),
  p = c(chi$p, suppressWarnings(stats::chisq.test(response_table, correct = FALSE)$p.value),
        fisher$p, stats::fisher.test(response_table)$p.value)), digits = 4)
cat("expected counts if response did not depend on treatment:\n")
print(chi$expected)

course$show_plot("fisher_exact", function() {
  observed_probability <- fisher$probabilities[fisher$possible == 7]
  colours <- ifelse(fisher$probabilities <= observed_probability * (1 + 1e-7),
                    plots$PALETTE[["red"]], plots$PALETTE[["light"]])
  graphics::barplot(fisher$probabilities, names.arg = fisher$possible, col = colours,
                    xlab = "responders among the 10 treated (row and column totals fixed)",
                    ylab = "hypergeometric probability",
                    main = sprintf("Fisher's exact p = sum of the red bars = %.3f", fisher$p))
}, width = 6.5, height = 3.6)

#' `suppressWarnings` hides R's warning that the chi-squared approximation may
#' be poor here, which is exactly the point being made.
#'
#' **What you see.** Our functions match R. Two expected counts are 4.5, just
#' below the usual 5, and the chi-squared p-value is smaller than Fisher's
#' exact one. Fisher's test never exceeds its 5% error rate, but it can miss
#' real effects in small tables; Campbell's N-1 test sits between the two. The
#' bar chart is the whole of Fisher's test: every possible number of treated
#' responders given the totals, and the red bars are the tables at least as
#' unlikely as the observed 7.
#'
#' [Module 08](08_multiple_testing.nb.html) asks what happens when you run one
#' of these tests on 20,000 genes at once.
#'

#' ### Example 1: Welch degrees of freedom
#'
#' **Goal.** Using `welch_ttest`, compute $\nu$ for (a) two groups of 10
#' with equal SD and (b) $n_1 = 5$ with SD 4 and $n_2 = 30$ with SD 1.

#+ example_1
df_a <- welch_ttest(stats::rnorm(10), stats::rnorm(10))$df
df_b <- welch_ttest(stats::rnorm(5, 0, 4), stats::rnorm(30, 0, 1))$df
cat(sprintf("(a) nu = %.1f;  (b) nu = %.1f\n", df_a, df_b))

#' **What you see.** About 18 in (a); close to 4 in (b): Welch uses
#' the small, noisy group's
#' [degrees of freedom](../../../docs/terms/degrees-of-freedom.md).
#'
#' **Why.** When one group dominates the SE, its degrees of freedom
#' dominate $\nu$, and the critical value widens accordingly.
#'

#' ### Example 2: When does chi-squared go wrong?
#'
#' **Goal.** For the table [[3, 0], [1, 6]] (tiny counts), compute the
#' chi-squared and Fisher p-values with the library functions and print the
#' smallest expected count.

#+ example_2
tiny <- matrix(c(3, 0, 1, 6), nrow = 2, byrow = TRUE)
chi_tiny <- chi_square_2x2(tiny)
fisher_tiny <- fisher_exact_2x2(tiny)
cat(sprintf("smallest expected count %.2f;  chi-squared p %.4f;  Fisher p %.4f\n",
            min(chi_tiny$expected), chi_tiny$p, fisher_tiny$p))

#' **What you see.** The smallest expected count is 1.2, and the chi-squared p
#' is much smaller than Fisher's.
#'
#' **Why.** With expected counts this small the chi-squared distribution is
#' only a rough approximation; Fisher's test uses the exact hypergeometric
#' probabilities and stays valid at any size. Campbell's N-1 version gives
#' 0.016 here, between the two. With so few people the choice of test changes
#' the p-value a lot, so choose the test before you see the data.
#'

#' ## What to take away
#'
#' 1. Paired t = one-sample t on differences; Welch is the safe two-sample
#'    default.
#' 2. A t-test is a linear model with a 0/1 predictor.
#' 3. Mann-Whitney and Kruskal-Wallis test whether some groups tend to give
#'    larger values ($P(Y_1 > Y_2)$), not medians.
#' 4. Permutation tests are exact under exchangeability; shuffle within the
#'    design.
#' 5. For yes/no outcomes, Fisher's exact test is valid at any count and the
#'    choice when expected counts are tiny; it rests on the hypergeometric
#'    distribution, which enrichment analysis reuses.
#'
#' ## Sources
#'
#' - Campbell I (2007). Chi-squared and Fisher-Irwin tests of two-by-two tables with small sample recommendations. *Statistics in Medicine* 26(19):3661-3675. [doi](https://doi.org/10.1002/sim.2832)
#' - Delacre M, Lakens D, Leys C (2017). Why psychologists should by default use Welch's t-test instead of Student's t-test. *International Review of Social Psychology* 30(1):92-101. [doi](https://doi.org/10.5334/irsp.82)
#' - Divine GW, Norton HJ, Baron AE, Juarez-Colunga E (2018). The Wilcoxon-Mann-Whitney procedure fails as a test of medians. *The American Statistician* 72(3):278-286. [doi](https://doi.org/10.1080/00031305.2017.1305291)
#' - Fay MP, Proschan MA (2010). Wilcoxon-Mann-Whitney or t-test? On assumptions for hypothesis tests and multiple interpretations of decision rules. *Statistics Surveys* 4:1-39. [doi](https://doi.org/10.1214/09-SS051)
#' - Kruskal WH, Wallis WA (1952). Use of ranks in one-criterion variance analysis. *Journal of the American Statistical Association* 47(260):583-621. [doi](https://doi.org/10.1080/01621459.1952.10483441)
#' - Ruxton GD (2006). The unequal variance t-test is an underused alternative to Student's t-test and the Mann-Whitney U test. *Behavioral Ecology* 17(4):688-690. [doi](https://doi.org/10.1093/beheco/ark016)
#' - Winkler AM, et al. (2014). Permutation inference for the general linear model. *NeuroImage* 92:381-397. [doi](https://doi.org/10.1016/j.neuroimage.2014.01.060)
#'
#' **Next:** [Module 08](08_multiple_testing.nb.html).
