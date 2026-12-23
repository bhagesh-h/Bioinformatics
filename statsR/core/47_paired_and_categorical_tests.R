#' ---
#' title: "Module 47 - Paired, ordered and many-group tests"
#' output: html_notebook
#' ---
#'

#' # Module 47: Paired, ordered and many-group tests
#'
#' **Curriculum link:** Topic 47, equations (47.1)-(47.7)
#' ([Topic 47](../../../docs/topics/topic-47-paired-ordered-and-many-group-tests.md))
#' **Assumes:** `07`, `08`.
#' **Reading order:** step 17 of 74, about 105 minutes.
#'
#' **Next:** [Module 09 Power, sample size, and design](09_power_and_sample_size.nb.html).
#'

#' ## Where we are
#'
#' Module 07 built the [t-tests](../../../docs/terms/t-test.md), the rank test for two groups, Kruskal-Wallis
#' for several groups, and the [chi-squared](../../../docs/terms/chi-square-distribution.md) and Fisher tests for a $2 \times 2$
#' table. Bench work keeps asking for a few more, and they come up in nearly
#' every clinical or omics paper:
#'
#' - the same patients measured **before and after**, with a [skewed](../../../docs/terms/skewness.md) marker;
#' - only the **direction** of a change (did 40 of 50 replicated [CpGs](../../../docs/terms/cpg.md) move the
#'   same way?);
#' - **yes/no** results measured twice on the same people;
#' - **several conditions** applied to the same donors;
#' - **which** groups differ, after Kruskal-Wallis says "some do";
#' - tables bigger than $2 \times 2$, and tables whose columns have an
#'   **order** ([genotypes](../../../docs/terms/genotype.md) AA, Aa, aa).
#'
#' Each has a short formula, and each one is a small change to a test we
#' already have. The module ends with a warning that appears in many papers:
#' cutting a measurement into bins throws information away.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [Wilcoxon signed-rank test](../../../docs/terms/wilcoxon-signed-rank-test.md) with its exact null distribution, eq. (47.1) | counting with a vector, step by step |
#' | the [sign test](../../../docs/terms/sign-test.md), and checking that replications agree in direction, eq. (47.2) | |
#' | [McNemar's test](../../../docs/terms/mcnemars-test.md) for paired yes/no results, eq. (47.3) | |
#' | [Friedman's test](../../../docs/terms/friedman-test.md) for several conditions on the same subjects, eq. (47.4) | ranking within each row: `apply` |
#' | Dunn's follow-up comparisons after Kruskal-Wallis, eq. (47.5) | `utils::combn` |
#' | chi-squared for any table, eq. (47.6), and the [trend test](../../../docs/terms/trend-test.md) for ordered columns, eq. (47.7) | |
#' | why cutting a measurement into bins costs [power](../../../docs/terms/power.md) | a small simulation |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
simulate <- course$library("simulate")
testing <- course$library("testing")
models <- course$library("models")
estimation <- course$library("estimation")

course$setup("47_paired_and_categorical_tests")
set.seed(473)

#' ## 1. Before and after, with ranks: the signed-rank test
#'
#' Twelve patients have an inflammation marker measured before and after a
#' treatment. The marker is skewed (a few very high values), so we would
#' rather not trust a paired t-test. Module 07 tested pairs by flipping the
#' signs of the differences. The **Wilcoxon signed-rank test** does the same
#' with ranks: rank the sizes $|d_i|$ of the differences, then add up the
#' ranks of the differences that went up (eq. (47.1)):
#'
#' $$W^{+} = \sum_{i:\, d_i > 0} \operatorname{rank}(|d_i|), \qquad \mathbb{E}[W^{+}] = \frac{n(n+1)}{4}, \qquad \operatorname{Var}(W^{+}) = \frac{n(n+1)(2n+1)}{24}$$
#'
#' where $d_i$ is the after-minus-before difference of patient $i$ (zeros are
#' dropped), $n$ the number of non-zero differences, and the mean and [variance](../../../docs/terms/variance.md)
#' hold when there is no change. If nothing happens, each rank is equally
#' likely to belong to a rise or a fall, so $W^+$ is the sum of a random
#' subset of $1, 2, \dots, n$. We can count those subsets exactly: start with
#' the empty sum, and add the ranks one at a time; each rank either joins
#' the subset or does not.

#+ signed_rank_functions
# Saved in the course library as biostat/testing.R
# Exact null distribution of W+ for n non-zero differences without ties:
# the probabilities of W+ = 0, 1, ..., n(n+1)/2.
signed_rank_null <- function(n) {
  ways <- 1                                    # one way to make a sum of 0 from no ranks
  for (rank in seq_len(n)) {
    longer <- numeric(length(ways) + rank)
    longer[seq_along(ways)] <- longer[seq_along(ways)] + ways            # this rank left out
    longer[rank + seq_along(ways)] <- longer[rank + seq_along(ways)] + ways   # this rank added
    ways <- longer
  }
  ways / 2^n
}

# Wilcoxon signed-rank test of paired values (eq. (47.1)). Returns W+, the
# exact two-sided p (no ties) and the normal-approximation p.
signed_rank_test <- function(before, after) {
  differences <- after - before
  differences <- differences[differences != 0]
  n <- length(differences)
  ranks <- rank(abs(differences))
  w_plus <- sum(ranks[differences > 0])
  null <- signed_rank_null(n)                  # null[k + 1] is P(W+ = k)
  lower_tail <- sum(null[seq_len(floor(w_plus) + 1)])
  upper_tail <- sum(null[(ceiling(w_plus) + 1):length(null)])
  z <- (w_plus - n * (n + 1) / 4) / sqrt(n * (n + 1) * (2 * n + 1) / 24)
  list(w_plus = w_plus, n = n, p_exact = min(1, 2 * min(lower_tail, upper_tail)),
       p_normal = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
}

#' `ways[k + 1]` holds how many subsets of the ranks seen so far add up to
#' $k$ (R counts positions from 1). Adding rank $r$ keeps every old subset
#' and makes a new one, $r$ higher, from each. After all $n$ ranks there are
#' $2^n$ subsets, all equally likely under no change. Now the twelve
#' patients:

#+ fig_signed_rank
pairs <- simulate$paired_measurements(12, 0.6, 0.6, mean_before = 2, effect = -0.45)
before <- exp(pairs$before)                       # skewed values: exp of normal ones
after <- exp(pairs$after)
result <- signed_rank_test(before, after)
reference <- stats::wilcox.test(after, before, paired = TRUE, exact = TRUE)
cat(sprintf("W+ = %.0f of a possible 78;  exact p = %.4f (stats::wilcox.test %.4f);  normal approximation p = %.4f\n",
            result$w_plus, result$p_exact, reference$p.value, result$p_normal))
cat(sprintf("paired t-test on the raw values: p = %.4f\n", stats::t.test(after, before, paired = TRUE)$p.value))

course$show_plot("signed_rank", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4.5, 5.5, 3, 1))
  graphics::matplot(rbind(0, 1), rbind(before, after), type = "o", pch = 19, lty = 1,
                    col = grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.7), xaxt = "n",
                    xlab = "", ylab = "marker", main = "Twelve patients: most go down")
  graphics::axis(1, at = c(0, 1), labels = c("before", "after"))
  null <- signed_rank_null(12)
  values <- seq_along(null) - 1
  graphics::barplot(null, names.arg = values, border = NA, space = 0.1,
                    col = ifelse(values <= result$w_plus, plots$PALETTE[["red"]], plots$PALETTE[["light"]]),
                    xlab = "W+ (sum of the ranks that went up)", ylab = "probability if nothing changes",
                    main = sprintf("Exact null distribution; red: W+ <= %.0f", result$w_plus))
  graphics::text(3, 0.025, sprintf("observed W+ = %.0f\nexact p = %.4f", result$w_plus, result$p_exact),
                 col = plots$PALETTE[["red"]], adj = 0)
}, width = 11, height = 4)

#' `graphics::matplot` draws one line per column, so each patient becomes a
#' line from "before" to "after". **What you see.** Our exact [p-value](../../../docs/terms/p-value.md) equals
#' `stats::wilcox.test`. The right panel is the whole test: the 4,096 equally
#' likely sign patterns pile up into this distribution of $W^+$, and the red
#' bars are those at least as extreme in the lower tail (the p-value doubles
#' their total). Ranks ignore how far the few high values sit, so one
#' extreme patient cannot dominate.
#'

#' ## 2. Only the direction: the sign test
#'
#' Sometimes all you have, or all you trust, is the direction of each
#' change. Under no effect, ups and downs are equally likely, so the number
#' of ups follows a [binomial](../../../docs/terms/binomial-distribution.md) distribution with probability one half
#' (eq. (47.2)):
#'
#' $$S = \#\{i : d_i > 0\} \sim \text{Binomial}\!\left(n, \tfrac12\right), \qquad p = \min\!\Big(1,\ 2\Pr\big(\text{Binomial}(n, \tfrac12) \le \min(S, n - S)\big)\Big)$$
#'
#' where $S$ counts the rises among $n$ non-zero changes. Its biggest use in
#' omics is **replication by direction**: an epigenome-wide study finds 50
#' CpG sites, a second cohort measures them, and 40 move in the same
#' direction as in the discovery cohort. If the findings were noise, each
#' site would agree by chance with probability one half.

#+ sign_test_function
# Saved in the course library as biostat/testing.R
# Two-sided exact sign test: `successes` of `n` under Binomial(n, 1/2) (eq. (47.2)).
sign_test <- function(successes, n) {
  min(1, 2 * stats::pbinom(min(successes, n - successes), n, 0.5))
}

#+ sign_test
ups <- sum(after > before)
cat(sprintf("patients: %d of 12 went up;  sign test p = %.4f (signed-rank p was %.4f)\n",
            ups, sign_test(ups, 12), result$p_exact))
cat(sprintf("replication: 40 of 50 CpGs agree in direction;  sign test p = %.2g (stats::binom.test %.2g)\n",
            sign_test(40, 50), stats::binom.test(40, 50, 0.5)$p.value))

#' **What you see.** For the twelve patients the sign test is weaker than the
#' signed-rank test, because it throws away the sizes. For the replication
#' question it is exactly the right tool: 40 of 50 agreeing directions would
#' happen by chance with a probability of about 2 in 100,000.
#'

#' ### Example 1: How many agreements are convincing?
#'
#' **Goal.** A replication cohort checks 30 findings. Use `sign_test` to
#' find the smallest number of same-direction results that gives p < 0.05.

#+ example_1
for (agreements in 15:30) {
  if (sign_test(agreements, 30) < 0.05) {
    cat(sprintf("%d of 30 agree: p = %.4f\n", agreements, sign_test(agreements, 30)))
    break
  }
}

#' **What you see.** 21 of 30 (p about 0.04); 20 of 30 is not enough.
#'
#' **Why.** Agreement in 60% of findings sounds good but could easily
#' be chance with 30 findings; it takes 70% here.
#'

#' ## 3. Yes/no results on the same people: McNemar's test
#'
#' Sixty patients have a diagnostic test before and after treatment. The
#' results form a $2 \times 2$ table of *pairs*: rows are the result before,
#' columns the result after. The patients on the diagonal (positive twice,
#' negative twice) say nothing about change. Only the discordant ones do: $b$
#' turned negative, $c$ turned positive. Under no effect a discordant patient
#' is equally likely to be either kind (eq. (47.3)):
#'
#' $$X^2_{\text{McNemar}} = \frac{(b - c)^2}{b + c} \ \sim\ \chi^2_1, \qquad \text{exact: } b \sim \text{Binomial}\!\left(b + c, \tfrac12\right)$$
#'
#' where $b$ and $c$ are the two off-diagonal counts. The exact version is a
#' sign test on the discordant patients. It is cautious: Fagerland et al.
#' (2013) compared the versions and prefer the "mid-p" form of the exact test,
#' or the simple formula above.

#+ mcnemar_function
# Saved in the course library as biostat/testing.R
# McNemar test for a paired 2 x 2 table [[a, b], [c, d]] (eq. (47.3)).
# Returns the chi-squared statistic, its p-value and the exact p-value.
mcnemar_test <- function(table) {
  b <- table[1, 2]
  c <- table[2, 1]
  statistic <- (b - c)^2 / (b + c)
  list(X2 = statistic, p = stats::pchisq(statistic, 1, lower.tail = FALSE), p_exact = sign_test(b, b + c))
}

#+ mcnemar
paired_table <- matrix(c(20, 14,      # positive before: positive after, negative after
                         4, 22),      # negative before: positive after, negative after
                       nrow = 2, byrow = TRUE)
ours <- mcnemar_test(paired_table)
cat(sprintf("McNemar: X2 = %.2f, p = %.4f, exact p = %.4f (stats::mcnemar.test %.4f, no correction)\n",
            ours$X2, ours$p, ours$p_exact, stats::mcnemar.test(paired_table, correct = FALSE)$p.value))
# The wrong analysis: treat 'before' and 'after' as two separate groups of 60.
unpaired_table <- matrix(c(34, 26, 24, 36), nrow = 2, byrow = TRUE)
cat(sprintf("ignoring the pairing (chi-squared on 34/60 vs 24/60): p = %.4f\n",
            testing$chi_square_2x2(unpaired_table)$p))

#' **What you see.** McNemar finds the drop from 34 to 24 positives
#' (p about 0.03 exact); the unpaired chi-squared test does not (p about
#' 0.07), because it mixes the 42 patients who did not change into the
#' noise. Pairing is information: use it.
#'

#' ### Example 2: McNemar by hand
#'
#' **Goal.** A new assay and the standard assay are run on the same 100
#' samples. 12 samples are positive only on the new assay, 3 only on the
#' standard one. Compute McNemar's $X^2$ and its p-value from eq. (47.3).

#+ example_2
b <- 12
c <- 3
x2_by_hand <- (b - c)^2 / (b + c)
cat(sprintf("X2 = %.2f, p = %.4f\n", x2_by_hand, stats::pchisq(x2_by_hand, 1, lower.tail = FALSE)))

#' **What you see.** $X^2 = 5.4$ and p of about 0.02: the new assay
#' calls more positives.
#'
#' **Why.** The 85 samples where both assays agree do not enter the
#' test at all. Only the 15 disagreements carry information about which assay
#' calls more positives.
#'

#' ## 4. Several conditions on the same donors: Friedman's test
#'
#' Eight donors each give cells that are split into four conditions:
#' control, drug A, drug B, and both drugs. Donors differ a lot from each
#' other, more than the drugs do. Kruskal-Wallis would treat the 32 values as
#' 32 independent samples and drown the drug effect in donor differences.
#' **Friedman's test** ranks the four conditions *within each donor*, so
#' donor differences vanish (eq. (47.4)):
#'
#' $$Q = \frac{12}{n\,k\,(k+1)}\sum_{j=1}^{k} R_j^2 - 3n(k+1) \ \sim\ \chi^2_{k-1}$$
#'
#' where $n$ is the number of donors (blocks), $k$ the number of conditions,
#' and $R_j$ the sum over donors of condition $j$'s within-donor rank. It is
#' the rank version of the repeated-measures [ANOVA](../../../docs/terms/anova.md) of Topic 14.

#+ friedman_function
# Saved in the course library as biostat/testing.R
# Friedman test (eq. (47.4)). `table` has one row per block (donor) and one
# column per condition. Returns Q and its chi-squared p-value (no tie correction).
friedman_test <- function(table) {
  n <- nrow(table)
  k <- ncol(table)
  ranks <- t(apply(table, 1, rank))              # rank within each row
  rank_sums <- colSums(ranks)
  q <- 12 / (n * k * (k + 1)) * sum(rank_sums^2) - 3 * n * (k + 1)
  c(Q = q, p = stats::pchisq(q, k - 1, lower.tail = FALSE))
}

#' `apply(table, 1, rank)` runs `rank` on each row (margin 1). It returns the
#' answers as columns, so `t()` turns them back into rows.

#+ fig_friedman
conditions <- c("control", "drug A", "drug B", "both")
donor_level <- stats::rnorm(8, 10, 3)                            # big differences between donors
response <- outer(donor_level, c(0, 0.6, 0.9, 1.6), "+") + matrix(stats::rnorm(32, 0, 0.6), nrow = 8)
colnames(response) <- conditions
friedman <- friedman_test(response)
cat(sprintf("Friedman by hand: Q = %.2f, p = %.4f  (stats::friedman.test %.4f)\n",
            friedman[["Q"]], friedman[["p"]], stats::friedman.test(response)$p.value))
cat(sprintf("Kruskal-Wallis, ignoring the donors: p = %.3f\n",
            testing$kruskal_wallis(as.list(as.data.frame(response)))[["p"]]))

course$show_plot("friedman", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::matplot(1:4, t(response), type = "o", pch = 19, lty = 1, xaxt = "n",
                    col = grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.7),
                    xlab = "", ylab = "response", main = "Raw values: donors differ more than drugs")
  graphics::axis(1, at = 1:4, labels = conditions)
  within <- t(apply(response, 1, rank))
  graphics::matplot(1:4, t(within) + stats::runif(32, -0.08, 0.08), type = "o", pch = 19, lty = 1,
                    xaxt = "n", col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.5),
                    xlab = "", ylab = "rank within the donor", main = "Ranks within each donor")
  graphics::axis(1, at = 1:4, labels = conditions)
}, width = 11, height = 4)

#' `outer(donor_level, effects, "+")` adds every donor level to every
#' condition effect, giving an 8 x 4 table. **What you see.** Left, the donor
#' lines are far apart and the drug effect is hard to see. Right, after
#' ranking within each donor, most donors rank the conditions in the same
#' order. Friedman's test is clear; Kruskal-Wallis, which ignores who is
#' who, is not.
#'

#' ### Example 3: Friedman without the donor effect
#'
#' **Goal.** Remove the donor differences from `response` by subtracting
#' each donor's mean (`rowMeans(response)`), then run Kruskal-Wallis on the
#' four columns again.

#+ example_3
centred <- response - rowMeans(response)
cat(sprintf("Kruskal-Wallis on donor-centred values: p = %.4f\n",
            testing$kruskal_wallis(as.list(as.data.frame(centred)))[["p"]]))

#' **What you see.** A much smaller p-value than the Kruskal-Wallis
#' test on the raw values, close to Friedman's: the donor differences were
#' hiding the effect.
#'
#' **Why.** Centring each donor removes the between-donor spread, which
#' is what Friedman's within-donor ranking does. (`response - rowMeans(response)`
#' subtracts each donor's mean from its own row, because R recycles the vector
#' down the columns.) Kruskal-Wallis still treats the 32 centred values as
#' independent, which they are not quite, so prefer Friedman (or a mixed
#' model, Module 14).
#'

#' ## 5. Which groups differ? Dunn's test after Kruskal-Wallis
#'
#' Kruskal-Wallis says "at least one group differs". The usual next question,
#' which ones, is answered by **[Dunn's test](../../../docs/terms/dunns-test.md)** (Dunn 1964; Dinno 2015). It
#' compares the mean ranks of two groups, using the ranks from the joint
#' ranking of all groups (eq. (47.5)):
#'
#' $$z_{ij} = \frac{\bar R_i - \bar R_j}{\sqrt{\dfrac{N(N+1)}{12}\left(\dfrac{1}{n_i} + \dfrac{1}{n_j}\right)}}$$
#'
#' where $\bar R_i$ is the mean rank of group $i$, $n_i$ its size and $N$ the
#' total number of values; $z_{ij}$ is compared with the [standard normal](../../../docs/terms/standard-normal-and-z-score.md),
#' and the $p$-values of all pairs are adjusted for [multiple testing](../../../docs/terms/multiple-testing.md) (Holm,
#' Module 08). A lipid marker in four groups of patients by plaque thickness:

#+ dunn_alias
holm_adjust <- testing$holm_adjust      # Holm's adjustment from Module 08, under its short name

#+ dunn_function
# Saved in the course library as biostat/testing.R
# Dunn's pairwise comparisons after Kruskal-Wallis (eq. (47.5)), no tie
# correction. `groups` is a named list of values. Returns a table with
# Holm-adjusted p-values.
dunn_test <- function(groups) {
  sizes <- lengths(groups)
  ranks <- rank(unlist(groups))
  n_total <- length(ranks)
  mean_ranks <- tapply(ranks, rep(seq_along(groups), sizes), mean)
  pairs <- utils::combn(length(groups), 2)
  rows <- lapply(seq_len(ncol(pairs)), function(k) {
    i <- pairs[1, k]
    j <- pairs[2, k]
    se <- sqrt(n_total * (n_total + 1) / 12 * (1 / sizes[i] + 1 / sizes[j]))
    z <- (mean_ranks[i] - mean_ranks[j]) / se
    data.frame(pair = paste(names(groups)[i], "vs", names(groups)[j]), z = unname(z),
               p = unname(2 * stats::pnorm(abs(z), lower.tail = FALSE)))
  })
  table <- do.call(rbind, rows)
  table$p_holm <- holm_adjust(table$p)
  table
}

#' `utils::combn(4, 2)` lists every pair of the four groups once, as the
#' columns of a 2-row matrix. `do.call(rbind, rows)` stacks the one-row
#' tables into one.

#+ fig_dunn
plaque <- list(none = stats::rlnorm(15, 0, 0.45), thin = stats::rlnorm(15, 0.1, 0.45),
               moderate = stats::rlnorm(15, 0.35, 0.45), thick = stats::rlnorm(15, 0.6, 0.45))
kw <- testing$kruskal_wallis(plaque)
cat(sprintf("Kruskal-Wallis: H = %.2f, p = %.4f\n", kw[["H"]], kw[["p"]]))
course$show_table(dunn_test(plaque), digits = 4)

course$show_plot("dunn", function() {
  plots$raincloud(plaque, main = "A lipid marker by plaque thickness", ylab = "lipid marker")
}, width = 7, height = 4)

#' **What you see.** The overall test is clear, and Dunn's comparisons point
#' at the thick-plaque group, which differs clearly from no plaque. With four ordered groups,
#' though, six pairwise tests are a roundabout way to ask "does the marker
#' rise with plaque thickness?". Section 8 asks that question directly.
#' When the data allow, a [linear model](../../../docs/terms/linear-regression.md) with [contrasts](../../../docs/terms/contrast.md) (Module 12) answers it
#' with an estimate and an interval, not just p-values.
#'

#' ## 6. Tables bigger than 2 x 2
#'
#' A genetic association study counts genotypes AA, Aa and aa in 100 cases
#' and 100 controls: a table with $r = 2$ rows and $c = 3$ columns. The
#' chi-squared test of Module 07 works for any table (eq. (47.6)):
#'
#' $$X^2 = \sum_{\text{cells}} \frac{(O - E)^2}{E}, \qquad E = \frac{(\text{row total})(\text{column total})}{n}, \qquad X^2 \sim \chi^2_{(r-1)(c-1)}$$
#'
#' where $O$ and $E$ are the observed and expected counts of a cell and $n$
#' the total count. The [degrees of freedom](../../../docs/terms/degrees-of-freedom.md) are $(r - 1)(c - 1)$: once the
#' totals are fixed, that many cells are free to vary.

#+ chi_square_table_function
# Saved in the course library as biostat/testing.R
# Chi-squared test of independence for an r x c table (eq. (47.6)). Returns
# X^2, the degrees of freedom, the p-value and the expected counts.
chi_square_table <- function(table) {
  expected <- outer(rowSums(table), colSums(table)) / sum(table)
  statistic <- sum((table - expected)^2 / expected)
  df <- (nrow(table) - 1) * (ncol(table) - 1)
  list(X2 = statistic, df = df, p = stats::pchisq(statistic, df, lower.tail = FALSE), expected = expected)
}

#+ chi_square_table
genotypes <- matrix(c(50, 40, 10,     # controls: AA, Aa, aa
                      35, 45, 20),    # cases:    AA, Aa, aa
                    nrow = 2, byrow = TRUE)
general <- chi_square_table(genotypes)
cat(sprintf("chi-squared, any pattern: X2 = %.2f on %d df, p = %.4f (stats::chisq.test %.4f)\n",
            general$X2, general$df, general$p, stats::chisq.test(genotypes)$p.value))

#' ## 7. Ordered columns: the trend test
#'
#' The general test asks whether the three genotype columns differ in *any*
#' way. But the columns have an order: 0, 1 or 2 copies of the risk [allele](../../../docs/terms/allele.md). If
#' risk grows with the number of copies, a test that looks only for a steady
#' trend has more power, because it spends its single degree of freedom on
#' that one pattern. This is the **Cochran-Armitage trend test**, the standard
#' "allelic trend" test of genetic association (Armitage 1955; Sasieni 1997)
#' (eq. (47.7)):
#'
#' $$Z = \frac{\sum_j t_j\,(r_j - n_j \bar p)}{\sqrt{\bar p(1 - \bar p)\left[\sum_j n_j t_j^2 - \big(\sum_j n_j t_j\big)^2 / N\right]}} \ \sim\ N(0, 1)$$
#'
#' where column $j$ has score $t_j$ (here 0, 1, 2 copies), $n_j$ people and
#' $r_j$ cases, $N$ is the total number of people and $\bar p$ the overall
#' share of cases. It is the score test of Module 13 for a logistic
#' regression of case status on the score $t$.

#+ trend_function
# Saved in the course library as biostat/testing.R
# Cochran-Armitage test for a trend in proportions across ordered columns
# (eq. (47.7)). Returns Z and its two-sided p-value.
trend_test <- function(cases, totals, scores) {
  p_bar <- sum(cases) / sum(totals)
  numerator <- sum(scores * (cases - totals * p_bar))
  variance <- p_bar * (1 - p_bar) * (sum(totals * scores^2) - sum(totals * scores)^2 / sum(totals))
  z <- numerator / sqrt(variance)
  c(Z = z, p = 2 * stats::pnorm(abs(z), lower.tail = FALSE))
}

#+ fig_trend
trend <- trend_test(genotypes[2, ], colSums(genotypes), c(0, 1, 2))
# The same question as a logistic regression: one row per person, case (1) or control (0).
copies <- rep(rep(0:2, 2), as.vector(t(genotypes)))
is_case <- rep(c(0, 0, 0, 1, 1, 1), as.vector(t(genotypes)))
X <- cbind(intercept = 1, copies = copies)
logistic <- models$generalized_linear_model(X, is_case, family = "binomial")
null_fit <- models$generalized_linear_model(X[, 1, drop = FALSE], is_case, family = "binomial")
cat(sprintf("trend test: Z = %.2f, p = %.4f  (1 df, versus %.4f for the 2-df test)\n",
            trend[["Z"]], trend[["p"]], general$p))
cat(sprintf("logistic regression: odds ratio per copy %s, LRT p = %.4f\n",
            estimation$interval_text(logistic$ratio_intervals()[[2]]),
            stats::pchisq(2 * (logistic$loglik - null_fit$loglik), 1, lower.tail = FALSE)))

course$show_plot("trend", function() {
  shares <- genotypes[2, ] / colSums(genotypes)
  graphics::barplot(shares, names.arg = c("AA (0)", "Aa (1)", "aa (2)"), col = plots$PALETTE[["blue"]],
                    border = NA, ylab = "share of people who are cases",
                    xlab = "genotype (copies of the risk allele)", main = "The share of cases rises with each copy")
  graphics::abline(h = sum(genotypes[2, ]) / sum(genotypes), lty = 2)
}, width = 6, height = 4)

#' `as.vector(t(genotypes))` reads the table row by row, so `rep` makes one
#' entry per person. **What you see.** The share of cases climbs with each
#' copy (dashed line: the overall share). The trend test gives a smaller
#' p-value than the general 2-df test, because it looks only for this
#' pattern, and it agrees closely with the [logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md), which also
#' gives the size of the effect: the odds of being a case grow by about 1.7
#' times per copy.
#'

#' ## 8. Do not cut a measurement into bins
#'
#' Papers often turn a measurement into categories (plaque thickness "none",
#' "thin", "moderate", "thick") and then compare another variable across the
#' categories with Kruskal-Wallis. This costs power (Royston et al. 2006),
#' because it throws away two things: the exact values inside each bin, and
#' the order of the bins (Kruskal-Wallis would give the same answer if the
#' bins were shuffled). A simulation: 80 people, a lipid marker that truly
#' rises a little with plaque thickness. We compare the power of (a)
#' Kruskal-Wallis across quartile bins of thickness, and (b) [Spearman's](../../../docs/terms/rank-correlation.md) rank
#' [correlation](../../../docs/terms/correlation.md) on the original values (Module 10).

#+ fig_binning
binning_power <- function(n_people, slope, n_simulations) {
  hits <- vapply(seq_len(n_simulations), function(run) {
    thickness <- stats::rgamma(n_people, shape = 2, scale = 0.5)
    lipid <- slope * thickness + stats::rnorm(n_people)
    bins <- cut(thickness, stats::quantile(thickness, c(0, 0.25, 0.5, 0.75, 1)), include.lowest = TRUE)
    c(binned = testing$kruskal_wallis(split(lipid, bins))[["p"]] < 0.05,
      raw = stats::cor.test(thickness, lipid, method = "spearman")$p.value < 0.05)
  }, c(binned = TRUE, raw = TRUE))
  rowMeans(hits)
}

power <- binning_power(80, 0.4, 1000)
course$show_table(data.frame(analysis = c("Kruskal-Wallis on 4 bins", "Spearman on raw values"),
                             power = unname(power)))
course$show_plot("binning", function() {
  graphics::par(mar = c(4.5, 13, 3, 1))
  graphics::barplot(unname(power), names.arg = c("Kruskal-Wallis on 4 bins", "Spearman on raw values"),
                    horiz = TRUE, las = 1, xlim = c(0, 1), border = NA,
                    col = c(plots$PALETTE[["light"]], plots$PALETTE[["blue"]]),
                    xlab = "power (share of 1,000 studies with p < 0.05)",
                    main = "Same data, same truth: binning loses power")
}, width = 7, height = 3.2)

#' `cut(x, breaks)` gives each value its bin, and `split(lipid, bins)` makes
#' one group of lipid values per bin. **What you see.** On exactly the same
#' simulated studies, the analysis of the raw values finds the real trend
#' more often than Kruskal-Wallis on bins. If the categories have an order,
#' use a method that knows it: a rank correlation, a trend test, a
#' regression on the measurement, or an ordinal regression (Module 48).
#'

#' ## What to take away
#'
#' 1. Paired data need paired tests: signed-rank for skewed measurements,
#'    McNemar for yes/no, Friedman for several conditions per subject.
#' 2. The sign test uses only directions; it is the right test for "do the
#'    replications agree in direction?".
#' 3. After Kruskal-Wallis, Dunn's test with Holm's adjustment says which
#'    pairs differ; a model with contrasts says by how much.
#' 4. Chi-squared works for any table with $(r-1)(c-1)$ degrees of freedom;
#'    if the columns have an order, the trend test has more power.
#' 5. Do not cut a measurement into bins; keep the values and their order.
#'
#' ## Sources
#'
#' - Armitage P (1955). Tests for linear trends in proportions and frequencies. *Biometrics* 11(3):375-386. [doi](https://doi.org/10.2307/3001775)
#' - Dinno A (2015). Nonparametric pairwise multiple comparisons in independent groups using Dunn's test. *The Stata Journal* 15(1):292-300. [doi](https://doi.org/10.1177/1536867X1501500117)
#' - Dunn OJ (1964). Multiple comparisons using rank sums. *Technometrics* 6(3):241-252. [doi](https://doi.org/10.1080/00401706.1964.10490181)
#' - Fagerland MW, Lydersen S, Laake P (2013). The McNemar test for binary matched-pairs data: mid-p and asymptotic are better than exact conditional. *BMC Medical Research Methodology* 13:91. [doi](https://doi.org/10.1186/1471-2288-13-91)
#' - Royston P, Altman DG, Sauerbrei W (2006). Dichotomizing continuous predictors in multiple regression: a bad idea. *Statistics in Medicine* 25(1):127-141. [doi](https://doi.org/10.1002/sim.2331)
#' - Sasieni PD (1997). From genotypes to genes: doubling the sample size. *Biometrics* 53(4):1253-1261. [doi](https://doi.org/10.2307/2533494)
#'
#' **Next:** [Module 09 Power, sample size, and design](09_power_and_sample_size.nb.html).
