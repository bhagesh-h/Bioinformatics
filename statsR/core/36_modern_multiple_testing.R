#' ---
#' title: "Module 36 - [Multiple testing](../../../docs/terms/multiple-testing.md) beyond [Benjamini-Hochberg](../../../docs/terms/benjamini-hochberg.md)"
#' output: html_notebook
#' ---
#'

#' # Module 36: Multiple testing beyond Benjamini-Hochberg
#'
#' **Curriculum link:** Topic 36, equations (36.1)-(36.6)
#' ([Topic 36](../../../docs/topics/topic-36-multiple-testing-beyond-benjamini-hochberg.md))
#' **Assumes:** `08`.
#' **Reading order:** step 42 of 74, about 75 minutes.
#'
#' **Next:** [Module 37 Measurement error](37_measurement_error_and_regression.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 08 we tested thousands of genes at once. The Benjamini-Hochberg method (BH) kept the **false
#' discovery rate** ([FDR](../../../docs/terms/false-discovery-rate.md)) at 5%: on average, at most 5% of the genes on our list are false. The share of false genes on *one* list is the
#' [false discovery proportion](../../../docs/terms/false-discovery-proportion.md) (FDP). We cannot see it. The FDR is its average over many studies.
#'
#' BH looks only at the [p-values](../../../docs/terms/p-value.md). It treats all genes alike. But often we know more. A gene with 5 reads has little chance to
#' show anything, a gene with 5,000 reads has a good one. **Can we use what we know, and still keep the promise of 5%?** Two more questions
#' follow. What does the promise mean when genes are correlated? And what if we select genes in a regression, where there are no simple
#' p-values?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | genes differ in their chance to be found | p-value [histograms](../../../docs/terms/histogram.md) in groups |
#' | weights for p-values, eqs. (36.1)-(36.2) | learning on one half, using on the other |
#' | the trap: weights that look at the p-values | counting errors in a simulation |
#' | the FDR is an average | correlated tests |
#' | [e-values](../../../docs/terms/e-value-multiple-testing.md) and e-BH, eqs. (36.3)-(36.4) | |
#' | [knockoffs](../../../docs/terms/knockoff-filter.md): fake features as controls, eqs. (36.5)-(36.6) | |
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
testing <- course$library("testing")

course$setup("36_modern_multiple_testing")
set.seed(36)

#' ## 1. Some genes have a better chance than others
#'
#' We simulate 10,000 genes. 10% are really changed. The more a gene is expressed, the clearer its signal. The mean expression is known
#' before we test. A quantity like this is called a **[covariate](../../../docs/terms/covariate.md)** of the test.
#'

#+ groups
# Expression, truth and p-value of m genes. The signal grows with the expression.
screen <- function(m = 10000) {
  expression <- stats::runif(m, 0, 4)                                      # log10 of the mean count
  changed <- stats::runif(m) < 0.1
  z <- stats::rnorm(m, ifelse(changed, 0.5 + 0.9 * expression, 0), 1)
  data.frame(expression = expression, changed = changed, pvalue = 2 * stats::pnorm(-abs(z)))
}

genes <- screen()
course$show_plot("groups", function() {
  graphics::par(mfrow = c(1, 3))
  for (group in 1:3) {
    inside <- genes$expression >= (group - 1) * 4 / 3 & genes$expression < group * 4 / 3
    graphics::hist(genes$pvalue[inside], 20, col = plots$PALETTE[["blue"]], border = "white", ylim = c(0, 550), xlab = "p-value", ylab = "genes", main = paste(c("low", "middle", "high")[group], "expression"))
  }
}, width = 12, height = 4)

#' **What you see.** All three groups have the same flat floor. These are the unchanged genes. The peak near zero grows with
#' the expression. In the low group there is almost nothing to find, but all these tests make the correction harder.
#'

#' ## 2. Give each gene a weight
#'
#' Think of 5% as a budget. BH gives every gene the same share. With **weights** we give more to promising genes and
#' less to the others. The budget must stay the same, so the average weight is 1 (eq. (36.1)):
#'
#' $$\frac 1m \sum_{i=1}^m w_i = 1$$
#'
#' where $m$ is the number of genes and $w_i$ the weight of gene $i$. Then we use BH on $p_i / w_i$. A weight of 2 halves the
#' p-value. A weight of 0 drops the gene. So the *filtering* of Module 08 is a special case.
#'

#' ### Example 1: Four genes
#'
#' **Goal.** We find the genes 1, 2, 3 and 4 times as promising. The p-values are 0.01, 0.02, 0.03 and 0.04. Find the weights and the weighted
#' p-values.
#'

#+ example_1
promise <- 1:4
weights <- promise / mean(promise)
cat("weights:           ", weights, "\n")
cat("weighted p-values: ", c(0.01, 0.02, 0.03, 0.04) / weights, "\n")

#' **What you see.** The weights are 0.4, 0.8, 1.2 and 1.6. All weighted p-values are 0.025.
#'
#' **Why.** Dividing by the mean keeps the average at 1. The first gene pays for the last one.
#'
#' Where do good weights come from? From the data, but with care: *a gene must not have a say in its own weight*. So
#' we split the genes at random into two halves. The weights for one half are learned from the other half (eq. (36.2)). This is the idea of
#' **independent hypothesis weighting**, [IHW](../../../docs/terms/weighted-bh-and-independent-filtering.md) (Ignatiadis et al. 2016). IHW searches for the weights that give the most discoveries. We use a
#' simpler rule. Cut the genes into five groups by expression. If nothing were changed, 5% of the p-values in a group would be below 0.05. Whatever
#' is above these 5% shows how promising the group is.
#'

#+ covariate_weights
# Saved in the course library as biostat/testing.R
# Weights for BH from a covariate. The weights of one half of the tests are learned from the other half.
covariate_weights <- function(pvalues, covariate, n_groups = 5) {
  group <- findInterval(covariate, stats::quantile(covariate, seq_len(n_groups - 1) / n_groups)) + 1
  half <- sample(0:1, length(pvalues), replace = TRUE)
  weights <- numeric(length(pvalues))
  for (this in 0:1) {
    learn <- half != this
    use <- half == this
    surplus <- sapply(seq_len(n_groups), function(g) max(0, mean(pvalues[learn & group == g] < 0.05) - 0.05))
    promise <- surplus[group[use]] + 0.1 * mean(surplus) + 1e-6           # a little for everybody
    weights[use] <- promise / mean(promise)
  }
  weights
}

#' We compare four ways in 50 simulated screens: plain BH, dropping the 40% or the 60% of the genes with the lowest expression,
#' and weights.
#'

#+ weights
testing <- course$library("testing")

result <- function(found, changed) c(sum(found), sum(found & changed), sum(found & !changed) / max(1, sum(found)))

ways <- c("BH", "drop 40%, BH", "drop 60%, BH", "weighted BH")
filter_first <- function(genes, drop) {
  kept <- genes$expression > stats::quantile(genes$expression, drop)
  found <- logical(nrow(genes))
  found[kept] <- testing$bh_adjust(genes$pvalue[kept]) <= 0.05
  result(found, genes$changed)
}
results <- replicate(50, {
  genes <- screen()
  weights <- testing$covariate_weights(genes$pvalue, genes$expression)
  last <<- data.frame(expression = genes$expression, weight = weights)     # keep the last screen for the figure
  cbind(result(testing$bh_adjust(genes$pvalue) <= 0.05, genes$changed), filter_first(genes, 0.4), filter_first(genes, 0.6), result(testing$bh_adjust(genes$pvalue / weights) <= 0.05, genes$changed))
})                                                                         # 3 numbers x 4 ways x 50 screens
course$show_table(data.frame(genes_found = rowMeans(results[1, , ]), really_changed = rowMeans(results[2, , ]), share_of_false_genes = rowMeans(results[3, , ]), row.names = ways), digits = 3)

course$show_plot("weights", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(last$expression, last$weight, pch = 19, cex = 0.3, col = plots$PALETTE[["blue"]], xlab = "log10 mean expression", ylab = "weight", main = "weights learned in the last screen")
  graphics::abline(h = 1, lty = 2)
  graphics::boxplot(t(results[2, , ]), names = ways, medcol = plots$PALETTE[["red"]], col = "white", ylab = "really changed genes found")
}, width = 12, height = 4.2)

#' **What you see.** The weights are small for low expression and large for high expression. Each group has two values, because each half learned its own.
#' Weighting finds more genes than BH, for the same share of false genes (about 5%).
#'
#' Filtering is as good *if the cut is right*. Dropping 40% helps. Dropping 60% throws away too many genes that we could have found, and it is worse
#' than no filter. With real data you do not know the right cut. The weights find it from the data.
#'
#' How much you gain depends on the data. Korthauer et al. (2019) compared eight methods in simulations and six case studies. Those that
#' use a covariate had modestly more [power](../../../docs/terms/power.md), and they did no harm when the covariate was useless.
#'

#' ## 3. The trap: weights that look at the p-values
#'
#' It is tempting to give more weight to the genes that "look interesting". We try this on 1,000 genes of which **none** is changed. Genes with a p-value
#' below 0.1 get the weight 5. The others get less, so that the mean is 1. How often do we find something?
#'

#+ peeking
finds_something <- function(peek) {
  pvalues <- stats::runif(1000)
  weights <- rep(1, 1000)
  if (peek) {
    small <- pvalues < 0.1
    weights[small] <- 5
    weights[!small] <- (1000 - 5 * sum(small)) / sum(!small)               # the mean stays 1
  }
  any(testing$bh_adjust(pvalues / weights) <= 0.05)
}

for (peek in c(FALSE, TRUE)) {
  cat(sprintf("%s: a false discovery in %.1f%% of the studies\n", if (peek) "weights from the p-values" else "plain BH", 100 * mean(replicate(4000, finds_something(peek)))))
}

#' **What you see.** Plain BH keeps the 5%. With the clever weights false discoveries are four to five times as
#' frequent, although the average weight is 1.
#'
#' **Why.** The small p-values got a reward for being small. A covariate must be *independent of the p-value when nothing is changed*. The mean
#' expression over all samples is fine. The [fold change](../../../docs/terms/fold-change-and-log-fold-change.md) is not: it is a part of the test itself. Bourgon et al. (2010)
#' showed that some filters that people used have this problem.
#'

#' ## 4. The 5% is an average over studies
#'
#' Genes work together, so their tests are correlated. We make 1,000 tests, 100 with a real effect. In the second case all test
#' statistics share a common part, for example a hidden batch. We look at the share of false genes in each of 1,000 studies.
#'

#+ correlated
one_study <- function(correlation) {
  changed <- 1:1000 <= 100
  list(changed = changed, z = 3 * changed + sqrt(correlation) * stats::rnorm(1) + sqrt(1 - correlation) * stats::rnorm(1000))
}
share_of_false <- function(correlation) {
  study <- one_study(correlation)
  result(testing$bh_adjust(2 * stats::pnorm(-abs(study$z))) <= 0.05, study$changed)[3]
}

shares <- list("correlation 0" = replicate(1000, share_of_false(0)), "correlation 0.8" = replicate(1000, share_of_false(0.8)))
course$show_table(do.call(rbind, lapply(shares, function(share) data.frame(average_the_FDR = mean(share), studies_with_no_false_gene = mean(share == 0), studies_with_more_than_20_percent_false = mean(share > 0.2)))), digits = 3)

course$show_plot("correlated", function() {
  counts <- lapply(shares, function(share) graphics::hist(share, seq(0, 1, length.out = 41), plot = FALSE)$counts)
  colours <- grDevices::adjustcolor(plots$PALETTE[c("blue", "red")], 0.6)
  graphics::plot(NA, xlim = c(0, 1), ylim = c(0.7, 1500), log = "y", xlab = "share of false genes on the list of one study", ylab = "studies (log scale)")
  for (i in 1:2) {
    filled <- counts[[i]] > 0
    graphics::rect((which(filled) - 1) / 40, 0.7, which(filled) / 40, counts[[i]][filled], col = colours[i], border = NA)
  }
  graphics::abline(v = 0.05, lty = 2)
  graphics::legend("topright", bty = "n", fill = colours, border = NA, legend = names(shares))
}, width = 7.5, height = 4.2)

#' **What you see.** The average is below 5% in both cases. But with correlated tests it is all or
#' nothing. Most lists are clean, and some are mostly false. You have only one study, and you cannot see which kind it is.
#'
#' **What helps.** Take the common part out *before* testing: put the batch or the surrogate variables of Module 19 into the model.
#' Leek and Storey (2008) show that this can make the tests independent again.
#'

#' ## 5. E-values: evidence as a bet
#'
#' BH is proven for independent tests and for some kinds of positive [correlation](../../../docs/terms/correlation.md). What if we know nothing about the dependence?
#'
#' Think of a bet against the [null hypothesis](../../../docs/terms/null-and-alternative-hypothesis.md). You pay 1. If the null hypothesis is true, the game is fair or
#' worse, so on average you get back at most 1. The amount you get back is an **e-value** (eq. (36.3)):
#'
#' $$\mathbb E_{H_0}[e] \le 1$$
#'
#' If you get back 50, either you were very lucky or the null hypothesis is wrong. Getting 20 or more has a chance of at most 1/20 = 5% under the null
#' hypothesis. A [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio is an e-value: how much more probable is the data under the alternative than under the null?
#'
#' **e-BH** (Wang and Ramdas 2022) sorts the e-values from large to small and takes the first $k^*$ (eq. (36.4)):
#'
#' $$k^* = \max\Big\{k : e_{(k)} \ge \frac{m}{k\,\alpha}\Big\}$$
#'
#' where $e_{(k)}$ is the $k$-th largest e-value, $m$ the number of tests and $\alpha$ the FDR that we accept. It keeps
#' the FDR under *any* dependence.
#'

#+ e_bh_function
# Saved in the course library as biostat/testing.R
# The e-BH method: TRUE for each discovery. The FDR holds under any dependence.
e_bh <- function(evalues, alpha = 0.05) {
  ordered <- sort(evalues, decreasing = TRUE)
  enough <- which(ordered >= length(evalues) / (seq_along(evalues) * alpha))
  if (length(enough)) evalues >= ordered[max(enough)] else logical(length(evalues))
}

#+ e_values
testing <- course$library("testing")

z <- stats::rnorm(1e6)                                                     # a million tests, nothing is changed
bets <- exp(3 * z - 4.5)                                                   # likelihood ratio: mean 3 against mean 0
cat(sprintf("nothing changed: average e-value %.2f, e-values of 20 or more: %.2f%%\n", mean(bets), 100 * mean(bets >= 20)))

rows <- list()
for (correlation in c(0, 0.8)) {
  counts <- replicate(500, {
    study <- one_study(correlation)
    cbind(BH = result(testing$bh_adjust(stats::pnorm(-study$z)) <= 0.05, study$changed), "e-BH" = result(testing$e_bh(exp(3 * study$z - 4.5)), study$changed))
  })
  for (name in c("BH", "e-BH")) {
    rows[[sprintf("%s, correlation %s", name, correlation)]] <- data.frame(really_changed_genes_found = mean(counts[2, name, ]), average_share_of_false_genes = mean(counts[3, name, ]))
  }
}
course$show_table(do.call(rbind, rows), digits = 3)

#' **What you see.** When nothing is changed the average e-value is about 1. (It is not exact, because a few rare, huge values carry much
#' of the average.) e-BH finds fewer genes than BH and makes fewer errors. This is the price of a promise that needs no
#' assumption about the dependence.
#'

#' ### Example 2: From a p-value to an e-value
#'
#' **Goal.** You have only a p-value of 0.001. A valid conversion is $e = 1/(2\sqrt p)$. Is the e-value above 20?
#'

#+ example_2
cat(sprintf("e = %.1f\n", 1 / (2 * sqrt(0.001))))

#' **What you see.** 15.8, which is below 20.
#'
#' **Why.** The conversion must be valid for every p-value, and this costs a lot. An e-value that is built as a likelihood ratio loses
#' less. Use e-values when the dependence is unknown or when you want to combine results by averaging. For ordinary gene lists BH is
#' stronger.
#'

#' ## 6. Knockoffs: a fake twin for every feature
#'
#' Now a different task. 200 genes, one outcome, and we want to *select* the genes that matter in a regression. How many of the selected ones
#' are false?
#'
#' The idea is like a placebo. For each gene we make a **knockoff**: a fake gene that is correlated with the other genes in the same way, but has nothing to do with
#' the outcome. Then gene and fake compete. We compute how important each looks and take the difference (eq. (36.5)):
#'
#' $$W_j = Z_j - \tilde Z_j$$
#'
#' where $Z_j$ is the importance of gene $j$ and $\tilde Z_j$ that of its fake. If the gene does not matter, it wins or loses against
#' its fake with equal chance. So the number of clear *losses* tells us how many of the clear *wins* are luck. The threshold is (eq. (36.6))
#'
#' $$\tau = \min\Big\{t > 0 : \frac{1 + \#\{j : W_j \le -t\}}{\#\{j : W_j \ge t\}} \le \alpha\Big\}$$
#'
#' where $\#$ means "the number of". We select all genes with $W_j \ge \tau$ (Barber and Candes 2015).
#'

#+ knockoff_threshold
# Saved in the course library as biostat/testing.R
# The knockoff+ threshold, eq. (36.6). Infinite if nothing can be selected.
knockoff_threshold <- function(W, alpha = 0.1) {
  for (t in sort(abs(W[W != 0]))) {
    if ((1 + sum(W <= -t)) / max(1, sum(W >= t)) <= alpha) return(t)
  }
  Inf
}

#' Our 200 genes are independent, so a fake is simply a fresh random gene. For correlated genes the fakes need a model of the correlations (Candes et al.
#' 2018). 20 genes matter. We accept 10% false genes.
#'

#+ knockoffs
testing <- course$library("testing")

matters <- 1:200 <= 20

regression_data <- function() {
  genes <- matrix(stats::rnorm(600 * 200), 600)                            # 600 samples, 200 genes
  list(genes = genes, outcome = as.vector(genes %*% (0.3 * matters)) + stats::rnorm(600))
}
compete <- function(data) {
  fakes <- matrix(stats::rnorm(600 * 200), 600)
  abs(as.vector(crossprod(data$genes, data$outcome))) / 600 - abs(as.vector(crossprod(fakes, data$outcome))) / 600
}

data <- regression_data()
W <- compete(data)
tau <- testing$knockoff_threshold(W)
ranking <- order(-W)
course$show_plot("knockoffs", function() {
  graphics::barplot(W[ranking], space = 0, border = NA, col = ifelse(matters[ranking], plots$PALETTE[["red"]], "grey80"), xlab = "genes, sorted (red: the gene matters)", ylab = "W: gene minus fake",
                    main = sprintf("above the upper line: %d genes; below the lower line: %d", sum(W >= tau), sum(W <= -tau)))
  graphics::abline(h = c(tau, -tau), lty = 2, col = plots$PALETTE[["blue"]])
}, width = 9, height = 4.4)

many <- replicate(200, {
  W <- compete(regression_data())
  result(W >= testing$knockoff_threshold(W), matters)
})
cat(sprintf("200 studies: on average %.1f of the 20 genes found, share of false genes %.3f (accepted: 0.1)\n", mean(many[2, ]), mean(many[3, ])))
again <- replicate(6, {
  W <- compete(data)
  sum(W >= testing$knockoff_threshold(W))
})
cat("the same data with six different sets of fakes, genes selected:", again, "\n")

#' **What you see.** Most genes that matter win clearly against their fakes. The others are spread evenly around zero. Over many studies the share of false genes stays
#' below the accepted 10%.
#'
#' The last line shows a weakness: other fakes give another list. Ren and Barber (2024) repeat the procedure and combine the runs with e-values. In data
#' on Crohn's disease, knockoffs made twice as many discoveries as the original analysis (Candes et al. 2018).
#'

#' ### Example 3: The smallest possible list
#'
#' **Goal.** At some threshold 12 genes win and 1 loses. Can we stop here with $\alpha = 0.1$? And what is the shortest list
#' that can ever pass?
#'

#+ example_3
cat(sprintf("(1 + 1) / 12 = %.3f\n", 2 / 12))
cat(sprintf("with no loss at all: 1 / wins <= 0.1 needs %d wins\n", as.integer(ceiling(1 / 0.1))))

#' **What you see.** 0.167 is too much. And no list with fewer than 10 genes can pass.
#'
#' **Why.** The "1 +" protects against luck. If only three genes matter, knockoffs with $\alpha = 0.1$ will
#' usually select nothing.
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | an ordinary gene list | BH |
#' | many tests and a good covariate, such as mean expression | IHW, or filter by the covariate |
#' | you are not sure that the covariate is allowed | shuffle the labels (Module 34): is the p-value still flat in every group? |
#' | strongly correlated tests | first model the common cause (Module 19) |
#' | unknown dependence, and you need a guarantee | e-BH |
#' | selecting features in a regression, 10 or more expected | knockoffs, repeated |
#'

#' ## What to take away
#'
#' 1. Knowing which tests have a chance gives you more discoveries for the same error rate.
#' 2. Weights must average 1, and no test may influence its own weight.
#' 3. A covariate that looks at the group difference breaks the promise.
#' 4. The FDR is an average over studies. With correlated genes one list can be much worse.
#' 5. e-BH holds under any dependence but finds less.
#' 6. Knockoffs count how often fakes win, and so estimate the false discoveries.
#'
#' ## Sources
#'
#' - Barber RF, Candes EJ (2015). Controlling the false discovery rate via knockoffs. *Annals of Statistics* 43(5):2055-2085. [doi](https://doi.org/10.1214/15-AOS1337)
#' - Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107(21):9546-9551. [doi](https://doi.org/10.1073/pnas.0914005107)
#' - Candes E, Fan Y, Janson L, Lv J (2018). Panning for gold: model-X knockoffs for high dimensional controlled variable selection. *Journal of the Royal Statistical Society B* 80(3):551-577. [doi](https://doi.org/10.1111/rssb.12265)
#' - Ignatiadis N, Klaus B, Zaugg JB, Huber W (2016). Data-driven hypothesis weighting increases detection power in genome-scale multiple testing. *Nature Methods* 13(7):577-580. [doi](https://doi.org/10.1038/nmeth.3885)
#' - Korthauer K, et al. (2019). A practical guide to methods controlling false discoveries in computational biology. *Genome Biology* 20:118. [doi](https://doi.org/10.1186/s13059-019-1716-1)
#' - Leek JT, Storey JD (2008). A general framework for multiple testing dependence. *PNAS* 105(48):18718-18723. [doi](https://doi.org/10.1073/pnas.0808709105)
#' - Ren Z, Barber RF (2024). Derandomised knockoffs: leveraging e-values for false discovery rate control. *Journal of the Royal Statistical Society B* 86(1):122-154. [doi](https://doi.org/10.1093/jrsssb/qkad085)
#' - Wang R, Ramdas A (2022). False discovery rate control with e-values. *Journal of the Royal Statistical Society B* 84(3):822-852. [doi](https://doi.org/10.1111/rssb.12489)
#'
#' **Next:** [Module 37 Measurement error](37_measurement_error_and_regression.nb.html).
#'
