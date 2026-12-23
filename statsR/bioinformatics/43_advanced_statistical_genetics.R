#' ---
#' title: "Applied 43 - Which variant, which gene, how large?"
#' output: html_notebook
#' ---
#'

#' # Applied 43: Which variant, which gene, how large?
#'
#' **Curriculum link:** Topic 43, equations (43.1)-(43.8)
#' ([Topic 43](../../../docs/topics/topic-43-fine-mapping-colocalisation-and-heritability.md))
#' **Core modules used:** 08 (selection), 11 (regression), 24 ([GWAS](../../../docs/terms/gwas.md)), 32 (natural experiments), 33 ([Bayes factors](../../../docs/terms/bayes-factor.md)).
#'
#' **Reading order:** step 69 of 74, about 90 minutes.
#' **Next:** [Module 56 Instruments, mediation and heritability](56_instruments_mediation_heritability.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 24 we scanned the genome and found towers of significant [SNPs](../../../docs/terms/snp.md). A tower is a place on the genome. It does not tell us which SNP is the cause, or which gene.
#'
#' **A real case.** The strongest signal for obesity lies inside of the gene *FTO*. So is *FTO* the obesity gene? Smemo et al. (2014) found that this piece of DNA touches the start of another gene, *IRX3*, far away. In human brains the obesity SNPs go together with the expression of *IRX3*, not of *FTO*. Claussnitzer et al. (2015) then found one SNP in the region that changes a switch for *IRX3* and *IRX5* in fat cells. The nearest gene was not the answer.
#'
#' This module takes the steps after a GWAS, with one question each:
#'
#' 1. Which SNP of the tower could be the cause?
#' 2. Do the disease and the gene share the same SNP?
#' 3. Are thousands of weak signals real, or a [bias](../../../docs/terms/bias.md)?
#' 4. Does one trait cause another, if some SNPs break the rules?
#' 5. How large is the effect really?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [fine-mapping](../../../docs/terms/fine-mapping-and-credible-set.md): a list of possible causes, eqs. (43.1)-(43.3) | Bayes factors for many SNPs at once |
#' | [colocalisation](../../../docs/terms/colocalisation.md), eq. (43.4) | adding very small numbers on the log scale |
#' | [LD](../../../docs/terms/linkage-disequilibrium.md) score regression, eqs. (43.5)-(43.6) | regression with `lm` |
#' | [Mendelian randomisation](../../../docs/terms/instrumental-variable-and-mendelian-randomisation.md) with bad SNPs, eq. (43.7) | weighted median |
#' | the winner's curse, eq. (43.8) | selection of the largest results |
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

course$setup("43_advanced_statistical_genetics")
set.seed(43)

#' ## 1. Which SNP is the cause?
#'
#' We make 60 SNPs that lie next to each other, in 4000 people. Neighbours are in strong LD: they are inherited together. Only SNP 30 changes the trait.
#'

#+ genotypes
# 0, 1 or 2 copies of each SNP. `rho` links the neighbours, `shift` makes copies rarer in a population.
genotypes <- function(people, snps, rho, shift = 0) {
  copies <- 0
  for (parent in 1:2) {
    z <- matrix(stats::rnorm(people * snps), people)
    for (j in 2:snps) z[, j] <- rho * z[, j - 1] + sqrt(1 - rho^2) * z[, j]
    copies <- copies + t(t(z) > 0.3 + shift)
  }
  copies
}

# Effect and standard error of each SNP (rows) for each trait (columns), one simple regression each.
scan <- function(g, traits) {
  g <- sweep(g, 2, colMeans(g))
  traits <- sweep(traits, 2, colMeans(traits))
  spread <- colSums(g^2)
  effect <- crossprod(g, traits) / spread
  rest <- rep(colSums(traits^2), each = ncol(g)) - effect^2 * spread
  list(effect = effect, se = sqrt(rest / (nrow(g) - 2) / spread))
}
noise <- function(rows, columns, sd = 1) matrix(stats::rnorm(rows * columns, 0, sd), rows)

people <- 4000
snps <- 60
cause <- 30
g <- genotypes(people, snps, 0.99)
trait <- 0.2 * g[, cause] + noise(people, 1)
result <- scan(g, trait)
minus_log_p <- -log10(2 * stats::pnorm(-abs(result$effect / result$se)))[, 1]
cat(sprintf("best SNP: %d, SNPs below p = 5e-8: %d\n", which.max(minus_log_p), sum(minus_log_p > -log10(5e-8))))

#' For each SNP we ask: how much better do the data fit if this SNP has an effect? That is a Bayes factor (Module 33). Wakefield (2009) gives a simple form that needs only the estimate and its [standard error](../../../docs/terms/standard-error.md) (eq. (43.1)):
#'
#' $$\text{ABF} = \sqrt{\frac{s^2}{s^2+W}}\;\exp\!\Big(\frac{W}{s^2+W}\cdot\frac{\hat\beta^2}{2s^2}\Big)$$
#'
#' where $\hat\beta$ is the estimated effect, $s$ its standard error, and $W$ says how large real effects usually are (their [variance](../../../docs/terms/variance.md); here $0.15^2$).
#'
#' Assume that exactly one SNP of the tower is the cause, and each has the same chance before we look. Then the probability of SNP $j$ is its share of the total (eq. (43.2)):
#'
#' $$\text{PIP}_j = \frac{\text{ABF}_j}{\sum_k \text{ABF}_k}$$
#'
#' PIP means [posterior](../../../docs/terms/prior-and-posterior.md) inclusion probability. Sort the SNPs by PIP and take them until the sum is at least 0.95 (eq. (43.3)). This list is the **95% credible set**.
#'

#+ fine_mapping
log_abf <- function(effect, se, w = 0.15^2) 0.5 * log(se^2 / (se^2 + w)) + w / (se^2 + w) * effect^2 / (2 * se^2)

probabilities <- function(log_bayes) {
  shares <- exp(sweep(log_bayes, 2, apply(log_bayes, 2, max)))                           # the largest one becomes 1: no overflow
  sweep(shares, 2, colSums(shares), "/")
}

# TRUE for the SNPs in the set: a SNP is needed as long as the better ones do not reach the level.
credible_set <- function(pip, level = 0.95) {
  apply(pip, 2, function(p) {
    order_p <- order(-p)
    inside <- logical(length(p))
    inside[order_p] <- cumsum(p[order_p]) - p[order_p] < level - 1e-9
    inside
  })
}

pip <- probabilities(log_abf(result$effect, result$se))
inside <- credible_set(pip)[, 1]
course$show_plot("fine_mapping", function() {
  graphics::par(mfrow = c(1, 2))
  r2 <- stats::cor(g)[cause, ]^2
  graphics::plot(minus_log_p, pch = 19, col = grDevices::hcl.colors(100, rev = TRUE)[pmax(1, ceiling(100 * r2))], xlab = "SNP", ylab = "-log10(p)", main = "the tower (dark: high r squared with SNP 30)")
  graphics::abline(h = -log10(5e-8), lty = 2, col = plots$PALETTE[["red"]])
  graphics::abline(v = cause, lty = 3)
  graphics::plot(pip[, 1], type = "h", lwd = 5, lend = 1, col = plots$PALETTE[ifelse(inside, "red", "grey")], xlab = "SNP", ylab = "PIP", main = sprintf("size of the credible set (red): %d", sum(inside)))
  graphics::abline(v = cause, lty = 3)
}, width = 13, height = 4.4)

#' **What you see.** Many neighbours are significant, but only a few can be the cause. The dotted line marks the true one. The set is a small list to test in the laboratory. Maller et al. (2012) did this for 14 regions and 3 diseases. In 3 of the regions much of the probability was on a single SNP.
#'
#' ### Example 1: A Bayes factor by hand
#'
#' **Goal.** A SNP has effect 0.1 with standard error 0.02. How strong is the evidence?
#'

#+ example_1
cat(sprintf("Bayes factor %s\n", format(round(exp(log_abf(0.1, 0.02))), big.mark = ",")))

#' **What you see.** The data are about 28,000 times more probable with an effect than without.
#'
#' **Why.** $z = 0.1/0.02 = 5$. The exponential part gives $e^{0.98 \times 12.5}$, about 216,000. The square root (0.13) takes some of it back, because "some effect" is a vague guess.
#'
#' ### Example 2: A credible set by hand
#'
#' **Goal.** The PIPs are 0.5, 0.3, 0.1, 0.05 and 0.05. How many SNPs are in the 95% set?
#'

#+ example_2
print(sum(credible_set(matrix(c(0.5, 0.3, 0.1, 0.05, 0.05)))))

#' **What you see.** Four: 0.5 + 0.3 + 0.1 + 0.05 = 0.95.
#'
#' Can we trust the set? We repeat the study 1000 times with a weaker effect (0.15), each time with another cause. Then we break the assumption: two SNPs are causes.
#'

#+ repeat_fine_mapping
repeats <- 1000
# `causes`: a list with one vector for each cause, one value for each study.
fine_map <- function(causes) {
  traits <- noise(people, repeats) + 0.15 * Reduce(`+`, lapply(causes, function(snp) g[, snp]))
  result <- scan(g, traits)
  inside <- credible_set(probabilities(log_abf(result$effect, result$se)))
  list(best = apply(abs(result$effect / result$se), 2, which.max), inside = inside, found = lapply(causes, function(snp) inside[cbind(snp, seq_len(repeats))]))
}

one <- sample(snps, repeats, replace = TRUE)
single <- fine_map(list(one))
cat(sprintf("one cause:  the best SNP is the cause in %.0f%%, the set contains it in %.0f%%, typical size %.0f SNPs\n", 100 * mean(single$best == one), 100 * mean(single$found[[1]]), stats::median(colSums(single$inside))))
double <- fine_map(list(rep(15, repeats), rep(45, repeats)))
cat(sprintf("two causes: the set contains both in %.0f%%\n", 100 * mean(double$found[[1]] & double$found[[2]])))

#' **What you see.** The best SNP is the wrong one in about one of four studies. The credible set contains the cause in 98 to 99% of the studies, as promised, and it is short: typically 3 SNPs of 60. With two causes the promise is broken. Only one set in five contains both, and nothing in the result warns us.
#'
#' **Why.** The method was told that there is one cause, so it picks one of the two towers. Newer methods allow several causes: FINEMAP (Benner et al. 2016) and SuSiE (Wang et al. 2020), which gives one set for each cause. All of them need the LD of the *same* kind of people as in the GWAS. Schaid et al. (2018) review the choices.
#'

#' ## 2. Which gene? Two towers in the same place
#'
#' A SNP can also change the expression of a gene (an **eQTL**). If the tower of the disease and the tower of the gene are in the same place, is it the same SNP? Or two different SNPs that are neighbours? This was the question for *FTO* and *IRX3*.
#'
#' **Colocalisation** (Giambartolomei et al. 2014) compares five stories:
#'
#' | | the story | weight |
#' |---|---|---|
#' | $H_0$ | no cause here | 1 |
#' | $H_1$ | only the disease | $p_1 \sum_j A_j$ |
#' | $H_2$ | only the gene | $p_2 \sum_j B_j$ |
#' | $H_3$ | both, two different SNPs | $p_1 p_2 \sum_{j \ne k} A_j B_k$ |
#' | $H_4$ | both, the **same** SNP | $p_{12} \sum_j A_j B_j$ |
#'
#' where $A_j$ and $B_j$ are the Bayes factors of SNP $j$ for the disease and for the gene, $p_1 = p_2 = 10^{-4}$ are the chances that a SNP acts on one trait, and $p_{12} = 10^{-5}$ on both. Divide each weight by the sum, and you have the probability of each story. The last row is eq. (43.4).
#'

#+ same_snp
# log of the sum of exp(x), without overflow.
log_sum <- function(x) {
  top <- apply(x, 2, max)
  top + log(colSums(exp(sweep(x, 2, top))))
}

# Probability of the five stories from the log Bayes factors of two traits.
colocalise <- function(a, b, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5) {
  sum_a <- log_sum(a)
  sum_b <- log_sum(b)
  same <- log_sum(a + b)
  different <- sum_a + sum_b + log1p(-exp(same - sum_a - sum_b))
  probabilities(rbind(H0 = 0 * sum_a, H1 = log(p1) + sum_a, H2 = log(p2) + sum_b, H3 = log(p1 * p2) + different, H4 = log(p12) + same))
}

# The disease comes from SNP 30, the gene from `gene_snp`; the gene is measured in fewer people.
average_stories <- function(gene_snp, gene_people = people, repeats = 300) {
  first <- seq_len(gene_people)
  disease <- scan(g, 0.15 * g[, cause] + noise(people, repeats))
  gene <- scan(g[first, ], 0.2 * g[first, gene_snp] + noise(gene_people, repeats))
  rowMeans(colocalise(log_abf(disease$effect, disease$se), log_abf(gene$effect, gene$se)))
}

r2 <- stats::cor(g)[cause, ]^2
stories <- rbind(average_stories(cause), average_stories(50), average_stories(31), average_stories(cause, 200))
rownames(stories) <- c("the same SNP", sprintf("SNP 50 (r2 = %.2f)", r2[50]), sprintf("SNP 31 (r2 = %.2f)", r2[31]), "the same SNP, gene in 200 people")
print(round(stories, 2))

course$show_plot("same_snp", function() {
  graphics::par(mar = c(4, 15, 2, 11), xpd = TRUE)
  colours <- plots$PALETTE[c("light", "grey", "purple", "orange", "green")]
  graphics::barplot(t(stories[4:1, ]), horiz = TRUE, las = 1, col = colours, border = NA, xlab = "average probability", main = "the gene is changed by ...")
  graphics::legend(1.03, 4, bty = "n", fill = colours, border = NA, legend = c("H0 nothing", "H1 only the disease", "H2 only the gene", "H3 two SNPs", "H4 the same SNP"))
}, width = 10, height = 4)

#' **What you see.**
#'
#' - The same SNP, and a clearly different one (SNP 50): the method gives the right answer.
#' - SNP 31 is a *different* cause, but it is nearly always inherited together with SNP 30. The method says "the same SNP" with almost 90%. From these data nobody can tell them apart. So "the same SNP" means "the same SNP or a very close friend".
#' - The gene measured in only 200 people: $H_1$, "only the disease", gets most of the weight. That is not evidence against the gene. The study of the gene was too small.
#'
#' Two more limits. The method again assumes one cause for each trait; Wallace (2021) recommends to combine it with SuSiE when there are more. And the same SNP for both does not prove that the gene causes the disease. The SNP can change two things that have nothing to do with each other.
#'

#' ## 3. Many weak signals: real, or a bias?
#'
#' In Module 24 the inflation factor $\lambda$ was 1 if nothing was wrong. But if thousands of SNPs have tiny real effects (a **polygenic** trait), $\lambda$ is also above 1. How can we tell this from a bias, such as mixed populations?
#'
#' The trick (Bulik-Sullivan et al. 2015): a SNP with many friends in LD also picks up *their* effects. Its **LD score** is $\ell_j = \sum_k r_{jk}^2$, the sum of the squared [correlations](../../../docs/terms/correlation.md) with all SNPs around it. Then (eq. (43.5)):
#'
#' $$\mathbb E[\chi^2_j] = \frac{N h^2}{M}\,\ell_j + 1 + N a$$
#'
#' where $\chi^2_j = z_j^2$ is the [test statistic](../../../docs/terms/test-statistic.md) of SNP $j$, $N$ the number of people, $M$ the number of SNPs, $h^2$ the **[heritability](../../../docs/terms/heritability.md)** (the part of the variance of the trait that the SNPs explain), and $a$ the bias. Real effects make a **slope**. A bias lifts all SNPs in the same way: it moves the **intercept**. From the slope we get (eq. (43.6)):
#'
#' $$\hat h^2 = \frac{M}{N} \times \text{slope}$$
#'
#' We make two studies with 3000 people from two populations. Trait 1 is polygenic with $h^2 = 0.3$. Trait 2 has no genes at all, but it is higher in one population, for example because of the food.
#'

#+ ld_score
people <- 3000
blocks <- 100
size <- 20
population <- rep(0:1, each = people / 2)
parts <- lapply(stats::runif(blocks, 0, 0.97), function(rho) {                           # each block has its own strength of LD
  shift <- stats::rnorm(size, 0, 0.12)                                                   # SNPs differ in frequency between the populations
  rbind(genotypes(people / 2, size, rho, -shift / 2), genotypes(people / 2, size, rho, shift / 2))
})
ld_score <- unlist(lapply(parts, function(part) colSums(stats::cor(part)^2)))
big <- scale(do.call(cbind, parts))
m <- ncol(big)

repeats <- 100
polygenic <- big %*% noise(m, repeats, sqrt(0.3 / m)) + noise(people, repeats, sqrt(0.7))
biased <- 0.5 * population + noise(people, repeats)

studies <- lapply(list("1: polygenic" = polygenic, "2: two populations" = biased), function(traits) {
  result <- scan(big, traits)
  chi2 <- (result$effect / result$se)^2
  line <- rowMeans(stats::coef(stats::lm(chi2 ~ ld_score)))
  list(average = rowMeans(chi2), line = line, row = c(lambda = mean(apply(chi2, 2, stats::median)) / stats::qchisq(0.5, 1), intercept = line[[1]], heritability = m / people * line[[2]]))
})
course$show_plot("ld_score", function() {
  graphics::par(mfrow = c(1, 2))
  group <- ceiling(20 * rank(ld_score, ties.method = "first") / m)
  for (name in names(studies)) {
    study <- studies[[name]]
    graphics::plot(tapply(ld_score, group, mean), tapply(study$average, group, mean), pch = 19, col = plots$PALETTE[["blue"]], xlim = c(0, max(ld_score)), ylim = c(0.8, max(sapply(studies, function(s) s$line[1] + s$line[2] * max(ld_score)))), xlab = "LD score", ylab = "average chi-square", main = paste("trait", name))
    graphics::abline(study$line, lwd = 2, col = plots$PALETTE[["red"]])
    graphics::abline(h = 1, lty = 3)
  }
}, width = 12, height = 4.4)
print(round(t(sapply(studies, function(study) study$row)), 2))

#' **What you see.** Both traits have nearly the same $\lambda$, about 1.8. With $\lambda$ alone we could not tell them apart. The LD score can:
#'
#' - Trait 1: the line goes up, and the intercept is close to 1. The heritability comes out a little below the true 0.3.
#' - Trait 2: the line is flat, and the intercept is about 1.8. No heritability, only bias.
#'
#' In real GWAS with many people, Bulik-Sullivan et al. (2015) found that most of the inflation comes from polygenic traits, not from bias.
#'
#' ### Example 3: Heritability from a slope
#'
#' **Goal.** One million SNPs, 100,000 people, slope 0.03. What is the heritability?
#'

#+ example_3
cat(sprintf("%.2f\n", 1e6 / 1e5 * 0.03))

#' **What you see.** 0.30. The SNPs explain 30% of the differences between the people in this study. It does not say that 30% of the trait of one person is genetic, and it can differ in another population.
#'

#' ## 4. Does X cause Y, if some SNPs break the rules?
#'
#' In Example 5 of Module 24, SNPs for cholesterol worked like a natural experiment: people get them at random. The usual estimate (IVW) needs that all SNPs act on the disease *only through* cholesterol. A SNP with a second path (**pleiotropy**) breaks the rule.
#'
#' Two estimates are more careful:
#'
#' - **MR-Egger** (Bowden et al. 2015) adds an intercept (eq. (43.7)): $\hat\beta_j = \beta_0 + \beta\,\hat\gamma_j + \epsilon_j$, where $\hat\gamma_j$ is the effect of SNP $j$ on X, $\hat\beta_j$ its effect on Y, $\beta$ the causal effect, and $\beta_0$ the average of the second paths. It can handle bad SNPs, if the second path has nothing to do with the strength $\hat\gamma_j$.
#' - **Weighted median** (Bowden et al. 2016): each SNP gives its own answer $\hat\beta_j/\hat\gamma_j$, and we take the middle one. It is right as long as the good SNPs have more than half of the weight.
#'
#' We test all three in four worlds. The true effect is 0.3, with 30 SNPs and 1000 studies in each world.
#'

#+ bad_snps
# `bad`: part of the SNPs with a second path; `linked`: the second path is larger for strong SNPs.
three_answers <- function(bad, linked = FALSE, snps = 30, se = 0.01) {
  on_x <- stats::runif(snps, 0.05, 0.2)
  second_path <- if (linked) 0.25 * on_x else stats::runif(snps, 0.01, 0.05)
  second_path[seq_len(snps) > bad * snps] <- 0
  on_y <- 0.3 * on_x + second_path + stats::rnorm(snps, 0, se)
  on_x <- on_x + stats::rnorm(snps, 0, 0.003)                                            # we see only an estimate
  ratio <- on_y / on_x
  weight <- on_x^2
  sorted <- order(ratio)
  middle <- which(cumsum(weight[sorted]) >= sum(weight) / 2)[1]
  c(IVW = sum(on_x * on_y) / sum(weight), Egger = stats::cov(on_x, on_y) / stats::var(on_x), median = ratio[sorted][middle])
}

worlds <- list("all SNPs good" = list(0, FALSE), "30% bad" = list(0.3, FALSE), "70% bad" = list(0.7, FALSE), "70% bad, strong SNPs more" = list(0.7, TRUE))
answers <- lapply(worlds, function(world) t(replicate(1000, three_answers(world[[1]], world[[2]]))))
course$show_plot("bad_snps", function() {
  graphics::par(mfrow = c(1, 4))
  for (name in names(answers)) {
    graphics::boxplot(answers[[name]], outline = FALSE, col = plots$PALETTE[c("orange", "green", "purple")], ylim = c(0, 0.9), main = name, ylab = "estimate (truth 0.3)")
    graphics::abline(h = 0.3, lty = 2)
  }
}, width = 15, height = 4.4)
print(round(t(sapply(answers, colMeans)), 2))

#' **What you see.**
#'
#' - All SNPs good: all three are right. IVW is the most exact, Egger the least.
#' - 30% bad: IVW is too high. The median is much closer, but not perfect. Egger is right on average, but its box is wide: a single study can be far off.
#' - 70% bad: now the median fails too. Egger still works, because the second path has nothing to do with the strength of the SNP.
#' - 70% bad, and strong SNPs have a stronger second path: all three are wrong, and they nearly *agree*. Agreement is a good sign, not a proof.
#'
#' **In real life.** Bowden et al. (2016) looked at "good" cholesterol (HDL) and heart disease. The usual estimate said that HDL protects. The median and MR-Egger said: no effect, and this fits the experiments. So always report several estimates. If they agree, good. If not, say so. Module 56 shows how to find single bad SNPs.
#'

#' ## 5. The winner's curse
#'
#' In a GWAS we report only SNPs that pass a strict threshold. A SNP with a middle-sized effect passes only if chance made its estimate larger. So the reported effects are too large (Zhong and Prentice 2008). The average after selection is (eq. (43.8)):
#'
#' $$\mathbb E[\hat\beta \mid \hat\beta > c] = \beta + s\,\frac{\varphi(c/s-\beta/s)}{1-\Phi(c/s-\beta/s)}$$
#'
#' where $\beta$ is the true effect, $s$ the standard error, $c$ the smallest estimate that is significant, and $\varphi$ and $\Phi$ are the density and the distribution function of the [standard normal](../../../docs/terms/standard-normal-and-z-score.md). The fraction is the average of a normal curve after its lower part is cut off.
#'

#+ winners_curse
c_limit <- stats::qnorm(5e-8 / 2, lower.tail = FALSE)                                    # 5.45 standard errors
after_selection <- function(z) z + stats::dnorm(c_limit - z) / stats::pnorm(c_limit - z, lower.tail = FALSE)

estimates <- stats::rnorm(1e6, 4, 1)                                                     # true effect: 4 standard errors
reported <- estimates[estimates > c_limit]
course$show_plot("winners_curse", function() {
  graphics::par(mfrow = c(1, 2))
  breaks <- seq(-3, 11, 0.1)
  graphics::hist(estimates, breaks, col = plots$PALETTE[["grey"]], border = NA, xlim = c(0, 8.5), xlab = "estimate / standard error", ylab = "studies", main = "one SNP, a million studies")
  graphics::hist(reported, breaks, col = plots$PALETTE[["red"]], border = NA, add = TRUE)
  graphics::abline(v = 4, lwd = 2)
  graphics::legend("topleft", bty = "n", fill = c(plots$PALETTE[c("grey", "red")], "black"), border = NA, legend = c("all studies", "significant", "truth"))
  z <- seq(2, 9, length.out = 100)
  graphics::plot(z, after_selection(z) / z, type = "l", lwd = 2.5, col = plots$PALETTE[["red"]], ylim = c(0.9, 3), xlab = "true effect / standard error", ylab = "reported / true effect", main = "how much too large? eq. (43.8)")
  graphics::abline(h = 1, lty = 2)
}, width = 12, height = 4.4)
cat(sprintf("significant: %.1f%%; their average %.2f, formula %.2f, truth 4\n", 100 * mean(estimates > c_limit), mean(reported), after_selection(4)))

#' **What you see.** Only a few studies find this SNP, and all of them report an effect that is too large, by almost one half. For very strong SNPs (right side of the right figure) the problem is gone.
#'
#' ### Example 4: Planning the next study
#'
#' **Goal.** We believe the reported effect and plan a new study with 80% [power](../../../docs/terms/power.md). What power do we really have?
#'

#+ example_4
needed <- stats::qnorm(0.975) + stats::qnorm(0.8)                                        # 80% power needs a true effect of 2.8 standard errors
real <- 4 * needed / after_selection(4)                                                  # we plan for the reported effect, the truth is smaller
cat(sprintf("real power %.0f%%\n", 100 * stats::pnorm(stats::qnorm(0.975) - real, lower.tail = FALSE)))

#' **What you see.** Only about 48%, not 80%. The new study fails in half of the cases although the SNP is real.
#'
#' Palmer and Pe'er (2017) looked at 39 real studies that reported their sample sizes well. After the correction for the winner's curse, 458 of 707 places should replicate. 457 did.
#'

#' ## 6. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | a tower of hits | report the credible set, not only the best SNP |
#' | more than one cause is possible | SuSiE or FINEMAP, with LD from the same population |
#' | "the gene next to it" | colocalise with the expression of *all* genes near it |
#' | $\lambda$ above 1 | LD score regression: look at the intercept |
#' | "X causes Y" from SNPs | IVW, Egger and median together; Module 56 for single bad SNPs |
#' | planning a replication | shrink the effect first |
#'

#' ## What to take away
#'
#' 1. A GWAS finds places. The best SNP is often not the cause.
#' 2. Two towers in one place can have two causes.
#' 3. Real weak effects make a slope with the LD score; bias moves the intercept.
#' 4. No estimate from natural experiments is safe in all worlds. Compare several.
#' 5. The effect that made you notice a SNP is usually too large.
#'
#' ## Sources
#'
#' - Benner C, et al. (2016). FINEMAP: efficient variable selection using summary data from genome-wide association studies. *Bioinformatics* 32(10):1493-1501. [doi](https://doi.org/10.1093/bioinformatics/btw018)
#' - Bowden J, Davey Smith G, Burgess S (2015). Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression. *International Journal of Epidemiology* 44(2):512-525. [doi](https://doi.org/10.1093/ije/dyv080)
#' - Bowden J, Davey Smith G, Haycock PC, Burgess S (2016). Consistent estimation in Mendelian randomization with some invalid instruments using a weighted median estimator. *Genetic Epidemiology* 40(4):304-314. [doi](https://doi.org/10.1002/gepi.21965)
#' - Bulik-Sullivan BK, et al. (2015). LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nature Genetics* 47(3):291-295. [doi](https://doi.org/10.1038/ng.3211)
#' - Claussnitzer M, et al. (2015). FTO obesity variant circuitry and adipocyte browning in humans. *New England Journal of Medicine* 373(10):895-907. [doi](https://doi.org/10.1056/NEJMoa1502214)
#' - Giambartolomei C, et al. (2014). Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. *PLoS Genetics* 10(5):e1004383. [doi](https://doi.org/10.1371/journal.pgen.1004383)
#' - Maller JB, et al. (2012). Bayesian refinement of association signals for 14 loci in 3 common diseases. *Nature Genetics* 44(12):1294-1301. [doi](https://doi.org/10.1038/ng.2435)
#' - Palmer C, Pe'er I (2017). Statistical correction of the Winner's Curse explains replication variability in quantitative trait genome-wide association studies. *PLoS Genetics* 13(7):e1006916. [doi](https://doi.org/10.1371/journal.pgen.1006916)
#' - Schaid DJ, Chen W, Larson NB (2018). From genome-wide associations to candidate causal variants by statistical fine-mapping. *Nature Reviews Genetics* 19(8):491-504. [doi](https://doi.org/10.1038/s41576-018-0016-z)
#' - Smemo S, et al. (2014). Obesity-associated variants within FTO form long-range functional connections with IRX3. *Nature* 507(7492):371-375. [doi](https://doi.org/10.1038/nature13138)
#' - Wakefield J (2009). Bayes factors for genome-wide association studies: comparison with P-values. *Genetic Epidemiology* 33(1):79-86. [doi](https://doi.org/10.1002/gepi.20359)
#' - Wallace C (2021). A more accurate method for colocalisation analysis allowing for multiple causal variants. *PLoS Genetics* 17(9):e1009440. [doi](https://doi.org/10.1371/journal.pgen.1009440)
#' - Wang G, Sarkar A, Carbonetto P, Stephens M (2020). A simple new approach to variable selection in regression, with application to genetic fine mapping. *Journal of the Royal Statistical Society B* 82(5):1273-1300. [doi](https://doi.org/10.1111/rssb.12388)
#' - Zhong H, Prentice RL (2008). Bias-reduced estimators and confidence intervals for odds ratios in genome-wide association studies. *Biostatistics* 9(4):621-634. [doi](https://doi.org/10.1093/biostatistics/kxn001)
#'
#' **Next:** [Module 56 Instruments, mediation and heritability](56_instruments_mediation_heritability.nb.html).
#'
