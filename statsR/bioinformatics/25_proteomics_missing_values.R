#' ---
#' title: "Applied 25 - Proteomics: from peptides to proteins, with gaps"
#' output: html_notebook
#' ---
#'

#' # Applied 25: Proteomics: from peptides to proteins, with gaps
#'
#' **Curriculum link:** Topic 25, equations (25.1)-(25.4)
#' ([Topic 25](../../../docs/topics/topic-25-proteomics-and-metabolomics.md))
#' **Core modules used:** 02 (log scale), 15 (missing values), 19 ([batch effects](../../../docs/terms/batch-effect.md)), 33 (shrinking [variances](../../../docs/terms/variance.md)).
#'
#' **Reading order:** step 59 of 74, about 75 minutes.
#' **Next:** [Applied 26 Microbiome](26_microbiome_compositional.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In RNA-seq (Module 20) each gene has a count in each sample, and a zero is a real answer. In Module 15 we met values that are missing *because* they are low. In proteomics this happens in every experiment.
#'
#' A mass spectrometer does not see proteins. The proteins are cut into pieces, the **peptides**, and the instrument measures how strong the signal of each peptide is. So there are three steps before any test: make the samples comparable, go from peptides to proteins, and decide what to do with the gaps. The last
#' step can create results from nothing.
#'
#' Our example is a TMT experiment. In TMT, samples get chemical labels and are measured together in one run, a **plex**. We have 3 plexes with 6 samples each: 3 controls and 3 treated.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | log intensities and their gaps, eq. (25.1) | arrays with NA |
#' | median [normalisation](../../../docs/terms/normalisation.md), eq. (25.2) | `median` with `na.rm` |
#' | from peptides to proteins, eq. (25.3) | median polish |
#' | a test with the plex in the design, eq. (25.4) | [least squares](../../../docs/terms/least-squares.md) per protein |
#' | what filling gaps does to the results | repeated simulation |
#' | using "below the limit" without inventing a number, eq. (15.8) | `estimation$censored_normal` |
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
estimation <- course$library("estimation")

course$setup("25_proteomics_missing_values")
set.seed(25)

#' ## 1. The data
#'
#' We simulate 400 proteins with 4 peptides each, in 18 samples. The first 40 proteins change 2-fold. On the log scale (eq. (25.1), $y = \log_2(\text{intensity})$), a value is a sum of these parts:
#'
#' - the amount of the protein, and its change after treatment
#' - the peptide: some pieces fly much better than others, so their signal is 10 or 100 times stronger
#' - the plex, and the amount of material that was loaded for this sample
#' - the time: the instrument gets weaker from sample to sample
#' - noise
#'
#' Two things make gaps. Weak signals are often not seen. And 5% of all values are lost by chance.
#'

#+ gaps
proteins <- 400
samples <- 18
plex <- rep(1:3, each = 6)
treated <- rep(0:1, 9)
changed <- 1:proteins <= 40
change <- ifelse(changed, sample(c(-1, 1), proteins, replace = TRUE), 0)                # log2 fold change

loading <- stats::rnorm(samples, 0, 0.2) - 0.08 * (0:17)                                # amount of material, and an instrument that gets weaker
protein_level <- stats::rnorm(proteins, 22, 2) + matrix(stats::rnorm(proteins * 3, 0, 0.3), proteins)[, plex] + outer(change, treated)
flies <- matrix(stats::rnorm(proteins * 4, 0, 1.5), proteins)                           # the level of each peptide
truth <- array(NA_real_, c(proteins, 4, samples))                                       # proteins x peptides x samples
for (j in 1:samples) truth[, , j] <- protein_level[, j] + flies + loading[j] + stats::rnorm(proteins * 4, 0, 0.25)
not_seen <- stats::runif(length(truth)) < stats::plogis((19.5 - truth) / 0.5)           # weak signals
lost <- stats::runif(length(truth)) < 0.05                                              # bad luck
peptides <- truth
peptides[not_seen | lost] <- NA
cat(sprintf("%.0f%% of the values are missing\n", 100 * mean(is.na(peptides))))

course$show_plot("gaps", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(apply(truth, 1:2, mean), apply(is.na(peptides), 1:2, mean), pch = 19, cex = 0.4, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.5), xlab = "true mean log2 intensity of a peptide", ylab = "share of missing values")
  breaks <- seq(floor(min(truth)), ceiling(max(truth)), length.out = 70)
  graphics::hist(truth, breaks, col = plots$PALETTE[["light"]], border = NA, xlab = "log2 intensity", ylab = "peptide values", main = "")
  graphics::hist(peptides[!is.na(peptides)], breaks, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.7), border = NA, add = TRUE)
  graphics::legend("topright", bty = "n", fill = plots$PALETTE[c("light", "blue")], border = NA, legend = c("all values", "values we see"))
}, width = 13, height = 4.2)

#' **What you see.** Left: weak peptides are missing almost always, strong ones only by bad luck. Right: the values that we do not see are the low ones.
#'
#' So "missing" has two meanings here (Module 15): *too weak*, which is information, and *bad luck*, which is not. With real data you cannot draw the grey values. But you can plot the share of gaps against the mean of the values you see, and you will find the same falling line.
#'

#' ## 2. Make the samples comparable
#'
#' More material in one tube gives stronger signals for all proteins. If most proteins do not change, then all samples should have the same median. So we shift each sample (eq. (25.2)):
#'
#' $$y^*_{gj} = y_{gj} - m_j + \operatorname{median}(m_1, \dots, m_n), \qquad m_j = \operatorname{median}_g(y_{gj})$$
#'
#' where $y_{gj}$ is the log intensity of peptide $g$ in sample $j$, and $m_j$ is the median of sample $j$.
#'

#' ### Example 1: Three medians
#'
#' **Goal.** Three samples have the medians 22.0, 22.6 and 21.7. How much is each one shifted?
#'

#+ example_1
medians <- c(22.0, 22.6, 21.7)
print(round(stats::median(medians) - medians, 1))

#+ normalisation
sample_median <- apply(peptides, 3, stats::median, na.rm = TRUE)
normalised <- sweep(peptides, 3, sample_median - stats::median(sample_median))

course$show_plot("normalisation", function() {
  after <- apply(normalised, 3, stats::median, na.rm = TRUE)
  graphics::matplot(1:samples, cbind(sample_median, after), type = "b", pch = 19, lty = 1, col = plots$PALETTE[c("red", "blue")], xlab = "sample, in the order of measurement", ylab = "median log2 intensity")
  graphics::legend("bottomleft", bty = "n", pch = 19, lty = 1, col = plots$PALETTE[c("red", "blue")], legend = c("before", "after"))
}, width = 8, height = 4)

#' **What you see.** The shifts of the example are 0, $-0.6$ and $+0.3$. In our data the medians go up and down and fall with time. After the shift they are equal.
#'
#' Vaelikangas et al. (2018) compared popular methods on data with known answers. A method called Vsn reduced the variation between repeated measurements most, and it did well in the tests too. In metabolomics each substance can drift in its own way. There, a mixed reference sample is measured again and again, and a
#' curve through these measurements corrects each substance (Dunn et al. 2011).
#'

#' ## 3. From peptides to proteins
#'
#' A protein has several peptides. The easy way is to add up their intensities. This goes wrong when a strong peptide is missing in some samples.
#'

#' ### Example 2: One gap in a strong peptide
#'
#' **Goal.** A protein does not change at all. Peptide 1 has the intensity 1,000 and peptide 2 has 100, in both samples. But in sample B, peptide 1 was not seen. Compare the sum with a comparison peptide by peptide.
#'

#+ example_2
a <- c(1000, 100)
b <- c(NA, 100)
cat(sprintf("sums: %.0f and %.0f, log2 change %.1f\n", sum(a), sum(b, na.rm = TRUE), log2(sum(b, na.rm = TRUE) / sum(a))))
cat(sprintf("peptide 2 alone: log2 change %.1f\n", log2(b[2] / a[2])))

#' **What you see.** The sum says that the protein went down 11-fold. Peptide 2 says that nothing happened.
#'
#' **Why.** Peptides are only comparable with themselves. So we use a model in which each peptide has its own level (eq. (25.3)):
#'
#' $$y_{pj} = \mu + \text{peptide}_p + \text{sample}_j + \varepsilon_{pj}$$
#'
#' The protein value in sample $j$ is $\mu + \text{sample}_j$. **Median polish** fits this model without being fooled by single wild values: subtract the median of each row, then the median of each column, and repeat.
#'

#+ peptides_to_proteins
median_polish <- function(table, steps = 10) {
  rest <- table
  row <- numeric(nrow(table))
  column <- numeric(ncol(table))
  for (i in seq_len(steps)) {
    step <- apply(rest, 1, stats::median, na.rm = TRUE)                                  # a row or column with only gaps stays a gap
    rest <- rest - step
    row <- row + step
    step <- apply(rest, 2, stats::median, na.rm = TRUE)
    rest <- sweep(rest, 2, step)
    column <- column + step
  }
  stats::median(row, na.rm = TRUE) + column                                              # one value per sample
}

polished <- t(sapply(1:proteins, function(i) median_polish(normalised[i, , ])))
summed <- apply(2^normalised, c(1, 3), function(v) if (all(is.na(v))) NA else log2(sum(v, na.rm = TRUE)))
mean_change <- function(values) rowMeans(values[, treated == 1], na.rm = TRUE) - rowMeans(values[, treated == 0], na.rm = TRUE)

estimates <- list("median polish" = mean_change(polished), "sum of intensities" = mean_change(summed))
for (name in names(estimates)) cat(sprintf("%s: typical error %.2f\n", name, mean(abs(estimates[[name]] - change), na.rm = TRUE)))
course$show_plot("peptides_to_proteins", function() {
  graphics::par(mfrow = c(1, 2))
  for (name in names(estimates)) {
    graphics::plot(change + stats::runif(proteins, -0.12, 0.12), estimates[[name]], pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]], ylim = range(unlist(estimates), na.rm = TRUE), xlab = "true log2 change", ylab = "estimated log2 change", main = name)
    graphics::abline(0, 1, lty = 2)
  }
}, width = 12, height = 4.2)

#' **What you see.** With median polish the points lie closer to the line. The sums have more wild values.
#'
#' Sticker et al. (2020) compared ways to do this step on data with known changes. They discuss why simple summaries fail, and propose a robust regression with one level per peptide, the same idea as here.
#'

#' ## 4. The test, with the plex in the design
#'
#' Now each protein has one value per sample, with some gaps. The model (eq. (25.4)):
#'
#' $$y_{gj} = \beta_{0g} + \beta_{1g}\,\text{treated}_j + \gamma_{g,\text{plex}(j)} + \varepsilon_{gj}$$
#'
#' $\beta_{1g}$ is the change of protein $g$, and $\gamma$ the shift of each plex. The variances are [shrunk](../../../docs/terms/shrinkage-and-empirical-bayes.md) as in Modules 22 and 33. Each protein uses the values that it has. We leave out proteins with fewer than two values in one of the groups.
#'
#' One experiment says little about a method. So we simulate 20 experiments, now directly with protein values: the same two kinds of gaps, with 10% bad luck, and larger shifts between the plexes.
#'

#+ plex_design
with_plex <- cbind(1, treated, plex == 2, plex == 3)

adjusted_p <- function(values, design = with_plex) {
  fits <- t(apply(values, 1, function(y) {                                               # change, variance, degrees of freedom, (X'X)^-1 of the change
    seen <- !is.na(y)
    x <- design[seen, , drop = FALSE]
    x <- x[, colSums(abs(x)) > 0, drop = FALSE]                                          # a plex without any value drops out
    if (min(sum(seen & treated == 0), sum(seen & treated == 1)) < 2 || nrow(x) <= ncol(x) || qr(x)$rank < ncol(x)) return(rep(NA_real_, 4))
    inverse <- solve(crossprod(x))
    beta <- inverse %*% crossprod(x, y[seen])
    df <- nrow(x) - ncol(x)
    c(beta[2], sum((y[seen] - x %*% beta)^2) / df, df, inverse[2, 2])
  }))
  df <- fits[, 3]
  shrunken <- (4 * stats::median(fits[, 2], na.rm = TRUE) + df * fits[, 2]) / (4 + df)    # eq. (20.6) with d0 = 4
  stats::p.adjust(2 * stats::pt(-abs(fits[, 1] / sqrt(shrunken * fits[, 4])), df + 4), "BH")
}

one_experiment <- function() {
  values <- stats::rnorm(proteins, 22, 2) + matrix(stats::rnorm(proteins * 3, 0, 0.6), proteins)[, plex] + outer(change, treated) + matrix(stats::rnorm(proteins * samples, 0, 0.25), proteins)
  gap <- stats::runif(length(values)) < stats::plogis((19.5 - values) / 0.5) | stats::runif(length(values)) < 0.10
  values[gap] <- NA
  values
}

judge <- function(p) {
  hits <- !is.na(p) & p < 0.05
  c(changed_proteins_found = sum(hits & changed), false_share_of_the_hits = sum(hits & !changed) / max(1, sum(hits)))
}

experiments <- replicate(20, one_experiment(), simplify = FALSE)
designs <- list("plex in the design" = with_plex, "plex forgotten" = with_plex[, 1:2])
course$show_table(as.data.frame(t(sapply(designs, function(x) rowMeans(sapply(experiments, function(e) judge(adjusted_p(e, x))))))), digits = 2)

#' **What you see.** Without the plex in the model we find fewer proteins, because the shifts between plexes count as noise. Every plex has controls and treated samples, so the comparison inside a plex is clean. This is blocking (Module 38).
#'
#' Huang et al. (2020) built `MSstatsTMT` for this type of experiment, with several plexes and [mixed models](../../../docs/terms/mixed-model.md).
#'

#' ## 5. Filling gaps
#'
#' Many programs want a table without gaps, so people fill them. We compare five ways:
#'
#' - **no filling:** use only the values we have (as above).
#' - **low values:** draw each missing value from a [normal distribution](../../../docs/terms/normal-distribution.md) far below the others: 1.8 [standard deviations](../../../docs/terms/standard-deviation.md) below the mean of the sample, with 0.3 of its standard deviation. These two numbers are the defaults in the program Perseus (Tyanova et al. 2016). This says "missing means weak" for *all* gaps.
#' - **protein mean:** use the mean of the protein over all samples. This says "missing means bad luck" for all gaps.
#' - **mixed:** low values if the protein is missing mostly in one group, else the protein mean.
#' - **group mean:** like mixed, but with the mean of *the same group* instead of all samples.
#'
#' The idea of the mixed ways comes from Lazar et al. (2016): the best method depends on *why* the values are missing.
#'

#+ filling
fill <- function(values, how) {
  gap <- is.na(values)
  centre <- colMeans(values, na.rm = TRUE)
  spread <- apply(values, 2, stats::sd, na.rm = TRUE)
  low <- matrix(stats::rnorm(length(values), rep(centre - 1.8 * spread, each = proteins), rep(0.3 * spread, each = proteins)), proteins)
  protein_mean <- matrix(rowMeans(values, na.rm = TRUE), proteins, samples)
  group_mean <- sapply(0:1, function(t) rowMeans(values[, treated == t], na.rm = TRUE))[, treated + 1]
  one_sided <- matrix(abs(rowMeans(gap[, treated == 0]) - rowMeans(gap[, treated == 1])) >= 0.5, proteins, samples)
  replacement <- switch(how, "low values" = low, "protein mean" = protein_mean, "mixed" = ifelse(one_sided, low, protein_mean), "group mean" = ifelse(one_sided, low, group_mean))
  ifelse(gap, replacement, values)
}

ways <- c("no filling", "low values", "protein mean", "mixed", "group mean")
filled <- t(sapply(ways, function(how) rowMeans(sapply(experiments, function(e) judge(adjusted_p(if (how == "no filling") e else fill(e, how)))))))
course$show_table(as.data.frame(filled), digits = 2)

course$show_plot("filling", function() {
  graphics::par(mfrow = c(1, 2), mar = c(4.5, 7, 1, 1))
  colours <- plots$PALETTE[c("red", "blue", "blue", "blue", "blue")]
  graphics::barplot(rev(filled[, 1]), horiz = TRUE, las = 1, border = NA, col = colours, xlab = "changed proteins found (of 40)")
  graphics::barplot(rev(filled[, 2]), horiz = TRUE, las = 1, border = NA, col = colours, xlab = "false share of the hits")
  graphics::abline(v = 0.05, lty = 2)
  graphics::legend("topright", bty = "n", lty = 2, legend = "promised: at most 5%")
}, width = 13, height = 3.8)

#' **What you see.** Without filling we find the most proteins with an honest share of false hits. **Low values** lose about three of four changed proteins, because they put very low numbers into gaps that were only bad luck. **Protein mean** and **mixed** are honest too, but find fewer. The **group mean**
#' finds a few more proteins, and about one in three of its hits is false.
#'
#' **Why is the group mean so bad?** It uses the group label, which is the thing we want to test. Each filled value repeats the mean of its group. So a chance difference between the groups stays, but the scatter around it shrinks. The test sees many tidy values and becomes too sure.
#'
#' This is our own simulation. Published comparisons agree on the wider point. Webb-Robertson et al. (2015) found no method that is best everywhere, and in some cases the best result came without any filling. Hediyeh-zadeh et al. (2023) judge methods also by their variances and their false discoveries, not only by how close the filled values are.
#' O'Brien et al. (2018) warn that filling hides which comparisons are not possible at all.
#'
#' **If you fill, report how many filled values stand behind each result.**
#'

#' ## 6. Use the limit, do not invent a number
#'
#' There is a better way to say "too weak". We do not know the value, but we know that it is below the limit $L$. The [censored](../../../docs/terms/censoring.md) [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) of Module 15 uses exactly this (eq. (15.8)):
#'
#' $$\ell(\mu, \sigma) = \sum_{\text{seen}} \log \frac{1}{\sigma}\,\phi\!\left(\frac{y_i - \mu}{\sigma}\right) + n_{\text{below}} \log \Phi\!\left(\frac{L - \mu}{\sigma}\right)$$
#'
#' where $\phi$ and $\Phi$ are the density and the distribution function of the [standard normal](../../../docs/terms/standard-normal-and-z-score.md), and $n_{\text{below}}$ is the number of values below the limit. We draw 10 values with the true mean 20 and the limit 19.5, and repeat this 300 times.
#'

#+ censored_model
estimates <- matrix(NA_real_, 0, 3, dimnames = list(NULL, c("drop the gaps", "half of the limit", "censored model")))
while (nrow(estimates) < 300) {
  y <- stats::rnorm(10, 20, 1)
  seen <- y >= 19.5
  if (sum(seen) >= 3) {
    half <- ifelse(seen, y, 19.5 - 1)                                                    # one unit is a factor of 2: "half of the limit"
    estimates <- rbind(estimates, c(mean(y[seen]), mean(half), estimation$censored_normal(y, seen, 19.5)$mean))
  }
}
print(round(colMeans(estimates), 2))

course$show_plot("censored_model", function() {
  graphics::par(mar = c(4.5, 9, 1, 1))
  colours <- plots$PALETTE[c("red", "orange", "blue")]
  graphics::plot(estimates, rep(3:1, each = 300) + stats::runif(900, -0.25, 0.25), pch = 19, cex = 0.4, col = grDevices::adjustcolor(rep(colours, each = 300), 0.5), yaxt = "n", ylab = "", xlab = "estimated mean (dashed: truth)")
  graphics::axis(2, at = 3:1, labels = colnames(estimates), las = 1)
  graphics::segments(colMeans(estimates), 3:1 - 0.35, colMeans(estimates), 3:1 + 0.35, lwd = 4)
  graphics::abline(v = 20, lty = 2)
}, width = 8, height = 3.8)

#' **What you see.** Without the gaps the mean is too high, because only strong values are left. Half of the limit comes close here, but only by luck: with another limit or spread the error is different. The censored model needs no such guess, and it is also close to the truth.
#'
#' For whole experiments, Goeminne et al. (2020) combine two questions in one model: was the peptide seen at all, and if yes, how strong was it?
#'

#' ### Example 3: Is there enough evidence?
#'
#' **Goal.** A protein was seen in 3 of 9 controls and in none of 9 treated samples. Your rule, fixed before the analysis: a protein must be seen in at least 70% of the samples of one group. Does it pass?
#'

#+ example_3
best <- max(3 / 9, 0 / 9)
cat(sprintf("best group: %.0f%%, passes: %s\n", 100 * best, best >= 0.7))

#' **What you see.** 33%, so it does not pass.
#'
#' **Why it matters.** With low values filled in, such a protein can become "highly significant" on the basis of three measurements. Fix the rule first, and report how many proteins it removes.
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | raw intensities | log2, then look at medians in the order of measurement |
#' | several peptides per protein | a model with one level per peptide; never a plain sum |
#' | several plexes or runs | both groups in each of them, and the plex in the design |
#' | many gaps | plot gaps against intensity; decide what "missing" means |
#' | gaps by bad luck | test without filling |
#' | gaps because of weak signals | censored model, or a model for "seen or not" |
#' | a program forces you to fill | never use the group label; try two ways and compare the results |
#' | drift over a long run | reference samples again and again |
#' | ready-made programs | MSstats (Choi et al. 2014), MSstatsTMT, MSqRob |
#'

#' ## What to take away
#'
#' 1. The instrument measures peptides. Proteins are an estimate.
#' 2. Missing often means weak, and this is information.
#' 3. Compare peptides only with themselves.
#' 4. Put the plex into the design.
#' 5. Never fill gaps with the mean of the same group.
#' 6. A censored model uses "below the limit" without inventing a number.
#'
#' ## Sources
#'
#' - Choi M, et al. (2014). MSstats: an R package for statistical analysis of quantitative mass spectrometry-based proteomic experiments. *Bioinformatics* 30(17):2524-2526. [doi](https://doi.org/10.1093/bioinformatics/btu305)
#' - Dunn WB, et al. (2011). Procedures for large-scale metabolic profiling of serum and plasma using gas chromatography and liquid chromatography coupled to mass spectrometry. *Nature Protocols* 6(7):1060-1083. [doi](https://doi.org/10.1038/nprot.2011.335)
#' - Goeminne LJE, et al. (2020). MSqRob takes the missing hurdle: uniting intensity- and count-based proteomics. *Analytical Chemistry* 92(9):6278-6287. [doi](https://doi.org/10.1021/acs.analchem.9b04375)
#' - Hediyeh-zadeh S, Webb AI, Davis MJ (2023). MsImpute: estimation of missing peptide intensity data in label-free quantitative mass spectrometry. *Molecular & Cellular Proteomics* 22(8):100558. [doi](https://doi.org/10.1016/j.mcpro.2023.100558)
#' - Huang T, et al. (2020). MSstatsTMT: statistical detection of differentially abundant proteins in experiments with isobaric labeling and multiple mixtures. *Molecular & Cellular Proteomics* 19(10):1706-1723. [doi](https://doi.org/10.1074/mcp.RA120.002105)
#' - Lazar C, et al. (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *Journal of Proteome Research* 15(4):1116-1125. [doi](https://doi.org/10.1021/acs.jproteome.5b00981)
#' - O'Brien JJ, et al. (2018). The effects of nonignorable missing data on label-free mass spectrometry proteomics experiments. *Annals of Applied Statistics* 12(4):2075-2095. [doi](https://doi.org/10.1214/18-AOAS1144)
#' - Sticker A, Goeminne L, Martens L, Clement L (2020). Robust summarization and inference in proteome-wide label-free quantification. *Molecular & Cellular Proteomics* 19(7):1209-1219. [doi](https://doi.org/10.1074/mcp.RA119.001624)
#' - Tyanova S, et al. (2016). The Perseus computational platform for comprehensive analysis of (prote)omics data. *Nature Methods* 13(9):731-740. [doi](https://doi.org/10.1038/nmeth.3901)
#' - Vaelikangas T, Suomi T, Elo LL (2018). A systematic evaluation of normalization methods in quantitative label-free proteomics. *Briefings in Bioinformatics* 19(1):1-11. [doi](https://doi.org/10.1093/bib/bbw095)
#' - Webb-Robertson BJM, et al. (2015). Review, evaluation, and discussion of the challenges of missing value imputation for mass spectrometry-based label-free global proteomics. *Journal of Proteome Research* 14(5):1993-2001. [doi](https://doi.org/10.1021/pr501138h)
#'
#' **Next:** [Applied 26 Microbiome](26_microbiome_compositional.nb.html).
#'
