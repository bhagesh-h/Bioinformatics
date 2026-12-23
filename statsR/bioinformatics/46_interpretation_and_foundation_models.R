#' ---
#' title: "Applied 46 - What does the model use?"
#' output: html_notebook
#' ---
#'

#' # Applied 46: What does the model use?
#'
#' **Curriculum link:** Topic 46, equations (46.1)-(46.3)
#' ([Topic 46](../../../docs/topics/topic-46-model-interpretation-and-pretrained-models.md))
#' **Core modules used:** 11 (similar predictors), 19 (batches), 31 (prediction), 52 (trees).
#'
#' **Reading order:** step 71 of 72, about 75 minutes.
#' **Next:** [Case study C5 Real data, real problems](../case_studies/C5_messy_real_data.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 31 asked: how well does a model predict new patients? Now the model predicts well, and the next question comes at once: *what does it use?*
#'
#' **A real case.** Zech et al. (2018) trained a network to find pneumonia in 158,000 X-ray pictures from three hospitals. In pictures from the hospitals of the training it worked very well. In a new hospital it was clearly worse. The network could tell from the picture, almost without an error, which *hospital* it came from. In one hospital 34% of the patients had pneumonia, in another 1%. So the name of the hospital alone was already a good "diagnosis".
#'
#' This is the main idea of this module: **an explanation tells us about the model, not about biology.**
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | importance by shuffling, eq. (46.1) | a function that takes any model |
#' | twins share the importance | shuffling two columns together |
#' | old data make useless genes look important | training data and test data |
#' | Shapley values, eqs. (46.2)-(46.3) | going through all subsets |
#' | a model that recognises the hospital | testing in a new hospital |
#' | large pretrained models | simple baselines |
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
prediction <- course$library("prediction")

course$setup("46_interpretation_and_foundation_models")
set.seed(46)
noise <- function(rows, columns) matrix(stats::rnorm(rows * columns), rows)

#' ## 1. Shuffle one gene
#'
#' How important is a gene for a model? Take the test data. Shuffle this one gene between the patients, so that its values are real but belong to the wrong people. If the predictions get much worse, the model needed the gene. This is **[permutation](../../../docs/terms/permutation-test.md) importance** (eq. (46.1)):
#'
#' $$\text{PI}_j = \text{error after shuffling gene } j \;-\; \text{error before}$$
#'
#' It works for every model, because we only need its predictions. We predict a drug response from five genes. The true cause is the activity of a pathway, which we do not see. Genes 1 and 2 are **twins**: both follow this pathway. Genes 3 and 4 have an effect of their own, and gene 5 has none.
#'

#+ twins
patients <- function(n) {
  pathway <- stats::rnorm(n)
  genes <- noise(n, 5)
  genes[, 1:2] <- pathway + 0.3 * genes[, 1:2]                                           # the twins
  list(X = genes, y = 2 * pathway + genes[, 3] + 0.5 * genes[, 4] + stats::rnorm(n))
}

# Returns a function that predicts.
linear_model <- function(X, y) {
  b <- stats::lm.fit(cbind(1, X), y)$coefficients
  function(new) as.vector(cbind(1, new) %*% b)
}
squared_error <- function(y, predicted) mean((y - predicted)^2)

# Error after shuffling the columns (together) minus error before.
importance <- function(model, X, y, columns, error = squared_error, repeats = 20) {
  after <- replicate(repeats, {
    shuffled <- X
    shuffled[, columns] <- X[sample(nrow(X)), columns]
    error(y, model(shuffled))
  })
  mean(after) - error(y, model(X))
}

old <- patients(500)
new <- patients(500)
one_twin <- c(1, 3, 4, 5)
small <- linear_model(old$X[, one_twin], old$y)
full <- linear_model(old$X, old$y)
left <- sapply(1:4, function(k) importance(small, new$X[, one_twin], new$y, k))
right <- c(sapply(1:5, function(k) importance(full, new$X, new$y, k)), importance(full, new$X, new$y, 1:2))

course$show_plot("twins", function() {
  graphics::par(mfrow = c(1, 2))
  top <- c(0, 1.05 * max(left, right))
  graphics::barplot(left, names.arg = paste("gene", one_twin), border = NA, col = plots$PALETTE[c("orange", "blue", "blue", "blue")], ylim = top, ylab = "importance", main = "model without gene 2")
  graphics::barplot(right, names.arg = c(paste("gene", 1:5), "1 and 2"), border = NA, col = plots$PALETTE[c("orange", "orange", "blue", "blue", "blue", "orange")], ylim = top, main = "model with both twins")
}, width = 13, height = 4.2)
cat(sprintf("error of the model without gene 2: %.2f, with both twins: %.2f\n", squared_error(new$y, small(new$X[, one_twin])), squared_error(new$y, full(new$X))))

#' **What you see.** On the left, gene 1 is by far the most important. On the right the model is a little better, but gene 1 has lost most of its importance. It shares the work with its twin. If one is shuffled, the other still knows the pathway. Only when we shuffle both *together* do we see how important the pathway is.
#'
#' So "gene 1 is not important" can mean "gene 1 has a twin". Look at groups of similar genes, not at single genes.
#'
#' There is a second problem. Shuffling makes patients who cannot exist: gene 1 high and its twin low. The model never saw such a patient, and its answer there says little. Strobl et al. (2008) found that this can also make groups of similar genes look *too* important in [random forests](../../../docs/terms/random-forest.md), and proposed to shuffle only among similar patients.
#'
#' ### Example 1: Importance by hand
#'
#' **Goal.** The error is 1.0. After shuffling a gene it is 1.1, 1.3 and 1.2 in three tries. How important is the gene?
#'

#+ example_1
cat(sprintf("%.1f\n", mean(c(1.1, 1.3, 1.2)) - 1.0))

#' **What you see.** 0.2, in the unit of the error. So always say which error and which data you used.
#'
#' ### "The most important gene was ..."
#'
#' Which of the twins wins? We repeat the study 500 times with 100 patients.
#'

#+ winners
winners <- replicate(500, {
  a <- patients(100)
  b <- patients(100)
  model <- linear_model(a$X, a$y)
  which.max(sapply(1:5, function(g) importance(model, b$X, b$y, g, repeats = 5)))
})
cat(paste(sprintf("gene %d: %.0f%%", 1:5, 100 * tabulate(winners, 5) / 500), collapse = ", "), "\n")

#' **What you see.** Gene 1 wins in about 40% of the studies, gene 2 in about 40%, and gene 3 in the rest. One team publishes gene 1, another team gene 2, and each cannot confirm the result of the other. Nobody made a mistake. So report how often a gene is on top if you repeat the analysis with new samples of the patients (the [bootstrap](../../../docs/terms/bootstrap.md)).
#'

#' ## 2. Use new data for the importance
#'
#' 60 genes, 100 patients, and only genes 1 to 3 have an effect. We compute the importance twice: with the patients of the training, and with new ones.
#'

#+ old_and_new_patients
many_genes <- function(n, genes = 60) {
  X <- noise(n, genes)
  list(X = X, y = rowSums(X[, 1:3]) + stats::rnorm(n))
}

train <- many_genes(100)
model <- linear_model(train$X, train$y)
data <- list("patients of the training" = train, "new patients" = many_genes(1000))
values <- sapply(data, function(d) sapply(1:60, function(g) importance(model, d$X, d$y, g)))
course$show_plot("old_and_new_patients", function() {
  graphics::par(mfrow = c(1, 2))
  for (name in colnames(values)) graphics::barplot(values[, name], border = NA, col = plots$PALETTE[ifelse(1:60 <= 3, "blue", "grey")], ylim = range(0, values), xlab = "gene", ylab = "importance", main = name)
}, width = 13, height = 4.2)
for (name in colnames(values)) cat(sprintf("%s: average importance of the 57 useless genes %.3f, positive for %.0f%% of them\n", name, mean(values[4:60, name]), 100 * mean(values[4:60, name] > 0)))

#' **What you see.** With the patients of the training, nearly all useless genes seem to help a little. With new patients their importance is about 0, sometimes a bit above, sometimes a bit below.
#'
#' **Why.** The model learned the noise of its own patients (Module 31). There the useless genes really help, but only there. Even with new data some gene will be on top by chance. Altmann et al. (2010) give a test: shuffle the *outcome*, train again, and look how large the importance gets when there is nothing to find.
#'

#' ## 3. Why did *this* patient get this prediction?
#'
#' Importance is about all patients. A doctor asks about one. The **Shapley value** comes from game theory: some players win a prize together, how do we share it in a fair way? Here the players are the genes, and the prize is the difference between the prediction for this patient and the average prediction.
#'
#' We reveal the genes one after the other and note how much the prediction changes. The change depends on the order, so we average over all orders (eq. (46.2)):
#'
#' $$\phi_j = \sum_{S \subseteq F \setminus \{j\}} \frac{|S|!\,(|F|-|S|-1)!}{|F|!}\,\big[v(S \cup \{j\}) - v(S)\big]$$
#'
#' where $F$ is the set of all genes, $S$ a group of genes without gene $j$, and $v(S)$ the average prediction if we know only the genes in $S$. The fraction is the part of all orders in which exactly $S$ comes before $j$. The values add up to the prediction (eq. (46.3)):
#'
#' $$\hat f(x) = \phi_0 + \sum_j \phi_j$$
#'
#' where $\phi_0$ is the average prediction.
#'

#+ one_patient
# Shapley value of each gene for one patient; `others` fill in the genes that we do not know.
shapley <- function(model, patient, others) {
  size <- length(patient)
  v <- function(known) {
    filled <- others
    for (g in known) filled[, g] <- patient[g]
    mean(model(filled))
  }
  values <- numeric(size)
  for (j in seq_len(size)) {
    rest <- setdiff(seq_len(size), j)
    for (count in 0:(size - 1)) {
      groups <- if (count == 0) list(integer(0)) else utils::combn(rest, count, simplify = FALSE)
      share <- factorial(count) * factorial(size - count - 1) / factorial(size)
      for (group in groups) values[j] <- values[j] + share * (v(c(group, j)) - v(group))
    }
  }
  list(start = v(integer(0)), values = values)
}

with_teamwork <- function(X) X[, 1] + X[, 2] + 2 * X[, 1] * X[, 3]                       # genes 1 and 3 work together, gene 4 is not used

others <- noise(2000, 4)
patient <- c(1.5, -0.5, 1.0, 2.0)
result <- shapley(with_teamwork, patient, others)
edges <- result$start + c(0, cumsum(result$values))

course$show_plot("one_patient", function() {
  graphics::par(mar = c(4, 8, 1, 1))
  graphics::plot(NULL, xlim = range(edges), ylim = c(0.5, 4.5), yaxt = "n", xlab = "prediction", ylab = "")
  graphics::rect(edges[1:4], 4:1 - 0.4, edges[2:5], 4:1 + 0.4, border = NA, col = plots$PALETTE[ifelse(result$values >= 0, "blue", "red")])
  graphics::axis(2, 4:1, sprintf("gene %d = %.1f", 1:4, patient), las = 1)
  graphics::abline(v = c(result$start, edges[5]), lty = c(3, 1), lwd = 2)
  graphics::legend(0.1, 2.4, bty = "n", lty = c(3, 1), lwd = 2, legend = c("average prediction", "prediction for this patient"))
}, width = 9, height = 3.6)
cat(sprintf("average %.2f + values %s = %.2f; prediction %.2f\n", result$start, paste(sprintf("%.2f", result$values), collapse = " "), edges[5], with_teamwork(matrix(patient, 1))))

#' **What you see.** Start at the average, add the four bars, and you arrive at the prediction. Genes 1 and 3 share the part that they make together. Gene 4 has a high value, but the model does not use it, so it gets (nearly) nothing. Gene 2 pulls the prediction down.
#'
#' With many genes there are too many orders. Lundberg et al. (2020) found a fast exact way for models made of trees. The weak points stay the same: the method also fills in values that may not fit together, and twins share the credit.
#'
#' ### Example 2: Shapley values without a computer
#'
#' **Goal.** A model says: risk = 3 x gene A + 2 x gene B. On average both genes are 1. A patient has A = 2 and B = 1. What are the Shapley values?
#'

#+ example_2
cat(sprintf("average %d, gene A %d, gene B %d, prediction %d\n", 3 * 1 + 2 * 1, 3 * (2 - 1), 2 * (1 - 1), 3 * 2 + 2 * 1))

#' **What you see.** Gene A gives +3 and gene B 0, together 5 + 3 = 8. In a model without teamwork the value is the slope times the distance from the average. Gene B matters in the model, but not for *this* patient, who is average.
#'

#' ## 4. The model that recognises the hospital
#'
#' Now we copy the X-ray case with genes. In hospital A 35% of the patients are ill, in hospital B 5%. Genes 1 to 3 have a real but weak link to the disease. Gene 10 has nothing to do with it, but it is higher in hospital A, because the samples are stored in another way.
#'

#+ the_hospital
hospital <- function(n, ill, storage) {
  y <- stats::rbinom(n, 1, ill)
  X <- noise(n, 10)
  X[, 1:3] <- X[, 1:3] + 0.4 * y
  X[, 10] <- X[, 10] + storage
  list(X = X, y = y)
}
two_hospitals <- function(n) {
  a <- hospital(n, 0.35, 2.5)
  b <- hospital(n, 0.05, 0)
  list(X = rbind(a$X, b$X), y = c(a$y, b$y), where = rep(c("A", "B"), each = n))
}

train <- two_hospitals(1000)
b <- stats::glm.fit(cbind(1, train$X), train$y, family = stats::binomial())$coefficients
risk <- function(X) as.vector(stats::plogis(cbind(1, X) %*% b))
log_loss <- function(y, p) -mean(y * log(p) + (1 - y) * log(1 - p))

new <- two_hospitals(2000)
in_a <- new$where == "A"
other <- hospital(4000, 0.2, 1.25)                                                       # a third hospital with its own storage
values <- sapply(1:10, function(g) importance(risk, new$X, new$y, g, log_loss))
tests <- c("new patients from A and B" = prediction$auc(risk(new$X), new$y), "only the name of the hospital" = prediction$auc(as.numeric(in_a), new$y),
           "only patients from A" = prediction$auc(risk(new$X[in_a, ]), new$y[in_a]), "a new hospital C" = prediction$auc(risk(other$X), other$y))
course$show_plot("the_hospital", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::barplot(values, names.arg = 1:10, border = NA, col = plots$PALETTE[c(rep("blue", 3), rep("grey", 6), "red")], xlab = "gene", ylab = "importance", main = "gene 10 (red) only knows the hospital")
  graphics::par(mar = c(4, 14, 3, 1))
  graphics::barplot(rev(tests), horiz = TRUE, las = 1, border = NA, col = plots$PALETTE[c("blue", "blue", "red", "orange")], xlim = c(0.4, 1), xpd = FALSE, xlab = "AUC (0.5 = guessing)")
  graphics::abline(v = 0.5, lty = 2)
}, width = 14, height = 4.2)
print(as.matrix(round(tests, 2)))

#' **What you see.** Gene 10 is the most important gene, although it has nothing to do with the disease. The [AUC](../../../docs/terms/auc.md) of about 0.77 looks good, but the name of the hospital alone gives almost as much (about 0.74). If we look only at patients from hospital A, or at a new hospital, the AUC falls to about 0.65. This is what the real genes 1 to 3 can do.
#'
#' In the X-ray study it was the same: to sort the pictures by hospital alone gave an AUC of 0.86. The importance did its job here. It showed what the model uses. But a reader without this suspicion would publish gene 10 as a "biomarker". Three checks help:
#'
#' 1. Can the model, or the top gene, predict the hospital, the batch or the day? Then stop.
#' 2. Compute the AUC *inside* each hospital.
#' 3. Test in a hospital that was not in the training.
#'
#' If a decision is important, a simple model that everybody can read is often the better choice. Rudin (2019) argues that explaining a black box afterwards is not enough there.
#'

#' ## 5. Large pretrained models
#'
#' Some models are trained on millions of cells before you use them. scGPT, for example, learned from more than 33 million cells (Cui et al. 2024). They are called **foundation models**. The questions stay the same as for any model, and two become more important.
#'
#' **Question 1: is it better than something simple?** Imagine a model that predicts the expression of 2000 genes after a gene was switched off. Its predictions agree with the measurement at $r = 0.97$. Impressive? We compare it with a "model" that says: *nothing changes*.
#'

#+ baseline
genes <- 2000
before <- stats::rnorm(genes, 3, 1.5)
change <- ifelse(stats::runif(genes) < 0.1, stats::rnorm(genes), 0)                      # one gene in ten reacts
after <- before + change + stats::rnorm(genes, 0, 0.1)
predictions <- list("nothing changes" = before + stats::rnorm(genes, 0, 0.1),
                    "a poor model" = before + stats::rnorm(genes, 0, 0.3),
                    "a good model" = before + 0.8 * change + stats::rnorm(genes, 0, 0.1))
print(round(t(sapply(predictions, function(p) c("r of the expression" = stats::cor(p, after), "r of the change" = stats::cor(p - before, after - before)))), 2))

#' **What you see.** "Nothing changes" also reaches 0.97 to 0.98. A high gene stays a high gene, whatever we do, so every prediction agrees with the measurement. A model that is worse than "nothing changes" still gets 0.95. Only the second column asks the right question: does the model know what *changes*?
#'
#' This is not only theory. Ahlmann-Eltze et al. (2025) tested five foundation models and two other deep models on exactly this task. None was better than very simple baselines. Kedzierska et al. (2025) used scGPT and Geneformer without any further training, and in some cases simpler methods were better. Wu et al. (2025) compared six such models on many tasks: they are useful in many places, no one is best everywhere, and simple models often fit a single data set better.
#'
#' **Question 2: has the model seen the test before?** If your "new" cells were already in the millions of training cells, the test is not a test. Kapoor and Narayanan (2023) found such leaks in 17 fields of science.
#'
#' ### Example 3: A leak by hand
#'
#' **Goal.** A model cannot tell two cell types apart; it guesses. But 40% of the test cells were in its training, and it remembers them. Which accuracy do we measure?
#'

#+ example_3
cat(sprintf("%.0f%%\n", 100 * (0.4 * 1 + 0.6 * 0.5)))

#' **What you see.** 70%, for a model that knows nothing about new cells.
#'

#' ## 6. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | "which genes does the model use?" | permutation importance on new patients |
#' | genes that go up and down together | shuffle them as one group |
#' | "why this patient?" | Shapley values, with the average as the start |
#' | a list of top genes for a paper | repeat with new samples of the patients, and report how often each gene is on top |
#' | a surprising top gene | check batch, hospital, day, sex and age first |
#' | a pretrained model | compare with "nothing changes", an average, and a [linear model](../../../docs/terms/linear-regression.md); look for your test data in its training data |
#' | "so this gene causes the disease" | no. Do an experiment, or go to Module 32 |
#'

#' ## What to take away
#'
#' 1. An explanation is about the model. The model can be wrong or can cheat.
#' 2. Twins share the credit, so an important gene can look unimportant.
#' 3. Compute the importance with patients that the model has not seen.
#' 4. Test in a new hospital before you believe the top gene.
#' 5. A large model must beat a simple one, on data that it has never seen.
#'
#' ## Sources
#'
#' - Ahlmann-Eltze C, Huber W, Anders S (2025). Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nature Methods* 22(8):1657-1661. [doi](https://doi.org/10.1038/s41592-025-02772-6)
#' - Altmann A, Tolosi L, Sander O, Lengauer T (2010). Permutation importance: a corrected feature importance measure. *Bioinformatics* 26(10):1340-1347. [doi](https://doi.org/10.1093/bioinformatics/btq134)
#' - Cui H, et al. (2024). scGPT: toward building a foundation model for single-cell multi-omics using generative AI. *Nature Methods* 21(8):1470-1480. [doi](https://doi.org/10.1038/s41592-024-02201-0)
#' - Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
#' - Kedzierska KZ, Crawford L, Amini AP, Lu AX (2025). Zero-shot evaluation reveals limitations of single-cell foundation models. *Genome Biology* 26:101. [doi](https://doi.org/10.1186/s13059-025-03574-x)
#' - Lundberg SM, et al. (2020). From local explanations to global understanding with explainable AI for trees. *Nature Machine Intelligence* 2(1):56-67. [doi](https://doi.org/10.1038/s42256-019-0138-9)
#' - Rudin C (2019). Stop explaining black box machine learning models for high stakes decisions and use interpretable models instead. *Nature Machine Intelligence* 1(5):206-215. [doi](https://doi.org/10.1038/s42256-019-0048-x)
#' - Strobl C, Boulesteix AL, Kneib T, Augustin T, Zeileis A (2008). Conditional variable importance for random forests. *BMC Bioinformatics* 9:307. [doi](https://doi.org/10.1186/1471-2105-9-307)
#' - Wu J, et al. (2025). Biology-driven insights into the power of single-cell foundation models. *Genome Biology* 26:334. [doi](https://doi.org/10.1186/s13059-025-03781-6)
#' - Zech JR, et al. (2018). Variable generalization performance of a deep learning model to detect pneumonia in chest radiographs: a cross-sectional study. *PLoS Medicine* 15(11):e1002683. [doi](https://doi.org/10.1371/journal.pmed.1002683)
#'
#' **Next:** [Case study C5 Real data, real problems](../case_studies/C5_messy_real_data.nb.html).
#'
