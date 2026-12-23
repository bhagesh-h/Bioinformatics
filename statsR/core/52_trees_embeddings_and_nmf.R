#' ---
#' title: "Module 52 - Trees, forests, [embeddings](../../../docs/terms/embedding.md) and NMF"
#' output: html_notebook
#' ---
#'

#' # Module 52: Trees, forests, embeddings and NMF
#'
#' **Curriculum link:** Topic 52, equations (52.1)-(52.5)
#' ([Topic 52](../../../docs/topics/topic-52-trees-forests-embeddings-and-nmf.md))
#' **Assumes:** `17`, `18`, `31`.
#' **Reading order:** step 36 of 74, about 75 minutes.
#'
#' **Next:** [Module 32 Causal inference](32_causal_inference.nb.html).
#'
#' ## Where we are
#'
#' Module 31 built prediction models from [penalised regression](../../../docs/terms/lasso-and-ridge-regression.md) and taught
#' the rules for judging them honestly ([cross-validation](../../../docs/terms/cross-validation.md), no [leakage](../../../docs/terms/data-leakage.md)). Two
#' families of tools are used just as often in biology and were missing:
#'
#' - **trees and their ensembles** ([random forests](../../../docs/terms/random-forest.md), gradient boosting), which
#'   find [interactions](../../../docs/terms/interaction.md) and thresholds without being told;
#' - **embeddings** (t-SNE, UMAP), the pictures in every single-cell paper,
#'   and **[non-negative matrix factorisation](../../../docs/terms/non-negative-matrix-factorisation.md)** (NMF), which splits data into
#'   additive parts such as mutational signatures.
#'
#' The same validation rules of Module 31 apply to all of them. The new
#' lesson for embeddings is what *not* to read from the picture.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a decision tree and its split rule (Gini impurity), eq. (52.1) | `rpart::rpart` |
#' | random forests: why averaging trees helps, eq. (52.2) | a forest by hand from [bootstrap](../../../docs/terms/bootstrap.md) trees |
#' | gradient boosting: small trees fitted to [residuals](../../../docs/terms/residual.md), eq. (52.3) | |
#' | t-SNE and UMAP: parameter sensitivity, and what distances mean | `Rtsne::Rtsne`, `uwot::umap` |
#' | NMF by multiplicative updates, eq. (52.4), compared with [PCA](../../../docs/terms/principal-component-analysis.md) | |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library

course$setup("52_trees_embeddings_and_nmf")
set.seed(52)

#' ## 1. A decision tree
#'
#' A tree asks a series of yes/no questions: "is gene A above 0.3? then is
#' gene B below -0.1?", and each final box (a **leaf**) predicts the majority
#' class of the training samples that land in it. At each step it picks the
#' question that makes the two resulting groups as pure as possible, measured
#' by the **Gini impurity** (eq. (52.1)):
#'
#' $$G = 1 - \sum_{c} p_c^2$$
#'
#' where $p_c$ is the share of class $c$ in a group. A pure group has
#' $G = 0$; a 50/50 group of two classes has $G = 0.5$. The best split is the
#' one with the lowest size-weighted impurity of its two halves.
#'
#' Our data: 400 patients, 10 genes, and a disease status that depends on an
#' **interaction**: disease is likely when genes A and B are both high or
#' both low. [Logistic regression](../../../docs/terms/logistic-regression-and-odds-ratio.md) with straight-line terms cannot see this;
#' a tree can.

#+ tree_depth
gini <- function(labels) 1 - sum((table(labels) / length(labels))^2)

n <- 400
X <- matrix(stats::rnorm(n * 10), n, dimnames = list(NULL, paste0("gene_", LETTERS[1:10])))
risk <- stats::plogis(6 * X[, 1] * X[, 2])                 # high when A and B have the same sign
y <- factor(as.integer(stats::runif(n) < risk))
patients <- data.frame(y = y, X)
cat(sprintf("Gini impurity of all patients: %.3f;  of patients with A > 0 and B > 0: %.3f\n",
            gini(y), gini(y[X[, 1] > 0 & X[, 2] > 0])))

fit_tree <- function(data, depth) {
  rpart::rpart(y ~ ., data = data, method = "class",
               control = rpart::rpart.control(maxdepth = depth, cp = 0, minsplit = 2, xval = 0))
}
folds <- split(sample(n), rep(1:5, length.out = n))
depth_table <- do.call(rbind, lapply(c(1, 2, 4, 8, 30), function(depth) {
  cv <- mean(vapply(folds, function(held_out) {
    tree <- fit_tree(patients[-held_out, ], depth)
    mean(stats::predict(tree, patients[held_out, ], type = "class") == y[held_out])
  }, numeric(1)))
  train <- mean(stats::predict(fit_tree(patients, depth), patients, type = "class") == y)
  data.frame(maximum_depth = if (depth == 30) "no limit" else as.character(depth), training_accuracy = train, cv_accuracy = cv)
}))
course$show_table(depth_table, digits = 3)

#' `rpart::rpart(y ~ ., data, method = "class")` grows a classification tree
#' on all other columns; `maxdepth` limits how many questions in a row it may
#' ask, and `cp = 0, minsplit = 2` let it grow as far as that allows (30 is
#' rpart's largest depth, in effect no limit). **What you see.** A group with
#' both genes high is much purer than the whole cohort. A deeper tree fits
#' the training data better and better (an unlimited tree is perfect on it),
#' but its cross-validated accuracy is far lower and gains much less, or even
#' falls: much of what a deep tree learns is noise.
#'
#' ## 2. Random forests: average many different trees
#'
#' A single deep tree is very variable: a slightly different sample gives a
#' different tree. A **random forest** grows many deep trees, each on a
#' bootstrap sample of the patients and allowed to use only a random subset
#' of genes, and averages their votes. Averaging cuts the [variance](../../../docs/terms/variance.md), as long
#' as the trees are not too alike (eq. (52.2)):
#'
#' $$\operatorname{Var}\Big(\frac{1}{B}\sum_{b=1}^{B} T_b\Big) = \rho\,\sigma^2 + \frac{1 - \rho}{B}\,\sigma^2$$
#'
#' where $B$ is the number of trees, $\sigma^2$ the variance of one tree's
#' prediction and $\rho$ the [correlation](../../../docs/terms/correlation.md) between two trees. More trees shrink
#' the second term; the random gene subsets lower $\rho$, which shrinks the
#' first. `rpart` cannot pick genes at random at every split, as a true
#' random forest does, so our hand-built forest gives each tree its own random
#' 5 of the 10 genes (a "random subspace" forest); the idea is the same.

#+ forest
forest_by_hand <- function(train, test, n_trees, n_genes) {
  genes <- setdiff(names(train), "y")
  votes <- numeric(nrow(test))
  importance <- stats::setNames(numeric(length(genes)), genes)
  for (b in seq_len(n_trees)) {
    rows <- sample(nrow(train), replace = TRUE)                     # bootstrap sample
    chosen <- sample(genes, n_genes)                                 # this tree's genes
    tree <- rpart::rpart(y ~ ., data = train[rows, c("y", chosen)], method = "class",
                         control = rpart::rpart.control(cp = 0, minsplit = 2, xval = 0))
    votes <- votes + (stats::predict(tree, test, type = "class") == "1")
    gained <- tree$variable.importance
    importance[names(gained)] <- importance[names(gained)] + gained
  }
  list(share = votes / n_trees, importance = importance / sum(importance))
}

accuracy <- sapply(folds, function(held_out) {
  one_tree <- fit_tree(patients[-held_out, ], 30)
  forest <- forest_by_hand(patients[-held_out, ], patients[held_out, ], 200, 5)
  c(one_deep_tree = mean(stats::predict(one_tree, patients[held_out, ], type = "class") == y[held_out]),
    forest_200_trees = mean((forest$share > 0.5) == (y[held_out] == "1")))
})
course$show_table(data.frame(model = rownames(accuracy), cv_accuracy = rowMeans(accuracy), row.names = NULL), digits = 3)
cat("forest importance of each gene:", round(forest_by_hand(patients, patients[1:2, ], 200, 5)$importance, 3), "\n")

#' `tree$variable.importance` is rpart's measure of how much each gene lowered
#' the impurity in that tree; we add it up over trees. **What you see.** The
#' forest beats the single deep tree on held-out patients. Its importance
#' scores rank genes A and B (the first two) highest, though neither has any
#' effect on its own: the forest found the interaction. Importance scores rank
#' genes by how much they help this model; they do not say why, they can be
#' shared or split between correlated genes (Topic 46), and the usual scores
#' are unreliable when predictors differ in scale or in number of categories
#' (Strobl et al. 2007).

#' ### Example 1: Choosing a split by hand
#'
#' **Goal.** Compare the size-weighted Gini impurity after splitting the 400
#' patients on "gene A > 0" with that after "gene C > 0" (gene C has no
#' effect).

#+ example_1
for (gene in c(1, 3)) {
  left_side <- X[, gene] > 0
  weighted <- mean(left_side) * gini(y[left_side]) + (1 - mean(left_side)) * gini(y[!left_side])
  cat(sprintf("gene %s > 0: weighted impurity %.4f (before the split %.4f)\n", LETTERS[gene], weighted, gini(y)))
}

#' **What you see.** Neither split lowers the impurity much.
#'
#' **Why.** Gene A matters only together with gene B, so one split on A
#' alone barely separates the classes; the tree has to find A and B one after
#' the other. Greedy splitting can miss pure interactions, which is one
#' reason forests (many trees, random gene subsets) do better than one tree.
#'
#' ## 3. Gradient boosting: many small corrections
#'
#' Boosting builds trees one after another. Each new small tree is fitted to
#' what the current model still gets wrong (the residuals), and only a small
#' step of it is added (Friedman 2001; eq. (52.3)):
#'
#' $$F_m(x) = F_{m-1}(x) + \nu\, h_m(x), \qquad h_m \text{ fitted to the residuals } y_i - F_{m-1}(x_i)$$
#'
#' where $F_m$ is the model after $m$ trees, $h_m$ the new tree and $\nu$ the
#' learning rate (a small number such as 0.1). We boost **stumps** (trees
#' with one split) on a regression problem with a curved truth, and watch
#' the error on new data.

#+ fig_boosting
boost_stumps <- function(x_train, y_train, x_test, n_rounds, learning_rate) {
  prediction_train <- rep(mean(y_train), length(y_train))
  prediction_test <- rep(mean(y_train), length(x_test))
  path <- matrix(0, n_rounds, length(x_test))
  for (m in seq_len(n_rounds)) {
    stump <- rpart::rpart(r ~ x, data = data.frame(x = x_train, r = y_train - prediction_train),
                          control = rpart::rpart.control(maxdepth = 1, cp = 0, minsplit = 2, xval = 0))
    prediction_train <- prediction_train + learning_rate * stats::predict(stump, data.frame(x = x_train))
    prediction_test <- prediction_test + learning_rate * stats::predict(stump, data.frame(x = x_test))
    path[m, ] <- prediction_test
  }
  path
}
x_train <- stats::runif(200, 0, 10)
y_train <- sin(x_train) + 0.1 * x_train + stats::rnorm(200, 0, 0.3)
x_test <- seq(0, 10, length.out = 300)
y_test <- sin(x_test) + 0.1 * x_test
path <- boost_stumps(x_train, y_train, x_test, 300, 0.1)
test_error <- rowMeans(sweep(path, 2, y_test)^2)

course$show_plot("boosting", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(x_train, y_train, pch = 19, cex = 0.4, col = plots$PALETTE[["light"]], xlab = "x", ylab = "y",
                 main = "Boosting builds a curve from many small steps")
  colours <- c(plots$PALETTE[["orange"]], plots$PALETTE[["blue"]], plots$PALETTE[["red"]])
  for (k in 1:3) graphics::lines(x_test, path[c(5, 50, 300)[k], ], col = colours[k], lwd = 2)
  graphics::legend("topleft", bty = "n", cex = 0.8, lwd = 2, col = colours, legend = paste(c(5, 50, 300), "stumps"))
  graphics::plot(test_error, type = "l", col = plots$PALETTE[["blue"]], xlab = "number of stumps",
                 ylab = "mean squared error on new x", main = "Error on new data falls, then levels off")
}, width = 11, height = 4)

#' **What you see.** After 5 stumps the fit is a crude staircase; after 50 it
#' follows the curve; after 300 it is close to the truth. Error on new data
#' falls fast, then levels off. With many more rounds, or a large learning
#' rate, boosting starts to fit noise, so the number of rounds is chosen by
#' cross-validation, like the penalty of Module 31.
#'
#' ## 4. t-SNE and UMAP: useful pictures, not maps
#'
#' t-SNE and UMAP place each cell on a 2-D page so that cells that are
#' neighbours in the full data stay neighbours. They are good at showing
#' clusters. They are bad at everything else: the size of a cluster on the
#' page, the gap between clusters, and the axes carry no reliable meaning, and
#' the picture changes with the settings (t-SNE's **perplexity**, UMAP's
#' **number of neighbours**).
#'
#' Test data with known structure, 50 genes: a tight cluster of 300 cells, a
#' loose cluster of 300 cells (four times the spread), and a small cluster
#' of 60 cells placed far away from the other two.

#+ fig_embeddings
centres <- matrix(0, 3, 50)
centres[2, 1:5] <- 6
centres[3, 1:5] <- -30
group <- rep(1:3, c(300, 300, 60))
spread <- c(0.5, 2, 0.5)
cells <- centres[group, ] + matrix(stats::rnorm(660 * 50), 660) * spread[group]
colours <- c(plots$PALETTE[["blue"]], plots$PALETTE[["orange"]], plots$PALETTE[["red"]])

course$show_plot("embeddings", function() {
  graphics::par(mfrow = c(2, 3), mar = c(1, 1, 3, 1), oma = c(0, 0, 2, 0))
  for (perplexity in c(5, 30, 100)) {
    embedding <- Rtsne::Rtsne(cells, perplexity = perplexity, check_duplicates = FALSE)$Y
    graphics::plot(embedding, pch = 19, cex = 0.3, col = colours[group], xaxt = "n", yaxt = "n",
                   xlab = "", ylab = "", main = paste("t-SNE, perplexity", perplexity))
  }
  for (neighbours in c(5, 15, 100)) {
    embedding <- uwot::umap(cells, n_neighbors = neighbours)
    graphics::plot(embedding, pch = 19, cex = 0.3, col = colours[group], xaxt = "n", yaxt = "n",
                   xlab = "", ylab = "", main = paste("UMAP,", neighbours, "neighbours"))
  }
  graphics::mtext("Blue: tight cluster; orange: 4 times the spread; red: small and far away", outer = TRUE)
}, width = 12, height = 7)

#' `Rtsne::Rtsne(cells, perplexity = p)$Y` and
#' `uwot::umap(cells, n_neighbors = k)` return one 2-D point per cell. **What
#' you see.** All six panels separate the three groups, but none shows that
#' orange is four times as spread out as blue: the methods tend to even out
#' cluster sizes. The far-away red cluster does not look far away in
#' proportion. And the pictures change with the setting. Use these plots to
#' look, colour by known labels, and check clusters; measure distances, sizes
#' and differences on the original data (Topic 18). Published work agrees:
#' t-SNE shows local structure well but not the global arrangement (Kobak and
#' Berens 2019), and squeezing hundreds of dimensions into two always distorts
#' distances (Chari and Pachter 2023).
#'
#' ## 5. NMF: splitting data into additive parts
#'
#' Some data are sums of non-negative parts: a tumour's mutation counts are a
#' mix of **mutational signatures** (some linked to age or to known mutagens;
#' Alexandrov et al. 2013), and a bulk sample is a mix of cell types.
#' **Non-negative matrix factorisation** writes a non-negative data matrix as
#' a product of two non-negative matrices,
#' $\mathbf V \approx \mathbf W\mathbf H$: here $\mathbf V$ is samples x
#' mutation types, each row of $\mathbf H$ a signature, and $\mathbf W$ how
#' much of each signature each sample has. Lee and Seung's (1999)
#' **multiplicative updates** keep everything non-negative (eq. (52.4)):
#'
#' $$\mathbf H \leftarrow \mathbf H \odot \frac{\mathbf W^\top\mathbf V}{\mathbf W^\top\mathbf W\mathbf H}, \qquad \mathbf W \leftarrow \mathbf W \odot \frac{\mathbf V\mathbf H^\top}{\mathbf W\mathbf H\mathbf H^\top}$$
#'
#' where $\odot$ and the fraction bar act entry by entry. Each update lowers
#' the squared error $\|\mathbf V - \mathbf W\mathbf H\|^2$ (eq. (52.5)).
#' PCA (Topic 17) also factorises the data, but its components can
#' be negative, so they mix additions and cancellations and rarely look like
#' physical parts.

#+ nmf_function
# Saved in the course library as biostat/decompose.R
# Non-negative matrix factorisation V ~ W H by multiplicative updates (eq. (52.4)).
nmf <- function(V, rank, n_steps = 2000) {
  W <- matrix(stats::runif(nrow(V) * rank, 0.1, 1), nrow(V))
  H <- matrix(stats::runif(rank * ncol(V), 0.1, 1), rank)
  for (step in seq_len(n_steps)) {
    H <- H * (t(W) %*% V) / (t(W) %*% W %*% H + 1e-12)
    W <- W * (V %*% t(H)) / (W %*% H %*% t(H) + 1e-12)
  }
  scale <- rowSums(H)                       # make each signature add up to 1
  list(W = sweep(W, 2, scale, "*"), H = H / scale)
}

#+ fig_nmf
n_types <- 24
true_signatures <- matrix(0, 2, n_types)
true_signatures[1, 1:14] <- prop.table(stats::rgamma(14, 1))   # signature 1: types 1-14
true_signatures[2, 9:24] <- prop.table(stats::rgamma(16, 1))   # signature 2: types 9-24 (they overlap)
exposure <- matrix(stats::rgamma(120, 2, scale = 50), 60)       # 60 tumours
counts <- matrix(stats::rpois(60 * n_types, exposure %*% true_signatures), 60)
factors <- nmf(counts, 2)
H <- factors$H[order(apply(factors$H, 1, which.max)), ]
pca <- prcomp(counts)$rotation[, 1:2]

course$show_plot("nmf", function() {
  graphics::par(mfrow = c(2, 2))
  for (k in 1:2) {
    graphics::barplot(true_signatures[k, ], col = plots$PALETTE[["light"]], border = NA, names.arg = 1:n_types,
                      ylim = range(0, true_signatures, H), main = if (k == 1) "NMF recovers the two signatures" else "",
                      ylab = paste("signature", k))
    graphics::points(seq(0.7, by = 1.2, length.out = n_types), H[k, ], pch = 19, col = plots$PALETTE[["blue"]])
    graphics::barplot(pca[, k], col = plots$PALETTE[["orange"]], border = NA, names.arg = 1:n_types,
                      main = if (k == 1) "PCA components mix signs" else "", ylab = paste0("PC", k, " loading"))
  }
}, width = 12, height = 6)

#' `prop.table(x)` divides by the total, so each signature adds up to 1;
#' `prcomp(counts)$rotation` holds the PCA loadings. **What you see.** The
#' NMF signatures (dots) sit on the true ones (bars): each is a set of
#' non-negative weights over mutation types, readable as a process. The PCA
#' components have positive and negative loadings, contrasting groups of
#' mutation types rather than describing a source. NMF needs the number of
#' parts chosen up front (try several and check stability) and finds the
#' parts only up to their order.
#'
#' ## What to take away
#'
#' 1. A tree splits to lower impurity; deep trees memorise noise, so limit
#'    their depth by cross-validation.
#' 2. Random forests average many decorrelated deep trees; boosting adds many
#'    small trees fitted to residuals. Both need the validation discipline of
#'    Module 31.
#' 3. Importance scores say what helps the model, not why.
#' 4. t-SNE and UMAP show neighbourhoods; cluster sizes, gaps and axes are not
#'    measurements, and the picture depends on the settings.
#' 5. NMF splits non-negative data into additive parts (signatures, cell
#'    types); PCA gives signed [contrasts](../../../docs/terms/contrast.md).
#'
#' ## Sources
#'
#' - Alexandrov LB, et al. (2013). Signatures of mutational processes in human cancer. *Nature* 500:415-421. [doi](https://doi.org/10.1038/nature12477)
#' - Chari T, Pachter L (2023). The specious art of single-cell genomics. *PLoS Computational Biology* 19(8):e1011288. [doi](https://doi.org/10.1371/journal.pcbi.1011288)
#' - Friedman JH (2001). Greedy function approximation: a gradient boosting machine. *Annals of Statistics* 29(5):1189-1232. [doi](https://doi.org/10.1214/aos/1013203451)
#' - Kobak D, Berens P (2019). The art of using t-SNE for single-cell transcriptomics. *Nature Communications* 10:5416. [doi](https://doi.org/10.1038/s41467-019-13056-x)
#' - Lee DD, Seung HS (1999). Learning the parts of objects by non-negative matrix factorization. *Nature* 401:788-791. [doi](https://doi.org/10.1038/44565)
#' - Strobl C, Boulesteix AL, Zeileis A, Hothorn T (2007). Bias in random forest variable importance measures: illustrations, sources and a solution. *BMC Bioinformatics* 8:25. [doi](https://doi.org/10.1186/1471-2105-8-25)
#'
#' **Next:** [Module 32 Causal inference](32_causal_inference.nb.html).
