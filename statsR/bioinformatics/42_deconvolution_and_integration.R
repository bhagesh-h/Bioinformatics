#' ---
#' title: "Applied 42 - Mixtures, batches and zeros"
#' output: html_notebook
#' ---
#'

#' # Applied 42: Mixtures, batches and zeros
#'
#' **Curriculum link:** Topic 42, equations (42.1)-(42.6)
#' ([Topic 42](../../../docs/topics/topic-42-deconvolution-integration-and-zero-inflation.md))
#' **Core modules used:** 11 (similar predictors), 13 (count models), 19 (batches), 21 (single cells), 26 (shares).
#'
#' **Reading order:** step 66 of 72, about 75 minutes.
#' **Next:** [Applied 43 Statistical genetics](43_advanced_statistical_genetics.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 27 a spot was a mixture of cells. In Module 19 we removed batches. In Module 13 we met counts with many zeros. In this module these three come back together, because every larger single-cell project meets them:
#'
#' 1. Which cells are in my tissue sample? (**[deconvolution](../../../docs/terms/deconvolution.md)**)
#' 2. Can I put cells from two labs on one map? (**integration**)
#' 3. Most of my numbers are zero. Is something missing? (**zeros**)
#'
#' There are many programs for this. A comparison for the second question alone tested 68 combinations of methods (Luecken et al. 2022). Each program gives an answer, mostly without a warning. So for each we ask: when is the answer wrong, and how would we notice?
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | mixture by [least squares](../../../docs/terms/least-squares.md), eqs. (42.1)-(42.2) | a simple update rule |
#' | three ways to get wrong mixtures | similar types, log values, a missing type |
#' | [mutual nearest neighbours](../../../docs/terms/batch-integration.md), eq. (42.3) | distances between two batches |
#' | two scores for a map | mixing and biology |
#' | are there too many zeros? eqs. (42.4)-(42.5) | compare with the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) |
#' | "talking" cells, eq. (42.6) | shuffling labels |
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

course$setup("42_deconvolution_and_integration")
set.seed(42)

#' ## 1. Which cells are in the sample?
#'
#' A blood sample contains T cells, NK cells, B cells and monocytes. We measured the RNA of all of them together. From single-cell data we know the typical profile of each type. Then (eq. (42.1)):
#'
#' $$y = S w + \varepsilon, \qquad w_k \ge 0, \quad \sum_k w_k = 1$$
#'
#' where $y$ is the expression of all genes in the sample, $S$ is the table of profiles (genes x cell types), $w_k$ is the part of cell type $k$, and $\varepsilon$ is noise. We look for the $w$ with the smallest squared error (eq. (42.2)).
#'
#' This is a regression (Module 11), but with two rules: no negative parts, and they add up to 1.
#'

#+ four_cell_types
types <- c("T cells", "NK cells", "B cells", "monocytes")
genes <- 200
profile <- exp(stats::rnorm(genes, 2, 1) + matrix(stats::rnorm(4 * genes, 0, 0.4), genes))
for (k in c(1, 3, 4)) {                                                                  # 40 marker genes for each type
  rows <- 1:40 + c(0, NA, 40, 80)[k]
  profile[rows, k] <- 15 * profile[rows, k]
}
profile[, 2] <- profile[, 1] * exp(stats::rnorm(genes, 0, 0.25))                         # NK cells are similar to T cells

# Parts of each cell type (samples x types) by least squares, never negative, scaled to a sum of 1.
unmix <- function(y, profile, rounds = 3000) {
  w <- matrix(mean(y) / mean(profile) / ncol(profile), nrow(y), ncol(profile))
  needed <- y %*% profile
  square <- crossprod(profile)
  for (round in seq_len(rounds)) w <- w * needed / (w %*% square)                        # grows if more is needed, shrinks if less
  w / rowSums(w)
}

draws <- matrix(stats::rgamma(4 * 60, c(3, 2, 2, 3)), 4)                                 # a Dirichlet draw is a scaled gamma draw
truth <- t(draws) / colSums(draws)
tissue <- truth %*% t(profile) * exp(matrix(stats::rnorm(60 * genes, 0, 0.15), 60))
estimate <- unmix(tissue, profile)

course$show_plot("four_cell_types", function() {
  graphics::par(mfrow = c(1, 4))
  for (k in 1:4) {
    graphics::plot(truth[, k], estimate[, k], pch = 19, col = plots$PALETTE[[c("blue", "orange", "green", "red")[k]]], xlim = c(0, 0.8), ylim = c(0, 0.8), xlab = "true part", ylab = "estimated part", main = sprintf("%s: average error %.3f", types[k], mean(abs(truth[, k] - estimate[, k]))))
    graphics::abline(0, 1, lty = 2)
  }
}, width = 14, height = 4)

#' **What you see.** B cells and monocytes are close to the line. T and NK cells scatter much more.
#'
#' **Why.** Their profiles are similar. A bit more T and a bit less NK gives nearly the same $y$. It is the problem of similar predictors from Module 11. Special methods such as MuSiC (Wang et al. 2019) give more weight to genes that behave the same in all people, and do better with related cell types.
#'

#' ### Example 1: A mixture by hand
#'
#' **Goal.** Three genes have the profiles $(10, 0, 5)$ in cell type A and $(0, 10, 5)$ in type B. The sample shows $(3, 7, 5)$. What is the mixture?
#'

#+ example_1
print(round(unmix(matrix(c(3, 7, 5), 1), cbind(c(10, 0, 5), c(0, 10, 5))), 2))

#' **What you see.** 30% A and 70% B.
#'
#' **Why.** Gene 1 comes only from A, so $10w = 3$. Gene 2 comes only from B. Gene 3 is the same in both and tells us nothing. Good marker genes are high in one type and low in the others.
#'
#' Now we make two common mistakes on purpose: we use log values, or we forget a cell type. We also try one honest solution: report T and NK cells as one group.
#'

#+ three_attempts
join <- function(w) cbind(w[, 1] + w[, 2], w[, -(1:2)])                                  # T and NK cells as one group
without_b <- function(w) w[, c(1, 2, 4)] / rowSums(w[, c(1, 2, 4)])

attempts <- list("all correct" = list(w = estimate, true = truth),
                 "log values" = list(w = unmix(log1p(tissue), log1p(profile)), true = truth),
                 "B cells missing in the profiles" = list(w = unmix(tissue, profile[, c(1, 2, 4)]), true = without_b(truth)))
average_error <- function(w, true) mean(abs(w - true))
print(round(t(sapply(attempts, function(a) c("T and NK separate" = average_error(a$w, a$true), "T and NK joined" = average_error(join(a$w), join(a$true))))), 3))

course$show_plot("three_attempts", function() {
  graphics::par(mfrow = c(1, 3))
  for (name in names(attempts)) {
    a <- attempts[[name]]
    last <- ncol(a$w)
    graphics::plot(a$true[, last], a$w[, last], pch = 19, col = plots$PALETTE[["red"]], xlim = c(0, 1), ylim = c(0, 1), xlab = "true part of monocytes", ylab = "estimated part of monocytes", main = name)
    graphics::abline(0, 1, lty = 2)
  }
}, width = 13, height = 4.4)

#' **What you see.** Look at the right column first. With everything correct the error is small. With log values it is two to three times as large: in the figure, small parts come out too big and large parts too small. Without B cells it is larger too.
#'
#' The left column hides this. There the confusion of T and NK cells is the main error, and the log values even look a bit better. One average number can hide a mistake, so look at each cell type.
#'
#' **Why.** Parts add up in counts, not in logs: the log of a sum is not the sum of the logs. And if a type is missing in the profiles, its RNA must be explained by the others, so their parts are wrong, even relative to each other. In a large comparison, Avila Cobos et al. (2020) found the same: use the linear scale, and a missing cell type makes the results much worse, with every method.
#'
#' Reporting T and NK cells together is honest and far more exact: the errors of the two cancel.
#'
#' One more rule: the parts are shares (Module 26). If one goes up, another *must* go down.
#'

#' ## 2. One map for two batches
#'
#' Two labs measured the same kind of tissue. All cells of lab 2 are shifted (Module 19). We want one map. A simple idea is to move the average of lab 2 onto the average of lab 1. But lab 2 has no cells of type C, so the averages differ for a good reason.
#'
#' **Mutual nearest neighbours** (Haghverdi et al. 2018) are smarter. Take a pair of cells, one from each lab. If each is among the nearest neighbours of the other, they are probably the same kind of cell. The difference between the two shows the shift (eq. (42.3)):
#'
#' $$\delta_i = \frac{1}{|\mathcal{M}_i|}\sum_{j \in \mathcal{M}_i}(x_j - x_i)$$
#'
#' where $x_i$ is a cell of lab 2, $\mathcal{M}_i$ are its mutual neighbours in lab 1, and $\delta_i$ is the correction. It is then smoothed over nearby cells.
#'

#+ two_labs
centre <- rbind(c(0, 0), c(4, 0), c(1.5, 2.4))

# Cells of the types A, B, C in two dimensions; `activated` moves type B, as a real biological change.
lab <- function(counts, shift = c(0, 0), activated = 0) {
  kind <- rep(1:3, counts)
  cells <- centre[kind, ] + matrix(stats::rnorm(2 * length(kind), 0, 0.45), ncol = 2)
  cells[, 2] <- cells[, 2] + ifelse(kind == 2, activated, 0)
  list(cells = sweep(cells, 2, shift, "+"), kind = kind)
}

distances <- function(a, b) sqrt(outer(a[, 1], b[, 1], "-")^2 + outer(a[, 2], b[, 2], "-")^2)

# Moves the cells `new` towards `old` (eq. (42.3)), smoothed over nearby cells, in 10 small rounds.
mutual_neighbours <- function(new, old, k = 20) {
  for (round in 1:10) {
    d <- distances(new, old)
    close_new <- d <= apply(d, 1, function(row) sort(row)[k])                            # old cells near each new cell
    close_old <- t(t(d) <= apply(d, 2, function(column) sort(column)[k]))                # new cells near each old cell
    pairs <- which(close_new & close_old, arr.ind = TRUE)
    weight <- exp(-distances(new, new[pairs[, 1], ])^2 / 2)
    new <- new + weight %*% (old[pairs[, 2], ] - new[pairs[, 1], ]) / rowSums(weight)
  }
  new
}

# Mixing: part of lab 1 among the k nearest cells of each new cell. Biology: do the k nearest cells of lab 1 have the same type?
two_scores <- function(new, new_kind, old, old_kind, k = 20) {
  near <- t(apply(distances(new, rbind(old, new)), 1, order))[, 2:(k + 1)]               # the first one is the cell itself
  near_old <- t(apply(distances(new, old), 1, order))[, 1:k]
  c(mixing = mean(near <= nrow(old)), biology = mean(old_kind[near_old] == rep(new_kind, k)))
}

first <- lab(c(150, 150, 300))
second <- lab(c(240, 60, 0), shift = c(1.2, -1.4))
versions <- list("no correction" = second$cells, "same average" = sweep(second$cells, 2, colMeans(second$cells) - colMeans(first$cells)), "mutual neighbours" = mutual_neighbours(second$cells, first$cells), "the true shift removed" = sweep(second$cells, 2, c(1.2, -1.4)))

course$show_plot("two_labs", function() {
  graphics::par(mfrow = c(1, 4))
  colours <- plots$PALETTE[c("blue", "orange", "green")]
  for (name in names(versions)) {
    graphics::plot(first$cells, pch = 19, cex = 0.6, col = grDevices::adjustcolor(colours[first$kind], 0.35), main = name, xlim = c(-2, 7), ylim = c(-3, 5.5), xlab = "", ylab = "circles: lab 1, triangles: lab 2")
    graphics::points(versions[[name]], pch = 24, cex = 0.7, bg = colours[second$kind], lwd = 0.4)
  }
}, width = 16, height = 4.6)
print(round(t(sapply(versions, two_scores, new_kind = second$kind, old = first$cells, old_kind = first$kind)), 2))

#' **What you see.** Blue is type A, orange B, green C.
#'
#' - **Same average:** the blue cells of lab 2 land between blue and green. Half of their neighbours in lab 1 now have the wrong type. The method "corrected" the missing type C.
#' - **Mutual neighbours:** green cells find no partner, so most blue and orange cells go to the right place. It is not perfect: a trail of blue cells stays between the groups. On a real map such a trail could be taken for cells on their way from A to B (Module 41).
#'
#' The table has **two** scores. *Mixing*: how many of the 20 nearest cells come from lab 1? Compare it with the last row, the best possible value. *Biology*: do the 20 nearest cells of lab 1 have the same type? Always give both. One alone is easy to cheat: if you throw all cells on one point, the labs are perfectly mixed. Luecken et al. (2022) compared 68 combinations of methods with 14 such scores.
#'

#' ### Example 2: When the method removes the discovery
#'
#' **Goal.** Lab 1 measured healthy people, lab 2 patients. In the patients, type B is really activated: these cells move up by 1.2. There is also a batch shift. What is left of the activation after the correction?
#'

#+ example_2
activation_left <- function(activated) {
  first <- lab(c(150, 150, 300))
  second <- lab(c(240, 60, 0), shift = c(1.2, -1.4), activated = activated)
  fixed <- mutual_neighbours(second$cells, first$cells)
  difference <- function(cells) mean(cells[second$kind == 2, 2]) - mean(first$cells[first$kind == 2, 2])
  c(difference(second$cells) + 1.4, difference(fixed))
}

left <- rowMeans(replicate(20, activation_left(1.2)))
cat(sprintf("true activation %.2f, after the correction %.2f\n", left[1], left[2]))

#' **What you see.** The activation is gone.
#'
#' **Why.** The method cannot know which part of the difference is the lab and which part is the disease. If all patients come from lab 2, nobody can (Module 19). Only a design with patients and healthy people in *both* labs helps.
#'
#' Correction can also create errors where there was nothing to correct. Antonsson and Melsted (2025) tested eight methods. Most of them changed the data in measurable ways, MNN among the strongest; only Harmony (Korsunsky et al. 2019) did well in all tests. Tran et al. (2020) also recommend Harmony first. A practical rule: use the corrected values for the map and the clusters. For testing
#' genes, go back to the raw counts and put the batch in the model (Module 21).
#'

#' ## 3. Too many zeros?
#'
#' In single-cell data most counts are 0. For years people said "the zeros are missing values" and added a special part for them, the **[zero-inflated](../../../docs/terms/zero-inflation.md)** model (eq. (42.4)): with probability $\pi$ the count is 0, whatever the gene does.
#'
#' But a small average gives many zeros by itself. The negative binomial (Module 13) predicts (eq. (42.5)):
#'
#' $$\Pr(Y = 0) = \left(\frac{1/\phi}{1/\phi + \mu}\right)^{1/\phi}$$
#'
#' where $\mu$ is the average of the gene and $\phi$ the [dispersion](../../../docs/terms/dispersion.md).
#'

#' ### Example 3: Zeros that nobody lost
#'
#' **Goal.** A gene has on average 0.1 molecules per cell and a dispersion of 0.5. How many cells show a zero?
#'

#+ example_3
mu <- 0.1
phi <- 0.5
cat(sprintf("%.1f%% zeros\n", 100 * (1 / phi / (1 / phi + mu))^(1 / phi)))

#' **What you see.** 90.7% zeros, and nothing is missing.
#'
#' Now 1000 cells and 400 genes. 360 genes are plain negative binomial. 40 genes are used by only one of two cell types, and are off in the other. We compare the zeros that we see with the zeros that the formula predicts.
#'

#+ zeros
cells <- 1000
number <- 400
average <- exp(stats::runif(number, log(0.05), log(15)))
marker <- seq_len(number) > 360
kind <- sample(0:1, cells, replace = TRUE)
mean_count <- outer(rep(1, cells), average) * ifelse(outer(kind == 0, marker, "&"), 0.02, 1)
counts <- matrix(stats::rpois(cells * number, mean_count * stats::rgamma(cells * number, 1 / phi, 1 / phi)), cells)

predicted_zeros <- function(counts, phi) (1 / phi / (1 / phi + colMeans(counts)))^(1 / phi)
seen_zeros <- function(counts) colMeans(counts == 0)

ordinary <- counts[, !marker]
dispersion <- stats::median((apply(ordinary, 2, stats::var) - colMeans(ordinary)) / colMeans(ordinary)^2)      # one value for all genes
tables <- list("all cells together" = counts, "only cell type 2" = counts[kind == 1, ])
course$show_plot("zeros", function() {
  graphics::par(mfrow = c(1, 2))
  line <- exp(seq(log(0.03), log(20), length.out = 100))
  for (title in names(tables)) {
    table <- tables[[title]]
    graphics::plot(colMeans(table), seen_zeros(table), log = "x", pch = 19, cex = ifelse(marker, 0.8, 0.5), col = plots$PALETTE[ifelse(marker, "red", "grey")], ylim = c(0, 1), main = title, xlab = "average count of the gene", ylab = "part of zeros")
    graphics::lines(line, (1 / dispersion / (1 / dispersion + line))^(1 / dispersion), lwd = 2)
    graphics::lines(line, exp(-line), lwd = 2, lty = 2, col = plots$PALETTE[["blue"]])
  }
  graphics::legend("bottomleft", bty = "n", pch = c(19, 19, NA, NA), lty = c(NA, NA, 1, 2), col = c(plots$PALETTE[c("grey", "red")], "black", plots$PALETTE[["blue"]]), legend = c("ordinary genes", "genes of cell type 2", "negative binomial", "Poisson"))
}, width = 12, height = 4.6)
extra <- sapply(tables, function(table) mean((seen_zeros(table) - predicted_zeros(table, dispersion))[marker]))
cat(sprintf("zeros in total: %.0f%%; extra zeros of the marker genes: %.2f in all cells, %.2f within cell type 2\n", 100 * mean(counts == 0), extra[1], extra[2]))

#' **What you see.** The ordinary genes follow the black line: many zeros, all as predicted. On the left the red genes have more zeros than predicted. They look "zero-inflated". On the right, inside one cell type, the extra zeros are gone. They were biology: half of the cells do not use these genes.
#'
#' So look for cell types before you blame the machine. Sarkar and Stephens (2021) advise to start with a [Poisson](../../../docs/terms/poisson-distribution.md) model for the measurement, because it is simple and fits the data in general, and call words like "dropout" confusing. Jiang et al. (2022) discuss where real and technical zeros come from. Methods that read each molecule several times and do not count molecules (no [UMI](../../../docs/terms/umi.md)) can behave differently, so do this check with your own data.
#'
#' **Do not fill the zeros without need.** Some programs replace a zero by the average of similar cells. We do this with 100 genes that have nothing to do with each other.
#'

#+ fill
# Each cell becomes the average of its k nearest cells.
fill <- function(counts, k = 20) {
  logs <- log1p(counts)
  near <- apply(as.matrix(stats::dist(logs)), 1, order)[1:k, ]
  t(apply(near, 2, function(cells) colMeans(logs[cells, ])))
}

independent <- matrix(stats::rpois(40000, stats::rgamma(40000, 2, 2)), 400)
strong <- function(table) {
  r <- stats::cor(table)
  100 * mean(abs(r[upper.tri(r)]) > 0.2)
}
cat(sprintf("pairs of genes with |r| > 0.2: before %.1f%%, after filling %.1f%%\n", strong(log1p(independent)), strong(fill(independent))))

#' **What you see.** Before, no pair of genes looks connected. After, about 7% of the pairs do, and all of them are false.
#'
#' **Why.** Neighbours share their neighbours. So the filled values of similar cells are nearly copies of each other, and copies are not new data.
#'
#' Hou et al. (2020) tested 18 such methods. Most came closer to bulk data, but most did not improve the later steps, such as clusters and trajectories. They advise caution.
#'

#' ## 4. Do two cell types talk to each other?
#'
#' Cell type $a$ makes a signal (the **ligand** $L$), cell type $b$ has the antenna (the **receptor** $R$). Many programs give such a pair a score (eq. (42.6)):
#'
#' $$C = \bar x_L^{(a)} \cdot \bar x_R^{(b)}$$
#'
#' where $\bar x_L^{(a)}$ is the average of the ligand in type $a$ and $\bar x_R^{(b)}$ the average of the receptor in type $b$. Is the score high? Compared with what? CellPhoneDB (Efremova et al. 2020) shuffles the labels of the cells.
#'

#+ talking_cells
kind <- sample(0:2, 600, replace = TRUE)
pairs <- list("a special pair" = list(ligand = stats::rpois(600, ifelse(kind == 0, 5, 1)), receptor = stats::rpois(600, ifelse(kind == 1, 5, 1))),
              "two genes that are high everywhere" = list(ligand = stats::rpois(600, 6), receptor = stats::rpois(600, 6)))
score <- function(pair, kind) mean(pair$ligand[kind == 0]) * mean(pair$receptor[kind == 1])
results <- lapply(pairs, function(pair) list(real = score(pair, kind), chance = replicate(999, score(pair, sample(kind)))))

course$show_plot("talking_cells", function() {
  graphics::par(mfrow = c(1, 2))
  for (title in names(results)) {
    result <- results[[title]]
    graphics::hist(result$chance, 30, col = plots$PALETTE[["grey"]], border = "white", main = title, xlab = "score", ylab = "shuffles", xlim = range(result$chance, result$real))
    graphics::abline(v = result$real, lwd = 2.5, col = plots$PALETTE[["red"]])
  }
  graphics::legend("topright", bty = "n", lwd = c(8, 2.5), col = plots$PALETTE[c("grey", "red")], legend = c("shuffled labels", "real labels"))
}, width = 11, height = 4)
for (title in names(results)) cat(sprintf("%s: score %.1f, p = %.3f\n", title, results[[title]]$real, (1 + sum(results[[title]]$chance >= results[[title]]$real)) / 1000))

#' **What you see.** The genes on the right have the higher score, but only because they are high everywhere. The shuffling shows that they are nothing special. On the left the score is far outside of the grey values.
#'
#' **What this does not show.** The test says: these two genes belong to these two cell types. It does not say that the cells are close to each other, that the protein is made, or that anything happens. And the 600 cells are not 600 patients (Module 21). Dimitrov et al. (2022) combined 16 lists of pairs with 7 methods: both choices changed the results strongly. Take the output as a list of ideas.
#'

#' ## 5. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | parts of cell types in tissue | linear scale, profiles from the same tissue, all types included; join types that look alike |
#' | cells from several labs | correct for the map; report mixing *and* biology |
#' | the batch is the same as the disease | no method helps; change the design |
#' | testing genes after integration | raw counts, batch in the model |
#' | many zeros | compare with the negative binomial, inside each cell type |
#' | filling zeros | avoid before testing or networks |
#' | ligand-receptor scores | shuffle labels; then check places (Module 27) and do an experiment |
#'

#' ## What to take away
#'
#' 1. Deconvolution is a regression. Similar types cannot be separated well.
#' 2. A missing cell type or log values make it wrong, without any warning.
#' 3. A correction can remove the biology together with the batch.
#' 4. Many zeros are normal for small averages.
#' 5. A score needs a comparison: high compared with what?
#'
#' ## Sources
#'
#' - Antonsson SE, Melsted P (2025). Batch correction methods used in single-cell RNA sequencing analyses are often poorly calibrated. *Genome Research* 35(8):1832-1841. [doi](https://doi.org/10.1101/gr.279886.124)
#' - Avila Cobos F, et al. (2020). Benchmarking of cell type deconvolution pipelines for transcriptomics data. *Nature Communications* 11:5650. [doi](https://doi.org/10.1038/s41467-020-19015-1)
#' - Dimitrov D, et al. (2022). Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. *Nature Communications* 13:3224. [doi](https://doi.org/10.1038/s41467-022-30755-0)
#' - Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R (2020). CellPhoneDB: inferring cell-cell communication from combined expression of multi-subunit ligand-receptor complexes. *Nature Protocols* 15(4):1484-1506. [doi](https://doi.org/10.1038/s41596-020-0292-x)
#' - Haghverdi L, Lun ATL, Morgan MD, Marioni JC (2018). Batch effects in single-cell RNA-sequencing data are corrected by matching mutual nearest neighbors. *Nature Biotechnology* 36(5):421-427. [doi](https://doi.org/10.1038/nbt.4091)
#' - Hou W, Ji Z, Ji H, Hicks SC (2020). A systematic evaluation of single-cell RNA-sequencing imputation methods. *Genome Biology* 21:218. [doi](https://doi.org/10.1186/s13059-020-02132-x)
#' - Jiang R, Sun T, Song D, Li JJ (2022). Statistics or biology: the zero-inflation controversy about scRNA-seq data. *Genome Biology* 23:31. [doi](https://doi.org/10.1186/s13059-022-02601-5)
#' - Korsunsky I, et al. (2019). Fast, sensitive and accurate integration of single-cell data with Harmony. *Nature Methods* 16(12):1289-1296. [doi](https://doi.org/10.1038/s41592-019-0619-0)
#' - Luecken MD, et al. (2022). Benchmarking atlas-level data integration in single-cell genomics. *Nature Methods* 19(1):41-50. [doi](https://doi.org/10.1038/s41592-021-01336-8)
#' - Sarkar A, Stephens M (2021). Separating measurement and expression models clarifies confusion in single-cell RNA sequencing analysis. *Nature Genetics* 53(6):770-777. [doi](https://doi.org/10.1038/s41588-021-00873-4)
#' - Tran HTN, et al. (2020). A benchmark of batch-effect correction methods for single-cell RNA sequencing data. *Genome Biology* 21:12. [doi](https://doi.org/10.1186/s13059-019-1850-9)
#' - Wang X, Park J, Susztak K, Zhang NR, Li M (2019). Bulk tissue cell type deconvolution with multi-subject single-cell expression reference. *Nature Communications* 10:380. [doi](https://doi.org/10.1038/s41467-018-08023-x)
#'
#' **Next:** [Applied 43 Statistical genetics](43_advanced_statistical_genetics.nb.html).
#'
