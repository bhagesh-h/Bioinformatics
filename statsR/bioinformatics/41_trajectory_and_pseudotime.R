#' ---
#' title: "Applied 41 - [Pseudotime](../../../docs/terms/pseudotime.md): putting cells in order"
#' output: html_notebook
#' ---
#'

#' # Applied 41: Pseudotime: putting cells in order
#'
#' **Curriculum link:** Topic 41, equations (41.1)-(41.3)
#' ([Topic 41](../../../docs/topics/topic-41-trajectory-inference-and-pseudotime.md))
#' **Core modules used:** 11 (curves), 13 (counts), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 18 (double dipping), 21 (single cells).
#'
#' **Reading order:** step 67 of 74, about 75 minutes.
#' **Next:** [Applied 42 Deconvolution and integration](42_deconvolution_and_integration.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 21 each cell belonged to a type. But some cells are on the way from one state to another: a stem cell becomes a muscle cell. We cannot film this, because measuring the RNA destroys the cell. We only get a *photo* of many cells, each at another point of the way.
#'
#' Trapnell et al. (2014) had an idea: sort the cells by similarity. If the change is smooth, the sorted cells tell the story. The place in the order is called **pseudotime**. In cells that became muscle they saw genes switch on and off in waves.
#'
#' There is a limit that no method can pass. Weinreb et al. (2018) showed that different processes can give exactly the same photo. So pseudotime is a good idea about the order, not a clock. And one old enemy waits for us again: **double dipping** (Module 18).
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | pseudotime: the nearest point on a curve, eq. (41.1) | PCA and a fitted curve |
#' | which genes change along the way? eq. (41.2) | a [Poisson](../../../docs/terms/poisson-distribution.md) model, a [likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) ratio test |
#' | why these [p-values](../../../docs/terms/p-value.md) are wrong, and how to repair them | splitting the counts |
#' | is there a way at all? | the same method on islands and on noise |
#' | RNA velocity, eq. (41.3) | two simple equations |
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
decompose <- course$library("decompose")

course$setup("41_trajectory_and_pseudotime")
set.seed(41)

#' ## 1. Cells on the way
#'
#' We simulate 600 cells and 200 genes. Each cell has a true time between 0 (start) and 1 (end). Many cells wait in a middle stage: 60% of them are between 0.35 and 0.65. 40 genes change with time: they rise, fall, have a peak or a dip. Most of the change happens around the middle. 160 genes do not change. The counts are Poisson.
#'
#' Then we do what everybody does: divide by the total, take the log, and compute a PCA.
#'

#+ make_cells
cells <- 600
number <- 200

make_cells <- function(changing = 40) {
  time <- ifelse(stats::runif(cells) < 0.6, stats::runif(cells, 0.35, 0.65), stats::runif(cells))
  line <- 1.25 * tanh((time - 0.5) / 0.2)
  hill <- 0.8 * exp(-((time - 0.5) / 0.2)^2)
  shapes <- cbind(line, -line, hill, -hill)
  change <- cbind(shapes[, rep(1:4, length.out = changing)], matrix(0, cells, number - changing))
  log_mean <- sweep(change, 2, stats::rnorm(number, 1, 0.5), "+")
  depth <- exp(stats::rnorm(cells, 0, 0.3))
  list(time = time, counts = matrix(stats::rpois(cells * number, depth * exp(log_mean)), cells))
}

log_values <- function(counts) log1p(1000 * counts / rowSums(counts))
two_components <- function(counts) decompose$pca(log_values(counts), scale = TRUE)$scores[, 1:2]

study <- make_cells()
time <- study$time
counts <- study$counts
place <- two_components(counts)

#' ## 2. Pseudotime: the nearest point on a curve
#'
#' Lay a smooth curve through the cloud of cells. The pseudotime of a cell is the place on the curve that is closest to it (eq. (41.1)):
#'
#' $$t_i = \arg\min_t \lVert z_i - g(t) \rVert^2$$
#'
#' where $z_i$ is the position of cell $i$ in the PCA plot and $g(t)$ is the point of the curve at place $t$. We find the curve step by step: start with the order along PC1, fit a curve, move each cell to its nearest point, and repeat. Slingshot (Street et al. 2018) does this too, with better curves and with branches.
#'

#+ order_of_the_cells
nearest_point <- function(place, curve) {
  apply(outer(place[, 1], curve[, 1], "-")^2 + outer(place[, 2], curve[, 2], "-")^2, 1, which.min)
}
walk <- function(curve) {                                                                # distance walked on the curve, from 0 to 1
  steps <- c(0, cumsum(sqrt(rowSums(diff(curve)^2))))
  steps / steps[length(steps)]
}

# Order of the cells between 0 and 1, and the curve.
pseudotime <- function(place, rounds = 5) {
  t <- rank(place[, 1]) / nrow(place)
  for (round in seq_len(rounds)) {
    grid <- seq(min(t), max(t), length.out = 200)
    curve <- cbind(1, grid, grid^2, grid^3) %*% stats::lm.fit(cbind(1, t, t^2, t^3), place)$coefficients
    t <- walk(curve)[nearest_point(place, curve)]
  }
  list(t = t, curve = curve)
}

fit <- pseudotime(place)
order <- fit$t
if (stats::cor(order, time) < 0) order <- 1 - order                                      # which end is the start? the data do not say
cat(sprintf("rank correlation with the true time: %.2f\n", stats::cor(order, time, method = "spearman")))

shade <- function(t) grDevices::hcl.colors(100, "viridis")[1 + floor(99 * (t - min(t)) / (max(t) - min(t)))]
course$show_plot("order_of_the_cells", function() {
  graphics::par(mfrow = c(1, 3))
  graphics::plot(place, pch = 19, cex = 0.6, col = shade(time), xlab = "PC1", ylab = "PC2", main = "colour: true time (purple is early)")
  graphics::plot(place, pch = 19, cex = 0.6, col = shade(order), xlab = "PC1", ylab = "PC2", main = "colour: pseudotime")
  graphics::lines(fit$curve, lwd = 2.5)
  graphics::plot(time, order, pch = 19, cex = 0.6, col = plots$PALETTE[["blue"]], xlab = "true time", ylab = "pseudotime", ylim = c(0, 1))
  graphics::abline(0, 1, lty = 2)
}, width = 15, height = 4.6)

#' **What you see.** The cells lie on a bent path, and the curve follows it. The order is good. But look at the right plot: the points make an S and do not follow the dashed line. In the middle, pseudotime runs faster than real time; at both ends it is nearly standing still.
#'
#' **Why.** Pseudotime measures how far the *expression* moved, not how many hours went by. Equal steps in pseudotime are not equal times. And we had to say which end is the start. The data do not know it; you need for example a gene that is known to be active early.
#'

#' ### Example 1: Many cells do not mean many hours
#'
#' **Goal.** In a photo, 60% of the cells are in stage B and 40% in stage A. All cells pass A first and then B, and new cells start all the time at the same rate. If the whole way takes 10 days, how long is stage B? And what if half of the cells die at the end of stage A?
#'

#+ example_1
cat(sprintf("nobody dies: stage B takes %.0f days\n", 0.6 * 10))
rate_a <- 1                                                                              # cells entering each stage per day
rate_b <- 0.5
cat(sprintf("half die:    B / A = %.0f, so stage B takes %.1f days\n", (0.6 / rate_b) / (0.4 / rate_a), 10 * 3 / 4))

#' **What you see.** 6 days, or 7.5 days.
#'
#' **Why.** The number of cells in a stage is the number that enter per day times the days they stay. If fewer cells enter B, they must stay longer to make up 60%. The photo is the same in both cases. This is a small version of the limit of Weinreb et al.: without knowing about death and division, the photo does not tell the time.
#'

#' ## 3. Which genes change along the way?
#'
#' For each gene we fit a smooth curve over pseudotime with a Poisson model (eq. (41.2)):
#'
#' $$\log\mathbb{E}[Y_{gi}] = \log s_i + \beta_{g0} + \beta_{g1}t_i + \beta_{g2}t_i^2 + \beta_{g3}t_i^3$$
#'
#' where $Y_{gi}$ is the count of gene $g$ in cell $i$, $s_i$ the [size factor](../../../docs/terms/size-factor.md) of the cell and $t_i$ its pseudotime. If the gene does not change, $\beta_{g1} = \beta_{g2} = \beta_{g3} = 0$. We compare both models with the [likelihood ratio test](../../../docs/terms/wald-and-likelihood-ratio-tests.md) (Module 13): 3 extra numbers, so a $\chi^2$ distribution with 3 [degrees of freedom](../../../docs/terms/degrees-of-freedom.md). The well-known tool tradeSeq (Van den Berge et al. 2020) uses more flexible curves and the [negative binomial](../../../docs/terms/negative-binomial-distribution.md) distribution.
#'

#+ curve_test
# p-value of each gene: does its Poisson mean follow a cubic curve in t? (eq. (41.2))
curve_test <- function(counts, t, steps = 8) {
  size <- rowSums(counts) / mean(rowSums(counts))
  x <- cbind(1, scale(cbind(t, t^2, t^3)))
  rate <- colSums(counts) / sum(size)
  p <- sapply(seq_len(ncol(counts)), function(g) {
    y <- counts[, g]
    beta <- c(log(rate[g]), 0, 0, 0)
    for (step in seq_len(steps)) {                                                       # Newton steps
      mean <- size * exp(drop(x %*% beta))
      beta <- beta + drop(solve(crossprod(x, mean * x) + diag(1e-8, 4), crossprod(x, y - mean)))
    }
    mean <- size * exp(drop(x %*% beta))
    flat <- size * rate[g]
    2 * sum(y * log(mean / flat) - (mean - flat))
  })
  stats::pchisq(p, 3, lower.tail = FALSE)
}

p <- curve_test(counts, order)
cat("p < 0.05:", sum(p[1:40] < 0.05), "of 40 changing genes,", sum(p[41:number] < 0.05), "of 160 steady genes\n")

#' **What you see.** All changing genes are found. But too many steady genes are called as well: we expect 5% of 160, so 8, and we get about twice as many.
#'
#' What went wrong? We can see it best with cells that go nowhere.
#'

#' ## 4. Double dipping, and how to stop it
#'
#' Now *no* gene changes. All 600 cells are the same kind; the differences are only Poisson noise. The method still gives an order. It builds the order from the noise of the genes, and then asks the same genes if they follow the order. Of course they do.
#'
#' We try three repairs:
#'
#' 1. **Split the cells.** Build the curve with half of the cells. Put the other cells on this curve and test only them.
#' 2. **Split the genes.** Build the order with one half, test the other half.
#' 3. **Split the counts** (Neufeld et al. 2023). Each molecule goes at random to table A or table B. For Poisson counts the two tables are independent. Build the order with A, test with B.
#'

#+ double_dipping
four_ways <- function() {
  y <- make_cells(changing = 0)$counts
  same <- curve_test(y, pseudotime(two_components(y))$t)

  logs <- log_values(y)
  first <- 1:(cells / 2)
  old <- scale(logs[first, ])
  new <- scale(logs[-first, ], center = attr(old, "scaled:center"), scale = attr(old, "scaled:scale"))
  loading <- svd(old, nu = 0, nv = 2)$v
  curve <- pseudotime(old %*% loading)$curve
  other_cells <- curve_test(y[-first, ], walk(curve)[nearest_point(new %*% loading, curve)])

  other_genes <- curve_test(y[, 101:200], pseudotime(two_components(y[, 1:100]))$t)

  table_a <- matrix(stats::rbinom(length(y), y, 0.5), cells)
  other_counts <- curve_test(y - table_a, pseudotime(two_components(table_a))$t)
  list("no split" = same, "split the cells" = other_cells, "split the genes" = other_genes, "split the counts" = other_counts)
}

runs <- replicate(10, four_ways(), simplify = FALSE)
pooled <- lapply(stats::setNames(names(runs[[1]]), names(runs[[1]])), function(name) unlist(lapply(runs, `[[`, name)))
share <- sapply(pooled, function(values) mean(values < 0.05))

course$show_plot("double_dipping", function() {
  graphics::par(mfrow = c(1, 4))
  for (k in 1:4) {
    graphics::hist(pooled[[k]], seq(0, 1, 0.05), freq = FALSE, ylim = c(0, 9), col = plots$PALETTE[[c("red", "red", "blue", "blue")[k]]], border = "white", main = sprintf("%s: %.0f%% below 0.05", names(pooled)[k], 100 * share[k]), xlab = "p-value", ylab = "density")
    graphics::abline(h = 1, lty = 2)
  }
}, width = 15, height = 4)
print(round(share, 2))

#' **What you see.** Nothing changes here, so all four pictures should be flat, with 5% below 0.05. Without a split it is nearly 40%. Splitting the cells helps only a little: 15%. Splitting the genes or the counts gives the right 5%.
#'
#' **Why does splitting the cells not help?** Module 31 taught us to use new patients. But here the new cells must also get a pseudotime, and it is computed from their *own* genes. So each cell's noise is again on both sides. Neufeld et al. (2023) point out exactly this. Splitting the counts works for real changes too, and we can test all genes. The price: each table has only half of the counts. And it needs the
#' Poisson assumption; Module 18 has the same idea for clusters.
#'

#' ### Example 2: Splitting a count
#'
#' **Goal.** A gene has a mean of 6 molecules per cell. Split 100,000 counts by coin flips. What are the means of both tables, and their [correlation](../../../docs/terms/correlation.md)?
#'

#+ example_2
whole <- stats::rpois(100000, 6)
part_a <- stats::rbinom(100000, whole, 0.5)
part_b <- whole - part_a
cat(sprintf("means %.2f and %.2f, correlation %.2f\n", mean(part_a), mean(part_b), abs(stats::cor(part_a, part_b))))

#' **What you see.** Both means are 3, and the correlation is 0.
#'
#' **Why.** This is a special property of the Poisson distribution. You might expect a negative correlation, since B gets what A does not get. But cells with a large total give more to both, and for the Poisson the two effects cancel exactly.
#'

#' ## 5. Is there a way at all?
#'
#' The method never says "there is no path here". We give it three clouds: our path, three separate cell types, and pure noise.
#'

#+ three_clouds
noise <- make_cells(changing = 0)$counts
island <- sample(3, cells, replace = TRUE)
own <- matrix(ifelse(stats::runif(3 * number) < 0.3, stats::rnorm(3 * number), 0), 3)
level <- exp(sweep(own, 2, stats::rnorm(number, 1, 0.5), "+"))
islands <- matrix(stats::rpois(cells * number, level[island, ]), cells)

clouds <- list("a path" = counts, "three separate cell types" = islands, "noise" = noise)
course$show_plot("three_clouds", function() {
  graphics::par(mfrow = c(1, 3))
  for (title in names(clouds)) {
    z <- two_components(clouds[[title]])
    fit <- pseudotime(z)
    graphics::plot(z, pch = 19, cex = 0.6, col = shade(fit$t), main = title, xlab = "PC1", ylab = "PC2", xlim = range(z[, 1], fit$curve[, 1]), ylim = range(z[, 2], fit$curve[, 2]))
    graphics::lines(fit$curve, lwd = 2.5)
  }
}, width = 15, height = 4.6)
for (title in names(clouds)) {
  beats <- decompose$parallel_analysis(log_values(clouds[[title]]), n_shuffles = 20)
  cat(sprintf("%s: first component %.1f times as large as in shuffled data\n", title, beats$observed[1] / beats$threshold[1]))
}

#' **What you see.** All three get a curve and a nice colour gradient. Only the first is a path. In the middle the curve jumps over empty space: there are no cells on the way, so nothing shows that one type becomes another. On the right there is no structure at all, and parallel analysis (Module 17) says so: the first component is no larger than in shuffled data.
#'
#' So before you order cells: check that there is structure, that there are cells *between* the groups, and that known early and late genes agree with the order. Saelens et al. (2019) compared 45 methods on 339 datasets. The best choice depended mostly on the size of the data and the shape of the path. If a path branches, tell the method.
#'

#' ## 6. RNA velocity: where is a cell going?
#'
#' New RNA still contains pieces that are cut out later (*unspliced* RNA). La Manno et al. (2018) used this to see the direction. If a gene has much unspliced RNA compared with the finished RNA, it was just switched on. The model (eq. (41.3)):
#'
#' $$\frac{du}{dt} = \alpha - \beta u, \qquad \frac{ds}{dt} = \beta u - \gamma s$$
#'
#' where $u$ and $s$ are the amounts of unspliced and spliced RNA, $\alpha$ is the speed of making RNA, $\beta$ of splicing and $\gamma$ of breaking it down. The **velocity** of the gene is $ds/dt$.
#'

#' ### Example 3: When nothing moves
#'
#' **Goal.** A gene has $\alpha = 2$, $\beta = 1$ and $\gamma = 0.5$. At which $u$ and $s$ does nothing change?
#'

#+ example_3
alpha <- 2
beta <- 1
gamma <- 0.5
cat(sprintf("u = %.0f, s = %.0f, so u / s = %.1f\n", alpha / beta, alpha / gamma, (alpha / beta) / (alpha / gamma)))

#' **What you see.** $u = 2$ and $s = 4$. The ratio 0.5 is $\gamma/\beta$.
#'
#' **Why.** Set both derivatives to zero: $\alpha = \beta u$ and $\beta u = \gamma s$. So cells at rest lie on a line with the slope $\gamma/\beta$. Above the line the gene is going up, below it is going down. The method needs this line. What if two cell types break down the RNA at different speeds?
#'

#+ velocity
hours <- seq(0, 19.99, by = 0.01)
u <- numeric(length(hours))
s <- numeric(length(hours))
for (i in 2:length(hours)) {                                                             # switched on at 0, switched off at 10
  u[i] <- u[i - 1] + 0.01 * ((if (hours[i] < 10) alpha else 0) - beta * u[i - 1])
  s[i] <- s[i - 1] + 0.01 * (beta * u[i - 1] - gamma * s[i - 1])
}
seen <- sample(length(hours), 300)
rest <- sample(1:2, 300, replace = TRUE)                                                 # two cell types at rest
level <- stats::runif(300, 0.5, 2.5)
rest_u <- level / beta
rest_s <- level / c(0.35, 1.2)[rest]
wobble <- function(values) values * exp(stats::rnorm(length(values), 0, 0.06))
slope <- sum(rest_u * rest_s) / sum(rest_s^2)

course$show_plot("velocity", function() {
  graphics::par(mfrow = c(1, 2))
  colours <- plots$PALETTE[c("red", "blue")]
  graphics::plot(wobble(s[seen]), wobble(u[seen]), pch = 19, cex = 0.7, col = colours[ifelse(hours[seen] < 10, 1, 2)], ylim = c(0, 2.9), main = "one gene that is really changing", xlab = "spliced RNA", ylab = "unspliced RNA")
  graphics::abline(0, gamma / beta, lty = 2)
  graphics::legend("topleft", bty = "n", pch = c(19, 19, NA), lty = c(NA, NA, 2), col = c(colours, "black"), legend = c("switched on", "switched off", "nothing changes"))
  colours <- plots$PALETTE[c("orange", "purple")]
  graphics::plot(wobble(rest_s), wobble(rest_u), pch = 19, cex = 0.7, col = colours[rest], ylim = c(0, 3), xlim = c(0, 8), main = "two cell types, nothing is changing", xlab = "spliced RNA", ylab = "unspliced RNA")
  graphics::abline(0, slope, lty = 2)
  graphics::legend("bottomright", bty = "n", pch = c(19, 19, NA), lty = c(NA, NA, 2), col = c(colours, "black"), legend = c("cell type 1, at rest", "cell type 2, at rest", "one line for all cells"))
}, width = 12, height = 4.8)
velocity <- rest_u * beta - slope * rest_s
cat(sprintf("called 'going up': %.0f%% of cell type 2, %.0f%% of cell type 1\n", 100 * mean(velocity[rest == 2] > 0), 100 * mean(velocity[rest == 1] > 0)))

#' **What you see.** Left: the idea works. Cells that switch the gene on are above the line, cells that switch it off are below. Right: nothing changes in any cell. But one line does not fit both cell types. So the method says that every cell of type 2 is going up, and that every cell of type 1 is going down. The arrows look clear and are all wrong.
#'
#' Bergen et al. (2020) made a more flexible model for cells that never reach the rest state, and Bergen et al. (2021) collect cases where velocity fails. Gorin et al. (2022) tested the usual steps and argue for more careful methods. Use the arrows as an idea, and check them with real time points.
#'

#' ## 7. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | "are these cells on a path?" | check for structure (parallel analysis) and for cells between the groups |
#' | the direction of the path | a known early gene, or samples from real time points |
#' | which genes change? | split the counts; never test with the order those genes made |
#' | speed, "takes longer" | not from pseudotime; you need real time |
#' | patients against controls | compare patients, not cells (Module 21) |
#' | velocity arrows | an idea to test, not a result |
#'

#' ## What to take away
#'
#' 1. Pseudotime is an order, not a clock, and the data do not know the start.
#' 2. The method always gives a path, also for islands and noise.
#' 3. Genes that made the order will follow the order. This is double dipping.
#' 4. Splitting cells does not help here. Splitting counts does.
#' 5. RNA velocity needs strong assumptions. If they fail, the arrows look just as nice.
#'
#' ## Sources
#'
#' - Bergen V, Lange M, Peidli S, Wolf FA, Theis FJ (2020). Generalizing RNA velocity to transient cell states through dynamical modeling. *Nature Biotechnology* 38(12):1408-1414. [doi](https://doi.org/10.1038/s41587-020-0591-3)
#' - Bergen V, Soldatov RA, Kharchenko PV, Theis FJ (2021). RNA velocity - current challenges and future perspectives. *Molecular Systems Biology* 17(8):e10282. [doi](https://doi.org/10.15252/msb.202110282)
#' - Gorin G, Fang M, Chari T, Pachter L (2022). RNA velocity unraveled. *PLoS Computational Biology* 18(9):e1010492. [doi](https://doi.org/10.1371/journal.pcbi.1010492)
#' - La Manno G, et al. (2018). RNA velocity of single cells. *Nature* 560(7719):494-498. [doi](https://doi.org/10.1038/s41586-018-0414-6)
#' - Neufeld A, Gao LL, Popp J, Battle A, Witten D (2023). Inference after latent variable estimation for single-cell RNA sequencing data. *Biostatistics* 25(1):270-287. [doi](https://doi.org/10.1093/biostatistics/kxac047)
#' - Saelens W, Cannoodt R, Todorov H, Saeys Y (2019). A comparison of single-cell trajectory inference methods. *Nature Biotechnology* 37(5):547-554. [doi](https://doi.org/10.1038/s41587-019-0071-9)
#' - Street K, et al. (2018). Slingshot: cell lineage and pseudotime inference for single-cell transcriptomics. *BMC Genomics* 19:477. [doi](https://doi.org/10.1186/s12864-018-4772-0)
#' - Trapnell C, et al. (2014). The dynamics and regulators of cell fate decisions are revealed by pseudotemporal ordering of single cells. *Nature Biotechnology* 32(4):381-386. [doi](https://doi.org/10.1038/nbt.2859)
#' - Van den Berge K, et al. (2020). Trajectory-based differential expression analysis for single-cell sequencing data. *Nature Communications* 11:1201. [doi](https://doi.org/10.1038/s41467-020-14766-3)
#' - Weinreb C, Wolock S, Tusi BK, Socolovsky M, Klein AM (2018). Fundamental limits on dynamic inference from single-cell snapshots. *PNAS* 115(10):E2467-E2476. [doi](https://doi.org/10.1073/pnas.1714723115)
#'
#' **Next:** [Applied 42 Deconvolution and integration](42_deconvolution_and_integration.nb.html).
#'
