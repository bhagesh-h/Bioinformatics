#' ---
#' title: "Applied 42 - Deconvolution, [batch integration](../../../glossary.md#batch-integration), and zero-inflation"
#' output: html_notebook
#' ---
#'

#' # Applied 42: Deconvolution, batch integration, and zero-inflation
#'
#' **Curriculum link:** `stats.md` -> Topic 42, equations (42.1)-(42.6)
#' ([Topic 42](../../../stats.md#topic-42-deconvolution-integration-and-zero-inflation))
#' **Core modules used:** 11 (collinearity), 13 (count models), 19 (batch), 26 (compositions)
#'
#' **Next:** [Applied 43 Statistical genetics](43_advanced_statistical_genetics.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | bulk RNA-seq of blood with a single-cell reference; two [scRNA-seq](../../../glossary.md#single-cell-data) batches; [UMI](../../../glossary.md#umi) counts |
#' | **Here** | simulated signatures of 4 immune cell types (two of them similar); a 2-D toy for batch integration; [NB](../../../glossary.md#negative-binomial-distribution) counts with and without extra zeros |
#'
#' **Three claims to test.** Deconvolution recovers cell proportions;
#' integration removes batch without removing biology; single-cell data are
#' "zero-inflated".
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [deconvolution](../../../glossary.md#deconvolution) as constrained [least squares](../../../glossary.md#least-squares), eq. (42.1)-(42.2) | projected gradient onto the simplex |
#' | collinear signatures and unstable estimates | [correlation](../../../glossary.md#correlation) of signatures |
#' | mutual nearest neighbours integration, eq. (42.3) | nearest-neighbour search |
#' | checking [zero-inflation](../../../glossary.md#zero-inflation) against the NB prediction, eq. (42.4)-(42.5) | moment estimates per gene |
#' | ligand-receptor scores with a [permutation](../../../glossary.md#permutation-test) null, eq. (42.6) | shuffling labels |
#'
#' **Where this fits.** Three tools that sit on top of Applied 20-21: splitting
#' bulk samples into cell types, integrating batches (Module 19) and checking
#' whether counts really need zero-inflation (Module 13).
#'
#' ## 0. Setup
#'
#' **What this cell does.** Finds the repository folder, loads the shared
#' helpers in `statsR/course.R` (the colour palette `COL`, the plotting helper
#' `show_plot`, `show_table`, and the fill-in tools `.___`, `exercise` and
#' `check`), creates this module's results folder for saved figures, and fixes
#' the random seed so every number below is reproducible. **Output:** nothing
#' printed.

#+ setup
root <- getwd()
while (!file.exists(file.path(root, "stats.md")) && dirname(root) != root) root <- dirname(root)
source(file.path(root, "statsR", "course.R"), local = TRUE)

course_setup("42_deconvolution_and_integration")
set.seed(42)

#' ## 1. Deconvolution is constrained regression
#'
#' A bulk profile is a weighted sum of cell-type signatures (eq. (42.1)):
#' $y = Sw + \varepsilon$ with $w_k \ge 0$ and $\sum_k w_k = 1$, where $y$ is
#' the bulk expression of $G$ genes, $S$ the $G\times K$ signature matrix (one
#' column per cell type) and $w$ the proportions. Estimate (eq. (42.2)):
#'
#' $$\hat w = \arg\min_{w\ge0,\ \mathbf 1^\top w = 1}\|y - Sw\|_2^2$$
#'
#' We solve it by **projected gradient descent**: step against the gradient
#' $S^\top(Sw - y)$, then project back onto the simplex (non-negative weights
#' summing to 1).
#'
#' **What this cell does.** Builds signatures for T, NK, B cells and monocytes
#' over 200 genes (NK is made similar to T), mixes 40 bulk samples with random
#' proportions plus noise, deconvolves them, and plots estimated against true
#' proportions. **Output:** a figure.

#+ deconv
types <- c("T", "NK", "B", "Mono"); Gs <- 200
base <- rlnorm(Gs, 2, 1)
S <- sapply(1:4, function(k) base * rlnorm(Gs, 0, 0.8))
S[, 2] <- S[, 1] * rlnorm(Gs, 0, 0.25)                                   # NK resembles T
proj_simplex <- function(v) {
  u <- sort(v, decreasing = TRUE); css <- cumsum(u); k <- max(which(u - (css - 1) / seq_along(v) > 0))
  pmax(v - (css[k] - 1) / k, 0)
}
deconvolve <- function(y, S_, iters = 3000) {
  w <- rep(1 / ncol(S_), ncol(S_)); step <- 1 / norm(S_, "2")^2
  for (i in 1:iters) w <- proj_simplex(w - step * drop(crossprod(S_, S_ %*% w - y)))   # (42.2)
  w
}
rdirichlet <- function(n_, a) { x <- matrix(rgamma(n_ * length(a), a), n_, byrow = TRUE); x / rowSums(x) }
W_true <- rdirichlet(40, c(3, 2, 2, 3))
Yb <- W_true %*% t(S) * matrix(rlnorm(40 * Gs, 0, 0.1), 40)               # multiplicative noise
W_hat <- t(apply(Yb, 1, deconvolve, S_ = S))
show_plot("deconvolution", function() {
  cols <- COL[c("blue", "orange", "green", "red")]
  plot(NA, xlim = c(0, 0.8), ylim = c(0, 0.8), xlab = "true proportion", ylab = "estimated (42.2)", main = "Similar signatures (T, NK) are hard to separate")
  for (k in 1:4) points(W_true[, k], W_hat[, k], pch = 19, col = cols[k])
  abline(0, 1, lty = 2)
  legend("topleft", sprintf("%s: r = %.2f", types, sapply(1:4, function(k) cor(W_true[, k], W_hat[, k]))), col = cols, pch = 19, bty = "n", cex = 0.8)
}, width = 5.5, height = 4.4)

#' **What you see.** B cells and monocytes, with distinct signatures, are
#' recovered well. T and NK scatter much more: with nearly collinear columns in
#' $S$, the data cannot tell a little more T from a little more NK, exactly like
#' collinear predictors in Module 11. The estimates are also [compositional](../../../glossary.md#compositional-data): an
#' error in one type forces errors in others because they must sum to 1.
#'
#' **What this cell does.** Quantifies the link: correlation between each pair
#' of signatures, and the estimation error per cell type. **Output:** a table.

#+ deconvtable
Cs <- cor(log(S)); diag(Cs) <- NA
show_table(data.frame(RMSE = sqrt(colMeans((W_hat - W_true)^2)), max_corr_with_another = apply(Cs, 1, max, na.rm = TRUE), row.names = types))

#' **What you see.** The two cell types whose signatures correlate most have
#' by far the largest errors. Merge them, or report them jointly.
#'
#' ## 2. Batch integration with mutual nearest neighbours
#'
#' Eq. (42.3): for cell $i$ in one batch, with $\mathcal M_i$ its **mutual**
#' nearest neighbours in the other batch (each is among the other's $k$ nearest),
#'
#' $$\delta_i = \frac{1}{|\mathcal M_i|}\sum_{j\in\mathcal M_i}(x_j - x_i)$$
#'
#' where $x_i$ is the cell's expression vector; $\delta_i$ estimates the batch
#' shift at that point, and MNN subtracts a smoothed $\delta$. The mutual
#' requirement stops it from pairing a population that exists in only one batch.
#'
#' **What this cell does.** A 2-D toy: three populations; batch 2 is shifted
#' and **lacks population C**. Compares no correction, centring each batch on
#' its mean, and a simple MNN correction ($k = 15$, shift averaged over MNN
#' pairs with a [Gaussian](../../../glossary.md#normal-distribution) kernel). **Output:** a three-panel figure.

#+ mnn
cent <- rbind(c(0, 0), c(4, 0), c(2, 3.5))
batch <- function(npop, shift) {
  lab_ <- rep(1:3, npop); X_ <- cent[lab_, , drop = FALSE] + matrix(rnorm(2 * length(lab_), 0, 0.5), ncol = 2)
  list(X = sweep(X_, 2, shift, "+"), lab = lab_)
}
b1 <- batch(c(150, 150, 150), c(0, 0)); b2 <- batch(c(150, 150, 0), c(2.5, -1.5))
X1 <- b1$X; X2 <- b2$X
knn <- function(A, B, k) t(apply(A, 1, function(a) order(colSums((t(B) - a)^2))[1:k]))
n12 <- knn(X2, X1, 15); n21 <- knn(X1, X2, 15)
pairs <- do.call(rbind, lapply(1:nrow(X2), function(i) { js <- n12[i, ][sapply(n12[i, ], function(j) i %in% n21[j, ])]
  if (length(js)) cbind(i, js) }))                                      # mutual pairs (batch-2 cell, batch-1 cell)
P2 <- X2[pairs[, 1], , drop = FALSE]; D <- X1[pairs[, 2], , drop = FALSE] - P2   # (42.3) shift vectors
wk <- exp(-as.matrix(dist(rbind(X2, P2)))[1:nrow(X2), nrow(X2) + 1:nrow(P2)]^2 / 2)
X2_mnn <- X2 + (wk %*% D) / rowSums(wk)
X2_mean <- sweep(X2, 2, colMeans(X2) - colMeans(X1))
show_plot("integration", function() {
  par(mfrow = c(1, 3)); cols <- COL[c("blue", "orange", "green")]; lims <- range(rbind(X1, X2, X2_mean, X2_mnn))
  for (k in 1:3) { X2c <- list(X2, X2_mean, X2_mnn)[[k]]
    plot(X1, pch = 1, cex = 0.5, col = adjustcolor(cols[b1$lab], 0.6), xlim = lims, ylim = lims, xlab = "dimension 1", ylab = "dimension 2",
         main = c("no correction", "centre each batch", sprintf("MNN (%d mutual pairs)", nrow(pairs)))[k])
    points(X2c, pch = 2, cex = 0.5, col = adjustcolor(cols[b2$lab], 0.6)) }
}, width = 12, height = 4)

#' **What you see.** Uncorrected, batch 2 (triangles) sits away from batch 1.
#' Centring each batch misaligns everything, because batch 2 lacks population
#' C and its mean is in a different place. MNN pairs only cells of shared
#' populations, so A and B line up and C is left alone. Report a mixing metric
#' **and** a biology-preservation metric; if batch is confounded with biology,
#' no correction can tell them apart (Module 19).
#'
#' ## 3. Is there really zero-inflation?
#'
#' The zero-inflated NB (eq. (42.4)) adds structural zeros with probability
#' $\pi$: $\Pr(Y=0) = \pi + (1-\pi)\,\mathrm{NB}(0;\mu,\phi)$. Before adding
#' $\pi$, check whether the plain NB already predicts the zeros (eq. (42.5)):
#'
#' $$\Pr(Y=0) = \left(\frac{1/\phi}{1/\phi + \mu}\right)^{1/\phi}$$
#'
#' where $\mu$ is the gene's mean and $\phi$ its [dispersion](../../../glossary.md#dispersion).
#'
#' **What this cell does.** Simulates 1,000 cells x 400 genes of NB counts with
#' a wide range of means (no inflation), plus 40 genes with 30% extra zeros.
#' Estimates $\mu$ and $\phi$ per gene by moments
#' ($\hat\phi = (s^2 - \bar y)/\bar y^2$) and compares observed with predicted
#' zero fractions. **Output:** a figure.

#+ zeros
nc <- 1000; G3 <- 440
mu3 <- exp(runif(G3, log(0.05), log(20))); phi3 <- 0.5
Y3 <- matrix(rnbinom(nc * G3, size = 1 / phi3, mu = rep(mu3, each = nc)), nc)
zi <- 1:G3 > 400; Y3[, zi] <- Y3[, zi] * (matrix(runif(nc * sum(zi)), nc) > 0.3)   # extra (structural) zeros
m_ <- colMeans(Y3); v_ <- apply(Y3, 2, var)
ph_ <- pmax((v_ - m_) / m_^2, 1e-3)
pred0 <- (1 / ph_ / (1 / ph_ + m_))^(1 / ph_)                            # (42.5)
show_plot("zero_inflation", function() {
  plot(m_[!zi], colMeans(Y3[, !zi] == 0), log = "x", pch = 19, cex = 0.4, col = COL["grey"], ylim = c(0, 1), xlab = "gene mean",
       ylab = "fraction of zero counts", main = "Most zeros are predicted by the NB itself")
  points(m_[zi], colMeans(Y3[, zi] == 0), pch = 19, cex = 0.6, col = COL["red"])
  o <- order(m_); lines(m_[o], exp(-m_[o]), col = COL["blue"], lwd = 2); points(m_[!zi], pred0[!zi], pch = 19, cex = 0.2)
  legend("topright", c("NB genes: observed", "genes with 30% extra zeros", "Poisson prediction", "NB prediction (42.5)"),
         col = c(COL["grey"], COL["red"], COL["blue"], "black"), pch = c(19, 19, NA, 19), lty = c(NA, NA, 1, NA), bty = "n", cex = 0.8)
}, width = 6.5, height = 4.2)

#' **What you see.** Ordinary NB genes have many zeros, far more than a
#' [Poisson](../../../glossary.md#poisson-distribution) would predict, yet they sit on the NB prediction: "mostly zeros" is
#' not evidence of zero-inflation. The truly inflated genes (red) stand above the
#' curve (their moment estimates of $\phi$ are also inflated, which partly hides
#' them; a proper ZINB [likelihood](../../../glossary.md#likelihood-and-maximum-likelihood) comparison is sharper).
#'
#' ## 4. Cell-cell communication scores need a null
#'
#' Eq. (42.6): $C^{(a\to b)}_{LR} = f(\bar x^{(a)}_L, \bar x^{(b)}_R)$, a
#' function (here the product) of the ligand's mean expression in sender type
#' $a$ and the receptor's mean in receiver type $b$. High expression alone gives
#' high scores, so compare with a null from shuffled cell-type labels.
#'
#' **What this cell does.** 600 cells of 3 types; the ligand is high in type 1
#' and the receptor high in type 2. Scores the pair 1 to 2, and a pair of two
#' broadly expressed genes, against 999 label permutations. **Output:** a figure.

#+ communication
ct <- sample(0:2, 600, replace = TRUE)
lig <- rpois(600, ifelse(ct == 0, 5, 1)); rec <- rpois(600, ifelse(ct == 1, 5, 1))
hk1 <- rpois(600, 6); hk2 <- rpois(600, 6)                               # broadly expressed genes
score <- function(L_, R_, lab) mean(L_[lab == 0]) * mean(R_[lab == 1])   # (42.6), f = product
show_plot("communication", function() {
  par(mfrow = c(1, 2))
  for (k in 1:2) { L_ <- list(lig, hk1)[[k]]; R_ <- list(rec, hk2)[[k]]
    obs <- score(L_, R_, ct); null <- replicate(999, score(L_, R_, sample(ct)))
    hist(null, 30, col = COL["grey"], border = "white", xlim = range(c(null, obs)), xlab = "score 1 -> 2", ylab = "permutations",
         main = sprintf("%s: score %.1f, p = %.3f", c("specific pair", "broadly expressed genes")[k], obs, (1 + sum(null >= obs)) / 1000), cex.main = 0.9)
    abline(v = obs, col = COL["red"], lwd = 2) }
}, width = 10, height = 3.6)

#' **What you see.** The specific pair's score is far outside its null. The
#' broadly expressed pair has an even higher raw score (36 versus about 25) but
#' is unremarkable against its null: raw scores rank abundance, not
#' specificity. Communication claims are hypotheses for experiments.
#'
#' # Problems
#'
#' ## Problem 1: Zeros predicted by the NB
#'
#' **Your task.** Using eq. (42.5), compute the probability of a zero for a gene
#' with $\mu = 0.1$ and $\phi = 0.5$, and compare with a Poisson ($e^{-\mu}$).
#'
#' **What you should see.** NB 0.907, Poisson 0.905: both near 91% with no
#' inflation at all.

#+ problem1
exercise({
  mu1 <- 0.1; phi1 <- 0.5
  r1 <- 1 / phi1
  cat(sprintf("NB: %.3f;  Poisson: %.3f\n", (r1 / (r1 + mu1))^.___, exp(-mu1)))
})
## SOLUTION (uncomment to check)
# mu1 <- 0.1; phi1 <- 0.5
# r1 <- 1 / phi1
# cat(sprintf("NB: %.3f;  Poisson: %.3f\n", (r1 / (r1 + mu1))^r1, exp(-mu1)))

#' **Explanation.** Low-expressed genes are mostly zero whatever the model;
#' only zeros beyond the fitted NB curve suggest inflation.
#'
#' ## Problem 2: Deconvolution by hand
#'
#' **Your task.** Two cell types have signatures over 3 genes $(10, 0, 5)$ and
#' $(0, 10, 5)$; a bulk sample reads $(3, 7, 5)$. Solve for $w$ and check it
#' sums to 1.
#'
#' **What you should see.** $w = (0.3, 0.7)$.

#+ problem2
exercise({
  S2 <- rbind(c(10, 0), c(0, 10), c(5, 5)); y2 <- c(3, 7, 5)
  w2 <- deconvolve(.___, S2)
  cat(sprintf("w = %s;  sum = %.2f\n", paste(round(w2, 3), collapse = ", "), sum(w2)))
})
## SOLUTION (uncomment to check)
# S2 <- rbind(c(10, 0), c(0, 10), c(5, 5)); y2 <- c(3, 7, 5)
# w2 <- deconvolve(y2, S2)
# cat(sprintf("w = %s;  sum = %.2f\n", paste(round(w2, 3), collapse = ", "), sum(w2)))

#' **Explanation.** The third gene is uninformative (equal in both types); the
#' first two identify the mixture exactly.
#'
#' ## Problem 3: One MNN shift vector
#'
#' **Your task.** A batch-2 cell has three mutual neighbours in batch 1 at
#' [offsets](../../../glossary.md#offset) $(1, 2)$, $(1.2, 1.8)$ and $(0.8, 2.2)$ from it. Compute
#' $\delta_i$ (eq. (42.3)).
#'
#' **What you should see.** $(1, 2)$.

#+ problem3
exercise({
  offsets <- rbind(c(1, 2), c(1.2, 1.8), c(0.8, 2.2))
  cat("delta =", round(apply(offsets, .___, mean), 2), "\n")
})
## SOLUTION (uncomment to check)
# offsets <- rbind(c(1, 2), c(1.2, 1.8), c(0.8, 2.2))
# cat("delta =", round(apply(offsets, 2, mean), 2), "\n")

#' **Explanation.** Averaging over several matches makes the local batch
#' estimate robust to any single mismatched pair.
#'
#' ## What to take away
#'
#' 1. Deconvolution is constrained regression: collinear signatures give
#'    unstable, compositional estimates; check the fit and match the reference.
#' 2. Integration must preserve biology; MNN's mutual pairing protects
#'    populations present in one batch only; report mixing and preservation.
#' 3. Test zero-inflation against the NB prediction before modelling it.
#' 4. Communication scores need a specificity null.
#'
#' **Next:** [Applied 43](43_advanced_statistical_genetics.nb.html).
