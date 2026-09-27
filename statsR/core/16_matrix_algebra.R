#' ---
#' title: "Module 16 - Matrix algebra for statistics"
#' output: html_notebook
#' ---
#'

#' # Module 16: Matrix algebra for statistics
#'
#' **Curriculum link:** `stats.md` -> Topic 16, equations (16.1)-(16.11)
#' ([Topic 16](../../../stats.md#topic-16-matrix-algebra-for-high-dimensional-biology))
#' **Assumes:** `11`.
#'
#' **Next:** [Module 17 PCA](17_pca.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | inner products, projection = regression = [correlation](../../../glossary.md#correlation), eqs. (16.1)-(16.2) | `sum(a * b)`, `%*%` |
#' | the centring matrix; [covariance](../../../glossary.md#covariance) vs Gram matrix, eqs. (16.3)-(16.4) | `diag`, `matrix(1, ...)` |
#' | rank and identifiability, eq. (16.5) | `qr(X)$rank` |
#' | [SVD](../../../glossary.md#eigenvalue-and-singular-value) and the best low-rank approximation, eqs. (16.6)-(16.8) | `svd` |
#' | pseudoinverse and condition number, eqs. (16.9)-(16.10) | `MASS::ginv` |
#' | quadratic forms and $\chi^2$, eq. (16.11) | |
#'
#' **Where this fits.** With many features per sample, the natural language is
#' matrices: [design matrices](../../../glossary.md#design-matrix) (Module 11), covariance matrices, projections and
#' the singular value decomposition. This module builds that toolkit for [PCA](../../../glossary.md#principal-component-analysis)
#' (17) and [clustering](../../../glossary.md#clustering) (18).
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

course_setup("16_matrix_algebra")
set.seed(16)

#' ## 1. Projection, regression and correlation are one operation
#'
#' (eqs. (16.1)-(16.2)):
#'
#' $$\mathbf{a}^\top\mathbf{b} = \sum_k a_k b_k = \|\mathbf{a}\|\|\mathbf{b}\|\cos\theta, \qquad \mathrm{proj}_{\mathbf{x}}(\mathbf{y}) = \frac{\mathbf{x}^\top\mathbf{y}}{\mathbf{x}^\top\mathbf{x}}\,\mathbf{x}$$
#'
#' where $\theta$ is the angle between the vectors. For centred vectors,
#' $\cos\theta$ is the correlation $r$, and the fraction in the projection is the
#' regression slope.
#'
#' **What this cell does.** Centres two variables, computes the cosine of the angle
#' and the projection coefficient, and compares them with the correlation and the
#' [least-squares](../../../glossary.md#least-squares) slope. **Output:** a table.

#+ projection
x <- rnorm(50); y <- 0.6 * x + rnorm(50, 0, 0.8)
xc <- x - mean(x); yc <- y - mean(y)
cosang <- sum(xc * yc) / (sqrt(sum(xc^2)) * sqrt(sum(yc^2)))
show_table(data.frame(quantity = c("cos(angle) of centred vectors", "correlation r", "projection coefficient x'y / x'x", "least-squares slope"),
                      value = c(cosang, cor(x, y), sum(xc * yc) / sum(xc^2), coef(lm(y ~ x))[2])), digits = 6)

#' **What you see.** Pairs of identical numbers: correlation is a cosine, and
#' regression is a projection.
#'

#' **What this cell does.** Plots the centred $y$ against the centred $x$ with
#' the projection line through the origin, whose slope is $\mathbf
#' x^\top\mathbf y/\mathbf x^\top\mathbf x$. **Output:** a figure.

#+ fig_projection
show_plot("projection", function() {
  bproj <- sum(xc * yc) / sum(xc^2)
  plot(xc, yc, pch = 19, col = COL["blue"], xlab = "x - mean(x)", ylab = "y - mean(y)", main = sprintf("projection slope %.3f; r = cos(angle) = %.3f", bproj, cosang))
  abline(0, bproj, col = COL["red"], lwd = 2); abline(h = 0, v = 0, lwd = 0.5)
}, width = 5.5, height = 4.2)

#' **What you see.** After centring, the regression line passes through the
#' origin and its slope is the projection coefficient; the correlation is the
#' cosine of the angle between the two centred vectors. One operation, three
#' names.
#'
#' ## 2. The centring matrix; covariance and Gram matrices
#'
#' (eqs. (16.3)-(16.4)):
#'
#' $$\mathbf{C} = \mathbf{I}_n - \tfrac{1}{n}\mathbf{1}_n\mathbf{1}_n^\top, \qquad \mathbf{S} = \tfrac{1}{n-1}\tilde{\mathbf{X}}^\top\tilde{\mathbf{X}} \ (p \times p), \qquad \mathbf{K} = \tilde{\mathbf{X}}\tilde{\mathbf{X}}^\top \ (n \times n)$$
#'
#' where $\mathbf I_n$ is the identity, $\mathbf 1_n$ a column of $n$ ones,
#' $\tilde{\mathbf X} = \mathbf{C}\mathbf{X}$ the column-centred data, $\mathbf S$
#' the covariance matrix and $\mathbf K$ the Gram matrix. They share their
#' non-zero eigenvalues (up to the factor $n-1$), so with $p \gg n$ (genes x
#' samples) compute with the small one.
#'
#' **What this cell does.** For 8 samples x 1,000 genes, compares the non-zero
#' eigenvalues of $(n-1)\mathbf S$ and $\mathbf K$ and the time it takes.

#+ gram
n <- 8; p <- 1000
Xg <- matrix(rnorm(n * p), n); C <- diag(n) - matrix(1, n, n) / n; Xt <- C %*% Xg
t_S <- system.time(ev_S <- eigen(crossprod(Xt), symmetric = TRUE, only.values = TRUE)$values[1:(n - 1)])[3]
t_K <- system.time(ev_K <- eigen(tcrossprod(Xt), symmetric = TRUE, only.values = TRUE)$values[1:(n - 1)])[3]
cat("eigenvalues equal:", isTRUE(all.equal(ev_S, ev_K)), sprintf(";  1000 x 1000 took %.3f s, 8 x 8 took %.5f s\n", t_S, t_K))

#' **What you see.** Same eigenvalues, very different cost. This is why PCA on
#' genes x samples is fast.
#'

#' **What this cell does.** Draws the $8\times8$ centring matrix $\mathbf C =
#' \mathbf I - \frac1n\mathbf 1\mathbf 1^\top$ as a heatmap with its entries.
#' **Output:** a figure.

#+ fig_centring_matrix
show_plot("centring_matrix", function() {
  image(1:n, 1:n, C[n:1, ], col = hcl.colors(50, "RdBu", rev = TRUE), zlim = c(-1, 1), axes = FALSE, xlab = "", ylab = "",
        main = "C: 1 - 1/8 on the diagonal, -1/8 elsewhere")
  text(rep(1:n, each = n), rep(n:1, n), sprintf("%.2f", as.vector(C)), cex = 0.6)
}, width = 4.8, height = 4.4)

#' **What you see.** Multiplying by $\mathbf C$ subtracts the average from
#' every entry. With 8 samples and 1,000 genes, the $8\times8$ Gram matrix
#' $\mathbf{\tilde X\tilde X}^\top$ carries the same non-zero eigenvalues as
#' the $1000\times1000$ covariance matrix, which is why PCA of wide omics data
#' is cheap.
#'
#' ## 3. Rank and identifiability
#'
#' (eq. (16.5)): $\operatorname{rank}(\mathbf X) \le \min(n, p)$, and if
#' $\operatorname{rank}(\mathbf X) < p$ then $\mathbf X^\top \mathbf X$ is singular
#' and some coefficients are not identifiable.
#'
#' **What this cell does.** Builds a design where batch equals condition and one
#' where it does not, and reports ranks and the smallest eigenvalue of
#' $\mathbf X^\top\mathbf X$.

#+ rank
cond <- rep(0:1, each = 4)
for (nm in c("confounded", "crossed")) {
  batch <- if (nm == "confounded") cond else rep(0:1, 4)
  Xd <- cbind(1, cond, batch)
  cat(sprintf("%-11s rank %d of 3;  smallest eigenvalue of X'X %.2e\n", nm, qr(Xd)$rank, min(eigen(crossprod(Xd))$values)))
}

#' **What you see.** The confounded design has rank 2 and a zero eigenvalue: no
#' method can separate batch from condition (Module 19).
#'

#' **What this cell does.** Draws the two $8\times3$ design matrices as grids.
#' **Output:** a two-panel figure.

#+ fig_rank_designs
show_plot("rank_designs", function() {
  par(mfrow = c(1, 2), mar = c(4, 1, 3, 1))
  for (nm in c("confounded", "crossed")) {
    batch <- if (nm == "confounded") cond else rep(0:1, 4); Xd <- cbind(1, cond, batch)
    image(1:3, 1:8, t(Xd[8:1, ]), col = hcl.colors(10, "Blues", rev = TRUE), zlim = c(0, 1.3), axes = FALSE, xlab = "", ylab = "", main = sprintf("%s: rank %d", nm, qr(Xd)$rank))
    text(rep(1:3, each = 8), rep(8:1, 3), as.vector(Xd), col = ifelse(as.vector(Xd) == 1, "white", "black")); axis(1, 1:3, c("intercept", "condition", "batch"), cex.axis = 0.8) }
}, width = 10, height = 4)

#' **What you see.** When batch copies condition, two columns are identical and
#' $\mathbf X^\top\mathbf X$ has a zero eigenvalue: it cannot be inverted and
#' the two effects are not identifiable.
#'
#' ## 4. SVD and the best low-rank approximation
#'
#' (eqs. (16.6)-(16.8)):
#'
#' $$\mathbf{X} = \mathbf{U}\mathbf{D}\mathbf{V}^\top, \qquad \mathbf{X}_k = \sum_{j=1}^{k} d_j \mathbf{u}_j\mathbf{v}_j^\top, \qquad \|\mathbf{X}-\mathbf{X}_k\|_F^2 = \sum_{j>k} d_j^2$$
#'
#' where $\mathbf U$, $\mathbf V$ hold orthonormal sample and feature patterns,
#' $d_j$ the singular values, $\mathbf X_k$ the best rank-$k$ approximation and
#' $\|\cdot\|_F$ the root sum of squared entries.
#'
#' **What this cell does.** Builds a 60 x 40 matrix from 3 patterns plus noise,
#' computes the SVD, checks the Eckart-Young identity for $k = 3$, and shows the
#' original, the rank-3 reconstruction and the [residual](../../../glossary.md#residual). **Output:** numbers and a
#' figure.

#+ svd
U0 <- matrix(rnorm(180), 60); V0 <- matrix(rnorm(120), 40)
Xs <- U0 %*% diag(c(8, 5, 3)) %*% t(V0) / 3 + matrix(rnorm(2400, 0, 0.5), 60)
s <- svd(Xs)
X3 <- s$u[, 1:3] %*% diag(s$d[1:3]) %*% t(s$v[, 1:3])
cat(sprintf("||X - X3||_F^2 = %.3f;  sum of d_j^2 for j > 3 = %.3f\n", sum((Xs - X3)^2), sum(s$d[-(1:3)]^2)))
show_plot("svd", function() {
  par(mfrow = c(1, 4)); pal <- colorRampPalette(c(COL["blue"], "white", COL["red"]))(50)
  for (k in 1:3) image(t(list(Xs, X3, Xs - X3)[[k]]), col = pal, zlim = c(-4, 4), axes = FALSE, main = c("X", "rank-3 approximation", "residual")[k])
  barplot(s$d[1:15], col = c(rep(COL["red"], 3), rep("grey60", 12)), names.arg = 1:15, main = "singular values", xlab = "j")
}, width = 14, height = 3.4)

#' **What you see.** The identity holds exactly. Three singular values stand out;
#' the rank-3 reconstruction keeps the structure and the residual is noise. This
#' is the logic of PCA denoising and "keep the top $k$ PCs".
#'
#' ## 5. Pseudoinverse and conditioning
#'
#' (eqs. (16.9)-(16.10)):
#'
#' $$\mathbf{X}^{+} = \mathbf{V}\mathbf{D}^{-1}\mathbf{U}^\top, \qquad \kappa(\mathbf{X}) = \frac{d_1}{d_r}$$
#'
#' where $\mathbf X^+$ is the pseudoinverse (inverting only non-zero singular
#' values) and $\kappa$ the condition number; $\kappa(\mathbf X^\top\mathbf X) =
#' \kappa(\mathbf X)^2$.
#'
#' **What this cell does.** For two nearly collinear predictors, reports $\kappa$
#' of $\mathbf X$ and of $\mathbf X^\top \mathbf X$, and shows how much the
#' coefficients move when $y$ changes by a tiny amount.

#+ condition
x1 <- rnorm(100); x2 <- x1 + rnorm(100, 0, 1e-3)
Xc <- cbind(1, x1, x2); yv <- 1 + x1 + rnorm(100, 0, 0.1)
dx <- svd(Xc)$d
b1 <- MASS::ginv(Xc) %*% yv; b2 <- MASS::ginv(Xc) %*% (yv + rnorm(100, 0, 0.01))
cat(sprintf("kappa(X) = %.0f;  kappa(X'X) = %.2e\n", dx[1] / dx[3], (dx[1] / dx[3])^2))
cat("coefficients:", round(b1, 2), " ->  after a 1% nudge to y:", round(b2, 2), "\n")

#' **What you see.** $\kappa$ in the thousands; the two collinear coefficients
#' swing wildly after a tiny change in $y$ while their sum stays stable. Only the
#' sum is identifiable.
#'

#' **What this cell does.** Plots the two nearly identical predictors against
#' each other, and the fitted coefficients before and after a 1% nudge to $y$.
#' **Output:** a two-panel figure.

#+ fig_conditioning
show_plot("conditioning", function() {
  par(mfrow = c(1, 2))
  plot(x1, x2, pch = 19, cex = 0.5, col = COL["blue"], main = "x2 is almost a copy of x1")
  barplot(rbind(as.vector(b1), as.vector(b2)), beside = TRUE, col = COL[c("blue", "red")], names.arg = c("intercept", "x1", "x2"),
          main = "Coefficients jump; their sum does not"); abline(h = 0)
  legend("topright", c("original y", "y nudged by 1%"), fill = COL[c("blue", "red")], bty = "n", cex = 0.8)
}, width = 10, height = 3.8)

#' **What you see.** With nearly collinear columns the individual coefficients
#' of $x_1$ and $x_2$ swing wildly after a tiny change in $y$, while their sum
#' (about 1) stays put: the data only determine the combination.
#'
#' ## 6. Quadratic forms: why ANOVA sums of squares are $\chi^2$
#'
#' (eq. (16.11)): for $\mathbf y \sim \mathcal N(\boldsymbol\mu, \sigma^2\mathbf I)$
#' and a symmetric idempotent $\mathbf A$ of rank $r$,
#'
#' $$\frac{\mathbf{y}^\top\mathbf{A}\mathbf{y}}{\sigma^2} \sim \chi^2_{r}$$
#'
#' when $\mathbf A\boldsymbol\mu = \mathbf 0$ (the null). The residual projection
#' $\mathbf I - \mathbf H$ has rank $n - p$, giving RSS $/\sigma^2 \sim \chi^2_{n-p}$.
#'
#' **What this cell does.** Simulates RSS/$\sigma^2$ for a regression with $n = 20$,
#' $p = 3$ 20,000 times and overlays the $\chi^2_{17}$ density.

#+ quadform
Xq <- cbind(1, matrix(rnorm(40), 20)); H <- Xq %*% solve(crossprod(Xq)) %*% t(Xq); A <- diag(20) - H
rss <- replicate(20000, { e <- rnorm(20, 0, 2); as.numeric(t(e) %*% A %*% e) / 4 })
show_plot("quadratic_form", function() {
  hist(rss, breaks = 70, freq = FALSE, col = adjustcolor(COL["blue"], 0.6), border = NA, main = sprintf("rank of I - H = %d", qr(A)$rank),
       xlab = "RSS / sigma^2"); curve(dchisq(x, 17), add = TRUE, col = COL["red"], lwd = 2)
}, width = 6.5, height = 3.5)

#' **What you see.** The [histogram](../../../glossary.md#histogram) follows $\chi^2_{17}$: [degrees of freedom](../../../glossary.md#degrees-of-freedom) are
#' ranks of projection matrices.
#'
#' # Problems
#'
#' ## Problem 1: The centring matrix
#'
#' **Your task.** Check that $\mathbf C\mathbf x$ subtracts the mean, and that
#' $\mathbf C$ is idempotent ($\mathbf{CC} = \mathbf C$) with rank $n - 1$.
#'
#' **What you should see.** `TRUE`, `TRUE`, and a rank of $n - 1$.

#+ problem1
exercise({
  v <- rnorm(n, 5)
  cat("C x equals x - mean:", isTRUE(all.equal(as.vector(C %*% v), v - mean(v))), "\n")
  cat("idempotent:", isTRUE(all.equal(C %*% C, .___)), ";  rank:", qr(.___)$rank, "\n")
})
## SOLUTION (uncomment to check)
# v <- rnorm(n, 5)
# cat("C x equals x - mean:", isTRUE(all.equal(as.vector(C %*% v), v - mean(v))), "\n")
# cat("idempotent:", isTRUE(all.equal(C %*% C, C)), ";  rank:", qr(C)$rank, "\n")

#' **Explanation.** Centring is a projection that removes one dimension (the
#' mean), which is why the sample [variance](../../../glossary.md#variance) has $n - 1$ degrees of freedom.
#'
#' ## Problem 2: How much variance does rank 3 keep?
#'
#' **Your task.** From the singular values of section 4, compute the fraction of
#' $\|\mathbf X\|_F^2$ kept by the first 3 components.
#'
#' **What you should see.** A single fraction between 0 and 1: the share of the total sum of squares held by the first three components (close to 1 when the matrix is nearly rank 3).

#+ problem2
exercise({
  kept <- sum(s$d[1:3]^2) / sum(.___^2)
  cat(sprintf("fraction kept by rank 3: %.3f\n", kept))
})
## SOLUTION (uncomment to check)
# kept <- sum(s$d[1:3]^2) / sum(s$d^2)
# cat(sprintf("fraction kept by rank 3: %.3f\n", kept))

#' **Explanation.** This is PCA's "percent variance explained" (Module 17).
#'
#' ## What to take away
#'
#' 1. Correlation is a cosine; regression is a projection.
#' 2. Use the smaller of $\mathbf S$ and $\mathbf K$.
#' 3. Rank deficiency = an unanswerable design.
#' 4. SVD gives the best low-rank approximation (Eckart-Young).
#' 5. Large condition numbers mean unstable coefficients.
#' 6. Degrees of freedom are ranks of projections.
#'
#' **Next:** [Module 17](17_pca.nb.html).
