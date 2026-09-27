#' ---
#' title: "Module 02 - Data structures and measurement scales"
#' output: html_notebook
#' ---
#'

#' # Module 02: Data structures and measurement scales
#'
#' **Curriculum link:** `stats.md` -> Topic 2, equations (2.1)-(2.7)
#' ([Topic 2](../../../stats.md#topic-2-data-structures-and-measurement-scales))
#' **Assumes:** `01`, `F3`.
#'
#' **Next:** [Module 03 Exploratory data analysis](03_exploratory_data_analysis.nb.html).
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the assay triple (counts + sample table + feature table) and eq. (2.1) | tables with row/column names (`rownames`) |
#' | support (the set of possible values) decides the model | |
#' | [log transform](../../../glossary.md#log-transform) with a pseudocount and its [variance](../../../glossary.md#variance), eqs. (2.2)-(2.3) | the delta method checked by simulation |
#' | [beta and M-values](../../../glossary.md#beta-value-and-m-value), eq. (2.4); arcsinh, eq. (2.5) | vectorised transforms |
#' | [compositional](../../../glossary.md#compositional-data) closure, eqs. (2.6)-(2.7) | row sums and proportions |
#'
#' **Where this fits.** Module 01 defined what we want to estimate; here we
#' look at how the data arrive: scales of measurement, the assay and sample-
#' table layout of omics data, and transformations such as the log. Module 03
#' then explores those data before any test.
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

course_setup("02_data_structures_and_scales")
set.seed(11)

#' ## 1. The assay triple and the alignment contract
#'
#' Omics data come as three tables: the **assay** $\mathbf Y$ (features x samples,
#' e.g. genes x samples of counts), the **sample table** $\mathbf C$ (one row per
#' sample: condition, batch, donor) and the **feature table** $\mathbf R$ (one row
#' per gene). They must line up (eq. (2.1)):
#'
#' $$\text{colnames}(\mathbf{Y}) = \text{rownames}(\mathbf{C}), \qquad \text{rownames}(\mathbf{Y}) = \text{rownames}(\mathbf{R})$$
#'
#' where colnames/rownames are the column and row names. If someone sorts the
#' sample table without reordering the assay, every label attaches to the wrong
#' sample and the code still runs.
#'
#' **What this cell does.** Builds a 6-gene x 8-sample count table with its sample
#' table, checks the contract, then sorts the sample table the way a spreadsheet
#' user might and checks again. **Output:** the tables and TRUE/FALSE checks.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `pd.DataFrame(values, index=rows, columns=cols)` | `matrix(values, dimnames = list(rows, cols))` | a table with row and column names |
#' | `a.columns.equals(b.index)` | `identical(colnames(a), rownames(b))` | are the names identical and in the same order? |
#' | `df.sort_values("condition")` | `df[order(df$condition), ]` | reorder rows |

#+ triple
genes <- paste0("GENE", 0:5); samples <- paste0("S", 0:7)
Y <- matrix(rpois(48, 50), 6, 8, dimnames = list(genes, samples))
C <- data.frame(condition = rep(c("ctrl", "trt"), each = 4), batch = rep(c("b1", "b1", "b2", "b2"), 2),
                row.names = samples)
print(Y); print(t(C))
cat("\ncontract holds:", identical(colnames(Y), rownames(C)), "\n")
C_sorted <- C[order(C$batch), ]                        # the classic spreadsheet accident
cat("after sorting the sample table by batch:", identical(colnames(Y), rownames(C_sorted)), "\n")
cat("the label now attached to S2:", C_sorted$condition[3], " (true label:", C["S2", "condition"], ")\n")

#' **What you see.** After sorting, the check fails and sample S2 would be
#' analysed with a wrong label. Always match by **name**, never by position
#' (`C[colnames(Y), ]`), and assert the contract after every
#' subset. Bioconductor's `SummarizedExperiment` does this for you.
#'
#' **What this cell does.** Draws the assay matrix (log2(count + 1), genes as
#' rows, samples as columns) as a heatmap, with the sample table's condition
#' drawn as a colour strip underneath, aligned sample by sample. **Input:** the
#' assay and sample table built above. **Output:** a figure.

show_plot("assay_triple", function() {
  layout(matrix(1:2, 2), heights = c(4, 1)); par(mar = c(1, 6, 2.5, 1))
  image(1:8, 1:6, t(log2(Y + 1)), axes = FALSE, xlab = "", ylab = "", main = "assay Y (log2 counts): genes x samples")
  axis(2, 1:6, genes, las = 1, cex.axis = 0.8)
  par(mar = c(3, 6, 0.5, 1))
  image(1:8, 1, matrix(as.integer(C$condition == "trt")), col = COL[c("blue", "red")], axes = FALSE, xlab = "", ylab = "")
  axis(1, 1:8, samples, cex.axis = 0.8); axis(2, 1, "condition", las = 1, cex.axis = 0.8)
}, width = 7, height = 3.6)

#' **What you see.** The heatmap and the annotation strip share the sample axis:
#' that alignment is what eq. (2.1) guarantees.
#'
#' ## 2. Support decides the model
#'
#' The **support** is the set of values a variable can take, and it points to the
#' natural model:
#'
#' | Measurement | Support | Natural model |
#' |---|---|---|
#' | read counts | $0, 1, 2, \dots$ | [Poisson](../../../glossary.md#poisson-distribution) / [negative binomial](../../../glossary.md#negative-binomial-distribution) (F3) |
#' | methylated reads out of total | $0, \dots, N$ | [binomial](../../../glossary.md#binomial-distribution) / [beta-binomial](../../../glossary.md#beta-binomial-distribution) |
#' | log intensity | any real number | normal ([linear model](../../../glossary.md#linear-regression)) |
#' | proportion of a cell type | $(0, 1)$, summing to 1 | compositional (Topic 26) |
#' | time to event | $[0, \infty)$ with [censoring](../../../glossary.md#censoring) | survival (Topic 28) |
#'
#' A transformation moves data to a scale where a simpler model works; it also
#' changes what the numbers mean.
#'

#' **What this cell does.** Simulates one example of each kind of measurement
#' in the table and draws its distribution: counts, methylated reads out of a
#' total, log intensities, cell-type proportions, and times to an event with
#' censoring. **Output:** a five-panel figure.

#+ fig_supports
show_plot("supports", function() {
  par(mfrow = c(1, 5), mar = c(3, 4.5, 3, 1))
  cnt <- rnbinom(2000, size = 2, mu = 8); hist(cnt, breaks = 0:max(cnt), col = COL["blue"], border = NA, main = "counts: 0, 1, 2, ...", xlab = "")
  tot <- sample(5:39, 2000, replace = TRUE); meth <- rbinom(2000, tot, rbeta(2000, 6, 4))
  hist(meth / tot, 30, col = COL["green"], border = NA, main = "methylated / total: 0 to 1", xlab = "")
  hist(rnorm(2000, 8, 1.5), 40, col = COL["orange"], border = NA, main = "log intensity: any real", xlab = "")
  g <- matrix(rgamma(36, c(4, 3, 2)), 3); barplot(sweep(g, 2, colSums(g), "/"), col = COL[c("blue", "red", "green")], border = NA, main = "proportions: sum to 1")
  tt_ <- rexp(400, 1 / 5); cc_ <- runif(400, 0, 8); ob <- pmin(tt_, cc_)
  br <- seq(0, 8, length.out = 26)
  hist(ob, br, col = COL["grey"], border = NA, main = "time to event, censored", xlab = ""); hist(ob[tt_ <= cc_], br, col = COL["purple"], border = NA, add = TRUE)
  legend("topright", c("event", "censored"), fill = COL[c("purple", "grey")], bty = "n", cex = 0.7)
}, width = 14, height = 3)

#' **What you see.** Each shape is fixed by its support: counts pile up at
#' small whole numbers with a long right tail; proportions live between 0 and
#' 1; log intensities are roughly bell-shaped; compositions always sum to 1;
#' and censored times stop early. Each needs the model in the table.
#'
#' ## 3. Log with a pseudocount
#'
#' Counts are multiplicative and can be 0, so we use (eqs. (2.2)-(2.3))
#'
#' $$y \mapsto \log_2(y + c), \qquad \operatorname{Var}\big[\log_2(Y + c)\big] \approx \frac{1}{(\ln 2)^2}\cdot\frac{\mu + \phi\mu^2}{(\mu + c)^2}$$
#'
#' where $c > 0$ is the pseudocount, $\mu$ the mean count and $\phi$ the NB
#' [dispersion](../../../glossary.md#dispersion); the approximation is the **delta method** (Topic 5, eq. (5.9)):
#' variance of a transformed variable = (slope of the transform)$^2$ x variance.
#'
#' **What this cell does.** For NB counts with $\phi = 0.1$ at several means, it
#' compares the simulated variance of $\log_2(Y + c)$ with eq. (2.3) for
#' $c = 1$ and $c = 0.1$, and plots the variance against the mean.
#' **Output:** a table and a figure.

#+ logvar
phi <- 0.1
logvar <- data.frame()
for (mu in c(1, 5, 20, 100, 1000)) {
  y <- rpois(200000, rgamma(200000, shape = 1 / phi, scale = mu * phi))
  for (c_ in c(1, 0.1)) logvar <- rbind(logvar, data.frame(mean_mu = mu, pseudocount = c_,
    simulated_Var = var(log2(y + c_)), eq_2.3 = (mu + phi * mu^2) / ((mu + c_)^2 * log(2)^2)))
}
show_table(logvar)
show_plot("log_variance", function() {
  plot(NA, xlim = c(1, 1000), ylim = range(c(logvar$simulated_Var, logvar$eq_2.3)), log = "x",
       xlab = "mean count", ylab = "variance of log2(y + c)",
       main = "Low counts are noisy on the log scale; c controls how noisy")
  for (k in 1:2) {
    c_ <- c(1, 0.1)[k]; d_ <- logvar[logvar$pseudocount == c_, ]; col <- COL[c("blue", "red")][k]
    lines(d_$mean_mu, d_$simulated_Var, type = "b", pch = 19, col = col)
    lines(d_$mean_mu, d_$eq_2.3, type = "b", pch = 4, lty = 2, col = col)
  }
  abline(h = phi / log(2)^2, lty = 3)
  legend("topright", c("simulated, c = 1", "eq. (2.3), c = 1", "simulated, c = 0.1", "eq. (2.3), c = 0.1"),
         col = COL[c("blue", "blue", "red", "red")], lty = c(1, 2, 1, 2), pch = c(19, 4, 19, 4), bty = "n", cex = 0.8)
})

#' **What you see.** At high counts both agree and settle at the biological floor
#' $\phi/(\ln 2)^2$. At low counts the delta method breaks down (it assumes the
#' transform is nearly straight over the spread of the data), and the variance
#' depends strongly on $c$: a small $c$ spreads zeros far below the ones. The
#' choice of $c$ is a modelling decision, which is one reason count models
#' (Topic 20) are preferred for testing.
#'
#' ## 4. Beta values and M-values
#'
#' A methylation beta value $\beta$ (fraction methylated) is bounded in $(0, 1)$;
#' its variance shrinks near 0 and 1. The M-value spreads the ends (eq. (2.4)):
#'
#' $$M = \log_2\!\left(\frac{\beta}{1-\beta}\right)$$
#'
#' where $\beta/(1-\beta)$ is the odds of a methylated copy.
#'
#' **What this cell does.** Simulates 3,000 [CpGs](../../../glossary.md#cpg) with the same noise on the M
#' scale, and plots the SD across 6 samples against the mean on each scale.
#' **Output:** a figure.

#+ betam
mM <- runif(3000, -6, 6)
M <- mM + matrix(rnorm(3000 * 6, 0, 0.6), ncol = 6)
B <- 2^M / (1 + 2^M)
show_plot("beta_vs_m", function() {
  par(mfrow = c(1, 2))
  plot(rowMeans(B), apply(B, 1, sd), pch = 16, cex = 0.3, col = adjustcolor(COL["red"], 0.4),
       xlab = "mean beta", ylab = "SD across samples", main = "beta: spread depends on the mean")
  plot(rowMeans(M), apply(M, 1, sd), pch = 16, cex = 0.3, col = adjustcolor(COL["blue"], 0.4),
       xlab = "mean M", ylab = "SD across samples", main = "M: roughly constant spread")
}, width = 11, height = 3.6)

#' **What you see.** On the beta scale the SD is a hump; on the M scale it is
#' flat. Linear models assume a constant variance, so **model on M, report on
#' beta** (Topic 23).
#'
#' ## 5. arcsinh for cytometry
#'
#' Cytometry intensities can be negative after compensation, so $\log$ fails.
#' The arcsinh is linear near 0 and logarithmic far out (eq. (2.5)):
#'
#' $$y \mapsto \operatorname{arcsinh}\!\left(\frac{y}{c}\right) = \ln\!\left(\frac{y}{c} + \sqrt{\frac{y^2}{c^2} + 1}\right)$$
#'
#' where $c$ is the cofactor (5 for mass cytometry, 150 for flow).
#'
#' **What this cell does.** Simulates a negative and a positive population of
#' cells and plots the raw values and their arcsinh with cofactor 5 and 150.

#+ arcsinh
x <- c(rnorm(3000, 0, 20), rlnorm(3000, log(800), 0.5))
show_plot("arcsinh", function() {
  par(mfrow = c(1, 3))
  hist(x, breaks = 80, col = "grey60", border = NA, main = "raw intensity", xlab = "")
  hist(asinh(x / 5), breaks = 80, col = COL["purple"], border = NA, main = "arcsinh(x / 5)", xlab = "")
  hist(asinh(x / 150), breaks = 80, col = COL["orange"], border = NA, main = "arcsinh(x / 150)", xlab = "")
}, width = 12, height = 3.4)

#' **What you see.** Raw: the negative population is squashed against 0. After
#' arcsinh the two populations separate; the cofactor sets how much of the
#' low-intensity noise is stretched out, which changes the gates you would draw.
#'
#' ## 6. Compositional closure
#'
#' If only relative abundances are observed, each sample's shares add to 1 (eqs.
#' (2.6)-(2.7)):
#'
#' $$\sum_{d=1}^{D} x_d = 1, \qquad \sum_{d=1}^{D}\operatorname{Cov}(x_c, x_d) = 0 \ \text{ for every } c$$
#'
#' where $x_d$ is the share of part $d$ (a taxon, a cell type) and $D$ the number
#' of parts. Since $\operatorname{Cov}(x_c, x_c)$ is a positive variance, the
#' other [covariances](../../../glossary.md#covariance) of part $c$ must sum to a negative number: negative
#' [correlations](../../../glossary.md#correlation) are manufactured by arithmetic.
#'
#' **What this cell does.** Simulates 5 cell types with *independent* absolute
#' counts, converts them to shares, and compares the correlation matrices.
#' **Output:** a two-panel heatmap.
#'
#' **New code.**
#'
#' | Python | R | Meaning |
#' |---|---|---|
#' | `A / A.sum(axis=1, keepdims=True)` | `A / rowSums(A)` | divide each row by its total |
#' | `np.corrcoef(A.T)` | `cor(A)` | correlations between columns |

#+ closure
A <- sapply(c(100, 80, 60, 40, 20), function(m) rlnorm(500, log(m), 0.5))
P <- A / rowSums(A)
show_plot("closure", function() {
  par(mfrow = c(1, 2))
  for (k in 1:2) {
    r <- cor(list(A, P)[[k]])
    image(1:5, 1:5, r, zlim = c(-1, 1), col = colorRampPalette(c(COL["blue"], "white", COL["red"]))(50),
          main = c("absolute counts", "shares (closed)")[k], xlab = "", ylab = "")
    text(rep(1:5, 5), rep(1:5, each = 5), sprintf("%.2f", r), cex = 0.7)
  }
}, width = 9, height = 4)
cat("covariances of type 1 with every type (sum):", round(sum(cov(P)[1, ]), 6), "\n")

#' **What you see.** Independent counts give correlations near 0; the same data
#' as shares show negative correlations everywhere, and the covariances of each
#' part sum to 0 exactly. Correlation networks on relative abundances are
#' therefore misleading (Topics 10 and 26).
#'
#' # Problems
#'
#' ## Problem 1: Match by name, not by position
#'
#' The sample table below arrived sorted by batch:
#'
#' **What this cell does.** Sorts the sample table by batch **without**
#' reordering the assay columns: the silent mistake this section is about.
#' **Output:** the re-sorted table; compare its sample order with the assay's
#' column order.

#+ problem1_setup
C_bad <- C[order(C$batch), ]
print(C_bad)

#' **Your task.** Re-order `C_bad` to match the columns of `Y` and verify the
#' contract.
#'
#' **Hint.** Select rows by the names in `colnames(Y)`.
#'
#' **What you should see.** `True` / `TRUE`, and S2 labelled ctrl again.

#+ problem1
exercise({
  C_fixed <- C_bad[.___, ]
  cat("contract holds:", identical(colnames(Y), rownames(C_fixed)), "; S2 is", C_fixed["S2", "condition"], "\n")
})
## SOLUTION (uncomment to check)
# C_fixed <- C_bad[colnames(Y), ]
# cat("contract holds:", identical(colnames(Y), rownames(C_fixed)), "; S2 is", C_fixed["S2", "condition"], "\n")

#' **Explanation.** Indexing by names cannot be scrambled by sorting; indexing by
#' position can.
#'
#' ## Problem 2: What the pseudocount does to zeros
#'
#' **Your task.** For counts 0, 1, 2, 10, 100 compute $\log_2(y + c)$ for
#' $c = 1$ and $c = 0.01$, and the gap between the transformed 0 and 1.
#'
#' **What you should see.** With $c = 1$ the gap is 1; with $c = 0.01$ it is
#' about 6.7: a single read looks like a 100-fold change.

#+ problem2
exercise({
  y_ <- c(0, 1, 2, 10, 100)
  tab <- data.frame(count = y_, c_1 = log2(y_ + 1), c_0.01 = log2(y_ + .___))
  show_table(tab)
  cat("gap between 0 and 1:", tab$c_1[2] - tab$c_1[1], "vs", round(tab$c_0.01[2] - tab$c_0.01[.___], 2), "\n")
})
## SOLUTION (uncomment to check)
# y_ <- c(0, 1, 2, 10, 100)
# tab <- data.frame(count = y_, c_1 = log2(y_ + 1), c_0.01 = log2(y_ + 0.01))
# show_table(tab)
# cat("gap between 0 and 1:", tab$c_1[2] - tab$c_1[1], "vs", round(tab$c_0.01[2] - tab$c_0.01[1], 2), "\n")

#' **Explanation.** With a tiny pseudocount, zeros become extreme [outliers](../../../glossary.md#outlier) on the
#' log scale and dominate distances and [PCA](../../../glossary.md#principal-component-analysis) (Topic 17). Report $c$ and check that
#' conclusions survive changing it.
#'
#' ## What to take away
#'
#' 1. Keep assay, sample and feature tables aligned **by name** (eq. (2.1)).
#' 2. The support of a measurement suggests its model.
#' 3. $\log_2(y + c)$: low counts stay noisy and $c$ matters (eq. (2.3)).
#' 4. Model methylation on M, report on beta; use arcsinh for cytometry.
#' 5. Shares that sum to 1 manufacture negative correlations (eq. (2.7)).
#'
#' **Next:** [Module 03](03_exploratory_data_analysis.nb.html).
