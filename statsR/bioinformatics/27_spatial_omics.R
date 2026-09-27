#' ---
#' title: "Applied 27 - Spatial transcriptomics and spatial omics"
#' output: html_notebook
#' ---
#'

#' # Applied 27: Spatial transcriptomics and spatial omics
#'
#' **Curriculum link:** `stats.md` -> Topic 27, equations (27.1)-(27.5a)
#' ([Topic 27](../../../stats.md#topic-27-spatial-transcriptomics-and-spatial-omics))
#' **Core modules used:** 01 (replication), 07 ([permutation](../../../glossary.md#permutation-test)), 13 (offsets), 14 ([mixed models](../../../glossary.md#mixed-model))
#'
#' **Next:** [Applied 28b Survival biomarkers](28b_survival_biomarkers.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | 10x Visium: thousands of spots per section, one section per patient |
#' | **Assay** | spot x gene [UMI](../../../glossary.md#umi) counts plus (x, y) coordinates |
#' | **Key threats** | spatial autocorrelation, varying spot depth, **spots are not patients** |
#' | **Here** | 6 patients (3 per condition), a 30 x 30 spot grid each, a tumour domain |
#'
#' **The central trap.** A section has 900 spots but is one observation of one
#' patient. Condition effects must be tested across patients.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [Moran's I](../../../glossary.md#morans-i) and Geary's C, eq. (27.1)-(27.2) | a spatial weight matrix from coordinates |
#' | permutation tests for spatial pattern | shuffling values over fixed locations |
#' | spot-level versus patient-level testing ([pseudoreplication](../../../glossary.md#pseudoreplication)) | aggregating by section |
#' | the total-UMI [offset](../../../glossary.md#offset), eq. (27.4) | [Poisson](../../../glossary.md#poisson-distribution) [GLM](../../../glossary.md#generalised-linear-model) |
#' | neighbourhood choice | distance thresholds |
#'
#' **Where this fits.** Spatial data add coordinates: nearby spots are
#' correlated (the dependence of Module 10, now in space), and the donor-level
#' replication rule of Applied 21 applies to whole tissue sections.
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

course_setup("27_spatial_omics")
set.seed(27)

#' ## 1. Simulating tissue sections
#'
#' **What this cell does.** For each patient: a 30 x 30 grid of spots; a round
#' tumour domain placed slightly differently in each section; a total UMI per
#' spot that varies randomly and with a thickness gradient across the section.
#' Three genes: a **domain gene** (4-fold higher in tumour), a **random gene**
#' (no pattern), and a **patient gene** that varies between patients but not
#' with condition. **Output:** maps for one section.

#+ simulate
side <- 30; xy <- as.matrix(expand.grid(j = 0:(side - 1), i = 0:(side - 1))[, 2:1]); nsp <- nrow(xy)
section <- function(patient_eff = 0) {
  ctr <- 15 + rnorm(2, 0, 2); tumour <- sqrt(rowSums(sweep(xy, 2, ctr)^2)) < 9
  total <- exp(log(2000) + 0.4 * rnorm(nsp) + 0.6 * xy[, 1] / side)
  lam <- function(base, eff) total * base * exp(eff) * rgamma(nsp, 10, 10)
  list(tumour = tumour, total = total,
       genes = list("domain gene" = rpois(nsp, lam(1e-3, log(4) * tumour)), "random gene" = rpois(nsp, lam(1e-3, 0)),
                    "patient gene" = rpois(nsp, lam(1e-3, patient_eff))))
}
s0 <- section()
smap <- function(v, title) image(matrix(v, side, side), col = hcl.colors(50, "viridis"), axes = FALSE, main = title, cex.main = 0.9)
show_plot("section_maps", function() {
  par(mfrow = c(1, 4), mar = c(1, 1, 3, 1))
  smap(as.numeric(s0$tumour), "tumour domain (truth)"); smap(s0$total, "total UMI per spot")
  smap(s0$genes[["domain gene"]] / s0$total, "domain gene / total"); smap(s0$genes[["random gene"]] / s0$total, "random gene / total")
}, width = 12, height = 3.4)

#' **What you see.** The domain gene (divided by total UMI) outlines the
#' tumour; the random gene is speckled. Total UMI has its own gradient, which is
#' why raw counts must be scaled (section 5).
#'
#' ## 2. Spatial autocorrelation: Moran's I and Geary's C
#'
#' With spatial weights $w_{ij}$ (here 1 for spots within distance 1.5, i.e.
#' the 8 surrounding spots, else 0) and $W = \sum_{i\ne j}w_{ij}$ (eq. (27.1)):
#'
#' $$I = \frac{n}{W}\cdot\frac{\sum_i\sum_j w_{ij}(x_i-\bar x)(x_j-\bar x)}{\sum_i(x_i-\bar x)^2},\qquad \mathbb E_0[I] = -\frac{1}{n-1}$$
#'
#' where $x_i$ is the value at spot $i$ and $n$ the number of spots; $I$ is a
#' spatially weighted [correlation](../../../glossary.md#correlation). Geary's C (eq. (27.2)),
#' $C = \frac{(n-1)\sum_i\sum_j w_{ij}(x_i-x_j)^2}{2W\sum_i(x_i-\bar x)^2}$, is 1
#' under no pattern and below 1 when neighbours are similar.
#'
#' **What this cell does.** Builds the weight matrix and computes both
#' statistics for the two genes. **Output:** a table.

#+ moran
dist <- as.matrix(dist(xy))
weights <- function(r) (dist <= r & dist > 0) * 1
Wm <- weights(1.5)
moran <- function(x, W) { d <- x - mean(x); length(x) / sum(W) * drop(d %*% W %*% d) / sum(d^2) }            # (27.1)
geary <- function(x, W) { d <- x - mean(x); (length(x) - 1) * sum(W * outer(x, x, "-")^2) / (2 * sum(W) * sum(d^2)) }   # (27.2)
expr <- lapply(s0$genes[c("domain gene", "random gene")], function(v) log1p(v / s0$total * 1e4))
show_table(t(sapply(expr, function(v) c("Moran's I" = moran(v, Wm), "Geary's C" = geary(v, Wm)))))
cat(sprintf("expected I under no pattern: %.5f\n", -1 / (nsp - 1)))

#' **What you see.** The domain gene has a clearly positive $I$ and $C$ below 1;
#' the random gene sits near the null values ($I \approx -0.001$, $C \approx 1$).
#'

#' **What this cell does.** Draws a Moran [scatter plot](../../../glossary.md#scatter-plot) for each gene: each
#' spot's standardised value against the average of its neighbours. The slope
#' of this cloud is essentially Moran's I. **Output:** a two-panel figure.

#+ fig_moran_scatter
show_plot("moran_scatter", function() {
  par(mfrow = c(1, 2))
  for (k in names(expr)) { v <- expr[[k]]; z <- (v - mean(v)) / sd(v); lag <- drop(Wm %*% z) / rowSums(Wm)
    b <- coef(lm(lag ~ z))[2]
    plot(z, lag, pch = 19, cex = 0.3, col = adjustcolor(COL["blue"], 0.5), xlab = "spot value (standardised)", ylab = "mean of neighbours",
         main = sprintf("%s: slope %.2f", k, b)); abline(0, b, col = COL["red"], lwd = 2) }
}, width = 10, height = 4)

#' **What you see.** For the domain gene, high spots sit next to high spots (a
#' clear upward slope); for the random gene the neighbours' average does not
#' depend on the spot's own value (slope near 0).
#'
#' ## 3. Is the pattern real? A permutation test
#'
#' The normal approximation for $I$ is poor on irregular tissue, so shuffle the
#' values over the fixed spot locations: this keeps the geometry and the value
#' distribution and destroys only the spatial arrangement.
#'
#' **What this cell does.** 999 permutations per gene; plots the null
#' distributions with the observed values. **Output:** a figure.

#+ permutation
show_plot("moran_permutation", function() {
  par(mfrow = c(1, 2))
  for (k in names(expr)) {
    v <- expr[[k]]; null <- replicate(999, moran(sample(v), Wm)); obs <- moran(v, Wm)
    hist(null, 30, col = COL["grey"], border = "white", xlim = range(c(null, obs)), xlab = "Moran's I", ylab = "permutations",
         main = sprintf("%s: I = %.3f, permutation p = %.3f", k, obs, (1 + sum(null >= obs)) / 1000), cex.main = 0.9)
    abline(v = obs, col = COL["red"], lwd = 2)
  }
}, width = 10, height = 3.6)

#' **What you see.** The domain gene's $I$ lies far beyond every permuted value;
#' the random gene's sits inside the null distribution.
#'
#' ## 4. The trap: testing a condition across spots
#'
#' **What this cell does.** 200 simulated studies of 3 control and 3 treated
#' patients with **no** condition effect, but with patient-to-patient variation
#' (SD 0.4 on the log scale) in the "patient gene". Each study is tested two
#' ways: a [t-test](../../../glossary.md#t-test) on all 5,400 spots (spots as replicates) and a t-test on the
#' 6 section means (patients as replicates). **Output:** a figure of the false
#' positive rates.

#+ trap
one_study <- function() {
  secs <- lapply(1:6, function(pt_) { s <- section(rnorm(1, 0, 0.4)); log1p(s$genes[["patient gene"]] / s$total * 1e4) })
  cond_ <- 1:6 >= 4; means <- sapply(secs, mean)
  c(t.test(unlist(secs[cond_]), unlist(secs[!cond_]), var.equal = TRUE)$p.value, t.test(means[cond_], means[!cond_], var.equal = TRUE)$p.value)
}
pp <- t(replicate(200, one_study()))
fpr <- c("spots as replicates\n(5,400 spots)" = mean(pp[, 1] < 0.05), "patients as replicates\n(6 section means)" = mean(pp[, 2] < 0.05))
show_plot("spot_vs_patient", function() {
  barplot(fpr, col = COL[c("red", "blue")], ylim = c(0, 1), ylab = "false positive rate (no condition effect)",
          main = "A section is one observation of one patient", padj = 0.5)
  abline(h = 0.05, lty = 2)
}, width = 6.5, height = 3.8)

#' **What you see.** Treating spots as replicates declares a condition effect
#' in most studies, because patient differences are mistaken for condition
#' differences. With patients as the unit the rate is about 5%. Aggregate to the
#' section ([pseudobulk](../../../glossary.md#pseudobulk), Applied 21) or use a mixed model with patient as a random
#' effect.
#'
#' ## 5. Counts stay counts: the total-UMI offset
#'
#' Eq. (27.4): $\log\mathbb E[Y_{gs}] = \log(\text{total}_s) + f_g(\text{location}_s)$,
#' where $Y_{gs}$ is gene $g$'s count in spot $s$ and $f_g$ its spatial pattern
#' (here: a tumour/stroma indicator). Without the offset, spots with more total
#' UMI look like higher expression.
#'
#' **What this cell does.** Fits a Poisson GLM of the domain gene (and the
#' random gene) on the tumour indicator and on the $x$ coordinate, with and
#' without the offset. The true tumour effect is $\log 4 = 1.39$; the random gene
#' has no $x$ trend. **Output:** a table.

#+ offset
tum_x <- as.numeric(s0$tumour); x_c <- xy[, 1] / side
rows <- do.call(rbind, lapply(c("domain gene", "random gene"), function(k) {
  y <- s0$genes[[k]]
  f0 <- glm(y ~ tum_x + x_c, family = quasipoisson); f1 <- glm(y ~ tum_x + x_c + offset(log(s0$total)), family = quasipoisson)
  data.frame(model = paste(k, c("no offset", "offset log(total)"), sep = ", "), tumour_effect = c(coef(f0)[2], coef(f1)[2]),
             x_trend = c(coef(f0)[3], coef(f1)[3]))
}))
show_table(rows)

#' **What you see.** Without the offset both genes show a spurious $x$ trend
#' (about 0.6, the thickness gradient in total UMI). With the offset the trend
#' disappears and the tumour effect is close to 1.39.
#'

#' **What this cell does.** Plots the random gene's raw count against each
#' spot's total UMI, and its count divided by the total against the total.
#' **Output:** a two-panel figure.

#+ fig_counts_vs_total
yr <- s0$genes[["random gene"]]
show_plot("counts_vs_total", function() {
  par(mfrow = c(1, 2))
  plot(s0$total, yr, pch = 19, cex = 0.3, col = COL["grey"], xlab = "total UMI per spot", ylab = "raw count", main = "Raw counts follow depth")
  plot(s0$total, yr / s0$total * 1e3, pch = 19, cex = 0.3, col = COL["blue"], xlab = "total UMI per spot", ylab = "count per 1,000 UMI",
       main = "Scaled by depth: flat")
}, width = 10, height = 3.8)

#' **What you see.** A gene with no biology still rises with depth in raw
#' counts, so anything correlated with depth (here the x gradient) looks like
#' an effect. With the total as an offset the model compares like with like.
#'
#' ## 6. The neighbourhood graph is a choice
#'
#' **What this cell does.** Recomputes Moran's I of the domain gene for
#' neighbourhood radii from 1 (4 neighbours) to 5 spots. **Output:** a figure.

#+ neighbourhood
radii <- c(1, 1.5, 2, 3, 4, 5)
Is <- sapply(radii, function(r) moran(expr[["domain gene"]], weights(r)))
show_plot("neighbourhood", function() {
  plot(radii, Is, type = "o", pch = 19, col = COL["blue"], xlab = "neighbourhood radius (spot spacings)", ylab = "Moran's I",
       main = "The same gene, different graphs, different I")
}, width = 6, height = 3.6)

#' **What you see.** $I$ changes with the graph: small radii pick up
#' spot-to-spot noise, large radii average across the domain boundary. Choose
#' the graph before looking at results and report its sensitivity.
#'
#' # Problems
#'
#' ## Problem 1: The null value of Moran's I
#'
#' **Your task.** Compute $\mathbb E_0[I] = -1/(n-1)$ for $n = 900$ and
#' $n = 10$.
#'
#' **What you should see.** $-0.00111$ and $-0.111$: not 0, which matters for
#' small $n$.

#+ problem1
exercise({
  for (n1 in c(900, 10)) cat(sprintf("n = %d: E0[I] = %.5f\n", n1, -1 / (n1 - .___)))
})
## SOLUTION (uncomment to check)
# for (n1 in c(900, 10)) cat(sprintf("n = %d: E0[I] = %.5f\n", n1, -1 / (n1 - 1)))

#' **Explanation.** Compare observed $I$ with this value (or with the
#' permutation distribution), not with 0.
#'
#' ## Problem 2: Moran's I by hand
#'
#' **Your task.** Four spots in a line have values 1, 2, 3, 4; neighbours are
#' adjacent spots ($w = 1$ both ways). Compute $I$ with eq. (27.1) and check
#' with `moran`.
#'
#' **What you should see.** $I = 0.333$.

#+ problem2
exercise({
  x2 <- c(1, 2, 3, 4); W2 <- matrix(0, 4, 4)
  for (i in 1:3) { W2[i, i + 1] <- 1; W2[i + 1, i] <- 1 }
  d2 <- x2 - mean(x2)
  I2 <- length(x2) / sum(W2) * drop(d2 %*% W2 %*% d2) / sum(d2 * .___)
  check(I2, moran(x2, W2), what = "Moran's I")
})
## SOLUTION (uncomment to check)
# x2 <- c(1, 2, 3, 4); W2 <- matrix(0, 4, 4)
# for (i in 1:3) { W2[i, i + 1] <- 1; W2[i + 1, i] <- 1 }
# d2 <- x2 - mean(x2)
# I2 <- length(x2) / sum(W2) * drop(d2 %*% W2 %*% d2) / sum(d2 * d2)
# check(I2, moran(x2, W2), what = "Moran's I")

#' **Explanation.** $n/W = 4/6$, cross-products 2.5, squared deviations 5: a
#' smooth gradient gives positive autocorrelation.
#'
#' ## Problem 3: What is n?
#'
#' **Your task.** A study has 3 control and 3 treated patients, one section
#' each with 900 spots. How many [degrees of freedom](../../../glossary.md#degrees-of-freedom) does the patient-level
#' two-sample t-test have, compared with a spot-level test?
#'
#' **What you should see.** 4 versus 5,398.

#+ problem3
exercise({
  patients <- 6; spots <- 900
  cat(sprintf("patient level: df = %d;  spot level: df = %d\n", patients - .___, patients * spots - 2))
})
## SOLUTION (uncomment to check)
# patients <- 6; spots <- 900
# cat(sprintf("patient level: df = %d;  spot level: df = %d\n", patients - 2, patients * spots - 2))

#' **Explanation.** The spot-level test claims a thousand times more
#' information than the study has about the condition.
#'
#' ## What to take away
#'
#' 1. Measure spatial pattern with Moran's I or Geary's C against the correct
#'    null, assessed by permutation.
#' 2. Condition effects are tested across patients, not spots.
#' 3. Keep counts as counts with a total-UMI offset.
#' 4. The neighbourhood graph and [deconvolution](../../../glossary.md#deconvolution) are choices with uncertainty:
#'    report sensitivity.
#'
#' **Next:** [Applied 28b](28b_survival_biomarkers.nb.html).
