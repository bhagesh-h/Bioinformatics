#' ---
#' title: "Applied 27 - Spatial omics: when neighbours are alike"
#' output: html_notebook
#' ---
#'

#' # Applied 27: Spatial omics: when neighbours are alike
#'
#' **Curriculum link:** Topic 27, equations (27.1)-(27.5a)
#' ([Topic 27](../../../docs/topics/topic-27-spatial-transcriptomics-and-spatial-omics.md))
#' **Core modules used:** 01 (what is a replicate?), 07 ([permutation tests](../../../docs/terms/permutation-test.md)), 08 (many tests), 13 ([offsets](../../../docs/terms/offset.md)).
#'
#' **Reading order:** step 63 of 74, about 75 minutes.
#' **Next:** [Applied 29 Functional enrichment and pathway statistics](29_gene_set_enrichment.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 21 we took the tissue apart and measured single cells. We learned: cells are not patients. But we lost the information where each cell was.
#'
#' Stahl et al. (2016) put a thin slice of tissue on a glass with thousands of small spots. Each spot catches the RNA above it and remembers its place. So we get a count table *and* a map. Maynard et al. (2021) used this on the human brain and found genes that mark its six layers.
#'
#' The map brings new questions: Does a gene have a pattern? Which cells live together? And it brings an old problem in a new form: neighbouring spots are alike, so they are not independent.
#'
#' Our example: slices of a tumour, each with 30 x 30 = 900 spots.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | [Moran's I](../../../docs/terms/morans-i.md), eq. (27.1): are neighbours alike? | a matrix of neighbours |
#' | is a pattern real? | shuffling the places |
#' | total reads per spot: noise or biology? eq. (27.4) | dividing by the total |
#' | 900 spots are not 900 independent values | shifting a whole map |
#' | what cells are in a spot? eq. (27.5) | a mixture fitted by [maximum likelihood](../../../docs/terms/likelihood-and-maximum-likelihood.md) |
#' | which cells live together? eq. (27.5a) | counting pairs, shuffling labels |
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

course$setup("27_spatial_omics")
set.seed(27)

#' ## 1. One slice, four maps
#'
#' We build one slice. The tumour is a round area. Tumour spots have more RNA than the rest, and the slice becomes thicker from top to bottom, so the **total** number of reads differs a lot between spots. The *marker gene* is 3 times higher in the tumour. The *plain gene* is the same everywhere.
#'

#+ four_maps
side <- 30
place <- cbind(row = rep(0:(side - 1), each = side), column = rep(0:(side - 1), side))
spots <- nrow(place)
from_centre <- sqrt(rowSums((place - 15)^2))
tumour <- from_centre < 8

# Counts for each spot (rows) and gene (columns); the extra gamma noise makes them negative binomial.
draw_genes <- function(rate) {
  matrix(stats::rpois(length(rate), total * rate * stats::rgamma(length(rate), 10, 10)), nrow(rate))
}

total <- 1500 * exp(0.3 * stats::rnorm(spots) + 0.7 * tumour + 0.8 * place[, "row"] / side)
two <- draw_genes(0.002 * cbind(ifelse(tumour, 3, 1), rep(1, spots)))
marker <- two[, 1]
plain <- two[, 2]

draw_map <- function(values, title) {
  picture <- matrix(values, side, byrow = TRUE)
  graphics::image(t(picture[side:1, ]), col = grDevices::hcl.colors(64, "viridis"), main = title, axes = FALSE, asp = 1, useRaster = TRUE)
}

course$show_plot("four_maps", function() {
  graphics::par(mfrow = c(1, 4), mar = c(1, 1, 3, 1))
  draw_map(total, "total reads")
  draw_map(marker / total, "marker gene / total")
  draw_map(plain, "plain gene, raw counts")
  draw_map(plain / total, "plain gene / total")
}, width = 14, height = 3.8)

#' **What you see.** The marker gene shows the tumour. The raw counts of the plain gene *also* show the tumour, although this gene is the same everywhere. It only follows the total. After dividing by the total the pattern is gone.
#'

#' ## 2. Are neighbours alike?
#'
#' Our eye sees patterns everywhere, so we need a number. **Moran's I** asks: if a spot is above the average, are its neighbours above the average too? (eq. (27.1))
#'
#' $$I = \frac{n}{W}\cdot\frac{\sum_i\sum_j w_{ij}(x_i-\bar x)(x_j-\bar x)}{\sum_i(x_i-\bar x)^2}$$
#'
#' where $x_i$ is the value in spot $i$, $\bar x$ the average, $n$ the number of spots, $w_{ij} = 1$ if the spots $i$ and $j$ are neighbours and 0 if not, and $W$ is the sum of all $w_{ij}$. It works like a [correlation](../../../docs/terms/correlation.md) between a spot and its neighbours: near 1 for smooth maps, near 0 without a pattern, below 0 if neighbours are opposites.
#'

#' ### Example 1: Moran's I by hand
#'
#' **Goal.** Four spots stand in a line. Compute $I$ for the values 1, 2, 3, 4 and for 1, 4, 1, 4.
#'

#+ example_1
# Moran's I (eq. (27.1)) for each column of `values`.
moran <- function(values, neighbours) {
  d <- sweep(as.matrix(values), 2, colMeans(as.matrix(values)))
  nrow(d) / sum(neighbours) * colSums(d * as.matrix(neighbours %*% d)) / colSums(d^2)
}

line <- 1 * (abs(outer(1:4, 1:4, "-")) == 1)
print(line)
for (values in list(c(1, 2, 3, 4), c(1, 4, 1, 4))) cat(values, " I =", round(moran(values, line), 2), "\n")

#' **What you see.** 0.33 for the smooth line and $-1$ for the line that jumps.
#'
#' **Why.** In the first line the distances from the average 2.5 are $-1.5, -0.5, 0.5, 1.5$. The products of neighbours are $0.75, -0.25, 0.75$, together 1.25. Each pair counts twice, so 2.5. The sum of squares is 5. So $I = \frac{4}{6}\cdot\frac{2.5}{5} = 0.33$.
#'

#+ moran_maps
distance <- as.matrix(stats::dist(place))
neighbours <- Matrix::Matrix(1 * (distance > 0 & distance < 1.5), sparse = TRUE)         # the 8 spots around each spot

maps <- cbind("total reads" = log(total), "marker gene, raw" = log1p(marker), "plain gene, raw" = log1p(plain), "marker gene / total" = log1p(1000 * marker / total), "plain gene / total" = log1p(1000 * plain / total))
print(as.matrix(round(moran(maps, neighbours), 2)))

#' **What you see.** The numbers agree with our eyes. The plain gene has a clear pattern in the raw counts and none after dividing.
#'
#' **But be careful.** The total itself has a strong pattern. It is not only noise: tumour spots really have more RNA. Bhuva et al. (2024) showed that the total is linked to the structure of the tissue, and that dividing by it makes it harder to find the areas of a tissue. So ask what you want to know:
#'
#' - Is this gene a larger *part* of the RNA here? Then use the total, as an offset (eq. (27.4)): $\ \log \mathbb{E}[Y_{gs}] = \log(\text{total}_s) + f_g(\text{place}_s)$, where $Y_{gs}$ is the count of gene $g$ in spot $s$ and $f_g$ its pattern.
#' - Where are the areas of this tissue? Then the total is part of the answer. Look at it, and do not remove it blindly.
#'

#' ## 3. Which genes have a real pattern?
#'
#' Without any pattern, Moran's I is not exactly 0 but scatters around $-1/(n-1)$. How much? We shuffle the values over the places. This keeps the tissue and the values, and destroys only the pattern (Module 7).
#'
#' We test 300 genes. 240 have no pattern. 60 have one: 20 follow the tumour, 20 follow a gradient, 20 are high only in one small patch. Some patterns are strong, some weak.
#'

#+ genes_with_pattern
kind <- rep(c("no pattern", "tumour", "gradient", "small patch"), c(240, 20, 20, 20))
shapes <- cbind("no pattern" = 0, "tumour" = tumour - mean(tumour), "gradient" = place[, "column"] / side - 0.5, "small patch" = sqrt((place[, "row"] - 6)^2 + (place[, "column"] - 23)^2) < 3)
strength <- stats::runif(300, 0.2, 1.5)
rate <- 0.001 * exp(sweep(shapes[, kind], 2, strength, "*"))
genes <- log1p(1000 * draw_genes(rate) / total)

observed <- moran(genes, neighbours)
shuffled <- replicate(499, moran(genes[sample(spots), ], neighbours))
p <- (1 + rowSums(shuffled >= observed)) / 500
found <- stats::p.adjust(p, "BH") < 0.05
print(cbind(found = tapply(found, kind, sum), genes = tapply(found, kind, length))[colnames(shapes), ])

course$show_plot("genes_with_pattern", function() {
  x <- match(kind, colnames(shapes)) + stats::runif(300, -0.2, 0.2)
  graphics::plot(x, observed, pch = 19, cex = 0.7, col = plots$PALETTE[ifelse(found, "red", "grey")], xaxt = "n", xlab = "", ylab = "Moran's I")
  graphics::axis(1, at = 1:4, labels = colnames(shapes))
  graphics::legend("topleft", bty = "n", pch = 19, col = plots$PALETTE[c("grey", "red")], legend = c("not found", "found"))
}, width = 8.5, height = 4)

#' **What you see.** Nearly all genes that follow the tumour are found. The other two patterns are harder, above all the small patch: only a few spots carry the signal. Weak patterns stay hidden. Of the 240 genes without a pattern only one or two are called.
#'
#' **Special methods.** SpatialDE (Svensson et al. 2018), SPARK (Sun et al. 2020) and nnSVG (Weber et al. 2023) use a model: the [variance](../../../docs/terms/variance.md) of a gene has a part that is smooth in space and a part that is not (eq. (27.3)). Li et al. (2025) compared 14 methods on 96 datasets. SPARK-X (Zhu et al. 2021) was the best, and the simple
#' Moran's I did well too. But the [p-values](../../../docs/terms/p-value.md) of most methods were not correct. So use such lists as a ranking, and check the top genes on the map.
#'

#' ### Example 2: What counts as a neighbour?
#'
#' **Goal.** Compute Moran's I of one tumour gene and one patch gene with small and large neighbourhoods.
#'

#+ example_2
strong <- sapply(c("tumour", "small patch"), function(name) which(kind == name)[which.max(strength[kind == name])])
radii <- c(1.1, 1.5, 3, 5, 8)
sizes <- t(sapply(radii, function(r) moran(genes[, strong], distance > 0 & distance < r)))
dimnames(sizes) <- list(paste("radius", radii), c("tumour gene", "patch gene"))
print(round(sizes, 2))

#' **What you see.** $I$ falls when the neighbourhood becomes larger, and the patch gene loses nearly everything.
#'
#' **Why.** With a large radius we compare spots from inside and outside of the area. So choose the neighbourhood before you see the results, fit it to the size of the pattern you look for, and report it.
#'

#' ## 4. 900 spots are not 900 independent values
#'
#' Two genes have smooth maps. Are they related? The usual test for a correlation (Module 10) assumes independent values. We make pairs of smooth maps that have *nothing* to do with each other, and test them.
#'
#' A better test keeps both maps smooth: take map B, **shift** it as a whole over the slice in all possible ways, and see how strong the correlation becomes by chance. (What leaves on one side comes back on the other side. Our maps are made so that this fits; in real tissue, with its edges, it is only approximate.)
#'

#+ two_smooth_maps
row <- place[, "row"]
column <- place[, "column"]
around <- function(a) {
  gap <- abs(outer(a, a, "-"))
  pmin(gap, side - gap)
}
smooth <- exp(-(around(row)^2 + around(column)^2) / (2 * 3^2))                           # weights that fall with the distance
shifts <- (outer(row, row, "+") %% side) * side + outer(column, column, "+") %% side + 1

two_maps <- function() scale(smooth %*% matrix(stats::rnorm(2 * spots), spots))

both_tests <- function() {
  pair <- two_maps()
  r <- drop(matrix(pair[shifts, 2], spots) %*% pair[, 1]) / (spots - 1)                  # the first shift is "no shift"
  c(usual = stats::cor.test(pair[, 1], pair[, 2])$p.value < 0.05, shift = mean(abs(r) >= abs(r[1]) - 1e-12) < 0.05)
}

alarms <- rowMeans(replicate(300, both_tests()))
cat(sprintf("false alarms: usual test %.2f, shift test %.2f\n", alarms[["usual"]], alarms[["shift"]]))
pairs <- replicate(40, two_maps(), simplify = FALSE)
pair <- pairs[[which.max(sapply(pairs, function(pair) abs(stats::cor(pair)[1, 2])))]]
cat(sprintf("most extreme of 40 pairs: r = %.2f, usual p-value %.0e\n", stats::cor(pair)[1, 2], stats::cor.test(pair[, 1], pair[, 2])$p.value))

course$show_plot("two_smooth_maps", function() {
  graphics::par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
  draw_map(pair[, 1], "map A")
  draw_map(pair[, 2], "map B, made without A")
}, width = 7.5, height = 3.8)

#' **What you see.** The usual test sees a relation in 8 of 10 pairs, although there is none. The shift test is wrong in only 6%. The two maps in the figure have nothing to do with each other, and still the usual p-value is smaller than $10^{-40}$.
#'
#' **Why.** A smooth map has only a few hills and valleys. Two such maps often fit by chance. The number of independent pieces of information is closer to the number of hills than to the number of spots. Viladomat et al. (2014) describe a test for real maps that also keeps the smoothness.
#'

#' ## 5. One slice is one patient
#'
#' Now we compare two groups: 3 treated and 3 untreated patients, one slice each. There is no effect of the treatment, but patients differ, as always. We test once with all 5,400 spots, and once with one average per patient.
#'

#+ two_groups
two_groups <- function() {
  level <- stats::rnorm(6, 0, 0.4)                                                       # each patient has an own level
  values <- matrix(level + stats::rnorm(6 * spots, 0, 0.8), 6)
  averages <- rowMeans(values)
  c(spots = stats::t.test(values[1:3, ], values[4:6, ], var.equal = TRUE)$p.value < 0.05, patients = stats::t.test(averages[1:3], averages[4:6], var.equal = TRUE)$p.value < 0.05)
}

wrong <- rowMeans(replicate(1000, two_groups()))
cat(sprintf("false alarms: spots as replicates %.2f, patients as replicates %.2f\n", wrong[["spots"]], wrong[["patients"]]))

#' **What you see.** With spots as replicates, nearly 9 of 10 studies find an effect that does not exist. With patients it is about 5%.
#'
#' This is the same error as in Module 21. Squair et al. (2021) showed it for single cells: methods that ignore the differences between patients find hundreds of genes where nothing happens. More spots make the map finer. They do not make the study larger. For differences between groups of patients there are methods such as
#' C-SIDE (Cable et al. 2022a), which can use several slices.
#'

#' ## 6. Which cells are in a spot?
#'
#' A spot often covers several cells. So its counts are a **mixture** (eq. (27.5)):
#'
#' $$\mathbb{E}[y_{sg}] = \text{total}_s \sum_c w_{sc}\,\theta_{cg}, \qquad w_{sc} \ge 0, \quad \sum_c w_{sc} = 1$$
#'
#' where $y_{sg}$ is the count of gene $g$ in spot $s$, $\theta_{cg}$ is the share of gene $g$ in the RNA of cell type $c$ (known from single-cell data), and $w_{sc}$ is what we want: the part of cell type $c$ in spot $s$. Finding $w$ is called **[deconvolution](../../../docs/terms/deconvolution.md)**.
#'

#' ### Example 3: A mixture by hand
#'
#' **Goal.** Gene A makes up 10% of the RNA in tumour cells and 2% in immune cells. In a spot it makes up 4%. How large is the tumour part?
#'

#+ example_3
cat(sprintf("tumour part: %.0f%%\n", 100 * (0.04 - 0.02) / (0.10 - 0.02)))

#' **What you see.** 25%.
#'
#' **Why.** $0.10\,w + 0.02\,(1 - w) = 0.04$ gives $w = 0.02/0.08$. With many genes we have many such equations, all with noise. We look for the $w$ that makes the counts most likely (Module 28a). The next cell does this step by step: give each read to the cell types that could have made it, compute new parts, repeat.
#'

#+ unmixed
types <- c("tumour", "normal", "immune")
profile <- matrix(stats::rgamma(3 * 60, 0.5), 3)
profile <- profile / rowSums(profile)                                                    # 3 cell types x 60 genes
weight <- cbind(ifelse(tumour, 0.8, 0.05), 0.3, ifelse(abs(from_centre - 9) < 2, 0.8, 0.05))
weight <- weight / rowSums(weight)                                                       # the immune cells sit around the tumour

# Most likely part of each cell type in each spot.
unmix <- function(counts, profile, rounds = 300) {
  w <- matrix(1 / nrow(profile), nrow(counts), nrow(profile))
  for (round in seq_len(rounds)) {
    w <- w * ((counts / (w %*% profile)) %*% t(profile))
    w <- w / rowSums(w)
  }
  w
}

mixture <- weight %*% profile
estimates <- lapply(c("1000" = 1000, "50" = 50), function(reads) {
  counts <- t(apply(mixture, 1, function(mix) stats::rmultinom(1, reads, mix)))
  estimate <- unmix(counts, profile)
  cat(sprintf("%d reads per spot: average error of the immune part %.2f\n", as.integer(reads), mean(abs(estimate - weight)[, 3])))
  estimate
})

course$show_plot("unmixed", function() {
  graphics::par(mfrow = c(1, 3), mar = c(1, 1, 3, 1))
  draw_map(weight[, 3], "immune part, truth")
  draw_map(estimates[["1000"]][, 3], "estimate, 1000 reads")
  draw_map(estimates[["50"]][, 3], "estimate, 50 reads")
}, width = 11, height = 3.8)

#' **What you see.** With 1000 reads the ring of immune cells is clear. With 50 reads the ring is still there, but single spots are often wrong.
#'
#' So an estimated part is not a measured value. It has an error, and the error depends on the reads. In real life the profiles are not exact either. RCTD (Cable et al. 2022b) corrects for differences between the technologies, and cell2location (Kleshchevnikov et al. 2022) is a Bayesian model. In a comparison of 16 methods both were among the best for
#' this task (Li et al. 2022).
#'

#' ## 7. Who lives together?
#'
#' Some methods give the place of each single cell. Then we ask: are immune cells close to tumour cells? We count the pairs with a distance of at most $r$. This is the idea of Ripley's cross-K (eq. (27.5a)):
#'
#' $$\hat K_{ab}(r) = \frac{|A|}{n_a n_b} \sum_{i \in a}\sum_{j \in b} \mathbb{1}\{d_{ij} \le r\}$$
#'
#' where $a$ and $b$ are two cell types with $n_a$ and $n_b$ cells, $|A|$ is the area, $d_{ij}$ the distance of two cells, and $\mathbb{1}\{\cdot\}$ is 1 if the statement is true. How many pairs would we expect by chance? Tissue has holes and crowded places. So we keep all cells where they are and shuffle only their **labels**.
#'
#' In our tissue of 1 x 1 mm there are 9 tumour nests. Immune cells stand around the nests but do not enter.
#'

#+ who_lives_together
centres <- as.matrix(expand.grid(c(170, 500, 830), c(170, 500, 830)))
around_nests <- function(per_nest, radius, sd) {
  angle <- stats::runif(9 * per_nest, 0, 2 * pi)
  r <- stats::rnorm(9 * per_nest, radius, sd)
  centres[rep(1:9, each = per_nest), ] + cbind(r * cos(angle), r * sin(angle))
}

cells <- rbind(around_nests(25, 0, 30), around_nests(15, 100, 12), matrix(stats::runif(800, 0, 1000), 400))
label <- rep(c("tumour", "immune", "other"), c(225, 135, 400))
gap <- as.matrix(stats::dist(cells))

radii <- c(20, 40, 60, 80, 100, 130, 160, 200, 300, 400)
labels <- cbind(label, replicate(199, sample(label)))                                    # the first one is real
is_tumour <- 1 * (labels == "tumour")
is_immune <- 1 * (labels == "immune")
pairs <- sapply(radii, function(r) colSums(((gap <= r) %*% is_tumour) * is_immune))
ratio <- t(pairs) / colMeans(pairs[-1, ])

course$show_plot("who_lives_together", function() {
  graphics::layout(matrix(1:2, 1), widths = c(1, 1.5))
  colours <- plots$PALETTE[c("red", "blue", "light")]
  names(colours) <- c("tumour", "immune", "other")
  graphics::par(mar = c(3, 1, 1, 1))
  drawn <- order(label != "other")
  graphics::plot(cells[drawn, ], pch = 19, cex = 0.5, col = colours[label[drawn]], asp = 1, axes = FALSE, xlab = "", ylab = "")
  graphics::legend("bottom", inset = -0.08, xpd = TRUE, horiz = TRUE, bty = "n", pch = 19, col = colours, legend = names(colours))
  graphics::par(mar = c(4.5, 4.5, 1, 1))
  band <- apply(ratio[, -1], 1, stats::quantile, c(0.025, 0.975))
  graphics::plot(radii, ratio[, 1], type = "n", ylim = range(0, ratio[, 1], band), xlab = "radius (micrometres)", ylab = "pairs, relative to chance")
  graphics::polygon(c(radii, rev(radii)), c(band[1, ], rev(band[2, ])), col = plots$PALETTE[["light"]], border = NA)
  graphics::lines(radii, ratio[, 1], type = "b", pch = 19, col = plots$PALETTE[["blue"]])
  graphics::abline(h = 1, lty = 2)
  graphics::legend("bottomright", bty = "n", lwd = c(2, 8), col = plots$PALETTE[c("blue", "light")], legend = c("tumour and immune cells", "shuffled labels (95%)"))
}, width = 12, height = 4.8)
print(as.matrix(round(stats::setNames(ratio[, 1], radii), 2)))

#' **What you see.** At short distances there are far fewer pairs than by chance: the immune cells stay outside of the nests. Around 130 micrometres there are about 60% more pairs than by chance: they stand close around the nests. From 200 micrometres on nothing is special.
#'
#' So "do they live together?" has no answer without a distance. Always show the whole curve. CRAWDAD (Dos Santos Peixoto et al. 2025) does this for many cell types. And again: this is *one* slice. To compare patients with controls, compute one number per patient and compare those; spicyR (Canete et al. 2022) is made for this.
#'

#' ## 8. What to do when
#'
#' | Question | Do this |
#' |---|---|
#' | does a gene have a pattern? | Moran's I or SPARK-X, with adjusted p-values; look at the map |
#' | is it depth or biology? | map the total first; decide if you need parts or areas |
#' | are two maps related? | never the usual correlation test; use one that keeps the maps smooth |
#' | do patients differ from controls? | one value per patient, then test |
#' | which cells are in a spot? | deconvolution with single-cell profiles; report the uncertainty |
#' | which cells live together? | count pairs for many distances, shuffle the labels |
#'

#' ## What to take away
#'
#' 1. Moran's I tells if neighbours are alike. Shuffling the places tells if this could be chance.
#' 2. The total of a spot is depth *and* biology.
#' 3. Smooth maps fit each other by chance. Spots are not independent.
#' 4. One slice is one patient, no matter how many spots it has.
#' 5. Neighbourhood and distance are choices. Show what happens with others.
#'
#' ## Sources
#'
#' - Bhuva DD, et al. (2024). Library size confounds biology in spatial transcriptomics data. *Genome Biology* 25:99. [doi](https://doi.org/10.1186/s13059-024-03241-7)
#' - Cable DM, et al. (2022a). Cell type-specific inference of differential expression in spatial transcriptomics. *Nature Methods* 19(9):1076-1087. [doi](https://doi.org/10.1038/s41592-022-01575-3)
#' - Cable DM, et al. (2022b). Robust decomposition of cell type mixtures in spatial transcriptomics. *Nature Biotechnology* 40(4):517-526. [doi](https://doi.org/10.1038/s41587-021-00830-w)
#' - Canete NP, et al. (2022). spicyR: spatial analysis of in situ cytometry data in R. *Bioinformatics* 38(11):3099-3105. [doi](https://doi.org/10.1093/bioinformatics/btac268)
#' - Dos Santos Peixoto R, et al. (2025). Characterizing cell-type spatial relationships across length scales in spatially resolved omics data. *Nature Communications* 16:350. [doi](https://doi.org/10.1038/s41467-024-55700-1)
#' - Kleshchevnikov V, et al. (2022). Cell2location maps fine-grained cell types in spatial transcriptomics. *Nature Biotechnology* 40(5):661-671. [doi](https://doi.org/10.1038/s41587-021-01139-4)
#' - Li B, et al. (2022). Benchmarking spatial and single-cell transcriptomics integration methods for transcript distribution prediction and cell type deconvolution. *Nature Methods* 19(6):662-670. [doi](https://doi.org/10.1038/s41592-022-01480-9)
#' - Li Z, et al. (2025). Systematic benchmarking of computational methods to identify spatially variable genes. *Genome Biology* 26:285. [doi](https://doi.org/10.1186/s13059-025-03731-2)
#' - Maynard KR, et al. (2021). Transcriptome-scale spatial gene expression in the human dorsolateral prefrontal cortex. *Nature Neuroscience* 24(3):425-436. [doi](https://doi.org/10.1038/s41593-020-00787-0)
#' - Squair JW, et al. (2021). Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. [doi](https://doi.org/10.1038/s41467-021-25960-2)
#' - Stahl PL, et al. (2016). Visualization and analysis of gene expression in tissue sections by spatial transcriptomics. *Science* 353(6294):78-82. [doi](https://doi.org/10.1126/science.aaf2403)
#' - Sun S, Zhu J, Zhou X (2020). Statistical analysis of spatial expression patterns for spatially resolved transcriptomic studies. *Nature Methods* 17(2):193-200. [doi](https://doi.org/10.1038/s41592-019-0701-7)
#' - Svensson V, Teichmann SA, Stegle O (2018). SpatialDE: identification of spatially variable genes. *Nature Methods* 15(5):343-346. [doi](https://doi.org/10.1038/nmeth.4636)
#' - Viladomat J, et al. (2014). Assessing the significance of global and local correlations under spatial autocorrelation: a nonparametric approach. *Biometrics* 70(2):409-418. [doi](https://doi.org/10.1111/biom.12139)
#' - Weber LM, et al. (2023). nnSVG for the scalable identification of spatially variable genes using nearest-neighbor Gaussian processes. *Nature Communications* 14:4059. [doi](https://doi.org/10.1038/s41467-023-39748-z)
#' - Zhu J, Sun S, Zhou X (2021). SPARK-X: non-parametric modeling enables scalable and robust detection of spatial expression patterns for large spatial transcriptomic studies. *Genome Biology* 22:184. [doi](https://doi.org/10.1186/s13059-021-02404-0)
#'
#' **Next:** [Applied 29 Functional enrichment and pathway statistics](29_gene_set_enrichment.nb.html).
#'
