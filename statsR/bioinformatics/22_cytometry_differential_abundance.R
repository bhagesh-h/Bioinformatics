#' ---
#' title: "Applied 22 - Flow and mass cytometry: differential abundance and state"
#' output: html_notebook
#' ---
#'

#' # Applied 22: Flow and mass cytometry: differential abundance and state
#'
#' **Curriculum link:** `stats.md` -> Topic 22, equations (22.1)-(22.4)
#' ([Topic 22](../../../stats.md#topic-22-flow-mass-and-imaging-cytometry))
#' **Core modules used:** 01 (units), 02 (arcsinh), 13 (offsets), 18 (clustering), 19 (batch), 33 (moderation)
#'
#' **Next:** [Applied 23 Methylation](23_methylation_epigenomics.nb.html).
#'
#' ## Dataset card
#'
#' | | |
#' |---|---|
#' | **Real analogue** | Bodenmiller et al. 2012, the `diffcyt` BCR-XL CyTOF data: 8 donors, reference vs stimulated |
#' | **Design** | Paired; samples acquired on two days |
#' | **Unit of inference** | the **sample/donor** (8), not the event (tens of thousands) |
#' | **Here** | Simulated events: 5 cell populations, 5 lineage markers, 2 signalling ("state") markers |
#'
#' **The two questions.** Does stimulation change how *many* cells of each
#' population there are (differential abundance, DA), and does it change marker
#' levels *within* a population (differential state, DS)?
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the arcsinh transformation, eq. (2.5) | `asinh` |
#' | [clustering](../../../glossary.md#clustering) on lineage markers | `kmeans` |
#' | event level to sample level, eq. (22.1) | counts and medians by group |
#' | DA with a total-events [offset](../../../glossary.md#offset), eq. (22.2) | quasi-Poisson [GLM](../../../glossary.md#generalised-linear-model) |
#' | DS on per-sample medians with moderation, eq. (22.3), (20.6) | paired differences |
#' | rare populations, eq. (22.4); acquisition day as a [batch effect](../../../glossary.md#batch-effect) | adding a [covariate](../../../glossary.md#covariate) |
#'
#' **Where this fits.** Cytometry shares the structure of Applied 21 (many
#' cells, few donors) with continuous marker intensities instead of counts, and
#' adds the [compositional](../../../glossary.md#compositional-data) view of abundance that Applied 26 develops.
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

course_setup("22_cytometry_differential_abundance")
set.seed(22)

#' ## 1. Simulating a paired CyTOF experiment
#'
#' **What this cell does.** Creates 16 samples (8 donors x reference/stimulated)
#' of about 3,000 events each. Each event belongs to one of 5 populations
#' defined by 5 lineage markers; 2 state markers (pS6, pERK) are measured too.
#' Stimulation raises the B cell share 1.6-fold and pS6 in B cells by 1 unit
#' (on the arcsinh scale). Samples were acquired on two days, and day 2 reads
#' 0.5 units higher on pERK in every population. Raw intensities are
#' $5\sinh(z)$ plus instrument noise, so they span decades and can be negative.
#' **Output:** a table of events per sample.

#+ simulate
pops <- c("CD4 T", "CD8 T", "B", "NK", "Mono"); lineage <- c("CD3", "CD4", "CD8", "CD19", "CD14"); state <- c("pS6", "pERK")
centre <- rbind(c(4, 4, .5, .5, .5), c(4, .5, 4, .5, .5), c(.5, .5, .5, 4, .5), c(.5, .5, 2, .5, .5), c(.5, 2, .5, .5, 4))
nd <- 8; s_donor <- rep(1:nd, each = 2); s_cond <- rep(0:1, nd)
s_day <- ifelse(s_donor <= 6, s_cond, 1 - s_cond)            # most stimulated samples on day 2 (day = 1)
prop0 <- c(0.3, 0.2, 0.15, 0.1, 0.25); dprop <- matrix(exp(rnorm(nd * 5, 0, 0.2)), nd)
dstate <- array(rnorm(nd * 5 * 2, 0, 0.2), c(nd, 5, 2))
ev <- lapply(1:16, function(i) {
  p_ <- prop0 * dprop[s_donor[i], ] * ifelse(1:5 == 3 & s_cond[i] == 1, 1.6, 1); p_ <- p_ / sum(p_)
  n_ev <- rpois(1, 3000); pop <- sample(1:5, n_ev, replace = TRUE, prob = p_)
  z_lin <- centre[pop, ] + matrix(rnorm(n_ev * 5, 0, 0.5), n_ev)
  z_st <- 1.5 + cbind(dstate[s_donor[i], pop, 1], dstate[s_donor[i], pop, 2]) + matrix(rnorm(n_ev * 2, 0, 0.6), n_ev)
  z_st[, 1] <- z_st[, 1] + 1.0 * (pop == 3 & s_cond[i] == 1)   # pS6 up in stimulated B cells
  z_st[, 2] <- z_st[, 2] + 0.5 * s_day[i]                       # acquisition-day shift on pERK
  z <- cbind(z_lin, z_st)
  list(raw = 5 * sinh(z) + matrix(rnorm(length(z), 0, 2), n_ev), sample = rep(i, n_ev), pop = pop)
})
raw <- do.call(rbind, lapply(ev, `[[`, "raw")); ev_sample <- unlist(lapply(ev, `[[`, "sample")); ev_pop <- unlist(lapply(ev, `[[`, "pop"))
show_table(rbind(donor = s_donor, stimulated = s_cond, day = s_day + 1, events = tabulate(ev_sample, 16)))

#' **What you see.** 16 samples of about 3,000 events: nearly 50,000 events but
#' only 8 donors. Note how day and stimulation overlap: that will matter in
#' section 7.
#'

#' **What this cell does.** Draws the true population make-up of every sample
#' as stacked bars (the simulation's labels, before any clustering).
#' **Output:** a figure.

#+ fig_true_composition
comp <- t(sapply(1:16, function(i) tabulate(ev_pop[ev_sample == i], 5))); comp <- comp / rowSums(comp)
show_plot("true_composition", function() {
  par(mar = c(4.5, 4.5, 4, 1), xpd = TRUE)
  barplot(t(comp), col = COL[c("blue", "purple", "green", "orange", "red")], border = NA, ylab = "share of events",
          names.arg = paste0("D", s_donor, ifelse(s_cond == 1, "S", "R")), cex.names = 0.6)
  legend("top", inset = -0.18, pops, fill = COL[c("blue", "purple", "green", "orange", "red")], ncol = 5, bty = "n", cex = 0.7)
}, width = 8, height = 3.6)

#' **What you see.** The green B cell band is thicker in every stimulated
#' sample (S) than in its donor's reference sample (R): the abundance change
#' the DA analysis of section 5 should find.
#'
#' ## 2. The arcsinh transformation
#'
#' Intensities span several decades and can be negative after compensation or
#' background subtraction, so logs fail. The arcsinh transform (eq. (2.5)),
#' $\operatorname{arcsinh}(x/c)$ with cofactor $c = 5$ for CyTOF ($\approx 150$
#' for flow), is linear near 0 and logarithmic for large $x$.
#'
#' **What this cell does.** Plots CD19 on the raw and transformed scales.
#' **Output:** a two-panel figure.

#+ transform
Z <- asinh(raw / 5)                                            # (2.5), cofactor 5
show_plot("arcsinh", function() {
  par(mfrow = c(1, 2))
  hist(raw[, 4], breaks = 100, col = COL["grey"], border = NA, xlab = "raw CD19 intensity", ylab = "events", main = "Raw: everything squashed near 0")
  hist(Z[, 4], breaks = 100, col = COL["blue"], border = NA, xlab = "arcsinh(CD19 / 5)", ylab = "events", main = "Transformed: populations separate")
}, width = 10, height = 3.6)

#' **What you see.** On the raw scale the B cells' high CD19 forms a long tail
#' and everything else is a spike at 0. After arcsinh there are two clear
#' peaks: CD19-negative and CD19-positive events.
#'
#' ## 3. Clustering on lineage markers only
#'
#' Clusters should be defined by **type** (lineage) markers. If the state
#' markers being tested were used for clustering, the test would be circular
#' (Module 18).
#'
#' **What this cell does.** Runs [k-means](../../../glossary.md#k-means-and-silhouette) with $k = 5$ on the 5 transformed
#' lineage markers of all events, names each cluster after the nearest known
#' population centre, and plots CD4 against CD8 coloured by cluster.
#' **Output:** a figure and the agreement with the true populations.

#+ cluster
km <- kmeans(Z[, 1:5], centers = 5, nstart = 5, iter.max = 50)
name_of <- apply(km$centers, 1, function(c) which.min(rowSums(sweep(centre, 2, c)^2)))   # cluster -> population
cl <- name_of[km$cluster]
cat(sprintf("events assigned to their true population: %.1f%%\n", 100 * mean(cl == ev_pop)))
sub <- sample(length(cl), 4000)
show_plot("clusters", function() {
  cols <- COL[c("blue", "purple", "green", "orange", "red")]
  plot(Z[sub, 2], Z[sub, 3], pch = 19, cex = 0.3, col = cols[cl[sub]], xlab = "arcsinh CD4", ylab = "arcsinh CD8", main = "k-means clusters (4,000 events shown)")
  legend("topright", pops, col = cols, pch = 19, bty = "n", cex = 0.8)
}, width = 5.5, height = 4.6)

#' **What you see.** CD4 T, CD8 T and the double-negative populations
#' separate; nearly every event lands in its true population.
#'
#' ## 4. From events to sample-level tables
#'
#' Eq. (22.1) reduces the events to two tables: counts $Y_{ci}$ (events of
#' cluster $c$ in sample $i$) and state medians
#' $\bar m_{cji} = \operatorname{median}_{k\in(c,i)} m_{jk}$ (median of marker
#' $j$ over those events). All inference uses these; $n$ is the number of
#' samples.
#'
#' **What this cell does.** Builds both tables and shows the pS6 medians as a
#' heatmap (cluster x sample). **Output:** a figure.

#+ tables
Y <- t(sapply(1:5, function(c_) tabulate(ev_sample[cl == c_], 16)))                                   # 5 x 16
M <- array(NA, c(5, 2, 16))
for (c_ in 1:5) for (j in 1:2) for (i in 1:16) M[c_, j, i] <- median(Z[cl == c_ & ev_sample == i, 5 + j])
show_plot("ps6_heatmap", function() {
  par(mar = c(4, 6, 3, 5))
  image(1:16, 1:5, t(M[, 1, ]), col = hcl.colors(50, "viridis"), xaxt = "n", yaxt = "n", xlab = "", ylab = "",
        main = "pS6 per cluster and sample (R reference, S stimulated)")
  axis(1, at = 1:16, labels = paste0("D", s_donor, ifelse(s_cond == 1, "S", "R")), cex.axis = 0.6, las = 2)
  axis(2, at = 1:5, labels = pops, las = 1)
}, width = 8, height = 3.4)

#' **What you see.** The B cell row is brighter in every stimulated (S)
#' sample than in its paired reference (R): a DS signal visible by eye.
#'
#' ## 5. Differential abundance
#'
#' Eq. (22.2) models the counts with the total as an offset:
#' $Y_{ci} \sim \mathrm{NB}(\mu_{ci},\phi_c)$,
#' $\log\mu_{ci} = \log(\text{total}_i) + \mathbf x_i^\top\boldsymbol\beta_c$,
#' where $\text{total}_i$ is the number of events in sample $i$ and
#' $\boldsymbol\beta_c$ the [log fold changes](../../../glossary.md#fold-change-and-log-fold-change) in proportion. We fit a
#' quasi-Poisson GLM with condition and donor (pairing).
#'
#' **What this cell does.** Fits the model per cluster and plots the log2
#' fold changes with 95% CIs. **Output:** a figure.

#+ abundance
tot <- colSums(Y); cond_f <- s_cond; donor_f <- factor(s_donor)
da <- t(sapply(1:5, function(c_) {
  f <- glm(Y[c_, ] ~ cond_f + donor_f + offset(log(tot)), family = quasipoisson)   # (22.2), quasi-Poisson
  cs <- coef(summary(f))["cond_f", ]; c(log2FC = cs[[1]] / log(2), CI_half_width = 1.96 * cs[[2]] / log(2), p = cs[[4]])
}))
rownames(da) <- pops
show_plot("abundance", function() {
  plot(1:5, da[, 1], pch = 19, col = COL["purple"], ylim = range(c(da[, 1] - da[, 2], da[, 1] + da[, 2], 0)), xaxt = "n",
       xlab = "", ylab = "log2 fold change in proportion", main = "DA: B cells expand; others shrink slightly as proportions")
  arrows(1:5, da[, 1] - da[, 2], 1:5, da[, 1] + da[, 2], angle = 90, code = 3, length = 0.05, col = COL["purple"])
  axis(1, at = 1:5, labels = pops); abline(h = 0)
}, width = 6.5, height = 3.6)
show_table(da)

#' **What you see.** B cells rise by about $\log_2 1.6 \approx 0.68$ minus the
#' dilution of the total; the other populations dip a little as proportions,
#' the compositional effect of Applied 21.
#'
#' ## 6. Differential state
#'
#' Eq. (22.3) fits a [linear model](../../../glossary.md#linear-regression) to the medians,
#' $\bar m_{cji} = \mathbf x_i^\top\boldsymbol\beta_{cj} + \varepsilon$, for each
#' cluster $c$ and marker $j$. With the paired design this is a test on the 8
#' within-donor differences. We moderate the [variances](../../../glossary.md#variance) across the 10
#' cluster x marker tests (eq. (20.6), $d_0 = 4$, $s_0^2$ = median variance).
#'
#' **What this cell does.** Computes the mean paired difference, moderated $t$
#' and BH-adjusted [p-values](../../../glossary.md#p-value) for all 10 tests. **Output:** a figure.

#+ state
D <- M[, , s_cond == 1] - M[, , s_cond == 0]                     # 5 x 2 x 8 paired differences
est <- apply(D, c(1, 2), mean); s2 <- apply(D, c(1, 2), var); d0 <- 4; dg <- 7
s2_mod <- (d0 * median(s2) + dg * s2) / (d0 + dg)                # (20.6)
t_mod <- est / sqrt(s2_mod / 8); p_ds <- 2 * pt(-abs(t_mod), dg + d0)
padj <- matrix(p.adjust(p_ds, "BH"), 5)
show_plot("state", function() {
  plot(NA, xlim = c(0.5, 5.5), ylim = range(c(est, 0)), xaxt = "n", xlab = "", ylab = "mean change in median (arcsinh)",
       main = "DS (large dots: BH-adjusted p < 0.05)")
  axis(1, at = 1:5, labels = pops); abline(h = 0)
  for (j in 1:2) points(1:5 + (j - 1.5) * 0.25, est[, j], pch = 19, col = COL[c("blue", "orange")][j], cex = ifelse(padj[, j] < 0.05, 2, 0.9))
  legend("topright", state, col = COL[c("blue", "orange")], pch = 19, bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)
show_table(data.frame(pS6_change = est[, 1], pS6_padj = padj[, 1], pERK_change = est[, 2], pERK_padj = padj[, 2], row.names = pops))

#' **What you see.** pS6 rises in B cells, as simulated. But pERK appears to
#' rise in **every** population, which no biology in this simulation did.
#' Something shared by all populations differs between the paired samples...
#'
#' ## 7. Acquisition day is a batch effect
#'
#' Six of the eight stimulated samples were run on day 2, and day 2 reads
#' higher on pERK. Within most donors, "stimulated" and "day 2" are the same
#' [contrast](../../../glossary.md#contrast). Put day in the design (eq. (19.4)); donors 7 and 8, run the other
#' way round, make the two separable.
#'
#' **What this cell does.** Refits the pERK medians per cluster with a linear
#' model: condition + donor, and condition + day + donor. **Output:** a figure.

#+ day
cond_effect <- function(y, with_day) {
  f <- if (with_day) lm(y ~ cond_f + donor_f + s_day) else lm(y ~ cond_f + donor_f)
  cs <- coef(summary(f))["cond_f", ]; c(cs[1], 1.96 * cs[2])
}
rows <- t(sapply(1:5, function(c_) c(cond_effect(M[c_, 2, ], FALSE), cond_effect(M[c_, 2, ], TRUE))))
show_plot("acquisition_day", function() {
  plot(NA, xlim = c(0.5, 5.5), ylim = range(c(rows[, 1] - rows[, 2], rows[, 1] + rows[, 2], rows[, 3] - rows[, 4], rows[, 3] + rows[, 4])),
       xaxt = "n", xlab = "", ylab = "pERK stimulation effect (95% CI)", main = "Adjusting for day removes the false pERK signal")
  axis(1, at = 1:5, labels = pops); abline(h = 0)
  x1 <- 1:5 - 0.12; x2 <- 1:5 + 0.12
  points(x1, rows[, 1], pch = 19, col = COL["red"]); arrows(x1, rows[, 1] - rows[, 2], x1, rows[, 1] + rows[, 2], angle = 90, code = 3, length = 0.03, col = COL["red"])
  points(x2, rows[, 3], pch = 15, col = COL["blue"]); arrows(x2, rows[, 3] - rows[, 4], x2, rows[, 3] + rows[, 4], angle = 90, code = 3, length = 0.03, col = COL["blue"])
  legend("topright", c("condition + donor", "condition + day + donor"), col = COL[c("red", "blue")], pch = c(19, 15), bty = "n", cex = 0.8)
}, width = 6.5, height = 3.8)

#' **What you see.** Without day the pERK "effect" is about 0.25 everywhere
#' (half the day shift, because 6 of 8 pairs are confounded and 2 are reversed);
#' with day in the model the intervals sit on 0. The intervals are wide because
#' only 2 donors separate day from condition: balance acquisition days across
#' conditions at the design stage, and run a bridging reference sample every day.
#'
#' # Problems
#'
#' ## Problem 1: How many events does a rare population need?
#'
#' **Your task.** Using eq. (22.4), $\mathrm{RSE} \approx 1/\sqrt{Y}$, compute
#' the relative SE for 25 and 100 events, and the events needed for 5%.
#'
#' **What you should see.** 20%, 10%, and 400 events.

#+ problem1
exercise({
  for (y_ in c(25, 100)) cat(sprintf("%d events: RSE %.0f%%\n", y_, 100 / sqrt(y_)))
  cat(sprintf("events for 5%% RSE: %.0f\n", 1 / .___^2))
})
## SOLUTION (uncomment to check)
# for (y_ in c(25, 100)) cat(sprintf("%d events: RSE %.0f%%\n", y_, 100 / sqrt(y_)))
# cat(sprintf("events for 5%% RSE: %.0f\n", 1 / 0.05^2))

#' **Explanation.** Halving the RSE needs four times the events; fix the
#' minimum-event threshold before looking at results.
#'
#' ## Problem 2: The arcsinh transform
#'
#' **Your task.** Transform raw intensities $-10, 0, 5, 50, 500$ with cofactor 5.
#'
#' **What you should see.** $-1.444, 0, 0.881, 2.998, 5.298$: linear near 0,
#' logarithmic for large values.

#+ problem2
exercise({
  x2 <- c(-10, 0, 5, 50, 500)
  print(round(asinh(x2 / .___), 3))
})
## SOLUTION (uncomment to check)
# x2 <- c(-10, 0, 5, 50, 500)
# print(round(asinh(x2 / 5), 3))

#' **Explanation.** From 50 to 500 (10-fold) adds $\ln 10 \approx 2.3$, as a log
#' would; negative values stay defined.
#'
#' ## Problem 3: The size of the multiplicity family
#'
#' **Your task.** A panel with 20 clusters, 15 state markers and 3 contrasts:
#' how many DS hypotheses, and what is the [Bonferroni](../../../glossary.md#bonferroni-correction) threshold at 0.05?
#'
#' **What you should see.** 900 hypotheses; threshold $5.6\times10^{-5}$.

#+ problem3
exercise({
  m3 <- 20 * 15 * .___
  cat(sprintf("%d hypotheses;  Bonferroni threshold %.1e\n", m3, 0.05 / m3))
})
## SOLUTION (uncomment to check)
# m3 <- 20 * 15 * 3
# cat(sprintf("%d hypotheses;  Bonferroni threshold %.1e\n", m3, 0.05 / m3))

#' **Explanation.** State the family you adjusted over (clusters x markers x
#' contrasts); [FDR](../../../glossary.md#false-discovery-rate) control over the whole grid is the usual choice.
#'
#' ## What to take away
#'
#' 1. The specimen is $n$; events are measurements.
#' 2. Transform with arcsinh; cluster on lineage markers only.
#' 3. Reduce to sample-level counts and medians (22.1).
#' 4. DA: counts with a total offset; DS: moderated models on medians.
#' 5. Acquisition day is a batch effect: balance it and model it.
#'
#' **Next:** [Applied 23](23_methylation_epigenomics.nb.html).
