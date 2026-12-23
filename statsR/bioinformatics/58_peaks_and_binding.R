#' ---
#' title: "Module 58 - Peaks: CUT&RUN, CUT&Tag and ChIP-seq"
#' output: html_notebook
#' ---
#'

#' # Module 58: Peaks: CUT&RUN, CUT&Tag and ChIP-seq
#'
#' **Curriculum link:** Topic 58, equations (58.1)-(58.8)
#' ([Topic 58](../../../docs/topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md))
#' **Assumes:** `04`, `08`, `20`, `23`, `36`.
#' **Reading order:** step 52 of 74, about 120 minutes.
#'
#' **Next:** [Applied 24 GWAS association](24_gwas_association.nb.html).
#'
#' ## Where we are
#'
#' ChIP-seq, CUT&RUN and CUT&Tag find where a protein or a histone mark sits
#' on DNA. An antibody pulls down (ChIP) or cuts out (CUT&RUN, CUT&Tag) the
#' DNA under the target, and the fragments are sequenced. After mapping, the
#' data are **counts of fragments along the genome**. Every analysis then
#' asks four questions, and each has its own statistics:
#'
#' - **Where is the signal?** A *peak* is a place with more fragments than the
#'   background predicts. The background is a [Poisson](../../../docs/terms/poisson-distribution.md) model (Module 04),
#'   but its rate changes along the genome, so the rate must be local (MACS).
#' - **Is the experiment any good?** The fraction of reads in peaks ([FRiP](../../../docs/terms/frip-and-library-complexity.md)),
#'   library complexity and duplicates (ENCODE guidelines).
#' - **Do the replicates agree?** Rank agreement and the irreproducible
#'   discovery rate ([IDR](../../../docs/terms/irreproducible-discovery-rate.md)), a cousin of the [false discovery rate](../../../docs/terms/false-discovery-rate.md) (Module 36).
#' - **What changed between conditions?** Counts in regions, tested with the
#'   count models of Module 20, after the right [normalisation](../../../docs/terms/normalisation.md) ([spike-in](../../../docs/terms/spike-in-normalisation.md) when
#'   the whole mark changes) and with regions chosen without looking at the
#'   groups (csaw, DiffBind).
#'
#' CUT&RUN and CUT&Tag have much less background than ChIP-seq. That changes
#' which method works: a Poisson test against a near-zero rate calls almost
#' anything, so CUT&RUN tools (SEACR) set the threshold from the IgG control.
#'
#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the Poisson test of a bin against a local background, eqs. (58.1)-(58.2) | `stats::ppois(..., lower.tail = FALSE)` |
#' | calibrating a threshold with the control (sample swap, SEACR), eq. (58.3) | |
#' | FRiP, the non-redundant fraction, and duplicates that arise by chance, eqs. (58.4)-(58.5) | |
#' | replicate agreement: the top-k overlap and a simplified IDR, eq. (58.6) | an EM fit of a two-component mixture |
#' | spike-in [calibration](../../../docs/terms/calibration.md) when the whole mark changes, eq. (58.7) | |
#' | differential binding: choosing regions blind to the groups, and [Simes' method](../../../docs/terms/simes-method.md) for regions, eq. (58.8) | |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
testing <- course$library("testing")

course$setup("58_peaks_and_binding")
set.seed(58)

#' ## 1. A peak is more fragments than the local background predicts
#'
#' We cut a 10 Mb stretch of genome into 50,000 bins of 200 bp and count the
#' fragments in each bin. Under the null, the count $X_b$ in bin $b$ is
#' Poisson with rate $\lambda_b$, and the [p-value](../../../docs/terms/p-value.md) of an observed count $x_b$ is
#' the chance of at least that many (eq. (58.1)):
#'
#' $$p_b = P(X_b \ge x_b \mid \lambda_b) = 1 - \sum_{k=0}^{x_b - 1} \frac{e^{-\lambda_b}\lambda_b^k}{k!}$$
#'
#' The question is which rate to use. The genome-wide rate
#' $\lambda_{\text{BG}}$ (all ChIP reads divided by the number of bins)
#' assumes the background is flat. It is not: open chromatin, copy-number
#' gains and mapping biases give whole regions more reads, in the control as
#' well as in the ChIP. MACS (Zhang et al. 2008) therefore estimates the rate
#' around each bin from the **control** sample (input DNA or IgG) and keeps
#' the largest of several estimates (eq. (58.2)):
#'
#' $$\lambda_{\text{local}} = \max\big(\lambda_{\text{BG}},\ \lambda_{1\text{k}},\ \lambda_{5\text{k}},\ \lambda_{10\text{k}}\big), \qquad \lambda_w = \frac{C_w}{w/200}\cdot\frac{N_{\text{ChIP}}}{N_{\text{control}}}$$
#'
#' where $C_w$ is the number of control fragments in the window of $w$ base
#' pairs centred on the bin (so $C_w/(w/200)$ is the control count per
#' 200 bp bin), and $N_{\text{ChIP}}/N_{\text{control}}$ rescales the control
#' to the ChIP's sequencing depth. Taking the maximum is conservative: a bin
#' counts as a peak only if it beats every one of these backgrounds.
#'
#' Our genome has a background that varies in 10 kb blocks, ten blocks with a
#' fourfold copy-number gain, and 300 true binding sites.

#+ genome
n_bins <- 50000
block <- 50                                       # 200 bp bins; 50 bins = 10 kb
n_blocks <- n_bins %/% block
block_of <- (seq_len(n_bins) - 1) %/% block + 1
bias <- rep(stats::rlnorm(n_blocks, 0, 0.4), each = block)
gained <- sample(n_blocks, 10)
in_gain <- block_of %in% gained
bias[in_gain] <- bias[in_gain] * 4
sites <- sample(n_bins, 300)
enrichment <- numeric(n_bins)
enrichment[sites] <- stats::runif(300, 4, 25)
chip <- stats::rpois(n_bins, 2 * bias + enrichment)
control <- stats::rpois(n_bins, 2 * bias)
is_site <- enrichment > 0
cat(sprintf("ChIP fragments %s, control fragments %s\n", format(sum(chip), big.mark = ","),
            format(sum(control), big.mark = ",")))

#+ peak_functions
# Saved in the course library as biostat/peaks.R
# Mean count per bin in a window of `width_bins` bins centred on each bin
# (zeros beyond the ends).
window_rate <- function(counts, width_bins) {
  half <- width_bins %/% 2
  padded <- c(rep(0, half), counts, rep(0, width_bins))
  sums <- cumsum(c(0, padded))
  i <- seq_along(counts)
  (sums[i + width_bins] - sums[i]) / width_bins
}

# MACS's local background (eq. (58.2)): the largest of the genome-wide rate
# and the control's rate in windows of `widths` bins, rescaled to the ChIP
# depth by `depth_ratio` = N_ChIP / N_control.
local_lambda <- function(control, depth_ratio, lambda_bg, widths = c(5, 25, 50)) {
  rates <- sapply(widths, function(w) window_rate(control, w) * depth_ratio)
  pmax(lambda_bg, apply(rates, 1, max))
}

# P(X >= x) for X ~ Poisson(rate) (eq. (58.1)).
poisson_pvalue <- function(counts, rates) stats::ppois(counts - 1, rates, lower.tail = FALSE)

#' `cumsum` turns the window sums into differences of running totals, so each
#' bin gets the mean count of the window around it in one pass.
#' `stats::ppois(x - 1, rate, lower.tail = FALSE)` is $P(X > x - 1) = P(X \ge x)$.

#+ fig_local_lambda
depth_ratio <- sum(chip) / sum(control)
lambda_bg <- sum(chip) / n_bins
rates <- list("genome-wide rate" = rep(lambda_bg, n_bins),
              "local rate (MACS)" = local_lambda(control, depth_ratio, lambda_bg))
called <- lapply(rates, function(rate) testing$bh_adjust(poisson_pvalue(chip, rate)) < 0.05)
course$show_table(do.call(rbind, lapply(names(called), function(name) {
  c <- called[[name]]
  data.frame(background = name, bins_called = sum(c), true_sites = sum(c & is_site),
             false_calls = sum(c & !is_site), false_calls_in_gained_blocks = sum(c & !is_site & in_gain),
             false_discovery_proportion = sum(c & !is_site) / max(sum(c), 1))
})), digits = 3)

start <- (sort(gained)[1] - 1) * block - 100
view <- start + seq_len(250)
course$show_plot("local_lambda", function() {
  graphics::plot(view, chip[view], type = "h", lwd = 2, col = plots$PALETTE[["light"]], ylim = c(-5, max(chip[view])),
                 xlab = "bin (200 bp)", ylab = "fragments",
                 main = "A copy-number gain fools the genome-wide rate, not the local one")
  graphics::lines(view, rates[["genome-wide rate"]][view], col = plots$PALETTE[["blue"]], lwd = 1.5)
  graphics::lines(view, rates[["local rate (MACS)"]][view], col = plots$PALETTE[["orange"]], lwd = 1.5)
  hits_bg <- view[called[["genome-wide rate"]][view]]
  hits_local <- view[called[["local rate (MACS)"]][view]]
  graphics::points(hits_bg, rep(-1.5, length(hits_bg)), pch = "|", col = plots$PALETTE[["blue"]])
  graphics::points(hits_local, rep(-3, length(hits_local)), pch = "|", col = plots$PALETTE[["orange"]])
  true_here <- view[is_site[view]]
  graphics::points(true_here, rep(-4.5, length(true_here)), pch = 25, cex = 0.8,
                   col = plots$PALETTE[["green"]], bg = plots$PALETTE[["green"]])
  graphics::legend("topright", bty = "n", cex = 0.7, lwd = c(4, 1.5, 1.5, NA), pch = c(NA, NA, NA, 25),
                   pt.bg = plots$PALETTE[["green"]],
                   col = c(plots$PALETTE[["light"]], plots$PALETTE[["blue"]], plots$PALETTE[["orange"]], plots$PALETTE[["green"]]),
                   legend = c("ChIP count per bin", "genome-wide rate", "local rate (MACS)", "true site"))
}, width = 8, height = 4)

#' **What you see.** The middle of the stretch is a block with a fourfold
#' gain. The genome-wide rate (blue) is far below its counts, so the test
#' calls many bins there (blue ticks under the axis) that hold no binding
#' site. The local rate (orange) rises with the control in that block and the
#' false calls disappear, while the true sites (green triangles) are still
#' found. In the table, the genome-wide rate gives a false discovery
#' proportion far above the 5% the [BH](../../../docs/terms/benjamini-hochberg.md) procedure promised, because the Poisson
#' null with one rate is wrong. The local rate brings it below 5% (the maximum
#' in eq. (58.2) makes it conservative). BH can only control the FDR if the
#' null model is right. Zhang et al. (2008) saw the same on real data for the
#' protein FoxA1 without a control sample: among 7,000 peaks the estimated FDR
#' was 41% with the genome-wide rate and 4% with the local rate.
#'
#' ## 2. Sparse background: let the control set the threshold
#'
#' CUT&RUN and CUT&Tag cut DNA only near the antibody, so the background is
#' almost empty: most bins have 0 fragments. That background is not Poisson.
#' Stray fragments come in clumps, so a few background bins hold several
#' fragments, far more often than a Poisson rate of 0.05 per bin allows. A
#' Poisson test then calls every clump.
#'
#' The fix is to learn how big background clumps get from the **IgG
#' control**, which goes through the same steps without a specific antibody.
#' For a threshold $t$, count the bins at or above $t$ in the target and in
#' the IgG. (Here both have the same background depth; otherwise rescale the
#' IgG to the target's background depth first.) The IgG count estimates how
#' many of the target's bins are background, which gives an empirical
#' false discovery rate (eq. (58.3)):
#'
#' $$\widehat{\text{FDR}}(t) = \frac{\#\{b : \text{IgG}_b \ge t\}}{\#\{b : \text{target}_b \ge t\}}$$
#'
#' MACS uses the same idea with p-values: it calls peaks of the control over
#' the ChIP ("sample swap") and divides their number by the number of ChIP
#' peaks. SEACR (Meers, Tenenbaum and Henikoff 2019), the CUT&RUN [peak caller](../../../docs/terms/peak-calling.md),
#' works on blocks of adjacent non-zero bins and picks the threshold from the
#' same two curves: in "stringent" mode, where the share of target blocks
#' retained relative to IgG blocks is largest. We use the simplest rule: the
#' smallest $t$ with $\widehat{\text{FDR}}(t) \le 0.05$.
#'
#' Some regions give high signal in every experiment, IgG included: repeats,
#' rDNA, mitochondrial insertions. ENCODE publishes a **[blacklist](../../../docs/terms/blacklist-and-suspect-list.md)** of such
#' regions for ChIP-seq (Amemiya et al. 2019), and Nordin et al. (2023) a
#' CUT&RUN **suspect list**, compiled from peaks that keep appearing in
#' negative controls. They are removed **before** the threshold is set,
#' because they would inflate the IgG counts in eq. (58.3). (SEACR also drops
#' target blocks that overlap IgG blocks above its threshold, which catches
#' some of them.) We add 40 such "sticky" bins to both samples and assume they
#' are on the list.

#+ sparse
clumpy_background <- function(n) stats::rgamma(n, shape = 0.05, scale = 0.05 / 0.05)   # mean 0.05, clumpy
sparse_sites <- sample(n_bins, 300)
sparse_signal <- numeric(n_bins)
sparse_signal[sparse_sites] <- stats::runif(300, 5, 30)
sticky <- sample(setdiff(seq_len(n_bins), sparse_sites), 40)
sticky_rate <- numeric(n_bins)
sticky_rate[sticky] <- stats::runif(40, 8, 20)
target <- stats::rpois(n_bins, clumpy_background(n_bins) + sparse_signal + sticky_rate)
igg <- stats::rpois(n_bins, clumpy_background(n_bins) + sticky_rate)
is_sparse_site <- sparse_signal > 0
cat(sprintf("target fragments %s, IgG fragments %s; bins with 0 fragments: %.1f%% of the target\n",
            format(sum(target), big.mark = ","), format(sum(igg), big.mark = ","), 100 * mean(target == 0)))

#+ fig_igg_threshold
listed <- seq_len(n_bins) %in% sticky                          # the suspect list
thresholds <- 1:30
fdr_hat <- sapply(thresholds, function(t) sum(igg[!listed] >= t) / max(sum(target[!listed] >= t), 1))
t_star <- thresholds[which(fdr_hat <= 0.05)[1]]
p_global <- poisson_pvalue(target, sum(target) / n_bins)
kept_p <- rep(1, n_bins)
kept_p[!listed] <- testing$bh_adjust(p_global[!listed])
calls <- list("Poisson test, genome-wide rate" = testing$bh_adjust(p_global) < 0.05,
              "Poisson test, suspect list removed" = kept_p < 0.05)
calls[[sprintf("suspect list removed, threshold from the IgG (t = %d)", t_star)]] <- target >= t_star & !listed
course$show_table(do.call(rbind, lapply(names(calls), function(name) {
  c <- calls[[name]]
  data.frame(rule = name, bins_called = sum(c), true_sites = sum(c & is_sparse_site),
             false_calls = sum(c & !is_sparse_site), sticky_bins_called = sum(c[sticky]),
             false_discovery_proportion = sum(c & !is_sparse_site) / max(sum(c), 1))
})), digits = 3)

course$show_plot("igg_threshold", function() {
  target_curve <- sapply(thresholds, function(t) sum(target[!listed] >= t))
  igg_curve <- sapply(thresholds, function(t) sum(igg[!listed] >= t))
  igg_curve[igg_curve == 0] <- NA                              # log scale: leave out zeros
  graphics::plot(thresholds, target_curve, log = "y", type = "o", pch = 19, cex = 0.5, col = plots$PALETTE[["blue"]],
                 ylim = c(1, max(target_curve)), xlab = "threshold t (fragments per bin)",
                 ylab = "number of bins (log scale)", main = "The IgG shows how large background clumps get")
  graphics::lines(thresholds, igg_curve, type = "o", pch = 19, cex = 0.5, col = plots$PALETTE[["grey"]])
  graphics::abline(v = t_star, lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topright", bty = "n", cex = 0.8, lty = c(1, 1, 2),
                   col = c(plots$PALETTE[["blue"]], plots$PALETTE[["grey"]], plots$PALETTE[["red"]]),
                   legend = c("target bins >= t", "IgG bins >= t", sprintf("FDR estimate <= 0.05 from t = %d", t_star)))
}, width = 7, height = 4)

#' **What you see.** About 96% of the target's bins are empty. The Poisson
#' test with the genome-wide rate calls every sticky bin and many background
#' clumps, because a count of 4 or 5 is "impossible" under a Poisson rate this
#' small but common in clumpy data. Removing the suspect list takes out the
#' sticky bins but leaves the clumps. In the figure, the IgG curve shows how
#' often background bins reach each count; where the target has twenty times
#' more bins than the IgG, eq. (58.3) is below 0.05. That threshold removes
#' most clumps and keeps nearly all true sites.
#'
#' ## 3. Is the experiment any good? FRiP, complexity and duplicates
#'
#' Before peaks are interpreted, ENCODE checks a few numbers (Landt et al.
#' 2012) (eq. (58.4)):
#'
#' $$\text{FRiP} = \frac{\text{fragments in peaks}}{\text{all mapped fragments}}, \qquad \text{NRF} = \frac{\text{distinct fragment positions}}{\text{all mapped fragments}}$$
#'
#' FRiP measures [enrichment](../../../docs/terms/gene-set-and-enrichment.md): a failed antibody gives the same peaks' worth of
#' background and a small FRiP. ENCODE looks closely at experiments with FRiP
#' below 1%. This is a flag, not a verdict: a protein with very few binding
#' sites has a low FRiP even in a good experiment (Landt et al. 2012). The
#' non-redundant fraction NRF measures library complexity: if few DNA
#' molecules went into the library, PCR copies the same ones and many reads
#' are **duplicates** (same start and end). ENCODE aims for an NRF of at least
#' 0.8 at 10 million reads; NRF falls as you sequence deeper, so compare it at
#' equal depth.
#'
#' Duplicates are usually removed as PCR copies. But two fragments can also
#' share a position by chance, if many fragments come from a short stretch.
#' If $N$ fragments land at random on $L$ possible positions, the expected
#' number of distinct positions is (eq. (58.5)):
#'
#' $$E[\text{distinct}] = L\left(1 - e^{-N/L}\right)$$
#'
#' because each position stays empty with probability
#' $(1 - 1/L)^N \approx e^{-N/L}$. In background, $N \ll L$ and duplicates are
#' rare. In a strong CUT&Tag peak, the Tn5 enzyme cuts at a few hundred
#' accessible positions, so $N$ can exceed $L$ and many duplicates are real
#' signal. Murray et al. (2026) found such "biological duplicates" at
#' high-signal sites, by tracing equal fragments to different single cells.
#' Removing every duplicate therefore flattens the strongest peaks. What to do
#' depends on the peak caller: in their tests on H3K27me3, MACS2 agreed best
#' with ENCODE when PCR copies were removed, and SEACR when all fragments were
#' kept.

#+ qc_functions
# Saved in the course library as biostat/peaks.R
# Fraction of reads in peaks (eq. (58.4)).
frip <- function(counts, peak_bins) sum(counts[peak_bins]) / sum(counts)

# Expected number of distinct positions when n_fragments fall at random on
# n_positions positions (eq. (58.5)).
expected_distinct <- function(n_fragments, n_positions) n_positions * (1 - exp(-n_fragments / n_positions))

#+ qc
peaks_found <- called[["local rate (MACS)"]]
weak_chip <- stats::rpois(n_bins, 2 * bias + 0.15 * enrichment)
cat(sprintf("FRiP, good antibody: %.3f; same peaks, weak antibody: %.3f\n",
            frip(chip, peaks_found), frip(weak_chip, peaks_found)))
L <- 300
course$show_table(do.call(rbind, lapply(c(20, 100, 300, 1000, 3000), function(N) {
  distinct <- replicate(200, length(unique(sample.int(L, N, replace = TRUE))))
  data.frame(fragments_N = N, distinct_simulated = mean(distinct),
             distinct_eq_58_5 = expected_distinct(N, L), duplicate_share = 1 - mean(distinct) / N)
})), digits = 3)

#' **What you see.** With a weak antibody the same peaks hold a much smaller
#' share of the reads, which FRiP picks up. In the table, a site with 300
#' possible cut positions keeps nearly all of 20 fragments after
#' de-duplication, but only about 290 of 1,000 and 300 of 3,000: a 150-fold
#' difference in signal shrinks to 15-fold. Eq. (58.5) matches the
#' simulation. For CUT&Tag, check the duplicate rate in peaks against this
#' chance level before removing duplicates; in ChIP-seq, where fragments come
#' from random sonication over the whole genome, chance duplicates are rare
#' and duplicates are mostly PCR copies.
#'
#' ## 4. Do the replicates agree? Top-k overlap and IDR
#'
#' Real peaks should be strong in both replicates; noise peaks are ranked at
#' random. Two ways to see this:
#'
#' - **Overlap at the top:** for each $k$, the share of the top $k$ peaks of
#'   replicate 1 that are also in the top $k$ of replicate 2. It stays high
#'   while the list holds real peaks and drops when noise starts.
#' - **IDR** (Li et al. 2011, used by ENCODE): turn each replicate's ranks into
#'   normal scores $z_{i1}, z_{i2}$ and model the pairs as a mixture of a
#'   *reproducible* group, correlated and shifted up, and an
#'   *irreproducible* group, independent noise (eq. (58.6)):
#'
#' $$(z_{i1}, z_{i2}) \sim \pi_1\, N_2\!\left(\begin{pmatrix}\mu\\\mu\end{pmatrix}, \sigma^2\begin{pmatrix}1&\rho\\\rho&1\end{pmatrix}\right) + \pi_0\, N_2(\mathbf 0, \mathbf I), \qquad \text{idr}_i = \frac{\pi_0 f_0(z_i)}{\pi_0 f_0(z_i) + \pi_1 f_1(z_i)}$$
#'
#' where $\pi_1 = 1 - \pi_0$ is the share of reproducible peaks, $f_1$ and
#' $f_0$ are the two densities, and the local idr is the [posterior](../../../docs/terms/prior-and-posterior.md) probability
#' that peak $i$ is irreproducible. Ordering peaks by idr and keeping the
#' first $k$, the **IDR** is the mean idr of those $k$, just as the FDR is the
#' mean local fdr (Module 36). Landt et al. (2012) show ENCODE examples with
#' an IDR threshold of 1%; we use 5%.
#'
#' The published method also re-estimates how ranks map to normal scores
#' while fitting (a copula model). Our version maps them once,
#' $z = \Phi^{-1}\big(1 - \text{rank}/(n+1)\big)$ with rank 1 the strongest,
#' and fits the mixture by EM (Module 51).

#+ replicates
rep1 <- stats::rpois(n_bins, 2 * bias + enrichment)
rep2 <- stats::rpois(n_bins, 2 * bias + enrichment)
pooled_rate <- local_lambda(control, sum(rep1 + rep2) / sum(control), sum(rep1 + rep2) / n_bins)
candidates <- order(poisson_pvalue(rep1 + rep2, pooled_rate))[1:3000]   # a relaxed list
cat(sprintf("%d candidate bins, %d of them true sites\n", length(candidates), sum(is_site[candidates])))

#+ idr_functions
# Saved in the course library as biostat/peaks.R
# Ranks (1 = strongest, ties averaged) turned into normal scores.
normal_scores <- function(signal) {
  rank <- rank(-signal)
  stats::qnorm(1 - rank / (length(signal) + 1))
}

# Fit the two-component mixture of eq. (58.6) by EM, with the scores held
# fixed. Returns the fitted parameters and the local idr.
idr_mixture <- function(z1, z2, n_steps = 300) {
  pi1 <- 0.3; mu <- 2; sigma2 <- 1; rho <- 0.8
  for (step in seq_len(n_steps)) {
    d1 <- z1 - mu
    d2 <- z2 - mu
    quad <- (d1^2 - 2 * rho * d1 * d2 + d2^2) / (sigma2 * (1 - rho^2))
    f1 <- exp(-quad / 2) / (2 * pi * sigma2 * sqrt(1 - rho^2))
    f0 <- exp(-(z1^2 + z2^2) / 2) / (2 * pi)
    w <- pi1 * f1 / (pi1 * f1 + (1 - pi1) * f0)            # P(reproducible | z)
    pi1 <- mean(w)
    mu <- sum(w * (z1 + z2)) / (2 * sum(w))
    sigma2 <- sum(w * ((z1 - mu)^2 + (z2 - mu)^2)) / (2 * sum(w))
    rho <- sum(w * (z1 - mu) * (z2 - mu)) / (sigma2 * sum(w))
  }
  list(pi1 = pi1, mu = mu, sigma2 = sigma2, rho = rho, idr = 1 - w)
}

# Keep peaks in order of local idr while their mean idr (the IDR) stays at
# or below `level`. Returns a logical vector.
idr_threshold <- function(local_idr, level) {
  ord <- order(local_idr)
  running <- cumsum(local_idr[ord]) / seq_along(ord)
  keep <- logical(length(local_idr))
  keep[ord[seq_len(sum(running <= level))]] <- TRUE
  keep
}

#+ fig_replicate_agreement
z1 <- normal_scores(rep1[candidates])
z2 <- normal_scores(rep2[candidates])
fit <- idr_mixture(z1, z2)
keep <- idr_threshold(fit$idr, 0.05)
truth <- is_site[candidates]
cat(sprintf("fitted share reproducible %.2f (true share among candidates %.2f); mu = %.2f, rho = %.2f\n",
            fit$pi1, mean(truth), fit$mu, fit$rho))
cat(sprintf("IDR <= 5%%: %d peaks kept, %d true, false share %.3f\n", sum(keep), sum(truth[keep]),
            1 - mean(truth[keep])))
order1 <- order(-rep1[candidates])
order2 <- order(-rep2[candidates])
ks <- seq(10, 1500, by = 10)
overlap <- sapply(ks, function(k) length(intersect(order1[1:k], order2[1:k])) / k)

course$show_plot("replicate_agreement", function() {
  graphics::par(mfrow = c(1, 2))
  r1 <- rank(-rep1[candidates])
  r2 <- rank(-rep2[candidates])
  graphics::plot(r1[!keep], r2[!keep], pch = 19, cex = 0.3, col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.5),
                 xlab = "rank in replicate 1 (1 = strongest)", ylab = "rank in replicate 2",
                 main = "Reproducible peaks are high in both")
  graphics::points(r1[keep], r2[keep], pch = 19, cex = 0.3, col = plots$PALETTE[["blue"]])
  graphics::legend("topright", bty = "n", cex = 0.8, pch = 19, col = c(plots$PALETTE[["red"]], plots$PALETTE[["blue"]]),
                   legend = c("IDR > 5%", "IDR <= 5%"))
  graphics::plot(ks, overlap, type = "l", lwd = 1.5, col = plots$PALETTE[["blue"]], ylim = c(0, 1),
                 xlab = "k (top peaks of each replicate)", ylab = "share of top k in both",
                 main = "Agreement falls when noise begins")
  graphics::abline(v = sum(truth), lty = 3, col = plots$PALETTE[["grey"]])
  graphics::legend("bottomright", bty = "n", cex = 0.8, lty = 3, col = plots$PALETTE[["grey"]],
                   legend = "number of true sites")
}, width = 9, height = 4)

#' **What you see.** On the left, strong peaks sit near the origin in both
#' replicates and pass; weak candidates are scattered and fail (the stripes
#' are ties among noise bins with the same count). On the right, the top-k
#' overlap climbs to about 0.85 near the number of true sites (dotted line)
#' and then falls, as noise enters both lists. (Over all 3,000 candidates it
#' would climb back to 1, because the two full lists hold the same bins.) The
#' mixture finds a reproducible share close to the true share among the
#' candidates (about 0.1), and the peaks kept at IDR 5% are almost all true
#' sites. They are only the strongest quarter of the true sites: a weak true
#' site is ranked almost at random in a replicate, so it looks irreproducible.
#' IDR is conservative by design. IDR uses the **ranks** within each
#' replicate, so it needs a relaxed candidate list that includes noise; on a
#' list already cut at a strict threshold there is no noise left to model
#' (Landt et al. 2012 give the same warning).
#'
#' ## 5. When the whole mark changes: spike-in calibration
#'
#' Normalising by [library size](../../../docs/terms/library-size.md) ([counts per million](../../../docs/terms/tpm-and-cpm.md), CPM) assumes the total
#' amount of signal is the same in every sample. Some treatments break that:
#' an EZH2 inhibitor lowers H3K27me3 across the whole genome, and the usual
#' ChIP-seq normalisation failed to show it (Egan et al. 2016). Every library
#' is sequenced to about the same depth, so after CPM the loss is partly
#' hidden.
#'
#' A **spike-in** is a fixed amount of foreign DNA in every sample, so its
#' reads measure how much the sample was "diluted" by the target's DNA. In
#' CUT&RUN the spike-in comes free: E. coli DNA carried over with the enzyme
#' (Meers, Bryson et al. 2019). Egan et al. (2016) added fruit fly chromatin
#' instead. The calibrated count of region $r$ is (eq. (58.7)):
#'
#' $$\tilde K_r = \frac{K_r \cdot c}{S}, \qquad \operatorname{SE}(\log \hat S) \approx \frac{1}{\sqrt S}$$
#'
#' where $K_r$ is the region's count, $S$ the number of spike-in reads and
#' $c$ any constant (the same for all samples). Because $S$ is a Poisson count,
#' a sample with only a few hundred spike-in reads has a noisy scale factor:
#' with $S = 100$ the scale is uncertain by about 10%.
#'
#' Below, condition B has half the mark of condition A at every peak.
#' Both libraries get 3 million reads; the background and the spike-in DNA
#' are the same amount in both.

#+ spike_in
n_peaks <- 2000
n_background <- 20000
amounts <- list(A = c(rep(40, n_peaks), rep(2, n_background)),
                B = c(rep(20, n_peaks), rep(2, n_background)))
spike_amount <- 2000
depth <- 3e6
libraries <- lapply(amounts, function(amount) {
  total <- sum(amount) + spike_amount
  list(counts = stats::rpois(length(amount), depth * amount / total),
       spike = stats::rpois(1, depth * spike_amount / total))
})
for (name in names(libraries)) {
  cat(sprintf("%s: spike-in reads %s (%.1f%% of the library)\n", name,
              format(libraries[[name]]$spike, big.mark = ","), 100 * libraries[[name]]$spike / depth))
}

#+ fig_spike_in
cpm <- lapply(libraries, function(l) l$counts / sum(l$counts) * 1e6)
calibrated <- lapply(libraries, function(l) l$counts * 1e4 / l$spike)
peak <- seq_len(n_peaks)
lfc <- list("CPM" = log2((cpm$B[peak] + 1) / (cpm$A[peak] + 1)),
            "spike-in" = log2((calibrated$B[peak] + 1) / (calibrated$A[peak] + 1)))
for (name in names(lfc)) cat(sprintf("median log2(B/A) at peaks, %s: %.2f  (truth: -1)\n", name, stats::median(lfc[[name]])))
cat(sprintf("SE of log scale, 1/sqrt(S): %.3f\n", 1 / sqrt(libraries$A$spike)))

course$show_plot("spike_in", function() {
  breaks <- seq(min(unlist(lfc)) - 0.05, max(unlist(lfc)) + 0.05, length.out = 60)
  graphics::hist(lfc[["CPM"]], breaks = breaks, col = grDevices::adjustcolor(plots$PALETTE[["grey"]], 0.6), border = NA,
                 xlab = "log2 fold change B / A at peaks", ylab = "peaks",
                 main = "Library-size normalisation hides a global loss")
  graphics::hist(lfc[["spike-in"]], breaks = breaks, col = grDevices::adjustcolor(plots$PALETTE[["blue"]], 0.6),
                 border = NA, add = TRUE)
  graphics::abline(v = -1, lty = 2, col = plots$PALETTE[["red"]])
  graphics::legend("topleft", bty = "n", cex = 0.8, fill = c(plots$PALETTE[["grey"]], plots$PALETTE[["blue"]], NA),
                   border = NA, lty = c(NA, NA, 2), col = c(NA, NA, plots$PALETTE[["red"]]),
                   legend = c("CPM", "spike-in", "truth: half the mark"))
}, width = 7, height = 4)

#' **What you see.** The true change is $\log_2 0.5 = -1$ at every peak. CPM
#' says about $-0.4$: B's library is still 3 million reads, so the
#' background takes a larger share and the peaks look less depleted than they
#' are. The spike-in reads rise in B (less target DNA dilutes them less), and
#' dividing by them recovers $-1$. Use spike-in calibration only when a global
#' change is plausible and the spike-in has enough reads; otherwise its noise
#' adds to every comparison.
#'
#' ## 6. What changed? Choose regions blind to the groups, then test
#'
#' For differential binding, count fragments per sample in **regions**
#' (consensus peaks in DiffBind, Ross-Innes et al. 2012; sliding windows in
#' csaw, Lun and Smyth 2016), and test each region with the count models of
#' Module 20. Two decisions are specific to binding data.
#'
#' **Which regions to test.** Calling peaks separately in each group and
#' testing the union looks natural. But a region then enters the test
#' *because* one group happened to be high, which is a selection that
#' depends on the group labels, and the test's null distribution no longer
#' holds (Lun and Smyth 2014). Filtering on the **average over all samples**
#' does not look at the labels and keeps the test valid (independent
#' filtering, Module 20).
#'
#' **How to report regions.** A broad mark covers many windows. Controlling
#' the FDR over windows does not control it over regions: a region with many
#' windows has more chances to contain one false window (Lun and Smyth 2014).
#' csaw combines the $m$ window p-values of a region with **Simes' method**
#' (eq. (58.8)):
#'
#' $$p_{\text{region}} = \min_{i = 1,\dots,m} \frac{m\, p_{(i)}}{i}$$
#'
#' where $p_{(1)} \le \dots \le p_{(m)}$ are the sorted window p-values. It
#' tests "no window in the region changed" and is valid when the windows are
#' positively correlated, as overlapping windows are. BH is then applied to
#' the region p-values.
#'
#' First, the selection problem. 20,000 regions, 3 versus 3 samples, and
#' **no true differences**.

#+ selection
n_regions <- 20000
groups <- rep(c(0, 1), each = 3)
region_mean <- stats::rgamma(n_regions, shape = 2, scale = 6)
counts <- matrix(stats::rnbinom(n_regions * 6, size = 10, mu = rep(region_mean, 6)), n_regions)   # NB, dispersion 0.1
log_counts <- log2(counts + 0.5)
threshold <- 15
overall <- rowMeans(counts) >= threshold
per_group <- rowMeans(counts[, groups == 0]) >= threshold | rowMeans(counts[, groups == 1]) >= threshold
a <- log_counts[, groups == 0]
b <- log_counts[, groups == 1]
pooled_var <- (apply(a, 1, stats::var) + apply(b, 1, stats::var)) / 2      # equal group sizes
t_stat <- (rowMeans(b) - rowMeans(a)) / sqrt(pooled_var * (1 / 3 + 1 / 3))
p_null <- 2 * stats::pt(abs(t_stat), df = 4, lower.tail = FALSE)          # two-sample t, 3 + 3 - 2 df
choices <- list("average of all six samples >= 15" = overall,
                "either group's average >= 15 (peaks called per group)" = per_group,
                "  of these, the regions the first rule leaves out" = per_group & !overall)
course$show_table(do.call(rbind, lapply(names(choices), function(name) {
  chosen <- choices[[name]]
  data.frame(regions_tested = name, number = sum(chosen), share_p_below_0.05 = mean(p_null[chosen] < 0.05))
})), digits = 3)

#' **What you see.** Choosing on the overall average leaves the p-values
#' valid: about 5% fall below 0.05, as they should with no true change.
#' Choosing regions where either group is high adds regions near the
#' threshold that got in because one group was high by chance. In those added
#' regions (last row) the groups differ by selection, and far more than 5% of
#' their p-values fall below 0.05; mixed with the rest, they push the whole
#' list above 5%. A [t-test](../../../docs/terms/t-test.md) on log counts stands in for the [NB](../../../docs/terms/negative-binomial-distribution.md) [GLM](../../../docs/terms/generalised-linear-model.md) of Module 20
#' here; the selection problem is the same for any test.
#'
#' Now regions of 1 to 12 windows, windows correlated within a region, and 50
#' truly changed regions that are broad (8 to 12 windows). We compare
#' reporting every region with at least one significant window (BH over
#' windows) with Simes then BH over regions, averaged over 50 data sets.

#+ simes_function
# Saved in the course library as biostat/peaks.R
# Simes' combined p-value for one region (eq. (58.8)).
simes <- function(pvalues) {
  p <- sort(pvalues)
  min(length(p) * p / seq_along(p))
}

#+ regions
region_study <- function(n_regions = 1000, n_changed = 50) {
  size <- sample(1:12, n_regions, replace = TRUE)
  changed <- seq_len(n_regions) <= n_changed
  size[changed] <- sample(8:12, n_changed, replace = TRUE)
  region_of <- rep(seq_len(n_regions), size)
  shared <- stats::rnorm(n_regions)[region_of]
  z <- sqrt(0.5) * shared + sqrt(0.5) * stats::rnorm(length(region_of)) + 3 * changed[region_of]
  p <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
  window_hits <- testing$bh_adjust(p) < 0.05
  by_window <- tapply(window_hits, region_of, any)
  by_simes <- testing$bh_adjust(tapply(p, region_of, simes)) < 0.05
  fdp <- function(calls) sum(calls & !changed) / max(sum(calls), 1)
  c(bh_over_windows_report_regions = fdp(by_window), simes_per_region_then_bh = fdp(by_simes),
    regions_found_windows = sum(by_window[changed]), regions_found_simes = sum(by_simes[changed]))
}
results <- t(replicate(50, region_study()))
course$show_table(data.frame(t(colMeans(results)), row.names = "mean over 50 data sets"), digits = 3)

#' **What you see.** BH over windows controls the share of false
#' **windows**, but the changed regions are broad and contribute hundreds of
#' true windows, so the few false windows, each in a different small region,
#' become a large share of the **regions** reported. Simes then BH keeps the
#' region-level [false discovery proportion](../../../docs/terms/false-discovery-proportion.md) near 5%. It finds fewer of the 50
#' changed regions, the price of a promise that holds for the unit being
#' reported. Report the unit you control the error for.
#'
#' ## What to take away
#'
#' 1. A peak test is only as good as its background: use a local rate from
#'    a control (eq. (58.2)), or BH's promise does not hold.
#' 2. For sparse CUT&RUN and CUT&Tag data, set the threshold from the IgG
#'    control (eq. (58.3)) and remove blacklist or suspect-list regions.
#' 3. Check FRiP and complexity first. In CUT&Tag, many duplicates at strong
#'    peaks arise by chance (eq. (58.5)); removing them flattens real signal.
#' 4. Judge replicates by rank agreement; IDR (eq. (58.6)) needs a relaxed
#'    candidate list.
#' 5. When the whole mark may change, calibrate with spike-in reads
#'    (eq. (58.7)); library-size normalisation hides global changes.
#' 6. Choose regions for differential testing without the group labels, and
#'    combine windows into regions with Simes (eq. (58.8)) before BH.
#'
#' ## Sources
#'
#' - Amemiya HM, Kundaje A, Boyle AP (2019). The ENCODE Blacklist: identification of problematic regions of the genome. *Scientific Reports* 9:9354. [doi](https://doi.org/10.1038/s41598-019-45839-z)
#' - Egan B, et al. (2016). An alternative approach to ChIP-Seq normalization enables detection of genome-wide changes in histone H3 lysine 27 trimethylation upon EZH2 inhibition. *PLoS One* 11(11):e0166438. [doi](https://doi.org/10.1371/journal.pone.0166438)
#' - Landt SG, et al. (2012). ChIP-seq guidelines and practices of the ENCODE and modENCODE consortia. *Genome Research* 22(9):1813-1831. [doi](https://doi.org/10.1101/gr.136184.111)
#' - Li Q, Brown JB, Huang H, Bickel PJ (2011). Measuring reproducibility of high-throughput experiments. *Annals of Applied Statistics* 5(3):1752-1779. [doi](https://doi.org/10.1214/11-AOAS466)
#' - Lun ATL, Smyth GK (2014). De novo detection of differentially bound regions for ChIP-seq data using peaks and windows: controlling error rates correctly. *Nucleic Acids Research* 42(11):e95. [doi](https://doi.org/10.1093/nar/gku351)
#' - Lun ATL, Smyth GK (2016). csaw: a Bioconductor package for differential binding analysis of ChIP-seq data using sliding windows. *Nucleic Acids Research* 44(5):e45. [doi](https://doi.org/10.1093/nar/gkv1191)
#' - Meers MP, Bryson TD, Henikoff JG, Henikoff S (2019). Improved CUT&RUN chromatin profiling tools. *eLife* 8:e46314. [doi](https://doi.org/10.7554/eLife.46314)
#' - Meers MP, Tenenbaum D, Henikoff S (2019). Peak calling by Sparse Enrichment Analysis for CUT&RUN chromatin profiling. *Epigenetics & Chromatin* 12:42. [doi](https://doi.org/10.1186/s13072-019-0287-4)
#' - Murray JD, et al. (2026). Systematic benchmarking of CUT&Tag improves the reliability and reproducibility of chromatin analysis. *Cell Reports Methods* 6(8):101499. [doi](https://doi.org/10.1016/j.crmeth.2026.101499)
#' - Nordin A, Zambanini G, Pagella P, Cantu C (2023). The CUT&RUN suspect list of problematic regions of the genome. *Genome Biology* 24:185. [doi](https://doi.org/10.1186/s13059-023-03027-3)
#' - Ross-Innes CS, et al. (2012). Differential oestrogen receptor binding is associated with clinical outcome in breast cancer. *Nature* 481(7381):389-393. [doi](https://doi.org/10.1038/nature10730)
#' - Zhang Y, et al. (2008). Model-based analysis of ChIP-Seq (MACS). *Genome Biology* 9:R137. [doi](https://doi.org/10.1186/gb-2008-9-9-r137)
#'
#' **Next:** [Applied 24 GWAS association](24_gwas_association.nb.html).
