#' ---
#' title: "Applied 61 - Shotgun metagenomics"
#' output: html_notebook
#' ---
#'

#' # Applied 61: Shotgun metagenomics - names, genomes and functions
#'
#' **Curriculum link:** Topic 61
#' ([Topic 61](../../../docs/topics/topic-61-shotgun-metagenomics.md))
#' **Core modules used:** 04 (counts), 17 ([PCA](../../../docs/terms/principal-component-analysis.md)), 18 (clusters), 60 (reads to species).
#'
#' **Reading order:** step 62 of 74, about 60 minutes.
#' **Next:** [Applied 27 Spatial omics: when neighbours are alike](27_spatial_omics.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 60 read one single gene, the [16S gene](../../../docs/terms/16s-rrna-gene.md), and used it as a name tag. That is cheap, but it tells us only *who* is there, and often not down to the species. **Shotgun sequencing** reads random pieces of *all* DNA in the sample. Now we can also ask what the bacteria are able to do, and even put together whole genomes. All DNA together is called the **metagenome**.
#'
#' New [power](../../../docs/terms/power.md) brings new mistakes. A famous study reported that each type of cancer has its own bacteria. Gihawi et al. (2023) analysed the same data again. Most of these bacteria were not in the samples at all. Millions of **human** reads had been counted as bacteria. We will rebuild this mistake below, and see how to notice it.
#'

#' ## What you will learn
#'
#' | Question | Idea |
#' |---|---|
#' | From which species is this read? | short words ([k-mers](../../../docs/terms/k-mer.md)) and a database |
#' | Which finds are false? | look where the reads lie in the genome |
#' | Do shares of reads tell shares of cells? | no: genome sizes, eq. (61.1) |
#' | How deep must we sequence? | coverage, eq. (61.2) |
#' | How do we get a genome out of a mixture? | assembly and binning, eqs. (61.3) and (61.4) |
#' | What can the bacteria do? | gene counts, and a trap with [correlations](../../../docs/terms/correlation.md) |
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

course$setup("61_shotgun_metagenomics")
set.seed(61)

#' ## 1. Give each read a name
#'
#' A read has 100 bases or more. To compare millions of reads with thousands of genomes letter by letter is slow. The program Kraken 2 (Wood et al. 2019) uses a trick: cut everything into short words of $k$ bases, called **k-mers**. First make a list of all words in all known genomes. Then look up the words of each read.
#'
#' We make small genomes to see how it works:
#'
#' - **A1** and **A2** are two strains of one species. They differ at 0.5% of the bases.
#' - **B** and **C** are other species.
#' - **X** is a relative of C (10% different bases). X is **not in the database**.
#'

#+ name_reads
K <- 21
READ <- 100

random_genome <- function(size) sample(0:3, size, replace = TRUE)

# A copy with this share of changed bases.
relative <- function(genome, share) {
  where <- which(stats::runif(length(genome)) < share)
  genome[where] <- (genome[where] + sample(1:3, length(where), replace = TRUE)) %% 4
  genome
}

genomes <- list(A1 = random_genome(20000), B = random_genome(20000), C = random_genome(20000))
genomes$A2 <- relative(genomes$A1, 0.005)
genomes$X <- relative(genomes$C, 0.10)

# All words of K bases, each written as one number.
words <- function(sequence) as.vector(stats::embed(sequence, K) %*% 4^(0:(K - 1)))

database <- lapply(genomes[c("A1", "A2", "B", "C")], function(g) unique(words(g)))

# n random reads (one row each), and where they start.
draw_reads <- function(genome, n) {
  start <- sample(length(genome) - READ + 1, n, replace = TRUE)
  list(reads = matrix(genome[outer(start, 0:(READ - 1), "+")], n), start = start)
}

# The genome that shares the most words with the read. Equal numbers: 'tie'. No word: 'no name'.
name_reads <- function(reads, database) {
  powers <- 4^(0:(K - 1))
  hits <- matrix(0, nrow(reads), length(database))
  for (i in 1:(READ - K + 1)) {                                         # word i of every read at once
    word <- as.vector(reads[, i + (K - 1):0] %*% powers)
    hits <- hits + sapply(database, function(known) word %in% known)
  }
  best <- do.call(pmax, as.data.frame(hits))
  names <- names(database)[max.col(hits, ties.method = "first")]
  names[rowSums(hits == best) > 1] <- "tie"
  names[best == 0] <- "no name"
  names
}

columns <- c("A1", "A2", "B", "C", "tie", "no name")
answers <- t(sapply(c("A1", "A2", "B", "C", "X"), function(name) table(factor(name_reads(draw_reads(genomes[[name]], 500)$reads, database), levels = columns)) / 5))
cat("reads of ... (row) get the name ... (column), in percent:\n")
print(round(answers))

#' **What you see.**
#'
#' - **B** and **C**: all reads get the right name.
#' - **A1** and **A2**: most reads are a tie. The two strains are the same in these pieces, so nobody can decide. Real programs then give the name of the group above: "species A".
#' - **X**: it is not in the database. About 3 of 10 reads get no name, and that is right. But 7 of 10 get the name **C**, its relative.
#'
#' So a database never tells you "I do not know this species" clearly. This matters, because many species are unknown: Pasolli et al. (2019) put together more than 150,000 genomes from human samples. 77% of the species they found had no genome in the public databases before.
#'

#' ## 2. Bacteria that are not there
#'
#' Now we rebuild the cancer story. We need two ingredients, both described by Gihawi et al. (2023):
#'
#' 1. A sample from a human tissue contains nearly only **human** DNA. People remove the human reads first, but this never works completely.
#' 2. Some bacterial genomes in the database contain a small piece of human DNA **by mistake**.
#'
#' In our database, genome B gets a wrong piece of 400 human bases. The sample contains human DNA, some of species C, and **no B at all**.
#'

#+ false_find
human <- random_genome(200000)
wrong_b <- genomes$B
wrong_b[7001:7400] <- human[50001:50400]                                # the mistake in the database
dirty <- database
dirty$B <- unique(words(wrong_b))

reads <- rbind(draw_reads(human, 100000)$reads, draw_reads(genomes$C, 200)$reads)
found <- name_reads(reads, dirty)
print(sort(table(found), decreasing = TRUE))

#' **What you see.** Nearly all human reads get no name, as they should. But B is found, with about as many reads as the real species C. If tumours give more human DNA than healthy tissue, then B is "more common in cancer", with a tiny [p-value](../../../docs/terms/p-value.md).
#'
#' How could we notice? Look **where** the reads lie. Reads of a real species come from everywhere in its genome.
#'

#+ where_the_reads_lie
# Where in the genome does each read start? (first word that is found there)
positions <- function(reads, genome) {
  known <- words(genome)
  apply(reads, 1, function(r) {
    place <- match(words(r), known)
    first <- which(!is.na(place))[1]
    place[first] - first + 1
  })
}

course$show_plot("where_the_reads_lie", function() {
  graphics::par(mfrow = c(1, 2))
  for (name in c("C", "B")) {
    place <- positions(reads[found == name, ], if (name == "C") genomes$C else wrong_b)
    covered <- unique(as.vector(outer(place, 0:(READ - 1), "+")))
    covered <- covered[covered >= 1 & covered <= 20000]
    graphics::hist(pmin(pmax(place, 0), 20000), seq(0, 20000, 250), border = NA, col = plots$PALETTE[[if (name == "C") "blue" else "red"]], xlab = "place in the genome", ylab = "reads", main = sprintf("%s: %d reads cover %.0f%% of the genome", name, length(place), 100 * length(covered) / 20000))
  }
}, width = 12, height = 3.8)

#' **What you see.** The reads of C are spread over the genome, and cover more than half of it. The reads of B are piled up in one place, the piece of human DNA, and cover only 3%. **Many reads, but little of the genome: a false find.** The program KrakenUniq (Breitwieser et al. 2018) uses this: it counts how many *different* words of a genome were seen.
#'

#' ## 3. Large genomes get more reads
#'
#' Shotgun reads come from everywhere. So a species with a genome that is twice as long gets twice as many reads for each cell. With $c_k$ cells and the genome length $G_k$:
#'
#' $$
#' \text{share of the reads}_k = \frac{c_k\,G_k}{\sum_j c_j\,G_j} \tag{61.1}
#' $$
#'
#' ### Example 1: From reads to cells
#'
#' **Goal.** Two species have 2 and 6 million bases. We count 1,000 reads of the first and 3,000 of the second. Which one has more cells?
#'

#+ genome_size
reads_seen <- c(1000, 3000)
length_mb <- c(2, 6)
cat("share of the reads:", reads_seen / sum(reads_seen), "  share of the cells:", (reads_seen / length_mb) / sum(reads_seen / length_mb), "\n")

#' **What you see.** Both have the same number of cells. Divide by the length first.
#'
#' Some programs report shares of the reads, others shares of the cells. Sun et al. (2021) show that comparing the two leads to wrong conclusions. Find out what your program reports, and write it down. MetaPhlAn (Blanco-Miguez et al. 2023) uses genes that exist only in one species, and reports shares of cells.
#'

#' ## 4. How deep must we sequence?
#'
#' The **coverage** $C$ says how many reads lie on average over each base. With $N$ reads of length $R$ from one species, and a genome of length $G$:
#'
#' $$
#' C = \frac{N\,R}{G}, \qquad \text{share of the genome that is seen} \approx 1 - e^{-C} \tag{61.2}
#' $$
#'
#' The reads fall at random places, so the number of reads over one base follows a [Poisson](../../../docs/terms/poisson-distribution.md) distribution (Module 04). $e^{-C}$ is the chance of zero reads. (Lander and Waterman (1988) worked out this kind of mathematics for mapping genomes.) We check it, and then use it for a species with 4 million bases in samples of different depth.
#'

#+ depth
for (coverage in c(0.5, 1, 3)) {
  start <- draw_reads(genomes$C, coverage * 20000 / READ)$start
  seen <- length(unique(as.vector(outer(start, 0:(READ - 1), "+")))) / 20000
  cat(sprintf("coverage %g: seen %.0f%%, formula %.0f%%\n", coverage, 100 * seen, 100 * (1 - exp(-coverage))))
}

total <- exp(seq(log(1e5), log(1e9), length.out = 200))
species_share <- c(0.1, 0.01, 0.001, 0.0001)
course$show_plot("depth", function() {
  graphics::par(mar = c(4, 4, 1, 10))
  graphics::matplot(total, sapply(species_share, function(share) 1 - exp(-total * share * 150 / 4e6)), type = "l", lty = 1, lwd = 2, log = "x", col = plots$PALETTE[c("blue", "green", "orange", "red")], xlab = "reads of 150 bases in the sample", ylab = "share of the genome seen")
  graphics::abline(h = 0.95, lty = 3)
  graphics::legend("right", inset = c(-0.36, 0), xpd = TRUE, bty = "n", lwd = 2, col = plots$PALETTE[c("blue", "green", "orange", "red")], legend = sprintf("%.2f%% of the reads", 100 * species_share))
}, width = 8, height = 4)
cat(sprintf("reads needed to see 95%% of a genome: %s if the species has 1%% of the reads, %s if it has 0.1%%\n", format(round(log(20) * 4e6 / 150 / 0.01), big.mark = ","), format(round(log(20) * 4e6 / 150 / 0.001), big.mark = ",")))

#' **What you see.** Each step to a ten times rarer species needs ten times more reads. A species with 1% of the reads needs about 8 million reads, one with 0.1% about 80 million.
#'
#' It depends on the question. To **count** the common species, few reads are enough: Hillmann et al. (2018) got good species and function profiles from human stool with only 0.5 million reads. To put together the **genomes** of rare species, you need very many. And remember the human reads: if 95% of the DNA is human, only 5% of your reads count.
#'

#' ## 5. A genome out of a mixture
#'
#' Can we find the genome of a species that nobody knows? Yes, in two steps.
#'
#' **Assembly.** Reads that overlap are joined to longer pieces, called **contigs**. We get thousands of contigs from all species, mixed up. Assembly stops where the coverage has gaps, and where two strains are nearly the same.
#'
#' **Binning.** Which contigs belong together? Two hints: contigs of one genome have the same **coverage** in each sample, because they come from the same cells. And they have a similar **composition**, for example the share of the bases G and C. CONCOCT (Alneberg et al. 2014) and MetaBAT 2 (Kang et al. 2019) use such hints. A bin is called a **[MAG](../../../docs/terms/metagenome-assembled-genome.md)** (metagenome-assembled genome).
#'
#' We make contigs of five species in eight samples. Species 5 is rare, so 45% of its contigs are missing. Species 3 and 4 are relatives that always live together.
#'

#+ bins
SPECIES <- 5
CONTIGS <- 60
SAMPLES <- 8
log_amount <- matrix(stats::rnorm(SPECIES * SAMPLES, 3, 1), SPECIES)
log_amount[4, ] <- log_amount[3, ] + stats::rnorm(SAMPLES, 0, 0.05)     # species 4 follows species 3
gc <- c(0.35, 0.60, 0.48, 0.485, 0.42)

origin <- rep(1:SPECIES, each = CONTIGS)
log_coverage <- log_amount[origin, ] + matrix(stats::rnorm(length(origin) * SAMPLES, 0, 0.15), length(origin))
gc_contig <- gc[origin] + stats::rnorm(length(origin), 0, 0.012)
marker_contig <- t(sapply(1:SPECIES, function(s) sample(CONTIGS, 100, replace = TRUE) + (s - 1) * CONTIGS))    # 100 genes that each genome has once: on which contig?

present <- !(origin == 5 & stats::runif(length(origin)) < 0.45)
features <- cbind(log_coverage, gc_contig * 20)[present, ]              # 0.05 difference in GC counts like 1 on the log scale
bins <- stats::cutree(stats::hclust(stats::dist(features), "average"), h = 1.5)

course$show_plot("bins", function() {
  graphics::par(mfrow = c(1, 2))
  colours <- plots$PALETTE[c("blue", "orange", "green", "red", "purple")]
  for (title in c("the truth: species", "what we get: bins")) {
    value <- if (title == "what we get: bins") bins else origin[present]
    graphics::plot(exp(log_coverage[present, 1]), gc_contig[present], log = "x", pch = 19, cex = 0.7, col = colours[value], xlab = "coverage in sample 1", ylab = "share of G and C", main = title)
  }
}, width = 12, height = 4.4)
cat("contigs in each bin:", tabulate(bins), "\n")

#' **What you see.** Left: each species is a cloud. Right: the [clustering](../../../docs/terms/clustering.md) finds four bins, not five. Species 3 and 4 sit in one bin, because they look alike in every sample.
#'
#' With real data the left picture does not exist. How do we know if a bin is good? There are genes that nearly every bacterium has **exactly once**. The program CheckM (Parks et al. 2015) looks for such **marker genes**. In a simple form, with $M$ marker genes and $n_m$ copies of marker $m$ in the bin:
#'
#' $$
#' \text{completeness} = \frac{1}{M}\sum_m I(n_m \ge 1) \tag{61.3}
#' $$
#'
#' $$
#' \text{contamination} = \frac{1}{M}\sum_m \max(n_m - 1,\ 0) \tag{61.4}
#' $$
#'
#' A missing marker means a missing piece. A marker that appears twice means that a second genome is in the bin.
#'

#+ quality
contig_number <- which(present)
quality <- lapply(sort(unique(bins)), function(b) {
  here <- contig_number[bins == b]
  copies <- colSums(matrix(marker_contig %in% here, SPECIES))           # copies of each of the 100 markers in this bin
  complete <- mean(copies >= 1)
  contaminated <- mean(pmax(copies - 1, 0))
  label <- if (complete > 0.9 && contaminated < 0.05) "high" else if (complete >= 0.5 && contaminated < 0.10) "medium" else "low"
  data.frame(bin = b, true_species = paste(unique(origin[here]), collapse = ", "), completeness = sprintf("%.0f%%", 100 * complete), contamination = sprintf("%.0f%%", 100 * contaminated), quality = label)
})
print(do.call(rbind, quality), row.names = FALSE)

#' **What you see.** Two bins are complete and clean. The rare species 5 is only about half there, but clean. The bin with species 3 and 4 has every marker twice: contamination of 100%. We could see all this **without** the column "true species".
#'
#' The names follow the standard of Bowers et al. (2017): *high quality* means more than 90% complete and less than 5% contaminated (they also ask for certain RNA genes). *Medium* means at least 50% complete and less than 10% contaminated. Relatives in one sample stay hard: in a large comparison of programs, related strains were still a problem for assembly and binning (Meyer et al. 2022).
#'

#' ## 6. What can the bacteria do?
#'
#' Reads can also be matched to **genes** with a known function, for example "makes butyrate". Long genes get more reads, so divide by the length of the gene, as in RNA-seq. Two words of care:
#'
#' - DNA shows what the bacteria *could* do. Whether they do it needs RNA, proteins or metabolites.
#' - The functions are shares again. All of Module 26 applies.
#'
#' Some programs **guess** the functions from 16S data: they know the species, and look up the genes of its relatives. To show that this works, people compared guess and measurement, and found high correlations. Sun et al. (2020) noticed a problem. We rebuild it: 40 samples, 500 functions. Our "guess" knows only the *average* sample, and **nothing** about the single person.
#'

#+ guessed_functions
common <- stats::rnorm(500, 0, 1.5)                                     # some functions are frequent in everybody, others rare
measured <- t(replicate(40, common + stats::rnorm(500, 0, 0.4)))        # each person differs a little (log scale)
guess <- t(replicate(40, common + stats::rnorm(500, 0, 0.4)))           # says nothing about the person

rank_correlation <- function(a, b) stats::cor(a, b, method = "spearman")
own <- sapply(1:40, function(i) rank_correlation(guess[i, ], measured[i, ]))
other <- sapply(1:40, function(i) rank_correlation(guess[i, ], measured[i %% 40 + 1, ]))
per_function <- sapply(1:500, function(f) rank_correlation(guess[, f], measured[, f]))

course$show_plot("guessed_functions", function() {
  graphics::par(mar = c(4, 14, 1, 1))
  graphics::plot(NA, xlim = c(-0.6, 1), ylim = c(3.4, 0.6), yaxt = "n", xlab = "rank correlation", ylab = "")
  sets <- list(blue = own, orange = other, red = per_function)
  for (row in 1:3) graphics::points(sets[[row]], row + stats::runif(length(sets[[row]]), -0.2, 0.2), pch = 19, cex = 0.5, col = plots$PALETTE[[names(sets)[row]]])
  graphics::abline(v = 0, lty = 2)
  graphics::axis(2, 1:3, c("guess and the same person", "guess and ANOTHER person", "one function, over all persons"), las = 1)
}, width = 8, height = 3.6)
cat(sprintf("average correlation: same person %.2f, another person %.2f, one function over all persons %.2f\n", mean(own), mean(other), mean(per_function)))

#' **What you see.** The guess has a correlation above 0.9 with the right person, and **the same** with a wrong person. It is high because some functions are frequent in everybody. The third row asks the useful question: for one function, does the guess know which person has more of it? No.
#'
#' Sun et al. found this with real data: the correlations stayed high even after the values had been shuffled between the samples. In their better test, the guesses were reasonable for human samples and much worse for others. The general lesson: **check a correlation against a shuffled version** (Module 34).
#'

#' ## 7. Which method for which question?
#'
#' | Question | 16S (Module 60) | Shotgun |
#' |---|---|---|
#' | Which genera are there, in many samples? | good and cheap | good |
#' | Which species, which strains? | limited | better, if known in the database |
#' | What can they do? | only a guess | yes, measured |
#' | New genomes | no | yes, with many reads |
#' | Samples with much human DNA (tissue, blood) | possible | most reads are lost; high risk of false finds |
#'
#' And in both cases:
#'
#' | Situation | Do this |
#' |---|---|
#' | a surprising species | look where its reads lie; look into the negative controls |
#' | human samples | remove human reads carefully, with more than one reference; say how many remain |
#' | shares | say if they are shares of reads or of cells |
#' | genomes from bins | report completeness and contamination |
#' | statistics on the table | everything from Module 26 |
#'
#' Quince et al. (2017) describe the whole way from the sample to the analysis.
#'

#' ## What to take away
#'
#' 1. Shotgun sequencing reads all DNA. It shows species, genes and genomes.
#' 2. A program can only find what is in its database. An unknown species gets the name of a relative.
#' 3. Many reads in one place of a genome are a false find.
#' 4. Long genomes get more reads. Shares of reads are not shares of cells.
#' 5. Rare species need many reads. Completeness and contamination tell you how good a genome is.
#' 6. A high correlation can come from what all samples have in common.
#'
#' ## Sources
#'
#' - Alneberg J, et al. (2014). Binning metagenomic contigs by coverage and composition. *Nature Methods* 11(11):1144-1146. [doi](https://doi.org/10.1038/nmeth.3103)
#' - Blanco-Miguez A, et al. (2023). Extending and improving metagenomic taxonomic profiling with uncharacterized species using MetaPhlAn 4. *Nature Biotechnology* 41(11):1633-1644. [doi](https://doi.org/10.1038/s41587-023-01688-w)
#' - Bowers RM, et al. (2017). Minimum information about a single amplified genome (MISAG) and a metagenome-assembled genome (MIMAG) of bacteria and archaea. *Nature Biotechnology* 35(8):725-731. [doi](https://doi.org/10.1038/nbt.3893)
#' - Breitwieser FP, Baker DN, Salzberg SL (2018). KrakenUniq: confident and fast metagenomics classification using unique k-mer counts. *Genome Biology* 19:198. [doi](https://doi.org/10.1186/s13059-018-1568-0)
#' - Gihawi A, et al. (2023). Major data analysis errors invalidate cancer microbiome findings. *mBio* 14(5):e01607-23. [doi](https://doi.org/10.1128/mbio.01607-23)
#' - Hillmann B, et al. (2018). Evaluating the information content of shallow shotgun metagenomics. *mSystems* 3(6):e00069-18. [doi](https://doi.org/10.1128/mSystems.00069-18)
#' - Kang DD, et al. (2019). MetaBAT 2: an adaptive binning algorithm for robust and efficient genome reconstruction from metagenome assemblies. *PeerJ* 7:e7359. [doi](https://doi.org/10.7717/peerj.7359)
#' - Lander ES, Waterman MS (1988). Genomic mapping by fingerprinting random clones: a mathematical analysis. *Genomics* 2(3):231-239. [PubMed](https://pubmed.ncbi.nlm.nih.gov/3294162/)
#' - Meyer F, et al. (2022). Critical assessment of metagenome interpretation: the second round of challenges. *Nature Methods* 19(4):429-440. [doi](https://doi.org/10.1038/s41592-022-01431-4)
#' - Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW (2015). CheckM: assessing the quality of microbial genomes recovered from isolates, single cells, and metagenomes. *Genome Research* 25(7):1043-1055. [doi](https://doi.org/10.1101/gr.186072.114)
#' - Pasolli E, et al. (2019). Extensive unexplored human microbiome diversity revealed by over 150,000 genomes from metagenomes spanning age, geography, and lifestyle. *Cell* 176(3):649-662. [doi](https://doi.org/10.1016/j.cell.2019.01.001)
#' - Quince C, Walker AW, Simpson JT, Loman NJ, Segata N (2017). Shotgun metagenomics, from sampling to analysis. *Nature Biotechnology* 35(9):833-844. [doi](https://doi.org/10.1038/nbt.3935)
#' - Sun S, Jones RB, Fodor AA (2020). Inference-based accuracy of metagenome prediction tools varies across sample types and functional categories. *Microbiome* 8:46. [doi](https://doi.org/10.1186/s40168-020-00815-y)
#' - Sun Z, et al. (2021). Challenges in benchmarking metagenomic profilers. *Nature Methods* 18(6):618-626. [doi](https://doi.org/10.1038/s41592-021-01141-3)
#' - Wood DE, Lu J, Langmead B (2019). Improved metagenomic analysis with Kraken 2. *Genome Biology* 20:257. [doi](https://doi.org/10.1186/s13059-019-1891-0)
#'
#' **Next:** [Applied 27 Spatial omics: when neighbours are alike](27_spatial_omics.nb.html).
#'
