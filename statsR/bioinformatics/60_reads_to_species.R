#' ---
#' title: "Applied 60 - From reads to species"
#' output: html_notebook
#' ---
#'

#' # Applied 60: From reads to species - OTUs, ASVs and what can go wrong
#'
#' **Curriculum link:** Topic 60
#' ([Topic 60](../../../docs/topics/topic-60-from-reads-to-species-otus-and-asvs.md))
#' **Core modules used:** 04 (counts), 08 (many tests), 18 (clusters), 26 (microbiome).
#'
#' **Reading order:** step 61 of 74, about 90 minutes.
#' **Next:** [Applied 61 Shotgun metagenomics](61_shotgun_metagenomics.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 26 started with a finished table: samples in the rows, bacteria in the columns, reads in the cells. We learned that such a table only knows shares. But who made the table? A sequencer does not give names of bacteria. It gives millions of short pieces of text like `ACGGTTAC...`, and some of them are wrong.
#'
#' This module goes back to the start: **from the reads to the table**. We also learn the words that you need to read a microbiome paper: 16S, [OTU](../../../docs/terms/operational-taxonomic-unit.md), [ASV](../../../docs/terms/amplicon-sequence-variant.md), [chimera](../../../docs/terms/chimeric-sequence.md), negative control, [UniFrac](../../../docs/terms/unifrac.md).
#'
#' **Why care?** Salter et al. (2014) showed that the chemicals in the laboratory contain bacterial DNA themselves. In samples with little DNA, this contamination can take over the result. And Davis et al. (2018) looked again at published data. Their analysis supported the view that there is little evidence for bacteria that live in the placenta: the bacteria that had been found were contaminants.
#'

#' ## What you will learn
#'
#' | Question | Idea |
#' |---|---|
#' | How do we see bacteria at all? | the [16S gene](../../../docs/terms/16s-rrna-gene.md) as a name tag |
#' | Why are there thousands of "species" in ten? | sequencing errors, eq. (60.1) |
#' | How do we remove the errors? | OTUs (groups at 97%) and ASVs (an error model, eq. (60.2)) |
#' | What is a chimera? | two halves of two bacteria |
#' | How does a sequence get a name? | compare short words with a database |
#' | Do reads count cells? | no: gene copies, eq. (60.3) |
#' | Which bacteria came from the laboratory? | contamination, eq. (60.4) |
#' | How different are two samples? | UniFrac uses the family tree, eqs. (60.5) and (60.6) |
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
community <- course$library("community")
plots <- course$library("plots")

course$setup("60_reads_to_species")
set.seed(60)

#' ## 1. The name tag of bacteria
#'
#' Most bacteria cannot be grown easily in the laboratory. So we read their DNA directly. There are two ways:
#'
#' - **16S sequencing** (this module): copy and read one single gene, the **16S rRNA gene**. All bacteria have it. Some parts are nearly the same in all of them, and there the copying can start. Other parts differ between species. They are the name tag.
#' - **Shotgun sequencing** (Module 61): read all DNA in the sample.
#'
#' We make ten species with a piece of the gene of 240 bases. The first and the last 40 bases are the same in all. The species belong to four **genera** (groups of related species). Species 6 is a close relative of species 5 with 4 different bases. Species 10 differs from species 9 by a **single** base.
#'

#+ ten_species
LENGTH <- 240
variable <- 41:200                                                      # only these positions may differ

# A copy of the sequence with n changed bases (0 to 3 stand for A, C, G, T).
mutate <- function(sequence, n) {
  where <- sample(variable, n)
  sequence[where] <- (sequence[where] + sample(1:3, n, replace = TRUE)) %% 4
  sequence
}

ancestor <- sample(0:3, LENGTH, replace = TRUE)
genera <- lapply(1:4, function(g) mutate(ancestor, 25))
genus <- c(1, 1, 1, 2, 2, 2, 3, 3, 4, 4)
species <- t(sapply(genus, function(g) mutate(genera[[g]], 10)))        # one row for each species
species[6, ] <- mutate(species[5, ], 4)
species[10, ] <- mutate(species[9, ], 1)

differences <- apply(species, 1, function(a) apply(species, 1, function(b) sum(a != b)))
course$show_plot("ten_species", function() {
  graphics::image(1:10, 1:10, differences[, 10:1], col = grDevices::hcl.colors(50, "viridis"), axes = FALSE, xlab = "species", ylab = "species", main = "different bases, of 240")
  graphics::axis(1, 1:10)
  graphics::axis(2, 1:10, 10:1, las = 1)
  graphics::text(rep(1:10, 10), rep(10:1, each = 10), differences, cex = 0.8, col = ifelse(differences < 35, "white", "black"))
}, width = 5.6, height = 5.4)

#' **What you see.** Four blocks along the diagonal: the genera. Inside a genus the species differ by about 20 bases, between genera by 50 or more. The two close pairs differ by 4 bases and by 1 base.
#'

#' ## 2. Ten species, thousands of sequences
#'
#' Now we sequence. The machine makes a mistake at each base with the small probability $e = 0.004$. How many reads are perfect? All $L = 240$ bases must be right:
#'
#' $$
#' P(\text{perfect read}) = (1 - e)^L \tag{60.1}
#' $$
#'

#+ sequencing
ERROR <- 0.004
cat(sprintf("perfect reads: %.0f%%\n", 100 * (1 - ERROR)^LENGTH))

# n reads of one template, each base wrong with probability ERROR.
sequence_reads <- function(template, n) {
  reads <- matrix(template, n, LENGTH, byrow = TRUE)
  wrong <- which(stats::runif(n * LENGTH) < ERROR)
  reads[wrong] <- (reads[wrong] + sample(1:3, length(wrong), replace = TRUE)) %% 4
  reads
}

# The different sequences (one row each) and how often each was read, the most common first.
count_sequences <- function(reads) {
  text <- do.call(paste0, as.data.frame(reads))
  count <- sort(table(text), decreasing = TRUE)
  list(sequences = reads[match(names(count), text), ], count = as.vector(count))
}

n_reads <- c(3000, 800, 300, 2000, 1000, 250, 600, 150, 900, 200)
reads <- do.call(rbind, lapply(1:10, function(k) sequence_reads(species[k, ], n_reads[k])))
data <- count_sequences(reads)
cat(sprintf("%s reads from 10 species contain %s different sequences\n", format(nrow(reads), big.mark = ","), format(length(data$count), big.mark = ",")))

#' **What you see.** Only 38% of the reads are perfect. Nearly every other read has its own mistake and looks like a new sequence. If we call each different sequence a species, we find thousands of species in a sample with ten.
#'
#' This also explains why the number of "species" grows with the number of reads (Module 26, section 5): more reads, more mistakes.
#'

#' ## 3. The first answer: OTUs
#'
#' The classic idea: a mistake changes only a few bases. So put sequences that are **at least 97% identical** into one group. Such a group is called an **OTU** (operational taxonomic unit). A simple way to do it:
#'
#' 1. Sort the sequences: the most common one first.
#' 2. The first one starts a group.
#' 3. Each next one joins a group if it is close enough to its first member. If not, it starts a new group.
#'

#+ otus
# Number of different bases between one sequence and each row of a matrix.
distance_to <- function(sequences, s) colSums(t(sequences) != s)

# Greedy groups. Returns the row of the first member of each group, and the group of each sequence.
make_otus <- function(sequences, identity = 0.97) {
  centres <- integer(0)
  group <- integer(nrow(sequences))
  for (i in seq_len(nrow(sequences))) {
    if (group[i] == 0) {                                                # not yet in a group: start one
      near <- distance_to(sequences, sequences[i, ]) <= (1 - identity) * LENGTH
      centres <- c(centres, i)
      group[near & group == 0] <- length(centres)
    }
  }
  list(centres = centres, group = group)
}

# Number of the species with exactly this sequence, or 0.
which_species <- function(sequence) c(which(distance_to(species, sequence) == 0), 0)[1]

groups <- make_otus(data$sequences)
otus <- data.frame(reads = as.vector(rowsum(data$count, groups$group)), first_member_is_species = sapply(groups$centres, function(i) which_species(data$sequences[i, ])))
print(otus[otus$reads > 1, ], row.names = FALSE)
cat("groups with a single read (thrown away):", sum(otus$reads == 1), "\n")

#' **What you see.** From thousands of sequences to 8 groups. (A few reads with many mistakes stay alone. Groups with a single read are thrown away.) But we have ten species: species 6 is hidden in the group of species 5, and species 10 in the group of species 9. They are more than 97% identical.
#'
#' **Is 97% the right number?** It was proposed in 1994, when few sequences were known. Edgar (2018) checked it with the genomes that we have today. The best limit was about 99% for the whole gene and about 100% for a short piece. So 97% puts many different species together.
#'

#' ## 4. The second answer: ASVs
#'
#' If we lower the limit to one base, the errors come back. A better idea is to ask: **is this sequence too common to be a mistake?**
#'
#' Take a common sequence with $n$ reads, and a rarer one that differs from it at $d$ bases. A mistake must hit exactly these $d$ positions, with the right wrong base (one of three), and nothing else. So the expected number of reads that turn into the rarer one by mistake is
#'
#' $$
#' \lambda = n\,(1 - e)^{L - d}\left(\frac{e}{3}\right)^{d} \tag{60.2}
#' $$
#'
#' If we see many more than $\lambda$, the sequence is real. The number of mistakes $X$ follows a [Poisson](../../../docs/terms/poisson-distribution.md) distribution (Module 04). We only look at sequences that we saw at least once, so the [p-value](../../../docs/terms/p-value.md) for $a$ reads is $P(X \ge a \mid X \ge 1) = P(X \ge a)/P(X \ge 1)$. A sequence that passes is called an **ASV** (amplicon sequence variant). This is a simple version of the idea of the program DADA2 (Callahan et al. 2016), which also learns the error rates from the data.
#'
#' ### Example 1: One different base
#'
#' **Goal.** A species has 900 reads. We see another sequence that differs at one base, in 3 reads. Is it real? And if we see it in 60 reads?
#'

#+ one_base
expected <- 900 * (1 - ERROR)^239 * (ERROR / 3)
cat(sprintf("expected by mistake: %.2f reads\n", expected))
for (seen in c(3, 60)) cat(sprintf("%d reads: p = %.2g\n", seen, stats::ppois(seen - 1, expected, lower.tail = FALSE) / stats::ppois(0, expected, lower.tail = FALSE)))

#' **What you see.** Less than one read is expected by mistake. With three reads p = 0.03. That sounds rare, but one sequence has $240 \times 3 = 720$ neighbours with one different base, so several of them will reach three reads by chance (many tests, Module 08). With 60 reads there is no doubt.
#'
#' Now for all sequences, with the [Bonferroni](../../../docs/terms/bonferroni-correction.md) limit (Module 08).
#'

#+ asvs
# Rows of the sequences that are too common to be mistakes of the more common ones.
find_asvs <- function(sequences, count, alpha = 0.05) {
  real <- 1
  for (i in 2:length(count)) {
    if (count[i] < 2) break                                             # sorted: from here on every sequence was seen once
    d <- distance_to(sequences[real, , drop = FALSE], sequences[i, ])
    n <- count[real] / (1 - ERROR)^LENGTH                               # all reads of this parent, with and without mistakes
    expected <- sum(n * (1 - ERROR)^(LENGTH - d) * (ERROR / 3)^d)
    p <- stats::ppois(count[i] - 1, expected, lower.tail = FALSE) / stats::ppois(0, expected, lower.tail = FALSE)
    if (p < alpha / length(count)) real <- c(real, i)
  }
  real
}

asvs <- find_asvs(data$sequences, data$count)
course$show_plot("asvs", function() {
  graphics::par(mar = c(4, 4, 1, 8))
  rank <- seq_along(data$count)
  graphics::plot(rank, data$count, log = "xy", pch = 19, cex = 0.5, col = plots$PALETTE[["light"]], xlab = "different sequences, the most common first", ylab = "reads that are exactly like this")
  graphics::points(rank[asvs], data$count[asvs], pch = 19, cex = 1.2, col = plots$PALETTE[["blue"]])
  graphics::legend("right", inset = c(-0.24, 0), xpd = TRUE, bty = "n", pch = 19, col = plots$PALETTE[c("light", "blue")], legend = c("mistakes", "ASVs"))
}, width = 8, height = 4.2)
cat(length(asvs), "ASVs, these are the species", sort(sapply(asvs, function(i) which_species(data$sequences[i, ]))), "\n")

#' **What you see.** Exactly the ten species, also the pair with a single different base. No mistake got through.
#'
#' **Which one is better?** Callahan et al. (2017) argue for ASVs. An ASV is an exact sequence, so it means the same in every study. An OTU depends on the other sequences in the same data. Schloss (2021) shows the other side. One bacterium can carry several slightly different copies of the 16S gene, and then one genome becomes several ASVs. So an ASV is **not** the same as a species. It can be less, and it can also be more.
#'

#' ## 5. Chimeras: half and half
#'
#' Before the sequencing, the gene is copied many times. Sometimes the copying stops in the middle, and the unfinished piece continues on the gene of *another* species. The result is a **chimera**: left half from one species, right half from another. It is not a small mistake, and it is copied further. So it passes both of our filters.
#'
#' Haas et al. (2011) mixed known bacteria and looked for chimeras. The same chimeras formed again and again in independent experiments, and they looked like new species.
#'

#+ chimeras
chimera <- function(a, b, cut) c(species[a, 1:cut], species[b, (cut + 1):LENGTH])

made <- list(c(1, 4, 110), c(4, 1, 130), c(1, 5, 95), c(4, 9, 120), c(5, 7, 140))
copies_made <- c(120, 100, 90, 80, 70)
mixed <- rbind(reads, do.call(rbind, lapply(1:5, function(k) sequence_reads(chimera(made[[k]][1], made[[k]][2], made[[k]][3]), copies_made[k]))))
data <- count_sequences(mixed)
asvs <- find_asvs(data$sequences, data$count)
groups <- make_otus(data$sequences)
cat(sprintf("with chimeras: %d OTUs and %d ASVs\n", sum(rowsum(data$count, groups$group) > 1), length(asvs)))

#' **What you see.** Five new "species" in both lists.
#'
#' How can we find them? A chimera has two parents, and the parents are usually **more common**, because they were there first. So for each ASV we ask: is there a more common one that fits perfectly from the left, and another one that fits perfectly from the right, and do the two pieces cover the whole sequence?
#'

#+ find_chimeras
# Do the best fit from the left and the best fit from the right, both of more common sequences, cover sequence i?
is_chimera <- function(sequences, count, i) {
  parents <- sequences[count > 1.5 * count[i], , drop = FALSE]
  if (nrow(parents) < 2) return(FALSE)
  same <- t(t(parents) == sequences[i, ])
  left <- max(apply(same, 1, function(s) sum(cumprod(s))))              # equal bases before the first difference
  right <- max(apply(same, 1, function(s) sum(cumprod(rev(s)))))
  left + right >= LENGTH
}

found <- data$sequences[asvs, ]
print(data.frame(reads = data$count[asvs], species = apply(found, 1, which_species),
                 called_chimera = sapply(seq_along(asvs), function(i) is_chimera(found, data$count[asvs], i))), row.names = FALSE)

#' **What you see.** Species 0 means: not one of our ten. Exactly these five are called chimeras. Programs such as UCHIME (Edgar et al. 2011) use the same idea, and also allow some mistakes.
#'

#' ## 6. Give the sequence a name
#'
#' An ASV is only a sequence. For a name we compare it with a **database** of known 16S genes, for example SILVA (Quast et al. 2013). The method of Wang et al. (2007) cuts the sequence into short words of 8 bases. It asks in which genus these words are common. To see how sure the answer is, it repeats this many times with a random part of the words. The share of repeats with the same answer is the **confidence**.
#'
#' Our database knows the genera A, B and C, and three others (E, F, G). Genus D (species 9 and 10) is **missing**.
#'

#+ names
WORD <- 8
# All words of 8 bases, each written as one number.
words <- function(sequence) as.vector(stats::embed(sequence, WORD) %*% 4^(0:(WORD - 1)))

in_database <- c(genera[1:3], lapply(1:3, function(k) mutate(ancestor, 25)))
names(in_database) <- c("A", "B", "C", "E", "F", "G")
known <- lapply(in_database, function(g) lapply(1:20, function(k) words(mutate(g, 10))))         # 20 known relatives for each genus

name_it <- function(sequence, repeats = 200, n_words = 30) {
  w <- words(sequence)
  has_word <- sapply(known, function(relatives) rowSums(sapply(relatives, function(r) w %in% r)))     # word x genus: how many relatives have it
  log_chance <- log((has_word + 0.5) / 21)                                                            # how common is each word in each genus?
  votes <- table(factor(replicate(repeats, names(known)[which.max(colSums(log_chance[sample(length(w), n_words, replace = TRUE), ]))]), levels = names(known)))
  data.frame(name = names(known)[which.max(votes)], confidence = max(votes) / repeats)
}

print(data.frame(species = 1:10, true_genus = c("A", "B", "C", "D")[genus], do.call(rbind, lapply(1:10, function(k) name_it(species[k, ])))), row.names = FALSE)

#' **What you see.** The species of the genera A, B and C get the right name, with a confidence near 1. Species 9 and 10 also get a name, and it is wrong. It has to be wrong, because the right one is not in the database. Only the low confidence warns us. So always set a limit, for example 0.8, and write "unknown" below it.
#'
#' How far down can you go? Wang et al. (2007) give names down to the **genus**. Johnson et al. (2019) show that a short piece of the gene cannot separate species as well as the whole gene. Be careful with species names from short reads.
#'

#' ## 7. Reads are not cells
#'
#' Bacteria have between 1 and about 15 copies of the 16S gene (Kembel et al. 2012). A species with 7 copies gives 7 times as many reads for each cell. With $c_k$ cells and $g_k$ copies per cell, the share of reads of species $k$ is
#'
#' $$
#' \text{share}_k = \frac{c_k\,g_k}{\sum_j c_j\,g_j} \tag{60.3}
#' $$
#'
#' ### Example 2: Equal numbers of cells
#'
#' **Goal.** Three species have the same number of cells, and 1, 4 and 7 copies of the gene. What shares do we see?
#'

#+ copies
copies <- c(1, 4, 7)
cat("share of the cells:", round(rep(1, 3) / 3, 2), "  share of the reads:", round(copies / sum(copies), 2), "\n")

#' **What you see.** Equal numbers of cells give 8%, 33% and 58% of the reads.
#'
#' **Can we divide by the number of copies?** Only if we know it. For many species it must be guessed from relatives, and Louca et al. (2018) found these guesses to be poor. They advise against the correction. So do not say "this species is the most common one". But comparing the *same* species between two groups is fine, because its copy number cancels.
#'

#' ## 8. Bacteria from the laboratory
#'
#' The kits for the DNA extraction contain traces of bacterial DNA, always about the same amount $C$. The sample brings the amount $D$. The share of the contamination is
#'
#' $$
#' \text{share of contamination} = \frac{C}{C + D} \tag{60.4}
#' $$
#'
#' In stool, $D$ is huge and nobody notices. In skin, lung, blood or placenta, $D$ is small. We make 60 samples with very different amounts of DNA. Five bacteria live in the samples, two come from the kit. We also sequence 6 **negative controls**: tubes with water, treated like samples.
#'

#+ contamination
KIT <- 0.03                                                             # ng of DNA from the kit in every tube
real_share <- c(0.4, 0.25, 0.2, 0.1, 0.05)
kit_share <- c(0.7, 0.3)
bacteria <- c(paste("real", 1:5), "kit 1", "kit 2")

# Reads of the seven bacteria for a sample with this amount of DNA (ng).
sequence_sample <- function(dna, depth = 20000) {
  amount <- c(dna * stats::rgamma(5, 20 * real_share) / 20, KIT * stats::rgamma(2, 40 * kit_share) / 40)
  as.vector(stats::rmultinom(1, depth, amount))
}

dna <- 10^stats::runif(60, -2, 1.3)
table_of_reads <- t(sapply(dna, sequence_sample))
water <- t(sapply(rep(0.0001, 6), sequence_sample))
shares <- table_of_reads / rowSums(table_of_reads)

course$show_plot("contamination", function() {
  graphics::par(mfrow = c(1, 2))
  for (k in c(1, 6)) {
    graphics::plot(dna, shares[, k], log = "xy", pch = 19, cex = 0.8, ylim = range(shares[, c(1, 6)]), col = plots$PALETTE[[if (k == 1) "blue" else "red"]], xlab = "DNA in the sample (ng)", ylab = "share of the reads", main = bacteria[k])
  }
  line <- exp(seq(log(0.01), log(20), length.out = 100))
  graphics::lines(line, 0.7 * KIT / (KIT + line), lty = 2)
  graphics::legend("topright", bty = "n", lty = 2, legend = "eq. (60.4)")
}, width = 11, height = 4.2)

#' **What you see.** Left: a bacterium that really lives there. Its share is about the same at most amounts of DNA, and it only falls when the kit takes over. Right: a bacterium from the kit. The less DNA, the larger its share, exactly along the line.
#'
#' This gives two ways to find contamination, both used by the program decontam (Davis et al. 2018): the share **falls with more DNA**, and the bacterium also appears in the **water**. We compute the slope on the log scale, for the samples with more than 0.1 ng. For contamination it should be near $-1$.
#'

#+ slopes
enough <- dna > 0.1
slopes <- sapply(1:7, function(k) stats::coef(stats::lm(log(shares[enough, k] + 1e-5) ~ log(dna[enough])))[[2]])
print(data.frame(slope = round(slopes, 2), share_in_water = round(colSums(water) / sum(water), 3), row.names = bacteria))

#' **What you see.** Two groups, without doubt: the real ones have slopes near 0 and are nearly absent in the water. The kit bacteria have slopes near $-1$ and fill the water.
#'
#' ### Example 3: How contamination becomes a "discovery"
#'
#' **Goal.** 30 patients and 30 controls have the *same* bacteria. But the samples of the patients contain less DNA. What does a test say about the bacterium "kit 1"?
#'

#+ discovery
patients <- sapply(10^stats::rnorm(30, -1.2, 0.3), sequence_sample)[6, ] / 20000
controls <- sapply(10^stats::rnorm(30, -0.6, 0.3), sequence_sample)[6, ] / 20000
cat(sprintf("share of 'kit 1': patients %.0f%%, controls %.0f%%, p = %.1g\n", 100 * mean(patients), 100 * mean(controls), stats::wilcox.test(patients, controls, exact = FALSE)$p.value))

#' **What you see.** A very small p-value for a bacterium that lives in a bottle. More patients would not help: the p-value would become even smaller. What helps are negative controls, a measurement of the DNA amount, and patients and controls mixed on every plate (Module 19). Eisenhofer et al. (2019) give a checklist for samples with little DNA.
#'

#' ## 9. How different are two samples? Use the family tree
#'
#' Module 26 compared samples with the Aitchison distance. It treats all species as equally different. But two species of one genus often are more alike than species of different genera. **UniFrac** (Lozupone and Knight 2005) uses the family tree. It asks: which part of the tree belongs to only *one* of the two samples?
#'
#' $$
#' U = \frac{\sum_i b_i\,\lvert I(x_i > 0) - I(y_i > 0)\rvert}{\sum_i b_i\,I(x_i + y_i > 0)} \tag{60.5}
#' $$
#'
#' where the sum goes over the branches $i$ of the tree, $b_i$ is the length of the branch, $x_i$ and $y_i$ are the shares of the reads of sample one and two that sit below this branch, and $I$ is 1 if the condition is true, otherwise 0. $U = 0$: the same species. $U = 1$: no common branch.
#'
#' This version only asks "present or not". The **weighted** version (Lozupone et al. 2007) uses the shares:
#'
#' $$
#' W = \frac{\sum_i b_i\,\lvert x_i - y_i\rvert}{\sum_i b_i\,(x_i + y_i)} \tag{60.6}
#' $$
#'

#+ unifrac
# Saved in the course library as biostat/community.R
# UniFrac distance of two samples (eqs. (60.5) and (60.6)).
#   x, y     reads of each species in the two samples
#   lengths  length of each branch of the tree
#   below    branches x species, 1 if the species sits below the branch
unifrac <- function(x, y, lengths, below, weighted = FALSE) {
  x <- as.vector(below %*% (x / sum(x)))
  y <- as.vector(below %*% (y / sum(y)))
  if (weighted) return(sum(lengths * abs(x - y)) / sum(lengths * (x + y)))
  sum(lengths * ((x > 0) != (y > 0))) / sum(lengths * ((x > 0) | (y > 0)))
}

#' ### Example 4: UniFrac by hand
#'
#' **Goal.** Four species: P and Q are close relatives, R and S are close relatives. Sample one contains only P. We compare it with a sample that contains only Q, and with one that contains only R. In both cases no species is shared.
#'

#+ tree
course$show_plot("tree", function() {
  graphics::par(mar = c(0, 0, 2, 0))
  graphics::plot(NA, xlim = c(-0.2, 5.4), ylim = c(-0.4, 3.6), axes = FALSE, xlab = "", ylab = "", main = "family tree with branch lengths")
  graphics::segments(4, 3:0, 5, 3:0, lwd = 3, col = plots$PALETTE[["blue"]])
  graphics::segments(0, c(2.5, 0.5), 4, c(2.5, 0.5), lwd = 3, col = plots$PALETTE[["orange"]])
  graphics::segments(c(4, 4, 0), c(2, 0, 0.5), c(4, 4, 0), c(3, 1, 2.5))
  graphics::text(5.2, 3:0, c("P", "Q", "R", "S"), cex = 1.3)
  graphics::text(4.5, 3:0 + 0.2, "1")
  graphics::text(2, c(2.7, 0.7), "4")
}, width = 6, height = 3.4)

lengths <- c(1, 1, 1, 1, 4, 4)
below <- rbind(diag(4), c(1, 1, 0, 0), c(0, 0, 1, 1))
cat(sprintf("only P against only Q: UniFrac %.2f\n", unifrac(c(10, 0, 0, 0), c(0, 10, 0, 0), lengths, below)))
cat(sprintf("only P against only R: UniFrac %.2f\n", unifrac(c(10, 0, 0, 0), c(0, 0, 10, 0), lengths, below)))
cat(sprintf("P 90, Q 10 against P 10, Q 90: unweighted %.2f, weighted %.2f\n", unifrac(c(90, 10, 0, 0), c(10, 90, 0, 0), lengths, below), unifrac(c(90, 10, 0, 0), c(10, 90, 0, 0), lengths, below, weighted = TRUE)))

#' **What you see.** P against Q: the long branch (length 4) is shared, and only the two short ones differ, so $U = (1 + 1)/(1 + 1 + 4) = 0.33$. P against R: nothing is shared, $U = 1$. In the last line the same two species are present in both samples, so the unweighted version gives 0. The weighted version sees that their shares differ.
#'
#' **Which one?** They answer different questions: *who is there* or *how much of each*. Lozupone et al. (2007) show that the two can lead to very different conclusions with the same data. Choose before you look, and report both if you can. Remember that "who is there" depends on the number of reads, and on contamination.
#'

#' ## 10. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | planning a study | negative controls in each batch, a mixture of known bacteria, measure the DNA amount |
#' | new data | ASVs, unless you must match older OTU tables |
#' | many rare "species" | think of errors and chimeras first |
#' | names | say which database and version; use a limit for the confidence |
#' | samples with little DNA | check slope and water; do not trust a finding without controls |
#' | "the most common species is ..." | careful: gene copies, eq. (60.3) |
#' | comparing whole samples | UniFrac or Aitchison distance; then [PERMANOVA](../../../docs/terms/permanova.md) (Module 26) |
#'
#' Knight et al. (2018) describe good practice for the whole way, from the design to the statistics.
#'

#' ## What to take away
#'
#' 1. The table of counts is already the result of many decisions.
#' 2. Most "new species" in raw data are sequencing errors or chimeras.
#' 3. An OTU is a group of similar sequences. An ASV is one exact sequence. Neither is a species.
#' 4. A name is only as good as the database.
#' 5. Little DNA means much contamination. Without negative controls you cannot see it.
#'
#' ## Sources
#'
#' - Callahan BJ, et al. (2016). DADA2: high-resolution sample inference from Illumina amplicon data. *Nature Methods* 13(7):581-583. [doi](https://doi.org/10.1038/nmeth.3869)
#' - Callahan BJ, McMurdie PJ, Holmes SP (2017). Exact sequence variants should replace operational taxonomic units in marker-gene data analysis. *ISME Journal* 11(12):2639-2643. [doi](https://doi.org/10.1038/ismej.2017.119)
#' - Davis NM, Proctor DM, Holmes SP, Relman DA, Callahan BJ (2018). Simple statistical identification and removal of contaminant sequences in marker-gene and metagenomics data. *Microbiome* 6:226. [doi](https://doi.org/10.1186/s40168-018-0605-2)
#' - Edgar RC (2018). Updating the 97% identity threshold for 16S ribosomal RNA OTUs. *Bioinformatics* 34(14):2371-2375. [doi](https://doi.org/10.1093/bioinformatics/bty113)
#' - Edgar RC, Haas BJ, Clemente JC, Quince C, Knight R (2011). UCHIME improves sensitivity and speed of chimera detection. *Bioinformatics* 27(16):2194-2200. [doi](https://doi.org/10.1093/bioinformatics/btr381)
#' - Eisenhofer R, et al. (2019). Contamination in low microbial biomass microbiome studies: issues and recommendations. *Trends in Microbiology* 27(2):105-117. [doi](https://doi.org/10.1016/j.tim.2018.11.003)
#' - Haas BJ, et al. (2011). Chimeric 16S rRNA sequence formation and detection in Sanger and 454-pyrosequenced PCR amplicons. *Genome Research* 21(3):494-504. [doi](https://doi.org/10.1101/gr.112730.110)
#' - Johnson JS, et al. (2019). Evaluation of 16S rRNA gene sequencing for species and strain-level microbiome analysis. *Nature Communications* 10:5029. [doi](https://doi.org/10.1038/s41467-019-13036-1)
#' - Kembel SW, Wu M, Eisen JA, Green JL (2012). Incorporating 16S gene copy number information improves estimates of microbial diversity and abundance. *PLoS Computational Biology* 8(10):e1002743. [doi](https://doi.org/10.1371/journal.pcbi.1002743)
#' - Knight R, et al. (2018). Best practices for analysing microbiomes. *Nature Reviews Microbiology* 16(7):410-422. [doi](https://doi.org/10.1038/s41579-018-0029-9)
#' - Louca S, Doebeli M, Parfrey LW (2018). Correcting for 16S rRNA gene copy numbers in microbiome surveys remains an unsolved problem. *Microbiome* 6:41. [doi](https://doi.org/10.1186/s40168-018-0420-9)
#' - Lozupone C, Knight R (2005). UniFrac: a new phylogenetic method for comparing microbial communities. *Applied and Environmental Microbiology* 71(12):8228-8235. [doi](https://doi.org/10.1128/AEM.71.12.8228-8235.2005)
#' - Lozupone CA, Hamady M, Kelley ST, Knight R (2007). Quantitative and qualitative beta diversity measures lead to different insights into factors that structure microbial communities. *Applied and Environmental Microbiology* 73(5):1576-1585. [doi](https://doi.org/10.1128/AEM.01996-06)
#' - Quast C, et al. (2013). The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Research* 41:D590-D596. [doi](https://doi.org/10.1093/nar/gks1219)
#' - Salter SJ, et al. (2014). Reagent and laboratory contamination can critically impact sequence-based microbiome analyses. *BMC Biology* 12:87. [doi](https://doi.org/10.1186/s12915-014-0087-z)
#' - Schloss PD (2021). Amplicon sequence variants artificially split bacterial genomes into separate clusters. *mSphere* 6(4):e00191-21. [doi](https://doi.org/10.1128/mSphere.00191-21)
#' - Wang Q, Garrity GM, Tiedje JM, Cole JR (2007). Naive Bayesian classifier for rapid assignment of rRNA sequences into the new bacterial taxonomy. *Applied and Environmental Microbiology* 73(16):5261-5267. [doi](https://doi.org/10.1128/AEM.00062-07)
#'
#' **Next:** [Applied 61 Shotgun metagenomics](61_shotgun_metagenomics.nb.html).
#'
