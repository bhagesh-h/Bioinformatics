#' ---
#' title: "Applied 28b - Survival and gene markers"
#' output: html_notebook
#' ---
#'

#' # Applied 28b: Survival and gene markers
#'
#' **Curriculum link:** Topic 28, equations (28.6)-(28.12)
#' ([Topic 28](../../../docs/topics/topic-28-time-course-longitudinal-and-survival-data.md))
#' **Core modules used:** 28a (survival), 08 (many tests), 31 (validation), 32 (causes).
#'
#' **Reading order:** step 55 of 72, about 75 minutes.
#' **Next:** [Applied 54 Aging clocks and mortality scores](54_aging_clocks.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** In Module 28a we compared two groups with [Kaplan-Meier curves](../../../docs/terms/kaplan-meier-curve.md) and the Cox model. In Module 31 we saw how a prediction can flatter itself. Now we have thousands of genes and want to know: which ones tell us how long a patient will live?
#'
#' Two true stories show what can happen.
#'
#' - Paik et al. (2004) made a score from 21 genes for women with breast cancer. In 668 patients, the cancer came back within 10 years in 6.8% of the low-risk group and in 30.5% of the high-risk group.
#' - Venet et al. (2011) tested gene lists that have nothing to do with cancer, for example one about laughing after a meal. They "predicted" survival too. Of the lists with more than 100 *random* genes, more than 90% did.
#'
#' How can both be true? We build such data and find out.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | a Cox model for each gene, eqs. (28.9)-(28.10) | one function for all genes |
#' | why random gene lists work | comparing with random lists, adjusting for growth |
#' | why the "best" cut-point is a trap | trying many cuts |
#' | the C-index | counting pairs of patients |
#' | prognostic or predictive? | the [interaction](../../../docs/terms/interaction.md) with the treatment |
#' | [immortal time](../../../docs/terms/selection-bias-and-immortal-time.md) | a landmark |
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
survival_course <- course$library("survival")     # the package `survival` has the same name

course$setup("28b_survival_biomarkers")
set.seed(28)

#' ## 1. The patients
#'
#' 300 patients, 1000 genes. Behind the scenes there is one hidden thing: how fast the tumour **grows**. It makes the risk of death higher: the [hazard](../../../docs/terms/hazard-and-hazard-ratio.md) is multiplied by 1.8 for each SD of growth. 400 of the 1000 genes follow the growth, some closely and some only a little. No gene has any own effect on survival.
#'
#' We watch each patient for 3 to 10 years. Who is still alive then is *[censored](../../../docs/terms/censoring.md)* (Module 28a).
#'

#+ three_curves
patients <- 300
number <- 1000
growth <- stats::rnorm(patients)
follows <- c(stats::runif(400, 0.2, 0.8), numeric(600))                                  # correlation of each gene with the growth
genes <- outer(growth, follows) + sweep(matrix(stats::rnorm(patients * number), patients), 2, sqrt(1 - follows^2), "*")

# Time to death or end of watching, and whether the death was seen.
live <- function(log_hazard, rate = 0.12, first = 3, last = 10) {
  death <- stats::rexp(length(log_hazard), rate * exp(log_hazard))
  end <- stats::runif(length(log_hazard), first, last)
  list(time = pmin(death, end), seen = death <= end)
}

watched <- live(log(1.8) * growth)
time <- watched$time
seen <- watched$seen
cat(sum(seen), "deaths among", patients, "patients\n")

best <- genes[, which.max(follows)]                                                      # the gene closest to the growth
third <- findInterval(best, stats::quantile(best, c(1, 2) / 3)) + 1

draw_curve <- function(time, seen, ...) {
  curve <- survival_course$kaplan_meier(time, seen)
  graphics::lines(c(0, curve$time), c(1, curve$survival), type = "s", lwd = 2, ...)
}

course$show_plot("three_curves", function() {
  graphics::par(mar = c(9, 6, 1, 1))
  colours <- plots$PALETTE[c("blue", "grey", "red")]
  graphics::plot(NULL, xlim = c(0, 10), ylim = c(0, 1), xlab = "years", ylab = "part alive")
  for (g in 1:3) {
    draw_curve(time[third == g], seen[third == g], col = colours[g])
    counts <- sapply(seq(0, 8, 2), function(t) sum(time[third == g] >= t))
    graphics::mtext(counts, side = 1, line = 4.5 + g, at = seq(0, 8, 2), col = colours[g])
  }
  graphics::mtext("still watched:", side = 1, line = 4.5, at = 0, adj = 0.3)
  graphics::legend("topright", bty = "n", lwd = 2, col = colours, legend = paste(c("low", "middle", "high"), "expression"))
}, width = 7.5, height = 5.4)

#' **What you see.** Patients with a high value of this gene die earlier. Under the plot stands how many patients are still watched. At the right end the curves rest on few people, so do not trust the last steps too much.
#'

#' ## 2. A Cox model for each gene
#'
#' For one gene the model says (eq. (28.9)):
#'
#' $$h_i(t) = h_0(t)\, e^{\beta x_i}$$
#'
#' where $h_i(t)$ is the hazard of patient $i$, $h_0(t)$ the hazard of an average patient, $x_i$ the value of the gene in SD units, and $e^\beta$ the hazard ratio for one SD. We find $\beta$ as in Module 28a: at each death, compare the patient who died with all who were still at risk (eq. (28.10)). The next function does this for all genes at once.
#'

#+ cox_each_gene
# Saved in the course library as biostat/survival.R
# One Cox model per column of X (eqs. (28.9)-(28.10)); assumes no two deaths at the same time.
# Returns the log hazard ratio per unit, its standard error and the p-value of each column.
cox_each_gene <- function(time, seen, X, rounds = 6) {
  X <- as.matrix(X) * 1
  order <- order(-time)                                                                  # longest time first: a running sum is then the risk set
  died <- seen[order]
  X <- sweep(X[order, , drop = FALSE], 2, colMeans(X))
  running <- function(M) matrix(apply(M, 2, cumsum), nrow(M))[died, , drop = FALSE]
  beta <- numeric(ncol(X))
  for (round in seq_len(rounds)) {                                                       # Newton steps
    weight <- exp(sweep(X, 2, beta, "*"))
    total <- running(weight)
    mean <- running(weight * X) / total
    information <- colSums(running(weight * X^2) / total - mean^2)
    beta <- beta + colSums(X[died, , drop = FALSE] - mean) / information
  }
  se <- 1 / sqrt(information)
  data.frame(log_hr = beta, se = se, p = 2 * stats::pnorm(-abs(beta / se)))
}

#+ all_genes
z <- scale(genes)
result <- cox_each_gene(time, seen, z)
package <- survival::coxph(survival::Surv(time, seen) ~ z[, 1])
cat(sprintf("gene 1: hazard ratio %.3f, survival::coxph %.3f\n", exp(result$log_hr[1]), exp(stats::coef(package))))

found <- stats::p.adjust(result$p, "BH") < 0.05
cat("found:", sum(found[1:400]), "of 400 genes that follow the growth,", sum(found[401:number]), "of the 600 others\n")

course$show_plot("all_genes", function() {
  follower <- seq_len(number) <= 400
  graphics::plot(exp(result$log_hr), -log10(result$p), pch = 19, cex = 0.5, col = plots$PALETTE[ifelse(follower, "red", "grey")], xlab = "hazard ratio for one SD", ylab = "-log10 p")
  graphics::legend("topleft", bty = "n", pch = 19, col = plots$PALETTE[c("grey", "red")], legend = c("other genes", "genes that follow the growth"))
}, width = 7, height = 4.4)

#' **What you see.** The function agrees with the package. About 7 of 10 genes that follow the growth are found, and only a few of the others.
#'
#' But remember how we made the data: no gene has an own effect. All these genes are only *signs* of one thing, the growth. The list looks like hundreds of discoveries. It is one.
#'

#' ## 3. Random gene lists predict survival
#'
#' Now we do what Venet et al. did. We draw genes at random, average them to a score, and test the score. We do it 300 times for each list size.
#'
#' Then we repeat it after **adjusting** for growth: we measure the growth with 30 known growth genes, and subtract from each score the part that this measure explains (a regression, Module 9).
#'

#+ random_lists
known <- order(-follows)[1:30]                                                           # genes known to follow the growth, as from a textbook
growth_score <- drop(scale(rowMeans(z[, known])))
others <- setdiff(seq_len(number), known)

random_lists <- function(size, lists = 300) {
  scores <- scale(replicate(lists, rowMeans(z[, sample(others, size), drop = FALSE])))
  adjusted <- scores - outer(growth_score, drop(growth_score %*% scores) / (patients - 1))
  sapply(list("random list" = scores, "adjusted for growth" = adjusted), function(s) mean(cox_each_gene(time, seen, s)$p < 0.05))
}

sizes <- c(1, 10, 50, 200)
random <- t(sapply(sizes, random_lists))
rownames(random) <- sizes
print(round(random, 2))

course$show_plot("random_lists", function() {
  graphics::barplot(t(random), beside = TRUE, border = NA, col = plots$PALETTE[c("red", "blue")], ylim = c(0, 1), names.arg = ifelse(sizes > 1, paste(sizes, "genes"), "1 gene"), ylab = "lists with p < 0.05")
  graphics::abline(h = 0.05, lty = 2)
  graphics::legend("topleft", bty = "n", fill = plots$PALETTE[c("red", "blue")], border = NA, legend = colnames(random))
}, width = 7, height = 4.2)

#' **What you see.** A single random gene is linked to survival in about 1 of 3 cases. With 50 random genes the score works *always*. After adjusting for growth only the usual 5% are left.
#'
#' **Why.** One gene follows the growth only a little, with much noise. In an average of 50 genes the noise cancels, but the growth stays, because many genes share it. So nearly every long list measures the growth.
#'
#' In the study of Venet et al. more than half of the genes in breast cancer were linked to a growth marker, and 28 of 47 published gene lists were not better than random lists of the same size. So "our list predicts survival" says nothing about the biology of the list. Ask two more questions: is it better than random lists of the same
#' size? Does it add something to what we already know, such as growth, stage and age?
#'

#' ## 4. The "best" cut-point
#'
#' Doctors like two groups: high and low. But where to cut? Many papers try all cuts and take the one with the smallest [p-value](../../../docs/terms/p-value.md). We do this with 1000 markers that are pure noise.
#'

#+ best_cut
noise <- matrix(stats::rnorm(patients * 1000), patients)
cuts <- seq(0.2, 0.8, by = 0.05)
p_cut <- sapply(cuts, function(cut) cox_each_gene(time, seen, sweep(noise, 2, apply(noise, 2, stats::quantile, cut), ">"))$p)
smallest <- apply(p_cut, 1, min)
cat(sprintf("false alarms: cut fixed at the median %.2f, best of %d cuts %.2f\n", mean(p_cut[, 7] < 0.05), length(cuts), mean(smallest < 0.05)))

one_marker_study <- function() {
  marker <- stats::rnorm(patients)
  watched <- live(log(1.25) * marker)
  cox_each_gene(watched$time, watched$seen, cbind(marker, marker > stats::median(marker)))$p < 0.05
}

power <- rowMeans(replicate(500, one_marker_study()))
cat(sprintf("a real marker (hazard ratio 1.25) is found: as a number %.2f, cut at the median %.2f\n", power[1], power[2]))

course$show_plot("best_cut", function() {
  graphics::hist(smallest, seq(0, 1, 0.05), col = plots$PALETTE[["red"]], border = "white", main = "", xlab = "p-value of a marker that is pure noise", ylab = "markers")
  graphics::hist(p_cut[, 7], seq(0, 1, 0.05), col = NA, border = plots$PALETTE[["blue"]], lwd = 2, add = TRUE)
  graphics::legend("topright", bty = "n", fill = c(plots$PALETTE[["red"]], NA), border = c(NA, plots$PALETTE[["blue"]]), legend = c("best cut", "cut at the median"))
}, width = 7.5, height = 4)

#' **What you see.** With one fixed cut the false alarms are at 5%, as they should be. With the best of 13 cuts they are at about 25%.
#'
#' And cutting costs [power](../../../docs/terms/power.md), even if done honestly. A real marker is found in about 3 of 4 studies as a number, but only in 58% after cutting it at the median. The cut throws away who is far from the middle and who is close to it.
#'
#' Royston et al. (2006) say the same in the title of their paper: cutting is "a bad idea". Keep the marker as a number. If a doctor needs a cut, choose it before, and test it in new patients.
#'

#' ## 5. How good is a risk score?
#'
#' The **C-index** is the [AUC](../../../docs/terms/auc.md) (Module 31) for survival. Take two patients. Did the one with the higher score die first? The C-index is the part of all usable pairs where this is true:
#'
#' $$C = \frac{\#\{(i,j): T_i < T_j,\ i \text{ died},\ s_i > s_j\}}{\#\{(i,j): T_i < T_j,\ i \text{ died}\}}$$
#'
#' where $T_i$ is the time and $s_i$ the score of patient $i$. A coin gives 0.5, a perfect order gives 1.
#'

#+ c_index
# Saved in the course library as biostat/survival.R
# Part of the usable pairs in which the patient with the higher score died first (ties count one half).
c_index <- function(time, seen, score) {
  usable <- outer(time, time, "<") & seen
  better <- outer(score, score, ">") + 0.5 * outer(score, score, "==")
  sum(usable * better) / sum(usable)
}

#' ### Example 1: The C-index by hand
#'
#' **Goal.** Four patients: A died after 2 years (score 0.9), B died after 4 years (score 0.3), C was alive at 5 years and then lost (score 0.6), D died after 7 years (score 0.1). Compute the C-index.
#'

#+ example_1
cat("C-index:", c_index(c(2, 4, 5, 7), c(TRUE, TRUE, FALSE, TRUE), c(0.9, 0.3, 0.6, 0.1)), "\n")

#' **What you see.** 0.8.
#'
#' **Why.** Usable pairs are A-B, A-C, A-D, B-C and B-D. The pair C-D is not usable: we do not know if C died before D. Only B-C is in the wrong order: C lived longer but had the higher score. So 4 of 5.
#'
#' Now we build a score: take the 50 genes with the smallest p-values, and add them up with their log hazard ratios as weights. We use 200 patients to build and 100 to test, and repeat this 40 times. We also do the same with 1000 genes that are pure noise.
#'

#+ splits
# Score of all patients: the genes are chosen with the patients `choose`, the weights come from `fit`.
build <- function(X, choose, fit) {
  top <- order(cox_each_gene(time[choose], seen[choose], X[choose, ])$p)[1:50]
  drop(X[, top] %*% cox_each_gene(time[fit], seen[fit], X[fit, top])$log_hr)
}

one_split <- function() {
  shuffled <- sample(patients)
  old <- shuffled[1:200]
  new <- shuffled[201:patients]
  quality <- function(rows, score) c_index(time[rows], seen[rows], score[rows])
  one_kind <- function(X) {
    honest <- build(X, old, old)
    leak <- build(X, seq_len(patients), old)
    c(quality(old, honest), quality(new, leak), quality(new, honest))
  }
  cbind("real genes" = one_kind(z), "noise" = one_kind(matrix(stats::rnorm(patients * number), patients)), "growth score alone" = c(quality(old, growth_score), NA, quality(new, growth_score)))
}

splits <- Reduce(`+`, replicate(40, one_split(), simplify = FALSE)) / 40
rownames(splits) <- c("the same patients", "new patients, but they helped to choose genes", "new patients")
course$show_table(as.data.frame(splits), digits = 2)

#' **What you see.** The noise shows the size of the lie. In the same patients the score looks excellent, although there is nothing to find. New patients who helped to choose the genes still give a good value. Only truly new patients tell the truth: 0.5, a coin.
#'
#' The real genes keep a value of about 0.66 in new patients. But look at the last column: the simple growth score does the same. Our 50 genes added nothing.
#'
#' Michiels et al. (2005) repeated seven large published studies with many random splits. The chosen genes changed strongly from split to split, and in five of the seven studies the prediction was not better than chance.
#'
#' **Limits of the C-index.** It only looks at the order, not at the size of the risk. It also depends on how long people were watched; Uno et al. (2011) give a version without this problem. For a question like "what is the risk of death within 10 years?" it can even prefer the wrong model, and the AUC at 10 years is better (Blanche et al. 2019).
#'

#' ## 6. Prognostic or predictive?
#'
#' These two words sound alike, but they answer different questions:
#'
#' - A **prognostic** marker tells how the disease will go, with any treatment.
#' - A **predictive** marker tells who has a benefit from *this* treatment.
#'
#' We simulate a [randomised](../../../docs/terms/randomisation.md) trial with 2000 patients. With marker A the risk is doubled, with and without the drug, and the drug helps all of them the same. Marker B does nothing alone, but the drug works only in patients who have it.
#'

#+ two_kinds_of_marker
size <- 2000
drug <- stats::runif(size) < 0.5
marker_a <- stats::runif(size) < 0.5
marker_b <- stats::runif(size) < 0.5
trials <- list("marker A" = list(marker = marker_a, watched = live(log(2) * marker_a + log(0.6) * drug, rate = 0.15)),
               "marker B" = list(marker = marker_b, watched = live(log(0.4) * (drug & marker_b), rate = 0.15)))

rows <- t(sapply(trials, function(trial) {
  effect <- function(rows, of) cox_each_gene(trial$watched$time[rows], trial$watched$seen[rows], of[rows])
  absent <- effect(!trial$marker, drug)
  present <- effect(trial$marker, drug)
  change <- (present$log_hr - absent$log_hr) / sqrt(absent$se^2 + present$se^2)
  c("marker, without drug" = exp(effect(!drug, trial$marker)$log_hr), "drug, marker absent" = exp(absent$log_hr), "drug, marker present" = exp(present$log_hr), "p of the interaction" = 2 * stats::pnorm(-abs(change)))
}))

course$show_plot("two_kinds_of_marker", function() {
  graphics::par(mfrow = c(1, 2))
  kinds <- expand.grid(drug = c(FALSE, TRUE), marker = c(FALSE, TRUE))
  colours <- plots$PALETTE[ifelse(kinds$marker, "red", "blue")]
  for (name in names(trials)) {
    trial <- trials[[name]]
    graphics::plot(NULL, xlim = c(0, 10), ylim = c(0, 1), main = name, xlab = "years", ylab = "part alive")
    for (k in 1:4) {
      use <- trial$marker == kinds$marker[k] & drug == kinds$drug[k]
      draw_curve(trial$watched$time[use], trial$watched$seen[use], col = colours[k], lty = 2 - kinds$drug[k])
    }
  }
  graphics::legend("topright", bty = "n", cex = 0.85, lwd = 2, col = colours, lty = 2 - kinds$drug, legend = paste0("marker ", ifelse(kinds$marker, "present", "absent"), ", ", ifelse(kinds$drug, "drug", "no drug")))
}, width = 12, height = 4.8)
course$show_table(as.data.frame(rows), digits = 3)

#' **What you see.** The first three columns are hazard ratios. Marker A: patients with the marker die earlier, but the distance between "drug" and "no drug" is similar for both. It is prognostic. Marker B: without the drug it makes no real difference, but only patients with it gain from the drug. It is predictive.
#'
#' So a marker with a strong link to survival may be useless for choosing a drug. Ballman (2015) gives the rule: to show that a marker is predictive you need patients with and without the drug, best randomised, and a test of the **interaction**. The 21-gene score from the beginning was tested in this way later: Sparano et al. (2018) randomised 6711
#' women with a middle score. Without chemotherapy they did about as well as with it, except for some women of 50 years or younger.
#'

#' ## 7. Immortal time
#'
#' "Patients whose tumour became smaller lived longer. So the drug works!" This sounds good, but it is a trap. To be a *responder* you must live long enough to respond. The time until the response is called **immortal**: a responder cannot have died in it.
#'
#' We simulate patients where the response has *no* effect on survival, and compare in two ways. (1) From the start. (2) From a **landmark**: choose one time, here 1 year. Take only patients who are alive then, sort them by what happened *before* it, and count time from there.
#'

#+ immortal_time
response_study <- function(n = 400) {
  death <- stats::rexp(n, 1 / 5)
  response <- stats::rexp(n, 1 / 2)
  time <- pmin(death, 10)
  data.frame(time = time, seen = death <= 10, ever = response < time, early = response < 1)
}

both_ways <- function(study) {
  alive <- study[study$time > 1, ]
  start <- cox_each_gene(study$time, study$seen, study$ever)
  landmark <- cox_each_gene(alive$time - 1, alive$seen, alive$early)
  c(exp(start$log_hr), start$p < 0.05, exp(landmark$log_hr), landmark$p < 0.05)
}

many <- rowMeans(replicate(300, both_ways(response_study())))
cat(sprintf("from the start:    average hazard ratio %.2f, false alarms %.2f\n", many[1], many[2]))
cat(sprintf("from the landmark: average hazard ratio %.2f, false alarms %.2f\n", many[3], many[4]))

study <- response_study()
alive <- study[study$time > 1, ]
course$show_plot("immortal_time", function() {
  graphics::par(mfrow = c(1, 2))
  colours <- plots$PALETTE[c("green", "grey")]
  draw <- function(time, seen, group, title) {
    graphics::plot(NULL, xlim = c(0, 10), ylim = c(0, 1), main = title, xlab = "years", ylab = "part alive")
    draw_curve(time[group], seen[group], col = colours[1])
    draw_curve(time[!group], seen[!group], col = colours[2])
  }
  draw(study$time, study$seen, study$ever, "from the start")
  graphics::legend("topright", bty = "n", lwd = 2, col = colours, legend = c("responders", "non-responders"))
  draw(alive$time - 1, alive$seen, alive$early, "from the landmark at 1 year")
}, width = 12, height = 4.4)

#' **What you see.** Counted from the start, responders seem to have a much lower risk, in every study. Nothing of it is true. From the landmark the hazard ratio is 1 and the false alarms are near 5%.
#'
#' This error is old and still common. Anderson et al. (1983) described it for the response of tumours. Suissa (2008) found it in studies of medicines: the longer the immortal time, the larger the false benefit. Dafni (2011) explains the landmark method and its limits: the result is only about patients who reached the landmark.
#'

#' ## 8. What to do when
#'
#' | Situation | Do this |
#' |---|---|
#' | many genes, one survival time | one Cox model per gene, adjusted p-values |
#' | a gene list "predicts survival" | compare with random lists; adjust for growth, stage and age |
#' | somebody wants two groups | keep the number; or fix the cut before you look |
#' | a risk score | C-index in new patients; the choice of genes must not see them |
#' | "who should get the drug?" | a randomised comparison and the interaction |
#' | groups defined by something that happens later | a landmark, or a marker that changes with time in the Cox model |
#' | writing the paper | follow REMARK, the guideline for tumour markers (McShane et al. 2005) |
#'

#' ## What to take away
#'
#' 1. Hundreds of genes can be signs of one hidden thing.
#' 2. In such data random lists predict survival too. Compare with them.
#' 3. The best of many cuts is a false friend.
#' 4. Prognostic is not predictive.
#' 5. Never sort patients by the future.
#'
#' ## Sources
#'
#' - Anderson JR, Cain KC, Gelber RD (1983). Analysis of survival by tumor response. *Journal of Clinical Oncology* 1(11):710-719. [doi](https://doi.org/10.1200/JCO.1983.1.11.710)
#' - Ballman KV (2015). Biomarker: predictive or prognostic? *Journal of Clinical Oncology* 33(33):3968-3971. [doi](https://doi.org/10.1200/JCO.2015.63.3651)
#' - Blanche P, Kattan MW, Gerds TA (2019). The c-index is not proper for the evaluation of t-year predicted risks. *Biostatistics* 20(2):347-357. [doi](https://doi.org/10.1093/biostatistics/kxy006)
#' - Dafni U (2011). Landmark analysis at the 25-year landmark point. *Circulation: Cardiovascular Quality and Outcomes* 4(3):363-371. [doi](https://doi.org/10.1161/CIRCOUTCOMES.110.957951)
#' - McShane LM, et al. (2005). REporting recommendations for tumour MARKer prognostic studies (REMARK). *British Journal of Cancer* 93(4):387-391. [doi](https://doi.org/10.1038/sj.bjc.6602678)
#' - Michiels S, Koscielny S, Hill C (2005). Prediction of cancer outcome with microarrays: a multiple random validation strategy. *Lancet* 365(9458):488-492. [doi](https://doi.org/10.1016/S0140-6736(05)17866-0)
#' - Paik S, et al. (2004). A multigene assay to predict recurrence of tamoxifen-treated, node-negative breast cancer. *New England Journal of Medicine* 351(27):2817-2826. [doi](https://doi.org/10.1056/NEJMoa041588)
#' - Royston P, Altman DG, Sauerbrei W (2006). Dichotomizing continuous predictors in multiple regression: a bad idea. *Statistics in Medicine* 25(1):127-141. [doi](https://doi.org/10.1002/sim.2331)
#' - Sparano JA, et al. (2018). Adjuvant chemotherapy guided by a 21-gene expression assay in breast cancer. *New England Journal of Medicine* 379(2):111-121. [doi](https://doi.org/10.1056/NEJMoa1804710)
#' - Suissa S (2008). Immortal time bias in pharmaco-epidemiology. *American Journal of Epidemiology* 167(4):492-499. [doi](https://doi.org/10.1093/aje/kwm324)
#' - Uno H, et al. (2011). On the C-statistics for evaluating overall adequacy of risk prediction procedures with censored survival data. *Statistics in Medicine* 30(10):1105-1117. [doi](https://doi.org/10.1002/sim.4154)
#' - Venet D, Dumont JE, Detours V (2011). Most random gene expression signatures are significantly associated with breast cancer outcome. *PLoS Computational Biology* 7(10):e1002240. [doi](https://doi.org/10.1371/journal.pcbi.1002240)
#'
#' **Next:** [Applied 54 Aging clocks and mortality scores](54_aging_clocks.nb.html).
#'
