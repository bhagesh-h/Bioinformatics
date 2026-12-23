#' ---
#' title: "Case study 1 - Audit a confounded, [pseudoreplicated](../../../docs/terms/pseudoreplication.md) experiment"
#' output: html_notebook
#' ---
#'

#' # Case study 1: Audit a confounded, pseudoreplicated experiment
#'
#' **Curriculum link:** Topics 1, 7, 9, 14, 19
#' ([Topic 1](../../../docs/topics/topic-1-statistical-thinking-for-biological-experiments.md))
#' **Core modules used:** 01 (design), 09 (sample size), 14 ([mixed models](../../../docs/terms/mixed-model.md)), 19 (batches).
#'
#' **Reading order:** step 33 of 72, about 45 minutes.
#' **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.nb.html).
#'

#' ## Where we are
#'
#' **Looking back.** Module 01 showed that cells from one mouse are not independent. Module 19 showed that nobody can separate the treatment from the day if both always go together. Each module looked at one problem. Real experiments often have several at once. In this case study we **audit** one: we look for what is wrong, how much it matters, and what to do next.
#'
#' **The message.** A colleague writes:
#'
#' > *"I measured marker X in liver cells, 60 control cells and 60 treated cells. The [t-test](../../../docs/terms/t-test.md) gives p < 0.0001. Can you just check the statistics?"*
#'
#' You ask back, and learn three things:
#'
#' - The 60 control cells come from **3 mice**, 20 cells each. The 60 treated cells come from 3 other mice.
#' - All control mice were measured on **Monday**, all treated mice on **Tuesday**.
#' - The drug was given to the mice, not to the cells.
#'
#' **This is common.** Lazic et al. (2018) looked at published animal studies. In nearly half of them (46%) the number of samples was too large, because dependent measurements were counted as independent. The second problem happens too: Gilad and Mizrahi-Man (2015) looked again at a well-known comparison of human and mouse tissues. The samples of the two species had been sequenced in different batches. After a correction for the batches, the main result changed.
#'

#' ## What you will learn
#'
#' | Question of the audit | Tool |
#' |---|---|
#' | How many independent samples are there? | SuperPlot, [design effect](../../../docs/terms/design-effect.md) (Module 01) |
#' | How wrong is the [p-value](../../../docs/terms/p-value.md)? | repeat the experiment without a drug effect |
#' | Can the drug be separated from the day? | rank of the [design matrix](../../../docs/terms/design-matrix.md) (Module 19) |
#' | What does a good experiment need? | sample size (Module 09) |
#' | How do I tell my colleague? | a short, friendly report |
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
design <- course$library("design")
models <- course$library("models")
plots <- course$library("plots")

course$setup("C1_design_audit")
set.seed(1)

#' ## 1. Look at the data, mouse by mouse
#'
#' We make data like those of the colleague. We know the truth, the colleague does not:
#'
#' - mice differ from each other (SD 0.6), and cells of one mouse differ (SD 1),
#' - on Tuesday, all values are higher by 1.5, because the machine was set differently,
#' - the drug does **nothing**.
#'

#+ cells_and_mice
# Marker X for two groups of mice. All control mice on Monday, all treated mice on Tuesday.
experiment <- function(mice = 3, cells = 20, drug = 0, tuesday = 1.5) {
  mouse <- rep(seq_len(2 * mice), each = cells)
  treated <- as.integer(mouse > mice)
  value <- 10 + (drug + tuesday) * treated + stats::rnorm(2 * mice, 0, 0.6)[mouse] + stats::rnorm(length(mouse))
  data.frame(value, mouse, treated)
}

data <- experiment()
course$show_plot("cells_and_mice", function() {
  plots$superplot(data$value, data$mouse, ifelse(data$treated == 1, "treated (Tuesday)", "control (Monday)"), point_cex = 0.6, main = "120 cells, but 6 mice", ylab = "marker X")
}, width = 6.4, height = 4.2)

#' **What you see.** Small dots are cells, large dots are the means of the mice. The treated mice are higher. But look at the number of large dots: there are three on each side.
#'

#' ## 2. How many samples are there?
#'
#' The drug was given to mice. So the mouse is the **[experimental unit](../../../docs/terms/unit-of-replication.md)**, and $n = 3$ per group (Module 01). The simplest correct test uses one number for each mouse: its mean. A mixed model (Module 14) uses all cells, but knows which mouse each cell comes from.
#'

#+ two_tests
p_cells <- function(d) stats::t.test(value ~ treated, d, var.equal = TRUE)$p.value
p_mice <- function(d) {
  means <- rowsum(d$value, d$mouse)[, 1] / tabulate(d$mouse)
  stats::t.test(means ~ rep(0:1, each = length(means) / 2), var.equal = TRUE)$p.value
}

mixed <- models$random_intercept_model(cbind(1, data$treated), data$value, data$mouse)
cat(sprintf("t-test with 60 against 60 cells   p = %.1g\n", p_cells(data)))
cat(sprintf("t-test with 3 against 3 mice      p = %.2g\n", p_mice(data)))
cat(sprintf("mixed model                       p = %.2g\n", mixed$p[2]))

#' **What you see.** The same data and the same difference. With cells the p-value is extremely small. With mice it is larger by many powers of ten. The mixed model agrees with the test on the means, as it should when all mice have the same number of cells.
#'
#' How many independent cells are 120 cells worth? The share of the [variance](../../../docs/terms/variance.md) that lies between mice is the [intraclass correlation](../../../docs/terms/intraclass-correlation.md) $\rho$. With $m$ cells per mouse and $N$ cells in total (eqs. (1.8) and (1.9)):
#'
#' $$
#' \text{design effect} = 1 + (m - 1)\,\rho, \qquad N_{\text{effective}} = \frac{N}{\text{design effect}}
#' $$
#'

#+ design_effect
rho <- design$intraclass_correlation(0.6, 1)
cat(sprintf("rho = %.2f, design effect = %.1f, 120 cells are worth %.0f independent cells\n", rho, design$design_effect(20, rho), design$effective_sample_size(6, 20, rho)))

#' **What you see.** The 120 cells carry as much information as 20 independent cells.
#'

#' ## 3. How often does this go wrong?
#'
#' One p-value does not show how bad the mistake is. So we repeat the whole experiment 2,000 times. The drug does nothing, and for now there is also **no** difference between the days. A good test should give p < 0.05 in 5% of the experiments.
#'

#+ same_day
false_alarms <- function(tuesday, repeats = 2000) {
  p <- replicate(repeats, { d <- experiment(tuesday = tuesday); c(p_cells(d), p_mice(d)) })
  rowMeans(p < 0.05)
}

same_day <- false_alarms(tuesday = 0)
cat(sprintf("false alarms without a day effect: cells %.0f%%, mice %.0f%%\n", 100 * same_day[1], 100 * same_day[2]))

#' **What you see.** The test with cells raises a false alarm in more than 40% of the experiments. The test with mice keeps its 5%.
#'
#' So we tell the colleague to use mice. Are we done? No. Now we switch the day effect on.
#'

#+ false_alarms
two_days <- false_alarms(tuesday = 1.5)
course$show_plot("false_alarms", function() {
  graphics::par(mar = c(7, 10, 1, 1))
  rates <- rbind(same_day, two_days)
  colnames(rates) <- c("60 against 60 cells", "3 against 3 mice")
  at <- graphics::barplot(rates, beside = TRUE, horiz = TRUE, las = 1, border = NA, xlim = c(0, 1.1), col = plots$PALETTE[c("blue", "red")], xlab = "share of experiments with p < 0.05, although the drug does nothing")
  graphics::text(rates + 0.01, at, sprintf("%.0f%%", 100 * rates), pos = 4, offset = 0.1)
  graphics::abline(v = 0.05, lty = 2)
  graphics::legend("bottom", inset = c(0, -0.55), xpd = TRUE, bty = "n", horiz = TRUE, fill = plots$PALETTE[c("red", "blue")], border = NA, legend = c("groups measured on different days", "all measured on one day"))
}, width = 8, height = 4.2)

#' **What you see.** With the groups on different days, also the test with mice is wrong most of the time. It finds a real difference, but it is the difference between Monday and Tuesday. The correct $n$ repairs the first problem. It does nothing against the second.
#'

#' ## 4. Can we subtract the day?
#'
#' The colleague asks: "Can you not just correct for the day?" We write down the design matrix with one row for each mouse, and count how many columns carry their own information (the **rank**, Module 19).
#'

#+ rank
now <- design$design_rank(c(0, 0, 0, 1, 1, 1), batch = c(0, 0, 0, 1, 1, 1))
better <- design$design_rank(c(0, 0, 1, 1, 0, 0, 1, 1), batch = c(0, 0, 0, 0, 1, 1, 1, 1))
cat(sprintf("the experiment as it was done: rank %d of 3\n", now$rank))
print(now$matrix)
cat(sprintf("both groups on both days: rank %d of 3\n", better$rank))
print(better$matrix)

#' **What you see.** In the first matrix the columns for the drug and for Tuesday are the same. The rank is 2, but we want to know 3 numbers. No program can solve this. It can only return *drug + day* together. In the second design, both groups are measured on both days. The columns differ, the rank is 3, and the day can be subtracted.
#'
#' ### Example 1: The same mice, measured on both days
#'
#' **Goal.** Show that the better plan works. Each day now has half of each group, and we compare the groups within the days.
#'

#+ balanced
# Both groups on both days (mice per group must be even). The test uses mouse means and subtracts the day.
balanced_p <- function(mice, cells = 20, drug = 0, tuesday = 1.5) {
  treated <- rep(0:1, each = mice)
  day <- rep(0:1, times = mice)
  means <- drug * treated + tuesday * day + stats::rnorm(2 * mice, 0, sqrt(0.6^2 + 1 / cells))              # the mean of the cells of each mouse
  X <- cbind(1, treated, day)
  fit <- stats::lm.fit(X, means)
  error <- sqrt(sum(fit$residuals^2) / (2 * mice - 3) * solve(crossprod(X))[2, 2])
  unname(2 * stats::pt(-abs(fit$coefficients[2] / error), 2 * mice - 3))
}

cat(sprintf("false alarms with 4 against 4 mice, both groups on both days: %.1f%%\n", 100 * mean(replicate(4000, balanced_p(4) < 0.05))))

#' **What you see.** About 5%, although Tuesday is still different. The day effect is there, but it no longer looks like a drug effect.
#'

#' ## 5. How many mice does the next experiment need?
#'
#' Say a change of 0.5 would be interesting. The mean of one mouse has two sources of noise: the mouse itself and its $m$ cells:
#'
#' $$
#' \sigma^2_{\text{mean}} = \sigma^2_{\text{mouse}} + \frac{\sigma^2_{\text{cell}}}{m}
#' $$
#'
#' More cells make only the second part smaller. We compute the number of mice per group for 80% [power](../../../docs/terms/power.md) (Module 09).
#'

#+ mice_needed
cells <- c(1, 2, 5, 10, 20, 50, 200, 1000)
mice <- sapply(cells, function(m) design$sample_size_two_groups(0.5 / sqrt(0.6^2 + 1 / m)))
course$show_plot("mice_needed", function() {
  graphics::plot(cells, mice, log = "x", type = "o", pch = 19, col = plots$PALETTE[["blue"]], ylim = c(0, 100), xlab = "cells per mouse", ylab = "mice per group", main = "More cells cannot replace mice")
  graphics::text(cells, mice, mice, pos = 3)
}, width = 6.6, height = 4.2)
cat(sprintf("power with 28 mice per group, both groups on both days: %.0f%%\n", 100 * mean(replicate(2000, balanced_p(28, drug = 0.5) < 0.05))))

#' **What you see.** From 1 to 20 cells per mouse, the number of mice falls quickly. After that the curve is flat: 1,000 cells save only a few mice. With 20 cells the experiment needs about 27 mice per group, not 3. (We take 28, so that both days get the same number.) The simulation confirms the power of about 80%.
#'
#' The two SDs are known here, because we made the data. In real life take them from a larger earlier experiment. An SD from 6 mice is very uncertain, and so is a sample size that is based on it.
#'

#' ## 6. Write the report
#'
#' An audit should help. Say what is fine, what is not, and what to do next:
#'
#' > *Thank you for the data. The measurements themselves look good, and 20 cells per mouse is a sensible number.*
#' >
#' > *1. The drug was given to mice, so n is 3 per group and not 60. With one mean per mouse, the evidence is much weaker than p < 0.0001.*
#' >
#' > *2. All control mice were measured on Monday and all treated mice on Tuesday. The difference can come from the drug or from the day. No analysis can separate them. So I cannot say from these data whether the drug works.*
#' >
#' > *3. For the next experiment: measure both groups on every day, in random order. To find a change of 0.5 you need about 28 mice per group. If this is too much, let us talk about a smaller question.*
#'
#' ## 7. What to do when
#'
#' | You find | Can it be repaired in the analysis? | Do |
#' |---|---|---|
#' | many cells, few animals | yes | test the means of the animals, or use a mixed model |
#' | groups on different days, *some* overlap | partly | put the day into the model (Module 19) |
#' | groups on different days, *no* overlap | **no** | repeat with both groups on each day |
#' | too few animals | no | plan the next experiment, report the interval |
#'

#' ## What to take away
#'
#' 1. Ask first: what was the treatment given to? That is what you count.
#' 2. Ask second: what else was different between the groups? Day, person, machine, batch.
#' 3. A wrong $n$ can be repaired after the experiment. A treatment that always goes together with the day cannot.
#' 4. More cells do not replace mice.
#' 5. The cheapest moment for an audit is **before** the experiment.
#'
#' ## Sources
#'
#' - Gilad Y, Mizrahi-Man O (2015). A reanalysis of mouse ENCODE comparative gene expression data. *F1000Research* 4:121. [doi](https://doi.org/10.12688/f1000research.6536.1)
#' - Lazic SE, Clarke-Williams CJ, Munafo MR (2018). What exactly is 'N' in cell culture and animal experiments? *PLoS Biology* 16(4):e2005282. [doi](https://doi.org/10.1371/journal.pbio.2005282)
#'
#' **Next:** [Module 28a Longitudinal data and survival analysis](../core/28a_survival_and_longitudinal.nb.html).
#'
